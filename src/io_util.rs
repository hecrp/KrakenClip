//! File opening helpers with transparent gzip support.
//!
//! The path `-` means standard input (readers) or standard output (writers),
//! so commands can sit in Unix pipelines. Gzip input is detected from its
//! magic bytes, so piped gzip works too.
//!
//! Gzip work runs off the calling thread:
//! - reading: a background thread decompresses into chunks, so inflating
//!   overlaps with parsing. BGZF input (what `bgzip` and this module write)
//!   records the size of each block, so its blocks are inflated in parallel
//!   on the gzip pool; other gzip is inflated on that one thread, as gzip
//!   cannot be split without decompressing it;
//! - writing: output is cut into 1 MiB jobs compressed in parallel on a
//!   thread pool of their own and written in order. The pool is separate
//!   from rayon's global pool so that a writer running on a rayon worker
//!   (a pipeline stage inside `rayon::join`) can wait for its jobs without
//!   blocking them, and still compress in parallel. Each job is written as
//!   BGZF blocks (the blocked gzip of htslib/SAMtools): gzip members of at
//!   most 64 KiB that record their compressed size, followed at the end by
//!   BGZF's empty EOF block. The result is a valid multi-member gzip stream
//!   (RFC 1952) read by `gzip -d`, zlib and Python's `gzip`, and also a BGZF
//!   file that `samtools faidx`, `bgzip -r` and `tabix` can index.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::path::Path;
use std::sync::mpsc::{self, Receiver, SyncSender, TryRecvError};
use std::sync::OnceLock;

use flate2::read::MultiGzDecoder;
use flate2::write::DeflateEncoder;
use flate2::{Compression, Crc, Decompress, FlushDecompress, Status};
use rayon::prelude::*;

const BUFFER_SIZE: usize = 1024 * 1024;
/// Decompressed chunk handed from the reader thread to the parser.
const READ_CHUNK: usize = 1024 * 1024;
/// Chunks the reader thread may run ahead of the parser.
const READ_AHEAD: usize = 4;
/// Uncompressed bytes per parallel compression job when writing.
const WRITE_BLOCK: usize = 1024 * 1024;
/// Uncompressed bytes per BGZF block, as htslib writes them; even stored
/// uncompressed, a block then fits BGZF's 64 KiB limit.
const BGZF_BLOCK_DATA: usize = 0xff00;
/// Largest BGZF block, header and trailer included.
const BGZF_MAX_BLOCK: usize = 0x10000;
/// BGZF header: gzip with FEXTRA, MTIME 0, OS unknown, and the `BC`
/// subfield whose last two bytes (the block size minus one) are filled in.
const BGZF_HEADER: [u8; 18] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0, 0,
];
/// The empty block that ends a BGZF file (SAM/BAM specification, 4.1.2).
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0,
    0, 0,
];
/// Upper bound on blocks queued or being compressed at once.
const MAX_BLOCKS_IN_FLIGHT: usize = 64;
const OUTPUT_LEVEL: Compression = Compression::fast();

/// The pool that compresses gzip output and inflates BGZF input, one thread
/// per core, created on first use. Its jobs never wait on anything, so
/// readers and writers can share it. See the module docs for why it is not
/// rayon's global pool.
fn gzip_pool() -> &'static rayon::ThreadPool {
    static POOL: OnceLock<rayon::ThreadPool> = OnceLock::new();
    POOL.get_or_init(|| {
        let threads = std::thread::available_parallelism().map_or(1, |count| count.get());
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .thread_name(|index| format!("gzip-{index}"))
            .build()
            .expect("failed to start the gzip threads")
    })
}

/// Append `value` in decimal: for hot output loops, where `write!` and its
/// formatting machinery cost more than the number itself.
pub(crate) fn push_decimal(out: &mut Vec<u8>, mut value: u64) {
    let mut digits = [0_u8; 20];
    let mut start = digits.len();
    loop {
        start -= 1;
        digits[start] = b'0' + (value % 10) as u8;
        value /= 10;
        if value == 0 {
            break;
        }
    }
    out.extend_from_slice(&digits[start..]);
}

/// Returns true when the path or file contents indicate gzip compression.
pub fn is_gzip_path(path: &str) -> bool {
    Path::new(path)
        .extension()
        .and_then(|ext| ext.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
}

/// Path that stands for standard input or standard output.
pub const STDIO_PATH: &str = "-";

/// Open a plain or gzip-compressed file (or stdin for `-`) for buffered
/// reading.
pub fn open_buf_reader(path: &str) -> io::Result<Box<dyn BufRead + Send>> {
    if path == STDIO_PATH {
        return wrap_reader(BufReader::with_capacity(BUFFER_SIZE, io::stdin()), false);
    }
    let file = File::open(path)?;
    wrap_reader(
        BufReader::with_capacity(BUFFER_SIZE, file),
        is_gzip_path(path),
    )
}

/// Decompress when the name says gzip or the data starts with the gzip
/// magic bytes. Peeking through the buffer works for pipes, which cannot be
/// rewound.
fn wrap_reader<R: Read + Send + 'static>(
    mut reader: BufReader<R>,
    gzip_name: bool,
) -> io::Result<Box<dyn BufRead + Send>> {
    let head = reader.fill_buf()?;
    if is_bgzf_header(head) {
        Ok(Box::new(ThreadedReader::spawn_bgzf(reader)?))
    } else if gzip_name || head.starts_with(&[0x1f, 0x8b]) {
        Ok(Box::new(ThreadedReader::spawn(MultiGzDecoder::new(
            reader,
        ))?))
    } else {
        Ok(Box::new(reader))
    }
}

/// Open a plain or gzip-compressed file (or stdout for `-`) for buffered
/// writing.
///
/// Call [`OutputWriter::finish`] when done: it reports errors that dropping
/// the writer would have to ignore.
pub fn open_buf_writer(path: &str) -> io::Result<OutputWriter> {
    let inner = if path == STDIO_PATH {
        Output::Stdout(BufWriter::with_capacity(BUFFER_SIZE, io::stdout()))
    } else if is_gzip_path(path) {
        Output::Gzip(ParallelGzWriter::new(File::create(path)?, OUTPUT_LEVEL))
    } else {
        Output::Plain(BufWriter::with_capacity(BUFFER_SIZE, File::create(path)?))
    };
    Ok(OutputWriter { inner })
}

pub struct OutputWriter {
    inner: Output,
}

enum Output {
    Plain(BufWriter<File>),
    Stdout(BufWriter<io::Stdout>),
    Gzip(ParallelGzWriter<File>),
}

impl OutputWriter {
    /// Flush everything, finish the gzip stream and surface any error.
    pub fn finish(self) -> io::Result<()> {
        match self.inner {
            Output::Plain(mut writer) => writer.flush(),
            Output::Stdout(mut writer) => writer.flush(),
            Output::Gzip(writer) => writer.finish().map(drop),
        }
    }
}

impl Write for OutputWriter {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match &mut self.inner {
            Output::Plain(writer) => writer.write(buf),
            Output::Stdout(writer) => writer.write(buf),
            Output::Gzip(writer) => writer.write(buf),
        }
    }

    #[inline]
    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match &mut self.inner {
            Output::Plain(writer) => writer.write_all(buf),
            Output::Stdout(writer) => writer.write_all(buf),
            Output::Gzip(writer) => writer.write_all(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.inner {
            Output::Plain(writer) => writer.flush(),
            Output::Stdout(writer) => writer.flush(),
            Output::Gzip(writer) => writer.flush(),
        }
    }
}

/// `BufRead` over chunks produced by a background thread that drains `R`.
///
/// Dropping the reader early (e.g. `extract --max`) stops the thread at its
/// next chunk.
pub struct ThreadedReader {
    chunks: Receiver<io::Result<Vec<u8>>>,
    recycle: SyncSender<Vec<u8>>,
    current: Vec<u8>,
    pos: usize,
    done: bool,
}

impl ThreadedReader {
    /// Read `source` on a background thread.
    pub fn spawn<R: Read + Send + 'static>(source: R) -> io::Result<Self> {
        Self::start(move |sink| sink.drain(source))
    }

    /// Inflate the BGZF stream `source` on a background thread, its blocks
    /// in parallel. A gzip member that is not a BGZF block, and whatever
    /// follows it, is inflated in order as any gzip.
    pub fn spawn_bgzf<R: Read + Send + 'static>(source: BufReader<R>) -> io::Result<Self> {
        Self::start(move |sink| read_bgzf(source, &sink))
    }

    fn start<F: FnOnce(ChunkSink) + Send + 'static>(produce: F) -> io::Result<Self> {
        let (chunk_tx, chunks) = mpsc::sync_channel::<io::Result<Vec<u8>>>(READ_AHEAD);
        let (recycle, recycled) = mpsc::sync_channel::<Vec<u8>>(READ_AHEAD + 2);
        std::thread::Builder::new()
            .name("krakenclip-reader".into())
            .spawn(move || {
                produce(ChunkSink {
                    chunks: chunk_tx,
                    recycled,
                })
            })?;
        Ok(Self {
            chunks,
            recycle,
            current: Vec::new(),
            pos: 0,
            done: false,
        })
    }
}

/// The background thread's end of a [`ThreadedReader`].
struct ChunkSink {
    chunks: SyncSender<io::Result<Vec<u8>>>,
    recycled: Receiver<Vec<u8>>,
}

impl ChunkSink {
    /// An empty buffer, reusing one the reader is done with when it can.
    fn buffer(&self) -> Vec<u8> {
        let mut buffer = self.recycled.try_recv().unwrap_or_default();
        buffer.clear();
        buffer
    }

    /// Hand a chunk to the reader. False once the reader is gone.
    fn send(&self, chunk: io::Result<Vec<u8>>) -> bool {
        let failed = chunk.is_err();
        self.chunks.send(chunk).is_ok() && !failed
    }

    /// Send everything `source` yields, in chunks of [`READ_CHUNK`].
    fn drain<R: Read>(&self, mut source: R) {
        loop {
            let mut chunk = self.buffer();
            chunk.reserve(READ_CHUNK);
            match (&mut source)
                .take(READ_CHUNK as u64)
                .read_to_end(&mut chunk)
            {
                Ok(0) => return,
                Ok(_) => {
                    if !self.send(Ok(chunk)) {
                        return;
                    }
                }
                Err(error) => {
                    self.send(Err(error));
                    return;
                }
            }
        }
    }
}

/// Whether `head` starts with a BGZF block header: a gzip member whose extra
/// field holds the `BC` subfield (SAM/BAM specification, 4.1). Only the
/// first subfield is checked; [`read_bgzf_block`] checks them all.
fn is_bgzf_header(head: &[u8]) -> bool {
    head.len() >= 18
        && head[..4] == [0x1f, 0x8b, 8, 4]
        && head[12..14] == *b"BC"
        && head[14..16] == [2, 0]
}

/// One BGZF block in a batch: where its deflate data lies in the batch's
/// buffer, and the CRC-32 and size of its contents.
struct BgzfBlock {
    data: std::ops::Range<usize>,
    crc: u32,
    size: usize,
}

enum BlockRead {
    Block(BgzfBlock),
    End,
    /// Not a BGZF block: the bytes read of it, to be inflated as plain gzip.
    Other(Vec<u8>),
}

/// Read up to `count` bytes onto `buffer`; fewer only at the end of input.
fn read_onto<R: Read>(source: &mut R, buffer: &mut Vec<u8>, count: usize) -> io::Result<usize> {
    source.take(count as u64).read_to_end(buffer)
}

/// Read the next block onto `buffer`.
fn read_bgzf_block<R: Read>(source: &mut R, buffer: &mut Vec<u8>) -> io::Result<BlockRead> {
    let start = buffer.len();
    let other = |buffer: &mut Vec<u8>| Ok(BlockRead::Other(buffer.split_off(start)));
    let read = read_onto(source, buffer, 12)?;
    if read == 0 {
        return Ok(BlockRead::End);
    }
    if read < 12 || buffer[start..start + 4] != [0x1f, 0x8b, 8, 4] {
        return other(buffer);
    }
    let extra_len = usize::from(u16::from_le_bytes([buffer[start + 10], buffer[start + 11]]));
    if read_onto(source, buffer, extra_len)? < extra_len {
        return other(buffer);
    }
    // The BC subfield holds the block size minus one.
    let mut block_size = None;
    let mut extra = &buffer[start + 12..];
    while extra.len() >= 4 {
        let field_len = usize::from(u16::from_le_bytes([extra[2], extra[3]]));
        let Some(field) = extra.get(4..4 + field_len) else {
            break;
        };
        if extra[..2] == *b"BC" && field_len == 2 {
            block_size = Some(usize::from(u16::from_le_bytes([field[0], field[1]])) + 1);
        }
        extra = &extra[4 + field_len..];
    }
    let header_len = 12 + extra_len;
    let Some(block_size) = block_size.filter(|size| *size >= header_len + 8) else {
        return other(buffer);
    };
    let rest = block_size - header_len;
    if read_onto(source, buffer, rest)? < rest {
        return other(buffer);
    }
    let end = start + block_size;
    let word = |at: usize| u32::from_le_bytes(buffer[at..at + 4].try_into().expect("4 bytes"));
    let size = word(end - 4) as usize;
    if size > BGZF_MAX_BLOCK {
        return other(buffer);
    }
    Ok(BlockRead::Block(BgzfBlock {
        data: start + header_len..end - 8,
        crc: word(end - 8),
        size,
    }))
}

/// The body of [`ThreadedReader::spawn_bgzf`]: read a batch of blocks,
/// inflate them in parallel into one chunk, send it, repeat.
fn read_bgzf<R: Read>(mut source: BufReader<R>, sink: &ChunkSink) {
    let batch = gzip_pool().current_num_threads() * 4;
    let mut compressed = Vec::new();
    let mut blocks = Vec::with_capacity(batch);
    loop {
        compressed.clear();
        blocks.clear();
        let mut next = BlockRead::End;
        while blocks.len() < batch {
            match read_bgzf_block(&mut source, &mut compressed) {
                Ok(BlockRead::Block(block)) => blocks.push(block),
                Ok(other) => {
                    next = other;
                    break;
                }
                Err(error) => {
                    sink.send(Err(error));
                    return;
                }
            }
        }
        let full = blocks.len() == batch;
        if !blocks.is_empty() {
            let chunk = inflate_blocks(&compressed, &blocks, sink.buffer());
            if !sink.send(chunk) {
                return;
            }
        }
        if full {
            continue;
        }
        if let BlockRead::Other(head) = next {
            sink.drain(MultiGzDecoder::new(io::Cursor::new(head).chain(source)));
        }
        return;
    }
}

/// Inflate `blocks` of `compressed` in parallel, each straight into its
/// place in `out`, checking each block's size and CRC-32.
fn inflate_blocks(
    compressed: &[u8],
    blocks: &[BgzfBlock],
    mut out: Vec<u8>,
) -> io::Result<Vec<u8>> {
    out.resize(blocks.iter().map(|block| block.size).sum(), 0);
    let mut places = Vec::with_capacity(blocks.len());
    let mut rest = out.as_mut_slice();
    for block in blocks {
        let (place, tail) = rest.split_at_mut(block.size);
        places.push(place);
        rest = tail;
    }
    gzip_pool().install(|| {
        blocks.par_iter().zip(places).try_for_each_init(
            || Decompress::new(false),
            |inflater, (block, place)| {
                inflate_block(inflater, &compressed[block.data.clone()], place, block.crc)
            },
        )
    })?;
    Ok(out)
}

fn inflate_block(
    inflater: &mut Decompress,
    data: &[u8],
    place: &mut [u8],
    crc: u32,
) -> io::Result<()> {
    let corrupt = |what: &str| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("corrupt BGZF block: {what}"),
        )
    };
    inflater.reset(false);
    // An empty block still needs room to inflate into.
    let mut spare = [0_u8; 1];
    let target = if place.is_empty() {
        &mut spare[..]
    } else {
        &mut *place
    };
    let status = inflater
        .decompress(data, target, FlushDecompress::Finish)
        .map_err(|error| corrupt(&error.to_string()))?;
    if status != Status::StreamEnd || inflater.total_out() as usize != place.len() {
        return Err(corrupt("its size does not match its contents"));
    }
    let mut check = Crc::new();
    check.update(place);
    if check.sum() != crc {
        return Err(corrupt("CRC-32 mismatch"));
    }
    Ok(())
}

impl Read for ThreadedReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let available = self.fill_buf()?;
        let count = available.len().min(buf.len());
        buf[..count].copy_from_slice(&available[..count]);
        self.consume(count);
        Ok(count)
    }
}

impl BufRead for ThreadedReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.pos >= self.current.len() && !self.done {
            let used = std::mem::take(&mut self.current);
            if used.capacity() > 0 {
                // Hand the allocation back; dropping it is fine if the
                // thread has stopped or already has spares.
                let _ = self.recycle.try_send(used);
            }
            self.pos = 0;
            match self.chunks.recv() {
                Ok(Ok(chunk)) => self.current = chunk,
                Ok(Err(error)) => {
                    self.done = true;
                    return Err(error);
                }
                Err(_) => self.done = true,
            }
        }
        Ok(&self.current[self.pos..])
    }

    fn consume(&mut self, amount: usize) {
        self.pos = (self.pos + amount).min(self.current.len());
    }
}

type CompressedBlock = io::Result<(Vec<u8>, Vec<u8>)>;

/// BGZF writer that compresses fixed-size jobs in parallel and writes
/// them, in order, as consecutive BGZF blocks (see the module docs).
///
/// The output depends only on the data and the block size, not on the
/// number of threads.
pub struct ParallelGzWriter<W: Write> {
    /// `None` only once `finish` has taken it.
    inner: Option<W>,
    level: Compression,
    block: Vec<u8>,
    /// Blocks being compressed, oldest first.
    pending: VecDeque<Receiver<CompressedBlock>>,
    max_pending: usize,
    /// Uncompressed buffers returned by finished jobs, for reuse.
    spare: Vec<Vec<u8>>,
}

impl<W: Write> ParallelGzWriter<W> {
    pub fn new(inner: W, level: Compression) -> Self {
        let max_pending = (gzip_pool().current_num_threads() * 2).clamp(2, MAX_BLOCKS_IN_FLIGHT);
        Self {
            inner: Some(inner),
            level,
            block: Vec::with_capacity(WRITE_BLOCK),
            pending: VecDeque::new(),
            max_pending,
            spare: Vec::new(),
        }
    }

    /// Write all pending data and return the underlying writer.
    pub fn finish(mut self) -> io::Result<W> {
        self.close()?;
        let mut inner = self.inner.take().expect("writer present until finish");
        inner.flush()?;
        Ok(inner)
    }

    #[inline]
    fn sink(&mut self) -> &mut W {
        self.inner.as_mut().expect("writer present until finish")
    }

    /// Write everything and the BGZF EOF block, which also makes an empty
    /// stream valid gzip.
    fn close(&mut self) -> io::Result<()> {
        self.finish_blocks()?;
        self.sink().write_all(&BGZF_EOF)
    }

    fn write_member(&mut self, compressed: &[u8]) -> io::Result<()> {
        self.sink().write_all(compressed)
    }

    fn finish_blocks(&mut self) -> io::Result<()> {
        self.dispatch()?;
        while !self.pending.is_empty() {
            self.write_oldest()?;
        }
        Ok(())
    }

    /// Send the current block for compression.
    fn dispatch(&mut self) -> io::Result<()> {
        if self.block.is_empty() {
            return Ok(());
        }
        let next = self
            .spare
            .pop()
            .unwrap_or_else(|| Vec::with_capacity(WRITE_BLOCK));
        let data = std::mem::replace(&mut self.block, next);
        let level = self.level;

        // Always on the compression pool, even from a rayon worker: waiting
        // for these jobs cannot block them, since they never run on the
        // waiting thread's pool.
        let (result_tx, result_rx) = mpsc::sync_channel(1);
        gzip_pool().spawn(move || {
            let _ = result_tx.send(compress_member(data, level));
        });
        self.pending.push_back(result_rx);

        self.write_ready()?;
        while self.pending.len() > self.max_pending {
            self.write_oldest()?;
        }
        Ok(())
    }

    /// Write leading blocks that are already compressed, without waiting.
    fn write_ready(&mut self) -> io::Result<()> {
        while let Some(front) = self.pending.front() {
            match front.try_recv() {
                Ok(result) => {
                    self.pending.pop_front();
                    self.write_result(result)?;
                }
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => return Err(worker_lost()),
            }
        }
        Ok(())
    }

    /// Wait for the oldest block and write it.
    fn write_oldest(&mut self) -> io::Result<()> {
        let Some(front) = self.pending.pop_front() else {
            return Ok(());
        };
        let result = front.recv().map_err(|_| worker_lost())?;
        self.write_result(result)
    }

    fn write_result(&mut self, result: CompressedBlock) -> io::Result<()> {
        let (compressed, data) = result?;
        self.write_member(&compressed)?;
        self.recycle(data);
        Ok(())
    }

    fn recycle(&mut self, mut data: Vec<u8>) {
        if self.spare.len() < 4 {
            data.clear();
            self.spare.push(data);
        }
    }
}

fn worker_lost() -> io::Error {
    io::Error::other("gzip compression worker stopped unexpectedly")
}

/// Compress one job as consecutive BGZF blocks.
fn compress_member(data: Vec<u8>, level: Compression) -> CompressedBlock {
    let blocks = data.len().div_ceil(BGZF_BLOCK_DATA);
    let mut compressed = Vec::with_capacity(data.len() / 3 + 26 * blocks);
    for chunk in data.chunks(BGZF_BLOCK_DATA) {
        write_bgzf_block(&mut compressed, chunk, level)?;
    }
    Ok((compressed, data))
}

/// Append `chunk` as one BGZF block: header, raw deflate, CRC32, size.
fn write_bgzf_block(out: &mut Vec<u8>, chunk: &[u8], level: Compression) -> io::Result<()> {
    let start = out.len();
    out.extend_from_slice(&BGZF_HEADER);
    let mut encoder = DeflateEncoder::new(&mut *out, level);
    encoder.write_all(chunk)?;
    encoder.finish()?;
    let mut crc = Crc::new();
    crc.update(chunk);
    out.extend_from_slice(&crc.sum().to_le_bytes());
    out.extend_from_slice(&(chunk.len() as u32).to_le_bytes());
    let size = out.len() - start;
    if size > BGZF_MAX_BLOCK {
        // Not reachable with BGZF_BLOCK_DATA input (stored deflate adds a
        // few bytes), but a BGZF block must never exceed 64 KiB.
        out.truncate(start);
        let (first, second) = chunk.split_at(chunk.len() / 2);
        write_bgzf_block(out, first, level)?;
        return write_bgzf_block(out, second, level);
    }
    out[start + 16..start + 18].copy_from_slice(&((size - 1) as u16).to_le_bytes());
    Ok(())
}

impl<W: Write> Write for ParallelGzWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let room = WRITE_BLOCK - self.block.len();
        let count = room.min(buf.len());
        self.block.extend_from_slice(&buf[..count]);
        if self.block.len() == WRITE_BLOCK {
            self.dispatch()?;
        }
        Ok(count)
    }

    /// Ends the current member early; the stream stays valid.
    fn flush(&mut self) -> io::Result<()> {
        self.finish_blocks()?;
        self.sink().flush()
    }
}

impl<W: Write> Drop for ParallelGzWriter<W> {
    fn drop(&mut self) {
        if self.inner.is_some() {
            // Best effort, like flate2's own encoders; use `finish` to see errors.
            let _ = self.close();
            let _ = self.sink().flush();
        }
    }
}

/// Bytes of a plain file each task of [`fold_file_lines`] reads.
const FOLD_RANGE_SIZE: u64 = 4 << 20;

/// Fold the lines of an uncompressed file on all threads, each task reading
/// its own range of the file: reading is then parallel too, instead of one
/// thread copying the whole file for the others. A task owns the lines that
/// start in its range, and `fold` gets them as one slice of whole lines (the
/// last line of the file possibly without its `\n`); the tasks' results are
/// combined with `reduce`, in no particular order.
///
/// `None` when `path` is not a plain regular file (stdin, gzip, a pipe):
/// read those with [`open_buf_reader`].
pub(crate) fn fold_file_lines<T, I, F, R>(
    path: &str,
    identity: I,
    fold: F,
    reduce: R,
) -> io::Result<Option<T>>
where
    T: Send,
    I: Fn() -> T + Sync + Send,
    F: Fn(T, &[u8]) -> T + Sync + Send,
    R: Fn(T, T) -> T + Sync + Send,
{
    if path == STDIO_PATH || is_gzip_path(path) {
        return Ok(None);
    }
    let mut file = File::open(path)?;
    let metadata = file.metadata()?;
    if !metadata.is_file() {
        return Ok(None);
    }
    let size = metadata.len();
    let mut magic = [0_u8; 2];
    let magic_len = file.read(&mut magic)?;
    if magic[..magic_len] == [0x1f, 0x8b] {
        return Ok(None);
    }
    let ranges = size.div_ceil(FOLD_RANGE_SIZE);
    (0..ranges)
        .into_par_iter()
        .map(|range| {
            let start = range * FOLD_RANGE_SIZE;
            let end = (start + FOLD_RANGE_SIZE).min(size);
            read_owned_lines(path, start, end).map(|lines| fold(identity(), &lines))
        })
        .try_reduce(&identity, |left, right| Ok(reduce(left, right)))
        .map(Some)
}

/// The lines of `path` that start in `start..end`, whole.
fn read_owned_lines(path: &str, start: u64, end: u64) -> io::Result<Vec<u8>> {
    let mut file = File::open(path)?;
    // One byte before the range says whether a line starts at `start`.
    let from = start.saturating_sub(1);
    file.seek(io::SeekFrom::Start(from))?;
    let mut buffer = Vec::with_capacity((end - from) as usize + 4096);
    (&mut file).take(end - from).read_to_end(&mut buffer)?;
    let first = if start == 0 {
        0
    } else {
        match memchr::memchr(b'\n', &buffer) {
            Some(newline) => newline + 1,
            None => return Ok(Vec::new()),
        }
    };
    // Finish the last line, which may run past the range.
    if buffer.len() > first && buffer.last() != Some(&b'\n') {
        let mut rest = BufReader::with_capacity(64 * 1024, file);
        rest.read_until(b'\n', &mut buffer)?;
    }
    buffer.drain(..first);
    Ok(buffer)
}

/// Bytes [`map_line_chunks`] reads at a time: enough to keep every thread
/// busy, little enough not to hold a whole large file.
pub(crate) const LINE_BLOCK_SIZE: usize = 16 << 20;

/// Process the lines of `reader` a block at a time, reading the next block
/// while the current one is processed. Each block is cut at line ends into a
/// few pieces per thread (whole lines, the last one possibly without its
/// `\n`); `map` turns the pieces of a block into a `T`, typically on all
/// threads, and `visit` gets the `T`s in input order.
pub(crate) fn map_line_chunks<R, T, M, V, E>(
    mut reader: R,
    block_size: usize,
    map: M,
    mut visit: V,
) -> Result<(), E>
where
    R: Read + Send,
    T: Send,
    M: Fn(Vec<&[u8]>) -> T + Sync,
    V: FnMut(T) -> Result<(), E>,
    E: From<io::Error>,
{
    let parts = rayon::current_num_threads() * 4;
    let read_block = |reader: &mut R, block: &mut Vec<u8>| -> io::Result<bool> {
        Ok(reader.take(block_size as u64).read_to_end(block)? == 0)
    };
    let mut current = Vec::with_capacity(block_size);
    let mut next = Vec::with_capacity(block_size);
    let mut at_end = read_block(&mut reader, &mut current)?;
    loop {
        let end = if at_end {
            current.len()
        } else {
            match memchr::memrchr(b'\n', &current) {
                Some(position) => position + 1,
                None => {
                    // A line longer than a block: read on.
                    at_end = read_block(&mut reader, &mut current)?;
                    continue;
                }
            }
        };
        next.clear();
        next.extend_from_slice(&current[end..]);
        let lines = &current[..end];
        let (read, mapped) = rayon::join(
            || {
                if at_end {
                    Ok(true)
                } else {
                    read_block(&mut reader, &mut next)
                }
            },
            || map(line_chunks(lines, parts)),
        );
        visit(mapped)?;
        if at_end {
            return Ok(());
        }
        at_end = read?;
        std::mem::swap(&mut current, &mut next);
    }
}

/// Split `data` into about `parts` pieces, each ending at a line end.
fn line_chunks(data: &[u8], parts: usize) -> Vec<&[u8]> {
    let target = data.len() / parts.max(1) + 1;
    let mut chunks = Vec::with_capacity(parts + 1);
    let mut start = 0;
    let mut next = target;
    for newline in memchr::memchr_iter(b'\n', data) {
        if newline + 1 >= next {
            chunks.push(&data[start..=newline]);
            start = newline + 1;
            next = start + target;
        }
    }
    if start < data.len() {
        chunks.push(&data[start..]);
    }
    chunks
}

/// Call `visit` with every line of `reader`, without its `\n`, as a slice
/// of the reader's own buffer. Only lines split across two buffer refills
/// are copied (into a reused buffer), so scanning a file costs one pass of
/// `memchr` instead of a copy of every byte. A last line without `\n` is
/// visited too.
pub fn for_each_line<R, E>(
    reader: &mut R,
    mut visit: impl FnMut(&[u8]) -> Result<(), E>,
) -> Result<(), E>
where
    R: BufRead + ?Sized,
    E: From<io::Error>,
{
    let mut carry: Vec<u8> = Vec::new();
    loop {
        let buffer = reader.fill_buf()?;
        let length = buffer.len();
        if length == 0 {
            if !carry.is_empty() {
                visit(&carry)?;
            }
            return Ok(());
        }
        let mut start = 0;
        if !carry.is_empty() {
            match memchr::memchr(b'\n', buffer) {
                Some(end) => {
                    carry.extend_from_slice(&buffer[..end]);
                    visit(&carry)?;
                    carry.clear();
                    start = end + 1;
                }
                None => {
                    carry.extend_from_slice(buffer);
                    reader.consume(length);
                    continue;
                }
            }
        }
        while let Some(offset) = memchr::memchr(b'\n', &buffer[start..]) {
            visit(&buffer[start..start + offset])?;
            start += offset + 1;
        }
        carry.extend_from_slice(&buffer[start..]);
        reader.consume(length);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn for_each_line_joins_lines_split_across_refills() {
        let text = b"first\n\nsecond line\nthird without newline";
        // A 4-byte buffer splits nearly every line across refills.
        for capacity in [1, 4, 7, 64] {
            let mut reader = BufReader::with_capacity(capacity, &text[..]);
            let mut lines: Vec<Vec<u8>> = Vec::new();
            for_each_line(&mut reader, |line| -> io::Result<()> {
                lines.push(line.to_vec());
                Ok(())
            })
            .unwrap();
            assert_eq!(
                lines,
                [&b"first"[..], b"", b"second line", b"third without newline"],
                "capacity {capacity}"
            );
        }
        let mut empty = BufReader::new(&b""[..]);
        let mut count = 0;
        for_each_line(&mut empty, |_| -> io::Result<()> {
            count += 1;
            Ok(())
        })
        .unwrap();
        assert_eq!(count, 0);
    }

    fn gunzip(bytes: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        MultiGzDecoder::new(bytes).read_to_end(&mut out).unwrap();
        out
    }

    fn sample(len: usize) -> Vec<u8> {
        (0..len).map(|index| b"ACGT\n"[index % 5]).collect()
    }

    #[test]
    fn push_decimal_writes_any_u64() {
        let mut out = Vec::new();
        for value in [0, 7, 10, 4_294_967_296, u64::MAX] {
            out.clear();
            push_decimal(&mut out, value);
            assert_eq!(out, value.to_string().as_bytes());
        }
    }

    #[test]
    fn parallel_gzip_round_trips_across_blocks() {
        for len in [0, 1, WRITE_BLOCK - 1, WRITE_BLOCK, 3 * WRITE_BLOCK + 17] {
            let data = sample(len);
            let mut writer = ParallelGzWriter::new(Vec::new(), OUTPUT_LEVEL);
            for piece in data.chunks(4093) {
                writer.write_all(piece).unwrap();
            }
            let compressed = writer.finish().unwrap();
            assert_eq!(gunzip(&compressed), data, "length {len}");
        }
    }

    /// Split a BGZF stream into its blocks, checking each block's header,
    /// recorded size and limits; returns the uncompressed size of each.
    fn bgzf_blocks(mut stream: &[u8]) -> Vec<usize> {
        let mut sizes = Vec::new();
        while !stream.is_empty() {
            assert_eq!(&stream[..16], &BGZF_HEADER[..16], "BGZF header");
            let size = usize::from(u16::from_le_bytes([stream[16], stream[17]])) + 1;
            assert!(size <= BGZF_MAX_BLOCK && size <= stream.len());
            let block = &stream[..size];
            let data = u32::from_le_bytes(block[size - 4..].try_into().unwrap()) as usize;
            assert!(data <= BGZF_BLOCK_DATA);
            sizes.push(data);
            stream = &stream[size..];
        }
        sizes
    }

    #[test]
    fn parallel_gzip_writes_bgzf_blocks() {
        // Compressible text, and bytes that deflate cannot shrink.
        let mut state = 1_u64;
        let noise: Vec<u8> = (0..WRITE_BLOCK + 70_000)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                (state >> 56) as u8
            })
            .collect();
        for data in [sample(0), sample(3 * WRITE_BLOCK + 17), noise] {
            let mut writer = ParallelGzWriter::new(Vec::new(), OUTPUT_LEVEL);
            writer.write_all(&data).unwrap();
            let compressed = writer.finish().unwrap();
            assert!(compressed.ends_with(&BGZF_EOF));
            let sizes = bgzf_blocks(&compressed);
            assert_eq!(sizes.last(), Some(&0), "ends with the EOF block");
            assert_eq!(sizes.iter().sum::<usize>(), data.len());
            assert_eq!(gunzip(&compressed), data);
        }
    }

    #[test]
    fn parallel_gzip_output_is_deterministic() {
        let data = sample(2 * WRITE_BLOCK + 5);
        let run = || {
            let mut writer = ParallelGzWriter::new(Vec::new(), OUTPUT_LEVEL);
            writer.write_all(&data).unwrap();
            writer.finish().unwrap()
        };
        assert_eq!(run(), run());
    }

    #[test]
    fn parallel_gzip_from_a_busy_rayon_worker_does_not_stall() {
        // A writer on the only worker of a pool waits for its jobs (at the
        // latest in `finish`). Were the jobs queued on that pool, they could
        // never run; on the compression pool they do, and the output is
        // unchanged.
        let data = sample(3 * WRITE_BLOCK + 9);
        let expected = {
            let mut writer = ParallelGzWriter::new(Vec::new(), OUTPUT_LEVEL);
            writer.write_all(&data).unwrap();
            writer.finish().unwrap()
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        let compressed = pool.install(|| {
            let (compressed, ()) = rayon::join(
                || {
                    let mut writer = ParallelGzWriter::new(Vec::new(), OUTPUT_LEVEL);
                    writer.write_all(&data).unwrap();
                    writer.finish().unwrap()
                },
                || (),
            );
            compressed
        });
        assert_eq!(compressed, expected);
        assert_eq!(gunzip(&compressed), data);
    }

    #[test]
    fn threaded_reader_matches_source() {
        let data = sample(3 * READ_CHUNK + 11);
        let mut reader = ThreadedReader::spawn(io::Cursor::new(data.clone())).unwrap();
        let mut lines = Vec::new();
        let mut line = Vec::new();
        while reader.read_until(b'\n', &mut line).unwrap() > 0 {
            lines.extend_from_slice(&line);
            line.clear();
        }
        assert_eq!(lines, data);
    }

    #[test]
    fn threaded_reader_reports_source_errors() {
        struct Failing;
        impl Read for Failing {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                Err(io::Error::other("boom"))
            }
        }
        let mut reader = ThreadedReader::spawn(Failing).unwrap();
        let mut out = Vec::new();
        let error = reader.read_to_end(&mut out).unwrap_err();
        assert_eq!(error.to_string(), "boom");
    }

    fn bgzf(data: &[u8]) -> Vec<u8> {
        let mut writer = ParallelGzWriter::new(Vec::new(), OUTPUT_LEVEL);
        writer.write_all(data).unwrap();
        writer.finish().unwrap()
    }

    fn read_all(bytes: Vec<u8>) -> io::Result<Vec<u8>> {
        let mut reader = wrap_reader(BufReader::new(io::Cursor::new(bytes)), false)?;
        let mut out = Vec::new();
        reader.read_to_end(&mut out)?;
        Ok(out)
    }

    #[test]
    fn reads_bgzf_in_parallel() {
        // Enough blocks for several batches.
        let data = sample(40 * WRITE_BLOCK + 5);
        let compressed = bgzf(&data);
        assert!(is_bgzf_header(&compressed));
        assert_eq!(read_all(compressed).unwrap(), data);
        assert_eq!(read_all(bgzf(b"")).unwrap(), b"");
    }

    #[test]
    fn reads_plain_gzip_after_bgzf_blocks() {
        let first = sample(3 * WRITE_BLOCK);
        let second = b"after the BGZF blocks\n".repeat(1000);
        let mut stream = bgzf(&first);
        let mut plain = flate2::write::GzEncoder::new(Vec::new(), Compression::default());
        plain.write_all(&second).unwrap();
        stream.extend(plain.finish().unwrap());
        stream.extend(bgzf(b"and BGZF again\n"));
        let mut expected = first;
        expected.extend(&second);
        expected.extend(b"and BGZF again\n");
        assert_eq!(read_all(stream).unwrap(), expected);
    }

    #[test]
    fn rejects_corrupt_or_truncated_bgzf() {
        let data = sample(2 * WRITE_BLOCK);
        let compressed = bgzf(&data);
        let mut corrupt = compressed.clone();
        // The CRC-32 of the first block.
        let first = usize::from(u16::from_le_bytes([corrupt[16], corrupt[17]])) + 1;
        corrupt[first - 8] ^= 1;
        let error = read_all(corrupt).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        let truncated = compressed[..compressed.len() / 2].to_vec();
        assert!(read_all(truncated).is_err());
    }

    #[test]
    fn line_chunks_end_at_line_ends() {
        let data = b"a\nbb\nccc\ndddd\ne";
        for parts in 1..8 {
            let chunks = line_chunks(data, parts);
            assert_eq!(chunks.concat(), data);
            for chunk in &chunks[..chunks.len() - 1] {
                assert_eq!(chunk.last(), Some(&b'\n'));
            }
        }
    }

    #[test]
    fn maps_line_chunks_in_order_across_block_ends() {
        let text = b"1\n22\n\n333\n4444\n55555\n6";
        for block_size in [1, 2, 3, 7, 64] {
            let mut pieces = Vec::new();
            map_line_chunks(
                &text[..],
                block_size,
                |chunks: Vec<&[u8]>| chunks.iter().map(|chunk| chunk.to_vec()).collect(),
                |block: Vec<Vec<u8>>| -> io::Result<()> {
                    pieces.extend(block);
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(pieces.concat(), text, "block size {block_size}");
            for piece in &pieces[..pieces.len() - 1] {
                assert_eq!(piece.last(), Some(&b'\n'), "block size {block_size}");
            }
        }
    }

    #[test]
    fn folds_the_lines_of_a_file_once_each() {
        let mut text = Vec::new();
        for index in 0..(3 * FOLD_RANGE_SIZE as usize / 7) {
            text.extend_from_slice(format!("{}\n", index % 1000).as_bytes());
        }
        text.extend_from_slice(b"last line");
        let file = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(file.path(), &text).unwrap();
        let path = file.path().to_str().unwrap();
        let lines = fold_file_lines(
            path,
            Vec::new,
            |mut lines: Vec<Vec<u8>>, chunk| {
                lines.extend(chunk.split(|byte| *byte == b'\n').map(<[u8]>::to_vec));
                lines.retain(|line| !line.is_empty());
                lines
            },
            |mut left, right| {
                left.extend(right);
                left
            },
        )
        .unwrap()
        .unwrap();
        let mut expected: Vec<Vec<u8>> = text
            .split(|byte| *byte == b'\n')
            .map(<[u8]>::to_vec)
            .collect();
        let mut lines = lines;
        expected.sort();
        lines.sort();
        assert_eq!(lines, expected);
        assert!(fold_file_lines("-", || 0, |count, _| count, |a, b| a + b)
            .unwrap()
            .is_none());
    }
}
