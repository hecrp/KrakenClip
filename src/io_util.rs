//! File opening helpers with transparent gzip support.
//!
//! The path `-` means standard input (readers) or standard output (writers),
//! so commands can sit in Unix pipelines. Gzip input is detected from its
//! magic bytes, so piped gzip works too.
//!
//! Gzip work runs off the calling thread:
//! - reading: a background thread decompresses into chunks, so inflating
//!   overlaps with parsing;
//! - writing: output is cut into fixed-size blocks, each compressed as an
//!   independent gzip member on the rayon pool, and the members are written
//!   in order. Concatenated members are a valid gzip stream (RFC 1952), read
//!   by `gzip -d`, zlib, htslib, Python's `gzip` and every multi-member
//!   decoder; this is the layout bgzip and `pigz --independent` use.

use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::mpsc::{self, Receiver, SyncSender, TryRecvError};

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;

const BUFFER_SIZE: usize = 1024 * 1024;
/// Decompressed chunk handed from the reader thread to the parser.
const READ_CHUNK: usize = 1024 * 1024;
/// Chunks the reader thread may run ahead of the parser.
const READ_AHEAD: usize = 4;
/// Uncompressed bytes per gzip member when writing.
const WRITE_BLOCK: usize = 1024 * 1024;
/// Upper bound on blocks queued or being compressed at once.
const MAX_BLOCKS_IN_FLIGHT: usize = 64;
const OUTPUT_LEVEL: Compression = Compression::fast();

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
    let gzip = gzip_name || reader.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    if gzip {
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
    pub fn spawn<R: Read + Send + 'static>(mut source: R) -> io::Result<Self> {
        let (chunk_tx, chunks) = mpsc::sync_channel::<io::Result<Vec<u8>>>(READ_AHEAD);
        let (recycle, recycled) = mpsc::sync_channel::<Vec<u8>>(READ_AHEAD + 2);
        std::thread::Builder::new()
            .name("krakenclip-reader".into())
            .spawn(move || loop {
                let mut chunk = recycled
                    .try_recv()
                    .unwrap_or_else(|_| Vec::with_capacity(READ_CHUNK));
                chunk.clear();
                match (&mut source)
                    .take(READ_CHUNK as u64)
                    .read_to_end(&mut chunk)
                {
                    Ok(0) => break,
                    Ok(_) => {
                        if chunk_tx.send(Ok(chunk)).is_err() {
                            break;
                        }
                    }
                    Err(error) => {
                        let _ = chunk_tx.send(Err(error));
                        break;
                    }
                }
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

/// Gzip writer that compresses fixed-size blocks in parallel and writes
/// them, in order, as consecutive gzip members.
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
    /// Whether any gzip member has been written yet.
    wrote_member: bool,
}

impl<W: Write> ParallelGzWriter<W> {
    pub fn new(inner: W, level: Compression) -> Self {
        let max_pending = (rayon::current_num_threads() * 2).clamp(2, MAX_BLOCKS_IN_FLIGHT);
        Self {
            inner: Some(inner),
            level,
            block: Vec::with_capacity(WRITE_BLOCK),
            pending: VecDeque::new(),
            max_pending,
            spare: Vec::new(),
            wrote_member: false,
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

    /// Write everything; an empty stream still gets one (empty) member, as
    /// an empty file is not valid gzip.
    fn close(&mut self) -> io::Result<()> {
        self.finish_blocks()?;
        if !self.wrote_member {
            let (compressed, _) = compress_member(Vec::new(), self.level)?;
            self.write_member(&compressed)?;
        }
        Ok(())
    }

    fn write_member(&mut self, compressed: &[u8]) -> io::Result<()> {
        self.sink().write_all(compressed)?;
        self.wrote_member = true;
        Ok(())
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

        if rayon::current_thread_index().is_some() {
            // Already on a rayon worker: compressing inline avoids blocking
            // a worker on jobs queued behind it.
            let (compressed, data) = compress_member(data, level)?;
            self.write_member(&compressed)?;
            self.recycle(data);
            return Ok(());
        }

        let (result_tx, result_rx) = mpsc::sync_channel(1);
        rayon::spawn(move || {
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

fn compress_member(data: Vec<u8>, level: Compression) -> CompressedBlock {
    let mut encoder = GzEncoder::new(Vec::with_capacity(data.len() / 3 + 64), level);
    encoder.write_all(&data)?;
    let compressed = encoder.finish()?;
    Ok((compressed, data))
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
}
