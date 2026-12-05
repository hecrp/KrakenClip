use std::error::Error;
use std::io::{self, BufRead, Write};

use crate::io_util::{open_buf_reader, open_buf_writer};
use crate::read_ids::ReadIdSet;

/// Counters collected while streaming sequence files.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct ProcessStats {
    pub total_sequences: usize,
    pub written_sequences: usize,
}

/// Process one or more sequence files and extract matching read IDs.
///
/// Multiple inputs are streamed sequentially into a single output to avoid
/// materializing each file in memory. Gzip inputs/outputs are supported when
/// paths end with `.gz` or the input starts with gzip magic bytes.
///
/// When `max_records` is set, processing stops as soon as that many records
/// have been written, so the output holds the first N selected records in
/// input order.
pub fn process_sequence_files(
    input_files: &[String],
    save_readids: &ReadIdSet,
    output_file: &str,
    exclude: bool,
    max_records: Option<usize>,
) -> Result<ProcessStats, Box<dyn Error + Send + Sync>> {
    let mut writer = open_buf_writer(output_file)?;
    let mut stats = ProcessStats::default();

    for input_file in input_files {
        let remaining = max_records.map(|max| max.saturating_sub(stats.written_sequences));
        if remaining == Some(0) {
            break;
        }
        let file_stats =
            process_sequence_file(input_file, save_readids, exclude, remaining, &mut writer)?;
        stats.total_sequences += file_stats.total_sequences;
        stats.written_sequences += file_stats.written_sequences;
    }

    writer.finish()?;
    Ok(stats)
}

/// Extract paired-end reads, writing mates to separate outputs.
///
/// Mates are read in lockstep and their IDs must agree (ignoring `/1` and
/// `/2` suffixes); a mismatch means the files are out of sync and is an error.
/// `max_records` limits the number of written pairs.
pub fn process_paired_sequence_files(
    input_r1: &str,
    input_r2: &str,
    save_readids: &ReadIdSet,
    output_r1: &str,
    output_r2: &str,
    exclude: bool,
    max_records: Option<usize>,
) -> Result<ProcessStats, Box<dyn Error + Send + Sync>> {
    let mut writer_r1 = open_buf_writer(output_r1)?;
    let mut writer_r2 = open_buf_writer(output_r2)?;
    let mut reader_r1 = RecordReader::new(open_buf_reader(input_r1)?, input_r1);
    let mut reader_r2 = RecordReader::new(open_buf_reader(input_r2)?, input_r2);
    let mut stats = ProcessStats::default();

    loop {
        if max_records.is_some_and(|max| stats.written_sequences >= max) {
            break;
        }
        if !reader_r1.next_record()? {
            break;
        }
        if !reader_r2.next_record()? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("paired file '{input_r2}' ended before '{input_r1}'"),
            )
            .into());
        }

        stats.total_sequences += 1;
        let id = reader_r1.id();
        let mate_id = reader_r2.id();
        if mate_base(id) != mate_base(mate_id) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "paired files are out of sync: record {} is '{}' in '{input_r1}' but '{}' in '{input_r2}'",
                    stats.total_sequences,
                    String::from_utf8_lossy(id),
                    String::from_utf8_lossy(mate_id),
                ),
            )
            .into());
        }
        if is_selected(save_readids, id) != exclude {
            writer_r1.write_all(reader_r1.record())?;
            writer_r2.write_all(reader_r2.record())?;
            stats.written_sequences += 1;
        }
    }

    let stopped_early = max_records.is_some_and(|max| stats.written_sequences >= max);
    if !stopped_early && reader_r2.next_record()? {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("paired file '{input_r2}' has more records than '{input_r1}'"),
        )
        .into());
    }

    writer_r1.finish()?;
    writer_r2.finish()?;
    Ok(stats)
}

fn process_sequence_file<W: Write>(
    input_file: &str,
    save_readids: &ReadIdSet,
    exclude: bool,
    max_records: Option<usize>,
    writer: &mut W,
) -> io::Result<ProcessStats> {
    let mut reader = RecordReader::new(open_buf_reader(input_file)?, input_file);
    let mut stats = ProcessStats::default();

    while reader.next_record()? {
        stats.total_sequences += 1;
        if is_selected(save_readids, reader.id()) != exclude {
            writer.write_all(reader.record())?;
            stats.written_sequences += 1;
            if max_records.is_some_and(|max| stats.written_sequences >= max) {
                break;
            }
        }
    }

    Ok(stats)
}

/// Streaming FASTA/FASTQ reader that reuses its buffers across records, so
/// steady-state reading does no allocation. Each record is kept verbatim
/// (header line included) so it can be written back unchanged.
struct RecordReader<'a, R: BufRead> {
    reader: R,
    path: &'a str,
    /// Current record, header line first.
    record: Vec<u8>,
    /// End of the read ID within `record`.
    id_end: usize,
    /// FASTA header already read while scanning the previous record.
    lookahead: Vec<u8>,
}

impl<'a, R: BufRead> RecordReader<'a, R> {
    fn new(reader: R, path: &'a str) -> Self {
        Self {
            reader,
            path,
            record: Vec::with_capacity(1024),
            id_end: 1,
            lookahead: Vec::new(),
        }
    }

    /// Read ID as Kraken2 records it (header text after the marker, up to the
    /// first whitespace).
    #[inline]
    fn id(&self) -> &[u8] {
        &self.record[1..self.id_end]
    }

    #[inline]
    fn record(&self) -> &[u8] {
        &self.record
    }

    /// Advance to the next record; `false` at end of input.
    fn next_record(&mut self) -> io::Result<bool> {
        self.record.clear();
        if self.lookahead.is_empty() {
            loop {
                self.record.clear();
                if self.reader.read_until(b'\n', &mut self.record)? == 0 {
                    return Ok(false);
                }
                if !self.record.iter().all(u8::is_ascii_whitespace) {
                    break;
                }
            }
        } else {
            std::mem::swap(&mut self.record, &mut self.lookahead);
        }

        let marker = self.record[0];
        if marker != b'>' && marker != b'@' {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected FASTA/FASTQ header in '{}'", self.path),
            ));
        }
        self.id_end = 1 + id_len(&self.record[1..]);

        if marker == b'@' {
            for line_number in 2..=4 {
                if self.reader.read_until(b'\n', &mut self.record)? == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        format!(
                            "truncated FASTQ record '{}' at line {line_number}",
                            String::from_utf8_lossy(self.id())
                        ),
                    ));
                }
            }
        } else {
            loop {
                let start = self.record.len();
                if self.reader.read_until(b'\n', &mut self.record)? == 0 {
                    break;
                }
                if self.record[start] == b'>' {
                    self.lookahead.clear();
                    self.lookahead.extend_from_slice(&self.record[start..]);
                    self.record.truncate(start);
                    break;
                }
            }
        }
        Ok(true)
    }
}

#[inline]
fn id_len(payload: &[u8]) -> usize {
    payload
        .iter()
        .position(u8::is_ascii_whitespace)
        .unwrap_or(payload.len())
}

/// Read ID of a header line: the text after the `>`/`@` marker, up to the
/// first whitespace character.
#[cfg(test)]
fn parse_id(line: &[u8]) -> &[u8] {
    let payload = line.get(1..).unwrap_or_default();
    &payload[..id_len(payload)]
}

/// Strip a trailing mate suffix (`/1` or `/2`), as Kraken2 does for pairs.
#[inline]
fn strip_mate_suffix(id: &[u8]) -> Option<&[u8]> {
    id.strip_suffix(b"/1").or_else(|| id.strip_suffix(b"/2"))
}

#[inline]
fn mate_base(id: &[u8]) -> &[u8] {
    strip_mate_suffix(id).unwrap_or(id)
}

/// A record is selected when its ID, or its ID without the mate suffix,
/// appears in the Kraken log (KrakenTools checks both forms as well).
#[inline]
fn is_selected(save_readids: &ReadIdSet, id: &[u8]) -> bool {
    save_readids.contains(id)
        || strip_mate_suffix(id).is_some_and(|base| save_readids.contains(base))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_id_stops_at_first_whitespace() {
        assert_eq!(parse_id(b"@read1/1\n"), b"read1/1");
        assert_eq!(parse_id(b">read2 description\n"), b"read2");
        assert_eq!(parse_id(b"@read3\tdescription\r\n"), b"read3");
        assert_eq!(parse_id(b"@m64011/123/ccs\n"), b"m64011/123/ccs");
        assert_eq!(parse_id(b"@\n"), b"");
        assert_eq!(parse_id(b""), b"");
    }

    #[test]
    fn selection_accepts_ids_with_or_without_mate_suffix() {
        let ids: ReadIdSet = ["read1", "m64011/123/ccs"].into_iter().collect();
        assert!(is_selected(&ids, b"read1"));
        assert!(is_selected(&ids, b"read1/1"));
        assert!(is_selected(&ids, b"read1/2"));
        assert!(is_selected(&ids, b"m64011/123/ccs"));
        assert!(!is_selected(&ids, b"m64011"));
        assert!(!is_selected(&ids, b"read1/3"));
    }

    fn read_all(input: &[u8]) -> io::Result<Vec<(Vec<u8>, Vec<u8>)>> {
        let mut reader = RecordReader::new(input, "test");
        let mut records = Vec::new();
        while reader.next_record()? {
            records.push((reader.id().to_vec(), reader.record().to_vec()));
        }
        Ok(records)
    }

    #[test]
    fn reads_multiline_fasta_verbatim() {
        let input = b">r1 desc\nACGT\nAC\n\n>r2\nGG\n>r3";
        let records = read_all(input).unwrap();
        assert_eq!(
            records,
            vec![
                (b"r1".to_vec(), b">r1 desc\nACGT\nAC\n\n".to_vec()),
                (b"r2".to_vec(), b">r2\nGG\n".to_vec()),
                (b"r3".to_vec(), b">r3".to_vec()),
            ]
        );
    }

    #[test]
    fn reads_fastq_and_skips_blank_lines_between_records() {
        let input = b"@a/1 x\nAC\n+\nII\n\n@b\nGT\n+\nII";
        let records = read_all(input).unwrap();
        assert_eq!(
            records,
            vec![
                (b"a/1".to_vec(), b"@a/1 x\nAC\n+\nII\n".to_vec()),
                (b"b".to_vec(), b"@b\nGT\n+\nII".to_vec()),
            ]
        );
    }

    #[test]
    fn rejects_truncated_fastq_and_non_sequence_input() {
        let error = read_all(b"@a\nAC\n+\n").unwrap_err();
        assert!(error.to_string().contains("truncated FASTQ record 'a'"));
        assert!(read_all(b"not a header\n").is_err());
    }
}
