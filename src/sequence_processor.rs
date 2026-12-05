use std::collections::HashSet;
use std::error::Error;
use std::io::{self, BufRead, Write};

use crate::io_util::{open_buf_reader, open_buf_writer};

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
    save_readids: &HashSet<String>,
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

    writer.flush()?;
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
    save_readids: &HashSet<String>,
    output_r1: &str,
    output_r2: &str,
    exclude: bool,
    max_records: Option<usize>,
) -> Result<ProcessStats, Box<dyn Error + Send + Sync>> {
    let mut writer_r1 = open_buf_writer(output_r1)?;
    let mut writer_r2 = open_buf_writer(output_r2)?;
    let mut reader_r1 = open_buf_reader(input_r1)?;
    let mut reader_r2 = open_buf_reader(input_r2)?;

    let mut pending_r1: Option<Vec<u8>> = None;
    let mut pending_r2: Option<Vec<u8>> = None;
    let mut stats = ProcessStats::default();

    loop {
        if max_records.is_some_and(|max| stats.written_sequences >= max) {
            break;
        }
        let Some(record_r1) = read_next_record(&mut reader_r1, &mut pending_r1, input_r1)? else {
            break;
        };
        let Some(record_r2) = read_next_record(&mut reader_r2, &mut pending_r2, input_r2)? else {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("paired file '{input_r2}' ended before '{input_r1}'"),
            )
            .into());
        };

        stats.total_sequences += 1;
        let id = parse_id(&record_r1.header);
        let mate_id = parse_id(&record_r2.header);
        if mate_base(id) != mate_base(mate_id) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "paired files are out of sync: record {} is '{id}' in '{input_r1}' but '{mate_id}' in '{input_r2}'",
                    stats.total_sequences
                ),
            )
            .into());
        }
        let should_write = is_selected(save_readids, id) != exclude;
        if should_write {
            writer_r1.write_all(&record_r1.bytes)?;
            writer_r2.write_all(&record_r2.bytes)?;
            stats.written_sequences += 1;
        }
    }

    let stopped_early = max_records.is_some_and(|max| stats.written_sequences >= max);
    if !stopped_early && read_next_record(&mut reader_r2, &mut pending_r2, input_r2)?.is_some() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("paired file '{input_r2}' has more records than '{input_r1}'"),
        )
        .into());
    }

    writer_r1.flush()?;
    writer_r2.flush()?;
    Ok(stats)
}

struct SequenceRecord {
    header: Vec<u8>,
    bytes: Vec<u8>,
}

fn process_sequence_file<W: Write>(
    input_file: &str,
    save_readids: &HashSet<String>,
    exclude: bool,
    max_records: Option<usize>,
    writer: &mut W,
) -> io::Result<ProcessStats> {
    let mut reader = open_buf_reader(input_file)?;
    let mut pending_header: Option<Vec<u8>> = None;
    let mut stats = ProcessStats::default();

    while let Some(record) = read_next_record(&mut reader, &mut pending_header, input_file)? {
        stats.total_sequences += 1;
        let id = parse_id(&record.header);
        let should_write = is_selected(save_readids, id) != exclude;
        if should_write {
            writer.write_all(&record.bytes)?;
            stats.written_sequences += 1;
            if max_records.is_some_and(|max| stats.written_sequences >= max) {
                break;
            }
        }
    }

    Ok(stats)
}

fn read_next_record(
    reader: &mut dyn BufRead,
    pending_header: &mut Option<Vec<u8>>,
    input_file: &str,
) -> io::Result<Option<SequenceRecord>> {
    let header = if let Some(header) = pending_header.take() {
        header
    } else {
        let mut line = Vec::new();
        loop {
            line.clear();
            if reader.read_until(b'\n', &mut line)? == 0 {
                return Ok(None);
            }
            if !line.iter().all(u8::is_ascii_whitespace) {
                break;
            }
        }
        line
    };

    let marker = header
        .first()
        .copied()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "empty sequence header"))?;
    if marker != b'>' && marker != b'@' {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("expected FASTA/FASTQ header in '{input_file}'"),
        ));
    }

    let id = parse_id(&header).to_string();
    let mut record = header.clone();

    if marker == b'@' {
        for line_number in 2..=4 {
            let mut line = Vec::new();
            if reader.read_until(b'\n', &mut line)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("truncated FASTQ record '{id}' at line {line_number}"),
                ));
            }
            record.extend_from_slice(&line);
        }
    } else {
        loop {
            let mut line = Vec::new();
            if reader.read_until(b'\n', &mut line)? == 0 {
                break;
            }
            if line.first() == Some(&b'>') {
                *pending_header = Some(line);
                break;
            }
            record.extend_from_slice(&line);
        }
    }

    Ok(Some(SequenceRecord {
        header,
        bytes: record,
    }))
}

/// Read ID as Kraken2 records it: the header text after the `>`/`@` marker,
/// up to the first whitespace character.
fn parse_id(line: &[u8]) -> &str {
    let payload = line.get(1..).unwrap_or_default();
    let end = payload
        .iter()
        .position(u8::is_ascii_whitespace)
        .unwrap_or(payload.len());
    std::str::from_utf8(&payload[..end]).unwrap_or("")
}

/// Strip a trailing mate suffix (`/1` or `/2`), as Kraken2 does for pairs.
fn strip_mate_suffix(id: &str) -> Option<&str> {
    id.strip_suffix("/1").or_else(|| id.strip_suffix("/2"))
}

fn mate_base(id: &str) -> &str {
    strip_mate_suffix(id).unwrap_or(id)
}

/// A record is selected when its ID, or its ID without the mate suffix,
/// appears in the Kraken log (KrakenTools checks both forms as well).
fn is_selected(save_readids: &HashSet<String>, id: &str) -> bool {
    save_readids.contains(id)
        || strip_mate_suffix(id).is_some_and(|base| save_readids.contains(base))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_id_stops_at_first_whitespace() {
        assert_eq!(parse_id(b"@read1/1\n"), "read1/1");
        assert_eq!(parse_id(b">read2 description\n"), "read2");
        assert_eq!(parse_id(b"@read3\tdescription\r\n"), "read3");
        assert_eq!(parse_id(b"@m64011/123/ccs\n"), "m64011/123/ccs");
        assert_eq!(parse_id(b"@\n"), "");
        assert_eq!(parse_id(b""), "");
    }

    #[test]
    fn selection_accepts_ids_with_or_without_mate_suffix() {
        let ids = HashSet::from(["read1".to_string(), "m64011/123/ccs".to_string()]);
        assert!(is_selected(&ids, "read1"));
        assert!(is_selected(&ids, "read1/1"));
        assert!(is_selected(&ids, "read1/2"));
        assert!(is_selected(&ids, "m64011/123/ccs"));
        assert!(!is_selected(&ids, "m64011"));
        assert!(!is_selected(&ids, "read1/3"));
    }
}
