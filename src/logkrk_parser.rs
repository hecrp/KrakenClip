use crate::hash::{FastMap, FastSet};
use memchr::memchr;
use std::collections::{HashMap, HashSet};
use std::error::Error;

use crate::io_util::{fold_file_lines, for_each_line, open_buf_reader};
use crate::read_ids::{ReadIdSet, MAX_ID_LEN};

const TAB_CHAR: u8 = b'\t';

#[derive(Debug)]
pub enum KrakenParseError {
    IoError(std::io::Error),
    Utf8Error(std::str::Utf8Error),
    MalformedLine(String),
}

impl std::fmt::Display for KrakenParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::IoError(e) => write!(f, "I/O error: {}", e),
            Self::Utf8Error(e) => write!(f, "UTF-8 decoding error: {}", e),
            Self::MalformedLine(s) => write!(f, "Malformed Kraken log line: {}", s),
        }
    }
}

impl Error for KrakenParseError {}

impl From<std::io::Error> for KrakenParseError {
    fn from(e: std::io::Error) -> Self {
        Self::IoError(e)
    }
}

impl From<std::str::Utf8Error> for KrakenParseError {
    fn from(e: std::str::Utf8Error) -> Self {
        Self::Utf8Error(e)
    }
}

type KrakenResult<T> = Result<T, KrakenParseError>;

/// Lightweight parse that only collects matching read IDs.
pub fn parse_kraken_output(
    kraken_output: &str,
    save_taxids: &HashSet<u32>,
) -> Result<ReadIdSet, Box<dyn Error>> {
    Ok(parse_kraken_log(kraken_output, save_taxids, None)?)
}

/// Parse a Kraken log and also count the matching reads per taxid.
pub fn parse_kraken_output_with_taxids(
    kraken_output: &str,
    save_taxids: &HashSet<u32>,
    taxid_counts: &mut HashMap<u32, u64>,
) -> KrakenResult<ReadIdSet> {
    parse_kraken_log(kraken_output, save_taxids, Some(taxid_counts))
}

/// Parse the taxid column of a Kraken2 classification log.
///
/// Accepts a plain taxid (`562`) and the `--use-names` form
/// (`Escherichia coli (taxid 562)`).
pub fn parse_log_taxid(field: &[u8]) -> Option<u32> {
    let field = field.trim_ascii();
    if let Some(taxid) = parse_digits(field) {
        return Some(taxid);
    }
    const MARKER: &[u8] = b"(taxid ";
    let start = field
        .windows(MARKER.len())
        .rposition(|window| window == MARKER)?
        + MARKER.len();
    let inner = field[start..].strip_suffix(b")")?;
    parse_digits(inner.trim_ascii())
}

fn parse_digits(bytes: &[u8]) -> Option<u32> {
    parse_u64(bytes).and_then(|value| u32::try_from(value).ok())
}

/// Aggregate direct counts per taxid from a Kraken classification log.
///
/// When `use_read_len` is true, uses field 4 lengths (`len` or `len1|len2`).
/// Otherwise each classified line contributes 1.
pub fn aggregate_taxid_counts(
    kraken_output: &str,
    use_read_len: bool,
) -> KrakenResult<HashMap<u32, u64>> {
    let count_lines = |mut counts: FastMap<u32, u64>, chunk: &[u8]| {
        for line in chunk.split(|byte| *byte == b'\n') {
            count_line(&mut counts, line, use_read_len);
        }
        counts
    };
    // A plain file is read and counted on all threads, a range each.
    if let Some(counts) =
        fold_file_lines(kraken_output, FastMap::default, count_lines, merge_counts)?
    {
        return Ok(counts.into_iter().collect());
    }
    // Compressed input or a pipe: the decoder is the bottleneck, and its
    // threads need the cores.
    let mut counts: FastMap<u32, u64> = FastMap::default();
    let mut reader = open_buf_reader(kraken_output)?;
    for_each_line(&mut reader, |line| -> KrakenResult<()> {
        count_line(&mut counts, line, use_read_len);
        Ok(())
    })?;
    Ok(counts.into_iter().collect())
}

/// Count one log line: one read, or its length with `use_read_len`.
#[inline]
fn count_line(counts: &mut FastMap<u32, u64>, line: &[u8], use_read_len: bool) {
    let Some([_, _, Some(taxid), length]) = leading_fields::<4>(line) else {
        return;
    };
    let Some(taxid) = parse_log_taxid(taxid) else {
        return;
    };
    let increment = match length {
        Some(length) if use_read_len => parse_read_length(length),
        _ => 1,
    };
    let count = counts.entry(taxid).or_insert(0_u64);
    *count = count.saturating_add(increment);
}

/// Sum two count maps, the smaller into the larger.
fn merge_counts(left: FastMap<u32, u64>, right: FastMap<u32, u64>) -> FastMap<u32, u64> {
    let (mut into, from) = if left.len() >= right.len() {
        (left, right)
    } else {
        (right, left)
    };
    for (taxid, increment) in from {
        let count = into.entry(taxid).or_insert(0_u64);
        *count = count.saturating_add(increment);
    }
    into
}

/// The first `N` tab-separated fields of a log line; the last one ends at
/// the next tab or the end of the line. Fields after the third are `None`
/// when the line has fewer; `None` overall when it has fewer than three.
fn leading_fields<const N: usize>(line: &[u8]) -> Option<[Option<&[u8]>; N]> {
    let mut fields = [None; N];
    let mut start = 0;
    for (index, field) in fields.iter_mut().enumerate() {
        if start > line.len() {
            break;
        }
        let rest = &line[start..];
        let end = memchr(TAB_CHAR, rest).unwrap_or(rest.len());
        *field = Some(&rest[..end]);
        start += end + 1;
        if index + 1 == N {
            break;
        }
    }
    fields[2]?;
    Some(fields)
}

/// Read length field: `len`, or `len1|len2` for pairs.
fn parse_read_length(field: &[u8]) -> u64 {
    match memchr(b'|', field) {
        Some(bar) => parse_u64(&field[..bar])
            .unwrap_or(0)
            .saturating_add(parse_u64(&field[bar + 1..]).unwrap_or(0)),
        None => parse_u64(field).unwrap_or(1).max(1),
    }
}

/// Plain decimal digits only, like `str::parse::<u64>` without a sign.
pub(crate) fn parse_u64(bytes: &[u8]) -> Option<u64> {
    if bytes.is_empty() {
        return None;
    }
    bytes.iter().try_fold(0_u64, |value, &byte| {
        let digit = byte.wrapping_sub(b'0');
        if digit > 9 {
            return None;
        }
        value.checked_mul(10)?.checked_add(u64::from(digit))
    })
}

fn parse_kraken_log(
    kraken_output: &str,
    save_taxids: &HashSet<u32>,
    taxid_counts: Option<&mut HashMap<u32, u64>>,
) -> KrakenResult<ReadIdSet> {
    let save_taxids: FastSet<u32> = save_taxids.iter().copied().collect();
    let mut matched: FastMap<u32, u64> = FastMap::default();
    let mut save_readids = ReadIdSet::with_capacity(1024, 32);
    let mut reader = open_buf_reader(kraken_output)?;
    for_each_line(&mut reader, |line| -> KrakenResult<()> {
        let Some([_, Some(readid), Some(taxid)]) = leading_fields::<3>(line) else {
            return Ok(());
        };
        let Some(taxid) = parse_log_taxid(taxid) else {
            return Ok(());
        };
        if !save_taxids.contains(&taxid) {
            return Ok(());
        }
        if readid.len() > MAX_ID_LEN {
            return Err(KrakenParseError::MalformedLine(format!(
                "read ID longer than {MAX_ID_LEN} bytes"
            )));
        }
        if save_readids.insert(readid) {
            *matched.entry(taxid).or_insert(0) += 1;
        }
        Ok(())
    })?;

    if let Some(counts) = taxid_counts {
        for (taxid, count) in matched {
            *counts.entry(taxid).or_insert(0) += count;
        }
    }
    Ok(save_readids)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    #[test]
    fn parses_plain_and_named_taxids() {
        assert_eq!(parse_log_taxid(b"562"), Some(562));
        assert_eq!(parse_log_taxid(b" 562 "), Some(562));
        assert_eq!(parse_log_taxid(b"Escherichia coli (taxid 562)"), Some(562));
        assert_eq!(parse_log_taxid(b"unclassified (taxid 0)"), Some(0));
        assert_eq!(
            parse_log_taxid(b"Weird (taxid 1) name (taxid 42)"),
            Some(42)
        );
        assert_eq!(parse_log_taxid(b"Escherichia coli"), None);
        assert_eq!(parse_log_taxid(b"name (taxid abc)"), None);
        assert_eq!(parse_log_taxid(b""), None);
        assert_eq!(parse_log_taxid(b"+5"), None);
        assert_eq!(parse_log_taxid(b"4294967296"), None);
    }

    #[test]
    fn splits_leading_log_fields() {
        let line = b"C\tr1\t562\t150|148\t562:3 0:2";
        assert_eq!(
            leading_fields::<4>(line),
            Some([Some(&b"C"[..]), Some(b"r1"), Some(b"562"), Some(b"150|148")])
        );
        assert_eq!(
            leading_fields::<4>(b"C\tr1\t562"),
            Some([Some(&b"C"[..]), Some(b"r1"), Some(b"562"), None])
        );
        assert_eq!(
            leading_fields::<4>(b"C\tr1\t562\t"),
            Some([Some(&b"C"[..]), Some(b"r1"), Some(b"562"), Some(b"")])
        );
        assert_eq!(leading_fields::<4>(b"C\tr1"), None);
        assert_eq!(leading_fields::<3>(b""), None);
    }

    #[test]
    fn parses_read_lengths() {
        assert_eq!(parse_read_length(b"150"), 150);
        assert_eq!(parse_read_length(b"150|148"), 298);
        assert_eq!(parse_read_length(b"0"), 1);
        assert_eq!(parse_read_length(b"x"), 1);
        assert_eq!(parse_read_length(b"x|20"), 20);
    }

    #[test]
    fn use_names_logs_are_selected_and_aggregated() {
        let mut log = NamedTempFile::new().unwrap();
        write!(
            log,
            "C\tr1\tSpecies alpha (taxid 3)\t4\t3:4\nC\tr2\tSpecies beta (taxid 4)\t4\t4:4\nU\tr3\tunclassified (taxid 0)\t4\t0:4\n"
        )
        .unwrap();
        let path = log.path().to_str().unwrap();

        let mut per_taxid = HashMap::new();
        let ids =
            parse_kraken_output_with_taxids(path, &HashSet::from([3]), &mut per_taxid).unwrap();
        assert_eq!(ids.len(), 1);
        assert!(ids.contains(b"r1"));
        assert_eq!(per_taxid, HashMap::from([(3, 1)]));

        let counts = aggregate_taxid_counts(path, false).unwrap();
        assert_eq!(counts, HashMap::from([(3, 1), (4, 1), (0, 1)]));
    }
}
