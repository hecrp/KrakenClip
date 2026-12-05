use foldhash::fast::RandomState;
use memchr::memchr;
use std::collections::{HashMap, HashSet};
use std::error::Error;
use std::io::BufRead;

use crate::io_util::open_buf_reader;
use crate::read_ids::{ReadIdSet, MAX_ID_LEN};

const BUFFER_SIZE: usize = 4 * 1024;
const TAB_CHAR: u8 = b'\t';
const LF_CHAR: u8 = b'\n';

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

/// Per-line lookups use foldhash: these keys are small integers from local
/// files, so SipHash's DoS resistance only costs time here.
type FastSet<T> = HashSet<T, RandomState>;
type FastMap<K, V> = HashMap<K, V, RandomState>;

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
    let mut counts = FastMap::default();
    let mut reader = open_buf_reader(kraken_output)?;
    let mut buffer = Vec::with_capacity(BUFFER_SIZE);
    let mut tab_positions = Vec::with_capacity(5);

    loop {
        buffer.clear();
        tab_positions.clear();
        let bytes_read = reader.read_until(LF_CHAR, &mut buffer)?;
        if bytes_read == 0 {
            break;
        }
        if buffer.last() == Some(&LF_CHAR) {
            buffer.pop();
        }

        let mut pos = 0;
        while let Some(offset) = memchr(TAB_CHAR, &buffer[pos..]) {
            tab_positions.push(pos + offset);
            pos += offset + 1;
            if tab_positions.len() >= 4 {
                break;
            }
        }
        if tab_positions.len() < 2 {
            continue;
        }

        let taxid_start = tab_positions[1] + 1;
        let taxid_end = if tab_positions.len() > 2 {
            tab_positions[2]
        } else {
            buffer.len()
        };
        let Some(taxid) = parse_log_taxid(&buffer[taxid_start..taxid_end]) else {
            continue;
        };

        let increment = if use_read_len && tab_positions.len() >= 3 {
            let len_start = tab_positions[2] + 1;
            let len_end = if tab_positions.len() > 3 {
                tab_positions[3]
            } else {
                buffer.len()
            };
            parse_read_length(&buffer[len_start..len_end])
        } else {
            1
        };

        let count = counts.entry(taxid).or_insert(0_u64);
        *count = count.saturating_add(increment);
    }

    Ok(counts.into_iter().collect())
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
fn parse_u64(bytes: &[u8]) -> Option<u64> {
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
    let mut buffer = Vec::with_capacity(BUFFER_SIZE);
    let mut tab_positions = Vec::with_capacity(4);

    loop {
        buffer.clear();
        tab_positions.clear();

        let bytes_read = reader.read_until(LF_CHAR, &mut buffer)?;
        if bytes_read == 0 {
            break;
        }

        if buffer.last() == Some(&LF_CHAR) {
            buffer.pop();
        }

        let mut pos = 0;
        while let Some(offset) = memchr(TAB_CHAR, &buffer[pos..]) {
            let absolute_pos = pos + offset;
            tab_positions.push(absolute_pos);
            pos = absolute_pos + 1;
            if tab_positions.len() >= 3 {
                break;
            }
        }

        if tab_positions.len() < 2 {
            continue;
        }

        let taxid_start = tab_positions[1] + 1;
        let taxid_end = if tab_positions.len() > 2 {
            tab_positions[2]
        } else {
            buffer.len()
        };

        let Some(taxid) = parse_log_taxid(&buffer[taxid_start..taxid_end]) else {
            continue;
        };

        if !save_taxids.contains(&taxid) {
            continue;
        }

        let readid_start = tab_positions[0] + 1;
        let readid_end = tab_positions[1];
        let readid = &buffer[readid_start..readid_end];
        if readid.len() > MAX_ID_LEN {
            return Err(KrakenParseError::MalformedLine(format!(
                "read ID longer than {MAX_ID_LEN} bytes"
            )));
        }

        if save_readids.insert(readid) {
            *matched.entry(taxid).or_insert(0) += 1;
        }
    }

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
