use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};

use serde::ser::{SerializeTuple, Serializer};
use serde::Serialize;

use crate::abundance_matrix::{AbundanceMatrix, MatrixRow};

const BUFFER_SIZE: usize = 256 * 1024;

#[derive(Debug)]
pub enum BiomError {
    IoError(std::io::Error),
    JsonError(serde_json::Error),
}

impl std::fmt::Display for BiomError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::IoError(error) => write!(f, "I/O error: {error}"),
            Self::JsonError(error) => write!(f, "JSON error: {error}"),
        }
    }
}

impl Error for BiomError {}

impl From<std::io::Error> for BiomError {
    fn from(error: std::io::Error) -> Self {
        Self::IoError(error)
    }
}

impl From<serde_json::Error> for BiomError {
    fn from(error: serde_json::Error) -> Self {
        Self::JsonError(error)
    }
}

pub type BiomResult<T> = Result<T, BiomError>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BiomMatrixType {
    Dense,
    Sparse,
}

/// BIOM 1.0 (JSON) view of an abundance matrix. Borrows the matrix and
/// streams the document straight to the file, without building a JSON tree.
pub struct BiomTable<'a> {
    rows: &'a [MatrixRow],
    column_ids: &'a [String],
    pub date: String,
    pub matrix_type: BiomMatrixType,
}

impl<'a> BiomTable<'a> {
    pub fn from_abundance_matrix(matrix: &'a AbundanceMatrix, matrix_type: BiomMatrixType) -> Self {
        Self {
            rows: matrix.rows(),
            column_ids: matrix.sample_names(),
            date: local_rfc3339_now(),
            matrix_type,
        }
    }

    pub fn write_json(&self, output_file: &str) -> BiomResult<()> {
        let file = File::create(output_file)?;
        let mut writer = BufWriter::with_capacity(BUFFER_SIZE, file);
        serde_json::to_writer(&mut writer, &self.document())?;
        writer.flush()?;
        Ok(())
    }

    fn document(&self) -> BiomDocument<'_> {
        BiomDocument {
            columns: Columns(self.column_ids),
            data: Data {
                rows: self.rows,
                matrix_type: self.matrix_type,
            },
            date: &self.date,
            format: "Biological Observation Matrix 1.0.0",
            format_url: "http://biom-format.org/documentation/format_versions/biom-1.0.html",
            generated_by: concat!("KrakenClip ", env!("CARGO_PKG_VERSION")),
            id: "krakenclip",
            matrix_element_type: "float",
            matrix_type: match self.matrix_type {
                BiomMatrixType::Dense => "dense",
                BiomMatrixType::Sparse => "sparse",
            },
            rows: Rows(self.rows),
            shape: [self.rows.len(), self.column_ids.len()],
            table_type: "OTU table",
        }
    }
}

/// Current local time as RFC 3339 with the UTC offset, e.g.
/// `2026-12-06T01:02:03.456789+01:00`.
fn local_rfc3339_now() -> String {
    let now = jiff::ZonedDateTime::now();
    now.timestamp()
        .display_with_offset(now.offset())
        .to_string()
}

// Fields are declared in alphabetical order, the key order the output has
// always had (serde_json objects are sorted maps).
#[derive(Serialize)]
struct BiomDocument<'a> {
    columns: Columns<'a>,
    data: Data<'a>,
    date: &'a str,
    format: &'static str,
    format_url: &'static str,
    generated_by: &'static str,
    id: &'static str,
    matrix_element_type: &'static str,
    matrix_type: &'static str,
    rows: Rows<'a>,
    shape: [usize; 2],
    #[serde(rename = "type")]
    table_type: &'static str,
}

#[derive(Serialize)]
struct EmptyMetadata {}

struct Columns<'a>(&'a [String]);

impl Serialize for Columns<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        #[derive(Serialize)]
        struct Column<'a> {
            id: &'a str,
            metadata: EmptyMetadata,
        }
        serializer.collect_seq(self.0.iter().map(|id| Column {
            id,
            metadata: EmptyMetadata {},
        }))
    }
}

struct Rows<'a>(&'a [MatrixRow]);

impl Serialize for Rows<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        #[derive(Serialize)]
        struct RowMetadata<'a> {
            name: &'a str,
            rank: &'a str,
        }
        #[derive(Serialize)]
        struct Row<'a> {
            #[serde(serialize_with = "serialize_display")]
            id: u32,
            metadata: RowMetadata<'a>,
        }
        serializer.collect_seq(self.0.iter().map(|row| Row {
            id: row.taxid,
            metadata: RowMetadata {
                name: &row.name,
                rank: &row.rank,
            },
        }))
    }
}

/// Taxids are written as JSON strings, as BIOM row ids are strings.
fn serialize_display<S: Serializer>(value: &u32, serializer: S) -> Result<S::Ok, S::Error> {
    serializer.collect_str(value)
}

struct Data<'a> {
    rows: &'a [MatrixRow],
    matrix_type: BiomMatrixType,
}

impl Serialize for Data<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match self.matrix_type {
            BiomMatrixType::Dense => {
                serializer.collect_seq(self.rows.iter().map(|row| &row.values))
            }
            BiomMatrixType::Sparse => {
                // (row, column, value) for every non-zero cell, row-major.
                serializer.collect_seq(self.rows.iter().enumerate().flat_map(|(row, data)| {
                    data.values
                        .iter()
                        .enumerate()
                        .filter(|(_, value)| **value != 0.0)
                        .map(move |(column, value)| SparseCell(row, column, *value))
                }))
            }
        }
    }
}

struct SparseCell(usize, usize, f64);

impl Serialize for SparseCell {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut cell = serializer.serialize_tuple(3)?;
        cell.serialize_element(&self.0)?;
        cell.serialize_element(&self.1)?;
        cell.serialize_element(&self.2)?;
        cell.end()
    }
}
