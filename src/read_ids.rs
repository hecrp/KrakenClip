//! Compact set of read IDs used by `extract`.
//!
//! A Kraken log can select tens of millions of reads. Storing each ID as a
//! `String` costs one heap allocation per read plus 24 bytes of `String`
//! header and SipHash on every lookup. Here all IDs live back to back in one
//! byte arena and the hash table only holds an 8-byte packed (offset, length)
//! handle per ID, hashed with foldhash. IDs are raw bytes, so no UTF-8
//! validation is needed on either the log or the sequence side.

use std::fmt;
use std::hash::BuildHasher;

use foldhash::fast::RandomState;
use hashbrown::HashTable;

const LEN_BITS: u32 = 24;
const LEN_MASK: u64 = (1 << LEN_BITS) - 1;
const MAX_OFFSET: u64 = (1 << (64 - LEN_BITS)) - 1;

/// Longest read ID the set can store (16 MiB - 1 bytes).
pub const MAX_ID_LEN: usize = LEN_MASK as usize;

/// Packed handle: arena offset in the high 40 bits, length in the low 24.
#[derive(Clone, Copy)]
struct Handle(u64);

impl Handle {
    #[inline]
    fn new(offset: usize, len: usize) -> Self {
        let offset = offset as u64;
        assert!(offset <= MAX_OFFSET, "read ID arena exceeds 1 TiB");
        assert!(len <= MAX_ID_LEN, "read ID longer than {MAX_ID_LEN} bytes");
        Self((offset << LEN_BITS) | len as u64)
    }

    #[inline]
    fn range(self) -> std::ops::Range<usize> {
        let start = (self.0 >> LEN_BITS) as usize;
        start..start + (self.0 & LEN_MASK) as usize
    }
}

#[derive(Default, Clone)]
pub struct ReadIdSet {
    arena: Vec<u8>,
    table: HashTable<Handle>,
    hasher: RandomState,
}

impl ReadIdSet {
    pub fn new() -> Self {
        Self::default()
    }

    /// Reserve room for `ids` IDs of roughly `avg_len` bytes each.
    pub fn with_capacity(ids: usize, avg_len: usize) -> Self {
        Self {
            arena: Vec::with_capacity(ids.saturating_mul(avg_len)),
            table: HashTable::with_capacity(ids),
            hasher: RandomState::default(),
        }
    }

    /// Insert an ID; returns `false` when it was already present.
    ///
    /// # Panics
    /// When `id` is longer than [`MAX_ID_LEN`].
    pub fn insert(&mut self, id: &[u8]) -> bool {
        let hash = self.hasher.hash_one(id);
        let arena = &self.arena;
        let hasher = &self.hasher;
        match self.table.entry(
            hash,
            |handle| &arena[handle.range()] == id,
            |handle| hasher.hash_one(&arena[handle.range()]),
        ) {
            hashbrown::hash_table::Entry::Occupied(_) => false,
            hashbrown::hash_table::Entry::Vacant(slot) => {
                let handle = Handle::new(self.arena.len(), id.len());
                slot.insert(handle);
                self.arena.extend_from_slice(id);
                true
            }
        }
    }

    #[inline]
    pub fn contains(&self, id: &[u8]) -> bool {
        let hash = self.hasher.hash_one(id);
        self.table
            .find(hash, |handle| &self.arena[handle.range()] == id)
            .is_some()
    }

    pub fn len(&self) -> usize {
        self.table.len()
    }

    pub fn is_empty(&self) -> bool {
        self.table.is_empty()
    }

    /// IDs in unspecified order.
    pub fn iter(&self) -> impl Iterator<Item = &[u8]> + '_ {
        self.table.iter().map(|handle| &self.arena[handle.range()])
    }
}

impl<T: AsRef<[u8]>> FromIterator<T> for ReadIdSet {
    fn from_iter<I: IntoIterator<Item = T>>(iter: I) -> Self {
        let mut set = Self::new();
        for id in iter {
            set.insert(id.as_ref());
        }
        set
    }
}

impl fmt::Debug for ReadIdSet {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_set()
            .entries(self.iter().map(String::from_utf8_lossy))
            .finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn insert_and_lookup() {
        let mut set = ReadIdSet::new();
        assert!(set.insert(b"read1"));
        assert!(set.insert(b"read2"));
        assert!(!set.insert(b"read1"));
        assert!(set.insert(b""));
        assert_eq!(set.len(), 3);
        assert!(set.contains(b"read1"));
        assert!(set.contains(b""));
        assert!(!set.contains(b"read"));
        assert!(!set.contains(b"read12"));
    }

    #[test]
    fn survives_growth() {
        let mut set = ReadIdSet::new();
        for index in 0..10_000 {
            assert!(set.insert(format!("id{index}").as_bytes()));
        }
        assert_eq!(set.len(), 10_000);
        for index in 0..10_000 {
            assert!(set.contains(format!("id{index}").as_bytes()));
        }
        assert!(!set.contains(b"id10000"));
        let mut ids: Vec<_> = set.iter().map(<[u8]>::to_vec).collect();
        ids.sort();
        ids.dedup();
        assert_eq!(ids.len(), 10_000);
    }

    #[test]
    #[cfg(target_pointer_width = "64")]
    fn handle_round_trips() {
        let handle = Handle::new(MAX_OFFSET as usize, MAX_ID_LEN);
        assert_eq!(handle.range().start, MAX_OFFSET as usize);
        assert_eq!(handle.range().len(), MAX_ID_LEN);
    }
}
