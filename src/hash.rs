//! Hash maps keyed by taxids and read ids. foldhash is several times faster
//! than the default SipHash on integer keys; HashDoS resistance is not
//! needed for local files.

use std::collections::{HashMap, HashSet};

use foldhash::fast::RandomState;

pub(crate) type FastMap<K, V> = HashMap<K, V, RandomState>;
pub(crate) type FastSet<T> = HashSet<T, RandomState>;
