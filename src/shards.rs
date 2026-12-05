pub(crate) const SHARDS: usize = 256;

/// Top bits of a multiplicative mix. Canonical k-mer low bits are skewed, and `fmh_mix` would
/// crowd `--fraction` survivors into the first shards
#[inline]
pub(crate) fn shard(kmer: impl Into<u128>) -> usize {
    let kmer = kmer.into();
    let mixed = (kmer as u64 ^ (kmer >> 64) as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    (mixed >> (64 - SHARDS.trailing_zeros())) as usize
}

#[cfg(feature = "cli")]
pub(crate) mod build {
    use super::{SHARDS, shard};
    use parking_lot::Mutex;
    use std::sync::Arc;

    const BUFFER_SIZE: usize = 512;

    /// Shard state absorbing full staging buffers
    pub(crate) trait Merge<T> {
        fn merge(&mut self, buffer: &mut Vec<T>);
    }

    /// Per-worker buffers, each merged into its locked shard when full
    #[derive(Clone)]
    pub(crate) struct Staging<T, S> {
        local: Vec<Vec<T>>,
        global: Arc<Vec<Mutex<S>>>,
    }

    impl<T, S: Merge<T> + Default> Staging<T, S> {
        pub(crate) fn new() -> Self {
            Self {
                local: (0..SHARDS).map(|_| Vec::new()).collect(),
                global: Arc::new((0..SHARDS).map(|_| Mutex::default()).collect()),
            }
        }

        pub(crate) fn push(&mut self, key: impl Into<u128>, value: T) {
            let index = shard(key);
            let buffer = &mut self.local[index];
            buffer.push(value);
            if buffer.len() == BUFFER_SIZE {
                self.global[index].lock().merge(buffer);
            }
        }

        pub(crate) fn finish(&mut self) {
            for (buffer, shard) in self.local.iter_mut().zip(self.global.iter()) {
                if !buffer.is_empty() {
                    shard.lock().merge(buffer);
                }
            }
        }
    }

    impl<T, S> Staging<T, S> {
        pub(crate) fn into_shards(self) -> Vec<S> {
            Arc::into_inner(self.global)
                .expect("workers still hold shards")
                .into_iter()
                .map(Mutex::into_inner)
                .collect()
        }

        pub(crate) fn shards(&self) -> &[Mutex<S>] {
            &self.global
        }
    }

    /// Ragnar's size-triggered deduplication from deacon
    #[derive(Clone)]
    pub(crate) struct DedupVec<T> {
        values: Vec<T>,
        limit: usize,
    }

    impl<T> Default for DedupVec<T> {
        fn default() -> Self {
            Self {
                values: Vec::new(),
                limit: 1 << 14,
            }
        }
    }

    impl<T: Copy + Ord> Merge<T> for DedupVec<T> {
        fn merge(&mut self, values: &mut Vec<T>) {
            self.values.extend_from_slice(values);
            values.clear();
            if self.values.len() >= self.limit {
                self.values.sort_unstable();
                self.values.dedup();
                self.limit = self.limit.max(self.values.len() * 2);
            }
        }
    }

    impl<T: Copy + Ord> DedupVec<T> {
        pub(crate) fn finish(mut self) -> Vec<T> {
            self.values.sort_unstable();
            self.values.dedup();
            self.values.shrink_to_fit();
            self.values
        }
    }
}
