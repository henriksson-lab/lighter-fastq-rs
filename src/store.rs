//! Port of Store.h.
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::sync::RwLock;

use crate::bloom_filter::{BloomFilter, BloomParameters, DEFAULT_SEED};
use crate::kmer_code::{KmerCode, K_BLOCK_NUM};
use crate::utils::CRand;

/// Follows the table in a snapshot, and is itself followed by the k-mer length in
/// one byte, and by 1 or 0 for a high error rate or not. Versions up to 0.2.0 do not
/// write the last byte. Upstream writes none of this, and ignores it when loading.
const TRAILER: &[u8; 9] = b"lighter k";

/// What a snapshot says about the run that saved it.
#[derive(Debug, PartialEq, Eq)]
pub struct Snapshot {
    /// False for the files of upstream.
    pub has_kmer_length: bool,
    /// Whether the settings are adjusted for many errors, if recorded.
    pub high_error_rate: Option<bool>,
}

pub struct Store {
    bloom: BloomFilter,
    exact: Option<RwLock<BTreeMap<u64, i32>>>,
    num_of_threads: usize,
}

impl Store {
    pub fn new(size: u64, fprate: f64, rng: &mut CRand) -> io::Result<Self> {
        let parameters = BloomParameters::new(size, fprate, DEFAULT_SEED);
        Ok(Self {
            bloom: BloomFilter::new(&parameters, rng)?,
            exact: None,
            num_of_threads: 1,
        })
    }

    pub fn new_default(rng: &mut CRand) -> io::Result<Self> {
        Self::new(10_000_003, 0.01, rng)
    }

    /// Selects the original single-word map backend. The Lighter driver
    /// always uses the blocked Bloom filter.
    pub fn new_exact(size: u64, fprate: f64, rng: &mut CRand) -> io::Result<Self> {
        let mut store = Self::new(size, fprate, rng)?;
        store.exact = Some(RwLock::new(BTreeMap::new()));
        Ok(store)
    }

    pub fn is_empty(&self) -> bool {
        match &self.exact {
            Some(exact) => exact.read().unwrap().is_empty(),
            None => self.bloom.has_no_bits_set(),
        }
    }

    pub fn occupancy(&self) -> f64 {
        self.bloom.occupancy()
    }

    pub fn get_fp(&self) -> f64 {
        if self.exact.is_some() {
            0.0
        } else {
            self.bloom.get_actual_fp()
        }
    }

    #[inline]
    pub fn put(&self, code: KmerCode, test_first: bool) {
        if code.is_valid() {
            self.put_code(code.get_code(), code.get_kmer_length(), test_first);
        }
    }

    #[inline]
    fn put_code(&self, code: [u64; K_BLOCK_NUM], k: usize, test_first: bool) {
        let value = get_canonical_kmer_code(code, k);
        if let Some(exact) = &self.exact {
            if K_BLOCK_NUM == 1 {
                exact.write().unwrap().insert(value[0], 1);
            }
            return;
        }
        let test_first = self.num_of_threads > 1 && test_first;
        if K_BLOCK_NUM == 1 {
            if !test_first || !self.bloom.contains_word(value[0]) {
                self.bloom.insert_word(value[0]);
            }
            return;
        }
        let bytes = value.map(u64::to_le_bytes);
        let key = &bytes.as_flattened()[..8 * k.div_ceil(32)];
        if !test_first || !self.bloom.contains(key) {
            self.bloom.insert(key);
        }
    }

    #[inline]
    pub fn is_in(&self, code: KmerCode) -> bool {
        if !code.is_valid() {
            return false;
        }
        self.is_code_in(code.get_code(), code.get_kmer_length())
    }

    #[inline]
    fn is_code_in(&self, code: [u64; K_BLOCK_NUM], k: usize) -> bool {
        let value = get_canonical_kmer_code(code, k);
        if K_BLOCK_NUM == 1 {
            if let Some(exact) = &self.exact {
                return exact.read().unwrap().contains_key(&value[0]);
            }
            return self.bloom.contains_word(value[0]);
        }
        let bytes = value.map(u64::to_le_bytes);
        self.bloom
            .contains(&bytes.as_flattened()[..8 * k.div_ceil(32)])
    }

    pub fn set_num_of_threads(&mut self, count: usize) {
        self.num_of_threads = count;
        self.bloom.set_num_of_threads(count);
    }

    pub(crate) fn freeze(&mut self) {
        self.bloom.freeze();
    }

    pub fn bloom_output(
        &self,
        file: File,
        kmer_length: usize,
        high_error_rate: bool,
    ) -> io::Result<()> {
        let mut output = BufWriter::with_capacity(1 << 20, file);
        self.bloom.output(&mut output)?;
        output.write_all(TRAILER)?;
        output.write_all(&[kmer_length as u8, high_error_rate.into()])?;
        output.flush()
    }

    /// Load a snapshot. Fails if it was made with another k-mer length, unless it
    /// does not record it because upstream made it.
    pub fn bloom_input(
        &mut self,
        path: &std::path::Path,
        kmer_length: usize,
    ) -> io::Result<Snapshot> {
        self.read_snapshot(path, kmer_length).map_err(|error| {
            let reason = match error.kind() {
                io::ErrorKind::UnexpectedEof => "it is too short for this genome size".into(),
                _ => error.to_string(),
            };
            io::Error::new(
                error.kind(),
                format!(
                    "Could not load trusted kmers from {}: {reason}",
                    path.display()
                ),
            )
        })
    }

    fn read_snapshot(
        &mut self,
        path: &std::path::Path,
        kmer_length: usize,
    ) -> io::Result<Snapshot> {
        const OLD_LENGTH: usize = TRAILER.len() + 1;
        const LENGTH: usize = TRAILER.len() + 2;
        let mut file = BufReader::new(File::open(path)?);
        self.bloom.input(&mut file)?;
        let mut rest = Vec::new();
        file.take(LENGTH as u64 + 1).read_to_end(&mut rest)?;
        if rest.is_empty() {
            // The table of a slightly smaller genome can end where this one does
            // only if its trailer was read as part of the table.
            if self.bloom.table_end::<LENGTH>().starts_with(TRAILER)
                || self.bloom.table_end::<OLD_LENGTH>().starts_with(TRAILER)
            {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            return Ok(Snapshot {
                has_kmer_length: false,
                high_error_rate: None,
            });
        }
        let (saved, high_error_rate) = match rest.strip_prefix(TRAILER) {
            Some(&[saved]) => (saved, None),
            Some(&[saved, high @ (0 | 1)]) => (saved, Some(high == 1)),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "it does not fit this genome size",
                ))
            }
        };
        if usize::from(saved) != kmer_length {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("it was made with k-mer length {saved}, not {kmer_length}"),
            ));
        }
        Ok(Snapshot {
            has_kmer_length: true,
            high_error_rate,
        })
    }

    pub fn clear(&mut self) -> i32 {
        0
    }
}

#[inline]
pub fn get_canonical_kmer_code(code: [u64; K_BLOCK_NUM], k: usize) -> [u64; K_BLOCK_NUM] {
    if K_BLOCK_NUM == 1 {
        // Reverse two-bit symbols within nibbles, then within bytes, then
        // reverse the bytes. Complement both bits of each base.
        const PAIRS: u64 = 0x3333_3333_3333_3333;
        const NIBBLES: u64 = 0x0f0f_0f0f_0f0f_0f0f;
        let pairs = ((code[0] & PAIRS) << 2) | ((code[0] >> 2) & PAIRS);
        let nibbles = ((pairs & NIBBLES) << 4) | ((pairs >> 4) & NIBBLES);
        let reverse = !nibbles.swap_bytes() >> (64 - 2 * k);
        let mut result = code;
        result[0] = reverse.min(code[0]);
        return result;
    }
    let mut reverse = [0; K_BLOCK_NUM];
    for i in 0..k {
        let j = k - 1 - i;
        let digit = (code[i / 32] >> (2 * (i % 32))) & 3;
        reverse[j / 32] |= (3 - digit) << (2 * (j % 32));
    }
    if reverse.iter().rev().cmp(code.iter().rev()).is_lt() {
        reverse
    } else {
        code
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Without a check, the trailer would pass for the end of the larger table.
    #[test]
    fn a_trailer_is_not_read_as_part_of_a_larger_table() -> io::Result<()> {
        let bytes = |size| {
            BloomParameters::new(size, 0.01, DEFAULT_SEED)
                .optimal_parameters
                .table_size
                / 8
        };
        let path = std::env::temp_dir().join(format!("lighter-{}-trailer", std::process::id()));
        // Versions up to 0.2.0 wrote one byte less.
        for (missing, high_error_rate) in [(0, Some(true)), (1, None)] {
            let length = TRAILER.len() + 2 - missing;
            let (small, large) = (1000..1100)
                .flat_map(|small| (small..1100).map(move |large| (small, large)))
                .find(|&(small, large)| bytes(large) - bytes(small) == length)
                .unwrap();
            let store = |size| Store::new(size, 0.01, &mut CRand::new(1));
            store(small)?.bloom_output(File::create(&path)?, 17, true)?;
            let file = File::options().write(true).open(&path)?;
            file.set_len(file.metadata()?.len() - missing as u64)?;
            let same = store(small)?.bloom_input(&path, 17);
            let larger = store(large)?.bloom_input(&path, 17);
            std::fs::remove_file(&path)?;
            let expected = Snapshot {
                has_kmer_length: true,
                high_error_rate,
            };
            assert_eq!(same?, expected);
            assert_eq!(larger.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
        }
        Ok(())
    }

    #[test]
    fn canonical_code_matches_upstream_serial_reverse_complement() {
        let mut state = 0x8bc4_b799_4cf3_6132_u64;
        for k in 1..=32 {
            for _ in 0..1_000 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let mut code = [0; K_BLOCK_NUM];
                code[0] = state & (u64::MAX >> (64 - 2 * k));
                let mut reverse = 0;
                for i in 0..k {
                    reverse = (reverse << 2) | (3 - ((code[0] >> (2 * i)) & 3));
                }
                assert_eq!(get_canonical_kmer_code(code, k)[0], code[0].min(reverse));
            }
        }
    }
}
