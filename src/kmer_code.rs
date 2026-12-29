//! Port of KmerCode.h. The one-word and compile-time multiword representations
//! share their storage so the single-word build can inline the same hot path.
use crate::utils::MAX_KMER_LENGTH;

pub const K_BLOCK_NUM: usize = (MAX_KMER_LENGTH - 1) / 32 + 1;
pub const NUM_TO_NUC: [u8; 4] = *b"ACGT";

#[inline]
pub fn nuc_to_num(base: u8) -> i32 {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => -1,
    }
}

#[derive(Clone, Copy)]
pub struct KmerCode {
    kmer_length: u32,
    /// One bit per base that is not A, C, G or T, laid out like `code`. Upstream
    /// keeps only one such position and loses track of the others when the
    /// window shifts back or a second invalid base is prepended.
    invalid: [u32; K_BLOCK_NUM],
    code: [u64; K_BLOCK_NUM],
    mask: u64,
}

impl KmerCode {
    pub fn new(kmer_length: usize) -> Self {
        assert!((1..=MAX_KMER_LENGTH).contains(&kmer_length));
        let mask = u64::MAX >> (2 * (31 - (kmer_length - 1) % 32));
        Self {
            kmer_length: kmer_length as u32,
            invalid: [0; K_BLOCK_NUM],
            code: [0; K_BLOCK_NUM],
            mask,
        }
    }

    #[inline]
    pub fn restart(&mut self) {
        self.code.fill(0);
        self.invalid.fill(0);
    }

    #[inline]
    pub fn get_code(&self) -> [u64; K_BLOCK_NUM] {
        self.code
    }

    pub fn get_code_i(&self, index: usize) -> u64 {
        self.code[index]
    }

    #[inline]
    pub fn get_kmer_length(&self) -> usize {
        self.kmer_length as usize
    }

    #[inline]
    fn largest_block(&self) -> usize {
        (self.kmer_length as usize - 1) / 32
    }

    #[inline]
    pub fn is_valid(&self) -> bool {
        self.invalid == [0; K_BLOCK_NUM]
    }

    #[inline]
    pub fn append(&mut self, base: u8) {
        self.shift_left();
        let digit = nuc_to_num(base);
        self.code[0] |= (digit & 3) as u64;
        self.invalid[0] |= u32::from(digit < 0);
    }

    #[inline]
    pub fn prepend(&mut self, base: u8) {
        self.shift_right();
        let digit = nuc_to_num(base);
        let block = self.largest_block();
        let position = (self.kmer_length - 1) % 32;
        self.code[block] |= ((digit & 3) as u64) << (2 * position);
        self.invalid[block] |= u32::from(digit < 0) << position;
    }

    /// Substitute a base in a window whose other bases are known to be valid.
    #[inline]
    pub(crate) fn substitute(mut self, offset: usize, digit: usize) -> Self {
        let position = self.get_kmer_length() - 1 - offset;
        let shift = 2 * (position % 32);
        let word = &mut self.code[position / 32];
        *word = (*word & !(3 << shift)) | ((digit as u64) << shift);
        self.invalid.fill(0);
        self
    }

    #[inline]
    pub fn shift_left(&mut self) {
        let largest_block = self.largest_block();
        for block in (1..=largest_block).rev() {
            self.code[block] = (self.code[block] << 2) | (self.code[block - 1] >> 62);
            self.invalid[block] = (self.invalid[block] << 1) | (self.invalid[block - 1] >> 31);
        }
        self.code[0] <<= 2;
        self.invalid[0] <<= 1;
        self.code[largest_block] &= self.mask;
        self.invalid[largest_block] &= u32::MAX >> (31 - (self.kmer_length - 1) % 32);
    }

    #[inline]
    pub fn shift_right(&mut self) {
        let largest_block = self.largest_block();
        for block in 0..largest_block {
            self.code[block] = (self.code[block] >> 2) | (self.code[block + 1] << 62);
            self.invalid[block] = (self.invalid[block] >> 1) | (self.invalid[block + 1] << 31);
        }
        self.code[largest_block] >>= 2;
        self.invalid[largest_block] >>= 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_invalid_base_in_the_window_is_tracked() {
        for k in [1, 2, 5, 31, 32] {
            let mut code = KmerCode::new(k);
            let mut window = vec![b'A'; k];
            let mut state = 11_u64;
            for _ in 0..2000 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let base = b"ACGTNNNN"[(state >> 40) as usize % 8];
                if state >> 63 == 0 {
                    code.append(base);
                    window.remove(0);
                    window.push(base);
                } else {
                    code.prepend(base);
                    window.pop();
                    window.insert(0, base);
                }
                assert_eq!(code.is_valid(), !window.contains(&b'N'));
            }
        }
    }
}
