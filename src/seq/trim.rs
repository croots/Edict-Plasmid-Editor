//! Mott's modified quality trimming, as phred and Biopython use for Sanger reads: score
//! each base `cutoff - P(error)` and keep the highest-scoring stretch.

/// The error-probability cutoff Biopython and phred default to.
pub const MOTT_CUTOFF: f64 = 0.05;

/// The half-open `[start, end)` range of calls to keep. Empty `(0, 0)` when no stretch
/// beats the cutoff.
pub fn mott(quals: &[u8], cutoff: f64) -> (usize, usize) {
    let (mut best, mut best_range) = (0.0f64, (0, 0));
    let (mut run, mut start) = (0.0f64, 0usize);
    for (i, &q) in quals.iter().enumerate() {
        run += cutoff - 10f64.powf(-(q as f64) / 10.0);
        if run <= 0.0 {
            run = 0.0;
            start = i + 1;
        } else if run > best {
            best = run;
            best_range = (start, i + 1);
        }
    }
    best_range
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trims_poor_ends() {
        let mut q = vec![5u8; 20];
        q.extend(vec![40u8; 100]);
        q.extend(vec![8u8; 30]);
        let (s, e) = mott(&q, MOTT_CUTOFF);
        assert!((18..=20).contains(&s), "{s}");
        assert!((120..=122).contains(&e), "{e}");
        assert_eq!(mott(&[2, 3, 4], MOTT_CUTOFF), (0, 0));
        assert_eq!(mott(&[], MOTT_CUTOFF), (0, 0));
    }

    #[test]
    fn a_single_dip_is_kept() {
        let mut q = vec![40u8; 200];
        q[100] = 5;
        assert_eq!(mott(&q, MOTT_CUTOFF), (0, 200));
    }
}
