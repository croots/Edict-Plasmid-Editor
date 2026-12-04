//! Affine-gap dynamic programming (Gotoh) with traceback: banded global alignment for the
//! gaps between chain anchors, X-drop extension for read ends, and full local alignment
//! for Sanger reads. A gap of length `l` costs `gap_open + gap_extend * l`.

use super::cigar::{Cigar, Op};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Scoring {
    pub matched: i32,
    pub mismatch: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
}

impl Scoring {
    /// Score of aligning read base `a` with reference base `b`. `N` on either side scores
    /// -1, so ambiguous bases neither help nor sink an alignment.
    #[inline]
    pub fn pair(&self, a: u8, b: u8) -> i32 {
        if a == b'N' || b == b'N' {
            -1
        } else if a == b {
            self.matched
        } else {
            -self.mismatch
        }
    }

    pub fn gap(&self, len: usize) -> i32 {
        if len == 0 { 0 } else { -(self.gap_open + self.gap_extend * len as i32) }
    }

    /// The score a CIGAR earns for `query` against `reference` (soft clips score 0).
    pub fn of_cigar(&self, cigar: &Cigar, query: &[u8], reference: &[u8]) -> i32 {
        let (mut q, mut r, mut s) = (0, 0, 0);
        for &(op, n) in cigar.ops() {
            let n = n as usize;
            match op {
                Op::Match | Op::Mismatch => {
                    s += (0..n).map(|i| self.pair(query[q + i], reference[r + i])).sum::<i32>();
                    q += n;
                    r += n;
                }
                Op::Ins => {
                    s += self.gap(n);
                    q += n;
                }
                Op::Del => {
                    s += self.gap(n);
                    r += n;
                }
                Op::SoftClip => q += n,
            }
        }
        s
    }
}

const NEG: i32 = i32::MIN / 4;

// Traceback bits per cell.
const H_DIAG: u8 = 0;
const H_FROM_E: u8 = 1;
const H_FROM_F: u8 = 2;
const H_MASK: u8 = 3;
const E_EXT: u8 = 4; // E (gap in the read, i.e. a deletion) extended from E rather than opened from H
const F_EXT: u8 = 8; // F (gap in the reference, an insertion) extended
const H_ZERO: u8 = 16; // local mode: the cell restarted at 0

/// A rectangular-in-diagonal band of the DP matrix: row `i` (read) holds columns
/// `j` (reference) with `lo <= j - i <= hi`.
struct Band {
    lo: isize,
    hi: isize,
    width: usize,
}

impl Band {
    fn new(lo: isize, hi: isize) -> Band {
        Band { lo, hi, width: (hi - lo + 1) as usize }
    }
    #[inline]
    fn cols(&self, i: usize, m: usize) -> (usize, usize) {
        let a = (i as isize + self.lo).max(0) as usize;
        let b = (i as isize + self.hi).min(m as isize).max(0) as usize;
        (a, b)
    }
    #[inline]
    fn idx(&self, i: usize, j: usize) -> usize {
        i * self.width + (j as isize - i as isize - self.lo) as usize
    }
    #[inline]
    fn has(&self, i: usize, j: usize, m: usize) -> bool {
        let d = j as isize - i as isize;
        j <= m && d >= self.lo && d <= self.hi
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Global,
    /// Anchored at (0, 0), free end, rows stop once they fall `xdrop` below the best.
    Extend { xdrop: i32 },
}

struct Filled {
    trace: Vec<u8>,
    band: Band,
    end: (usize, usize),
    score: i32,
}

/// Fill the band and find the end cell. Rows are the read, columns the reference.
fn fill(q: &[u8], r: &[u8], sc: &Scoring, band: Band, mode: Mode) -> Filled {
    let (n, m) = (q.len(), r.len());
    let w = band.width;
    let mut trace = vec![0u8; (n + 1) * w];
    // Two rows of H, E and F, indexed by column offset within the band (+1 slack each side).
    let mut h_prev = vec![NEG; w + 2];
    let mut f_prev = vec![NEG; w + 2];
    let mut h_cur = vec![NEG; w + 2];
    let mut f_cur = vec![NEG; w + 2];
    let open = sc.gap_open + sc.gap_extend;
    let mut best = (0, (0usize, 0usize));

    // Row 0: leading deletions.
    {
        let (a, b) = band.cols(0, m);
        for j in a..=b.min(m) {
            if !band.has(0, j, m) {
                continue;
            }
            let k = (j as isize - band.lo) as usize + 1;
            h_prev[k] = if j == 0 { 0 } else { sc.gap(j) };
            f_prev[k] = NEG;
            if j > 0 {
                trace[band.idx(0, j)] = H_FROM_E | if j > 1 { E_EXT } else { 0 };
            }
        }
    }

    for i in 1..=n {
        for x in h_cur.iter_mut() {
            *x = NEG;
        }
        for x in f_cur.iter_mut() {
            *x = NEG;
        }
        let (a, b) = band.cols(i, m);
        let mut e = NEG;
        let mut row_best = NEG;
        if a <= b {
            for j in a..=b {
                // Offsets into the row arrays: column j of row i sits at d = j - i - lo (+1).
                let k = (j as isize - i as isize - band.lo) as usize + 1;
                let mut t = 0u8;
                // F: from the row above, same column, which is offset k+1 in the previous row.
                let up_h = h_prev[k + 1];
                let up_f = f_prev[k + 1];
                let f_open = up_h.saturating_add(-open);
                let f_ext = up_f.saturating_add(-sc.gap_extend);
                let f = if f_ext > f_open {
                    t |= F_EXT;
                    f_ext
                } else {
                    f_open
                };
                // E: from the left in this row (offset k-1).
                let left_h = if j == 0 { NEG } else { h_cur[k - 1] };
                let e_open = left_h.saturating_add(-open);
                let e_ext = e.saturating_add(-sc.gap_extend);
                e = if j == 0 {
                    NEG
                } else if e_ext > e_open {
                    t |= E_EXT;
                    e_ext
                } else {
                    e_open
                };
                // Diagonal: row i-1, column j-1 is offset k in the previous row.
                let diag = if j == 0 {
                    if i == 0 { 0 } else { NEG }
                } else {
                    h_prev[k].saturating_add(sc.pair(q[i - 1], r[j - 1]))
                };
                let mut h = diag;
                if e > h {
                    h = e;
                    t = (t & !H_MASK) | H_FROM_E;
                }
                if f > h {
                    h = f;
                    t = (t & !H_MASK) | H_FROM_F;
                }
                if j == 0 {
                    // Column 0: leading insertions only.
                    h = sc.gap(i);
                    t = H_FROM_F | if i > 1 { F_EXT } else { 0 };
                }
                h_cur[k] = h;
                f_cur[k] = f;
                trace[band.idx(i, j)] = t;
                row_best = row_best.max(h);
                if let Mode::Extend { .. } = mode {
                    if h > best.0 {
                        best = (h, (i, j));
                    }
                }
            }
        }
        std::mem::swap(&mut h_prev, &mut h_cur);
        std::mem::swap(&mut f_prev, &mut f_cur);
        if let Mode::Extend { xdrop } = mode {
            if row_best < best.0 - xdrop {
                break;
            }
        }
    }
    match mode {
        Mode::Global => {
            // h_prev now holds row n.
            let k = (m as isize - n as isize - band.lo) as usize + 1;
            Filled { trace, end: (n, m), score: h_prev[k], band }
        }
        Mode::Extend { .. } => Filled { trace, end: best.1, score: best.0, band },
    }
}

/// Walk the traceback from `end` to (0, 0).
fn traceback(f: &Filled) -> Cigar {
    let mut ops: Vec<Op> = Vec::new();
    let (mut i, mut j) = f.end;
    // 0 = in H, 1 = in E, 2 = in F
    let mut state = 0u8;
    while i > 0 || j > 0 {
        let t = f.trace[f.band.idx(i, j)];
        match state {
            0 => match t & H_MASK {
                H_FROM_E => state = 1,
                H_FROM_F => state = 2,
                H_DIAG => {
                    ops.push(Op::Match); // fixed to Match/Mismatch below
                    i -= 1;
                    j -= 1;
                }
                _ => unreachable!(),
            },
            1 => {
                ops.push(Op::Del);
                state = if t & E_EXT != 0 { 1 } else { 0 };
                j -= 1;
            }
            _ => {
                ops.push(Op::Ins);
                state = if t & F_EXT != 0 { 2 } else { 0 };
                i -= 1;
            }
        }
    }
    ops.reverse();
    Cigar::from_ops(ops)
}

/// Replace `Match` with `Mismatch` where the bases differ (or are `N`).
fn mark_mismatches(c: Cigar, q: &[u8], r: &[u8]) -> Cigar {
    let mut out = Cigar::default();
    let (mut qi, mut ri) = (0, 0);
    for &(op, n) in c.ops() {
        match op {
            Op::Match | Op::Mismatch => {
                for _ in 0..n {
                    let same = q[qi] == r[ri] && q[qi] != b'N';
                    out.push(if same { Op::Match } else { Op::Mismatch }, 1);
                    qi += 1;
                    ri += 1;
                }
            }
            Op::Ins | Op::SoftClip => {
                out.push(op, n);
                qi += n as usize;
            }
            Op::Del => {
                out.push(op, n);
                ri += n as usize;
            }
        }
    }
    out
}

/// Global alignment of all of `q` against all of `r`, within `pad` diagonals either side of
/// the band that joins the two corners.
pub fn global(q: &[u8], r: &[u8], sc: &Scoring, pad: usize) -> (i32, Cigar) {
    let (n, m) = (q.len(), r.len());
    if n == 0 {
        let mut c = Cigar::default();
        c.push(Op::Del, m as u32);
        return (sc.gap(m), c);
    }
    if m == 0 {
        let mut c = Cigar::default();
        c.push(Op::Ins, n as u32);
        return (sc.gap(n), c);
    }
    let diff = m as isize - n as isize;
    let band = Band::new(diff.min(0) - pad as isize, diff.max(0) + pad as isize);
    let f = fill(q, r, sc, band, Mode::Global);
    (f.score, mark_mismatches(traceback(&f), q, r))
}

/// The result of extending from (0, 0) into `q` and `r`.
#[derive(Debug, Clone)]
pub struct Extension {
    #[cfg_attr(not(test), allow(dead_code))]
    pub score: i32,
    /// Read and reference bases the extension used; the rest of the read is soft-clipped.
    pub query_len: usize,
    pub ref_len: usize,
    pub cigar: Cigar,
}

/// Extend an alignment anchored at (0, 0), ending wherever the score peaks. Rows stop once
/// they fall `xdrop` below the best seen. `pad` diagonals either side of the main one.
pub fn extend(q: &[u8], r: &[u8], sc: &Scoring, pad: usize, xdrop: i32) -> Extension {
    if q.is_empty() || r.is_empty() {
        return Extension { score: 0, query_len: 0, ref_len: 0, cigar: Cigar::default() };
    }
    let band = Band::new(-(pad as isize), pad as isize);
    let f = fill(q, r, sc, band, Mode::Extend { xdrop });
    let cigar = mark_mismatches(traceback(&f), q, r);
    Extension { score: f.score, query_len: f.end.0, ref_len: f.end.1, cigar }
}

/// A local alignment: `q[query.0..query.1]` against `r[reference.0..reference.1]`.
#[derive(Debug, Clone)]
pub struct Local {
    pub score: i32,
    pub query: (usize, usize),
    pub reference: (usize, usize),
    pub cigar: Cigar,
}

/// Smith-Waterman-Gotoh local alignment over the full matrix (Sanger reads against a
/// plasmid: about 10^7 cells).
pub fn local(q: &[u8], r: &[u8], sc: &Scoring) -> Local {
    let (n, m) = (q.len(), r.len());
    let w = m + 1;
    let mut trace = vec![0u8; (n + 1) * w];
    let mut h_prev = vec![0i32; w];
    let mut h_cur = vec![0i32; w];
    let mut f = vec![NEG; w];
    let open = sc.gap_open + sc.gap_extend;
    let mut best = (0, 0usize, 0usize);
    for i in 1..=n {
        h_cur[0] = 0;
        let mut e = NEG;
        let row = i * w;
        trace[row] = H_ZERO;
        for j in 1..=m {
            let mut t = 0u8;
            let f_open = h_prev[j] - open;
            let f_ext = f[j] - sc.gap_extend;
            f[j] = if f_ext > f_open {
                t |= F_EXT;
                f_ext
            } else {
                f_open
            };
            let e_open = h_cur[j - 1] - open;
            let e_ext = e - sc.gap_extend;
            e = if e_ext > e_open {
                t |= E_EXT;
                e_ext
            } else {
                e_open
            };
            let mut h = h_prev[j - 1] + sc.pair(q[i - 1], r[j - 1]);
            if e > h {
                h = e;
                t = (t & !H_MASK) | H_FROM_E;
            }
            if f[j] > h {
                h = f[j];
                t = (t & !H_MASK) | H_FROM_F;
            }
            if h <= 0 {
                h = 0;
                t |= H_ZERO;
            }
            h_cur[j] = h;
            trace[row + j] = t;
            if h > best.0 {
                best = (h, i, j);
            }
        }
        std::mem::swap(&mut h_prev, &mut h_cur);
    }
    let (score, ei, ej) = best;
    let mut ops = Vec::new();
    let (mut i, mut j) = (ei, ej);
    let mut state = 0u8;
    while i > 0 && j > 0 {
        let t = trace[i * w + j];
        match state {
            0 => {
                if t & H_ZERO != 0 {
                    break;
                }
                match t & H_MASK {
                    H_FROM_E => state = 1,
                    H_FROM_F => state = 2,
                    _ => {
                        ops.push(Op::Match);
                        i -= 1;
                        j -= 1;
                    }
                }
            }
            1 => {
                ops.push(Op::Del);
                state = if t & E_EXT != 0 { 1 } else { 0 };
                j -= 1;
            }
            _ => {
                ops.push(Op::Ins);
                state = if t & F_EXT != 0 { 2 } else { 0 };
                i -= 1;
            }
        }
    }
    ops.reverse();
    let cigar = mark_mismatches(Cigar::from_ops(ops), &q[i..ei], &r[j..ej]);
    Local { score, query: (i, ei), reference: (j, ej), cigar }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SC: Scoring = Scoring { matched: 2, mismatch: 4, gap_open: 4, gap_extend: 2 };

    /// Plain O(nm) Gotoh, score only: the oracle.
    fn naive_global(q: &[u8], r: &[u8], sc: &Scoring) -> i32 {
        let (n, m) = (q.len(), r.len());
        let open = sc.gap_open + sc.gap_extend;
        let mut h = vec![vec![NEG; m + 1]; n + 1];
        let mut e = vec![vec![NEG; m + 1]; n + 1];
        let mut f = vec![vec![NEG; m + 1]; n + 1];
        h[0][0] = 0;
        for j in 1..=m {
            h[0][j] = sc.gap(j);
            e[0][j] = h[0][j];
        }
        for i in 1..=n {
            h[i][0] = sc.gap(i);
            f[i][0] = h[i][0];
            for j in 1..=m {
                e[i][j] = (h[i][j - 1] - open).max(e[i][j - 1] - sc.gap_extend);
                f[i][j] = (h[i - 1][j] - open).max(f[i - 1][j] - sc.gap_extend);
                h[i][j] = (h[i - 1][j - 1] + sc.pair(q[i - 1], r[j - 1])).max(e[i][j]).max(f[i][j]);
            }
        }
        h[n][m]
    }

    fn naive_local(q: &[u8], r: &[u8], sc: &Scoring) -> i32 {
        let (n, m) = (q.len(), r.len());
        let open = sc.gap_open + sc.gap_extend;
        let mut h = vec![vec![0; m + 1]; n + 1];
        let mut e = vec![vec![NEG; m + 1]; n + 1];
        let mut f = vec![vec![NEG; m + 1]; n + 1];
        let mut best = 0;
        for i in 1..=n {
            for j in 1..=m {
                e[i][j] = (h[i][j - 1] - open).max(e[i][j - 1] - sc.gap_extend);
                f[i][j] = (h[i - 1][j] - open).max(f[i - 1][j] - sc.gap_extend);
                h[i][j] =
                    (h[i - 1][j - 1] + sc.pair(q[i - 1], r[j - 1])).max(e[i][j]).max(f[i][j]).max(0);
                best = best.max(h[i][j]);
            }
        }
        best
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn seq(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
        }
        /// A copy of `s` with roughly `rate` of positions changed.
        fn mutate(&mut self, s: &[u8], rate: usize) -> Vec<u8> {
            let mut out = Vec::new();
            for &b in s {
                match self.below(100 / rate.max(1)) {
                    0 => out.push(b"ACGT"[self.below(4)]),
                    1 => {}
                    2 => {
                        out.push(b);
                        out.push(b"ACGT"[self.below(4)]);
                    }
                    _ => out.push(b),
                }
            }
            out
        }
    }

    #[test]
    fn global_matches_naive_dp() {
        let mut rng = Rng(0x9e3779b97f4a7c15);
        for _ in 0..400 {
            let n = rng.below(40);
            let a = rng.seq(n);
            let b = rng.mutate(&a, 15);
            let wide = a.len() + b.len() + 1;
            let (s, c) = global(&b, &a, &SC, wide);
            assert_eq!(s, naive_global(&b, &a, &SC), "{:?} {:?}", b, a);
            assert_eq!(SC.of_cigar(&c, &b, &a), s);
            assert_eq!(c.query_len(), b.len());
            assert_eq!(c.ref_len(), a.len());
            // A narrow band never beats the full matrix and still gives a consistent CIGAR.
            let (s8, c8) = global(&b, &a, &SC, 8);
            assert!(s8 <= s);
            assert_eq!(SC.of_cigar(&c8, &b, &a), s8);
        }
    }

    #[test]
    fn local_matches_naive_dp() {
        let mut rng = Rng(12345);
        for _ in 0..300 {
            let n = 10 + rng.below(30);
            let core = rng.seq(n);
            let (a, b, c, d) = (rng.below(10), rng.below(10), rng.below(20), rng.below(20));
            let q = [rng.seq(a), rng.mutate(&core, 10), rng.seq(b)].concat();
            let r = [rng.seq(c), core, rng.seq(d)].concat();
            let l = local(&q, &r, &SC);
            assert_eq!(l.score, naive_local(&q, &r, &SC));
            let (qs, qe) = l.query;
            let (rs, re) = l.reference;
            assert_eq!(SC.of_cigar(&l.cigar, &q[qs..qe], &r[rs..re]), l.score);
        }
    }

    #[test]
    fn extension_stops_at_junk() {
        let mut rng = Rng(777);
        let good = rng.seq(60);
        let junk = rng.seq(40);
        let q = [good.clone(), junk].concat();
        let r = [good.clone(), rng.seq(60)].concat();
        let e = extend(&q, &r, &SC, 16, 30);
        assert_eq!(e.query_len, 60);
        assert_eq!(e.ref_len, 60);
        assert_eq!(e.score, 120);
        assert_eq!(e.cigar.to_string(), "60=");
    }

    #[test]
    fn global_places_an_indel() {
        let r = b"ACGTACGGTCAGTTGACCATGAC";
        let q = b"ACGTACGGTCAGACCATGAC"; // TTG deleted
        let (_, c) = global(q, r, &SC, 8);
        assert_eq!(c.to_string(), "11=3D9=");
    }
}
