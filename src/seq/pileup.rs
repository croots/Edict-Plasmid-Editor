//! Per-position evidence from aligned reads: base and deletion counts by strand, summed
//! base quality, and indels keyed by their left-normalised position so reads that place
//! the same homopolymer indel differently still vote together. Plus an index of read
//! spans for the detail view.

use std::collections::BTreeMap;

use super::align::cigar::Op;
use super::align::{revcomp, Hit};

/// Below this MAPQ a read still counts but marks the position "low MAPQ".
pub const LOW_MAPQ: u8 = 20;

#[derive(Clone, Debug, Default)]
pub struct Pileup {
    pub len: usize,
    #[allow(dead_code)] // recorded with the counts; nothing reads it yet
    pub circular: bool,
    /// `[strand][A, C, G, T, deletion]` per position; strand 1 is reverse.
    pub counts: Vec<[[u32; 5]; 2]>,
    /// Summed phred quality of the base calls at each position.
    pub qual_sum: Vec<u32>,
    /// Reads with MAPQ below `LOW_MAPQ` at each position.
    pub low_mapq: Vec<u32>,
    /// Deletions of `len` bases starting at `pos`, by strand.
    pub dels: BTreeMap<(u32, u32), [u32; 2]>,
    /// Insertions of `seq` before `pos`, by strand.
    pub ins: BTreeMap<(u32, Vec<u8>), [u32; 2]>,
}

pub const BASES: &[u8; 4] = b"ACGT";

fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

impl Pileup {
    pub fn new(len: usize, circular: bool) -> Pileup {
        Pileup {
            len,
            circular,
            counts: vec![[[0; 5]; 2]; len],
            qual_sum: vec![0; len],
            low_mapq: vec![0; len],
            ..Default::default()
        }
    }

    fn at(&self, reference: &[u8], p: usize) -> u8 {
        reference[p % self.len]
    }

    /// Shift a deletion of `reference[p..p+n]` as far left as it goes.
    fn left_del(&self, reference: &[u8], mut p: usize, n: usize) -> usize {
        while p > 0 && self.at(reference, p - 1) == self.at(reference, p + n - 1) {
            p -= 1;
        }
        p
    }

    /// Shift an insertion of `s` before `p` as far left as it goes.
    fn left_ins(&self, reference: &[u8], mut p: usize, s: &mut Vec<u8>) -> usize {
        while p > 0 && !s.is_empty() && self.at(reference, p - 1) == *s.last().unwrap() {
            s.rotate_right(1);
            p -= 1;
        }
        p
    }

    /// Add one alignment of a read (bases and qualities as sequenced).
    pub fn add(&mut self, reference: &[u8], read: &[u8], qual: &[u8], hit: &Hit) {
        let strand = hit.reverse as usize;
        let q: Vec<u8> = if hit.reverse { revcomp(read) } else { super::align::normalize(read) };
        let qq: Vec<u8> = if qual.len() == read.len() {
            if hit.reverse { qual.iter().rev().copied().collect() } else { qual.to_vec() }
        } else {
            Vec::new()
        };
        let low = hit.mapq < LOW_MAPQ;
        let (mut r, mut i) = (hit.ref_start, 0usize);
        let len = self.len;
        for &(op, n) in hit.cigar.ops() {
            let n = n as usize;
            match op {
                Op::Match | Op::Mismatch => {
                    for _ in 0..n {
                        let p = r % len;
                        if let Some(b) = base_index(q[i]) {
                            self.counts[p][strand][b] += 1;
                            self.qual_sum[p] += qq.get(i).copied().unwrap_or(30) as u32;
                        }
                        if low {
                            self.low_mapq[p] += 1;
                        }
                        r += 1;
                        i += 1;
                    }
                }
                Op::Del => {
                    let at = self.left_del(reference, r, n) % len;
                    self.dels.entry((at as u32, n as u32)).or_default()[strand] += 1;
                    for _ in 0..n {
                        let p = r % len;
                        self.counts[p][strand][4] += 1;
                        if low {
                            self.low_mapq[p] += 1;
                        }
                        r += 1;
                    }
                }
                Op::Ins => {
                    // Insertions at the very ends of the alignment are clipping in disguise.
                    if r > hit.ref_start && r < hit.ref_end {
                        let mut s = q[i..i + n].to_vec();
                        let at = self.left_ins(reference, r, &mut s) % len;
                        self.ins.entry((at as u32, s)).or_default()[strand] += 1;
                    }
                    i += n;
                }
                Op::SoftClip => i += n,
            }
        }
    }

    /// Reads covering `p` (bases and deletions).
    pub fn depth(&self, p: usize) -> u32 {
        self.counts[p][0].iter().sum::<u32>() + self.counts[p][1].iter().sum::<u32>()
    }

    /// Reads covering `p` on each strand.
    pub fn strand_depth(&self, p: usize) -> [u32; 2] {
        [self.counts[p][0].iter().sum(), self.counts[p][1].iter().sum()]
    }

    /// Count of allele `a` (0-3 bases, 4 deletion) at `p`, both strands.
    pub fn count(&self, p: usize, a: usize) -> u32 {
        self.counts[p][0][a] + self.counts[p][1][a]
    }

    pub fn mean_qual(&self, p: usize) -> f32 {
        let calls: u32 = (0..4).map(|a| self.count(p, a)).sum();
        if calls == 0 { 0.0 } else { self.qual_sum[p] as f32 / calls as f32 }
    }

    pub fn coverage(&self) -> Vec<u32> {
        (0..self.len).map(|p| self.depth(p)).collect()
    }
}

/// Read spans on the reference, for finding the reads under a window. A span that runs
/// past the end of a circular reference is also listed at its folded start (negative
/// offsets are avoided by listing the wrap as `start - len`, stored shifted by `len`).
#[derive(Clone, Debug, Default)]
pub struct SpanIndex {
    /// (start, end, read, hit), sorted by start. Ends may pass the reference length.
    spans: Vec<(u32, u32, u32, u16)>,
    longest: u32,
    len: usize,
}

impl SpanIndex {
    pub fn new(len: usize, hits: &[Vec<Hit>]) -> SpanIndex {
        let mut spans = Vec::new();
        let mut longest = 0;
        for (r, hs) in hits.iter().enumerate() {
            for (h, hit) in hs.iter().enumerate() {
                spans.push((hit.ref_start as u32, hit.ref_end as u32, r as u32, h as u16));
                longest = longest.max((hit.ref_end - hit.ref_start) as u32);
            }
        }
        spans.sort_unstable();
        SpanIndex { spans, longest, len }
    }

    /// (read, hit) of every alignment overlapping `[a, b)`, with the offset to add to the
    /// hit's reference coordinates to place it in the window's frame (0 or `-len`).
    pub fn overlapping(&self, a: usize, b: usize) -> Vec<(usize, usize, isize)> {
        let mut out = Vec::new();
        let mut scan = |a: usize, b: usize, shift: isize| {
            let lo = a.saturating_sub(self.longest as usize) as u32;
            let from = self.spans.partition_point(|s| s.0 < lo);
            for s in &self.spans[from..] {
                if s.0 as usize >= b {
                    break;
                }
                if s.1 as usize > a {
                    out.push((s.2 as usize, s.3 as usize, shift));
                }
            }
        };
        scan(a, b, 0);
        // Hits that wrap the origin reach back into [0, …) from the far end.
        if self.len > 0 && a < self.longest as usize {
            scan(a + self.len, b + self.len, -(self.len as isize));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::align::cigar::Cigar;

    fn hit(start: usize, cigar: &[(Op, u32)], reverse: bool) -> Hit {
        let mut c = Cigar::default();
        for &(o, n) in cigar {
            c.push(o, n);
        }
        let end = start + c.ref_len();
        Hit { ref_start: start, ref_end: end, reverse, query_start: 0, query_end: c.query_len(), cigar: c, score: 0, mapq: 60, supplementary: false }
    }

    #[test]
    fn indels_left_normalise() {
        let reference = b"ACGTTTTACGA";
        let mut p = Pileup::new(reference.len(), false);
        // Delete one T, placed at the 4th T and at the 2nd T by two reads.
        p.add(reference, b"ACGTTTACGA", &[], &hit(0, &[(Op::Match, 6), (Op::Del, 1), (Op::Match, 4)], false));
        p.add(reference, b"ACGTTTACGA", &[], &hit(0, &[(Op::Match, 4), (Op::Del, 1), (Op::Match, 6)], false));
        assert_eq!(p.dels.get(&(3, 1)), Some(&[2, 0]));
        // Insert a T in the run, placed late.
        p.add(reference, &revcomp(b"ACGTTTTTACGA"), &[], &hit(0, &[(Op::Match, 6), (Op::Ins, 1), (Op::Match, 5)], true));
        let rc_ins: Vec<_> = p.ins.iter().collect();
        assert_eq!(rc_ins.len(), 1);
        assert_eq!(*rc_ins[0].0, (3, b"T".to_vec()));
        assert_eq!(*rc_ins[0].1, [0, 1]);
        assert_eq!(p.depth(0), 3);
        // The reverse read was given as sequenced: reverse-complemented before counting.
        let mut q = Pileup::new(4, false);
        q.add(b"ACGT", &revcomp(b"ACGA"), &[], &hit(0, &[(Op::Match, 4)], true));
        assert_eq!(q.counts[3][1][0], 1);
    }

    #[test]
    fn spans_find_wrapping_reads() {
        let hits = vec![vec![hit(90, &[(Op::Match, 20)], false)], vec![hit(10, &[(Op::Match, 20)], false)]];
        let idx = SpanIndex::new(100, &hits);
        let mut at_origin = idx.overlapping(0, 5);
        at_origin.sort();
        assert_eq!(at_origin, vec![(0, 0, -100)]);
        assert_eq!(idx.overlapping(15, 16), vec![(1, 0, 0)]);
        assert_eq!(idx.overlapping(95, 96), vec![(0, 0, 0)]);
    }
}
