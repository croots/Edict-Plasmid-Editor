//! Read alignment against one reference, in pure Rust: minimizer seeds, anchor chaining,
//! banded affine-gap DP between anchors and X-drop extension at the read ends (Illumina and
//! nanopore), or local DP of the whole read (Sanger). See docs/sequencing-plan.md.
//!
//! Circular references are aligned against two copies of the sequence, so a read can run
//! straight through the origin. A hit's `ref_start` is always below the reference length,
//! but its end may pass it; fold positions modulo the length to place them.

pub mod chain;
pub mod cigar;
pub mod dp;
pub mod index;
#[cfg(test)]
pub mod simulate;

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;

use chain::{Anchor, Chain, ChainParams};
use cigar::{Cigar, Op};
use dp::Scoring;
use index::Index;

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Platform {
    Sanger,
    Illumina,
    Nanopore,
}

#[derive(Clone, Copy, Debug)]
pub struct Preset {
    pub k: usize,
    pub w: usize,
    /// Minimizers seen more often than this in the reference aren't used as seeds.
    pub max_occ: usize,
    pub scoring: Scoring,
    pub chain: ChainParams,
    /// Diagonals either side of the band, for gap filling and end extension.
    pub pad: usize,
    pub xdrop: i32,
    /// Hits beyond the primary for other parts of the same read (split reads).
    pub max_supplementary: usize,
}

impl Preset {
    pub fn for_platform(p: Platform) -> Preset {
        match p {
            Platform::Illumina => Preset {
                k: 21,
                w: 11,
                max_occ: 100,
                scoring: Scoring { matched: 2, mismatch: 4, gap_open: 4, gap_extend: 2 },
                chain: ChainParams {
                    k: 21,
                    max_gap: 400,
                    max_indel: 60,
                    lookback: 50,
                    min_score: 40,
                    min_anchors: 2,
                },
                pad: 32,
                xdrop: 40,
                max_supplementary: 3,
            },
            // Sanger seeds the same way (to find the region on a large reference) before
            // aligning locally, so it shares the nanopore seeding.
            Platform::Nanopore | Platform::Sanger => Preset {
                k: 15,
                w: 10,
                max_occ: 100,
                scoring: Scoring { matched: 2, mismatch: 4, gap_open: 4, gap_extend: 1 },
                chain: ChainParams {
                    k: 15,
                    max_gap: 5000,
                    max_indel: 400,
                    lookback: 50,
                    min_score: 40,
                    min_anchors: 3,
                },
                pad: 32,
                xdrop: 100,
                max_supplementary: 5,
            },
        }
    }
}

/// One alignment of a read.
#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    /// Reference start, always `< len`. On a circular reference `ref_end` may exceed `len`.
    pub ref_start: usize,
    pub ref_end: usize,
    /// The read aligns as its reverse complement. The CIGAR, soft clips and query span
    /// then refer to the reverse-complemented read, as in SAM.
    pub reverse: bool,
    pub query_start: usize,
    pub query_end: usize,
    /// Includes soft clips: its query length is the read length.
    pub cigar: Cigar,
    pub score: i32,
    pub mapq: u8,
    pub supplementary: bool,
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| complement(b)).collect()
}

pub fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// Uppercase ACGT, with U read as T and anything else as N.
pub fn normalize(s: &[u8]) -> Vec<u8> {
    s.iter()
        .map(|&b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            c @ (b'A' | b'C' | b'G' | b'T') => c,
            _ => b'N',
        })
        .collect()
}

pub struct Aligner {
    pub preset: Preset,
    pub platform: Platform,
    len: usize,
    circular: bool,
    /// The reference, normalised; two copies back to back if circular.
    text: Vec<u8>,
    index: Index,
}

fn mapq(s1: i32, s2: i32, anchors: usize) -> u8 {
    if s2 >= s1 {
        return 0;
    }
    let x = 40.0 * (1.0 - s2.max(0) as f64 / s1 as f64) * (anchors as f64 / 10.0).min(1.0) * (s1 as f64).ln();
    x.clamp(0.0, 60.0) as u8
}

/// Do `[a0, a1)` and `[b0, b1)` overlap on a circle of length `len` (or a line if 0)?
fn overlaps(a: (usize, usize), b: (usize, usize), len: usize) -> bool {
    let lin = |a: (usize, usize), b: (usize, usize)| a.0 < b.1 && b.0 < a.1;
    if len == 0 {
        return lin(a, b);
    }
    let fold = |x: (usize, usize)| (x.0 % len, x.0 % len + (x.1 - x.0));
    let (a, b) = (fold(a), fold(b));
    lin(a, b) || lin((a.0 + len, a.1 + len), b) || lin(a, (b.0 + len, b.1 + len))
}

struct Candidate {
    rev: bool,
    chain: Chain,
    /// Read span in the read's own orientation.
    read_span: (usize, usize),
    ref_span: (usize, usize),
    second: i32,
}

impl Aligner {
    pub fn new(reference: &[u8], circular: bool, platform: Platform) -> Aligner {
        Self::with_preset(reference, circular, platform, Preset::for_platform(platform))
    }

    pub fn with_preset(reference: &[u8], circular: bool, platform: Platform, preset: Preset) -> Aligner {
        let seq = normalize(reference);
        let index = Index::new(&seq, circular, preset.k, preset.w, preset.max_occ);
        let len = seq.len();
        let text = if circular { [seq.as_slice(), seq.as_slice()].concat() } else { seq };
        Aligner { preset, platform, len, circular, text, index }
    }

    #[cfg(test)]
    pub fn len(&self) -> usize {
        self.len
    }

    fn period(&self) -> usize {
        if self.circular { self.len } else { 0 }
    }

    /// Align one read. Returns its primary hit first, then any supplementary hits; empty if
    /// it doesn't map. Sanger reads are aligned locally and give at most one hit.
    pub fn align(&self, read: &[u8]) -> Vec<Hit> {
        let read = normalize(read);
        if self.platform == Platform::Sanger {
            return self.align_local(&read).into_iter().collect();
        }
        let chains = self.chains(&read);
        let k = self.preset.k;
        let n = read.len();
        let rc = revcomp(&read);
        let mut hits = Vec::new();
        for (i, c) in chains.iter().enumerate() {
            let q = if c.rev { &rc } else { &read };
            let mut h = self.extend_chain(q, &c.chain.anchors, k);
            h.reverse = c.rev;
            h.mapq = mapq(c.chain.score, c.second, c.chain.anchors.len());
            h.supplementary = i > 0;
            debug_assert_eq!(h.cigar.query_len(), n);
            hits.push(h);
        }
        hits
    }

    /// Seed, chain and pick the primary and supplementary chains, each with the score of
    /// its best rival (for MAPQ).
    fn chains(&self, read: &[u8]) -> Vec<Candidate> {
        let (k, n) = (self.preset.k, read.len());
        if n < k {
            return Vec::new();
        }
        let mut fwd = Vec::new();
        let mut rev = Vec::new();
        for m in index::minimizers(read, k, self.preset.w) {
            for h in self.index.get(m.hash) {
                let (list, q) = if m.rev == h.rev { (&mut fwd, m.pos) } else { (&mut rev, (n - k) as u32 - m.pos) };
                list.push(Anchor { r: h.pos, q });
                if self.circular {
                    list.push(Anchor { r: h.pos + self.len as u32, q });
                }
            }
        }
        let p = &self.preset.chain;
        let mut all: Vec<(bool, Chain)> = chain::chain(&mut fwd, p).into_iter().map(|c| (false, c)).collect();
        all.extend(chain::chain(&mut rev, p).into_iter().map(|c| (true, c)));
        all.sort_by(|a, b| b.1.score.cmp(&a.1.score));

        let period = self.period();
        let mut picked: Vec<Candidate> = Vec::new();
        for (r, mut c) in all {
            if self.circular && c.anchors[0].r as usize >= self.len {
                for a in &mut c.anchors {
                    a.r -= self.len as u32;
                }
            }
            let (qs, qe) = c.query_span(k as u32);
            let read_span = if r { (n - qe as usize, n - qs as usize) } else { (qs as usize, qe as usize) };
            let (rs, re) = c.ref_span(k as u32);
            let ref_span = (rs as usize, re as usize);
            let mut taken = false;
            for p in picked.iter_mut() {
                let ov = read_span.1.min(p.read_span.1).saturating_sub(read_span.0.max(p.read_span.0));
                let shorter = (read_span.1 - read_span.0).min(p.read_span.1 - p.read_span.0);
                if ov * 2 > shorter {
                    // Same part of the read. Another place on the reference is a rival; the
                    // same place (a fragment, or the second copy of a circle) is ignored.
                    if r != p.rev || !overlaps(ref_span, p.ref_span, period) {
                        p.second = p.second.max(c.score);
                    }
                    taken = true;
                    break;
                }
            }
            if !taken && picked.len() <= self.preset.max_supplementary {
                picked.push(Candidate { rev: r, chain: c, read_span, ref_span, second: 0 });
            }
        }
        picked
    }

    /// Turn a chain into an alignment: extend left from the first anchor, fill each gap
    /// between anchors, extend right from the last.
    fn extend_chain(&self, q: &[u8], anchors: &[Anchor], k: usize) -> Hit {
        let sc = &self.preset.scoring;
        let pad = self.preset.pad;
        let n = q.len();
        let mut anchors = anchors.to_vec();
        // On a circle, move a chain that starts near the origin onto the second copy so the
        // left extension can run back across the origin.
        if self.circular {
            let first = anchors[0];
            let last = *anchors.last().unwrap();
            if (first.r as usize) < first.q as usize + pad && last.r as usize + k <= self.len {
                for a in &mut anchors {
                    a.r += self.len as u32;
                }
            }
        }
        let text = &self.text;
        let first = anchors[0];
        let (fr, fq) = (first.r as usize, first.q as usize);

        // Left: extend backwards from the first anchor.
        let rl_start = fr.saturating_sub(fq + pad);
        let ql: Vec<u8> = q[..fq].iter().rev().copied().collect();
        let rl: Vec<u8> = text[rl_start..fr].iter().rev().copied().collect();
        let left = dp::extend(&ql, &rl, sc, pad, self.preset.xdrop);
        let mut cigar = Cigar::default();
        let clip_left = fq - left.query_len;
        cigar.push(Op::SoftClip, clip_left as u32);
        cigar.append(&left.cigar.reversed());
        let ref_start = fr - left.ref_len;

        let (mut cr, mut cq) = (fr, fq);
        for a in &anchors {
            let (ar, aq) = (a.r as usize, a.q as usize);
            if ar >= cr && aq >= cq {
                if ar > cr || aq > cq {
                    let (_, gap) = dp::global(&q[cq..aq], &text[cr..ar], sc, pad);
                    cigar.append(&gap);
                }
                cigar.push(Op::Match, k as u32);
                cr = ar + k;
                cq = aq + k;
            } else if ar + k > cr && ar as isize - aq as isize == cr as isize - cq as isize {
                // Overlaps the last anchor on the same diagonal: just more matches.
                let more = ar + k - cr;
                cigar.push(Op::Match, more as u32);
                cr += more;
                cq += more;
            }
        }

        // Right: extend forwards from the last anchor.
        let rr_end = (cr + (n - cq) + pad).min(text.len());
        let right = dp::extend(&q[cq..], &text[cr..rr_end], sc, pad, self.preset.xdrop);
        cigar.append(&right.cigar);
        let clip_right = n - cq - right.query_len;
        cigar.push(Op::SoftClip, clip_right as u32);

        let ref_len = cigar.ref_len();
        let score = sc.of_cigar(&strip_clips(&cigar), &q[clip_left..n - clip_right], &text[ref_start..]);
        let fold = if self.circular && ref_start >= self.len { self.len } else { 0 };
        Hit {
            ref_start: ref_start - fold,
            ref_end: ref_start - fold + ref_len,
            reverse: false,
            query_start: clip_left,
            query_end: n - clip_right,
            cigar,
            score,
            mapq: 0,
            supplementary: false,
        }
    }

    /// Sanger: local DP of the whole read against the reference on both strands. On a big
    /// reference, seeds pick the window first.
    fn align_local(&self, read: &[u8]) -> Option<Hit> {
        let sc = &self.preset.scoring;
        let n = read.len();
        if n == 0 {
            return None;
        }
        let rc = revcomp(read);
        let window = |rev: bool| -> (usize, usize) {
            if self.text.len() <= 60_000 {
                return (0, self.text.len());
            }
            let chains = self.chains(read);
            match chains.iter().find(|c| c.rev == rev) {
                Some(c) => {
                    let (s, e) = c.ref_span;
                    (s.saturating_sub(n + 500), (e + n + 500).min(self.text.len()))
                }
                None => (0, 0),
            }
        };
        let mut best: Option<(bool, dp::Local, usize)> = None;
        let mut second = 0;
        for rev in [false, true] {
            let q = if rev { &rc } else { read };
            let (ws, we) = window(rev);
            if we <= ws {
                continue;
            }
            let l = dp::local(q, &self.text[ws..we], sc);
            match &best {
                Some((_, b, _)) if b.score >= l.score => second = second.max(l.score),
                _ => {
                    second = second.max(best.as_ref().map_or(0, |b| b.1.score));
                    best = Some((rev, l, ws));
                }
            }
        }
        let (rev, l, ws) = best?;
        if l.score < 40 {
            return None;
        }
        let mut cigar = Cigar::default();
        cigar.push(Op::SoftClip, l.query.0 as u32);
        cigar.append(&l.cigar);
        cigar.push(Op::SoftClip, (n - l.query.1) as u32);
        let start = ws + l.reference.0;
        let fold = if self.circular && start >= self.len { self.len } else { 0 };
        let ref_len = l.reference.1 - l.reference.0;
        Some(Hit {
            ref_start: start - fold,
            ref_end: start - fold + ref_len,
            reverse: rev,
            query_start: l.query.0,
            query_end: l.query.1,
            cigar,
            score: l.score,
            mapq: mapq(l.score, second, 10),
            supplementary: false,
        })
    }

    /// Align many reads on `threads` workers. Returns `None` if `cancel` was set.
    pub fn align_all<R: AsRef<[u8]> + Sync>(
        &self,
        reads: &[R],
        threads: usize,
        cancel: &AtomicBool,
    ) -> Option<Vec<Vec<Hit>>> {
        const BATCH: usize = 256;
        let batches = reads.len().div_ceil(BATCH);
        let next = AtomicUsize::new(0);
        let done: Mutex<Vec<(usize, Vec<Vec<Hit>>)>> = Mutex::new(Vec::with_capacity(batches));
        std::thread::scope(|s| {
            for _ in 0..threads.max(1).min(batches.max(1)) {
                s.spawn(|| loop {
                    if cancel.load(Ordering::Relaxed) {
                        return;
                    }
                    let b = next.fetch_add(1, Ordering::Relaxed);
                    if b >= batches {
                        return;
                    }
                    let chunk = &reads[b * BATCH..((b + 1) * BATCH).min(reads.len())];
                    let out: Vec<Vec<Hit>> = chunk.iter().map(|r| self.align(r.as_ref())).collect();
                    done.lock().unwrap().push((b, out));
                });
            }
        });
        if cancel.load(Ordering::Relaxed) {
            return None;
        }
        let mut done = done.into_inner().unwrap();
        done.sort_by_key(|(b, _)| *b);
        Some(done.into_iter().flat_map(|(_, v)| v).collect())
    }
}

fn strip_clips(c: &Cigar) -> Cigar {
    let mut out = Cigar::default();
    for &(op, n) in c.ops() {
        if op != Op::SoftClip {
            out.push(op, n);
        }
    }
    out
}

#[cfg(test)]
mod tests;
