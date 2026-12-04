//! Test-only read simulation: plant known mutations in a reference, then cut reads from the
//! mutant with a seeded error model per platform.

use super::revcomp;

pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng(seed.wrapping_mul(0x9e3779b97f4a7c15) | 1)
    }
    pub fn next(&mut self) -> u64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545f4914f6cdd1d)
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
    pub fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
    pub fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4)]
    }
    pub fn other_base(&mut self, b: u8) -> u8 {
        loop {
            let c = self.base();
            if c != b {
                return c;
            }
        }
    }
}

/// A planted change, VCF-like without the padding base: `reference` bases at `pos` become
/// `alt`. An insertion has empty `reference` and goes before `pos`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Change {
    pub pos: usize,
    pub reference: Vec<u8>,
    pub alt: Vec<u8>,
}

/// Plant `snvs` substitutions and `indels` insertions/deletions (1-6 bp) at least 60 bp
/// apart and away from linear ends. Indels are placed where they can't slide (their
/// position is unambiguous), so any correct aligner reports them at exactly `pos`.
/// `near_origin` also plants one SNV a few bases either side of the origin.
pub fn plant(seq: &[u8], snvs: usize, indels: usize, near_origin: bool, rng: &mut Rng) -> (Vec<u8>, Vec<Change>) {
    let len = seq.len();
    let mut changes: Vec<Change> = Vec::new();
    let free = |changes: &[Change], p: usize| changes.iter().all(|c| c.pos.abs_diff(p) >= 60);
    if near_origin {
        for p in [7, len - 9] {
            changes.push(Change { pos: p, reference: vec![seq[p]], alt: vec![rng.other_base(seq[p])] });
        }
    }
    let (lo, hi) = (300, len - 300);
    let mut want_snv = snvs;
    let mut want_indel = indels;
    let mut tries = 0;
    while (want_snv > 0 || want_indel > 0) && tries < 100_000 {
        tries += 1;
        let p = lo + rng.below(hi - lo);
        if !free(&changes, p) {
            continue;
        }
        if want_snv > 0 && (want_indel == 0 || rng.chance(0.5)) {
            changes.push(Change { pos: p, reference: vec![seq[p]], alt: vec![rng.other_base(seq[p])] });
            want_snv -= 1;
        } else if want_indel > 0 {
            let l = 1 + rng.below(6);
            if rng.chance(0.5) {
                // Deletion of seq[p..p+l]: can't slide if seq[p-1] != seq[p+l-1] and seq[p] != seq[p+l].
                if seq[p - 1] == seq[p + l - 1] || seq[p] == seq[p + l] {
                    continue;
                }
                changes.push(Change { pos: p, reference: seq[p..p + l].to_vec(), alt: vec![] });
            } else {
                let ins: Vec<u8> = (0..l).map(|_| rng.base()).collect();
                if ins[0] == seq[p] || ins[l - 1] == seq[p - 1] {
                    continue;
                }
                changes.push(Change { pos: p, reference: vec![], alt: ins });
            }
            want_indel -= 1;
        }
    }
    changes.sort();
    let mut mutant = Vec::with_capacity(len + 64);
    let mut at = 0;
    for c in &changes {
        mutant.extend_from_slice(&seq[at..c.pos]);
        mutant.extend_from_slice(&c.alt);
        at = c.pos + c.reference.len();
    }
    mutant.extend_from_slice(&seq[at..]);
    (mutant, changes)
}

pub struct SimRead {
    pub seq: Vec<u8>,
    /// Where on the mutant genome the fragment starts.
    pub start: usize,
}

fn fragment(genome: &[u8], circular: bool, len: usize, rng: &mut Rng) -> (usize, Vec<u8>) {
    let g = genome.len();
    let len = len.min(g);
    let start = if circular { rng.below(g) } else { rng.below(g - len + 1) };
    let frag = (0..len).map(|i| genome[(start + i) % g]).collect();
    (start, frag)
}

/// Illumina-like: fixed length, substitution errors only, either strand.
pub fn illumina(genome: &[u8], circular: bool, count: usize, len: usize, err: f64, rng: &mut Rng) -> Vec<SimRead> {
    (0..count)
        .map(|_| {
            let (start, mut s) = fragment(genome, circular, len, rng);
            for b in s.iter_mut() {
                if rng.chance(err) {
                    *b = rng.other_base(*b);
                }
            }
            let reverse = rng.chance(0.5);
            SimRead { seq: if reverse { revcomp(&s) } else { s }, start }
        })
        .collect()
}

/// Nanopore-like: lengths spread around `mean_len`, `err` total error split between
/// substitutions, insertions and deletions, plus extra length errors in homopolymers.
pub fn nanopore(genome: &[u8], circular: bool, count: usize, mean_len: usize, err: f64, rng: &mut Rng) -> Vec<SimRead> {
    (0..count)
        .map(|_| {
            let len = mean_len / 3 + rng.below(mean_len * 4 / 3);
            let (start, s) = fragment(genome, circular, len, rng);
            let mut out = Vec::with_capacity(s.len() + s.len() / 10);
            let mut i = 0;
            while i < s.len() {
                let b = s[i];
                // Homopolymer run length.
                let mut run = 1;
                while i + run < s.len() && s[i + run] == b {
                    run += 1;
                }
                if run >= 4 && rng.chance(0.15) {
                    // Miscount the run by one.
                    let n = if rng.chance(0.5) { run - 1 } else { run + 1 };
                    out.extend(std::iter::repeat(b).take(n));
                    i += run;
                    continue;
                }
                let x = (rng.next() >> 11) as f64 / (1u64 << 53) as f64;
                if x < err * 0.4 {
                    out.push(rng.other_base(b));
                } else if x < err * 0.7 {
                    out.push(b);
                    out.push(rng.base());
                } else if x < err {
                    // deleted
                } else {
                    out.push(b);
                }
                i += 1;
            }
            let reverse = rng.chance(0.5);
            SimRead { seq: if reverse { revcomp(&out) } else { out }, start }
        })
        .collect()
}
