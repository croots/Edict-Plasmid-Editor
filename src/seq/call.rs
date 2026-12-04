//! Variant calling from a pileup (Illumina, nanopore) or from aligned traces (Sanger), with
//! the per-platform rules of docs/sequencing-plan.md.

use serde::{Deserialize, Serialize};

use super::abif::Trace;
use super::align::cigar::Op;
use super::align::{complement, Hit, Platform};
use super::pileup::{Pileup, BASES};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CallParams {
    pub min_depth: u32,
    /// Allele fraction at or above which a difference is a mutation.
    pub call_af: f32,
    /// Allele fraction at or above which (and below `call_af`) a difference is mixed.
    pub mixed_af: f32,
    /// Sanger: lowest base quality that counts.
    pub min_qual: u8,
    /// Sanger: secondary peak height, as a fraction of the primary, that makes a call mixed.
    pub mixed_peak: f32,
    /// Indels in homopolymers this long or longer are flagged; for nanopore they're held
    /// back as "check".
    pub homopolymer: usize,
    /// One strand carrying more than this fraction of the alt reads is strand bias.
    pub strand_bias: f32,
    /// A stretch this long with depth below `gap_fraction` of the median is a gap.
    pub gap_min: usize,
    pub gap_fraction: f32,
    /// Changes this close are merged into one.
    pub merge: usize,
}

impl CallParams {
    pub fn for_platform(p: Platform) -> CallParams {
        let base = CallParams {
            min_depth: 10,
            call_af: 0.8,
            mixed_af: 0.2,
            min_qual: 20,
            mixed_peak: 0.3,
            homopolymer: 4,
            strand_bias: 0.9,
            gap_min: 50,
            gap_fraction: 0.1,
            merge: 10,
        };
        match p {
            Platform::Illumina => base,
            Platform::Nanopore => CallParams { min_depth: 20, call_af: 0.6, mixed_af: 0.4, ..base },
            Platform::Sanger => CallParams { min_depth: 1, ..base },
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    Snv,
    Insertion,
    Deletion,
    /// Several nearby changes merged, or a substitution of several bases.
    Complex,
    /// A stretch the reads don't cover: a candidate deletion or missing region.
    Gap,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Level {
    Mutation,
    Mixed,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    #[default]
    Pending,
    Accepted,
    Rejected,
    /// Written into the sequence.
    Applied,
}

pub mod flags {
    pub const STRAND_BIAS: u16 = 1;
    pub const HOMOPOLYMER: u16 = 2;
    /// Held back: shown only when asked for (nanopore homopolymer indels).
    pub const CHECK: u16 = 4;
    pub const LOW_MAPQ: u16 = 8;
    pub const LOW_QUALITY: u16 = 16;
    /// Sanger: only one trace covers it.
    pub const SINGLE_READ: u16 = 32;
    /// Next to a coverage gap.
    pub const NEAR_GAP: u16 = 64;

    pub fn names(f: u16) -> Vec<&'static str> {
        let all = [
            (STRAND_BIAS, "strand bias"),
            (HOMOPOLYMER, "homopolymer"),
            (CHECK, "check"),
            (LOW_MAPQ, "low MAPQ"),
            (LOW_QUALITY, "low quality"),
            (SINGLE_READ, "1 read"),
            (NEAR_GAP, "near gap"),
        ];
        all.iter().filter(|(b, _)| f & b != 0).map(|(_, n)| *n).collect()
    }
}

/// A difference between the reads and the reference. Positions are 0-based; `reference`
/// bases at `pos` become `alt` (an insertion has empty `reference` and goes before `pos`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Variant {
    pub pos: usize,
    #[serde(with = "bytes_str")]
    pub reference: Vec<u8>,
    #[serde(with = "bytes_str")]
    pub alt: Vec<u8>,
    pub kind: Kind,
    pub level: Level,
    pub depth: u32,
    pub alt_count: u32,
    #[serde(default)]
    pub flags: u16,
    #[serde(default)]
    pub status: Status,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
}

mod bytes_str {
    use serde::{Deserialize, Deserializer, Serializer};
    pub fn serialize<S: Serializer>(v: &[u8], s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&String::from_utf8_lossy(v))
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<u8>, D::Error> {
        Ok(String::deserialize(d)?.into_bytes())
    }
}

impl Variant {
    /// Reference end (exclusive).
    pub fn end(&self) -> usize {
        self.pos + self.reference.len()
    }

    pub fn af(&self) -> f32 {
        if self.depth == 0 { 0.0 } else { self.alt_count as f32 / self.depth as f32 }
    }

    pub fn held(&self) -> bool {
        self.flags & flags::CHECK != 0
    }

    /// "C→T", "ΔG", "+CG", "Δ5,985 bp".
    pub fn change(&self) -> String {
        let s = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
        let short = |b: &[u8]| if b.len() > 12 { format!("{} bp", crate::editor::thousands(b.len())) } else { s(b) };
        match self.kind {
            Kind::Gap => format!("gap {} bp", crate::editor::thousands(self.reference.len())),
            Kind::Deletion => format!("Δ{}", short(&self.reference)),
            Kind::Insertion => format!("+{}", short(&self.alt)),
            _ => format!("{}→{}", short(&self.reference), if self.alt.is_empty() { "–".into() } else { short(&self.alt) }),
        }
    }

    pub fn kind_name(&self) -> &'static str {
        match self.kind {
            Kind::Snv => "SNV",
            Kind::Insertion => "insertion",
            Kind::Deletion => "deletion",
            Kind::Complex => "complex",
            Kind::Gap => "gap",
        }
    }
}

/// Length of the homopolymer run of `reference` that contains or touches `[a, b)`.
fn run_around(reference: &[u8], a: usize, b: usize, base: u8) -> usize {
    let mut lo = a;
    while lo > 0 && reference[lo - 1] == base {
        lo -= 1;
    }
    let mut hi = b.max(a);
    while hi < reference.len() && reference[hi] == base {
        hi += 1;
    }
    hi - lo
}

fn uniform(s: &[u8]) -> Option<u8> {
    let b = *s.first()?;
    s.iter().all(|&c| c == b).then_some(b)
}

fn strand_bias(alt: [u32; 2], depth: [u32; 2], limit: f32) -> bool {
    let a = alt[0] + alt[1];
    let d = depth[0] + depth[1];
    if a < 10 || d == 0 {
        return false;
    }
    let alt_f = alt[0] as f32 / a as f32;
    let dep_f = depth[0] as f32 / d as f32;
    // Only when the reads overall are reasonably balanced.
    (0.2..=0.8).contains(&dep_f) && (alt_f > limit || alt_f < 1.0 - limit)
}

fn level(af: f32, p: &CallParams) -> Option<Level> {
    if af >= p.call_af {
        Some(Level::Mutation)
    } else if af >= p.mixed_af {
        Some(Level::Mixed)
    } else {
        None
    }
}

fn median(v: &[u32]) -> u32 {
    if v.is_empty() {
        return 0;
    }
    let mut s = v.to_vec();
    let mid = s.len() / 2;
    *s.select_nth_unstable(mid).1
}

/// Coverage gaps: stretches of at least `gap_min` bases below `gap_fraction` of the median.
pub fn gaps(depth: &[u32], p: &CallParams) -> Vec<(usize, usize)> {
    let med = median(depth);
    if med == 0 {
        return Vec::new();
    }
    let cut = (med as f32 * p.gap_fraction) as u32;
    let mut out = Vec::new();
    let mut i = 0;
    while i < depth.len() {
        if depth[i] <= cut {
            let s = i;
            while i < depth.len() && depth[i] <= cut {
                i += 1;
            }
            if i - s >= p.gap_min {
                out.push((s, i));
            }
        } else {
            i += 1;
        }
    }
    out
}

/// Call variants from an NGS pileup.
pub fn call_pileup(reference: &[u8], pile: &Pileup, platform: Platform, p: &CallParams) -> Vec<Variant> {
    let len = reference.len();
    let mut out: Vec<Variant> = Vec::new();
    let nanopore = platform == Platform::Nanopore;
    let low_mapq = |pos: usize, d: u32| pile.low_mapq[pos] * 2 > d;

    // Substitutions.
    for pos in 0..len {
        let d = pile.depth(pos);
        if d < p.min_depth.max(1) {
            continue;
        }
        let r = reference[pos];
        let Some(ri) = BASES.iter().position(|&b| b == r) else { continue };
        let Some((alt, c)) = (0..4).filter(|&a| a != ri).map(|a| (a, pile.count(pos, a))).max_by_key(|x| x.1) else { continue };
        // SNV fractions are of base calls: deletion noise (nanopore) shouldn't dilute them.
        let d = (0..4).map(|a| pile.count(pos, a)).sum::<u32>();
        if d < p.min_depth.max(1) {
            continue;
        }
        let af = c as f32 / d as f32;
        let Some(lv) = level(af, p) else { continue };
        let mut f = 0;
        if strand_bias([pile.counts[pos][0][alt], pile.counts[pos][1][alt]], pile.strand_depth(pos), p.strand_bias) {
            f |= flags::STRAND_BIAS;
        }
        if low_mapq(pos, d) {
            f |= flags::LOW_MAPQ;
        }
        if pile.mean_qual(pos) < if nanopore { 7.0 } else { 15.0 } {
            f |= flags::LOW_QUALITY;
        }
        out.push(Variant {
            pos,
            reference: vec![r],
            alt: vec![BASES[alt]],
            kind: Kind::Snv,
            level: lv,
            depth: d,
            alt_count: c,
            flags: f,
            status: Status::Pending,
            note: String::new(),
        });
    }

    // Deletions.
    for (&(pos, n), &c) in &pile.dels {
        let (pos, n) = (pos as usize, n as usize);
        let d = pile.depth(pos);
        let total = c[0] + c[1];
        if d < p.min_depth.max(1) || pos + n > len {
            continue;
        }
        let af = total as f32 / d as f32;
        let Some(lv) = level(af, p) else { continue };
        // Mixed indels from nanopore reads are almost always basecaller noise.
        if nanopore && lv == Level::Mixed {
            continue;
        }
        let bases = reference[pos..pos + n].to_vec();
        let mut f = 0;
        if let Some(b) = uniform(&bases) {
            if run_around(reference, pos, pos + n, b) >= p.homopolymer {
                f |= flags::HOMOPOLYMER;
                if nanopore {
                    f |= flags::CHECK;
                }
            }
        }
        if strand_bias(c, pile.strand_depth(pos), p.strand_bias) {
            f |= flags::STRAND_BIAS;
        }
        if low_mapq(pos, d) {
            f |= flags::LOW_MAPQ;
        }
        out.push(Variant { pos, reference: bases, alt: vec![], kind: Kind::Deletion, level: lv, depth: d, alt_count: total, flags: f, status: Status::Pending, note: String::new() });
    }

    // Insertions: vote on whether there is one at a position, then on its sequence.
    let mut at = 0usize;
    let ins: Vec<_> = pile.ins.iter().collect();
    while at < ins.len() {
        let pos = ins[at].0 .0 as usize;
        let mut end = at;
        let (mut total, mut strands) = (0u32, [0u32; 2]);
        let mut best: (&[u8], u32) = (&[], 0);
        while end < ins.len() && ins[end].0 .0 as usize == pos {
            let c = ins[end].1;
            total += c[0] + c[1];
            strands[0] += c[0];
            strands[1] += c[1];
            if c[0] + c[1] > best.1 {
                best = (&ins[end].0 .1, c[0] + c[1]);
            }
            end += 1;
        }
        at = end;
        // Depth across the junction: reads covering both flanking bases.
        let d = if pos == 0 { pile.depth(0) } else { pile.depth(pos - 1).min(pile.depth(pos % len)) };
        if d < p.min_depth.max(1) {
            continue;
        }
        let af = total as f32 / d as f32;
        let Some(lv) = level(af, p) else { continue };
        // Mixed indels from nanopore reads are almost always basecaller noise.
        if nanopore && lv == Level::Mixed {
            continue;
        }
        let seq = best.0.to_vec();
        let mut f = 0;
        if let Some(b) = uniform(&seq) {
            let touching = (pos > 0 && reference[pos - 1] == b) || (pos < len && reference[pos] == b);
            if touching && run_around(reference, pos, pos, b) + seq.len() >= p.homopolymer {
                f |= flags::HOMOPOLYMER;
                if nanopore {
                    f |= flags::CHECK;
                }
            }
        }
        if strand_bias(strands, pile.strand_depth(pos % len), p.strand_bias) {
            f |= flags::STRAND_BIAS;
        }
        out.push(Variant { pos, reference: vec![], alt: seq, kind: Kind::Insertion, level: lv, depth: d, alt_count: total, flags: f, status: Status::Pending, note: String::new() });
    }

    finish(reference, out, &pile.coverage(), p)
}

/// Sort, add gaps, fold variants at gap edges into the gap, merge close changes.
fn finish(reference: &[u8], mut out: Vec<Variant>, depth: &[u32], p: &CallParams) -> Vec<Variant> {
    let gaps = gaps(depth, p);
    out.retain(|v| !gaps.iter().any(|&(s, e)| v.end() + p.merge >= s && v.pos <= e + p.merge));
    for &(s, e) in &gaps {
        let mean = depth[s..e].iter().map(|&d| d as u64).sum::<u64>() / (e - s) as u64;
        out.push(Variant {
            pos: s,
            reference: reference[s..e].to_vec(),
            alt: vec![],
            kind: Kind::Gap,
            level: Level::Mutation,
            depth: mean as u32,
            alt_count: 0,
            flags: 0,
            status: Status::Pending,
            note: String::new(),
        });
    }
    out.sort_by(|a, b| (a.pos, a.reference.len(), a.kind as u8).cmp(&(b.pos, b.reference.len(), b.kind as u8)));
    merge(reference, out, p.merge)
}

/// Merge mutation-level changes (not held back, not gaps) that are within `window` bases of
/// each other into one complex change, so a codon swap reads `ACG→TTA`.
fn merge(reference: &[u8], vs: Vec<Variant>, window: usize) -> Vec<Variant> {
    let mergeable = |v: &Variant| v.level == Level::Mutation && v.kind != Kind::Gap && !v.held();
    let mut out: Vec<Variant> = Vec::with_capacity(vs.len());
    for v in vs {
        if let Some(last) = out.last_mut() {
            if mergeable(last) && mergeable(&v) && v.pos >= last.end() && v.pos - last.end() < window && !(v.pos == last.end() && v.kind == Kind::Insertion && last.kind == Kind::Insertion) {
                let mut alt = last.alt.clone();
                alt.extend_from_slice(&reference[last.end()..v.pos]);
                alt.extend_from_slice(&v.alt);
                last.reference = reference[last.pos..v.end()].to_vec();
                last.alt = alt;
                last.kind = Kind::Complex;
                last.depth = last.depth.min(v.depth);
                last.alt_count = last.alt_count.min(v.alt_count);
                last.flags |= v.flags;
                continue;
            }
        }
        out.push(v);
    }
    out
}

// ---- Sanger ---------------------------------------------------------------------------------

/// One trace aligned to the reference. `hit` aligns `trace.bases[trim.0..trim.1]`.
pub struct AlignedTrace<'a> {
    pub trace: &'a Trace,
    pub trim: (usize, usize),
    pub hit: &'a Hit,
}

#[derive(Clone, Copy, Debug)]
struct Obs {
    /// A C G T, or `-` for a deletion.
    base: u8,
    qual: u8,
    secondary: Option<(u8, f32)>,
}

/// For each aligned trace, walk its alignment: `f(ref_pos, call_index_or_none, ins)`.
/// Positions are folded onto the reference. Call indices are into the trace as sequenced.
pub fn walk_trace(t: &AlignedTrace, len: usize, mut f: impl FnMut(usize, Option<usize>, &[usize])) {
    let n = t.trim.1 - t.trim.0;
    let idx = |j: usize| if t.hit.reverse { t.trim.0 + (n - 1 - j) } else { t.trim.0 + j };
    let (mut r, mut j) = (t.hit.ref_start, 0usize);
    for &(op, k) in t.hit.cigar.ops() {
        let k = k as usize;
        match op {
            Op::Match | Op::Mismatch => {
                for _ in 0..k {
                    f(r % len, Some(idx(j)), &[]);
                    r += 1;
                    j += 1;
                }
            }
            Op::Del => {
                for _ in 0..k {
                    f(r % len, None, &[]);
                    r += 1;
                }
            }
            Op::Ins => {
                let calls: Vec<usize> = (j..j + k).map(idx).collect();
                f(r % len, None, &calls);
                j += k;
            }
            Op::SoftClip => j += k,
        }
    }
}

fn iupac(a: u8, b: u8) -> u8 {
    let mut s = [a, b];
    s.sort();
    match &s {
        b"AG" => b'R',
        b"CT" => b'Y',
        b"CG" => b'S',
        b"AT" => b'W',
        b"GT" => b'K',
        b"AC" => b'M',
        _ => a,
    }
}

/// Call variants from aligned Sanger traces.
pub fn call_traces(reference: &[u8], traces: &[AlignedTrace], p: &CallParams) -> Vec<Variant> {
    let len = reference.len();
    let mut obs: Vec<Vec<Obs>> = vec![Vec::new(); len];
    let mut ins: std::collections::BTreeMap<usize, Vec<(Vec<u8>, u8)>> = Default::default();
    for t in traces {
        let tr = t.trace;
        let base_at = |i: usize| if t.hit.reverse { complement(tr.bases[i]) } else { tr.bases[i] };
        let mut last_q = 0u8;
        walk_trace(t, len, |r, call, inserted| {
            if !inserted.is_empty() {
                let s: Vec<u8> = inserted.iter().map(|&i| base_at(i)).collect();
                let q = inserted.iter().map(|&i| tr.quals[i]).min().unwrap_or(0);
                ins.entry(r).or_default().push((s, q));
                return;
            }
            match call {
                Some(i) => {
                    last_q = tr.quals[i];
                    let sec = tr.secondary(i).map(|(b, f)| (if t.hit.reverse { complement(b) } else { b }, f));
                    obs[r].push(Obs { base: base_at(i), qual: tr.quals[i], secondary: sec });
                }
                None => obs[r].push(Obs { base: b'-', qual: last_q, secondary: None }),
            }
        });
    }

    let mut out: Vec<Variant> = Vec::new();
    for pos in 0..len {
        let o = &obs[pos];
        if (o.len() as u32) < p.min_depth.max(1) {
            continue;
        }
        let good: Vec<&Obs> = o.iter().filter(|x| x.qual >= p.min_qual).collect();
        if good.is_empty() {
            continue;
        }
        let r = reference[pos];
        let single = if o.len() == 1 { flags::SINGLE_READ } else { 0 };
        // Majority call among good observations.
        let mut tally: Vec<(u8, u32)> = Vec::new();
        for x in &good {
            match tally.iter_mut().find(|t| t.0 == x.base) {
                Some(t) => t.1 += 1,
                None => tally.push((x.base, 1)),
            }
        }
        tally.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        let (top, c) = tally[0];
        let depth = o.len() as u32;
        if top != r && c * 2 > good.len() as u32 && top != b'N' {
            if top == b'-' {
                match out.last_mut() {
                    Some(v) if v.kind == Kind::Deletion && v.end() == pos && v.level == Level::Mutation => v.reference.push(r),
                    _ => out.push(Variant { pos, reference: vec![r], alt: vec![], kind: Kind::Deletion, level: Level::Mutation, depth, alt_count: c, flags: single, status: Status::Pending, note: String::new() }),
                }
            } else if BASES.contains(&top) {
                out.push(Variant { pos, reference: vec![r], alt: vec![top], kind: Kind::Snv, level: Level::Mutation, depth, alt_count: c, flags: single, status: Status::Pending, note: String::new() });
            }
            continue;
        }
        // Mixed: a strong secondary peak in a good call.
        let mixed: Vec<u8> = good
            .iter()
            .filter_map(|x| x.secondary.filter(|&(b, f)| f >= p.mixed_peak && b != x.base && x.base != b'-').map(|(b, _)| iupac(x.base, b)))
            .collect();
        if !mixed.is_empty() && BASES.contains(&r) {
            out.push(Variant { pos, reference: vec![r], alt: vec![mixed[0]], kind: Kind::Snv, level: Level::Mixed, depth, alt_count: mixed.len() as u32, flags: single, status: Status::Pending, note: String::new() });
        }
    }
    for (pos, list) in ins {
        let covering = obs.get(pos).map_or(0, |o| o.len()).max(obs.get(pos.wrapping_sub(1)).map_or(0, |o| o.len()));
        let good: Vec<&(Vec<u8>, u8)> = list.iter().filter(|x| x.1 >= p.min_qual).collect();
        if good.is_empty() || good.len() * 2 <= covering {
            continue;
        }
        out.push(Variant {
            pos,
            reference: vec![],
            alt: good[0].0.clone(),
            kind: Kind::Insertion,
            level: Level::Mutation,
            depth: covering as u32,
            alt_count: good.len() as u32,
            flags: if covering == 1 { flags::SINGLE_READ } else { 0 },
            status: Status::Pending,
            note: String::new(),
        });
    }
    out.sort_by_key(|v| (v.pos, v.reference.len()));
    let out = merge(reference, out, p.merge);
    merge_mixed(reference, out, p.merge)
}

/// Runs of three or more mixed calls close together (a heterozygous indel makes the trace
/// double from that point on) become one mixed region.
fn merge_mixed(reference: &[u8], vs: Vec<Variant>, window: usize) -> Vec<Variant> {
    let mut out: Vec<Variant> = Vec::new();
    let mut run: Vec<Variant> = Vec::new();
    let flush = |run: &mut Vec<Variant>, out: &mut Vec<Variant>| {
        if run.len() >= 3 {
            let (s, e) = (run[0].pos, run.last().unwrap().end());
            let mut alt = reference[s..e].to_vec();
            for v in run.iter() {
                alt[v.pos - s] = v.alt[0];
            }
            out.push(Variant {
                pos: s,
                reference: reference[s..e].to_vec(),
                alt,
                kind: Kind::Complex,
                level: Level::Mixed,
                depth: run.iter().map(|v| v.depth).min().unwrap(),
                alt_count: run.iter().map(|v| v.alt_count).min().unwrap(),
                flags: run.iter().fold(0, |f, v| f | v.flags),
                status: Status::Pending,
                note: format!("{} mixed positions", run.len()),
            });
        } else {
            out.append(run);
        }
        run.clear();
    };
    for v in vs {
        let mixed_snv = v.level == Level::Mixed && v.kind == Kind::Snv;
        if mixed_snv && run.last().is_some_and(|l: &Variant| v.pos - l.end() < window) {
            run.push(v);
            continue;
        }
        flush(&mut run, &mut out);
        if mixed_snv {
            run.push(v);
        } else {
            out.push(v);
        }
    }
    flush(&mut run, &mut out);
    out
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
        Hit { ref_start: start, ref_end: start + c.ref_len(), reverse, query_start: 0, query_end: c.query_len(), cigar: c, score: 0, mapq: 60, supplementary: false }
    }

    fn random(n: usize, seed: u64) -> Vec<u8> {
        let mut rng = crate::seq::align::simulate::Rng::new(seed);
        (0..n).map(|_| rng.base()).collect()
    }

    /// Add `read` (as on the forward strand) as if sequenced from `reverse`.
    fn add(pile: &mut Pileup, reference: &[u8], read: &[u8], h: &Hit) {
        let r = if h.reverse { crate::seq::align::revcomp(read) } else { read.to_vec() };
        pile.add(reference, &r, &[], h);
    }

    #[test]
    fn calls_mutations_mixtures_and_ignores_noise() {
        let reference = random(400, 1);
        let mut pile = Pileup::new(400, false);
        for i in 0..40 {
            let mut r = reference.clone();
            r[100] = if r[100] == b'A' { b'C' } else { b'A' };
            if i < 15 {
                r[200] = if r[200] == b'G' { b'T' } else { b'G' };
            }
            if i == 3 {
                r[300] = complement(r[300]);
            }
            add(&mut pile, &reference, &r, &hit(0, &[(Op::Match, 400)], i % 2 == 1));
        }
        let p = CallParams::for_platform(Platform::Illumina);
        let v = call_pileup(&reference, &pile, Platform::Illumina, &p);
        assert_eq!(v.len(), 2, "{v:?}");
        assert_eq!((v[0].pos, v[0].level, v[0].alt_count), (100, Level::Mutation, 40));
        assert_eq!((v[1].pos, v[1].level, v[1].alt_count), (200, Level::Mixed, 15));
    }

    #[test]
    fn homopolymer_indels_are_held_back_for_nanopore() {
        let mut reference = random(300, 2);
        reference[150..156].copy_from_slice(b"AAAAAA");
        reference[149] = b'C';
        reference[156] = b'G';
        let mut read = reference.clone();
        read.remove(152);
        let mut pile = Pileup::new(300, false);
        for i in 0..30 {
            add(&mut pile, &reference, &read, &hit(0, &[(Op::Match, 153), (Op::Del, 1), (Op::Match, 146)], i % 2 == 0));
        }
        let ont = call_pileup(&reference, &pile, Platform::Nanopore, &CallParams::for_platform(Platform::Nanopore));
        assert_eq!(ont.len(), 1);
        assert_eq!(ont[0].pos, 150, "left-normalised");
        assert!(ont[0].held());
        let ill = call_pileup(&reference, &pile, Platform::Illumina, &CallParams::for_platform(Platform::Illumina));
        assert!(!ill[0].held() && ill[0].flags & flags::HOMOPOLYMER != 0);
    }

    #[test]
    fn nearby_changes_merge_and_gaps_absorb_edges() {
        let reference = random(1000, 3);
        let mut read = reference.clone();
        for p in [500, 501, 502] {
            read[p] = complement(read[p]);
        }
        let mut pile = Pileup::new(1000, false);
        for i in 0..30 {
            // Reads cover all but 700..800; one read with a mismatch at 698 next to the gap.
            let mut r = read.clone();
            if i < 5 {
                r[698] = complement(r[698]);
            }
            add(&mut pile, &reference, &r[..700], &hit(0, &[(Op::Match, 700)], i % 2 == 0));
            add(&mut pile, &reference, &r[800..], &hit(800, &[(Op::Match, 200)], i % 2 == 0));
        }
        let mut p = CallParams::for_platform(Platform::Illumina);
        p.mixed_af = 0.1;
        let v = call_pileup(&reference, &pile, Platform::Illumina, &p);
        assert_eq!(v.len(), 2, "{v:?}");
        assert_eq!(v[0].kind, Kind::Complex);
        assert_eq!(v[0].reference, &reference[500..503]);
        assert_eq!(v[1].kind, Kind::Gap);
        assert_eq!((v[1].pos, v[1].end()), (700, 800));
    }
    #[test]
    fn sanger_calls_and_mixed_regions() {
        use crate::seq::abif;
        let reference = random(120, 4);
        let mut bases = reference[10..110].to_vec();
        bases[20] = complement(bases[20]); // ref 30
        // Secondary peaks at 60..70 (a het indel's double trace).
        let mix: Vec<(usize, u8, f32)> = (60..70).map(|i| (i, complement(bases[i]), 0.6)).collect();
        let trace = abif::read(&abif::tests::synthetic(&bases, &mix)).unwrap();
        let h = hit(10, &[(Op::Match, 100)], false);
        let t = AlignedTrace { trace: &trace, trim: (0, 100), hit: &h };
        let v = call_traces(&reference, &[t], &CallParams::for_platform(Platform::Sanger));
        assert_eq!(v.len(), 2, "{v:?}");
        assert_eq!((v[0].pos, v[0].kind, v[0].level), (30, Kind::Snv, Level::Mutation));
        assert_eq!((v[1].pos, v[1].end(), v[1].level), (70, 80, Level::Mixed));
        // The same trace read from the other strand gives the same calls.
        let rc = trace.reverse_complement();
        let mut hr = h.clone();
        hr.reverse = true;
        let t = AlignedTrace { trace: &rc, trim: (0, 100), hit: &hr };
        let w = call_traces(&reference, &[t], &CallParams::for_platform(Platform::Sanger));
        assert_eq!(v.iter().map(|x| (x.pos, x.end())).collect::<Vec<_>>(), w.iter().map(|x| (x.pos, x.end())).collect::<Vec<_>>());
    }
}
