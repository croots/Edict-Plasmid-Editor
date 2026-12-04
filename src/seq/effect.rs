//! What a variant does to the features it touches: the codon and amino-acid change in a
//! coding feature, a frameshift, a stop gained or lost; or just "in ‹promoter›".

use crate::genetic_code;
use crate::model::Feature;

use super::call::{Kind, Variant};

#[derive(Clone, Debug, PartialEq)]
pub struct Effect {
    pub feature: usize,
    pub label: String,
    /// "missense R12C", "synonymous", "frameshift at codon 40", "stop gained W50*",
    /// "in-frame deletion", or the feature's kind for non-coding features.
    pub what: String,
    /// Changes the protein (or breaks a non-coding feature).
    pub severe: bool,
}

fn touches(f: &Feature, v: &Variant) -> bool {
    let (a, b) = (v.pos, v.end());
    f.segments.iter().any(|&(s, e)| if a == b { a > s && a < e } else { a < e && b > s })
}

/// Apply `v` to `seq`.
pub fn apply(seq: &[u8], v: &Variant) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len() + v.alt.len());
    out.extend_from_slice(&seq[..v.pos]);
    out.extend_from_slice(&v.alt);
    out.extend_from_slice(&seq[v.end().min(seq.len())..]);
    out
}

/// The effects of `v` on each feature it touches. Source features are skipped.
pub fn effects(seq: &[u8], features: &[Feature], v: &Variant) -> Vec<Effect> {
    let mut out = Vec::new();
    for (i, f) in features.iter().enumerate() {
        if f.kind.eq_ignore_ascii_case("source") || !touches(f, v) {
            continue;
        }
        let label = if f.label.is_empty() { f.kind.clone() } else { f.label.clone() };
        let (what, severe) = if genetic_code::is_coding(&f.kind) && f.strand != 0 && v.kind != Kind::Gap {
            coding(seq, f, v)
        } else if v.kind == Kind::Gap {
            ("missing".into(), true)
        } else {
            (f.kind.clone(), !f.kind.eq_ignore_ascii_case("misc_feature"))
        };
        out.push(Effect { feature: i, label, what, severe });
    }
    out
}

fn coding(seq: &[u8], f: &Feature, v: &Variant) -> (String, bool) {
    let (protein, codons) = genetic_code::translate(seq, f);
    let codon_of = |p: usize| codons.iter().position(|c| c.contains(&p));
    let first = (v.pos..v.end().max(v.pos + 1)).find_map(codon_of).or_else(|| v.pos.checked_sub(1).and_then(codon_of));
    let Some(ci) = first else { return ("outside the reading frame".into(), false) };
    let diff = v.alt.len() as isize - v.reference.len() as isize;
    if diff % 3 != 0 {
        return (format!("frameshift at codon {}", ci + 1), true);
    }
    if diff != 0 {
        let what = if diff > 0 { "in-frame insertion" } else { "in-frame deletion" };
        return (format!("{what} at codon {} ({} aa)", ci + 1, diff.unsigned_abs() / 3), true);
    }
    // Same length: translate the mutated sequence with the same feature.
    let mutated = apply(seq, v);
    let (after, _) = genetic_code::translate(&mutated, f);
    let changed: Vec<usize> = (0..protein.len().min(after.len())).filter(|&i| protein[i] != after[i]).collect();
    if changed.is_empty() {
        return ("synonymous".into(), false);
    }
    let parts: Vec<String> =
        changed.iter().map(|&i| format!("{}{}{}", protein[i] as char, i + 1, after[i] as char)).collect();
    let stop_gained = changed.iter().any(|&i| after[i] == b'*');
    let stop_lost = changed.iter().any(|&i| protein[i] == b'*');
    let start_lost = changed.first() == Some(&0) && protein[0] == b'M';
    let kind = if stop_gained {
        "stop gained"
    } else if stop_lost {
        "stop lost"
    } else if start_lost {
        "start lost"
    } else {
        "missense"
    };
    (format!("{kind} {}", parts.join(" ")), true)
}

/// A one-line summary for the variant table.
pub fn summary(effects: &[Effect]) -> (String, String) {
    let features = effects.iter().map(|e| e.label.as_str()).collect::<Vec<_>>().join(", ");
    let what = effects.iter().find(|e| e.severe).or(effects.first()).map(|e| e.what.clone()).unwrap_or_else(|| "intergenic".into());
    (features, what)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::call::{Level, Status};

    fn cds(s: usize, e: usize, strand: i8) -> Feature {
        Feature { kind: "CDS".into(), label: "gene".into(), segments: vec![(s, e)], strand, source: None }
    }

    fn var(pos: usize, r: &[u8], a: &[u8]) -> Variant {
        let kind = match (r.len(), a.len()) {
            (1, 1) => Kind::Snv,
            (0, _) => Kind::Insertion,
            (_, 0) => Kind::Deletion,
            _ => Kind::Complex,
        };
        Variant { pos, reference: r.to_vec(), alt: a.to_vec(), kind, level: Level::Mutation, depth: 10, alt_count: 10, flags: 0, status: Status::Pending, note: String::new() }
    }

    #[test]
    fn coding_effects() {
        //            0  3  6  9  12 15
        let seq = b"ccATGCGTTGGAAATAAcc";
        let f = vec![cds(2, 17, 1)];
        let e = |v: Variant| effects(seq, &f, &v).first().map(|e| e.what.clone()).unwrap_or_default();
        assert_eq!(e(var(5, b"C", b"T")), "missense R2C");
        assert_eq!(e(var(7, b"T", b"C")), "synonymous");
        assert_eq!(e(var(10, b"G", b"A")), "stop gained W3*");
        assert_eq!(e(var(14, b"T", b"C")), "stop lost *5Q");
        assert_eq!(e(var(6, b"G", b"")), "frameshift at codon 2");
        assert_eq!(e(var(8, b"TTG", b"")), "in-frame deletion at codon 3 (1 aa)");
        assert_eq!(e(var(3, b"T", b"C")), "start lost M1T");
        assert!(effects(seq, &f, &var(0, b"C", b"T")).is_empty());
        // Reverse strand: the same bases read backwards.
        let rc = crate::seq::align::revcomp(seq);
        let fr = vec![cds(2, 17, -1)];
        let v = var(seq.len() - 1 - 5, &[crate::seq::align::complement(b'C')], &[crate::seq::align::complement(b'T')]);
        assert_eq!(effects(&rc, &fr, &v)[0].what, "missense R2C");
    }
}
