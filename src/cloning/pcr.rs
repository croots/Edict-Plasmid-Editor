//! PCR: the product a primer pair gives off a template.
//!
//! This is how parts get their type IIS sites in a Golden Gate design — the site and
//! the overhang it will leave ride in on the primers' 5' tails, which do not pair with
//! the template. The product is therefore the forward primer as ordered, then the
//! template between the two binding sites, then the reverse primer as ordered on the
//! other strand; bases where a primer mismatches the template come out as the
//! primer's, because after the first round that is what is being copied.

use crate::enzymes;
use crate::model::{self, Feature};
use crate::primers::{self, Binding, Primer};

/// How far apart two binding sites may be and still give a product.
pub const MAX_PRODUCT: usize = 50_000;

/// Mismatches allowed outside the 3' end when looking for binding sites.
pub const MAX_MISMATCHES: usize = 4;

/// One product a primer pair gives.
#[derive(Clone, Debug, PartialEq)]
pub struct Amplicon {
    pub seq: Vec<u8>,
    /// Template features that fall wholly inside the product, in its coordinates, plus
    /// a `primer_bind` for each primer.
    pub features: Vec<Feature>,
    /// Where the product starts and ends on the template (top strand, `end` may pass
    /// the length on a circular template).
    pub start: usize,
    pub end: usize,
    /// Mismatches, origin-spanning and other things worth saying out loud.
    pub warnings: Vec<String>,
}

impl Amplicon {
    pub fn len(&self) -> usize {
        self.seq.len()
    }
}

/// Every product `fwd` and `rev` give off the template, shortest first.
///
/// A pair that primes in several places gives several products; the caller shows them
/// and lets the user pick. An empty result means the pair does not amplify: either a
/// primer has no binding site, or they face the wrong way.
pub fn amplify(seq: &[u8], circular: bool, features: &[Feature], fwd: &Primer, rev: &Primer) -> Vec<Amplicon> {
    let n = seq.len();
    let (fb, rb) = (fwd.binding.as_bytes(), rev.binding.as_bytes());
    if n == 0 || fb.is_empty() || rb.is_empty() {
        return Vec::new();
    }
    let forward: Vec<Binding> = primers::find_bindings(seq, circular, fb, MAX_MISMATCHES).into_iter().filter(|b| b.forward).collect();
    let reverse: Vec<Binding> = primers::find_bindings(seq, circular, rb, MAX_MISMATCHES).into_iter().filter(|b| !b.forward).collect();

    let mut out: Vec<Amplicon> = Vec::new();
    for f in &forward {
        for r in &reverse {
            // The product runs from the forward primer's 5' base to the reverse
            // primer's, which is the far end of its footprint.
            let start = f.start;
            let stop = r.start + rb.len();
            let span = if stop > start {
                stop - start
            } else if circular {
                stop + n - start
            } else {
                continue; // the primers face away from each other
            };
            if span == 0 || span > MAX_PRODUCT {
                continue;
            }
            if span < fb.len().max(rb.len()) {
                continue; // the footprints overlap: no product
            }
            out.push(assemble_product(seq, circular, features, fwd, rev, f, r, start, span));
        }
    }
    out.sort_by_key(|a| (a.len(), a.start));
    out
}

/// The product of one pair of binding sites.
#[allow(clippy::too_many_arguments)]
fn assemble_product(
    seq: &[u8],
    circular: bool,
    features: &[Feature],
    fwd: &Primer,
    rev: &Primer,
    f: &Binding,
    r: &Binding,
    start: usize,
    span: usize,
) -> Amplicon {
    let n = seq.len();
    // The template between the primers' 5' ends, with each footprint written as the
    // primer's own bases so tails and mismatches are what gets copied.
    let mut middle: Vec<u8> = (0..span).map(|i| seq[(start + i) % n]).collect();
    let fb = fwd.binding.as_bytes();
    middle[..fb.len()].copy_from_slice(fb);
    let rb = model::reverse_complement(rev.binding.as_bytes());
    let at = span - rb.len();
    middle[at..].copy_from_slice(&rb);

    let tail_f = fwd.tail.as_bytes();
    let tail_r = model::reverse_complement(rev.tail.as_bytes());
    let seq_out: Vec<u8> = [tail_f, &middle, &tail_r].concat();

    // Template features, shifted into product coordinates; the tail pushes them along.
    let offset = tail_f.len();
    let mut out_features: Vec<Feature> = features
        .iter()
        .filter_map(|feat| {
            let mut segments: Vec<(usize, usize)> = Vec::with_capacity(feat.segments.len());
            for &(s, e) in &feat.segments {
                let rel = (s + n - start) % n;
                if e <= s || rel + (e - s) > span {
                    return None;
                }
                segments.push((rel + offset, rel + (e - s) + offset));
            }
            if segments.is_empty() {
                return None;
            }
            segments.sort_unstable();
            let mut out = Feature { segments, ..feat.clone() };
            if let Some(location) = model::segments_location(&out.segments, out.strand) {
                if let Some(src) = out.source.as_mut() {
                    src.location = location;
                }
            } else {
                out.source = None;
            }
            Some(out)
        })
        .collect();

    // A primer_bind for each primer, over the whole oligo as ordered.
    let total = seq_out.len();
    out_features.push(primer_feature(fwd, 0, tail_f.len() + fb.len(), 1, total));
    out_features.push(primer_feature(rev, total - tail_r.len() - rb.len(), total, -1, total));

    let mut warnings = Vec::new();
    if !f.mismatches.is_empty() || !r.mismatches.is_empty() {
        let m = f.mismatches.len() + r.mismatches.len();
        warnings.push(format!("{m} mismatch{} between the primers and the template", if m == 1 { "" } else { "es" }));
    }
    if circular && start + span > n {
        warnings.push("The product runs through the origin".into());
    }
    Amplicon { seq: seq_out, features: out_features, start, end: start + span, warnings }
}

/// The `primer_bind` feature for a primer in the product, covering tail and all.
fn primer_feature(primer: &Primer, start: usize, end: usize, strand: i8, n: usize) -> Feature {
    let segments = enzymes::wrap_span(start as i64, end as i64, n);
    let mut qs = vec![(primers::ID_QUALIFIER, primer.id.clone())];
    if !primer.tail.is_empty() {
        qs.push((primers::TAIL_QUALIFIER, primer.tail.clone()));
    }
    qs.push((primers::BINDING_QUALIFIER, primer.binding.clone()));
    Feature::with_qualifiers(primers::KIND, &primer.name, segments, strand, qs)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn primer(name: &str, tail: &str, binding: &str) -> Primer {
        Primer { id: name.into(), name: name.into(), tail: tail.into(), binding: binding.into(), notes: String::new() }
    }

    /// A template with distinct ends to prime off.
    fn template() -> Vec<u8> {
        let mut s = b"ATGGCGAATTCGCTAGCTAA".to_vec(); // 20, forward primer sits here
        s.extend_from_slice(&b"GGGGCCCCAAAATTTT".repeat(4)); // 64 of filler
        s.extend_from_slice(b"CCTTAGGCATCGATCGTTAA"); // 20, reverse primer sits here
        s
    }

    #[test]
    fn a_pair_amplifies_the_span_between_them() {
        let seq = template();
        let f = primer("f", "", "ATGGCGAATTCG");
        // The reverse primer binds the other strand at the far end.
        let rev_site = &seq[seq.len() - 12..];
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(rev_site)).unwrap());
        let out = amplify(&seq, false, &[], &f, &r);
        assert_eq!(out.len(), 1, "{out:?}");
        assert_eq!(out[0].len(), seq.len());
        assert_eq!(out[0].seq, seq);
        assert!(out[0].warnings.is_empty(), "{:?}", out[0].warnings);
    }

    #[test]
    fn tails_ride_into_the_product() {
        let seq = template();
        // BsaI site plus a 4-base overhang on each tail, as a Golden Gate part.
        let f = primer("f", "GGTCTCAAATG", "ATGGCGAATTCG");
        let rev_site = &seq[seq.len() - 12..];
        let r = primer("r", "GGTCTCATTAA", &String::from_utf8(model::reverse_complement(rev_site)).unwrap());
        let out = amplify(&seq, false, &[], &f, &r);
        assert_eq!(out.len(), 1);
        let p = &out[0];
        assert_eq!(p.len(), seq.len() + 11 + 11);
        assert!(p.seq.starts_with(b"GGTCTCAAATG"));
        assert!(p.seq.ends_with(&model::reverse_complement(b"GGTCTCATTAA")));
        // Both tails carry a BsaI site, so the product is cut at both ends.
        let ix = enzymes::by_name("BsaI").expect("BsaI");
        assert_eq!(enzymes::find_sites(&p.seq, false, ix).len(), 2);
        // Each primer is recorded over its whole length, tail included.
        let binds: Vec<&Feature> = p.features.iter().filter(|f| f.kind == primers::KIND).collect();
        assert_eq!(binds.len(), 2);
        assert_eq!(binds[0].segments, vec![(0, 23)]);
        assert_eq!(binds[1].strand, -1);
    }

    #[test]
    fn primers_facing_away_give_nothing_on_a_linear_template() {
        let seq = template();
        // Swap the roles: each primes outwards.
        let rev_site = &seq[..12];
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(rev_site)).unwrap());
        let f = primer("f", "", std::str::from_utf8(&seq[seq.len() - 12..]).unwrap());
        assert!(amplify(&seq, false, &[], &f, &r).is_empty());
    }

    #[test]
    fn outward_primers_amplify_the_long_way_round_a_circle() {
        let seq = template();
        let rev_site = &seq[..12];
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(rev_site)).unwrap());
        let f = primer("f", "", std::str::from_utf8(&seq[seq.len() - 12..]).unwrap());
        let out = amplify(&seq, true, &[], &f, &r);
        assert_eq!(out.len(), 1, "{out:?}");
        // Right round the plasmid: the two footprints and nothing in between.
        assert_eq!(out[0].len(), 24);
        assert!(out[0].warnings.iter().any(|w| w.contains("origin")));
    }

    #[test]
    fn a_mismatching_primer_still_primes_and_is_reported() {
        let seq = template();
        // One mismatch away from the 3' end.
        let f = primer("f", "", "ATGGCAAATTCG");
        let rev_site = &seq[seq.len() - 12..];
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(rev_site)).unwrap());
        let out = amplify(&seq, false, &[], &f, &r);
        assert_eq!(out.len(), 1);
        assert!(out[0].warnings.iter().any(|w| w.contains("mismatch")), "{:?}", out[0].warnings);
        // The primer's own base is what the product carries.
        assert_eq!(&out[0].seq[..12], b"ATGGCAAATTCG");
    }

    #[test]
    fn features_inside_the_product_come_along() {
        let seq = template();
        let f = primer("f", "AAAA", "ATGGCGAATTCG");
        let rev_site = &seq[seq.len() - 12..];
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(rev_site)).unwrap());
        let features = vec![
            Feature::with_qualifiers("CDS", "inside", vec![(30, 60)], 1, vec![]),
            Feature::with_qualifiers("CDS", "outside", vec![(0, 200)], 1, vec![]),
        ];
        let out = amplify(&seq, false, &features, &f, &r);
        let p = &out[0];
        let inside = p.features.iter().find(|f| f.label == "inside").expect("inside");
        // Shifted by the 4-base tail.
        assert_eq!(inside.segments, vec![(34, 64)]);
        assert!(p.features.iter().all(|f| f.label != "outside"), "a feature running past the product is dropped");
    }
}
