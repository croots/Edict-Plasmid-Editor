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

/// The most products [`pairs`] offers, shortest first.
pub const MAX_PAIRS: usize = 200;

/// How many candidates [`pairs`] will look at per product it offers, before it decides
/// the document has too many primers for the question to make sense.
const CANDIDATE_FACTOR: usize = 25;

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


/// How long the product of one pair of binding sites would be, or `None` when the pair
/// gives nothing: on a linear template the primers face away from each other, or their
/// footprints overlap. A circular template has no such thing as facing away — the
/// polymerase comes round the origin — so the only pair that gives nothing there is one
/// whose span is shorter than the two primers even after a full turn.
///
/// The length is not capped here — a pair can span a whole genome — so callers that
/// build the product check it against [`MAX_PRODUCT`] and say so.
pub fn product_span(n: usize, circular: bool, f: &Binding, f_len: usize, r: &Binding, r_len: usize) -> Option<usize> {
    if n == 0 {
        return None;
    }
    // The product runs from the forward primer's 5' base to the reverse primer's,
    // which is the far end of its footprint. Either can be past the end of a circular
    // template — an attached primer that spans the origin is recorded that way — so
    // both come back inside it first.
    let start = f.start % n;
    let stop = match (r.start + r_len) % n {
        0 => n, // the footprint ends exactly at the origin, not before it starts
        s => s,
    };
    // Both footprints have to fit inside the span, end to end, for it to be the
    // product: a span they do not fit in is one the primers would have to overwrite
    // each other to make.
    let fits = |span: usize| (span > 0 && span >= f_len + r_len).then_some(span);
    if !circular {
        return if stop > start { fits(stop - start) } else { None };
    }
    // Round the circle from one 5' end to the other. Zero means the primers are
    // back to back, which amplifies the whole circle rather than nothing.
    let short = if stop > start { stop - start } else { stop + n - start };
    // If the primers do not fit in that span they are not facing each other at all:
    // the reverse primer's 5' end lies inside the forward primer, so each one reads
    // away from the other and right round the origin, and the bases between their
    // 5' ends come out at both ends of the product.
    fits(if short >= f_len + r_len { short } else { short + n })
}

/// The product one pair of binding sites gives, or `None` when the pair gives nothing
/// or the product would be longer than [`MAX_PRODUCT`].
/// `skip` names template features (indices into `features`) to leave out of the
/// product: the `primer_bind` features of the two primers being used, which the product
/// re-adds full length, tail and all, so carrying the template's own would annotate each
/// used primer twice.
#[allow(clippy::too_many_arguments)]
pub fn product(seq: &[u8], circular: bool, features: &[Feature], skip: &[usize], fwd: &Primer, rev: &Primer, f: &Binding, r: &Binding) -> Option<Amplicon> {
    let (fl, rl) = (fwd.binding.len(), rev.binding.len());
    let span = product_span(seq.len(), circular, f, fl, r, rl)?;
    if span > MAX_PRODUCT {
        return None;
    }
    Some(assemble_product(seq, circular, features, skip, fwd, rev, f, r, f.start, span))
}

/// One product the primers already attached to a template could give.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Pair {
    /// Indices into the attached list the pair came from.
    pub fwd: usize,
    pub rev: usize,
    /// Where the product starts on the template, and how long it is.
    pub start: usize,
    pub len: usize,
    /// It runs through the origin of a circular template.
    pub through_origin: bool,
    /// It is longer than [`MAX_PRODUCT`], so it is offered only as a note.
    pub too_long: bool,
}

/// Every product the primers attached to a template could give, shortest first.
///
/// This is what the cloning tools offer: a primer that is attached is already known to
/// bind, and its strand says which end of a product it makes, so the pairs follow from
/// the document rather than from the user naming a forward and a reverse primer.
pub fn pairs(seq: &[u8], circular: bool, attached: &[primers::Attached]) -> Vec<Pair> {
    let n = seq.len();
    // One binding per attached primer, built once: a document can carry hundreds.
    let bindings: Vec<Binding> = attached.iter().map(|a| binding_of(a, n)).collect();
    let mut out: Vec<Pair> = Vec::new();
    'outer: for (i, f) in attached.iter().enumerate() {
        if !f.forward {
            continue;
        }
        for (j, r) in attached.iter().enumerate() {
            if r.forward {
                continue;
            }
            let (fb, rb) = (&bindings[i], &bindings[j]);
            let Some(len) = product_span(n, circular, fb, f.binding.len(), rb, r.binding.len()) else { continue };
            out.push(Pair {
                fwd: i,
                rev: j,
                start: fb.start,
                len,
                through_origin: circular && fb.start + len > n,
                too_long: len > MAX_PRODUCT,
            });
            // Past this many the question is no longer "which product?": stop rather
            // than walking the whole square of a heavily annotated genome.
            if out.len() >= MAX_PAIRS * CANDIDATE_FACTOR {
                break 'outer;
            }
        }
    }
    out.sort_by_key(|p| (p.len, p.start));
    out.truncate(MAX_PAIRS);
    out
}

/// The product one [`Pair`] gives, with the attached primers' tails along for the ride.
pub fn amplify_pair(seq: &[u8], circular: bool, features: &[Feature], attached: &[primers::Attached], pair: &Pair) -> Option<Amplicon> {
    let (f, r) = (attached.get(pair.fwd)?, attached.get(pair.rev)?);
    let n = seq.len();
    // The product re-adds these two primers over their whole oligos, so the template's
    // own `primer_bind` features for them are left out rather than doubled up.
    let skip = [f.feature, r.feature];
    product(seq, circular, features, &skip, &primer_of(f), &primer_of(r), &binding_of(f, n), &binding_of(r, n))
}

/// The binding footprint of an attached primer, as a [`Binding`] of the stored primer's
/// own length: that is what the product is built from, so the span has to be measured
/// over the same bases. A footprint of a different length (the document was edited after
/// the primer was attached, or the `primer_bind` came from another program) lines up by
/// its 3' end, exactly as [`primers::attached`] reads its mismatches.
fn binding_of(a: &primers::Attached, n: usize) -> Binding {
    let bl = a.binding.len();
    // A reverse primer's 3' end is already at `start`, so only a forward one moves.
    let start = if a.forward && bl != a.len && n > 0 {
        (a.start as i64 + a.len as i64 - bl as i64).rem_euclid(n as i64) as usize
    } else {
        a.start
    };
    Binding {
        start,
        forward: a.forward,
        // Positions in the primer, which only the mismatch warning reads.
        mismatches: (0..a.mismatches.len()).collect(),
    }
}

/// An attached primer as a library primer, so it can be amplified with.
fn primer_of(a: &primers::Attached) -> Primer {
    Primer {
        id: a.id.clone().unwrap_or_default(),
        name: a.name.clone(),
        tail: a.tail.clone(),
        binding: a.binding.clone(),
        notes: String::new(),
    }
}

/// The product of one pair of binding sites.
#[allow(clippy::too_many_arguments)]
fn assemble_product(
    seq: &[u8],
    circular: bool,
    features: &[Feature],
    skip: &[usize],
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
        .enumerate()
        .filter(|(i, _)| !skip.contains(i))
        .filter_map(|(_, feat)| {
            let mut segments: Vec<(usize, usize)> = Vec::with_capacity(feat.segments.len());
            // Whether the primers left some of the feature behind at either end, so
            // the product can say that it holds only part of it, and how much of it
            // the product holds against its whole length.
            let (mut cut_front, mut cut_back) = (false, false);
            let (mut retained, mut full) = (0usize, 0usize);
            for &(s, e) in &feat.segments {
                if e <= s {
                    continue;
                }
                full += e - s;
                // The product may run through the origin, so each segment is tried
                // where it lies and one turn further on; whatever the primers copied
                // is kept, cut off where they stop.
                for k in [0, n] {
                    let (lo, hi) = ((s + k).max(start), (e + k).min(start + span));
                    if hi > lo {
                        cut_front |= s + k < start;
                        cut_back |= e + k > start + span;
                        retained += hi - lo;
                        segments.push((lo - start + offset, hi - start + offset));
                    }
                }
            }
            if segments.is_empty() {
                return None;
            }
            // A feature the product only holds part of is still worth having — a CDS
            // whose stop codon the reverse primer replaced is the same CDS — but a
            // stub the primers only clipped the edge of (a neighbouring gene's lone
            // stop codon, say) is dropped rather than carried over as its own feature.
            if (cut_front || cut_back) && !model::keep_partial(retained, full) {
                return None;
            }
            segments.sort_unstable();
            segments.dedup();
            let mut merged: Vec<(usize, usize)> = Vec::with_capacity(segments.len());
            for seg in segments {
                match merged.last_mut() {
                    Some(last) if last.1 >= seg.0 => last.1 = last.1.max(seg.1),
                    _ => merged.push(seg),
                }
            }
            let mut out = Feature { segments: merged, ..feat.clone() };
            let (front, back) = feat.cuts();
            out.set_cuts((front || cut_front, back || cut_back));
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
    // The primers read away from each other past one another's 5' ends, so the bases
    // between those ends are copied by both and come out at both ends of the product.
    if span > n {
        let over = span - n;
        warnings.push(format!("The primers overlap by {over} base{}, which the product repeats at both ends", if over == 1 { "" } else { "s" }));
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

    /// Mismatches allowed outside the 3' end when looking for binding sites.
    const MAX_MISMATCHES: usize = 4;

    /// Every product a primer pair gives off the template, shortest first: the pair
    /// search the tests drive [`product`] with. The app pairs up primers that are
    /// already attached to a document instead (see [`pairs`]).
    fn amplify(seq: &[u8], circular: bool, features: &[Feature], fwd: &Primer, rev: &Primer) -> Vec<Amplicon> {
        let (fb, rb) = (fwd.binding.as_bytes(), rev.binding.as_bytes());
        if seq.is_empty() || fb.is_empty() || rb.is_empty() {
            return Vec::new();
        }
        let forward = primers::find_bindings(seq, circular, fb, MAX_MISMATCHES);
        let reverse = primers::find_bindings(seq, circular, rb, MAX_MISMATCHES);
        let mut out: Vec<Amplicon> = Vec::new();
        for f in forward.iter().filter(|b| b.forward) {
            for r in reverse.iter().filter(|b| !b.forward) {
                if let Some(a) = product(seq, circular, features, &[], fwd, rev, f, r) {
                    out.push(a);
                }
            }
        }
        out.sort_by_key(|a| (a.seq.len(), a.start));
        out
    }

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
        assert_eq!(out[0].seq.len(), seq.len());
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
        assert_eq!(p.seq.len(), seq.len() + 11 + 11);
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
        // Right round the plasmid: the two footprints and nothing in between. The
        // fixture is short enough that four mismatches find a second, spurious pair,
        // which gives a longer product; the clean one comes first.
        assert!(!out.is_empty(), "{out:?}");
        assert_eq!(out[0].seq.len(), 24);
        assert!(out[0].warnings.iter().all(|w| !w.contains("mismatch")), "{:?}", out[0].warnings);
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
    fn features_the_product_only_holds_part_of_come_along_cut_short() {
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
        // A feature the primers copied only part of is kept, cut off where they stop:
        // this is how a CDS whose stop codon the primers replaced stays a CDS.
        let outside = p.features.iter().find(|f| f.label == "outside").expect("outside");
        assert_eq!(outside.segments, vec![(4, 4 + seq.len())]);
    }

    /// The bug this guards: a CDS the reverse primer cuts into — a stop codon being
    /// changed on the way through — was dropped from the product altogether, so the
    /// tools that name a part after the feature it carries had nothing to go on.
    #[test]
    fn a_primer_landing_inside_a_feature_keeps_what_it_copied() {
        let seq = template();
        let n = seq.len();
        let f = primer("f", "", "ATGGCGAATTCG");
        // The reverse primer lands 10 bases inside a CDS that runs to the far end,
        // with a tail replacing what it leaves behind.
        let r = primer("r", "TAATAA", &String::from_utf8(model::reverse_complement(&seq[n - 30..n - 18])).unwrap());
        let cds = vec![Feature::with_qualifiers("CDS", "gfp", vec![(20, n)], 1, vec![])];
        // The fixture's filler repeats, so a mismatching primer also finds shorter,
        // spurious sites; the clean product is the longest and comes last.
        let out = amplify(&seq, false, &cds, &f, &r);
        let p = out.last().expect("product");
        assert!(p.warnings.is_empty(), "{:?}", p.warnings);
        let kept = p.features.iter().find(|f| f.label == "gfp").expect("the CDS survives the primer");
        // From its own start to where the primer stopped copying, and no further.
        assert_eq!(kept.segments, vec![(20, n - 18)]);
        assert_eq!(kept.kind, "CDS");
        // Its start is the CDS's own; its end is where the primer cut it off, which
        // the product says in GenBank's own terms.
        assert_eq!(kept.cuts(), (false, true));
    }
    /// Attach a primer to a template, the way the Primers pane does. Exact sites only,
    /// so these fixtures attach one feature per site and not the loose near-matches a
    /// short primer finds in any short template.
    fn attach(seq: &[u8], circular: bool, p: &Primer) -> Vec<Feature> {
        let n = seq.len();
        primers::find_bindings(seq, circular, p.binding.as_bytes(), 0)
            .iter()
            .map(|b| primers::feature(p, b, n))
            .collect()
    }

    #[test]
    fn attached_primers_pair_up_by_their_strands() {
        let seq = template();
        let f = primer("f", "", "ATGGCGAATTCG");
        let rev_site = &seq[seq.len() - 12..];
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(rev_site)).unwrap());
        let mut features = attach(&seq, false, &f);
        features.extend(attach(&seq, false, &r));
        let attached = primers::attached(&seq, false, &features);
        assert_eq!(attached.len(), 2);
        let found = pairs(&seq, false, &attached);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].len, seq.len());
        assert!(!found[0].through_origin && !found[0].too_long);
        let p = amplify_pair(&seq, false, &features, &attached, &found[0]).expect("product");
        assert_eq!(p.seq, seq);
        // Each used primer is annotated once, not twice: the template already carries a
        // `primer_bind` for it, and the product adds its own, so the template's is left
        // out rather than doubling up.
        for name in ["f", "r"] {
            let n = p.features.iter().filter(|x| x.kind == primers::KIND && x.label == name).count();
            assert_eq!(n, 1, "{name} should be attached once, not {n} times: {:?}", p.features);
        }
    }

    /// The bug this guards: a primer attached to a template carries its own
    /// `primer_bind`, and the product carries the primer again over its whole oligo —
    /// tail and all. Carrying both annotated each used primer twice, once short and
    /// once full length; now only the product's full-length one survives.
    #[test]
    fn a_used_primer_is_not_annotated_twice() {
        let seq = template();
        // Tails that carry the primer past the template, so the two annotations differ
        // in length and the duplicate would be plain to see.
        let f = primer("f", "GGGGG", "ATGGCGAATTCG");
        let rev_site = &seq[seq.len() - 12..];
        let r = primer("r", "CCCCC", &String::from_utf8(model::reverse_complement(rev_site)).unwrap());
        let mut features = attach(&seq, false, &f);
        features.extend(attach(&seq, false, &r));
        let attached = primers::attached(&seq, false, &features);
        let found = pairs(&seq, false, &attached);
        let p = amplify_pair(&seq, false, &features, &attached, &found[0]).expect("product");
        let fwd: Vec<&Feature> = p.features.iter().filter(|x| x.kind == primers::KIND && x.label == "f").collect();
        assert_eq!(fwd.len(), 1, "{fwd:?}");
        // And the one that survives is the full-length one, reaching into the tail.
        assert_eq!(fwd[0].segments, vec![(0, 5 + 12)]);
    }

    /// A template feature the primers clip down to a stub — a neighbouring gene whose
    /// stop codon the amplicon just catches, say — is dropped rather than carried over
    /// as a tiny feature of its own, while a feature the product mostly holds stays.
    #[test]
    fn a_feature_clipped_to_a_stub_is_dropped() {
        let seq = template();
        let n = seq.len();
        let f = primer("f", "", "ATGGCGAATTCG");
        // The reverse primer lands inside the template, so the product is a sub-span
        // and features reaching past its 3' end are clipped there.
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(&seq[n - 30..n - 18])).unwrap());
        let features = vec![
            // A neighbour reaching only 2 bases into the product's 3' end: a stub.
            Feature::with_qualifiers("CDS", "neighbour", vec![(n - 20, n - 14)], 1, vec![]),
            // The target, whose last few bases the primer clips: most of it is kept.
            Feature::with_qualifiers("CDS", "target", vec![(20, n - 10)], 1, vec![]),
        ];
        // The fixture's filler repeats, so a mismatching primer finds shorter, spurious
        // sites too; the clean product is the longest and comes last.
        let out = amplify(&seq, false, &features, &f, &r);
        let p = out.last().expect("product");
        assert!(p.features.iter().all(|x| x.label != "neighbour"), "the stub is dropped: {:?}", p.features);
        let target = p.features.iter().find(|x| x.label == "target").expect("the target survives");
        assert_eq!(target.cuts(), (false, true));
    }

    /// The bug this guards: on a circular template, primers that point away from each
    /// other amplify the long way round, so the pair is offered however the user
    /// attached them — the order they were picked in never decides it.
    #[test]
    fn outward_attached_primers_amplify_round_a_circle() {
        let seq = template();
        let n = seq.len();
        // The forward primer sits at the far end, the reverse one at the start.
        let f = primer("f", "", std::str::from_utf8(&seq[n - 12..]).unwrap());
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(&seq[..12])).unwrap());
        let mut features = attach(&seq, true, &f);
        features.extend(attach(&seq, true, &r));
        let attached = primers::attached(&seq, true, &features);
        let found = pairs(&seq, true, &attached);
        assert_eq!(found.len(), 1, "{found:?}");
        assert!(found[0].through_origin);
        assert_eq!(found[0].len, 24, "the two footprints, joined through the origin");
        let p = amplify_pair(&seq, true, &features, &attached, &found[0]).expect("product");
        assert_eq!(p.seq.len(), 24);
        assert!(p.warnings.iter().any(|w| w.contains("origin")), "{:?}", p.warnings);
        // A linear template of the same bases gives nothing: there is no long way round.
        assert!(pairs(&seq, false, &primers::attached(&seq, false, &features)).is_empty());
    }

    /// A reverse primer whose footprint crosses the origin is recorded as
    /// `start + len > n`, which must not be read as a product longer than the plasmid
    /// by any more than the primers themselves overlap.
    #[test]
    fn a_primer_over_the_origin_gives_the_circle_plus_the_overlap() {
        let seq = template();
        let n = seq.len();
        // Forward primer at the start, reverse primer straddling the origin and
        // reaching 6 bases into it: each reads away from the other, so the product is
        // the whole circle with those 6 bases repeated at both ends.
        let f = Binding { start: 0, forward: true, mismatches: Vec::new() };
        let over = Binding { start: n - 6, forward: false, mismatches: Vec::new() };
        assert_eq!(product_span(n, true, &f, 20, &over, 12), Some(n + 6));
        // And the span of a pair that butts end to end is the circle exactly.
        let r = Binding { start: n - 12, forward: false, mismatches: Vec::new() };
        assert_eq!(product_span(n, true, &f, 12, &r, 12), Some(n));
    }

    /// The bug this guards: primers that read away from each other past one another's
    /// 5' ends looked like a pair facing each other over a span too short to prime,
    /// so a circular template gave no product where it should give the whole circle.
    #[test]
    fn outward_primers_that_overlap_amplify_the_whole_circle() {
        let seq = filler(2_000);
        let n = seq.len();
        // The 5' ends overlap by 8 bases: the reverse primer's is 8 bases inside the
        // forward primer's footprint, the way an around-the-horn pair is designed.
        let f = primer("f", "", std::str::from_utf8(&seq[1000..1020]).unwrap());
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(&seq[988..1008])).unwrap());
        let mut features = attach(&seq, true, &f);
        features.extend(attach(&seq, true, &r));
        let attached = primers::attached(&seq, true, &features);
        assert_eq!(attached.len(), 2);
        let found = pairs(&seq, true, &attached);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].len, n + 8, "the circle plus the 8 bases both primers cover");
        assert!(found[0].through_origin);
        let p = amplify_pair(&seq, true, &features, &attached, &found[0]).expect("product");
        assert_eq!(p.seq.len(), n + 8);
        // The repeat is real: the product starts and ends with the same 8 bases.
        assert_eq!(&p.seq[..8], &p.seq[n..]);
        assert!(p.warnings.iter().any(|w| w.contains("overlap by 8 bases")), "{:?}", p.warnings);
        // Linear, there is no way round: the primers would have to overwrite each other.
        assert!(pairs(&seq, false, &primers::attached(&seq, false, &features)).is_empty());
    }

    /// Every pair of footprints on a circle, against the rule stated for
    /// [`product_span`]: round the circle between the 5' ends, a full turn further
    /// when the primers do not fit in that span.
    #[test]
    fn the_span_round_a_circle_is_the_distance_between_the_5_prime_ends() {
        let n = 200usize;
        let (fl, rl) = (20usize, 14usize);
        for a in 0..n {
            for b in 0..n {
                let f = Binding { start: a, forward: true, mismatches: Vec::new() };
                let r = Binding { start: b, forward: false, mismatches: Vec::new() };
                let short = match (b + rl) % n {
                    0 => n - a,
                    s if s > a => s - a,
                    s => s + n - a,
                };
                let want = if short >= fl + rl { short } else { short + n };
                assert_eq!(product_span(n, true, &f, fl, &r, rl), Some(want), "f at {a}, r at {b}");
            }
        }
    }

    #[test]
    fn primers_that_overlap_each_other_give_nothing() {
        let n = 100;
        let f = Binding { start: 10, forward: true, mismatches: Vec::new() };
        let r = Binding { start: 15, forward: false, mismatches: Vec::new() };
        // 20 bases of forward primer and 12 of reverse in a 27-base span: the reverse
        // primer would be written over the forward one.
        assert_eq!(product_span(n, false, &f, 20, &r, 12), None);
        // Butted up end to end is the shortest pair that does work.
        let r = Binding { start: 30, forward: false, mismatches: Vec::new() };
        assert_eq!(product_span(n, false, &f, 20, &r, 12), Some(32));
    }

    /// A footprint that no longer matches the stored primer (the document was edited
    /// after the primer was attached) lines up by its 3' end, and the offered length
    /// is the length the product really comes out as.
    #[test]
    fn a_footprint_of_another_length_still_measures_the_product() {
        let seq = template();
        let n = seq.len();
        let f = primer("f", "", std::str::from_utf8(&seq[..12]).unwrap());
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(&seq[n - 12..])).unwrap());
        let mut features = attach(&seq, false, &f);
        features.extend(attach(&seq, false, &r));
        // Shrink the forward feature's footprint to 8 bases, 3' end unmoved.
        features[0].segments = vec![(4, 12)];
        let attached = primers::attached(&seq, false, &features);
        let found = pairs(&seq, false, &attached);
        assert_eq!(found.len(), 1, "{found:?}");
        let p = amplify_pair(&seq, false, &features, &attached, &found[0]).expect("product");
        assert_eq!(found[0].len, p.seq.len(), "the offered length is the product's own");
        assert_eq!(p.seq.len(), seq.len());
    }

    /// Pseudorandom bases, so a long template holds no repeat for a primer to bind
    /// a second time.
    fn filler(len: usize) -> Vec<u8> {
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        (0..len)
            .map(|_| {
                x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    #[test]
    fn a_pair_too_far_apart_is_offered_but_not_amplified() {
        // A circle longer than the PCR limit, primed at each end: the only product
        // the pair could give is the whole circle.
        let seq = filler(MAX_PRODUCT + 500);
        let n = seq.len();
        let f = primer("f", "", std::str::from_utf8(&seq[..24]).unwrap());
        let r = primer("r", "", &String::from_utf8(model::reverse_complement(&seq[n - 24..])).unwrap());
        let mut features = attach(&seq, true, &f);
        features.extend(attach(&seq, true, &r));
        let attached = primers::attached(&seq, true, &features);
        assert_eq!(attached.len(), 2, "each primer binds the circle once");
        let found = pairs(&seq, true, &attached);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].len, n);
        assert!(found[0].too_long, "{:?}", found[0]);
        assert!(amplify_pair(&seq, true, &features, &attached, &found[0]).is_none());
    }

}
