//! Cloning reactions, with no UI: the parts that go into a reaction, the products
//! that come out, and the arithmetic in between.
//!
//! A [`Part`] is one piece of double-stranded DNA with a sticky end at each side.
//! [`pcr`] makes parts by amplifying a template, [`golden_gate`] works out which
//! parts can ligate and in what orders, and [`product`] turns an assembly back into
//! a sequence with its features carried over.
//!
//! Positions follow the rest of the app: top-strand coordinates, and a `Part`'s `seq`
//! is its top strand including whichever of its overhangs falls inside it (see
//! [`crate::enzymes::fragment_overhangs`]).

pub mod golden_gate;
pub mod pcr;
pub mod product;

use crate::enzymes::{self, Overhang};
use crate::model::{self, Feature};

/// Where a part came from, for naming products and showing their make-up.
#[derive(Clone, Debug, PartialEq)]
pub enum Source {
    /// A whole open document or file, uncut.
    File { stem: String },
    /// One fragment of a digest: the file it came from, the enzymes in the mix that
    /// cut it, where the fragment starts in the molecule that was cut, and which bases
    /// of the file it covers (1-based and inclusive, wrapped round the origin).
    ///
    /// The last two differ when what went in the mix is a PCR product of the file: the
    /// digest is drawn in the product's own coordinates, while the fragment is named
    /// for the stretch of the file it carries, which is what tells two products of one
    /// plasmid apart.
    Digest { stem: String, enzymes: Vec<usize>, start: usize, span: (usize, usize) },
}

impl Source {
    /// The file the part is ultimately made of.
    pub fn stem(&self) -> &str {
        match self {
            Source::File { stem } | Source::Digest { stem, .. } => stem,
        }
    }

    /// The file it came from as a product's name says it: without the marker put on
    /// an amplicon's stem, which is there for reading a parts list rather than for
    /// naming the files a reaction makes.
    pub fn file_stem(&self) -> &str {
        let stem = self.stem();
        stem.strip_suffix(AMPLICON_SUFFIX).filter(|s| !s.is_empty()).unwrap_or(stem)
    }
}

/// What a tool adds to a file's stem when what goes in the mix is a PCR product of
/// that file rather than the file itself.
pub const AMPLICON_SUFFIX: &str = "-pcr";

/// Where the molecule being cut sits on the file it was copied from.
///
/// A PCR product is not the molecule the user has a map of: its coordinates begin in a
/// primer tail, which is on no template at all, and two products of one plasmid both
/// begin at base 1. A digest of a copy therefore carries this along, so that each
/// fragment can be named for the stretch of the file it holds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Copied {
    /// How long the file is, which is what positions on it wrap round.
    pub len: usize,
    /// Where the copied stretch begins on the file, top strand.
    pub from: usize,
    /// Bases at the front of the copy that are on no template: the forward primer's
    /// tail, which the product carries but the file does not.
    pub lead: usize,
    /// How much of the copy is the file's own, the tails at either end aside.
    pub span: usize,
}

impl Copied {
    /// Which bases of the file a `[start, end)` stretch of the copy covers: 1-based,
    /// inclusive, and wrapped round the origin. A stretch that is all primer tail
    /// holds no base of the file, and comes back as the one base it abuts.
    pub fn trace(&self, start: usize, end: usize) -> (usize, usize) {
        if self.len == 0 {
            return (1, 1);
        }
        // The last base of the copy that the file has one of: past it there is only
        // the reverse primer's tail.
        let last = self.lead + self.span.max(1) - 1;
        let lo = start.clamp(self.lead, last);
        let hi = end.clamp(lo + 1, last + 1);
        let base = |i: usize| (self.from + i - self.lead) % self.len + 1;
        (base(lo), base(hi - 1))
    }
}

/// One piece of DNA in a reaction.
#[derive(Clone, Debug, PartialEq)]
pub struct Part {
    /// How the part is listed: "pUC19 · BsaI 1–2,412".
    pub name: String,
    /// The top strand, 5'→3'.
    pub seq: Vec<u8>,
    /// In the part's own coordinates.
    pub features: Vec<Feature>,
    /// An uncut circle, which has no ends to ligate.
    pub circular: bool,
    /// The sticky end on the left of the top strand; `None` when blunt, or at the end
    /// of a linear molecule.
    pub left: Option<Overhang>,
    pub right: Option<Overhang>,
    pub source: Source,
}

impl Part {
    /// The same part read from the other strand: its ends swap and its features turn
    /// round. A part is flipped when an assembly uses it in reverse.
    pub fn flipped(&self) -> Part {
        Part {
            name: self.name.clone(),
            seq: model::reverse_complement(&self.seq),
            features: flip_features(&self.features, self.seq.len()),
            circular: self.circular,
            left: self.right.as_ref().map(Overhang::flipped),
            right: self.left.as_ref().map(Overhang::flipped),
            source: self.source.clone(),
        }
    }

    /// Whether any of `enzymes` (indices into [`enzymes::all`]) still recognises the
    /// part. A product that does is cut again, so it is not what comes out of the
    /// reaction.
    pub fn recut_by(&self, enzymes: &[usize]) -> Vec<usize> {
        enzymes.iter().copied().filter(|&ix| !enzymes::find_sites(&self.seq, self.circular, ix).is_empty()).collect()
    }
}

/// `features` read from the other strand of a molecule `len` bases long: every span
/// mirrored, the spans back in ascending order, and the strand reversed.
pub fn flip_features(features: &[Feature], len: usize) -> Vec<Feature> {
    features
        .iter()
        .map(|f| {
            let mut segments: Vec<(usize, usize)> =
                f.segments.iter().map(|&(s, e)| (len.saturating_sub(e), len.saturating_sub(s))).collect();
            segments.sort_unstable();
            let strand = -f.strand;
            let mut out = Feature { kind: f.kind.clone(), label: f.label.clone(), segments, strand, source: f.source.clone() };
            // The stored GenBank location has to follow, or a save would write the old
            // span out again. An end cut off is still cut off, at the other end of the
            // molecule now, so the `<` and `>` swap over with the bases.
            let (front, back) = f.cuts();
            out.set_cuts((back, front));
            out
        })
        .collect()
}

/// Every fragment a digest with `enzymes` leaves of one sequence, as parts. A sequence
/// no enzyme cuts comes back as a single part: the molecule itself.
///
/// `copied` says where `seq` sits on the file named by `stem`, for a digest of a PCR
/// product; `None` when the file itself is what is being cut.
pub fn digest_parts(
    stem: &str,
    seq: &[u8],
    circular: bool,
    features: &[Feature],
    enzyme_set: &[usize],
    copied: Option<Copied>,
) -> Vec<Part> {
    let n = seq.len();
    if n == 0 {
        return Vec::new();
    }
    let mut sites: Vec<enzymes::Site> = enzyme_set.iter().flat_map(|&ix| enzymes::find_sites(seq, circular, ix)).collect();
    sites.sort_by_key(|s| s.start);
    let fragments = enzymes::digest(n, circular, &sites);
    let cut_by: Vec<usize> = {
        let mut v: Vec<usize> = sites.iter().map(|s| s.enzyme).collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    fragments
        .iter()
        .map(|f| {
            let (left, right) = enzymes::fragment_overhangs(seq, f);
            let bases = enzymes::fragment_bases(seq, f);
            let span = source_span(copied, n, f.start, bases.len());
            let source = if f.circular {
                Source::File { stem: stem.to_string() }
            } else {
                Source::Digest { stem: stem.to_string(), enzymes: cut_by.clone(), start: f.start, span }
            };
            Part {
                name: part_name(stem, f, &cut_by, span),
                seq: bases,
                features: enzymes::fragment_features(features, n, f),
                circular: f.circular,
                left,
                right,
                source,
            }
        })
        .collect()
}

/// "pUC19" for an uncut molecule, "pUC19 · BsaI 2,413–3,180" for a fragment: the bases
/// of the file it is made of, which is what tells one fragment from another.
fn part_name(stem: &str, f: &enzymes::Fragment, cut_by: &[usize], span: (usize, usize)) -> String {
    if f.circular || cut_by.is_empty() {
        return stem.to_string();
    }
    let names: Vec<&str> = cut_by.iter().map(|&ix| enzymes::all()[ix].name).collect();
    let (first, last) = span;
    format!("{stem} · {} {}–{}", names.join("+"), crate::editor::thousands(first), crate::editor::thousands(last))
}

/// Which bases of the file a fragment `len` long starting at `start` covers, 1-based
/// and inclusive: its own coordinates when the file itself was cut, and the stretch of
/// the file it was copied from when it comes off a PCR product.
fn source_span(copied: Option<Copied>, n: usize, start: usize, len: usize) -> (usize, usize) {
    match copied {
        Some(c) => c.trace(start, start + len),
        None if n == 0 => (1, 1),
        None => (start + 1, (start + len.max(1) - 1) % n + 1),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sequence with a BsaI site cutting out a defined 4-base overhang.
    fn ix(name: &str) -> usize {
        enzymes::by_name(name).unwrap_or_else(|| panic!("{name} missing"))
    }

    #[test]
    fn flipping_a_part_swaps_and_complements_its_ends() {
        let part = Part {
            name: "p".into(),
            seq: b"AATTGGGGCCCC".to_vec(),
            features: vec![Feature::with_qualifiers("CDS", "x", vec![(0, 4)], 1, vec![])],
            circular: false,
            left: Some(Overhang { bases: b"AATT".to_vec(), five_prime: true }),
            right: Some(Overhang { bases: b"GTAC".to_vec(), five_prime: true }),
            source: Source::File { stem: "p".into() },
        };
        let f = part.flipped();
        assert_eq!(f.seq, b"GGGGCCCCAATT");
        // The right end becomes the left, read on the other strand.
        assert_eq!(f.left.as_ref().unwrap().bases, b"GTAC");
        assert_eq!(f.right.as_ref().unwrap().bases, b"AATT");
        // A feature at the start comes out at the end, on the other strand.
        assert_eq!(f.features[0].segments, vec![(8, 12)]);
        assert_eq!(f.features[0].strand, -1);
        // And flipping twice is the identity.
        assert_eq!(f.flipped(), part);

        // An end cut off is cut off at the other end once the part is turned round.
        let mut cut = part.clone();
        cut.features[0].set_cuts((true, false));
        let f = cut.flipped();
        assert_eq!(f.features[0].cuts(), (false, true));
        assert_eq!(f.flipped().features[0].cuts(), (true, false));
    }

    #[test]
    fn a_sequence_no_enzyme_cuts_is_one_part() {
        let parts = digest_parts("p", b"AAAACCCCGGGGTTTT", true, &[], &[ix("BsaI")], None);
        assert_eq!(parts.len(), 1);
        assert!(parts[0].circular);
        assert_eq!(parts[0].name, "p");
        assert!(parts[0].left.is_none() && parts[0].right.is_none());
    }

    #[test]
    fn digest_parts_carry_the_overhangs_the_enzyme_leaves() {
        // BsaI is GGTCTC(1/5): it cuts 1 past the site on the top strand and 5 past it
        // on the bottom, leaving a 4-base 5' overhang.
        let seq = b"TTTTGGTCTCAAAAACCCCCCCCCCGGGGGGGGGGTTTTT".to_vec();
        let parts = digest_parts("p", &seq, false, &[], &[ix("BsaI")], None);
        assert_eq!(parts.len(), 2);
        // The cut's top boundary is 1 base past the site, so the overhang is the 4
        // bases after it, which open the downstream fragment.
        let right = parts[0].right.as_ref().expect("cut end");
        assert!(right.five_prime);
        assert_eq!(right.len(), 4);
        assert_eq!(parts[1].left.as_ref().unwrap().bases, right.bases);
        assert!(parts[1].seq.starts_with(&right.bases));
        // The outer ends are the linear molecule's own, so they have no overhang.
        assert!(parts[0].left.is_none() && parts[1].right.is_none());
        // And the fragments tile the sequence.
        assert_eq!([parts[0].seq.clone(), parts[1].seq.clone()].concat(), seq);
    }

    /// The bug this guards: two PCR products of one plasmid were both named for base
    /// 18 — where the enzyme cuts its own primer tail — which told the user nothing
    /// and nothing apart. A fragment off an amplicon is named for the bases of the
    /// plasmid it holds.
    #[test]
    fn a_fragment_off_an_amplicon_is_named_for_the_bases_of_its_template() {
        let seq = b"TTTTGGTCTCAAAAACCCCCCCCCCGGGGGGGGGGTTTTT".to_vec();
        // The product's first 4 bases are primer tail; the rest was copied from base
        // 1,000 of a 5,000 bp plasmid onwards.
        let copied = Copied { len: 5_000, from: 1_000, lead: 4, span: seq.len() - 4 };
        let parts = digest_parts("p", &seq, false, &[], &[ix("BsaI")], Some(copied));
        assert_eq!(parts.len(), 2);
        // The upstream fragment is the tail plus the site: the tail has no place on
        // the plasmid, so it is reported from the first template base it reaches.
        assert_eq!(parts[0].name, "p · BsaI 1,001–1,007");
        assert_eq!(parts[1].name, "p · BsaI 1,008–1,036");
        // The same digest of the file itself is named in the file's own coordinates.
        let own = digest_parts("p", &seq, false, &[], &[ix("BsaI")], None);
        assert_eq!(own[0].name, "p · BsaI 1–11");
        assert_eq!(own[1].name, "p · BsaI 12–40");
    }

    /// A template position wraps the origin, so a fragment of a product that runs
    /// through it is named for where it really is on the plasmid.
    #[test]
    fn traced_positions_wrap_the_origin() {
        let copied = Copied { len: 1_000, from: 990, lead: 0, span: 100 };
        // 20 bases from base 990 run off the end of the plasmid and back to its start.
        assert_eq!(copied.trace(0, 20), (991, 10));
        assert_eq!(copied.trace(10, 30), (1, 20));
        // Past the copied stretch there is no template, so the last base of it stands.
        assert_eq!(copied.trace(100, 120), (90, 90));
    }

    #[test]
    fn a_product_keeping_a_site_is_cut_again() {
        let keeps = Part {
            name: "p".into(),
            seq: b"TTTTGGTCTCAAAAATTTT".to_vec(),
            features: Vec::new(),
            circular: true,
            left: None,
            right: None,
            source: Source::File { stem: "p".into() },
        };
        assert_eq!(keeps.recut_by(&[ix("BsaI")]), vec![ix("BsaI")]);
        let clean = Part { seq: b"TTTTAAAACCCCTTTT".to_vec(), ..keeps.clone() };
        assert!(clean.recut_by(&[ix("BsaI")]).is_empty());
    }
}
