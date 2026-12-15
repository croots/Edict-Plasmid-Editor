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
    /// cut it, and where the fragment starts in that file.
    Digest { stem: String, enzymes: Vec<usize>, start: usize },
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
            // The stored GenBank location has to follow, or a save would write the
            // old span out again.
            if let Some(location) = model::segments_location(&out.segments, strand) {
                if let Some(src) = out.source.as_mut() {
                    src.location = location;
                }
            } else {
                out.source = None;
            }
            out
        })
        .collect()
}

/// Every fragment a digest with `enzymes` leaves of one sequence, as parts. A sequence
/// no enzyme cuts comes back as a single part: the molecule itself.
pub fn digest_parts(stem: &str, seq: &[u8], circular: bool, features: &[Feature], enzyme_set: &[usize]) -> Vec<Part> {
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
            let source = if f.circular {
                Source::File { stem: stem.to_string() }
            } else {
                Source::Digest { stem: stem.to_string(), enzymes: cut_by.clone(), start: f.start }
            };
            Part {
                name: part_name(stem, f, &cut_by),
                seq: enzymes::fragment_bases(seq, f),
                features: enzymes::fragment_features(features, n, f),
                circular: f.circular,
                left,
                right,
                source,
            }
        })
        .collect()
}

/// "pUC19" for an uncut molecule, "pUC19 · BsaI 2,413" for a fragment.
fn part_name(stem: &str, f: &enzymes::Fragment, cut_by: &[usize]) -> String {
    if f.circular || cut_by.is_empty() {
        return stem.to_string();
    }
    let names: Vec<&str> = cut_by.iter().map(|&ix| enzymes::all()[ix].name).collect();
    format!("{stem} · {} {}", names.join("+"), crate::editor::thousands(f.start + 1))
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
    }

    #[test]
    fn a_sequence_no_enzyme_cuts_is_one_part() {
        let parts = digest_parts("p", b"AAAACCCCGGGGTTTT", true, &[], &[ix("BsaI")]);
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
        let parts = digest_parts("p", &seq, false, &[], &[ix("BsaI")]);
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
