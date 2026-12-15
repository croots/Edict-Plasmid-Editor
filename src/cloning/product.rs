//! Turning an assembly back into a sequence: the bases, the features carried over
//! from every part, and a feature marking each join.

use crate::enzymes::Overhang;
use crate::model::Feature;

use super::golden_gate::Assembly;
use super::Part;

/// The feature key a join is marked with.
pub const JUNCTION_KIND: &str = "misc_feature";

/// A finished product.
#[derive(Clone, Debug, PartialEq)]
pub struct Product {
    pub seq: Vec<u8>,
    pub features: Vec<Feature>,
    pub circular: bool,
    /// Where each part ended up: (part index, flipped, start in the product).
    pub layout: Vec<(usize, bool, usize)>,
    /// Enzymes in the mix that still recognise the product, so it is cut again rather
    /// than being what comes out of the reaction. Indices into [`crate::enzymes::all`].
    pub recut: Vec<usize>,
    /// The sticky end left at each end of a linear product, `None` where that end is
    /// blunt. Both are `None` for a circle, which has no ends at all.
    pub left: Option<Overhang>,
    pub right: Option<Overhang>,
}

impl Product {
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    /// Products worth keeping by default: a circle that the mix cannot cut again.
    /// Everything else — linear products, and circles that still carry a site — is
    /// discarded unless the user says otherwise.
    pub fn keep_by_default(&self) -> bool {
        self.circular && self.recut.is_empty()
    }
}

/// Build the product an assembly gives.
///
/// Each part contributes its own top strand, which already accounts for the overhang
/// at each join (see [`crate::enzymes::fragment_overhangs`]), so the parts concatenate
/// as they are. `mix` is the enzymes in the reaction, for the re-cut check.
pub fn build(parts: &[Part], assembly: &Assembly, mix: &[usize]) -> Product {
    let mut seq: Vec<u8> = Vec::new();
    let mut features: Vec<Feature> = Vec::new();
    let mut layout: Vec<(usize, bool, usize)> = Vec::new();

    // The outer ends of a linear product: the first part's left and the last part's
    // right, read the way the assembly uses them.
    let mut left: Option<Overhang> = None;
    let mut right: Option<Overhang> = None;

    for step in &assembly.parts {
        let part = &parts[step.part];
        let oriented = if step.flipped { part.flipped() } else { part.clone() };
        let at = seq.len();
        layout.push((step.part, step.flipped, at));
        if layout.len() == 1 {
            left = oriented.left.clone();
        }
        right = oriented.right.clone();
        for mut f in oriented.features {
            f.segments = f.segments.iter().map(|&(s, e)| (s + at, e + at)).collect();
            if let Some(location) = crate::model::segments_location(&f.segments, f.strand) {
                if let Some(src) = f.source.as_mut() {
                    src.location = location;
                }
            } else {
                f.source = None;
            }
            features.push(f);
        }
        seq.extend_from_slice(&oriented.seq);
    }

    // Mark each join. A junction sits where two parts meet: the overhang's bases are
    // the last of the upstream part for a 3' end and the first of the downstream one
    // for a 5' end, so take the span from the boundary either way.
    let n = seq.len();
    for (i, overhang) in assembly.junctions.iter().enumerate() {
        // Junction i follows part i; the last one of a circle closes back to the start.
        let boundary = if i + 1 < layout.len() { layout[i + 1].2 } else { n };
        if let Some(f) = junction_feature(overhang, boundary, n, assembly.circular) {
            features.push(f);
        }
    }

    let recut = Part {
        name: String::new(),
        seq: seq.clone(),
        features: Vec::new(),
        circular: assembly.circular,
        left: None,
        right: None,
        source: parts.first().map(|p| p.source.clone()).unwrap_or(super::Source::File { stem: String::new() }),
    }
    .recut_by(mix);

    // A circle is closed: its ends ligated to each other, so it has none left.
    if assembly.circular {
        left = None;
        right = None;
    }

    Product { seq, features, circular: assembly.circular, layout, recut, left, right }
}

/// The feature marking one join, spanning the overhang that made it.
fn junction_feature(overhang: &Overhang, boundary: usize, n: usize, circular: bool) -> Option<Feature> {
    if n == 0 {
        return None;
    }
    let k = overhang.len();
    let (start, end) = if overhang.five_prime {
        // A 5' overhang's bases open the downstream part.
        (boundary % n, (boundary % n) + k)
    } else {
        // A 3' overhang's close the upstream part.
        (boundary.saturating_sub(k), boundary)
    };
    // Through the origin of a circle the span comes in two pieces.
    let segments = if end > n {
        if !circular {
            return None;
        }
        vec![(start, n), (0, end - n)]
    } else {
        vec![(start, end)]
    };
    let label = format!("Golden Gate junction {}", overhang.text());
    Some(Feature::with_qualifiers(
        JUNCTION_KIND,
        &label,
        segments,
        0,
        vec![("note", format!("Ligated at a {}-base {} overhang", k, if overhang.five_prime { "5′" } else { "3′" }))],
    ))
}

/// How much of one file's stem a suggested name keeps.
const STEM_CHARS: usize = 12;

/// A name for a product, from the parts it is made of: the two sources joined, or the
/// first and the count beyond two.
pub fn suggested_name(parts: &[Part], assembly: &Assembly) -> String {
    let mut stems: Vec<&str> = Vec::new();
    for step in &assembly.parts {
        let stem = parts[step.part].source.file_stem();
        if !stems.contains(&stem) {
            stems.push(stem);
        }
    }
    // File stems can be long, and the name goes in a text box the user then reads and
    // edits, so each one is kept short enough to stay in it.
    let short = |s: &str| -> String {
        let mut out: String = s.chars().take(STEM_CHARS).collect();
        if out.chars().count() < s.chars().count() {
            while out.ends_with(['-', '_', '.', ' ']) {
                out.pop();
            }
        }
        out
    };
    let base = match stems.len() {
        0 => "assembly".to_string(),
        1 => short(stems[0]),
        2 => format!("{}-{}", short(stems[0]), short(stems[1])),
        n => format!("{}-{n}-parts", short(stems[0])),
    };
    if assembly.circular { base } else { format!("{base}-linear") }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cloning::{digest_parts, Source};
    use crate::enzymes;
    use crate::model;

    fn ix(name: &str) -> usize {
        enzymes::by_name(name).unwrap_or_else(|| panic!("{name} missing"))
    }

    fn part(name: &str, seq: &str, left: &str, right: &str) -> Part {
        Part {
            name: name.into(),
            seq: seq.as_bytes().to_vec(),
            features: Vec::new(),
            circular: false,
            left: Some(Overhang { bases: left.as_bytes().to_vec(), five_prime: true }),
            right: Some(Overhang { bases: right.as_bytes().to_vec(), five_prime: true }),
            source: Source::File { stem: name.into() },
        }
    }

    /// A linear product keeps the outer ends of the parts at its two ends, and a
    /// blunt one is reported as having no overhang. A circle has no ends at all.
    #[test]
    fn a_linear_product_reports_the_ends_it_is_left_with() {
        let blunt = Part { left: None, ..part("v", "AATTGGGGGGGG", "AATT", "GGCC") };
        let parts = vec![blunt, part("i", "GGCCTTTTTTTT", "GGCC", "TTAA")];
        let (out, _) = crate::cloning::golden_gate::assemble(&parts, &Default::default());
        let linear = out.iter().find(|a| !a.circular && a.parts.len() == 2).expect("a two-part linear product");
        let product = build(&parts, linear, &[]);
        assert!(!product.circular);
        // The left end came off the first part, which was blunt; the right end is the
        // last part's own overhang.
        assert!(product.left.is_none(), "{:?}", product.left);
        assert_eq!(product.right.as_ref().map(|o| o.bases.clone()), Some(b"TTAA".to_vec()));

        // Closing the same parts into a circle leaves no ends to report.
        let parts = vec![part("v", "AATTGGGGGGGG", "AATT", "GGCC"), part("i", "GGCCTTTTTTTT", "GGCC", "AATT")];
        let (out, _) = crate::cloning::golden_gate::assemble(&parts, &Default::default());
        let circle = out.iter().find(|a| a.circular).expect("a circular product");
        let product = build(&parts, circle, &[]);
        assert!(product.left.is_none() && product.right.is_none());
    }

    #[test]
    fn a_circle_is_the_parts_concatenated() {
        // Each part's top strand opens with its own 5' overhang.
        let parts = vec![part("v", "AATTGGGGGGGG", "AATT", "GGCC"), part("i", "GGCCTTTTTTTT", "GGCC", "AATT")];
        let (out, _) = crate::cloning::golden_gate::assemble(&parts, &Default::default());
        let circle = out.iter().find(|a| a.circular).expect("a circular product");
        let product = build(&parts, circle, &[]);
        assert_eq!(product.len(), 24);
        assert!(product.circular);
        // Both junctions are marked, and each covers its 4-base overhang.
        let junctions: Vec<&Feature> = product.features.iter().filter(|f| f.kind == JUNCTION_KIND).collect();
        assert_eq!(junctions.len(), 2);
        for f in junctions {
            assert_eq!(f.segments.iter().map(|&(s, e)| e - s).sum::<usize>(), 4);
        }
    }

    #[test]
    fn features_follow_their_part_and_turn_round_with_it() {
        let mut v = part("v", "AATTGGGGGGGG", "AATT", "GGCC");
        let mut i = part("i", "GGCCTTTTTTTT", "GGCC", "AATT");
        v.features = vec![Feature::with_qualifiers("CDS", "ori", vec![(0, 8)], 1, vec![])];
        i.features = vec![Feature::with_qualifiers("CDS", "gfp", vec![(0, 8)], 1, vec![])];
        let parts = vec![v, i];
        let assembly = Assembly {
            parts: vec![
                crate::cloning::golden_gate::Step { part: 0, flipped: false },
                crate::cloning::golden_gate::Step { part: 1, flipped: true },
            ],
            circular: false,
            junctions: Vec::new(),
        };
        let product = build(&parts, &assembly, &[]);
        let ori = product.features.iter().find(|f| f.label == "ori").expect("ori");
        assert_eq!(ori.segments, vec![(0, 8)]);
        assert_eq!(ori.strand, 1);
        // gfp sat at the start of the insert, which is used reversed: it lands at the
        // far end of it, on the other strand.
        let gfp = product.features.iter().find(|f| f.label == "gfp").expect("gfp");
        assert_eq!(gfp.segments, vec![(16, 24)]);
        assert_eq!(gfp.strand, -1);
        // The stored GenBank location follows, so a save writes the new span.
        let src = gfp.source.as_ref().expect("source");
        assert_eq!(model::location_segments(&src.location).0, vec![(16, 24)]);
    }

    #[test]
    fn a_product_that_keeps_a_site_is_flagged_and_not_kept() {
        // Two parts that put a BsaI site back together across the join.
        let parts = vec![part("a", "AATTTTTTGGTC", "AATT", "TCAA"), part("b", "TCAAAAAAAAAA", "TCAA", "AATT")];
        let assembly = Assembly {
            parts: vec![
                crate::cloning::golden_gate::Step { part: 0, flipped: false },
                crate::cloning::golden_gate::Step { part: 1, flipped: false },
            ],
            circular: true,
            junctions: Vec::new(),
        };
        let product = build(&parts, &assembly, &[ix("BsaI")]);
        assert_eq!(product.recut, vec![ix("BsaI")], "{}", String::from_utf8_lossy(&product.seq));
        assert!(!product.keep_by_default(), "a circle that is cut again is not a product");
    }

    #[test]
    fn a_clean_circle_is_kept_and_a_linear_product_is_not() {
        let parts = vec![part("v", "AATTGGGGGGGG", "AATT", "GGCC"), part("i", "GGCCTTTTTTTT", "GGCC", "AATT")];
        let (out, _) = crate::cloning::golden_gate::assemble(&parts, &Default::default());
        for a in &out {
            let p = build(&parts, a, &[ix("BsaI")]);
            assert_eq!(p.keep_by_default(), a.circular);
        }
    }

    #[test]
    fn a_real_digest_reassembles_into_the_sequence_it_came_from() {
        // A circular sequence with two BsaI sites pointing outwards, so cutting it
        // gives two fragments that can only go back together one way.
        let seq = b"GGTCTCATTTTCCCCCCCCCCCCCCCCCCCCGAGACCAAAAAAAAAAGGTCTCAGGGGCCCCCCCCCCCCCCCCCCCCGAGACCTTTTTTTTTT".to_vec();
        let parts = digest_parts("p", &seq, true, &[], &[ix("BsaI")], None);
        assert!(parts.len() >= 2, "{} fragments", parts.len());
        let (out, _) = crate::cloning::golden_gate::assemble(&parts, &Default::default());
        let circles: Vec<&Assembly> = out.iter().filter(|a| a.circular).collect();
        assert!(!circles.is_empty(), "the fragments should go back together");
        // Putting every fragment back gives the original length.
        let whole = circles.iter().find(|a| a.parts.len() == parts.len()).expect("an assembly using every fragment");
        let product = build(&parts, whole, &[ix("BsaI")]);
        assert_eq!(product.len(), seq.len());
    }

    #[test]
    fn names_come_from_the_parts() {
        let parts = vec![part("pUC19", "AATTGGGG", "AATT", "GGCC"), part("gfp", "GGCCTTTT", "GGCC", "AATT")];
        let step = |part, flipped| crate::cloning::golden_gate::Step { part, flipped };
        let circle = Assembly { parts: vec![step(0, false), step(1, false)], circular: true, junctions: Vec::new() };
        assert_eq!(suggested_name(&parts, &circle), "pUC19-gfp");
        let linear = Assembly { parts: vec![step(0, false)], circular: false, junctions: Vec::new() };
        assert_eq!(suggested_name(&parts, &linear), "pUC19-linear");

        // A part amplified before it went in the mix is still named after its file:
        // the marker on an amplicon's stem is for reading a parts list.
        let amplified = vec![
            Part { source: Source::File { stem: format!("pUC19{}", crate::cloning::AMPLICON_SUFFIX) }, ..parts[0].clone() },
            parts[1].clone(),
        ];
        assert_eq!(suggested_name(&amplified, &circle), "pUC19-gfp");
    }
}
