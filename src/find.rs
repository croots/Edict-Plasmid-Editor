//! Finding regions of a sequence: bases on either strand, features by name, and
//! positions. The find bar that uses this is part of the editor.

use std::ops::Range;

use crate::enzymes;
use crate::map_layout;
use crate::model::{self, Document, Feature};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Scope {
    /// Positions, feature names and unambiguous bases.
    #[default]
    All,
    /// Bases in IUPAC codes.
    Bases,
    Features,
}

/// Where a match came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum What {
    Position,
    /// The bases read as the query on this strand: +1, -1, or 0 for both.
    Bases(i8),
    /// Index of the (first) feature with this extent.
    Feature(u32),
}

/// A found region. `end` passes the length when it runs through the origin. Short
/// queries match a genome millions of times, so positions are kept in 32 bits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Match {
    pub start: u32,
    pub end: u32,
    pub what: What,
}

impl Match {
    /// The match's `(start, end)` as selected, where `start > end` runs through the
    /// origin. One that goes all the way round a circle is the whole sequence.
    pub fn span(&self, len: usize) -> (usize, usize) {
        let (s, e) = (self.start as usize, self.end as usize);
        match e > len {
            true if e - len >= s => (0, len),
            true => (s, e - len),
            false => (s, e),
        }
    }
}

#[derive(Debug, Default)]
pub struct Results {
    /// In order of position.
    pub matches: Vec<Match>,
    /// The bases to highlight: sorted ranges that don't overlap.
    pub highlights: Vec<Range<u32>>,
    /// Why the query can't match anything, if it can't.
    pub problem: Option<String>,
}

impl Results {
    /// The match to show first as a query is typed: from `at` on, then from the top,
    /// preferring a named feature or a position to bases that happen to spell its name.
    pub fn first_from(&self, at: usize) -> Option<usize> {
        let named = |i: &usize| !matches!(self.matches[*i].what, What::Bases(_));
        let from = self.next_from(at)?;
        let order = || (from..self.matches.len()).chain(0..from);
        order().find(named).or(Some(from))
    }

    /// The first match starting at or after `at`, or the first of all.
    pub fn next_from(&self, at: usize) -> Option<usize> {
        let i = self.matches.partition_point(|m| (m.start as usize) < at);
        (!self.matches.is_empty()).then(|| i % self.matches.len())
    }

    /// The last match starting before `at`, or the last of all.
    pub fn previous_from(&self, at: usize) -> Option<usize> {
        let (i, n) = (self.matches.partition_point(|m| (m.start as usize) < at), self.matches.len());
        (n > 0).then(|| (i + n - 1) % n)
    }

    /// The highlights that touch `start..end`.
    pub fn highlights_in(&self, start: usize, end: usize) -> impl Iterator<Item = Range<usize>> + '_ {
        let from = self.highlights.partition_point(|r| r.end as usize <= start);
        self.highlights[from..].iter().map(|r| r.start as usize..r.end as usize).take_while(move |r| r.start < end)
    }
}

pub fn search(doc: &Document, query: &str, scope: Scope) -> Results {
    let query = query.trim();
    let mut out = Results::default();
    if query.is_empty() {
        return out;
    }
    let len = doc.len();
    let mut lit: Vec<Range<u32>> = Vec::new();

    if scope == Scope::All {
        if let Some(m) = position(query, len, doc.circular) {
            out.matches.push(m);
            mark(&mut lit, m.start as usize, m.end as usize, len);
        }
    }
    if scope != Scope::Bases {
        let mut seen = std::collections::HashSet::new();
        let needle = query.to_lowercase();
        for (i, f) in doc.features.iter().enumerate().filter(|(_, f)| names(f, &needle)) {
            let (start, end) = map_layout::feature_extent(&f.segments, len, doc.circular);
            if end <= start {
                continue;
            }
            // A gene and its CDS are often the same bases; that's one region.
            if seen.insert((start, end)) {
                out.matches.push(Match { start: start as u32, end: end as u32, what: What::Feature(i as u32) });
            }
            lit.extend(f.segments.iter().map(|&(s, e)| s as u32..e as u32));
        }
    }
    if scope != Scope::Features {
        // Pasted sequence is often broken into blocks.
        let bases: Vec<u8> = query.bytes().filter(|b| !b.is_ascii_whitespace()).collect();
        // Most words are also valid IUPAC codes ("trna"), so only a search of bases
        // alone takes ambiguity codes.
        let usable = |b: u8| match scope {
            Scope::Bases => enzymes::mask(b) != 0,
            _ => b"ACGTU".contains(&b.to_ascii_uppercase()),
        };
        if bases.iter().all(|&b| usable(b)) {
            find_bases(&doc.seq, doc.circular, &bases, &mut out.matches);
            for m in &out.matches {
                if let What::Bases(_) = m.what {
                    mark(&mut lit, m.start as usize, m.end as usize, len);
                }
            }
        } else if scope == Scope::Bases {
            let bad = query.chars().find(|c| !c.is_whitespace() && !(c.is_ascii() && usable(*c as u8)));
            out.problem = bad.map(|c| format!("“{c}” is not a base code"));
        }
    }
    out.matches.sort_by_key(|m| (m.start, m.end));
    out.highlights = merge(lit);
    out
}

/// `needle` is lower case.
fn names(f: &Feature, needle: &str) -> bool {
    const KEYS: [&str; 5] = ["gene", "locus_tag", "product", "standard_name", "protein_id"];
    let has = |s: &str| s.to_lowercase().contains(needle);
    has(&f.label) || has(&f.kind) || f.source.as_ref().is_some_and(|g| KEYS.iter().any(|k| g.qualifier_values(*k).any(&has)))
}

/// "1200", "1,200" or a range "100..200", "100-200", counting from 1, both ends in.
fn position(query: &str, len: usize, circular: bool) -> Option<Match> {
    let number = |s: &str| {
        let s: String = s.trim().chars().filter(|&c| c != ',').collect();
        // `parse` alone would take "+5".
        s.bytes().all(|b| b.is_ascii_digit()).then(|| s.parse::<usize>().ok()).flatten().filter(|&n| n >= 1 && n <= len)
    };
    let (a, b) = match ["..", "-", "–", ":"].iter().find_map(|sep| query.split_once(sep)) {
        Some((a, b)) => (number(a)?, number(b)?),
        None => (number(query)?, number(query)?),
    };
    let (start, end) = match (a <= b, circular) {
        (true, _) => (a - 1, b),
        (false, true) => (a - 1, b + len),
        (false, false) => (b - 1, a),
    };
    Some(Match { start: start as u32, end: end as u32, what: What::Position })
}

/// Every place either strand reads as `pat`, through the origin of a circular sequence
/// too. An ambiguous base only matches a code that covers it.
fn find_bases(seq: &[u8], circular: bool, pat: &[u8], out: &mut Vec<Match>) {
    let (n, l) = (seq.len(), pat.len());
    if l == 0 || n < l {
        return;
    }
    // For each base, the codes that don't allow it are the ones missing one of its bits;
    // a byte that isn't a base (a gap) has every bit, so nothing allows it.
    let mut bits = [0xffu8; 256];
    for b in 0..=255u8 {
        let m = enzymes::mask(b);
        if m != 0 {
            bits[b as usize] = m;
        }
    }
    let fwd: Vec<u8> = pat.iter().map(|&b| enzymes::mask(b)).collect();
    let rev: Vec<u8> = model::reverse_complement(pat).into_iter().map(enzymes::mask).collect();
    let reads = |s: usize, p: &[u8]| {
        if s + l <= n {
            seq[s..s + l].iter().zip(p).all(|(&b, &p)| bits[b as usize] & !p == 0)
        } else {
            (0..l).all(|i| bits[seq[(s + i) % n] as usize] & !p[i] == 0)
        }
    };
    for s in 0..if circular { n } else { n - l + 1 } {
        let strand = match (reads(s, &fwd), reads(s, &rev)) {
            (true, true) => 0,
            (true, false) => 1,
            (false, true) => -1,
            (false, false) => continue,
        };
        out.push(Match { start: s as u32, end: (s + l) as u32, what: What::Bases(strand) });
    }
}

fn mark(lit: &mut Vec<Range<u32>>, start: usize, end: usize, len: usize) {
    lit.push(start as u32..end.min(len) as u32);
    if end > len {
        lit.push(0..(end - len) as u32);
    }
}

/// Sort, and join ranges that overlap. Ones that only touch stay apart, so that matches
/// side by side can be told apart.
fn merge(mut ranges: Vec<Range<u32>>) -> Vec<Range<u32>> {
    ranges.sort_unstable_by_key(|r| (r.start, r.end));
    let mut out: Vec<Range<u32>> = Vec::new();
    for r in ranges {
        match out.last_mut() {
            Some(last) if r.start < last.end => last.end = last.end.max(r.end),
            _ => out.push(r),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn doc(seq: &[u8], circular: bool) -> Document {
        Document::from_parts(Path::new("t.edna"), seq, Vec::new(), circular)
    }

    fn feature(label: &str, kind: &str, segments: Vec<(usize, usize)>) -> Feature {
        Feature::with_qualifiers(kind, label, segments, 1, vec![])
    }

    fn found(r: &Results) -> Vec<(u32, u32, What)> {
        r.matches.iter().map(|m| (m.start, m.end, m.what)).collect()
    }

    #[test]
    fn finds_bases_on_both_strands_whatever_their_case() {
        let d = doc(b"TTGATTACAttgtaatcAA", false);
        let r = search(&d, "gatTACA", Scope::All);
        assert_eq!(found(&r), vec![(2, 9, What::Bases(1)), (10, 17, What::Bases(-1))]);
        assert_eq!(r.highlights, vec![2..9, 10..17]);
        // Blocks, as pasted.
        assert_eq!(search(&d, " gat tac\na ", Scope::All).matches, r.matches);
        // A palindrome is one match, and overlapping matches all count.
        assert_eq!(found(&search(&doc(b"AAGAATTCAA", false), "GAATTC", Scope::All)), vec![(2, 8, What::Bases(0))]);
        let r = search(&doc(b"AAAA", false), "AAA", Scope::All);
        assert_eq!((r.matches.len(), r.highlights), (2, vec![0..4]));
    }

    #[test]
    fn ambiguity_codes_need_the_bases_scope() {
        let d = doc(b"CCGGTCTCAANCC", false);
        assert!(search(&d, "GGTNTC", Scope::All).matches.is_empty());
        assert_eq!(found(&search(&d, "GGTNTC", Scope::Bases)), vec![(2, 8, What::Bases(1))]);
        // An N in the sequence isn't an A.
        assert_eq!(search(&d, "AAA", Scope::Bases).matches.len(), 0);
        assert_eq!(search(&d, "AAN", Scope::Bases).matches.len(), 1);
        assert_eq!(search(&d, "GAX", Scope::Bases).problem.as_deref(), Some("“X” is not a base code"));
        assert!(search(&doc(b"AA--AA", false), "NNN", Scope::Bases).matches.is_empty());
    }

    #[test]
    fn matches_run_through_the_origin_of_circles_only() {
        assert!(search(&doc(b"ACAAAAAGATT", false), "GATTACA", Scope::All).matches.is_empty());
        let r = search(&doc(b"ACAAAAAGATT", true), "GATTACA", Scope::All);
        assert_eq!(found(&r), vec![(7, 14, What::Bases(1))]);
        assert_eq!(r.matches[0].span(11), (7, 3));
        assert_eq!(r.highlights, vec![0..3, 7..11]);
        // All the way round.
        let r = search(&doc(b"CCGAA", true), "GAACC", Scope::All);
        assert_eq!(r.matches[0].span(5), (0, 5));
        // Never longer than the sequence.
        assert!(search(&doc(b"AAA", true), "AAAA", Scope::All).matches.is_empty());
        assert!(search(&doc(b"", true), "A", Scope::All).matches.is_empty());
    }

    #[test]
    fn finds_features_by_name_kind_and_gene() {
        let mut named = feature("ampicillin resistance", "CDS", vec![(2, 8), (12, 15)]);
        named.source.as_mut().unwrap().qualifiers.push(("gene".into(), Some("bla".into())));
        let mut gene = feature("bla", "gene", vec![(2, 15)]);
        gene.strand = -1;
        let ori = feature("ori", "rep_origin", vec![(18, 20), (0, 1)]);
        let d = Document::from_parts(Path::new("t.edna"), &[b'G'; 20], vec![named, gene, ori], true);
        // The gene and the CDS span the same bases.
        let r = search(&d, "BLA", Scope::All);
        assert_eq!(found(&r), vec![(2, 15, What::Feature(0))]);
        assert_eq!(search(&d, "resist", Scope::Features).highlights, vec![2..8, 12..15]);
        assert_eq!(found(&search(&d, "cds", Scope::Features)).len(), 1);
        let r = search(&d, "ORI", Scope::Features);
        assert_eq!(r.matches[0].span(20), (18, 1));
        assert!(search(&d, "bla", Scope::Bases).matches.is_empty());
        assert!(search(&d, "ggg", Scope::Features).matches.is_empty());
        assert!(search(&d, "  ", Scope::All).matches.is_empty());
    }

    #[test]
    fn finds_positions() {
        let at = |q: &str, circular| search(&doc(&[b'A'; 2000], circular), q, Scope::All).matches.first().map(|m| m.span(2000));
        assert_eq!(at("1,200", false), Some((1199, 1200)));
        assert_eq!(at("100..200", false), Some((99, 200)));
        assert_eq!(at("100 - 1,200", false), Some((99, 1200)));
        assert_eq!(at("1900..100", true), Some((1899, 100)));
        assert_eq!(at("1900..100", false), Some((99, 1900)));
        for q in ["0", "2001", "1..2001", "-5", "+5", "..", "1..", "18446744073709551616"] {
            assert_eq!(at(q, true), None, "{q}");
        }
    }

    #[test]
    fn steps_through_matches_and_prefers_names_while_typing() {
        let seq = b"CATAAAAAAAAAAAAAAACAT";
        let d = Document::from_parts(Path::new("t.edna"), seq, vec![feature("CAT", "CDS", vec![(6, 15)])], false);
        let r = search(&d, "cat", Scope::All);
        assert_eq!(found(&r).iter().map(|m| m.0).collect::<Vec<_>>(), vec![0, 6, 18]);
        assert_eq!(r.first_from(0), Some(1));
        assert_eq!(r.first_from(10), Some(1));
        assert_eq!((r.next_from(0), r.next_from(7), r.next_from(19)), (Some(0), Some(2), Some(0)));
        assert_eq!((r.previous_from(0), r.previous_from(7)), (Some(2), Some(1)));
        assert_eq!(r.highlights_in(2, 10).collect::<Vec<_>>(), vec![0..3, 6..15]);
        assert_eq!(r.highlights_in(15, 18).count(), 0);
        let none = search(&d, "zzz", Scope::All);
        assert_eq!((none.first_from(0), none.next_from(0), none.previous_from(0)), (None, None, None));
    }
}
