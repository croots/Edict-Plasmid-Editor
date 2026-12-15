//! Golden Gate assembly: which parts can ligate to which, and in what orders.
//!
//! A type IIS enzyme cuts outside its recognition site, so the overhang it leaves is
//! whatever the sequence happens to be there rather than part of the site. Two ends
//! ligate when those overhangs are complementary, which — because
//! [`crate::enzymes::Overhang`] writes every end as top-strand bases — is simply the
//! two ends reading the same.
//!
//! The reaction runs cutting and ligation together, so a join that puts a recognition
//! site back is cut again and only the products that have lost the site survive. That
//! check belongs to the finished product, so it lives in [`Part::recut_by`] and is
//! applied in [`super::product`].
//!
//! Blunt ends are left out: ligase would join any blunt end to any other, which with
//! a blunt cutter in the mix means a combinatorial mess rather than an assembly. A
//! part with a blunt end simply has no partner there, and the UI says so.

use std::collections::HashSet;

use crate::enzymes::Overhang;

use super::Part;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Params {
    /// The most parts one product may be made of.
    pub max_parts: usize,
    /// Stop after this many products, rather than exploring a design that has got out
    /// of hand.
    pub max_assemblies: usize,
    /// How many states the search may visit. A design can have a vast search tree and
    /// yet record nothing from it — a combinatorial library whose parts tile a circle
    /// too long for `max_parts` never closes and never dead-ends — so the number of
    /// products found is no bound on the work. This is.
    pub max_steps: usize,
}

impl Default for Params {
    fn default() -> Self {
        Params { max_parts: 10, max_assemblies: 200, max_steps: 200_000 }
    }
}

/// One part in an assembly, in the orientation it is used.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Step {
    pub part: usize,
    pub flipped: bool,
}

/// One product the reaction can give.
#[derive(Clone, Debug, PartialEq)]
pub struct Assembly {
    /// The parts in order round (or along) the product.
    pub parts: Vec<Step>,
    pub circular: bool,
    /// The overhang at each join: one per part when circular (the last closes the
    /// circle), one fewer when linear. Empty for a single part.
    pub junctions: Vec<Overhang>,
}

impl Assembly {
    /// A single part on its own, assembled with nothing.
    fn single(part: usize, circular: bool) -> Assembly {
        Assembly { parts: vec![Step { part, flipped: false }], circular, junctions: Vec::new() }
    }
}

/// The products `parts` can give, and whether the search was cut short by
/// [`Params::max_assemblies`] or [`Params::max_parts`].
///
/// Circular products come first, then linear ones, each longest first. A part that
/// can join nothing comes back as a one-part linear product — the dropout fragments a
/// digest leaves show up that way.
pub fn assemble(parts: &[Part], p: &Params) -> (Vec<Assembly>, bool) {
    let mut out = Vec::new();
    let mut truncated = false;

    // An uncut circle has no ends, so it is its own product and joins nothing.
    let mut linear: Vec<usize> = Vec::new();
    for (i, part) in parts.iter().enumerate() {
        if part.circular {
            out.push(Assembly::single(i, true));
        } else {
            linear.push(i);
        }
    }

    let nodes: Vec<Step> = linear.iter().flat_map(|&part| [Step { part, flipped: false }, Step { part, flipped: true }]).collect();
    let ends = |s: Step| -> (Option<Overhang>, Option<Overhang>) {
        let part = &parts[s.part];
        if s.flipped {
            (part.right.as_ref().map(Overhang::flipped), part.left.as_ref().map(Overhang::flipped))
        } else {
            (part.left.clone(), part.right.clone())
        }
    };
    let joins = |a: Step, b: Step| -> Option<Overhang> {
        let (_, right) = ends(a);
        let (left, _) = ends(b);
        match (right, left) {
            (Some(r), Some(l)) if r == l && !r.is_empty() => Some(r),
            _ => None,
        }
    };

    // Each end worked out once, and then who can follow whom: the search asks about
    // these constantly, and flipping an overhang allocates.
    let node_ends: Vec<(Option<Overhang>, Option<Overhang>)> = nodes.iter().map(|&s| ends(s)).collect();
    let ligates = |a: usize, b: usize| match (node_ends[a].1.as_ref(), node_ends[b].0.as_ref()) {
        (Some(r), Some(l)) => r == l && !r.is_empty(),
        _ => false,
    };
    let succ: Vec<Vec<usize>> = (0..nodes.len()).map(|a| (0..nodes.len()).filter(|&b| ligates(a, b)).collect()).collect();
    let pred: Vec<Vec<usize>> = (0..nodes.len()).map(|b| (0..nodes.len()).filter(|&a| ligates(a, b)).collect()).collect();

    let mut cycles: HashSet<Vec<Step>> = HashSet::new();
    let mut paths: HashSet<Vec<Step>> = HashSet::new();
    let mut budget = p.max_steps;

    // Depth-first from every orientation of every part, extending to the right.
    for start in 0..nodes.len() {
        let mut stack = vec![start];
        let mut used: HashSet<usize> = HashSet::from([nodes[start].part]);
        walk(start, &mut stack, &mut used, &nodes, &succ, &pred, p, &mut budget, &mut cycles, &mut paths, &mut truncated);
        if budget == 0 || cycles.len() + paths.len() >= p.max_assemblies {
            truncated = true;
            break;
        }
    }

    let build = |steps: Vec<Step>, circular: bool| -> Assembly {
        let mut junctions = Vec::new();
        for w in steps.windows(2) {
            if let Some(o) = joins(w[0], w[1]) {
                junctions.push(o);
            }
        }
        if circular && !steps.is_empty() {
            if let Some(o) = joins(steps[steps.len() - 1], steps[0]) {
                junctions.push(o);
            }
        }
        Assembly { parts: steps, circular, junctions }
    };

    let mut circular: Vec<Assembly> = cycles.into_iter().map(|s| build(s, true)).collect();
    let mut straight: Vec<Assembly> = paths.into_iter().map(|s| build(s, false)).collect();
    // Longest first, then in a settled order so the table doesn't shuffle about.
    let order = |a: &Assembly, b: &Assembly| b.parts.len().cmp(&a.parts.len()).then_with(|| a.parts.cmp(&b.parts));
    circular.sort_by(order);
    straight.sort_by(order);
    out.extend(circular);
    out.extend(straight);
    (out, truncated)
}

/// Extend `stack` to the right by every compatible unused part, recording a cycle
/// whenever the last step joins back to the first and a path when it can go no further.
#[allow(clippy::too_many_arguments)]
fn walk(
    start: usize,
    stack: &mut Vec<usize>,
    used: &mut HashSet<usize>,
    nodes: &[Step],
    succ: &[Vec<usize>],
    pred: &[Vec<usize>],
    p: &Params,
    budget: &mut usize,
    cycles: &mut HashSet<Vec<Step>>,
    paths: &mut HashSet<Vec<Step>>,
    truncated: &mut bool,
) {
    if cycles.len() + paths.len() >= p.max_assemblies || *budget == 0 {
        *truncated = true;
        return;
    }
    *budget -= 1;
    let steps = |stack: &[usize]| -> Vec<Step> { stack.iter().map(|&ix| nodes[ix]).collect() };
    let last = *stack.last().expect("walk is never called on an empty stack");
    // Closing back to the start makes a circle, which is a finished product.
    if succ[last].contains(&start) {
        cycles.insert(canonical(&steps(stack), true));
    }
    let mut extended = false;
    if stack.len() < p.max_parts {
        for &next in &succ[last] {
            if used.contains(&nodes[next].part) {
                continue;
            }
            extended = true;
            stack.push(next);
            used.insert(nodes[next].part);
            walk(start, stack, used, nodes, succ, pred, p, budget, cycles, paths, truncated);
            used.remove(&nodes[next].part);
            stack.pop();
            if *budget == 0 {
                break;
            }
        }
    } else {
        // At the cap, but something could still have followed.
        extended = succ[last].iter().any(|&n| !used.contains(&nodes[n].part));
        if extended {
            *truncated = true;
        }
    }
    // A product that can grow at either end is an intermediate, not a product. The
    // left-hand check keeps a path from being reported once for every suffix of it.
    if !extended && !pred[start].iter().any(|&n| !used.contains(&nodes[n].part)) {
        paths.insert(canonical(&steps(stack), false));
    }
}

/// One spelling for an assembly that could be written several ways: a circle has no
/// start, and either molecule can be read from the other strand. Takes the smallest
/// of every rotation (circles only) of the sequence and of its reverse.
fn canonical(steps: &[Step], circular: bool) -> Vec<Step> {
    let reverse: Vec<Step> = steps.iter().rev().map(|s| Step { part: s.part, flipped: !s.flipped }).collect();
    let rotations = |v: &Vec<Step>| -> Vec<Vec<Step>> {
        if !circular {
            return vec![v.clone()];
        }
        (0..v.len())
            .map(|i| {
                let mut r = v[i..].to_vec();
                r.extend_from_slice(&v[..i]);
                r
            })
            .collect()
    };
    rotations(&steps.to_vec()).into_iter().chain(rotations(&reverse)).min().expect("at least one rotation")
}

/// Overhangs that turn up at more than one end, which is what makes a design give
/// several products: the overhang and how many ends read it. Ends are counted once
/// per part per side, in the orientation the part was given.
pub fn overhang_conflicts(parts: &[Part]) -> Vec<(Overhang, usize)> {
    let mut seen: Vec<(Overhang, usize)> = Vec::new();
    for part in parts.iter().filter(|p| !p.circular) {
        for end in [part.left.as_ref(), part.right.as_ref()].into_iter().flatten() {
            // An end and its complement are the same joint seen from either strand.
            let key = end.clone().min(end.flipped());
            match seen.iter_mut().find(|(o, _)| *o == key) {
                Some((_, n)) => *n += 1,
                None => seen.push((key, 1)),
            }
        }
    }
    let mut out: Vec<(Overhang, usize)> = seen.into_iter().filter(|&(_, n)| n > 2).collect();
    out.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.bases.cmp(&b.0.bases)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cloning::Source;

    fn oh(bases: &str) -> Option<Overhang> {
        Some(Overhang { bases: bases.as_bytes().to_vec(), five_prime: true })
    }

    /// A part with the given ends; the sequence only has to be long enough to tell
    /// the parts apart.
    fn part(name: &str, left: Option<Overhang>, right: Option<Overhang>) -> Part {
        let seq = format!("{}{}", name.repeat(8), "ACGT").into_bytes();
        Part {
            name: name.into(),
            seq,
            features: Vec::new(),
            circular: false,
            left,
            right,
            source: Source::File { stem: name.into() },
        }
    }

    /// The products as (part names in order, circular), for readable assertions.
    fn named(parts: &[Part], out: &[Assembly]) -> Vec<(String, bool)> {
        out.iter()
            .map(|a| {
                let names: Vec<String> = a
                    .parts
                    .iter()
                    .map(|s| if s.flipped { format!("-{}", parts[s.part].name) } else { parts[s.part].name.clone() })
                    .collect();
                (names.join("+"), a.circular)
            })
            .collect()
    }

    #[test]
    fn two_parts_with_matching_overhangs_make_a_circle() {
        // Vector ACGA..GTCA, insert GTCA..ACGA: both joins match, so it closes.
        let parts = vec![part("v", oh("ACGA"), oh("GTCA")), part("i", oh("GTCA"), oh("ACGA"))];
        let (out, truncated) = assemble(&parts, &Params::default());
        assert!(!truncated);
        let got = named(&parts, &out);
        assert_eq!(got.iter().filter(|(_, c)| *c).count(), 1, "one circular product: {got:?}");
        assert_eq!(got[0], ("v+i".into(), true));
        assert_eq!(out[0].junctions.len(), 2);
    }

    #[test]
    fn a_part_cloned_in_backwards_is_found_flipped() {
        // The insert's ends are written on the other strand, so it only fits flipped.
        let parts = vec![part("v", oh("ACGA"), oh("GTCA")), part("i", oh("TCGT"), oh("TGAC"))];
        let (out, _) = assemble(&parts, &Params::default());
        let circles: Vec<(String, bool)> = named(&parts, &out).into_iter().filter(|(_, c)| *c).collect();
        assert_eq!(circles.len(), 1, "{circles:?}");
        // v forward joined to i reversed, however the pair is spelled.
        assert!(circles[0].0 == "v+-i" || circles[0].0 == "i+-v", "{circles:?}");
    }

    #[test]
    fn three_parts_assemble_in_one_order() {
        let parts = vec![
            part("v", oh("ACGA"), oh("GTCA")),
            part("a", oh("GTCA"), oh("TGCT")),
            part("b", oh("TGCT"), oh("ACGA")),
        ];
        let (out, _) = assemble(&parts, &Params::default());
        let circles: Vec<(String, bool)> = named(&parts, &out).into_iter().filter(|(_, c)| *c).collect();
        assert_eq!(circles.len(), 1, "{circles:?}");
        assert_eq!(circles[0].0, "v+a+b");
        assert_eq!(out[0].junctions.len(), 3);
    }

    #[test]
    fn a_part_with_no_partner_comes_back_on_its_own() {
        let parts = vec![part("v", oh("AATT"), oh("GGCC")), part("x", oh("TGTG"), oh("CACA"))];
        let (out, _) = assemble(&parts, &Params::default());
        let got = named(&parts, &out);
        // Nothing closes; each part is its own linear product.
        assert!(got.iter().all(|(_, c)| !c), "{got:?}");
        assert_eq!(got.len(), 2, "{got:?}");
    }

    #[test]
    fn blunt_and_bare_ends_do_not_ligate() {
        // No overhang at all: the ends of a linear molecule the enzyme did not cut.
        let parts = vec![part("a", None, None), part("b", None, None)];
        let (out, _) = assemble(&parts, &Params::default());
        assert_eq!(named(&parts, &out).len(), 2);
        assert!(out.iter().all(|a| a.parts.len() == 1 && !a.circular));
    }

    #[test]
    fn an_uncut_circle_is_its_own_product() {
        let mut parts = vec![part("p", None, None)];
        parts[0].circular = true;
        let (out, _) = assemble(&parts, &Params::default());
        assert_eq!(out.len(), 1);
        assert!(out[0].circular && out[0].parts.len() == 1 && out[0].junctions.is_empty());
    }

    #[test]
    fn a_two_part_circle_is_reported_once_however_it_is_rotated() {
        let parts = vec![part("v", oh("AATT"), oh("GGCC")), part("i", oh("GGCC"), oh("AATT"))];
        let (out, _) = assemble(&parts, &Params::default());
        assert_eq!(out.iter().filter(|a| a.circular).count(), 1);
    }

    #[test]
    fn a_palindromic_overhang_lets_a_part_join_itself_flipped() {
        // AATT reads the same on either strand, so this part can join its own copy.
        let p = part("p", oh("AATT"), oh("AATT"));
        assert!(p.left.as_ref().unwrap().palindromic());
        let parts = vec![p];
        let (out, _) = assemble(&parts, &Params::default());
        assert!(out.iter().any(|a| a.circular), "a palindromic part should close on itself: {out:?}");
    }

    #[test]
    fn the_search_is_capped() {
        // Every end the same: every order of every part assembles.
        let parts: Vec<Part> = ["a", "b", "c", "d", "e", "f"].iter().map(|n| part(n, oh("AATT"), oh("AATT"))).collect();
        let (out, truncated) = assemble(&parts, &Params { max_parts: 4, max_assemblies: 25, ..Params::default() });
        assert!(truncated);
        assert!(out.len() <= 40, "{} products", out.len());
        assert!(out.iter().all(|a| a.parts.len() <= 4));
    }

    /// A combinatorial library records nothing — no walk closes inside `max_parts` and
    /// no part ever dead-ends — so only the step budget stops the search. Without it
    /// this explores 5^9 states per start and hangs the app.
    #[test]
    fn a_library_too_big_to_close_still_stops() {
        let sites = ["AACC", "AAGG", "AATT", "ACCA", "AGGA", "ATTA", "CAAC", "CCAA", "CGGC", "GAAG", "GCCG", "TAAT"];
        let oh_at = |k: usize| oh(sites[k]);
        let mut parts = Vec::new();
        for k in 0..12 {
            for v in 0..5 {
                parts.push(part(&format!("p{k}v{v}"), oh_at(k), oh_at((k + 1) % 12)));
            }
        }
        let p = Params { max_steps: 20_000, ..Params::default() };
        let (out, truncated) = assemble(&parts, &p);
        assert!(truncated, "a search this size should say it was cut short");
        assert!(out.len() <= p.max_assemblies, "{} products", out.len());
    }

    #[test]
    fn a_repeated_overhang_is_reported_as_a_conflict() {
        let parts = vec![
            part("v", oh("AATT"), oh("GGCC")),
            part("a", oh("GGCC"), oh("AATT")),
            part("b", oh("GGCC"), oh("AATT")),
        ];
        let conflicts = overhang_conflicts(&parts);
        assert!(conflicts.iter().any(|(o, n)| o.bases == b"GGCC" && *n == 3), "{conflicts:?}");
    }
}
