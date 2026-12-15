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
    // A linear arrangement built only from parts that also close into a circle is an
    // intermediate on the way to that circle, not something the reaction leaves: the
    // ligase closes it. Listing those buries the real product in near-copies of
    // itself. A linear product using a part no circle takes is still a product.
    let in_circle: HashSet<usize> = circular.iter().flat_map(|a| a.parts.iter().map(|s| s.part)).collect();
    straight.retain(|a| !a.parts.iter().all(|s| in_circle.contains(&s.part)));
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


/// Where each part sits in a design: which slot of the construct it fills.
///
/// A Golden Gate design is a chain of junctions round the finished plasmid. Parts
/// that carry the same two junctions are alternatives for the same slot — swapping
/// one for another is how a design gives a deliberate set of plasmids rather than an
/// ambiguous one — and a part may span several slots at once.
#[derive(Clone, Debug, PartialEq)]
pub struct Grouping {
    /// The junctions in the order they occur round the construct, from the backbone's
    /// right end to its left.
    pub junctions: Vec<Overhang>,
    /// Per part, the slots it fills, as an inclusive range of group numbers: `(1, 1)`
    /// for the backbone, `(2, 2)` for a part in the first slot after it, `(2, 3)` for
    /// one filling the first two. `None` for a part that fills no slot of this design.
    pub groups: Vec<Option<(usize, usize)>>,
    /// The part taken as group 1.
    pub backbone: usize,
}

impl Grouping {
    /// How many groups the design has, the backbone included.
    pub fn count(&self) -> usize {
        self.junctions.len()
    }

    /// Whether an overhang is one of the design's junctions, read from either strand.
    /// Several parts sharing one is what a slot with alternatives looks like, not an
    /// ambiguity.
    pub fn is_junction(&self, o: &Overhang) -> bool {
        let flipped = o.flipped();
        self.junctions.iter().any(|j| j == o || *j == flipped)
    }
}

/// A group range as it is written: "2", or "2–3" for a part that fills two slots.
pub fn group_label(range: (usize, usize)) -> String {
    if range.0 == range.1 {
        range.0.to_string()
    } else {
        format!("{}–{}", range.0, range.1)
    }
}

/// Work out the slots of the design `parts` describe, if they describe one.
///
/// The longest part with two sticky ends is taken as the backbone and becomes group 1;
/// the junctions are then ordered by walking from its right end round to its left. The
/// design has to pin that order down: if two parts subdivide the same space
/// differently, or the junctions run in a cycle, there is no one order to report and
/// this gives `None` — which is the ambiguity the caller should complain about.
pub fn group(parts: &[Part]) -> Option<Grouping> {
    let usable = |p: &Part| !p.circular && p.left.is_some() && p.right.is_some();
    // The backbone: the longest part, the earliest of them if several tie.
    let backbone = parts
        .iter()
        .enumerate()
        .filter(|(_, p)| usable(p))
        .max_by_key(|(i, p)| (p.seq.len(), std::cmp::Reverse(*i)))
        .map(|(i, _)| i)?;

    let mut nodes: Vec<Overhang> = Vec::new();
    let bb = &parts[backbone];
    let start = node_id(&mut nodes, bb.right.as_ref()?);
    let end = node_id(&mut nodes, bb.left.as_ref()?);

    // Every other part, in both orientations: an edge from the junction it opens at
    // to the one it closes at.
    let mut edges: Vec<Edge> = Vec::new();
    for (i, p) in parts.iter().enumerate() {
        if i == backbone || !usable(p) {
            continue;
        }
        for flipped in [false, true] {
            let (left, right) = if flipped {
                (p.right.as_ref().map(Overhang::flipped), p.left.as_ref().map(Overhang::flipped))
            } else {
                (p.left.clone(), p.right.clone())
            };
            let (Some(l), Some(r)) = (left, right) else { continue };
            let from = node_id(&mut nodes, &l);
            let to = node_id(&mut nodes, &r);
            edges.push(Edge { from, to, part: i, flipped });
        }
    }

    // Only the junctions that lie on a way round from the backbone's right end to its
    // left are part of the design; anything else is a part that does not fit.
    let n = nodes.len();
    let out_of = |v: usize, edges: &[Edge]| -> Vec<usize> { edges.iter().filter(|e| e.from == v).map(|e| e.to).collect() };
    let fwd = reach(start, n, |v| out_of(v, &edges));
    let back = reach(end, n, |v| edges.iter().filter(|e| e.to == v).map(|e| e.from).collect());
    if !fwd[end] {
        return None; // the backbone's two ends are not joined by these parts
    }
    let on_path: Vec<bool> = (0..n).map(|v| fwd[v] && back[v]).collect();
    let live: Vec<&Edge> = edges.iter().filter(|e| on_path[e.from] && on_path[e.to]).collect();

    // Order the junctions. Kahn's algorithm, over the junctions on the way round.
    let mut indegree = vec![0usize; n];
    for e in &live {
        indegree[e.to] += 1;
    }
    let mut ready: Vec<usize> = (0..n).filter(|&v| on_path[v] && indegree[v] == 0).collect();
    let mut order: Vec<usize> = Vec::new();
    while let Some(v) = ready.pop() {
        order.push(v);
        for e in live.iter().filter(|e| e.from == v) {
            indegree[e.to] -= 1;
            if indegree[e.to] == 0 {
                ready.push(e.to);
            }
        }
    }
    if order.len() != on_path.iter().filter(|&&on| on).count() {
        return None; // a cycle: an overhang in two places at once
    }
    if order.first() != Some(&start) || order.last() != Some(&end) {
        return None;
    }
    // The order has to be the only one, or the slots are guesswork: that holds exactly
    // when every neighbouring pair is joined by a part.
    for w in order.windows(2) {
        if !live.iter().any(|e| e.from == w[0] && e.to == w[1]) {
            return None;
        }
    }

    // Slot k runs from junction k-1 to junction k, and is group k + 1.
    let mut pos = vec![usize::MAX; n];
    for (k, &v) in order.iter().enumerate() {
        pos[v] = k;
    }
    let mut groups: Vec<Option<(usize, usize)>> = vec![None; parts.len()];
    groups[backbone] = Some((1, 1));
    for e in &live {
        let (a, b) = (pos[e.from], pos[e.to]);
        if a >= b {
            continue;
        }
        let range = (a + 2, b + 1);
        // A part that fits both ways round is reported the way it reads forwards.
        match groups[e.part] {
            Some(had) if !e.flipped || had <= range => {}
            _ => groups[e.part] = Some(range),
        }
    }
    let junctions: Vec<Overhang> = order.iter().map(|&v| nodes[v].clone()).collect();
    Some(Grouping { junctions, groups, backbone })
}

/// One part, one way round: the junction it opens at and the one it closes at.
struct Edge {
    from: usize,
    to: usize,
    part: usize,
    flipped: bool,
}

/// The junction's number, giving it one if it is new.
///
/// A junction is its reading in the orientation the construct uses, not the pair of
/// readings: two ends ligate when they read the same, so a part used back-to-front
/// meets its neighbours at the complementary reading, which is a junction of its own.
/// The backbone is taken forwards, and that pins down which reading each junction has.
fn node_id(nodes: &mut Vec<Overhang>, o: &Overhang) -> usize {
    match nodes.iter().position(|n| n == o) {
        Some(i) => i,
        None => {
            nodes.push(o.clone());
            nodes.len() - 1
        }
    }
}

/// Which of `n` nodes can be reached from `from`, itself included.
fn reach(from: usize, n: usize, next: impl Fn(usize) -> Vec<usize>) -> Vec<bool> {
    let mut seen = vec![false; n];
    let mut stack = vec![from];
    seen[from] = true;
    while let Some(v) = stack.pop() {
        for w in next(v) {
            if !seen[w] {
                seen[w] = true;
                stack.push(w);
            }
        }
    }
    seen
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::cloning::Source;

    pub(super) fn oh(bases: &str) -> Option<Overhang> {
        Some(Overhang { bases: bases.as_bytes().to_vec(), five_prime: true })
    }

    /// A part with the given ends; the sequence only has to be long enough to tell
    /// the parts apart.
    pub(super) fn part(name: &str, left: Option<Overhang>, right: Option<Overhang>) -> Part {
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

    /// Parts that close into a circle give that circle, not the open arrangements of
    /// the same parts: those are intermediates the ligase closes, and listing them
    /// buries the real product. A part no circle takes still gives a linear product.
    #[test]
    fn linear_intermediates_of_a_circle_are_not_products() {
        let v = part("v", oh("AATG"), oh("GCTT"));
        let i = part("i", oh("GCTT"), oh("AATG"));
        let (out, _) = assemble(&[v.clone(), i.clone()], &Params::default());
        assert!(out.iter().any(|a| a.circular && a.parts.len() == 2), "the circle is there: {:?}", named(&[v.clone(), i.clone()], &out));
        assert!(
            !out.iter().any(|a| !a.circular),
            "no open versions of it: {:?}",
            named(&[v.clone(), i.clone()], &out)
        );

        // A third part that joins one end but closes nothing stays a linear product.
        let tail = part("t", oh("AATG"), oh("CCCC"));
        let parts = vec![v, i, tail];
        let (out, _) = assemble(&parts, &Params::default());
        assert!(out.iter().any(|a| a.circular), "the circle still forms: {:?}", named(&parts, &out));
        assert!(
            out.iter().any(|a| !a.circular && a.parts.iter().any(|s| parts[s.part].name == "t")),
            "the dead-end part is still offered: {:?}",
            named(&parts, &out)
        );
    }
}

#[cfg(test)]
mod group_tests {
    use super::tests::{oh, part};
    use super::*;

    /// The design in the screenshot: a backbone, two interchangeable CDS parts that
    /// carry the same two junctions, and a terminator after them. The CDS parts are
    /// alternatives for one slot, not an ambiguity, and the junctions they share are
    /// the design's own.
    #[test]
    fn alternatives_for_one_slot_share_a_group() {
        let backbone = Part { seq: vec![b'A'; 500], ..part("v", oh("CCGC"), oh("AACC")) };
        let cds1 = part("cds1", oh("AACC"), oh("TTGA"));
        let cds2 = part("cds2", oh("AACC"), oh("TTGA"));
        let term = part("term", oh("TTGA"), oh("CCGC"));
        let parts = vec![backbone, cds1, cds2, term];
        let g = group(&parts).expect("a design with a settled order");
        assert_eq!(g.backbone, 0);
        assert_eq!(g.groups[0], Some((1, 1)), "the backbone is group 1");
        assert_eq!(g.groups[1], Some((2, 2)));
        assert_eq!(g.groups[2], Some((2, 2)), "both CDS parts fill the same slot");
        assert_eq!(g.groups[3], Some((3, 3)), "the terminator comes after them");
        assert_eq!(g.count(), 3);
        // The shared overhangs are the design's junctions, so they are not ambiguous.
        for bases in ["AACC", "TTGA", "CCGC"] {
            assert!(g.is_junction(&oh(bases).unwrap()), "{bases} is a junction");
        }
    }

    /// A part that fills the space of two others is reported as spanning both groups.
    #[test]
    fn a_part_filling_two_slots_spans_two_groups() {
        let backbone = Part { seq: vec![b'A'; 500], ..part("v", oh("CCGC"), oh("AACC")) };
        let cds = part("cds", oh("AACC"), oh("TTGA"));
        let term = part("term", oh("TTGA"), oh("CCGC"));
        let both = part("cds-term", oh("AACC"), oh("CCGC"));
        let parts = vec![backbone, cds, term, both];
        let g = group(&parts).expect("a design with a settled order");
        assert_eq!(g.groups[1], Some((2, 2)));
        assert_eq!(g.groups[2], Some((3, 3)));
        assert_eq!(g.groups[3], Some((2, 3)), "one part filling both slots");
        assert_eq!(group_label(g.groups[3].unwrap()), "2–3");
    }

    /// Two parts that subdivide the same space differently leave no one order to
    /// report, and a design whose junctions never come back to the backbone has none
    /// either: both are ambiguous, and the caller still warns.
    #[test]
    fn genuinely_ambiguous_designs_have_no_grouping() {
        let backbone = Part { seq: vec![b'A'; 500], ..part("v", oh("CCGC"), oh("AACC")) };
        let via_x = vec![
            backbone.clone(),
            part("a", oh("AACC"), oh("GGGG")),
            part("b", oh("GGGG"), oh("CCGC")),
            // A second route round, subdividing the same space at a different place.
            part("c", oh("AACC"), oh("TTTT")),
            part("d", oh("TTTT"), oh("CCGC")),
        ];
        assert_eq!(group(&via_x), None, "two subdivisions of the same space");

        let open = vec![backbone, part("a", oh("AACC"), oh("GGGG"))];
        assert_eq!(group(&open), None, "nothing closes back to the backbone");
    }
}
