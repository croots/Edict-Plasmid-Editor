//! The primer library and the sequence analysis behind the primer tool.
//!
//! A primer is a short oligonucleotide, read 5'->3', with two parts: an optional
//! `tail` that does not pair with the template (restriction sites, tags, assembly
//! overlaps) and a `binding` region that does. Primers live in one library shared by
//! every document, kept as a tab-separated file beside the settings so it is easy to
//! read, edit or import by hand.
//!
//! Attaching a primer records it on the document as a `primer_bind` feature over the
//! bases its binding region pairs with, on the strand it reads along (+1 forward, the
//! top strand's own sequence; -1 reverse). The feature keeps a copy of the ordered
//! bases, so if the template is later edited the attachment still shows the primer it
//! was designed from, with any new mismatches highlighted.

use std::path::PathBuf;

use anyhow::{Context as _, Result};
use gpui::{App, AppContext as _, Entity, Global};

use crate::enzymes;
use crate::map_layout;
use crate::model::{self, Feature};

/// The GenBank/`.edna` feature key an attached primer is stored as.
pub const KIND: &str = "primer_bind";
/// Qualifier: the library primer this attachment came from.
pub const ID_QUALIFIER: &str = "primer_id";
/// Qualifier: the 5' tail, 5'->3'. Absent when the primer has none.
pub const TAIL_QUALIFIER: &str = "primer_tail";
/// Qualifier: the binding region, 5'->3' as the primer reads.
pub const BINDING_QUALIFIER: &str = "primer_binding";

#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct Primer {
    pub id: String,
    pub name: String,
    /// 5' tail, upper case; may be empty.
    pub tail: String,
    /// Binding region, upper case, 5'->3'.
    pub binding: String,
    pub notes: String,
}

impl Primer {
    /// The whole oligo as ordered: tail then binding region.
    pub fn full(&self) -> String {
        format!("{}{}", self.tail, self.binding)
    }
}

/// Upper-case IUPAC bases from typed or pasted text; anything else is dropped.
pub fn clean_bases(text: &str) -> String {
    model::sanitize_bases(text).into_iter().map(|b| b.to_ascii_uppercase() as char).collect()
}

// --------------------------------------------------------------------------
// The library file: primers.tsv beside settings.conf

const HEADER: &str = "id\tname\ttail\tbinding\tnotes";

pub fn library_path() -> Option<PathBuf> {
    crate::settings::config_path().map(|p| p.with_file_name("primers.tsv"))
}

/// Primers parsed from the library file, and a note for each line that could not be
/// read. Blank lines, `#` comments and the header are skipped. A line needs at least
/// a name and a binding region; a line without an id is given one.
pub fn parse_library(text: &str) -> (Vec<Primer>, Vec<String>) {
    let mut primers = Vec::new();
    let mut problems = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim_end_matches('\r');
        if line.trim().is_empty() || line.starts_with('#') || line == HEADER {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let get = |k: usize| cols.get(k).map(|s| s.trim()).unwrap_or("");
        let binding = clean_bases(get(3));
        if get(1).is_empty() || binding.is_empty() {
            problems.push(format!("line {}: needs a name and a binding region", i + 1));
            continue;
        }
        let id = if get(0).is_empty() { new_id() } else { get(0).to_string() };
        primers.push(Primer { id, name: get(1).to_string(), tail: clean_bases(get(2)), binding, notes: get(4).to_string() });
    }
    (primers, problems)
}

pub fn serialize_library(primers: &[Primer]) -> String {
    let field = |s: &str| s.replace(['\t', '\n', '\r'], " ");
    let mut out = String::from("# Edict primer library: one primer per line, tab-separated. Tails and binding regions read 5'->3'.\n");
    out.push_str(HEADER);
    out.push('\n');
    for p in primers {
        out.push_str(&format!("{}\t{}\t{}\t{}\t{}\n", field(&p.id), field(&p.name), p.tail, p.binding, field(&p.notes)));
    }
    out
}

/// A fresh primer id: the time in milliseconds plus a counter, in hex.
pub fn new_id() -> String {
    use std::sync::atomic::{AtomicU32, Ordering};
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let ms = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_millis()).unwrap_or(0);
    format!("p{ms:x}{:03x}", NEXT.fetch_add(1, Ordering::Relaxed) & 0xfff)
}

/// The primer library every document shares. Each change is written straight back to
/// the file.
pub struct Library {
    pub primers: Vec<Primer>,
    /// Why the file could not be read or written, for the UI to show. While it could
    /// not be *read*, nothing is written, so a bad read never wipes the file.
    pub problem: Option<String>,
    writable: bool,
}

impl Library {
    fn load() -> Self {
        let Some(path) = library_path() else {
            return Self { primers: Vec::new(), problem: Some("No HOME or XDG_CONFIG_HOME to keep primers in".into()), writable: false };
        };
        match std::fs::read_to_string(&path) {
            Ok(text) => {
                let (primers, problems) = parse_library(&text);
                // Keeping bad lines out of a rewrite would lose them, so treat any as
                // read-only until the user fixes the file.
                let problem = (!problems.is_empty()).then(|| format!("{}: {}", path.display(), problems.join("; ")));
                Self { primers, writable: problem.is_none(), problem }
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Self { primers: Vec::new(), problem: None, writable: true },
            Err(e) => Self { primers: Vec::new(), problem: Some(format!("{}: {e}", path.display())), writable: false },
        }
    }

    pub fn get(&self, id: &str) -> Option<&Primer> {
        self.primers.iter().find(|p| p.id == id)
    }

    fn save(&mut self) {
        if !self.writable {
            return;
        }
        let result: Result<()> = (|| {
            let path = library_path().context("no HOME or XDG_CONFIG_HOME to keep primers in")?;
            if let Some(dir) = path.parent() {
                std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
            }
            model::write_atomic(&path, serialize_library(&self.primers).as_bytes())
        })();
        self.problem = result.err().map(|e| format!("Primers not saved: {e:#}"));
    }

    /// Add a primer and return its id.
    pub fn add(&mut self, primer: Primer, cx: &mut gpui::Context<Self>) -> String {
        let id = primer.id.clone();
        self.primers.push(primer);
        self.save();
        cx.notify();
        id
    }

    pub fn update(&mut self, id: &str, f: impl FnOnce(&mut Primer), cx: &mut gpui::Context<Self>) {
        if let Some(p) = self.primers.iter_mut().find(|p| p.id == id) {
            let before = p.clone();
            f(p);
            if *p != before {
                self.save();
                cx.notify();
            }
        }
    }

    pub fn remove(&mut self, id: &str, cx: &mut gpui::Context<Self>) {
        let n = self.primers.len();
        self.primers.retain(|p| p.id != id);
        if self.primers.len() != n {
            self.save();
            cx.notify();
        }
    }

    /// A name not yet in the library: `stem`, else `stem2`, `stem3`, ….
    pub fn unique_name(&self, stem: &str) -> String {
        let taken = |n: &str| self.primers.iter().any(|p| p.name.eq_ignore_ascii_case(n));
        if !taken(stem) {
            return stem.to_string();
        }
        (2..).map(|i| format!("{stem}{i}")).find(|n| !taken(n)).expect("some name is free")
    }
}

struct GlobalLibrary(Entity<Library>);
impl Global for GlobalLibrary {}

pub fn init(cx: &mut App) {
    let lib = cx.new(|_| Library::load());
    cx.set_global(GlobalLibrary(lib));
}

/// The shared library entity.
pub fn library(cx: &App) -> Entity<Library> {
    cx.global::<GlobalLibrary>().0.clone()
}

// --------------------------------------------------------------------------
// Melting temperature

/// Reaction conditions for a melting-temperature estimate. Defaults are Primer3's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Conditions {
    /// Monovalent cations (Na+, K+), mM.
    pub monovalent_mm: f64,
    /// Mg2+, mM.
    pub divalent_mm: f64,
    /// dNTPs, mM (they chelate Mg2+).
    pub dntp_mm: f64,
    /// Primer, nM.
    pub oligo_nm: f64,
}

impl Default for Conditions {
    fn default() -> Self {
        Self { monovalent_mm: 50.0, divalent_mm: 1.5, dntp_mm: 0.6, oligo_nm: 50.0 }
    }
}

impl Conditions {
    /// Read from the settings' `primer.*` values, each falling back to its default.
    pub fn from_settings(values: &std::collections::BTreeMap<String, String>) -> Self {
        let d = Self::default();
        let get = |k: &str, def: f64| {
            values.get(k).and_then(|v| v.trim().parse::<f64>().ok()).filter(|v| v.is_finite() && *v >= 0.0).unwrap_or(def)
        };
        Self {
            monovalent_mm: get("monovalent_mm", d.monovalent_mm),
            divalent_mm: get("divalent_mm", d.divalent_mm),
            dntp_mm: get("dntp_mm", d.dntp_mm),
            oligo_nm: get("oligo_nm", d.oligo_nm).max(0.001),
        }
    }

    /// Store back into a `primer.*` settings map.
    pub fn to_settings(self, values: &mut std::collections::BTreeMap<String, String>) {
        let trim = |v: f64| {
            let s = format!("{v:.4}");
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        };
        values.insert("monovalent_mm".into(), trim(self.monovalent_mm));
        values.insert("divalent_mm".into(), trim(self.divalent_mm));
        values.insert("dntp_mm".into(), trim(self.dntp_mm));
        values.insert("oligo_nm".into(), trim(self.oligo_nm));
    }

    /// Monovalent cation concentration with Mg2+ folded in the way Primer3 does by
    /// default (von Ahsen et al. 2001): `[mono] + 120*sqrt([Mg2+] - [dNTP])` mM.
    /// dNTPs at or above the Mg2+ leave none free.
    pub fn sodium_equivalent_mm(&self) -> f64 {
        let free = (self.divalent_mm - self.dntp_mm).max(0.0);
        self.monovalent_mm + 120.0 * free.sqrt()
    }
}

/// A polymerase "profile". The melting-temperature model itself never changes
/// (SantaLucia 1998 nearest-neighbour duplex Tm); a profile only sets the reaction
/// conditions its buffer runs under, the Tm new primers are designed to, and how its
/// vendor translates that Tm into an annealing temperature. The vendor calculators
/// use their own salt models, so the annealing guidance here is a starting point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Polymerase {
    /// Taq / standard PCR: Primer3's default conditions, Ta = Tm − 5 °C.
    Standard,
    /// NEB Phusion (HF buffer): 200 µM dNTPs, 500 nM primers; Ta ≈ Tm + 3 °C for
    /// primers over 20 nt.
    Phusion,
    /// NEB Q5: 2 mM Mg²⁺, 200 µM dNTPs, 500 nM primers; anneal near the limiting
    /// primer's Tm.
    Q5,
}

impl Polymerase {
    pub const ALL: [Polymerase; 3] = [Polymerase::Standard, Polymerase::Phusion, Polymerase::Q5];

    pub fn label(self) -> &'static str {
        match self {
            Polymerase::Standard => "Taq / standard",
            Polymerase::Phusion => "Phusion",
            Polymerase::Q5 => "Q5",
        }
    }

    /// The stable key stored in settings.
    pub fn key(self) -> &'static str {
        match self {
            Polymerase::Standard => "standard",
            Polymerase::Phusion => "phusion",
            Polymerase::Q5 => "q5",
        }
    }

    pub fn from_key(k: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|p| p.key() == k)
    }

    /// The reaction conditions this polymerase's buffer sets up (vendor-typical).
    pub fn conditions(self) -> Conditions {
        match self {
            Polymerase::Standard => Conditions::default(),
            Polymerase::Phusion => Conditions { monovalent_mm: 50.0, divalent_mm: 1.5, dntp_mm: 0.8, oligo_nm: 500.0 },
            Polymerase::Q5 => Conditions { monovalent_mm: 50.0, divalent_mm: 2.0, dntp_mm: 0.8, oligo_nm: 500.0 },
        }
    }

    /// The binding-region Tm new primers are designed to reach under this profile.
    pub fn target_tm(self) -> f64 {
        match self {
            Polymerase::Standard => 60.0,
            Polymerase::Phusion => 62.0,
            Polymerase::Q5 => 64.0,
        }
    }

    /// Recommended annealing temperature from the limiting primer's binding Tm,
    /// following each vendor's convention (approximate; see the type's note).
    pub fn annealing(self, tm: f64) -> f64 {
        match self {
            Polymerase::Standard => tm - 5.0,
            Polymerase::Phusion => tm + 3.0,
            Polymerase::Q5 => tm,
        }
    }

    /// One-line guidance for the pane.
    pub fn note(self) -> &'static str {
        match self {
            Polymerase::Standard => "Ta = Tm − 5 °C, Taq-style 3-step PCR.",
            Polymerase::Phusion => "Phusion HF: Ta ≈ Tm + 3 °C for primers over 20 nt. NEB's Tm calculator is authoritative.",
            Polymerase::Q5 => "Q5: anneal near the lower primer's Tm. NEB's Tm calculator is authoritative.",
        }
    }
}

/// The polymerase profile recorded in the settings' `primer.*` values.
pub fn polymerase_from_settings(values: &std::collections::BTreeMap<String, String>) -> Polymerase {
    values.get("polymerase").and_then(|k| Polymerase::from_key(k)).unwrap_or(Polymerase::Standard)
}

/// SantaLucia (1998) unified nearest-neighbour parameters: enthalpy (kcal/mol) and
/// entropy (cal/K.mol) for each 5'->3' top-strand dinucleotide.
fn nearest_neighbour(a: u8, b: u8) -> Option<(f64, f64)> {
    Some(match (a, b) {
        (b'A', b'A') | (b'T', b'T') => (-7.9, -22.2),
        (b'A', b'T') => (-7.2, -20.4),
        (b'T', b'A') => (-7.2, -21.3),
        (b'C', b'A') | (b'T', b'G') => (-8.5, -22.7),
        (b'G', b'T') | (b'A', b'C') => (-8.4, -22.4),
        (b'C', b'T') | (b'A', b'G') => (-7.8, -21.0),
        (b'G', b'A') | (b'T', b'C') => (-8.2, -22.2),
        (b'C', b'G') => (-10.6, -27.2),
        (b'G', b'C') => (-9.8, -24.4),
        (b'G', b'G') | (b'C', b'C') => (-8.0, -19.9),
        _ => return None,
    })
}

/// Estimated melting temperature (°C) of `seq` against its perfect complement, the
/// way Primer3 computes it by default: SantaLucia (1998) nearest-neighbour
/// thermodynamics, SantaLucia's salt correction on the entropy, and Mg2+ folded into
/// a sodium equivalent. `None` for fewer than two bases or any non-ACGT(U) base.
pub fn tm(seq: &[u8], c: &Conditions) -> Option<f64> {
    const R: f64 = 1.987; // gas constant, cal/K.mol
    let s: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).map(|b| if b == b'U' { b'T' } else { b }).collect();
    if s.len() < 2 || s.iter().any(|b| !matches!(b, b'A' | b'C' | b'G' | b'T')) {
        return None;
    }
    let (mut dh, mut ds) = (0.0, 0.0);
    // Initiation penalty at each end, by whether it is an A/T or a G/C pair.
    for end in [s[0], s[s.len() - 1]] {
        let (h, e) = if matches!(end, b'A' | b'T') { (2.3, 4.1) } else { (0.1, -2.8) };
        dh += h;
        ds += e;
    }
    for w in s.windows(2) {
        let (h, e) = nearest_neighbour(w[0], w[1])?;
        dh += h;
        ds += e;
    }
    let symmetric = model::reverse_complement(&s) == s;
    if symmetric {
        ds += -1.4; // symmetry correction
    }
    // SantaLucia salt correction, applied to entropy (phosphates = length - 1).
    let na = c.sodium_equivalent_mm() / 1000.0;
    if na > 0.0 {
        ds += 0.368 * (s.len() - 1) as f64 * na.ln();
    }
    // A self-complementary oligo anneals to a copy of itself (all of it counts);
    // otherwise two strands at equal concentration, so the total is divided by 4.
    let ct = c.oligo_nm * 1e-9 / if symmetric { 1.0 } else { 4.0 };
    Some(dh * 1000.0 / (ds + R * ct.ln()) - 273.15)
}

/// How many of the last five bases (the 3' end) are G or C. Primer3 recommends one
/// to three: at least one helps the polymerase prime, too many risk mispriming.
pub fn gc_clamp(seq: &[u8]) -> usize {
    seq.iter().rev().take(5).filter(|b| matches!(b.to_ascii_uppercase(), b'G' | b'C')).count()
}

// --------------------------------------------------------------------------
// Where a binding region pairs with a sequence

/// One place a binding region pairs with the sequence.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Binding {
    /// Paired top-strand bases are `start .. start + len`, through the origin on a
    /// circular sequence.
    pub start: usize,
    /// A forward primer reads along the top strand (its bases are the top strand's).
    pub forward: bool,
    /// Primer positions (0 = the binding region's 5' base) that do not pair.
    pub mismatches: Vec<usize>,
}

/// Bases at the 3' end of a primer that must pair for it to prime: a mismatch there
/// stops the polymerase extending, so these are required exact in a search.
pub const THREE_PRIME_EXACT: usize = 3;

/// Whether two IUPAC bases can pair (share any concrete base), via the enzyme masks.
fn pairs(primer: u8, template: u8) -> bool {
    let (a, b) = (enzymes::mask(primer), enzymes::mask(template));
    a != 0 && b != 0 && a & b != 0
}

/// Mismatches of `binding` read at top-strand position `start` on one strand, as
/// positions in the primer 5'->3'.
pub fn mismatches_at(seq: &[u8], start: usize, binding: &[u8], forward: bool) -> Vec<usize> {
    let n = seq.len();
    let l = binding.len();
    if n == 0 {
        return (0..l).collect();
    }
    (0..l)
        .filter(|&i| {
            if forward {
                !pairs(binding[i], seq[(start + i) % n])
            } else {
                // Primer base i pairs with the top base l-1-i into the footprint.
                !pairs(binding[i], model::complement(seq[(start + l - 1 - i) % n]))
            }
        })
        .collect()
}

/// Every place `binding` pairs with at most `max_mismatches` mismatches and its last
/// [`THREE_PRIME_EXACT`] bases exact, best first (fewest mismatches, then position,
/// then forward before reverse). Covers both strands; wraps the origin when circular.
pub fn find_bindings(seq: &[u8], circular: bool, binding: &[u8], max_mismatches: usize) -> Vec<Binding> {
    let (n, l) = (seq.len(), binding.len());
    if l == 0 || n < l {
        return Vec::new();
    }
    let last = if circular { n } else { n - l + 1 };
    let exact = THREE_PRIME_EXACT.min(l);
    let fwd: Vec<u8> = binding.iter().map(|&b| enzymes::mask(b)).collect();
    // The reverse primer's reverse complement reads along the top strand.
    let rev: Vec<u8> = model::reverse_complement(binding).into_iter().map(enzymes::mask).collect();
    let at = |i: usize| enzymes::mask(seq[if i < n { i } else { i - n }]);
    // Count mismatches over a run, giving up once the limit is passed.
    let within = |idx: &[u8], range: std::ops::Range<usize>, s: usize| -> bool {
        let mut mm = 0;
        range.into_iter().all(|i| {
            if idx[i] & at(s + i) == 0 {
                mm += 1;
            }
            mm <= max_mismatches
        })
    };
    let mut out = Vec::new();
    for s in 0..last {
        // Forward: the 3' end is the right end of the footprint.
        if (l - exact..l).all(|i| fwd[i] & at(s + i) != 0) && within(&fwd, 0..l - exact, s) {
            out.push(Binding { start: s, forward: true, mismatches: mismatches_at(seq, s, binding, true) });
        }
        // Reverse: its 3' end pairs at the left end of the footprint.
        if (0..exact).all(|i| rev[i] & at(s + i) != 0) && within(&rev, exact..l, s) {
            out.push(Binding { start: s, forward: false, mismatches: mismatches_at(seq, s, binding, false) });
        }
    }
    out.sort_by_key(|b| (b.mismatches.len(), b.start, !b.forward));
    out
}

/// The binding region for a primer whose 5' end sits at top-strand boundary
/// `five_prime`: the shortest length in `min..=max` that reaches `target` °C, or
/// `max` if none does. A forward primer reads rightward from there, a reverse one
/// leftward. `None` if a linear sequence has fewer than `min` bases available.
#[allow(clippy::too_many_arguments)]
pub fn design_binding(seq: &[u8], circular: bool, five_prime: usize, forward: bool, target: f64, c: &Conditions, min: usize, max: usize) -> Option<String> {
    let n = seq.len();
    if n == 0 {
        return None;
    }
    let room = if circular {
        n
    } else if forward {
        n - five_prime.min(n)
    } else {
        five_prime.min(n)
    };
    let max = max.min(room);
    if max < min {
        return None;
    }
    let region = |l: usize| -> Vec<u8> {
        if forward {
            (0..l).map(|i| seq[(five_prime + i) % n]).collect()
        } else {
            let start = (five_prime + n - l) % n;
            let top: Vec<u8> = (0..l).map(|i| seq[(start + i) % n]).collect();
            model::reverse_complement(&top)
        }
    };
    let l = (min..=max).find(|&l| tm(&region(l), c).is_some_and(|t| t >= target)).unwrap_or(max);
    Some(String::from_utf8_lossy(&region(l)).to_ascii_uppercase())
}

// --------------------------------------------------------------------------
// Attached primers (features)

/// Build the `primer_bind` feature that attaches `primer` at binding `b` on a
/// sequence of length `n`.
pub fn feature(primer: &Primer, b: &Binding, n: usize) -> Feature {
    let l = primer.binding.len();
    let segments = enzymes::wrap_span(b.start as i64, (b.start + l) as i64, n);
    let mut qs = vec![(ID_QUALIFIER, primer.id.clone())];
    if !primer.tail.is_empty() {
        qs.push((TAIL_QUALIFIER, primer.tail.clone()));
    }
    qs.push((BINDING_QUALIFIER, primer.binding.clone()));
    if !primer.notes.is_empty() {
        qs.push(("note", primer.notes.clone()));
    }
    Feature::with_qualifiers(KIND, &primer.name, segments, if b.forward { 1 } else { -1 }, qs)
}

/// A primer feature resolved against the sequence, for drawing and the pane.
#[derive(Clone, Debug, PartialEq)]
pub struct Attached {
    /// Index into the document's feature list.
    pub feature: usize,
    /// The library primer, when the feature records one.
    pub id: Option<String>,
    pub name: String,
    pub forward: bool,
    /// The binding footprint is top-strand bases `start .. start + len`, through the
    /// origin when `start + len` passes the end.
    pub start: usize,
    pub len: usize,
    pub tail: String,
    pub binding: String,
    /// Top-strand positions where the primer does not pair, each with the primer's
    /// base there (sorted by position).
    pub mismatches: Vec<(usize, u8)>,
}

fn qualifier(f: &Feature, key: &str) -> Option<String> {
    f.source.as_ref()?.qualifier_values(key).next().map(|v| v.trim().to_string())
}

/// The library primer id recorded on a `primer_bind` feature, if any. `None` for a
/// `primer_bind` imported from another program (it carries no `/primer_id`).
pub fn primer_id(f: &Feature) -> Option<String> {
    qualifier(f, ID_QUALIFIER).filter(|s| !s.is_empty())
}

/// Every primer feature of a document, resolved. A feature with no stored binding
/// region (imported from another program) is taken to match the bases it covers.
pub fn attached(seq: &[u8], circular: bool, features: &[Feature]) -> Vec<Attached> {
    let n = seq.len();
    features
        .iter()
        .enumerate()
        .filter(|(_, f)| f.kind == KIND && !f.segments.is_empty())
        .map(|(i, f)| {
            let (start, end) = map_layout::feature_extent(&f.segments, n, circular);
            let len = end.saturating_sub(start);
            let forward = f.strand >= 0;
            // What the covered bases read as, in the primer's own 5'->3' direction.
            let footprint: Vec<u8> = (0..len).map(|k| seq[(start + k) % n.max(1)]).collect();
            let template = if forward { footprint } else { model::reverse_complement(&footprint) };
            let binding = qualifier(f, BINDING_QUALIFIER)
                .map(|b| clean_bases(&b))
                .filter(|b| !b.is_empty())
                .unwrap_or_else(|| String::from_utf8_lossy(&template).to_ascii_uppercase());
            // If edits changed the footprint length, line the primer up by its 3' end.
            let b = binding.as_bytes();
            let bl = b.len();
            let shift = bl as i64 - len as i64;
            let mut mismatches = Vec::new();
            for k in 0..len {
                // Primer index p over footprint base k (counted along the top strand).
                let p: i64 = if forward { k as i64 + shift } else { bl as i64 - 1 - k as i64 };
                if p < 0 || p as usize >= bl {
                    continue;
                }
                let pos = (start + k) % n.max(1);
                let pb = b[p as usize];
                let t = if forward { seq[pos] } else { model::complement(seq[pos]) };
                if !pairs(pb, t) {
                    mismatches.push((pos, pb));
                }
            }
            Attached {
                feature: i,
                id: qualifier(f, ID_QUALIFIER),
                name: f.label.clone(),
                forward,
                start,
                len,
                tail: qualifier(f, TAIL_QUALIFIER).map(|t| clean_bases(&t)).unwrap_or_default(),
                binding,
                mismatches,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn melting_temperatures_match_primer3() {
        // primer3-py 2.3.0 calc_tm, (A) its defaults (50 mM mono, 1.5 mM Mg, 0.6 mM
        // dNTP, 50 nM oligo) and (B) 50 mM mono, no Mg/dNTP, 250 nM oligo.
        let cases = [
            ("AGCGGATAACAATTTCACACAGGA", 60.806, 56.715),
            ("GTAAAACGACGGCCAGT", 54.695, 51.674),
            ("CAGGAAACAGCTATGAC", 49.095, 46.094),
            ("ATATATATATAT", 10.688, 8.963),
            ("GCGCGCGCGC", 55.86, 54.993),
            ("ACGTACGTACGTACGTACGT", 59.597, 56.131),
            ("TTGACAATTAATCATCGGCTCGTATAATGTGTGG", 65.588, 60.834),
        ];
        let plain = Conditions { monovalent_mm: 50.0, divalent_mm: 0.0, dntp_mm: 0.0, oligo_nm: 250.0 };
        for (s, a, b) in cases {
            let t = tm(s.as_bytes(), &Conditions::default()).unwrap();
            assert!((t - a).abs() < 0.01, "{s}: {t} vs primer3 {a}");
            let t = tm(s.as_bytes(), &plain).unwrap();
            assert!((t - b).abs() < 0.01, "{s}: {t} vs primer3 {b}");
        }
        assert_eq!(tm(b"ACGN", &Conditions::default()), None);
        assert_eq!(tm(b"A", &Conditions::default()), None);
        let d = Conditions::default();
        assert_eq!(tm(b"acgtacgtacgtacgtacgt", &d), tm(b"ACGTACGTACGTACGTACGT", &d));
    }

    #[test]
    fn conditions_round_trip_through_settings() {
        let c = Conditions { monovalent_mm: 50.0, divalent_mm: 1.5, dntp_mm: 0.6, oligo_nm: 250.0 };
        let mut m = std::collections::BTreeMap::new();
        c.to_settings(&mut m);
        assert_eq!(Conditions::from_settings(&m), c);
        assert_eq!(Conditions::from_settings(&std::collections::BTreeMap::new()), Conditions::default());
    }

    #[test]
    fn library_round_trips() {
        let primers = vec![
            Primer { id: "a1".into(), name: "M13 fwd".into(), tail: String::new(), binding: "GTAAAACGACGGCCAGT".into(), notes: "tabs\tand\nnewlines".into() },
            Primer { id: "a2".into(), name: "with tail".into(), tail: "GAATTC".into(), binding: "CAGGAAACAGCTATGAC".into(), notes: String::new() },
        ];
        let (back, problems) = parse_library(&serialize_library(&primers));
        assert!(problems.is_empty());
        assert_eq!(back.len(), 2);
        assert_eq!(back[0].binding, "GTAAAACGACGGCCAGT");
        assert_eq!(back[0].notes, "tabs and newlines");
        assert_eq!(back[1].tail, "GAATTC");
    }

    #[test]
    fn parse_skips_and_reports_bad_lines() {
        let (ps, probs) = parse_library("# comment\n\tNameless\t\t\t\np1\tgood\t\tACGTACGT\t");
        assert_eq!(ps.len(), 1);
        assert_eq!(probs.len(), 1);
    }

    #[test]
    fn finds_both_strands_and_the_exact_3_prime_rule() {
        //            0         1
        //            0123456789012345
        let seq = b"AAAAGGATCCTTTTGGGG";
        // Forward primer = a slice of the top strand.
        let fwd = find_bindings(seq, false, b"GGATCC", 0);
        assert!(fwd.iter().any(|b| b.forward && b.start == 4));
        // Its reverse complement binds the same spot on the other strand.
        let rev = find_bindings(seq, false, b"GGATCC", 0); // GGATCC is its own rev-comp
        assert!(rev.iter().any(|b| !b.forward && b.start == 4));
        // A 3'-terminal mismatch is rejected even when mismatches are allowed.
        assert!(find_bindings(seq, false, b"GGATCA", 2).iter().all(|b| b.start != 4 || !b.forward));
    }

    #[test]
    fn circular_search_wraps_the_origin() {
        let seq = b"CCTTTTTTGG";
        // "GGCC" spans the join (GG at the end, CC at the start).
        let hits = find_bindings(seq, true, b"GGCC", 0);
        assert!(hits.iter().any(|b| b.start == 8 && b.forward));
    }

    #[test]
    fn design_reaches_the_target_tm() {
        let seq: Vec<u8> = b"ATGCGTACGTTAGCGGATAACAATTTCACACAGGAAACAGCTATGACCATG".to_vec();
        let c = Conditions::default();
        let d = design_binding(&seq, false, 0, true, 55.0, &c, 15, 35).unwrap();
        assert!(tm(d.as_bytes(), &c).unwrap() >= 55.0);
        // The shortest that clears the bar: one base fewer should miss it.
        if d.len() > 15 {
            assert!(tm(&seq[..d.len() - 1], &c).unwrap() < 55.0);
        }
    }

    #[test]
    fn attach_then_read_back_flags_mismatches() {
        let seq = b"AAAAGGATCCTTTTAAAA";
        let primer = Primer { id: "x".into(), name: "p".into(), tail: "GAATTC".into(), binding: "GGATCC".into(), notes: String::new() };
        let b = find_bindings(seq, false, primer.binding.as_bytes(), 0).into_iter().find(|b| b.forward).unwrap();
        let f = feature(&primer, &b, seq.len());
        let got = attached(seq, false, std::slice::from_ref(&f));
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].tail, "GAATTC");
        assert_eq!(got[0].start, 4);
        assert!(got[0].mismatches.is_empty());

        // Same footprint, but the ordered primer carried a base that no longer matches.
        let mut mutant = primer.clone();
        mutant.binding = "GGTTCC".into();
        let f2 = feature(&mutant, &b, seq.len());
        let got2 = attached(seq, false, std::slice::from_ref(&f2));
        assert_eq!(got2[0].mismatches.len(), 1);
        assert_eq!(got2[0].mismatches[0].0, 6); // top-strand position of the 3rd base
    }
}
