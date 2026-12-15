//! The Golden Gate Assembly tool view.
//!
//! Pick the type IIS enzymes in the mix and the DNA that goes in it; the tool digests
//! every input, works out which sticky ends ligate, and lists the products. Each
//! product is set up file by file, and what comes out can be inspected scar by scar
//! and written out as a new file.

use std::path::PathBuf;

use gpui::{
    anchored, deferred, div, point, prelude::*, px, AnyElement, Context, Entity, FocusHandle, FontWeight,
    KeyDownEvent, MouseButton, MouseDownEvent, Pixels, Point, SharedString, Subscription, Window,
};

use crate::cloning::{self, golden_gate as gg, pcr, product, Part, Source};
use crate::enzymes;
use crate::map::{self, MapMode, Tone};
use crate::model::{Document, Feature};
use crate::primers;
use crate::settings;
use crate::panes::TextTooltip;
use crate::table::{check, col, radio, table_header, table_row, Column};
use crate::text_input::{InputEvent, TextInput};
use crate::theme;
use crate::workspace::explorer::DraggedEntry;
use crate::workspace::{queue_new_document, NewDocument};

/// The mix until the user picks their own.
const DEFAULT_MIX: &[&str] = &["BsaI"];

const ROW_H: f32 = 30.0;

/// What the enzymes leave of one input, and which of those fragments the user wants in
/// the mix. Rebuilt whenever the mix or the input's PCR choice changes.
#[derive(Default)]
struct Digest {
    /// The molecule that was cut: the file itself, or the amplicon standing in for it.
    len: usize,
    circular: bool,
    /// Its own features, drawn behind the fragments on the picker's map.
    features: Vec<Feature>,
    fragments: Vec<Part>,
    /// Where each fragment lies in that molecule, split in two where it runs through
    /// the origin so the map can draw it.
    spans: Vec<Vec<(usize, usize)>>,
    /// Which fragments go in the reaction.
    picks: Vec<bool>,
}

impl Digest {
    fn picked(&self) -> usize {
        self.picks.iter().filter(|&&on| on).count()
    }

    /// A fragment with a sticky end at both ends: the only kind that can ligate into
    /// an assembly, so it is what the picker starts with.
    fn valid(&self, ix: usize) -> bool {
        self.fragments.get(ix).is_some_and(|p| !p.circular && p.left.is_some() && p.right.is_some())
    }
}

/// The DNA one input puts in the mix, ready to be cut: the file itself, or an amplicon
/// of it along with where on the file that amplicon was copied from.
struct Molecule {
    /// What the fragments are named after, with the amplicon marker when it is one.
    stem: String,
    seq: Vec<u8>,
    circular: bool,
    features: Vec<Feature>,
    copied: Option<cloning::Copied>,
}

/// One piece of DNA going into the reaction.
struct Input {
    /// The file's stem, which product names are built from.
    name: String,
    seq: Vec<u8>,
    features: Vec<Feature>,
    circular: bool,
    /// Left in the list but out of the reaction.
    enabled: bool,
    /// The primers attached to the file, which the amplicons are made of.
    primers: Vec<primers::Attached>,
    /// Every product those primers could give, shortest first.
    amplicons: Vec<pcr::Pair>,
    /// Amplify it first: which of `amplicons` goes in the reaction. `None` uses the
    /// whole sequence as it is.
    pcr: Option<usize>,
    digest: Digest,
    /// What stopped the digest outright: a PCR past the length limit, primers that
    /// give no product. Shown with the reaction's own notes.
    notes: Vec<Note>,
    /// What the amplicon had to say for itself — mismatches, a product round the
    /// origin — shown in the set-up rather than in the reaction's banner.
    warnings: Vec<SharedString>,
}

impl Input {
    fn from_document(doc: &Document, mix: &[usize]) -> Input {
        let seq = (*doc.seq).clone();
        let features = doc.features.to_vec();
        let primers = primers::attached(&seq, doc.circular, &features);
        let amplicons = pcr::pairs(&seq, doc.circular, &primers);
        let mut input = Input {
            name: doc.path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "input".into()),
            seq,
            features,
            circular: doc.circular,
            enabled: true,
            primers,
            amplicons,
            pcr: None,
            digest: Digest::default(),
            notes: Vec::new(),
            warnings: Vec::new(),
        };
        input.refresh(mix);
        input
    }

    /// Cut the input again with `mix`. Picks survive as long as the fragments
    /// themselves do: the same cuts in the same places give the same choices back.
    fn refresh(&mut self, mix: &[usize]) {
        self.notes.clear();
        self.warnings.clear();
        let Some(m) = self.digested() else {
            self.digest = Digest::default();
            return;
        };
        let fragments = cloning::digest_parts(&m.stem, &m.seq, m.circular, &m.features, mix, m.copied);
        let spans: Vec<Vec<(usize, usize)>> = fragments.iter().map(|p| fragment_span(p, m.seq.len())).collect();
        let picks = if spans == self.digest.spans && self.digest.picks.len() == fragments.len() {
            std::mem::take(&mut self.digest.picks)
        } else {
            default_picks(&fragments)
        };
        self.digest = Digest { len: m.seq.len(), circular: m.circular, features: m.features, fragments, spans, picks };
    }

    /// The molecule that actually goes in the mix: the file as it is, or the amplicon
    /// the user picked, in which case where that amplicon sits on the file comes with
    /// it. `None` when the PCR cannot be run, with the reason noted.
    fn digested(&mut self) -> Option<Molecule> {
        let Some(ix) = self.pcr else {
            return Some(Molecule {
                stem: self.name.clone(),
                seq: self.seq.clone(),
                circular: self.circular,
                features: self.features.clone(),
                copied: None,
            });
        };
        let pair = self.amplicons.get(ix)?;
        let name = |i: usize| self.primers.get(i).map(|a| a.name.clone()).unwrap_or_default();
        if pair.too_long {
            self.notes.push(Note::problem(format!(
                "{}: {} → {} would give {} bp, past the {} bp PCR limit",
                self.name,
                name(pair.fwd),
                name(pair.rev),
                crate::editor::thousands(pair.len),
                crate::editor::thousands(pcr::MAX_PRODUCT)
            )));
            return None;
        }
        let Some(amplicon) = pcr::amplify_pair(&self.seq, self.circular, &self.features, &self.primers, pair) else {
            self.notes.push(Note::problem(format!("{}: {} → {} give no product", self.name, name(pair.fwd), name(pair.rev))));
            return None;
        };
        // Said in the set-up, where the template was chosen, rather than in the
        // reaction's banner, which is kept for what is actually wrong.
        self.warnings = amplicon.warnings.iter().map(|w| w.clone().into()).collect();
        // The forward primer's tail leads the product, so the template's own bases
        // start that far in.
        let lead = self.primers.get(pair.fwd).map(|a| a.tail.len()).unwrap_or(0);
        Some(Molecule {
            stem: format!("{}{}", self.name, cloning::AMPLICON_SUFFIX),
            seq: amplicon.seq,
            circular: false,
            features: amplicon.features,
            copied: Some(cloning::Copied { len: self.seq.len(), from: pair.start, lead, span: pair.len }),
        })
    }

    /// The groups this input's picked fragments fill, as the table shows them:
    /// "2", "2–3", or "1, 3" for an input contributing to two slots at once.
    fn group_summary(&self, at: usize, groups: &std::collections::HashMap<(usize, usize), (usize, usize)>) -> SharedString {
        let mut seen: Vec<(usize, usize)> = (0..self.digest.fragments.len()).filter_map(|k| groups.get(&(at, k)).copied()).collect();
        seen.sort_unstable();
        seen.dedup();
        if seen.is_empty() {
            return "—".into();
        }
        seen.iter().map(|&r| gg::group_label(r)).collect::<Vec<_>>().join(", ").into()
    }

    /// Where the input stands, for the button that reopens its set-up: what is being
    /// cut, and how much of it is in the mix.
    fn summary(&self) -> SharedString {
        let picked = self.digest.picked();
        let total = self.digest.fragments.len();
        let what = if self.pcr.is_some() { "PCR" } else { "whole" };
        if total == 1 && picked == 1 {
            return format!("{what} · 1 fragment").into();
        }
        format!("{what} · {picked} of {total} fragments").into()
    }

    /// How long the product actually is: the span between the primers plus the tails,
    /// which are part of the DNA that goes in the mix.
    fn amplicon_len(&self, ix: usize) -> usize {
        let Some(p) = self.amplicons.get(ix) else { return 0 };
        let tail = |i: usize| self.primers.get(i).map(|a| a.tail.len()).unwrap_or(0);
        p.len + tail(p.fwd) + tail(p.rev)
    }

    /// How an amplicon reads in the menu and the table: "F1 → R1 · 1,234 bp @ 5,678".
    /// The position is in there because a primer attached at several sites gives
    /// several pairs with the same two names.
    fn amplicon_label(&self, ix: usize) -> SharedString {
        let Some(p) = self.amplicons.get(ix) else { return "pick…".into() };
        let name = |i: usize| self.primers.get(i).map(|a| a.name.clone()).unwrap_or_default();
        format!(
            "{} → {} · {} bp @ {}",
            name(p.fwd),
            name(p.rev),
            crate::editor::thousands(self.amplicon_len(ix)),
            crate::editor::thousands(p.start + 1)
        )
        .into()
    }
}

/// Something worth saying about the reaction. A problem is shown in the error colour,
/// anything else quietly.
#[derive(Clone)]
struct Note {
    text: SharedString,
    problem: bool,
}

impl Note {
    fn problem(text: impl Into<SharedString>) -> Note {
        Note { text: text.into(), problem: true }
    }

    fn info(text: impl Into<SharedString>) -> Note {
        Note { text: text.into(), problem: false }
    }
}

/// One product, with what the user has decided about it.
struct Row {
    product: product::Product,
    /// The file name to write it as; starts at the suggested one.
    name: Entity<TextInput>,
    /// The name last suggested for it. While the field still reads this, nobody has
    /// typed in it, so a better suggestion may take its place.
    suggested: String,
    keep: bool,
    /// What it is made of, in assembly order.
    components: Vec<Component>,
}

/// One part where it ended up in a product, and the scar that follows it. This is
/// what the assembly view draws and the Parts column lists.
struct Component {
    /// The part's name, as the fragment came out of its file.
    name: SharedString,
    /// Used back-to-front.
    flipped: bool,
    /// Where it starts in the product.
    start: usize,
    len: usize,
    /// The overhang joining it to the next component, spelled out. The last one
    /// closes a circle; on a linear product it is `None`.
    scar: Option<SharedString>,
    /// The slot of the design it fills, if the parts describe one.
    group: Option<(usize, usize)>,
    /// A few of the features it carries, for telling the components apart.
    features: Vec<SharedString>,
    /// What this part is called when a product is named after it: the coding feature
    /// it carries, which is what tells two alternatives for one slot apart.
    tag: String,
    /// The part holds only part of the feature it is named for. Where two alternatives
    /// are the same gene cut differently, this is the whole difference between them.
    tag_cut: bool,
    /// The file it came from, the fallback when the tag does not distinguish.
    stem: String,
}

impl Component {
    /// "pUC19 · BsaI 1" or "←pUC19 · BsaI 1" when it is used back-to-front.
    fn label(&self) -> SharedString {
        if self.flipped {
            format!("←{}", self.name).into()
        } else {
            self.name.clone()
        }
    }
}

/// What the inputs table is sorted by, when it is sorted at all.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Sort {
    Name,
    Length,
    Group,
}

/// Setting up one input, in two steps: what to cut, then what to keep of it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Step {
    /// The file itself, or one of the PCR products its primers give.
    Template,
    /// The fragments the enzymes leave of that template.
    Fragments,
}

/// Why the set-up is open, which is what cancelling it undoes.
enum Origin {
    /// The file was just added: cancelling takes it back out of the reaction.
    Added,
    /// An input already in the list: cancelling puts its template and picks back as
    /// they were when the set-up opened.
    Editing { pcr: Option<usize>, picks: Vec<bool> },
}

/// The input being set up, over the tool.
struct Picker {
    /// Which input, by index into `inputs`.
    input: usize,
    step: Step,
    origin: Origin,
    /// Inputs queued behind this one, when several files were added at once.
    queue: Vec<usize>,
    /// The fragment under the pointer, lit on both the map and the table.
    hover: Option<usize>,
}

pub struct GoldenGateView {
    /// The enzymes in the mix, by index into [`enzymes::all`].
    mix: Vec<usize>,
    inputs: Vec<Input>,
    /// The fragment picker, when one is open.
    picker: Option<Picker>,
    /// The slot each picked fragment fills, by (input, fragment): group 1 is the
    /// backbone, and a part filling two slots carries both numbers. Empty when the
    /// parts do not describe one settled design.
    groups: std::collections::HashMap<(usize, usize), (usize, usize)>,
    /// How many groups the design has, or 0 when the parts describe none.
    group_count: usize,
    /// How the inputs table is sorted, and which way round. `None` keeps them in the
    /// order they were added.
    sort: Option<(Sort, bool)>,
    /// The assembly view, by index into `products`, when one is open.
    assembly_view: Option<usize>,
    /// Whether that view is showing the map rather than the make-up.
    assembly_map: bool,
    products: Vec<Row>,
    /// What the user should know about the reaction: conflicts, dead ends, caps.
    notes: Vec<Note>,
    /// Messages that outlive a recompute: files that would not open, and what the
    /// last Create files did. `notes` itself is rebuilt from the reaction alone.
    sticky: Vec<Note>,
    /// The enzyme dropdown, at the point it was opened from.
    enzyme_menu: Option<Point<Pixels>>,
    search: Entity<TextInput>,
    /// The tool takes focus when a menu opens, so Escape reaches it.
    focus: FocusHandle,
    _subscriptions: Vec<Subscription>,
}

impl GoldenGateView {
    pub fn new(cx: &mut Context<Self>) -> Self {
        let search = cx.new(|cx| TextInput::new("", "Search enzymes", cx));
        let subscriptions = vec![cx.subscribe(&search, |_, _, ev: &InputEvent, cx| {
            if matches!(ev, InputEvent::Changed) {
                cx.notify();
            }
        })];
        let names = settings::shared()
            .golden_gate_enzymes
            .unwrap_or_else(|| DEFAULT_MIX.iter().map(|s| s.to_string()).collect());
        let mix = names.iter().filter_map(|n| enzymes::by_name(n)).collect();
        Self {
            mix,
            inputs: Vec::new(),
            picker: None,
            groups: std::collections::HashMap::new(),
            group_count: 0,
            sort: None,
            assembly_view: None,
            assembly_map: false,
            products: Vec::new(),
            notes: Vec::new(),
            sticky: Vec::new(),
            enzyme_menu: None,
            search,
            focus: cx.focus_handle(),
            _subscriptions: subscriptions,
        }
    }

    // ----- the reaction ------------------------------------------------------------

    /// The parts every enabled input contributes — the fragments picked in its
    /// digest — and anything worth saying about how they were made.
    fn parts(&self) -> (Vec<Part>, Vec<(usize, usize)>, Vec<Note>) {
        let mut parts = Vec::new();
        // Which fragment of which input each part is, so a group worked out from the
        // parts can be shown against the fragment it belongs to.
        let mut origin: Vec<(usize, usize)> = Vec::new();
        let mut notes: Vec<Note> = Vec::new();
        for (i, input) in self.inputs.iter().enumerate().filter(|(_, i)| i.enabled) {
            notes.extend(input.notes.iter().cloned());
            let d = &input.digest;
            for (k, part) in d.fragments.iter().enumerate().filter(|(k, _)| d.picks[*k]) {
                parts.push(part.clone());
                origin.push((i, k));
            }
            // What was left out is on the input's own button and in its set-up, so the
            // banner stays for what is actually wrong.
        }
        (parts, origin, notes)
    }

    /// Redo the reaction. Names the user has typed and keep/discard marks survive, as
    /// long as the product itself does.
    fn recompute(&mut self, cx: &mut Context<Self>) {
        let (parts, origin, rest) = self.parts();
        let mut notes = self.sticky.clone();
        notes.extend(rest);
        if self.inputs.iter().all(|i| !i.enabled) {
            self.products.clear();
            self.groups.clear();
            self.group_count = 0;
            self.notes = notes;
            cx.notify();
            return;
        }
        if self.mix.is_empty() {
            notes.push(Note::problem("No enzymes in the mix: nothing is cut, so the inputs come straight back"));
        }

        // The slots of the design, if the parts describe one: the backbone is group 1
        // and each junction after it starts the next group.
        let grouping = gg::group(&parts);
        self.group_count = grouping.as_ref().map(|g| g.count()).unwrap_or(0);
        self.groups = grouping
            .as_ref()
            .map(|g| {
                origin
                    .iter()
                    .zip(&g.groups)
                    .filter_map(|(&where_from, range)| range.map(|r| (where_from, r)))
                    .collect()
            })
            .unwrap_or_default();

        for (overhang, n) in gg::overhang_conflicts(&parts) {
            // An overhang on several ends is only ambiguous when it does not sit at
            // one settled place in the construct. Where the design groups cleanly,
            // the parts sharing it are alternatives for the same slot — which is how
            // a deliberate set of plasmids is designed — so there is nothing to say.
            if grouping.as_ref().is_some_and(|g| g.is_junction(&overhang)) {
                continue;
            }
            notes.push(Note::problem(format!("Overhang {} is on {n} ends, so the design is ambiguous", overhang.text())));
        }
        // Blunt ends are not said out loud: each product's Ends column shows them,
        // and the fragment set-up shows them per fragment.
        let mut palindromic: Vec<String> = parts
            .iter()
            .flat_map(|p| [p.left.as_ref(), p.right.as_ref()])
            .flatten()
            .filter(|o| o.palindromic())
            .map(|o| o.text())
            .collect();
        palindromic.sort();
        palindromic.dedup();
        if !palindromic.is_empty() {
            notes.push(Note::problem(format!(
                "Overhang {} reads the same on both strands, so parts can join either way round",
                palindromic.join(", ")
            )));
        }

        let (assemblies, truncated) = gg::assemble(&parts, &gg::Params::default());
        if truncated {
            notes.push(Note::problem("Too many products to list them all; narrow the design"));
        }

        // Carry the user's decisions over to the products that are still there. Each
        // old row is claimed once: two assemblies can have the same sequence, and they
        // must not end up sharing one name field.
        let old = std::mem::take(&mut self.products);
        let mut taken = vec![false; old.len()];
        for assembly in &assemblies {
            let p = product::build(&parts, assembly, &self.mix);
            // The make-up, for the table and the assembly view: each part where it
            // ended up, with the scar that joins it to the next.
            let components: Vec<Component> = assembly
                .parts
                .iter()
                .enumerate()
                .map(|(k, step)| {
                    let part = &parts[step.part];
                    let tag = part_tag(part);
                    Component {
                        name: part.name.clone().into(),
                        flipped: step.flipped,
                        start: p.layout.get(k).map(|l| l.2).unwrap_or(0),
                        len: part.seq.len(),
                        scar: assembly.junctions.get(k).map(|o| o.text().into()),
                        group: grouping.as_ref().and_then(|g| g.groups.get(step.part).copied().flatten()),
                        // Primer binding sites belong to the input, not to what came
                        // out of the reaction, so the assembly view leaves them off.
                        features: part
                            .features
                            .iter()
                            .filter(|f| !f.label.trim().is_empty() && f.kind != primers::KIND)
                            // Said out loud where the part holds only part of one, since
                            // that is what a name ending in "-partial" is about.
                            .map(|f| match f.cuts() {
                                (false, false) => f.label.clone().into(),
                                _ => SharedString::from(format!("{} (partial)", f.label)),
                            })
                            .take(4)
                            .collect(),
                        tag: tag.0,
                        tag_cut: tag.1,
                        stem: name_piece(part.source.file_stem()),
                    }
                })
                .collect();
            let same = old
                .iter()
                .enumerate()
                .position(|(i, r)| !taken[i] && r.product.seq == p.seq && r.product.circular == p.circular);
            let plain = product::suggested_name(&parts, assembly);
            let row = match same {
                Some(i) => {
                    taken[i] = true;
                    Row {
                        product: p,
                        name: old[i].name.clone(),
                        suggested: old[i].suggested.clone(),
                        keep: old[i].keep,
                        components,
                    }
                }
                None => {
                    let keep = p.keep_by_default();
                    Row {
                        product: p,
                        name: cx.new(|cx| TextInput::new(plain.clone(), "File name", cx)),
                        suggested: plain,
                        keep,
                        components,
                    }
                }
            };
            self.products.push(row);
        }
        self.rename(&parts, &assemblies, cx);
        self.notes = notes;
        cx.notify();
    }

    /// The inputs in the order the table shows them, as indices into `inputs`. Sorting
    /// is display only: everything else goes on addressing an input by its own index.
    fn sorted_inputs(&self) -> Vec<usize> {
        let mut order: Vec<usize> = (0..self.inputs.len()).collect();
        let Some((key, up)) = self.sort else { return order };
        // What the row shows is what it sorts on, so a PCR'd input sorts by the length
        // of the amplicon and a fragment by the group it was given.
        let shown_len = |i: usize| -> usize {
            let input = &self.inputs[i];
            match input.pcr.filter(|&k| k < input.amplicons.len()) {
                Some(k) => input.amplicon_len(k),
                None => input.seq.len(),
            }
        };
        let first_group = |i: usize| -> (usize, usize) {
            (0..self.inputs[i].digest.fragments.len())
                .filter_map(|k| self.groups.get(&(i, k)).copied())
                .min()
                // Ungrouped inputs gather at the end, whichever way round the sort is.
                .unwrap_or((usize::MAX, usize::MAX))
        };
        order.sort_by(|&a, &b| {
            let ord = match key {
                Sort::Name => self.inputs[a].name.to_lowercase().cmp(&self.inputs[b].name.to_lowercase()),
                Sort::Length => shown_len(a).cmp(&shown_len(b)),
                Sort::Group => first_group(a).cmp(&first_group(b)),
            };
            // A settled order for ties, so rows never shuffle about on a redraw.
            if up {
                ord.then(a.cmp(&b))
            } else {
                ord.reverse().then(a.cmp(&b))
            }
        });
        order
    }

    /// Name the products afresh. A design that gives several products names them after
    /// what tells them apart — the backbone, then what fills each slot they disagree
    /// about — and a single product keeps the plain convention. A field the user has
    /// typed in is left exactly as they left it.
    fn rename(&mut self, parts: &[Part], assemblies: &[gg::Assembly], cx: &mut Context<Self>) {
        let components: Vec<&[Component]> = self.products.iter().map(|r| r.components.as_slice()).collect();
        let distinguishing = distinguishing_names(&components);
        for (i, row) in self.products.iter_mut().enumerate() {
            let next = match &distinguishing {
                Some(names) => names[i].clone(),
                None => match assemblies.get(i) {
                    Some(a) => product::suggested_name(parts, a),
                    None => continue,
                },
            };
            if next == row.suggested {
                continue;
            }
            // Only a field still holding the last suggestion is ours to change.
            let untouched = row.name.read(cx).text().trim() == row.suggested;
            row.suggested = next.clone();
            if untouched {
                row.name.update(cx, |field, cx| field.set_text(next, cx));
            }
        }
    }

    // ----- what the buttons do -----------------------------------------------------

    fn toggle_enzyme(&mut self, ix: usize, cx: &mut Context<Self>) {
        match self.mix.iter().position(|&e| e == ix) {
            Some(at) => {
                self.mix.remove(at);
            }
            None => self.mix.push(ix),
        }
        self.mix.sort_by_key(|&e| enzymes::all()[e].name);
        let names: Vec<String> = self.mix.iter().map(|&e| enzymes::all()[e].name.to_string()).collect();
        if let Err(e) = settings::update_shared(|s| s.golden_gate_enzymes = Some(names)) {
            eprintln!("enzyme mix not saved: {e:#}");
        }
        // Different cuts, so every input's fragments are worked out again.
        let mix = self.mix.clone();
        for input in &mut self.inputs {
            input.refresh(&mix);
        }
        self.recompute(cx);
    }

    fn add_files(&mut self, paths: Vec<PathBuf>, window: &mut Window, cx: &mut Context<Self>) {
        self.sticky.clear();
        let mix = self.mix.clone();
        let mut added = Vec::new();
        for path in paths {
            match Document::open(&path) {
                Ok(doc) => {
                    self.inputs.push(Input::from_document(&doc, &mix));
                    added.push(self.inputs.len() - 1);
                }
                Err(e) => self.sticky.push(Note::problem(format!("{}: {e:#}", path.display()))),
            }
        }
        self.recompute(cx);
        // Set each new file up, one file at a time.
        if let Some((&first, rest)) = added.split_first() {
            self.open_picker(first, rest.to_vec(), Origin::Added, window, cx);
        }
    }

    /// Start the set-up for one input: the template first, or straight to its
    /// fragments when there is nothing to amplify.
    fn open_picker(&mut self, input: usize, queue: Vec<usize>, origin: Origin, window: &mut Window, cx: &mut Context<Self>) {
        let Some(i) = self.inputs.get(input) else { return };
        let step = if i.amplicons.is_empty() { Step::Fragments } else { Step::Template };
        self.picker = Some(Picker { input, step, origin, queue, hover: None });
        // So Escape reaches the tool while the picker is up.
        window.focus(&self.focus);
        cx.notify();
    }

    /// What the input looks like now, to put back if the set-up is cancelled.
    fn snapshot(&self, input: usize) -> Origin {
        match self.inputs.get(input) {
            Some(i) => Origin::Editing { pcr: i.pcr, picks: i.digest.picks.clone() },
            None => Origin::Editing { pcr: None, picks: Vec::new() },
        }
    }

    fn set_step(&mut self, step: Step, cx: &mut Context<Self>) {
        if let Some(p) = self.picker.as_mut() {
            p.step = step;
            p.hover = None;
        }
        cx.notify();
    }

    /// Put a fragment in the mix, or take it out.
    fn toggle_fragment(&mut self, input: usize, fragment: usize, cx: &mut Context<Self>) {
        if let Some(on) = self.inputs.get_mut(input).and_then(|i| i.digest.picks.get_mut(fragment)) {
            *on = !*on;
        }
        self.recompute(cx);
    }

    /// Pick every fragment, only the ones that can ligate, or none at all.
    fn pick_fragments(&mut self, input: usize, which: Pick, cx: &mut Context<Self>) {
        if let Some(i) = self.inputs.get_mut(input) {
            for ix in 0..i.digest.picks.len() {
                i.digest.picks[ix] = match which {
                    Pick::All => true,
                    Pick::Valid => i.digest.valid(ix),
                    Pick::None => false,
                };
            }
        }
        self.recompute(cx);
    }

    /// Close the picker, or move it on to the next file that was added.
    fn close_picker(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        match self.picker.take() {
            Some(Picker { mut queue, .. }) if !queue.is_empty() => {
                let next = queue.remove(0);
                // Everything queued came in with the same drop, so it is still new.
                self.open_picker(next, queue, Origin::Added, window, cx);
            }
            _ => cx.notify(),
        }
    }

    /// Back out of the set-up: a file just added goes away again, and an input being
    /// edited gets its template and picks back. Either way the queue carries on.
    fn cancel_picker(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(p) = self.picker.take() else { return };
        let mut queue = p.queue;
        match p.origin {
            Origin::Added => {
                if p.input < self.inputs.len() {
                    self.inputs.remove(p.input);
                }
                // The files queued behind it shift down with it.
                for q in queue.iter_mut() {
                    *q = q.saturating_sub((*q > p.input) as usize);
                }
            }
            Origin::Editing { pcr, picks } => {
                let mix = self.mix.clone();
                if let Some(i) = self.inputs.get_mut(p.input) {
                    if i.pcr != pcr {
                        i.pcr = pcr;
                        i.refresh(&mix);
                    }
                    // Only if it is still the same digest: the mix cannot change while
                    // the set-up is up, so it is, but the fragments rule either way.
                    if i.digest.picks.len() == picks.len() {
                        i.digest.picks = picks;
                    }
                }
            }
        }
        self.recompute(cx);
        if queue.is_empty() {
            cx.notify();
        } else {
            let next = queue.remove(0);
            self.open_picker(next, queue, Origin::Added, window, cx);
        }
    }

    fn pick_files(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let picked = cx.prompt_for_paths(gpui::PathPromptOptions {
            files: true,
            directories: false,
            multiple: true,
            prompt: Some("Add".into()),
        });
        cx.spawn_in(window, async move |this, cx| {
            if let Ok(Ok(Some(paths))) = picked.await {
                this.update_in(cx, |this, window, cx| this.add_files(paths, window, cx)).ok();
            }
        })
        .detach();
    }

    /// Use the whole input (`None`) or one of its amplicons.
    fn set_amplicon(&mut self, input: usize, pick: Option<usize>, cx: &mut Context<Self>) {
        let mix = self.mix.clone();
        if let Some(i) = self.inputs.get_mut(input) {
            i.pcr = pick;
            // A different molecule goes in the mix, so it is cut afresh.
            i.refresh(&mix);
        }
        // Picking the template is the first step, so it moves on to the fragments
        // that template is cut into.
        if let Some(p) = self.picker.as_mut().filter(|p| p.input == input) {
            p.step = Step::Fragments;
            p.hover = None;
        }
        self.recompute(cx);
    }

    /// Open every kept product as a new untitled tab, named as the table says.
    fn create_files(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let mut made = 0;
        for (i, r) in self.products.iter().enumerate().filter(|(_, r)| r.keep) {
            made += 1;
            let typed = file_stem(r.name.read(cx).text());
            let stem = if typed.is_empty() { format!("product-{}", i + 1) } else { typed };
            queue_new_document(
                NewDocument {
                    stem,
                    seq: r.product.seq.clone(),
                    features: r.product.features.clone(),
                    circular: r.product.circular,
                },
                window,
                cx,
            );
        }
        // The tabs open behind this one, so say what happened and that they are not
        // on disk yet.
        self.sticky = vec![Note::info(format!(
            "{made} new tab{} opened behind this one, unsaved until you save {}",
            if made == 1 { "" } else { "s" },
            if made == 1 { "it" } else { "them" }
        ))];
        self.recompute(cx);
    }

    // ----- rendering ---------------------------------------------------------------

    fn render_toolbar(&self, cx: &mut Context<Self>) -> impl IntoElement {
        let chips = self.mix.iter().map(|&e| {
            div()
                .id(("mix", e))
                .flex()
                .flex_row()
                .items_center()
                .gap_1()
                .px_2()
                .py(px(1.0))
                .rounded_md()
                .bg(theme::active())
                .text_color(theme::accent())
                .child(enzymes::all()[e].name)
                .child(div().text_xs().child("×"))
                .cursor_pointer()
                .on_click(cx.listener(move |this, _, _, cx| this.toggle_enzyme(e, cx)))
        });
        div()
            .flex()
            .flex_row()
            .items_center()
            .gap_2()
            .flex_wrap()
            .px_2()
            .py_1()
            .text_xs()
            .border_b_1()
            .border_color(theme::border())
            .child(div().text_color(theme::muted_text()).child("MIX"))
            .children(chips)
            .when(self.mix.is_empty(), |d| {
                d.child(div().text_color(theme::error()).child("no enzymes — nothing will be cut"))
            })
            .child(button("add-enzyme", "Enzymes…").on_mouse_down(
                MouseButton::Left,
                cx.listener(|this, ev: &MouseDownEvent, window, cx| {
                    this.enzyme_menu = match this.enzyme_menu {
                        Some(_) => None,
                        None => Some(ev.position),
                    };
                    if this.enzyme_menu.is_some() {
                        // A fresh search each time, focused to type into straight away.
                        this.search.update(cx, |s, cx| {
                            s.set_text("", cx);
                            s.focus(window, cx);
                        });
                    } else {
                        window.focus(&this.focus);
                    }
                    cx.notify();
                }),
            ))
            .child(div().flex_1())
            .child(button("add-dna", "Add DNA…").on_click(cx.listener(|this, _, window, cx| this.pick_files(window, cx))))
    }

    fn render_enzyme_menu(&self, cx: &mut Context<Self>) -> Option<impl IntoElement> {
        let position = self.enzyme_menu?;
        let query = self.search.read(cx).text().trim().to_ascii_uppercase();
        // Type IIS first: those are the ones a Golden Gate mix is made of.
        let mut shown: Vec<usize> = enzymes::all()
            .iter()
            .enumerate()
            .filter(|(_, e)| query.is_empty() || e.name.to_ascii_uppercase().contains(&query) || e.site.contains(&query))
            .filter(|(i, e)| e.type_iis() || !query.is_empty() || self.mix.contains(i))
            .map(|(i, _)| i)
            .collect();
        shown.sort_by_key(|&i| (!enzymes::all()[i].type_iis(), enzymes::all()[i].name));
        shown.truncate(200);
        let rows = shown.into_iter().map(|i| {
            let e = &enzymes::all()[i];
            let on = self.mix.contains(&i);
            div()
                .id(("enzyme", i))
                .flex()
                .flex_row()
                .items_center()
                .gap_2()
                .px_2()
                .py(px(2.0))
                .rounded_sm()
                .cursor_pointer()
                .hover(|s| s.bg(theme::hover()))
                .child(check(on))
                .child(div().w(px(80.0)).flex_none().child(e.name))
                .child(div().flex_1().min_w_0().text_color(theme::muted_text()).child(e.site))
                .when(!e.type_iis(), |d| d.child(div().text_xs().text_color(theme::muted_text()).child("blunt/II")))
                .on_click(cx.listener(move |this, _, _, cx| this.toggle_enzyme(i, cx)))
        });
        let list = div()
            .id("enzyme-menu")
            .occlude()
            .w(px(320.0))
            .max_h(px(360.0))
            .p_1()
            .flex()
            .flex_col()
            .gap_1()
            .rounded_md()
            .bg(theme::panel())
            .border_1()
            .border_color(theme::border())
            .shadow_lg()
            .text_sm()
            .text_color(theme::text())
            .on_mouse_down_out(cx.listener(|this, _, _, cx| {
                this.enzyme_menu = None;
                cx.notify();
            }))
            .child(self.search.clone())
            .child(div().id("enzyme-rows").flex().flex_col().overflow_y_scroll().children(rows));
        Some(deferred(anchored().position(position).snap_to_window_with_margin(px(8.0)).child(list)).with_priority(1))
    }

    fn render_inputs(&self, cx: &mut Context<Self>) -> impl IntoElement {
        // A sortable heading: clicking it sorts by that column, clicking it again
        // turns the sort round.
        let sortable = |c: InCol, key: Sort, label: &'static str, cx: &mut Context<Self>| {
            let on = self.sort == Some((key, true)) || self.sort == Some((key, false));
            let arrow = match self.sort {
                Some((k, up)) if k == key => {
                    if up {
                        " ↑"
                    } else {
                        " ↓"
                    }
                }
                _ => "",
            };
            col(c, div())
                .id(("sort", key as usize))
                .cursor_pointer()
                .when(on, |d| d.text_color(theme::accent()))
                .hover(|s| s.text_color(theme::text()))
                .child(format!("{label}{arrow}"))
                .on_click(cx.listener(move |this, _, _, cx| {
                    this.sort = match this.sort {
                        // Third click on the same column puts the list back in the
                        // order the files were added.
                        Some((k, true)) if k == key => Some((key, false)),
                        Some((k, false)) if k == key => None,
                        _ => Some((key, true)),
                    };
                    cx.notify();
                }))
        };
        let header = table_header()
            .child(col(InCol::Check, div()))
            .child(sortable(InCol::Name, Sort::Name, "Input", cx))
            .child(sortable(InCol::Length, Sort::Length, "Length", cx))
            .child(col(InCol::Topology, div().child("Form")))
            .child(sortable(InCol::Group, Sort::Group, "Group", cx))
            .child(col(InCol::Setup, div().child("Goes in as")))
            .child(col(InCol::Remove, div()));
        let rows: Vec<_> = self
            .sorted_inputs()
            .into_iter()
            .enumerate()
            // `i` stays the input's own index, whatever order it is shown in; `at` is
            // where it sits on screen, which is what the striping follows.
            .filter_map(|(at, i)| self.inputs.get(i).map(|input| (i, at, input)))
            .map(|(i, at, input)| {
                let group = input.group_summary(i, &self.groups);
                // What actually goes in the mix: a picked amplicon is linear and its
                // own length, whatever the file is.
                let (len, circular) = match input.pcr.filter(|&k| k < input.amplicons.len()) {
                    Some(k) => (input.amplicon_len(k), false),
                    None => (input.seq.len(), input.circular),
                };
                table_row()
                    .id(("input", i))
                    .h(px(ROW_H))
                    .text_sm()
                    .when(!input.enabled, |d| d.text_color(theme::muted_text()))
                    .when(at % 2 == 1, |d| d.bg(theme::app_bg()))
                    .hover(|s| s.bg(theme::hover()))
                    .cursor_pointer()
                    // The whole row toggles the input in or out, as the restriction
                    // pane's rows do.
                    .on_click(cx.listener(move |this, _, _, cx| {
                        if let Some(input) = this.inputs.get_mut(i) {
                            input.enabled = !input.enabled;
                        }
                        this.recompute(cx);
                    }))
                    .child(col(InCol::Check, div()).child(check(input.enabled)))
                    .child(col(InCol::Name, div().child(input.name.clone())))
                    .child(col(InCol::Length, div().child(crate::editor::thousands(len))))
                    .child(col(InCol::Topology, div().child(if circular { "circular" } else { "linear" })))
                    // Which slot of the design it fills, worked out from the ends of
                    // everything in the mix.
                    .child(col(
                        InCol::Group,
                        div()
                            .when(group.as_ref() != "—", |d| d.text_color(theme::accent()))
                            .when(group.as_ref() == "—", |d| d.text_color(theme::muted_text()))
                            .child(group),
                    ))
                    // One button for the whole set-up: what is cut, and what is kept
                    // of it. It says where the input stands and reopens the flow.
                    .child(
                        col(InCol::Setup, div())
                            .id(("setup", i))
                            .on_click(|_, _, cx| cx.stop_propagation())
                            .child(
                                button(("setup-btn", i), input.summary())
                                    .tooltip(|_, cx| {
                                        cx.new(|_| TextTooltip("Choose the template and the fragments that go in the mix".into())).into()
                                    })
                                    .on_click(cx.listener(move |this, _, window, cx| {
                                        let origin = this.snapshot(i);
                                        this.open_picker(i, Vec::new(), origin, window, cx)
                                    })),
                            ),
                    )
                    .child(
                        col(InCol::Remove, div().flex().justify_center())
                            .id(("remove", i))
                            .cursor_pointer()
                            .text_color(theme::muted_text())
                            .hover(|s| s.text_color(theme::error()))
                            .child("×")
                            .tooltip(|_, cx| cx.new(|_| TextTooltip("Remove this input".into())).into())
                            .on_click(cx.listener(move |this, _, _, cx| {
                                cx.stop_propagation();
                                if i < this.inputs.len() {
                                    this.inputs.remove(i);
                                }
                                // The indices behind it shift, so any picker closes.
                                this.picker = None;
                                this.recompute(cx);
                            })),
                    )
            })
            .collect();
        div()
            .flex()
            .flex_col()
            .flex_none()
            .child(header)
            .when(rows.is_empty(), |d| {
                d.child(
                    div()
                        .flex()
                        .flex_col()
                        .items_center()
                        .gap_1()
                        .px_2()
                        .py_4()
                        .text_sm()
                        .child(div().text_color(theme::text()).child("Nothing to cut yet"))
                        .child(
                            div()
                                .text_xs()
                                .text_color(theme::muted_text())
                                .child("Add the vector and the inserts: drag files in from the explorer, drop them here, or use the button."),
                        )
                        .child(
                            button("add-dna-empty", "Add DNA…")
                                .mt_1()
                                .on_click(cx.listener(|this, _, window, cx| this.pick_files(window, cx))),
                        ),
                )
            })
            .child(div().id("input-rows").max_h(px(200.0)).flex().flex_col().overflow_y_scroll().children(rows))
    }

    fn render_products(&self, cx: &mut Context<Self>) -> impl IntoElement {
        let header = table_header()
            .child(col(OutCol::Keep, div()))
            .child(col(OutCol::Name, div().child("Product")))
            .child(col(OutCol::Parts, div().child("Parts")))
            .child(col(OutCol::Length, div().child("Length")))
            .child(col(OutCol::Topology, div().child("Form")))
            .child(col(OutCol::Ends, div().child("Ends")))
            .child(col(OutCol::Note, div().child("Notes")))
            .child(col(OutCol::Preview, div()));
        let rows: Vec<_> = self
            .products
            .iter()
            .enumerate()
            .map(|(i, r)| {
                let note: SharedString = if !r.product.recut.is_empty() {
                    let names: Vec<&str> = r.product.recut.iter().map(|&e| enzymes::all()[e].name).collect();
                    format!("cut again by {}", names.join(", ")).into()
                } else if r.product.layout.len() == 1 && !r.product.circular {
                    "nothing ligated to it".into()
                } else {
                    "".into()
                };
                // Both ends of a linear product, so a blunt one is plain to see.
                let ends: SharedString = if r.product.circular {
                    "—".into()
                } else {
                    let end = |o: Option<&crate::enzymes::Overhang>| match o {
                        Some(o) => o.text(),
                        None => "blunt".to_string(),
                    };
                    format!("{} / {}", end(r.product.left.as_ref()), end(r.product.right.as_ref())).into()
                };
                let blunt = !r.product.circular && (r.product.left.is_none() || r.product.right.is_none());
                table_row()
                    .id(("product", i))
                    // One line per part, so the row is as tall as its make-up needs.
                    .min_h(px(ROW_H))
                    .py_1()
                    .items_start()
                    .text_sm()
                    .when(i % 2 == 1, |d| d.bg(theme::app_bg()))
                    .hover(|s| s.bg(theme::hover()))
                    .cursor_pointer()
                    // Anywhere on the row flips keep/discard; the name field and the
                    // Preview button keep their own clicks.
                    .on_click(cx.listener(move |this, _, _, cx| {
                        if let Some(row) = this.products.get_mut(i) {
                            row.keep = !row.keep;
                        }
                        cx.notify();
                    }))
                    .child(col(OutCol::Keep, div()).child(check(r.keep)))
                    .child(col(OutCol::Name, div()).id(("name", i)).on_click(|_, _, cx| cx.stop_propagation()).child(r.name.clone()))
                    .child(col(
                        OutCol::Parts,
                        div()
                            .flex()
                            .flex_col()
                            .text_color(theme::muted_text())
                            .children(r.components.iter().map(|c| div().overflow_hidden().text_ellipsis().child(c.label()))),
                    ))
                    .child(col(OutCol::Length, div().child(crate::editor::thousands(r.product.len()))))
                    .child(col(
                        OutCol::Topology,
                        div()
                            .when(r.product.circular, |d| d.text_color(theme::accent()))
                            .child(if r.product.circular { "circular" } else { "linear" }),
                    ))
                    .child(col(
                        OutCol::Ends,
                        // A blunt end is why a linear product is a dead end, so it is
                        // called out rather than left to read as data.
                        div().when(blunt, |d| d.text_color(theme::error())).child(ends),
                    ))
                    .child(col(OutCol::Note, div().text_color(theme::muted_text()).child(note)))
                    .child(
                        col(OutCol::Preview, div().flex().justify_end()).child(
                            button(("assembly", i), "Assembly")
                                .tooltip(|_, cx| cx.new(|_| TextTooltip("Show what this product is made of, scar by scar".into())).into())
                                .on_click(cx.listener(move |this, _, window, cx| {
                                    cx.stop_propagation();
                                    this.assembly_view = Some(i);
                                    // So Escape reaches the tool while it is up.
                                    window.focus(&this.focus);
                                    cx.notify();
                                })),
                        ),
                    )
            })
            .collect();
        let kept = self.products.iter().filter(|r| r.keep).count();
        div()
            .flex()
            .flex_col()
            .flex_1()
            .min_h_0()
            .child(
                div()
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_2()
                    .px_2()
                    .py_1()
                    .text_xs()
                    .text_color(theme::muted_text())
                    .border_t_1()
                    .border_color(theme::border())
                    .child(format!("{} product{}", self.products.len(), if self.products.len() == 1 { "" } else { "s" }))
                    // What the design turned out to be, when the parts describe one.
                    .children((self.group_count > 0).then(|| {
                        div().child(format!("· {} groups, backbone first", self.group_count))
                    }))
                    .child(div().flex_1())
                    .child(if kept == 0 {
                        inert_button("create", "Create files")
                    } else {
                        // The tool's point: fill it, the way the app's other primary
                        // actions are filled.
                        button("create", if kept == 1 { "Create 1 file".to_string() } else { format!("Create {kept} files") })
                            .bg(theme::accent())
                            .border_color(theme::accent())
                            .text_color(theme::app_bg())
                            .hover(|s| s.bg(theme::accent().opacity(0.85)))
                            .on_click(cx.listener(|this, _, window, cx| this.create_files(window, cx)))
                    }),
            )
            .child(header)
            .child(div().id("product-rows").flex_1().min_h_0().flex().flex_col().overflow_y_scroll().children(rows))
    }

    /// Setting one input up, over the tool: first what the enzymes cut, then which of
    /// the fragments they leave goes in the mix.
    fn render_picker(&self, window: &Window, cx: &mut Context<Self>) -> Option<AnyElement> {
        let p = self.picker.as_ref()?;
        let at = p.input;
        let input = self.inputs.get(at)?;
        let viewport = window.viewport_size();
        // With nothing to amplify there is only one step, so it is not numbered.
        let steps = !input.amplicons.is_empty();
        // Cancelling a file that was just added takes it back out; cancelling an input
        // already in the list puts it back as it was.
        let added = matches!(p.origin, Origin::Added);
        let cancel = button("picker-cancel", if added { "Cancel" } else { "Revert" })
            .tooltip(move |_, cx| {
                let what = if added { "Take this file back out of the reaction" } else { "Put the template and picks back as they were" };
                cx.new(|_| TextTooltip(what.into())).into()
            })
            .on_click(cx.listener(|this, _, window, cx| this.cancel_picker(window, cx)));
        let (body, footer) = match p.step {
            Step::Template => self.picker_template(at, input, cancel, cx),
            Step::Fragments => self.picker_fragments(at, input, p, cancel, cx),
        };
        let heading = match p.step {
            Step::Template => "What goes in the reaction",
            Step::Fragments => "Which fragments to keep",
        };
        let panel = div()
            .id("fragment-picker")
            .occlude()
            .w(px(880.0).min(viewport.width - px(48.0)))
            .max_h(viewport.height - px(80.0))
            .flex()
            .flex_col()
            .rounded_lg()
            .bg(theme::panel())
            .border_1()
            .border_color(theme::border())
            .shadow_lg()
            .text_color(theme::text())
            .child(
                div()
                    .flex()
                    .flex_row()
                    .items_baseline()
                    .gap_2()
                    .px_4()
                    .py_3()
                    .border_b_1()
                    .border_color(theme::border())
                    .child(div().font_weight(FontWeight::SEMIBOLD).child(input.name.clone()))
                    .child(div().text_sm().text_color(theme::muted_text()).child(heading))
                    .child(div().flex_1())
                    .children(steps.then(|| {
                        div()
                            .text_xs()
                            .text_color(theme::muted_text())
                            .child(format!("Step {} of 2", if p.step == Step::Template { 1 } else { 2 }))
                    })),
            )
            .child(body)
            .child(footer);
        Some(
            deferred(
                anchored().position(point(px(0.0), px(0.0))).child(
                    div()
                        .id("fragment-picker-backdrop")
                        .occlude()
                        .w(viewport.width)
                        .h(viewport.height)
                        .flex()
                        .items_center()
                        .justify_center()
                        .bg(gpui::hsla(0.0, 0.0, 0.0, 0.35))
                        .child(panel),
                ),
            )
            .with_priority(2)
            .into_any_element(),
        )
    }

    /// Step one: the file as it is, or one of the products its own attached primers
    /// give. Nothing here needs the primer library — a primer that is attached is
    /// already known to bind, and its strand says which end of the product it makes.
    fn picker_template(
        &self,
        at: usize,
        input: &Input,
        cancel: gpui::Stateful<gpui::Div>,
        cx: &mut Context<Self>,
    ) -> (AnyElement, AnyElement) {
        let choice = |key: usize, label: SharedString, detail: SharedString, pick: Option<usize>, on: bool, cx: &mut Context<Self>| {
            div()
                .id(("template", key))
                .flex()
                .flex_row()
                .items_center()
                .gap_3()
                .px_4()
                .py_2()
                .text_sm()
                .cursor_pointer()
                .hover(|s| s.bg(theme::hover()))
                .when(on, |d| d.bg(theme::active()))
                .child(radio(on))
                .child(div().flex_none().child(label))
                .child(div().flex_1().min_w_0().text_xs().text_color(theme::muted_text()).child(detail))
                .on_click(cx.listener(move |this, _, _, cx| this.set_amplicon(at, pick, cx)))
        };
        let whole: SharedString =
            format!("{} bp · {}", crate::editor::thousands(input.seq.len()), if input.circular { "circular" } else { "linear" })
                .into();
        let mut body = div()
            .id("template-rows")
            .flex_1()
            .min_h_0()
            .flex()
            .flex_col()
            .overflow_y_scroll()
            .child(choice(usize::MAX, "Whole sequence".into(), whole, None, input.pcr.is_none(), cx));
        for (k, pair) in input.amplicons.iter().enumerate() {
            let mut detail: Vec<&str> = Vec::new();
            if pair.through_origin {
                detail.push("through the origin");
            }
            if pair.too_long {
                detail.push("too long to amplify");
            }
            body = body.child(choice(k, input.amplicon_label(k), detail.join(" · ").into(), Some(k), input.pcr == Some(k), cx));
        }
        if input.amplicons.is_empty() {
            let why = if input.primers.is_empty() {
                "No primers are attached to this file, so there is nothing to amplify."
            } else {
                "The attached primers give no product, so there is nothing to amplify."
            };
            body = body.child(div().px_4().py_2().text_xs().text_color(theme::muted_text()).child(why));
        }
        let footer = div()
            .flex()
            .flex_row()
            .items_center()
            .gap_3()
            .px_4()
            .py_2()
            .border_t_1()
            .border_color(theme::border())
            .text_xs()
            .child(div().text_color(theme::muted_text()).child("Amplify it first, or cut the file as it is."))
            .child(div().flex_1())
            .child(cancel)
            .child(
                button("picker-next", "Fragments →")
                    .bg(theme::accent())
                    .border_color(theme::accent())
                    .text_color(theme::app_bg())
                    .hover(|s| s.bg(theme::accent().opacity(0.85)))
                    .on_click(cx.listener(|this, _, _, cx| this.set_step(Step::Fragments, cx))),
            );
        (body.into_any_element(), footer.into_any_element())
    }

    /// Step two: a map of what the enzymes leave of the template, with the same
    /// fragments as a table beneath it. Clicking either ticks a fragment into the mix.
    fn picker_fragments(
        &self,
        at: usize,
        input: &Input,
        p: &Picker,
        cancel: gpui::Stateful<gpui::Div>,
        cx: &mut Context<Self>,
    ) -> (AnyElement, AnyElement) {
        let d = &input.digest;

        // The map: the template's own features behind, faded, then one bar per
        // fragment, solid where it goes in the mix.
        let context = d.features.len();
        let mut features = d.features.clone();
        let mut tones = vec![Tone::Faded; context];
        for (i, part) in d.fragments.iter().enumerate() {
            features.push(Feature {
                kind: "fragment".into(),
                label: format!("F{} · {} bp", i + 1, crate::editor::thousands(part.seq.len())),
                segments: d.spans[i].clone(),
                strand: 0,
                source: None,
            });
            tones.push(if d.picks[i] { Tone::Normal } else { Tone::Unchosen });
        }
        let clickable: Vec<bool> = (0..features.len()).map(|f| f >= context).collect();
        // Changing the template gives a different set of fragments, so a stale hover
        // from the old one is dropped rather than marking the wrong bar.
        let marked = p.hover.filter(|&h| h < d.fragments.len()).map(|h| context + h);
        let me = cx.entity().downgrade();
        let on_click: map::OnFeatureClick = std::rc::Rc::new(move |f, _, cx| {
            let Some(i) = f.checked_sub(context) else { return };
            me.update(cx, |this, cx| this.toggle_fragment(at, i, cx)).ok();
        });
        let mode = if d.circular { MapMode::Circular } else { MapMode::Linear };
        let height = if mode == MapMode::Circular { 320.0 } else { 180.0 };
        let map_box = div()
            .flex_none()
            .h(px(height))
            .border_b_1()
            .border_color(theme::border())
            .overflow_hidden()
            .child(map::preview(map::Preview {
                mode,
                len: d.len,
                name: input.name.clone(),
                features,
                tones,
                marked,
                band: None,
                height,
                clickable,
                on_click: Some(on_click),
            }));

        // The table: every fragment, its ends, and whether it can ligate at all.
        let header = table_header()
            .child(col(FragCol::Pick, div()))
            .child(col(FragCol::Name, div().child("Fragment")))
            .child(col(FragCol::Group, div().child("Group")))
            .child(col(FragCol::Span, div().child("Position")))
            .child(col(FragCol::Length, div().child("Length")))
            .child(col(FragCol::Left, div().child("Left end")))
            .child(col(FragCol::Right, div().child("Right end")))
            .child(col(FragCol::Features, div().child("Features")))
            .child(col(FragCol::Note, div().child("Notes")));
        let rows: Vec<_> = d
            .fragments
            .iter()
            .enumerate()
            .map(|(i, part)| {
                let on = d.picks[i];
                let span: SharedString = if part.circular {
                    "whole circle".into()
                } else {
                    let (start, end) = (d.spans[i][0].0, d.spans[i].last().map(|s| s.1).unwrap_or(0));
                    format!("{}–{}", crate::editor::thousands(start + 1), crate::editor::thousands(end)).into()
                };
                // The slot it fills; only a fragment that is in the mix has one.
                let group: SharedString = match self.groups.get(&(at, i)) {
                    Some(&r) => gg::group_label(r).into(),
                    None => "—".into(),
                };
                let end = |o: Option<&crate::enzymes::Overhang>| -> SharedString {
                    match o {
                        Some(o) => o.text().into(),
                        None => "blunt".into(),
                    }
                };
                let labels: Vec<&str> =
                    part.features.iter().filter(|f| !f.label.trim().is_empty()).map(|f| f.label.as_str()).take(6).collect();
                let note: SharedString = if part.circular {
                    "uncut circle: no ends to ligate".into()
                } else if part.left.is_none() && part.right.is_none() {
                    "no sticky ends: cannot ligate".into()
                } else if part.left.is_none() || part.right.is_none() {
                    "one sticky end: can only cap an assembly".into()
                } else if part.left.as_ref().zip(part.right.as_ref()).is_some_and(|(l, r)| l.bases == r.bases) {
                    "both ends read the same".into()
                } else {
                    "".into()
                };
                table_row()
                    .id(("fragment", i))
                    .h(px(ROW_H))
                    .text_sm()
                    .when(!on, |r| r.text_color(theme::muted_text()))
                    .when(i % 2 == 1, |r| r.bg(theme::app_bg()))
                    .when(p.hover == Some(i), |r| r.bg(theme::hover()))
                    .cursor_pointer()
                    .hover(|s| s.bg(theme::hover()))
                    .on_hover(cx.listener(move |this, over: &bool, _, cx| {
                        let Some(p) = this.picker.as_mut() else { return };
                        let hover = if *over { Some(i) } else { p.hover.filter(|&h| h != i) };
                        if p.hover != hover {
                            p.hover = hover;
                            cx.notify();
                        }
                    }))
                    .on_click(cx.listener(move |this, _, _, cx| this.toggle_fragment(at, i, cx)))
                    .child(col(FragCol::Pick, div()).child(check(on)))
                    .child(col(FragCol::Name, div().child(format!("F{}", i + 1))))
                    .child(col(
                        FragCol::Group,
                        div().text_color(if group == "—" { theme::muted_text() } else { theme::accent() }).child(group),
                    ))
                    .child(col(FragCol::Span, div().child(span)))
                    .child(col(FragCol::Length, div().child(crate::editor::thousands(part.seq.len()))))
                    .child(col(FragCol::Left, div().child(end(part.left.as_ref()))))
                    .child(col(FragCol::Right, div().child(end(part.right.as_ref()))))
                    .child(col(FragCol::Features, div().text_color(theme::muted_text()).child(labels.join(", "))))
                    .child(col(FragCol::Note, div().text_color(theme::muted_text()).child(note)))
            })
            .collect();

        let mix: Vec<&str> = self.mix.iter().map(|&e| enzymes::all()[e].name).collect();
        let cut_with = if mix.is_empty() {
            "no enzymes in the mix, so nothing is cut".to_string()
        } else {
            format!("cut with {}", mix.join(" + "))
        };
        let what = match input.pcr {
            None => "the whole sequence".to_string(),
            Some(k) => format!("PCR product {}", input.amplicon_label(k)),
        };
        let body = div()
            .flex_1()
            .min_h_0()
            .flex()
            .flex_col()
            .child(
                div()
                    .flex_none()
                    .flex()
                    .flex_col()
                    .gap(px(1.0))
                    .px_4()
                    .py_2()
                    .text_xs()
                    .text_color(theme::muted_text())
                    .border_b_1()
                    .border_color(theme::border())
                    .child(format!("{what}, {cut_with}. Tick the fragments that go in the reaction, on the map or in the table."))
                    // What the PCR had to say, said where the PCR was chosen.
                    .children(input.warnings.iter().map(|w| div().child(w.clone()))),
            )
            .child(map_box)
            .child(header)
            .child(div().id("fragment-rows").flex_1().min_h_0().flex().flex_col().overflow_y_scroll().children(rows))
            .when(d.fragments.is_empty(), |d| {
                d.child(div().px_4().py_3().text_sm().text_color(theme::muted_text()).child("Nothing to cut here."))
            });

        let link = |id: &'static str, text: &'static str| {
            div().id(id).text_xs().text_color(theme::accent()).cursor_pointer().hover(|s| s.text_color(theme::text())).child(text)
        };
        let queued = p.queue.len();
        let footer = div()
            .flex()
            .flex_row()
            .items_center()
            .gap_3()
            .px_4()
            .py_2()
            .border_t_1()
            .border_color(theme::border())
            .text_xs()
            // Back to the template, unless there was never a choice to make.
            .children((!input.amplicons.is_empty()).then(|| {
                button("picker-back", "← Back").on_click(cx.listener(|this, _, _, cx| this.set_step(Step::Template, cx)))
            }))
            .child(div().text_color(theme::muted_text()).child(format!("{} of {} fragments in the mix", d.picked(), d.fragments.len())))
            .child(link("pick-all", "All").on_click(cx.listener(move |this, _, _, cx| this.pick_fragments(at, Pick::All, cx))))
            .child(
                link("pick-valid", "Ligatable only")
                    .on_click(cx.listener(move |this, _, _, cx| this.pick_fragments(at, Pick::Valid, cx))),
            )
            .child(link("pick-none", "None").on_click(cx.listener(move |this, _, _, cx| this.pick_fragments(at, Pick::None, cx))))
            .child(div().flex_1())
            .children((queued > 0).then(|| {
                div().text_color(theme::muted_text()).child(format!("{queued} more file{} to set up", if queued == 1 { "" } else { "s" }))
            }))
            .child(cancel)
            .child(
                button("picker-done", if queued > 0 { "Next file →" } else { "Done" })
                    .bg(theme::accent())
                    .border_color(theme::accent())
                    .text_color(theme::app_bg())
                    .hover(|s| s.bg(theme::accent().opacity(0.85)))
                    .on_click(cx.listener(|this, _, window, cx| this.close_picker(window, cx))),
            );
        (body.into_any_element(), footer.into_any_element())
    }

    /// The finished product on a map, in the same window: the junctions are features
    /// of their own, so every scar is on it. Primer binding sites are left off — they
    /// belong to the inputs, not to what came out.
    fn assembly_map_view(&self, r: &Row) -> AnyElement {
        let features: Vec<Feature> = r.product.features.iter().filter(|f| f.kind != primers::KIND).cloned().collect();
        let mode = if r.product.circular { MapMode::Circular } else { MapMode::Linear };
        let height = if mode == MapMode::Circular { 420.0 } else { 260.0 };
        div()
            .id("assembly-map-view")
            .flex_1()
            .min_h_0()
            .overflow_y_scroll()
            .child(div().h(px(height)).child(map::preview(map::Preview {
                mode,
                len: r.product.len(),
                // No name in the middle: the window's own header carries it, and here
                // it only lands on top of the features and the length.
                name: String::new(),
                features,
                tones: Vec::new(),
                marked: None,
                band: None,
                height,
                clickable: Vec::new(),
                on_click: None,
            })))
            .into_any_element()
    }

    /// The assembly view: one product laid out as what it is made of, with every scar
    /// spelled out — each ligation point, and the sticky ends of a linear product.
    fn render_assembly(&self, window: &Window, cx: &mut Context<Self>) -> Option<AnyElement> {
        let at = self.assembly_view?;
        let r = self.products.get(at)?;
        let viewport = window.viewport_size();
        let circular = r.product.circular;
        let n = r.components.len();
        let name = r.name.read(cx).text().trim().to_string();
        let title: SharedString = if name.is_empty() { "Product".into() } else { name.into() };

        // The end of a linear product, or the scar closing a circle.
        let outer = |o: Option<&crate::enzymes::Overhang>| -> SharedString {
            match o {
                Some(o) => o.text().into(),
                None => "blunt".into(),
            }
        };
        let closing: Option<SharedString> = circular.then(|| r.components.last().and_then(|c| c.scar.clone())).flatten();

        // A scar: the bases that were ligated, spelled out wherever they occur.
        let scar_chip = |key: usize, text: SharedString, blunt: bool| {
            div()
                .id(("scar", key))
                .flex_none()
                .flex()
                .flex_col()
                .items_center()
                .px_2()
                .py(px(2.0))
                .rounded_md()
                .border_1()
                .border_color(if blunt { theme::error() } else { theme::border() })
                .bg(theme::app_bg())
                .child(div().text_sm().font_weight(FontWeight::SEMIBOLD).child(text))
                .child(div().text_color(theme::muted_text()).text_size(px(9.0)).child(if blunt { "no overhang" } else { "scar" }))
        };
        // One component: its own colour, which the table repeats, so the two read as
        // one picture.
        let block = |k: usize, c: &Component| {
            let fill = theme::feature_ix(k);
            div()
                .id(("component", k))
                .flex_none()
                .min_w(px(110.0))
                .max_w(px(220.0))
                .px_2()
                .py_1()
                .rounded_md()
                .border_1()
                .border_color(fill)
                .bg(fill.opacity(0.18))
                .flex()
                .flex_col()
                .gap(px(1.0))
                .child(
                    div()
                        .flex()
                        .flex_row()
                        .items_center()
                        .gap_1()
                        .text_sm()
                        .child(div().flex_none().text_color(fill).child(if c.flipped { "←" } else { "→" }))
                        .child(div().min_w_0().overflow_hidden().text_ellipsis().whitespace_nowrap().child(c.name.clone()))
                        // The slot it fills, so alternatives for one slot read alike.
                        .children(c.group.map(|r| {
                            div()
                                .flex_none()
                                .px_1()
                                .rounded_sm()
                                .bg(fill.opacity(0.35))
                                .text_size(px(9.0))
                                .child(format!("G{}", gg::group_label(r)))
                        })),
                )
                .child(
                    div()
                        .text_xs()
                        .text_color(theme::muted_text())
                        .child(format!("{} bp @ {}", crate::editor::thousands(c.len), crate::editor::thousands(c.start + 1))),
                )
                .children((!c.features.is_empty()).then(|| {
                    div()
                        .text_color(theme::muted_text())
                        .text_size(px(9.0))
                        .overflow_hidden()
                        .text_ellipsis()
                        .whitespace_nowrap()
                        .child(c.features.iter().map(|f| f.to_string()).collect::<Vec<_>>().join(", "))
                }))
        };

        // The strip: part, scar, part, … and then either the two ends of a linear
        // product, or one closing chip saying the last part joins the first.
        let mut strip = div().flex().flex_row().flex_wrap().items_center().gap_1().px_4().py_3();
        if !circular {
            strip = strip.child(scar_chip(usize::MAX - 1, outer(r.product.left.as_ref()), r.product.left.is_none()));
        }
        for (k, c) in r.components.iter().enumerate() {
            strip = strip.child(block(k, c));
            // Every join, in order; a circle's closing scar is the chip at the end.
            if let Some(scar) = c.scar.clone().filter(|_| k + 1 < n) {
                strip = strip.child(scar_chip(k, scar, false));
            }
        }
        strip = if circular {
            // One chip, carrying the ↻ inside it so it cannot wrap away from its scar.
            strip.child(
                div()
                    .flex_none()
                    .flex()
                    .flex_col()
                    .items_center()
                    .px_2()
                    .py(px(2.0))
                    .rounded_md()
                    .border_1()
                    .border_color(theme::accent())
                    .bg(theme::app_bg())
                    .child(
                        div()
                            .text_sm()
                            .font_weight(FontWeight::SEMIBOLD)
                            .child(format!("↻ {}", closing.clone().unwrap_or_else(|| "—".into()))),
                    )
                    .child(div().text_color(theme::muted_text()).text_size(px(9.0)).child("closes to 1")),
            )
        } else {
            strip.child(scar_chip(usize::MAX, outer(r.product.right.as_ref()), r.product.right.is_none()))
        };

        // The same thing as a table, with the scar on each side of every component
        // written out again.
        let header = table_header()
            .child(col(AsmCol::Num, div().child("#")))
            .child(col(AsmCol::Part, div().child("Component")))
            .child(col(AsmCol::Group, div().child("Group")))
            .child(col(AsmCol::Dir, div().child("Reads")))
            .child(col(AsmCol::Span, div().child("Position")))
            .child(col(AsmCol::Length, div().child("Length")))
            .child(col(AsmCol::Left, div().child("Scar before")))
            .child(col(AsmCol::Right, div().child("Scar after")))
            .child(col(AsmCol::Features, div().child("Features")));
        let rows = r.components.iter().enumerate().map(|(k, c)| {
            // Before the first and after the last: the circle's closing scar, or the
            // product's own end.
            let before: SharedString = if k > 0 {
                r.components[k - 1].scar.clone().unwrap_or_else(|| "—".into())
            } else if circular {
                closing.clone().unwrap_or_else(|| "—".into())
            } else {
                outer(r.product.left.as_ref())
            };
            let after: SharedString = match (c.scar.clone(), k + 1 == n, circular) {
                (Some(s), _, _) => s,
                (None, true, false) => outer(r.product.right.as_ref()),
                _ => "—".into(),
            };
            let fill = theme::feature_ix(k);
            table_row()
                .id(("asm-row", k))
                .min_h(px(ROW_H))
                .py_1()
                .items_start()
                .text_sm()
                .when(k % 2 == 1, |d| d.bg(theme::app_bg()))
                .child(col(AsmCol::Num, div().text_color(fill).child(format!("{}", k + 1))))
                .child(col(AsmCol::Part, div().child(c.name.clone())))
                .child(col(
                    AsmCol::Group,
                    div()
                        .text_color(if c.group.is_some() { theme::accent() } else { theme::muted_text() })
                        .child(c.group.map(gg::group_label).unwrap_or_else(|| "—".into())),
                ))
                .child(col(AsmCol::Dir, div().text_color(theme::muted_text()).child(if c.flipped { "← reverse" } else { "→ forward" })))
                .child(col(
                    AsmCol::Span,
                    div().child(format!("{}–{}", crate::editor::thousands(c.start + 1), crate::editor::thousands(c.start + c.len))),
                ))
                .child(col(AsmCol::Length, div().child(crate::editor::thousands(c.len))))
                .child(col(AsmCol::Left, div().child(before)))
                .child(col(AsmCol::Right, div().child(after)))
                .child(col(
                    AsmCol::Features,
                    div()
                        .flex()
                        .flex_col()
                        .text_color(theme::muted_text())
                        .children(c.features.iter().map(|f| div().overflow_hidden().text_ellipsis().child(f.clone()))),
                ))
        });

        let recut: Option<SharedString> = (!r.product.recut.is_empty()).then(|| {
            let names: Vec<&str> = r.product.recut.iter().map(|&e| enzymes::all()[e].name).collect();
            format!("Still cut by {} — this is not what comes out of the reaction.", names.join(", ")).into()
        });
        let panel = div()
            .id("assembly-view")
            .occlude()
            .w(px(980.0).min(viewport.width - px(48.0)))
            .max_h(viewport.height - px(80.0))
            .flex()
            .flex_col()
            .rounded_lg()
            .bg(theme::panel())
            .border_1()
            .border_color(theme::border())
            .shadow_lg()
            .text_color(theme::text())
            .child(
                div()
                    .flex()
                    .flex_row()
                    .items_baseline()
                    .gap_2()
                    .px_4()
                    .py_3()
                    .border_b_1()
                    .border_color(theme::border())
                    .child(div().font_weight(FontWeight::SEMIBOLD).child(title))
                    .child(div().text_xs().text_color(theme::muted_text()).child(format!(
                        "{} bp · {} · {} component{}",
                        crate::editor::thousands(r.product.len()),
                        if circular { "circular" } else { "linear" },
                        n,
                        if n == 1 { "" } else { "s" }
                    )))
                    .child(div().flex_1())
                    .children(recut.map(|t| div().text_xs().text_color(theme::error()).child(t))),
            )
            // Two views of the same product: what it is made of, or the finished
            // sequence on a map.
            .child(
                div()
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_1()
                    .px_4()
                    .py_1()
                    .border_b_1()
                    .border_color(theme::border())
                    .child(tab("tab-assembly", "Assembly", !self.assembly_map, cx.listener(|this, _, _, cx| {
                        this.assembly_map = false;
                        cx.notify();
                    })))
                    .child(tab("tab-map", "Map", self.assembly_map, cx.listener(|this, _, _, cx| {
                        this.assembly_map = true;
                        cx.notify();
                    }))),
            )
            .when(self.assembly_map, |d| d.child(self.assembly_map_view(r)))
            .when(!self.assembly_map, |d| {
                d.child(div().id("assembly-strip").flex_none().max_h(px(260.0)).overflow_y_scroll().child(strip))
                    .child(header)
                    .child(div().id("assembly-rows").flex_1().min_h_0().flex().flex_col().overflow_y_scroll().children(rows))
            })
            .child(
                div()
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_3()
                    .px_4()
                    .py_2()
                    .border_t_1()
                    .border_color(theme::border())
                    .text_xs()
                    .child(div().flex_1())
                    .child(
                        button("assembly-close", "Close")
                            .bg(theme::accent())
                            .border_color(theme::accent())
                            .text_color(theme::app_bg())
                            .hover(|s| s.bg(theme::accent().opacity(0.85)))
                            .on_click(cx.listener(|this, _, _, cx| {
                                this.assembly_view = None;
                                cx.notify();
                            })),
                    ),
            );
        Some(
            deferred(
                anchored().position(point(px(0.0), px(0.0))).child(
                    div()
                        .id("assembly-backdrop")
                        .occlude()
                        .w(viewport.width)
                        .h(viewport.height)
                        .flex()
                        .items_center()
                        .justify_center()
                        .bg(gpui::hsla(0.0, 0.0, 0.0, 0.35))
                        .child(panel),
                ),
            )
            .with_priority(2)
            .into_any_element(),
        )
    }

    fn render_notes(&self) -> Option<impl IntoElement> {
        if self.notes.is_empty() {
            return None;
        }
        let problem = self.notes.iter().any(|n| n.problem);
        Some(
            div()
                .flex()
                .flex_col()
                .flex_none()
                .gap(px(1.0))
                .px_2()
                .py_1()
                .text_xs()
                .border_t_1()
                .border_b_1()
                .border_color(theme::border())
                // A banner, tinted when something is wrong, like the sequencing pane's.
                .when(problem, |d| d.bg(theme::error().opacity(0.12)))
                .children(self.notes.iter().map(|n| {
                    div().text_color(if n.problem { theme::error() } else { theme::muted_text() }).child(n.text.clone())
                })),
        )
    }
}

impl Render for GoldenGateView {
    fn render(&mut self, window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let picker = self.render_picker(window, cx);
        let assembly = self.render_assembly(window, cx);
        div()
            .id("golden-gate")
            .track_focus(&self.focus)
            .flex()
            .flex_col()
            .size_full()
            .min_h_0()
            .bg(theme::editor_bg())
            // Escape closes a dropdown, as it does everywhere else in the app, and
            // backs out of the set-up exactly as its Cancel does.
            .on_key_down(cx.listener(|this, ev: &KeyDownEvent, window, cx| {
                if ev.keystroke.key != "escape" {
                    return;
                }
                if this.enzyme_menu.is_some() {
                    this.enzyme_menu = None;
                    cx.stop_propagation();
                    cx.notify();
                } else if this.assembly_view.is_some() {
                    this.assembly_view = None;
                    cx.stop_propagation();
                    cx.notify();
                } else if this.picker.is_some() {
                    this.cancel_picker(window, cx);
                    cx.stop_propagation();
                }
            }))
            .drag_over::<gpui::ExternalPaths>(|s, _, _, _| s.bg(theme::accent().opacity(0.08)))
            .on_drop(cx.listener(|this, paths: &gpui::ExternalPaths, window, cx| this.add_files(paths.paths().to_vec(), window, cx)))
            // A file dragged out of the explorer joins the assembly too.
            .drag_over::<DraggedEntry>(|s, _, _, _| s.bg(theme::accent().opacity(0.08)))
            .on_drop(cx.listener(|this, d: &DraggedEntry, window, cx| {
                if !d.is_dir {
                    this.add_files(vec![d.path.clone()], window, cx);
                }
            }))
            .child(self.render_toolbar(cx))
            .child(self.render_inputs(cx))
            // Above the products, where they are read before the table is scrolled.
            .children(self.render_notes())
            .child(self.render_products(cx))
            .children(self.render_enzyme_menu(cx))
            .children(picker)
            .children(assembly)
    }
}

/// How much of one name a piece of a product's name keeps.
const PIECE_CHARS: usize = 16;

/// One piece of a file name: a label or stem with anything that would make it a path,
/// or hard to read, taken out.
fn name_piece(s: &str) -> String {
    let mut out = String::new();
    for c in s.trim().chars() {
        if c.is_alphanumeric() {
            out.push(c);
        } else if !out.ends_with('-') {
            out.push('-');
        }
        if out.chars().count() >= PIECE_CHARS {
            break;
        }
    }
    out.trim_matches('-').to_string()
}

/// What a part is called when a product is named after it: the coding feature it
/// carries, which is what tells two alternatives for one slot apart, and otherwise
/// the file it came from. The flag says the part holds only part of that feature,
/// which is what tells the whole gene from the one the primers cut into.
fn part_tag(part: &Part) -> (String, bool) {
    // The one the part is mostly made of, not merely the first: a fragment carries
    // whatever the cut left of the feature next door too, and a few bases of a
    // neighbour should not name the product.
    let named = |kinds: &[&str]| {
        part.features
            .iter()
            .filter(|f| kinds.contains(&f.kind.as_str()) && !f.label.trim().is_empty() && f.kind != primers::KIND)
            .min_by_key(|f| std::cmp::Reverse(f.segments.iter().map(|&(s, e)| e.saturating_sub(s)).sum::<usize>()))
            .map(|f| (name_piece(&f.label), f.cuts() != (false, false)))
            .filter(|(s, _)| !s.is_empty())
    };
    named(&["CDS", "gene"])
        .or_else(|| named(&["promoter", "terminator", "rep_origin", "RBS", "regulatory", "misc_RNA", "ncRNA", "mRNA"]))
        .unwrap_or_else(|| (name_piece(part.source.file_stem()), false))
}

/// What a name says about a part that holds only part of the feature it is named for.
const PARTIAL_SUFFIX: &str = "-partial";

/// How the part filling a slot is named while the products are being told apart. Each
/// is tried in turn: the first is what a user reads most easily, the last always says
/// something.
#[derive(Clone, Copy)]
enum By {
    /// The feature the part carries.
    Feature,
    /// The same, marked where the part holds only part of that feature. Two versions
    /// of one gene — the whole thing, and the one whose stop codon the primers
    /// replaced — carry the same label, so this is all there is to tell them apart.
    PartialFeature,
    /// The file the part came from.
    File,
}

/// Names for a set of products that say how they differ: the backbone, then what
/// fills each slot the products disagree about.
///
/// With one product there is nothing to tell apart, so this gives `None` and the
/// caller keeps the plain convention. It also gives `None` when the products are not
/// grouped, or when nothing distinguishes them.
fn distinguishing_names(products: &[&[Component]]) -> Option<Vec<String>> {
    if products.len() < 2 {
        return None;
    }
    // What fills each slot of each product: the slot numbers a component covers are
    // the group range it was given, so a part filling two slots fills both.
    fn filled(cs: &[Component]) -> std::collections::BTreeMap<usize, &Component> {
        let mut out = std::collections::BTreeMap::new();
        for c in cs.iter() {
            let Some((from, to)) = c.group else { continue };
            for slot in from..=to {
                out.insert(slot, c);
            }
        }
        out
    }
    let slots: Vec<std::collections::BTreeMap<usize, &Component>> = products.iter().map(|cs| filled(cs)).collect();
    // The backbone names the product; without one there is nothing to build on.
    let bases: Vec<String> = slots.iter().map(|s| s.get(&1).map(|c| c.stem.clone()).unwrap_or_default()).collect();
    if bases.iter().any(|b| b.is_empty()) {
        return None;
    }
    let piece = |c: &Component, by: By| match by {
        By::Feature => c.tag.clone(),
        By::PartialFeature if c.tag_cut => format!("{}{PARTIAL_SUFFIX}", c.tag),
        By::PartialFeature => c.tag.clone(),
        By::File => c.stem.clone(),
    };

    // The slots the products disagree about, which is what their names have to say.
    let every: std::collections::BTreeSet<usize> = slots.iter().flat_map(|s| s.keys().copied()).filter(|&k| k > 1).collect();
    let differs = |slot: usize, by: By| {
        let read = |s: &std::collections::BTreeMap<usize, &Component>| s.get(&slot).map(|c| piece(c, by)).unwrap_or_default();
        slots.iter().map(read).collect::<std::collections::BTreeSet<_>>().len() > 1
    };

    // Try the parts' own names first, then those names with the cut ones marked, then
    // the files they came from: whichever tells the products apart. All three can fail
    // — two products can differ only in the order their parts went round — and then
    // the caller falls back.
    for by in [By::Feature, By::PartialFeature, By::File] {
        let marks: Vec<usize> = every.iter().copied().filter(|&slot| differs(slot, by)).collect();
        if marks.is_empty() {
            continue;
        }
        let names: Vec<String> = slots
            .iter()
            .zip(&bases)
            .map(|(s, base)| {
                let mut out = base.clone();
                let mut last = String::new();
                for &slot in &marks {
                    let piece = s.get(&slot).map(|c| piece(c, by)).unwrap_or_else(|| "none".to_string());
                    // A part filling two slots would otherwise say its name twice.
                    if piece != last && !piece.is_empty() {
                        out.push('-');
                        out.push_str(&piece);
                        last = piece;
                    }
                }
                out
            })
            .collect();
        let distinct: std::collections::BTreeSet<&String> = names.iter().collect();
        if distinct.len() == names.len() {
            return Some(names);
        }
    }
    None
}

/// Which fragments the picker's shortcuts tick.
#[derive(Clone, Copy)]
enum Pick {
    All,
    /// Only those with a sticky end at both ends.
    Valid,
    None,
}

/// Where a fragment lies in the molecule it was cut from, split in two where it runs
/// through the origin so the map draws it as one feature in two pieces.
fn fragment_span(part: &Part, n: usize) -> Vec<(usize, usize)> {
    let start = match &part.source {
        Source::Digest { start, .. } => *start,
        // An uncut circle: the whole molecule.
        Source::File { .. } => return vec![(0, n)],
    };
    let len = part.seq.len().min(n);
    if start + len <= n {
        vec![(start, start + len)]
    } else {
        vec![(start, n), (0, start + len - n)]
    }
}

/// What the picker starts with: the fragments that can actually ligate. A molecule no
/// enzyme cuts is a single fragment, which is ticked so the tool behaves as before.
fn default_picks(fragments: &[Part]) -> Vec<bool> {
    if fragments.len() <= 1 {
        return vec![true; fragments.len()];
    }
    let valid: Vec<bool> = fragments.iter().map(|p| !p.circular && p.left.is_some() && p.right.is_some()).collect();
    if valid.iter().any(|&v| v) {
        valid
    } else {
        vec![true; fragments.len()]
    }
}

/// A typed product name as a file stem: one name, in the folder the new file goes in.
/// A separator would otherwise put the file somewhere else or fail the save outright.
fn file_stem(typed: &str) -> String {
    typed.trim().replace(['/', '\\'], "-").trim_matches('.').trim().to_string()
}

/// One of a window's view tabs: the chosen one is filled, the others are plain.
fn tab(
    id: &'static str,
    label: &'static str,
    on: bool,
    click: impl Fn(&gpui::ClickEvent, &mut Window, &mut gpui::App) + 'static,
) -> gpui::Stateful<gpui::Div> {
    div()
        .id(id)
        .flex_none()
        .px_2()
        .py(px(2.0))
        .rounded_md()
        .text_xs()
        .whitespace_nowrap()
        .cursor_pointer()
        .when(on, |d| d.bg(theme::active()).text_color(theme::accent()))
        .when(!on, |d| d.text_color(theme::muted_text()).hover(|s| s.bg(theme::hover())))
        .child(label)
        .on_click(click)
}

/// A small button, the shape the rest of the app's panes use.
fn button(id: impl Into<gpui::ElementId>, label: impl Into<SharedString>) -> gpui::Stateful<gpui::Div> {
    bare_button(id, label).cursor_pointer().hover(|s| s.bg(theme::hover()))
}

/// The same button with nothing to do: no pointer, no hover, dimmed, as the rest of
/// the app draws a control that is there but inert.
fn inert_button(id: impl Into<gpui::ElementId>, label: impl Into<SharedString>) -> gpui::Stateful<gpui::Div> {
    bare_button(id, label).text_color(theme::ruler())
}

fn bare_button(id: impl Into<gpui::ElementId>, label: impl Into<SharedString>) -> gpui::Stateful<gpui::Div> {
    div()
        .id(id)
        .flex_none()
        .px_2()
        .py(px(2.0))
        .rounded_md()
        .border_1()
        .border_color(theme::border())
        .text_xs()
        .whitespace_nowrap()
        .child(label.into())
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum InCol {
    Check,
    Name,
    Length,
    Topology,
    Group,
    Setup,
    Remove,
}

impl Column for InCol {
    fn width(self) -> Option<f32> {
        match self {
            InCol::Check => Some(12.0),
            InCol::Name => None,
            InCol::Length => Some(64.0),
            InCol::Topology => Some(60.0),
            InCol::Group => Some(56.0),
            InCol::Setup => Some(200.0),
            InCol::Remove => Some(18.0),
        }
    }

    fn numeric(self) -> bool {
        self == InCol::Length
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum AsmCol {
    Num,
    Part,
    Group,
    Dir,
    Span,
    Length,
    Left,
    Right,
    Features,
}

impl Column for AsmCol {
    fn width(self) -> Option<f32> {
        match self {
            AsmCol::Num => Some(20.0),
            AsmCol::Part => None,
            AsmCol::Group => Some(50.0),
            AsmCol::Dir => Some(80.0),
            AsmCol::Span => Some(120.0),
            AsmCol::Length => Some(64.0),
            AsmCol::Left => Some(90.0),
            AsmCol::Right => Some(90.0),
            AsmCol::Features => Some(200.0),
        }
    }

    fn numeric(self) -> bool {
        self == AsmCol::Length
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FragCol {
    Pick,
    Name,
    Group,
    Span,
    Length,
    Left,
    Right,
    Features,
    Note,
}

impl Column for FragCol {
    fn width(self) -> Option<f32> {
        match self {
            FragCol::Pick => Some(12.0),
            FragCol::Name => Some(44.0),
            FragCol::Group => Some(50.0),
            FragCol::Span => Some(110.0),
            FragCol::Length => Some(64.0),
            FragCol::Left => Some(72.0),
            FragCol::Right => Some(72.0),
            FragCol::Features => None,
            FragCol::Note => Some(200.0),
        }
    }

    fn numeric(self) -> bool {
        self == FragCol::Length
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum OutCol {
    Keep,
    Name,
    Parts,
    Length,
    Topology,
    Ends,
    Note,
    Preview,
}

impl Column for OutCol {
    fn width(self) -> Option<f32> {
        match self {
            OutCol::Keep => Some(12.0),
            OutCol::Name => Some(200.0),
            OutCol::Parts => None,
            OutCol::Length => Some(64.0),
            OutCol::Topology => Some(60.0),
            OutCol::Ends => Some(140.0),
            OutCol::Note => Some(160.0),
            OutCol::Preview => Some(70.0),
        }
    }

    fn numeric(self) -> bool {
        self == OutCol::Length
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ix(name: &str) -> usize {
        enzymes::by_name(name).unwrap_or_else(|| panic!("{name} missing"))
    }

    /// A circle with two BsaI sites: the fragments tile it, and the one running
    /// through the origin comes out as two pieces the map can draw.
    #[test]
    fn fragment_spans_tile_the_molecule() {
        let mut seq = b"GGTCTCAAAAATTTTTTTTTT".to_vec();
        seq.extend_from_slice(b"GGTCTCACCCCGGGGGGGGGG");
        // Put a site astride the origin by rotating the circle.
        let rotated: Vec<u8> = seq[8..].iter().chain(&seq[..8]).copied().collect();
        let parts = cloning::digest_parts("p", &rotated, true, &[], &[ix("BsaI")], None);
        assert_eq!(parts.len(), 2);
        let spans: Vec<Vec<(usize, usize)>> = parts.iter().map(|p| fragment_span(p, rotated.len())).collect();
        let covered: usize = spans.iter().flatten().map(|&(s, e)| e - s).sum();
        assert_eq!(covered, rotated.len(), "{spans:?}");
        assert!(spans.iter().any(|s| s.len() == 2), "one fragment wraps the origin: {spans:?}");
        for s in &spans {
            assert!(s.iter().all(|&(a, b)| a < b && b <= rotated.len()), "{s:?}");
        }
    }

    /// The picker starts on the fragments that can ligate, and a molecule nothing cuts
    /// is still in the mix.
    #[test]
    fn default_picks_are_the_ligatable_fragments() {
        let seq = b"TTTTGGTCTCAAAAACCCCCCCCCCGGTCTCAGGGGTTTTTTTTTT".to_vec();
        let parts = cloning::digest_parts("p", &seq, false, &[], &[ix("BsaI")], None);
        let picks = default_picks(&parts);
        assert_eq!(picks.len(), parts.len());
        for (p, on) in parts.iter().zip(&picks) {
            assert_eq!(*on, p.left.is_some() && p.right.is_some(), "{}", p.name);
        }
        assert!(picks.iter().any(|&o| o), "the middle fragment ligates: {picks:?}");
        assert!(picks.iter().any(|&o| !o), "the outer fragments do not");

        let whole = cloning::digest_parts("p", b"AAAACCCCGGGGTTTT", true, &[], &[ix("BsaI")], None);
        assert_eq!(default_picks(&whole), vec![true]);
    }
}

#[cfg(test)]
mod naming_tests {
    use super::*;

    fn component(group: Option<(usize, usize)>, tag: &str, stem: &str) -> Component {
        Component {
            name: stem.to_string().into(),
            flipped: false,
            start: 0,
            len: 100,
            scar: None,
            group,
            features: Vec::new(),
            tag: tag.into(),
            tag_cut: false,
            stem: stem.into(),
        }
    }

    /// The same, holding only part of the feature it is named for.
    fn cut_component(group: Option<(usize, usize)>, tag: &str, stem: &str) -> Component {
        Component { tag_cut: true, ..component(group, tag, stem) }
    }

    /// The design in the screenshot: one backbone, one terminator, and two plasmids
    /// that differ only in the CDS filling group 2. The names say which CDS it is.
    #[test]
    fn products_are_named_after_what_tells_them_apart() {
        let one = vec![
            component(Some((1, 1)), "pSTAB", "pSTAB"),
            component(Some((2, 2)), "CDS1", "HD-120-62"),
            component(Some((3, 3)), "term", "HD-149-69"),
        ];
        let two = vec![
            component(Some((1, 1)), "pSTAB", "pSTAB"),
            component(Some((2, 2)), "CDS2", "HD-120-63"),
            component(Some((3, 3)), "term", "HD-149-69"),
        ];
        let names = distinguishing_names(&[&one, &two]).expect("the CDS tells them apart");
        assert_eq!(names, vec!["pSTAB-CDS1".to_string(), "pSTAB-CDS2".to_string()]);
    }

    /// The bug this guards: a slot filled by the whole of a gene in one product and by
    /// the part of it a primer left in another carries the same label both times, so
    /// the names fell back to the files — and when both come off one plasmid, those
    /// are the same too and the products ended up sharing a name. Which of them is cut
    /// is the difference, so that is what the names say.
    #[test]
    fn a_gene_cut_short_is_told_from_the_whole_one() {
        let whole = vec![component(Some((1, 1)), "pSTAB", "pSTAB"), component(Some((2, 2)), "gfp", "pSTAB")];
        let cut = vec![component(Some((1, 1)), "pSTAB", "pSTAB"), cut_component(Some((2, 2)), "gfp", "pSTAB")];
        let names = distinguishing_names(&[&whole, &cut]).expect("the cut tells them apart");
        assert_eq!(names, vec!["pSTAB-gfp".to_string(), "pSTAB-gfp-partial".to_string()]);

        // Two genes with names of their own are still told apart by those names, cut
        // or not: the marker is only brought out when the labels tie.
        let a = vec![component(Some((1, 1)), "pSTAB", "pSTAB"), cut_component(Some((2, 2)), "CDS1", "a")];
        let b = vec![component(Some((1, 1)), "pSTAB", "pSTAB"), component(Some((2, 2)), "CDS2", "b")];
        assert_eq!(
            distinguishing_names(&[&a, &b]),
            Some(vec!["pSTAB-CDS1".to_string(), "pSTAB-CDS2".to_string()])
        );
    }

    /// A part filling two slots says its name once rather than once per slot. Here
    /// that would give both products the same name, so the names fall back to the
    /// files the parts came from, which do differ.
    #[test]
    fn a_spanning_part_is_named_once_and_stems_are_the_fallback() {
        let split = vec![
            component(Some((1, 1)), "pSTAB", "pSTAB"),
            component(Some((2, 2)), "CDS1", "insert-a"),
            component(Some((3, 3)), "term", "term"),
        ];
        let spanning = vec![component(Some((1, 1)), "pSTAB", "pSTAB"), component(Some((2, 3)), "CDS1-term", "fusion")];
        let names = distinguishing_names(&[&split, &spanning]).expect("the slots differ");
        assert_eq!(names, vec!["pSTAB-insert-a-term".to_string(), "pSTAB-fusion".to_string()]);
        // Whatever route it took, the two products do not share a name.
        assert_ne!(names[0], names[1]);

        // Two parts carrying the same feature name fall back to their files.
        let a = vec![component(Some((1, 1)), "p", "p"), component(Some((2, 2)), "CDS", "variant-a")];
        let b = vec![component(Some((1, 1)), "p", "p"), component(Some((2, 2)), "CDS", "variant-b")];
        let names = distinguishing_names(&[&a, &b]).expect("the files tell them apart");
        assert_eq!(names, vec!["p-variant-a".to_string(), "p-variant-b".to_string()]);
    }

    /// One product has nothing to be told apart from, and products that are not
    /// grouped have no slots to name: both keep the plain convention.
    #[test]
    fn nothing_to_distinguish_keeps_the_plain_name() {
        let one = vec![component(Some((1, 1)), "pSTAB", "pSTAB"), component(Some((2, 2)), "CDS1", "insert")];
        assert_eq!(distinguishing_names(&[&one]), None);

        let a = vec![component(None, "x", "x"), component(None, "y", "y")];
        let b = vec![component(None, "x", "x"), component(None, "z", "z")];
        assert_eq!(distinguishing_names(&[&a, &b]), None, "no groups, no slots to name");
    }

    /// A label becomes one readable piece of a file name, and never a path.
    #[test]
    fn name_pieces_are_safe_and_short() {
        assert_eq!(name_piece("GFP (mut3)"), "GFP-mut3");
        assert_eq!(name_piece("../etc/passwd"), "etc-passwd");
        assert_eq!(name_piece("a-very-long-feature-label-indeed").chars().count(), PIECE_CHARS);
    }
}
