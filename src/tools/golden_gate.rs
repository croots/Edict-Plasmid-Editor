//! The Golden Gate Assembly tool view.
//!
//! Pick the type IIS enzymes in the mix and the DNA that goes in it; the tool digests
//! every input, works out which sticky ends ligate, and lists the products. Each
//! product can be previewed beside the table and written out as a new file.

use std::path::PathBuf;

use gpui::{
    anchored, deferred, div, prelude::*, px, Context, Entity, EventEmitter, FocusHandle, KeyDownEvent,
    MouseButton, MouseDownEvent, Pixels, Point, SharedString, Subscription, Window,
};

use crate::cloning::{self, golden_gate as gg, pcr, product, Part};
use crate::enzymes;
use crate::model::{Document, Feature};
use crate::primers;
use crate::settings;
use crate::panes::TextTooltip;
use crate::table::{check, col, radio, table_header, table_row, Column};
use crate::text_input::{InputEvent, TextInput};
use crate::theme;
use crate::tools::ToolEvent;
use crate::workspace::explorer::DraggedEntry;
use crate::workspace::{queue_new_document, NewDocument};

/// The mix until the user picks their own.
const DEFAULT_MIX: &[&str] = &["BsaI"];

const ROW_H: f32 = 30.0;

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
}

impl Input {
    fn from_document(doc: &Document) -> Input {
        let seq = (*doc.seq).clone();
        let features = doc.features.to_vec();
        let primers = primers::attached(&seq, doc.circular, &features);
        let amplicons = pcr::pairs(&seq, doc.circular, &primers);
        Input {
            name: doc.path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "input".into()),
            seq,
            features,
            circular: doc.circular,
            enabled: true,
            primers,
            amplicons,
            pcr: None,
        }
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
    keep: bool,
    /// The parts it is made of, in order, for the table.
    parts: SharedString,
}

/// A dropdown the view is showing.
enum Menu {
    /// The enzyme picker.
    Enzymes(Point<Pixels>),
    /// An amplicon picker: which input it belongs to.
    Amplicon { input: usize, position: Point<Pixels> },
}

pub struct GoldenGateView {
    /// The enzymes in the mix, by index into [`enzymes::all`].
    mix: Vec<usize>,
    inputs: Vec<Input>,
    products: Vec<Row>,
    /// What the user should know about the reaction: conflicts, dead ends, caps.
    notes: Vec<Note>,
    /// Messages that outlive a recompute: files that would not open, and what the
    /// last Create files did. `notes` itself is rebuilt from the reaction alone.
    sticky: Vec<Note>,
    menu: Option<Menu>,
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
            products: Vec::new(),
            notes: Vec::new(),
            sticky: Vec::new(),
            menu: None,
            search,
            focus: cx.focus_handle(),
            _subscriptions: subscriptions,
        }
    }

    // ----- the reaction ------------------------------------------------------------

    /// The parts every enabled input contributes, and anything worth saying about how
    /// they were made.
    fn parts(&self) -> (Vec<Part>, Vec<Note>) {
        let mut parts = Vec::new();
        let mut notes: Vec<Note> = Vec::new();
        for input in self.inputs.iter().filter(|i| i.enabled) {
            match input.pcr {
                None => {
                    parts.extend(cloning::digest_parts(&input.name, &input.seq, input.circular, &input.features, &self.mix));
                }
                Some(ix) => {
                    let Some(pair) = input.amplicons.get(ix) else { continue };
                    let name = |i: usize| input.primers.get(i).map(|a| a.name.clone()).unwrap_or_default();
                    if pair.too_long {
                        notes.push(Note::problem(format!(
                                "{}: {} → {} would give {} bp, past the {} bp PCR limit",
                                input.name,
                                name(pair.fwd),
                                name(pair.rev),
                                crate::editor::thousands(pair.len),
                                crate::editor::thousands(pcr::MAX_PRODUCT)
                            )));
                        continue;
                    }
                    let Some(amplicon) = pcr::amplify_pair(&input.seq, input.circular, &input.features, &input.primers, pair) else {
                        notes.push(Note::problem(format!("{}: {} → {} give no product", input.name, name(pair.fwd), name(pair.rev))));
                        continue;
                    };
                    for w in &amplicon.warnings {
                        notes.push(Note::info(format!("{}: {w}", input.name)));
                    }
                    let stem = format!("{}-pcr", input.name);
                    parts.extend(cloning::digest_parts(&stem, &amplicon.seq, false, &amplicon.features, &self.mix));
                }
            }
        }
        (parts, notes)
    }

    /// Redo the reaction. Names the user has typed and keep/discard marks survive, as
    /// long as the product itself does.
    fn recompute(&mut self, cx: &mut Context<Self>) {
        let (parts, rest) = self.parts();
        let mut notes = self.sticky.clone();
        notes.extend(rest);
        if self.inputs.iter().all(|i| !i.enabled) {
            self.products.clear();
            self.notes = notes;
            cx.notify();
            return;
        }
        if self.mix.is_empty() {
            notes.push(Note::problem("No enzymes in the mix: nothing is cut, so the inputs come straight back"));
        }

        for (overhang, n) in gg::overhang_conflicts(&parts) {
            notes.push(Note::problem(format!("Overhang {} is on {n} ends, so the design is ambiguous", overhang.text())));
        }
        let blunt = parts
            .iter()
            .filter(|p| !p.circular)
            .map(|p| p.left.is_none() as usize + p.right.is_none() as usize)
            .sum::<usize>();
        if blunt > 0 {
            notes.push(Note::info(format!(
                "{blunt} ends have no overhang; blunt cuts and the ends of a linear input do not ligate here"
            )));
        }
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
            let names: Vec<String> = assembly
                .parts
                .iter()
                .map(|s| if s.flipped { format!("←{}", parts[s.part].name) } else { parts[s.part].name.clone() })
                .collect();
            let same = old
                .iter()
                .enumerate()
                .position(|(i, r)| !taken[i] && r.product.seq == p.seq && r.product.circular == p.circular);
            let row = match same {
                Some(i) => {
                    taken[i] = true;
                    Row { product: p, name: old[i].name.clone(), keep: old[i].keep, parts: names.join(" · ").into() }
                }
                None => {
                    let suggested = product::suggested_name(&parts, assembly);
                    let keep = p.keep_by_default();
                    Row {
                        product: p,
                        name: cx.new(|cx| TextInput::new(suggested, "File name", cx)),
                        keep,
                        parts: names.join(" · ").into(),
                    }
                }
            };
            self.products.push(row);
        }
        self.notes = notes;
        cx.notify();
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
        self.recompute(cx);
    }

    fn add_files(&mut self, paths: Vec<PathBuf>, cx: &mut Context<Self>) {
        self.sticky.clear();
        for path in paths {
            match Document::open(&path) {
                Ok(doc) => self.inputs.push(Input::from_document(&doc)),
                Err(e) => self.sticky.push(Note::problem(format!("{}: {e:#}", path.display()))),
            }
        }
        self.recompute(cx);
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
                this.update(cx, |this, cx| this.add_files(paths, cx)).ok();
            }
        })
        .detach();
    }

    /// Use the whole input (`None`) or one of its amplicons.
    fn set_amplicon(&mut self, input: usize, pick: Option<usize>, cx: &mut Context<Self>) {
        if let Some(i) = self.inputs.get_mut(input) {
            i.pcr = pick;
        }
        self.menu = None;
        self.recompute(cx);
    }

    /// Open the product in a preview pane beside the tool.
    fn preview(&mut self, row: usize, cx: &mut Context<Self>) {
        let Some(r) = self.products.get(row) else { return };
        let title: SharedString = r.name.read(cx).text().trim().to_string().into();
        cx.emit(ToolEvent::Preview {
            title: if title.is_empty() { "PRODUCT".into() } else { title },
            seq: r.product.seq.clone(),
            features: r.product.features.clone(),
            circular: r.product.circular,
        });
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
                    this.menu = match this.menu {
                        Some(Menu::Enzymes(_)) => None,
                        _ => Some(Menu::Enzymes(ev.position)),
                    };
                    if this.menu.is_some() {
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
        let Some(Menu::Enzymes(position)) = self.menu else { return None };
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
                this.menu = None;
                cx.notify();
            }))
            .child(self.search.clone())
            .child(div().id("enzyme-rows").flex().flex_col().overflow_y_scroll().children(rows));
        Some(deferred(anchored().position(position).snap_to_window_with_margin(px(8.0)).child(list)).with_priority(1))
    }

    /// The amplicon picker: the whole sequence, or any product its attached primers
    /// give. Nothing here needs the primer library — a primer that is attached is
    /// already known to bind, and its strand says which end of the product it makes.
    fn render_amplicon_menu(&self, cx: &mut Context<Self>) -> Option<impl IntoElement> {
        let Some(Menu::Amplicon { input, position }) = self.menu else { return None };
        let i = self.inputs.get(input)?;
        let item = |key: usize, label: SharedString, detail: Option<SharedString>, pick: Option<usize>, on: bool, cx: &mut Context<Self>| {
            div()
                .id(("amplicon", key))
                .flex()
                .flex_row()
                .items_center()
                .gap_2()
                .px_2()
                .py(px(2.0))
                .rounded_sm()
                .cursor_pointer()
                .hover(|s| s.bg(theme::hover()))
                .child(radio(on))
                .child(label)
                .children(detail.map(|d| div().text_xs().text_color(theme::muted_text()).child(d)))
                .on_click(cx.listener(move |this, _, _, cx| this.set_amplicon(input, pick, cx)))
        };
        let mut list = div()
            .id("amplicon-menu")
            .occlude()
            .min_w(px(260.0))
            .max_h(px(320.0))
            .p_1()
            .rounded_md()
            .bg(theme::panel())
            .border_1()
            .border_color(theme::border())
            .shadow_lg()
            .text_sm()
            .text_color(theme::text())
            .overflow_y_scroll()
            .on_mouse_down_out(cx.listener(|this, _, _, cx| {
                this.menu = None;
                cx.notify();
            }))
            .child(item(usize::MAX, "Whole sequence".into(), None, None, i.pcr.is_none(), cx));
        if i.amplicons.is_empty() {
            let why = if i.primers.is_empty() {
                "No primers attached to this file"
            } else {
                "The attached primers give no product"
            };
            list = list.child(div().px_2().py(px(2.0)).text_xs().text_color(theme::muted_text()).child(why));
        }
        for (k, p) in i.amplicons.iter().enumerate() {
            let mut detail: Vec<&str> = Vec::new();
            if p.through_origin {
                detail.push("through the origin");
            }
            if p.too_long {
                detail.push("too long to amplify");
            }
            let detail = (!detail.is_empty()).then(|| detail.join(" · ").into());
            list = list.child(item(k, i.amplicon_label(k), detail, Some(k), i.pcr == Some(k), cx));
        }
        Some(deferred(anchored().position(position).snap_to_window_with_margin(px(8.0)).child(list)).with_priority(1))
    }

    fn render_inputs(&self, cx: &mut Context<Self>) -> impl IntoElement {
        let header = table_header()
            .child(col(InCol::Check, div()))
            .child(col(InCol::Name, div().child("Input")))
            .child(col(InCol::Length, div().child("Length")))
            .child(col(InCol::Topology, div().child("Form")))
            .child(col(InCol::Pcr, div().child("PCR")))
            .child(col(InCol::Remove, div()));
        let rows: Vec<_> = self
            .inputs
            .iter()
            .enumerate()
            .map(|(i, input)| {
                // One dropdown: the whole sequence, or a product of its own primers.
                let label: SharedString = match input.pcr {
                    None => "whole sequence".into(),
                    Some(k) => input.amplicon_label(k),
                };
                let pcr: gpui::Div = if input.amplicons.is_empty() {
                    // Nothing to pick, so say why rather than offering a menu of one.
                    let why = if input.primers.is_empty() { "no primers attached" } else { "primers give no product" };
                    div()
                        .flex()
                        .flex_row()
                        .items_center()
                        .gap_1()
                        .child(inert_button(("pcr", i), "whole sequence"))
                        .child(div().text_xs().text_color(theme::muted_text()).child(why))
                } else {
                    div().child(
                        button(("pcr", i), label)
                            .child(div().text_xs().text_color(theme::muted_text()).child(" ▾"))
                            .tooltip(|_, cx| cx.new(|_| TextTooltip("Amplify this input with its attached primers".into())).into())
                            .on_mouse_down(
                                MouseButton::Left,
                                cx.listener(move |this, ev: &MouseDownEvent, window, cx| {
                                    this.menu = match &this.menu {
                                        Some(Menu::Amplicon { input, .. }) if *input == i => None,
                                        _ => Some(Menu::Amplicon { input: i, position: ev.position }),
                                    };
                                    window.focus(&this.focus);
                                    cx.notify();
                                }),
                            ),
                    )
                };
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
                    .when(i % 2 == 1, |d| d.bg(theme::app_bg()))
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
                    .child(col(InCol::Pcr, pcr).id(("pcr-cell", i)).on_click(|_, _, cx| cx.stop_propagation()))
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
                table_row()
                    .id(("product", i))
                    .h(px(ROW_H))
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
                    .child(col(OutCol::Parts, div().text_color(theme::muted_text()).child(r.parts.clone())))
                    .child(col(OutCol::Length, div().child(crate::editor::thousands(r.product.len()))))
                    .child(col(
                        OutCol::Topology,
                        div()
                            .when(r.product.circular, |d| d.text_color(theme::accent()))
                            .child(if r.product.circular { "circular" } else { "linear" }),
                    ))
                    .child(col(OutCol::Note, div().text_color(theme::muted_text()).child(note)))
                    .child(
                        col(OutCol::Preview, div().flex().justify_end()).child(
                            button(("preview", i), "Preview").on_click(cx.listener(move |this, _, _, cx| {
                                cx.stop_propagation();
                                this.preview(i, cx)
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

impl EventEmitter<ToolEvent> for GoldenGateView {}

impl Render for GoldenGateView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        div()
            .id("golden-gate")
            .track_focus(&self.focus)
            .flex()
            .flex_col()
            .size_full()
            .min_h_0()
            .bg(theme::editor_bg())
            // Escape closes a dropdown, as it does everywhere else in the app.
            .on_key_down(cx.listener(|this, ev: &KeyDownEvent, _, cx| {
                if ev.keystroke.key == "escape" && this.menu.is_some() {
                    this.menu = None;
                    cx.stop_propagation();
                    cx.notify();
                }
            }))
            .drag_over::<gpui::ExternalPaths>(|s, _, _, _| s.bg(theme::accent().opacity(0.08)))
            .on_drop(cx.listener(|this, paths: &gpui::ExternalPaths, _, cx| this.add_files(paths.paths().to_vec(), cx)))
            // A file dragged out of the explorer joins the assembly too.
            .drag_over::<DraggedEntry>(|s, _, _, _| s.bg(theme::accent().opacity(0.08)))
            .on_drop(cx.listener(|this, d: &DraggedEntry, _, cx| {
                if !d.is_dir {
                    this.add_files(vec![d.path.clone()], cx);
                }
            }))
            .child(self.render_toolbar(cx))
            .child(self.render_inputs(cx))
            // Above the products, where they are read before the table is scrolled.
            .children(self.render_notes())
            .child(self.render_products(cx))
            .children(self.render_enzyme_menu(cx))
            .children(self.render_amplicon_menu(cx))
    }
}

/// A typed product name as a file stem: one name, in the folder the new file goes in.
/// A separator would otherwise put the file somewhere else or fail the save outright.
fn file_stem(typed: &str) -> String {
    typed.trim().replace(['/', '\\'], "-").trim_matches('.').trim().to_string()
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
    Pcr,
    Remove,
}

impl Column for InCol {
    fn width(self) -> Option<f32> {
        match self {
            InCol::Check => Some(12.0),
            InCol::Name => None,
            InCol::Length => Some(64.0),
            InCol::Topology => Some(60.0),
            InCol::Pcr => Some(240.0),
            InCol::Remove => Some(18.0),
        }
    }

    fn numeric(self) -> bool {
        self == InCol::Length
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum OutCol {
    Keep,
    Name,
    Parts,
    Length,
    Topology,
    Note,
    Preview,
}

impl Column for OutCol {
    fn width(self) -> Option<f32> {
        match self {
            OutCol::Keep => Some(12.0),
            OutCol::Name => Some(180.0),
            OutCol::Parts => None,
            OutCol::Length => Some(64.0),
            OutCol::Topology => Some(60.0),
            OutCol::Note => Some(160.0),
            OutCol::Preview => Some(70.0),
        }
    }

    fn numeric(self) -> bool {
        self == OutCol::Length
    }
}
