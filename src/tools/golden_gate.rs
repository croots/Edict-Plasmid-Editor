//! The Golden Gate Assembly tool view.
//!
//! Pick the type IIS enzymes in the mix and the DNA that goes in it; the tool digests
//! every input, works out which sticky ends ligate, and lists the products. Each
//! product can be previewed beside the table and written out as a new file.

use std::path::PathBuf;

use gpui::{
    anchored, deferred, div, prelude::*, px, App, Context, Entity, EventEmitter, MouseButton, MouseDownEvent,
    Pixels, Point, SharedString, Subscription, Window,
};

use crate::cloning::{self, golden_gate as gg, pcr, product, Part};
use crate::enzymes;
use crate::model::{Document, Feature};
use crate::primers;
use crate::settings;
use crate::table::{check, col, radio, table_header, table_row, Column};
use crate::text_input::{InputEvent, TextInput};
use crate::theme;
use crate::tools::ToolEvent;
use crate::workspace::{queue_new_document, NewDocument};

/// The mix until the user picks their own.
const DEFAULT_MIX: &[&str] = &["BsaI"];

const ROW_H: f32 = 26.0;

/// One piece of DNA going into the reaction.
struct Input {
    /// The file's stem, which product names are built from.
    name: String,
    seq: Vec<u8>,
    features: Vec<Feature>,
    circular: bool,
    /// Left in the list but out of the reaction.
    enabled: bool,
    /// Amplify it first: the forward and reverse primers' library ids.
    pcr: Option<(Option<String>, Option<String>)>,
}

impl Input {
    fn from_document(doc: &Document) -> Input {
        Input {
            name: doc.path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "input".into()),
            seq: (*doc.seq).clone(),
            features: doc.features.to_vec(),
            circular: doc.circular,
            enabled: true,
            pcr: None,
        }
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
    /// A primer picker: which input, and whether it is the forward primer.
    Primer { input: usize, forward: bool, position: Point<Pixels> },
}

pub struct GoldenGateView {
    /// The enzymes in the mix, by index into [`enzymes::all`].
    mix: Vec<usize>,
    inputs: Vec<Input>,
    products: Vec<Row>,
    /// What the user should know about the reaction: conflicts, dead ends, caps.
    notes: Vec<SharedString>,
    menu: Option<Menu>,
    search: Entity<TextInput>,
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
        Self { mix, inputs: Vec::new(), products: Vec::new(), notes: Vec::new(), menu: None, search, _subscriptions: subscriptions }
    }

    // ----- the reaction ------------------------------------------------------------

    /// The parts every enabled input contributes, and anything worth saying about how
    /// they were made.
    fn parts(&self, cx: &App) -> (Vec<Part>, Vec<SharedString>) {
        let mut parts = Vec::new();
        let mut notes: Vec<SharedString> = Vec::new();
        let library = primers::library(cx);
        for input in self.inputs.iter().filter(|i| i.enabled) {
            let (stem, seq, features, circular) = match &input.pcr {
                None => (input.name.clone(), input.seq.clone(), input.features.clone(), input.circular),
                Some((fwd, rev)) => {
                    let lib = library.read(cx);
                    let (Some(fwd), Some(rev)) = (fwd.as_deref().and_then(|id| lib.get(id)), rev.as_deref().and_then(|id| lib.get(id)))
                    else {
                        notes.push(format!("{}: pick both primers to amplify it", input.name).into());
                        continue;
                    };
                    let products = pcr::amplify(&input.seq, input.circular, &input.features, fwd, rev);
                    let Some(amplicon) = products.first() else {
                        notes.push(format!("{}: {} and {} give no product", input.name, fwd.name, rev.name).into());
                        continue;
                    };
                    if products.len() > 1 {
                        notes.push(
                            format!("{}: {} products; the shortest ({} bp) is used", input.name, products.len(), amplicon.len())
                                .into(),
                        );
                    }
                    for w in &amplicon.warnings {
                        notes.push(format!("{}: {w}", input.name).into());
                    }
                    (format!("{}-pcr", input.name), amplicon.seq.clone(), amplicon.features.clone(), false)
                }
            };
            parts.extend(cloning::digest_parts(&stem, &seq, circular, &features, &self.mix));
        }
        (parts, notes)
    }

    /// Redo the reaction. Names the user has typed and keep/discard marks survive, as
    /// long as the product itself does.
    fn recompute(&mut self, cx: &mut Context<Self>) {
        let (parts, mut notes) = self.parts(cx);
        if self.inputs.iter().all(|i| !i.enabled) {
            self.products.clear();
            self.notes = notes;
            cx.notify();
            return;
        }
        if self.mix.is_empty() {
            notes.push("No enzymes in the mix: nothing is cut, so the inputs come straight back".into());
        }

        for (overhang, n) in gg::overhang_conflicts(&parts) {
            notes.push(format!("Overhang {} is on {n} ends, so the design is ambiguous", overhang.text()).into());
        }
        let blunt = parts
            .iter()
            .filter(|p| !p.circular)
            .map(|p| p.left.is_none() as usize + p.right.is_none() as usize)
            .sum::<usize>();
        if blunt > 0 {
            notes.push(format!("{blunt} ends have no overhang; blunt cuts and the ends of a linear input do not ligate here").into());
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
            notes.push(format!("Overhang {} reads the same on both strands, so parts can join either way round", palindromic.join(", ")).into());
        }

        let (assemblies, truncated) = gg::assemble(&parts, &gg::Params::default());
        if truncated {
            notes.push("Too many products to list them all; narrow the design".into());
        }

        // Carry the user's decisions over to the products that are still there.
        let old = std::mem::take(&mut self.products);
        for assembly in &assemblies {
            let p = product::build(&parts, assembly, &self.mix);
            let names: Vec<String> = assembly
                .parts
                .iter()
                .map(|s| if s.flipped { format!("←{}", parts[s.part].name) } else { parts[s.part].name.clone() })
                .collect();
            let row = match old.iter().position(|r| r.product.seq == p.seq && r.product.circular == p.circular) {
                Some(i) => Row { product: p, name: old[i].name.clone(), keep: old[i].keep, parts: names.join(" · ").into() },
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
        for path in paths {
            match Document::open(&path) {
                Ok(doc) => self.inputs.push(Input::from_document(&doc)),
                Err(e) => self.notes.push(format!("{}: {e:#}", path.display()).into()),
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

    fn set_primer(&mut self, input: usize, forward: bool, id: Option<String>, cx: &mut Context<Self>) {
        if let Some(i) = self.inputs.get_mut(input) {
            let (fwd, rev) = i.pcr.get_or_insert((None, None));
            *(if forward { fwd } else { rev }) = id;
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
        for (i, r) in self.products.iter().enumerate().filter(|(_, r)| r.keep) {
            let typed = r.name.read(cx).text().trim().to_string();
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
            .when(self.mix.is_empty(), |d| d.child(div().text_color(theme::error()).child("no enzymes")))
            .child(button("add-enzyme", "Enzymes…").on_mouse_down(
                MouseButton::Left,
                cx.listener(|this, ev: &MouseDownEvent, _, cx| {
                    this.menu = match this.menu {
                        Some(Menu::Enzymes(_)) => None,
                        _ => Some(Menu::Enzymes(ev.position)),
                    };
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

    fn render_primer_menu(&self, cx: &mut Context<Self>) -> Option<impl IntoElement> {
        let Some(Menu::Primer { input, forward, position }) = self.menu else { return None };
        let library = primers::library(cx);
        let primers = library.read(cx).primers.clone();
        let picked = self.inputs.get(input).and_then(|i| i.pcr.clone()).map(|(f, r)| if forward { f } else { r }).unwrap_or(None);
        let item = |key: usize, label: SharedString, id: Option<String>, picked: bool, cx: &mut Context<Self>| {
            div()
                .id(("primer", key))
                .flex()
                .flex_row()
                .items_center()
                .gap_2()
                .px_2()
                .py(px(2.0))
                .rounded_sm()
                .cursor_pointer()
                .hover(|s| s.bg(theme::hover()))
                .child(radio(picked))
                .child(label)
                .on_click(cx.listener(move |this, _, _, cx| this.set_primer(input, forward, id.clone(), cx)))
        };
        let mut list = div()
            .id("primer-menu")
            .occlude()
            .min_w(px(220.0))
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
            .child(item(usize::MAX, "None".into(), None, picked.is_none(), cx));
        if primers.is_empty() {
            list = list.child(div().px_2().py(px(2.0)).text_xs().text_color(theme::muted_text()).child("No primers in the library"));
        }
        for (i, p) in primers.iter().enumerate() {
            let label = format!("{} · {} nt", p.name, p.full().len());
            let on = picked.as_deref() == Some(p.id.as_str());
            list = list.child(item(i, label.into(), Some(p.id.clone()), on, cx));
        }
        Some(deferred(anchored().position(position).snap_to_window_with_margin(px(8.0)).child(list)).with_priority(1))
    }

    fn render_inputs(&self, cx: &mut Context<Self>) -> impl IntoElement {
        let library = primers::library(cx);
        let primer_name = |id: &Option<String>| -> SharedString {
            match id.as_deref().and_then(|id| library.read(cx).get(id).map(|p| p.name.clone())) {
                Some(name) => name.into(),
                None => "pick…".into(),
            }
        };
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
                let pcr: gpui::Div = match &input.pcr {
                    None => div().child(
                        button(("pcr-on", i), "Amplify…").on_click(cx.listener(move |this, _, _, cx| {
                            if let Some(input) = this.inputs.get_mut(i) {
                                input.pcr = Some((None, None));
                            }
                            this.recompute(cx);
                        })),
                    ),
                    Some((fwd, rev)) => div()
                        .flex()
                        .flex_row()
                        .items_center()
                        .gap_1()
                        .child(div().text_color(theme::muted_text()).child("→"))
                        .child(button(("pcr-fwd", i), primer_name(fwd)).on_mouse_down(
                            MouseButton::Left,
                            cx.listener(move |this, ev: &MouseDownEvent, _, cx| {
                                this.menu = Some(Menu::Primer { input: i, forward: true, position: ev.position });
                                cx.notify();
                            }),
                        ))
                        .child(div().text_color(theme::muted_text()).child("←"))
                        .child(button(("pcr-rev", i), primer_name(rev)).on_mouse_down(
                            MouseButton::Left,
                            cx.listener(move |this, ev: &MouseDownEvent, _, cx| {
                                this.menu = Some(Menu::Primer { input: i, forward: false, position: ev.position });
                                cx.notify();
                            }),
                        ))
                        .child(
                            div()
                                .id(("pcr-off", i))
                                .px_1()
                                .rounded_sm()
                                .cursor_pointer()
                                .text_color(theme::muted_text())
                                .hover(|s| s.bg(theme::hover()))
                                .child("×")
                                .on_click(cx.listener(move |this, _, _, cx| {
                                    if let Some(input) = this.inputs.get_mut(i) {
                                        input.pcr = None;
                                    }
                                    this.recompute(cx);
                                })),
                        ),
                };
                table_row()
                    .id(("input", i))
                    .h(px(ROW_H))
                    .text_sm()
                    .when(!input.enabled, |d| d.text_color(theme::muted_text()))
                    .hover(|s| s.bg(theme::hover()))
                    .child(
                        col(InCol::Check, div())
                            .id(("enable", i))
                            .child(check(input.enabled))
                            .on_click(cx.listener(move |this, _, _, cx| {
                                if let Some(input) = this.inputs.get_mut(i) {
                                    input.enabled = !input.enabled;
                                }
                                this.recompute(cx);
                            })),
                    )
                    .child(col(InCol::Name, div().child(input.name.clone())))
                    .child(col(InCol::Length, div().child(crate::editor::thousands(input.seq.len()))))
                    .child(col(InCol::Topology, div().child(if input.circular { "circular" } else { "linear" })))
                    .child(col(InCol::Pcr, pcr))
                    .child(
                        col(InCol::Remove, div().flex().justify_center())
                            .id(("remove", i))
                            .cursor_pointer()
                            .text_color(theme::muted_text())
                            .hover(|s| s.text_color(theme::error()))
                            .child("×")
                            .on_click(cx.listener(move |this, _, _, cx| {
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
                        .px_2()
                        .py_2()
                        .text_sm()
                        .text_color(theme::muted_text())
                        .child("Add the vector, the inserts, or any file to cut: drop them here or use Add DNA."),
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
                    .hover(|s| s.bg(theme::hover()))
                    .child(col(OutCol::Keep, div()).id(("keep", i)).child(check(r.keep)).on_click(cx.listener(move |this, _, _, cx| {
                        if let Some(row) = this.products.get_mut(i) {
                            row.keep = !row.keep;
                        }
                        cx.notify();
                    })))
                    .child(col(OutCol::Name, div()).child(r.name.clone()))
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
                            button(("preview", i), "Preview").on_click(cx.listener(move |this, _, _, cx| this.preview(i, cx))),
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
                    .child(
                        button("create", if kept == 1 { "Create 1 file".to_string() } else { format!("Create {kept} files") })
                            .when(kept == 0, |d| d.text_color(theme::ruler()))
                            .on_click(cx.listener(move |this, _, window, cx| {
                                if kept > 0 {
                                    this.create_files(window, cx)
                                }
                            })),
                    ),
            )
            .child(header)
            .child(div().id("product-rows").flex_1().min_h_0().flex().flex_col().overflow_y_scroll().children(rows))
    }

    fn render_notes(&self) -> Option<impl IntoElement> {
        if self.notes.is_empty() {
            return None;
        }
        Some(
            div()
                .flex()
                .flex_col()
                .flex_none()
                .gap(px(1.0))
                .px_2()
                .py_1()
                .text_xs()
                .text_color(theme::error())
                .border_t_1()
                .border_color(theme::border())
                .children(self.notes.iter().map(|n| div().child(n.clone()))),
        )
    }
}

impl EventEmitter<ToolEvent> for GoldenGateView {}

impl Render for GoldenGateView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        div()
            .id("golden-gate")
            .flex()
            .flex_col()
            .size_full()
            .min_h_0()
            .bg(theme::editor_bg())
            .on_drop(cx.listener(|this, paths: &gpui::ExternalPaths, _, cx| this.add_files(paths.paths().to_vec(), cx)))
            .child(self.render_toolbar(cx))
            .child(self.render_inputs(cx))
            .child(self.render_products(cx))
            .children(self.render_notes())
            .children(self.render_enzyme_menu(cx))
            .children(self.render_primer_menu(cx))
    }
}

/// A small button, the shape the rest of the app's panes use.
fn button(id: impl Into<gpui::ElementId>, label: impl Into<SharedString>) -> gpui::Stateful<gpui::Div> {
    div()
        .id(id)
        .flex_none()
        .px_2()
        .py(px(1.0))
        .rounded_md()
        .border_1()
        .border_color(theme::border())
        .cursor_pointer()
        .hover(|s| s.bg(theme::hover()))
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
