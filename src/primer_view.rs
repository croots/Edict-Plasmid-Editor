//! The Primers pane: the shared primer library, an editor for the selected primer
//! with its melting temperatures and GC clamp, the restriction sites that fall in
//! the primer (with a preview of where each enzyme cuts), and the places the primer
//! binds the open document, each with a button to attach or detach it.


use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::rc::Rc;

use gpui::{
    canvas, div, fill, point, prelude::*, px, relative, size, App, Bounds, Context, Entity, FocusHandle, FontWeight, Hsla,
    ElementId, KeyDownEvent, Pixels, ScrollHandle, SharedString, Subscription, Window,
};

use crate::ellipsis::ellipsized;
use crate::editor::{cut_colour, editor_font, paint_text, SeqEditor};
use crate::enzymes::{self, Site};
use crate::primers::{self, Attached, Conditions, Library, Polymerase, Primer};
use crate::scrollbar;
use crate::settings;
use crate::text_input::{InputEvent, TextInput};
use crate::theme;
use crate::zoom;

const ROW_H: f32 = 30.0;
/// Below this width (in unzoomed pixels) the library stacks above the editor
/// instead of sitting beside it.
const NARROW: f32 = 600.0;

#[derive(Clone, Copy, PartialEq, Eq)]
enum EnzymeFilter {
    Shown,
    Favorites,
    All,
}

impl EnzymeFilter {
    const ALL: [EnzymeFilter; 3] = [EnzymeFilter::Shown, EnzymeFilter::Favorites, EnzymeFilter::All];
    fn label(self) -> &'static str {
        match self {
            EnzymeFilter::Shown => "Shown",
            EnzymeFilter::Favorites => "Favorites",
            EnzymeFilter::All => "All",
        }
    }
}

pub struct PrimerView {
    editor: Entity<SeqEditor>,
    library: Entity<Library>,
    /// The primer id the editor is showing, if any.
    selected: Option<String>,
    /// Which primer the name/tail/binding inputs were last filled from; when it
    /// differs from `selected` the inputs are reloaded.
    loaded: Option<String>,
    search: Entity<TextInput>,
    name: Entity<TextInput>,
    tail: Entity<TextInput>,
    binding: Entity<TextInput>,
    cond: Conditions,
    /// The polymerase profile: its buffer conditions, design target and Ta convention.
    poly: Polymerase,
    mono: Entity<TextInput>,
    divalent: Entity<TextInput>,
    dntp: Entity<TextInput>,
    oligo: Entity<TextInput>,
    /// Mismatches tolerated when searching the document for binding sites (0-4).
    max_mm: usize,
    enzymes: EnzymeFilter,
    /// A delete awaiting confirmation because the primer is attached: (id, count).
    pending_delete: Option<(String, usize)>,
    /// The pane's zoom factor (1.0 = normal), snapped to whole steps; saved as
    /// `primer.zoom`. `zoom_raw` accumulates fractional touchpad steps.
    zoom: f32,
    zoom_raw: f32,
    focus: FocusHandle,
    /// The pane width at the last layout, to choose side-by-side or stacked.
    width: Rc<Cell<f32>>,
    /// The sideways scroll of each sequence preview, by its element id, so the
    /// scroll bar under it can show where it is.
    scrolls: RefCell<HashMap<ElementId, ScrollHandle>>,
    _subs: Vec<Subscription>,
}

impl PrimerView {
    pub fn new(editor: Entity<SeqEditor>, cx: &mut Context<Self>) -> Self {
        let library = primers::library(cx);
        let cond = Conditions::from_settings(&settings::shared().primer);
        let poly = primers::polymerase_from_settings(&settings::shared().primer);
        let zoom = settings::shared().primer.get("zoom").and_then(|v| v.trim().parse::<f32>().ok()).filter(|z| z.is_finite()).map_or(1.0, zoom::snap);
        let search = cx.new(|cx| TextInput::new("", "Search primers", cx));
        let name = cx.new(|cx| TextInput::new("", "Name", cx));
        let tail = cx.new(|cx| TextInput::new("", "5' tail (optional)", cx));
        let binding = cx.new(|cx| TextInput::new("", "Binding region 5'->3'", cx));
        let num = |cx: &mut Context<Self>, v: f64, ph: &'static str| cx.new(|cx| TextInput::new(fmt(v), ph, cx));
        let mono = num(cx, cond.monovalent_mm, "mono");
        let divalent = num(cx, cond.divalent_mm, "Mg");
        let dntp = num(cx, cond.dntp_mm, "dNTP");
        let oligo = num(cx, cond.oligo_nm, "oligo");

        let mut subs = vec![
            cx.observe(&editor, |_, _, cx| cx.notify()),
            cx.observe(&library, |_, _, cx| cx.notify()),
            cx.subscribe(&search, |_, _, ev: &InputEvent, cx| {
                if matches!(ev, InputEvent::Changed) {
                    cx.notify();
                }
            }),
        ];
        // Typing into name/tail/binding writes straight back to the library. After a
        // reload the inputs already equal the stored primer, so this is a no-op then.
        for input in [&name, &tail, &binding] {
            subs.push(cx.subscribe(input, |this, _, ev: &InputEvent, cx| {
                if matches!(ev, InputEvent::Changed) {
                    this.commit_fields(cx);
                }
            }));
        }
        for input in [&mono, &divalent, &dntp, &oligo] {
            subs.push(cx.subscribe(input, |this, _, ev: &InputEvent, cx| {
                if matches!(ev, InputEvent::Changed) {
                    this.commit_conditions(cx);
                }
            }));
        }

        let selected = library.read(cx).primers.first().map(|p| p.id.clone());
        let mut view = Self {
            editor,
            library,
            selected,
            loaded: None,
            search,
            name,
            tail,
            binding,
            cond,
            poly,
            mono,
            divalent,
            dntp,
            oligo,
            max_mm: 0,
            enzymes: EnzymeFilter::Shown,
            pending_delete: None,
            zoom,
            zoom_raw: zoom,
            focus: cx.focus_handle(),
            width: Rc::new(Cell::new(f32::INFINITY)),
            scrolls: RefCell::default(),
            _subs: subs,
        };
        view.sync_inputs(cx);
        view
    }

    /// A length in unzoomed pixels, scaled by the pane's zoom.
    fn z(&self, v: f32) -> Pixels {
        px(v * self.zoom)
    }

    /// The scroll of the sideways strip `id`, the same handle every frame.
    fn scroll_handle(&self, id: impl Into<ElementId>) -> (ElementId, ScrollHandle) {
        let id = id.into();
        let handle = self.scrolls.borrow_mut().entry(id.clone()).or_default().clone();
        (id, handle)
    }

    /// Zoom by `steps` (fractional from a touchpad); saved once the snapped factor moves.
    fn zoom_by(&mut self, steps: f32, cx: &mut Context<Self>) {
        self.zoom_raw = (self.zoom_raw + steps * zoom::STEP).clamp(zoom::MIN, zoom::MAX);
        self.set_zoom(zoom::snap(self.zoom_raw), false, cx);
    }

    fn set_zoom(&mut self, z: f32, reset_raw: bool, cx: &mut Context<Self>) {
        if reset_raw {
            self.zoom_raw = z;
        }
        if (z - self.zoom).abs() < 1e-3 {
            return;
        }
        self.zoom = z;
        if let Err(e) = settings::update_shared(|s| {
            s.primer.insert("zoom".into(), format!("{z:.1}"));
        }) {
            eprintln!("primer zoom not saved: {e:#}");
        }
        cx.notify();
    }

    /// Ctrl+= / Ctrl++ larger, Ctrl+- smaller, Ctrl+0 back to normal, as in the editor.
    fn on_key(&mut self, ev: &KeyDownEvent, _: &mut Window, cx: &mut Context<Self>) {
        let m = ev.keystroke.modifiers;
        if !(m.control || m.platform) || m.alt {
            return;
        }
        let z = match ev.keystroke.key.as_str() {
            "=" | "+" => zoom::snap(self.zoom + zoom::STEP),
            "-" | "_" => zoom::snap(self.zoom - zoom::STEP),
            "0" => 1.0,
            _ => return,
        };
        self.set_zoom(z, true, cx);
        cx.stop_propagation();
    }

    /// The −, percentage (click to reset) and + zoom buttons.
    fn render_zoom(&self, cx: &mut Context<Self>) -> impl IntoElement {
        let btn = |id: &'static str, label: String| {
            div()
                .id(id)
                .px_1()
                .rounded_sm()
                .cursor_pointer()
                .text_xs()
                .text_color(theme::muted_text())
                .hover(|s| s.bg(theme::hover()).text_color(theme::text()))
                .child(label)
        };
        div()
            .flex()
            .flex_row()
            .flex_none()
            .items_center()
            .child(btn("primer-zoom-out", "−".into()).on_click(cx.listener(|this, _, _, cx| {
                let z = zoom::snap(this.zoom - zoom::STEP);
                this.set_zoom(z, true, cx);
            })))
            .child(
                btn("primer-zoom-reset", format!("{:.0}%", self.zoom * 100.0))
                    .on_click(cx.listener(|this, _, _, cx| this.set_zoom(1.0, true, cx))),
            )
            .child(btn("primer-zoom-in", "+".into()).on_click(cx.listener(|this, _, _, cx| {
                let z = zoom::snap(this.zoom + zoom::STEP);
                this.set_zoom(z, true, cx);
            })))
    }

    /// Load the selected primer into the editing inputs (when the selection changed).
    fn sync_inputs(&mut self, cx: &mut Context<Self>) {
        if self.loaded == self.selected {
            return;
        }
        self.loaded = self.selected.clone();
        let p = self.selected.as_ref().and_then(|id| self.library.read(cx).get(id).cloned()).unwrap_or_default();
        self.name.update(cx, |i, cx| i.set_text(p.name.clone(), cx));
        self.tail.update(cx, |i, cx| i.set_text(p.tail.clone(), cx));
        self.binding.update(cx, |i, cx| i.set_text(p.binding.clone(), cx));
    }

    /// Select a primer by id (used when another pane asks to focus it).
    pub fn show(&mut self, id: &str, cx: &mut Context<Self>) {
        self.select(id, cx);
    }

    fn select(&mut self, id: &str, cx: &mut Context<Self>) {
        self.selected = Some(id.to_string());
        self.sync_inputs(cx);
        cx.notify();
    }

    /// Write the current name/tail/binding inputs back onto the selected primer.
    fn commit_fields(&mut self, cx: &mut Context<Self>) {
        let Some(id) = self.selected.clone() else { return };
        let name = self.name.read(cx).text().trim().to_string();
        let tail = primers::clean_bases(self.tail.read(cx).text());
        let binding = primers::clean_bases(self.binding.read(cx).text());
        self.library.update(cx, |lib, cx| {
            lib.update(&id, |p| {
                if !name.is_empty() {
                    p.name = name;
                }
                p.tail = tail;
                p.binding = binding;
            }, cx);
        });
    }

    fn commit_conditions(&mut self, cx: &mut Context<Self>) {
        let read = |i: &Entity<TextInput>| i.read(cx).text().trim().parse::<f64>().ok().filter(|v| v.is_finite() && *v >= 0.0);
        let d = Conditions::default();
        let c = Conditions {
            monovalent_mm: read(&self.mono).unwrap_or(d.monovalent_mm),
            divalent_mm: read(&self.divalent).unwrap_or(d.divalent_mm),
            dntp_mm: read(&self.dntp).unwrap_or(d.dntp_mm),
            oligo_nm: read(&self.oligo).unwrap_or(d.oligo_nm).max(0.001),
        };
        if c != self.cond {
            self.cond = c;
            if let Err(e) = settings::update_shared(|s| c.to_settings(&mut s.primer)) {
                eprintln!("primer conditions not saved: {e:#}");
            }
            cx.notify();
        }
    }

    /// Switch polymerase profile: load its buffer conditions into the fields and
    /// save the choice. The profile also drives the design target and the Ta shown.
    fn set_polymerase(&mut self, p: Polymerase, cx: &mut Context<Self>) {
        self.poly = p;
        let c = p.conditions();
        self.cond = c;
        self.mono.update(cx, |i, cx| i.set_text(fmt(c.monovalent_mm), cx));
        self.divalent.update(cx, |i, cx| i.set_text(fmt(c.divalent_mm), cx));
        self.dntp.update(cx, |i, cx| i.set_text(fmt(c.dntp_mm), cx));
        self.oligo.update(cx, |i, cx| i.set_text(fmt(c.oligo_nm), cx));
        if let Err(e) = settings::update_shared(|s| {
            c.to_settings(&mut s.primer);
            s.primer.insert("polymerase".into(), p.key().into());
        }) {
            eprintln!("primer profile not saved: {e:#}");
        }
        cx.notify();
    }

    fn new_primer(&mut self, cx: &mut Context<Self>) {
        let name = self.library.read(cx).unique_name("primer");
        let primer = Primer { id: primers::new_id(), name, tail: String::new(), binding: String::new(), notes: String::new() };
        let id = self.library.update(cx, |lib, cx| lib.add(primer, cx));
        self.select(&id, cx);
    }

    /// How many times the selected primer is attached in the open document.
    fn attached_count(&self, id: &str, cx: &Context<Self>) -> usize {
        let ed = self.editor.read(cx);
        primers::attached(&ed.doc.seq, ed.doc.circular, &ed.doc.features)
            .iter()
            .filter(|a| a.id.as_deref() == Some(id))
            .count()
    }

    /// Delete the selected primer from the registry. If it is attached in the open
    /// document, ask first whether to detach it (via `pending_delete`); otherwise
    /// remove it straight away.
    fn delete_primer(&mut self, cx: &mut Context<Self>) {
        let Some(id) = self.selected.clone() else { return };
        let count = self.attached_count(&id, cx);
        if count > 0 {
            self.pending_delete = Some((id, count));
            cx.notify();
            return;
        }
        self.drop_primer(&id, cx);
    }

    /// Drop a primer from the shared library and clear it from the editor if shown.
    fn drop_primer(&mut self, id: &str, cx: &mut Context<Self>) {
        self.library.update(cx, |lib, cx| lib.remove(id, cx));
        if self.selected.as_deref() == Some(id) {
            self.selected = None;
            self.loaded = None;
        }
        cx.notify();
    }

    /// Resolve a pending delete. When `detach`, first remove every `primer_bind`
    /// feature carrying this id from the open document, then drop it from the
    /// registry; otherwise keep the attachments (they become file-only primers).
    fn confirm_delete(&mut self, detach: bool, cx: &mut Context<Self>) {
        let Some((id, _)) = self.pending_delete.take() else { return };
        if detach {
            let mut ixs: Vec<usize> = {
                let ed = self.editor.read(cx);
                primers::attached(&ed.doc.seq, ed.doc.circular, &ed.doc.features)
                    .iter()
                    .filter(|a| a.id.as_deref() == Some(id.as_str()))
                    .map(|a| a.feature)
                    .collect()
            };
            // Remove from the back so earlier indices stay valid.
            ixs.sort_unstable();
            self.editor.update(cx, |ed, cx| {
                for ix in ixs.drain(..).rev() {
                    ed.remove_feature_at(ix, cx);
                }
            });
        }
        self.drop_primer(&id, cx);
    }

    fn cancel_delete(&mut self, cx: &mut Context<Self>) {
        self.pending_delete = None;
        cx.notify();
    }

    /// Copy a file-only primer (one that lives only on an attached feature) into the
    /// shared registry, re-stamping the feature with its id when it had none so the
    /// two stay linked.
    fn adopt_file_primer(&mut self, primer: Primer, feat_ix: usize, start: usize, forward: bool, relink: bool, cx: &mut Context<Self>) {
        let id = primer.id.clone();
        self.library.update(cx, |lib, cx| lib.add(primer.clone(), cx));
        if relink {
            let n = self.editor.read(cx).doc.len();
            let b = primers::Binding { start, forward, mismatches: Vec::new() };
            let feat = primers::feature(&primer, &b, n);
            self.editor.update(cx, |ed, cx| {
                ed.remove_feature_at(feat_ix, cx);
                ed.attach_primer(feat, cx);
            });
        }
        self.select(&id, cx);
    }
}

/// Trim a float for display: no trailing zeros.
fn fmt(v: f64) -> String {
    let s = format!("{v:.3}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

impl PrimerView {
    fn render_library(&self, stacked: bool, cx: &mut Context<Self>) -> impl IntoElement {
        let query = self.search.read(cx).text().trim().to_ascii_uppercase();
        let lib = self.library.read(cx);
        let (seq, circular, features) = {
            let ed = self.editor.read(cx);
            ((*ed.doc.seq).clone(), ed.doc.circular, ed.doc.features.clone())
        };
        let attached = primers::attached(&seq, circular, &features);
        let rows: Vec<_> = lib
            .primers
            .iter()
            .filter(|p| {
                query.is_empty()
                    || p.name.to_ascii_uppercase().contains(&query)
                    || p.binding.contains(&query)
                    || p.tail.contains(&query)
            })
            .map(|p| {
                let selected = self.selected.as_deref() == Some(p.id.as_str());
                let count = attached.iter().filter(|a| a.id.as_deref() == Some(p.id.as_str())).count();
                let tm = primers::tm(p.binding.as_bytes(), &self.cond);
                let id = p.id.clone();
                div()
                    .id(SharedString::from(format!("primer-{}", p.id)))
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_2()
                    .px_2()
                    .h(self.z(ROW_H))
                    .flex_none()
                    .cursor_pointer()
                    .hover(|s| s.bg(theme::hover()))
                    .when(selected, |d| d.bg(theme::active()))
                    .child(
                        div()
                            .flex_1()
                            .min_w_0()
                            .min_w_0()
                            .when(selected, |d| d.text_color(theme::accent()).font_weight(FontWeight::SEMIBOLD))
                            .child(ellipsized(if p.name.is_empty() { SharedString::from("(unnamed)") } else { p.name.clone().into() })),
                    )
                    .child(
                        div()
                            .flex_none()
                            .text_xs()
                            .text_color(theme::muted_text())
                            .child(format!("{} nt", p.binding.len())),
                    )
                    .child(
                        div()
                            .flex_none()
                            .w(self.z(52.0))
                            .text_xs()
                            .text_right()
                            .text_color(theme::muted_text())
                            .child(tm.map_or_else(|| "—".to_string(), |t| format!("{t:.1}°"))),
                    )
                    .when(count > 0, |d| {
                        d.child(div().flex_none().text_xs().text_color(theme::accent()).child(format!("●{count}")))
                    })
                    .on_click(cx.listener(move |this, _, _, cx| this.select(&id, cx)))
            })
            .collect();

        // Primers that live only on the open document's `primer_bind` features (not in
        // the machine registry): from another machine, or an imported `primer_bind`.
        // The registry is authoritative, so these are shown separately with "Add".
        let reg_ids: std::collections::HashSet<&str> = lib.primers.iter().map(|p| p.id.as_str()).collect();
        let mut seen = std::collections::HashSet::new();
        let file_rows: Vec<_> = attached
            .iter()
            .filter(|a| !a.id.as_deref().is_some_and(|id| reg_ids.contains(id)))
            .filter(|a| {
                query.is_empty() || a.name.to_ascii_uppercase().contains(&query) || a.binding.contains(&query) || a.tail.contains(&query)
            })
            .filter(|a| seen.insert(a.id.clone().unwrap_or_else(|| format!("~{}:{}", a.forward, a.binding))))
            .map(|a| {
                let tm = primers::tm(a.binding.as_bytes(), &self.cond);
                let relink = a.id.is_none();
                let primer = Primer {
                    id: a.id.clone().unwrap_or_else(primers::new_id),
                    name: a.name.clone(),
                    tail: a.tail.clone(),
                    binding: a.binding.clone(),
                    notes: String::new(),
                };
                let (feat_ix, start, forward) = (a.feature, a.start, a.forward);
                div()
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_2()
                    .px_2()
                    .h(self.z(ROW_H))
                    .flex_none()
                    .child(
                        div()
                            .flex_1()
                            .min_w_0()
                            .min_w_0()
                            .child(ellipsized(if a.name.is_empty() { SharedString::from("(unnamed)") } else { a.name.clone().into() })),
                    )
                    .child(div().flex_none().text_xs().text_color(theme::muted_text()).child(tm.map_or_else(|| format!("{} nt", a.binding.len()), |t| format!("{t:.1}°"))))
                    .child(
                        div()
                            .id(SharedString::from(format!("primer-adopt-{feat_ix}")))
                            .flex_none()
                            .px_2()
                            .py(self.z(1.0))
                            .rounded_md()
                            .text_xs()
                            .cursor_pointer()
                            .border_1()
                            .border_color(theme::border())
                            .hover(|s| s.bg(theme::hover()))
                            .child("Add")
                            .on_click(cx.listener(move |this, _, _, cx| this.adopt_file_primer(primer.clone(), feat_ix, start, forward, relink, cx))),
                    )
            })
            .collect();

        // Beside the editor: a fixed column, but never more than 40% of the pane.
        // Stacked above it: the full width and a share of the height.
        div()
            .flex()
            .flex_col()
            .flex_none()
            .border_color(theme::border())
            .when(!stacked, |d| d.w(self.z(240.0)).max_w(relative(0.4)).border_r_1())
            .when(stacked, |d| d.w_full().h(relative(0.35)).min_h(self.z(110.0)).border_b_1())
            .child(
                div()
                    .flex()
                    .flex_row()
                    .w_full()
                    .items_center()
                    .gap_1()
                    .p_2()
                    .border_b_1()
                    .border_color(theme::border())
                    .child(div().flex_1().min_w_0().child(self.search.clone()))
                    .child(
                        div()
                            .id("primer-new")
                            .px_2()
                            .py(self.z(2.0))
                            .rounded_md()
                            .cursor_pointer()
                            .bg(theme::accent())
                            .text_color(theme::editor_bg())
                            .child("New")
                            .on_click(cx.listener(|this, _, _, cx| this.new_primer(cx))),
                    )
                    .child(self.render_zoom(cx)),
            )
            .child(
                div()
                    .id("primer-list")
                    .flex_1()
                    .min_h_0()
                    .overflow_y_scroll()
                    .flex()
                    .flex_col()
                    .children(rows)
                    .when(!file_rows.is_empty(), |d| {
                        d.child(
                            div()
                                .px_2()
                                .py(self.z(3.0))
                                .mt_1()
                                .border_t_1()
                                .border_color(theme::border())
                                .text_xs()
                                .text_color(theme::muted_text())
                                .child("In this file (not in registry)"),
                        )
                        .children(file_rows)
                    }),
            )
    }

    fn stat(&self, label: &str, value: String, tint: Option<Hsla>) -> impl IntoElement {
        div()
            .flex()
            .flex_col()
            .gap_0p5()
            .child(div().text_xs().text_color(theme::muted_text()).child(label.to_string()))
            .child(div().font(editor_font()).text_color(tint.unwrap_or_else(theme::text)).child(value))
    }

    fn render_detail(&self, window: &mut Window, cx: &mut Context<Self>) -> gpui::AnyElement {
        let Some(primer) = self.selected.as_ref().and_then(|id| self.library.read(cx).get(id).cloned()) else {
            return div()
                .flex_1()
                .flex()
                .items_center()
                .justify_center()
                .text_color(theme::muted_text())
                .child("Select a primer, or make a New one.")
                .into_any_element();
        };
        // One base in the strand previews, at the zoomed font size.
        let cw = mono_char_width(BASE_FS * self.zoom, window);
        let binding = primer.binding.as_bytes();
        let full = primer.full();
        let tm_bind = primers::tm(binding, &self.cond);
        let tm_full = primers::tm(full.as_bytes(), &self.cond);
        let ta = tm_bind.map(|t| self.poly.annealing(t));
        let gc = if binding.is_empty() { 0.0 } else { crate::model::gc_percent(binding) };
        let clamp = primers::gc_clamp(binding);
        let clamp_tint = Some(if (1..=3).contains(&clamp) { theme::text() } else { theme::error() });

        let field = |label: &str, input: &Entity<TextInput>| {
            div()
                .flex()
                .flex_col()
                .gap_0p5()
                .child(div().text_xs().text_color(theme::muted_text()).child(label.to_string()))
                .child(input.clone())
        };
        let cond_field = |label: &str, input: &Entity<TextInput>| {
            div()
                .flex()
                .flex_col()
                .gap_0p5()
                .w(self.z(64.0))
                .child(div().text_xs().text_color(theme::muted_text()).child(label.to_string()))
                .child(input.clone())
        };

        div()
            .id("primer-detail")
            .flex_1()
            .min_w_0()
            .min_h_0()
            .flex()
            .flex_col()
            .gap_3()
            .p_3()
            .overflow_y_scroll()
            .children(self.pending_delete.clone().map(|(_, count)| self.render_delete_confirm(&primer.name, count, cx)))
            .child(
                div()
                    .flex()
                    .flex_row()
                    .items_center()
                    .justify_between()
                    .child(div().text_xs().text_color(theme::muted_text()).child(format!("Primer {}", primer.id)))
                    .child(
                        div()
                            .id("primer-delete")
                            .px_2()
                            .py(self.z(2.0))
                            .rounded_md()
                            .cursor_pointer()
                            .text_color(theme::error())
                            .hover(|s| s.bg(theme::hover()))
                            .child("Delete")
                            .on_click(cx.listener(|this, _, _, cx| this.delete_primer(cx))),
                    ),
            )
            .child(field("Name", &self.name))
            .child(field("5' tail", &self.tail))
            .child(field("Binding region (5'->3')", &self.binding))
            .child(
                div()
                    .flex()
                    .flex_row()
                    .flex_wrap()
                    .gap_4()
                    .child(self.stat("Binding", format!("{} nt", binding.len()), None))
                    .child(self.stat("GC", format!("{gc:.0}%"), None))
                    .child(self.stat("Binding Tm", tm_bind.map_or_else(|| "—".into(), |t| format!("{t:.1} °C")), tm_bind.map(|_| theme::accent())))
                    .child(self.stat("Full Tm", tm_full.map_or_else(|| "—".into(), |t| format!("{t:.1} °C")), None))
                    .child(self.stat("Anneal (Ta)", ta.map_or_else(|| "—".into(), |t| format!("{t:.1} °C")), None))
                    .child(self.stat("GC clamp", format!("{clamp}/5"), clamp_tint)),
            )
            .child(self.render_polymerase(cx))
            .child(
                div()
                    .flex()
                    .flex_row()
                    .flex_wrap()
                    .items_end()
                    .gap_2()
                    .child(div().text_xs().text_color(theme::muted_text()).mr_2().child("Conditions (mM / nM)"))
                    .child(cond_field("Na+/K+", &self.mono))
                    .child(cond_field("Mg2+", &self.divalent))
                    .child(cond_field("dNTP", &self.dntp))
                    .child(cond_field("Oligo", &self.oligo)),
            )
            .child(self.render_restriction(&primer, cw, cx))
            .child(self.render_bindings(&primer, cw, cx))
            .into_any_element()
    }

    /// The confirmation shown when deleting a primer that is attached in the open
    /// document: detach and delete, delete but keep the attachments, or cancel.
    fn render_delete_confirm(&self, name: &str, count: usize, cx: &mut Context<Self>) -> impl IntoElement {
        let label = if name.is_empty() { "This primer".to_string() } else { format!("“{name}”") };
        let btn = |id: &'static str, text: &'static str, accent: bool| {
            div()
                .id(id)
                .px_2()
                .py(self.z(2.0))
                .rounded_md()
                .cursor_pointer()
                .border_1()
                .when(accent, |d| d.bg(theme::accent()).border_color(theme::accent()).text_color(theme::editor_bg()))
                .when(!accent, |d| d.border_color(theme::border()).hover(|s| s.bg(theme::hover())))
                .child(text)
        };
        div()
            .flex()
            .flex_col()
            .gap_2()
            .p_2()
            .rounded_md()
            .border_1()
            .border_color(theme::error())
            .bg(theme::error().opacity(0.08))
            .child(div().text_xs().child(format!(
                "{label} is attached {count} time{} in the open sequence. Delete it from the registry?",
                if count == 1 { "" } else { "s" }
            )))
            .child(
                div()
                    .flex()
                    .flex_row()
                    .flex_wrap()
                    .gap_2()
                    .text_xs()
                    .child(btn("primer-del-detach", "Detach & delete", true).on_click(cx.listener(|this, _, _, cx| this.confirm_delete(true, cx))))
                    .child(btn("primer-del-keep", "Delete, keep attachments", false).on_click(cx.listener(|this, _, _, cx| this.confirm_delete(false, cx))))
                    .child(btn("primer-del-cancel", "Cancel", false).on_click(cx.listener(|this, _, _, cx| this.cancel_delete(cx)))),
            )
    }

    /// The polymerase profile selector: a chip per profile, then the chosen one's
    /// one-line annealing guidance.
    fn render_polymerase(&self, cx: &mut Context<Self>) -> impl IntoElement {
        let chip = |p: Polymerase, cx: &mut Context<Self>| {
            let on = self.poly == p;
            div()
                .id(SharedString::from(format!("primer-poly-{}", p.key())))
                .px_2()
                .py(self.z(1.0))
                .rounded_full()
                .border_1()
                .cursor_pointer()
                .when(on, |d| d.bg(theme::accent()).border_color(theme::accent()).text_color(theme::editor_bg()))
                .when(!on, |d| d.border_color(theme::border()).hover(|s| s.bg(theme::hover())))
                .child(p.label())
                .on_click(cx.listener(move |this, _, _, cx| this.set_polymerase(p, cx)))
        };
        div()
            .flex()
            .flex_col()
            .gap_1()
            .child(
                div()
                    .flex()
                    .flex_row()
                    .flex_wrap()
                    .items_center()
                    .gap_2()
                    .text_xs()
                    .child(div().text_color(theme::muted_text()).mr_1().child("Polymerase"))
                    .children(Polymerase::ALL.map(|p| chip(p, cx))),
            )
            .child(div().text_xs().text_color(theme::muted_text()).child(self.poly.note()))
    }
}

impl PrimerView {
    /// Enzyme indices in the active set for this filter.
    fn active_enzymes(&self, shown: &[usize]) -> Vec<usize> {
        match self.enzymes {
            EnzymeFilter::Shown => shown.to_vec(),
            EnzymeFilter::Favorites => {
                let favs = settings::shared().favorite_enzymes.unwrap_or_default();
                enzymes::all()
                    .iter()
                    .enumerate()
                    .filter(|(_, e)| favs.iter().any(|f| f.eq_ignore_ascii_case(e.name)))
                    .map(|(i, _)| i)
                    .collect()
            }
            EnzymeFilter::All => (0..enzymes::all().len()).collect(),
        }
    }

    /// The primer as it reads in the PCR product: 5' tail then binding region.
    fn product_end(&self, primer: &Primer) -> (Vec<u8>, usize) {
        let mut out: Vec<u8> = primer.tail.bytes().map(|b| b.to_ascii_uppercase()).collect();
        let tail_len = out.len();
        out.extend(primer.binding.bytes().map(|b| b.to_ascii_uppercase()));
        (out, tail_len)
    }

    fn render_restriction(&self, primer: &Primer, cw: f32, cx: &mut Context<Self>) -> impl IntoElement {
        let shown = self.editor.read(cx).shown_enzymes().to_vec();
        let (product, tail_len) = self.product_end(primer);
        let active = self.active_enzymes(&shown);
        // Every site falls inside the primer; the whole product is tail + binding.
        let primer_len = product.len();
        let mut sites: Vec<Site> = Vec::new();
        for &ix in &active {
            for s in enzymes::find_sites(&product, false, ix) {
                if s.start < primer_len {
                    sites.push(s);
                }
            }
        }
        sites.sort_by_key(|s| (s.start, s.enzyme));

        let chip = |f: EnzymeFilter, cx: &mut Context<Self>| {
            let on = self.enzymes == f;
            div()
                .id(("primer-enz-filter", f as usize))
                // The heading beside them is larger; the chips match the polymerase ones.
                .text_xs()
                .px_2()
                .py(self.z(1.0))
                .rounded_full()
                .border_1()
                .cursor_pointer()
                .when(on, |d| d.bg(theme::accent()).border_color(theme::accent()).text_color(theme::editor_bg()))
                .when(!on, |d| d.border_color(theme::border()).hover(|s| s.bg(theme::hover())))
                .child(f.label())
                .on_click(cx.listener(move |this, _, _, cx| {
                    this.enzymes = f;
                    cx.notify();
                }))
        };

        let site_rows: Vec<_> = sites
            .iter()
            .map(|s| {
                let e = &enzymes::all()[s.enzyme];
                let cut = s.cuts.first();
                let cut_txt = cut.map_or_else(
                    || "cut outside".to_string(),
                    |c| format!("top {}, bottom {}", c.top, c.bottom),
                );
                let short_flank = s.start < 6;
                div()
                    .flex()
                    .flex_row()
                    .flex_wrap()
                    .items_center()
                    .gap_2()
                    .text_xs()
                    .child(div().w(self.z(64.0)).flex_none().font_weight(FontWeight::SEMIBOLD).child(e.name))
                    .child(div().flex_none().font(editor_font()).text_color(theme::muted_text()).child(e.specificity()))
                    .child(div().flex_1())
                    .child(div().flex_none().text_color(theme::muted_text()).child(cut_txt))
                    .when(short_flank, |d| {
                        d.child(div().flex_none().text_color(theme::error()).child("⚠ <6 bp flank"))
                    })
            })
            .collect();

        let preview = (!product.is_empty()).then(|| {
            let p = product.clone();
            let sv = sites.clone();
            let zoom = self.zoom;
            // The strands, or an enzyme label running past their end, whichever is wider.
            let label_end = sites.iter().map(|s| (s.start as f32 + enzymes::all()[s.enzyme].name.len() as f32 * LABEL_FS / BASE_FS) * cw).fold(0.0, f32::max);
            let w = 2.0 * PAD * zoom + (product.len() as f32 * cw).max(label_end);
            let (id, handle) = self.scroll_handle("primer-site-preview");
            h_scroll(id, handle, canvas(|_, _, _| (), move |bounds, _, window, cx| paint_preview(bounds, &p, tail_len, &sv, zoom, cw, window, cx)).w(px(w)).h(self.z(74.0)))
        });

        div()
            .flex()
            .flex_col()
            .gap_2()
            .child(
                div()
                    .flex()
                    .flex_row()
                    .flex_wrap()
                    .items_center()
                    .gap_2()
                    .child(div().font_weight(FontWeight::SEMIBOLD).child("Restriction sites"))
                    .child(div().flex_1())
                    .children(EnzymeFilter::ALL.map(|f| chip(f, cx))),
            )
            .children(preview)
            .when(sites.is_empty(), |d| {
                d.child(div().text_xs().text_color(theme::muted_text()).child("No active enzymes cut inside this primer."))
            })
            .child(div().flex().flex_col().gap_1().children(site_rows))
    }

    /// A small number spinner for the mismatch tolerance (0–4), with stacked
    /// up/down ticks beside the value.
    fn mm_stepper(&self, cx: &mut Context<Self>) -> impl IntoElement {
        const MAX: usize = 4;
        let tick = |up: bool, cx: &mut Context<Self>| {
            let enabled = if up { self.max_mm < MAX } else { self.max_mm > 0 };
            div()
                .id(if up { "primer-mm-up" } else { "primer-mm-down" })
                .flex()
                .items_center()
                .justify_center()
                .h(self.z(10.0))
                .w(self.z(14.0))
                .text_size(self.z(8.0))
                .text_color(if enabled { theme::muted_text() } else { theme::border() })
                .when(enabled, |d| {
                    d.cursor_pointer().hover(|s| s.bg(theme::hover()).text_color(theme::text())).on_click(cx.listener(move |this, _, _, cx| {
                        this.max_mm = if up { (this.max_mm + 1).min(MAX) } else { this.max_mm.saturating_sub(1) };
                        cx.notify();
                    }))
                })
                .child(if up { "▲" } else { "▼" })
        };
        div()
            .flex()
            .flex_row()
            .items_center()
            .border_1()
            .border_color(theme::border())
            .rounded_md()
            .overflow_hidden()
            .child(div().px(self.z(5.0)).min_w(self.z(16.0)).text_center().font(editor_font()).child(format!("{}", self.max_mm)))
            .child(div().flex().flex_col().border_l_1().border_color(theme::border()).child(tick(true, cx)).child(tick(false, cx)))
    }

    fn render_bindings(&self, primer: &Primer, cw: f32, cx: &mut Context<Self>) -> impl IntoElement {
        let (seq, circular, features) = {
            let ed = self.editor.read(cx);
            ((*ed.doc.seq).clone(), ed.doc.circular, ed.doc.features.clone())
        };
        let found = if primer.binding.is_empty() {
            Vec::new()
        } else {
            primers::find_bindings(&seq, circular, primer.binding.as_bytes(), self.max_mm)
        };
        let attached: Vec<Attached> = primers::attached(&seq, circular, &features);
        let n = seq.len();

        let rows: Vec<_> = found
            .iter()
            .take(50)
            .map(|b| {
                let here = attached.iter().find(|a| {
                    a.id.as_deref() == Some(primer.id.as_str()) && a.start == b.start && a.forward == b.forward
                });
                let stale = here.is_some_and(|a| a.binding != primer.binding || a.tail != primer.tail);
                let feat_ix = here.map(|a| a.feature);
                let arrow = if b.forward { "→" } else { "←" };
                let mm = b.mismatches.len();
                let primer = primer.clone();
                let b = b.clone();

                // Per-site preview: the primer binding region (5'->3') over the template
                // base it pairs with, mismatched columns highlighted. A forward primer
                // anneals to the bottom strand (complement of the top); a reverse primer
                // anneals to the top strand, read 3'->5' beneath the primer's 5'->3'.
                let l = primer.binding.len();
                let top: Vec<u8> = primer.binding.bytes().map(|x| x.to_ascii_uppercase()).collect();
                let bottom: Vec<u8> = (0..l)
                    .map(|i| {
                        if b.forward {
                            crate::model::complement(seq[(b.start + i) % n])
                        } else {
                            seq[(b.start + l - 1 - i) % n]
                        }
                    })
                    .collect();
                let mmset: std::collections::HashSet<usize> = b.mismatches.iter().copied().collect();
                let zoom = self.zoom;
                let w = binding_width(l, zoom, cw);
                let (id, handle) = self.scroll_handle(("primer-bind-preview", b.start * 2 + b.forward as usize));
                let preview = h_scroll(
                    id,
                    handle,
                    canvas(|_, _, _| (), move |bounds, _, window, cx| paint_binding(bounds, &top, &bottom, &mmset, zoom, cw, window, cx)).w(px(w)).h(self.z(52.0)),
                );

                let info = div()
                    .flex()
                    .flex_row()
                    .flex_wrap()
                    .items_center()
                    .gap_2()
                    .text_xs()
                    .child(div().w(self.z(16.0)).flex_none().font(editor_font()).child(arrow))
                    .child(div().w(self.z(70.0)).flex_none().font(editor_font()).child(format!("{}", b.start + 1)))
                    .child(
                        div()
                            .flex_none()
                            .text_color(if mm == 0 { theme::muted_text() } else { theme::error() })
                            .child(if mm == 0 { "exact".to_string() } else { format!("{mm} mismatch") }),
                    )
                    .child(div().flex_1())
                    .when(stale, |d| {
                        let primer2 = primer.clone();
                        let b2 = b.clone();
                        d.child(
                            div()
                                .id(("primer-update", b.start * 2 + b.forward as usize))
                                .px_2()
                                .py(self.z(1.0))
                                .rounded_md()
                                .cursor_pointer()
                                .text_color(theme::accent())
                                .hover(|s| s.bg(theme::hover()))
                                .child("out of date · Update")
                                .on_click(cx.listener(move |this, _, _, cx| {
                                    let feat = primers::feature(&primer2, &b2, n);
                                    this.editor.update(cx, |ed, cx| {
                                        if let Some(ix) = feat_ix {
                                            ed.remove_feature_at(ix, cx);
                                        }
                                        ed.attach_primer(feat, cx);
                                    });
                                })),
                        )
                    })
                    .child(match feat_ix {
                        Some(ix) => div()
                            .id(("primer-detach", b.start * 2 + b.forward as usize))
                            .px_2()
                            .py(self.z(1.0))
                            .rounded_md()
                            .cursor_pointer()
                            .border_1()
                            .border_color(theme::border())
                            .hover(|s| s.bg(theme::hover()))
                            .child("Detach")
                            .on_click(cx.listener(move |this, _, _, cx| {
                                this.editor.update(cx, |ed, cx| ed.remove_feature_at(ix, cx));
                            })),
                        None => div()
                            .id(("primer-attach", b.start * 2 + b.forward as usize))
                            .px_2()
                            .py(self.z(1.0))
                            .rounded_md()
                            .cursor_pointer()
                            .bg(theme::accent())
                            .text_color(theme::editor_bg())
                            .child("Attach")
                            .on_click(cx.listener(move |this, _, _, cx| {
                                let feat = primers::feature(&primer, &b, n);
                                this.editor.update(cx, |ed, cx| ed.attach_primer(feat, cx));
                            })),
                    });

                div().flex().flex_col().gap_1().child(info).child(preview)
            })
            .collect();

        div()
            .flex()
            .flex_col()
            .gap_2()
            .child(
                div()
                    .flex()
                    .flex_row()
                    .flex_wrap()
                    .items_center()
                    .gap_2()
                    .child(div().font_weight(FontWeight::SEMIBOLD).child("Binding sites in this document"))
                    .child(div().flex_1())
                    .child(div().text_xs().text_color(theme::muted_text()).child("max mismatch"))
                    .child(self.mm_stepper(cx)),
            )
            .when(found.is_empty(), |d| {
                d.child(div().text_xs().text_color(theme::muted_text()).child("No binding sites at this mismatch tolerance."))
            })
            .child(div().flex().flex_col().gap_1().children(rows))
    }
}

/// Strand preview metrics at zoom 1: base font, enzyme/end label font, line
/// height, and the inset from the strip's left edge.
const BASE_FS: f32 = 13.0;
const LABEL_FS: f32 = 9.5;
const LINE_H: f32 = 17.0;
const PAD: f32 = 8.0;

/// A strip that scrolls sideways when its content (a strand preview drawn at full
/// size) is wider than the pane, with a bar under it while it does. Only Shift+wheel
/// or a sideways swipe scrolls it, so the ordinary wheel keeps scrolling the panel past it.
fn h_scroll(id: impl Into<ElementId>, handle: ScrollHandle, content: impl IntoElement) -> gpui::Div {
    let mut d = div().id(id).w_full().pb(px(6.0)).overflow_x_scroll().track_scroll(&handle).child(content);
    d.style().restrict_scroll_to_axis = Some(true);
    div().relative().w_full().flex_none().child(d).child(scrollbar::horizontal(&handle))
}

/// Left inset of a binding preview: room for the 5' label before the first base.
fn binding_pad(zoom: f32, cw: f32) -> f32 {
    (PAD * zoom).max(cw * 2.0)
}

/// Width of a binding preview for an `l`-base primer, 3' label included.
fn binding_width(l: usize, zoom: f32, cw: f32) -> f32 {
    binding_pad(zoom, cw) + l as f32 * cw + cw * 2.5 + PAD * zoom
}

/// Width of one monospace cell in the editor font at the given size. The font is
/// fixed for the lifetime of the process, so the per-point advance is shaped once
/// and cached rather than re-shaped on every repaint of every preview row.
fn mono_char_width(fs: f32, window: &mut Window) -> f32 {
    thread_local! {
        static RATIO: std::cell::Cell<f32> = const { std::cell::Cell::new(0.0) };
    }
    let ratio = RATIO.with(|c| {
        let v = c.get();
        if v > 0.0 {
            return v;
        }
        let sample = "ACGTACGTAC";
        let runs = [gpui::TextRun { len: sample.len(), font: editor_font(), color: theme::text(), background_color: None, underline: None, strikethrough: None }];
        let shaped = window.text_system().shape_line(SharedString::from(sample), px(100.0), &runs, None);
        let r = f32::from(shaped.width) / sample.len() as f32 / 100.0;
        c.set(r);
        r
    });
    ratio * fs
}

/// Draw the primer product end double-stranded, box each restriction site and mark
/// the top and bottom cut positions. `cw` is one base's width at this zoom.
#[allow(clippy::too_many_arguments)]
fn paint_preview(bounds: Bounds<Pixels>, product: &[u8], tail_len: usize, sites: &[Site], zoom: f32, cw: f32, window: &mut Window, cx: &mut App) {
    let fs = BASE_FS * zoom;
    let line_h = LINE_H * zoom;
    let x0 = f32::from(bounds.origin.x) + PAD * zoom;
    let label_y = f32::from(bounds.origin.y) + 2.0 * zoom;
    let y_top = label_y + 14.0 * zoom;
    let y_bot = y_top + line_h;
    let xof = |i: usize| x0 + i as f32 * cw;

    // Site boxes (behind the text).
    let accent = theme::accent();
    for s in sites {
        let x = xof(s.start);
        let w = s.len as f32 * cw;
        let b = Bounds::new(point(px(x - 1.0), px(y_top - 1.0)), size(px(w + 2.0), px(line_h * 2.0 + 2.0)));
        window.paint_quad(fill(b, accent.opacity(0.12)).corner_radii(px(2.0)));
    }

    // Strands: 5' tail muted, binding region in text colour.
    let complement: Vec<u8> = product.iter().map(|&b| crate::model::complement(b)).collect();
    let seg = |lo: usize, hi: usize, colour: Hsla, window: &mut Window, cx: &mut App| {
        if lo < hi {
            let top: String = product[lo..hi].iter().map(|&b| b as char).collect();
            let bot: String = complement[lo..hi].iter().map(|&b| b as char).collect();
            paint_text(top, xof(lo), y_top, fs, line_h, colour, window, cx);
            paint_text(bot, xof(lo), y_bot, fs, line_h, colour, window, cx);
        }
    };
    let muted = theme::muted_text();
    let text = theme::text();
    seg(0, tail_len, muted, window, cx);
    seg(tail_len, product.len(), text, window, cx);

    // Cut marks and labels.
    let cc = cut_colour();
    for s in sites {
        let e = enzymes::all()[s.enzyme].name;
        paint_text(e.to_string(), xof(s.start), label_y, LABEL_FS * zoom, 12.0 * zoom, accent, window, cx);
        for c in &s.cuts {
            let xt = xof(c.top);
            let xb = xof(c.bottom);
            let mid = (y_top + y_bot) / 2.0 + 2.0 * zoom;
            // Top strand cut down to the midline, bottom strand cut up to it.
            window.paint_quad(fill(Bounds::new(point(px(xt - 0.5), px(y_top - 1.0)), size(px(1.0), px(mid - y_top + 1.0))), cc));
            window.paint_quad(fill(Bounds::new(point(px(xb - 0.5), px(mid)), size(px(1.0), px(y_bot + line_h - mid))), cc));
            // Connector along the midline between the two nicks (the overhang).
            let (lo, hi) = (xt.min(xb), xt.max(xb));
            window.paint_quad(fill(Bounds::new(point(px(lo), px(mid - 0.5)), size(px((hi - lo).max(1.0)), px(1.0))), cc));
        }
    }
}

/// Draw the primer binding region (top, 5'->3') over the template strand it anneals
/// to (bottom), with mismatched columns boxed and coloured.
#[allow(clippy::too_many_arguments)]
fn paint_binding(bounds: Bounds<Pixels>, top: &[u8], bottom: &[u8], mismatches: &std::collections::HashSet<usize>, zoom: f32, cw: f32, window: &mut Window, cx: &mut App) {
    let fs = BASE_FS * zoom;
    let line_h = LINE_H * zoom;
    let x0 = f32::from(bounds.origin.x) + binding_pad(zoom, cw);
    let label_y = f32::from(bounds.origin.y) + 2.0 * zoom;
    let y_top = label_y + 14.0 * zoom;
    let y_bot = y_top + line_h;
    let xof = |i: usize| x0 + i as f32 * cw;

    // End labels: the primer's 5' and 3' ends, left to right.
    let muted = theme::muted_text();
    paint_text("5'".into(), x0 - cw * 1.6, y_top, LABEL_FS * zoom, line_h, muted, window, cx);
    paint_text("3'".into(), xof(top.len()) + cw * 0.3, y_top, LABEL_FS * zoom, line_h, muted, window, cx);

    // Highlight mismatched columns behind the bases.
    let error = theme::error();
    for &i in mismatches {
        let b = Bounds::new(point(px(xof(i) - 1.0), px(y_top - 1.0)), size(px(cw + 2.0), px(line_h * 2.0 + 2.0)));
        window.paint_quad(fill(b, error.opacity(0.15)).corner_radii(px(2.0)));
    }

    let text = theme::text();
    for (i, (&t, &b)) in top.iter().zip(bottom).enumerate() {
        let colour = if mismatches.contains(&i) { error } else { text };
        paint_text((t as char).to_string(), xof(i), y_top, fs, line_h, colour, window, cx);
        let bc = if mismatches.contains(&i) { error } else { muted };
        paint_text((b as char).to_string(), xof(i), y_bot, fs, line_h, bc, window, cx);
    }
}

impl Render for PrimerView {
    fn render(&mut self, window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        self.sync_inputs(cx);
        let problem = self.library.read(cx).problem.clone();
        // Side by side when there is room for both at this zoom; else the library
        // stacks above the editor. The width is measured at layout, and a frame that
        // lands on the other side of the line re-renders.
        let stacked = self.width.get() < NARROW * self.zoom;
        let (width, me) = (self.width.clone(), cx.entity_id());
        let zoom = self.zoom;
        let measure = canvas(
            move |bounds, _, cx| {
                let w = f32::from(bounds.size.width);
                if (w < NARROW * zoom) != stacked {
                    cx.notify(me);
                }
                width.set(w);
            },
            |_, _, _, _| {},
        )
        .absolute()
        .size_full();

        let body = div()
            .flex()
            .flex_1()
            .min_h_0()
            .when(stacked, |d| d.flex_col())
            .when(!stacked, |d| d.flex_row())
            .child(self.render_library(stacked, cx))
            .child(div().flex_1().min_w_0().min_h_0().overflow_hidden().flex().flex_col().child(self.render_detail(window, cx)));

        let me = cx.entity().downgrade();
        zoom::zoomed(
            self.zoom,
            div()
                .id("primers")
                .key_context("Primers")
                .track_focus(&self.focus)
                .on_key_down(cx.listener(Self::on_key))
                .relative()
                .flex()
                .flex_col()
                .size_full()
                .bg(theme::editor_bg())
                .text_color(theme::text())
                .text_sm()
                .child(measure)
                .children(problem.map(|p| {
                    div().px_2().py_1().bg(theme::error().opacity(0.15)).text_color(theme::error()).text_xs().child(p)
                }))
                .child(body),
        )
        .on_zoom(move |steps, _, cx| {
            me.update(cx, |this, cx| this.zoom_by(steps, cx)).ok();
        })
    }
}
