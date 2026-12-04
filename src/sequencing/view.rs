//! The Sequencing pane: the document's runs, each with its coverage, its variant table,
//! and the traces or reads behind the selected variant. Variants are reviewed here
//! (accept / reject), then applied to the sequence, added as features, or exported.

use std::cell::Cell;
use std::rc::Rc;
use std::sync::Arc;

use gpui::{
    canvas, div, fill, point, prelude::*, px, size, uniform_list, AnyElement, App, Bounds, Context, Entity, FocusHandle, FontWeight,
    KeyDownEvent, MouseButton, MouseDownEvent, Pixels, ScrollStrategy, Subscription, UniformListScrollHandle, Window,
};

use super::{colour, compare, import, megabytes, pileup_view, traces, MarkKind};
use crate::editor::{editor_font, thousands, SeqEditor};
use crate::model::Feature;
use crate::seq::call::{flags, Kind, Level, Status, Variant};
use crate::seq::{self, effect, export, Platform, Run, RunData};
use crate::theme;
use crate::workspace::{queue_new_document, NewDocument};

const ROW_H: f32 = 24.0;
const STRIP_H: f32 = 34.0;

pub struct SequencingView {
    editor: Entity<SeqEditor>,
    /// The run on show, by id; the first when unset or gone.
    run_id: Option<String>,
    /// Index into the run's variants.
    selected: Option<usize>,
    show_held: bool,
    focus: FocusHandle,
    scroll: UniformListScrollHandle,
    strip: Rc<Cell<Option<Bounds<Pixels>>>>,
    message: Option<String>,
    /// Show every run side by side instead of one.
    compare: bool,
    _subs: Vec<Subscription>,
}

impl SequencingView {
    pub fn new(editor: Entity<SeqEditor>, cx: &mut Context<Self>) -> Self {
        let subs = vec![cx.observe(&editor, |this, _, cx| {
            this.follow_selection(cx);
            cx.notify();
        })];
        SequencingView {
            editor,
            run_id: None,
            selected: None,
            show_held: false,
            focus: cx.focus_handle(),
            scroll: UniformListScrollHandle::new(),
            strip: Rc::new(Cell::new(None)),
            message: None,
            compare: false,
            _subs: subs,
        }
    }

    fn run_ix(&self, cx: &App) -> Option<usize> {
        let runs = &self.editor.read(cx).doc.runs;
        if runs.is_empty() {
            return None;
        }
        Some(self.run_id.as_ref().and_then(|id| runs.iter().position(|r| &r.id == id)).unwrap_or(0))
    }

    /// Variant indices in table order.
    fn rows(&self, run: &Run) -> Vec<usize> {
        run.shown(self.show_held).map(|(i, _)| i).collect()
    }

    /// Select the variant whose span is the editor's selection, when there is one: a
    /// click on a mark in the sequence view lands on its row.
    fn follow_selection(&mut self, cx: &mut Context<Self>) {
        let Some(ix) = self.run_ix(cx) else { return };
        let ed = self.editor.read(cx);
        let sel = ed.selection();
        let run = &ed.doc.runs[ix];
        if self.selected.and_then(|i| run.variants.get(i)).is_some_and(|v| span(v, ed.doc.len()) == (sel.start, sel.end)) {
            return;
        }
        let rows = self.rows(run);
        if let Some(row) = rows.iter().position(|&i| span(&run.variants[i], ed.doc.len()) == (sel.start, sel.end)) {
            self.selected = Some(rows[row]);
            self.scroll.scroll_to_item(row, ScrollStrategy::Center);
        }
    }

    fn pick(&mut self, vi: usize, cx: &mut Context<Self>) {
        self.selected = Some(vi);
        let Some(ix) = self.run_ix(cx) else { return };
        let (v, len) = {
            let doc = &self.editor.read(cx).doc;
            (doc.runs[ix].variants.get(vi).cloned(), doc.len())
        };
        let Some(v) = v else { return };
        let rows = self.rows(&self.editor.read(cx).doc.runs[ix]);
        if let Some(row) = rows.iter().position(|&i| i == vi) {
            self.scroll.scroll_to_item(row, ScrollStrategy::Center);
        }
        let (a, b) = span(&v, len);
        let msg = format!("{} at {} · {}", v.change(), thousands(v.pos + 1), v.kind_name());
        self.editor.update(cx, |ed, cx| ed.select(a, b, false, Some(msg.into()), cx));
        cx.notify();
    }

    fn step(&mut self, by: isize, cx: &mut Context<Self>) {
        let Some(ix) = self.run_ix(cx) else { return };
        let rows = self.rows(&self.editor.read(cx).doc.runs[ix]);
        if rows.is_empty() {
            return;
        }
        let at = self.selected.and_then(|s| rows.iter().position(|&i| i == s));
        let next = match at {
            None => 0,
            Some(r) => (r as isize + by).clamp(0, rows.len() as isize - 1) as usize,
        };
        self.pick(rows[next], cx);
    }

    /// If the document is locked against editing, say so and return true.
    fn read_only(&mut self, cx: &mut Context<Self>) -> bool {
        let locked = self.editor.read(cx).doc.locked;
        if locked {
            self.message = Some(crate::editor::LOCKED.into());
            cx.notify();
        }
        locked
    }

    fn set_status(&mut self, status: Status, cx: &mut Context<Self>) {
        if self.read_only(cx) {
            return;
        }
        let (Some(ix), Some(vi)) = (self.run_ix(cx), self.selected) else { return };
        let mut advanced = false;
        self.editor.update(cx, |ed, cx| {
            let Some(v) = ed.doc.runs[ix].variants.get_mut(vi) else { return };
            if v.status == Status::Applied {
                return;
            }
            // Pressing the same verdict again takes it back.
            v.status = if v.status == status { Status::Pending } else { status };
            advanced = v.status != Status::Pending;
            ed.doc.runs_touched();
            cx.notify();
        });
        if advanced {
            self.step(1, cx);
        }
    }

    fn on_key(&mut self, ev: &KeyDownEvent, _: &mut Window, cx: &mut Context<Self>) {
        let ks = &ev.keystroke;
        if ks.modifiers.control || ks.modifiers.alt || ks.modifiers.platform {
            return;
        }
        match ks.key.as_str() {
            "j" | "down" => self.step(1, cx),
            "k" | "up" => self.step(-1, cx),
            "a" => self.set_status(Status::Accepted, cx),
            "r" => self.set_status(Status::Rejected, cx),
            "u" => {
                if self.read_only(cx) {
                    return;
                }
                let (Some(ix), Some(vi)) = (self.run_ix(cx), self.selected) else { return };
                self.editor.update(cx, |ed, cx| {
                    if let Some(v) = ed.doc.runs[ix].variants.get_mut(vi).filter(|v| v.status != Status::Applied) {
                        v.status = Status::Pending;
                        ed.doc.runs_touched();
                        cx.notify();
                    }
                });
            }
            _ => return,
        }
        cx.stop_propagation();
    }

    // ----- run actions -----

    fn import(&mut self, cx: &mut Context<Self>) {
        let picked = cx.prompt_for_paths(gpui::PathPromptOptions {
            files: true,
            directories: false,
            multiple: true,
            prompt: Some("Import Reads or Traces".into()),
        });
        let editor = self.editor.clone();
        cx.spawn(async move |_, cx| {
            let Ok(Ok(Some(paths))) = picked.await else { return };
            cx.update(|cx| import::open_import(&editor, paths, cx)).ok();
        })
        .detach();
    }

    fn remove_run(&mut self, cx: &mut Context<Self>) {
        if self.read_only(cx) {
            return;
        }
        let Some(ix) = self.run_ix(cx) else { return };
        self.editor.update(cx, |ed, cx| {
            ed.doc.remove_run(ix);
            cx.notify();
        });
        self.run_id = None;
        self.selected = None;
        self.message = Some("Run removed · undo brings it back".into());
        cx.notify();
    }

    fn toggle_visible(&mut self, cx: &mut Context<Self>) {
        let Some(ix) = self.run_ix(cx) else { return };
        self.editor.update(cx, |ed, cx| {
            let r = &mut ed.doc.runs[ix];
            r.visible = !r.visible;
            ed.doc.runs_touched();
            cx.notify();
        });
    }

    /// Nudge a calling threshold and call again from the stored reads, keeping review
    /// state for variants still called and the selection on the same change.
    fn adjust(&mut self, knob: Knob, up: bool, cx: &mut Context<Self>) {
        if self.read_only(cx) {
            return;
        }
        let Some(ix) = self.run_ix(cx) else { return };
        let selected = self.selected.and_then(|i| self.editor.read(cx).doc.runs[ix].variants.get(i)).map(|v| (v.pos, v.end(), v.kind));
        let mut found = None;
        let mut count = 0;
        self.editor.update(cx, |ed, cx| {
            let run = &mut ed.doc.runs[ix];
            let Some(data) = run.data.clone() else { return };
            let before = run.params.clone();
            knob.step(&mut run.params, up);
            if run.params == before {
                return;
            }
            run.recall(&data.reference);
            found = selected.and_then(|s| run.variants.iter().position(|v| (v.pos, v.end(), v.kind) == s));
            count = run.shown(false).count();
            ed.doc.runs_touched();
            cx.notify();
        });
        self.selected = found;
        self.message = Some(format!("Called again: {}", format!("{count} variant{}", plural(count))));
        cx.notify();
    }

    fn export_vcf(&mut self, cx: &mut Context<Self>) {
        let Some(ix) = self.run_ix(cx) else { return };
        let doc = &self.editor.read(cx).doc;
        let run = &doc.runs[ix];
        let text = export::vcf(run, &doc.name, &doc.seq, &export::chosen(run));
        let dir = doc.path.parent().map(|p| p.to_path_buf()).unwrap_or_else(|| ".".into());
        let suggested = format!("{}.vcf", clean(&run.name));
        let picked = cx.prompt_for_new_path(&dir, Some(&suggested));
        cx.spawn(async move |this, cx| {
            let result = picked.await;
            this.update(cx, |this, cx| {
                this.message = match result {
                    Ok(Ok(Some(path))) => Some(match std::fs::write(&path, text) {
                        Ok(()) => format!("Saved {}", seq::file_name(&path)),
                        Err(e) => format!("Could not save the VCF: {e}"),
                    }),
                    Ok(Ok(None)) | Err(_) => None,
                    Ok(Err(e)) => Some(format!("Could not open the save dialog: {e:#}")),
                };
                cx.notify();
            })
            .ok();
        })
        .detach();
    }

    fn consensus(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let Some(ix) = self.run_ix(cx) else { return };
        let doc = &self.editor.read(cx).doc;
        let run = &doc.runs[ix];
        let variants = export::chosen(run);
        let seq = export::consensus(&doc.seq, &variants, &[], false);
        let stem = format!("{}_{}_consensus", clean(&doc.name), clean(&run.name));
        // Features carry over only when nothing shifted them.
        let features = if variants.iter().all(|v| v.reference.len() == v.alt.len()) { (*doc.features).clone() } else { Vec::new() };
        queue_new_document(NewDocument { stem, seq, features, circular: doc.circular }, window, cx);
    }

    /// Write the accepted variants into the sequence, each marked by a `variation`
    /// feature, as one undo step.
    fn apply_accepted(&mut self, cx: &mut Context<Self>) {
        if self.read_only(cx) {
            return;
        }
        let Some(ix) = self.run_ix(cx) else { return };
        let mut message = String::new();
        self.editor.update(cx, |ed, cx| {
            let run = &ed.doc.runs[ix];
            let mut chosen: Vec<usize> =
                (0..run.variants.len()).filter(|&i| run.variants[i].status == Status::Accepted && run.variants[i].kind != Kind::Gap).collect();
            chosen.sort_by_key(|&i| run.variants[i].pos);
            // Skip any that overlap the one before.
            let mut last_end = 0usize;
            chosen.retain(|&i| {
                let v = &run.variants[i];
                let ok = v.pos >= last_end || last_end == 0;
                if ok {
                    last_end = v.end().max(v.pos);
                }
                ok
            });
            if chosen.is_empty() {
                message = "Accept a variant first (a, or the Accept button)".into();
                return;
            }
            let mut edits = Vec::new();
            let mut features = Vec::new();
            let mut shift: isize = 0;
            let run_name = run.name.clone();
            for &i in &chosen {
                let v = &run.variants[i];
                edits.push((v.pos, v.end(), v.alt.clone()));
                let start = (v.pos as isize + shift) as usize;
                let end = start + v.alt.len().max(1);
                features.push(variation(v, start, end, &run_name, true));
                shift += v.alt.len() as isize - v.reference.len() as isize;
            }
            let n = chosen.len();
            if !ed.doc.apply_changes(edits, features) {
                message = "A lock covers one of the variants, so nothing changed".into();
                return;
            }
            let len = ed.doc.len();
            let run = &mut ed.doc.runs[ix];
            for &i in &chosen {
                run.variants[i].status = Status::Applied;
            }
            ed.doc.runs_touched();
            let at = ed.cursor().min(len);
            ed.select(at, at, false, Some(format!("Applied {n} variant{} · undo to take them out", plural(n)).into()), cx);
            cx.notify();
            message = format!(
                "Applied {n} variant{}. The run was aligned to the old sequence: re-align it to check the result.",
                plural(n)
            );
        });
        self.message = Some(message);
        cx.notify();
    }

    /// Mark the accepted variants (or the selected one, when none are) with `variation`
    /// features, leaving the sequence alone.
    fn add_features(&mut self, cx: &mut Context<Self>) {
        if self.read_only(cx) {
            return;
        }
        let Some(ix) = self.run_ix(cx) else { return };
        let selected = self.selected;
        let mut message = String::new();
        self.editor.update(cx, |ed, cx| {
            let len = ed.doc.len();
            let run = &ed.doc.runs[ix];
            let mut chosen: Vec<&Variant> = run.variants.iter().filter(|v| v.status == Status::Accepted).collect();
            if chosen.is_empty() {
                chosen.extend(selected.and_then(|i| run.variants.get(i)));
            }
            let features: Vec<Feature> = chosen
                .iter()
                .map(|v| {
                    let (a, b) = span(v, len);
                    variation(v, a, b, &run.name, false)
                })
                .collect();
            let n = features.len();
            if n == 0 {
                message = "Select or accept a variant first".into();
            } else if ed.doc.apply_changes(Vec::new(), features) {
                message = format!("Added {n} variation feature{}", plural(n));
                cx.notify();
            } else {
                message = "Nothing was added".into();
            }
        });
        self.message = Some(message);
        cx.notify();
    }

    // ----- rendering -----

    fn render_runs(&self, runs: &[Run], current: usize, cx: &mut Context<Self>) -> impl IntoElement {
        let comparing = self.compare && runs.len() > 1;
        let chip = |i: usize, r: &Run, cx: &mut Context<Self>| {
            let active = i == current && !comparing;
            let id = r.id.clone();
            div()
                .id(("seq-run", i))
                .px_2()
                .py(px(2.0))
                .rounded_md()
                .cursor_pointer()
                .whitespace_nowrap()
                .when(active, |d| d.bg(theme::active()).text_color(theme::accent()))
                .when(!active, |d| d.text_color(theme::muted_text()).hover(|s| s.bg(theme::hover())))
                .when(!r.visible, |d| d.opacity(0.6))
                .child(format!("{} · {}", r.name, r.platform.short()))
                .on_click(cx.listener(move |this, _, _, cx| {
                    this.run_id = Some(id.clone());
                    this.compare = false;
                    this.selected = None;
                    this.message = None;
                    cx.notify();
                }))
        };
        let compare = (runs.len() > 1).then(|| {
            div()
                .id("seq-compare")
                .px_2()
                .py(px(2.0))
                .rounded_md()
                .cursor_pointer()
                .whitespace_nowrap()
                .when(comparing, |d| d.bg(theme::active()).text_color(theme::accent()))
                .when(!comparing, |d| d.text_color(theme::muted_text()).hover(|s| s.bg(theme::hover())))
                .child("Compare")
                .on_click(cx.listener(|this, _, _, cx| {
                    this.compare = true;
                    this.message = None;
                    cx.notify();
                }))
        });
        div()
            .flex()
            .flex_row()
            .flex_wrap()
            .items_center()
            .gap_1()
            .px_2()
            .py_1()
            .border_b_1()
            .border_color(theme::border())
            .text_sm()
            .children(runs.iter().enumerate().map(|(i, r)| chip(i, r, cx)))
            .children(compare)
            .child(div().flex_1())
            .child(small_button("seq-import", "Import…").on_click(cx.listener(|this, _, _, cx| this.import(cx))))
    }

    fn render_empty(&self, cx: &mut Context<Self>) -> AnyElement {
        div()
            .flex()
            .flex_col()
            .items_center()
            .justify_center()
            .gap_3()
            .size_full()
            .p_4()
            .text_color(theme::muted_text())
            .child(div().text_base().text_color(theme::text()).child("No sequencing data yet"))
            .child(
                div()
                    .max_w(px(420.0))
                    .text_center()
                    .text_sm()
                    .child("Import Sanger traces (.ab1), or Illumina or nanopore reads (FASTQ, FASTA, SAM or BAM), to align them to this sequence and look for mutations."),
            )
            .child(small_button("seq-import-empty", "Import Sequencing Data…").on_click(cx.listener(|this, _, _, cx| this.import(cx))))
            .into_any_element()
    }

    fn render_toolbar(&self, run: &Run, stale: bool, cx: &mut Context<Self>) -> impl IntoElement {
        let accepted = run.variants.iter().filter(|v| v.status == Status::Accepted).count();
        let held = run.variants.iter().filter(|v| v.held()).count();
        let run_id = run.id.clone();
        div()
            .flex()
            .flex_row()
            .flex_wrap()
            .items_center()
            .gap_1()
            .px_2()
            .py_1()
            .border_b_1()
            .border_color(theme::border())
            .text_xs()
            .child(
                div()
                    .id("seq-visible")
                    .flex()
                    .items_center()
                    .gap_1()
                    .px_1()
                    .cursor_pointer()
                    .text_color(theme::muted_text())
                    .child(check(run.visible))
                    .child("Mark in sequence")
                    .on_click(cx.listener(|this, _, _, cx| this.toggle_visible(cx))),
            )
            .when(held > 0, |d| {
                d.child(
                    div()
                        .id("seq-held")
                        .flex()
                        .items_center()
                        .gap_1()
                        .px_1()
                        .cursor_pointer()
                        .text_color(theme::muted_text())
                        .child(check(self.show_held))
                        .child(format!("Show {held} held back"))
                        .on_click(cx.listener(|this, _, _, cx| {
                            this.show_held = !this.show_held;
                            cx.notify();
                        })),
                )
            })
            .child(div().flex_1())
            .when(!stale, |d| {
                d.child(
                    small_button("seq-apply", &if accepted > 0 { format!("Apply {accepted} accepted") } else { "Apply accepted".into() })
                        .when(accepted == 0, |d| d.opacity(0.5))
                        .on_click(cx.listener(|this, _, _, cx| this.apply_accepted(cx))),
                )
                .child(small_button("seq-features", "Add as features").on_click(cx.listener(|this, _, _, cx| this.add_features(cx))))
            })
            .child(small_button("seq-vcf", "Export VCF…").on_click(cx.listener(|this, _, _, cx| this.export_vcf(cx))))
            .when(!stale, |d| {
                d.child(small_button("seq-consensus", "Consensus").on_click(cx.listener(|this, _, window, cx| this.consensus(window, cx))))
            })
            .child(small_button("seq-realign", "Re-align").on_click(cx.listener(move |this, _, _, cx| {
                let editor = this.editor.clone();
                import::start_realign(&editor, &run_id, cx);
            })))
            .child(small_button("seq-remove", "Remove").on_click(cx.listener(|this, _, _, cx| this.remove_run(cx))))
    }

    /// The thresholds the calls were made with, each with a stepper. Hidden for a run
    /// whose reads aren't loaded, which can't be called again.
    fn render_calling(&self, run: &Run, cx: &mut Context<Self>) -> Option<impl IntoElement> {
        run.data.as_ref()?;
        let knobs: &[Knob] =
            if run.platform == Platform::Sanger { &[Knob::MinQual, Knob::MixedPeak] } else { &[Knob::Depth, Knob::CallAf, Knob::MixedAf] };
        let mut row = div()
            .flex()
            .flex_row()
            .flex_wrap()
            .items_center()
            .gap_2()
            .px_2()
            .pt_1()
            .text_xs()
            .text_color(theme::muted_text())
            .child("Calling");
        for (i, &k) in knobs.iter().enumerate() {
            let step = |id: usize, text: &'static str, up: bool| {
                div()
                    .id(("seq-knob", id))
                    .w(px(16.0))
                    .flex()
                    .justify_center()
                    .rounded_sm()
                    .cursor_pointer()
                    .hover(|s| s.bg(theme::hover()))
                    .text_color(theme::text())
                    .child(text)
                    .on_click(cx.listener(move |this, _, _, cx| this.adjust(k, up, cx)))
            };
            row = row.child(
                div()
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_1()
                    .child(k.label())
                    .child(step(i * 2, "−", false))
                    .child(div().text_color(theme::text()).child(k.value(&run.params)))
                    .child(step(i * 2 + 1, "+", true)),
            );
        }
        Some(row)
    }

    fn render_strip(&self, run: &Run, len: usize, cx: &mut Context<Self>) -> impl IntoElement {
        let coverage: Arc<Vec<u32>> = run.coverage.clone();
        let ticks: Vec<(usize, usize, gpui::Hsla)> = run
            .shown(self.show_held)
            .filter(|(_, v)| v.status != Status::Rejected)
            .map(|(_, v)| (v.pos, v.end(), colour(mark_kind(v))))
            .collect();
        let selected = self.selected.and_then(|i| run.variants.get(i)).map(|v| (v.pos, v.end()));
        let store = self.strip.clone();
        let paint_cov = coverage.clone();
        div()
            .id("seq-strip")
            .h(px(STRIP_H))
            .mx_2()
            .my_1()
            .cursor_pointer()
            .child(
                canvas(
                    move |bounds, _, _| store.set(Some(bounds)),
                    move |bounds, _, window, _| paint_strip(bounds, &paint_cov, len, &ticks, selected, window),
                )
                .size_full(),
            )
            .on_mouse_down(
                MouseButton::Left,
                cx.listener(move |this, ev: &MouseDownEvent, window, cx| {
                    window.focus(&this.focus);
                    let Some(b) = this.strip.get() else { return };
                    let w = f32::from(b.size.width).max(1.0);
                    let f = ((f32::from(ev.position.x) - f32::from(b.origin.x)) / w).clamp(0.0, 1.0);
                    let at = ((f * len as f32) as usize).min(len.saturating_sub(1));
                    // The nearest variant within a few pixels, else just that place.
                    let Some(ix) = this.run_ix(cx) else { return };
                    let near = {
                        let run = &this.editor.read(cx).doc.runs[ix];
                        let slack = (6.0 / w * len as f32) as usize + 1;
                        this.rows(run)
                            .into_iter()
                            .filter(|&i| run.variants[i].pos.abs_diff(at) <= slack)
                            .min_by_key(|&i| run.variants[i].pos.abs_diff(at))
                    };
                    match near {
                        Some(i) => this.pick(i, cx),
                        None => this.editor.update(cx, |ed, cx| ed.select(at, at, false, None, cx)),
                    }
                }),
            )
    }

    fn render_table(&self, run: &Run, cx: &mut Context<Self>) -> impl IntoElement {
        let rows = self.rows(run);
        let n = rows.len();
        let editor = self.editor.clone();
        let ix = self.run_ix(cx).unwrap_or(0);
        let selected = self.selected;
        let sanger = run.platform == Platform::Sanger;
        let list = uniform_list(
            "seq-variants",
            n,
            cx.processor(move |_, range: std::ops::Range<usize>, _, cx| {
                let ed = editor.read(cx);
                let doc = &ed.doc;
                let Some(run) = doc.runs.get(ix) else { return Vec::new() };
                range
                    .filter_map(|row| {
                        let vi = *rows.get(row)?;
                        let v = run.variants.get(vi)?;
                        let (feat, what) = if v.kind == Kind::Gap || v.end() > doc.len() {
                            (String::new(), String::new())
                        } else {
                            effect::summary(&effect::effects(&doc.seq, &doc.features, v))
                        };
                        let on = selected == Some(vi);
                        let mut fl = flags::names(v.flags & !flags::CHECK).join(", ");
                        if v.held() {
                            fl = if fl.is_empty() { "held back".into() } else { format!("held back, {fl}") };
                        }
                        let level = match (v.kind, v.level) {
                            (Kind::Gap, _) => "—".to_string(),
                            (_, Level::Mixed) => format!("mixed {:.0}%", 100.0 * v.af()),
                            _ => format!("{:.0}%", 100.0 * v.af()),
                        };
                        let effect = match (feat.is_empty(), what.is_empty()) {
                            (true, true) => String::new(),
                            (true, false) => what,
                            (false, _) => format!("{what} · {feat}"),
                        };
                        Some(
                            table_row()
                                .id(("seq-variant", vi))
                                .h(px(ROW_H))
                                .cursor_pointer()
                                .when(row % 2 == 1, |d| d.bg(theme::app_bg()))
                                .hover(|s| s.bg(theme::hover()))
                                .when(on, |d| d.bg(theme::active()))
                                .when(v.status == Status::Rejected, |d| d.opacity(0.5))
                                .child(col(56.0, div()).child(div().w(px(8.0)).h(px(8.0)).rounded_full().bg(colour(mark_kind(v)))))
                                .child(col(72.0, div()).text_right().child(thousands(v.pos + 1)))
                                .child(col(96.0, div()).font(editor_font()).text_xs().child(v.change()))
                                .child(col(70.0, div()).text_xs().text_color(theme::muted_text()).child(v.kind_name()))
                                .child(col(72.0, div()).text_xs().text_right().child(level))
                                .child(
                                    col(64.0, div())
                                        .text_xs()
                                        .text_right()
                                        .text_color(theme::muted_text())
                                        .child(if sanger { format!("{} tr", v.depth) } else { format!("{}×", thousands(v.depth as usize)) }),
                                )
                                .child(div().flex_1().min_w_0().overflow_hidden().whitespace_nowrap().text_ellipsis().text_xs().child(effect))
                                .child(col(110.0, div()).text_xs().text_color(theme::muted_text()).child(fl))
                                .child(col(70.0, div()).text_xs().child(status_badge(v.status)))
                                .on_click(cx.listener(move |this, _, window, cx| {
                                    window.focus(&this.focus);
                                    this.pick(vi, cx);
                                })),
                        )
                    })
                    .collect()
            }),
        )
        .track_scroll(self.scroll.clone())
        .flex_1();
        let header = table_header()
            .child(col(56.0, div()).child(""))
            .child(col(72.0, div()).text_right().child("Position"))
            .child(col(96.0, div()).child("Change"))
            .child(col(70.0, div()).child("Type"))
            .child(col(72.0, div()).text_right().child("Reads"))
            .child(col(64.0, div()).text_right().child("Depth"))
            .child(div().flex_1().min_w_0().child("Effect"))
            .child(col(110.0, div()).child("Flags"))
            .child(col(70.0, div()).child("Status"));
        let empty = (n == 0).then(|| {
            div().p_3().text_xs().text_color(theme::muted_text()).child(if run.variants.is_empty() {
                "No differences from the sequence."
            } else {
                "Every variant here is held back; tick “Show held back” to review them."
            })
        });
        div().flex().flex_col().flex_1().min_h(px(120.0)).child(header).children(empty).child(list)
    }

    /// Every change any up-to-date run calls, with one column per run: its allele fraction
    /// where it calls the change, "ref" where its reads agree with the sequence, a dash
    /// where it has too few reads. A row selects the change in the sequence; a called
    /// cell opens that run on it.
    fn render_compare(&self, runs: &[Run], hash: &str, cx: &mut Context<Self>) -> AnyElement {
        let cmp = Rc::new(compare::compare(runs, hash));
        let names: Vec<String> = cmp.runs.iter().map(|&i| runs[i].name.clone()).collect();
        let ids: Rc<Vec<String>> = Rc::new(cmp.runs.iter().map(|&i| runs[i].id.clone()).collect());
        const CELL_W: f32 = 84.0;
        let mut header = table_header()
            .child(col(72.0, div()).text_right().child("Position"))
            .child(col(110.0, div()).child("Change"))
            .child(col(56.0, div()).text_right().child("In"))
            .child(div().flex_1().min_w_0().child("Effect"));
        for n in &names {
            header = header.child(col(CELL_W, div()).text_right().child(n.clone()));
        }
        let note = |t: String| div().px_2().py_1().text_xs().text_color(theme::muted_text()).child(t);
        let stale = (cmp.stale > 0).then(|| {
            note(format!(
                "{} left out: the sequence changed since {} aligned. Re-align to compare {}.",
                if cmp.stale == 1 { "One run is".to_string() } else { format!("{} runs are", cmp.stale) },
                if cmp.stale == 1 { "it was" } else { "they were" },
                if cmp.stale == 1 { "it" } else { "them" },
            ))
        });
        let empty = cmp.rows.is_empty().then(|| {
            note(if cmp.runs.is_empty() { "No run is up to date with the sequence.".into() } else { "No run differs from the sequence.".into() })
        });
        let summary = (!cmp.rows.is_empty()).then(|| {
            let clean: Vec<&str> = (0..cmp.runs.len())
                .filter(|&c| cmp.rows.iter().all(|r| !matches!(r.cells[c], compare::Cell::Called { .. })))
                .map(|c| names[c].as_str())
                .collect();
            note(format!(
                "{} across {} runs{}",
                plural_n(cmp.rows.len(), "change"),
                cmp.runs.len(),
                if clean.is_empty() { String::new() } else { format!(" · no changes in {}", clean.join(", ")) }
            ))
        });
        let editor = self.editor.clone();
        let list_cmp = cmp.clone();
        let list = uniform_list(
            "seq-compare-rows",
            cmp.rows.len(),
            cx.processor(move |_, range: std::ops::Range<usize>, _, cx| {
                let doc = &editor.read(cx).doc;
                let palette = theme::terminal_palette();
                range
                    .filter_map(|i| {
                        let row = list_cmp.rows.get(i)?;
                        let effect = if row.end > doc.len() {
                            String::new()
                        } else {
                            let v = Variant {
                                pos: row.pos,
                                reference: row.reference.clone(),
                                alt: row.alt.clone(),
                                kind: row.kind,
                                level: Level::Mutation,
                                depth: 0,
                                alt_count: 0,
                                flags: 0,
                                status: Status::Pending,
                                note: String::new(),
                            };
                            match effect::summary(&effect::effects(&doc.seq, &doc.features, &v)) {
                                (f, w) if f.is_empty() => w,
                                (f, w) => format!("{w} · {f}"),
                            }
                        };
                        let (pos, end, change) = (row.pos, row.end, row.change());
                        let mut el = table_row()
                            .id(("seq-compare-row", i))
                            .h(px(ROW_H))
                            .cursor_pointer()
                            .when(i % 2 == 1, |d| d.bg(theme::app_bg()))
                            .hover(|s| s.bg(theme::hover()))
                            .child(col(72.0, div()).text_right().child(thousands(row.pos + 1)))
                            .child(col(110.0, div()).font(editor_font()).text_xs().child(change.clone()))
                            .child(col(56.0, div()).text_xs().text_right().text_color(theme::muted_text()).child(format!("{} of {}", row.called(), row.cells.len())))
                            .child(div().flex_1().min_w_0().overflow_hidden().whitespace_nowrap().text_ellipsis().text_xs().child(effect));
                        for (c, cell) in row.cells.iter().enumerate() {
                            let base = col(CELL_W, div()).text_xs().text_right();
                            el = el.child(match cell {
                                compare::Cell::Called { vi, af, level, status } => {
                                    let colour = if *level == Level::Mixed { palette[3] } else { palette[1] };
                                    let (vi, run_id) = (*vi, ids.get(c).cloned());
                                    base.id(("seq-compare-cell", i * 64 + c))
                                        .text_color(colour)
                                        .child(format!(
                                            "{}{:.0}%{}",
                                            if *level == Level::Mixed { "mixed " } else { "" },
                                            af * 100.0,
                                            if *status == Status::Accepted || *status == Status::Applied { " ✓" } else { "" }
                                        ))
                                        .on_click(cx.listener(move |this, _, window, cx| {
                                            cx.stop_propagation();
                                            window.focus(&this.focus);
                                            this.run_id = run_id.clone();
                                            this.compare = false;
                                            this.pick(vi, cx);
                                        }))
                                        .into_any_element()
                                }
                                compare::Cell::Reference => base.text_color(theme::muted_text()).child("ref").into_any_element(),
                                compare::Cell::NoData => base.text_color(theme::muted_text()).opacity(0.5).child("—").into_any_element(),
                            });
                        }
                        Some(el.on_click(cx.listener(move |this, _, _, cx| {
                            let len = this.editor.read(cx).doc.len();
                            let (a, b) = if end > pos { (pos, end.min(len)) } else { (pos.saturating_sub(1), (pos + 1).min(len)) };
                            let msg = format!("{change} at {}", thousands(pos + 1));
                            this.editor.update(cx, |ed, cx| ed.select(a, b, false, Some(msg.into()), cx));
                        })))
                    })
                    .collect()
            }),
        )
        .flex_1();
        div()
            .flex()
            .flex_col()
            .flex_1()
            .min_h(px(120.0))
            .children(stale)
            .children(summary)
            .child(header)
            .children(empty)
            .child(list)
            .into_any_element()
    }

    fn render_detail(&self, run: &Run, cx: &mut Context<Self>) -> AnyElement {
        let note = |t: String| div().p_3().text_xs().text_color(theme::muted_text()).child(t).into_any_element();
        let Some(v) = self.selected.and_then(|i| run.variants.get(i)).cloned() else {
            return note("Select a variant to see the traces or reads behind it. j / k move, a accepts, r rejects, u undoes the verdict.".into());
        };
        let Some(data) = run.data.clone() else {
            return note("This run's reads aren't in the file, so only the calls are shown.".into());
        };
        // The bases the reads were aligned to: right even while the run is stale.
        let reference = data.reference.clone();
        let len = reference.len();
        let (pos, end) = (v.pos.min(len), v.end().min(len));
        let body: AnyElement = if run.platform == Platform::Sanger {
            let lanes = traces::covering(&data, len, pos, end);
            if lanes.is_empty() {
                return note("No trace covers this variant.".into());
            }
            let h = lanes.len() as f32 * traces::LANE_H;
            let reference = reference.clone();
            canvas(|_, _, _| (), move |bounds, _, window, cx| traces::paint(bounds, &data, &reference, &lanes, pos, end, window, cx))
                .w_full()
                .h(px(h))
                .into_any_element()
        } else {
            let (wa, wb) = pileup_view::window_for(pos, end, 201, len);
            let h = pileup_view::height(&data, wa, wb);
            let reference = reference.clone();
            canvas(
                |_, _, _| (),
                move |bounds, _, window, cx| {
                    let cols = ((f32::from(bounds.size.width) / 9.0) as usize).clamp(21, 201);
                    let (a, b) = pileup_view::window_for(pos, end, cols, len);
                    pileup_view::paint(bounds, &data, &reference, a, b, pos, end, window, cx)
                },
            )
            .w_full()
            .h(px(h))
            .into_any_element()
        };
        let mut lines = vec![format!(
            "{} at {}: {} of {} {} ({:.0}%)",
            v.change(),
            thousands(v.pos + 1),
            v.alt_count,
            v.depth,
            if run.platform == Platform::Sanger { "traces" } else { "reads" },
            100.0 * v.af()
        )];
        if !v.note.is_empty() {
            lines.push(v.note.clone());
        }
        let status = v.status;
        div()
            .id("seq-detail")
            .flex()
            .flex_col()
            .h(px(260.0))
            .flex_none()
            .border_t_1()
            .border_color(theme::border())
            .child(
                div()
                    .flex()
                    .flex_row()
                    .items_center()
                    .gap_2()
                    .px_2()
                    .py_1()
                    .text_xs()
                    .child(div().flex_1().min_w_0().overflow_hidden().whitespace_nowrap().text_ellipsis().child(lines.join(" · ")))
                    .when(status != Status::Applied, |d| {
                        d.child(
                            small_button("seq-accept", if status == Status::Accepted { "Accepted ✓" } else { "Accept (a)" })
                                .on_click(cx.listener(|this, _, _, cx| this.set_status(Status::Accepted, cx))),
                        )
                        .child(
                            small_button("seq-reject", if status == Status::Rejected { "Rejected ✗" } else { "Reject (r)" })
                                .on_click(cx.listener(|this, _, _, cx| this.set_status(Status::Rejected, cx))),
                        )
                    }),
            )
            .child(div().id("seq-detail-body").flex_1().min_h_0().overflow_y_scroll().px_2().pb_2().child(body))
            .into_any_element()
    }
}

impl Render for SequencingView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let root = div()
            .id("sequencing")
            .key_context("Sequencing")
            .track_focus(&self.focus)
            .on_key_down(cx.listener(Self::on_key))
            .on_mouse_down(MouseButton::Left, cx.listener(|this, _, window, _| window.focus(&this.focus)))
            .flex()
            .flex_col()
            .size_full()
            .bg(theme::editor_bg())
            .text_color(theme::text())
            .text_sm();
        let Some(ix) = self.run_ix(cx) else {
            return root.child(self.render_empty(cx));
        };
        let (runs, len, hash) = {
            let doc = &self.editor.read(cx).doc;
            (doc.runs.clone(), doc.len(), doc.ref_hash())
        };
        if self.compare && runs.len() > 1 {
            return root.child(self.render_runs(&runs, ix, cx)).child(self.render_compare(&runs, &hash, cx));
        }
        let run = &runs[ix];
        let stale = run.stale(&hash);
        let summary = import::summary(run);
        let embed = run.data.as_ref().map(|d| embedded(d)).unwrap_or(0);
        let banner = stale.then(|| {
            let id = run.id.clone();
            div()
                .flex()
                .flex_row()
                .items_center()
                .gap_2()
                .px_2()
                .py_1()
                .bg(theme::terminal_palette()[3].opacity(0.15))
                .border_b_1()
                .border_color(theme::border())
                .text_xs()
                .child(div().flex_1().child(
                    "The sequence has changed since these reads were aligned: positions may be off, and the variants aren't marked. \
                     Re-align to update them (undoing the change works too).",
                ))
                .child(small_button("seq-banner-realign", "Re-align").on_click(cx.listener(move |this, _, _, cx| {
                    let editor = this.editor.clone();
                    import::start_realign(&editor, &id, cx);
                })))
        });
        let message = self.message.clone().map(|m| {
            div()
                .id("seq-message")
                .px_2()
                .py_1()
                .text_xs()
                .text_color(theme::accent())
                .cursor_pointer()
                .child(m)
                .on_click(cx.listener(|this, _, _, cx| {
                    this.message = None;
                    cx.notify();
                }))
        });
        root.child(self.render_runs(&runs, ix, cx))
            .child(self.render_toolbar(run, stale, cx))
            .children(banner)
            .child(
                div()
                    .px_2()
                    .pt_1()
                    .text_xs()
                    .text_color(theme::muted_text())
                    .child(if embed > 0 { format!("{summary} · {} in the file", megabytes(embed)) } else { summary }),
            )
            .children(self.render_calling(run, cx))
            .child(self.render_strip(run, len, cx))
            .children(message)
            .child(self.render_table(run, cx))
            .child(self.render_detail(run, cx))
    }
}

/// What a run's reads add to the .edna, roughly.
fn embedded(d: &RunData) -> u64 {
    let traces: u64 = d.traces.iter().map(|t| t.raw.len() as u64).sum();
    let bases: u64 = d.reads.iter().map(|r| r.seq.len() as u64).sum();
    traces + if bases > 0 { seq::embed_estimate(bases) } else { 0 }
}

/// The range to select for a variant: its reference bases, or the two bases either side
/// of an insertion.
fn span(v: &Variant, len: usize) -> (usize, usize) {
    if v.reference.is_empty() {
        (v.pos.saturating_sub(1), (v.pos + 1).min(len))
    } else {
        (v.pos.min(len), v.end().min(len))
    }
}

fn mark_kind(v: &Variant) -> MarkKind {
    match (v.status, v.kind, v.level) {
        (Status::Accepted | Status::Applied, _, _) => MarkKind::Accepted,
        (_, Kind::Gap, _) => MarkKind::Gap,
        (_, _, Level::Mixed) => MarkKind::Mixed,
        _ => MarkKind::Mutation,
    }
}

fn variation(v: &Variant, start: usize, end: usize, run: &str, applied: bool) -> Feature {
    let label = format!("{} {}", v.change(), if applied { "(applied)" } else { "" }).trim().to_string();
    let mut q = vec![("replace", String::from_utf8_lossy(&v.alt).to_lowercase())];
    let mut note = format!("{} from sequencing run {run}: {} of {} reads ({:.0}%)", v.kind_name(), v.alt_count, v.depth, 100.0 * v.af());
    if applied {
        note.push_str(&format!("; reference was {}", if v.reference.is_empty() { "-".into() } else { String::from_utf8_lossy(&v.reference).into_owned() }));
    }
    q.push(("note", note));
    Feature::with_qualifiers("variation", &label, vec![(start, end.max(start + 1))], 0, q)
}

fn plural(n: usize) -> &'static str {
    if n == 1 { "" } else { "s" }
}

fn clean(s: &str) -> String {
    s.chars().map(|c| if c.is_alphanumeric() || c == '-' || c == '_' { c } else { '_' }).collect()
}

fn small_button(id: &'static str, text: &str) -> gpui::Stateful<gpui::Div> {
    div()
        .id(id)
        .px_2()
        .py(px(2.0))
        .rounded_md()
        .border_1()
        .border_color(theme::border())
        .text_xs()
        .whitespace_nowrap()
        .cursor_pointer()
        .hover(|s| s.bg(theme::hover()))
        .child(text.to_string())
}

fn status_badge(s: Status) -> impl IntoElement {
    let p = theme::terminal_palette();
    let (text, c) = match s {
        Status::Pending => ("pending", theme::muted_text()),
        Status::Accepted => ("accepted", p[2]),
        Status::Rejected => ("rejected", p[1]),
        Status::Applied => ("applied", theme::accent()),
    };
    div().text_color(c).child(text)
}

fn col(w: f32, d: gpui::Div) -> gpui::Div {
    d.w(px(w)).flex_none().overflow_hidden().whitespace_nowrap().text_ellipsis()
}

fn table_row() -> gpui::Div {
    div().w_full().flex_none().px_2().flex().flex_row().items_center().gap_2()
}

fn table_header() -> gpui::Div {
    table_row()
        .py(px(3.0))
        .text_xs()
        .font_weight(FontWeight::SEMIBOLD)
        .text_color(theme::muted_text())
        .border_b_1()
        .border_color(theme::border())
}

fn check(on: bool) -> impl IntoElement {
    div()
        .w(px(12.0))
        .h(px(12.0))
        .flex_none()
        .rounded_sm()
        .border_1()
        .border_color(if on { theme::accent() } else { theme::muted_text() })
        .when(on, |d| d.bg(theme::accent()))
        .flex()
        .items_center()
        .justify_center()
        .text_size(px(9.0))
        .text_color(theme::editor_bg())
        .when(on, |d| d.child("✓"))
}

/// Depth along the run (a filled profile, scaled to its top percentile) with a tick for
/// each variant.
fn paint_strip(
    bounds: Bounds<Pixels>,
    coverage: &[u32],
    len: usize,
    ticks: &[(usize, usize, gpui::Hsla)],
    selected: Option<(usize, usize)>,
    window: &mut Window,
) {
    let (x0, y0) = (f32::from(bounds.origin.x), f32::from(bounds.origin.y));
    let (w, h) = (f32::from(bounds.size.width), f32::from(bounds.size.height));
    window.paint_quad(fill(bounds, theme::app_bg()).corner_radii(px(3.0)));
    if len == 0 || w < 2.0 {
        return;
    }
    let cols = w as usize;
    let mut bins = vec![0u32; cols];
    if !coverage.is_empty() {
        for (c, bin) in bins.iter_mut().enumerate() {
            let a = c * coverage.len() / cols;
            let b = ((c + 1) * coverage.len() / cols).max(a + 1).min(coverage.len());
            // The lowest depth in the bin: a dip never hides between pixels.
            *bin = coverage[a..b].iter().copied().min().unwrap_or(0);
        }
    }
    let mut sorted = bins.clone();
    sorted.sort_unstable();
    let top = sorted[(sorted.len() * 98 / 100).min(sorted.len() - 1)].max(1) as f32;
    let bar = theme::muted_text().opacity(0.35);
    let plot_h = h - 10.0;
    for (c, &d) in bins.iter().enumerate() {
        let v = (d as f32 / top).min(1.0);
        if d == 0 {
            let r = Bounds::new(point(px(x0 + c as f32), px(y0 + h - 10.0)), size(px(1.0), px(2.0)));
            window.paint_quad(fill(r, theme::error().opacity(0.6)));
            continue;
        }
        let bh = (v * plot_h).max(1.0);
        let r = Bounds::new(point(px(x0 + c as f32), px(y0 + h - 8.0 - bh)), size(px(1.0), px(bh)));
        window.paint_quad(fill(r, bar));
    }
    let x_of = |p: usize| x0 + p as f32 / len as f32 * w;
    for &(a, b, c) in ticks {
        let (xa, xb) = (x_of(a), x_of(b.max(a + 1)));
        let r = Bounds::new(point(px(xa), px(y0 + h - 7.0)), size(px((xb - xa).max(2.0)), px(7.0)));
        window.paint_quad(fill(r, c));
    }
    if let Some((a, b)) = selected {
        let (xa, xb) = (x_of(a), x_of(b.max(a + 1)));
        let r = Bounds::new(point(px(xa - 1.0), px(y0)), size(px((xb - xa).max(2.0) + 2.0), px(h)));
        window.paint_quad(fill(r, theme::cursor().opacity(0.35)));
    }
}

/// A calling threshold the pane lets the user change.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Knob {
    Depth,
    CallAf,
    MixedAf,
    MinQual,
    MixedPeak,
}

impl Knob {
    fn label(self) -> &'static str {
        match self {
            Knob::Depth => "depth ≥",
            Knob::CallAf => "mutation at ≥",
            Knob::MixedAf => "mixed at ≥",
            Knob::MinQual => "base quality ≥",
            Knob::MixedPeak => "mixed peak ≥",
        }
    }

    fn value(self, p: &seq::call::CallParams) -> String {
        let pct = |f: f32| format!("{:.0}%", f * 100.0);
        match self {
            Knob::Depth => format!("{}×", p.min_depth),
            Knob::CallAf => pct(p.call_af),
            Knob::MixedAf => pct(p.mixed_af),
            Knob::MinQual => p.min_qual.to_string(),
            Knob::MixedPeak => pct(p.mixed_peak),
        }
    }

    fn step(self, p: &mut seq::call::CallParams, up: bool) {
        // Fractions move in 5% steps, kept in order: mixed < mutation.
        let frac = |v: f32, lo: f32, hi: f32| ((v * 20.0).round() + if up { 1.0 } else { -1.0 }).clamp(lo * 20.0, hi * 20.0) / 20.0;
        match self {
            Knob::Depth => {
                const DEPTHS: [u32; 10] = [1, 2, 3, 5, 10, 15, 20, 30, 50, 100];
                let i = DEPTHS.iter().position(|&d| d >= p.min_depth).unwrap_or(DEPTHS.len() - 1);
                let i = if up { (i + 1).min(DEPTHS.len() - 1) } else { i.saturating_sub(1) };
                p.min_depth = DEPTHS[i];
            }
            Knob::CallAf => p.call_af = frac(p.call_af, p.mixed_af + 0.05, 1.0),
            Knob::MixedAf => p.mixed_af = frac(p.mixed_af, 0.05, p.call_af - 0.05),
            Knob::MinQual => p.min_qual = if up { (p.min_qual + 5).min(40) } else { p.min_qual.saturating_sub(5) },
            Knob::MixedPeak => p.mixed_peak = frac(p.mixed_peak, 0.1, 0.9),
        }
    }
}

/// "3 changes", "1 change".
fn plural_n(n: usize, what: &str) -> String {
    format!("{} {what}{}", thousands(n), plural(n))
}
