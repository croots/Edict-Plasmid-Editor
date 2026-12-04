//! The Sequence Info pane: the sequence's topology and lock, above its change history.

use gpui::{div, prelude::*, px, Context, Div, Entity, Stateful, Subscription, Window};

use crate::editor::{thousands, SeqEditor};
use crate::history::HistoryView;
use crate::model::Format;
use crate::theme;

pub struct SequenceInfoView {
    editor: Entity<SeqEditor>,
    history: Entity<HistoryView>,
    _observe: Subscription,
}

impl SequenceInfoView {
    pub fn new(editor: Entity<SeqEditor>, cx: &mut Context<Self>) -> Self {
        let observe = cx.observe(&editor, |_, _, cx| cx.notify());
        let history = cx.new(|cx| HistoryView::new(editor.clone(), cx));
        Self { editor, history, _observe: observe }
    }
}

/// One side of a two-way toggle.
fn choice(id: &'static str, label: &'static str, selected: bool, enabled: bool) -> Stateful<Div> {
    div()
        .id(id)
        .px_2()
        .py(px(1.0))
        .rounded_sm()
        .when(selected, |d| d.bg(theme::active()).text_color(theme::accent()))
        .when(!selected, |d| d.text_color(theme::muted_text()))
        .when(!selected && enabled, |d| d.cursor_pointer().hover(|s| s.bg(theme::hover())))
        .when(!selected && !enabled, |d| d.opacity(0.5))
        .child(label)
}

fn toggle(a: Stateful<Div>, b: Stateful<Div>) -> Div {
    div().flex().flex_row().flex_shrink_0().gap(px(2.0)).p(px(1.0)).rounded_md().border_1().border_color(theme::border()).child(a).child(b)
}

fn row(label: &'static str, toggle: Div, note: Option<String>) -> Div {
    div()
        .flex()
        .flex_row()
        .items_center()
        .gap_2()
        .child(div().w(px(64.0)).flex_shrink_0().text_color(theme::muted_text()).child(label))
        .child(toggle)
        .child(div().flex_1().min_w_0().text_color(theme::muted_text()).children(note))
}

impl Render for SequenceInfoView {
    fn render(&mut self, _: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let doc = &self.editor.read(cx).doc;
        let (circular, locked, format) = (doc.circular, doc.locked, doc.format);

        let topology = |id, label, to: bool| {
            choice(id, label, circular == to, !locked).when(circular != to, |d| {
                d.on_click(cx.listener(move |this, _, _, cx| this.editor.update(cx, |ed, cx| ed.set_circular(to, cx))))
            })
        };
        let lock = |id, label, to: bool| {
            choice(id, label, locked == to, true).when(locked != to, |d| {
                d.on_click(cx.listener(move |this, _, _, cx| this.editor.update(cx, |ed, cx| ed.set_locked(to, cx))))
            })
        };
        let topology_note = (format == Format::Fasta).then(|| "FASTA files don't keep this".to_string());
        let lock_note = match (locked, format) {
            (true, Format::Native) => Some("Nothing can be edited until it is unlocked".to_string()),
            (true, f) => Some(format!("Nothing can be edited; {} files don't keep the lock", f.name())),
            (false, _) => None,
        };

        div()
            .flex()
            .flex_col()
            .size_full()
            .bg(theme::editor_bg())
            .text_color(theme::text())
            .child(
                div()
                    .flex()
                    .flex_col()
                    .gap_2()
                    .px_3()
                    .py_2()
                    .border_b_1()
                    .border_color(theme::border())
                    .text_xs()
                    .child(
                        div()
                            .flex()
                            .flex_row()
                            .gap_2()
                            .child(div().font_weight(gpui::FontWeight::SEMIBOLD).child(doc.name.clone()))
                            .child(div().text_color(theme::muted_text()).child(format!(
                                "{} bp · {} feature{} · {}",
                                thousands(doc.len()),
                                thousands(doc.features.len()),
                                if doc.features.len() == 1 { "" } else { "s" },
                                format.name()
                            ))),
                    )
                    .child(row(
                        "Topology",
                        toggle(topology("info-circular", "Circular", true), topology("info-linear", "Linear", false)),
                        topology_note,
                    ))
                    .child(row(
                        "Editing",
                        toggle(lock("info-unlocked", "Unlocked", false), lock("info-locked", "Locked", true)),
                        lock_note,
                    )),
            )
            .child(
                div().px_3().pt_2().pb_1().text_xs().font_weight(gpui::FontWeight::SEMIBOLD).text_color(theme::muted_text()).child("History"),
            )
            .child(div().flex_1().min_h_0().child(self.history.clone()))
    }
}
