//! Tool views: tabs that are not a single DNA file.
//!
//! A cloning reaction takes several sequences and gives several more, so it has no
//! one document to hang off. A tool therefore opens as its own tab, with its own
//! pane group, and reaches the rest of the app by queueing new documents
//! ([`crate::workspace::queue_new_document`]) and by asking for preview panes
//! ([`ToolEvent::Preview`]).

pub mod golden_gate;

use std::sync::Arc;

use gpui::{AnyElement, App, AppContext as _, Entity, IntoElement, SharedString};

use crate::model::Feature;
use crate::plugins::{self, Plugin};

/// Where a tool comes from.
#[derive(Clone, Debug, PartialEq)]
pub enum ToolSource {
    /// Built into the app.
    BuiltIn,
    /// A plugin's `on = "tool"` action. Listed so the user can see it is there;
    /// opening one waits on the runner.
    Plugin { plugin: String, problem: Option<String> },
}

/// A tool the Tools menu can offer.
#[derive(Clone, Debug)]
pub struct ToolEntry {
    pub id: String,
    pub title: String,
    pub description: String,
    pub source: ToolSource,
}

impl ToolEntry {
    /// Can it be opened yet?
    pub fn openable(&self) -> bool {
        matches!(self.source, ToolSource::BuiltIn)
    }
}

/// Every tool on offer: the built-in ones, then each plugin's.
pub fn available(cx: &App) -> Vec<ToolEntry> {
    let mut out = vec![ToolEntry {
        id: "golden-gate".into(),
        title: "Golden Gate Assembly".into(),
        description: "Digest parts with type IIS enzymes and ligate the sticky ends".into(),
        source: ToolSource::BuiltIn,
    }];
    for (plugin, action) in tool_actions(cx) {
        out.push(ToolEntry {
            id: format!("{}:{}", plugin.id(), action.id),
            title: action.label.clone(),
            description: action.description.clone().unwrap_or_default(),
            source: ToolSource::Plugin {
                plugin: plugin.manifest.name.clone(),
                problem: Some("Plugin tool views are not running yet".into()),
            },
        });
    }
    out
}

/// The plugin actions that ask for a tool view.
fn tool_actions(cx: &App) -> Vec<(Arc<Plugin>, plugins::manifest::Action)> {
    plugins::tool_actions(cx)
}

/// A tool as a pane shows it.
#[derive(Clone)]
pub enum ToolPane {
    GoldenGate(Entity<golden_gate::GoldenGateView>),
}

impl ToolPane {
    pub fn title(&self) -> SharedString {
        match self {
            ToolPane::GoldenGate(_) => "GOLDEN GATE".into(),
        }
    }

    /// The tab's title, which is longer than the pane header's.
    pub fn tab_title(&self) -> SharedString {
        match self {
            ToolPane::GoldenGate(_) => "Golden Gate".into(),
        }
    }

    pub fn element(&self) -> AnyElement {
        match self {
            ToolPane::GoldenGate(v) => v.clone().into_any_element(),
        }
    }
}

/// Open a tool by id, or `None` if there is no such tool (or it cannot run yet).
pub fn open(id: &str, cx: &mut App) -> Option<ToolPane> {
    match id {
        "golden-gate" => Some(ToolPane::GoldenGate(cx.new(golden_gate::GoldenGateView::new))),
        _ => None,
    }
}

/// What a tool asks the pane group around it for.
pub enum ToolEvent {
    /// Show this sequence in a preview pane beside the tool.
    Preview { title: SharedString, seq: Vec<u8>, features: Vec<Feature>, circular: bool },
}
