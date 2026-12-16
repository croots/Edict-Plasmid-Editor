//! Tool views: tabs that are not a single DNA file (a cloning reaction, a terminal).
//!
//! A cloning reaction takes several sequences and gives several more, so it has no
//! one document to hang off. A tool therefore opens as its own tab, with its own pane
//! group, shows what it has made in windows of its own, and reaches the rest of the
//! app by queueing new documents ([`crate::workspace::queue_new_document`]).

pub mod golden_gate;

use std::path::Path;
use std::sync::Arc;

use gpui::{AnyElement, App, AppContext as _, Entity, IntoElement, SharedString};

use crate::plugins::{self, Plugin};
use crate::terminal::TerminalView;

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
    }, ToolEntry {
        id: "terminal".into(),
        title: "Terminal".into(),
        description: "A shell in the workspace folder".into(),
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
    Terminal(Entity<TerminalView>),
}

impl ToolPane {
    /// The pane header's title; a terminal's follows the shell's.
    pub fn title(&self, cx: &App) -> SharedString {
        match self {
            ToolPane::GoldenGate(_) => "GOLDEN GATE".into(),
            ToolPane::Terminal(t) => match t.read(cx).title() {
                "" => "TERMINAL".into(),
                title => format!("TERMINAL · {title}").into(),
            },
        }
    }

    /// The tab's title, which is longer than the pane header's.
    pub fn tab_title(&self) -> SharedString {
        match self {
            ToolPane::GoldenGate(_) => "Golden Gate".into(),
            ToolPane::Terminal(_) => "Terminal".into(),
        }
    }

    pub fn element(&self) -> AnyElement {
        match self {
            ToolPane::GoldenGate(v) => v.clone().into_any_element(),
            ToolPane::Terminal(t) => t.clone().into_any_element(),
        }
    }
}

/// Whether opening the tool again focuses the tab already open rather than adding
/// another. Terminals are independent shells, so each open gets a new one.
pub fn single_instance(id: &str) -> bool {
    id != "terminal"
}

/// Open a tool by id, or `None` if there is no such tool (or it cannot run yet).
/// `cwd` is the workspace folder, where a terminal's shell starts.
pub fn open(id: &str, cwd: &Path, cx: &mut App) -> Option<ToolPane> {
    match id {
        "golden-gate" => Some(ToolPane::GoldenGate(cx.new(golden_gate::GoldenGateView::new))),
        "terminal" => {
            let cwd = Some(cwd.to_path_buf())
                .filter(|p| p.is_dir())
                .or_else(|| std::env::current_dir().ok())
                .unwrap_or_default();
            Some(ToolPane::Terminal(cx.new(|cx| TerminalView::new(cwd, cx))))
        }
        _ => None,
    }
}
