//! What agents may do: a level for each MCP tool and each plugin, set in
//! Settings → Agents and kept in the settings file as `mcp.<key> = <level>`.
//!
//! - Deny: the tool is refused.
//! - Read only: it runs and the agent sees what it gives back, but nothing is
//!   applied. A change is described rather than made; a plugin runs and its results
//!   come back without being added to the file.
//! - Ask run: the user says whether it may start; what it gives back then goes to
//!   the agent. For a search, which changes nothing but sends the sequence out.
//! - Ask write: as Write, once the user says yes to the change.
//! - Write: applied straight away.
//!
//! A question pops up over the app while a terminal is the front tab, and waits in
//! the task list otherwise. Tools that only read have no change to hold back, so they
//! are only allowed or denied.

use crate::settings::Settings;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Permission {
    Deny,
    ReadOnly,
    AskRun,
    Ask,
    Write,
}

impl Permission {
    pub const ALL: [Permission; 5] = [Permission::Deny, Permission::ReadOnly, Permission::AskRun, Permission::Ask, Permission::Write];

    pub fn key(self) -> &'static str {
        match self {
            Permission::Deny => "deny",
            Permission::ReadOnly => "read",
            Permission::AskRun => "askrun",
            Permission::Ask => "ask",
            Permission::Write => "write",
        }
    }

    pub fn parse(s: &str) -> Option<Permission> {
        Permission::ALL.into_iter().find(|p| p.key() == s.trim())
    }

    pub fn label(self) -> &'static str {
        match self {
            Permission::Deny => "Deny",
            Permission::ReadOnly => "Read only",
            Permission::AskRun => "Ask run",
            Permission::Ask => "Ask write",
            Permission::Write => "Write",
        }
    }
}

/// What a tool does, which decides the levels it offers and its default.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Only reads: allowed (stored as Write) or denied.
    Read,
    /// Changes a document.
    Edit,
    /// Runs a plugin, which may add to a document.
    Plugin,
    /// Sends a sequence to an outside service and reads back what it finds, changing
    /// nothing: denied, asked before it runs, or allowed (stored as Write).
    Search,
}

impl Kind {
    pub fn default_permission(self) -> Permission {
        match self {
            Kind::Read => Permission::Write,
            Kind::Edit | Kind::Plugin => Permission::Ask,
            Kind::Search => Permission::AskRun,
        }
    }

    /// The levels Settings offers.
    pub fn choices(self) -> &'static [Permission] {
        match self {
            Kind::Read => &[Permission::Deny, Permission::Write],
            Kind::Edit | Kind::Plugin => &[Permission::Deny, Permission::ReadOnly, Permission::Ask, Permission::Write],
            Kind::Search => &[Permission::Deny, Permission::AskRun, Permission::Write],
        }
    }

    /// A level's name on this kind of tool: a tool that changes nothing is allowed,
    /// not "Write".
    pub fn label(self, p: Permission) -> &'static str {
        match (self, p) {
            (Kind::Read | Kind::Search, Permission::Write) => "Allow",
            (_, p) => p.label(),
        }
    }

    /// The nearest level this kind offers.
    fn fit(self, p: Permission) -> Permission {
        match (self, p) {
            (_, Permission::Deny) => Permission::Deny,
            (Kind::Read, _) => Permission::Write,
            (Kind::Search, Permission::ReadOnly | Permission::Write) => Permission::Write,
            (Kind::Search, _) => Permission::AskRun,
            (_, Permission::AskRun) => Permission::Ask,
            (_, p) => p,
        }
    }
}

/// The built-in tools, with what Settings says each does.
pub const TOOLS: &[(&str, Kind, &str)] = &[
    ("list_documents", Kind::Read, "List the open files"),
    ("open_document", Kind::Read, "Open a file in a new tab"),
    ("get_sequence", Kind::Read, "Read bases"),
    ("list_features", Kind::Read, "Read features"),
    ("get_selection", Kind::Read, "See your selection"),
    ("list_plugins", Kind::Read, "See the plugins and their settings"),
    ("insert_bases", Kind::Edit, "Insert bases"),
    ("delete_bases", Kind::Edit, "Delete bases"),
    ("replace_bases", Kind::Edit, "Replace bases"),
    ("add_feature", Kind::Edit, "Add features"),
    ("edit_feature", Kind::Edit, "Change features"),
    ("remove_feature", Kind::Edit, "Remove features"),
    ("set_topology", Kind::Edit, "Make a sequence circular or linear"),
    ("blast", Kind::Search, "BLAST a sequence at NCBI"),
];

pub fn kind_of(tool: &str) -> Option<Kind> {
    TOOLS.iter().find(|t| t.0 == tool).map(|t| t.1)
}

/// The settings key for a plugin's level.
pub fn plugin_key(id: &str) -> String {
    format!("plugin:{id}")
}

/// The level for `key` (a tool name, or [`plugin_key`]), or its kind's default.
pub fn get(settings: &Settings, key: &str, kind: Kind) -> Permission {
    match settings.mcp.get(key).and_then(|v| Permission::parse(v)) {
        Some(p) => kind.fit(p),
        None => kind.default_permission(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn levels_default_by_kind_and_fit_what_the_kind_offers() {
        let mut s = Settings::default();
        assert_eq!(get(&s, "get_sequence", Kind::Read), Permission::Write);
        assert_eq!(get(&s, "insert_bases", Kind::Edit), Permission::Ask);
        assert_eq!(get(&s, "plugin:x", Kind::Plugin), Permission::Ask);
        assert_eq!(get(&s, "blast", Kind::Search), Permission::AskRun);
        s.mcp.insert("get_sequence".into(), "ask".into());
        assert_eq!(get(&s, "get_sequence", Kind::Read), Permission::Write);
        s.mcp.insert("get_sequence".into(), "deny".into());
        assert_eq!(get(&s, "get_sequence", Kind::Read), Permission::Deny);
        s.mcp.insert("insert_bases".into(), "read".into());
        assert_eq!(get(&s, "insert_bases", Kind::Edit), Permission::ReadOnly);
        s.mcp.insert("insert_bases".into(), "askrun".into());
        assert_eq!(get(&s, "insert_bases", Kind::Edit), Permission::Ask);
        s.mcp.insert("insert_bases".into(), "nonsense".into());
        assert_eq!(get(&s, "insert_bases", Kind::Edit), Permission::Ask);
        s.mcp.insert("blast".into(), "ask".into());
        assert_eq!(get(&s, "blast", Kind::Search), Permission::AskRun);
        s.mcp.insert("blast".into(), "write".into());
        assert_eq!(get(&s, "blast", Kind::Search), Permission::Write);
        for k in [Kind::Read, Kind::Edit, Kind::Plugin, Kind::Search] {
            assert!(k.choices().contains(&k.default_permission()));
            for p in Permission::ALL {
                assert!(k.choices().contains(&k.fit(p)), "{k:?} {p:?}");
            }
        }
    }

    #[test]
    fn every_level_round_trips() {
        for p in Permission::ALL {
            assert_eq!(Permission::parse(p.key()), Some(p));
        }
    }
}
