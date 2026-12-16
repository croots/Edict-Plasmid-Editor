//! User settings, stored as plain `key = value` lines in
//! `$XDG_CONFIG_HOME/edict/settings.conf` (`~/.config/...` by default).

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use anyhow::{Context as _, Result};

use crate::theme::DEFAULT_THEME_ID;

#[derive(Clone, Debug, PartialEq)]
pub struct Settings {
    /// A `ThemeEntry::id`.
    pub theme: String,
    /// base16 scheme files, or folders of them, added in Settings.
    pub custom_theme_paths: Vec<PathBuf>,
    /// The name the edit history records changes under; the account's name if unset.
    pub author: Option<String>,
    /// Sent to NCBI with BLAST searches; their usage rules ask for a contact address.
    pub email: Option<String>,
    /// The BLAST dialog's last options, saved as `blast.<key> = value` lines.
    pub blast: BTreeMap<String, String>,
    /// Primer reaction conditions for melting temperatures, saved as
    /// `primer.<key> = value` lines (see `primers::Conditions`).
    pub primer: BTreeMap<String, String>,
    /// The Restriction pane's Favorites list, by enzyme name; None until first changed
    /// (the pane then offers a starter set).
    pub favorite_enzymes: Option<Vec<String>>,
    /// The Golden Gate tool's enzyme mix, by enzyme name; None until first changed
    /// (the tool then starts with BsaI).
    pub golden_gate_enzymes: Option<Vec<String>>,
    /// Per plugin (by id): its settings' last values, and `env` when the user chose
    /// the Python environment. Saved as `plugin.<id>.<key> = value` lines.
    pub plugins: BTreeMap<String, BTreeMap<String, String>>,
    /// What agents in the Terminal may do over MCP, by tool name or `plugin:<id>`:
    /// `deny`, `read`, `ask` or `write`. Saved as `mcp.<key> = value` lines; a tool not
    /// listed has its default (see `mcp::permissions`).
    pub mcp: BTreeMap<String, String>,
    /// The explorer's folder when Edict last had one open; launching without a
    /// folder argument reopens it.
    pub last_folder: Option<PathBuf>,
}

impl Default for Settings {
    fn default() -> Self {
        Self { theme: DEFAULT_THEME_ID.into(), custom_theme_paths: Vec::new(), author: None, email: None, blast: BTreeMap::new(), primer: BTreeMap::new(), favorite_enzymes: None, golden_gate_enzymes: None, plugins: BTreeMap::new(), mcp: BTreeMap::new(), last_folder: None }
    }
}

pub fn config_path() -> Option<PathBuf> {
    let base = std::env::var_os("XDG_CONFIG_HOME")
        .map(PathBuf::from)
        .filter(|p| p.is_absolute())
        .or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".config")))?;
    Some(base.join("edict").join("settings.conf"))
}

impl Settings {
    pub fn load() -> Self {
        config_path().and_then(|p| std::fs::read_to_string(p).ok()).map(|t| Self::parse(&t)).unwrap_or_default()
    }

    fn parse(text: &str) -> Self {
        let mut s = Self::default();
        for line in text.lines() {
            let line = line.trim();
            if line.starts_with('#') {
                continue;
            }
            let Some((key, value)) = line.split_once('=') else { continue };
            let value = value.trim();
            match key.trim() {
                "theme" if !value.is_empty() => s.theme = value.to_string(),
                "custom_theme" if !value.is_empty() => s.custom_theme_paths.push(PathBuf::from(value)),
                "author" if !value.is_empty() => s.author = Some(value.to_string()),
                "email" if !value.is_empty() => s.email = Some(value.to_string()),
                "last_folder" if !value.is_empty() => s.last_folder = Some(PathBuf::from(value)),
                "favorite_enzymes" => {
                    s.favorite_enzymes = Some(value.split(',').map(str::trim).filter(|v| !v.is_empty()).map(String::from).collect());
                }
                "golden_gate_enzymes" => {
                    s.golden_gate_enzymes = Some(value.split(',').map(str::trim).filter(|v| !v.is_empty()).map(String::from).collect());
                }
                k if k.starts_with("blast.") && k.len() > "blast.".len() => {
                    s.blast.insert(k["blast.".len()..].to_string(), value.to_string());
                }
                k if k.starts_with("primer.") && k.len() > "primer.".len() => {
                    s.primer.insert(k["primer.".len()..].to_string(), value.to_string());
                }
                k if k.starts_with("mcp.") && k.len() > "mcp.".len() => {
                    s.mcp.insert(k["mcp.".len()..].to_string(), value.to_string());
                }
                k if k.starts_with("plugin.") => {
                    if let Some((id, key)) = k["plugin.".len()..].split_once('.').filter(|(i, k)| !i.is_empty() && !k.is_empty()) {
                        s.plugins.entry(id.to_string()).or_default().insert(key.to_string(), value.to_string());
                    }
                }
                _ => {}
            }
        }
        s
    }

    fn serialize(&self) -> String {
        let mut out = String::from("# edict settings\n");
        out.push_str(&format!("theme = {}\n", self.theme));
        for p in &self.custom_theme_paths {
            out.push_str(&format!("custom_theme = {}\n", p.display()));
        }
        if let Some(a) = &self.author {
            out.push_str(&format!("author = {a}\n"));
        }
        if let Some(e) = &self.email {
            out.push_str(&format!("email = {e}\n"));
        }
        if let Some(p) = &self.last_folder {
            out.push_str(&format!("last_folder = {}\n", p.display()));
        }
        if let Some(f) = &self.favorite_enzymes {
            out.push_str(&format!("favorite_enzymes = {}\n", f.join(", ")));
        }
        if let Some(f) = &self.golden_gate_enzymes {
            out.push_str(&format!("golden_gate_enzymes = {}\n", f.join(", ")));
        }
        for (k, v) in &self.blast {
            out.push_str(&format!("blast.{k} = {}\n", v.replace('\n', " ")));
        }
        for (k, v) in &self.primer {
            out.push_str(&format!("primer.{k} = {}\n", v.replace('\n', " ")));
        }
        for (k, v) in &self.mcp {
            out.push_str(&format!("mcp.{k} = {v}\n"));
        }
        for (id, values) in &self.plugins {
            for (k, v) in values {
                out.push_str(&format!("plugin.{id}.{k} = {}\n", v.replace('\n', " ")));
            }
        }
        out
    }

    /// Who the edit history credits: the `author` setting, else the login name.
    pub fn effective_author(&self) -> Option<String> {
        self.author.clone().or_else(|| {
            ["USER", "USERNAME", "LOGNAME"].iter().find_map(|k| std::env::var(k).ok()).filter(|n| !n.trim().is_empty())
        })
    }

    pub fn save(&self) -> Result<()> {
        let path = config_path().context("no HOME or XDG_CONFIG_HOME to save settings in")?;
        write(&path, &self.serialize())
    }
}

thread_local! {
    static SHARED: RefCell<Settings> = RefCell::new(Settings::default());
}

/// The settings as the workspace last set them, for views that don't own them
/// (the BLAST dialog reads the email and its remembered options here).
pub fn shared() -> Settings {
    SHARED.with(|s| s.borrow().clone())
}

pub fn set_shared(settings: Settings) {
    SHARED.with(|s| *s.borrow_mut() = settings);
}

/// Change the shared settings and save them.
pub fn update_shared(f: impl FnOnce(&mut Settings)) -> Result<()> {
    let s = SHARED.with(|s| {
        let mut s = s.borrow_mut();
        f(&mut s);
        s.clone()
    });
    s.save()
}

fn write(path: &Path, text: &str) -> Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
    }
    crate::model::write_atomic(path, text.as_bytes())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trips() {
        let s = Settings {
            theme: "file:/home/me/themes/my theme.yaml".into(),
            custom_theme_paths: vec!["/home/me/themes".into(), "/tmp/one.yaml".into()],
            author: Some("Ada Lovelace".into()),
            email: Some("ada@example.org".into()),
            blast: [("program".to_string(), "blastx".to_string()), ("organism".to_string(), "Homo sapiens (taxid:9606)".to_string())].into(),
            primer: [("monovalent_mm".to_string(), "50".to_string()), ("oligo_nm".to_string(), "250".to_string())].into(),
            favorite_enzymes: Some(vec!["EcoRI".into(), "BsaI".into()]),
            golden_gate_enzymes: Some(vec!["BsaI".into(), "BsmBI".into()]),
            plugins: [(
                "esmfold2".to_string(),
                [("env".to_string(), "conda:esm".to_string()), ("chunk.size".to_string(), "64".to_string())].into(),
            )]
            .into(),
            mcp: [("insert_bases".to_string(), "write".to_string()), ("plugin:esmfold2".to_string(), "read".to_string())].into(),
            last_folder: Some("/home/me/cloning work".into()),
        };
        assert_eq!(Settings::parse(&s.serialize()), s);
    }

    #[test]
    fn empty_file_gives_defaults() {
        assert_eq!(Settings::parse(""), Settings::default());
    }
}
