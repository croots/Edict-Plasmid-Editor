mod about;
mod attach_dialog;
mod blast;
mod cloning;
mod editor;
mod enzyme_data;
mod enzymes;
mod ellipsis;
mod restriction;
mod feature_dialog;
mod files;
mod find;
mod genetic_code;
mod history;
mod hotkeys;
mod layout;
mod locks;
mod map;
mod map_layout;
mod mcp;
mod model;
mod notify;
mod panes;
mod edna;
mod plugins;
mod primer_view;
mod primers;
mod prompt;
mod sbol;
mod scrollbar;
mod seq;
mod sequence_info;
mod sequencing;
mod settings;
mod tasks;
mod snapgene;
mod table;
mod dssp;
mod structure;
mod structure_render;
mod structure_view;
mod terminal;
mod text_input;
mod theme;
mod tools;
mod workspace;
mod zoom;

use std::path::PathBuf;

use gpui::{px, size, App, AppContext, Application, Bounds, TitlebarOptions, WindowBounds, WindowOptions};

use workspace::Workspace;

fn main() {
    // Started through an agent's link in the Terminal's PATH folder (`claude`,
    // `opencode`): hand over to the agent, with the MCP server added. First, so
    // `claude mcp ...` reaches the agent.
    let argv0 = std::env::args_os().next().map(PathBuf::from);
    if let Some(agent) = argv0.as_deref().and_then(|p| p.file_name()).and_then(|n| n.to_str()).filter(|n| mcp::AGENTS.contains(n)) {
        std::process::exit(mcp::agent_shim(agent));
    }
    // `edict mcp`: the MCP server's stdio end, for agents in Edict's terminal.
    if std::env::args().nth(1).as_deref() == Some("mcp") {
        std::process::exit(mcp::bridge());
    }
    // Usage: edict [folder] [file-to-open]. Without a folder, reopen the last one.
    let mut args = std::env::args().skip(1);
    let root = args
        .next()
        .map(PathBuf::from)
        .or_else(|| settings::Settings::load().last_folder.filter(|p| p.is_dir()))
        .unwrap_or_else(|| std::env::current_dir().expect("current dir"));
    let root = root.canonicalize().unwrap_or(root);
    let initial = args.next().map(PathBuf::from);

    Application::new().run(move |cx: &mut App| {
        tasks::init(cx);
        plugins::init(cx);
        primers::init(cx);
        prompt::init(cx);
        workspace::bind_keys(cx);
        let bounds = Bounds::centered(None, size(px(1400.0), px(900.0)), cx);
        cx.open_window(
            WindowOptions {
                window_bounds: Some(WindowBounds::Windowed(bounds)),
                titlebar: Some(TitlebarOptions { title: Some("Edict".into()), ..Default::default() }),
                app_id: Some("edict".into()),
                ..Default::default()
            },
            |window, cx| {
                cx.new(|cx| {
                    let mut ws = Workspace::new(root.clone(), window, cx);
                    if let Some(path) = &initial {
                        ws.open(path, window, cx);
                    }
                    ws
                })
            },
        )
        .expect("open window");
        cx.on_window_closed(|cx| {
            if cx.windows().is_empty() {
                cx.quit();
            }
        })
        .detach();
        cx.activate(true);
    });
}
