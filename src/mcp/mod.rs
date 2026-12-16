//! An MCP server for coding agents run in Edict's terminal.
//!
//! Edict listens on a Unix socket of its own (one per running app, in a folder only
//! the user can open) and tells shells started in its Terminal tool where it is, in
//! `EDICT_MCP_SOCKET`. Agents start MCP servers as commands speaking JSON-RPC on
//! stdio, so `edict mcp` is that command: it only carries bytes between its stdio and
//! the socket. Run anywhere else, the variable is missing and it says so and exits,
//! which is what keeps the server to Edict's terminal even when the agent's config
//! naming it is user-wide.
//!
//! Each connection is read on a thread of its own. The handshake and the tool list are
//! answered there; a tool call is handed to the UI thread ([`Call`]), which runs it
//! against the open documents ([`tools`]) and sends the answer back, at once or once
//! a plugin has run or the user has decided ([`approval`]). Each call waits on a
//! thread of its own, so one waiting on the user holds up no other.
//!
//! What a call may do is the user's choice, per tool and per plugin
//! ([`permissions`]).

pub mod approval;
pub mod permissions;
pub mod tools;

use std::io::{BufRead, BufReader, Write};
use std::os::unix::net::{UnixListener, UnixStream};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

use serde_json::{json, Value};

/// Where a shell in the Terminal tool finds the socket.
pub const SOCKET_ENV: &str = "EDICT_MCP_SOCKET";

/// Protocol revisions this server speaks, newest first. The client's is echoed back
/// when it is one of them; otherwise the newest is offered.
const PROTOCOLS: &[&str] = &["2025-06-18", "2025-03-26", "2024-11-05"];

const INSTRUCTIONS: &str = "Edict is the DNA sequence editor this terminal runs in. These tools read and \
change the sequence files open in it. Positions are 1-based and ranges include both ends, as in GenBank: \
bases 1..10 are the first ten. On a circular sequence a range whose start is past its end runs through \
the origin. A document is named by its path (as list_documents gives it), and defaults to the file in \
the front tab. Every change is one undo step in Edict and is recorded in the file's history under the \
user's name and the model you give; changes are not saved to disk until the user saves. The user decides \
what you may do, per tool and per plugin: a call may be refused, may only say what it would have done \
(read only), may wait while the user approves or declines it in Edict, or may go straight through. A call \
that waits on the user, a plugin run or a BLAST search at NCBI can take minutes; that is expected.";

/// Where a call's answer goes: the text for the agent, or an error to show it.
pub type Reply = std::sync::mpsc::Sender<Result<String, String>>;

/// A tool call for the UI thread to run.
pub struct Call {
    pub tool: String,
    pub args: Value,
    pub reply: Reply,
}

struct Server {
    dir: PathBuf,
    socket: PathBuf,
}

static SERVER: OnceLock<Server> = OnceLock::new();

/// Start listening, once per process. The calls come out of the receiver; `None` if
/// the socket could not be made (the app runs on without the server).
pub fn start() -> Option<async_channel::Receiver<Call>> {
    if SERVER.get().is_some() {
        return None;
    }
    let (dir, listener) = match listen() {
        Ok(v) => v,
        Err(e) => {
            eprintln!("edict: MCP server not started: {e:#}");
            return None;
        }
    };
    let socket = dir.join("mcp.sock");
    let _ = SERVER.set(Server { dir, socket });
    let (tx, rx) = async_channel::unbounded();
    std::thread::Builder::new()
        .name("mcp-accept".into())
        .spawn(move || {
            for stream in listener.incoming() {
                let Ok(stream) = stream else { continue };
                let tx = tx.clone();
                let _ = std::thread::Builder::new().name("mcp-conn".into()).spawn(move || serve(stream, tx));
            }
        })
        .ok()?;
    Some(rx)
}

/// Whether the server is listening.
pub fn running() -> bool {
    SERVER.get().is_some()
}

/// Remove the socket's folder: on quitting, so no stale socket is left behind.
pub fn stop() {
    if let Some(s) = SERVER.get() {
        let _ = std::fs::remove_dir_all(&s.dir);
    }
}

/// Make this process's folder (`<runtime dir>/edict/<pid>`), with the socket in it
/// and a `bin` folder holding an `edict` link to this executable, so `edict mcp`
/// works from the terminal even when Edict is not installed on PATH. Folders left by
/// processes that are gone are cleared away first.
fn listen() -> anyhow::Result<(PathBuf, UnixListener)> {
    use std::os::unix::fs::{DirBuilderExt, PermissionsExt};
    let base = std::env::var_os("XDG_RUNTIME_DIR")
        .map(PathBuf::from)
        .filter(|p| p.is_dir())
        .unwrap_or_else(|| std::env::temp_dir().join(format!("edict-{}", unsafe { libc::getuid() })))
        .join("edict");
    std::fs::DirBuilder::new().recursive(true).mode(0o700).create(&base)?;
    // Only the user may reach the sockets inside, whatever the umask made it.
    std::fs::set_permissions(&base, std::fs::Permissions::from_mode(0o700))?;
    clear_stale(&base);
    let dir = base.join(std::process::id().to_string());
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::DirBuilder::new().mode(0o700).create(&dir)?;
    let bin = dir.join("bin");
    std::fs::create_dir(&bin)?;
    if let Ok(exe) = std::env::current_exe() {
        let _ = std::os::unix::fs::symlink(&exe, bin.join("edict"));
        // Run under an agent's name, the app hands over to the real agent with the
        // server added ([`agent_shim`]).
        for agent in AGENTS {
            let _ = std::os::unix::fs::symlink(&exe, bin.join(agent));
        }
    }
    let listener = UnixListener::bind(dir.join("mcp.sock"))?;
    Ok((dir, listener))
}

fn clear_stale(base: &Path) {
    let Ok(entries) = std::fs::read_dir(base) else { return };
    for e in entries.flatten() {
        let Some(pid) = e.file_name().to_str().and_then(|n| n.parse::<i32>().ok()) else { continue };
        // Signal 0 checks the process is there without touching it.
        let alive = unsafe { libc::kill(pid, 0) } == 0 || std::io::Error::last_os_error().raw_os_error() == Some(libc::EPERM);
        if !alive {
            let _ = std::fs::remove_dir_all(e.path());
        }
    }
}

/// What a shell in the Terminal tool needs to reach the server: the socket, and
/// `edict` on its PATH.
pub fn terminal_env(cmd: &mut portable_pty::CommandBuilder) {
    let Some(s) = SERVER.get() else { return };
    cmd.env(SOCKET_ENV, &s.socket);
    let mut path = vec![s.dir.join("bin")];
    if let Some(p) = std::env::var_os("PATH") {
        path.extend(std::env::split_paths(&p));
    }
    if let Ok(joined) = std::env::join_paths(path) {
        cmd.env("PATH", joined);
    }
}

// ----- the connection --------------------------------------------------------------

/// Answer one client's requests until it hangs up.
fn serve(stream: UnixStream, calls: async_channel::Sender<Call>) {
    let Ok(out) = stream.try_clone() else { return };
    let out = Arc::new(Mutex::new(out));
    let send = |out: &Mutex<UnixStream>, reply: Value| {
        let mut text = reply.to_string();
        text.push('\n');
        let mut out = out.lock().unwrap_or_else(|e| e.into_inner());
        out.write_all(text.as_bytes()).and_then(|_| out.flush()).is_ok()
    };
    for line in BufReader::new(stream).lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() {
            continue;
        }
        let msg = match serde_json::from_str::<Value>(&line) {
            Ok(msg) => msg,
            Err(e) => {
                if !send(&out, error(Value::Null, -32700, &format!("Parse error: {e}"))) {
                    break;
                }
                continue;
            }
        };
        // A tool call may wait on a plugin or on the user: answer it on its own thread.
        if msg.get("method").and_then(Value::as_str) == Some("tools/call") {
            let (out, calls) = (out.clone(), calls.clone());
            let spawned = std::thread::Builder::new().name("mcp-call".into()).spawn(move || {
                if let Some(reply) = handle(&msg, &calls) {
                    send(&out, reply);
                }
            });
            if spawned.is_err() {
                break;
            }
            continue;
        }
        if let Some(reply) = handle(&msg, &calls) {
            if !send(&out, reply) {
                break;
            }
        }
    }
}

/// The answer to one message, or `None` for a notification.
fn handle(msg: &Value, calls: &async_channel::Sender<Call>) -> Option<Value> {
    let id = msg.get("id").cloned()?;
    let method = msg.get("method").and_then(Value::as_str).unwrap_or_default();
    let params = msg.get("params").cloned().unwrap_or(Value::Null);
    Some(match method {
        "initialize" => {
            let asked = params.get("protocolVersion").and_then(Value::as_str);
            let version = asked.filter(|v| PROTOCOLS.contains(v)).unwrap_or(PROTOCOLS[0]);
            ok(
                id,
                json!({
                    "protocolVersion": version,
                    "capabilities": { "tools": {} },
                    "serverInfo": { "name": "edict", "version": env!("CARGO_PKG_VERSION") },
                    "instructions": INSTRUCTIONS,
                }),
            )
        }
        "ping" => ok(id, json!({})),
        "tools/list" => ok(id, json!({ "tools": tools::list() })),
        "tools/call" => {
            let tool = params.get("name").and_then(Value::as_str).unwrap_or_default().to_string();
            let args = params.get("arguments").cloned().unwrap_or_else(|| json!({}));
            let (tx, rx) = std::sync::mpsc::channel();
            let result = if calls.send_blocking(Call { tool, args, reply: tx }).is_err() {
                Err("Edict is closing".to_string())
            } else {
                rx.recv().unwrap_or_else(|_| Err("Edict is closing".to_string()))
            };
            let (text, is_error) = match result {
                Ok(t) => (t, false),
                Err(e) => (e, true),
            };
            ok(id, json!({ "content": [{ "type": "text", "text": text }], "isError": is_error }))
        }
        _ => error(id, -32601, &format!("Method not found: {method}")),
    })
}

fn ok(id: Value, result: Value) -> Value {
    json!({ "jsonrpc": "2.0", "id": id, "result": result })
}

fn error(id: Value, code: i32, message: &str) -> Value {
    json!({ "jsonrpc": "2.0", "id": id, "error": { "code": code, "message": message } })
}

// ----- `edict mcp` -----------------------------------------------------------------

/// `edict mcp`: carry the agent's stdio to the socket of the Edict whose terminal it
/// runs in. Returns the exit code.
pub fn bridge() -> i32 {
    let Some(path) = std::env::var_os(SOCKET_ENV) else {
        eprintln!("edict mcp: not running in an Edict terminal ({SOCKET_ENV} is not set)");
        return 1;
    };
    let stream = match UnixStream::connect(&path) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("edict mcp: cannot reach Edict at {}: {e}", Path::new(&path).display());
            return 1;
        }
    };
    let Ok(mut from_edict) = stream.try_clone() else { return 1 };
    // Edict going away ends the session, even while stdin is still open.
    let _ = std::thread::spawn(move || {
        let _ = std::io::copy(&mut from_edict, &mut std::io::stdout().lock());
        std::process::exit(0);
    });
    let mut to_edict = &stream;
    let _ = std::io::copy(&mut std::io::stdin().lock(), &mut to_edict);
    let _ = stream.shutdown(std::net::Shutdown::Write);
    // Let the last answers through before exiting.
    std::thread::park();
    0
}

// ----- agents in Edict's terminal --------------------------------------------------

/// The agents whose commands the terminal's PATH folder stands in for.
pub const AGENTS: &[&str] = &["claude", "opencode"];

/// Run under an agent's name (a link in the terminal's PATH folder): start the real
/// agent with Edict's server added, so it is there in Edict's terminal with nothing
/// to configure. Claude Code takes it as `--mcp-config`; opencode as
/// `OPENCODE_CONFIG_CONTENT`, with a private server (`--standalone`) so that the
/// server starting `edict mcp` is one started here. Only replaces this process;
/// returns an exit code only when that fails.
pub fn agent_shim(name: &str) -> i32 {
    use std::os::unix::process::CommandExt;
    let Some(real) = find_program(name) else {
        eprintln!("{name}: not installed (Edict found no other {name} on PATH)");
        return 127;
    };
    let mut args: Vec<std::ffi::OsString> = std::env::args_os().skip(1).collect();
    let mut cmd = std::process::Command::new(&real);
    if std::env::var_os(SOCKET_ENV).is_some() {
        match name {
            "claude" => {
                if let Some(config) = claude_config() {
                    add_mcp_config(&mut args, config);
                }
            }
            "opencode" => {
                let existing = std::env::var("OPENCODE_CONFIG_CONTENT").ok();
                if let Some(config) = opencode_config(existing.as_deref()) {
                    cmd.env("OPENCODE_CONFIG_CONTENT", config);
                    add_standalone(&mut args);
                }
            }
            _ => {}
        }
    }
    let err = cmd.args(&args).exec();
    eprintln!("{name}: could not start {}: {err}", real.display());
    126
}

/// opencode's config with Edict's server added: to `existing` (the user's own
/// `OPENCODE_CONFIG_CONTENT`), or alone. `None` leaves an existing one this can't
/// read as JSON alone.
fn opencode_config(existing: Option<&str>) -> Option<String> {
    let exe = std::env::current_exe().ok()?;
    let mut config = match existing.map(str::trim).filter(|s| !s.is_empty()) {
        Some(text) => serde_json::from_str::<Value>(text).ok().filter(Value::is_object)?,
        None => json!({}),
    };
    let server = json!({ "type": "local", "command": [exe, "mcp"] });
    let mcp = config.as_object_mut()?.entry("mcp").or_insert_with(|| json!({}));
    if !mcp.is_object() {
        *mcp = json!({});
    }
    let servers = mcp.as_object_mut()?.entry("servers").or_insert_with(|| json!({}));
    if !servers.is_object() {
        *servers = json!({});
    }
    servers.as_object_mut()?.insert("edict".into(), server);
    Some(config.to_string())
}

/// Have opencode run its own server rather than the shared background one, for the
/// commands that start a session: the interface (no subcommand, or a folder) and
/// `run`. Its other subcommands are left alone, as is a server chosen already.
fn add_standalone(args: &mut Vec<std::ffi::OsString>) {
    if args.iter().any(|a| a == "--standalone" || a == "--server" || a.to_str().is_some_and(|a| a.starts_with("--server="))) {
        return;
    }
    match args.first().and_then(|a| a.to_str()) {
        Some("run") => args.insert(1, "--standalone".into()),
        None => args.push("--standalone".into()),
        Some(a) if a.starts_with('-') || Path::new(a).is_dir() => args.push("--standalone".into()),
        Some(_) => {}
    }
}

/// The `--mcp-config` naming this app's `edict mcp`, by its full path so the agent's
/// own PATH doesn't matter.
fn claude_config() -> Option<String> {
    let exe = std::env::current_exe().ok()?;
    Some(json!({ "mcpServers": { "edict": { "command": exe, "args": ["mcp"] } } }).to_string())
}

/// Add `--mcp-config <config>` to Claude Code's arguments, unless they start with a
/// subcommand (`claude mcp list`, `claude update`, ...), which take no such flag. A
/// subcommand is a single bare word; a prompt given on the command line has spaces.
/// The flag takes several values, so it goes last (before a `--`), where nothing
/// after it can be taken for one of them.
fn add_mcp_config(args: &mut Vec<std::ffi::OsString>, config: String) {
    let subcommand = args.first().and_then(|a| a.to_str()).is_some_and(|a| !a.starts_with('-') && !a.contains(char::is_whitespace));
    if subcommand {
        return;
    }
    let at = args.iter().position(|a| a == "--").unwrap_or(args.len());
    args.splice(at..at, ["--mcp-config".into(), config.into()]);
}

/// The first `name` on PATH that is not this executable (the link to it that put
/// this process there).
fn find_program(name: &str) -> Option<PathBuf> {
    use std::os::unix::fs::PermissionsExt;
    let me = std::env::current_exe().ok().and_then(|p| p.canonicalize().ok());
    std::env::split_paths(&std::env::var_os("PATH")?)
        .map(|dir| dir.join(name))
        .filter(|p| p.metadata().is_ok_and(|m| m.is_file() && m.permissions().mode() & 0o111 != 0))
        .find(|p| p.canonicalize().ok() != me)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn claude_gets_the_server_except_for_a_subcommand() {
        let run = |args: &[&str]| {
            let mut v: Vec<std::ffi::OsString> = args.iter().map(Into::into).collect();
            add_mcp_config(&mut v, "CFG".into());
            v.into_iter().map(|a| a.into_string().unwrap()).collect::<Vec<_>>()
        };
        assert_eq!(run(&[]), ["--mcp-config", "CFG"]);
        assert_eq!(run(&["-p", "fix it"]), ["-p", "fix it", "--mcp-config", "CFG"]);
        assert_eq!(run(&["fix the primer"]), ["fix the primer", "--mcp-config", "CFG"]);
        assert_eq!(run(&["-c", "--", "x"]), ["-c", "--mcp-config", "CFG", "--", "x"]);
        assert_eq!(run(&["mcp", "list"]), ["mcp", "list"]);
        assert_eq!(run(&["update"]), ["update"]);
    }

    #[test]
    fn opencode_gets_a_private_server_for_sessions_only() {
        let run = |args: &[&str]| {
            let mut v: Vec<std::ffi::OsString> = args.iter().map(Into::into).collect();
            add_standalone(&mut v);
            v.into_iter().map(|a| a.into_string().unwrap()).collect::<Vec<_>>()
        };
        assert_eq!(run(&[]), ["--standalone"]);
        assert_eq!(run(&["-c"]), ["-c", "--standalone"]);
        assert_eq!(run(&["."]), [".", "--standalone"]);
        assert_eq!(run(&["run", "fix it"]), ["run", "--standalone", "fix it"]);
        assert_eq!(run(&["mcp", "list"]), ["mcp", "list"]);
        assert_eq!(run(&["--server", "http://x"]), ["--server", "http://x"]);
        assert_eq!(run(&["--standalone"]), ["--standalone"]);
    }

    #[test]
    fn opencode_config_keeps_the_users_own() {
        let added = |c: Option<&str>| opencode_config(c).map(|s| serde_json::from_str::<Value>(&s).unwrap());
        let alone = added(None).unwrap();
        assert_eq!(alone["mcp"]["servers"]["edict"]["command"][1], "mcp");
        let theirs = added(Some(r#"{"model":"x","mcp":{"servers":{"other":{"type":"local"}}}}"#)).unwrap();
        assert_eq!(theirs["model"], "x");
        assert!(theirs["mcp"]["servers"]["other"].is_object());
        assert!(theirs["mcp"]["servers"]["edict"].is_object());
        assert!(added(Some("// a comment\n{}")).is_none());
    }

    #[test]
    fn handshake_echoes_a_known_protocol_and_lists_tools() {
        let (tx, _rx) = async_channel::unbounded();
        let init = json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26"}});
        let r = handle(&init, &tx).unwrap();
        assert_eq!(r["result"]["protocolVersion"], "2025-03-26");
        assert_eq!(r["result"]["serverInfo"]["name"], "edict");
        let unknown = json!({"jsonrpc":"2.0","id":2,"method":"initialize","params":{"protocolVersion":"1999-01-01"}});
        assert_eq!(handle(&unknown, &tx).unwrap()["result"]["protocolVersion"], PROTOCOLS[0]);
        let notification = json!({"jsonrpc":"2.0","method":"notifications/initialized"});
        assert!(handle(&notification, &tx).is_none());
        let list = handle(&json!({"jsonrpc":"2.0","id":3,"method":"tools/list"}), &tx).unwrap();
        assert!(list["result"]["tools"].as_array().unwrap().iter().any(|t| t["name"] == "insert_bases"));
        let missing = handle(&json!({"jsonrpc":"2.0","id":4,"method":"nope"}), &tx).unwrap();
        assert_eq!(missing["error"]["code"], -32601);
    }
}
