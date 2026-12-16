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
//! against the open documents ([`tools`]) and sends the answer back.

pub mod tools;

use std::io::{BufRead, BufReader, Write};
use std::os::unix::net::{UnixListener, UnixStream};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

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
user's name and the model you give; changes are not saved to disk until the user saves.";

/// A tool call for the UI thread to run.
pub struct Call {
    pub tool: String,
    pub args: Value,
    /// The answer: the text for the agent, or an error to show it.
    pub reply: std::sync::mpsc::Sender<Result<String, String>>,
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
        let _ = std::os::unix::fs::symlink(exe, bin.join("edict"));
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
    let Ok(mut out) = stream.try_clone() else { return };
    for line in BufReader::new(stream).lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() {
            continue;
        }
        let reply = match serde_json::from_str::<Value>(&line) {
            Ok(msg) => handle(&msg, &calls),
            Err(e) => Some(error(Value::Null, -32700, &format!("Parse error: {e}"))),
        };
        if let Some(reply) = reply {
            let mut text = reply.to_string();
            text.push('\n');
            if out.write_all(text.as_bytes()).and_then(|_| out.flush()).is_err() {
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

#[cfg(test)]
mod tests {
    use super::*;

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
