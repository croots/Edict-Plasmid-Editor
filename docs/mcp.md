# Coding agents in the Terminal

Edict runs an [MCP](https://modelcontextprotocol.io) server that coding agents can use
to read and change the sequence files open in the app. It is only reachable from
Edict's own **Terminal** tool: an agent started there can see your open plasmids and
edit them, and the same agent started in any other terminal cannot.

This is a prototype. Claude Code and opencode are the two agents it has been set up for.

## Setting it up

Nothing to set up. In Edict's Terminal, `claude` and `opencode` start with Edict's
server already added. Neither config changes, and the same commands in another
terminal behave as they always do.

## How it works

- When Edict starts, it listens on a Unix socket in a folder only you can open:
  `$XDG_RUNTIME_DIR/edict/<pid>/mcp.sock`.
- Shells started in the Terminal tool get two changes to their environment:
  - `EDICT_MCP_SOCKET` names the socket.
  - A folder holding links to the running app, named `edict`, `claude` and
    `opencode`, goes first on `PATH`.
- An agent starts MCP servers as commands that talk over stdin and stdout. Here that
  command is `edict mcp`, which only relays messages between the agent and the socket.
  Run anywhere else, `EDICT_MCP_SOCKET` is missing, so it says so and exits.
- Run as `claude` or `opencode`, the app finds the real program further along `PATH`
  and replaces itself with it, adding the server on the way:
  - **Claude Code** gets `--mcp-config` with the server in it, added after your own
    arguments. A first argument that is a single word, like `mcp` or `update`, is
    taken for a subcommand and left alone. So `claude refactor` gets no server,
    though `claude "refactor this"` does.
  - **opencode** gets the server in `OPENCODE_CONFIG_CONTENT`, merged into any
    value you already set there. It also gets `--standalone` for the commands that
    start a session (no subcommand, a folder, or `run`). Without it, opencode talks
    to its shared background service, which may have been started outside Edict and
    so can't reach the socket. The background service would also give Edict's tools
    to sessions elsewhere. Other subcommands are left alone.
- Plugins don't get the socket variable.
- A shell alias or function that calls the agent by its full path skips the link, and
  so the server.

## Setting it up by hand

You only need this if the links don't suit you. Because `edict mcp` only connects
inside Edict, a config naming it can be user-wide: other terminals list it as a
server that failed to start.

- Claude Code: `claude mcp add --scope user edict -- edict mcp`
- opencode, in `~/.config/opencode/opencode.json`. Start it with `--standalone`,
  for the reason above.

  ```json
  { "mcp": { "servers": { "edict": { "type": "local", "command": ["edict", "mcp"] } } } }
  ```

Checked with opencode 2.3, end to end, and Claude Code 2.1, whose argument handling was checked but not a full session.

## Tools

Positions are 1-based and ranges include both ends, as in GenBank and Edict's own
labels. On a circular sequence, a range whose start is past its end runs through the
origin. A document is named by its path (relative to the workspace folder when it is
inside it) or its file name. If none is given, the tool uses the file in the front tab.

| Tool | What it does |
|---|---|
| `list_documents` | The open sequence files: path, length, topology, unsaved changes, locked, feature count, which is in front. |
| `open_document` | Open a file in a new tab, without bringing it to the front or taking focus from the terminal. |
| `get_sequence` | The bases, all or a range (at most 200,000 a call). |
| `list_features` | Features with their index, type, label, strand, segments and qualifiers, optionally only those overlapping a range. |
| `get_selection` | What you have selected, or where the cursor is. |
| `insert_bases` | Insert IUPAC bases at a position. |
| `delete_bases` | Delete a range, through the origin if need be. |
| `replace_bases` | Replace a range with other bases, as one change. |
| `add_feature` | Add a feature. A CDS gets its translation worked out. |
| `edit_feature` | Change a feature's type, label, strand, segments or qualifiers. |
| `remove_feature` | Remove a feature, keeping its bases. |
| `set_topology` | Make a sequence circular or linear. |
| `list_plugins` | The installed plugins: their actions, settings with defaults, and what the agent is allowed to do with each. |
| `run_plugin` | Run a plugin action on a region (start and end, or the whole sequence) or on a feature, with settings. It runs as a task, like one you start, and the call returns its results: features found, with where they would go and which are already there, or a structure's chains and confidence. |
| `blast` | BLAST the bases, all or a range, at NCBI, with program, database, organisms, E-value and hit limits. It runs as a BLAST task and returns the hits, best first: accession, title, organism, E-value, identity, and where each matches in the document. The full results stay in the task list. |

## Permissions

Settings → Agents sets what agents may do, tool by tool and plugin by plugin.
The levels:

| Level | What happens |
|---|---|
| Deny | The agent may not use it, and is told so. |
| Read only | The agent may try it and is told what would change, but nothing is applied. A plugin runs, and the agent sees its results, but nothing is added to the file. The results wait in the task list for you. |
| Ask run | For BLAST, which changes nothing but sends your bases to NCBI. The search's dialog comes up with the agent's options filled in, and nothing is sent until you press Run. Decline turns it down; Later leaves it waiting in the task list. Once it has run, the results go back to the agent. |
| Ask write | Each change waits for you. If a terminal tab is in front, a dialog comes up over it; otherwise the request goes into the task list, marked "Waiting for you", like a queued BLAST search. For a plugin, the run's own results dialog is where you decide: Add or Attach applies it, Dismiss turns it down. |
| Write | Applied straight away. |

Edits and plugins offer Deny, Read only, Ask write and Write, and default to Ask write.
BLAST offers Deny, Ask run and Allow, and defaults to Ask run. Reading tools are only
Allow or Deny, and default to Allow. The approval dialog has an "Always allow this"
link, which sets that tool to Write.

While a request waits for you, the agent's call waits too, so the agent pauses until
you decide (and, for BLAST, until NCBI answers). Its other calls are still answered.

The levels are saved in `settings.conf` as `mcp.<tool> = deny|read|askrun|ask|write`,
and for plugins `mcp.plugin:<id> = …`. Only levels that differ from the default are
written.

## What the agent's changes look like

Each change is one undo step, so Ctrl+Z takes it back. Changes follow the same rules as
yours: a locked document or a region a running task has locked refuses them, and the
agent is told why. The change is selected in the editor, and the status line says who
made it and what it was.

Every change-making tool requires a `model` argument, the name of the model making the
change. The file's history records the change as **User (Model)**, for example
`Ada (Claude Opus 5.5)`. User is the author name from Settings, or your account name.
Nothing is written to disk until you save, and the history is kept in `.edna` files
the same way as your own edits.
