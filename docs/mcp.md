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
