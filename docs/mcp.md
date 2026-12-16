# Coding agents in the Terminal

Edict runs an [MCP](https://modelcontextprotocol.io) server that coding agents can use
to read and change the sequence files open in the app. It is only reachable from
Edict's own **Terminal** tool: an agent started there can see your open plasmids and
edit them, and the same agent started in any other terminal cannot.

This is a prototype. Claude Code and opencode are the two agents it has been set up for.

## How it works

- When Edict starts, it listens on a Unix socket in a folder only you can open:
  `$XDG_RUNTIME_DIR/edict/<pid>/mcp.sock`.
- Shells started in the Terminal tool get two changes to their environment.
  `EDICT_MCP_SOCKET` names the socket, and a folder holding an `edict` link to the
  running app goes first on `PATH`, so `edict` works even when it isn't installed.
- An agent starts MCP servers as commands that talk over stdin and stdout. Here that
  command is `edict mcp`, which only relays messages between the agent and the socket.
  Run anywhere else, `EDICT_MCP_SOCKET` is missing, so it says so and exits.
- Plugins don't get the variable.

Because of that, the agent's config can name the server for every project. It only
connects inside Edict. Elsewhere the agent lists it as a server that failed to start.

## Setting up Claude Code

For every project:

```sh
claude mcp add --scope user edict -- edict mcp
```

Or for one project, in a `.mcp.json` at its root (Claude Code asks before it uses it):

```json
{ "mcpServers": { "edict": { "command": "edict", "args": ["mcp"] } } }
```

## Setting up opencode

In `~/.config/opencode/opencode.json`, or an `opencode.json` in the project:

```json
{
  "$schema": "https://opencode.ai/config.json",
  "mcp": {
    "edict": { "type": "local", "command": ["edict", "mcp"], "enabled": true }
  }
}
```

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
