# Plugins

Edict doesn't install any plugins by itself. Each one is a standalone folder that you
copy (or symlink) into `~/.config/edict/plugins/`, then click
**Settings → Plugins → Rescan**.

This folder holds:

| Path | What |
|---|---|
| [`esmfold2/`](esmfold2/plugin.py) | Protein structure prediction with ESMFold2. See [docs/esmfold2.md](../docs/esmfold2.md). |
| [`plannotate/`](plannotate/plugin.py) | Automatic annotation of engineered DNA with pLannotate. Runs locally from the app's nix flake or a conda environment. See [docs/plannotate.md](../docs/plannotate.md). |
| [`terminatornet/`](terminatornet/plugin.py) | Intrinsic transcription terminators in bacterial DNA with TerminatorNet. Runs locally from the app's nix flake, or uv with a clone of TerminatorNet. See [docs/terminatornet.md](../docs/terminatornet.md). |
| [`edict.py`](edict.py) | The helper module the app gives every plugin run (`import edict`). Part of the app, not a plugin: don't copy it. |

To write a plugin, see [docs/plugins.md](../docs/plugins.md).
