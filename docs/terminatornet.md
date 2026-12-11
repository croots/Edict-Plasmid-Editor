# TerminatorNet (transcription terminators)

[TerminatorNet](https://github.com/btjaden/TerminatorNet) finds intrinsic
(rho-independent) transcription terminators in bacterial DNA: a GC-rich hairpin
followed by a U-tract. It scores each candidate hairpin with a small neural network
trained on known terminators. Edict runs it through a plugin, which you install
yourself. The app doesn't ship with any plugins.

## Installing the plugin

Copy the plugin's folder from this repository into your plugins folder, then click
**Settings → Plugins → Rescan**:

```sh
mkdir -p ~/.config/edict/plugins
cp -r plugins/terminatornet ~/.config/edict/plugins/
```

To follow changes in the repository instead of copying, symlink it:

```sh
ln -s "$PWD/plugins/terminatornet" ~/.config/edict/plugins/terminatornet
```

## Using it

Right-click the sequence → **Plugins → Find terminators with TerminatorNet…**. It
searches the selected bases as linear DNA, or the whole sequence when nothing is
selected. A whole circular sequence is searched as circular, so a terminator that
runs through the origin is found whole.

Each terminator is offered as a `terminator` feature on the strand it terminates,
covering the hairpin and the 8 bases of U-tract after it. The result card lists each
one's probability, the hairpin's free energy and its structure in dot-bracket. The
note and `/inference` qualifiers record that TerminatorNet predicted it. Terminators
already in the document (same bases and strand) are collapsed and not ticked.

Settings:

| Setting | Default | |
|---|---|---|
| Strands | Both | **Forward** finds only terminators for transcription left to right, as the TerminatorNet CLI does by default. |
| Minimum probability | 0.5 | TerminatorNet's own cut-off is 0.5. A higher one only removes calls. |
| Cores | 4 | Processes scanning at once. |

The scan is pure Python and takes about a second of CPU per kilobase per strand:
seconds for a plasmid, about 40 minutes for a 5 Mb genome on 4 cores.

## How it runs TerminatorNet

TerminatorNet is a folder of scripts, not a package, and its CLI reads FASTA and
prints a table. The plugin imports its feature code and model instead, and runs the
same scan as the CLI's `scan`: each 60-base window, the same score pre-filter, the
same 27 features and network, and the same merging of overlapping calls. On a
10 kb test sequence, its calls on both strands are identical to `terminatornet -s`.
Around that, the plugin:

- scans each run of plain A/C/G/T separately. The CLI deletes other letters, which
  joins bases that aren't neighbours and shifts every coordinate after them;
- repeats the start of a circular sequence after its end, so windows run through the
  origin;
- scans the reverse strand as its reverse complement and maps calls back;
- splits the windows across cores, with progress, and scores the candidates in one
  batch.

## Environments

The plugin tries these environments in order, and uses the first one available
(pick another in **Settings → Plugins**):

1. `nix`: this flake's `terminatornet-env` (see below). `{flake}` is `$EDICT_FLAKE` if
   set, otherwise the source tree the app was built from.
2. `uv`: numpy, SciPy and scikit-learn from PyPI. TerminatorNet isn't on PyPI, so
   this one also needs it cloned next to the plugin:

   ```sh
   git clone https://github.com/btjaden/TerminatorNet ~/.config/edict/plugins/terminatornet/TerminatorNet
   ```

The plugin looks for TerminatorNet's scripts and `model.pkl` in `$TERMINATORNET_HOME`,
then next to the `terminatornet` program on `PATH` (the nix package), then in that
`TerminatorNet` folder.

See [Writing an Edict plugin](plugins.md) for how plugins work.

## The nix build

`nix/terminatornet.nix` packages TerminatorNet at a pinned commit (it has no
releases), with numpy, SciPy and scikit-learn from nixpkgs:

```sh
nix run .#terminatornet -- -f genome.fa -s -n 8   # the TerminatorNet CLI
nix build .#terminatornet-env                     # what the plugin runs in
```

The scripts and model go in `share/terminatornet`, and `terminatornet` runs the CLI
with that model, so it works from any folder. The CLI's `-n` relies on its worker
processes being forked, which Python 3.14 no longer does by default on Linux, so the
build patches it to ask for fork. The build checks the CLI finds a terminator in
upstream's example.

The model was pickled with scikit-learn 1.1.2. nixpkgs' newer scikit-learn loads it
with a version warning, which the scripts silence.

## Citing

If you publish results from this plugin, cite TerminatorNet (the plugin's result card
shows this, with a Copy button):

> Tjaden B. TerminatorNet: comprehensive identification of intrinsic transcription
> terminators in bacteria. Bioinformatics 42(3):btag116 (2026).
> [doi:10.1093/bioinformatics/btag116](https://doi.org/10.1093/bioinformatics/btag116)

## License

TerminatorNet is MIT-licensed. Edict doesn't include it: the plugin imports it from
the environment it runs in, which nix or `git clone` fetches from upstream on your
machine.
