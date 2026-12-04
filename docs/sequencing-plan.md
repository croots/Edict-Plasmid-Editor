# Plan: the Sequencing pane

**Goal.** Load sequencing data for the open sequence, line it up against that sequence, show the evidence (chromatograms for Sanger, a read pileup for Illumina and nanopore) and list the differences. The user then reviews each difference and applies it to the sequence, or records it as a feature.

Status: built (phases 0 to 6), not yet tried by hand in the app. Where the build differs from this plan, the phase table says so. Decisions:

- Sanger is in.
- Reads are embedded in the `.edna` file. There's a warning above 50 MB but no hard cap.
- The aligner is written in Rust, with no C library.
- No test data goes in the repo. Development uses public web data (see [Test data](#test-data)), and proper fixtures come later.

## What "sequencing data" covers

| Input | Typical source | Files | Scale |
|---|---|---|---|
| Sanger | Clone checks, primer walks | `.ab1` (ABIF), later `.scf` | 1–20 traces, ≤1.2 kb each |
| Nanopore whole-plasmid | Plasmidsaurus and similar services, in-house MinION | `.fastq(.gz)`, sometimes `.bam` | 100–5,000 reads of the full plasmid, starting anywhere on the circle |
| Nanopore amplicon or genome | MinION, GridION | `.fastq(.gz)`, `.bam` | 10³–10⁵ reads, 1–50 kb |
| Illumina | Amplicon panels, whole-plasmid or whole-phage WGS | `.fastq(.gz)` single or paired (`_R1`/`_R2`), interleaved, `.bam` | 10⁴–10⁶ reads, 75–300 bp |

The reference is always the open document. De novo assembly (no reference) is out of scope, and so is nanopore raw signal (POD5/FAST5 squiggles).

"Traces" means chromatograms for Sanger `.ab1` files. For NGS data the matching view is the read pileup.

## How it fits Edict

- **A new pane kind.** Add `PaneView::Sequencing(Entity<SequencingView>)` and `NewPane::Sequencing` to `src/panes.rs`, offered in the split menu next to Restriction. There is one sequencing pane per document. It can hold several *runs* (one run = one import: a trace, a set of traces, or one FASTQ or pair).
- **Alignment runs as a task.** It uses `src/tasks.rs` with a new `"align"` service (limit 2), so it gets the log, Background and Cancel, the task list, and the notification when it finishes. It does **not** lock bases. A run records the document revision it aligned against, and the pane handles edits after that (see [Edits after alignment](#edits-after-alignment)).
- **Overlays in the existing views.** Variant positions appear in the sequence editor (a coloured tick under the base, the same way restriction sites are drawn) and on the map (a ring or strip mark). Clicking either one selects the variant in the pane. Selecting a variant in the pane scrolls the editor to it. The selection is shared, as it already is between map and sequence.
- **Saved in `.edna`.** The format already reserves `alignments/` and has a stale-revision rule ([edna-format.md](edna-format.md)). Applying variants goes through `Document::insert` and `Document::delete`, so it lands in the history like any other edit.

## Module layout (new)

```text
src/seq/
  mod.rs        Run, Platform, ReadSet; format sniffing (ABIF magic, BAM magic, gzip, '@')
  abif.rs       ABIF reader: DATA9-12 traces, PBAS2/PLOC2/PCON2 calls, FWO_ dye order, MODL/DySN. Unit-tested.
  trim.rs       Mott quality trimming for Sanger ends. Unit-tested.
  reads.rs      FASTQ(.gz)/SAM/BAM input via noodles; pairing; platform guess from headers and lengths.
  align/
    mod.rs      Aligner API: align(read) -> Vec<Hit> (ref span, strand, CIGAR, MAPQ, primary/supplementary);
                presets per platform; circular references; worker threads (std::thread::scope).
    index.rs    Minimizer index of the reference (both strands) and of each read. Unit-tested.
    chain.rs    Anchor chaining (minimap2-style DP with a gap cost), best chain and secondaries,
                MAPQ from the chain score gap. Unit-tested.
    dp.rs       Banded affine-gap DP: global between anchors, extension with X-drop at the ends,
                local mode for Sanger. Produces a CIGAR. Unit-tested against a naive full DP.
    simulate.rs Test-only: reads cut from a reference with planted mutations and a seeded error
                model per platform (substitutions for Illumina; homopolymer indels for ONT).
  pileup.rs     Per-position counts (A C G T del, plus insertions keyed by sequence) with quality and
                strand, stored as compact arrays; an interval index of reads for the detail view. Unit-tested.
  call.rs       Variant calling and per-platform rules (below). Unit-tested against the test data.
  effect.rs     Effect on overlapping features: codon/amino-acid change through genetic_code.rs,
                frameshift, stop gained, promoter/RBS/origin hits. Unit-tested.
  export.rs     VCF 4.3, consensus FASTA, BAM of the stored reads.
src/sequencing/
  view.rs       The pane: runs list, coverage strip, variant table, detail area.
  chromatogram.rs  Trace painter (canvas).
  pileup_view.rs   Read stack painter (canvas, virtualized).
  import.rs     Import dialog / drop target, options form.
```

### Dependencies

All Rust, no C:

- **`noodles`** (MIT, pure Rust, 0.120) for FASTQ, BGZF, SAM/BAM and VCF. Enable only the sub-crates we use.
- **No dependency for ABIF.** The format is a flat tag directory, about 200 lines to read, and Biopython's reader is a good oracle.
- **The aligner is our own code** (below). One optional speed-up: `block-aligner` (MIT, 0.5.1, SIMD) for the DP step, behind the same function signature. Add it only if profiling says the scalar DP is the bottleneck, and only after checking that it builds on stable Rust on x86-64 and aarch64.
- Run `scripts/licenses.sh` after adding these, as usual. No new crates are needed for threads; we use `std::thread::scope`.

`rust-bio` was considered and left out. Its banded aligner is close to what we need, but it pulls in a large tree of dependencies for one function.

### The aligner

This is the standard seed, chain and extend design, specialised for references from a few kb up to a phage genome (≤ 200 kb is the design target; whole bacterial genomes should work but run slower).

1. **Index.** `(k, w)` minimizers of the reference and its reverse complement: k=21, w=11 for Illumina, k=15, w=10 for nanopore. A plasmid index is about 1k entries and lambda about 10k, so it builds in milliseconds and isn't saved. Minimizers that occur more than 100 times are dropped, which handles repeats.
2. **Seed and chain.** Look up each read's minimizers to get anchors (ref position, read position, strand). Chain the anchors with DP over anchors sorted by ref position, scoring the anchor bases minus a gap penalty that grows with the difference between the read and ref gaps. Keep the best chain per strand and any secondary chain that doesn't overlap it. A second chain covering another part of the read becomes a supplementary hit, which is how a split read across a deletion shows up. MAPQ comes from the score gap between the best and second-best chains.
3. **Fill and extend.** Run banded affine-gap DP (match 2, mismatch −4, gap open −4, extend −2 for Illumina; 2/−4/−4/−1 for nanopore) between consecutive anchors. The band is the gap's length difference plus 32, so most gaps between anchors are only tens of cells. At the read ends, extend with X-drop so adapter tails become soft clips instead of forced mismatches. Join the pieces into one CIGAR.
4. **Sanger** skips seeding. It runs local DP of the trimmed calls against the reference, both strands: 1.2 kb × 10 kb is 12M cells, well under 100 ms. It also keeps the trace-position mapping (PLOC2) so the chromatogram stays in register.
5. **Depth target.** Calling doesn't get better past a few hundred reads deep. Before aligning, the import samples reads down to a target mean depth (default 500×; "all reads" is an option), estimated from total bases ÷ reference length. A 600 MB nanopore run against a 10 kb plasmid then aligns in seconds.
6. **Threads.** Reads are split into batches across `available_parallelism()` workers. The task's cancel flag is checked between batches.

Cost check, assuming scalar DP at about 5×10⁸ cells per second per thread:

- **Illumina:** a read is at most 150 × 64 ≈ 10⁴ cells, and much less when anchors cover most of it. A million reads is ≤ 10¹⁰ cells, about 2–3 s on 8 threads. In practice the depth target brings a plasmid run far below a million reads.
- **Nanopore:** a 7 kb read is about 10⁶ cells once chained. The default 500× on lambda (~3,500 reads) is about 3.5×10⁹ cells, roughly 1 s on 8 threads.

So SIMD isn't needed to start with.

**Correctness.**
- `dp.rs` is property-tested against a naive full DP on random short pairs.
- The whole pipeline is tested on simulated reads with planted mutations, run offline in `cargo test`.
- The ground-truth table below (from minimap2 and bcftools, run once by hand) is the acceptance test against real data. Those tests are `#[ignore]` and read from `samples/sequencing/`.
- minimap2 is never a dependency. It was only used to make that table.

### Circular references

Plasmid reads routinely cross the origin, and Plasmidsaurus-style reads *start* anywhere. For a circular document, the index covers the reference followed by its first `max_read_len` bases (capped at one full extra copy), so a chain can run straight through the origin. Coordinates are folded back modulo the length, and a read that wraps is split into two segments for the pileup. For linear documents the reference is indexed as is.

### Calling rules

Each position gets the read depth, the allele fractions, mean base quality and strand counts. Defaults per platform (all editable in the import form, and remembered):

| | Sanger | Illumina | Nanopore |
|---|---|---|---|
| Min depth | 1 trace (2 for "confirmed") | 10 | 20 |
| Call as mutation | alt is the trace's call, Q ≥ 20 after trimming | AF ≥ 0.8 | AF ≥ 0.6 (of base calls) |
| Mixed / heterozygous | secondary peak ≥ 30% of the primary | 0.2 ≤ AF < 0.8 | 0.4 ≤ AF < 0.6; no mixed indels |
| Indels | trusted | trusted | down-weighted in homopolymers ≥ 4 and flagged "check" |
| Other flags | low quality end | strand bias (one strand > 90%) | strand bias, homopolymer, low MAPQ |

There is also a **coverage gap** call: a stretch of ≥ 50 bp with depth < 10% of the median is reported as a candidate deletion or missing region, with split-read breakpoints where the reads show them. The "Leap frog" lambda run below has exactly this: a ~6 kb deletion.

Variants within 10 bp of each other on the same reads are merged into one complex change, so a codon swap shows as `ACG→TTA` rather than three SNVs.

## The pane

```text
┌ Sequencing ───────────────────────────────────────────── [+ Add reads] ┐
│ Runs   ● ONT lambda 2k    2,000 reads · 98% mapped · 263× · rev 14    │
│        ○ MiSeq control     52,347 reads · 84× · rev 14                 │
│        ○ Sanger  F1, R1   2 traces · 1,412 bp covered                  │
├────────────────────────────────────────────────────────────────────────┤
│ coverage ▁▂▅▇▇▇▇▇▇▆▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇▇ (ticks = variants)      │
├────────────────────────────────────────────────────────────────────────┤
│ ✓/✗  Pos     Change     AF    Depth  Feature    Effect          Flags  │
│  ·  37,589  C→T        68%   272    cI         missense        mixed  │
│  ✓  43,082  G→A        96%   267    (feature)  (effect)               │
│  ·  21,738  Δ5,985 bp   –     0      J,lom,…    deletion        gap    │
├────────────────────────────────────────────────────────────────────────┤
│ detail: chromatogram (Sanger) or pileup (NGS) centred on the variant  │
│  ref  …GCC T GGTTC…                                                    │
│       ▓▓▓▓▓A▓▓▓▓▓  (read rows; mismatches coloured, others faded)      │
│  A ███████████  C ▏ G ▏ T ▏  (allele bar at the position)              │
└────────────────────────────────────────────────────────────────────────┘
```

- **Runs list.** Platform badge, read count, % mapped, mean depth, the revision it aligned against, a stale marker, and a right-click menu (re-align, rename, remove, export). The checked run drives the table; any number can be ticked to show their coverage together.
- **Coverage strip.** Depth over the whole sequence (log scale toggle), tinted by mismatch rate, with variant ticks. Click or drag to scroll the editor. For multiple runs or clones, one strip each. That's the "which of my 12 clones is right" view.
- **Variant table.** Sortable, filterable (status, kind, flags, in-feature). Keys: `j`/`k` next/previous, `a` accept, `r` reject, `Enter` to jump the editor. Review status is saved.
- **Detail area: Sanger.** The four dye traces, scaled to the peaks, with the trace's base calls and per-base quality bars, aligned under the reference row and the other traces covering the same spot, with gaps opened where needed. Mismatches and low-quality calls are highlighted. Horizontal zoom with the wheel; the call at a position can be overridden by hand (stored, logged).
- **Detail area: NGS.** A pileup centred on the selection. Reads are packed into rows (downsampled to ~300 rows, the full count shown), coloured by strand. Only mismatches, deletions (bar) and insertions (purple caret, hover for the bases) are drawn strongly, and base quality sets the alpha. An allele bar shows counts at the cursor. For paired reads, mates are joined by a thin line, and soft clips can be shown or hidden.
- **Actions** (on the selection or all accepted):
  - **Apply to sequence.** One undo step, logged as "Applied 3 changes from ‹run›" with each base edit in the history.
  - **Add as features.** `variation` (or `misc_difference`) features with `/replace`, and `/note` = "C→T in 68% of 272 ONT reads (‹run›, ‹date›, ‹author›)".
  - **Export** VCF, consensus FASTA (as a new document, like the restriction pane's "open fragment").

## Import flow

1. **Add reads…**, or drop files on the pane. Formats are recognised by content first. R1/R2 pairs are matched by name, and a group of `.ab1` files becomes one Sanger run.
2. The form shows the guessed platform (ONT read headers carry `runid=`; Illumina has `@instrument:run:flowcell…`; short uniform lengths mean Illumina), the depth target, and the calling thresholds. Reads are always embedded. The form shows an estimate of how much the reads will add to the file, and above 50 MB that line turns into a warning ("Embedding these reads adds about 340 MB to pUC19.edna"). The user can go ahead, lower the depth target, or cancel. Nothing is refused.
3. **Align** starts the task. The log shows the read count, mapping %, and time. The results fill the pane when it finishes.

## Edits after alignment

Variant positions move with edits the way locked regions do (`src/locks.rs`'s shifting logic, reused). Once the document has changed:

- Edits **outside** every read's span keep the run fresh, with positions shifted.
- An edit **inside** covered bases marks the run stale. A banner says "Sequence changed since alignment (rev 14 → 16)", with **Re-align**. Re-aligning a plasmid takes seconds, so we don't try to patch pileups.
- **Applying** a run's own variants is the exception: the applied variants become "applied", and the run re-aligns automatically, since its reads now match.

## Saving in `.edna`

```text
alignments/<id>/run.json       name, platform, created, author, revision, params, source file names + sha256,
                               stats, variants with review status and notes
alignments/<id>/coverage.bin   per-base depth (u16, deflated) for the strip, so it shows without the reads
alignments/<id>/traces/*.ab1   Sanger traces, byte for byte
alignments/<id>/reads-NNN.bam  the reads that were aligned (after the depth target), with their alignments, as
                               BGZF BAM parts of ≤ 64 MB each, zip method Stored (BAM is already compressed)
```

- `format_version` goes to 3. Older readers refuse v3 files (and keep `alignments/` as an unknown entry, as they already do).
- History ops: `add_run`, `remove_run`, and `review` only on saves. Applying variants is ordinary base edits plus a `label`.
- **Size.** There's no cap on embedded reads, only warnings: in the import form, and in the save path when a save would add more than 50 MB of reads that weren't in the file before. Two parts of `src/edna.rs` need to change for that:
  - The read caps (256 MB per entry, 1 GB total) stay for everything else. `alignments/*/reads-*.bam` gets its own per-part cap of 64 MB plus slack, and isn't counted toward the 1 GB. It's still read through `take()`, and still never trusted for its declared size.
  - `edna::write` builds the whole archive in a `Vec<u8>`, and the document keeps unknown entries in memory. With hundreds of MB of reads, saving should stream entries into the temp file that `write_atomic` already uses, and copy unchanged read parts straight from the old archive (`zip`'s raw copy) instead of holding them in memory.
- **Opening is lazy.** The pane appears from `run.json` and `coverage.bin` alone. BAM parts are read only when the pileup view or a re-call needs them.
- GenBank/FASTA documents can't hold runs. Adding one prompts the existing Convert-to-`.edna` choice, or keeps the run in memory only, with a note.

## Phases

| # | Scope | Done when |
|---|---|---|
| 0 ✓ | Test data script (done: `scripts/fetch-seq-testdata.sh`, downloads to a git-ignored folder). No data committed. | — |
| 1a ✓ | The aligner (done, `src/seq/align/`): index, chain, banded DP, circular handling, threads, simulated-read tests | Simulated Illumina and ONT reads on pUC19 (including reads across the origin) and lambda recover every planted SNV and indel. On the real runs, the bases covered and the mean depth are within 2% of the table below. That table came from minimap2, which can be re-run by hand from `nix shell` to compare. |
| 1b ✓ | `src/seq/`: sniffing, ABIF, FASTQ/BAM I/O, depth target, pileup, caller, effects. No UI. | The ground-truth table below reproduces (ignored tests, run with the data downloaded) |
| 2 ✓ | Pane MVP: import, align task, runs list, coverage strip, variant table, jump to sequence, editor/map ticks | Load the MiSeq run on `lambda_phage.gb`, see the 6 calls, click one, land on it |
| 3a ✓ | Chromatogram viewer and multi-trace Sanger alignment | Indigo trace shows its het indel as a visibly mixed trace from the indel on |
| 3b ✓ | Pileup viewer | Leap-frog run: J-gene SNVs and the 6 kb gap readable at a glance |
| 4 ✓ | Review, apply, add features, VCF/consensus export | Apply round-trips: re-align after apply gives zero calls |
| 5 ✓ | `.edna` persistence (built differently: runs are saved and loaded whole rather than streamed, BAM loads eagerly on open, and the pileup and coverage are rebuilt from the reads instead of stored. `format_version` stays 2, since old readers keep the new entries. Staleness is a hash of the aligned sequence rather than a revision, and each run stores the reference it was aligned to), size warnings, stale handling | Save/reopen keeps runs, reads and review state. A 300 MB run saves without holding the whole archive in memory. Editing marks the run stale. |
| 6 ✓ | Clone comparison (many runs side by side), paired-end polish (mates share a pileup row, joined by a line; showing soft clips is not done), drag and drop, docs in `features.md` | — |

Phase 1a (the aligner) is the bulk of the risk, so it goes first and on its own. 3a and 3b can go in parallel after 2.

## Test data

No sequencing data is committed. This is stand-in data for development. Fixtures that fit Edict's samples better will be added later.

- Offline `cargo test` uses reads simulated at test time from `samples/*.gb`, so it needs no files.
- `scripts/fetch-seq-testdata.sh` downloads the real runs into `samples/sequencing/` (git-ignored, about 53 MB) for the `#[ignore]` acceptance tests and for trying the pane by hand.

Each run was aligned with minimap2 and called with bcftools (haploid) against the repo's own `samples/lambda_phage.gb` (J02459) and `samples/pUC19.gb` to get these expected results:

| File | Platform | Reference | Coverage | Expected calls |
|---|---|---|---|---|
| `illumina/SRR23602553_pUC19_lambda_T4.fastq.gz` | MiSeq 151 bp | lambda + pUC19 (also has T4 reads, unmapped) | lambda 100% @ 84×; pUC19 100% @ 249× (aligned to pUC19 alone; 162× against pUC19 + pBR322, which share ori and bla) | lambda: **37,589 C>T · 37,742 C>T · 43,082 G>A · 45,352 G>A**, 137 del G (AGG>AG), 14,266 ins G (C>CG). **pUC19: none** (the negative control) |
| `nanopore/SRR7853499_lambda_2k.fastq.gz` | MinION, first 2,000 reads | lambda | 100% @ 263× (303× counting deletions); 80% of reads map | The same four SNVs (AF 0.68, 0.92, 0.96, 0.83). The two indels are **not** called, which is a good test of the homopolymer rule. Many homopolymer sites in this old R9 data are majority deletions in minimap2 too (e.g. 187 del vs 85 ref at 369), so the homopolymer rule must hold them back. |
| `nanopore/SRR37543653_lambda_DCS.fastq.gz` | MinION, ONT DNA control strand | lambda 45.0–48.5 kb only | 7% @ 334× | 45,352 G>A only. Tests a coverage strip that is mostly empty. |
| `illumina/SRR17327625_lambda_evolved_R{1,2}.fastq.gz` | HiSeq 4000 paired | lambda (evolved, "Leap frog dynamics") | 87.7% @ 683× | ~28 SNVs, many in J (18,503 C>T, 18,734 T>C, 18,823 G>A, 20,661 A>G, 21,714 G>A) and a dense cluster at 45.6–48.2 kb; **deletion 21,738–27,723** (no reads), with boundary artefacts at 27,723/27,728 the caller should merge into the gap |
| `nanopore/SRR36294886_plasmidsaurus.fastq.gz` | Plasmidsaurus whole-plasmid ONT | none published (shares ori/bla with pBR322/pUC19) | – | Reads that start anywhere on the circle; for import and circular handling, not calls |
| `sanger/sage.ab1` + `sage.ref.fa` | ABI 3730 | its own 1.5 kb reference | 1,451 calls, ~720 align cleanly before the tail degrades | Exercises trimming |
| `sanger/indigo_het_indel.ab1` + `.ref.fa` | ABI 3730 | its own 2.4 kb reference | 543 calls, reverse strand | A heterozygous frameshift indel: the trace goes double after it |
| `sanger/sangerseqR_heterozygous.ab1`, `biopython_3730.ab1` | ABI 3730 | none | – | Parser fixtures (Biopython is the reference reader) |

The Illumina and ONT runs of NEB lambda agree on the four strain SNVs at 37,589, 37,742, 43,082 and 45,352, so they make a good cross-platform check. They are most likely the differences between NEB's lab strain (cI857 *ind1* Sam7) and J02459: 37,589 falls in cI, as cI857 would. The ONT run shows a lower AF at 37,589 (0.68), so the ONT "call" threshold can't sit at 0.8.

Licences, for when fixtures are chosen: the SRA/ENA runs have no use restrictions, the Indigo and Sage samples are GPL-3.0, sangerseqR is GPL-2.0, and the Biopython file is BSD-3. Gaps: no Sanger trace of one of the repo's own plasmids (Addgene's traces aren't fetchable by script), and no reference for the Plasmidsaurus run. A real clone-check trace of yours against pUC19 or pEGFP-N1 would fill the first.

## Open questions

1. **Population data** (mutant libraries, deep mutational scanning, Illumina amplicons at 10⁵×): is per-variant AF enough, or do you want a per-position frequency plot? This plan covers clonal verification and low-complexity mixtures, not library analysis.
