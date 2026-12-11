#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# # TerminatorNet isn't on PyPI: the uv environment also needs a clone of it next to
# # this file (see the description).
# dependencies = ["numpy", "scipy", "scikit-learn"]
#
# [tool.edict]
# id = "terminatornet"
# name = "TerminatorNet"
# api = 1
# version = "1"
# description = """
# Finds intrinsic (rho-independent) transcription terminators in bacterial DNA with
# TerminatorNet, a neural network that scores each candidate hairpin and its U-tract.
# Runs locally on the CPU and downloads nothing at run time. Each terminator is added
# as a terminator feature covering its hairpin and the 8 bases of its U-tract. It takes
# about a second of CPU per kilobase per strand, so a plasmid takes seconds and a 5 Mb
# genome about 40 minutes on 4 cores. A whole circular sequence is searched as
# circular, and a selection as linear DNA.
#
# Without nix, clone https://github.com/btjaden/TerminatorNet into a folder named
# TerminatorNet next to this file and use the uv environment."""
#
# # Shown with every result, as a reminder to cite TerminatorNet.
# [[tool.edict.cite]]
# text = "Tjaden B. TerminatorNet: comprehensive identification of intrinsic transcription terminators in bacteria. Bioinformatics 42(3):btag116 (2026)."
# doi = "10.1093/bioinformatics/btag116"
#
# # Tried in order; the first that works here is used (choose one in Settings → Plugins).
# # The app's own flake: TerminatorNet, its model, numpy, SciPy and scikit-learn.
# [[tool.edict.env]]
# kind = "nix"
# installable = "{flake}#terminatornet-env"
#
# # The dependencies above, with TerminatorNet cloned next to this file.
# [[tool.edict.env]]
# kind = "uv"
#
# [[tool.edict.action]]
# id = "find"
# label = "Find terminators with TerminatorNet…"
# on = "region"
# input = "dna"
# output = "features"
#
# [[tool.edict.setting]]
# key = "strands"
# label = "Strands"
# type = "choice"
# default = "both"
# choices = [
#   { value = "both", label = "Both", help = "Terminators for transcription in either direction." },
#   { value = "forward", label = "Forward", help = "Only terminators for transcription left to right, as TerminatorNet does by default." },
# ]
#
# [[tool.edict.setting]]
# key = "threshold"
# label = "Minimum probability"
# type = "float"
# min = 0.0
# max = 1.0
# default = 0.5
# help = "TerminatorNet's own cut-off is 0.5. Raise it for fewer, surer calls."
#
# [[tool.edict.setting]]
# key = "cores"
# label = "Cores"
# type = "int"
# min = 1
# max = 256
# default = 4
# help = "How many processes scan the sequence at once."
# ///
"""Scan the bases Edict sends with TerminatorNet and offer the terminators as features.

TerminatorNet's CLI reads FASTA and prints a table, and it drops letters other than
ACGT (shifting the coordinates after them) and knows nothing of circular DNA. So
this script imports its feature code and model instead and runs the same scan
itself: window by window, the same pre-filter, the same features and network, and
the same merging of overlapping calls. Around that it handles ambiguous bases,
circular sequences, the reverse strand, cores and progress.
"""

import multiprocessing
import os
import pickle
import re
import shutil
import signal
import sys
import warnings

import edict

HERE = os.path.dirname(os.path.abspath(__file__))
COMPLEMENT = str.maketrans("ACGT", "TGCA")
# Window starts handed to a worker at a time: small enough for steady progress.
CHUNK = 500


def find_terminatornet() -> str:
    """The folder holding TerminatorNet's scripts and model.pkl."""
    candidates = []
    if os.environ.get("TERMINATORNET_HOME"):
        candidates.append(os.environ["TERMINATORNET_HOME"])
    exe = shutil.which("terminatornet")
    if exe:
        # The nix package's wrapper, in <out>/bin; the scripts are in <out>/share.
        out = os.path.dirname(os.path.dirname(os.path.realpath(exe)))
        candidates.append(os.path.join(out, "share", "terminatornet"))
    candidates.append(os.path.join(HERE, "TerminatorNet"))
    for path in candidates:
        if os.path.exists(os.path.join(path, "Features.py")) and os.path.exists(os.path.join(path, "model.pkl")):
            return path
    edict.fail("TerminatorNet isn't installed in this environment. Use the nix environment, "
               f"or clone https://github.com/btjaden/TerminatorNet into {os.path.join(HERE, 'TerminatorNet')}.")


# Set before the worker pool forks, so workers inherit them instead of being sent them.
F = None          # TerminatorNet's Features module
TEXTS = {}        # strand -> the bases scanned on it (circular: with the start repeated)
LIMIT = 0         # windows start before this (the sequence's length)
# TerminatorNet always scores with a GC content of 0.5, whatever the sequence's.
GC = 0.5


def scan_chunk(task):
    """TerminatorNet's `scan` over window starts [lo, hi) of one ACGT run.

    Returns the candidates that pass its pre-filter, with their features, for the
    network to judge in the parent.
    """
    strand, run_start, run_end, lo, hi = task
    s = TEXTS[strand][run_start:run_end]
    out = []
    for j in range(lo, hi):
        hrpn = s[j:min(j + F.HAIRPIN_LENGTH, len(s) - F.TAIL_LENGTH)]
        tt_hairpin = F.hairpin_TT(hrpn, len(hrpn) - 1, False)
        # tail_TT reads only the first TT_TAIL_LENGTH bases; upstream passes the whole rest.
        start = j + len(hrpn)
        tt_tail = F.tail_TT(s[start:start + F.TT_TAIL_LENGTH], 0)
        if F.score(GC, tt_hairpin, tt_tail) < 30:
            continue
        features, hairpin, u_tract, a_tract = F.calculate_feature_values(s, hrpn, j, GC)
        out.append({
            "strand": strand,
            "j": run_start + j,
            "start": run_start + j + features["hairpin_start"],
            "stop": run_start + j + features["hairpin_end"],  # inclusive
            "u_len": len(u_tract),
            "hairpin": hairpin,
            "u_tract": u_tract,
            "a_tract": a_tract,
            "structure": features["structure"],
            "dG": features["GH"],
            "x": [features[f] for f in F.FEATURES],
        })
    return hi - lo, out


def tasks_for(strand: str, text: str, limit: int):
    """Chunks of window starts over each run of plain ACGT in `text`.

    TerminatorNet can't score other letters, so each run between them is scanned as
    its own sequence (its CLI deletes them instead, which joins bases that aren't
    neighbours and shifts every coordinate after them).
    """
    window = F.HAIRPIN_LENGTH + F.TAIL_LENGTH
    for m in re.finditer("[ACGT]+", text):
        a, b = m.start(), m.end()
        if a >= limit:
            break
        if b - a < 4:  # as upstream: too short to hold anything
            continue
        n_windows = max(b - a - window + 1, 1)
        # Circular: windows start only in the sequence itself, not in its repeat.
        n_windows = min(n_windows, limit - a)
        for lo in range(0, n_windows, CHUNK):
            yield (strand, a, b, lo, min(lo + CHUNK, n_windows))


def merge_overlapping(terms):
    """TerminatorNet's merge: of calls whose hairpins overlap, keep the likeliest."""
    merged, i = [], 0
    while i < len(terms):
        best = terms[i]
        j = i + 1
        while j < len(terms) and terms[j]["start"] <= best["stop"]:
            if terms[j]["p"] >= best["p"]:
                best = terms[j]
            j += 1
        merged.append(best)
        i = j
    return merged


def main() -> None:
    global F, TEXTS, LIMIT
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(1))
    req = edict.request()
    dna = req["input"]["sequences"][0]
    seq, circular = dna["seq"].upper().replace("U", "T"), bool(dna.get("circular"))
    settings = req["settings"]
    n = len(seq)

    home = find_terminatornet()
    sys.path.insert(0, home)
    edict.progress("Loading TerminatorNet")
    with warnings.catch_warnings():
        # The model was pickled by an older scikit-learn; it loads and predicts the same.
        warnings.simplefilter("ignore")
        import Features
        with open(os.path.join(home, "model.pkl"), "rb") as fh:
            model, scaler = pickle.load(fh)
    F = Features
    LIMIT = n

    forward = seq
    reverse = seq.translate(COMPLEMENT)[::-1]
    if circular:
        # Repeat the start after the end, so windows can run through the origin.
        extra = min(n, F.HAIRPIN_LENGTH + F.TAIL_LENGTH + F.TT_TAIL_LENGTH)
        forward += forward[:extra]
        reverse += reverse[:extra]
    TEXTS = {"+": forward}
    if settings["strands"] == "both":
        TEXTS["-"] = reverse

    tasks = [t for strand, text in TEXTS.items() for t in tasks_for(strand, text, LIMIT)]
    total = sum(hi - lo for *_, lo, hi in tasks)
    other = n - len(re.findall("[ACGT]", seq))
    shape = "circular" if circular else "linear"
    strands = "both strands" if len(TEXTS) == 2 else "the forward strand"
    print(f"Scanning {n:,} bp as {shape} DNA, {strands}: {total:,} windows "
          f"on {settings['cores']} core{'s' if settings['cores'] != 1 else ''}", flush=True)
    if other:
        print(f"{other:,} bases aren't A, C, G or T; windows don't cross them", flush=True)
    if total == 0:
        edict.result(kind="features", features=[], source="TerminatorNet")
        return

    candidates, done = [], 0
    edict.progress("Scanning", 0.0)
    # Fork, so workers share the sequence and TerminatorNet's tables without pickling
    # them (Python 3.14 no longer forks by default).
    ctx = multiprocessing.get_context("fork")
    # Workers take SIGTERM's default (exit at once): the pool stops them with it when
    # it closes, and cancelling reaches the whole process group anyway.
    with ctx.Pool(settings["cores"], initializer=signal.signal,
                  initargs=(signal.SIGTERM, signal.SIG_DFL)) as pool:
        for count, found in pool.imap_unordered(scan_chunk, tasks):
            candidates += found
            done += count
            edict.progress("Scanning", done / total)
    print(f"{len(candidates):,} candidate hairpins passed the pre-filter", flush=True)

    edict.progress("Scoring")
    if candidates:
        import numpy as np
        x = scaler.transform(np.array([c["x"] for c in candidates], dtype=float))
        for c, p in zip(candidates, model.predict_proba(x)[:, 1]):
            c["p"] = float(p)
    # Upstream drops calls under 0.5, then merges. Above 0.5, merge as it does and
    # filter after, so a stricter cut only removes calls and never moves them.
    cut = settings["threshold"]
    calls = []
    for strand in TEXTS:
        terms = sorted((c for c in candidates if c["strand"] == strand and c["p"] >= min(cut, 0.5)),
                       key=lambda c: c["j"])
        calls += [c for c in merge_overlapping(terms) if c["p"] >= cut]
    if circular:
        calls = drop_wrapped_duplicates(calls, n)

    features = sorted((proposal(c, n, circular) for c in calls), key=lambda f: f["segments"][0][0])
    print(f"TerminatorNet found {len(features)} terminator{'s' if len(features) != 1 else ''}", flush=True)
    edict.result(kind="features", features=features, source="TerminatorNet")


def drop_wrapped_duplicates(calls, n):
    """On a circular sequence, the first and last call on a strand can be one hairpin
    seen from both sides of the origin; keep the likelier."""
    keep = []
    for strand in ("+", "-"):
        own = sorted((c for c in calls if c["strand"] == strand), key=lambda c: c["start"])
        if len(own) >= 2:
            first, last = own[0], own[-1]
            if last["stop"] >= n and last["stop"] - n >= first["start"]:
                own.remove(first if last["p"] >= first["p"] else last)
        keep += own
    return keep


def proposal(c, n, circular) -> dict:
    """A call as an Edict feature: the hairpin and its U-tract, 0-based half-open."""
    # [start, end) of hairpin + U-tract on the strand scanned, then on the forward
    # strand. On a circular sequence either end may lie past the origin.
    start, end = c["start"], c["stop"] + 1 + c["u_len"]
    if c["strand"] == "-":
        start, end = n - end, n - start
    segments = to_segments(start, end, n, circular)
    stem = c["structure"]
    stem = stem[stem.find("("):stem.rfind(")") + 1]
    dg = round(c["dG"], 1)
    return {
        "type": "terminator",
        "label": "terminator",
        "strand": 1 if c["strand"] == "+" else -1,
        "segments": segments,
        "qualifiers": [
            ["note", f"intrinsic terminator predicted by TerminatorNet "
                     f"(probability {c['p']:.2f}; hairpin {dg:g} kcal/mol)"],
            ["inference", "ab initio prediction:TerminatorNet"],
        ],
        "detail": f"probability {c['p']:.2f} · hairpin {dg:g} kcal/mol · {stem}",
    }


def to_segments(start, end, n, circular):
    """[start, end) on a sequence of length n as forward-ordered segments, splitting
    at the origin when it runs through it."""
    if circular:
        length = min(end - start, n)
        start %= n
        end = start + length
        if end > n:
            return [[start, n], [0, end - n]]
        return [[start, end]]
    return [[max(start, 0), min(end, n)]]


if __name__ == "__main__":
    main()
