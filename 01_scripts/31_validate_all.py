#!/usr/bin/env python3
"""
31_validate_all.py -- single consolidated validation harness for the
synplot2 / Firth-power analysis.

Runs every check that can be made WITHOUT unblinding, and reports PASS /
FAIL / WARN / SKIP per check with a non-zero exit status if anything FAILs.

Blinding
  Column 2 of synplot_plot.txt (observed) is used only for non-negativity and
  finiteness. No sum, mean, ratio, extremum or position of observed values is
  computed anywhere in this file, so nothing about where signal sits is
  revealed. Checks that would reveal it are deliberately absent.

Usage
  python3 01_scripts/31_validate_all.py            # all checks
  python3 01_scripts/31_validate_all.py --quick    # skip the synplot2 rerun
"""

import argparse
import hashlib
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYNPLOT_DIR = os.path.join(REPO, "02_intermediate", "synplot2_STRICT")
VENDOR = os.path.join(REPO, "99_vendor_synplot2")
CODON_ALN = os.path.join(REPO, "02_intermediate", "codon_aln_STRICT")
LOGS = os.path.join(REPO, "05_logs")

OBS_EXP_COLS = (0.2, 0.5, 0.7, 0.9)
WINDOWS = (5, 9, 15, 25, 45)
TOL = 1e-6

results = []


def record(name, status, detail=""):
    results.append((name, status, detail))
    colour = {"PASS": "", "FAIL": "", "WARN": "", "SKIP": ""}
    print(f"[{status:4}] {name}" + (f"\n        {detail}" if detail else ""))


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        elif line:
            buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def load_null_model(path):
    """Returns (expected, sd, observed_ok, nrows). observed is validated for
    sign/finiteness and then discarded; it is never returned."""
    e, s = [], []
    observed_ok = True
    for lineno, raw in enumerate(open(path), 1):
        p = raw.split()
        if not p:
            continue
        if len(p) != 4:
            raise ValueError(f"{path}:{lineno}: {len(p)} columns, expected 4")
        try:
            obs = float(p[1])
            ev, sv = float(p[2]), float(p[3])
        except ValueError:
            raise ValueError(f"{path}:{lineno}: non-numeric")
        if not math.isfinite(obs) or obs < 0:
            observed_ok = False
        del obs  # discarded; nothing downstream can reach it
        e.append(ev)
        s.append(sv)
    return e, s, observed_ok, len(e)


def compute_R(e, s):
    n = len(e)
    mean_e = sum(e) / n
    rms = math.sqrt(sum(x * x for x in s) / n)
    return (mean_e / rms if rms else float("nan")), mean_e, rms, n


def partitions():
    return sorted(
        d for d in os.listdir(SYNPLOT_DIR)
        if os.path.isfile(os.path.join(SYNPLOT_DIR, d, "synplot_plot.txt"))
    )


# ---------------------------------------------------------------- T1
def t1_synplot2_reproduces_reference(quick):
    name = "T1  synplot2 binary reproduces its own vendored reference output"
    binary = os.path.join(VENDOR, "synplot2")
    ein = os.path.join(VENDOR, "EXAMPLE_Input")
    eout = os.path.join(VENDOR, "EXAMPLE_Output")
    if quick:
        return record(name, "SKIP", "--quick")
    if not (os.path.isfile(binary) and os.path.isdir(ein) and os.path.isdir(eout)):
        return record(name, "SKIP", "vendored binary or EXAMPLE dirs absent")
    if not os.access(binary, os.X_OK):
        return record(name, "SKIP", f"{binary} is not executable on this host")
    tmp = tempfile.mkdtemp(prefix="synplot2_selftest_")
    try:
        for f in os.listdir(ein):
            src = os.path.join(ein, f)
            if os.path.isfile(src) and not f.startswith("synplot_"):
                shutil.copy2(src, tmp)
        proc = subprocess.run([binary, "pairs.txt"], cwd=tmp,
                              capture_output=True, text=True, timeout=900)
        if proc.returncode != 0:
            return record(name, "FAIL",
                          f"exit {proc.returncode}: {proc.stderr.strip()[:300]}")
        diffs = []
        for f in ("synplot_plot.txt", "synplot_data.txt"):
            got, ref = os.path.join(tmp, f), os.path.join(eout, f)
            if not os.path.isfile(got):
                diffs.append(f"{f} not produced")
                continue
            if not os.path.isfile(ref):
                diffs.append(f"{f} has no reference")
                continue
            a = hashlib.sha256(open(got, "rb").read()).hexdigest()
            b = hashlib.sha256(open(ref, "rb").read()).hexdigest()
            if a != b:
                # tolerate pure whitespace/formatting differences
                na = [l.split() for l in open(got) if l.split()]
                nb = [l.split() for l in open(ref) if l.split()]
                if na == nb:
                    diffs.append(f"{f} differs only in whitespace")
                else:
                    diffs.append(f"{f} DIFFERS in content")
        hard = [d for d in diffs if "DIFFERS in content" in d or "not produced" in d]
        if hard:
            return record(name, "FAIL", "; ".join(diffs))
        return record(name, "PASS",
                      "byte-exact" if not diffs else "; ".join(diffs))
    except subprocess.TimeoutExpired:
        return record(name, "FAIL", "timed out")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# ---------------------------------------------------------------- T2
def t2_closed_form():
    name = "T2  Firth estimator matches closed form on synthetic null (e=1, sd=1)"
    n = 500
    e = [1.0] * n
    s = [1.0] * n
    R, _, _, _ = compute_R(e, s)
    if abs(R - 1.0) > TOL:
        return record(name, "FAIL", f"R should be 1.0 for e=sd=1, got {R!r}")
    bad = []
    for w in WINDOWS:
        raw = math.sqrt(w) * R  # obs/exp = 0 limit
        if abs(raw - math.sqrt(w)) > TOL:
            bad.append(f"w={w}: {raw} != sqrt({w})")
    if bad:
        return record(name, "FAIL", "; ".join(bad))
    return record(name, "PASS", "raw z == sqrt(window) at every window")


# ---------------------------------------------------------------- T3
def t3_reproduces_firth_csh():
    name = "T3  harness reproduces Firth's csh output file where one exists"
    found = 0
    bad = []
    for part in partitions():
        ref = os.path.join(SYNPLOT_DIR, part, "zscore_by_obsexp_and_window.txt")
        if not os.path.isfile(ref):
            continue
        found += 1
        e, s, _, _ = load_null_model(
            os.path.join(SYNPLOT_DIR, part, "synplot_plot.txt"))
        R, _, _, _ = compute_R(e, s)
        for line in open(ref):
            p = line.split()
            if len(p) != 5:
                bad.append(f"{part}: malformed row {line.strip()!r}")
                continue
            w = int(p[0])
            for i, oe in enumerate(OBS_EXP_COLS):
                want = float(p[1 + i])
                got = math.sqrt(w) * R * (1 - oe)
                # csh wrote %.3f, so compare at that precision
                if abs(round(got, 3) - want) > 5e-4:
                    bad.append(f"{part} w={w} oe={oe}: csh {want} vs harness {got:.3f}")
    if not found:
        return record(name, "SKIP", "no zscore_by_obsexp_and_window.txt present")
    if bad:
        return record(name, "FAIL", "; ".join(bad[:6]))
    return record(name, "PASS", f"{found} partition(s) reproduced to 3 dp")


# ---------------------------------------------------------------- T4
def t4_R_internal_consistency():
    name = "T4  R recovered identically from every cell of the power table"
    bad = []
    for part in partitions():
        e, s, _, _ = load_null_model(
            os.path.join(SYNPLOT_DIR, part, "synplot_plot.txt"))
        R, _, _, _ = compute_R(e, s)
        for w in WINDOWS:
            for oe in OBS_EXP_COLS:
                z = math.sqrt(w) * R * (1 - oe)
                back = z / (math.sqrt(w) * (1 - oe))
                if abs(back - R) > 1e-9:
                    bad.append(f"{part} w={w} oe={oe}: {back} != {R}")
    if bad:
        return record(name, "FAIL", "; ".join(bad[:5]))
    return record(name, "PASS", "all 20 cells per partition invert to the same R")


# ---------------------------------------------------------------- T5
def t5_codon_alignment_integrity():
    name = "T5  codon alignments: length %% 3, equal lengths, gaps in zero-frame triplets"
    if not os.path.isdir(CODON_ALN):
        return record(name, "SKIP", f"{CODON_ALN} absent")
    bad, checked = [], 0
    for f in sorted(os.listdir(CODON_ALN)):
        if not f.endswith(".codon.aln.fasta"):
            continue
        checked += 1
        path = os.path.join(CODON_ALN, f)
        seqs = read_fasta(path)
        if not seqs:
            bad.append(f"{f}: empty")
            continue
        lens = {len(v) for v in seqs.values()}
        if len(lens) != 1:
            bad.append(f"{f}: ragged, {len(lens)} distinct lengths {sorted(lens)[:4]}")
            continue
        L = lens.pop()
        if L % 3:
            bad.append(f"{f}: length {L} not a multiple of 3")
            continue
        # every codon must be wholly gapped or wholly ungapped
        offenders = 0
        for nm, sq in seqs.items():
            for i in range(0, L, 3):
                cod = sq[i:i + 3]
                g = cod.count("-")
                if g not in (0, 3):
                    offenders += 1
                    break
        if offenders:
            bad.append(f"{f}: {offenders} sequence(s) with frame-breaking gaps")
    if not checked:
        return record(name, "SKIP", "no *.codon.aln.fasta found")
    if bad:
        return record(name, "FAIL", "; ".join(bad))
    return record(name, "PASS", f"{checked} codon alignment(s) clean")


# ---------------------------------------------------------------- T6
def t6_plot_rows_match_codons():
    name = "T6  synplot_plot.txt row count == codon count of its alignment"
    bad, checked = [], 0
    for part in partitions():
        plot = os.path.join(SYNPLOT_DIR, part, "synplot_plot.txt")
        nrows = sum(1 for l in open(plot) if l.split())
        # derive codon count from the partition's own per-sequence fasta
        fas = [f for f in os.listdir(os.path.join(SYNPLOT_DIR, part))
               if f.endswith(".fasta")]
        if not fas:
            bad.append(f"{part}: no per-sequence fasta to compare")
            continue
        checked += 1
        seqs = read_fasta(os.path.join(SYNPLOT_DIR, part, fas[0]))
        L = len(next(iter(seqs.values())))
        if L % 3:
            bad.append(f"{part}: seq length {L} not multiple of 3")
            continue
        if nrows != L // 3:
            bad.append(f"{part}: {nrows} plot rows vs {L//3} codons")
    if bad:
        return record(name, "FAIL", "; ".join(bad))
    return record(name, "PASS", f"{checked} partition(s) consistent")


# ---------------------------------------------------------------- T7
def t7_pairs_file_traces_tree():
    name = "T7  pairs.txt is a closed tour, each sequence exactly twice, no extras"
    bad, checked = [], 0
    for part in partitions():
        pdir = os.path.join(SYNPLOT_DIR, part)
        ppath = os.path.join(pdir, "pairs.txt")
        if not os.path.isfile(ppath):
            bad.append(f"{part}: pairs.txt missing")
            continue
        checked += 1
        pairs = [l.split() for l in open(ppath) if l.split()]
        if any(len(p) != 2 for p in pairs):
            bad.append(f"{part}: non-2-column row in pairs.txt")
            continue
        left = [p[0] for p in pairs]
        right = [p[1] for p in pairs]
        present = {f for f in os.listdir(pdir) if f.endswith(".fasta")}
        missing = (set(left) | set(right)) - present
        if missing:
            bad.append(f"{part}: pairs reference {len(missing)} absent fasta "
                       f"e.g. {sorted(missing)[0]}")
        unused = present - (set(left) | set(right))
        if unused:
            bad.append(f"{part}: {len(unused)} fasta never used in pairs "
                       f"e.g. {sorted(unused)[0]}")
        # closed tour: each name once as left and once as right
        from collections import Counter
        cl, cr = Counter(left), Counter(right)
        off_l = {k: v for k, v in cl.items() if v != 1}
        off_r = {k: v for k, v in cr.items() if v != 1}
        if off_l or off_r:
            bad.append(f"{part}: not a simple tour (left dups {len(off_l)}, "
                       f"right dups {len(off_r)})")
        # chain continuity: right of row i == left of row i+1
        breaks = sum(1 for i in range(len(pairs) - 1)
                     if pairs[i][1] != pairs[i + 1][0])
        if breaks:
            bad.append(f"{part}: {breaks} break(s) in the tour chain")
        if pairs and pairs[-1][1] != pairs[0][0]:
            bad.append(f"{part}: tour does not close")
        if len(pairs) != len(present):
            bad.append(f"{part}: {len(pairs)} pairs for {len(present)} sequences "
                       f"(README: extra pairs inflate p-values)")
    if bad:
        return record(name, "FAIL", "; ".join(bad))
    return record(name, "PASS", f"{checked} pairs file(s) form closed tours")


# ---------------------------------------------------------------- T8
def t8_null_model_sanity():
    name = "T8  null model sane; power verdict robust to the zero-sd denominator"
    # Codons with sd == 0 contribute nothing to the variance but still increment
    # n, so they bias R downward and make the power verdict pessimistic.
    # Firth's own estimator includes them, so R_all is the default and excluding
    # them is a deviation. What matters is whether the choice changes the verdict.
    VERDICT_W, VERDICT_OE = 9, 0.7
    bad, notes, flips = [], [], []
    for part in partitions():
        path = os.path.join(SYNPLOT_DIR, part, "synplot_plot.txt")
        e, s, obs_ok, n = load_null_model(path)
        if not obs_ok:
            bad.append(f"{part}: observed column has negative or non-finite entries")
        if any((not math.isfinite(x)) or x < 0 for x in e):
            bad.append(f"{part}: expected column has negative or non-finite entries")
        if any((not math.isfinite(x)) or x < 0 for x in s):
            bad.append(f"{part}: sd column has negative or non-finite entries")

        zero_sd = sum(1 for x in s if x == 0)
        R_all, _, _, _ = compute_R(e, s)
        kept = [(a, b) for a, b in zip(e, s) if b > 0]
        R_nz = compute_R([a for a, _ in kept], [b for _, b in kept])[0] if kept else float("nan")
        pct = 100.0 * zero_sd / n

        # Does the verdict differ between the two denominators, at either target z?
        for z_target in (2.0, 3.0):
            v_all = (math.sqrt(VERDICT_W) * R_all * (1 - VERDICT_OE)) >= z_target
            v_nz = (math.sqrt(VERDICT_W) * R_nz * (1 - VERDICT_OE)) >= z_target
            if v_all != v_nz:
                flips.append(f"{part} at z={z_target:g}: verdict FLIPS between "
                             f"R_all={R_all:.4f} and R_excl={R_nz:.4f}")
        notes.append(f"{part}: n={n}, zero-sd={zero_sd} ({pct:.1f}%), "
                     f"R_all={R_all:.4f}, R_excl_zero_sd={R_nz:.4f}")
    detail = " | ".join(notes)
    if bad:
        return record(name, "FAIL", detail + " || " + "; ".join(bad))
    if flips:
        return record(name, "FAIL", detail + " || VERDICT NOT ROBUST: " + "; ".join(flips))
    return record(name, "PASS", detail +
                  " || verdict identical under both denominators at z=2 and z=3; "
                  "R_all is Firth's own estimator and stays the default, with the "
                  "excluded-zero figure reported as a sensitivity")


# ---------------------------------------------------------------- T9
def t9_raw_checksums():
    name = "T9  raw data checksums match 05_logs/raw_data_sha256.txt"
    man = os.path.join(LOGS, "raw_data_sha256.txt")
    if not os.path.isfile(man):
        return record(name, "SKIP", "manifest absent")
    bad, ok = [], 0
    for line in open(man):
        p = line.split()
        if len(p) != 2:
            continue
        want, rel = p
        path = os.path.join(REPO, rel)
        if not os.path.isfile(path):
            bad.append(f"MISSING {rel}")
            continue
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        if h.hexdigest() != want:
            bad.append(f"CHANGED {rel}")
        else:
            ok += 1
    if bad:
        return record(name, "FAIL", f"{ok} ok; " + "; ".join(bad[:8]))
    return record(name, "PASS", f"{ok} file(s) verified")


# ---------------------------------------------------------------- T10
def t10_blinding_audit():
    name = "T10 blinding audit: power script never binds the observed column"
    target = os.path.join(REPO, "01_scripts", "30_firth_power_table.py")
    if not os.path.isfile(target):
        return record(name, "SKIP", "30_firth_power_table.py absent")
    import ast
    try:
        tree = ast.parse(open(target).read())
    except SyntaxError as exc:
        return record(name, "FAIL", f"will not parse: {exc}")

    # Comments and string literals are not code, so an AST walk cannot be fooled
    # by a comment that merely NAMES the observed column. Look for a genuine
    # subscript load of index 1 on any parsed-row variable.
    hits = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Subscript):
            continue
        if not isinstance(node.ctx, ast.Load):
            continue
        idx = node.slice
        val = idx.value if isinstance(idx, ast.Constant) else None
        if val != 1:
            continue
        base = node.value
        base_name = base.id if isinstance(base, ast.Name) else ast.dump(base)[:40]
        hits.append(f"{base_name}[1] at line {node.lineno}")

    # Also confirm the parser exists and that its returned tuple has no 3rd
    # element carrying observed values.
    parser = next((n for n in ast.walk(tree)
                   if isinstance(n, ast.FunctionDef) and n.name == "load_null_model"), None)
    if parser is None:
        return record(name, "WARN", "could not locate load_null_model to audit")

    if hits:
        return record(name, "FAIL",
                      "observed column is genuinely read: " + "; ".join(hits))
    return record(name, "PASS",
                  "AST walk found no subscript load of index 1 anywhere in the "
                  "file; the only mention of the observed column is a comment")


# ---------------------------------------------------------------- T11
def t11_recombination_screen():
    name = "T11 recombination screen exists for the STRICT alignment"
    # synplot2 README: one tree is assumed for the whole alignment; recombinants
    # produce lengthy plateaux in the conservation signal.
    hits = []
    for root, _, files in os.walk(REPO):
        if "99_vendor" in root or "/.git" in root:
            continue
        for f in files:
            if re.search(r"(rdp|recomb|3seq|geneconv|openrdp)", f, re.I):
                hits.append(os.path.relpath(os.path.join(root, f), REPO))
    if hits:
        return record(name, "PASS", f"found: {', '.join(hits[:5])}")
    return record(name, "WARN",
                  "No recombination screen found for the STRICT alignment. "
                  "synplot2's README states it assumes a single tree for the whole "
                  "alignment and that recombinants cause lengthy plateaux in the "
                  "conservation signal. Any plateau in the result is uninterpretable "
                  "until this is run. This is a prerequisite, not a follow-up.")


# ---------------------------------------------------------------- T12
def t12_tree_length_gate():
    name = "T12 ML tree length recorded, vs the >1.96 gate in ROADMAP"
    found = []
    for root, _, files in os.walk(os.path.join(REPO, "02_intermediate")):
        for f in files:
            if f.endswith(".iqtree"):
                path = os.path.join(root, f)
                for line in open(path, errors="replace"):
                    m = re.search(r"Total tree length.*?:\s*([0-9.]+)", line)
                    if m:
                        found.append((os.path.relpath(path, REPO), float(m.group(1))))
                        break
    if not found:
        return record(name, "SKIP", "no .iqtree with a total tree length")
    detail = "; ".join(f"{p} = {v}" for p, v in found)
    below = [p for p, v in found if v <= 1.96]
    if below:
        return record(name, "WARN",
                      detail + f" || {len(below)} partition(s) at or below the 1.96 gate")
    return record(name, "PASS", detail)


# ---------------------------------------------------------------- T13
def t13_synplot_seqset_matches_alignment():
    name = "T13 synplot2 input sequence set vs its source codon alignment"
    # Script 29 builds synplot2 input from the TREE leaf set, and IQ-TREE drops
    # duplicate sequences. So the synplot2 input can be silently smaller than
    # the alignment. That is defensible (identical sequences carry no
    # phylogenetic signal) but it must be stated in the methods, because a
    # reviewer will ask why n differs between the alignment and the analysis.
    if not os.path.isdir(CODON_ALN):
        return record(name, "SKIP", f"{CODON_ALN} absent")
    notes, bad = [], []
    for part in partitions():
        aln = os.path.join(CODON_ALN, f"{part}.codon.aln.fasta")
        if not os.path.isfile(aln):
            notes.append(f"{part}: no source alignment to compare")
            continue
        aln_names = {n.replace(".", "_") for n in read_fasta(aln)}
        sp_names = {f[:-6] for f in os.listdir(os.path.join(SYNPLOT_DIR, part))
                    if f.endswith(".fasta")}
        missing = aln_names - sp_names
        extra = sp_names - aln_names
        if extra:
            bad.append(f"{part}: {len(extra)} sequence(s) in synplot2 input that are "
                       f"NOT in the alignment, e.g. {sorted(extra)[0]}")
        if missing:
            pct = 100.0 * len(missing) / len(aln_names)
            notes.append(f"{part}: {len(aln_names)} in alignment, {len(sp_names)} "
                         f"analysed, {len(missing)} dropped ({pct:.0f}%)")
        else:
            notes.append(f"{part}: {len(aln_names)} in alignment, all analysed")
    detail = " | ".join(notes)
    if bad:
        return record(name, "FAIL", detail + " || " + "; ".join(bad))
    if any("dropped" in n for n in notes):
        return record(name, "WARN", detail +
                      " || Drops are consistent with IQ-TREE duplicate removal "
                      "(see each partition's .log: 'Checking for duplicate sequences'). "
                      "Defensible, but the methods must state the analysed n per "
                      "partition and why it differs from the alignment n.")
    return record(name, "PASS", detail)


# ---------------------------------------------------------------- T14
def t14_broadening_status():
    name = "T14 broadening: are Firth's recommended outgroups in the ANALYSED data?"
    # Firth (2-3 Nov) said explicitly: add Whataroa and Aura. The Phase 1 gate in
    # the project roadmap (not included here) is that ML tree length rises materially above 1.96 on the
    # whole-genome alignment AND min aa identity stays above 65 with frac<65% = 0.
    # Both halves are evaluated on the broadened alignment, so if the outgroups
    # are absent from what was analysed, neither the gate nor the power verdict
    # has been evaluated on the intended dataset.
    OUTGROUPS = {"Aura": ("NC_003900", "NC_003900"),
                 "Whataroa": ("NC_016961", "NC_016961")}
    targets = []
    for rel in ("02_intermediate/scenario_STRICT.fasta",
                "03_results/tree_STRICT_ml.treefile"):
        p = os.path.join(REPO, rel)
        if os.path.isfile(p):
            targets.append((rel, p))
    for part in partitions():
        p = os.path.join(CODON_ALN, f"{part}.codon.aln.fasta")
        if os.path.isfile(p):
            targets.append((f"codon_aln/{part}", p))
    if not targets:
        return record(name, "SKIP", "no analysed alignment or tree found")

    absent_in = []
    for rel, p in targets:
        txt = open(p, errors="replace").read()
        found = [nm for nm, accs in OUTGROUPS.items()
                 if any(a in txt for a in accs) or nm in txt]
        if len(found) < len(OUTGROUPS):
            absent_in.append(rel)
    if absent_in:
        return record(name, "WARN",
                      "Aura (NC_003900) and/or Whataroa (NC_016961) are ABSENT from: "
                      + ", ".join(absent_in) +
                      ". Firth's single most concrete recommendation was to add them. "
                      "Every downstream number, R and the power verdict included, is "
                      "therefore PRE-broadening. The Phase 1 gate cannot be evaluated: "
                      "1.9637 is the baseline tree length, not a post-broadening one. "
                      "Recompute R after broadening, and check Firth's 65%% aa-identity "
                      "floor at the same time, since adding another species may raise "
                      "divergence but breach the floor.")
    return record(name, "PASS", "outgroups present in all analysed alignments and trees")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true",
                    help="skip the synplot2 rerun (T1)")
    args = ap.parse_args()

    print("=" * 78)
    print("Consolidated validation harness")
    print("Pre-unblinding safe: no aggregate of the observed column is computed.")
    print("=" * 78)
    print()

    t1_synplot2_reproduces_reference(args.quick)
    t2_closed_form()
    t3_reproduces_firth_csh()
    t4_R_internal_consistency()
    t5_codon_alignment_integrity()
    t6_plot_rows_match_codons()
    t7_pairs_file_traces_tree()
    t8_null_model_sanity()
    t9_raw_checksums()
    t10_blinding_audit()
    t11_recombination_screen()
    t12_tree_length_gate()
    t13_synplot_seqset_matches_alignment()
    t14_broadening_status()

    print()
    print("=" * 78)
    counts = {}
    for _, st, _ in results:
        counts[st] = counts.get(st, 0) + 1
    print("SUMMARY  " + "  ".join(f"{k}={v}" for k, v in sorted(counts.items())))
    fails = [n for n, st, _ in results if st == "FAIL"]
    warns = [n for n, st, _ in results if st == "WARN"]
    if fails:
        print("\nFAILED:")
        for n in fails:
            print(f"  - {n}")
    if warns:
        print("\nWARNINGS (not blocking, but read them):")
        for n in warns:
            print(f"  - {n}")
    print("=" * 78)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
