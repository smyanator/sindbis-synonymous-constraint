#!/usr/bin/env python3
"""
55_window_scan_unblinded.py -- the pre-registered synplot2 window scan (plan decisions A1-A5, recorded 2026-11-29).

What it does, step by step
  1. GATE. Refuses to run on real data unless ANALYSIS_PLAN_syn_vs_shape.md has (a) a filled "Signed and dated" line and (b) all four
     "Prediction (YOUR words)" lines filled. This is a text check on the file; it cannot tell whether the words are yours. The commitment is yours.
  2. Read ledger. The observed column (column 2 of synplot_plot.txt) of a given file (by SHA-256) is read once. The ledger records it;
     a second read of the same file is refused. Everything that can fail is checked before the read, and a snapshot of the data
     (plot_snapshot_<label>.tsv) plus the window table are written out, so nothing needs to be read again and a crash cannot lose the read.
  3. STATISTIC (identical to 42_sim_study.py, so it is the same statistic the null thresholds were computed for):
        zc = sum(exp - obs) / sqrt(sum sd^2) over every window of width 15 lying wholly on "covered" codons
     (a codon column is covered if >= 90% of taxa have sequence there). Large positive zc = fewer synonymous changes than expected.
  4. Decision rule (decision A3): a window is a candidate finding only if its zc is at or above the 95th percentile of the highest window z in
     the clean-simulation null for THAT partition (null_thresholds.json). The 99th percentile is flagged as well. Nothing else counts.
     z >= 3 is not a rule here: it fires somewhere in 18% to 52% of clean genomes.
  5. TF gate (decision A2, structural sets only): the region from the TTTTTTA slippery site plus 90 nt. The script reports the region's own zc and the
     zc of every 25-codon window lying wholly inside it. No pass rule has been pre-registered, so none is applied; the numbers are reported only.
  6. SENSITIVITY (decisions A4/A5): run it once per set (full set and the set without MG779534_1). Give each its own --set; the summary lists them together.
     The reduced sets need their OWN null thresholds (the full-set values do not apply).

What it does not do
  It does not choose, tune or change anything after seeing the result. It does not interpret. It does not read any other column.

USAGE (real data; run from anywhere; use full paths; write to a folder OUTSIDE the Desktop project folder, then copy the finished folder in)
  python 55_window_scan_unblinded.py --plan PLAN --ledger LEDGER_FILE --out NEW_FOLDER \
      --set LABEL ALIGNMENT_FASTA SYNPLOT_PLOT THRESHOLDS_JSON_OR_CSV THRESHOLD_KEY   [--set ...]
  --test-mode   for simulated plot files only: skips the gate and the ledger, and stamps TEST MODE on every output.
"""
import argparse, datetime, hashlib, json, math, os, re, sys
import numpy as np

COVER = 0.90
WIDTH = 15
TF_WIDTH = 25
TF_SLIPPERY = "TTTTTTA"
TF_NT = 90


def sha_file(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def read_fasta(path):
    d, k = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            k = line[1:].split()[0]; d[k] = []
        elif k is not None and line.strip():
            d[k].append(line.strip())
    return {a: "".join(b).upper() for a, b in d.items()}


def window_sums(x, w):
    c = np.concatenate([[0.0], np.cumsum(x)])
    return c[w:] - c[:-w]


def scan(plot, covered, w):
    """zc = sum(exp-obs)/sqrt(sum sd^2) for every window of width w lying wholly on covered codons (same as 42_sim_study.py)."""
    obs, exp, sd = plot[:, 1], plot[:, 2], plot[:, 3]
    num = window_sums(exp - obs, w); den = np.sqrt(window_sums(sd ** 2, w))
    ok = (window_sums(covered.astype(float), w) == w) & (den > 0)
    return np.where(ok, num / np.where(den > 0, den, 1), np.nan)


def covered_mask(aln):
    L = len(next(iter(aln.values()))) // 3
    gap = np.array([[s[3 * j:3 * j + 3] == "---" for j in range(L)] for s in aln.values()])
    return (1 - gap.mean(axis=0)) >= COVER


def tf_region(aln, required):
    """0-based codon interval [a, b) of the TF overlap, as in 42_sim_study.py.
    required=True (structural sets): the reference NC_001547_1 must carry exactly one TTTTTTA or the script stops.
    required=False (nsP123, nsP4): the TF region does not exist in these genes, so None."""
    if not required:
        return None
    if "NC_001547_1" not in aln:
        raise SystemExit("structural set without NC_001547_1: cannot locate the TF region")
    ref = aln["NC_001547_1"]
    hits = [i for i in range(len(ref) - 6) if ref[i:i + 7] == TF_SLIPPERY]
    if len(hits) != 1:
        raise SystemExit("expected exactly one TTTTTTA in NC_001547_1, found %d" % len(hits))
    return hits[0] // 3, (hits[0] + TF_NT - 1) // 3 + 1


def check_plan(plan_path):
    problems = []
    lines = open(plan_path).read().splitlines()
    sig = [l for l in lines if "Signed and dated" in l]
    if not sig:
        problems.append("no 'Signed and dated' line in the plan")
    elif re.search(r":\s*_{4,}", sig[0]) or not re.search(r"Signed and dated[^:]*:\s*\S", sig[0]):
        problems.append("the 'Signed and dated' line is blank")
    in_pred, n, blank = False, 0, 0
    for l in lines:
        if l.startswith("## Prediction"):
            in_pred = True; continue
        if in_pred and l.startswith("## "):
            break
        if in_pred and l.strip().startswith("- "):
            n += 1
            if re.search(r":\s*_{4,}\s*$", l) or re.search(r":\s*$", l):
                blank += 1
    if n < 4:
        problems.append("fewer than four prediction lines found under '## Prediction'")
    elif blank:
        problems.append("%d of the four prediction lines are blank" % blank)
    return problems


def load_thresholds(path, key, width):
    """null thresholds from null_thresholds.json (sim study output) or from a CSV with columns
    key,width,mean,q50,q95,q99,p_any_ge3,n  (the CSV form exists because JSON files cannot be saved into the project folder by the agent)."""
    if path.lower().endswith(".csv"):
        import csv
        for r in csv.DictReader(open(path)):
            if r["key"] == key and int(r["width"]) == width:
                return {k: float(v) for k, v in r.items() if k not in ("key",)}
        sys.exit("no thresholds for key %s width %d in %s" % (key, width, path))
    return json.load(open(path))["null_thresholds"][key][str(width)]


def regions(starts, w):
    """merge consecutive window starts (0-based) into [first start, last end) regions"""
    out = []
    for s in sorted(starts):
        if out and s <= out[-1][1] - w + 1:
            out[-1][1] = s + w
        else:
            out.append([s, s + w])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan"); ap.add_argument("--ledger"); ap.add_argument("--out", required=True)
    ap.add_argument("--set", dest="sets", nargs=5, action="append", required=True,
                    metavar=("LABEL", "ALIGNMENT", "PLOT", "THRESHOLDS_JSON", "KEY"))
    ap.add_argument("--test-mode", action="store_true")
    a = ap.parse_args()
    me = sha_file(os.path.abspath(__file__))
    if not a.test_mode:
        if not a.plan or not a.ledger:
            sys.exit("real mode needs --plan and --ledger")
        problems = check_plan(a.plan)
        if problems:
            sys.exit("REFUSED: " + "; ".join(problems) + ". Nothing was read and nothing was written.")
        ledger = {}
        if os.path.exists(a.ledger):
            for l in open(a.ledger):
                f = l.rstrip("\n").split("\t")
                if len(f) >= 3:
                    ledger[f[1]] = f
        for label, aln, plot, thr, key in a.sets:
            if sha_file(plot) in ledger:
                sys.exit("REFUSED: the observed column of %s was already read (%s). Read-once rule. Use the saved window table." % (plot, ledger[sha_file(plot)][0]))
    if os.path.exists(a.out):
        sys.exit("REFUSED: %s exists. Choose a new folder (nothing is ever overwritten)." % a.out)
    os.makedirs(a.out)
    stamp = datetime.datetime.now().isoformat(timespec="seconds")
    tag = "TEST MODE (SIMULATED PLOT; not a result)\n" if a.test_mode else ""
    rep = [tag + "WINDOW SCAN REPORT  %s" % stamp,
           "script 55_window_scan_unblinded.py sha256 %s" % me,
           ("plan %s sha256 %s" % (a.plan, sha_file(a.plan))) if a.plan else "plan: not used (test mode)",
           "python %s numpy %s" % (sys.version.split()[0], np.__version__),
           "rule: candidate finding = window zc >= the 95th percentile of the clean-simulation null max window z for that partition (decision A3)",
           "width %d codons; TF gate %d-codon windows inside the TF region, no pass rule pre-registered" % (WIDTH, TF_WIDTH), ""]
    summary = []
    for label, alnp, plotp, thrp, key in a.sets:
        aln = read_fasta(alnp); cov = covered_mask(aln); L = len(cov)
        thr = load_thresholds(thrp, key, WIDTH)
        q95, q99 = thr["q95"], thr["q99"]
        tf = tf_region(aln, key.startswith("structural"))      # everything that can fail is done before the read below
        n_plot = sum(1 for l in open(plotp, "rb") if l.strip())   # row count only; no values are parsed here
        if n_plot != L:
            sys.exit("plot has %d rows but the alignment has %d codons (%s); nothing was read" % (n_plot, L, label))
        plot = np.loadtxt(plotp)                         # THE single read of the real observed column (column 2), per file
        # crash-safe: the data is saved the moment it is read, so a later failure cannot lose the one permitted read
        np.savetxt(os.path.join(a.out, "plot_snapshot_%s.tsv" % label), plot, fmt="%.10g", delimiter="\t")
        if not a.test_mode:
            with open(a.ledger, "a") as fh:
                fh.write("%s\t%s\t%s\t%s\n" % (stamp, sha_file(plotp), label, me[:16]))
        z = scan(plot, cov, WIDTH)
        ok = ~np.isnan(z)
        zmax = float(np.nanmax(z)); amax = int(np.nanargmax(z))
        hit95 = np.where(ok & (z >= q95))[0]; hit99 = np.where(ok & (z >= q99))[0]
        with open(os.path.join(a.out, "window_scan_%s.tsv" % label), "w") as fh:
            fh.write("window_start_1based\twindow_end_1based\tzc\tge_q95\tge_q99\n")
            for s in range(len(z)):
                if ok[s]:
                    fh.write("%d\t%d\t%.4f\t%d\t%d\n" % (s + 1, s + WIDTH, z[s], z[s] >= q95, z[s] >= q99))
        rep += ["== %s   (alignment %s, %d taxa, %d codons, %d covered; thresholds key %s from %s)" %
                (label, os.path.basename(alnp), len(aln), L, int(cov.sum()), key, os.path.basename(thrp)),
                "   input plot sha256 %s" % sha_file(plotp),
                "   windows scanned %d | 95th pct threshold %.3f | 99th pct threshold %.3f" % (int(ok.sum()), q95, q99),
                "   highest window zc %.3f at codons %d-%d" % (zmax, amax + 1, amax + WIDTH),
                "   windows at or above the 95th pct threshold: %d  | at or above the 99th: %d" % (len(hit95), len(hit99))]
        for s, e in regions(hit95, WIDTH):
            rep.append("      candidate region codons %d-%d (peak zc %.3f)" % (s + 1, e, float(np.nanmax(z[s:e - WIDTH + 1]))))
        if tf is not None:
            a0, b0 = tf; obs, exp, sd = plot[a0:b0, 1].sum(), plot[a0:b0, 2].sum(), math.sqrt((plot[a0:b0, 3] ** 2).sum())
            zt = scan(plot, cov, TF_WIDTH); inside = [s for s in range(a0, b0 - TF_WIDTH + 1) if not np.isnan(zt[s])]
            rep += ["   TF region codons %d-%d (%d codons): region zc %.3f, obs/exp %.3f" % (a0 + 1, b0, b0 - a0, (exp - obs) / sd if sd > 0 else float("nan"), obs / exp if exp > 0 else float("nan")),
                    "   TF 25-codon windows wholly inside: %d, highest zc %s (no pass rule applied)" %
                    (len(inside), "%.3f" % max(zt[s] for s in inside) if inside else "n/a")]
        rep.append("")
        summary.append((label, int(ok.sum()), zmax, q95, len(hit95), len(hit99)))
    rep += ["SUMMARY", "label\twindows\thighest_zc\tq95\tn_ge_q95\tn_ge_q99"] + ["%s\t%d\t%.3f\t%.3f\t%d\t%d" % s for s in summary]
    rep += ["", "This report states numbers only. Interpretation is written by the author, in the author's own words."]
    open(os.path.join(a.out, "WINDOW_SCAN_REPORT.txt"), "w").write("\n".join(rep) + "\n")
    print("\n".join(rep))


if __name__ == "__main__":
    main()
