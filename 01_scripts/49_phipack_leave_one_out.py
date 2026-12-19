#!/usr/bin/env python3
"""49_phipack_leave_one_out.py -- which sequences drive the PhiPack signals?  (written 2026-11-25)
For each final partition: PhiPack (Phi -f aln -t D -p N -o -v) on
  (a) the full alignment, without MG779534_1 (H7), without the outgroups (Aura NC_003900_1, Whataroa NC_016961_1), without both  [1000 permutations]
  (b) every single sequence dropped in turn  [--loo-perms permutations, default 100; use the observed statistics, not the p-values, to rank].
Alignments: FINAL_RUN/windows_rdp5/<part>_final.fasta (the unmasked finals used by every earlier PhiPack/GARD run).
Output: <out>/phipack_followup.tsv (one row per run) and <out>/phipack_followup_summary.txt.  Resumable: finished rows are skipped.
Usage: python 49_phipack_leave_one_out.py --project P --out OUT --work WORK --phi /path/to/Phi [--workers 6]"""
import argparse, csv, multiprocessing as mp, os, re, shutil, subprocess, sys, tempfile
H7 = "MG779534_1"; OUTG = {"NC_003900_1", "NC_016961_1"}; PARTS = ["nsP4", "structural", "nsP123"]
COLS = ["partition", "variant", "dropped", "n_seq", "perms", "NSS_observed", "NSS_p", "MaxChi2_value", "MaxChi2_pair", "MaxChi2_breakpoint_allsites", "MaxChi2_p", "PHI_observed", "PHI_p_perm", "ok"]

def read_fa(fn):
    recs = []
    for l in open(fn):
        l = l.rstrip("\n")
        if l.startswith(">"): recs.append([l, []])
        elif l.strip(): recs[-1][1].append(l.strip())
    return [(h, "".join(s)) for h, s in recs]
name = lambda h: h[1:].split()[0]

def run_one(t):
    part, variant, dropped, perms, recs, phi_exe, work = t
    d = tempfile.mkdtemp(prefix="phi_", dir=work)
    try:
        fa = os.path.join(d, "in.fasta")
        with open(fa, "w") as fh:
            for h, s in recs: fh.write(h + "\n" + s + "\n")
        r = subprocess.run([phi_exe, "-f", fa, "-t", "D", "-p", str(perms), "-o", "-v"], cwd=d, capture_output=True, text=True, timeout=7200)
        lp = os.path.join(d, "Phi.log"); txt = open(lp).read() if os.path.exists(lp) else r.stdout
        g = lambda pat: (lambda m: m.group(1) if m else "")(re.search(pat, txt, re.M))
        pair = re.search(r"Best breakpoint for Max Chi found with sequences (\S+) and (\S+?)\.r and s", txt)
        bp = re.search(r"Coordinates of breakpoint with all sites \(start,breakpoint,end\)=\((\d+), (\d+), (\d+)\)", txt)
        return dict(partition=part, variant=variant, dropped=dropped, n_seq=len(recs), perms=perms, NSS_observed=g(r"Neighbour Similarity score is\s+([0-9.eE+-]+)"),
                    NSS_p=g(r"^NSS:\s+([0-9.eE+-]+)"), MaxChi2_value=g(r"Value of maximum breakpoint is:\s+([0-9.eE+-]+)"),
                    MaxChi2_pair="%s|%s" % pair.groups() if pair else "", MaxChi2_breakpoint_allsites=bp.group(2) if bp else "",
                    MaxChi2_p=g(r"^Max Chi\^2:\s+([0-9.eE+-]+)"), PHI_observed=g(r"^Observed:\s+([0-9.eE+-]+)"), PHI_p_perm=g(r"^PHI \(Permutation\):\s+([0-9.eE+-]+)"),
                    ok=int(r.returncode == 0 and bool(g(r"^NSS:\s+([0-9.eE+-]+)"))))
    except Exception as e:
        return dict(partition=part, variant=variant, dropped=dropped, n_seq=len(recs), perms=perms, ok=0)
    finally:
        shutil.rmtree(d, ignore_errors=True)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True); ap.add_argument("--out", required=True); ap.add_argument("--work", required=True)
    ap.add_argument("--phi", required=True); ap.add_argument("--workers", type=int, default=6); ap.add_argument("--loo-perms", type=int, default=100)
    ap.add_argument("--partitions", default="nsP4,structural,nsP123"); ap.add_argument("--skip-loo", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True); os.makedirs(a.work, exist_ok=True)
    TSV = os.path.join(a.out, "phipack_followup.tsv")
    done = set()
    if os.path.exists(TSV):
        for r in csv.DictReader(open(TSV), delimiter="\t"):
            if r["ok"] == "1": done.add((r["partition"], r["variant"], r["dropped"]))
    tasks = []
    parts = [x for x in a.partitions.split(",") if x]
    for p in parts:
        recs = read_fa(os.path.join(a.project, "FINAL_RUN/windows_rdp5/%s_final.fasta" % p)); names = [name(h) for h, _ in recs]
        assert H7 in names, (p, "focal sequence missing")
        variants = [("full", "", recs), ("noH7", H7, [r for r in recs if name(r[0]) != H7]),
                    ("noOutgroups", "|".join(sorted(OUTG & set(names))), [r for r in recs if name(r[0]) not in OUTG]),
                    ("noOutgroups_noH7", "|".join(sorted((OUTG & set(names)) | {H7})), [r for r in recs if name(r[0]) not in OUTG | {H7}])]
        for v, dr, rr in variants:
            if (p, v, dr) not in done: tasks.append((p, v, dr, 1000, rr, a.phi, a.work))
        for h, s in ([] if a.skip_loo else recs):
            n = name(h)
            if (p, "LOO", n) not in done: tasks.append((p, "LOO", n, a.loo_perms, [r for r in recs if name(r[0]) != n], a.phi, a.work))
    tasks.sort(key=lambda t: -len(t[4][0][1]) * len(t[4]))
    print("PhiPack follow-up: %d runs to do (%d already done)" % (len(tasks), len(done)), flush=True)
    new = not os.path.exists(TSV)
    with mp.get_context("spawn").Pool(a.workers) as pool, open(TSV, "a", newline="") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", extrasaction="ignore")
        if new: w.writeheader()
        for n, r in enumerate(pool.imap_unordered(run_one, tasks, chunksize=1), 1):
            w.writerow(r); fh.flush()
            if n % 10 == 0 or n == len(tasks): print("  %d/%d done" % (n, len(tasks)), flush=True)

    rows = [r for r in csv.DictReader(open(TSV), delimiter="\t") if r["ok"] == "1"]
    lines = []
    for p in parts:
        R = [r for r in rows if r["partition"] == p]; full = [r for r in R if r["variant"] == "full"][0]
        lines.append("== %s (full alignment: NSS observed %s p %s | Max chi2 %s pair %s at %s p %s | PHI p %s)" % (p, full["NSS_observed"], full["NSS_p"], full["MaxChi2_value"], full["MaxChi2_pair"], full["MaxChi2_breakpoint_allsites"], full["MaxChi2_p"], full["PHI_p_perm"]))
        for r in R:
            if r["variant"] not in ("full", "LOO"): lines.append("   %-17s n=%s NSS %s (p %s) | Max chi2 %s %s at %s (p %s) | PHI p %s" % (r["variant"], r["n_seq"], r["NSS_observed"], r["NSS_p"], r["MaxChi2_value"], r["MaxChi2_pair"], r["MaxChi2_breakpoint_allsites"], r["MaxChi2_p"], r["PHI_p_perm"]))
        L = sorted([r for r in R if r["variant"] == "LOO"], key=lambda r: float(r["MaxChi2_value"] or 1e9))
        if not L: continue
        lines.append("   leave-one-out, the 6 removals that lower the Max chi2 value most (full = %s):" % full["MaxChi2_value"])
        for r in L[:6]: lines.append("      drop %-12s -> Max chi2 %s (%s at %s), NSS observed %s" % (r["dropped"], r["MaxChi2_value"], r["MaxChi2_pair"], r["MaxChi2_breakpoint_allsites"], r["NSS_observed"]))
        Ln = sorted([r for r in R if r["variant"] == "LOO"], key=lambda r: float(r["NSS_observed"] or 0))
        lines.append("   leave-one-out, the 4 removals that move NSS observed furthest from the full value (%s):" % full["NSS_observed"])
        far = sorted([r for r in R if r["variant"] == "LOO"], key=lambda r: -abs(float(r["NSS_observed"] or 0) - float(full["NSS_observed"])))
        for r in far[:4]: lines.append("      drop %-12s -> NSS observed %s" % (r["dropped"], r["NSS_observed"]))
    open(os.path.join(a.out, "phipack_followup_summary.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))


if __name__ == "__main__":
    main()
