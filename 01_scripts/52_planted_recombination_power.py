#!/usr/bin/env python3
"""52_planted_recombination_power.py -- planted-recombinant power/false-negative check (written 2026-11-26)

Uses the 10 clean (no-recombination) simulated replicates per partition already made for the
simulation study (03_results/sim_study/20261122_final/null_alignments_regenerated_20261125/<gene>/null/rep_0NN.fasta).
For each replicate, ADDS one synthetic recombinant sequence: pick a random ingroup recipient taxon,
splice a codon-aligned tract (length 300 or 600 nt) from a donor taxon chosen so the realized tract-local
identity is close to a target (weak ~=97% identity / strong ~=93.5% identity, the latter matching the real
MG779534_1 nsP4 case: parents 93.5% identical, tract 648 nt). All original sequences are left unmodified, so
background stays a true null (no recombination) and the only true-positive signal is the one planted sequence
-- directly analogous to one mosaic genome among many clean ones, the real-data situation.

Stages (run in order, each resumable):
  make        build planted alignments + 01_scripts/52 metadata.tsv  (fast, no external tools)
  phipack     PhiPack (Phi -f aln -t D -p 1000 -o -v) on every planted alignment + its unmodified-background control
  summarize   collapse phipack_power.tsv into a detection-rate table (03_results/.../planted_power/summary_power.txt)

GARD is not run by this script for nsP4: use FINAL_RUN/run_followups_20261125.sh gard_planted_nsP4 afterwards,
which looks for 03_results/recombination/followups_20261125/planted_power/aln/nsP4_*.fasta (this script's own output).

Usage:
  python 52_planted_recombination_power.py make       --project P --out OUT [--reps-per-cell 10] [--seed 20261126]
  python 52_planted_recombination_power.py phipack    --project P --out OUT --phi /path/to/Phi [--workers 2] [--perms 1000]
  python 52_planted_recombination_power.py summarize  --out OUT
"""
import argparse, csv, hashlib, itertools, multiprocessing as mp, os, random, re, shutil, subprocess, sys, tempfile

PARTS = ["nsP4", "structural", "nsP123"]
OUTG = {"NC_003900_1", "NC_016961_1"}
LENGTHS = [300, 600]
DIVCLASSES = [("weak", 0.97), ("strong", 0.935)]  # target tract-local nucleotide identity; "strong" matches the real MG779534_1 nsP4 case (93.5% identical parents)
MARGIN = 60  # nt kept clear at each end of the alignment when placing a tract
STOP = {"TAA", "TAG", "TGA"}


def read_fa(fn):
    recs = []
    for l in open(fn):
        l = l.rstrip("\n")
        if l.startswith(">"):
            recs.append([l[1:].split()[0], []])
        elif l.strip():
            recs[-1][1].append(l.strip())
    return [(h, "".join(s)) for h, s in recs]


def write_fa(fn, recs):
    with open(fn, "w") as fh:
        for h, s in recs:
            fh.write(">%s\n%s\n" % (h, s))


def has_internal_stop(seq):
    codons = [seq[i:i + 3].upper() for i in range(0, len(seq) - 2, 3)]
    return any(c in STOP for c in codons[:-1])  # ignore the final codon (may legitimately be a stop)


def seeded_rng(*parts):
    h = hashlib.sha256("|".join(str(p) for p in parts).encode()).hexdigest()
    return random.Random(int(h[:16], 16))


def plant_one(aln, L, length, target_ident, rng, max_attempts=200):
    """aln: list of (name, seq) excluding outgroups. Returns (recipient, donor, start, end, realized_identity, new_seq) or None."""
    names = [n for n, _ in aln]
    seqd = dict(aln)
    for _ in range(max_attempts):
        recip = rng.choice(names)
        max_start = L - length - MARGIN
        if max_start <= MARGIN:
            return None
        start = rng.randrange(MARGIN // 3, max_start // 3 + 1) * 3
        end = start + length
        rseq = seqd[recip]
        best_donor, best_d = None, 1.0
        for d in names:
            if d == recip:
                continue
            dseq = seqd[d]
            w_r, w_d = rseq[start:end], dseq[start:end]
            same = sum(1 for x, y in zip(w_r, w_d) if x == y)
            ident = same / length
            if abs(ident - target_ident) < abs(best_d - target_ident):
                best_d, best_donor = ident, d
        if best_donor is None:
            continue
        new_seq = rseq[:start] + seqd[best_donor][start:end] + rseq[end:]
        if has_internal_stop(new_seq):
            continue  # redraw recipient/position
        return dict(recipient=recip, donor=best_donor, start=start, end=end, length=length,
                    target_identity=target_ident, realized_identity=round(best_d, 4), new_seq=new_seq)
    return None


def cmd_make(a):
    null_dir = os.path.join(a.project, "03_results/sim_study/20261122_final/null_alignments_regenerated_20261125")
    aln_dir = os.path.join(a.out, "planted_power", "aln")
    os.makedirs(aln_dir, exist_ok=True)
    meta_path = os.path.join(a.out, "planted_power", "metadata.tsv")
    done = set()
    if os.path.exists(meta_path):
        for r in csv.DictReader(open(meta_path), delimiter="\t"):
            done.add(r["tag"])
    rows = []
    for gene in PARTS:
        for length in LENGTHS:
            for divclass, target in DIVCLASSES:
                for rep in range(a.reps_per_cell):
                    tag = "%s_len%d_%s_rep%02d" % (gene, length, divclass, rep)
                    fa_out = os.path.join(aln_dir, tag + ".fasta")
                    if tag in done and os.path.exists(fa_out):
                        continue
                    rep_file = os.path.join(null_dir, gene, "null", "rep_%03d.fasta" % rep)
                    if not os.path.exists(rep_file):
                        print("STOP: missing %s" % rep_file); sys.exit(2)
                    recs = read_fa(rep_file)
                    ingroup = [(n, s) for n, s in recs if n not in OUTG]
                    L = len(ingroup[0][1])
                    rng = seeded_rng(a.seed, gene, length, divclass, rep)
                    r = plant_one(ingroup, L, length, target, rng)
                    if r is None:
                        print("WARN: could not plant %s (no clean donor/position found in %d attempts)" % (tag, 200))
                        continue
                    new_recs = recs + [("SYNREC_" + tag, r["new_seq"])]
                    write_fa(fa_out, new_recs)
                    row = dict(tag=tag, gene=gene, length=length, divclass=divclass, target_identity=target,
                               rep=rep, recipient=r["recipient"], donor=r["donor"], start=r["start"], end=r["end"],
                               realized_identity=r["realized_identity"], n_seq=len(new_recs), aln_len=L)
                    rows.append(row)
                    print("made %s  recipient=%s donor=%s window=%d-%d realized_identity=%.4f" %
                          (tag, r["recipient"], r["donor"], r["start"], r["end"], r["realized_identity"]))
    if rows:
        new = not os.path.exists(meta_path)
        with open(meta_path, "a", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0].keys()), delimiter="\t")
            if new:
                w.writeheader()
            for r in rows:
                w.writerow(r)
    print("make: %d new planted alignments written (+ %d previously done)" % (len(rows), len(done)))


def phi_run(t):
    tag, control, fa, perms, phi_exe, work = t
    d = tempfile.mkdtemp(prefix="phipow_", dir=work)
    try:
        dst = os.path.join(d, "in.fasta")
        shutil.copy(fa, dst)
        r = subprocess.run([phi_exe, "-f", dst, "-t", "D", "-p", str(perms), "-o", "-v"],
                            cwd=d, capture_output=True, text=True, timeout=7200)
        lp = os.path.join(d, "Phi.log")
        txt = open(lp).read() if os.path.exists(lp) else r.stdout
        g = lambda pat: (lambda m: m.group(1) if m else "")(re.search(pat, txt, re.M))
        bp = re.search(r"Coordinates of breakpoint with all sites \(start,breakpoint,end\)=\((\d+), (\d+), (\d+)\)", txt)
        return dict(tag=tag, control=control, NSS_p=g(r"^NSS:\s+([0-9.eE+-]+)"),
                    MaxChi2_value=g(r"Value of maximum breakpoint is:\s+([0-9.eE+-]+)"),
                    MaxChi2_breakpoint=bp.group(2) if bp else "", MaxChi2_p=g(r"^Max Chi\^2:\s+([0-9.eE+-]+)"),
                    PHI_p=g(r"^PHI \(Permutation\):\s+([0-9.eE+-]+)"), ok=int(r.returncode == 0 and bool(g(r"^NSS:\s+([0-9.eE+-]+)"))))
    except Exception:
        return dict(tag=tag, control=control, ok=0)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def cmd_phipack(a):
    aln_dir = os.path.join(a.out, "planted_power", "aln")
    meta_path = os.path.join(a.out, "planted_power", "metadata.tsv")
    meta = {r["tag"]: r for r in csv.DictReader(open(meta_path), delimiter="\t")} if os.path.exists(meta_path) else {}
    tsv = os.path.join(a.out, "planted_power", "phipack_power.tsv")
    done = set()
    if os.path.exists(tsv):
        for r in csv.DictReader(open(tsv), delimiter="\t"):
            if r.get("ok") == "1":
                done.add((r["tag"], r["control"]))
    tasks = []
    for tag in sorted(meta):
        fa = os.path.join(aln_dir, tag + ".fasta")
        if not os.path.exists(fa):
            continue
        if (tag, "planted") not in done:
            tasks.append((tag, "planted", fa, a.perms, a.phi, a.work))
        # control: same background WITHOUT the synthetic recombinant (true null -- should stay clean)
        if a.controls and (tag, "background_only") not in done:
            ctrl_fa = os.path.join(a.work, "ctrl_" + tag + ".fasta")
            recs = [r for r in read_fa(fa) if not r[0].startswith("SYNREC_")]
            write_fa(ctrl_fa, recs)
            tasks.append((tag, "background_only", ctrl_fa, a.perms, a.phi, a.work))
    print("phipack: %d runs to do (%d already done)" % (len(tasks), len(done)), flush=True)
    os.makedirs(a.work, exist_ok=True)
    new = not os.path.exists(tsv)
    cols = ["tag", "control", "NSS_p", "MaxChi2_value", "MaxChi2_breakpoint", "MaxChi2_p", "PHI_p", "ok"]
    with mp.get_context("spawn").Pool(a.workers) as pool, open(tsv, "a", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        if new:
            w.writeheader()
        for n, r in enumerate(pool.imap_unordered(phi_run, tasks, chunksize=1), 1):
            w.writerow(r); fh.flush()
            if n % 5 == 0 or n == len(tasks):
                print("  %d/%d done" % (n, len(tasks)), flush=True)


def cmd_summarize(a):
    meta_path = os.path.join(a.out, "planted_power", "metadata.tsv")
    tsv = os.path.join(a.out, "planted_power", "phipack_power.tsv")
    meta = {r["tag"]: r for r in csv.DictReader(open(meta_path), delimiter="\t")}
    rows = [r for r in csv.DictReader(open(tsv), delimiter="\t") if r.get("ok") == "1"]
    planted = {r["tag"]: r for r in rows if r["control"] == "planted"}
    bg = {r["tag"]: r for r in rows if r["control"] == "background_only"}
    ALPHA = 0.05
    lines = ["Planted-recombination power check (PhiPack, p<%.2f any of NSS/MaxChi2/PHI, Bonferroni not applied here -- per-test)" % ALPHA, ""]
    cells = sorted(set((m["gene"], int(m["length"]), m["divclass"]) for m in meta.values()))
    for gene, length, divclass in cells:
        tags = [t for t, m in meta.items() if m["gene"] == gene and int(m["length"]) == length and m["divclass"] == divclass]
        n = len(tags); have = [t for t in tags if t in planted]
        det = 0; any_stat = []
        for t in have:
            r = planted[t]
            ps = [float(r[c]) for c in ("NSS_p", "MaxChi2_p", "PHI_p") if r.get(c)]
            if ps and min(ps) < ALPHA:
                det += 1
            any_stat.append(r)
        realized = [float(meta[t]["realized_identity"]) for t in tags if t in meta]
        bg_det = sum(1 for t in have if t in bg and any(float(bg[t][c]) < ALPHA for c in ("NSS_p", "MaxChi2_p", "PHI_p") if bg[t].get(c)))
        lines.append("%-10s len=%3d %-6s target_identity match realized %.3f (n=%d avg): detected %d/%d planted; background-only false-positive %d/%d" %
                      (gene, length, divclass, sum(realized) / len(realized) if realized else float("nan"), len(realized), det, len(have), bg_det, len([t for t in have if t in bg])))
    lines.append("")
    lines.append("For context, the real MG779534_1 nsP4 case: tract 648 nt, parents 93.5% identical, PhiPack NSS p=0.007, Max chi2=45.1, GARD delta-AICc=247.7.")
    txt = "\n".join(lines)
    open(os.path.join(a.out, "planted_power", "summary_power.txt"), "w").write(txt + "\n")
    print(txt)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="stage", required=True)
    m = sub.add_parser("make"); m.add_argument("--project", required=True); m.add_argument("--out", required=True)
    m.add_argument("--reps-per-cell", type=int, default=10); m.add_argument("--seed", type=int, default=20261126)
    p = sub.add_parser("phipack"); p.add_argument("--project", required=True); p.add_argument("--out", required=True)
    p.add_argument("--phi", required=True); p.add_argument("--work", required=True); p.add_argument("--workers", type=int, default=2)
    p.add_argument("--perms", type=int, default=1000); p.add_argument("--controls", action="store_true", default=True)
    p.add_argument("--no-controls", dest="controls", action="store_false")
    s = sub.add_parser("summarize"); s.add_argument("--out", required=True)
    a = ap.parse_args()
    if getattr(a, "work", None):
        a.work = os.path.abspath(a.work)  # Phi is run with cwd=<tempdir under work>; a relative --work breaks the path once the subprocess chdirs
    {"make": cmd_make, "phipack": cmd_phipack, "summarize": cmd_summarize}[a.stage](a)


if __name__ == "__main__":
    main()
