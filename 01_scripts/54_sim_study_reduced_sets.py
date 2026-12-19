#!/usr/bin/env python3
"""
54_sim_study_reduced_sets.py -- a COPY of 42_sim_study.py whose ONLY change is three added partitions (nsP123_noMG, nsP4_noMG,
structural_noMG: the full set minus MG779534_1). Everything else is byte-identical; see the diff recorded in the project.
Original header of 42_sim_study.py follows.

42_sim_study.py -- null / power simulation study for the Sindbis_JEI recombination screen and synplot2.

WHAT IT DOES (all in silico, on the real ML trees)
  fit       read the IQ-TREE codon fits (MGK+F3X4+G4, topology fixed) and the real alignments -> fit_params.json
  calibrate scale branch lengths by one factor so simulated mean pairwise nucleotide p-distance matches the real one
  validate  simulate nothing-planted alignments, run synplot2, compare R / divergence / invariant codons with the REAL data
  run       the study: versions  null | syn:<s> (synonymous rate x s in planted windows) | prot:<s> (omega x s)
            each replicate: simulate -> per-sequence FASTA + pairs.txt -> real synplot2 binary -> window z statistics
  phipack   PhiPack (same command as FINAL_RUN: Phi -f aln -t D -p 1000 -o) on saved null alignments
  summarize tables + power figure

BLINDING   The real data's synplot_plot.txt is read ONLY through read_real_R(), which loads columns 3 and 4.
           Column 2 (observed) of any real file is never loaded.  Window z statistics are computed only on
           SIMULATED plot files.  The analysis plan (ANALYSIS_PLAN_syn_vs_shape.md) is not signed; no real-data scan is run here.
STATISTIC  Firth's recommended window statistic (99_vendor_synplot2/README_synplot2.txt):
              z = sum(obs-exp) / sqrt(sum(sd^2)) over the window.  Constraint = negative z; reported here as zc = -z.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import argparse, collections, hashlib, importlib.util, json, math, re, shutil, subprocess, sys, tempfile, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load_engine():
    for name in ("41_sim_engine.py", "sim_engine.py"):
        p = os.path.join(HERE, name)
        if os.path.exists(p):
            spec = importlib.util.spec_from_file_location("sim_engine", p)
            m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
    raise SystemExit("cannot find 41_sim_engine.py next to this script")


se = load_engine()

PARTS = {
    "nsP123": dict(aln="02_intermediate/fresco_BROAD/nsP123/nsP123.codon.fasta",
                   tree="02_intermediate/fresco_BROAD/nsP123/nsP123.treefile",
                   real_plot="02_intermediate/synplot2_BROAD/nsP123/synplot_plot.txt",
                   logged_R="03_results/synplot2_power/R_BROAD_nsP123.tsv"),
    "nsP4": dict(aln="02_intermediate/fresco_BROAD/nsP4/nsP4.codon.fasta",
                 tree="02_intermediate/fresco_BROAD/nsP4/nsP4.treefile",
                 real_plot="02_intermediate/synplot2_BROAD/nsP4/synplot_plot.txt",
                 logged_R="03_results/synplot2_power/R_BROAD_nsP4.tsv"),
    "structural": dict(aln="02_intermediate/fresco_STRICT61WHATAROA/structural/structural.codon.fasta",
                       tree="02_intermediate/fresco_STRICT61WHATAROA/structural/structural.treefile",
                       real_plot="02_intermediate/synplot2_STRICT61WHATAROA/structural/synplot_plot.txt",
                       logged_R="03_results/synplot2_power/R_STRICT61WHATAROA_structural.tsv"),
}
WIN = 15              # planted window width (codons) = the project's primary FRESCo window
N_RANDOM_WIN = 5      # random planted windows per replicate
MIN_GAP = 10          # minimum codons between planted windows
COVER = 0.90          # a codon column is "covered" if >= 90% of taxa have sequence there
# supplementary partitions derived from a primary one by pruning the divergent outgroups (same fitted model)
PARTS["nsP123_strict"] = dict(PARTS["nsP123"], fit_as="nsP123", drop=["NC_003900_1", "NC_016961_1"],
                              real_plot="02_intermediate/synplot2_STRICT/nsP123/synplot_plot.txt", logged_R=None)
PARTS["nsP4_strict"] = dict(PARTS["nsP4"], fit_as="nsP4", drop=["NC_003900_1", "NC_016961_1"],
                            real_plot="02_intermediate/synplot2_STRICT/nsP4/synplot_plot.txt", logged_R=None)
# --- ADDED in 54 (2026-11-29): reduced sets WITHOUT MG779534_1 (plan decisions A4/A5, sensitivity analysis) ---------------
# Same fitted model and tree as the full set, with the tip MG779534_1 pruned (the same approach the *_strict sets use for the outgroups).
# real_plot points at the blinded rebuild of the real reduced set; only columns 3 and 4 of it are ever read (read_real_R).
PARTS["nsP123_noMG"] = dict(PARTS["nsP123"], fit_as="nsP123", drop=["MG779534_1"],
                            real_plot="02_intermediate/synplot2_BROAD_noMG/nsP123/synplot_plot.txt", logged_R=None)
PARTS["nsP4_noMG"] = dict(PARTS["nsP4"], fit_as="nsP4", drop=["MG779534_1"],
                          real_plot="02_intermediate/synplot2_BROAD_noMG/nsP4/synplot_plot.txt", logged_R=None)
PARTS["structural_noMG"] = dict(PARTS["structural"], fit_as="structural", drop=["MG779534_1"],
                                real_plot="02_intermediate/synplot2_STRICT61WHATAROA_noMG/structural/synplot_plot.txt", logged_R=None)
PRIMARY = ["nsP123", "nsP4", "structural"]
SYN_LEVELS = [0.8, 0.65, 0.5, 0.35, 0.2]
PROT_LEVELS = [0.5, 0.2]
TF_SLIPPERY = "TTTTTTA"; TF_NT = 90     # script 15: TF overlap = 90 nt from the slippery site


# ------------------------------------------------------------------ helpers
def read_fasta(path):
    d = collections.OrderedDict(); k = None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            k = line[1:].split()[0]; d[k] = []
        elif k is not None and line.strip():
            d[k].append(line.strip())
    return collections.OrderedDict((a, "".join(b).upper()) for a, b in d.items())


def read_real_R(root, part):
    """BLINDED: loads columns 3 and 4 only (expected, sd) of the real synplot_plot.txt."""
    a = np.loadtxt(os.path.join(root, PARTS[part]["real_plot"]), usecols=(2, 3))
    return float(a[:, 0].mean() / math.sqrt((a[:, 1] ** 2).mean()))


def load_real(root, part):
    spec = PARTS[part]; real = read_fasta(os.path.join(root, spec["aln"]))
    return collections.OrderedDict((k, v) for k, v in real.items() if k not in spec.get("drop", []))


def logged_R(root, part):
    if PARTS[part].get("logged_R") is None:
        return float("nan")
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(root, PARTS[part]["logged_R"]))]
    h, r = rows[0], rows[1]
    return float(r[h.index("R")])


def pairs_from_nodes(nodes):
    order = se.leaf_names(nodes)
    return order, [(order[i], order[(i + 1) % len(order)]) for i in range(len(order))]


def write_synplot_inputs(d, strings, order, pairs):
    for n in order:
        with open(os.path.join(d, n + ".fasta"), "w", newline="\n") as fh:
            fh.write(">%s\n" % n); s = strings[n]
            for k in range(0, len(s), 60):
                fh.write(s[k:k + 60] + "\n")
    with open(os.path.join(d, "pairs.txt"), "w", newline="\n") as fh:
        for x, y in pairs:
            fh.write("%s.fasta %s.fasta\n" % (x, y))


def run_synplot2(exe, d, npairs):
    r = subprocess.run([exe, "pairs.txt"], cwd=d, capture_output=True, text=True, timeout=600)
    out = r.stdout + r.stderr
    done = out.count("Processing sequence pair")
    if r.returncode != 0 or done != npairs:
        raise RuntimeError("synplot2 failed: rc=%s processed=%s of %s: %s" % (r.returncode, done, npairs, out[-300:]))
    return np.loadtxt(os.path.join(d, "synplot_plot.txt"))      # SIMULATED data only: all four columns


def window_sums(x, w):
    c = np.concatenate([[0.0], np.cumsum(x)]); return c[w:] - c[:-w]


def scan(plot, covered, w):
    """zc = sum(exp-obs)/sqrt(sum sd^2) for every window of width w lying wholly on covered codons."""
    obs, exp, sd = plot[:, 1], plot[:, 2], plot[:, 3]
    num = window_sums(exp - obs, w); den = np.sqrt(window_sums(sd ** 2, w))
    ok = (window_sums(covered.astype(float), w) == w) & (den > 0)
    return np.where(ok, num / np.where(den > 0, den, 1), np.nan)


def region_stat(plot, a, b):
    obs, exp, sd = plot[a:b, 1].sum(), plot[a:b, 2].sum(), math.sqrt((plot[a:b, 3] ** 2).sum())
    return dict(zc=(exp - obs) / sd if sd > 0 else float("nan"), ratio=obs / exp if exp > 0 else float("nan"))


def to_array(strings, order):
    return np.array([np.frombuffer(strings[n].encode(), dtype=np.uint8) for n in order])


def divergence_stats(strings, order, seed=1, npairs=400):
    A = to_array(strings, order); n, L = A.shape
    rng = np.random.default_rng(seed); d = []
    valid = (A != ord("-")) & (A != ord("N"))
    for _ in range(npairs):
        i, j = rng.choice(n, 2, replace=False); v = valid[i] & valid[j]
        if v.sum():
            d.append(float((A[i][v] != A[j][v]).mean()))
    cod = A.reshape(n, L // 3, 3); gap = (cod == ord("-")).all(2)
    cover = 1 - gap.mean(0); inv = 0; tot = 0
    for k in np.where(cover >= 0.5)[0]:
        rows = cod[~gap[:, k], k]; tot += 1
        inv += int((rows == rows[0]).all())
    return dict(mean_pdist=float(np.mean(d)), invariant_codon_frac=inv / max(tot, 1))


def sha(strings, order):
    return hashlib.sha256("".join(strings[n] for n in order).encode()).hexdigest()[:16]


# ------------------------------------------------------------------ per-partition state (built once per process)
_STATE = {}


def get_state(cfgfile, part):
    key = (cfgfile, part)
    if key in _STATE:
        return _STATE[key]
    cfg = json.load(open(cfgfile)); root = cfg["project"]; fp = cfg["fit"][PARTS[part].get("fit_as", part)]
    real = load_real(root, part)
    nodes = se.parse_newick(open(fp["sim_tree"]).read())
    if PARTS[part].get("drop"):
        nodes = se.prune_tree(nodes, PARTS[part]["drop"])
    order, pairs = pairs_from_nodes(nodes)
    assert set(order) == set(real), "tree tips != alignment names for " + part
    L = len(next(iter(real.values()))) // 3
    gap = {k: np.array([s[3 * j:3 * j + 3] == "---" for j in range(L)]) for k, s in real.items()}
    cov = 1 - np.mean([gap[k] for k in real], axis=0)
    covered = cov >= COVER
    tf = None
    if part == "structural":
        ref = real["NC_001547_1"]; hits = [i for i in range(len(ref) - 6) if ref[i:i + 7] == TF_SLIPPERY]
        assert len(hits) == 1, "expected exactly one slippery site"
        a = hits[0] // 3; tf = (a, (hits[0] + TF_NT - 1) // 3 + 1)      # 0-based [a, b)
    model = se.CodonModel(np.array(fp["pi_pos"]), fp["kappa"], fp["omega"], fp["alpha"], ncat=cfg["ncat"],
                          cat_rates=fp.get("cat_rates"), cat_probs=fp.get("cat_probs"))
    _STATE[key] = dict(cfg=cfg, root=root, real=real, nodes=nodes, order=order, pairs=pairs, L=L, gap=gap,
                       covered=covered, tf=tf, model=model, tau=fp.get("tau", 1.0))
    return _STATE[key]


def parse_version(v):
    if v == "null":
        return 1.0, 1.0
    kind, s = v.split(":"); s = float(s)
    return (s, 1.0) if kind == "syn" else (1.0, s)


def one_replicate(task):
    cfgfile, part, version, rep, keep = task
    t0 = time.time()
    try:
        st = get_state(cfgfile, part); cfg = st["cfg"]; L = st["L"]
        s_syn, s_non = parse_version(version)
        rng = se.rep_rng(cfg["seed"], part, version, rep)
        cov = st["covered"].copy(); regions = []
        if st["tf"] is not None:
            a, b = st["tf"]; regions.append(("TF", a, b)); cov[max(0, a - MIN_GAP):b + MIN_GAP] = False
        for s in se.choose_windows(rng, cov, WIN, N_RANDOM_WIN, MIN_GAP):
            regions.append(("W%d" % WIN, s, s + WIN))
        planted = np.zeros(L, bool)
        if version != "null":
            for _, a, b in regions:
                planted[a:b] = True
        site_cat = rng.choice(len(st["model"].cat_rates), size=L, p=st["model"].cat_probs)
        states = se.simulate_states(st["nodes"], st["model"], site_cat, planted, s_syn, s_non, st["tau"], rng)
        strings = se.states_to_strings(states, st["gap"])
        tmp = tempfile.mkdtemp(prefix="syn_", dir=cfg["work"])
        try:
            write_synplot_inputs(tmp, strings, st["order"], st["pairs"])
            plot = run_synplot2(cfg["synplot2"], tmp, len(st["pairs"]))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        assert plot.shape[0] == L, "plot rows %d != codons %d" % (plot.shape[0], L)
        rec = dict(part=part, version=version, rep=rep, ok=True, hash=sha(strings, st["order"]),
                   R=float(plot[:, 2].mean() / math.sqrt((plot[:, 3] ** 2).mean())),
                   regions=[dict(name=n, a=a, b=b, **region_stat(plot, a, b)) for n, a, b in regions])
        for w in (15, 25):
            z = scan(plot, st["covered"], w); rec["zmax%d" % w] = float(np.nanmax(z))
            rec["n_ge3_%d" % w] = int(np.nansum(z >= 3))
        if cfg.get("div"):
            rec.update(divergence_stats(strings, st["order"], seed=rep))
        if keep:
            d = os.path.join(cfg["out"], "aln", part, version.replace(":", "_")); os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "rep_%03d.fasta" % rep), "w") as fh:
                for n in st["order"]:
                    fh.write(">%s\n%s\n" % (n, strings[n]))
        rec["sec"] = round(time.time() - t0, 2)
        return rec
    except Exception as e:      # recorded, never silently dropped
        return dict(part=part, version=version, rep=rep, ok=False, error=repr(e)[:400])


# ------------------------------------------------------------------ stages
def cfg_load(a):
    return json.load(open(a.config))


def stage_fit(a):
    root = a.project; out = dict(project=root, seed=a.seed, ncat=4, synplot2=os.path.join(root, "99_vendor_synplot2/synplot2_macos_arm64"),
                                 work=a.work, out=a.out, fit={})
    for part, spec in PARTS.items():
        if "fit_as" in spec:
            continue
        stem = part + ("_mgI" if os.path.exists(os.path.join(a.fit_dir, part + "_mgI.iqtree")) else "_mg")
        txt = open(os.path.join(a.fit_dir, stem + ".iqtree")).read()
        tab = re.search(r"Category\s+Relative_rate\s+Proportion\n((?:\s*\d+\s+[0-9.eE+-]+\s+[0-9.eE+-]+\n)+)", txt)
        cr = cp = None
        if tab:
            rows = [l.split() for l in tab.group(1).strip().split("\n")]
            cr = [float(r[1]) for r in rows]; cp = [float(r[2]) for r in rows]
        g = lambda pat: float(re.search(pat, txt).group(1))
        real = read_fasta(os.path.join(root, spec["aln"])); cnt = np.zeros((3, 4))
        for s in real.values():
            for j in range(0, len(s), 3):
                c = s[j:j + 3]
                if c in se.S_INDEX:
                    for p in range(3):
                        cnt[p, se.NT.index(c[p])] += 1
        out["fit"][part] = dict(kappa=g(r"kappa\): ([0-9.eE+-]+)"), omega=g(r"omega\): ([0-9.eE+-]+)"),
                                alpha=g(r"Gamma shape alpha: ([0-9.eE+-]+)"), pi_pos=(cnt / cnt.sum(1, keepdims=True)).tolist(),
                                sim_tree=os.path.abspath(os.path.join(a.fit_dir, stem + ".treefile")), tau=1.0, fit_stem=stem,
                                cat_rates=cr, cat_probs=cp,
                                loglik=g(r"Log-likelihood of the tree: ([0-9.eE+-]+)"))
    os.makedirs(a.out, exist_ok=True); json.dump(out, open(a.config, "w"), indent=1)
    for p, f in out["fit"].items():
        print("%-10s fit=%s kappa %.3f omega %.4f alpha %.3f  rate classes: %s" % (p, f["fit_stem"], f["kappa"], f["omega"], f["alpha"],
              None if f["cat_rates"] is None else [(round(r, 4), round(q, 4)) for r, q in zip(f["cat_rates"], f["cat_probs"])]))


def _pool(a):
    import multiprocessing as mp
    return mp.get_context("spawn").Pool(a.workers)


def _collect(a, tasks, outfile):
    done = set()
    if os.path.exists(outfile):
        for l in open(outfile):
            r = json.loads(l)
            if r.get("ok"):
                done.add((r["part"], r["version"], r["rep"]))
    todo = [t for t in tasks if (t[1], t[2], t[3]) not in done]
    print("tasks: %d total, %d already done, %d to run" % (len(tasks), len(done), len(todo)), flush=True)
    errs = 0; n = 0; t0 = time.time()
    with _pool(a) as pool, open(outfile, "a") as fh:
        for r in pool.imap_unordered(one_replicate, todo, chunksize=1):
            fh.write(json.dumps(r) + "\n"); fh.flush(); n += 1; errs += (not r.get("ok"))
            if n % 50 == 0 or n == len(todo):
                print("  %d/%d done, %d errors, %.0fs" % (n, len(todo), errs, time.time() - t0), flush=True)
            if not r.get("ok") and errs <= 3:
                print("  ERROR", r, flush=True)
    return errs


def stage_calibrate(a):
    cfg = cfg_load(a); root = cfg["project"]
    for part in PRIMARY:
        real = read_fasta(os.path.join(root, PARTS[part]["aln"])); order = list(real)
        d_real = divergence_stats(real, order)["mean_pdist"]; fp = cfg["fit"][part]; tau = fp.get("tau", 1.0)
        for it in range(8):
            fp["tau"] = tau; json.dump(cfg, open(a.config, "w"), indent=1); _STATE.clear()
            ds = []
            for rep in range(4):
                st = get_state(a.config, part); rng = se.rep_rng(cfg["seed"], part, "calib", it, rep)
                sc = rng.choice(len(st["model"].cat_rates), size=st["L"], p=st["model"].cat_probs)
                S = se.simulate_states(st["nodes"], st["model"], sc, np.zeros(st["L"], bool), 1, 1, tau, rng)
                ds.append(divergence_stats(se.states_to_strings(S, st["gap"]), st["order"], seed=rep)["mean_pdist"])
            d_sim = float(np.mean(ds)); ratio = d_real / d_sim
            print("%-10s iter %d tau %.4f  p-dist sim %.4f real %.4f ratio %.4f" % (part, it, tau, d_sim, d_real, ratio), flush=True)
            if abs(ratio - 1) < 0.01:
                break
            tau *= ratio
        fp["tau"] = tau
    json.dump(cfg, open(a.config, "w"), indent=1)


def stage_validate(a):
    cfg = cfg_load(a); cfg["div"] = True; cfgv = a.config + ".val.json"; json.dump(cfg, open(cfgv, "w"))
    root = cfg["project"]; tasks = [(cfgv, p, "null", r, False) for p in PARTS for r in range(a.reps)]
    outfile = os.path.join(a.out, "validate.jsonl")
    if _collect(a, tasks, outfile):
        sys.exit("validate had errors")
    rows = [json.loads(l) for l in open(outfile)]; res = {}
    print("\n%-10s | %-22s | %-22s | %s" % ("partition", "R: sim mean (sd) [min,max]", "R real (logged / re-derived)", "p-dist sim | real ; invariant-codon frac sim | real"))
    for p in PARTS:
        rr = [r for r in rows if r["part"] == p and r["ok"]]
        R = np.array([r["R"] for r in rr]); pd_ = np.mean([r["mean_pdist"] for r in rr]); inv = np.mean([r["invariant_codon_frac"] for r in rr])
        real = load_real(root, p); dr = divergence_stats(real, list(real))
        res[p] = dict(R_sim_mean=R.mean(), R_sim_sd=R.std(ddof=1), R_min=R.min(), R_max=R.max(), R_logged=logged_R(root, p),
                      R_rederived=read_real_R(root, p), pdist_sim=pd_, pdist_real=dr["mean_pdist"], inv_sim=inv, inv_real=dr["invariant_codon_frac"], n=len(rr))
        x = res[p]
        print("%-10s | %.4f (%.4f) [%.3f,%.3f] | %.4f / %.4f | %.4f | %.4f ; %.3f | %.3f" % (p, x["R_sim_mean"], x["R_sim_sd"], x["R_min"], x["R_max"],
              x["R_logged"], x["R_rederived"], x["pdist_sim"], x["pdist_real"], x["inv_sim"], x["inv_real"]))
    json.dump(res, open(os.path.join(a.out, "validate_summary.json"), "w"), indent=1)


def stage_run(a):
    cfg = cfg_load(a); os.makedirs(a.out, exist_ok=True)
    cfg["out"] = a.out; a.config = os.path.join(a.out, "config_run.json"); json.dump(cfg, open(a.config, "w"), indent=1)
    versions = ["null"] + ["syn:%g" % s for s in SYN_LEVELS] + ["prot:%g" % s for s in PROT_LEVELS]
    if a.versions:
        versions = a.versions.split(",")
    keep = set(a.keep_aln.split(",")) if a.keep_aln else set()
    tasks = [(a.config, p, v, r, v in keep) for p in a.partitions.split(",") for v in versions for r in range(a.reps)]
    errs = _collect(a, tasks, os.path.join(a.out, "study.jsonl"))
    print("finished with %d errors" % errs); sys.exit(1 if errs else 0)


def stage_phipack(a):
    cfg = cfg_load(a); import glob
    exe = shutil.which("Phi") or sys.exit("Phi not on PATH")
    jobs = []
    for p in a.partitions.split(","):
        fs = sorted(glob.glob(os.path.join(a.out, "aln", p, a.version.replace(":", "_"), "rep_*.fasta")))[: a.reps]
        if len(fs) < a.reps:
            sys.exit("only %d saved alignments for %s, need %d (run the study with --keep-aln %s and enough --reps)" % (len(fs), p, a.reps, a.version))
        jobs += fs
    jobs.sort(key=lambda f: -os.path.getsize(f))          # longest first, for load balance
    done = set()
    outp = os.path.join(a.out, "phipack_%s.jsonl" % a.version.replace(":", "_"))
    if os.path.exists(outp):
        done = {json.loads(l)["file"] for l in open(outp) if json.loads(l).get("ok")}
    jobs = [j for j in jobs if j not in done]
    print("PhiPack on %d alignments (%d already done)" % (len(jobs), len(done)), flush=True)
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(a.workers) as pool, open(os.path.join(a.out, "phipack_%s.jsonl" % a.version.replace(":", "_")), "a") as fh:
        for n, r in enumerate(pool.imap_unordered(_phi_one, [(exe, j, cfg["work"]) for j in jobs], chunksize=1), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if n % 10 == 0 or n == len(jobs):
                print("  %d/%d PhiPack runs done" % (n, len(jobs)), flush=True)


def _phi_one(t):
    exe, path, work = t
    d = tempfile.mkdtemp(prefix="phi_", dir=work)
    try:
        r = subprocess.run([exe, "-f", os.path.abspath(path), "-t", "D", "-p", "1000", "-o"], cwd=d, capture_output=True, text=True, timeout=3600)
        txt = open(os.path.join(d, "Phi.log")).read() if os.path.exists(os.path.join(d, "Phi.log")) else r.stdout
        g = lambda pat: (lambda m: float(m.group(1)) if m else None)(re.search(pat, txt, re.M))
        return dict(file=path, ok=r.returncode == 0, NSS=g(r"^NSS:\s+([0-9.eE+-]+)"), MaxChi2=g(r"^Max Chi\^2:\s+([0-9.eE+-]+)"),
                    PHI_perm=g(r"^PHI \(Permutation\):\s+([0-9.eE+-]+)"), PHI_normal=g(r"^PHI \(Normal\):\s+([0-9.eE+-]+)"))
    except Exception as e:
        return dict(file=path, ok=False, error=repr(e)[:300])
    finally:
        shutil.rmtree(d, ignore_errors=True)


def stage_stressconfig(a):
    """Write a config whose site-rate distribution is deliberately MORE heterogeneous than the fit (gamma shape halved, invariant fraction doubled),
    to test whether understated heterogeneity could explain a null result.  Branch lengths, kappa, omega are unchanged."""
    cfg = cfg_load(a)
    for part, fp in cfg["fit"].items():
        cr, cp = np.array(fp["cat_rates"]), np.array(fp["cat_probs"])
        p0 = float(cp[cr == 0].sum()); p0s = min(2 * p0, 0.5); ncat = int((cr > 0).sum())
        g = se.gamma_category_rates(fp["alpha"] / 2.0, ncat)
        fp["cat_rates"] = [0.0] + [float(x) / (1 - p0s) for x in g]; fp["cat_probs"] = [p0s] + [(1 - p0s) / ncat] * ncat
        fp["stress"] = dict(alpha=fp["alpha"] / 2.0, pinv=p0s, pinv_fit=p0)
        print("%-10s fitted alpha %.3f pinv %.4f  ->  stress alpha %.3f pinv %.4f" % (part, fp["alpha"], p0, fp["alpha"] / 2, p0s))
    json.dump(cfg, open(a.out_config, "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["fit", "calibrate", "validate", "run", "phipack", "stressconfig"]); ap.add_argument("--out-config", default="sim_config_stress.json")
    ap.add_argument("--project", default=os.path.dirname(HERE)); ap.add_argument("--config", default="sim_config.json")
    ap.add_argument("--fit-dir", default="simwork/fit"); ap.add_argument("--work", default="simwork/tmp")
    ap.add_argument("--out", default="sim_out"); ap.add_argument("--seed", type=int, default=20261122)
    ap.add_argument("--reps", type=int, default=100); ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--partitions", default="nsP123,nsP4,structural"); ap.add_argument("--keep-aln", default="null")
    ap.add_argument("--version", default="null"); ap.add_argument("--versions", default="", help="run: comma list, default all 8")
    a = ap.parse_args(); os.makedirs(a.work, exist_ok=True); os.makedirs(a.out, exist_ok=True)
    a.work = os.path.abspath(a.work); a.out = os.path.abspath(a.out); a.config = os.path.abspath(a.config); a.project = os.path.abspath(a.project)
    {"fit": stage_fit, "calibrate": stage_calibrate, "validate": stage_validate, "run": stage_run, "phipack": stage_phipack, "stressconfig": stage_stressconfig}[a.stage](a)


if __name__ == "__main__":
    main()
