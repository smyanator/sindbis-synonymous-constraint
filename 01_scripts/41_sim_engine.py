#!/usr/bin/env python3
"""
41_sim_engine.py -- codon-model alignment simulator for the Sindbis_JEI null/power study.

Replaces the draft 40_simulate_three_versions.py, which must not be used.

MODEL  Muse-Gaut-type codon model over the 61 sense codons (stop codons are not states, so
they can never appear).  For codons differing at exactly one nucleotide:
      q_ij = pi_pos[nt_j] * (kappa if transition else 1) * (omega if nonsynonymous else 1)
Stationary codon frequencies are proportional to the product of the 3 position-specific
nucleotide frequencies (F3X4); the process is reversible.  Q is scaled so the BASE process has
1 expected substitution per codon per unit time (branch lengths = substitutions per codon).
Planted constraint rescales ONE rate class of the same normalised matrix (the normalising
constant is NOT recomputed):
      synonymous constraint : synonymous rates x s_syn   (s_syn = true obs/exp of syn changes)
      protein-level constraint : omega x s_non
Site heterogeneity: discrete gamma (ncat categories, mean 1, shape alpha), optionally with a rate-0 invariant
class, taken from the IQ-TREE fit (cat_rates / cat_probs).  A rate-0 class gives P = identity, so it needs no special case.
"""
import hashlib
import numpy as np

BASES = "TCAG"
AA64 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
ALL_CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]
CODON2AA = dict(zip(ALL_CODONS, AA64))
SENSE = [c for c in ALL_CODONS if CODON2AA[c] != "*"]
assert len(SENSE) == 61
S_INDEX = {c: i for i, c in enumerate(SENSE)}
NT = "ACGT"
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def dinuc_selection(phi_cpg=1.0, phi_upa=1.0):
    """Per-codon selection factor from the CpG and UpA dinucleotides inside the codon."""
    f = np.ones(61)
    for i, c in enumerate(SENSE):
        n_cpg = sum(1 for p in (0, 1) if c[p:p + 2] == "CG")
        n_upa = sum(1 for p in (0, 1) if c[p:p + 2] == "TA")
        f[i] = (phi_cpg ** n_cpg) * (phi_upa ** n_upa)
    return f


def codon_stationary(pi_pos, fsel=None):
    pi_pos = np.asarray(pi_pos, float)
    pi = np.array([np.prod([pi_pos[p, NT.index(c[p])] for p in range(3)]) for c in SENSE])
    if fsel is not None:
        pi = pi * np.asarray(fsel, float)
    return pi / pi.sum()


def rate_parts(pi_pos, kappa):
    pi_pos = np.asarray(pi_pos, float)
    Rsyn = np.zeros((61, 61)); Rnon = np.zeros((61, 61))
    for i, ci in enumerate(SENSE):
        for j, cj in enumerate(SENSE):
            if i == j:
                continue
            diff = [p for p in range(3) if ci[p] != cj[p]]
            if len(diff) != 1:
                continue
            p = diff[0]
            r = pi_pos[p, NT.index(cj[p])] * (kappa if (ci[p], cj[p]) in TRANSITIONS else 1.0)
            (Rsyn if CODON2AA[ci] == CODON2AA[cj] else Rnon)[i, j] = r
    return Rsyn, Rnon


def gamma_category_rates(alpha, ncat):
    from scipy.stats import gamma as G
    if ncat == 1 or not np.isfinite(alpha):
        return np.ones(1)
    edges = G.ppf(np.linspace(0, 1, ncat + 1), a=alpha, scale=1.0 / alpha)
    cdf1 = G.cdf(edges, a=alpha + 1, scale=1.0 / alpha)
    rates = ncat * np.diff(cdf1)
    return rates / rates.mean()


class CodonModel:
    def __init__(self, pi_pos, kappa, omega, alpha, ncat=4, cat_rates=None, cat_probs=None,
                 phi_cpg=1.0, phi_upa=1.0):
        self.pi_pos = np.asarray(pi_pos, float)
        self.kappa, self.omega, self.alpha, self.ncat = float(kappa), float(omega), float(alpha), int(ncat)
        self.phi_cpg, self.phi_upa = float(phi_cpg), float(phi_upa)
        self.fsel = dinuc_selection(self.phi_cpg, self.phi_upa)
        self.pi = codon_stationary(self.pi_pos, self.fsel)
        self.Rsyn, self.Rnon = rate_parts(self.pi_pos, self.kappa)
        self.Rsyn = self.Rsyn * self.fsel[None, :]      # q_ij -> q_ij * f_j, still reversible
        self.Rnon = self.Rnon * self.fsel[None, :]
        self.c0 = float((self.pi * (self.Rsyn + self.omega * self.Rnon).sum(1)).sum())
        if cat_rates is None:
            self.cat_rates = gamma_category_rates(self.alpha, self.ncat)
            self.cat_probs = np.full(len(self.cat_rates), 1.0 / len(self.cat_rates))
        else:      # fitted table from IQ-TREE (may include a rate-0 invariant class); mean rate must be ~1
            self.cat_rates = np.asarray(cat_rates, float)
            self.cat_probs = np.asarray(cat_probs, float) / np.sum(cat_probs)
            assert abs(float((self.cat_rates * self.cat_probs).sum()) - 1.0) < 2e-3, "category rates do not average to 1"
        self._eig = {}

    def Q(self, s_syn=1.0, s_non=1.0):
        off = (s_syn * self.Rsyn + self.omega * s_non * self.Rnon) / self.c0
        Q = off.copy(); Q[np.diag_indices(61)] = -off.sum(1)
        return Q

    def eig(self, s_syn=1.0, s_non=1.0):
        key = (round(s_syn, 12), round(s_non, 12))
        if key not in self._eig:
            Q = self.Q(s_syn, s_non); dh = np.sqrt(self.pi)
            S = (dh[:, None] * Q) / dh[None, :]; S = 0.5 * (S + S.T)
            lam, U = np.linalg.eigh(S)
            self._eig[key] = (lam, U, dh)
        return self._eig[key]

    def P(self, t, s_syn=1.0, s_non=1.0, rate=1.0):
        lam, U, dh = self.eig(s_syn, s_non)
        M = (U * np.exp(lam * t * rate)[None, :]) @ U.T
        P = np.clip((M / dh[:, None]) * dh[None, :], 0.0, None)
        return P / P.sum(1, keepdims=True)


def parse_newick(text):
    """nodes: list of dict(parent, children, name, length); node 0 = root."""
    s = "".join(text.split()).rstrip(";")
    nodes, stack, i = [], [], 0

    def new(parent):
        nodes.append({"parent": parent, "children": [], "name": "", "length": 0.0})
        if parent is not None:
            nodes[parent]["children"].append(len(nodes) - 1)
        return len(nodes) - 1

    cur = new(None)
    while i < len(s):
        ch = s[i]
        if ch == "(":
            stack.append(cur); cur = new(cur); i += 1
        elif ch == ",":
            cur = new(stack[-1]); i += 1
        elif ch == ")":
            cur = stack.pop(); i += 1; j = i
            while j < len(s) and s[j] not in ":,();":
                j += 1
            nodes[cur]["name"] = s[i:j]; i = j
        elif ch == ":":
            j = i + 1
            while j < len(s) and s[j] not in ",();":
                j += 1
            nodes[cur]["length"] = float(s[i + 1:j]); i = j
        else:
            j = i
            while j < len(s) and s[j] not in ":,();":
                j += 1
            nodes[cur]["name"] = s[i:j]; i = j
    return nodes


def leaf_names(nodes):
    return [n["name"] for n in nodes if not n["children"]]


def simulate_states(nodes, model, site_cat, site_planted, s_syn, s_non, branch_scale, rng):
    n = len(site_cat)
    state = {0: rng.choice(61, size=n, p=model.pi)}
    classes = []
    for c in range(len(model.cat_rates)):
        for planted in (False, True):
            idx = np.where((site_cat == c) & (site_planted == planted))[0]
            if idx.size:
                classes.append((idx, model.cat_rates[c], planted))
    order = [0]
    for u in order:
        order.extend(nodes[u]["children"])
    for u in order[1:]:
        t = nodes[u]["length"] * branch_scale
        par = state[nodes[u]["parent"]]
        child = np.empty(n, dtype=np.int64)
        for idx, r, planted in classes:
            P = model.P(t, s_syn if planted else 1.0, s_non if planted else 1.0, r)
            cum = np.cumsum(P, axis=1)
            child[idx] = np.minimum((cum[par[idx]] < rng.random(idx.size)[:, None]).sum(1), 60)
        state[u] = child
    return {nodes[u]["name"]: state[u] for u in range(len(nodes)) if not nodes[u]["children"]}


def states_to_strings(states, gap_mask=None):
    out = {}
    for name, st in states.items():
        codons = [SENSE[k] for k in st]
        if gap_mask is not None and name in gap_mask:
            codons = ["---" if g else c for c, g in zip(codons, gap_mask[name])]
        out[name] = "".join(codons)
    return out


def rep_rng(master_seed, *keys):
    h = hashlib.sha256(("|".join(map(str, (master_seed,) + keys))).encode()).digest()
    return np.random.default_rng(int.from_bytes(h[:8], "little"))


def choose_windows(rng, covered, width, n_windows, min_gap):
    ok = np.convolve(covered.astype(int), np.ones(width, int), "valid") == width
    starts = np.where(ok)[0]; chosen = []
    for _ in range(20000):
        if len(chosen) == n_windows or starts.size == 0:
            break
        s = int(rng.choice(starts))
        if all(abs(s - c) >= width + min_gap for c in chosen):
            chosen.append(s)
    return sorted(chosen)


def prune_tree(nodes, drop):
    """Remove the named leaves and collapse the unary nodes this leaves behind (merging branch lengths),
    so every path length between two KEPT leaves is unchanged.  Returns a fresh node list (root = 0)."""
    drop = set(drop)

    def build(u):
        n = nodes[u]
        if not n["children"]:
            return None if n["name"] in drop else dict(name=n["name"], length=n["length"], kids=[])
        kids = [k for k in (build(c) for c in n["children"]) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            kids[0]["length"] += n["length"]
            return kids[0]
        return dict(name=n["name"], length=n["length"], kids=kids)

    root = build(0)
    out = []

    def emit(d, parent):
        idx = len(out)
        out.append({"parent": parent, "children": [], "name": d["name"], "length": d["length"]})
        if parent is not None:
            out[parent]["children"].append(idx)
        for k in d["kids"]:
            emit(k, idx)

    emit(root, None)
    return out


def path_length(nodes, a, b):
    """Branch-length distance between node indices a and b."""
    anc, u, d = {}, a, 0.0
    while u is not None:
        anc[u] = d; d += nodes[u]["length"]; u = nodes[u]["parent"]
    u, d = b, 0.0
    while u not in anc:
        d += nodes[u]["length"]; u = nodes[u]["parent"]
    return d + anc[u]
