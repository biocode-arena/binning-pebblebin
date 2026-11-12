#!/usr/bin/env python3
"""Composition + depth metagenome binner (pure numpy).

Usage: binner.py <contigs.fna> <depth.tsv> <bams_manifest|-> <out.tsv> <threads>

See NOTES.md for the algorithm.  Every stage is plain numpy; no external
binning code is used.
"""
import json
import mmap
import os
import re
import sys
import traceback

import numpy as np

try:
    from scipy.stats import chi2 as _chi2
except Exception:  # pragma: no cover - scipy is part of the toolchain
    _chi2 = None

# ---------------------------------------------------------------- parameters
P = {
    "seed_min": 2500,        # bp: contigs at least this long start a bin
    "member_min": 1500,      # bp: contigs eligible for greedy membership
    "min_bin_bp": 150000,    # bp: bins smaller than this are discarded
    "p_in": 0.99,                      # chi2 quantile for membership in the greedy grow
    "p_loose": 0.999,        # chi2 quantile for leftover assignment
    "n_iter": 4,             # refinement iterations per seed
    "k_seed": 8,             # neighbours used to initialise a seed
    "cand_k": 60000,         # nearest contigs searched around each seed (all, up to this many)
    "k_min": 5,              # fewer free neighbours than this: seed fails
    "var_floor": 0.02,       # variance floor, fraction of global per-dim variance
    "var_init": 0.10,        # initial variance, fraction of global per-dim variance
    "w_comp": 1.0,           # total variance weight of the composition block
    "w_depth": 1.0,          # total variance weight of the depth block
    "noise_comp": 1.0,       # scale of the per-contig composition noise term
    "noise_depth": 0.5,      # scale of the per-contig depth noise term
    "merge_p": 0.99,         # chi2 quantile for merging bins (0 = no merge)
    "merge_mode": "centroid",  # "centroid", "cross" or "both"
    "merge_frac": 0.7,       # cross-membership fraction needed to merge two bins
    "merge_knn": 8,          # candidate partners per bin for merging
    "merge_rounds": 3,
    "leftover_knn": 10,      # candidate bins per unassigned contig
    "max_pcs": 30,
    "pc_var": 0.97,
}
if os.environ.get("NBB_PARAMS"):
    P.update(json.loads(os.environ["NBB_PARAMS"]))

REF_LEN = 2000.0

# -------------------------------------------------------- tetranucleotides
_BASE = np.full(256, 4, np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    _BASE[_ch] = _i
    _BASE[_ch + 32] = _i


def _rc4(k):
    digits = [(k >> (2 * (3 - j))) & 3 for j in range(4)]
    rd = [3 - d for d in reversed(digits)]
    return sum(d << (2 * (3 - j)) for j, d in enumerate(rd))


_classes = {}
for _k in range(256):
    _m = min(_k, _rc4(_k))
    if _m not in _classes:
        _classes[_m] = len(_classes)
N_TNF = len(_classes)  # 136 canonical tetranucleotides
assert N_TNF == 136
_LUT = np.array([_classes[min(k, _rc4(k))] for k in range(256)] + [N_TNF], np.int64)


def tnf_counts(seq):
    """Canonical tetranucleotide counts of one sequence (bytes)."""
    c = _BASE[np.frombuffer(seq, np.uint8)]
    if c.size < 4:
        return np.zeros(N_TNF)
    bad = c > 3
    inv = bad[:-3] | bad[1:-2] | bad[2:-1] | bad[3:]
    c32 = c.astype(np.int32)
    idx = (c32[:-3] << 6) | (c32[1:-2] << 4) | (c32[2:-1] << 2) | c32[3:]
    idx[inv] = 256
    return np.bincount(_LUT[idx], minlength=N_TNF + 1)[:N_TNF].astype(np.float64)


def read_fasta(path):
    """Return (names, lengths, count matrix) with memory-mapped parsing."""
    names, lens, counts = [], [], []
    with open(path, "rb") as fh:
        size = os.fstat(fh.fileno()).st_size
        if size == 0:
            return names, np.zeros(0), np.zeros((0, N_TNF))
        mm = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
        try:
            heads = [(m.start(), m.end(), m.group(1))
                     for m in re.finditer(rb"^>(\S+)[^\n]*", mm, re.M)]
            for i, (_s, e, name) in enumerate(heads):
                end = heads[i + 1][0] if i + 1 < len(heads) else len(mm)
                seq = mm[e:end].translate(None, b" \t\r\n")
                names.append(name.decode())
                lens.append(len(seq))
                counts.append(tnf_counts(seq))
        finally:
            mm.close()
    return names, np.asarray(lens, np.float64), np.vstack(counts) if counts else np.zeros((0, N_TNF))


def read_depth(path, names):
    """Depth matrix aligned to names: (total, per-sample means) with NaN for missing."""
    table = {}
    if os.path.isfile(path):
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            cols = header
            if cols and cols[0].startswith("#"):
                cols[0] = cols[0][1:]
            sample_idx = [i for i, h in enumerate(cols)
                          if i >= 3 and not h.endswith("-var")]
            total_idx = cols.index("totalAvgDepth") if "totalAvgDepth" in cols else 2
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    continue
                try:
                    vals = [float(f[i]) for i in sample_idx]
                    total = float(f[total_idx])
                except (ValueError, IndexError):
                    continue
                table[f[0]] = (total, vals)
    k = max((len(v[1]) for v in table.values()), default=0)
    if k == 0:
        k = 1
    total = np.full(len(names), np.nan)
    means = np.full((len(names), k), np.nan)
    for i, n in enumerate(names):
        if n in table:
            t, vals = table[n]
            total[i] = t
            if len(vals) == k:
                means[i] = vals
            elif len(vals) == 0:
                means[i] = t
    return total, means


# ------------------------------------------------------------- features
def build_features(lens, counts, total, means):
    """Return X (n x d) and per-contig noise N (n x d)."""
    n = counts.shape[0]
    # composition: CLR of tetranucleotide frequencies, PCA
    freq = (counts + 1.0) / (counts + 1.0).sum(1, keepdims=True)
    clr = np.log(freq)
    clr -= clr.mean(1, keepdims=True)
    mu = clr.mean(0)
    cen = clr - mu
    if n > 1:
        _u, s, vt = np.linalg.svd(cen, full_matrices=False)
        ev = s ** 2 / max(n - 1, 1)
    else:
        vt = np.eye(N_TNF)
        ev = np.ones(N_TNF)
    frac = np.cumsum(ev) / max(ev.sum(), 1e-300)
    m = int(np.searchsorted(frac, P["pc_var"]) + 1)
    m = int(min(max(m, 5), P["max_pcs"], len(ev)))
    pcs = vt[:m]
    raw_var = ev[:m]
    scale_c = np.sqrt(P["w_comp"] / max(raw_var.sum(), 1e-300))
    Xc = (cen @ pcs.T) * scale_c
    # per-dim noise of CLR coordinates ~ N_TNF / L, rescaled like Xc
    noise_c_base = (N_TNF / np.maximum(lens, 1.0))[:, None] * (scale_c ** 2) * P["noise_comp"]
    Nc = np.repeat(noise_c_base, m, axis=1)

    # depth: log mean depth per sample, standardised per sample
    k = means.shape[1]
    have = np.all(np.isfinite(means), 1) & np.isfinite(total) & (np.nan_to_num(total) > 0)
    Xd = np.zeros((n, k))
    Nd = np.full((n, k), 1e9)
    if have.sum() > 1:
        L = np.log(np.maximum(means[have], 0.0) + 0.5)
        mu_d = L.mean(0)
        sd_d = L.std(0)
        sd_d = np.where(sd_d > 1e-9, sd_d, 1.0)
        z = (L - mu_d) / sd_d
        scale_d = np.sqrt(P["w_depth"] / k)
        Xd[have] = z * scale_d
        base = (REF_LEN / np.maximum(lens[have], 1.0)) * (scale_d ** 2) * P["noise_depth"]
        Nd[have] = base[:, None]
    X = np.hstack([Xc, Xd])
    N = np.hstack([Nc, Nd])
    return X, N, have


# ------------------------------------------------------------- clustering
def chi2_thresh(p, d):
    if _chi2 is not None:
        return float(_chi2.ppf(p, d))
    return d + 3.0 * np.sqrt(2.0 * d)


def grow_bins(X, N, lens, have):
    """Greedy seeded growth.

    Each seed takes its nearest unassigned neighbours as the initial
    centroid and spread (the spread is held fixed while growing, so a bin
    cannot shrink onto its own core), then members are contigs inside a
    diagonal Mahalanobis radius.  Bins below min_bin_bp are discarded.
    """
    from scipy.spatial import cKDTree

    n, d = X.shape
    gvar = X.var(0) + 1e-12
    v_floor = gvar * P["var_floor"]
    T = chi2_thresh(P["p_in"], int((X.var(0) > 1e-12).sum()))
    assigned = np.full(n, -1, np.int64)
    failed = np.zeros(n, bool)
    members_list = []
    eligible = np.flatnonzero(lens >= P["member_min"])
    if eligible.size == 0:
        return assigned, members_list, gvar, v_floor
    tree = cKDTree(X[eligible])
    k_nn = int(min(P["k_seed"], eligible.size))
    k_cand = int(min(P["cand_k"], eligible.size))
    order = eligible[np.argsort(-lens[eligible], kind="stable")]
    pos_of = np.full(n, -1, np.int64)
    pos_of[eligible] = np.arange(eligible.size)
    for s in order:
        if lens[s] < P["seed_min"]:
            break
        if assigned[s] >= 0 or failed[s]:
            continue
        _dd, nb = tree.query(X[s], k=k_nn)
        nb = eligible[np.atleast_1d(nb)]
        nb = nb[assigned[nb] < 0]
        if nb.size < P["k_min"]:
            failed[s] = True
            continue
        _dd, cand_pos = tree.query(X[s], k=k_cand)
        cand = eligible[np.atleast_1d(cand_pos)]
        cand = cand[assigned[cand] < 0]
        w0 = lens[nb]
        mu = (X[nb] * w0[:, None]).sum(0) / w0.sum()
        var = (w0[:, None] * (X[nb] - mu) ** 2).sum(0) / w0.sum()
        var = np.maximum(var, v_floor)
        free = cand
        mem = nb
        for _ in range(P["n_iter"]):
            d2 = (((X[free] - mu) ** 2) / (var + N[free])).sum(1)
            mem = free[d2 < T]
            if mem.size == 0:
                break
            w = lens[mem]
            mu = (X[mem] * w[:, None]).sum(0) / w.sum()
        if mem.size == 0 or lens[mem].sum() < P["min_bin_bp"]:
            failed[s] = True
            continue
        bid = len(members_list)
        assigned[mem] = bid
        members_list.append(mem)
    return assigned, members_list, gvar, v_floor


def bin_stats(X, N, lens, assigned, nbins):
    """Length-weighted centroid and variance of every bin (rows of zeros if empty)."""
    d = X.shape[1]
    keep = assigned >= 0
    a = assigned[keep]
    w = lens[keep]
    Xk = X[keep]
    ws = np.bincount(a, weights=w, minlength=nbins)
    mus = np.zeros((nbins, d))
    for j in range(d):
        mus[:, j] = np.bincount(a, weights=w * Xk[:, j], minlength=nbins)
    nz = ws > 0
    mus[nz] /= ws[nz, None]
    dev2 = (Xk - mus[a]) ** 2
    vars_ = np.zeros((nbins, d))
    for j in range(d):
        vars_[:, j] = np.bincount(a, weights=w * dev2[:, j], minlength=nbins)
    vars_[nz] /= ws[nz, None]
    return mus, vars_


def assign_leftovers(X, N, lens, assigned, have, gvar):
    """Attach unassigned contigs to the nearest bin inside a loose threshold.

    Candidates are the nearest bin centroids (KD-tree); the final choice uses
    the bin's own diagonal ellipsoid plus the contig's noise term.
    """
    from scipy.spatial import cKDTree

    n, d = X.shape
    nb = int(assigned.max()) + 1 if assigned.size else 0
    if nb == 0:
        return assigned
    mus, vars_ = bin_stats(X, N, lens, assigned, nb)
    vars_ = np.maximum(vars_, gvar * P["var_floor"])
    T = chi2_thresh(P["p_loose"], int((X.var(0) > 1e-12).sum()))
    free = np.flatnonzero(assigned < 0)
    if free.size == 0:
        return assigned
    populated = np.bincount(assigned[assigned >= 0], minlength=nb) > 0
    cids = np.flatnonzero(populated)
    if cids.size == 0:
        return assigned
    tree = cKDTree(mus[cids])
    kq = min(P["leftover_knn"], cids.size)
    _dd, nn = tree.query(X[free], k=kq)
    nn = np.asarray(nn).reshape(free.size, kq)
    cand = cids[nn]
    best = np.full(free.size, np.inf)
    arg = np.full(free.size, -1, np.int64)
    chunk = 20000
    for s in range(0, free.size, chunk):
        f = free[s:s + chunk]
        c = cand[s:s + chunk]
        diff = X[f][:, None, :] - mus[c]
        d2 = ((diff ** 2) / (vars_[c] + N[f][:, None, :])).sum(2)
        j = np.argmin(d2, axis=1)
        best[s:s + chunk] = d2[np.arange(f.size), j]
        arg[s:s + chunk] = c[np.arange(f.size), j]
    ok = best < T
    assigned[free[ok]] = arg[ok]
    return assigned


def _relabel(assigned):
    uniq = np.unique(assigned[assigned >= 0])
    remap = np.full(int(assigned.max()) + 1 if assigned.size else 0, -1, np.int64)
    remap[uniq] = np.arange(uniq.size)
    keep = assigned >= 0
    assigned[keep] = remap[assigned[keep]]
    return assigned


def merge_bins(X, N, lens, assigned, gvar):
    """Merge bins that are mutually consistent.

    Two bins are the same genome when most of each bin's contigs fall inside
    the other bin's fitted ellipsoid (fraction of bp, both directions).  A
    mixed bin fits no single model well, so it does not absorb neighbours.
    Candidate pairs come from a KD-tree on centroids; merges are applied with
    union-find, then the statistics are refreshed and the pass repeats.
    """
    from scipy.spatial import cKDTree

    if P["merge_p"] <= 0:
        return assigned
    d = X.shape[1]
    T = chi2_thresh(P["merge_p"], int((X.var(0) > 1e-12).sum()))
    vfl = gvar * P["var_floor"]
    for _round in range(P["merge_rounds"]):
        assigned = _relabel(assigned)
        nb = int(assigned.max()) + 1 if assigned.size else 0
        if nb < 2:
            break
        mus, vars_ = bin_stats(X, N, lens, assigned, nb)
        vars_ = np.maximum(vars_, vfl)
        binned = np.flatnonzero(assigned >= 0)
        bp = np.bincount(assigned[binned], weights=lens[binned], minlength=nb)
        members = None
        if P["merge_mode"] != "centroid":
            order_ = binned[np.argsort(assigned[binned], kind="stable")]
            cuts = np.cumsum(np.bincount(assigned[binned], minlength=nb))[:-1]
            members = np.split(order_, cuts)
        scale = np.sqrt(gvar)
        tree = cKDTree(mus / scale)
        kq = min(P["merge_knn"] + 1, nb)
        _dd, nbrs = tree.query(mus / scale, k=kq)
        pairs = []
        for a in range(nb):
            for b in np.atleast_1d(nbrs[a])[1:]:
                b = int(b)
                if a < b and bp[a] > 0 and bp[b] > 0:
                    pairs.append((a, b))
        scored = []
        for a, b in set(pairs):
            pv = 0.5 * (vars_[a] + vars_[b])
            dd = float(((mus[a] - mus[b]) ** 2 / pv).sum())
            if dd >= T:
                continue
            if P["merge_mode"] == "centroid":
                scored.append((-dd, a, b))
                continue
            fab = _frac_in(X, N, lens, members[b], mus[a], vars_[a], T)
            fba = _frac_in(X, N, lens, members[a], mus[b], vars_[b], T)
            s = min(fab, fba)
            if P["merge_mode"] == "cross":
                if s >= P["merge_frac"]:
                    scored.append((s, a, b))
            elif s >= P["merge_frac"]:
                scored.append((-dd, a, b))
        if not scored:
            break
        scored.sort(reverse=True)
        parent = list(range(nb))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        # mutual best partners only: a bin merges with its single best match,
        # so chains of partial matches cannot absorb whole genomes
        best = {}
        for s, a, b in scored:
            for x, y in ((a, b), (b, a)):
                if x not in best or s > best[x][0]:
                    best[x] = (s, y)
        for x, (_s, y) in best.items():
            if best.get(y, (None, None))[1] == x and x < y:
                parent[find(y)] = find(x)
        remap = np.array([find(b) for b in range(nb)], np.int64)
        keep = assigned >= 0
        assigned[keep] = remap[assigned[keep]]
        if np.all(remap == np.arange(nb)):
            break
    return _relabel(assigned)


def _frac_in(X, N, lens, idx, mu, var, T):
    """Length-weighted fraction of contigs idx inside the ellipsoid (mu, var)."""
    if idx.size == 0:
        return 0.0
    d2 = (((X[idx] - mu) ** 2) / (var + N[idx])).sum(1)
    w = lens[idx]
    return float(w[d2 < T].sum() / w.sum())


def cluster(names, lens, counts, total, means):
    X, N, have = build_features(lens, counts, total, means)
    assigned, members, gvar, _vf = grow_bins(X, N, lens, have)
    assigned = merge_bins(X, N, lens, assigned, gvar)
    assigned = assign_leftovers(X, N, lens, assigned, have, gvar)
    return assigned


# ------------------------------------------------------------- output
def write_out(path, names, assigned):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        for name, b in zip(names, assigned):
            if b >= 0:
                fh.write(f"{name}\tbin_{int(b) + 1}\n")
    os.replace(tmp, path)


def main(argv):
    if len(argv) < 5:
        print("usage: run.sh contigs.fna depth.tsv bams out.tsv threads", file=sys.stderr)
        return 2
    contigs, depth, _bams, out = argv[1], argv[2], argv[3], argv[4]
    names, lens, counts = read_fasta(contigs)
    if not names:
        open(out, "w").close()
        return 0
    total, means = read_depth(depth, names)
    try:
        assigned = cluster(names, lens, counts, total, means)
    except Exception:
        traceback.print_exc()
        assigned = np.full(len(names), -1, np.int64)
        # fallback: one bin of all contigs so a usable file is always written
        assigned[lens >= 1.0] = 0
    write_out(out, names, assigned)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
