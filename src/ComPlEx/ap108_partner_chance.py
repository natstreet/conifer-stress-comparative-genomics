#!/usr/bin/env python3
"""ap108_partner_chance.py - how often a gene passes the co-expressolog test by chance, for a given
number of tested partners. One comparison per run (cold_needle | cold_root | drought_needle | drought_root).

Networks and the per-pair test are those of the paper's ComPlEx run (complex_py.py, imported unchanged: load_expr,
build_ortho, mutual_rank, density_threshold; density 0.03; R-faithful pool x1 >= 1 and x2 >= 1; hypergeometric P per
direction, p = 1 when overlap <= 1; BH per direction over the pool; co-expressolog = both BH-adjusted P < 0.05).
  1. The test is re-run for every real orthologue pair and must reproduce the committed comparison table
     (results/ComPlEx/<comparison>/RData/comparison_tables/comparison_spruce_pine.tsv) exactly; the script stops otherwise.
  2. Raw-P cut-off per direction t_d = the largest raw P with BH-adjusted P < 0.05 among real pairs (BH is monotone, so a
     real pair is called exactly when p1 <= t1 and p2 <= t2). Random pairs are called by the same rule.
  3. Null, per draw (seed = draw number) and per species side: every real pair (g, h) of gene g is replaced by (g, h'), h' a
     random other-species network node of this comparison in the same network-degree decile as h (degree = neighbourhood
     size in the 3% network), not in g's 27-species orthogroup and not already drawn for g. Same test on (g, h').
  3b. --null family: a gene's real partners are one family (its orthogroup's other-species nodes), which
     resemble each other, so independent random genes may overstate chance for large families. Per draw and species side, each
     orthogroup X is given one random other orthogroup Y (Y != X) with the same number of other-species nodes in this comparison
     and, where >= 2 candidates exist, the same decile of their mean network degree (else same size only; else the nearest size
     with a candidate; --family-match size skips the decile; nearest-size cases are saved as (k, size used)). Every gene of
     X is tested against every other-species node of Y, so paralogues share the random family as they share the real one.
Outputs (results/integration/ap108/): <prefix>_<comparison>.npz (prefix ap108; ap108fam / ap108famsize for --null family
with --family-match size_decile / size) with, per
species side, gene ids, number of tested partners k, observed hit (>= 1 real co-expressolog) and the chance-hit matrix
(genes x draws); <prefix>_<comparison>_validation.tsv.
Usage: python3 ap108_partner_chance.py --comparison cold_needle [--null gene|family] [--draws 100] [--draw-start N] [--repo .]
       [--complex-py ../ComPlEx_python]
"""
import argparse, os, sys, time
import numpy as np, pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--comparison", required=True, choices=["cold_needle", "cold_root", "drought_needle", "drought_root"])
ap.add_argument("--null", default="gene", choices=["gene", "family"])
ap.add_argument("--family-match", default="size_decile", choices=["size_decile", "size"])   # family null: matching rule
ap.add_argument("--draws", type=int, default=100)
ap.add_argument("--draw-start", type=int, default=None)   # chunk: draws [start, start + draws), seeds as in a full run
ap.add_argument("--repo", default=".")
ap.add_argument("--complex-py", default=None)
ap.add_argument("--out", default=None)
a = ap.parse_args()
REPO = os.path.abspath(a.repo)
sys.path.insert(0, os.path.abspath(a.complex_py or os.path.join(REPO, "..", "ComPlEx_python")))
from complex_py import load_expr, build_ortho, mutual_rank, density_threshold   # noqa: E402

TAG = {"cold_needle": ("SCN", "PCN"), "cold_root": ("SCR", "PCR"), "drought_needle": ("SDN", "PDN"), "drought_root": ("SDR", "PDR")}
OUT = a.out or os.path.join(REPO, "results", "integration", "ap108"); os.makedirs(OUT, exist_ok=True)
PRE = "ap108" if a.null == "gene" else ("ap108fam" if a.family_match == "size_decile" else "ap108famsize")
PART = "" if a.draw_start is None else f"_from{a.draw_start}"   # chunks: merge with ap108_merge_parts.py
D0 = a.draw_start or 0
t00 = time.time()
log = lambda *x: print(f"[{(time.time()-t00)/60:6.1f} min]", *x, flush=True)

# ── networks exactly as complex_py.main (paper settings) ────────────────────────────────────────────────────────────
s1t, s2t = TAG[a.comparison]
s1 = load_expr(os.path.join(REPO, "data/expression", f"{s1t}_expression.txt"), 1.0, 2)
s2 = load_expr(os.path.join(REPO, "data/expression", f"{s2t}_expression.txt"), 1.0, 2)
ogt = pd.read_csv(os.path.join(REPO, "doc/genes_ortholog_categories.tsv"), sep="\t")
log("placeholder census:", ogt.groupby("species")["Ortholog_Group"].apply(lambda s: int((s == "No orthogroup").sum())).to_dict(),
    "(removed by build_ortho)")
ortho = build_ortho(os.path.join(REPO, "doc/genes_ortholog_categories.tsv"), "spruce", "pine", set(s1.index), set(s2.index))
s1 = s1.loc[s1.index.isin(ortho["Species1"])]; s2 = s2.loc[s2.index.isin(ortho["Species2"])]
N1, N2 = len(s1), len(s2)
i1of = {g: i for i, g in enumerate(s1.index)}; i2of = {g: i for i, g in enumerate(s2.index)}
log(f"nodes spruce {N1:,}, pine {N2:,}; orthologue pairs {len(ortho):,}")

def neigh_of(expr):
    MR = mutual_rank(expr, "pearson"); thr = density_threshold(MR, 0.03)
    nb = (MR >= thr); np.fill_diagonal(nb, False); del MR
    return nb
nb1 = neigh_of(s1); m1 = nb1.sum(axis=1).astype(np.int64)
nb2 = neigh_of(s2); m2 = nb2.sum(axis=1).astype(np.int64)
pi1 = ortho["Species1"].map(i1of).to_numpy(np.int64); pi2 = ortho["Species2"].map(i2of).to_numpy(np.int64)
ones = np.ones(len(ortho), dtype=np.float32)
fwd = csr_matrix((ones, (pi2, pi1)), shape=(N2, N1)); rev = csr_matrix((ones, (pi1, pi2)), shape=(N1, N2))
def mapped(nb, M, nrow, ncol):
    out = np.zeros((nrow, (ncol + 7) // 8), dtype=np.uint8)
    for i in range(0, nrow, 1000):
        j = min(i + 1000, nrow)
        out[i:j] = np.packbits((nb[i:j].astype(np.float32) @ M) > 0, axis=1)
    return out
n2in1 = mapped(nb2, fwd, N2, N1)          # S2 gene -> its neighbourhood mapped into S1 (bits over S1 genes)
n1in2 = mapped(nb1, rev, N1, N2)          # S1 gene -> its neighbourhood mapped into S2
nb1 = np.packbits(nb1, axis=1); nb2 = np.packbits(nb2, axis=1)
k1 = np.bitwise_count(n2in1).sum(axis=1).astype(np.int64)   # |mapped neighbourhood of the S2 gene| (complex_py k1)
k2 = np.bitwise_count(n1in2).sum(axis=1).astype(np.int64)
log("networks and mapped neighbourhoods ready")

def test(i1, i2, chunk=20000):
    """complex_py per-pair test for arbitrary (spruce i1, pine i2) node pairs -> x1, x2, p1, p2."""
    x1 = np.empty(len(i1), np.int64); x2 = np.empty(len(i1), np.int64)
    for s in range(0, len(i1), chunk):
        e = s + chunk
        x1[s:e] = np.bitwise_count(nb1[i1[s:e]] & n2in1[i2[s:e]]).sum(axis=1)
        x2[s:e] = np.bitwise_count(nb2[i2[s:e]] & n1in2[i1[s:e]]).sum(axis=1)
    p1 = np.ones(len(i1)); p2 = np.ones(len(i1))
    w = x1 > 1; p1[w] = hypergeom.sf(x1[w] - 1, N1, m1[i1[w]], k1[i2[w]])
    w = x2 > 1; p2[w] = hypergeom.sf(x2[w] - 1, N2, m2[i2[w]], k2[i1[w]])
    return x1, x2, p1, p2

# ── 1. real pairs: reproduce the committed calls ──────────────────────────────────────────────────────────────────────
x1, x2, p1, p2 = test(pi1, pi2)
pool = (x1 >= 1) & (x2 >= 1)
f1 = np.ones(len(pi1)); f2 = np.ones(len(pi1))
f1[pool] = multipletests(p1[pool], method="fdr_bh")[1]; f2[pool] = multipletests(p2[pool], method="fdr_bh")[1]
called = pool & (np.maximum(f1, f2) < 0.05)
t1 = p1[pool & (f1 < 0.05)].max(); t2 = p2[pool & (f2 < 0.05)].max()
assert np.array_equal(called & pool, pool & (p1 <= t1) & (p2 <= t2)), "raw-P cut-off does not reproduce the BH calls"
ref = pd.read_csv(os.path.join(REPO, "results/ComPlEx", a.comparison, "RData/comparison_tables/comparison_spruce_pine.tsv"), sep="\t")
mine = set(zip(ortho["Species1"][called], ortho["Species2"][called])); theirs = set(zip(ref.Species1, ref.Species2))
rx = ref.set_index(["Species1", "Species2"])["Species1.neigh.overlap"]
ov = pd.Series(x1[called], index=pd.MultiIndex.from_arrays([ortho["Species1"][called], ortho["Species2"][called]]))
same_x = int((ov.reindex(rx.index) == rx).sum()) if mine == theirs else -1
val = pd.DataFrame([dict(comparison=a.comparison, nodes_spruce=N1, nodes_pine=N2, orthologue_pairs=len(ortho), pool=int(pool.sum()),
                         called=len(mine), committed=len(theirs), identical_set=mine == theirs, overlap_identical=same_x,
                         t1=t1, t2=t2)])
val.to_csv(os.path.join(OUT, f"{PRE}_{a.comparison}{PART}_validation.tsv"), sep="\t", index=False)
log(val.to_dict("records")[0])
if mine != theirs:
    sys.exit("STOP: re-run test does not reproduce the committed co-expressolog calls")

# ── 2. null draws ────────────────────────────────────────────────────────────────────────────────────────────────────
og1 = pd.factorize(pd.concat([ortho.set_index("Species1")["Ortholog_Group"], ortho.set_index("Species2")["Ortholog_Group"]]))
ogid = dict(zip(pd.concat([ortho.set_index("Species1")["Ortholog_Group"], ortho.set_index("Species2")["Ortholog_Group"]]).index, og1[0]))
og_s1 = np.array([ogid[g] for g in s1.index]); og_s2 = np.array([ogid[g] for g in s2.index])

def side(fixed, real_partner, m_partner, og_fixed, og_partner, n_fixed, rng):
    """Return per-fixed-gene hit (>= 1 random partner called) for one draw."""
    dec = np.minimum((np.searchsorted(np.quantile(m_partner, np.linspace(0, 1, 11)[1:-1]), m_partner, side="right")), 9)
    pools = [np.where(dec == d)[0] for d in range(10)]
    want = dec[real_partner]
    draw = np.empty(len(fixed), np.int64)
    for d in range(10):
        w = np.where(want == d)[0]; draw[w] = rng.choice(pools[d], size=len(w))
    for _ in range(100):   # resample partners in the fixed gene's orthogroup or drawn twice for the same gene
        bad = og_partner[draw] == og_fixed[fixed]
        key = fixed.astype(np.int64) * (10 ** 6) + draw
        _, first = np.unique(key, return_index=True); dup = np.ones(len(key), bool); dup[first] = False
        bad |= dup
        if not bad.any(): break
        w = np.where(bad)[0]
        for d in range(10):
            ww = w[want[w] == d]; draw[ww] = rng.choice(pools[d], size=len(ww))
    return draw

memb1 = pd.Series(np.arange(N1)).groupby(og_s1).apply(np.array).to_dict()   # orthogroup -> its spruce nodes
memb2 = pd.Series(np.arange(N2)).groupby(og_s2).apply(np.array).to_dict()   # orthogroup -> its pine nodes
assert sum(len(memb1[o]) * len(memb2.get(o, [])) for o in memb1) == len(ortho), "orthologue pairs are not the within-OG cross product"
def family_pools(memb_fixed, memb_partner, m_partner):
    """Family null set-up: for each orthogroup X with genes on both sides, the candidate orthogroups Y != X with the same
    number of partner-side nodes and the same mean-degree decile (>= 2 candidates), else the same size, else the nearest
    size with a candidate. Returns [(fixed nodes of X, candidate Y ids)] and the count of each matching level."""
    size = {o: len(v) for o, v in memb_partner.items()}
    cand = np.array(sorted(memb_partner)); cdg = np.array([m_partner[memb_partner[o]].mean() for o in cand])
    cdec = np.minimum(np.searchsorted(np.quantile(cdg, np.linspace(0, 1, 11)[1:-1]), cdg, side="right"), 9)
    dec = dict(zip(cand, cdec)); csz = np.array([size[o] for o in cand])
    by_sd = pd.Series(cand).groupby([csz, cdec]).apply(np.array).to_dict()
    by_s = pd.Series(cand).groupby(csz).apply(np.array).to_dict(); sizes = np.array(sorted(by_s))
    out, level, gap = [], {"size_and_decile": 0, "size": 0, "nearest_size": 0}, []
    for X in sorted(o for o in memb_fixed if o in memb_partner):
        k = size[X]; pool = by_sd.get((k, dec[X]), np.array([], int)) if a.family_match == "size_decile" else np.array([], int)
        pool = pool[pool != X]
        if len(pool) >= 2: level["size_and_decile"] += 1
        else:
            pool = by_s.get(k, np.array([], int)); pool = pool[pool != X]
            if len(pool): level["size"] += 1
            else:
                level["nearest_size"] += 1
                for s_ in sizes[np.argsort(np.abs(sizes - k), kind="stable")]:
                    pool = by_s[s_][by_s[s_] != X]
                    if len(pool): break
                gap.append((int(k), int(s_)))
        out.append((memb_fixed[X], pool))
    level["nearest_size_pairs(k,used)"] = gap
    return out, level

def family_draw(pools, memb_partner, rng):
    """One draw: every fixed-side gene of X against every partner-side node of one random Y from X's candidates."""
    f_idx, p_idx = [], []
    for fx, pool in pools:
        py = memb_partner[pool[rng.integers(len(pool))]]
        f_idx.append(np.repeat(fx, len(py))); p_idx.append(np.tile(py, len(fx)))
    return np.concatenate(f_idx), np.concatenate(p_idx)

if a.null == "family":
    fam1, lev1 = family_pools(memb1, memb2, m2); fam2, lev2 = family_pools(memb2, memb1, m1)
    log("family null: partner orthogroup matched (spruce side)", lev1, "(pine side)", lev2)
hits1 = np.zeros((N1, a.draws), np.uint8); hits2 = np.zeros((N2, a.draws), np.uint8)
for j, b in enumerate(range(D0, D0 + a.draws)):
    rng = np.random.default_rng(b + 1)
    if a.null == "family":
        f1i, r2 = family_draw(fam1, memb2, rng)                 # spruce side: every gene of X vs the pine nodes of Y
        x1r, x2r, p1r, p2r = test(f1i, r2)
        c = (x1r >= 1) & (x2r >= 1) & (p1r <= t1) & (p2r <= t2)
        hits1[:, j] = np.bincount(f1i[c], minlength=N1) > 0
        f2i, r1 = family_draw(fam2, memb1, rng)                 # pine side: every gene of X vs the spruce nodes of Y
        x1r, x2r, p1r, p2r = test(r1, f2i)
        c = (x1r >= 1) & (x2r >= 1) & (p1r <= t1) & (p2r <= t2)
        hits2[:, j] = np.bincount(f2i[c], minlength=N2) > 0
        if b < 2 or (b + 1) % 10 == 0:
            log(f"draw {b+1}/{a.draws}: chance hit share spruce {hits1[:, j].mean():.4f}, pine {hits2[:, j].mean():.4f}")
        continue
    r2 = side(pi1, pi2, m2, og_s1, og_s2, N1, rng)              # spruce side: (g, random pine h')
    x1r, x2r, p1r, p2r = test(pi1, r2)
    c = (x1r >= 1) & (x2r >= 1) & (p1r <= t1) & (p2r <= t2)
    hits1[:, j] = np.bincount(pi1[c], minlength=N1) > 0
    r1 = side(pi2, pi1, m1, og_s2, og_s1, N2, rng)              # pine side: (random spruce g', h)
    x1r, x2r, p1r, p2r = test(r1, pi2)
    c = (x1r >= 1) & (x2r >= 1) & (p1r <= t1) & (p2r <= t2)
    hits2[:, j] = np.bincount(pi2[c], minlength=N2) > 0
    if b < 2 or (b + 1) % 10 == 0:
        log(f"draw {b+1}/{a.draws}: chance hit share spruce {hits1[:, j].mean():.4f}, pine {hits2[:, j].mean():.4f}")

obs1 = np.bincount(pi1[called], minlength=N1) > 0; obs2 = np.bincount(pi2[called], minlength=N2) > 0
kk1 = np.bincount(pi1, minlength=N1); kk2 = np.bincount(pi2, minlength=N2)
np.savez_compressed(os.path.join(OUT, f"{PRE}_{a.comparison}{PART}.npz"), draw_start=D0,
                    spruce_genes=np.array(s1.index), spruce_k=kk1, spruce_observed=obs1, spruce_chance=hits1,
                    pine_genes=np.array(s2.index), pine_k=kk2, pine_observed=obs2, pine_chance=hits2, t1=t1, t2=t2,
                    **({"match_spruce": np.array([lev1[x] for x in ("size_and_decile", "size", "nearest_size")]),
                        "match_pine": np.array([lev2[x] for x in ("size_and_decile", "size", "nearest_size")]),
                        "nearest_spruce": np.array(lev1["nearest_size_pairs(k,used)"]).reshape(-1, 2),
                        "nearest_pine": np.array(lev2["nearest_size_pairs(k,used)"]).reshape(-1, 2)}
                       if a.null == "family" else {}))
log("done:", os.path.join(OUT, f"{PRE}_{a.comparison}{PART}.npz"))
