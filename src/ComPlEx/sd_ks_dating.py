#!/usr/bin/env python3
"""sd_ks_dating.py — dating of shared segmental duplications relative to the Picea–Pinus split (all pairs).

Shared HOGs are those of the SD classes (results/integration/sd_gene_classes.tsv, sd_class shared_SD: the N10 HOG has duplicated-block
genes in both species). For every shared HOG with >= 2 block genes with CDS in each species, PAML yn00 dS (Ks; kaks_yn00.kaks,
protein-guided codon alignment) is computed for EVERY within-species pair of block genes (both species) and EVERY Norway spruce x
Scots pine combination of block genes. The split reference of a HOG is its smallest cross-species Ks; a duplication post-dates
the split in a species when that species' closest (smallest-Ks) within-species pair is below it. Ks values are kept only within
the paper's dS window, 0 < Ks < 5 (identical copies, Ks = 0, are excluded and counted). A HOG is usable when it has a valid
within-species Ks in both species and a valid cross-species Ks. This replaces the earlier one-representative-pair rule.

Inputs : DATA_ROOT/sprucev2/Picab02_230926_at01_longest_no_TE_cds.fa[.gz]
         DATA_ROOT/pinev1/Pinsy01_240308_at01_longest_no_TE_cds.fa[.gz]   (DATA_ROOT default ./genome_data)
         results/integration/sd_gene_classes.tsv, results/integration/cross_species_dnds_yn00.tsv (reference only)
Outputs: results/integration/sd_ks_dating_all_pairs.tsv  one row per pair (hog, kind, gene1, gene2, ks, dn, dnds)
         results/integration/sd_ks_dating_pairs.tsv      one row per shared HOG (min within-species Ks, min cross Ks, calls)
         results/integration/sd_ks_dating_summary.tsv    per-species distribution relative to the split
Env    : DATA_ROOT, NPROC (default 4). Run from AbioticStressConifers/.
"""
import os, sys, gzip, re, csv, math, statistics
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
from kaks_within_species_sd import load_gene_set, load_hog_table
from kaks_yn00 import kaks

DATA  = os.environ.get("DATA_ROOT", "genome_data")
NPROC = int(os.environ.get("NPROC", "4"))
ORTHO = "Orthogroups"
I     = "results/integration"
OUT_PAIRS, OUT_SUM = f"{I}/sd_ks_dating_pairs.tsv", f"{I}/sd_ks_dating_summary.tsv"

def first_existing(base):
    for p in (base, base + ".gz"):
        if os.path.exists(p): return p
    sys.exit(f"missing CDS: {base}[.gz]")

def load_fa(p):
    op = gzip.open if p.endswith(".gz") else open
    d, k, buf = {}, None, []
    with op(p, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if k: d[k] = "".join(buf).upper()
                k = re.sub(r"\.mRNA\.\d+$", "", line[1:].split()[0]); buf = []
            else:
                buf.append(line.strip())
        if k: d[k] = "".join(buf).upper()
    return d

def dnds_of(a, b):
    """(dN, dS) from kaks_yn00.kaks; NaN when the pair fails."""
    try:
        r = kaks(a, b)
        return (r[0], r[1]) if r and r[1] is not None else (float("nan"), float("nan"))
    except Exception:
        return (float("nan"), float("nan"))

def job(t):
    kind, hog, g1, g2, s1, s2 = t
    dn, ks = dnds_of(s1, s2)
    return {"hog": hog, "kind": kind, "gene1": g1, "gene2": g2, "ks": ks, "dn": dn,
            "dnds": dn / ks if ks == ks and ks > 0 else float("nan")}   # dN/dS kept for single-pair values (e.g. CHS3)

def ok(x): return x is not None and not (isinstance(x, float) and math.isnan(x)) and 0 < x < 5   # paper dS window

if __name__ == "__main__":
    import itertools
    cls = list(csv.DictReader(open(f"{I}/sd_gene_classes.tsv"), delimiter="\t"))
    spc = load_fa(first_existing(f"{DATA}/sprucev2/Picab02_230926_at01_longest_no_TE_cds.fa"))
    pic = load_fa(first_existing(f"{DATA}/pinev1/Pinsy01_240308_at01_longest_no_TE_cds.fa"))
    print(f"CDS loaded: spruce {len(spc):,}, pine {len(pic):,}", flush=True)
    fam = {}
    for r in cls:
        if r["sd_class"] == "shared_SD":
            fam.setdefault(r["hog"], {"spruce": [], "pine": []})[r["species"]].append(r["gene"])
    n_shared, tasks, hog_genes = len(fam), [], {}
    for hog, d in sorted(fam.items()):
        sg = sorted(g for g in d["spruce"] if g in spc); pg = sorted(g for g in d["pine"] if g in pic)
        if len(sg) < 2 or len(pg) < 2: continue
        hog_genes[hog] = (sg, pg)
        tasks += [("within_spruce", hog, a, b, spc[a], spc[b]) for a, b in itertools.combinations(sg, 2)]
        tasks += [("within_pine", hog, a, b, pic[a], pic[b]) for a, b in itertools.combinations(pg, 2)]
        tasks += [("cross", hog, a, b, spc[a], pic[b]) for a in sg for b in pg]
    print(f"shared_SD HOGs: {n_shared}; with >= 2 block genes with CDS in both species: {len(hog_genes)}; pairs: {len(tasks):,}", flush=True)
    with Pool(NPROC) as pool:
        prs = pool.map(job, tasks, chunksize=16)
    with open(f"{I}/sd_ks_dating_all_pairs.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prs[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(prs)
    by = {}
    for r in prs: by.setdefault(r["hog"], []).append(r)
    rows = []
    for hog, ps in by.items():
        mn = lambda k: min([r["ks"] for r in ps if r["kind"] == k and ok(r["ks"])], default=float("nan"))
        z = lambda k: sum(1 for r in ps if r["kind"] == k and r["ks"] == r["ks"] and r["ks"] <= 0)
        sg, pg = hog_genes[hog]
        r = {"hog": hog, "n_spruce_genes": len(sg), "n_pine_genes": len(pg), "ks_spruce": mn("within_spruce"),
             "ks_pine": mn("within_pine"), "ks_cross_min": mn("cross"),
             "ks_cross_median": statistics.median([x["ks"] for x in ps if x["kind"] == "cross" and ok(x["ks"])] or [float("nan")]),
             "n_zero_spruce": z("within_spruce"), "n_zero_pine": z("within_pine")}
        r["usable"] = all(ok(r[k]) for k in ("ks_spruce", "ks_pine", "ks_cross_min"))
        r["spruce_below_split"] = r["usable"] and r["ks_spruce"] < r["ks_cross_min"]
        r["pine_below_split"]   = r["usable"] and r["ks_pine"] < r["ks_cross_min"]
        rows.append(r)
    rows.sort(key=lambda r: r["hog"])
    with open(OUT_PAIRS, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows)

    u = [r for r in rows if r["usable"]]
    def q(v, p): v = sorted(v); return v[min(len(v) - 1, int(p * (len(v) - 1) + 0.5))]
    gw = [float(x["dS"]) for x in csv.DictReader(open(f"{I}/cross_species_dnds_yn00.tsv"), delimiter="\t")
          if x["dS"] not in ("", "NA") and 0 < float(x["dS"]) < 5]
    summ = [("rule", "all pairs; closest within-species pair vs smallest cross-species Ks"), ("shared_SD_hogs", n_shared),
            ("hogs_with_pair_and_cds", len(rows)), ("pairs_computed", len(prs)),
            ("excluded_ks_spruce_zero", sum(r["n_zero_spruce"] for r in rows)), ("excluded_ks_pine_zero", sum(r["n_zero_pine"] for r in rows)),
            ("hogs_usable", len(u)),
            ("both_below_split", sum(r["spruce_below_split"] and r["pine_below_split"] for r in u)),
            ("neither_below_split", sum(not r["spruce_below_split"] and not r["pine_below_split"] for r in u)),
            ("only_spruce_below_split", sum(r["spruce_below_split"] and not r["pine_below_split"] for r in u)),
            ("only_pine_below_split", sum(r["pine_below_split"] and not r["spruce_below_split"] for r in u)),
            ("spruce_below_split", sum(r["spruce_below_split"] for r in u)),
            ("pine_below_split", sum(r["pine_below_split"] for r in u))]
    for sp in ("spruce", "pine"):
        ratio = [r[f"ks_{sp}"] / r["ks_cross_min"] for r in u if r["ks_cross_min"] > 0]
        summ += [(f"median_ks_{sp}", round(statistics.median(r[f"ks_{sp}"] for r in u), 4)),
                 (f"ratio_{sp}_to_split_q25", round(q(ratio, .25), 4)),
                 (f"ratio_{sp}_to_split_median", round(q(ratio, .5), 4)),
                 (f"ratio_{sp}_to_split_q75", round(q(ratio, .75), 4))]
    summ += [("median_ks_cross_min", round(statistics.median(r["ks_cross_min"] for r in u), 4)),
             ("median_ks_cross_median", round(statistics.median(r["ks_cross_median"] for r in u), 4)),
             ("genomewide_1to1_median_dS", round(statistics.median(gw), 4))]
    with open(OUT_SUM, "w") as fh:
        fh.write("metric\tvalue\n"); fh.writelines(f"{k}\t{v}\n" for k, v in summ)
    for k, v in summ: print(f"  {k}\t{v}")
