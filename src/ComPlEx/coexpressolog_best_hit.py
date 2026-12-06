#!/usr/bin/env python3
"""coexpressolog_best_hit.py — what ComPlEx adds beyond 1:1 orthologues (Reviewer 2.1, T1d).

Co-expressologs: the cross-species gene pairs of results/ComPlEx/RData/weighted_gene_pairs.tsv (one row
per OrthoGroup x Norway spruce gene x Scots pine gene). Pair category, by the rule used for genes in
not_coex_de_analysis.R: conserved > cold_specific > drought_specific > multi_tissue.
Non-1:1 orthogroup: the pair's orthogroup in doc/genes_ortholog_categories.tsv (the orthogroups ComPlEx was
run with; not Orthogroups/Orthogroups.tsv) has more than one Norway spruce or more than one Scots pine gene.
in_1to1_backbone: the pair is one of the 13,523 1:1 backbone pairs (integration_backbone_1to1.tsv).
Best hit within the orthogroup: amino-acid identity of every spruce x pine member combination needed,
computed with the aligner of kaks_within_species_sd.py (global; match 2, mismatch -1, gap open -3,
extend -0.5; identity = identical columns / aligned columns). For a pair (s, p):
  s_best : p has the highest identity to s among the pine members of the orthogroup (ties count as best)
  p_best : s has the highest identity to p among the spruce members of the orthogroup
  rbh    : s_best and p_best (reciprocal best hit within the orthogroup)
A gene co-expressed with several members can have only one best hit, so the summary also counts genes
(per category) none of whose co-expressolog pairs is its best hit.
Members without a protein sequence are skipped; a pair whose own genes lack a sequence is reported as
not_scored.
Outputs: results/integration/coexpressolog_best_hit_pairs.tsv.gz  (per pair)
         results/integration/coexpressolog_best_hit_summary.tsv   (per category)
Env: DATA_ROOT (genome_data), NPROC (1), LIMIT (0 = all; >0 aligns only the first LIMIT combinations,
for timing, and writes nothing). Run from AbioticStressConifers/.
"""
import csv, gzip, os, sys, time
from collections import defaultdict
import multiprocessing as mproc

DATA = os.environ.get("DATA_ROOT", "genome_data")
SPRUCE_AA = os.environ.get("SPRUCE_AA", f"{DATA}/sprucev2/Picab02_230926_at01_longest_no_TE_aa.fa")
PINE_AA = os.environ.get("PINE_AA", f"{DATA}/pinev1/Pinsy01_240308_at01_longest_no_TE_aa.fa.gz")
NPROC = int(os.environ.get("NPROC", "1"))
LIMIT = int(os.environ.get("LIMIT", "0"))
OUT_PAIRS = "results/integration/coexpressolog_best_hit_pairs.tsv.gz"
OUT_SUMM = "results/integration/coexpressolog_best_hit_summary.tsv"
CATS = ["conserved", "multi_tissue", "cold_specific", "drought_specific"]


def base(g):
    g = g.strip()
    i = g.find(".mRNA.")
    return g[:i] if i >= 0 else g


def load_fasta(path):
    if not os.path.exists(path):                      # accept either .fa or .fa.gz
        path = path[:-3] if path.endswith(".gz") else path + ".gz"
    op = gzip.open if path.endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).rstrip("*").upper()
                name, buf = base(line[1:].split()[0]), []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf).rstrip("*").upper()
    return seqs


_aligner = None


def identity(args):
    global _aligner
    a, b = args
    if _aligner is None:
        from Bio.Align import PairwiseAligner
        _aligner = PairwiseAligner()
        _aligner.mode = "global"
        _aligner.match_score, _aligner.mismatch_score = 2, -1
        _aligner.open_gap_score, _aligner.extend_gap_score = -3, -0.5
    best = next(iter(_aligner.align(SEQ[a], SEQ[b])))
    a1, a2 = str(best[0]), str(best[1])
    m = sum(1 for x, y in zip(a1, a2) if x == y and x != "-")
    t = sum(1 for x, y in zip(a1, a2) if not (x == "-" and y == "-"))
    return (a, b, 100.0 * m / t if t else None)


def main():
    global SEQ
    # orthogroup members
    mem = defaultdict(lambda: ([], []))
    with open("doc/genes_ortholog_categories.tsv") as fh:     # the orthogroups ComPlEx was run with
        for d in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            if d["Ortholog_Group"] == "No orthogroup":    # placeholder, not an orthogroup
                continue
            if d["species"] == "Picea_abies":
                mem[d["Ortholog_Group"]][0].append(base(d["gene"]))
            elif d["species"] == "Pinus_sylvestris":
                mem[d["Ortholog_Group"]][1].append(base(d["gene"]))
    bb = set()
    with open("results/integration/integration_backbone_1to1.tsv") as fh:
        for d in csv.DictReader(fh, delimiter="\t"):
            bb.add((d["pa_gene"], d["ps_gene"]))
    # co-expressolog pairs
    pairs = []
    with open("results/ComPlEx/RData/weighted_gene_pairs.tsv") as fh:
        for d in csv.DictReader(fh, delimiter="\t"):
            cat = ("conserved" if d["conserved"] == "TRUE" else "cold_specific" if d["cold_specific"] == "TRUE"
                   else "drought_specific" if d["drought_specific"] == "TRUE" else "multi_tissue")
            pairs.append((d["OrthoGroup"], d["Species1"], d["Species2"], cat))
    SEQ = load_fasta(SPRUCE_AA)
    SEQ.update(load_fasta(PINE_AA))
    # combinations to align: each pair's spruce gene x all pine members, pine gene x all spruce members
    need = set()
    for og, s, p, _ in pairs:
        ms, mp = mem.get(og, ([], []))
        if len(ms) > 1 or len(mp) > 1:
            if s in SEQ:
                need.update((s, q) for q in mp if q in SEQ)
            if p in SEQ:
                need.update((q, p) for q in ms if q in SEQ)
    need = sorted(need)
    print(f"pairs {len(pairs)}; combinations to align {len(need)}", flush=True)
    if LIMIT:
        need = need[:LIMIT]
    t0 = time.time()
    with mproc.get_context("fork").Pool(NPROC) as pool:
        res = pool.map(identity, need, chunksize=200)
    dt = time.time() - t0
    print(f"aligned {len(res)} in {dt:.1f} s ({1000 * dt / max(1, len(res)):.2f} ms each, {NPROC} proc)", flush=True)
    if LIMIT:
        return
    ident = {(a, b): v for a, b, v in res}
    out, summ = [], defaultdict(lambda: defaultdict(int))
    g_s, g_p = defaultdict(bool), defaultdict(bool)    # (category, gene) -> any of its pairs is its best hit
    for og, s, p, cat in pairs:
        ms, mp = mem.get(og, ([], []))
        one2one = len(ms) == 1 and len(mp) == 1
        row = {"OrthoGroup": og, "pa_gene": s, "ps_gene": p, "category": cat, "n_spruce": len(ms), "n_pine": len(mp),
               "one_to_one_OG": one2one, "in_1to1_backbone": (s, p) in bb, "pct_identity": "", "s_best": "", "p_best": "", "rbh": "", "scored": False}
        if not one2one and (s, p) in ident and ident[(s, p)] is not None:
            v = ident[(s, p)]
            sv = [ident.get((s, q)) for q in mp]
            pv = [ident.get((q, p)) for q in ms]
            sb = v >= max(x for x in sv if x is not None)
            pb = v >= max(x for x in pv if x is not None)
            row.update(pct_identity=round(v, 2), s_best=sb, p_best=pb, rbh=sb and pb, scored=True)
            g_s[(cat, s)] |= sb
            g_p[(cat, p)] |= pb
        out.append(row)
        k = summ[cat]
        k["co_expressologs"] += 1
        k["in_1to1_backbone"] += (s, p) in bb
        if one2one:
            k["in_1to1_OG"] += 1
        else:
            k["in_non1to1_OG"] += 1
            if row["scored"]:
                k["non1to1_scored"] += 1
                k["not_s_best"] += not row["s_best"]
                k["not_p_best"] += not row["p_best"]
                k["not_rbh"] += not row["rbh"]
                if (s, p) not in bb:
                    k["non1to1_not_backbone"] += 1
                    k["non1to1_not_backbone_not_rbh"] += not row["rbh"]
            else:
                k["non1to1_not_scored"] += 1
    with gzip.open(OUT_PAIRS, "wt") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    cols = ["co_expressologs", "in_1to1_backbone", "in_1to1_OG", "in_non1to1_OG", "non1to1_scored", "non1to1_not_scored",
            "not_s_best", "not_p_best", "not_rbh", "non1to1_not_backbone", "non1to1_not_backbone_not_rbh",
            "spruce_genes", "spruce_genes_no_best_hit_pair", "pine_genes", "pine_genes_no_best_hit_pair"]
    for (c, g), v in g_s.items():
        summ[c]["spruce_genes"] += 1
        summ[c]["spruce_genes_no_best_hit_pair"] += not v
    for (c, g), v in g_p.items():
        summ[c]["pine_genes"] += 1
        summ[c]["pine_genes_no_best_hit_pair"] += not v
    with open(OUT_SUMM, "w") as fh:
        fh.write("# Co-expressolog pairs (weighted_gene_pairs.tsv) by category; non-1:1 OG = >1 spruce or >1 pine gene.\n"
                 "# not_s_best / not_p_best / not_rbh: the pair is not the highest-AA-identity pine (spruce) member for its\n"
                 "# spruce (pine) gene / not a reciprocal best hit within the orthogroup (ties count as best).\n"
                 "# *_genes: genes with >= 1 scored co-expressolog pair of that category in a non-1:1 orthogroup;\n"
                 "# *_no_best_hit_pair: none of those pairs is the gene's highest-identity cross-species member\n"
                 "# (its conserved co-expression is carried only by other members). 'all' sums categories (a gene\n"
                 "# with pairs in two categories counts in both).\n")
        fh.write("category\t" + "\t".join(cols) + "\n")
        for c in CATS + ["all"]:
            vals = [sum(summ[x][k] for x in CATS) for k in cols] if c == "all" else [summ[c][k] for k in cols]
            fh.write(c + "\t" + "\t".join(map(str, vals)) + "\n")
    print(open(OUT_SUMM).read())


if __name__ == "__main__":
    main()
