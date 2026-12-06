#!/usr/bin/env python3
"""ap110_shared_reads.py - read-mapping check of the duplicate-divergence analysis (quantify before any statement).
Analysis plan: duplicate divergence by age.

For every within-species duplicate pair (g, g') of results/integration/ap110/ap110_pairs.tsv and every Salmon sample of a run
folder: reads in equivalence classes that contain a target of g (total_g), of g' (total_g2), and of both (shared). Salmon
1.9.0 --dumpEq files (aux_info/eq_classes.txt.gz: n targets, n classes, target names, then "k t1..tk count"; no weights), so
"could also be assigned to its copy" is measured as "in a class shared with its copy", not as Salmon's split. Targets map to
genes by removing ".mRNA.<n>"; targets of other kinds (spruce index: TEs, pseudogenes, repeats) belong to no gene.
Output: one TSV per run (run, species, n_samples, gene1, gene2, total1, total2, shared; read counts summed over the run's
samples), pairs with total1 + total2 > 0 only.
Standard library only. Usage: python3 ap110_shared_reads.py --pairs ap110_pairs.tsv --run NAME --species spruce|pine
       --samples DIR [DIR ...] --out OUT.tsv.gz
"""
import argparse, gzip, re, sys
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("--pairs", required=True); ap.add_argument("--run", required=True)
ap.add_argument("--species", required=True, choices=["spruce", "pine"])
ap.add_argument("--samples", nargs="+", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
strip = re.compile(r"\.mRNA\.[0-9]+$")

partners = defaultdict(set); pairs = []
with open(a.pairs) as f:
    h = f.readline().rstrip("\n").split("\t"); i_sp, i1, i2 = h.index("species"), h.index("gene1"), h.index("gene2")
    for line in f:
        x = line.rstrip("\n").split("\t")
        if x[i_sp] != a.species:
            continue
        pairs.append((x[i1], x[i2])); partners[x[i1]].add(x[i2]); partners[x[i2]].add(x[i1])
genes = set(partners)
print(f"{a.run}: {len(pairs):,} pairs, {len(genes):,} genes, {len(a.samples)} samples", flush=True)

T = defaultdict(int); S = defaultdict(int)
for s in a.samples:
    fn = s.rstrip("/") + "/aux_info/eq_classes.txt.gz"
    with gzip.open(fn, "rt") as f:
        nt = int(f.readline()); nc = int(f.readline())
        tg = []
        for _ in range(nt):
            t = f.readline().strip(); g = strip.sub("", t); tg.append(g if g in genes else None)
        total = defaultdict(int); shared = defaultdict(int); n_read = 0
        for _ in range(nc):
            x = f.readline().split(); k = int(x[0]); c = int(x[k + 1]); n_read += 1
            gs = {tg[int(t)] for t in x[1:k + 1]} - {None}
            if not gs:
                continue
            for g in gs:
                total[g] += c
            if len(gs) > 1:
                for g in gs:
                    for p in partners[g] & gs:
                        if g < p:
                            shared[(g, p)] += c
        if n_read != nc:
            sys.exit(f"STOP: {fn} has {n_read} classes, header says {nc}")
    for g, c in total.items():
        T[g] += c
    for k, c in shared.items():
        S[k] += c
    print(f"  {s.rstrip('/').split('/')[-1]}: {nc:,} classes", flush=True)
with gzip.open(a.out, "wt") as out:
    out.write("run\tspecies\tn_samples\tgene1\tgene2\ttotal1\ttotal2\tshared\n")
    for g1, g2 in pairs:
        t1, t2 = T.get(g1, 0), T.get(g2, 0)
        if t1 + t2 > 0:
            out.write(f"{a.run}\t{a.species}\t{len(a.samples)}\t{g1}\t{g2}\t{t1}\t{t2}\t{S.get((min(g1, g2), max(g1, g2)), 0)}\n")
print("done", a.out, flush=True)
