#!/usr/bin/env python3
"""dnds_robustness_seeds.py — repeat the dN/dS robustness subsample over several random draws.

dnds_robustness_subsample.py draws one stratified subsample (PER_CAT pairs per co-expression category, SEED 42)
and re-estimates dN/dS with PRANK + codeml. Its gradient depends on which pairs are drawn, so this repeats the
draw for pre-specified seeds (default 1-10, fixed before any result was seen) and summarises across draws.
Per seed: results/integration/dnds_robustness_seeds/seed_<n>/dnds_robustness_{subsample,summary}.tsv
Summary:  results/integration/dnds_robustness_seeds.tsv  (one row per seed incl. the primary seed 42, plus
          median / min / max rows across draws) for: gradient rho yn00 and codeml (dN/dS vs breadth), per-pair
          yn00-vs-codeml rho, and per-category median dN/dS (yn00, codeml).
Env: SEEDS (comma list or a-b range; default 1-10); RESUME=1 reuses existing per-seed outputs; plus everything
dnds_robustness_subsample.py reads. Column names: <metric>[__<category>]__<method>.
Run from AbioticStressConifers/ after dnds_robustness_subsample.py (the seed-42 primary draw).
"""
import csv, os, statistics, subprocess, sys

I = os.environ.get("INTEG_DIR", "results/integration")
spec = os.environ.get("SEEDS", "1-10")
seeds = list(range(int(spec.split("-")[0]), int(spec.split("-")[1]) + 1)) if "-" in spec else [int(x) for x in spec.split(",")]
OUTROOT = os.path.join(I, "dnds_robustness_seeds")
here = os.path.dirname(os.path.abspath(__file__))

def read_summary(path):
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        key = r["metric"] if r["category"] == "ALL" else f'{r["metric"]}__{r["category"]}'
        out[key + "__yn00"] = r["yn00"]; out[key + "__codeml"] = r["codeml"]
    return {k: float(v) for k, v in out.items() if v not in ("", None)}

rows = {42: read_summary(os.path.join(I, "dnds_robustness_summary.tsv"))}
for sd in seeds:
    od = os.path.join(OUTROOT, f"seed_{sd}")
    env = dict(os.environ, SEED=str(sd), OUT_DIR=od)
    done = os.path.exists(os.path.join(od, "dnds_robustness_summary.tsv"))
    rc = 0 if (done and os.environ.get("RESUME") == "1") else \
         subprocess.run([sys.executable, os.path.join(here, "dnds_robustness_subsample.py")], env=env).returncode
    if rc != 0 or not os.path.exists(os.path.join(od, "dnds_robustness_summary.tsv")):
        sys.exit(f"seed {sd} failed (exit {rc})")
    rows[sd] = read_summary(os.path.join(od, "dnds_robustness_summary.tsv"))
keys = sorted(set().union(*rows.values()))
with open(os.path.join(I, "dnds_robustness_seeds.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["seed"] + keys)
    for sd in [42] + seeds:
        w.writerow([sd] + [f"{rows[sd].get(k, float('nan')):.4f}" for k in keys])
    for name, fn in (("median", statistics.median), ("min", min), ("max", max)):
        w.writerow([name] + [f"{fn([rows[sd][k] for sd in rows if k in rows[sd]]):.4f}" for k in keys])
print(f"wrote {os.path.join(I, 'dnds_robustness_seeds.tsv')} ({len(rows)} draws)")

# pairs drawn / usable (status ok, codeml dN/dS present, codeml dS < 5; dnds_robustness_subsample.py) per draw
def usable_counts(path):
    rs = list(csv.DictReader(open(path), delimiter="\t"))
    ok = [r for r in rs if r["status"] == "ok" and r["codeml_dNdS"] != "" and float(r["codeml_dS"]) < 5]
    return len(rs), len(ok)
with open(os.path.join(I, "dnds_robustness_seeds_usable.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n"); w.writerow(["seed", "n_drawn", "n_usable", "n_excluded"])
    cnt = {42: usable_counts(os.path.join(I, "dnds_robustness_subsample.tsv"))}
    cnt.update({sd: usable_counts(os.path.join(OUTROOT, f"seed_{sd}", "dnds_robustness_subsample.tsv")) for sd in seeds})
    for sd in [42] + seeds: w.writerow([sd, cnt[sd][0], cnt[sd][1], cnt[sd][0] - cnt[sd][1]])
    ex = [cnt[sd][0] - cnt[sd][1] for sd in cnt]
    w.writerow(["min", "", "", min(ex)]); w.writerow(["max", "", "", max(ex)])
