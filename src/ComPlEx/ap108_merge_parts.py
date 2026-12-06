#!/usr/bin/env python3
"""ap108_merge_parts.py - join draw chunks of ap108_partner_chance.py (--draw-start) into one <prefix>_<comparison>.npz.
Checks that every chunk has the same genes, k, observed hits and raw-P cut-offs, and that the draws are contiguous from 0.
Usage: python3 ap108_merge_parts.py --dir DIR --prefix ap108fam --comparison drought_root
"""
import argparse, glob, os, sys
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("--dir", required=True); ap.add_argument("--prefix", required=True)
ap.add_argument("--comparison", required=True); a = ap.parse_args()
parts = sorted(glob.glob(os.path.join(a.dir, f"{a.prefix}_{a.comparison}_from*.npz")),
               key=lambda f: int(np.load(f)["draw_start"]))
if not parts:
    sys.exit("STOP: no chunks found")
z = [dict(np.load(f, allow_pickle=True)) for f in parts]
starts = [int(x["draw_start"]) for x in z]; sizes = [x["spruce_chance"].shape[1] for x in z]
if starts[0] != 0 or any(starts[i] + sizes[i] != starts[i + 1] for i in range(len(z) - 1)):
    sys.exit(f"STOP: draws not contiguous from 0: starts {starts}, sizes {sizes}")
keys_same = [k for k in z[0] if k not in ("spruce_chance", "pine_chance", "draw_start")]
for x in z[1:]:
    for k in keys_same:
        if not np.array_equal(x[k], z[0][k]):
            sys.exit(f"STOP: chunks differ in {k}")
out = {k: z[0][k] for k in keys_same}
out["spruce_chance"] = np.concatenate([x["spruce_chance"] for x in z], axis=1)
out["pine_chance"] = np.concatenate([x["pine_chance"] for x in z], axis=1)
out["draw_start"] = 0
f = os.path.join(a.dir, f"{a.prefix}_{a.comparison}.npz"); np.savez_compressed(f, **out)
print(f"merged {len(z)} chunks, {out['spruce_chance'].shape[1]} draws -> {f}")
