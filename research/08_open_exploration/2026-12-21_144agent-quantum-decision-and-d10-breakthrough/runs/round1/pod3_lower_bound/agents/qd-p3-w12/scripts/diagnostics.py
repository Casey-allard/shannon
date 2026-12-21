#!/usr/bin/env python3
"""Set-level diagnostics: overlap matrix among BP/WP candidates and the seed;
slab-release budgets for the from-seed repair runs."""
import glob, json, os
import numpy as np

AG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
seed = []
with open(os.path.join(AG, 'data', 'd8_M12143_seed.txt')) as f:
    for line in f:
        s = line.strip()
        if s and not s.startswith('#'):
            seed.append(tuple(int(x) for x in s.split()))
seedset = set(seed)
sets = {}
meta = {}
for f in sorted(glob.glob(os.path.join(AG, 'outputs', 'final', '*_points.npy'))):
    tag = os.path.basename(f)[:-len('_points.npy')]
    with open(os.path.join(AG, 'outputs', 'final', tag + '.json')) as fh:
        m = json.load(fh)
    meta[tag] = m
    p = np.load(f)
    sets[tag] = set(map(tuple, p.tolist()))

overlap_seed = {t: len(s & seedset) for t, s in sets.items()}
pairs = {}
tags = sorted(sets)
for i in range(len(tags)):
    for j in range(i + 1, len(tags)):
        inter = len(sets[tags[i]] & sets[tags[j]])
        pairs[f"{tags[i]}__{tags[j]}"] = {
            "intersection": inter,
            "jaccard": round(inter / len(sets[tags[i]] | sets[tags[j]]), 6)}

# slab budgets
slab = {}
for tag in ('R0_slab0_drop0_k0_e0', 'R1_slab0_drop0_k0_zero', 'R2_slab0_drop01_k0_e0'):
    if tag not in meta:
        continue
    cfg = meta[tag]['config']
    # fixed count = seed points whose coord on drop_axis not in drop_vals
    fixed = sum(1 for p in seed if p[cfg['drop_axis']] not in cfg['drop_vals'])
    removed = len(seed) - fixed
    slab[tag] = {"drop_axis": cfg['drop_axis'], "drop_vals": cfg['drop_vals'],
                 "seed_points_removed": removed, "seed_points_fixed": fixed,
                 "M": meta[tag]['M'], "added_by_refill": meta[tag]['M'] - fixed,
                 "refill_vs_original_slab": meta[tag]['M'] - len(seed),
                 "seed_overlap": meta[tag]['seed_overlap'],
                 "refill_density_vs_seed_slab": round((meta[tag]['M'] - fixed) / removed, 4)}

out = {"candidate_overlap_with_seed": overlap_seed, "pairwise_candidate_overlaps": pairs,
       "slab_release_budgets": slab,
       "seed_layer_counts_coord0": [int((np.array(seed)[:, 0] == v).sum()) for v in range(7)]}
with open(os.path.join(AG, 'reports', 'diagnostics.json'), 'w') as f:
    json.dump(out, f, indent=1)
print(json.dumps({"overlap_seed": overlap_seed, "slab": slab,
                  "top_pairwise": sorted(pairs.items(), key=lambda kv: -kv[1]['intersection'])[:5]}, indent=1))
