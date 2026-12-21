#!/usr/bin/env python3
"""Read-only context analysis of the prior d=7 M=3686 seed (and d=2 M=10).

Not a new record; shows the seed is an asymmetric fibre code over Z7^2 with
10 large d5-code-like fibres (independent base of size 10 = alpha(C7^2)) plus
11 small extra fibres.  This explains why the d5 x d2 split reaches 3686 while
the d4 x d3 split studied here has much less room (d4 M108 has only 6 private
pairs on 6 distinct centres).
Outputs: d7_seed_context.json
"""
import json
from collections import Counter, defaultdict

import z7lib as z

I7 = z.load_seed_txt(z.AGENT_DIR / "input_d7_M3686.txt")
I7 = [tuple(p) for p in I7]
assert len(I7) == len(set(I7)) == 3686
assert z.is_independent(I7, 7)

by2 = defaultdict(list)
for p in I7:
    by2[p[5:]].append(p[:5])
base2 = sorted(by2)
hist2 = sorted(Counter(len(v) for v in by2.values()).items())
# Is the base of the 10 large fibres independent in C7^2?
large = [b for b in base2 if len(by2[b]) >= 100]
large_indep = z.is_independent(large, 2)
# Are any large-fibre bases adjacent to any other base point (small or large)?
edges_large_small = []
for i in range(len(base2)):
    for j in range(i + 1, len(base2)):
        if z.confusable(base2[i], base2[j], 2):
            edges_large_small.append([list(base2[i]), list(base2[j]),
                                      len(by2[base2[i]]), len(by2[base2[j]])])
out = {
    "seed_file": "input_d7_M3686.txt",
    "M": 3686,
    "independent": True,
    "over_Z7_2_last_two_coordinates": {
        "n_base_points": len(base2),
        "fiber_size_histogram": {str(k): v for k, v in hist2},
        "total_check": sum(len(v) for v in by2.values()),
        "base_points_with_large_fibers": [list(b) for b in large],
        "large_fiber_sizes": [len(by2[b]) for b in large],
        "large_fibers_sum": sum(len(by2[b]) for b in large),
        "large_base_independent": large_indep,
        "base_conflict_edges_total": len(edges_large_small),
        "edges_involving_a_large_fiber": [e for e in edges_large_small if max(e[2], e[3]) >= 100],
        "small_fiber_sizes_sum": sum(len(v) for v in by2.values() if len(v) < 100),
    },
    "source_note": "Prior-campaign seed; read-only context, not a new record of qd-p3-w19.",
}
# attach d2 M10 census if small_factors_check.json exists
try:
    sf = json.loads((z.AGENT_DIR / "small_factors_check.json").read_text())
    d2 = sf["d2_M10"]
    out["d2_M10"] = {
        "points": d2["points"],
        "private_pair_count": d2["private_pair_count"],
        "centres_multiplicity": d2["centre_multiplicity"],
    }
except Exception as e:  # pragma: no cover
    out["d2_M10_error"] = repr(e)
(z.AGENT_DIR / "d7_seed_context.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
