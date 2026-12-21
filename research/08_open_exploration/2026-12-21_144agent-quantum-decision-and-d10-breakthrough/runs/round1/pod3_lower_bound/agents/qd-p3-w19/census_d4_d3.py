#!/usr/bin/env python3
"""Census of the d=4 M=108 seed and the d=3 M=33 code.

Outputs: census_d4_d3.json
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error census_d4_d3.py
"""
import json
import time
import z7lib as z

t0 = time.time()
I4 = z.load_seed_txt(z.AGENT_DIR / "input_d4_M108.txt")
assert len(I4) == len(set(I4)) == 108
assert all(len(p) == 4 and all(0 <= x <= 6 for x in p) for p in I4)
ind4 = z.is_independent(I4, 4)
assert ind4
I3, obj3 = z.load_json_points(z.AGENT_DIR / "input_d3_M33.json")
assert len(I3) == len(set(I3)) == 33
ind3 = z.is_independent(I3, 3)
assert ind3

pairs4, hist4, cnt4 = z.private_pairs(I4, 4)
pairs3, hist3, cnt3 = z.private_pairs(I3, 3)
ok4, centres4 = z.verify_census_direct(I4, pairs4, 4)
ok3, centres3 = z.verify_census_direct(I3, pairs3, 3)
assert ok4 and ok3

out = {
    "d4": {
        "M": len(I4),
        "independent": ind4,
        "private_pair_count": len(pairs4),
        "distinct_centres": len(centres4),
        "centre_multiplicity": {str(k): sum(1 for v in centres4.values() if len(v) == k) for k in sorted(set(len(v) for v in centres4.values()))},
        "private_pairs": [[list(r), list(q)] for r, q in pairs4],
        "neighbour_count_histogram_outside_and_inside": hist4,
        "layer_counts": z.layer_counts(I4, 4),
        "census_direct_ok": ok4,
    },
    "d3": {
        "M": len(I3),
        "independent": ind3,
        "private_pair_count": len(pairs3),
        "distinct_centres": len(centres3),
        "centre_multiplicity": {str(k): sum(1 for v in centres3.values() if len(v) == k) for k in sorted(set(len(v) for v in centres3.values()))},
        "private_pairs": [[list(r), list(q)] for r, q in pairs3],
        "neighbour_count_histogram_outside_and_inside": hist3,
        "layer_counts": z.layer_counts(I3, 3),
        "census_direct_ok": ok3,
    },
    "pure_product_d7_M": len(I4) * len(I3),
    "elapsed_sec": round(time.time() - t0, 3),
}
(z.AGENT_DIR / "census_d4_d3.json").write_text(json.dumps(out, indent=1) + "\n")
print("d4 M", len(I4), "private pairs", len(pairs4), "centres", len(centres4))
print("d4 pairs:")
for r, q in pairs4:
    print("  r", r, "q", q)
print("d3 M", len(I3), "private pairs", len(pairs3), "centres", len(centres3))
print("d3 pairs:")
for r, q in pairs3:
    print("  r", r, "q", q)
print("d4 layer counts", out["d4"]["layer_counts"])
print("d3 layer counts", out["d3"]["layer_counts"])
print("pure product d7", len(I4) * len(I3))
print("elapsed", round(time.time() - t0, 2))
