"""Additional exact structural facts about the d=7 M=3686 seed, saved to
finalize_output.json for the README / submission."""
import json
import os
from collections import Counter, defaultdict
from fractions import Fraction

import common as C
import fiber_model as FM

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d7_M3686.txt"))
D5 = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt"))


def main():
    pts = C.load_points(SEED)
    fibers = FM.build(pts)
    out = {}
    out["M"] = len(pts)
    # occupancy pattern uniqueness by class
    pats = defaultdict(Counter)
    for b, fs in fibers.items():
        pats[len(fs)][tuple(sorted(fs))] += 1
    out["fiber_patterns_pair56"] = {}
    for k in sorted(pats):
        out["fiber_patterns_pair56"][str(k)] = {
            "distinct_patterns": len(pats[k]),
            "total_cells": sum(pats[k].values()),
            "pattern_multiplicities": sorted(pats[k].values(), reverse=True),
            "pattern_fiber_indices": [[FM.fiber_tuple(f) for f in p] for p in pats[k]],
        }
    # arithmetic check of base-cell contribution
    occ = Counter(len(fs) for fs in fibers.values())
    out["occupancy_arithmetic"] = {
        "counts": {str(k): int(v) for k, v in sorted(occ.items())},
        "sum_M": int(sum(k * v for k, v in occ.items())),
        "sum_M_equals_3686": sum(k * v for k, v in occ.items()) == 3686,
        "occupied_base_cells": len(fibers),
        "free_base_cells": FM.NB - len(fibers),
    }
    # 5D slices indexed by fixing (x5,x6)
    sl = defaultdict(int)
    for p in pts:
        sl[p[5:]] += 1
    sizes = [sl.get((a, b), 0) for a in range(7) for b in range(7)]
    out["slices_fix56"] = {
        "nonzero_slices": sum(1 for s in sizes if s > 0),
        "sizes_sorted": sorted(sizes, reverse=True),
    }
    # comparison with the d=5 seed
    d5 = set(C.load_points(D5, d=5))
    big = set(FM.base_tuple(b) for b, fs in fibers.items() if len(fs) >= 7)
    out["d5_comparison"] = {
        "big_base_support_size": len(big),
        "d5_seed_size": len(d5),
        "intersection": len(big & d5),
        "symdiff": len(big ^ d5),
        "equal": big == d5,
    }
    # exact rational threshold check on M
    base = Fraction("3.2588407547461085")
    out["threshold"] = {
        "baseline": str(base),
        "baseline_pow_7": str(base ** 7),
        "floor_baseline_pow_7": (base ** 7).numerator // (base ** 7).denominator,
        "min_M_to_beat_baseline": (base ** 7).numerator // (base ** 7).denominator + 1,
        "M_3686_beats_baseline": bool(Fraction(3686) > base ** 7),
    }
    with open(os.path.join(HERE, "finalize_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
