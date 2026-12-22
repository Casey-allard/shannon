#!/usr/bin/env python3
"""11_order_neighborhood_audit.py -- audit all wide order neighbours of the
best ordered D7633 record (210 swaps + 420 insertions + 190 reversals = 820)
with the C++ FastOrderEval; writes outputs/order_neighborhood_audit.json."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
import p77_lib as M
import p74_search_util as SU

def main():
    with open(OUT / "best_overall.json") as f:
        best = json.load(f)["best"]
    K = np.array(best["K"], dtype=np.int64) % 7
    D, wt = M.buildD_fast(K)
    fo = M.FastOrderEval(D, wt)
    base = fo.rphi(list(range(21)))
    t0 = time.time(); n = 0; best_nb = None; improving = []
    for o in SU.wide_neighbors(list(range(21))):
        v = fo.rphi(o); n += 1
        if best_nb is None or v < best_nb[0]:
            best_nb = (v, list(map(int, o)))
        if v < base - 1e-13:
            improving.append({"R_phi": v, "order": list(map(int, o))})
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
           "best_record_R_phi_stats": best["R_phi"],
           "identity_fast_R_phi": base, "n_neighbours": n,
           "improving_count": len(improving),
           "best_neighbour": {"order": best_nb[1], "fast_R_phi": best_nb[0],
                              "delta": best_nb[0] - base,
                              "exact_R_phi": fo.rphi(best_nb[1])},
           "strict_local_optimum_wide": len(improving) == 0,
           "improving": improving[:20], "elapsed_sec": round(time.time()-t0, 2)}
    with open(OUT / "order_neighborhood_audit.json", "w") as f:
        json.dump(out, f, indent=1)
    print("n", n, "improving", len(improving), "base", repr(base),
          "best_nb", repr(best_nb[0]), "strict", out["strict_local_optimum_wide"])
    return 0

if __name__ == "__main__":
    sys.exit(main())
