#!/usr/bin/env python3
"""15_order_neighborhood_audit_p78.py -- wide order-neighbour audit
(210 swaps + 420 insertions + 190 reversals = 820) of a given candidate K
(default D7721 baseline) with C++ FastOrderEval; writes JSON."""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
import p77_lib as M, p74_search_util as SU

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=str(OUT / "00_baseline_D7721.json"))
    ap.add_argument("--out", default=str(OUT / "order_neighborhood_audit_D7721.json"))
    args = ap.parse_args()
    with open(args.candidate) as f: obj = json.load(f)
    K = np.array(obj["K"] if isinstance(obj, dict) else obj, dtype=np.int64) % 7
    D, wt = M.buildD_fast(K)
    fo = M.FastOrderEval(D, wt)
    base = fo.rphi(list(range(21)))
    t0 = time.time(); n = 0; best_nb = None; improving = []
    for o in SU.wide_neighbors(list(range(21))):
        v = fo.rphi(o); n += 1
        if best_nb is None or v < best_nb[0]: best_nb = (v, list(map(int, o)))
        if v < base - 1e-13: improving.append({"R_phi": v, "order": list(map(int, o))})
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "candidate": args.candidate,
           "identity_fast_R_phi": base, "n_neighbours": n,
           "improving_count": len(improving), "improving": improving[:30],
           "best_neighbour": {"order": best_nb[1], "fast_R_phi": best_nb[0],
                              "delta": best_nb[0] - base},
           "strict_local_optimum_wide_1e-13": len(improving) == 0,
           "elapsed_sec": round(time.time() - t0, 2)}
    with open(args.out, "w") as f: json.dump(out, f, indent=1)
    print("n", n, "improving", len(improving), "base", repr(base), "best_nb", repr(best_nb[0]), "elapsed", out["elapsed_sec"])
    return 0

if __name__ == "__main__":
    sys.exit(main())
