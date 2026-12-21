"""Analyze the d=6 seed M=1118: coordinate-layer and 2D-slice structure."""
import json, os
import numpy as np
import common

def main():
    tasks = []
    for d in (4, 5, 6):
        pts = common.load_seed(d)
        v = common.verify_two_methods(pts, d)
        tasks.append((d, len(pts), v["both_ok"], v["sha256"][:16]))
    print("seed verification (d, M, both_ok, sha256[:16]):")
    for t in tasks:
        print(" ", t)

    pts = common.load_seed(6)
    out = {"seed_M": int(len(pts)), "verification": {str(d): {"M": m, "ok": ok, "sha": sh}
                                                      for d, m, ok, sh in tasks}}
    # 1D layers
    layers = {}
    for j in range(6):
        cnt = [int((pts[:, j] == c).sum()) for c in range(7)]
        layers[j] = cnt
    print("\n1D layer counts by coordinate:")
    for j in range(6):
        print(" coord", j, layers[j])
    out["layer_counts"] = {str(j): layers[j] for j in range(6)}

    # 2D slices for every coordinate pair (a,b): size matrix 7x7
    pairs = {}
    print("\n2D-slice statistics for each coordinate pair (base axes a,b):")
    for a in range(6):
        for b in range(a + 1, 6):
            M = np.zeros((7, 7), dtype=int)
            for p in pts:
                M[p[a], p[b]] += 1
            vals = M.ravel()
            entry = {"axes": [a, b], "matrix": M.tolist(), "min": int(vals.min()),
                     "max": int(vals.max()), "nonzero": int((vals > 0).sum()),
                     "sum": int(vals.sum()), "std": float(vals.std())}
            pairs[f"{a},{b}"] = entry
            print(f" axes ({a},{b}) min {vals.min():3d} max {vals.max():3d} nonzero {(vals>0).sum():2d} "
                  f"std {vals.std():6.2f}  matrix:")
            for r in M:
                print("   ", " ".join(f"{x:2d}" for x in r))
    out["pairs"] = pairs
    with open(os.path.join(common.ROOT, "output", "analyze_seed.json"), "w") as f:
        json.dump(out, f, indent=1)

if __name__ == "__main__":
    main()
