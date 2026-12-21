"""Calibration of the submultiplicative integer invariant R_PSD(G):
min rank PSD Gram with non-edges orthogonal (orthogonal rank of the complement).
Numerical least-squares feasibility for ranks r=2..5 on C5 and C7."""
import json, os
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
os.makedirs(OUT, exist_ok=True)

def cycle(n):
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1; A[i, (i - 1) % n] = 1
    return A

def best_nonedges(n, r, trials=40, seed=0):
    rng = np.random.default_rng(seed)
    nonedges = [(i, j) for i in range(n) for j in range(i + 1, n)
                if (j - i) % n not in (1, n - 1)]
    best = np.inf
    bestV = None
    for _ in range(trials):
        x0 = rng.normal(size=(n, r))
        def res(x):
            V = x.reshape(n, r)
            V = V / np.linalg.norm(V, axis=1, keepdims=True)
            return np.array([float(np.dot(V[i], V[j])) for i, j in nonedges])
        sol = least_squares(res, x0.ravel(), max_nfev=3000)
        val = float(np.max(np.abs(res(sol.x))))
        if val < best:
            best = val
            V = sol.x.reshape(n, r)
            bestV = V / np.linalg.norm(V, axis=1, keepdims=True)
    return best, bestV

out = {"R_PSD_calibration": {}}
for n in (5, 7):
    rec = []
    for r in (2, 3, 4, 5):
        val, V = best_nonedges(n, r, trials=40, seed=n * 10 + r)
        rec.append({"rank": r, "best_max_abs_nonedge_dot": val})
        print(f"C{n} r={r}: best max |nonedge dot| = {val:.3e}")
        if r == 4 and n == 7:
            G = V @ V.T
            np.save(os.path.join(OUT, "R_PSD_C7_rank4_Gram.npy"), G)
    R = min([x["rank"] for x in rec if x["best_max_abs_nonedge_dot"] < 1e-6], default=None)
    out["R_PSD_calibration"][f"C{n}"] = {
        "least_squares_by_rank": rec,
        "numerical_R_PSD": R,
        "note": "minimal rank with residual <1e-6; finite-start local search, not an infeasibility certificate.",
    }
with open(os.path.join(OUT, "lead_psd_minrank.json"), "w") as f:
    json.dump(out, f, indent=2)
print("wrote lead_psd_minrank.json")
