"""Global lower-bound attempts at n=2, n=3 (s=3/5): symmetry-reduced DNN
relaxation, spectral PSD obstruction, and the recorded Lasserre-2 gap.

Symmetry reduction: W_s^{tensor n} is invariant under G=D7 wr S_n acting
diagonally on Z7^n x Z7^n.  Orbits of pairs are the counts
(n0,n1,n2,n3) of per-coordinate differences 0, +-1, +-2, +-3, so there are
C(n+3,3) orbit matrices A_O (10 for n=2, 20 for n=3).  The DNN relaxation is

  min <W,X>  s.t. X=sum_O x_O A_O >=0 entrywise (x_O>=0),
                   X >= 0 (PSD),  <J,X>=1.

Its dual is  max t  s.t. W - tJ - Y >= 0 (PSD), Y=sum_O y_O A_O, y_O>=0.
Both are solved below.  The DNN is only a relaxation: its value is a lower
bound on m_n(s) and is expected to be far from the candidates.
"""
import itertools, json, math, os, time
from pathlib import Path
import numpy as np
import cvxpy as cp
HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
S = 0.6

def orbit_mats(n):
    N = 7 ** n
    words = [tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n)) for idx in range(N)]
    orbs = []
    for n0 in range(n + 1):
        for n1 in range(n - n0 + 1):
            for n2 in range(n - n0 - n1 + 1):
                n3 = n - n0 - n1 - n2
                orbs.append((n0, n1, n2, n3))
    idxs = {O: [] for O in orbs}
    for i, x in enumerate(words):
        for j, y in enumerate(words):
            c = [0, 0, 0, 0]
            for u, v in zip(x, y):
                d = (v - u) % 7
                if d == 0: c[0] += 1
                elif d in (1, 6): c[1] += 1
                elif d in (2, 5): c[2] += 1
                else: c[3] += 1
            idxs[tuple(c)].append((i, j))
    mats = {}
    for O in orbs:
        A = np.zeros((N, N), dtype=np.float64)
        for i, j in idxs[O]: A[i, j] = 1.0
        mats[O] = A
    return orbs, mats

def dnn(n, solver, eps=1e-8, iters=50000):
    t0 = time.time()
    orbs, mats = orbit_mats(n); N = 7 ** n
    W = np.zeros((N, N))
    for O in orbs:
        n0, n1, n2, n3 = O
        if n2 == 0 and n3 == 0:
            W += (S ** n1) * mats[O]
    sizes = np.array([mats[O].sum() for O in orbs], dtype=float)
    wobj = np.array([np.sum(W * mats[O]) for O in orbs], dtype=float)
    # primal
    x = cp.Variable(len(orbs), nonneg=True)
    X = sum(x[k] * mats[O] for k, O in enumerate(orbs))
    pr = cp.Problem(cp.Minimize(wobj @ x), [X >> 0, sizes @ x == 1])
    if solver == cp.SCS:
        vp = pr.solve(solver=cp.SCS, eps=eps, max_iters=iters)
    else:
        vp = pr.solve(solver=solver)
    # dual
    t = cp.Variable(); y = cp.Variable(len(orbs), nonneg=True)
    Y = sum(y[k] * mats[O] for k, O in enumerate(orbs))
    M = W - t * np.ones((N, N)) - Y
    du = cp.Problem(cp.Maximize(t), [M >> 0])
    if solver == cp.SCS:
        vd = du.solve(solver=cp.SCS, eps=eps, max_iters=iters)
    else:
        vd = du.solve(solver=solver)
    return {"n": n, "s": S, "N": N, "n_orbits": len(orbs),
            "primal_value": float(vp), "dual_value": float(vd),
            "primal_status": pr.status, "dual_status": du.status,
            "time_seconds": time.time() - t0}

out = {"s": S}
cases = {}
for n, solver in [(1, cp.CLARABEL), (2, cp.CLARABEL), (3, cp.SCS)]:
    r = dnn(n, solver)
    cases[str(n)] = r
    print("DNN n=%d primal=%.12f dual=%.12f status=%s/%s time=%.1fs"
          % (n, r["primal_value"], r["dual_value"], r["primal_status"], r["dual_status"],
             r["time_seconds"]), flush=True)
out["dnn"] = cases

# exact candidate energies and DNN gaps
m_cand = {"1": 31 / 101,
          "2": 143104 / 1534511,
          "3": 2218112 / 77998197}
theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
out["candidates"] = m_cand
out["vartheta"] = theta
out["one_over_vartheta_pow"] = {n: 1.0 / (theta ** int(n)) for n in ["1", "2", "3"]}
gaps = {}
for n in ["2", "3"]:
    d = cases[n]["dual_value"]
    mc = m_cand[n]
    gaps[n] = {"dnn_dual_lower": d, "candidate_m": mc,
               "absolute_gap": mc - d, "relative_gap_fraction_of_candidate": (mc - d) / mc,
               "one_over_vartheta_n": 1.0 / theta ** int(n),
               "dnn_minus_one_over_vartheta_n": d - 1.0 / theta ** int(n)}
out["dnn_gaps"] = gaps

# spectral PSD obstruction: eigenvalues of W_s on C7 (adjacency eigenvalues 2cos(2pi k/7))
adj_eigs = [2 * math.cos(2 * math.pi * k / 7) for k in range(7)]
W_eigs = [1 + S * e for e in adj_eigs]
out["spectral_psd"] = {
    "C7_adjacency_eigenvalues": adj_eigs,
    "W_s_eigenvalues": W_eigs,
    "min_W_s_eigenvalue": min(W_eigs),
    "max_W_s_eigenvalue": max(W_eigs),
    "negative_eigenvalue_blocks_PSD_certificate": min(W_eigs) < 0,
    "min_tensor_W_eigenvalue_n2": min(W_eigs) * max(W_eigs),
    "note": "W_s has a negative eigenvalue at s=3/5 (1+2s cos(6pi/7)<0), and each negative eigenvector is orthogonal to the all-ones vector; hence W_s^{tensor n}-tJ cannot be PSD for any t and the spectral PSD bound cannot certify m_n(3/5)."
}

# recorded Lasserre-2 value (phase0 CALIBRATION.md; not recomputed here)
las2 = 0.02751686
out["lasserre2_record"] = {"value": las2, "candidate_m3": m_cand["3"],
                           "absolute_gap": m_cand["3"] - las2,
                           "relative_gap_fraction_of_candidate": (m_cand["3"] - las2) / m_cand["3"],
                           "source": "phase0 CALIBRATION.md recorded value (not recomputed in phase1)"}

# exact lower-bound decomposition proving DNN >= vartheta^{-n} for s>=u1
out["exact_DNN_floor_argument"] = {
    "statement": "For s>=u1, W_s^{tensor n}-vartheta^{-n}J = Z+Y with Z=W_{u1}^{tensor n}-vartheta^{-n}J >= 0 (PSD, proved in phase0/prior record W6_SP) and Y=W_s^{tensor n}-W_{u1}^{tensor n} >= 0 entrywise. Thus t=vartheta^{-n} is dual-feasible and the DNN dual value is >= vartheta^{-n}. Numerically equality is observed.",
    "vartheta^{-2}": 1.0 / theta ** 2,
    "vartheta^{-3}": 1.0 / theta ** 3
}

with open(OUT / "04_global_lower_bounds.json", "w") as f:
    json.dump(out, f, indent=2)
print("gaps:", json.dumps(gaps, indent=2))
print("wrote", OUT / "04_global_lower_bounds.json")
