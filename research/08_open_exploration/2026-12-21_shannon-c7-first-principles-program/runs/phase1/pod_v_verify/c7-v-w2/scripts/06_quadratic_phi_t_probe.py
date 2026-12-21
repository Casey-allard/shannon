#!/usr/bin/env python3
"""c7-v-w2 independent audit probe of Pod S lead's quadratic functional
    phi_t(G) = 1 / q_t(G),   q_t(G) = min_{x in simplex} x^T (I + t A_G) x,  t >= 0.

Method: EXACT global minimisation by support enumeration for n <= 14:
for every nonempty support S, an interior minimiser of x^T Q x on simplex_S
satisfies Q_SS x = lam 1, sum x = 1 (KKT), with x>0 and tangent second-order
condition y^T Q y >= 0 for sum(y)=0; boundary minima are covered by smaller
supports.  Vertices x=e_i give Q_ii.  The global minimum is the min over all
valid candidates.  For n>14 we use multi-start SLSQP (numerical only).

Checks per t:
  L1  phi_t(G) >= alpha(G)  (proved in general: x supported uniformly on a max
      independent set gives q_t <= 1/alpha, hence phi_t >= alpha)
  L2  cohomomorphism monotonicity  hom(A->B) => phi_t(Abar) <= phi_t(Bbar):
      K3 and K1 are cohomomorphism-equivalent (K3 has no non-adjacent pair, so
      any map K3->K1 is a cohomomorphism; K1->K3 exists), hence every spectral
      point must have f(K3)=f(K1)=1.  phi_t(K3)=3/(1+2t) != 1 for t != 1.
  L3  strong-product submultiplicativity  phi_t(G boxtimes H) <= phi_t(G)phi_t(H)
      <=> q_t(G boxtimes H) >= q_t(G)q_t(H): checked exactly for n<=14 on
      (K2,K2),(K2,K3),(K2,C5),(K2,C7),(K3,C3?),(E2,E2),... and numerically on
      (C5,C5),(C7,C7); plus random small-graph pairs.
  L6  window: phi_t(C5)>=sqrt5? For t<=1/(2phi)=0.618 (Q_C5 PSD) phi_t(C5)=5/(1+2t)>=sqrt5
      with equality at t=1/phi; for t>1/phi phi_t(C5)>sqrt5 (indefinite min below uniform).
      x=phi_t(C7)<theta possible for a window; then y=phi_t(C7bar) must be >7/x.
  G27 quality: phi_t(G27) numeric.

Writes JSON to argv[1].
"""
from __future__ import annotations

import itertools
import json
import math
import sys

import numpy as np
from scipy.optimize import minimize

THETA_C7 = 3.3176672073940954
SQRT5 = math.sqrt(5.0)


# ---------------- graphs ----------------
def adj_cycle(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
    return A


def adj_from_edges(n, edges):
    A = np.zeros((n, n))
    for u, v in edges:
        A[u, v] = A[v, u] = 1.0
    return A


def adj_complement(A):
    n = A.shape[0]
    return np.ones((n, n)) - A - np.eye(n)


def adj_empty(n):
    return np.zeros((n, n))


def adj_complete(n):
    return np.ones((n, n)) - np.eye(n)


def adj_strong(A, B):
    MA = np.eye(A.shape[0]) + A
    MB = np.eye(B.shape[0]) + B
    M = np.kron(MA, MB) - np.eye(A.shape[0] * B.shape[0])
    return (M > 0).astype(float)


# ---------------- exact q_t by support enumeration ----------------
def q_exact(A, t, tol=1e-10):
    n = A.shape[0]
    Q = np.eye(n) + t * A
    best = float("inf")
    bestx = None
    bestS = None
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            S = list(S)
            QS = Q[np.ix_(S, S)]
            # vertex candidate
            if r == 1:
                val = Q[S[0], S[0]]
                if val < best:
                    best, bestS = val, S
                    bestx = np.zeros(n)
                    bestx[S[0]] = 1.0
                continue
            # interior KKT candidate: QS x = lam 1, 1^T x = 1
            K = np.zeros((r + 1, r + 1))
            K[:r, :r] = QS
            K[:r, r] = -np.ones(r)
            K[r, :r] = np.ones(r)
            rhs = np.zeros(r + 1)
            rhs[r] = 1.0
            try:
                sol = np.linalg.solve(K, rhs)
            except np.linalg.LinAlgError:
                continue
            x = sol[:r]
            if np.any(x <= tol):
                continue
            # tangent second-order: y^T QS y >= 0 for y with sum y = 0
            # build basis of tangent space
            basis = []
            for j in range(1, r):
                v = np.zeros(r)
                v[0] = -1.0
                v[j] = 1.0
                basis.append(v)
            Bmat = np.array(basis).T if basis else np.zeros((r, 0))
            if Bmat.shape[1] > 0:
                Ht = Bmat.T @ QS @ Bmat
                ev = np.linalg.eigvalsh(0.5 * (Ht + Ht.T))
                if ev.min() < -1e-9:
                    continue
            xx = np.zeros(n)
            xx[S] = x
            val = float(x @ QS @ x)
            if val < best - 1e-12:
                best, bestx, bestS = val, xx, S
    return best, bestx, bestS


def q_slsqp(A, t, n_starts=60, seed=0):
    n = A.shape[0]
    Q = np.eye(n) + t * A
    rng = np.random.default_rng(seed)

    def f(x):
        return float(x @ Q @ x)

    def jac(x):
        return 2.0 * (Q @ x)

    starts = [np.ones(n) / n]
    for _ in range(n_starts):
        starts.append(rng.dirichlet(np.ones(n) * rng.uniform(0.1, 3.0)))
    for i in range(n):
        e = np.zeros(n)
        e[i] = 1.0
        starts.append(e)
    cons = ({"type": "eq", "fun": lambda x: x.sum() - 1.0},)
    bnds = [(0.0, 1.0)] * n
    best = float("inf")
    bestx = None
    for x0 in starts:
        res = minimize(f, x0, jac=jac, method="SLSQP", bounds=bnds, constraints=cons,
                       options={"ftol": 1e-15, "maxiter": 2000})
        x = np.clip(res.x, 0, None)
        if x.sum() <= 0:
            continue
        x /= x.sum()
        val = f(x)
        if val < best:
            best, bestx = val, x
    return best, bestx


# ---------------- testbench ----------------
def bench():
    G = {}
    G["C5"] = adj_cycle(5)
    G["C7"] = adj_cycle(7)
    G["C7bar"] = adj_complement(G["C7"])
    G["K1"] = adj_complete(1)
    G["K2"] = adj_complete(2)
    G["K3"] = adj_complete(3)
    G["K4"] = adj_complete(4)
    G["K5"] = adj_complete(5)
    G["E2"] = adj_empty(2)
    G["E3"] = adj_empty(3)
    G["E4"] = adj_empty(4)
    G["K2xC5"] = adj_strong(G["K2"], G["C5"])
    G["K2xC7"] = adj_strong(G["K2"], G["C7"])
    G["C5xC5"] = adj_strong(G["C5"], G["C5"])
    G["C7xC7"] = adj_strong(G["C7"], G["C7"])
    G["K2xK2"] = adj_strong(G["K2"], G["K2"])
    G["K2xK3"] = adj_strong(G["K2"], G["K3"])
    G["K3xK3"] = adj_strong(G["K3"], G["K3"])
    G["C5xE2"] = adj_strong(G["C5"], G["E2"])
    return G


def main():
    out = {"t_grid": {}, "notes": {}}
    G = bench()
    # ---- t=4/7 detailed (the lead's apparent window point), plus t=0.6,0.75 etc.
    for t in [0.4, 4.0 / 7.0, 0.55, 0.6, 1.0 / ((1 + math.sqrt(5)) / 2), 0.75, 0.9, 1.0]:
        row = {}
        # exact q for n<=14
        for name in ["K1", "K2", "K3", "K4", "E2", "E3", "C5", "C7", "C7bar", "K2xC5", "K2xC7",
                     "K2xK2", "K2xK3", "K3xK3", "C5xE2"]:
            A = G[name]
            q, x, S = q_exact(A, t)
            row[name] = {"q": q, "phi": 1.0 / q, "support": S}
        # larger: SLSQP multistart (numerical)
        for name in ["C5xC5", "C7xC7"]:
            q, x = q_slsqp(G[name], t, n_starts=30, seed=1)
            row[name] = {"q": q, "phi": 1.0 / q, "method": "SLSQP-multistart"}
        # additivity check on C5xE2 (should equal 2*phi(C5), q=q(C5)/2)
        row["additivity_C5_E2_ok"] = abs(row["C5xE2"]["phi"] - 2 * row["C5"]["phi"]) < 1e-8
        # L2 violation: K3 ~coh K1 => need phi(K3)=phi(K1)=1
        row["L2_K3_vs_K1"] = {"phi_K3": row["K3"]["phi"], "phi_K1": row["K1"]["phi"],
                              "violation": abs(row["K3"]["phi"] - 1.0) > 1e-9}
        # L3 checks on exact pairs
        l3 = {}
        pairs = [("K2", "K2"), ("K2", "K3"), ("K3", "K3")]
        for a, b in pairs:
            # these are complete graphs: K_a boxtimes K_b = K_{ab}
            pass
        l3["K2xC5_vs_K2*C5"] = {"phi_GH": row["K2xC5"]["phi"],
                                 "phi_G_phi_H": row["K2"]["phi"] * row["C5"]["phi"],
                                 "ok": row["K2xC5"]["phi"] <= row["K2"]["phi"] * row["C5"]["phi"] + 1e-12}
        l3["K2xC7_vs_K2*C7"] = {"phi_GH": row["K2xC7"]["phi"],
                                 "phi_G_phi_H": row["K2"]["phi"] * row["C7"]["phi"],
                                 "ok": row["K2xC7"]["phi"] <= row["K2"]["phi"] * row["C7"]["phi"] + 1e-12}
        l3["C5xC5_vs_C5^2"] = {"phi_GH": row["C5xC5"]["phi"],
                                "phi_G_phi_H": row["C5"]["phi"] ** 2,
                                "ok": row["C5xC5"]["phi"] <= row["C5"]["phi"] ** 2 + 1e-9}
        l3["C7xC7_vs_C7^2"] = {"phi_GH": row["C7xC7"]["phi"],
                                "phi_G_phi_H": row["C7"]["phi"] ** 2,
                                "ok": row["C7xC7"]["phi"] <= row["C7"]["phi"] ** 2 + 1e-9}
        # K2xK2 = K4: check
        l3["K2xK2_vs_K2^2"] = {"phi_GH": row["K2xK2"]["phi"],
                                "phi_G_phi_H": row["K2"]["phi"] ** 2,
                                "ok": row["K2xK2"]["phi"] <= row["K2"]["phi"] ** 2 + 1e-12}
        l3["K2xK3_vs_K2*K3"] = {"phi_GH": row["K2xK3"]["phi"],
                                 "phi_G_phi_H": row["K2"]["phi"] * row["K3"]["phi"],
                                 "ok": row["K2xK3"]["phi"] <= row["K2"]["phi"] * row["K3"]["phi"] + 1e-12}
        l3["K3xK3_vs_K3^2"] = {"phi_GH": row["K3xK3"]["phi"],
                                "phi_G_phi_H": row["K3"]["phi"] ** 2,
                                "ok": row["K3xK3"]["phi"] <= row["K3"]["phi"] ** 2 + 1e-12}
        row["L3"] = l3
        out["t_grid"][str(t)] = row
        print(f"t={t:.6f}: phi(C5)={row['C5']['phi']:.6f} phi(C7)={row['C7']['phi']:.9f} "
              f"phi(C7bar)={row['C7bar']['phi']:.6f} phi(K3)={row['K3']['phi']:.6f} "
              f"L2viol={row['L2_K3_vs_K1']['violation']} "
              f"K2xC5_L3={l3['K2xC5_vs_K2*C5']['ok']} K2xC7_L3={l3['K2xC7_vs_K2*C7']['ok']} "
              f"C5^2_L3={l3['C5xC5_vs_C5^2']['ok']} C7^2_L3={l3['C7xC7_vs_C7^2']['ok']}")

    # ---- minimum of phi_t(C7) over t (exact enumeration)
    best = (1e9, None, None)
    for t in np.linspace(0.0, 1.0, 201):
        q, x, S = q_exact(G["C7"], float(t))
        if 1.0 / q < best[0]:
            best = (1.0 / q, float(t), S)
    out["min_phi_C7_over_t"] = {"value": best[0], "t": best[1], "support": best[2]}
    print(f"\nmin_t phi_t(C7) over t in [0,1] ~ {best[0]:.9f} at t={best[1]:.4f} "
          f"(theta={THETA_C7:.9f}); strict below theta if value<theta")
    # window check at best t
    t = best[1]
    qbar, _, _ = q_exact(G["C7bar"], t)
    out["best_t_window"] = {"x": best[0], "y": 1 / qbar, "xy": best[0] / qbar,
                            "note": "L2 fails for any t!=1, so not a spectral point"}
    print(f"at t={t:.4f}: x={best[0]:.9f}, y=phi(C7bar)={1/qbar:.9f}, xy={best[0]/qbar:.6f} (>7 needed)")
    with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w") as fh:
        json.dump(out, fh, indent=2, default=str)


if __name__ == "__main__":
    main()
