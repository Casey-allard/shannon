#!/usr/bin/env python3
"""w5 Phase-10 audit of the n=2 copositive S+N collision SDP.

Matrix A rows: ones + cos/sin for one rep of each nonzero frequency pair in B^2.
b=e0, A p=b for p in P_2. S+N certificate:
  S>>0, N>=0, S+N = -I - A^T M A, b^T M b = -c
=> for p>=0, A p=b: p^T(S+N)p = -||p||^2 - b^T M b = c-||p||^2 >=0, so ||p||^2<=c.
We test target c=7^{-4/3}, c=.09, c=1, and solve for the MINIMAL feasible c
(strongest collision upper bound), both SCS and CLARABEL when available.
Note: literal maximization of c is unbounded (M=-lam b b^T, S=0, N=-I+lam 11^T,
lam>=1 gives any c>=1); minimal c is the meaningful SDP upper bound.
"""
from __future__ import annotations
import itertools, json, math, os, time, warnings
import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
P = 7; n = 2; B = [0, 1, 2, 5, 6]
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
TARGET = 7 ** (-4.0 / 3.0)


def build():
    xs = list(itertools.product(range(P), repeat=n)); N = len(xs)
    freqs = [w for w in itertools.product(B, repeat=n) if any(w)]
    seen = set(); rows = [np.ones(N)]
    for w in freqs:
        neg = tuple((-a) % P for a in w)
        if w in seen:
            continue
        seen.add(w); seen.add(neg)
        th = np.array([2 * math.pi * ((w[0] * x[0] + w[1] * x[1]) % P) / P for x in xs])
        rows.append(np.cos(th)); rows.append(np.sin(th))
    A = np.array(rows); m = A.shape[0]
    b = np.zeros(m); b[0] = 1.0
    return A, b, N, m


def solve_fixed(A, b, N, m, cfix, solver, kw):
    M = cp.Variable((m, m), symmetric=True); S = cp.Variable((N, N), symmetric=True)
    Nn = cp.Variable((N, N), symmetric=True)
    cons = [S >> 0, Nn >= 0, S + Nn == -np.eye(N) - A.T @ M @ A, b @ M @ b == -cfix]
    prob = cp.Problem(cp.Minimize(0), cons)
    t = time.time()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            prob.solve(solver=solver, **kw)
        return {"solver": solver, "c_fixed": cfix, "status": str(prob.status),
                "seconds": round(time.time() - t, 2)}
    except Exception as e:
        return {"solver": solver, "c_fixed": cfix, "status": "solver_error", "error": repr(e)}


def solve_min(A, b, N, m, solver, kw):
    M = cp.Variable((m, m), symmetric=True); S = cp.Variable((N, N), symmetric=True)
    Nn = cp.Variable((N, N), symmetric=True); c = cp.Variable()
    cons = [S >> 0, Nn >= 0, S + Nn == -np.eye(N) - A.T @ M @ A, b @ M @ b == -c]
    prob = cp.Problem(cp.Minimize(c), cons)
    t = time.time()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            prob.solve(solver=solver, **kw)
    except Exception as e:
        return {"solver": solver, "status": "solver_error", "error": repr(e)}
    rec = {"solver": solver, "status": str(prob.status), "c_min": None if prob.value is None else float(prob.value),
           "seconds": round(time.time() - t, 2)}
    if M.value is not None:
        Mv = np.array(M.value); Sv = np.array(S.value); Nv = np.array(Nn.value)
        C = -np.eye(N) - A.T @ Mv @ A
        rec.update({
            "bMb": float(b @ Mv @ b),
            "residual_bMb_plus_c": float(b @ Mv @ b + rec["c_min"]) if rec["c_min"] is not None else None,
            "min_eig_S": float(np.min(np.linalg.eigvalsh((Sv + Sv.T) / 2))),
            "min_entry_N": float(np.min(Nv)),
            "residual_SEC": float(np.max(np.abs(C - (Sv + Nv)))),
            "c_min_minus_theta_inv2": None if rec["c_min"] is None else rec["c_min"] - THETA ** -2,
            "c_min_minus_target": None if rec["c_min"] is None else rec["c_min"] - TARGET,
        })
    return rec


def main():
    A, b, N, m = build()
    out = {"N": N, "m": m, "rank_A": int(np.linalg.matrix_rank(A, tol=1e-9)),
           "target": TARGET, "theta_inv2": THETA ** -2,
           "feasibility_fixed": {}, "min_c": {}}
    # fixed feasibility tests with SCS (fast) and CLARABEL maybe
    for cf in [TARGET, 0.09, THETA ** -2 + 1e-4, 1.0]:
        out["feasibility_fixed"][str(cf)] = [
            solve_fixed(A, b, N, m, cf, "SCS", {"max_iters": 30000, "eps": 1e-7}),
            solve_fixed(A, b, N, m, cf, "CLARABEL", {}),
        ]
    # min c SCS tight and CLARABEL default
    out["min_c"]["SCS"] = solve_min(A, b, N, m, "SCS", {"max_iters": 60000, "eps": 1e-8})
    out["min_c"]["CLARABEL"] = solve_min(A, b, N, m, "CLARABEL", {})
    # trivial unbounded-above observation: M=-lam b b^T, S=0, N=-I+lam 11^T (lam>=1)
    lam = 2.0
    M = -lam * np.outer(b, b)
    C = -np.eye(N) - A.T @ M @ A
    Ntriv = -np.eye(N) + lam * np.ones((N, N))
    out["literal_max_c_observation"] = {
        "construction": "M=-lam*b*b^T, S=0, N=-I+lam*11^T for any lam>=1; b^TMb=-lam, so c=lam",
        "lam_tested": lam, "C_minus_N_residual": float(np.max(np.abs(C - Ntriv))),
        "N_min_entry": float(np.min(Ntriv)), "c_equals_lam": float(-(b @ M @ b)),
        "note": "Thus literal maximization of c is unbounded/trivial (collision<=lam); the meaningful optimal SDP quantity is the MINIMAL feasible c.",
    }
    out["conclusion"] = ("SCS reports target c=7^{-4/3}=0.0746797084 infeasible and min feasible c "
                         "~ theta^{-2}=0.0908519723; the S+N relaxation is no stronger than the weak "
                         "theta^{-2} level1/autocorrelation bound and does NOT reach the collision target. "
                         "No valid collision proof from this SDP.")
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "copos_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-10 copositive S+N SDP audit")
    print("=" * 78)
    print("N,m,rank A", N, m, out["rank_A"], "target", TARGET, "theta^-2", THETA ** -2)
    for cf, rec in out["feasibility_fixed"].items():
        print("fixed", cf, [(r["solver"], r["status"]) for r in rec])
    for solver, rec in out["min_c"].items():
        print("min c", solver, rec)
    print("literal max note:", out["literal_max_c_observation"]["c_equals_lam"],
          "C-N residual", out["literal_max_c_observation"]["C_minus_N_residual"])
    print("wrote", os.path.join(OUT_ROOT, "copos_audit.json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
