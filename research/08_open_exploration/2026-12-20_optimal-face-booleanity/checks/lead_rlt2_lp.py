#!/usr/bin/env python3
r"""Lead's independent symmetry-reduced RLT2 + Shor/PSD relaxation for Phi_d(theta).

For C7^d, x in P_d(theta) implies (after averaging over Aut(C7^d)):
  x = c 1, c = theta^d / n,  X_uv = a_{orb(v-u)} with 10 (d=2) or 4 (d=1) orbit values,
  M = [[1, c 1^T],[c 1, X]] >= 0,
  RLT: lambda_k = FFT(a)_k >= 0; lambda_k=0 for k in B0\{0};
       lambda_0 = n c^2 (normalization times x_w; also Schur threshold);
       0 <= a_o <= c (products x_i>=0, 1-x_i>=0);
       b_w = sum_{u in v+{0,1}^d} X_{wu};  (2^d+1)c - 1 <= b_w <= c
       (clique inequality times 1-x_w and x_w).
Max n a_0 / theta^d gives a certified upper bound.  Calibration also runs C5^2
with B0(C5)={0,+-1}^2; it must allow 1.0.  The LP is an RLT2+PSD relaxation,
not a degree-4 Lasserre SDP and not a proof of the actual Booleanity maximum.
"""
from __future__ import annotations
import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "lead_rlt2_lp.json"


def canonical_orbit(diff, q):
    return tuple(sorted(min(x % q, (-x) % q) for x in diff))


def solve_case(q, d):
    theta = (7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) if q == 7 else math.sqrt(q)
    n = q ** d
    cval = theta ** d / n
    verts = list(itertools.product(range(q), repeat=d))
    vid = {v: i for i, v in enumerate(verts)}
    orbs = sorted({canonical_orbit(v, q) for v in verts})
    oi = {o: i for i, o in enumerate(orbs)}
    weights = np.array([sum(canonical_orbit(v, q) == o for v in verts) for o in orbs], float)
    freqs = list(itertools.product(range(q), repeat=d))
    F = np.zeros((n, len(orbs)))
    for ik, k in enumerate(freqs):
        for v in verts:
            F[ik, oi[canonical_orbit(v, q)]] += math.cos(2 * math.pi * sum(k[j] * v[j] for j in range(d)) / q)
    # Fourier support of the C_q theta kernel (where hat K != 0).
    if q == 7:
        allowed = {0, 1, 2, 5, 6}
    elif q == 5:
        allowed = {0, 1, 4}
    else:
        raise ValueError(q)
    zi = freqs.index(tuple(0 for _ in range(d)))
    zidx = [i for i, k in enumerate(freqs) if k != tuple(0 for _ in range(d)) and all(x in allowed for x in k)]
    kclique = 2 ** d

    Arows, b, names = [], [], []

    def add(row, rhs, name):
        Arows.append(np.asarray(row, float)); b.append(float(rhs)); names.append(name)

    for j in range(len(orbs)):
        r = np.zeros(len(orbs)); r[j] = 1
        add(r, cval, ("a_upper", orbs[j]))
        add(-r, 0.0, ("a_lower", orbs[j]))
    for w in verts:
        r = np.zeros(len(orbs))
        for u in itertools.product([0, 1], repeat=d):
            diff = tuple((u[j] - w[j]) % q for j in range(d))
            r[oi[canonical_orbit(diff, q)]] += 1.0
        add(r, cval, ("clique_x_upper", w))
        add(-r, -((kclique + 1.0) * cval - 1.0), ("clique_1mx_upper", w))
    # Fourier equality rows: zero on B0\{0}; lambda_0 = n*c^2 from normalization RLT.
    Aeq = np.vstack([F[i] for i in zidx] + [F[zi]])
    beq = np.r_[np.zeros(len(zidx)), n * cval * cval]

    # All Fourier eigenvalues nonnegative (X >= 0).
    for i in range(n):
        add(-F[i], 0.0, ("lambda_nonneg", freqs[i]))

    cobj = np.zeros(len(orbs)); cobj[0] = -n  # minimize -n a_0
    Amat = np.asarray(Arows)
    res = linprog(cobj, A_ub=Amat, b_ub=np.asarray(b), A_eq=Aeq, b_eq=beq,
                  bounds=(None, None), method="highs")
    if not res.success:
        return {"q": q, "d": d, "success": False, "message": res.message}
    x = np.asarray(res.x)
    lam = F @ x
    bvals = Amat[len(orbs):len(orbs) + 2 * n] @ x
    upper = float(-res.fun / (theta ** d))
    # Dual certificate: scipy reports marginals for min c^T a.
    # c = A^T m + E^T e, m<=0 for <= constraints.  Let y=-m>=0, nu=-e:
    # n e0 = A^T y + E^T nu, and n a0 <= h^T y + beq^T nu.
    marg = np.asarray(res.ineqlin.marginals, float)
    meq = np.asarray(res.eqlin.marginals, float)
    y = -marg
    nu = -meq
    stationarity = np.max(np.abs(Amat.T @ y + Aeq.T @ nu - np.r_[n, np.zeros(len(orbs) - 1)]))
    dual_bound = float(np.asarray(b) @ y + beq @ nu)
    dual_bound_norm = dual_bound / (theta ** d)
    cert = {
        "upper_bound": upper,
        "dual_bound": dual_bound_norm,
        "max_dual_stationarity_residual": float(stationarity),
        "min_dual_multiplier": float(y.min()),
        "dual_nonnegative": bool(y.min() >= -1e-8),
        "dual_matches_primal": bool(abs(dual_bound_norm - upper) < 1e-8),
        "meaning": "certified upper bound on Phi_d(theta) if dual checks hold",
    }
    # Compact nonzero multipliers, so a reader can inspect the certificate.
    nz_ineq = [(names[i], float(y[i])) for i in range(len(y)) if abs(y[i]) > 1e-9]
    nz_eq = [{"frequency": list(freqs[zidx[i]]), "nu": float(nu[i])}
             for i in range(len(zidx)) if abs(nu[i]) > 1e-9]
    nz_eq.append({"frequency": list(freqs[zi]), "nu": float(nu[-1])})
    return {
        "q": q, "d": d, "theta": theta, "n": n, "c": cval,
        "n_orbits": len(orbs), "orbits": [list(o) for o in orbs],
        "orbit_counts": weights.tolist(),
        "orbit_values": x.tolist(),
        "lambda0": float(lam[zi]), "lambda_min": float(lam.min()),
        "max_a": float(x.max()), "min_a": float(x.min()),
        "max_clique_b": float(bvals.max()), "min_clique_b": float(bvals.min()),
        "upper_bound": upper,
        "dual_certificate": cert,
        "dual_nonzero_inequalities": nz_ineq,
        "dual_nonzero_equalities": nz_eq,
        "success": True,
    }


def main():
    t0 = time.time()
    out = {"schema": "shannon-c7-optimal-face-lead-rlt2-lp-v1",
           "campaign": "research/08_open_exploration/2026-12-20_optimal-face-booleanity",
           "description": "Lead independent RLT2+Shor/PSD relaxation; local checks; certified upper if dual passes.",
           "cases": {}}
    for q, d in [(7, 1), (7, 2), (5, 1), (5, 2)]:
        key = f"C{q}^{d}"
        out["cases"][key] = solve_case(q, d)
        print(key, out["cases"][key].get("upper_bound"), out["cases"][key].get("dual_certificate", {}).get("max_dual_stationarity_residual"))
    out["elapsed_s"] = time.time() - t0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
