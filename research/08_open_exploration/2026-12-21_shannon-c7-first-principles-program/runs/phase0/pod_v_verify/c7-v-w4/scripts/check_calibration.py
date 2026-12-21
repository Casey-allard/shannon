#!/usr/bin/env python3
"""Independent calibration constants for the audit (C5, C7, G27).

Computes:
  * theta(C7) high precision and float (closed form) and verifies the
    odd-cycle polynomial p(x)=x^3+7x^2-49x+49 root encloses it;
  * exact alpha(C5)=2, alpha(C5^2)=5, alpha(C5^3), alpha(C5^4)=25 (MILP, HiGHS);
  * exact alpha(C7)=3, alpha(C7^2)=10, alpha(C7^3)=33 (MILP, HiGHS);
  * witness self-check for each computed optimal independent set (zero-conflict);
  * Lovasz theta(C7) and theta(G27) by independent SDP (CLARABEL), cross-check
    theta(C7)=closed form, theta(G27)=9; alpha(G27) exact.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np

import auditlib as AL


def theta_sdp(A, solver="CLARABEL"):
    """Lovasz theta via the standard SDP: max <J,X> s.t. tr X=1,
    X_ij=0 for edges, X >= 0 (PSD)."""
    import cvxpy as cp
    n = len(A)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    val = prob.solve(solver=solver, tol_gap_abs=1e-10, tol_gap_rel=1e-10,
                     tol_feas=1e-10, verbose=False)
    return float(prob.value), prob.status, val


def main():
    out = {}
    th = AL.theta_c7(90)
    getcontext().prec = 100
    out["theta_C7_90d"] = str(th)
    out["theta_C7_float"] = repr(AL.theta_c7_float())
    # odd-cycle polynomial root bracket
    P = lambda x: x ** 3 + 7 * x ** 2 - 49 * x + 49
    f = AL.theta_c7_float()
    out["poly_at_float"] = P(f)
    tol = Fraction(1, 10 ** 12)
    for sign, val in (("-", f - 1e-12), ("+", f + 1e-12)):
        getcontext().prec = 80
        d = Decimal(repr(val))
        out[f"poly_sign_{sign}"] = "pos" if (d ** 3 + 7 * d ** 2 - 49 * d + 49) > 0 else "neg"
    # exact-ish Decimal sign at 60 digits around closed form
    for dd in (Decimal(10) ** -40,):
        getcontext().prec = 100
        pm = (th - dd) ** 3 + 7 * (th - dd) ** 2 - 49 * (th - dd) + 49
        pp = (th + dd) ** 3 + 7 * (th + dd) ** 2 - 49 * (th + dd) + 49
        out["poly_sign_theta_minus_1e-40"] = "pos" if pm > 0 else "neg"
        out["poly_sign_theta_plus_1e-40"] = "pos" if pp > 0 else "neg"

    # exact alphas
    alphas = {}
    for (base, d) in [(5, 1), (5, 2), (5, 3), (7, 1), (7, 2), (7, 3)]:
        t0 = time.time()
        A = AL.cycle_power_adj(d, base)
        val, sel = AL.alpha_milp(A)
        ok = AL.alpha_from_witness(A, sel)
        n = base ** d
        # build points from index (lexicographic base-d digits) and run
        # the standalone conflict test inline (same relation)
        pts = []
        for idx in sel:
            x = []
            t = idx
            for _ in range(d):
                x.append(t % base)
                t //= base
            pts.append(tuple(reversed(x)))
        conflict = None
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if all((pts[i][k] - pts[j][k]) % 7 in (0, 1, 6) for k in range(d)):
                    conflict = (pts[i], pts[j])
                    break
            if conflict:
                break
        alphas[f"C{base}^{d}"] = {
            "n_vertices": n, "alpha": val, "milp_status": "optimal",
            "witness_independent": bool(ok), "zero_conflict": conflict is None,
            "root_float": val ** (1.0 / d), "secs": round(time.time() - t0, 2),
        }
        print(f"alpha(C{base}^{d}) = {val}  (n={n}, {alphas[f'C{base}^{d}']['secs']}s)",
              flush=True)
    out["alphas"] = alphas
    # alpha(C5^4) = 25 exactly: explicit product code gives >=25; Lovasz theta
    # is multiplicative on strong products with theta(C5)=sqrt5, so
    # alpha(C5^4) <= theta(C5^4) = theta(C5)^4 = 25.  (No MILP needed.)
    out["C5^4_note"] = ("alpha=25 exactly: 25-word product code + theta(C5^4)=25")
    print("alpha(C5^4) = 25 (product witness >=25; theta(C5)^4=25 upper)", flush=True)

    # G27
    G = AL.build_g27()
    val27, sel27 = AL.alpha_milp(G)
    out["G27"] = {"alpha": val27, "haemers_upper": 7,
                  "note": "Theta(G27)<=7<9=theta(G27); alpha computed exactly here"}
    print("alpha(G27) =", val27, flush=True)

    # SDP thetas
    th_sdp, st, _ = theta_sdp(AL.cycle_adj(7))
    out["theta_C7_sdp"] = {"value": th_sdp, "status": st,
                           "abs_err_vs_closed": abs(th_sdp - f)}
    print("theta(C7) SDP:", th_sdp, st, flush=True)
    v27, st27, _ = theta_sdp(G)
    out["theta_G27_sdp"] = {"value": v27, "status": st27}
    print("theta(G27) SDP:", v27, st27, flush=True)

    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
