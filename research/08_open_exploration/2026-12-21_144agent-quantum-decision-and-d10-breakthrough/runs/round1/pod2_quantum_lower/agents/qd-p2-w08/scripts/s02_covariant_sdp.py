#!/usr/bin/env python3
"""s02: cvxpy + CLARABEL Gram/outer-product SDP relaxations for covariant
general-PSD factor ansatze at d=7.

Two families:

(A) FULL site-translation covariance, beta_i^u = D_u B_i D_u^* with
    B_i = Y_i Y_i^* (Y_i in C^{7 x s}, factor rank s; s=7 covers all PSD B_i).
    Normalization: rho = I/7, Tr(B_i) = 1/49.
    Cross (i != j, w in S={-1,0,1}^2): ||Y_i^* D_w Y_j||_F^2 = 0, i.e. the
    matrix Y_i^* D_w Y_j = 0.  This is a nonlinear (bilinear) constraint on Y.

    RELAXATION: let x = vec_i(Y_i) (all messages, coordinates, columns) and
    X = x x^* rank-1.  Entries X_{(i,a,k),(j,b,l)} = Y_{i,a,k} conj(Y_{j,b,l}).
    The constraints Tr(B_i)=1/49 and Y_i^* D_w Y_j = 0 are LINEAR in X, and
    X >> 0 is convex.  We additionally average over message permutations,
    which is WLOG for the SDP relaxation (convex + S_m invariant):
        X_{ij} = X_d (i=j), X_o (i != j);
        P = X_d - X_o >> 0  (mult m-1),  Q = X_d+(m-1)X_o >> 0 (mult 1).
    Local dimension d*s = 7s; tiny SDPs.

    NOTE: X is relaxed from rank 1; feasibility is only a relaxation of the
    actual factor model, infeasibility is a proof of no rank-s (and for s=7,
    no general PSD) covariant ensemble.  For full covariance we already have
    the exact rank-count no-go m<=7.

(B) CYCLIC order-7 (Z7) translation covariance along direction t in Z7^2.
    Sites V split into 7 orbits u = r_n + m t (n,m in Z7); U=diag(w^{e_a}),
    e_a = 0..6 (distinct characters; U order 7).  Seeds Y_i^n in C^{7 x s}:
        beta_i^{r_n+m t} = U^m Y_i^n Y_i^{n*} U^{*m}.
    Normalization (rho = I/7): for each coordinate a,
        sum_{n,k} |(Y_i^n)_{a k}|^2 = 1/49.
    Also offers free diagonal rho (any U-invariant rho commuting with U, trace1):
        sum_{a,n,k} |(Y_i^n)_{a k}|^2 = 1/7.
    Cross: for i != j and confusable pair (r_n+m t, r_{n'}+(m+h)t):
        Y_i^{n*} U^h Y_j^{n'} = 0   (s x s matrix, all k,l).
    With U diagonal this is linear in X as above.

    RELAXATION: same outer-product PSD X, message-symmetrized P,Q of size
    49s x 49s.  s=1 is rank-one per site; s=7 covers general PSD per site.

Outputs: outputs/s02_sdp_results.json
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import cvxpy as cp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w08_lib as L  # noqa: E402

W7 = L.w7
SHIFTS = L.SHIFTS
VID = L.VID


def orbit_decomp(t):
    t = np.array(t, dtype=int) % 7
    n_idx = np.full(49, -1, dtype=int)
    m_idx = np.zeros(49, dtype=int)
    reps = []
    for u, (a, b) in enumerate(L.VERT):
        if n_idx[u] >= 0:
            continue
        n = len(reps)
        reps.append((a, b))
        cur = np.array([a, b], dtype=int)
        for m in range(7):
            pt = (int(cur[0]), int(cur[1]))
            ui = VID[pt]
            if n_idx[ui] != -1 and n_idx[ui] != n:
                raise RuntimeError("orbit overlap")
            n_idx[ui] = n
            m_idx[ui] = m
            cur = (cur + t) % 7
    assert len(reps) == 7
    return n_idx, m_idx, reps


def cyclic_triples(t):
    """All (n,n',h) such that r_{n'} + h t - r_n is in N={-1,0,1}^2 mod 7."""
    n_idx, m_idx, reps = orbit_decomp(t)
    t = np.array(t, dtype=int) % 7
    triples = []
    for n in range(7):
        rn = np.array(reps[n], dtype=int)
        for n2 in range(7):
            rn2 = np.array(reps[n2], dtype=int)
            for h in range(7):
                d = (rn2 + h * t - rn) % 7
                if all(int(x) <= 1 or int(x) >= 6 for x in d):
                    triples.append((n, n2, h, tuple(int(x) for x in d)))
    return triples, reps


def _check_feasible(prob, X=None):
    return {"status": str(prob.status), "solver_status": None}


def solve_full_cov(m, s, D_ops, time_limit=None):
    """SDP relaxation for full site-translation covariance, rank-s factors."""
    d = 7
    dloc = d * s
    P = cp.Variable((dloc, dloc), hermitian=True)
    Q = cp.Variable((dloc, dloc), hermitian=True)
    M = Q - P
    cons = [P >> 0, Q >> 0]
    # normalization: Tr X_d = (Tr Q + (m-1) Tr P)/m = 1/49
    cons.append(cp.real(cp.trace(Q + (m - 1) * P)) == m / 49.0)
    # cross: all ordered pairs i != j represented by X_o=(Q-P)/m, all w in S
    for (d1, d2) in SHIFTS:
        Dw = D_ops[((d1 % 7), (d2 % 7))]
        for k in range(s):
            for l in range(s):
                expr = 0
                for a in range(d):
                    for b in range(d):
                        if abs(Dw[a, b]) > 1e-15:
                            expr = expr + Dw[a, b] * M[b * s + l, a * s + k]
                cons.append(expr == 0)
    prob = cp.Problem(cp.Minimize(0), cons)
    t0 = time.time()
    try:
        kwargs = {}
        if time_limit is not None:
            kwargs["time_limit"] = float(time_limit)
        prob.solve(solver="CLARABEL", verbose=False, **kwargs)
        status = prob.status
    except Exception as e:  # noqa: BLE001
        status = "ERROR:" + repr(e)
    out = {
        "family": "full_site_translation_covariant",
        "m": m, "d": d, "s": s, "dloc": dloc,
        "n_psd_blocks": [dloc, dloc],
        "n_eq_constraints": len(cons) - 2,
        "status": str(status), "solve_time_sec": round(time.time() - t0, 3),
        "rho_mode": "I/7",
    }
    if status in ("optimal", "optimal_inaccurate"):
        # evaluate constraint residuals at solution
        Pv = P.value
        Qv = Q.value
        Mv = Qv - Pv
        res_norm = float(abs(np.real(np.trace(Qv + (m - 1) * Pv)) - m / 49.0))
        worst = 0.0
        for (d1, d2) in SHIFTS:
            Dw = D_ops[((d1 % 7), (d2 % 7))]
            for k in range(s):
                for l in range(s):
                    val = sum(Dw[a, b] * Mv[b * s + l, a * s + k]
                              for a in range(d) for b in range(d))
                    worst = max(worst, abs(val))
        out["max_linear_eq_residual"] = max(res_norm, worst)
        out["min_eig_P"] = float(np.min(np.linalg.eigvalsh(0.5 * (Pv + Pv.conj().T))))
        out["min_eig_Q"] = float(np.min(np.linalg.eigvalsh(0.5 * (Qv + Qv.conj().T))))
    return out


def solve_cyclic_cov(m, s, t, rho_mode="I7", time_limit=None):
    """SDP relaxation for cyclic order-7 covariance along t, rank-s factors."""
    triples, reps = cyclic_triples(t)
    # n_idx/m_idx not needed explicitly beyond triples
    d = 7
    dloc = 7 * d * s  # (orbit n, coord a, factor k)

    def idx(n, a, k):
        return (n * d + a) * s + k

    P = cp.Variable((dloc, dloc), hermitian=True)
    Q = cp.Variable((dloc, dloc), hermitian=True)
    M = Q - P
    cons = [P >> 0, Q >> 0]
    # X_d = (Q + (m-1)P)/m
    # normalization
    if rho_mode == "I7":
        # sum_{n,k} X_d[(n,a,k),(n,a,k)] = 1/49 for each coordinate a
        for a in range(d):
            expr = 0
            for n in range(7):
                for k in range(s):
                    ii = idx(n, a, k)
                    expr = expr + Q[ii, ii] + (m - 1) * P[ii, ii]
            cons.append(cp.real(expr) == m / 49.0)
    elif rho_mode == "free_diag":
        expr = 0
        for n in range(7):
            for a in range(d):
                for k in range(s):
                    ii = idx(n, a, k)
                    expr = expr + Q[ii, ii] + (m - 1) * P[ii, ii]
        cons.append(cp.real(expr) == m / 7.0)
    else:
        raise ValueError(rho_mode)
    # cross: U = diag(w^{a}) with exponents e_a=a
    for (n, n2, h, dvec) in triples:
        for k in range(s):
            for l in range(s):
                expr = 0
                for a in range(d):
                    u = W7 ** ((h * a) % 7)
                    expr = expr + u * M[idx(n2, a, l), idx(n, a, k)]
                cons.append(expr == 0)
    prob = cp.Problem(cp.Minimize(0), cons)
    t0 = time.time()
    try:
        kwargs = {}
        if time_limit is not None:
            kwargs["time_limit"] = float(time_limit)
        prob.solve(solver="CLARABEL", verbose=False, **kwargs)
        status = prob.status
    except Exception as e:  # noqa: BLE001
        status = "ERROR:" + repr(e)
    out = {
        "family": "cyclic_Z7_covariant",
        "m": m, "d": d, "s": s, "direction": list(t),
        "rho_mode": rho_mode, "dloc": dloc,
        "n_psd_blocks": [dloc, dloc],
        "n_eq_constraints": len(cons) - 2,
        "n_confusable_triples": len(triples),
        "status": str(status), "solve_time_sec": round(time.time() - t0, 3),
    }
    if status in ("optimal", "optimal_inaccurate"):
        Pv = P.value
        Qv = Q.value
        Mv = Qv - Pv
        worst = 0.0
        for (n, n2, h, dvec) in triples:
            for k in range(s):
                for l in range(s):
                    val = sum(W7 ** ((h * a) % 7) * Mv[idx(n2, a, l), idx(n, a, k)]
                              for a in range(d))
                    worst = max(worst, abs(val))
        out["max_cross_eq_residual"] = worst
        if rho_mode == "I7":
            normv = max(abs(sum(Qv[idx(n, a, k), idx(n, a, k)]
                                + (m - 1) * Pv[idx(n, a, k), idx(n, a, k)]
                                for n in range(7) for k in range(s)) - m / 49.0)
                        for a in range(d))
        else:
            normv = abs(sum(Qv[idx(n, a, k), idx(n, a, k)]
                            + (m - 1) * Pv[idx(n, a, k), idx(n, a, k)]
                            for n in range(7) for a in range(d) for k in range(s))
                        - m / 7.0)
        out["max_norm_eq_residual"] = float(normv)
        out["min_eig_P"] = float(np.min(np.linalg.eigvalsh(0.5 * (Pv + Pv.conj().T))))
        out["min_eig_Q"] = float(np.min(np.linalg.eigvalsh(0.5 * (Qv + Qv.conj().T))))
    return out


def main():
    X, Z, D = L.build_weyl(7)
    D_ops = {(a, b): D[(a, b)] for a in range(7) for b in range(7)}
    out = {
        "description": "cvxpy CLARABEL Gram/outer-product SDP relaxation for "
                       "covariant rank-s factor ensembles at d=7 on C7 strong C7",
        "solver": "CLARABEL (via cvxpy)",
        "runs": [],
    }
    L.save_json("s02_sdp_results.json", out)

    def add(r):
        out["runs"].append(r)
        L.save_json("s02_sdp_results.json", out)

    # calibration: full covariance small m (actual rank-one solutions exist for m=2,3)
    for m in (2, 3, 7, 8, 11):
        r = solve_full_cov(m, 1, D_ops)
        add(r)
        print("FULL m=%d s=1 -> %s (%.2fs)" % (m, r["status"], r["solve_time_sec"]),
              flush=True)
    for s in (2, 3, 7):
        r = solve_full_cov(11, s, D_ops)
        add(r)
        print("FULL m=11 s=%d -> %s (%.2fs)" % (s, r["status"], r["solve_time_sec"]),
              flush=True)

    tc = len(cyclic_triples((1, 0))[0])
    out["cyclic_triple_count_t10"] = tc
    L.save_json("s02_sdp_results.json", out)
    # cyclic Z7 covariance, targeted short set
    for t in [(1, 0), (1, 2)]:
        for rho_mode in ("I7", "free_diag"):
            r = solve_cyclic_cov(11, 1, t, rho_mode=rho_mode)
            add(r)
            print("CYC t=%s m=11 s=1 rho=%s -> %s (%.2fs)"
                  % (t, rho_mode, r["status"], r["solve_time_sec"]), flush=True)
    for s in (2, 7):
        r = solve_cyclic_cov(11, s, (1, 0), rho_mode="I7")
        add(r)
        print("CYC t=(1, 0) m=11 s=%d rho=I7 -> %s (%.2fs)"
              % (s, r["status"], r["solve_time_sec"]), flush=True)
    L.save_json("s02_sdp_results.json", out)
    print("saved outputs/s02_sdp_results.json")


if __name__ == "__main__":
    main()
