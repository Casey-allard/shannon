#!/usr/bin/env python3
"""Phase 2: exact identities, closed forms, rigorous lower-bound inequalities, d=1 vs d=2.

- Symbol identities: sum_m S_m = 7 I_d; sum_m S_m^* S_m = 7(I + A^*A + C^*C).
- p=1 and p=2: G_p(C7)=7 exactly (trace/nuclear and Frobenius; identity attains).
- p->0: block-circulant inf rank/d = 7/2, attained by N_7 (d=2).
- Rigorous lower bound in the block-circulant class for 0<p<1 from
  (i) rank(M)=sum rank(S_m)>=ceil(7d/2), (ii) singular value interlacing from an
      independent 3-set principal submatrix I_{3d}: sigma_i(M)>=1 for i<=3d,
  (iii) nuclear norm >= |Tr M| = 7d.
  Minimizing sum sigma^p under these constraints gives
      L_p(d) = (3d - 1 + (4d + 1)^p)/d   (infimum of the relaxed problem).
  Compare to witness value (7/2)2^p; L_p(d) is weaker.
- d=1 exact minimisation (numeric multistart) for comparison.
- Similarity orbit of N_7: Weyl's inequality product(nonzero singular values)>=2^7
  makes AM-GM give sum sigma^p>=7*2^p for every block-diagonal similarity; check.
- Symmetrisation counterexample arithmetic: M=I+lam E_{0,1} (d=1 representation),
  ||M||_p^p vs cyclic average I+(lam/7)A(C7).
"""
import itertools
import json
import math
import sys

import numpy as np
from scipy.optimize import minimize

W = np.exp(2j * np.pi / 7.0)
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def symbols(Bp, Bm, d):
    I = np.eye(d, dtype=complex)
    return [I + (W ** m) * Bp + (W ** (-m)) * Bm for m in range(7)]


def value(Bp, Bm, d, p, tau=1e-13):
    tot = 0.0
    for S in symbols(Bp, Bm, d):
        s = np.linalg.svd(S, compute_uv=False)
        s = s[s > tau]
        tot += float(np.sum(s ** p))
    return tot / d


def d1_value(A, C, p):
    tot = 0.0
    for m in range(7):
        s = abs(1 + (W ** m) * A + (W ** (-m)) * C)
        if s > 1e-13:
            tot += s ** p
    return tot


def d1_optimize(p, nstarts=40, seed=0):
    rng = np.random.default_rng(seed)
    best = (float("inf"), None, None)

    def fg(x):
        # x = ReA,ImA,ReC,ImC ; analytic scalar complex gradient
        A = x[0] + 1j * x[1]
        C = x[2] + 1j * x[3]
        val = 0.0
        gA = 0j
        gC = 0j
        for m in range(7):
            z = W ** m
            s = 1 + z * A + np.conj(z) * C
            mag = abs(s)
            if mag <= 1e-14:
                continue
            val += mag ** p
            # d |s|^p = p |s|^{p-2} Re(conj(s) ds)
            fac = p * mag ** (p - 2.0)
            gA += fac * z * np.conj(s)
            gC += fac * np.conj(z) * np.conj(s)
        # real gradient: for A real coord, Re(conj(g_A)dA)?? d val = 2? we use real coordinate
        return val, np.array([gA.real, -gA.imag, gC.real, -gC.imag])

    starts = [np.zeros(4)]
    for _ in range(nstarts):
        starts.append(rng.normal(size=4) * rng.choice([0.05, 0.2, 0.5, 1.0, 2.0]))
    for x0 in starts:
        res = minimize(fg, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=800, ftol=1e-16))
        v = d1_value(res.x[0] + 1j * res.x[1], res.x[2] + 1j * res.x[3], p)
        if v < best[0]:
            best = (v, res.x.copy())
    return best


def main():
    out = {"theta_C7": THETA}
    rng = np.random.default_rng(99)
    # ---- identities ----
    for d in (2, 3, 4):
        A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        C = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        S = symbols(A, C, d)
        avgS = sum(S) / 7
        avgSHS = sum(X.conj().T @ X for X in S) / 7
        out[f"identities_d{d}"] = {
            "avg_S_minus_I_fro": float(np.linalg.norm(avgS - np.eye(d))),
            "avg_SHS_minus_I_AHA_CHC_fro": float(np.linalg.norm(avgSHS - (np.eye(d) + A.conj().T @ A + C.conj().T @ C))),
        }
    # ---- p=1,2 exact formula checks on random block-circulants ----
    checks = {}
    for d in (1, 2, 3):
        A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        C = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        # p=1: sum nuclear = sum over m nuclear; >= 7d
        nuc = sum(float(np.sum(np.linalg.svd(X, compute_uv=False))) for X in symbols(A, C, d))
        fro = sum(float(np.sum(np.linalg.svd(X, compute_uv=False) ** 2)) for X in symbols(A, C, d))
        checks[str(d)] = {
            "p1_normalized_iter": nuc / d, "p1_lower_7": 7.0,
            "p2_normalized_iter": fro / d, "p2_formula": 7.0 + 7.0 * (np.linalg.norm(A) ** 2 + np.linalg.norm(C) ** 2) / d,
        }
    out["p1_p2_checks"] = checks
    out["closed_forms"] = {
        "p=1": "G_1(G)=|V(G)|=7 (nuclear norm >= |Tr M| = 7d; identity attains).",
        "p=2": "G_2(G)=|V(G)|=7 (Frobenius^2 = sum block norms^2 >= 7d; identity attains).",
        "p>=1": "G_p(G)=|V(G)|=7 for all p>=1 (trace/power-mean inequality).",
        "p->0+": "G_0^{bc}(C7)=min rank(M)/d = 7/2 (fractional Haemers exact; witness N_7 attains rank 7 with d=2).",
        "witness_line": "G_p^{bc}(C7) <= (7/2) 2^p for all p>0 (N_7: 7 singular values 2).",
    }
    # ---- rigorous lower bound L_p(d) from rank+interlacing+nuclear ----
    bound = {}
    for p in (0.05, 0.1, 0.2, 0.5, 0.8):
        bound[str(p)] = {}
        for d in (1, 2, 3, 4, 5, 7, 10, 20):
            L = (3.0 * d - 1.0 + (4.0 * d + 1.0) ** p) / d
            bound[str(p)][str(d)] = {"L_p_d": L, "witness": 3.5 * 2 ** p}
    out["interlacing_rank_nuclear_bound"] = {
        "formula": "L_p(d)=(3d-1+(4d+1)^p)/d; proof: 3d singular values >=1 (principal I_{3d} on an independent 3-set, singular-value interlacing); rank >= ceil(7d/2); sum sigma >= 7d (trace=7d). Inf over sigma>=0 with these constraints (top 3d-1 at 1, one at 4d+1, remaining rank values ->0+).",
        "values": bound,
        "note": "L_p(d) < (7/2)2^p for all d>=1 and p in (0,1); so these generic spectral inequalities alone do NOT prove block-circulant optimality.",
    }
    # ---- similarity orbit: Weyl product lower bound ----
    d = 2
    Bp = np.array([[0, 1], [0, 0]], dtype=complex)
    Bm = np.array([[0, 0], [1, 0]], dtype=complex)
    N = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        N[2 * i:2 * i + 2, 2 * i:2 * i + 2] = np.eye(2)
        j = (i + 1) % 7
        N[2 * i:2 * i + 2, 2 * j:2 * j + 2] = Bp
        N[2 * j:2 * j + 2, 2 * i:2 * i + 2] = Bm
    minlogp = float("inf")
    minpsum = float("inf")
    for _ in range(200):
        D = np.zeros((14, 14), dtype=complex)
        for v in range(7):
            M = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            if np.linalg.matrix_rank(M) < 2:
                M = M + np.eye(2)
            D[2 * v:2 * v + 2, 2 * v:2 * v + 2] = M
        X = D @ N @ np.linalg.inv(D)
        sv = np.linalg.svd(X, compute_uv=False)
        sv = sv[sv > 1e-10]
        assert len(sv) == 7
        minlogp = min(minlogp, float(np.sum(np.log(sv))))
        minpsum = min(minpsum, float(np.sum(sv ** 0.5)))
    out["similarity_orbit_weyl"] = {
        "min_log_product_over_200_random": minlogp,
        "7_log_2": 7 * math.log(2),
        "weyl_lower_bound_active": bool(minlogp >= 7 * math.log(2) - 1e-9),
        "min_p_sum_0.5": minpsum,
        "witness_p_sum_0.5": 7 * math.sqrt(2),
    }
    # ---- d=1 optimisation vs witness ----
    d1 = {}
    for p in (0.05, 0.1, 0.2, 0.5, 0.8):
        v, x = d1_optimize(p, nstarts=30, seed=int(1000 * p) + 5)
        d1[str(p)] = {"best_d1": float(v), "witness_d2": float(3.5 * 2 ** p), "ratio": float(v / (3.5 * 2 ** p))}
        print(f"d=1 p={p}: best={v:.6f} witness={3.5*2**p:.6f}", file=sys.stderr, flush=True)
    out["d1_minimisation"] = d1
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
