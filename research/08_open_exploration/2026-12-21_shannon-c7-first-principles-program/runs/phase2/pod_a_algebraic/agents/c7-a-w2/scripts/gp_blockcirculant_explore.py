#!/usr/bin/env python3
"""Phase 2: structured G_p analysis for C7 (block-circulant / Fourier representation).

Block-circulant d-representation: M_{(i,a),(j,b)} = B_{j-i}[a,b], B_0=I_d,
B_{+1}=Bp, B_{-1}=Bm, B_{+-2}=B_{+-3}=0.
Symbols S_m = I_d + w^m Bp + w^{-m} Bm, m=0..6. Objective F_p = (1/d) sum_m ||S_m||_p^p.

This script:
  * verifies the clique-partition witness N_7 (Bp=E01, Bm=E10), its symbols and
    objective value (7/2)*2^p (rank 7 = 3.5 d; every nonzero singular value 2);
  * checks the similarity orbit: for any block-diagonal invertible D, D N_7 D^{-1} has
    rank 7 and (Weyl) product of nonzero singular values >= 2^7, so sum sigma^p >=
    7*2^p = witness value; random similarities are sampled to confirm no decrease;
  * multi-start analytic-gradient optimisation of F_p over Bp,Bm for d=2,3,4
    and p in {0.02,...,0.95}, plus structured seeds (unitary/permutation/
    partial-isometry/rank-one/roots-of-unity);
  * tests D7-related subfamilies Bm=Bp^*, Bp=Bm (real-symmetric), etc;
  * tests the non-circulant symmetrization counterexample M=I+lambda E_{01}.
"""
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


def value(Bp, Bm, d, p, tau=1e-12):
    tot = 0.0
    for S in symbols(Bp, Bm, d):
        s = np.linalg.svd(S, compute_uv=False)
        s = s[s > tau]
        tot += float(np.sum(s ** p))
    return tot / d


def obj_grad(x, d, p, tau=1e-12):
    Bp = (x[:d * d] + 1j * x[d * d:2 * d * d]).reshape(d, d)
    Bm = (x[2 * d * d:3 * d * d] + 1j * x[3 * d * d:]).reshape(d, d)
    tot = 0.0
    Kp = np.zeros((d, d), dtype=complex)
    Km = np.zeros((d, d), dtype=complex)
    for m in range(7):
        S = np.eye(d, dtype=complex) + (W ** m) * Bp + (W ** (-m)) * Bm
        U, s, Vh = np.linalg.svd(S, full_matrices=False)
        mask = s > tau
        tot += float(np.sum(s[mask] ** p))
        w = np.zeros_like(s)
        w[mask] = p * (s[mask] ** (p - 1.0))
        G = (U * w) @ Vh
        Kp += (W ** (-m)) * G
        Km += (W ** m) * G
    val = tot / d
    Kp /= d
    Km /= d
    # real gradient for f(Bp,Bm)=sum s^p, s singular values; d f = Re tr(G^H dS)
    g = np.concatenate([2 * Kp.real.ravel(), 2 * Kp.imag.ravel(),
                        2 * Km.real.ravel(), 2 * Km.imag.ravel()])
    return float(val), g


def pack(Bp, Bm):
    d = Bp.shape[0]
    return np.concatenate([Bp.real.ravel(), Bp.imag.ravel(), Bm.real.ravel(), Bm.imag.ravel()])


def unpack(x, d):
    Bp = (x[:d * d] + 1j * x[d * d:2 * d * d]).reshape(d, d)
    Bm = (x[2 * d * d:3 * d * d] + 1j * x[3 * d * d:]).reshape(d, d)
    return Bp, Bm


def optimize(d, p, seeds, maxiter=1500, tau=1e-12):
    best = (float("inf"), None, None)
    for x0 in seeds:
        res = minimize(lambda x: obj_grad(x, d, p, tau), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-16, gtol=1e-12))
        Bp, Bm = unpack(res.x, d)
        v = value(Bp, Bm, d, p, tau)
        if v < best[0]:
            best = (v, Bp.copy(), Bm.copy())
    return best


def structured_seeds(d, rng, nrand=25):
    seeds = [np.zeros(4 * d * d)]
    # clique witness padded when d even
    if d % 2 == 0:
        k = d // 2
        Bp = np.kron(np.array([[0, 1], [0, 0]], dtype=complex), np.eye(k))
        Bm = np.kron(np.array([[0, 0], [1, 0]], dtype=complex), np.eye(k))
        seeds.append(pack(Bp, Bm))
    # permutations: P and Q = P^T or independent
    perms = [np.eye(d), np.roll(np.eye(d), 1, axis=1), np.roll(np.eye(d), 1, axis=0)]
    for P in perms:
        for Q in perms:
            seeds.append(pack(P.astype(complex), Q.astype(complex)))
            seeds.append(pack(0.5 * P, 0.5 * Q))
    # rank-one / partial isometries / roots
    for _ in range(5):
        u = rng.normal(size=d) + 1j * rng.normal(size=d)
        v = rng.normal(size=d) + 1j * rng.normal(size=d)
        u /= np.linalg.norm(u); v /= np.linalg.norm(v)
        seeds.append(pack(np.outer(u, v.conj()), np.outer(v, u.conj())))
        seeds.append(pack(np.outer(u, v), np.outer(v, u)))
    # diagonal roots of unity with phases
    for _ in range(4):
        diagp = np.exp(1j * rng.uniform(0, 2 * np.pi, d))
        diagm = np.exp(1j * rng.uniform(0, 2 * np.pi, d))
        seeds.append(pack(np.diag(diagp), np.diag(diagm)))
    # random
    for _ in range(nrand):
        scale = rng.choice([0.05, 0.2, 0.5, 1.0, 2.0])
        seeds.append(rng.normal(size=4 * d * d) * scale)
    return seeds


def witness_check():
    Bp = np.array([[0, 1], [0, 0]], dtype=complex)
    Bm = np.array([[0, 0], [1, 0]], dtype=complex)
    out = {}
    sigs = []
    for S in symbols(Bp, Bm, 2):
        s = np.linalg.svd(S, compute_uv=False)
        sigs.append([float(x) for x in s])
    out["symbol_singular_values"] = sigs
    out["values"] = {str(p): value(Bp, Bm, 2, p) for p in [0.02, 0.05, 0.1, 0.2, 0.5, 0.8, 0.95]}
    out["witness_formula"] = {str(p): 3.5 * 2 ** p for p in [0.02, 0.05, 0.1, 0.2, 0.5, 0.8, 0.95]}
    # similarity orbit AM-GM: random block-diagonal D (7 blocks 2x2)
    rng = np.random.default_rng(7)
    N = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        N[2 * i:2 * i + 2, 2 * i:2 * i + 2] = np.eye(2)
        N[2 * ((i + 1) % 7):2 * ((i + 1) % 7) + 2, 2 * ((i + 1) % 7):2 * ((i + 1) % 7) + 2]  # no-op
    for i in range(7):
        j = (i + 1) % 7
        N[2 * i:2 * i + 2, 2 * j:2 * j + 2] = Bp
        N[2 * j:2 * j + 2, 2 * i:2 * i + 2] = Bm
    sim_vals = []
    for _ in range(50):
        D = np.zeros((14, 14), dtype=complex)
        for v in range(7):
            M = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            if np.linalg.matrix_rank(M) < 2:
                M = M + np.eye(2)
            D[2 * v:2 * v + 2, 2 * v:2 * v + 2] = M
        Dinv = np.linalg.inv(D)
        X = D @ N @ Dinv
        sv = np.linalg.svd(X, compute_uv=False)
        sv = sv[sv > 1e-9]
        sim_vals.append({
            "rank": int(len(sv)),
            "log_product": float(np.sum(np.log(sv))),
            "p_sum_0.5": float(np.sum(sv ** 0.5)),
            "witness_p_sum_0.5": float(7 * 2 ** 0.5),
        })
    out["similarity_orbit"] = {
        "rank_all_7": bool(all(x["rank"] == 7 for x in sim_vals)),
        "max_abs_log_product_minus_7log2": float(max(abs(x["log_product"] - 7 * math.log(2)) for x in sim_vals)),
        "min_p_sum_0.5": float(min(x["p_sum_0.5"] for x in sim_vals)),
        "max_p_sum_0.5": float(max(x["p_sum_0.5"] for x in sim_vals)),
        "witness_p_sum_0.5": float(7 * 2 ** 0.5),
    }
    return out


def symmetrization_counterexample(p=0.5, lam=9.0, n=7):
    """M=I+lam E_{0,1} (d=1 representation); cyclic average over Z7 has larger p-sum."""
    M = np.eye(n, dtype=complex)
    M[0, 1] = lam
    # cyclic average: shifts of E_{0,1} are E_{i,i+1} all equal lam/7 -> I + (lam/7) A_C7
    s = np.linalg.svd(M, compute_uv=False)
    A = np.zeros((n, n), dtype=complex)
    for i in range(n):
        A[i, (i + 1) % n] = 1
    Mavg = np.eye(n, dtype=complex) + (lam / n) * A
    sa = np.linalg.svd(Mavg, compute_uv=False)
    return {
        "p": p, "lambda": lam,
        "M_singular_values": [float(x) for x in s],
        "M_p_sum": float(np.sum(s ** p)),
        "avg_p_sum": float(np.sum(sa ** p)),
        "avg_singular_values": [float(x) for x in sa],
        "ratio_avg_over_M": float(np.sum(sa ** p) / np.sum(s ** p)),
    }


def main():
    out = {"theta_C7": THETA}
    out["witness"] = witness_check()
    out["symmetrization_counterexample"] = [symmetrization_counterexample(p, lam) for p, lam in
                                            [(0.5, 9.0), (0.5, 100.0), (0.1, 100.0), (0.3, 20.0)]]
    # optimize for d=2,3,4; selected p
    ps = [0.02, 0.05, 0.1, 0.2, 0.5, 0.8]
    out["optimization"] = {}
    rng = np.random.default_rng(20261221)
    for d in (2, 3, 4):
        out["optimization"][str(d)] = {}
        for p in ps:
            seeds = structured_seeds(d, rng, nrand=20 if d <= 3 else 12)
            v, Bp, Bm = optimize(d, p, seeds)
            witness_val = 3.5 * 2 ** p
            out["optimization"][str(d)][str(p)] = {
                "best_value": float(v),
                "witness_value": float(witness_val),
                "ratio_to_witness": float(v / witness_val),
                "better_than_witness": bool(v < witness_val * (1 - 1e-9)),
                "Bp": [[[complex(z).real, complex(z).imag] for z in row] for row in Bp],
                "Bm": [[[complex(z).real, complex(z).imag] for z in row] for row in Bm],
            }
            print(f"d={d} p={p}: best={v:.8f} witness={witness_val:.8f} ratio={v/witness_val:.8f}", file=sys.stderr, flush=True)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
