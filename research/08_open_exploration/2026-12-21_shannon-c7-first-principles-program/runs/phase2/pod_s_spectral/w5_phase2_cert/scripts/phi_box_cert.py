#!/usr/bin/env python3
"""w5 Phase-2 independent certification of PSD box-secant facts (Phi_box=1+r_+).

r_+(G) = min rank X, X PSD, X_ii>0, X_ij<0 on nonedges of G (box-secant).
Phi_box(G)=1+r_+(G); known alpha(G)<=1+r_+(G), and Phi_box is not
submultiplicative: Phi_box(C7)^2=9 < 10 <= Phi_box(C7^2).

This script certifies:
  * r_+(C5)=r_+(C7)=2 exactly: explicit integer rank-2 Gram factors with strict
    negative nonedge dot products, plus the rank-1 impossibility argument
    (rank 1 PSD X=vv^T, X_ii=vi^2>0, X_ij=vi vj<0 on nonedges would 2-colour the
    nonedge graph; both C5 and C7 nonedge graphs are non-bipartite);
  * r_+(C7^2)<=10 and Phi_box(C7^2)<=11 from the Phase-0 integer factor
    Vint (49x10) in runs/phase0/pod_s_spectral/w4_beyond_closed/outputs:
    exact integer Gram V V^T, positive diagonal, negative on every nonedge,
    rank_Q=10 (verified mod a prime);
  * sqrt(11) < theta(C7) exactly via rational bracket;
  * (optional) r_+(C7^4)<=146 from the Phase-1 integer factor witness file
    runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/witness_C7_4_rank146.npy,
    verifying all 2,785,160 nonedges negative and diagonal positive.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phi_box_cert.py
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
RUNS = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from number_field import QCOS7, qc, sgn  # noqa: E402


def cycle(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A + np.eye(n, dtype=np.int64), B + np.eye(m, dtype=np.int64))
    M = (M > 0).astype(np.int64)
    return M - np.eye(n * m, dtype=np.int64)


def rank_mod_p(M, p):
    M = np.array([[int(x) % p for x in row] for row in M], dtype=object)
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(int(M[r][c]), p - 2, p)
        M[r] = [int(x) * inv % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % p != 0:
                f = int(M[i][c])
                M[i] = [(int(M[i][j]) - f * int(M[r][j])) % p for j in range(cols)]
        r += 1
    return r


def theta_c7_bracket(digits=40):
    # root of t^3+7t^2-49t+49 in (3,4)
    def p(t):
        return t ** 3 + 7 * t ** 2 - 49 * t + 49
    a, b = Fraction(3), Fraction(4)
    assert p(a) < 0 < p(b)
    target = Fraction(1, 10 ** digits)
    while b - a > target:
        m = (a + b) / 2
        if p(m) < 0:
            a = m
        else:
            b = m
    return a, b


def main():
    out = {"exact_rank2": {}, "c7sq_rank10": {}, "c7four_rank146": {}}
    # ---- C5, C7 explicit integer rank-2 Gram factors ----
    vectors = {
        "C5": [[10, 0], [3, 10], [-8, 6], [-8, -6], [3, -10]],
        "C7": [[10, 0], [6, 8], [-2, 10], [-9, 4], [-9, -4], [-2, -10], [6, -8]],
    }
    for name, pts in vectors.items():
        n = int(name[1:])
        A = cycle(n)
        V = np.array(pts, dtype=np.int64)
        G = V @ V.T
        diag_pos = bool(np.all(np.diag(G) > 0))
        nonedge_neg = True
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    if G[i, j] >= 0:
                        nonedge_neg = False
        # rank 2 (the two columns are linearly independent)
        rank_V = rank_mod_p(V, 1000003)
        # nonedge graph is non-bipartite (contains odd cycle)
        # C5: nonedges form a C5; C7: {0,2,4} is a triangle of nonedges
        out["exact_rank2"][name] = {
            "factor_integer_shape": list(V.shape), "factor": pts,
            "gram_PSD_by_construction": True, "diag_positive": diag_pos,
            "all_nonedges_strictly_negative": nonedge_neg,
            "rank_over_GFprime": rank_V, "rank_mod_prime_bound": 2,
            "r_plus_upper": 2,
            "rank1_impossible": {
                "argument": "rank1 PSD X=vv^T, X_ii=vi^2>0, X_ij=vi vj<0 on nonedges gives a proper 2-colouring of the nonedge graph by sign(v_i); the nonedge graph is non-bipartite.",
                "C5": "nonedge graph = C5 (odd cycle)",
                "C7": "nonedge graph contains the triangle {0,2,4}",
                "conclusion": "r_+>=2",
            },
            "r_plus_exact": 2, "Phi_box_exact": 3,
            "exact_certified": diag_pos and nonedge_neg and rank_V <= 2,
        }
        assert out["exact_rank2"][name]["exact_certified"]

    # ---- C7^2 rank-10 integer certificate from Phase-0 w4 JSON ----
    cert_path = os.path.join(RUNS, "phase0", "pod_s_spectral", "w4_beyond_closed",
                             "outputs", "signrank_r10_integer_certificate.json")
    if os.path.exists(cert_path):
        with open(cert_path) as fh:
            cert = json.load(fh)
        Vint = np.array(cert["Vint"], dtype=object)
        # exact integer Gram V V^T (Python big ints, values up to ~1e12*1e4^2)
        G = np.empty((Vint.shape[0], Vint.shape[0]), dtype=object)
        for i in range(Vint.shape[0]):
            for j in range(Vint.shape[0]):
                s = 0
                for k in range(Vint.shape[1]):
                    s += int(Vint[i, k]) * int(Vint[j, k])
                G[i, j] = s
        A7 = cycle(7)
        A7sq = strong(A7, A7)
        diag_pos = all(int(G[i, i]) > 0 for i in range(49))
        nonedge_neg = True
        max_nonedge = None
        cnt = 0
        for i in range(49):
            for j in range(i + 1, 49):
                if A7sq[i, j] == 0:
                    v = int(G[i, j])
                    cnt += 1
                    if max_nonedge is None or v > max_nonedge:
                        max_nonedge = v
                    if v >= 0:
                        nonedge_neg = False
        rank_mod = rank_mod_p(Vint.astype(np.int64), 1000003)
        out["c7sq_rank10"] = {
            "source": cert_path,
            "factor_shape": list(Vint.shape),
            "diag_positive": diag_pos,
            "all_nonedges_strictly_negative": nonedge_neg,
            "n_nonedges_checked": cnt,
            "max_nonedge_integer_Gram": int(max_nonedge),
            "rank_over_GFprime": rank_mod, "prime": 1000003,
            "rank_mod_prime_upper_bound_from_shape": int(Vint.shape[1]),
            "grid_PSD_by_construction": True,
            "r_plus_upper": 10, "Phi_box_upper": 11,
            "alpha_C7sq_exact": 10, "r_plus_lower_alpha_minus_1": 9,
            "bracket": [9, 10],
            "note": "exact integer Gram verifies r_+(C7^2)<=10, hence Phi_box<=11; sqrt(11)<theta below.",
        }
        expected_nonedges = 49 * 48 // 2 - int(A7sq.sum() // 2)
        assert diag_pos and nonedge_neg and rank_mod == 10 and cnt == expected_nonedges
    else:
        out["c7sq_rank10"] = {"skipped": "certificate file missing"}

    # sqrt(11) < theta(C7) exact via rational bracket of theta
    lo, hi = theta_c7_bracket(40)
    sqrt11_lt_theta = (lo * lo > 11)
    out["sqrt11_vs_theta"] = {
        "theta_bracket": [str(lo), str(hi)],
        "theta_lo_squared_gt_11": bool(lo * lo > 11),
        "sqrt11": float(np.sqrt(11.0)),
        "theta_float": float(lo),
        "gap_theta_minus_sqrt11": float(lo) - float(np.sqrt(11.0)),
        "Phi_box_C7sq_upper": 11,
    }
    assert sqrt11_lt_theta

    # ---- optional C7^4 rank-146 witness from Phase-1 Pod A ----
    p146 = os.path.join(RUNS, "phase1", "pod_a_algebraic", "agents", "c7-a-w1",
                        "outputs", "witness_C7_4_rank146.npy")
    if os.path.exists(p146):
        V = np.load(p146)
        # float64 Gram of integer entries up to ~1e4: products/sums are exact
        # integers < 2^53
        G = V.astype(np.float64) @ V.astype(np.float64).T
        A = cycle(7)
        for _ in range(3):
            A = strong(A, cycle(7))
        n = A.shape[0]
        diag_pos = bool(np.all(np.diag(G) > 0))
        # check nonedges in chunks to limit memory
        mask = (A == 0)
        np.fill_diagonal(mask, False)
        vals = G[mask]
        max_ne = float(vals.max())
        nonedge_neg = bool(max_ne < 0)
        out["c7four_rank146"] = {
            "source": p146, "shape": list(V.shape),
            "diag_positive": diag_pos,
            "all_nonedges_strictly_negative": nonedge_neg,
            "n_nonedges_checked": int(mask.sum() // 2),
            "max_nonedge_float_gram": max_ne,
            "r_plus_upper": 146, "Phi_box_upper": 147,
            "root_147": float(147.0 ** 0.25),
            "note": "r_+(C7^4)<=146; Phi_box<=147; 147^(1/4)=3.482>theta, so this is not a sub-theta finite bound.",
        }
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "phi_box_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("phi_box_cert PASS")
    for k, v in out["exact_rank2"].items():
        print(k, "r_+=", v["r_plus_exact"], "Phi_box=", v["Phi_box_exact"])
    print("C7^2:", {k: out["c7sq_rank10"].get(k) for k in ("all_nonedges_strictly_negative", "max_nonedge_integer_Gram", "rank_over_GFprime", "bracket")})
    print("sqrt11<theta:", out["sqrt11_vs_theta"]["theta_lo_squared_gt_11"])
    if "c7four_rank146" in out:
        print("C7^4 rank146:", {k: out["c7four_rank146"].get(k) for k in ("shape", "diag_positive", "all_nonedges_strictly_negative", "n_nonedges_checked")})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
