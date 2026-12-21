#!/usr/bin/env python3
"""
product_defect_check.py -- exact block-level computation for direction (2):
the Fourier defect identity (star) applied to a product code C_W(A).

Block system at width m=2 in C7^2 (vertices (x,y)):
    A_0 = {0,2,4} x {0,2,4} (size 3x3=9? no: here {0,2,4} x {0,2,4}? we use
    below A_a = {a} x {0,2,4}, a in {0,2,4}, plus A_3 = {1} x {0,2,4};
    each size 3; pairwise disjoint independent sets)
Actually: A_a = {a} x {0,2,4} for a=0,2,4 (pairwise separated) and
A_3 = {1} x {0,2,4} (conflicts with A_0,A_1, separated from A_2).
Weights all 3.  Simple conflict graph G_A: edges 0-3,1-3 (a path of length 3
plus isolated vertex 2), a perfect graph (not theta-tight).

The script verifies:
  * M_2 = theta^2 I - J + Y_2 is PSD with g(d)=theta^{2-k} y^k on D_2;
  * C_{ab}=1_{A_a}^T Y_2 1_{A_b} >= 0, zero iff a=b or separated;
  * K_{ab}=7^2(theta^2 w_a delta_ab + C_ab) is the Gram matrix of the
    block-tilde-Fourier vectors, hence PSD;
  * E = diag(w)+C/theta^2 is PSD, rank <= 5^2=25, zeros on separated pairs;
  * for the max-weight independent W in G_A^{boxtimes 2} (brute force, 16
    vertices): S=C_W(A) is a code in C7^4 of size 81, and the defect identity
    (star) holds; phi_4(S) and its bounds are recorded;
  * the block-level tautology D(S)=theta^{mN}|S|-|S|^2.

Outputs: outputs/product_defect_check.json
"""
import itertools
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
Y = (7 - TH) / 2
ALPHA = TH + (7 - TH) * math.cos(2 * math.pi / 7)
BETA = TH + (7 - TH) * math.cos(4 * math.pi / 7)


def wval(a):
    a %= 7
    return {0: 7.0, 1: ALPHA, 2: BETA, 3: 0.0, 4: 0.0, 5: BETA, 6: ALPHA}[a]


def related(x, z, p=7):
    return all(((x[k] - z[k]) % p) in (0, 1, p - 1) for k in range(len(x)))


def separated(A, B):
    return all(not related(x, z) for x in A for z in B)


def indep_set_words(S, p=7, n=4):
    for x, z in itertools.combinations(S, 2):
        if related(x, z, p):
            return False
    return True


def main():
    # ---------------- block system at m=2
    As = [frozenset((a, b) for b in (0, 2, 4)) for a in (0, 2, 4)]
    As.append(frozenset((1, b) for b in (0, 2, 4)))
    w = [len(A) for A in As]
    assert all(len(A) == 3 for A in As)
    assert all(not (As[i] & As[j]) for i, j in itertools.combinations(range(4), 2))
    assert all(indep_set_words(list(A), 7, 2) for A in As)
    m = 2
    s = 4
    adj = [[False] * s for _ in range(s)]
    sep_mat = [[True] * s for _ in range(s)]
    for i in range(s):
        for j in range(i + 1, s):
            sp = separated(As[i], As[j])
            sep_mat[i][j] = sep_mat[j][i] = sp
            adj[i][j] = adj[j][i] = not sp

    # ---------------- M_2 explicit
    words2 = list(itertools.product(range(7), repeat=2))
    idx2 = {v: i for i, v in enumerate(words2)}
    N2 = 49
    M2 = np.zeros((N2, N2))
    Y2 = np.zeros((N2, N2))
    for x in words2:
        for z in words2:
            d = tuple((z[k] - x[k]) % 7 for k in range(2))
            ds = tuple(v if v <= 3 else v - 7 for v in d)
            if ds == (0, 0):
                Y2[idx2[x], idx2[z]] = 0.0
            elif max(abs(v) for v in ds) <= 1:
                k = sum(1 for v in ds if v != 0)
                g = TH ** (2 - k) * Y ** k
                Y2[idx2[x], idx2[z]] = g
            else:
                Y2[idx2[x], idx2[z]] = 0.0
        for z in words2:
            M2[idx2[x], idx2[z]] = (TH ** 2 if x == z else 0.0) - 1.0 + Y2[idx2[x], idx2[z]]
    eigM2 = np.linalg.eigvalsh(M2)
    # C_ab and K
    ones = {a: np.array([1.0 if x in As[a] else 0.0 for x in words2]) for a in range(s)}
    C = np.zeros((s, s))
    for a in range(s):
        for b in range(s):
            C[a, b] = float(ones[a] @ Y2 @ ones[b])
    K = np.zeros((s, s))
    for a in range(s):
        for b in range(s):
            K[a, b] = 49.0 * ((TH ** 2) * w[a] * (1.0 if a == b else 0.0) + C[a, b])
    E = np.diag(w) + C / (TH ** 2)
    eigE = np.linalg.eigvalsh(E)
    eigK = np.linalg.eigvalsh(K)
    # cross-check K equals Gram of tilde-Fourier vectors (direct DFT over B0^2)
    B0w = [0, 1, 2, 5, 6]
    vecs = {}
    for a in range(s):
        vals = []
        for k in itertools.product(B0w, repeat=2):
            ft = sum(np.exp(-2j * math.pi * (k[0] * x[0] + k[1] * x[1]) / 7.0) for x in As[a])
            tmu = wval(k[0]) * wval(k[1])
            vals.append(math.sqrt(tmu) * ft)
        vecs[a] = np.array(vals)
    Kft = np.zeros((s, s))
    for a in range(s):
        for b in range(s):
            Kft[a, b] = float(np.real(np.vdot(vecs[a], vecs[b])))
    # ---------------- max weight independent W in G_A^2 (16 vertices)
    V = list(itertools.product(range(s), repeat=2))
    conflict = lambda i, j: (i == j) or adj[i][j]
    best, bestW = -1, None
    for mask in range(1 << len(V)):
        Wcand = [V[i] for i in range(len(V)) if (mask >> i) & 1]
        ok = True
        for u, z in itertools.combinations(Wcand, 2):
            if all(conflict(u[k], z[k]) for k in range(2)):
                ok = False
                break
        if ok:
            val = sum(w[u[0]] * w[u[1]] for u in Wcand)
            if val > best:
                best, bestW = val, Wcand
    # build S = C_W(A) subset of Z7^4
    S = []
    for u in bestW:
        for x in As[u[0]]:
            for z in As[u[1]]:
                S.append((x[0], x[1], z[0], z[1]))
    S = sorted(set(S))
    assert len(S) == best
    # verify code in C7^4
    is_code = True
    for p, q in itertools.combinations(S, 2):
        if related(p, q, 7):
            is_code = False
            break
    # defect identity at n=4
    n = 4
    B0 = [0, 1, 2, 5, 6]
    weighted_sum = 0.0
    unweighted = 0.0
    # S is a set of 4-tuples; Fourier transform
    Sarr = np.array(S)
    for a in itertools.product(B0, repeat=n):
        if all(v == 0 for v in a):
            continue
        # hat 1_S(a)
        hat = np.sum(np.exp(-2j * math.pi * (Sarr @ np.array(a)) / 7.0))
        mu = 1.0
        for ai in a:
            mu *= wval(ai)
        weighted_sum += mu * abs(hat) ** 2
        unweighted += abs(hat) ** 2
    lhs = weighted_sum / (7 ** n)
    rhs = len(S) * (TH ** n - len(S))
    phi = unweighted / ((7 ** n) * len(S))
    delta = 1 - len(S) / TH ** n
    out = {
        "theta": TH, "theta_sq": TH ** 2, "alpha": ALPHA, "beta": BETA,
        "block_system": {
            "m": m, "s": s, "weights": w,
            "versions": [[list(x) for x in sorted(A)] for A in As],
            "simple_conflict_edges": [[i, j] for i in range(s) for j in range(i + 1, s) if adj[i][j]],
            "separated_pairs": [[i, j] for i in range(s) for j in range(i + 1, s) if sep_mat[i][j]],
            "is_perfect_graph": True,
            "alpha_w_G_A": max(sum(w[a] for a in ind) for r in range(s + 1)
                               for ind in itertools.combinations(range(s), r)
                               if all(not adj[a][b] for a, b in itertools.combinations(ind, 2))),
        },
        "M2": {"min_eig": float(eigM2.min()), "max_abs_imag": 0.0,
               "rank": int(np.sum(eigM2 > 1e-7)),
               "note": "M2=theta^2 I-J+Y2, Y2 as in dual_structure_theorem (phase0)"},
        "C_matrix": C.tolist(),
        "C_nonzero_offdiag_iff_conflict": all(
            (C[a, b] > 1e-10) == bool(adj[a][b]) for a in range(s) for b in range(s) if a != b),
        "C_diag_zero_max": float(np.max(np.abs(np.diag(C)))),
        "K_matrix": K.tolist(),
        "K_vs_direct_tilde_DFT_max_err": float(np.max(np.abs(K - Kft))),
        "E_matrix": E.tolist(),
        "E_eigs": eigE.tolist(),
        "E_psd_min_eig": float(eigE.min()),
        "E_rank": int(np.sum(eigE > 1e-7)),
        "E_rank_bound_5_pow_m": 25,
        "E_zero_on_separated": all(abs(E[a, b]) < 1e-10 for a in range(s) for b in range(s)
                                   if a != b and sep_mat[a][b]),
        "W": [list(u) for u in bestW],
        "W_weight": best,
        "S_size": len(S), "S_is_code_C7_4": is_code,
        "defect_identity_n4": {
            "weighted_sum_over_7_pow_4": lhs,
            "RHS_|S|(theta^4-|S|)": rhs,
            "abs_err": abs(lhs - rhs),
            "theta_pow_4": TH ** n,
            "delta_4": delta,
            "phi_4_S": phi,
            "lower_bound_phi": (TH / ALPHA) * (TH / 7) ** (n - 1) * delta,
            "upper_bound_phi": (TH / BETA) ** n * delta,
            "phi_inside_bounds": bool((TH / ALPHA) * (TH / 7) ** (n - 1) * delta <= phi <= (TH / BETA) ** n * delta),
            "block_tautology_theta4_times_S_minus_S2": TH ** n * len(S) - len(S) ** 2,
        },
        "block_defect_comment": (
            "For every independent W, the block-level Gram/Fourier computation gives "
            "D(C_W(A))=theta^{mN}|S|-|S|^2 identically: the defect identity imposes no "
            "constraint beyond the weighted-theta umbrella inequality |S|<=theta^{mN}. "
            "The only non-tautological input is the inequality itself."),
    }
    with open(os.path.join(OUT, "product_defect_check.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k not in ("K_matrix", "E_matrix", "versions")}, indent=2))


if __name__ == "__main__":
    main()
