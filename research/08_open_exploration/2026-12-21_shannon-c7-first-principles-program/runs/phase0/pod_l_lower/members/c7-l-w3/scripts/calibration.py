#!/usr/bin/env python3
"""
calibration.py -- C5, Kneser/Petersen, Haemers G27 and C7 small powers against
the exact dual/equality architecture of dual_structure_theorem.py.

Outputs: outputs/calibration.json
"""
import itertools
import json
import math
import os
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
TH5 = math.sqrt(5.0)


# ------------------------------------------------------------------ MILP helper
def strong_power_edges(p, n):
    V = list(itertools.product(range(p), repeat=n))
    idx = {v: i for i, v in enumerate(V)}
    edges = []
    for i, v in enumerate(V):
        for d in itertools.product((-1, 0, 1), repeat=n):
            if any(d):
                w = tuple((v[k] + d[k]) % p for k in range(n))
                j = idx[w]
                if j > i:
                    edges.append((i, j))
    return V, edges


def exact_alpha_strong(p, n):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    V, edges = strong_power_edges(p, n)
    N = len(V)
    A = lil_matrix((len(edges), N))
    for r, (i, j) in enumerate(edges):
        A[r, i] = 1
        A[r, j] = 1
    res = milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), -np.inf, 1),
               options={"time_limit": 60})
    assert res.status == 0, res.message
    chosen = [V[i] for i in range(N) if res.x[i] > 0.5]
    return len(chosen), chosen


def is_independent(S, p, n):
    for x, y in itertools.combinations(S, 2):
        if all(((x[k] - y[k]) % p) in (0, 1, p - 1) for k in range(n)):
            return False
    return True


# ------------------------------------------------------------------ C5
def c5_part():
    a5, b5 = exact_alpha_strong(5, 1)
    a52, S52 = exact_alpha_strong(5, 2)
    # explicit 5-code
    S = [(t, (2 * t) % 5) for t in range(5)]
    # dual construction for C5: y=(5-sqrt5)/2, w(a)=sqrt5+(5-sqrt5)cos(2pi a/5)
    y = (5 - TH5) / 2
    w = [TH5 + (5 - TH5) * math.cos(2 * math.pi * a / 5) for a in range(5)]
    # D_2^5 = {-1,0,1}^2 minus 0
    N = 25
    M = np.zeros((N, N))
    for x in range(5):
        for z in range(5):
            for u in range(5):
                pass
    # index (i,j) -> 5*i+j
    for i in range(5):
        for j in range(5):
            x = 5 * i + j
            for k in range(5):
                for l in range(5):
                    z = 5 * k + l
                    dx = (k - i) % 5
                    dy = (l - j) % 5
                    sx = dx if dx <= 2 else dx - 5
                    sy = dy if dy <= 2 else dy - 5
                    g = 0.0
                    if (sx, sy) != (0, 0) and abs(sx) <= 1 and abs(sy) <= 1:
                        ks = (1 if sx else 0) + (1 if sy else 0)
                        g = TH5 ** (2 - ks) * y ** ks
                    M[x, z] = (TH5 ** 2 if x == z else 0.0) - 1.0 + g
    v = np.zeros(N)
    for i, j in S:
        v[5 * i + j] = 1.0
    eig = np.linalg.eigvalsh(M)
    # Fourier energy of 1_S on B_0^5\{0} = {0,+-1}^2\{0}
    def ft(Sset, a, p=5):
        return sum(np.exp(-2j * math.pi * (a[0] * x + a[1] * y) / p) for x, y in Sset)
    e_bad = 0.0
    for a0 in range(5):
        for a1 in range(5):
            if a0 == 0 and a1 == 0:
                continue
            if (a0 <= 1 or a0 >= 4) and (a1 <= 1 or a1 >= 4):
                e_bad += abs(ft(S, (a0, a1))) ** 2
    return {
        "alpha_C5": a5,
        "alpha_C5_sq": a52,
        "theta_C5": TH5,
        "theta_C5_sq": TH5 ** 2,
        "five_code": S,
        "five_code_independent": is_independent(S, 5, 2),
        "M5_sq_min_eig": float(eig.min()),
        "M5_sq_times_indicator_norm": float(np.linalg.norm(M @ v)),
        "w5": w,
        "w5_zero_at_2": abs(w[2]) < 1e-14,
        "Fourier_energy_B0_minus_0": float(e_bad),
        "identity_RHS_absS_times_theta2_minus_absS": 5 * (TH5 ** 2 - 5),
        "note": ("C5: theta^2=5 is an integer, the 5-point code attains equality; "
                 "its indicator lies in ker M_5^{(2)} because the annihilator of "
                 "the subgroup {(t,2t)} has no nonzero frequency in {0,+-1}^2."),
    }


# ------------------------------------------------------------------ C7 small powers
def c7_small():
    a1, S1 = exact_alpha_strong(7, 1)
    a2, S2 = exact_alpha_strong(7, 2)
    y = (7 - TH) / 2
    w = [TH + (7 - TH) * math.cos(2 * math.pi * a / 7) for a in range(7)]

    def ft(Sset, a, n):
        p = 7
        return sum(np.exp(-2j * math.pi * sum(a[i] * s[i] for i in range(n)) / p) for s in Sset)

    def analyze(S, n, p=7):
        # weighted identity over B_0\{0}
        s = len(S)
        wsum = 0.0
        unweighted = 0.0
        total = 0.0
        for a in itertools.product(range(p), repeat=n):
            val = abs(ft(S, a, n)) ** 2
            if any(v == 0 for v in a):
                pass
            mu = 1.0
            for ai in a:
                mu *= w[ai]
            total += val
            if all((ai <= 2 or ai >= 5) for ai in a) and any(ai != 0 for ai in a):
                wsum += mu * val
                unweighted += val
        # (1/7^n) weighted sum should equal s*(theta^n - s)
        lhs = wsum / (p ** n)
        rhs = s * (TH ** n - s)
        phi = unweighted / ((p ** n) * s)
        delta = 1.0 - s / TH ** n
        return {
            "n": n, "size": s, "theta_pow_n": TH ** n,
            "delta": delta,
            "weighted_sum_normalised": lhs,
            "RHS_s*(theta^n-s)": rhs,
            "identity_abs_err": abs(lhs - rhs),
            "phi_unweighted_energy_fraction": phi,
            "bound_lower_theta_over_alpha_times_theta_over_7_pow_n_minus_1_times_delta":
                (TH / (TH + (7 - TH) * math.cos(2 * math.pi / 7))) * (TH / 7) ** (n - 1) * delta,
            "bound_upper_theta_over_beta_pow_n_times_delta":
                (TH / (TH + (7 - TH) * math.cos(4 * math.pi / 7))) ** n * delta,
            "total_parseval_check": total / (p ** n) - s,
        }

    r1 = analyze(S1, 1)
    r2 = analyze(S2, 2)
    r1["independent"] = is_independent(S1, 7, 1)
    r2["independent"] = is_independent(S2, 7, 2)
    r1["max_set"] = S1
    r2["max_set"] = S2
    return {
        "theta": TH, "theta_sq": TH ** 2, "theta_cube": TH ** 3,
        "alpha_C7": a1, "alpha_C7_sq": a2,
        "n1": r1, "n2": r2,
        "note": ("theta^d irrational for every d>=1, so alpha(C7^d)<theta^d always; "
                 "d=1: 3<3.3177; d=2: 10<11.0069. Both equalities are strict."),
    }


# ------------------------------------------------------------------ Kneser / Petersen / G27
def theta_sdp(adj):
    import cvxpy as cp
    n = len(adj)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i][j]:
                cons.append(X[i, j] == 0)
    p = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p.solve(solver="CLARABEL")
    return float(p.value)


def kneser_part():
    out = {}
    for (n, k) in [(5, 2), (6, 2)]:
        V = list(itertools.combinations(range(n), k))
        adj = [[bool(len(set(a) & set(b)) == 0) for b in V] for a in V]
        out["KG(%d,%d)" % (n, k)] = {
            "N": len(V),
            "alpha_by_EKR": math.comb(n - 1, k - 1),
            "theta_sdp": theta_sdp(adj),
        }
    out["note"] = ("Kneser graphs KG(n,k): theta = alpha = C(n-1,k-1) (Lovasz), so "
                   "Theta=alpha=theta exactly (Petersen KG(5,2): 4). Theta-tightness "
                   "comes from a dual kernel containing an independent-set indicator.")
    return out


def build_g27():
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)] +
             [("c", i, j) for i in range(6) for j in range(i + 1, 6)])

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=float)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A


def g27_part():
    A = build_g27()
    eig = np.linalg.eigvalsh(A)
    rank = int(np.linalg.matrix_rank(np.eye(27) - A))
    return {
        "graph": "Haemers G27 = complement of Schlafli = SRG(27,10,1,5)",
        "theta": 9.0,
        "Theta_upper_Haemers": 7.0,
        "haemers_rank_I_minus_A": rank,
        "spectrum": sorted([round(float(x), 6) for x in eig], reverse=True),
        "contrast": ("theta(G27)=9 but Theta(G27)<=7<9: theta is NOT tight for a "
                     "non-theta-tight graph; no equality architecture/umbrella exists."),
    }


def main():
    res = {
        "C5": c5_part(),
        "C7_small": c7_small(),
        "Kneser": kneser_part(),
        "G27": g27_part(),
    }
    with open(os.path.join(OUT, "calibration.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    # compact print
    print("C5", {k: v for k, v in res["C5"].items() if k not in ("five_code", "note")})
    print("C7 n1", {k: v for k, v in res["C7_small"]["n1"].items() if k not in ("max_set",)})
    print("C7 n2", {k: v for k, v in res["C7_small"]["n2"].items() if k not in ("max_set",)})
    print("Kneser", res["Kneser"])
    print("G27", res["G27"])


if __name__ == "__main__":
    main()
