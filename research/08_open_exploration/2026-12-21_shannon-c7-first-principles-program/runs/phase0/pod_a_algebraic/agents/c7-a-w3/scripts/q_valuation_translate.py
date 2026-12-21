#!/usr/bin/env python3
r"""Q-valuation (rational weighted order) translate-rank barrier for C7^d and C5^d.

Objects
-------
G = C_q^boxtimes d, q prime (q=7 main, q=5 calibration).  Identify V(G) with
Z/q^d = F_q^d.  Non-edges of 0 are N = (Z/q)^d \ {0, +-1}^d.

Group algebra A_d = F_q[X_1,...,X_d]/(X_i^q - 1) ~= R_d = F_q[y_1,...,y_d]/(y_i^q),
y_i = X_i - 1.  A feasible fitting polynomial is
    P = sum_{h in B^d} c_h X^h in A_d,  B = {0, +-1},  c_0 != 0.
The translate span of P is the ideal (G_P) in A_d, where G_P = sum_h P(h) X^h.
The polynomial/translate bound is  alpha(C_q^d) <= tau_d := min_P dim (G_P).

A Q-valuation is a weight w in Q_{>0}^d on the y-monomials, with
    nu_w(v) = min { w.alpha : [y^alpha] v != 0 },
    in_w(v) = sum_{alpha: w.alpha = nu_w(v)} v_alpha y^alpha.
(Every rational weight is represented below by an integer vector, scaling is
irrelevant.)

Proved barrier (see README, Theorem 1): for every d>=1, every w in Q_{>0}^d
and every nonzero P in W_d = span{X^h : h in B^d} (the whole fitting support,
feasible or not),
    dim_Fq (in_w(G_P)) >= (q-2)^d,
and hence tau_d >= (q-2)^d.  The bound is attained by the product polynomial
P* = prod_i q_0(x_i), q_0(t) = prod_{a in N_1}(t-a) = t^4 + t^2 + 1 (q=7).
For q=5, q_0(t)=t^2+1 and the floor is 3^d.

Run:  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error q_valuation_translate.py
"""
from __future__ import annotations

import json
import random
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
RNG = random.Random(20261221)


# ----------------------------------------------------------------------------
# exact modular linear algebra
# ----------------------------------------------------------------------------
def rank_mod(M: np.ndarray, p: int) -> int:
    """Rank of an integer matrix over F_p, exact (numpy int64 row reduction)."""
    A = (np.asarray(M, dtype=np.int64) % p).copy()
    rows, cols = A.shape
    rank = 0
    for c in range(cols):
        piv = -1
        for r in range(rank, rows):
            if A[r, c] % p:
                piv = r
                break
        if piv < 0:
            continue
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, c]) % p, -1, p)
        A[rank] = (A[rank] * inv) % p
        if rank + 1 < rows:
            cv = A[rank + 1:, c] % p
            nz = np.nonzero(cv)[0]
            if nz.size:
                A[rank + 1 + nz] = (A[rank + 1 + nz] - cv[nz, None] * A[rank][None, :]) % p
        rank += 1
        if rank == rows:
            break
    return rank


# ----------------------------------------------------------------------------
# group algebra helpers: X-basis <-> y-basis, multiplication matrices
# ----------------------------------------------------------------------------
def univar_X_power(h: int, p: int) -> list[int]:
    """(1+y)^h in F_p[y]/(y^p), h in {0,1,-1}; -1 means X^(p-1)."""
    if h == 0:
        v = [0] * p
        v[0] = 1
        return v
    if h == 1:
        v = [0] * p
        v[0] = 1
        v[1 % p] = v[1 % p] + 1 if p > 1 else 1
        return v
    if h == -1:
        # (1+y)^(p-1)
        v = [0] * p
        c = 1
        for k in range(p):
            v[k] = c % p
            # C(p-1,k+1) = C(p-1,k) * (p-1-k)/(k+1)
            c = c * (p - 1 - k) // (k + 1)
        return v
    raise ValueError(h)


def tensor_prod(vecs: list[list[int]], p: int) -> np.ndarray:
    """Kronecker product of coefficient vectors (C-order, last factor fastest)."""
    out = np.array([1], dtype=np.int64)
    for v in vecs:
        out = np.kron(out, np.array(v, dtype=np.int64) % p) % p
    return out


def y_exp_tuples(d: int, p: int) -> list[tuple[int, ...]]:
    """Exponent tuples alpha in {0,...,p-1}^d, indexed in base-p C-order."""
    return [tuple((i // (p ** (d - 1 - j))) % p for j in range(d)) for i in range(p ** d)]


def mul_matrix_y(v: np.ndarray, d: int, p: int) -> np.ndarray:
    """Matrix of multiplication by v in R_d = F_p[y]/(y_i^p), y-basis order."""
    N = p ** d
    exps = y_exp_tuples(d, p)
    # column beta -> sum over alpha with alpha+beta < p coordinatewise
    M = np.zeros((N, N), dtype=np.int64)
    # precompute index maps
    for beta_idx, beta in enumerate(exps):
        col = np.zeros(N, dtype=np.int64)
        for a_idx, alpha in enumerate(exps):
            c = int(v[a_idx])
            if c == 0:
                continue
            gamma = tuple(alpha[i] + beta[i] for i in range(d))
            if any(g >= p for g in gamma):
                continue
            g_idx = 0
            for g in gamma:
                g_idx = g_idx * p + g
            col[g_idx] = (col[g_idx] + c) % p
        M[:, beta_idx] = col
    return M


def group_conv_matrix_x(P: np.ndarray, d: int, p: int) -> np.ndarray:
    """Matrix M[a,x] = P(x - a) (mod p) on G=(Z/p)^d, X-basis order."""
    N = p ** d
    M = np.zeros((N, N), dtype=np.int64)
    for a in range(N):
        for x in range(N):
            # coordinatewise (x-a) mod p
            h_idx = 0
            aa = a
            xx = x
            for _ in range(d):
                ha = aa % p
                hx = xx % p
                h_idx = h_idx * p + ((hx - ha) % p)
                aa //= p
                xx //= p
            M[a, x] = int(P[h_idx])
    return M


def build_y_from_x(c_dict: dict[tuple[int, ...], int], d: int, p: int) -> np.ndarray:
    """X-basis element sum c_h X^h (h_i in {-1,0,1}) -> y-basis vector."""
    N = p ** d
    v = np.zeros(N, dtype=np.int64)
    for h, c in c_dict.items():
        if c % p == 0:
            continue
        factors = [univar_X_power(h[i], p) for i in range(d)]
        v = (v + (c % p) * tensor_prod(factors, p)) % p
    return v


def build_x_from_cdict(c_dict: dict[tuple[int, ...], int], d: int, p: int) -> np.ndarray:
    """X-basis coefficient vector sum c_h X^h; h_i in {-1,0,1}, index base-p."""
    N = p ** d
    v = np.zeros(N, dtype=np.int64)
    for h, c in c_dict.items():
        idx = 0
        for hi in h:
            idx = idx * p + (hi % p)
        v[idx] = (v[idx] + c) % p
    return v


def initial_form(v: np.ndarray, w: tuple[int, ...], d: int, p: int) -> np.ndarray:
    """w-initial (lowest weight) form of v in the y-basis."""
    exps = y_exp_tuples(d, p)
    weights = [sum(w[i] * e[i] for i in range(d)) for e in exps]
    mn = None
    for idx, val in enumerate(v):
        if int(val) % p:
            wt = weights[idx]
            if mn is None or wt < mn:
                mn = wt
    if mn is None:
        return np.zeros_like(v)
    out = np.zeros_like(v)
    for idx, val in enumerate(v):
        if int(val) % p and weights[idx] == mn:
            out[idx] = int(val) % p
    return out


# ----------------------------------------------------------------------------
# d = 1: exhaustive feasible enumeration and weight-table
# ----------------------------------------------------------------------------
def d1_exhaustive(p: int) -> dict:
    q0 = None
    # q0(t) = prod_{a in non-neighbours of 0} (t - a).  Non-neighbours: {2,...,p-2}
    coeff = [1]  # ascending power coefficients in F_p
    for a in range(2, p - 1):
        new = [0] * (len(coeff) + 1)
        for k, c in enumerate(coeff):
            new[k] = (new[k] - c * a) % p
            new[k + 1] = (new[k + 1] + c) % p
        coeff = new
    # evaluate q0 on F_p
    vals = []
    for t in range(p):
        s = 0
        for k, c in enumerate(coeff):
            s = (s + c * pow(t, k, p)) % p
        vals.append(s)
    q0 = vals
    # feasible P: c_0 = 1, c_1, c_{-1} arbitrary
    hist = {}
    best = []
    for c1 in range(p):
        for cm1 in range(p):
            cdict = {(0,): 1, (1,): c1, (p - 1,): cm1}
            P = build_x_from_cdict(cdict, 1, p)
            M = group_conv_matrix_x(P, 1, p)
            r = rank_mod(M, p)
            hist[r] = hist.get(r, 0) + 1
            if r == p - 2:
                best.append((c1, cm1))
    # product polynomial check
    Pstar = build_x_from_cdict({(0,): q0[0], (1,): q0[1], (p - 1,): q0[p - 1]}, 1, p)
    rstar = rank_mod(group_conv_matrix_x(Pstar, 1, p), p)
    return {
        "p": p,
        "q0_coeffs": coeff,
        "q0_values": q0,
        "feasible_count": p * p,
        "translate_rank_histogram": {str(k): v for k, v in sorted(hist.items())},
        "min_translate_rank": min(hist),
        "attained": (p - 2),
        "minimisers_c1_cm1": best,
        "product_poly_rank": int(rstar),
        "c0_of_product": int(q0[0]),
    }


# ----------------------------------------------------------------------------
# d >= 2: random feasible P, random weights
# ----------------------------------------------------------------------------
def random_feasible(d: int, p: int) -> np.ndarray:
    """Return X-basis coefficient vector of a random feasible P (c_0=1)."""
    N = p ** d
    P = np.zeros(N, dtype=np.int64)
    # enumerate all h in {0,+-1}^d
    hs = [()]
    for _ in range(d):
        hs = [h + (b,) for h in hs for b in (0, 1, p - 1)]
    for h in hs:
        idx = 0
        for hi in h:
            idx = idx * p + hi
        if all(hi == 0 for hi in h):
            P[idx] = 1
        else:
            P[idx] = RNG.randrange(p)
    return P


def x_to_y(P: np.ndarray, d: int, p: int) -> np.ndarray:
    N = p ** d
    v = np.zeros(N, dtype=np.int64)
    for idx, val in enumerate(P):
        if int(val) % p == 0:
            continue
        # decode h in base p with digits in {0,1,p-1}
        h = []
        x = idx
        for _ in range(d):
            h.append(x % p)
            x //= p
        h = tuple(reversed(h))
        hh = tuple(0 if a == 0 else (1 if a == 1 else -1) for a in h)
        factors = [univar_X_power(hh[i], p) for i in range(d)]
        v = (v + (int(val) % p) * tensor_prod(factors, p)) % p
    return v


def dim_ideal_y(v: np.ndarray, d: int, p: int) -> int:
    if not np.any(v % p):
        return 0
    return rank_mod(mul_matrix_y(v, d, p), p)


def product_polynomial(d: int, p: int) -> np.ndarray:
    """q0^{tensor d}: X-basis vector."""
    # q0 values
    coeff = [1]
    for a in range(2, p - 1):
        new = [0] * (len(coeff) + 1)
        for k, c in enumerate(coeff):
            new[k] = (new[k] - c * a) % p
            new[k + 1] = (new[k + 1] + c) % p
        coeff = new
    vals = []
    for t in range(p):
        s = 0
        for k, c in enumerate(coeff):
            s = (s + c * pow(t, k, p)) % p
        vals.append(s)
    # X-basis support: only exponents in {0,1,p-1} with values vals
    one = np.zeros(p, dtype=np.int64)
    one[0] = vals[0]
    one[1] = vals[1]
    one[p - 1] = vals[p - 1]
    out = np.array([1], dtype=np.int64)
    for _ in range(d):
        out = np.kron(out, one) % p
    return out


def d_random(p: int, d: int, n_feasible: int, n_pure: int, n_weights: int) -> dict:
    floor = (p - 2) ** d
    Pstar = product_polynomial(d, p)
    ystar = x_to_y(Pstar, d, p)
    rstar = dim_ideal_y(ystar, d, p)
    feas_ranks = []
    for _ in range(n_feasible):
        P = random_feasible(d, p)
        v = x_to_y(P, d, p)
        feas_ranks.append(dim_ideal_y(v, d, p))
    # random nonzero elements of the full span W_d (c_0 possibly 0)
    pure_ranks = []
    hs = [()]
    for _ in range(d):
        hs = [h + (b,) for h in hs for b in (0, 1, p - 1)]
    for _ in range(n_pure):
        P = np.zeros(p ** d, dtype=np.int64)
        any_nz = False
        for h in hs:
            idx = 0
            for hi in h:
                idx = idx * p + hi
            c = RNG.randrange(p)
            if c:
                any_nz = True
            P[idx] = c
        if not any_nz:
            P[0] = 1
        pure_ranks.append(dim_ideal_y(x_to_y(P, d, p), d, p))
    # weighted initial forms
    weight_tests = []
    candidate_weights = [(1,) * d]
    # add skewed positive integer weights
    rngw = random.Random(7 + 100 * d + p)
    for _ in range(n_weights - 1):
        candidate_weights.append(tuple(rngw.randint(1, 6) for _ in range(d)))
    for w in candidate_weights:
        ranks_feas = []
        ranks_pure = []
        for _ in range(12):
            v = x_to_y(random_feasible(d, p), d, p)
            h = initial_form(v, w, d, p)
            ranks_feas.append(dim_ideal_y(h, d, p))
        for _ in range(8):
            P = np.zeros(p ** d, dtype=np.int64)
            any_nz = False
            for h in hs:
                idx = 0
                for hi in h:
                    idx = idx * p + hi
                c = RNG.randrange(p)
                if c:
                    any_nz = True
                P[idx] = c
            if not any_nz:
                P[0] = 1
            v = x_to_y(P, d, p)
            ranks_pure.append(dim_ideal_y(initial_form(v, w, d, p), d, p))
        allr = ranks_feas + ranks_pure
        weight_tests.append({
            "w": list(w),
            "min_dim_initial_form_feasible": int(min(ranks_feas)),
            "min_dim_initial_form_pure": int(min(ranks_pure)),
            "samples": len(allr),
            "all_ge_floor": bool(min(allr) >= floor if allr else True),
        })
    return {
        "p": p,
        "d": d,
        "floor_(p-2)^d": floor,
        "product_polynomial_rank": int(rstar),
        "product_attains_floor": bool(rstar == floor),
        "feasible_random": {
            "n": n_feasible,
            "min": int(min(feas_ranks)),
            "max": int(max(feas_ranks)),
            "all_ge_floor": bool(min(feas_ranks) >= floor),
            "histogram": {str(k): feas_ranks.count(k) for k in sorted(set(feas_ranks))},
        },
        "pure_W_random": {
            "n": n_pure,
            "min": int(min(pure_ranks)),
            "max": int(max(pure_ranks)),
            "all_ge_floor": bool(min(pure_ranks) >= floor),
            "histogram": {str(k): pure_ranks.count(k) for k in sorted(set(pure_ranks))},
        },
        "Q_valuation_weight_tests": weight_tests,
    }


def main() -> None:
    results = {
        "warning": "All values below are finite-d laboratory data and barrier "
                   "certificates; none is a Theta bound better than vartheta.",
        "anchors": {
            "alpha_C5": 2, "alpha_C5_sq": 5,
            "alpha_C7": 3, "alpha_C7_sq": 10,
            "vartheta_C5": float(np.sqrt(5.0)),
            "vartheta_C7": 7.0 * float(np.cos(np.pi / 7.0)) / (1.0 + float(np.cos(np.pi / 7.0))),
        },
        "C5_d1": d1_exhaustive(5),
        "C7_d1": d1_exhaustive(7),
    }
    # C5 d=2 calibration: floor 3^2 = 9, product attains 9
    results["C5_d2"] = d_random(5, 2, n_feasible=120, n_pure=40, n_weights=6)
    results["C7_d2"] = d_random(7, 2, n_feasible=60, n_pure=30, n_weights=6)
    results["C7_d3"] = d_random(7, 3, n_feasible=8, n_pure=4, n_weights=4)

    # compile a compact summary
    summary = {
        "C5_d1_min": results["C5_d1"]["min_translate_rank"],
        "C5_d1_hist": results["C5_d1"]["translate_rank_histogram"],
        "C7_d1_min": results["C7_d1"]["min_translate_rank"],
        "C7_d1_hist": results["C7_d1"]["translate_rank_histogram"],
        "C5_d2_product_rank": results["C5_d2"]["product_polynomial_rank"],
        "C5_d2_random_feasible_min": results["C5_d2"]["feasible_random"]["min"],
        "C7_d2_product_rank": results["C7_d2"]["product_polynomial_rank"],
        "C7_d2_random_feasible_min": results["C7_d2"]["feasible_random"]["min"],
        "C7_d3_product_rank": results["C7_d3"]["product_polynomial_rank"],
        "C7_d3_random_feasible_min": results["C7_d3"]["feasible_random"]["min"],
    }
    results["summary"] = summary
    (OUT / "q_valuation_translate.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
