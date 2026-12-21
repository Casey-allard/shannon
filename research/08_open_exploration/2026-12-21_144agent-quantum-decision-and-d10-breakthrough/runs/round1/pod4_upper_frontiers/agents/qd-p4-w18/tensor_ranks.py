#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
qd-p4-w18 : Tensor flattening / Koszul-Young / Strassen asymptotic-rank screen
for explicit tensors derived from C7 and C7^⊠3.

All rank computations are exact (mod p Gaussian elimination / F2 bitset
elimination / Fourier-diagonalisation argument).  Floating point SVD is used
only as an independent cross-check and is labelled numeric.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error tensor_ranks.py
"""
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "outputs"
OUT.mkdir(exist_ok=True)

PRIMES = [2, 3, 5, 7, 11, 13, 17]

# ----------------------------------------------------------------------------
# Exact linear algebra
# ----------------------------------------------------------------------------
def rank_mod_p(M, p):
    """Exact rank of an integer matrix over F_p (numpy int64 Gaussian elim)."""
    A = np.asarray(M, dtype=np.int64) % p
    if A.ndim == 1:
        A = A.reshape(1, -1)
    m, n = A.shape
    if m == 0 or n == 0:
        return 0
    r = 0
    for c in range(n):
        if r >= m:
            break
        col = A[r:, c]
        nz = np.flatnonzero(col)
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        if inv != 1:
            A[r] = (A[r] * inv) % p
        rows = A[r + 1:, c]
        nzr = np.flatnonzero(rows)
        if nzr.size:
            fac = rows[nzr][:, None]
            A[r + 1 + nzr] = (A[r + 1 + nzr] - fac * A[r][None, :]) % p
        r += 1
    return r


def rank_f2_bitset_rows(rows_int):
    """Exact rank over F_2 of rows given as Python ints (bit = column)."""
    basis = {}
    r = 0
    for row in rows_int:
        x = int(row)
        while x:
            piv = x.bit_length() - 1
            b = basis.get(piv)
            if b is None:
                basis[piv] = x
                r += 1
                break
            x ^= b
    return r


def rank_Q_bareiss(M):
    """Exact rank over Q by fraction-free integer Gaussian elimination."""
    A = [[int(v) for v in row] for row in M]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        for i in range(r + 1, m):
            a = A[i][c]
            if a == 0:
                continue
            row = [pv * x - a * y for x, y in zip(A[i], A[r])]
            g = 0
            for x in row:
                g = math.gcd(g, abs(x))
                if g == 1:
                    break
            if g > 1:
                row = [x // g for x in row]
            A[i] = row
        r += 1
    return r


def svd_rank_numeric(M, tag=""):
    """Numeric (R) rank cross-check with singular value gap (Gram matrix / eigh)."""
    M = np.asarray(M)
    if M.size == 0:
        return {"numeric_rank": 0}
    if M.shape[1] > 4 * M.shape[0]:
        # tall/wide: use Gram matrix F F^T to avoid a huge dense SVD workspace
        Ff = M.astype(np.float32)
        G = Ff @ Ff.T
        ev = np.linalg.eigvalsh(G.astype(np.float64))
        ev = np.maximum(ev, 0.0)
        s = np.sqrt(ev)
    else:
        s = np.linalg.svd(M.astype(np.float64), compute_uv=False)
    s = np.sort(np.asarray(s, dtype=np.float64))[::-1]
    smax = float(s[0])
    tol = max(M.shape) * 1e-12 * smax
    rk = int(np.sum(s > tol))
    gap = float(s[rk - 1] / s[rk]) if (0 < rk < s.size and s[rk] > 0) else None
    return {
        "numeric_rank": rk,
        "smax": smax,
        "smin": float(s[-1]),
        "gap_ratio": gap,
        "tol": tol,
    }


# ----------------------------------------------------------------------------
# Tensors on Z_7^3 (7x7x7 entries)
# ----------------------------------------------------------------------------
def c7_adj_matrices():
    A = np.zeros((7, 7), dtype=np.int64)
    for i in range(7):
        for d in (1, 6):
            A[i, (i + d) % 7] = 1
    C = A + np.eye(7, dtype=np.int64)          # closed adjacency (adj or equal)
    N = 1 - A                                   # non-adjacency (equal allowed)
    return A, C, N


def build_tensors_7():
    A, C, N = c7_adj_matrices()
    ts = {}

    # sum-zero / group tensor
    T = np.zeros((7, 7, 7), dtype=np.int64)
    for x in range(7):
        for y in range(7):
            T[x, y, (-x - y) % 7] = 1
    ts["delta_sumzero_7"] = T

    # closed-clique indicator : {x,y,z} clique of C7 (all pairs adjacent or equal)
    T = np.zeros((7, 7, 7), dtype=np.int64)
    for x in range(7):
        for y in range(7):
            for z in range(7):
                T[x, y, z] = int(C[x, y] * C[y, z] * C[x, z])
    ts["clique_indicator_7"] = T

    # independence indicator : all pairs non-adjacent (equality allowed)
    T = np.zeros((7, 7, 7), dtype=np.int64)
    for x in range(7):
        for y in range(7):
            for z in range(7):
                T[x, y, z] = int(N[x, y] * N[y, z] * N[x, z])
    ts["indep_indicator_7"] = T

    # independent-vanishing tensor: 1 on diagonal and whenever some pair is adjacent,
    # 0 on every non-constant independent triple  (IsIndepZero3)
    T = np.zeros((7, 7, 7), dtype=np.int64)
    for x in range(7):
        for y in range(7):
            for z in range(7):
                if x == y == z:
                    T[x, y, z] = 1
                elif A[x, y] or A[y, z] or A[x, z]:
                    T[x, y, z] = 1
                else:
                    T[x, y, z] = 0
    ts["indep_vanishing_7"] = T

    # adjacency triangle tensor (zero diagonal)
    T = np.zeros((7, 7, 7), dtype=np.int64)
    for x in range(7):
        for y in range(7):
            for z in range(7):
                T[x, y, z] = int(A[x, y] * A[y, z] * A[z, x])
    ts["adj_triangle_7"] = T

    # diagonal tensor
    T = np.zeros((7, 7, 7), dtype=np.int64)
    for x in range(7):
        T[x, x, x] = 1
    ts["diagonal_7"] = T

    # pair-collision tensor (at least two indices equal)
    T = np.zeros((7, 7, 7), dtype=np.int64)
    for x in range(7):
        for y in range(7):
            for z in range(7):
                T[x, y, z] = int(x == y or y == z or x == z)
    ts["pair_collision_7"] = T

    return ts


def flatten(T, mode=0):
    """mode-k unfolding: T (n,n,n) -> (n, n^2)."""
    n = T.shape[0]
    if mode == 0:
        return T.reshape(n, n * n)
    if mode == 1:
        return np.transpose(T, (1, 0, 2)).reshape(n, n * n)
    return np.transpose(T, (2, 0, 1)).reshape(n, n * n)


# ----------------------------------------------------------------------------
# Koszul flattening  T^{∧p}_A : Λ^p A ⊗ B^* -> Λ^{p+1} A ⊗ C
# with A=B=C=F^n, T ∈ A⊗B⊗C, T = Σ_a e_a ⊗ T_a, T_a[b,c] = T[a,b,c].
# For border rank r: rank(T^{∧p}_A) <= r * C(n-1, p).
# ----------------------------------------------------------------------------
def koszul_matrix(T, p, mode=0):
    T = np.asarray(T, dtype=np.int64)
    if mode != 0:
        T = np.moveaxis(T, mode, 0)
    n = T.shape[0]
    subs_p = list(itertools.combinations(range(n), p))
    subs_p1 = list(itertools.combinations(range(n), p + 1))
    idx_p1 = {s: i for i, s in enumerate(subs_p1)}
    ncols = len(subs_p) * n
    nrows = len(subs_p1) * n
    M = np.zeros((nrows, ncols), dtype=np.int64)
    for iI, I in enumerate(subs_p):
        Iset = set(I)
        for b in range(n):
            col = iI * n + b
            for a in range(n):
                if a in Iset:
                    continue
                J = tuple(sorted(I + (a,)))
                sign = -1 if (sum(1 for t in I if t > a) % 2) else 1
                r0 = idx_p1[J] * n
                vals = T[a, b, :]
                for c in range(n):
                    v = int(vals[c])
                    if v:
                        M[r0 + c, col] += sign * v
    return M


def koszul_border_lower_bound(T, primes=(2, 3, 5, 7, 11)):
    """Return per-p exact Koszul ranks and border-rank lower bounds for p=0..n-2."""
    n = T.shape[0]
    out = {"n": n, "by_p": {}}
    best = 0
    for p in range(0, n - 1):
        K = koszul_matrix(T, p)
        denom = math.comb(n - 1, p)
        rec = {"shape": list(K.shape), "denom_C_n-1_p": denom, "ranks_mod_p": {}}
        for pr in primes:
            r = rank_mod_p(K, pr)
            rec["ranks_mod_p"][str(pr)] = r
            rec.setdefault("border_lb_mod_p", {})[str(pr)] = int(math.ceil(r / denom))
            best = max(best, int(math.ceil(r / denom)))
        out["by_p"][str(p)] = rec
    out["koszul_border_rank_lower_bound"] = best
    return out


def add_family_7():
    """All 128 Boolean f : Z7 -> {0,1}, tensor T_f(x,y,z) = f(x+y+z mod 7)."""
    res = {}
    for mask in range(128):
        f = [(mask >> i) & 1 for i in range(7)]
        T = np.zeros((7, 7, 7), dtype=np.int64)
        for x in range(7):
            for y in range(7):
                T[x, y, (x + y) % 7] = 0  # placeholder
        for x in range(7):
            for y in range(7):
                for z in range(7):
                    T[x, y, z] = f[(x + y + z) % 7]
        res[mask] = T
    return res


# ----------------------------------------------------------------------------
# Tensors on V = Z_7^3 (343 vertices of C7^⊠3)
# ----------------------------------------------------------------------------
def build_vertex_index():
    V = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    idx = {v: i for i, v in enumerate(V)}
    return V, idx


def build_tensors_343():
    """Yield (name, tensor) one at a time to bound peak memory (~40 MB each)."""
    V, idx = build_vertex_index()
    n = len(V)
    # closed adjacency matrix of C7^⊠3: coordinate diffs in {0,1,6}
    C = np.zeros((n, n), dtype=np.int8)
    for i, u in enumerate(V):
        for j, v in enumerate(V):
            ok = True
            for k in range(3):
                d = (u[k] - v[k]) % 7
                if d not in (0, 1, 6):
                    ok = False
                    break
            C[i, j] = 1 if ok else 0
    A = C.copy()
    np.fill_diagonal(A, 0)
    N = (1 - A).astype(np.int8)  # non-adjacency including equality
    ar = np.arange(n)

    # 1. closed-clique indicator  cl(x,y,z) = C_xy C_yz C_xz
    T1 = (C[:, :, None] & C[None, :, :] & C[:, None, :]).astype(np.int8)
    yield "clique_indicator_343", T1
    del T1

    # 2. independence indicator: all pairs non-adjacent (equality allowed)
    T2 = (N[:, :, None] & N[None, :, :] & N[:, None, :]).astype(np.int8)
    yield "indep_indicator_343", T2
    del T2

    # 3. independent-vanishing tensor: diagonal 1; 0 on non-constant independent triples; 1 otherwise
    nonindep = (A[:, :, None].astype(bool) | A[None, :, :].astype(bool) | A[:, None, :].astype(bool))
    diagmask = np.zeros((n, n, n), dtype=bool)
    diagmask[ar, ar, ar] = True
    T3 = (nonindep | diagmask).astype(np.int8)
    yield "indep_vanishing_343", T3
    del T3, nonindep, diagmask

    # 4. sum-zero group tensor on Z7^3 : delta(x+y+z = 0 componentwise)
    T4 = np.zeros((n, n, n), dtype=np.int8)
    for i, u in enumerate(V):
        for j, v in enumerate(V):
            w = tuple((-(u[k] + v[k])) % 7 for k in range(3))
            T4[i, j, idx[w]] = 1
    yield "delta_sumzero_343", T4
    del T4

    # 5. adjacency triangle tensor of C7^⊠3 (zero diagonal)
    T5 = (A[:, :, None].astype(bool) & A[None, :, :].astype(bool) & A[:, None, :].astype(bool)).astype(np.int8)
    yield "adj_triangle_343", T5
    del T5

    # 6. diagonal tensor
    T6 = np.zeros((n, n, n), dtype=np.int8)
    T6[ar, ar, ar] = 1
    yield "diagonal_343", T6
    del T6


def rank_343_flattening(T, tag, primes=(3, 5, 7, 11)):
    """Exact rank of the (mode-1) flattening of a 343x343x343 {0,1} tensor.

    * F_2: exact bitset elimination on all 117649 columns.
    * p>2: deterministic random column sample (1024 columns).  If the sample
      has rank 343 the full matrix has rank 343 exactly (a 343x343 minor is
      nonsingular mod p).  Otherwise fall back to exact elimination on the
      list of non-zero columns restricted to the sample and report bound.
    * R: float64 SVD cross-check (numeric only).
    """
    F = flatten(T, 0)  # (343, 117649)
    assert F.shape == (343, 343 * 343)
    rec = {"shape": list(F.shape), "nnz": int(np.count_nonzero(F))}

    # --- exact F_2 via bitset ---
    t0 = time.time()
    packed = np.packbits((F.astype(np.uint8) != 0), axis=1, bitorder="big")
    rows_int = [int.from_bytes(row.tobytes(), "big") for row in packed]
    rec["rank_F2_exact"] = rank_f2_bitset_rows(rows_int)
    rec["sec_F2"] = round(time.time() - t0, 3)

    # --- exact mod p using sampled columns ---
    rng = np.random.default_rng(20261221)
    sample = rng.choice(F.shape[1], size=min(2048, F.shape[1]), replace=False)
    sample.sort()
    Fs = F[:, sample]
    recomputed = False
    rec["rank_mod_p"] = {}
    for p in primes:
        r = rank_mod_p(Fs, p)
        if r == 343:
            rec["rank_mod_p"][str(p)] = {"rank": 343, "cert": "full_row_rank_343x343_minor"}
        else:
            # exact fallback: dense elimination over all active columns
            active = np.flatnonzero(np.any(F != 0, axis=0))
            if not recomputed:
                rec["active_cols"] = int(active.size)
                recomputed = True
            r2 = rank_mod_p(F[:, active], p)
            rec["rank_mod_p"][str(p)] = {"rank": int(r2), "cert": "full_dense_elimination"}
    # --- numeric R cross-check on the 343x2048 sampled column block ---
    rec["svd_R_numeric_on_sample"] = svd_rank_numeric(Fs, tag)
    return rec


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    t_start = time.time()
    REPORT = {
        "agent": "qd-p4-w18",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "constants": {
            "alpha_C7": 3,
            "alpha_C7_sq": 10,
            "alpha_C7_cube": 33,
            "theta_C7": 3.3176672073940954,
            "theta_C7_cubed_float": 3.3176672073940954 ** 3,
            "theta_lower_certified": 3.2588407547461085,
            "H_f_C7": 3.5,
            "H_f_floor_d1": 4,
            "H_f_floor_d2": 13,
            "H_f_floor_d3": 43,
        },
    }

    # ---- calibration: linear algebra self tests ----
    cal = {}
    Id = np.eye(5, dtype=np.int64)
    cal["identity_5_rank_mod_p"] = {str(p): rank_mod_p(Id, p) for p in PRIMES}
    cal["identity_5_rank_Q"] = rank_Q_bareiss(Id)
    J5 = np.ones((5, 5), dtype=np.int64)
    cal["allones_5_rank_mod_p"] = {str(p): rank_mod_p(J5, p) for p in PRIMES}
    H2 = np.array([[1, 1], [1, -1]], dtype=np.int64)
    cal["H2_rank_mod_p"] = {str(p): rank_mod_p(H2, p) for p in PRIMES}
    cal["H2_rank_Q"] = rank_Q_bareiss(H2)
    REPORT["calibration_linear_algebra"] = cal

    # ---- 7x7x7 tensors ----
    print("[1] 7x7x7 tensors ...", flush=True)
    ts7 = build_tensors_7()
    rec7 = {}
    for name, T in ts7.items():
        F = flatten(T, 0)
        rec = {
            "tensor_sum": int(T.sum()),
            "flattening_shape": list(F.shape),
            "flattening_rank_mod_p": {},
            "flattening_rank_Q": None,
        }
        for p in PRIMES:
            rec["flattening_rank_mod_p"][str(p)] = rank_mod_p(F, p)
        rec["flattening_rank_Q"] = rank_Q_bareiss(F)
        # all three modes
        rec["flattening_rank_mod_2_all_modes"] = {
            "m0": rank_mod_p(flatten(T, 0), 2),
            "m1": rank_mod_p(flatten(T, 1), 2),
            "m2": rank_mod_p(flatten(T, 2), 2),
        }
        rec["svd_R_numeric"] = svd_rank_numeric(F, name)
        rec7[name] = rec
        print("   %-22s Q=%d  F2=%d  F3=%d  F5=%d  F7=%d  F11=%d  svd=%s" % (
            name, rec["flattening_rank_Q"], rec["flattening_rank_mod_p"]["2"],
            rec["flattening_rank_mod_p"]["3"], rec["flattening_rank_mod_p"]["5"],
            rec["flattening_rank_mod_p"]["7"], rec["flattening_rank_mod_p"]["11"],
            rec["svd_R_numeric"]["numeric_rank"]), flush=True)
    REPORT["tensors_7x7x7"] = rec7

    # ---- Koszul / Young flattenings on selected 7x7x7 tensors ----
    print("[2] Koszul flattenings (7x7x7) ...", flush=True)
    krec = {}
    sel = ["delta_sumzero_7", "clique_indicator_7", "indep_indicator_7",
           "indep_vanishing_7", "adj_triangle_7", "diagonal_7", "pair_collision_7"]
    for name in sel:
        krec[name] = koszul_border_lower_bound(ts7[name], primes=(2, 3, 5, 7, 11))
        print("   %-22s Koszul border-rank LB=%d  (p-ranks %s)" % (
            name, krec[name]["koszul_border_rank_lower_bound"],
            {k: v["ranks_mod_p"] for k, v in krec[name]["by_p"].items()}), flush=True)
    REPORT["koszul_7x7x7"] = krec

    # ---- Boolean f(x+y+z) family ----
    print("[3] Boolean three-copy tensors f(x+y+z) on Z7^3 (128 functions) ...", flush=True)
    addfam = add_family_7()
    fam_rec = {}
    for p in (2, 3, 5, 7, 11, 13):
        dist = {}
        for mask, T in addfam.items():
            F = flatten(T, 0)
            r = rank_mod_p(F, p)
            dist.setdefault(str(r), []).append(mask)
        fam_rec[str(p)] = {
            "rank_distribution": {k: len(v) for k, v in sorted(dist.items(), key=lambda kv: int(kv[0]))},
            "examples_per_rank": {k: v[:8] for k, v in sorted(dist.items(), key=lambda kv: int(kv[0]))},
        }
        print("   p=%2d rank dist %s" % (p, fam_rec[str(p)]["rank_distribution"]), flush=True)
    # Koszul q=1,2 over F_2 and F_3 for all 128
    kfam = {}
    for p in (2, 3):
        best = {}
        for q in (1, 2):
            arr = []
            for mask, T in addfam.items():
                K = koszul_matrix(T, q)
                r = rank_mod_p(K, p)
                denom = math.comb(6, q)
                arr.append((mask, int(math.ceil(r / denom)), r))
            lb_max = max(a[1] for a in arr)
            lb_min = min(a[1] for a in arr)
            best[str(q)] = {"max_lb": lb_max, "min_lb": lb_min,
                            "argmax_masks": [a[0] for a in arr if a[1] == lb_max][:8],
                            "hist_lb": {str(v): sum(1 for a in arr if a[1] == v) for v in sorted(set(a[1] for a in arr))}}
        kfam[str(p)] = best
    fam_rec["koszul_q1_q2_border_lb"] = kfam
    REPORT["three_copy_family_Z7"] = fam_rec

    # ---- 343-vertex tensors from C7^⊠3 ----
    print("[4] 343-vertex tensors from C7^⊠3 ...", flush=True)
    r343 = {}
    for name, T in build_tensors_343():
        t0 = time.time()
        rec = rank_343_flattening(T, name)
        rec["sec"] = round(time.time() - t0, 3)
        r343[name] = rec
        print("   %-24s F2=%d  modp=%s  svd_num=%s  nnz=%d" % (
            name, rec["rank_F2_exact"],
            {k: v["rank"] for k, v in rec["rank_mod_p"].items()},
            rec["svd_R_numeric_on_sample"]["numeric_rank"], rec["nnz"]), flush=True)
        del T
    REPORT["tensors_343"] = r343

    # ---- translation / screening ----
    th = REPORT["constants"]["theta_C7"]
    lb = REPORT["constants"]["theta_lower_certified"]
    screen = {
        "theta_C7": th,
        "theta_cubed": th ** 3,
        "certified_Theta_lower": lb,
        "certified_Theta_lower_cubed": lb ** 3,
        "alpha_C7_cube": 33,
        "single_type_flattening_upper_bound_on_alpha": {},
        "diagonal_slice_Haemers_floor": {
            "statement": "For any indep-zero3 or closed-clique-supported 3-tensor T on G, "
                          "M(x,y)=T(x,y,y) is a Haemers fitting matrix of G and rank(M) <= rank(flattening(T)); "
                          "hence flattening rank >= minrk_F(G) >= H_f^F(G).  For G=C7^d, H_f=(7/2)^d, "
                          "so flattening rank >= ceil((7/2)^d) and the asymptotic ceiling from any "
                          "multiplicative such tensor is >= 7/2 = 3.5 > theta(C7)=3.317667.",
            "d1_floor": 4, "d2_floor": 13, "d3_floor": 43,
            "rate_floor": 3.5,
        },
    }
    for name, rec in r343.items():
        r_f2 = rec["rank_F2_exact"]
        r_mod = {int(k): v["rank"] for k, v in rec["rank_mod_p"].items()}
        rmax = max([r_f2] + list(r_mod.values()))
        screen["single_type_flattening_upper_bound_on_alpha"][name] = {
            "rank_F2": r_f2,
            "rank_mod_p": r_mod,
            "max_rank_exact_any_field": rmax,
            "implied_alpha_C7cube_upper_bound": rmax,
            "rate_bound_r_pow_1_over_3": rmax ** (1.0 / 3.0),
            "below_theta_cubed": bool(rmax < th ** 3),
            "below_certified_Theta_cubed_contradiction": bool(rmax < lb ** 3),
        }
    REPORT["screening_and_translation"] = screen

    REPORT["runtime_sec"] = round(time.time() - t_start, 2)
    with open(OUT / "rank_results.json", "w") as fh:
        json.dump(REPORT, fh, indent=2, sort_keys=True)
    print("WROTE", OUT / "rank_results.json", "in", REPORT["runtime_sec"], "s", flush=True)


if __name__ == "__main__":
    main()
