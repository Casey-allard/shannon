"""
Bit-exact ternary / Z/256Z (popcount + XOR) Wedderburn projector table for C_7^{boxtimes 4}.

Closes Stage 41 Audit A's A41-1 precision gap on C_7^4 (183 subblocks across 35 k-orbits) by
replacing dense float64 eigh(Pi00) projectors (max col nnz = 1,125; Higham matmul rounding
delta_mm = 1.32e-10 > cert_min_eig_lb = 4.62e-12) with exact orbit-local primitive integer
columns decomposed into 1- or 2-plane signed-digit ternary bitplanes (u in {-1, 0, +1},
max bitplane nnz = 96 <= 127 => zero overflow in signed Z/256Z byte accumulation).

By Sylvester's Law of Inertia, Q_0^T M_full Q_0 > 0  <=>  U^T M_full U > 0 for any
full-column-rank spanning basis U of the rho-isotypic subspace.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
import numpy as np


def perm_sign(p: tuple[int, ...]) -> int:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def build_exact_sk_rho00() -> dict[int, list[tuple[str, int, dict[tuple[int, ...], Fraction]]]]:
    """Exact rational diagonal matrix entry rho_00(p) for every irrep of S_k (k=0..4)."""
    out: dict[int, list[tuple[str, int, dict[tuple[int, ...], Fraction]]]] = {}
    out[0] = [("1", 1, {(): Fraction(1)})]
    out[1] = [("[1]", 1, {(0,): Fraction(1)})]
    out[2] = [
        ("[2]", 1, {p: Fraction(1) for p in itertools.permutations(range(2))}),
        ("[1,1]", 1, {p: Fraction(perm_sign(p)) for p in itertools.permutations(range(2))}),
    ]
    v0_s3 = (1, -1, 0)
    r21_s3 = {}
    for p in itertools.permutations(range(3)):
        pv = tuple(v0_s3[p[i]] for i in range(3))
        r21_s3[p] = Fraction(sum(v0_s3[i] * pv[i] for i in range(3)), 2)
    out[3] = [
        ("[3]", 1, {p: Fraction(1) for p in itertools.permutations(range(3))}),
        ("[2,1]", 2, r21_s3),
        ("[1,1,1]", 1, {p: Fraction(perm_sign(p)) for p in itertools.permutations(range(3))}),
    ]
    # S_4: Hadamard basis v0 = (1, 1, -1, -1)/2 makes [3,1] and [2,1,1] purely ternary {-1, 0, +1}.
    v0_s4 = (1, 1, -1, -1)
    r31_s4, r211_s4, r22_s4 = {}, {}, {}
    pairings = [
        frozenset({frozenset({0, 1}), frozenset({2, 3})}),
        frozenset({frozenset({0, 2}), frozenset({1, 3})}),
        frozenset({frozenset({0, 3}), frozenset({1, 2})}),
    ]
    p_idx = {pr: i for i, pr in enumerate(pairings)}
    for p in itertools.permutations(range(4)):
        pv = tuple(v0_s4[p[i]] for i in range(4))
        d31 = Fraction(sum(v0_s4[i] * pv[i] for i in range(4)), 4)
        r31_s4[p] = d31
        r211_s4[p] = d31 * perm_sign(p)
        img_p = tuple(
            p_idx[frozenset({frozenset({p[a], p[b]}) for a, b in (tuple(pair) for pair in pr)})]
            for pr in pairings
        )
        r22_s4[p] = r21_s3[img_p]

    out[4] = [
        ("[4]", 1, {p: Fraction(1) for p in itertools.permutations(range(4))}),
        ("[3,1]", 3, r31_s4),
        ("[2,2]", 2, r22_s4),
        ("[2,1,1]", 3, r211_s4),
        ("[1,1,1,1]", 1, {p: Fraction(perm_sign(p)) for p in itertools.permutations(range(4))}),
    ]
    return out


def build_exact_bm_rho00(m: int, sk_rho: dict) -> list[tuple[str, int, dict[tuple, Fraction]]]:
    """Exact rational rho_00(p, s) for every irrep of B_m = {+-1}^m x| S_m (m=0..4)."""
    if m == 0:
        return [("B0", 1, {((), ()): Fraction(1)})]
    perms = list(itertools.permutations(range(m)))
    signs = list(itertools.product((1, -1), repeat=m))
    elems = [(p, s) for p in perms for s in signs]
    sk_ext = {0: [("[0]", 1, {(): Fraction(1)})]}
    sk_ext.update(sk_rho)

    irreps = []
    for k_neg in range(m + 1):
        S0 = tuple(range(k_neg))
        C0 = tuple(range(k_neg, m))
        n_sub = math.comb(m, k_neg)
        for l_name, d_l, l_map in sk_ext[m - k_neg]:
            for m_name, d_m, m_map in sk_ext[k_neg]:
                deg = n_sub * d_l * d_m
                rmap = {}
                for p, s in elems:
                    Sp = tuple(sorted(p[j] for j in S0))
                    if Sp != S0:
                        rmap[(p, s)] = Fraction(0)
                        continue
                    sgn = 1
                    for j in S0:
                        sgn *= s[j]
                    p_S = tuple(p[j] for j in S0)
                    p_C = tuple(p[j] - k_neg for j in C0)
                    rmap[(p, s)] = Fraction(sgn) * l_map[p_C] * m_map[p_S]
                irreps.append((f"B{m}[{k_neg}]({l_name}|{m_name})", deg, rmap))
    return irreps


def exact_integer_col_basis(M_int: list[list[int]]) -> list[list[int]]:
    """Select a maximal linearly independent subset of primitive (gcd=1) columns over Q."""
    m = len(M_int)
    cand = []
    seen = set()
    for j in range(m):
        col = [M_int[i][j] for i in range(m)]
        if all(x == 0 for x in col):
            continue
        g = math.gcd(*[abs(x) for x in col if x != 0])
        col = [x // g for x in col]
        for x in col:
            if x != 0:
                if x < 0:
                    col = [-y for y in col]
                break
        t = tuple(col)
        if t not in seen:
            seen.add(t)
            cand.append((max(abs(x) for x in col), sum(abs(x) for x in col), col))
    cand.sort(key=lambda z: (z[0], z[1]))

    basis_cols = []
    pivots: list[tuple[int, list[Fraction]]] = []
    for _, _, col in cand:
        v = [Fraction(x) for x in col]
        for prow, pvec in pivots:
            if v[prow] != 0:
                fac = v[prow]
                for i in range(m):
                    v[i] -= fac * pvec[i]
        prow = next((i for i in range(m) if v[i] != 0), -1)
        if prow >= 0:
            inv = Fraction(1) / v[prow]
            pivots.append((prow, [x * inv for x in v]))
            basis_cols.append(col)
    return basis_cols


def int_to_signed_ternary_planes(vec: list[int]) -> list[list[int]]:
    """Decompose an integer vector into NAF signed-ternary bitplanes (entries in {-1, 0, +1})."""
    cur = list(vec)
    planes = []
    while any(x != 0 for x in cur):
        plane = []
        nxt = []
        for x in cur:
            if x % 2 == 0:
                plane.append(0)
                nxt.append(x // 2)
            else:
                if x == 1:
                    d = 1
                elif x == -1:
                    d = -1
                elif ((x - 1) // 2) % 2 == 0:
                    d = 1
                else:
                    d = -1
                plane.append(d)
                nxt.append((x - d) // 2)
        planes.append(plane)
        cur = nxt
    return planes


def ternary_popcount_xor_dot_sparse(
    idx_list: list[int],
    planes: list[list[int]],
    x_int: np.ndarray,
    n_bits: int = 56,
) -> int:
    """
    Bit-exact dot product of a sparse integer vector (given as signed ternary bitplanes on idx_list)
    with fixed-point int64 vector x_int, using ONLY bitwise AND, XOR, NOT, popcount, and
    signed Z/256Z byte accumulation per bitplane (zero overflow guaranteed for len(idx_list) <= 127).
    """
    k = len(idx_list)
    assert k <= 127, f"Support size {k} exceeds Z/256Z signed byte bound 127"
    x_loc = [int(x_int[i]) for i in idx_list]
    x_neg = 0
    x_abs = []
    for pos, val in enumerate(x_loc):
        if val < 0:
            x_neg |= 1 << pos
            x_abs.append(-val)
        else:
            x_abs.append(val)

    total = 0
    for b_idx, pl in enumerate(planes):
        u_mask = 0
        u_sign = 0
        for pos, val in enumerate(pl):
            if val != 0:
                u_mask |= 1 << pos
                if val < 0:
                    u_sign |= 1 << pos
        prod_neg = u_sign ^ x_neg
        plane_sum = 0
        for p in range(n_bits):
            b_p = 0
            for pos, av in enumerate(x_abs):
                if (av >> p) & 1:
                    b_p |= 1 << pos
            act = u_mask & b_p
            pos_cnt = (act & ~prod_neg).bit_count()
            neg_cnt = (act & prod_neg).bit_count()
            acc_z256 = (pos_cnt - neg_cnt) & 0xFF
            acc_signed = acc_z256 - 256 if acc_z256 >= 128 else acc_z256
            plane_sum += acc_signed << p
        total += plane_sum << b_idx
    return total


def build_c7_pow4_midpoint_states() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = 4
    N = 7**4
    coords = np.array(np.unravel_index(np.arange(N), (7,) * n), dtype=np.int32).T
    pows = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=np.int32)
    neg_idx = ((-coords) % 7) @ pows
    two_coords = (2 * coords) % 7
    is_ne_2h = np.any(np.minimum(two_coords, 7 - two_coords) >= 2, axis=1)
    H_half = []
    seen = {0}
    for idx_v in range(1, N):
        if idx_v in seen:
            continue
        seen.add(idx_v)
        seen.add(int(neg_idx[idx_v]))
        if is_ne_2h[idx_v]:
            H_half.append(idx_v)
    H_half_arr = np.array(H_half, dtype=np.int32)
    st_coords = np.vstack([np.zeros((1, n), dtype=np.int32), coords[H_half_arr]])
    idx_to_st = np.full(N, -1, dtype=np.int32)
    idx_to_st[0] = 0
    for p, h in enumerate(H_half_arr):
        idx_to_st[h] = 1 + p
        idx_to_st[neg_idx[h]] = 1 + p
    return st_coords, idx_to_st, pows


def build_all_183_subblocks(verify_stage41: bool = False) -> tuple[list[dict], dict]:
    t0 = time.time()
    n = 4
    st_coords, idx_to_st, pows = build_c7_pow4_midpoint_states()
    n_st = len(st_coords)
    sk_rho = build_exact_sk_rho00()
    bm_rho = {m: build_exact_bm_rho00(m, sk_rho) for m in range(5)}

    c7e = None
    if verify_stage41:
        s41_dir = Path(__file__).resolve().parents[2] / (
            "05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts"
        )
        if s41_dir.exists():
            sys.path.insert(0, str(s41_dir))
            import m1_c7_fft_wedderburn_engine as c7e  # type: ignore

    rng = np.random.default_rng(2026)
    x_test = np.rint(rng.uniform(-5.0, 5.0, size=n_st) * (1 << 50)).astype(np.int64)

    table = []
    stats = {
        "total_subblocks": 0,
        "pure_ternary_subblocks": 0,
        "two_plane_subblocks": 0,
        "more_plane_subblocks": 0,
        "global_max_abs_entry": 0,
        "global_max_col_nnz": 0,
        "global_max_col_L1": 0,
        "global_max_planes": 0,
        "global_max_plane_nnz": 0,
        "all_z256_safe": True,
        "total_dot_checks": 0,
        "max_bit_err": 0,
        "stage41_multiset_matched_orbits": 0,
    }

    for kt in itertools.combinations_with_replacement((0, 1, 2, 3), 4):
        idx_by_v = [[j for j in range(n) if kt[j] == v] for v in range(4)]
        c0, c1, c2, c3 = (len(L) for L in idx_by_v)
        b0_elems = (
            [(p, s) for p in itertools.permutations(range(c0)) for s in itertools.product((1, -1), repeat=c0)]
            if c0 > 0
            else [((), ())]
        )
        s1_elems = list(itertools.permutations(range(c1))) if c1 > 0 else [()]
        s2_elems = list(itertools.permutations(range(c2))) if c2 > 0 else [()]
        s3_elems = list(itertools.permutations(range(c3))) if c3 > 0 else [()]
        H_elems = list(itertools.product(b0_elems, s1_elems, s2_elems, s3_elems))
        order_H = len(H_elems)

        got_ms = []
        if order_H == 1:
            cols = [([i], [1], [[1]]) for i in range(n_st)]
            table.append({"k_tup": kt, "name": "triv", "deg": 1, "dim": n_st, "cols": cols})
            got_ms.append((1, n_st))
            stats["total_subblocks"] += 1
            stats["pure_ternary_subblocks"] += 1
            stats["global_max_abs_entry"] = max(stats["global_max_abs_entry"], 1)
            stats["global_max_col_nnz"] = max(stats["global_max_col_nnz"], 1)
            stats["global_max_col_L1"] = max(stats["global_max_col_L1"], 1)
            stats["global_max_planes"] = max(stats["global_max_planes"], 1)
            stats["global_max_plane_nnz"] = max(stats["global_max_plane_nnz"], 1)
        else:
            perm_imgs = np.empty((order_H, n_st), dtype=np.int32)
            for hi, ((p0, s0), p1, p2, p3) in enumerate(H_elems):
                p = [0] * n
                s = [1] * n
                for a, j in enumerate(idx_by_v[0]):
                    p[j] = idx_by_v[0][p0[a]]
                    s[j] = s0[a]
                for a, j in enumerate(idx_by_v[1]):
                    p[j] = idx_by_v[1][p1[a]]
                for a, j in enumerate(idx_by_v[2]):
                    p[j] = idx_by_v[2][p2[a]]
                for a, j in enumerate(idx_by_v[3]):
                    p[j] = idx_by_v[3][p3[a]]
                Y = np.empty_like(st_coords)
                for j in range(n):
                    Y[:, p[j]] = (s[j] * st_coords[:, j]) % 7
                perm_imgs[hi] = idx_to_st[Y @ pows]

            orbits = []
            vis = [False] * n_st
            for st0 in range(n_st):
                if vis[st0]:
                    continue
                orb = sorted(set(int(perm_imgs[hi, st0]) for hi in range(order_H)))
                for u_st in orb:
                    vis[u_st] = True
                orbits.append(orb)

            ir_lists = [bm_rho[c0], sk_rho[c1], sk_rho[c2], sk_rho[c3]]
            dim_sum = 0
            for n0, d0, rm0 in ir_lists[0]:
                for n1, d1, rm1 in ir_lists[1]:
                    for n2, d2, rm2 in ir_lists[2]:
                        for n3, d3, rm3 in ir_lists[3]:
                            deg = d0 * d1 * d2 * d3
                            r_fracs = [rm0[e0] * rm1[e1] * rm2[e2] * rm3[e3] for (e0, e1, e2, e3) in H_elems]
                            denom_lcm = 1
                            for rf in r_fracs:
                                denom_lcm = math.lcm(denom_lcm, rf.denominator)
                            nz_hi = [(hi, int(rf * denom_lcm)) for hi, rf in enumerate(r_fracs) if rf != 0]

                            sb_cols = []
                            sb_max_planes = 0
                            sb_max_plane_nnz = 0
                            for orb in orbits:
                                sz = len(orb)
                                pos_map = {st: idx_o for idx_o, st in enumerate(orb)}
                                P_int = [[0] * sz for _ in range(sz)]
                                for b_i, st_b in enumerate(orb):
                                    for hi, rval in nz_hi:
                                        P_int[pos_map[int(perm_imgs[hi, st_b])]][b_i] += rval
                                tr_int = sum(P_int[i][i] for i in range(sz))
                                if tr_int == 0:
                                    continue
                                cols = exact_integer_col_basis(P_int)
                                assert len(cols) * (denom_lcm * order_H) == tr_int * deg
                                for col in cols:
                                    supp_idx = [orb[i] for i, x in enumerate(col) if x != 0]
                                    supp_val = [x for x in col if x != 0]
                                    planes = int_to_signed_ternary_planes(supp_val)
                                    sb_cols.append((supp_idx, supp_val, planes))
                                    stats["global_max_abs_entry"] = max(
                                        stats["global_max_abs_entry"], max(abs(x) for x in supp_val)
                                    )
                                    stats["global_max_col_nnz"] = max(stats["global_max_col_nnz"], len(supp_val))
                                    stats["global_max_col_L1"] = max(
                                        stats["global_max_col_L1"], sum(abs(x) for x in supp_val)
                                    )
                                    sb_max_planes = max(sb_max_planes, len(planes))
                                    sb_max_plane_nnz = max(
                                        sb_max_plane_nnz, max(sum(1 for z in pl if z != 0) for pl in planes)
                                    )

                            mult = len(sb_cols)
                            if mult == 0:
                                continue

                            name = f"{n0}x{n1}x{n2}x{n3}"
                            table.append({"k_tup": kt, "name": name, "deg": deg, "dim": mult, "cols": sb_cols})
                            got_ms.append((deg, mult))
                            dim_sum += deg * mult
                            stats["total_subblocks"] += 1
                            if sb_max_planes == 1:
                                stats["pure_ternary_subblocks"] += 1
                            elif sb_max_planes == 2:
                                stats["two_plane_subblocks"] += 1
                            else:
                                stats["more_plane_subblocks"] += 1
                            stats["global_max_planes"] = max(stats["global_max_planes"], sb_max_planes)
                            stats["global_max_plane_nnz"] = max(stats["global_max_plane_nnz"], sb_max_plane_nnz)
                            if sb_max_plane_nnz > 127:
                                stats["all_z256_safe"] = False

                            for supp_idx, supp_val, planes in (sb_cols[0], sb_cols[-1]):
                                exact_dot = sum(val * int(x_test[idx_s]) for idx_s, val in zip(supp_idx, supp_val))
                                bit_dot = ternary_popcount_xor_dot_sparse(supp_idx, planes, x_test, n_bits=55)
                                stats["max_bit_err"] = max(stats["max_bit_err"], abs(exact_dot - bit_dot))
                                stats["total_dot_checks"] += 1

            assert dim_sum == n_st, f"Dim sum mismatch at {kt}: {dim_sum} != {n_st}"

        if c7e is not None:
            ref_subs = c7e.build_stab_bk_decomposition(kt, st_coords, idx_to_st, pows)
            ref_ms = sorted((sb["deg"], sb["dim"]) for sb in ref_subs)
            assert sorted(got_ms) == ref_ms, f"Stage 41 multiset mismatch at {kt}"
            stats["stage41_multiset_matched_orbits"] += 1

    stats["elapsed_sec"] = round(time.time() - t0, 2)
    return table, stats


if __name__ == "__main__":
    _, summary = build_all_183_subblocks(verify_stage41=("--verify-stage41" in sys.argv))
    print(json.dumps(summary, indent=2))
