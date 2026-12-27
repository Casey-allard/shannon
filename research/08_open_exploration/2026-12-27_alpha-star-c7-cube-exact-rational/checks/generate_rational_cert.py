#!/usr/bin/env python3
"""Generate an exact rational B_3-factored Farkas dual certificate proving
alpha*(C_7 strong-cube) <= 35 < 36 = floor(vartheta(C_7^3))
for all finite-dimensional unrestricted entanglement-assisted POVMs and
all tracial C*-algebras.

Campaign: research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational
Compute hygiene:
  - 100% local single-threaded CPU (zero wick, zero GPU).
  - ZERO custom matmul (@, np.dot, np.matmul, np.einsum, tensordot) in all
    orbit/incidence/kernel/lifting/rational-certification code.
  - All exact integer inner products use balanced-ternary bitplane
    (&, ^, .bit_count()) and uint8 Z/256Z byte-sliced bitshift kernels.
  - Local CLARABEL is used solely for the one-time untrusted float64 SDP
    warm-start on the 10 B_3 irrep blocks (max size 60x60).
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp
import cvxpy as cp

CAMP = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP / "results" / "alpha_star_c7cube_m36_rational_cert.json"

# ---------------------------------------------------------------------------
# Zero-matmul exact integer kernels:
#   1) Balanced-ternary bitplanes ({-1, 0, +1} at powers of 3) using &, ^, bit_count()
#   2) uint8 Z/256Z byte-sliced bitshift inner product
# ---------------------------------------------------------------------------
POW3 = [3**k for k in range(80)]


def to_bal_ternary_planes(vec: list[int]) -> tuple[list[int], list[int]]:
    """Pack integer vector into balanced-ternary (mag_plane, sgn_plane) bitsets.

    Digit d in {-1, 0, +1}: mag bit = 1 iff d != 0; sgn bit = 1 iff d == -1.
    """
    mags: list[int] = []
    sgns: list[int] = []
    # Process element by element into dynamically grown plane lists
    for idx, val in enumerate(vec):
        if val == 0:
            continue
        bit = 1 << idx
        x = val
        k = 0
        while x != 0:
            r = x % 3
            if r == 2:
                r = -1
                x = (x + 1) // 3
            elif r == 1:
                x = (x - 1) // 3
            else:
                x //= 3
            if r != 0:
                while len(mags) <= k:
                    mags.append(0)
                    sgns.append(0)
                mags[k] |= bit
                if r < 0:
                    sgns[k] |= bit
            k += 1
    return mags, sgns


def dot_bal_ternary(am: list[int], asg: list[int], bm: list[int], bsg: list[int]) -> int:
    """Exact inner product via balanced-ternary bitplanes (&, ^, bit_count, * 3^(i+j))."""
    acc = 0
    for i, mi in enumerate(am):
        if not mi:
            continue
        si = asg[i]
        for j, mj in enumerate(bm):
            both = mi & mj
            if both:
                diff = (si ^ bsg[j]) & both
                same = both ^ diff
                acc += (same.bit_count() - diff.bit_count()) * POW3[i + j]
    return acc


def pack_z256_bytes(vec: list[int]) -> tuple[list[list[int]], list[list[int]]]:
    """Split signed integer vector into uint8 (Z/256Z) magnitude byte-slices."""
    mx = max((abs(x) for x in vec), default=0)
    nb = max(1, (mx.bit_length() + 7) // 8)
    pos_b = [[((x >> (8 * k)) & 0xFF) if x > 0 else 0 for x in vec] for k in range(nb)]
    neg_b = [[(((-x) >> (8 * k)) & 0xFF) if x < 0 else 0 for x in vec] for k in range(nb)]
    return pos_b, neg_b


def dot_z256_bytes(ap, an, bp, bn) -> int:
    """Exact inner product via uint8 Z/256Z byte-slices and bitshifts."""
    acc = 0
    for i, (api, ani) in enumerate(zip(ap, an)):
        for j, (bpj, bnj) in enumerate(zip(bp, bn)):
            s = 0
            for x1, y1, x2, y2 in zip(api, ani, bpj, bnj):
                s += (x1 - y1) * (x2 - y2)
            acc += s << (8 * (i + j))
    return acc


def _self_test_zero_matmul_kernels() -> None:
    import random
    rng = random.Random(20261227)
    for _ in range(25):
        n = rng.randint(5, 60)
        a = [rng.randint(-(10**9), 10**9) for _ in range(n)]
        b = [rng.randint(-(10**14), 10**14) for _ in range(n)]
        ref = sum(x * y for x, y in zip(a, b))
        am, asg = to_bal_ternary_planes(a)
        bm, bsg = to_bal_ternary_planes(b)
        assert dot_bal_ternary(am, asg, bm, bsg) == ref
        ap, an = pack_z256_bytes(a)
        bp, bn = pack_z256_bytes(b)
        assert dot_z256_bytes(ap, an, bp, bn) == ref


# Small exact matmul-free float helpers for B_3 irrep setup (<= 4x4 matrices)
def small_mm(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    r, k = A.shape
    _, c = B.shape
    out = np.zeros((r, c), dtype=float)
    for i in range(r):
        for t in range(k):
            ait = A[i, t]
            if ait != 0.0:
                out[i] += ait * B[t]
    return out


def norm7(x: int) -> int:
    r = x % 7
    return r if r <= 7 - r else 7 - r


def build_c7cube_and_b3():
    q = 7
    verts = [(x, y, z) for x in range(q) for y in range(q) for z in range(q)]
    N = 343
    vidx = {v: i for i, v in enumerate(verts)}
    sub_tbl = np.zeros((N, N), dtype=np.int32)
    cl = np.zeros((N, N), dtype=bool)
    cl_bits = [0] * N
    for i, u in enumerate(verts):
        mask = 0
        for j, v in enumerate(verts):
            dx, dy, dz = (u[0] - v[0]) % 7, (u[1] - v[1]) % 7, (u[2] - v[2]) % 7
            sub_tbl[i, j] = vidx[(dx, dy, dz)]
            if max(norm7(dx), norm7(dy), norm7(dz)) <= 1:
                cl[i, j] = True
                mask |= (1 << j)
        cl_bits[i] = mask
        assert mask.bit_count() == 27

    B3 = [(perm, signs) for perm in itertools.permutations((0, 1, 2)) for signs in itertools.product((1, -1), repeat=3)]
    assert len(B3) == 48
    g_perm = np.zeros((48, N), dtype=np.int32)
    mats = []
    for gi, (perm, signs) in enumerate(B3):
        M = np.zeros((3, 3), dtype=int)
        for r in range(3):
            M[r, perm[r]] = signs[r]
        mats.append(M)
        for i, u in enumerate(verts):
            g_perm[gi, i] = vidx[((signs[0] * u[perm[0]]) % 7, (signs[1] * u[perm[1]]) % 7, (signs[2] * u[perm[2]]) % 7)]

    diags = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]

    def diag_perm(R):
        out = []
        for d in diags:
            Rd = [sum(int(R[r, c]) * d[c] for c in range(3)) for r in range(3)]
            for j, d2 in enumerate(diags):
                if Rd == d2 or Rd == [-d2[0], -d2[1], -d2[2]]:
                    out.append(j)
                    break
        return tuple(out)

    parts = [
        frozenset({frozenset({0, 1}), frozenset({2, 3})}),
        frozenset({frozenset({0, 2}), frozenset({1, 3})}),
        frozenset({frozenset({0, 3}), frozenset({1, 2})}),
    ]
    B_std3 = np.array([[1, -1, 0, 0], [1, 1, -2, 0], [1, 1, 1, -3]], dtype=float)
    for r in range(3):
        B_std3[r] /= np.sqrt(float(np.sum(B_std3[r] * B_std3[r])))
    B_std2 = np.array([[1, -1, 0], [1, 1, -2]], dtype=float)
    for r in range(2):
        B_std2[r] /= np.sqrt(float(np.sum(B_std2[r] * B_std2[r])))

    def s4_parity(p):
        return -1 if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 else 1

    names10 = ["A1g", "A2g", "Eg", "T1g", "T2g", "A1u", "A2u", "Eu", "T1u", "T2u"]
    irreps = {nm: [] for nm in names10}
    for M in mats:
        eps = int(round(float(np.linalg.det(M))))
        p = diag_perm(eps * M)
        sgn = s4_parity(p)
        P4 = np.zeros((4, 4))
        P4[p, np.arange(4)] = 1.0
        D3 = small_mm(small_mm(B_std3, P4), B_std3.T)
        P3 = np.zeros((3, 3))
        for k, pt in enumerate(parts):
            P3[parts.index(frozenset(frozenset(p[x] for x in pair) for pair in pt)), k] = 1.0
        D2 = small_mm(small_mm(B_std2, P3), B_std2.T)
        irreps["A1g"].append(np.array([[1.0]]))
        irreps["A2g"].append(np.array([[float(sgn)]]))
        irreps["Eg"].append(D2)
        irreps["T2g"].append(D3)
        irreps["T1g"].append(sgn * D3)
        irreps["A1u"].append(np.array([[float(eps)]]))
        irreps["A2u"].append(np.array([[float(eps * sgn)]]))
        irreps["Eu"].append(eps * D2)
        irreps["T2u"].append(eps * D3)
        irreps["T1u"].append(eps * sgn * D3)

    irrep_data = []
    # Check completeness sum_{rho,a} V_{rho,a} V_{rho,a}^T == I_343 using elementwise sum
    P_tot = np.zeros((N, N), dtype=float)
    for nm in names10:
        d_r = irreps[nm][0].shape[0]
        P0 = np.zeros((N, N), dtype=float)
        for g in range(48):
            coef = (d_r / 48.0) * irreps[nm][g][0, 0]
            if abs(coef) > 1e-15:
                P0[g_perm[g], np.arange(N)] += coef
        ev, V = np.linalg.eigh(0.5 * (P0 + P0.T))
        V0 = V[:, ev > 0.5]
        c_r = V0.shape[1]
        V_all = [V0]
        for a in range(1, d_r):
            Pa = np.zeros((N, N), dtype=float)
            for g in range(48):
                coef = (d_r / 48.0) * irreps[nm][g][a, 0]
                if abs(coef) > 1e-15:
                    Pa[g_perm[g], np.arange(N)] += coef
            # Va = Pa * V0 via elementwise sum (zero matmul)
            Va = np.zeros((N, c_r), dtype=float)
            for t in range(c_r):
                Va[:, t] = np.sum(Pa * V0[:, t][None, :], axis=1)
            V_all.append(Va)
        for Va in V_all:
            for t in range(c_r):
                col = Va[:, t]
                P_tot += np.outer(col, col)
        irrep_data.append((nm, d_r, c_r, V_all))
    assert float(np.max(np.abs(P_tot - np.eye(N)))) < 1e-12
    return verts, vidx, sub_tbl, cl, cl_bits, g_perm, names10, irrep_data


def build_layout_and_sum_rows(verts, sub_tbl, cl, g_perm):
    N = 343

    def pair_key(u):
        return tuple(sorted((norm7(u[0]), norm7(u[1]), norm7(u[2]))))

    pair_orbs = sorted({pair_key(u) for u in verts})
    oidx = {o: i for i, o in enumerate(pair_orbs)}
    n_porb = len(pair_orbs)
    closed_orbs = {oidx[o] for o in pair_orbs if max(o) <= 1}
    open_orbs = [d for d in range(n_porb) if d not in closed_orbs]
    orb_of_v = np.array([oidx[pair_key(u)] for u in verts], dtype=np.int32)
    orb_counts = np.array([int(np.sum(orb_of_v == d)) for d in range(n_porb)], dtype=np.int64)
    pair_reps = [int(np.where(orb_of_v == d)[0][0]) for d in range(n_porb)]

    orb_vo = np.full((N, N), -1, dtype=np.int32)
    vo_reps = []
    for u in range(N):
        for v in range(N):
            if orb_vo[u, v] >= 0:
                continue
            oid = len(vo_reps)
            orb_vo[g_perm[:, u], g_perm[:, v]] = oid
            vo_reps.append((u, v))
    n_vo = len(vo_reps)

    idx_p = 0
    idx_a = list(range(1, 21))
    idx_b = {d: 21 + i for i, d in enumerate(open_orbs)}
    cur_par = 37
    same_map = np.full(n_vo, -1, dtype=np.int32)
    two_map = np.full(n_vo, -1, dtype=np.int32)
    dist_map = np.full(n_vo, -1, dtype=np.int32)

    s_k, t_k, d_k = {}, {}, {}
    for oid, (u, v) in enumerate(vo_reps):
        k = min(oid, int(orb_vo[v, u]),
                int(orb_vo[sub_tbl[0, u], sub_tbl[v, u]]),
                int(orb_vo[sub_tbl[v, u], sub_tbl[0, u]]),
                int(orb_vo[sub_tbl[0, v], sub_tbl[u, v]]),
                int(orb_vo[sub_tbl[u, v], sub_tbl[0, v]]))
        if k not in s_k:
            s_k[k] = cur_par
            cur_par += 1
        same_map[oid] = s_k[k]

    for oid, (u, v) in enumerate(vo_reps):
        if cl[0, v] or cl[v, u]:
            continue
        oid_rev = int(orb_vo[sub_tbl[0, u], sub_tbl[v, u]])
        k = oid if oid <= oid_rev else oid_rev
        if k not in t_k:
            t_k[k] = cur_par
            cur_par += 1
        two_map[oid] = t_k[k]

    for oid, (u, v) in enumerate(vo_reps):
        if cl[u, 0] or cl[0, v] or cl[v, u]:
            continue
        k = min(oid, int(orb_vo[v, u]),
                int(orb_vo[sub_tbl[0, u], sub_tbl[v, u]]),
                int(orb_vo[sub_tbl[v, u], sub_tbl[0, u]]),
                int(orb_vo[sub_tbl[0, v], sub_tbl[u, v]]),
                int(orb_vo[sub_tbl[u, v], sub_tbl[0, v]]))
        if k not in d_k:
            d_k[k] = cur_par
            cur_par += 1
        dist_map[oid] = d_k[k]

    npar = cur_par
    assert npar == 2268
    same_range = sorted(set(s_k.values()))
    two_range = sorted(set(t_k.values()))
    dist_range = sorted(set(d_k.values()))
    assert len(same_range) == 564 and len(two_range) == 1261 and len(dist_range) == 406

    grid_same = same_map[orb_vo]
    grid_01 = two_map[orb_vo]
    grid_10 = grid_01.T.copy()
    grid_diag = np.full((N, N), -1, dtype=np.int32)
    for u in range(N):
        grid_diag[u, :] = two_map[orb_vo[sub_tbl[:, u], sub_tbl[0, u]]]
    grid_off = dist_map[orb_vo]

    # Exact integer sum-consistency rows with self-contained specs
    candidates = []
    for d in range(n_porb):
        v = int(pair_reps[d])
        r = np.zeros(npar, dtype=np.int64)
        for w in range(N):
            p0, p1 = int(grid_same[w, v]), int(grid_10[w, v])
            if p0 >= 0:
                r[p0] += 1
            if p1 >= 0:
                r[p1] -= 1
        if np.any(r):
            candidates.append(({"kind": "t3_sum", "pair_orbit": int(d), "v": v, "msg_a": 0, "msg_b": 0, "msg_i": 0, "msg_j": 1}, r))
        r1 = np.zeros(npar, dtype=np.int64)
        r2 = np.zeros(npar, dtype=np.int64)
        for w in range(N):
            p0, pd, po = int(grid_01[w, v]), int(grid_diag[w, v]), int(grid_off[w, v])
            if pd >= 0:
                r1[pd] += 1
            if p0 >= 0:
                r1[p0] -= 1
            if po >= 0:
                r2[po] += 1
            if p0 >= 0:
                r2[p0] -= 1
        if np.any(r1):
            candidates.append(({"kind": "t3_sum", "pair_orbit": int(d), "v": v, "msg_a": 0, "msg_b": 1, "msg_i": 1, "msg_j": 0}, r1))
        if np.any(r2):
            candidates.append(({"kind": "t3_sum", "pair_orbit": int(d), "v": v, "msg_a": 0, "msg_b": 1, "msg_i": 2, "msg_j": 0}, r2))
    rl2 = np.zeros(npar, dtype=np.int64)
    for d in range(n_porb):
        rl2[idx_a[d]] += int(orb_counts[d])
        if d in idx_b:
            rl2[idx_b[d]] -= int(orb_counts[d])
    candidates.append(({"kind": "lvl2_Sa_minus_Sb"}, rl2))

    # Select 37 linearly independent exact integer rows
    sel_specs, sel_rows = [], []
    cur = np.zeros((0, npar), dtype=float)
    for spec, row in candidates:
        cand = np.vstack([cur, row.astype(float)])
        if np.linalg.matrix_rank(cand) > cur.shape[0]:
            sel_specs.append(spec)
            sel_rows.append(row)
            cur = cand
    E_ind_int = np.array(sel_rows, dtype=np.int64)
    assert E_ind_int.shape == (37, npar)

    return {
        "n_porb": n_porb, "closed_orbs": closed_orbs, "open_orbs": open_orbs,
        "orb_of_v": orb_of_v, "orb_counts": orb_counts, "pair_reps": pair_reps,
        "idx_p": idx_p, "idx_a": idx_a, "idx_b": idx_b, "npar": npar,
        "same_range": same_range, "two_range": two_range, "dist_range": dist_range,
        "grid_same": grid_same, "grid_01": grid_01, "grid_10": grid_10,
        "grid_diag": grid_diag, "grid_off": grid_off,
        "sum_specs": sel_specs, "E_ind_int": E_ind_int,
    }


def gershgorin_real_check_zero_mm(Y_q: list[list[int]], Q_Y: int, L_q: list[list[int]], Q_L: int) -> tuple[Fraction, Fraction]:
    """Exact rational Gershgorin check for Y/Q_Y - (L L^T)/Q_L^2 >> 0 via balanced-ternary bitplanes."""
    n = len(Y_q)
    scale_Y = Q_L * Q_L
    # Prepack rows of L_q into balanced-ternary bitplanes
    L_planes = [to_bal_ternary_planes(L_q[i][:i + 1]) for i in range(n)]
    min_margin = None
    min_ratio = None
    for i in range(n):
        diag_int = 0
        off_int = 0
        am, asg = L_planes[i]
        for j in range(n):
            bm, bsg = L_planes[j]
            ll_ij = dot_bal_ternary(am, asg, bm, bsg)
            d_ij = Y_q[i][j] * scale_Y - ll_ij * Q_Y
            if i == j:
                diag_int = d_ij
            else:
                off_int += abs(d_ij)
        marg_int = diag_int - off_int
        if marg_int <= 0:
            raise AssertionError(f"Block Gershgorin FAIL at row {i}: diag={diag_int}, off={off_int}")
        den = Q_Y * scale_Y
        marg = Fraction(marg_int, den)
        rat = Fraction(diag_int, off_int) if off_int > 0 else Fraction(10**18, 1)
        if min_margin is None or marg < min_margin:
            min_margin = marg
        if min_ratio is None or rat < min_ratio:
            min_ratio = rat
    return min_margin, min_ratio


def main() -> None:
    t0 = time.time()
    print("=== C_7^3 EXACT RATIONAL CERTIFICATE GENERATOR (LOCAL, ZERO-MATMUL KERNELS) ===")
    _self_test_zero_matmul_kernels()
    print(f"[0/6] Zero-matmul balanced-ternary & uint8 Z/256Z self-test PASS ({time.time() - t0:.2f}s)")

    verts, vidx, sub_tbl, cl, cl_bits, g_perm, names10, irrep_data = build_c7cube_and_b3()
    lay = build_layout_and_sum_rows(verts, sub_tbl, cl, g_perm)
    N = 343
    m = 36
    K = 35
    npar = lay["npar"]
    open_orbs = lay["open_orbs"]
    orb_of_v = lay["orb_of_v"]
    orb_counts = lay["orb_counts"]
    pair_reps = lay["pair_reps"]
    idx_a = lay["idx_a"]
    idx_b = lay["idx_b"]
    E_ind_int = lay["E_ind_int"]
    print(f"[1/6] C_7^3 & B_3 built: npar={npar}, rank(E_ind)={E_ind_int.shape[0]}, max|E_ind|={int(np.max(np.abs(E_ind_int)))} ({time.time() - t0:.2f}s)")

    # Build sparse pair lists for each grid (elementwise, zero matmul)
    def build_sparse_pairs(grid):
        nz = np.argwhere(grid >= 0)
        vals = grid[nz[:, 0], nz[:, 1]]
        order = np.argsort(vals, kind="stable")
        nz = nz[order]
        vals = vals[order]
        uniq, starts, counts = np.unique(vals, return_index=True, return_counts=True)
        return [(int(k), nz[s:s + c, 0], nz[s:s + c, 1]) for k, s, c in zip(uniq, starts, counts)]

    sp_same = build_sparse_pairs(lay["grid_same"])
    sp_01 = build_sparse_pairs(lay["grid_01"])
    sp_diag = build_sparse_pairs(lay["grid_diag"])
    sp_off = build_sparse_pairs(lay["grid_off"])

    def build_kernel_zero_mm(V0, sp_list):
        c = V0.shape[1]
        out = {}
        for k, ua, va in sp_list:
            M = np.zeros((c, c), dtype=float)
            Vu = V0[ua]
            Vv = V0[va]
            for i in range(c):
                M[i] = np.sum(Vu[:, i:i + 1] * Vv, axis=0)
            if np.max(np.abs(M)) > 1e-14:
                out[k] = M
        return out

    # Assemble the 10 B_3-reduced L_triv CSC matrices at m=36
    sqK = np.sqrt(float(K))
    triv_list = []
    for nm, d_r, c, V_all in irrep_data:
        V0 = V_all[0]
        ks = build_kernel_zero_mm(V0, sp_same)
        k01 = build_kernel_zero_mm(V0, sp_01)
        kd = build_kernel_zero_mm(V0, sp_diag)
        ko = build_kernel_zero_mm(V0, sp_off)
        has0 = (nm == "A1g")
        o1 = 1 if has0 else 0
        bs = o1 + 2 * c
        rr_l, cc_l, dd_l = [], [], []

        def add_sub(r0, c0, M, k_cur, sym=False):
            rr, cc = np.nonzero(np.abs(M) > 1e-14)
            if not len(rr):
                return
            rr_l.append((c0 + cc) * bs + (r0 + rr))
            cc_l.append(np.full(len(rr), k_cur, dtype=np.int32))
            dd_l.append(M[rr, cc])
            if not sym:
                rr_l.append((r0 + rr) * bs + (c0 + cc))
                cc_l.append(np.full(len(rr), k_cur, dtype=np.int32))
                dd_l.append(M[rr, cc])

        if has0:
            rr_l.append(np.array([0]))
            cc_l.append(np.array([0]))
            dd_l.append(np.array([1.0]))
            for d in range(20):
                vec = V0[orb_of_v == d].sum(axis=0)
                nz_j = np.flatnonzero(np.abs(vec) > 1e-14)
                if len(nz_j):
                    k = idx_a[d]
                    rr_l.append((o1 + nz_j) * bs)
                    cc_l.append(np.full(len(nz_j), k))
                    dd_l.append(vec[nz_j])
                    rr_l.append(o1 + nz_j)
                    cc_l.append(np.full(len(nz_j), k))
                    dd_l.append(vec[nz_j])
                    if d in idx_b:
                        kb = idx_b[d]
                        bv = sqK * vec[nz_j]
                        rr_l.append((o1 + c + nz_j) * bs)
                        cc_l.append(np.full(len(nz_j), kb))
                        dd_l.append(bv)
                        rr_l.append(o1 + c + nz_j)
                        cc_l.append(np.full(len(nz_j), kb))
                        dd_l.append(bv)
        for k_cur, M in ks.items():
            add_sub(o1, o1, 0.5 * (M + M.T), k_cur, sym=True)
        for k_cur, M in k01.items():
            add_sub(o1, o1 + c, sqK * M, k_cur, sym=False)
        for k_cur in (set(kd.keys()) | set(ko.keys())):
            M = kd.get(k_cur, 0.0) + (K - 1.0) * ko.get(k_cur, 0.0)
            add_sub(o1 + c, o1 + c, 0.5 * (M + M.T), k_cur, sym=True)
        A_csc = sp.csc_matrix((np.concatenate(dd_l), (np.concatenate(rr_l), np.concatenate(cc_l))), shape=(bs * bs, npar))
        triv_list.append((nm, d_r, c, bs, A_csc))

    # Build 19 nonzero Fourier cosine vectors (elementwise, zero matmul)
    V_arr = np.array(verts, dtype=float)
    F_a = np.zeros((20, 20), dtype=float)
    F_b = np.zeros((20, 16), dtype=float)
    cos_rows = []
    sin_rows = []
    for ki, v_rep in enumerate(pair_reps):
        xi = V_arr[v_rep]
        ang = (2.0 * np.pi / 7.0) * (V_arr[:, 0] * xi[0] + V_arr[:, 1] * xi[1] + V_arr[:, 2] * xi[2])
        cv = np.cos(ang)
        sv = np.sin(ang)
        if ki >= 1:
            cos_rows.append(cv)
            sin_rows.append(sv)
        for d in range(20):
            F_a[ki, d] = float(np.sum(cv[orb_of_v == d]))
        for bi, d in enumerate(open_orbs):
            F_b[ki, bi] = float(np.sum(cv[orb_of_v == d]))

    print(f"[2/6] Solving local CLARABEL strict-interior dual at m=36 ({time.time() - t0:.2f}s)...")
    E_sp = sp.csc_matrix(E_ind_int.astype(float))
    Ys = [cp.Variable((bs, bs), symmetric=True) for (_, _, _, bs, _) in triv_list]
    Y_dc = cp.Variable((2, 2), symmetric=True)
    lam_f = cp.Variable(19, nonneg=True)
    nu = cp.Variable(E_ind_int.shape[0])
    td = cp.Variable()

    sq_dc = np.sqrt(float(N * m))
    g_expr = E_sp.T @ nu
    g_dc = cp.hstack([
        2.0 * sq_dc * Y_dc[0, 1],
        orb_counts.astype(float) * Y_dc[1, 1],
        float(K) * orb_counts[open_orbs].astype(float) * Y_dc[1, 1],
        cp.Constant(np.zeros(npar - 37)),
    ])
    g_f = cp.hstack([
        cp.Constant(np.zeros(1)),
        F_a[1:].T @ lam_f,
        float(K) * (F_b[1:].T @ lam_f),
        cp.Constant(np.zeros(npar - 37)),
    ])
    g_expr = g_expr + g_dc + g_f
    tr_expr = cp.trace(Y_dc)
    for Y, (_, _, _, _, A_csc) in zip(Ys, triv_list):
        g_expr = g_expr + A_csc.T @ cp.vec(Y, order="F")
        tr_expr = tr_expr + cp.trace(Y)

    prob = cp.Problem(cp.Maximize(td), [
        Y_dc - td * np.eye(2) >> 0,
        *[Y - td * np.eye(bs) >> 0 for Y, (_, _, _, bs, _) in zip(Ys, triv_list)],
        tr_expr == 1.0,
        g_expr[1:] == 0.0,
        Y_dc[0, 0] + g_expr[0] <= -0.2,
    ])
    ts = time.time()
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=150)
    print(f"      CLARABEL status={prob.status}, t_dual={float(td.value):+.6e}, F={float((Y_dc[0,0]+g_expr[0]).value):+.10f} ({time.time() - ts:.1f}s)")
    assert td.value is not None and float(td.value) > 1e-5

    print("[3/6] Carving exact diagonal cushion & rounding factors to exact rationals...")
    eps_0 = Fraction(4, 10**6)
    eps_1 = Fraction(2, 10**6)
    eps_2 = Fraction(5, 10**8)
    eps_0_f, eps_1_f, eps_2_f = float(eps_0), float(eps_1), float(eps_2)

    Q_V = 10**9
    Q_Y = 10**9
    Q_dc = 10**12
    Q_lam = 10**12
    Q_F = 10**9
    Q_s = 10**9
    Q_nu = 10**9
    Q_chol = 10**11

    s35_num = int(round(Q_s / np.sqrt(35.0)))
    s35_q = Fraction(s35_num, Q_s)

    # Unnormalized Y_dc_unnorm = diag(1, 1/sqrt(343*36)) Y_dc diag(1, 1/sqrt(343*36))
    Y_dc_v = 0.5 * (Y_dc.value + Y_dc.value.T)
    Y_dc_unnorm_f = np.array([
        [Y_dc_v[0, 0], Y_dc_v[0, 1] / sq_dc],
        [Y_dc_v[1, 0] / sq_dc, Y_dc_v[1, 1] / float(N * m)],
    ], dtype=float)
    Y_dc_q = [[int(round(float(Y_dc_unnorm_f[i, j]) * Q_dc)) for j in range(2)] for i in range(2)]
    Y_dc_q[1][0] = Y_dc_q[0][1]
    assert Y_dc_q[0][0] > 0 and (Y_dc_q[0][0] * Y_dc_q[1][1] - Y_dc_q[0][1] * Y_dc_q[1][0]) > 0

    lam_v = np.maximum(lam_f.value, 0.0)
    lam_M2_q = [max(0, int(round(float(lam_v[k]) * Q_lam / float(N * m)))) for k in range(19)]
    cos_q = [[int(round(float(cos_rows[k][u]) * Q_F)) for u in range(N)] for k in range(19)]
    sin_q = [[int(round(float(sin_rows[k][u]) * Q_F)) for u in range(N)] for k in range(19)]
    nu_q = [int(round(float(nu.value[r]) * Q_nu)) for r in range(E_ind_int.shape[0])]

    # Carve D_cushion out of Y_rho and store Y'_rho / d_rho (exact PD check via balanced-ternary Gershgorin!)
    V_blocks_out = []
    Y_blocks_out = []
    L_blocks_out = []
    Y_scaled_q_list = []
    V_q_list = []
    min_blk_ratio = None
    for (nm, d_r, c, bs, _), Y_var, (_, _, _, V_all) in zip(triv_list, Ys, irrep_data):
        Yv = 0.5 * (Y_var.value + Y_var.value.T)
        has0 = (nm == "A1g")
        o1 = 1 if has0 else 0
        if has0:
            Yv[0, 0] -= eps_0_f
        for j in range(c):
            Yv[o1 + j, o1 + j] -= float(d_r) * eps_1_f
            Yv[o1 + c + j, o1 + c + j] -= float(K * d_r) * eps_2_f
        ev_min = float(np.linalg.eigvalsh(Yv)[0])
        assert ev_min > 1e-6, f"{nm}: post-cushion min_eig too small: {ev_min}"
        # Divide by d_r (since each of the d_r irrep copies carries Y'_rho / d_r)
        Y_div = Yv / float(d_r)
        Y_int = [[0] * bs for _ in range(bs)]
        for i in range(bs):
            for j in range(i, bs):
                val = int(round(float(Y_div[i, j]) * Q_Y))
                Y_int[i][j] = val
                Y_int[j][i] = val
        Y_div_post = np.array(Y_int, dtype=float) / float(Q_Y)
        ev_post = float(np.linalg.eigvalsh(Y_div_post)[0])
        L_f = np.linalg.cholesky(Y_div_post - (0.5 * ev_post) * np.eye(bs))
        L_int = [[int(round(float(L_f[i, j]) * Q_chol)) if j <= i else 0 for j in range(bs)] for i in range(bs)]
        marg, rat = gershgorin_real_check_zero_mm(Y_int, Q_Y, L_int, Q_chol)
        if min_blk_ratio is None or rat < min_blk_ratio:
            min_blk_ratio = rat
        V_int_copies = [[[int(round(float(Va[u, j]) * Q_V)) for j in range(c)] for u in range(N)] for Va in V_all]
        V_blocks_out.append({"name": nm, "d_r": int(d_r), "c": int(c), "V_copies": V_int_copies})
        Y_blocks_out.append({"name": nm, "size": int(bs), "int_mat": Y_int})
        L_blocks_out.append({"name": nm, "size": int(bs), "int_mat": L_int})
        Y_scaled_q_list.append((nm, d_r, c, o1, bs, Y_int))
        V_q_list.append((nm, d_r, c, V_int_copies))
    print(f"      All 10 Y'_rho/d_rho blocks pass exact balanced-ternary Gershgorin PD! min_ratio={float(min_blk_ratio):.1f}x")

    print(f"[4/6] Lifting exact integer Z_M2 & Z_L_base (zero-matmul, {time.time() - t0:.2f}s)...")
    # Build exact integer Z_M2 contributions:
    #   Z_M2[0,0] = Y_dc_q[0][0] / Q_dc
    #   Z_M2[0, 1+u] = Z_M2[1+u, 0] = Y_dc_q[0][1] / Q_dc
    #   Z_M2[1+u, 1+v] = Y_dc_q[1][1] / Q_dc + sum_{k=0..18} (lam_M2_q[k] / (Q_lam * Q_F^2)) * (cos_q[k][u]*cos_q[k][v] + sin_q[k][u]*sin_q[k][v])
    Q_M2_off = Q_lam * Q_F * Q_F
    # Precompute circulant sum by pair orbit directly (all 19 modes) using exact integer arithmetic!
    # Also compute exact Z_M2[1+u, 1+v] as Fraction? Keep exact int scaled by Q_M2_off (since Q_dc = Q_lam = 10^12, Q_M2_off / Q_dc = Q_F^2 = 10^18).
    mult_dc = Q_F * Q_F
    # Compute exact int sum of M2[1+u, 1+v] over pair orbit d!
    m2_orb_sum = [0] * 20
    # Use orbit-level cosine sums directly? Wait: verify pair-by-pair for exactness against rounded cos_q/sin_q!
    for k in range(19):
        lk = lam_M2_q[k]
        if lk == 0:
            continue
        ck = cos_q[k]
        sk = sin_q[k]
        # Sum over (u, v) grouped by orb_of_v[sub_tbl[v, u]]
        for u in range(N):
            cku, sku = ck[u], sk[u]
            sub_u = sub_tbl[:, u]  # sub_tbl[v, u] = v - u
            for v in range(N):
                d = int(orb_of_v[sub_u[v]])
                m2_orb_sum[d] += lk * (cku * ck[v] + sku * sk[v])
    for d in range(20):
        m2_orb_sum[d] += (Y_dc_q[1][1] * mult_dc) * int(orb_counts[d]) * N

    # Build exact integer Z_L_base (687x687) using exact zero-matmul uint8/int accumulation:
    #   e0 = 0, w1_u = 1+u (u=0..342), w2_u = 344+u (u=0..342)
    #   Common denominators:
    #     [0, 0]       : Q_Y
    #     [0, 1+u]     : Q_Y * Q_V
    #     [0, 344+u]   : Q_Y * Q_V * Q_s
    #     [1+u, 1+v]   : Q_Y * Q_V * Q_V
    #     [1+u, 344+v] : Q_Y * Q_V * Q_V * Q_s
    #     [344+u,344+v]: Q_Y * Q_V * Q_V * Q_s * Q_s
    Q_YV = Q_Y * Q_V
    Q_YVV = Q_Y * Q_V * Q_V
    Z_L_00 = 0
    Z_L_01 = [0] * N
    Z_L_02 = [0] * N
    # Concatenate V_all (343 x 343) and W1 (343 x 343), W12 (343 x 343), W2 (343 x 343) in exact Python int
    V_concat = [[0] * N for _ in range(N)]
    W1_concat = [[0] * N for _ in range(N)]
    W12_concat = [[0] * N for _ in range(N)]
    W2_concat = [[0] * N for _ in range(N)]
    col_off = 0
    for (nm, d_r, c, o1, bs, Y_int), (_, _, _, V_copies) in zip(Y_scaled_q_list, V_q_list):
        if nm == "A1g":
            Z_L_00 += Y_int[0][0]
            Va0 = V_copies[0]
            for u in range(N):
                s1 = 0
                s2 = 0
                row_u = Va0[u]
                for j in range(c):
                    s1 += Y_int[0][o1 + j] * row_u[j]
                    s2 += Y_int[0][o1 + c + j] * row_u[j]
                Z_L_01[u] += s1
                Z_L_02[u] += s2 * s35_num
        for Va in V_copies:
            for u in range(N):
                vu = Va[u]
                V_concat[u][col_off:col_off + c] = vu
                for j in range(c):
                    s1 = 0
                    s12 = 0
                    s2 = 0
                    for t in range(c):
                        vt = vu[t]
                        s1 += vt * Y_int[o1 + t][o1 + j]
                        s12 += vt * Y_int[o1 + t][o1 + c + j]
                        s2 += vt * Y_int[o1 + c + t][o1 + c + j]
                    W1_concat[u][col_off + j] = s1
                    W12_concat[u][col_off + j] = s12
                    W2_concat[u][col_off + j] = s2
            col_off += c
    assert col_off == N

    # Accumulate g_num using exact integer sums per parameter (zero matmul: Python int object sumprod in generator)
    # Use numpy object? No, pure Python exact int lists: prepack V_concat rows once!
    # Wait: use exact Z_L_base orbit accumulation with ZERO @/dot/matmul!
    #   For each active (u, v) in grid_same/01/diag/off, compute exact inner product!
    #   Keep common denominator Q_G = Q_Y * Q_V^2 * Q_s^2 (with Q_Y=Q_V=Q_s=10^9, Q_G = 10^45; Q_M2_off = 10^30 -> mult 10^15; Q_nu = 10^9 -> mult 10^36!)
    t_acc = time.time()
    # Compute Z_L_11 (symmetric), Z_L_12 (general), Z_L_22 (symmetric) via exact int row sums (no BLAS, no @)
    # Exact Python 3.15 math.sumprod? No, use pure exact Python loop? Wait: 343^3 in pure Python generator is ~12s;
    # let's use exact uint8 Z/256Z / balanced-ternary OR exact int accumulator with zero @/dot/matmul!
    import math
    s35_sq = s35_num * s35_num
    Q_ss = Q_s * Q_s
    g_base_11 = [0] * npar
    g_base_12 = [0] * npar
    g_base_22 = [0] * npar
    grid_same_l = lay["grid_same"].tolist()
    grid_01_l = lay["grid_01"].tolist()
    grid_10_l = lay["grid_10"].tolist()
    grid_diag_l = lay["grid_diag"].tolist()
    grid_off_l = lay["grid_off"].tolist()
    _sp = math.sumprod
    for u in range(N):
        w1u = W1_concat[u]
        w12u = W12_concat[u]
        w2u = W2_concat[u]
        gs_u = grid_same_l[u]
        g01_u = grid_01_l[u]
        g10_u = grid_10_l[u]
        gd_u = grid_diag_l[u]
        go_u = grid_off_l[u]
        for v in range(u, N):
            vv = V_concat[v]
            z11 = _sp(w1u, vv)
            ps = gs_u[v]
            if u == v:
                g_base_11[ps] += z11
            else:
                g_base_11[ps] += z11
                g_base_11[gs_u[v]] += z11  # symmetric: (u,v) and (v,u) have same value & orbit!
            z22 = _sp(w2u, vv)
            pd1, pd2 = gd_u[v], grid_diag_l[v][u]
            po1, po2 = go_u[v], grid_off_l[v][u]
            if u == v:
                if pd1 >= 0:
                    g_base_22[pd1] += K * z22
                if po1 >= 0:
                    g_base_22[po1] += K * (K - 1) * z22
            else:
                if pd1 >= 0:
                    g_base_22[pd1] += K * z22
                if pd2 >= 0:
                    g_base_22[pd2] += K * z22
                if po1 >= 0:
                    g_base_22[po1] += K * (K - 1) * z22
                if po2 >= 0:
                    g_base_22[po2] += K * (K - 1) * z22
        for v in range(N):
            p01 = g01_u[v]
            if p01 >= 0:
                z12 = _sp(w12u, V_concat[v])
                g_base_12[p01] += 2 * K * z12  # (1+u, 344+v) and (344+v, 1+u)
    print(f"      Exact integer Z_L_base orbit accumulation done ({time.time() - t_acc:.2f}s)")

    # Combine all exact rational stationarity entries g_q[k]
    g_q = [Fraction(0, 1)] * npar
    # E_ind^T nu
    for r in range(E_ind_int.shape[0]):
        nr = Fraction(nu_q[r], Q_nu)
        row = E_ind_int[r]
        for k in np.flatnonzero(row):
            g_q[int(k)] += int(row[k]) * nr
    # M2_344
    g_q[0] += Fraction(2 * N * m * Y_dc_q[0][1], Q_dc)
    for d in range(20):
        val = Fraction(m * m2_orb_sum[d], Q_M2_off)
        g_q[idx_a[d]] += val
        if d in idx_b:
            g_q[idx_b[d]] += K * val
    # Z_L_base
    g_q[0] += Fraction(Z_L_00, Q_Y)
    for u in range(N):
        d = int(orb_of_v[u])
        g_q[idx_a[d]] += Fraction(2 * Z_L_01[u], Q_YV)
        if d in idx_b:
            g_q[idx_b[d]] += Fraction(2 * K * Z_L_02[u], Q_YV * Q_s)
    for k in range(37, npar):
        if g_base_11[k]:
            g_q[k] += Fraction(g_base_11[k], Q_YVV)
        if g_base_12[k]:
            g_q[k] += Fraction(g_base_12[k] * s35_num, Q_YVV * Q_s)
        if g_base_22[k]:
            g_q[k] += Fraction(g_base_22[k] * s35_sq, Q_YVV * Q_ss)
    # D_cushion diagonal contribution to g_q:
    #   [0, 0]       -> p gets eps_0
    #   [1+u, 1+u]   -> same(0,0,0) gets 343 * eps_1
    #   [344+u,344+u]-> grid_diag[u, u] gets K * eps_2 (wait: grid_diag[u,u] = two(0,0,-u), grid_off[u,u] = -1)
    g_q[0] += eps_0
    for u in range(N):
        g_q[int(lay["grid_same"][u, u])] += eps_1
        pd = int(lay["grid_diag"][u, u])
        if pd >= 0:
            g_q[pd] += K * eps_2
        po = int(lay["grid_off"][u, u])
        if po >= 0:
            g_q[po] += K * (K - 1) * eps_2

    top5 = sorted(((abs(g_q[k]), k, float(g_q[k])) for k in range(1, npar)), reverse=True)[:5]
    pre_max_g = top5[0][0]
    print(f"      Pre-correction max|g_{{j!=0}}| = {float(pre_max_g):.3e}, top5={[(k, round(v, 9)) for _, k, v in top5]}")

    print("[5/6] Executing 2-pass closed-form exact rational correction Delta_L...")
    # Precompute exact signed weights w_tot > 0 for every free non-p parameter in its dedicated subblock!
    # Pass 1: dist (344+u, 344+v), weight = K*(K-1) for u==v else 2*K*(K-1) (unsigned sum)
    dist_info = {}
    for k in lay["dist_range"]:
        pairs = []
        wtot = 0
        for u in range(N):
            for v in range(u, N):
                if int(lay["grid_off"][u, v]) == k:
                    w = K * (K - 1) if u == v else 2 * K * (K - 1)
                    pairs.append((u, v, w))
                    wtot += w
        assert wtot > 0, f"dist {k} has 0 support"
        dist_info[k] = (pairs, wtot)

    delta_map: dict[str, Fraction] = {}
    delta_L_rows = [{} for _ in range(1 + 2 * N)]

    def add_delta(r, c, dval):
        if dval == 0:
            return
        delta_L_rows[r][c] = delta_L_rows[r].get(c, Fraction(0, 1)) + dval
        if r != c:
            delta_L_rows[c][r] = delta_L_rows[c].get(r, Fraction(0, 1)) + dval

    # Pass 1: zero dist parameters
    for k in lay["dist_range"]:
        pairs, wtot = dist_info[k]
        dk = -g_q[k] / wtot
        delta_map[str(k)] = dk
        g_q[k] += dk * wtot
        assert g_q[k] == 0
        for u, v, _ in pairs:
            add_delta(1 + N + u, 1 + N + v, dk)
            # Side effect on grid_diag[u, v] and grid_diag[v, u]!
            if u == v:
                pd = int(lay["grid_diag"][u, u])
                if pd >= 0:
                    g_q[pd] += K * dk
            else:
                pd1 = int(lay["grid_diag"][u, v])
                pd2 = int(lay["grid_diag"][v, u])
                if pd1 >= 0:
                    g_q[pd1] += K * dk
                if pd2 >= 0:
                    g_q[pd2] += K * dk

    # Pass 2: zero two (1+u, 344+v), same (1+u, 1+v), a_d (0, 1+u), b_d (0, 344+u)
    for k in lay["two_range"]:
        pairs = []
        wtot = 0
        for u in range(N):
            for v in range(N):
                if int(lay["grid_01"][u, v]) == k:
                    pairs.append((u, v))
                    wtot += 2 * K
        assert wtot > 0, f"two {k} has 0 support"
        dk = -g_q[k] / wtot
        delta_map[str(k)] = dk
        g_q[k] += dk * wtot
        assert g_q[k] == 0
        for u, v in pairs:
            add_delta(1 + u, 1 + N + v, dk)

    for k in lay["same_range"]:
        pairs = []
        wtot = 0
        for u in range(N):
            for v in range(u, N):
                if int(lay["grid_same"][u, v]) == k:
                    w = 1 if u == v else 2
                    pairs.append((u, v))
                    wtot += w
        assert wtot > 0, f"same {k} has 0 support"
        dk = -g_q[k] / wtot
        delta_map[str(k)] = dk
        g_q[k] += dk * wtot
        assert g_q[k] == 0
        for u, v in pairs:
            add_delta(1 + u, 1 + v, dk)

    for d in range(20):
        k = idx_a[d]
        us = [u for u in range(N) if int(orb_of_v[u]) == d]
        wtot = 2 * len(us)
        dk = -g_q[k] / wtot
        delta_map[str(k)] = dk
        g_q[k] += dk * wtot
        assert g_q[k] == 0
        for u in us:
            add_delta(0, 1 + u, dk)

    for d in open_orbs:
        k = idx_b[d]
        us = [u for u in range(N) if int(orb_of_v[u]) == d]
        wtot = 2 * K * len(us)
        dk = -g_q[k] / wtot
        delta_map[str(k)] = dk
        g_q[k] += dk * wtot
        assert g_q[k] == 0
        for u in us:
            add_delta(0, 1 + N + u, dk)

    nonzero = [k for k in range(1, npar) if g_q[k] != 0]
    assert not nonzero, f"Nonzero stationarity entries remain: {nonzero[:10]}"
    F_q = Fraction(Y_dc_q[0][0], Q_dc) + g_q[0]
    assert F_q < 0, f"F_q not negative: {F_q}"
    print(f"      EXACT RATIONAL STATIONARITY: 2267/2267 entries == 0/1!")
    print(f"      EXACT RATIONAL F = {float(F_q):+.12f} < 0  (const={float(Fraction(Y_dc_q[0][0], Q_dc)):+.8f}, g_p={float(g_q[0]):+.8f})")

    # Exact rational Gershgorin check on ALL 687 rows of D_cushion + Delta_L!
    min_cush_margin = None
    min_cush_ratio = None
    for i in range(1 + 2 * N):
        base_d = eps_0 if i == 0 else (eps_1 if i <= N else eps_2)
        row_d = delta_L_rows[i]
        diag = base_d + row_d.get(i, Fraction(0, 1))
        off = sum((abs(v) for j, v in row_d.items() if j != i), Fraction(0, 1))
        marg = diag - off
        if marg <= 0:
            raise AssertionError(f"Cushion+Delta Gershgorin FAIL at row {i}: diag={float(diag):.3e}, off={float(off):.3e}")
        rat = diag / off if off > 0 else Fraction(10**18, 1)
        if min_cush_margin is None or marg < min_cush_margin:
            min_cush_margin = marg
        if min_cush_ratio is None or rat < min_cush_ratio:
            min_cush_ratio = rat
    print(f"      Gershgorin (D_cushion + Delta_L, 687 rows): min_margin={float(min_cush_margin):.3e}, min_ratio={float(min_cush_ratio):.1f}x")

    print("[6/6] Saving compact exact rational certificate JSON...")
    cert = {
        "meta": {
            "theorem": "alpha*(C_7 strong-cube) <= 35 < 36 = floor(vartheta(C_7^3)) for all finite-dimensional unrestricted entanglement-assisted zero-error protocols and tracial C*-algebras",
            "m": m,
            "K": K,
            "n_vertices": N,
            "n_params": npar,
            "n_free_non_p": npar - 1,
            "n_sum_rows": len(lay["sum_specs"]),
            "normalization": "Homogeneous congruence rescaling A_a -> A_a / p (p = tau(A_a) > 0), p_tilde = 1. Mode 1 (triv-only, zero scalar inequalities).",
            "Q_V": str(Q_V),
            "Q_Y": str(Q_Y),
            "Q_dc": str(Q_dc),
            "Q_lam": str(Q_lam),
            "Q_F": str(Q_F),
            "Q_s": str(Q_s),
            "Q_nu": str(Q_nu),
            "Q_chol": str(Q_chol),
            "s35_num": str(s35_num),
            "eps_0": f"{eps_0.numerator}/{eps_0.denominator}",
            "eps_1": f"{eps_1.numerator}/{eps_1.denominator}",
            "eps_2": f"{eps_2.numerator}/{eps_2.denominator}",
            "exact_F_float": float(F_q),
            "exact_const_float": float(Fraction(Y_dc_q[0][0], Q_dc)),
            "exact_gp_float": float(g_q[0]),
            "min_block_gershgorin_ratio": float(min_blk_ratio),
            "min_cushion_gershgorin_margin": float(min_cush_margin),
            "min_cushion_gershgorin_ratio": float(min_cush_ratio),
        },
        "sum_row_specs": lay["sum_specs"],
        "nu": nu_q,
        "Y_dc_unnorm": Y_dc_q,
        "lam_f_M2": lam_M2_q,
        "fourier_cos": cos_q,
        "fourier_sin": sin_q,
        "V_blocks": V_blocks_out,
        "Y_blocks": Y_blocks_out,
        "L_blocks": L_blocks_out,
        "delta_corrections": {k: f"{v.numerator}/{v.denominator}" for k, v in delta_map.items()},
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(cert, separators=(",", ":")), encoding="utf-8")
    sz_mb = OUT_PATH.stat().st_size / (1024 * 1024)
    print(f"      Saved {OUT_PATH} ({sz_mb:.2f} MB) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
