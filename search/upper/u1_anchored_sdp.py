#!/usr/bin/env python3
"""
u1_anchored_sdp.py — Anchored Las_1 (B_0 = R_o) + B_0-RLT + 4,129 cuts + slice-2/6 3-set cuts + odd-cycle cuts.

Tests representative C_7^3 33-set orbits from search/upper/c7_cube_33_orbits.txt:
  - #467 (|Stab|=6)
  - #206, #542, #577 (|Stab|=3)
  - #781 (|Stab|=2)
  - #0 (|Stab|=1)
  - a 5-ten-band orbit (|Stab|=1)
for both s0 in [14, 16] and s0 = 16.

Uses exact Stab(R_o) orbit-aligned block diagonalization for |Stab| > 1 and
direct sparse SCS (use_indirect=True, eps=1e-6, max_iters=10000) so peak RSS <= 2 GiB.
Saves results to /mnt/nvme2tb/shannon_upper_scratch/u1_anchored_results.json
(and .npz duals if < 115.0 or for verification).
"""

from __future__ import annotations

import gc
import itertools
import json
import math
import os
import resource
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import scipy.sparse as sp
import scs

ORBITS_PATH = "search/upper/c7_cube_33_orbits.txt"
SCRATCH_DIR = "/mnt/nvme2tb/shannon_upper_scratch"
OUT_JSON = os.path.join(SCRATCH_DIR, "u1_anchored_results.json")

PERMS6 = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]


def peak_rss_kib() -> int:
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def vm_hwm_kib() -> int:
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    return peak_rss_kib()


def load_orbits(path: str) -> List[Tuple[int, int, List[int]]]:
    orbits = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            stab = int(parts[1])
            verts = []
            for z in range(7):
                mask = int(parts[3 + z], 16)
                for v in range(49):
                    if (mask >> v) & 1:
                        verts.append(z * 49 + v)
            assert len(verts) == 33
            orbits.append((oid, stab, verts))
    return orbits


def count_ten_bands_3d(verts: List[int]) -> int:
    """Return max over the 3 axes of K_2 x C_7^2 10-bands along that axis."""
    vset = set(verts)
    ax_max = 0
    for ax in range(3):
        cnt = 0
        for s in range(7):
            s1 = (s + 1) % 7
            band_cnt = 0
            for v in vset:
                coords = (v // 49, (v % 49) // 7, v % 7)
                if coords[ax] == s or coords[ax] == s1:
                    band_cnt += 1
            if band_cnt == 10:
                cnt += 1
        if cnt > ax_max:
            ax_max = cnt
    return ax_max


def build_cube_nbr() -> List[set]:
    nbrs = []
    for v in range(343):
        a, rem = divmod(v, 49)
        b, c = divmod(rem, 7)
        s = set()
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    s.add(((a + da) % 7) * 49 + ((b + db) % 7) * 7 + ((c + dc) % 7))
        nbrs.append(s)
    return nbrs


CUBE_NBR = build_cube_nbr()


def find_stabilizer_3d(r_o: List[int]) -> List[List[int]]:
    """Find all g in Aut(C_7^3) preserving R_o. Returns permutations on 0..342."""
    r_set = set(r_o)
    pts = [(v // 49, (v % 49) // 7, v % 7) for v in r_o]
    all_pts = [(v // 49, (v % 49) // 7, v % 7) for v in range(343)]
    stab_perms: List[List[int]] = []
    # Since canonicalization puts (0,0,0) in R_o, g^{-1}(0,0,0) = (ax,ay,az) in R_o
    for ax, ay, az in pts:
        for p0, p1, p2 in PERMS6:
            for sm in range(8):
                s0 = 6 if (sm & 1) else 1
                s1 = 6 if (sm & 2) else 1
                s2 = 6 if (sm & 4) else 1
                ok = True
                for x, y, z in pts:
                    d = ((x - ax) % 7, (y - ay) % 7, (z - az) % 7)
                    nx = (s0 * d[p0]) % 7
                    ny = (s1 * d[p1]) % 7
                    nz = (s2 * d[p2]) % 7
                    if (nx * 49 + ny * 7 + nz) not in r_set:
                        ok = False
                        break
                if ok:
                    perm = [0] * 343
                    for vi, (x, y, z) in enumerate(all_pts):
                        d = ((x - ax) % 7, (y - ay) % 7, (z - az) % 7)
                        nx = (s0 * d[p0]) % 7
                        ny = (s1 * d[p1]) % 7
                        nz = (s2 * d[p2]) % 7
                        perm[vi] = nx * 49 + ny * 7 + nz
                    stab_perms.append(perm)
    return stab_perms


def build_stab_blocks(v_act: List[Tuple[int, int]], stab_3d: List[List[int]]) -> Tuple[List[Dict[str, object]], np.ndarray, List[List[int]]]:
    """
    Build orbit-aligned orthogonal basis blocks for G = Stab(R_o) acting on {0} U V_act.
    Returns (blocks, v_to_orb, orb_verts) where vertex index 0 is constant 1,
    and 1..len(v_act) are active vertices (t, v).
    """
    n_act = len(v_act)
    n_mat = 1 + n_act
    v_pos = {tv: 1 + i for i, tv in enumerate(v_act)}
    G_size = len(stab_3d)

    # Action of G on 0..n_mat-1 (0 fixed)
    G_act = np.zeros((G_size, n_mat), dtype=np.int64)
    for gi, p3 in enumerate(stab_3d):
        G_act[gi, 0] = 0
        for i, (t, v) in enumerate(v_act):
            G_act[gi, 1 + i] = v_pos[(t, p3[v])]

    # Partition 1..n_mat-1 into G-orbits (orb 0 is constant vertex 0)
    v_to_orb = np.full(n_mat, -1, dtype=np.int64)
    v_to_orb[0] = 0
    orb_verts: List[List[int]] = [[0]]
    for i in range(1, n_mat):
        if v_to_orb[i] < 0:
            oid = len(orb_verts)
            o_set = sorted(set(int(G_act[gi, i]) for gi in range(G_size)))
            orb_verts.append(o_set)
            for u in o_set:
                v_to_orb[u] = oid

    if G_size == 1:
        blocks = [{"name": "full", "dim": n_mat, "is_triv": True, "orb_Q": {o: np.eye(1) if o == 0 else np.eye(1) for o in range(len(orb_verts))}}]
        # Note: for G_size == 1, we handle fast direct path without block projection!
        return blocks, v_to_orb, orb_verts

    # Identify group structure for G_size in {2, 3, 6}
    # Find cycle types / involutions for S_3 (G_size == 6)
    id_idx = next(gi for gi in range(G_size) if np.all(G_act[gi] == np.arange(n_mat)))
    z6_pows: List[int] = []
    if G_size == 6:
        order2 = [gi for gi in range(G_size) if gi != id_idx and np.all(G_act[gi, G_act[gi]] == np.arange(n_mat))]
        if len(order2) == 3:
            # S_3
            tau_idx = order2[0]
            sgn_G = [-1.0 if gi in order2 else 1.0 for gi in range(G_size)]
            irrep_specs = [("triv", True), ("sgn", False), ("std2d", False)]
        elif len(order2) == 1:
            # Cyclic Z_6: find element of order 6
            order3 = [gi for gi in range(G_size) if gi != id_idx and np.all(G_act[gi, G_act[gi, G_act[gi]]] == np.arange(n_mat))]
            g6 = next(gi for gi in range(G_size) if gi != id_idx and gi not in order2 and gi not in order3)
            # Build powers g6^0..g6^5
            z6_pows = [id_idx]
            cur_perm = np.arange(n_mat)
            for _ in range(5):
                cur_perm = G_act[g6, cur_perm]
                match = next(gi for gi in range(G_size) if np.all(G_act[gi] == cur_perm))
                z6_pows.append(match)
            assert len(set(z6_pows)) == 6
            irrep_specs = [("triv", True), ("z6_alt", False), ("z6_rot1", False), ("z6_rot2", False)]
        else:
            raise ValueError(f"Unexpected order-6 group with {len(order2)} involutions")
    elif G_size == 2:
        irrep_specs = [("triv", True), ("sgn", False)]
    elif G_size == 3:
        irrep_specs = [("triv", True), ("rot2d", False)]
    else:
        raise ValueError(f"Unsupported stab size: {G_size}")

    blocks = []
    for ir_name, is_triv in irrep_specs:
        orb_Q: Dict[int, np.ndarray] = {}
        dim_tot = 0
        if is_triv:
            orb_Q[0] = np.ones((1, 1), dtype=np.float64)
            dim_tot += 1
        for oid in range(1, len(orb_verts)):
            ov = orb_verts[oid]
            k = len(ov)
            pos_loc = {u: idx for idx, u in enumerate(ov)}
            Gmats = []
            for gi in range(G_size):
                M = np.zeros((k, k), dtype=np.float64)
                for j, u in enumerate(ov):
                    M[pos_loc[int(G_act[gi, u])], j] = 1.0
                Gmats.append(M)
            if ir_name == "triv":
                P = sum(Gmats) / G_size
            elif ir_name == "sgn":
                if G_size == 2:
                    other = 1 - id_idx
                    P = 0.5 * (Gmats[id_idx] - Gmats[other])
                else:
                    P = sum(s * M for s, M in zip(sgn_G, Gmats)) / G_size
            elif ir_name == "rot2d":
                P = np.eye(k) - sum(Gmats) / G_size
            elif ir_name == "std2d":
                P_triv = sum(Gmats) / G_size
                P_sgn = sum(s * M for s, M in zip(sgn_G, Gmats)) / G_size
                P_2d = np.eye(k) - P_triv - P_sgn
                P_tau = 0.5 * (np.eye(k) + Gmats[tau_idx])
                P = P_tau @ P_2d @ P_tau
            elif ir_name == "z6_alt":
                P = sum(((-1.0) ** p) * Gmats[z6_pows[p]] for p in range(6)) / 6.0
            elif ir_name == "z6_rot1":
                P = sum(math.cos(math.pi * p / 3.0) * Gmats[z6_pows[p]] for p in range(6)) / 3.0
            elif ir_name == "z6_rot2":
                P = sum(math.cos(2.0 * math.pi * p / 3.0) * Gmats[z6_pows[p]] for p in range(6)) / 3.0
            else:
                raise ValueError(ir_name)
            P = 0.5 * (P + P.T)
            evals, evecs = np.linalg.eigh(P)
            keep = np.where(evals > 1e-8)[0]
            if len(keep) > 0:
                Q_loc = evecs[:, keep]
                orb_Q[oid] = Q_loc
                dim_tot += Q_loc.shape[1]
        blocks.append({"name": ir_name, "dim": dim_tot, "is_triv": is_triv, "orb_Q": orb_Q})

    return blocks, v_to_orb, orb_verts


def solve_anchored_orbit_dual_scs(
    oid: int,
    r_o: List[int],
    s0_bounds: Tuple[int, int],
    eps: float = 1e-6,
    max_iters: int = 10000,
    stab_size: int = 1,
) -> Dict[str, object]:
    """
    Low-memory Dual-to-SCS formulation for |Stab(R_o)| == 1 (1,749 x 1,749 PSD cone).
    Variables are Lagrange multipliers (nu_eq, lam_ineq); SCS dual y_psd is M_1.
    """
    t0 = time.perf_counter()
    r_set = set(r_o)
    v_act: List[Tuple[int, int]] = [(0, v) for v in r_o]
    for t in range(2, 7):
        for v in range(343):
            v_act.append((t, v))
    n_act = len(v_act)  # 1748
    n_mat = 1 + n_act   # 1749
    v_pos = {tv: 1 + i for i, tv in enumerate(v_act)}
    r_nbrs = [r_set & CUBE_NBR[u] for u in range(343)]
    s2 = math.sqrt(2.0)

    def svec_pos(r: int, c: int) -> int:
        if r < c:
            r, c = c, r
        return c * n_mat - (c * (c - 1)) // 2 + (r - c)

    c_rows: List[int] = []
    c_spos: List[int] = []
    c_vals: List[float] = []
    rhs_list: List[float] = []
    is_eq_list: List[bool] = []

    def add_mat_con(pairs_vals: List[Tuple[int, int, float]], rhs_val: float, is_eq: bool) -> None:
        ri = len(rhs_list)
        rhs_list.append(float(rhs_val))
        is_eq_list.append(is_eq)
        for r, c, w in pairs_vals:
            c_rows.append(ri)
            c_spos.append(svec_pos(r, c))
            c_vals.append(w if r == c else w / s2)

    add_mat_con([(0, 0, 1.0)], 1.0, True)
    for i in range(1, n_mat):
        add_mat_con([(0, i, 1.0), (i, i, -1.0)], 0.0, True)
    for i in range(1, n_mat):
        t1, v1 = v_act[i - 1]
        for j in range(i + 1, n_mat):
            t2, v2 = v_act[j - 1]
            dt = (t1 - t2) % 7
            if (
                (dt in (0, 1, 6) and (v2 in CUBE_NBR[v1]))
                or (t1 == 2 and t2 == 6 and bool(r_nbrs[v1] & r_nbrs[v2]))
                or (t1 == 6 and t2 == 2 and bool(r_nbrs[v2] & r_nbrs[v1]))
            ):
                add_mat_con([(i, j, 1.0)], 0.0, True)
            elif t1 == 0 and t2 == 2 and (v1 in r_nbrs[v2]):
                add_mat_con([(i, j, 1.0), (0, j, -1.0)], 0.0, True)
            elif t2 == 0 and t1 == 2 and (v2 in r_nbrs[v1]):
                add_mat_con([(i, j, 1.0), (0, i, -1.0)], 0.0, True)

    b0_idx = [v_pos[(0, v)] for v in r_o]
    if s0_bounds[0] == s0_bounds[1]:
        s0_val = float(s0_bounds[0])
        inv_s0 = 1.0 / s0_val
        add_mat_con([(0, bi, inv_s0) for bi in b0_idx], 1.0, True)
        for w in range(1, n_mat):
            tw, _ = v_act[w - 1]
            if tw not in (0, 2, 6):
                continue
            pv_list = [(bi, w, inv_s0) for bi in b0_idx if bi != w]
            if tw == 0:
                pv_list.append((0, w, inv_s0 - 1.0))
            else:
                pv_list.append((0, w, -1.0))
            add_mat_con(pv_list, 0.0, True)
    else:
        add_mat_con([(0, bi, 1.0) for bi in b0_idx], float(s0_bounds[1]), False)
        add_mat_con([(0, bi, -1.0) for bi in b0_idx], -float(s0_bounds[0]), False)

    for i in range(1, n_mat):
        add_mat_con([(0, i, -1.0)], 0.0, False)
        add_mat_con([(0, i, 1.0)], 1.0, False)

    for bi in b0_idx:
        for w in range(1, n_mat):
            tw, _ = v_act[w - 1]
            if tw not in (0, 2, 6) or w == bi:
                continue
            add_mat_con([(bi, w, -1.0)], 0.0, False)
            add_mat_con([(bi, w, 1.0), (0, w, -1.0)], 0.0, False)
            if tw == 0 and bi < w:
                add_mat_con([(0, bi, 1.0), (0, w, 1.0), (bi, w, -1.0)], 1.0, False)

    for u in range(343):
        nbr_r = sorted(r_nbrs[u])
        if len(nbr_r) < 2:
            continue
        p2u = v_pos[(2, u)]
        p6u = v_pos[(6, u)]
        for i1 in range(len(nbr_r)):
            p1 = v_pos[(0, nbr_r[i1])]
            for i2 in range(i1 + 1, len(nbr_r)):
                p2 = v_pos[(0, nbr_r[i2])]
                add_mat_con([(0, p2u, 1.0), (p1, p2, -1.0)], 0.0, False)
                add_mat_con([(0, p6u, 1.0), (0, p1, 1.0), (0, p2, 1.0), (p1, p2, -1.0)], 1.0, False)

    specs = [
        (0, 4, 0, 1, "clique"), (1, 3, 0, 3, "tube"), (2, 2, 0, 10, "slab"),
        (3, 1, 0, 33, "band"), (3, 0, 1, 33, "slice3"), (2, 0, 2, 10, "c7sq"), (1, 0, 3, 3, "c7"),
    ]
    for n_free, n_pair, n_fixed, rhs, name in specs:
        for free_axes in itertools.combinations(range(4), n_free):
            rem = [ax for ax in range(4) if ax not in free_axes]
            for pair_axes in itertools.combinations(rem, n_pair):
                is_ax0_band = (name == "band" and 0 in pair_axes)
                fixed_axes = [ax for ax in rem if ax not in pair_axes]
                for p_starts in itertools.product(range(7), repeat=n_pair):
                    do_rlt = is_ax0_band and (p_starts[0] != 0)
                    for f_vals in itertools.product(range(7), repeat=n_fixed):
                        axis_sets = [None] * 4
                        for ax in free_axes:
                            axis_sets[ax] = list(range(7))
                        for ax, s in zip(pair_axes, p_starts):
                            axis_sets[ax] = [s, (s + 1) % 7]
                        for ax, f in zip(fixed_axes, f_vals):
                            axis_sets[ax] = [f]
                        act = []
                        n1m = 0
                        for tup in itertools.product(*axis_sets):
                            t, v3 = tup[0], tup[1] * 49 + tup[2] * 7 + tup[3]
                            if t in (0, 1):
                                if v3 in r_set:
                                    p0 = v_pos[(0, v3)]
                                    if t == 0:
                                        act.append((1.0, p0))
                                    else:
                                        n1m += 1
                                        act.append((-1.0, p0))
                            else:
                                act.append((1.0, v_pos[(t, v3)]))
                        if not act and n1m == 0:
                            continue
                        rhs_eff = float(rhs - n1m)
                        add_mat_con([(0, pv, sgn) for sgn, pv in act], rhs_eff, False)
                        if do_rlt:
                            for bi in b0_idx:
                                pv_list = [(bi, pv, sgn) for sgn, pv in act if pv != bi]
                                self_c = sum(sgn for sgn, pv in act if pv == bi)
                                add_mat_con(pv_list + [(0, bi, self_c - rhs_eff)], 0.0, False)
                                r2 = [(0, pv, sgn) for sgn, pv in act] + [(bi, pv, -sgn) for sgn, pv in act if pv != bi] + [(0, bi, rhs_eff - self_c)]
                                add_mat_con(r2, rhs_eff, False)

    n_con = len(rhs_list)
    eq_idx = [i for i, flg in enumerate(is_eq_list) if flg]
    in_idx = [i for i, flg in enumerate(is_eq_list) if not flg]
    perm = np.empty(n_con, dtype=np.int32)
    perm[eq_idx] = np.arange(len(eq_idx), dtype=np.int32)
    perm[in_idx] = len(eq_idx) + np.arange(len(in_idx), dtype=np.int32)
    n_eq = len(eq_idx)
    n_in = len(in_idx)
    c_scs = np.array(rhs_list, dtype=np.float64)[np.array(eq_idx + in_idx, dtype=np.int32)]

    svec_dim = n_mat * (n_mat + 1) // 2
    rows_arr = np.concatenate([np.arange(n_in, dtype=np.int32), n_in + np.array(c_spos, dtype=np.int32)])
    cols_arr = np.concatenate([n_eq + np.arange(n_in, dtype=np.int32), perm[np.array(c_rows, dtype=np.int32)]])
    vals_arr = np.concatenate([np.full(n_in, -1.0, dtype=np.float64), -np.array(c_vals, dtype=np.float64)])
    del c_rows, c_spos, c_vals, rhs_list, is_eq_list, eq_idx, in_idx, perm
    gc.collect()

    A_scs = sp.csc_matrix((vals_arr, (rows_arr, cols_arr)), shape=(n_in + svec_dim, n_con))
    del rows_arr, cols_arr, vals_arr
    b_scs = np.zeros(n_in + svec_dim, dtype=np.float64)
    for w in range(1 + 33, n_mat):
        b_scs[n_in + svec_pos(0, w)] = -1.0 / s2
    gc.collect()

    t_asm = time.perf_counter() - t0
    t1 = time.perf_counter()
    sol = scs.solve(
        {"A": A_scs, "b": b_scs, "c": c_scs},
        {"l": n_in, "s": [n_mat]},
        eps_abs=eps,
        eps_rel=eps,
        max_iters=max_iters,
        linear_solver=scs.LinearSolver.CPU_INDIRECT,
        acceleration_lookback=5,
        verbose=False,
    )
    t_solve = time.perf_counter() - t1

    x_sol = np.array(sol["x"], dtype=np.float64)
    y_dual = np.array(sol["y"], dtype=np.float64)
    s_slack = np.array(sol["s"], dtype=np.float64)

    # In Dual-to-SCS: primal M_1 is y_dual[n_in:], dual (nu, lam) is x_sol, dual PSD Z is s_slack[n_in:]
    dual_obj_raw = 33.0 + float(c_scs @ x_sol)
    primal_obj = 33.0 - float(b_scs @ y_dual)
    # Stationarity of primal M_1: (-A_psd^T svec(M_1) - c_scs) -> eq residual & ineq slack
    res_dual_of_scs = A_scs.T @ y_dual + c_scs
    primal_res_linf = float(max(
        np.max(np.abs(res_dual_of_scs[:n_eq])),
        np.max(np.maximum(0.0, res_dual_of_scs[n_eq:])),
    ))
    stat_linf = float(np.max(np.abs(A_scs @ x_sol + s_slack - b_scs)))

    # Reconstruct M_1 and Z and compute eigenvalues + rigorous shifted dual upper bound
    Mp = np.zeros((n_mat, n_mat), dtype=np.float64)
    mp_vec = y_dual[n_in:]
    for col_c in range(n_mat):
        start = col_c * n_mat - (col_c * (col_c - 1)) // 2
        seg = mp_vec[start:start + (n_mat - col_c)]
        Mp[col_c, col_c] = seg[0]
        if n_mat - col_c > 1:
            Mp[col_c + 1:, col_c] = Mp[col_c, col_c + 1:] = seg[1:] / s2
    min_primal_eig = float(np.min(np.linalg.eigvalsh(Mp)))
    del Mp, y_dual, s_slack
    gc.collect()

    # Clamp lam >= 0 and reconstruct exact Z = b_psd - A_psd @ x_clamped
    x_clamped = x_sol.copy()
    x_clamped[n_eq:] = np.maximum(0.0, x_clamped[n_eq:])
    z_vec = b_scs[n_in:] - A_scs[n_in:, :] @ x_clamped
    Zd = np.zeros((n_mat, n_mat), dtype=np.float64)
    for col_c in range(n_mat):
        start = col_c * n_mat - (col_c * (col_c - 1)) // 2
        seg = z_vec[start:start + (n_mat - col_c)]
        Zd[col_c, col_c] = seg[0]
        if n_mat - col_c > 1:
            Zd[col_c + 1:, col_c] = Zd[col_c, col_c + 1:] = seg[1:] / s2
    min_dual_eig = float(np.min(np.linalg.eigvalsh(Zd)))
    eps_z = max(0.0, -min_dual_eig)
    # Shifting Z -> Z + eps_z * I adds eps_z * (1 + sum_i x_i) <= 1749 * eps_z to dual bound
    rigorous_dual_ub = 33.0 + float(c_scs @ x_clamped) + float(n_mat) * eps_z

    return {
        "orbit_id": oid,
        "stab_size": stab_size,
        "formulation": "dual_to_scs",
        "s0_bounds": list(s0_bounds),
        "n_vars": n_con,
        "n_eq": n_eq,
        "n_ineq": n_in,
        "s_dims": [n_mat],
        "A_nnz": int(A_scs.nnz),
        "use_indirect": True,
        "status": str(sol["info"]["status"]),
        "iters": int(sol["info"]["iter"]),
        "primal_obj": primal_obj,
        "dual_obj_raw": dual_obj_raw,
        "rigorous_dual_ub": rigorous_dual_ub,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "stat_linf": stat_linf,
        "primal_res_linf": primal_res_linf,
        "asm_time_s": t_asm,
        "solve_time_s": t_solve,
        "vm_hwm_kib": vm_hwm_kib(),
    }


def solve_anchored_orbit(
    oid: int,
    r_o: List[int],
    s0_bounds: Tuple[int, int],
    eps: float = 1e-6,
    max_iters: int = 10000,
) -> Dict[str, object]:
    stab_3d = find_stabilizer_3d(r_o)
    if len(stab_3d) < 6:
        return solve_anchored_orbit_dual_scs(oid, r_o, s0_bounds, eps=eps, max_iters=max_iters, stab_size=len(stab_3d))
    t0 = time.perf_counter()
    r_set = set(r_o)
    # Active vertices: (0, v) for v in R_o, then (t, v) for t in 2..6, v in 0..342
    v_act: List[Tuple[int, int]] = [(0, v) for v in r_o]
    for t in range(2, 7):
        for v in range(343):
            v_act.append((t, v))
    n_act = len(v_act)  # 1748
    n_mat = 1 + n_act   # 1749
    v_pos = {tv: 1 + i for i, tv in enumerate(v_act)}

    stab_3d = find_stabilizer_3d(r_o)
    G_size = len(stab_3d)
    blocks, v_to_orb, orb_verts = build_stab_blocks(v_act, stab_3d)

    # Precompute forbidden zero entries (edges in C7^4 + slice-2/6 propagation zeros!)
    # 1) Edges in C7^4: t1-t2 in {0,1,6} and v1 in CUBE_NBR[v2]
    # 2) Slice-2/6 conflict across B_0: (2, u) and (6, u') cannot both be in S if R_o & N[u] & N[u'] != empty
    r_nbrs = [r_set & CUBE_NBR[u] for u in range(343)]
    # Precompute map (0, v) <-> (2, u) forced equality Y_{(0,v), (2,u)} = x_{(2,u)} when v in r_nbrs[u]

    # Action of G on 0..n_mat-1
    G_act = np.zeros((G_size, n_mat), dtype=np.int64)
    for gi, p3 in enumerate(stab_3d):
        G_act[gi, 0] = 0
        for i, (t, v) in enumerate(v_act):
            G_act[gi, 1 + i] = v_pos[(t, p3[v])]

    # Classify every entry (r, c) with 0 <= r <= c < n_mat
    # Under G_size > 1, entries belong to G-orbits of unordered pairs {r, c}
    # Categories:
    #   - (0, 0): constant 1.0
    #   - (0, i) and (i, i): x_orb(v_to_orb[i])
    #   - ((0, v), (2, u)) with v in r_nbrs[u]: x_orb(v_to_orb[(2, u)])
    #   - edge in C7^4 or slice-2/6 conflict: 0.0
    #   - remaining free G-pair-orbits: y_var
    def is_edge_4d(i: int, j: int) -> bool:
        if i == 0 or j == 0 or i == j:
            return False
        t1, v1 = v_act[i - 1]
        t2, v2 = v_act[j - 1]
        dt = (t1 - t2) % 7
        if dt in (0, 1, 6) and (v2 in CUBE_NBR[v1]):
            return True
        if (t1 == 2 and t2 == 6) and bool(r_nbrs[v1] & r_nbrs[v2]):
            return True
        if (t1 == 6 and t2 == 2) and bool(r_nbrs[v2] & r_nbrs[v1]):
            return True
        return False

    # Build vertex orbit variables x_var: orb_id 1..n_x -> var index 0..n_x-1
    n_orbs = len(orb_verts)
    n_x = n_orbs - 1
    # Canonical pair key -> var index
    pair_var_map: Dict[Tuple[int, int], int] = {}
    # Store for each (orb_a, orb_b) with orb_a <= orb_b the variable id matrix of shape (|Oa|, |Ob|)
    # Wait: even faster if G_size == 1 vs G_size > 1!
    n_vars_cur = n_x

    # Map every (i, j) in 1..n_mat-1 x 1..n_mat-1 -> var_id (-1 if zero)
    # To save memory for G_size==1, build directly as CSR/COO!
    # For G_size >= 1, first map canonical representative pair (i0, j) for each orb_i representative i0!
    pair_to_var = np.full((n_mat, n_mat), -1, dtype=np.int32)
    pair_to_var[0, 0] = -2  # constant 1.0
    for i in range(1, n_mat):
        xv = int(v_to_orb[i]) - 1
        pair_to_var[0, i] = pair_to_var[i, 0] = pair_to_var[i, i] = xv

    # Process off-diagonal pairs (1 <= i < j < n_mat)
    for oid_a in range(1, n_orbs):
        i0 = orb_verts[oid_a][0]
        ti, vi = v_act[i0 - 1]
        for j in range(1, n_mat):
            if pair_to_var[i0, j] != -1:
                continue
            if is_edge_4d(i0, j):
                continue
            tj, vj = v_act[j - 1]
            # Check B0-RLT forced equality: (0, v) with (2, u) where v in r_nbrs[u]
            if ti == 0 and tj == 2 and (vi in r_nbrs[vj]):
                vid = int(v_to_orb[j]) - 1
            elif tj == 0 and ti == 2 and (vj in r_nbrs[vi]):
                vid = int(v_to_orb[i0]) - 1
            else:
                # Assign new G-orbit pair variable across all G-images of (i0, j)
                vid = n_vars_cur
                n_vars_cur += 1
            for gi in range(G_size):
                ai = int(G_act[gi, i0])
                aj = int(G_act[gi, j])
                pair_to_var[ai, aj] = pair_to_var[aj, ai] = vid

    n_vars = n_vars_cur

    # Helper to look up linear expr of Y[i, j] or Y[(1,v), w]
    # Note: for (0, v) in B_0, v_pos[(0, v)] is 1..33
    b0_idx = [v_pos[(0, v)] for v in r_o]

    # Build objective vector c_obj (to MAXIMIZE 33 + sum_{t=2..6} x_{(t,u)})
    # Since x_{(0,v)} + x_{(1,v)} = 1, sum_{v in R_o} (x_{(0,v)} + x_{(1,v)}) = 33 identically!
    orb_sizes = np.array([len(ov) for ov in orb_verts], dtype=np.float64)
    c_max = np.zeros(n_vars, dtype=np.float64)
    for oid_a in range(1, n_orbs):
        rep = orb_verts[oid_a][0]
        t_rep, _ = v_act[rep - 1]
        if t_rep >= 2:
            c_max[oid_a - 1] = orb_sizes[oid_a]
    # SCS minimizes c^T x, so c_scs = -c_max, and final obj = 33.0 - c_scs @ x

    # Build linear equality and inequality constraints:
    # Equality constraints: A_eq x = b_eq (in SCS: A_eq x + s_eq = b_eq, s_eq == 0)
    eq_rows: List[Tuple[float, Dict[int, float]]] = []
    ineq_rows: List[Tuple[float, Dict[int, float]]] = []
    seen_ineq = set()

    def add_ineq(rhs: float, cdict: Dict[int, float]) -> None:
        items = tuple((k, round(v, 11)) for k, v in sorted(cdict.items()) if abs(v) > 1e-12)
        if not items:
            return
        key = (round(rhs, 11), items)
        if key not in seen_ineq:
            seen_ineq.add(key)
            ineq_rows.append((float(rhs), {k: float(v) for k, v in items}))

    # 1. s0 bounds
    s0_dict: Dict[int, float] = {}
    for bi in b0_idx:
        xv = int(v_to_orb[bi]) - 1
        s0_dict[xv] = s0_dict.get(xv, 0.0) + 1.0
    if s0_bounds[0] == s0_bounds[1]:
        s0_val = float(s0_bounds[0])
        # Scale by 1/s0_val so matrix entries stay O(1) for good CG conditioning
        inv_s0 = 1.0 / s0_val
        eq_rows.append((1.0, {k: v * inv_s0 for k, v in s0_dict.items()}))
        # Exact s0_val-RLT equations: (1/s0_val) * sum_{v in R_o} Y_{(0,v), w} = x_w
        # for w in B_0, slice 2, and slice 6 (directly coupled to B_0)
        for oid_w in range(1, n_orbs):
            w = orb_verts[oid_w][0]
            tw, _ = v_act[w - 1]
            if tw not in (0, 2, 6):
                continue
            dc = {oid_w - 1: -1.0}
            for bi in b0_idx:
                pv = int(pair_to_var[bi, w])
                if pv >= 0:
                    dc[pv] = dc.get(pv, 0.0) + inv_s0
            nz = {k: v for k, v in dc.items() if abs(v) > 1e-12}
            if nz:
                eq_rows.append((0.0, nz))
    else:
        add_ineq(float(s0_bounds[1]), s0_dict)
        add_ineq(-float(s0_bounds[0]), {k: -v for k, v in s0_dict.items()})

    # 2. Variable bounds and B_0 N_+ inequalities:
    # 0 <= x_w <= 1
    for xv in range(n_x):
        add_ineq(0.0, {xv: -1.0})
        add_ineq(1.0, {xv: 1.0})
    # For each B_0 orbit rep bi and each w in 1..n_mat-1: 0 <= Y_{(0,v), w} <= x_w
    # For G_size == 1, enforce on B_0 + slices 2, 6 (coupled to B_0) to keep RSS <= 2 GiB
    b0_orbs = sorted(set(int(v_to_orb[bi]) for bi in b0_idx))
    for oid_b in b0_orbs:
        bi = orb_verts[oid_b][0]
        for w in range(1, n_mat):
            if G_size == 1:
                tw, _ = v_act[w - 1]
                if tw not in (0, 2, 6):
                    continue
            pv = int(pair_to_var[bi, w])
            if pv < 0:
                continue
            xw = int(v_to_orb[w]) - 1
            if pv != xw:
                add_ineq(0.0, {pv: -1.0})
                add_ineq(0.0, {pv: 1.0, xw: -1.0})
            if w in b0_idx:
                xb = oid_b - 1
                dc = {xb: 1.0}
                dc[xw] = dc.get(xw, 0.0) + 1.0
                dc[pv] = dc.get(pv, 0.0) - 1.0
                add_ineq(1.0, dc)

    # 3. Slice-2 and Slice-6 3-set cuts:
    # x_{(2, u)} <= Y_{(0, v1), (0, v2)} and x_{(6, u)} <= 1 - x_{(0, v1)} - x_{(0, v2)} + Y_{(0, v1), (0, v2)}
    for u in range(343):
        nbr_r = sorted(r_nbrs[u])
        if len(nbr_r) < 2:
            continue
        x2_var = int(v_to_orb[v_pos[(2, u)]]) - 1
        x6_var = int(v_to_orb[v_pos[(6, u)]]) - 1
        for i1 in range(len(nbr_r)):
            p1 = v_pos[(0, nbr_r[i1])]
            x1_var = int(v_to_orb[p1]) - 1
            for i2 in range(i1 + 1, len(nbr_r)):
                p2 = v_pos[(0, nbr_r[i2])]
                x2_b_var = int(v_to_orb[p2]) - 1
                y12 = int(pair_to_var[p1, p2])
                if y12 >= 0:
                    # x_{(2, u)} - Y_{p1, p2} <= 0
                    add_ineq(0.0, {x2_var: 1.0, y12: -1.0})
                    # x_{(6, u)} + x_{p1} + x_{p2} - Y_{p1, p2} <= 1
                    dc6: Dict[int, float] = {x6_var: 1.0}
                    dc6[x1_var] = dc6.get(x1_var, 0.0) + 1.0
                    dc6[x2_b_var] = dc6.get(x2_b_var, 0.0) + 1.0
                    dc6[y12] = dc6.get(y12, 0.0) - 1.0
                    add_ineq(1.0, dc6)

    # 4. All 4,095 geometric cuts + 1,694 slice3/c7sq/c7 cuts (substituted with x_{(1,v)} = 1 - x_{(0,v)})
    # Plus B_0-RLT lifts for bands (28), slice3 (28), slabs (294)!
    def idx4_to_active(t: int, v3: int) -> Tuple[int, int]:
        """Return (type, idx): (0, 0) if inactive 0; (1, x_pos) if active; (2, b0_pos) if (1, v in R_o)."""
        if t in (0, 1):
            if v3 not in r_set:
                return (0, 0)
            if t == 0:
                return (1, v_pos[(0, v3)])
            return (2, v_pos[(0, v3)])  # 1 - x_{(0, v3)}
        return (1, v_pos[(t, v3)])

    specs = [
        (0, 4, 0, 1, "clique"),
        (1, 3, 0, 3, "tube"),
        (2, 2, 0, 10, "slab"),
        (3, 1, 0, 33, "band"),
        (3, 0, 1, 33, "slice3"),
        (2, 0, 2, 10, "c7sq"),
        (1, 0, 3, 3, "c7"),
    ]
    b0_reps = [orb_verts[oid_b][0] for oid_b in b0_orbs]

    for n_free, n_pair, n_fixed, rhs, name in specs:
        do_b0_rlt = (name == "band") or (G_size > 1 and name == "slice3")
        for free_axes in itertools.combinations(range(4), n_free):
            rem = [ax for ax in range(4) if ax not in free_axes]
            for pair_axes in itertools.combinations(rem, n_pair):
                fixed_axes = [ax for ax in rem if ax not in pair_axes]
                for p_starts in itertools.product(range(7), repeat=n_pair):
                    for f_vals in itertools.product(range(7), repeat=n_fixed):
                        axis_sets = [None] * 4
                        for ax in free_axes:
                            axis_sets[ax] = list(range(7))
                        for ax, s in zip(pair_axes, p_starts):
                            axis_sets[ax] = [s, (s + 1) % 7]
                        for ax, f in zip(fixed_axes, f_vals):
                            axis_sets[ax] = [f]
                        act_items = []
                        n_one_minus = 0
                        for tup in itertools.product(*axis_sets):
                            t = tup[0]
                            v3 = tup[1] * 49 + tup[2] * 7 + tup[3]
                            tp, pos_v = idx4_to_active(t, v3)
                            if tp == 1:
                                act_items.append((1.0, pos_v))
                            elif tp == 2:
                                n_one_minus += 1
                                act_items.append((-1.0, pos_v))
                        if not act_items and n_one_minus == 0:
                            continue
                        rhs_eff = float(rhs - n_one_minus)
                        # Linear cut
                        lin_d: Dict[int, float] = {}
                        for sgn, pos_v in act_items:
                            xv = int(v_to_orb[pos_v]) - 1
                            lin_d[xv] = lin_d.get(xv, 0.0) + sgn
                        add_ineq(rhs_eff, lin_d)

                        if do_b0_rlt:
                            for bi in b0_reps:
                                xb = int(v_to_orb[bi]) - 1
                                # x_{(0, v)} * (rhs_eff - sum sgn * x_pos) >= 0
                                r1: Dict[int, float] = {xb: -rhs_eff}
                                # (1 - x_{(0, v)}) * (rhs_eff - sum sgn * x_pos) >= 0
                                r2: Dict[int, float] = dict(lin_d)
                                r2[xb] = r2.get(xb, 0.0) + rhs_eff
                                for sgn, pos_v in act_items:
                                    pv = int(pair_to_var[bi, pos_v])
                                    if pv >= 0:
                                        r1[pv] = r1.get(pv, 0.0) + sgn
                                        r2[pv] = r2.get(pv, 0.0) - sgn
                                add_ineq(0.0, r1)
                                add_ineq(rhs_eff, r2)

    # Free large pair_to_var? Keep until PSD blocks are built!
    # Assemble SCS matrices: A x + s = b, s in {0}^{n_eq} x R_+^{n_ineq} x S_+^{dims}
    rows_A: List[np.ndarray] = []
    cols_A: List[np.ndarray] = []
    vals_A: List[np.ndarray] = []
    b_parts: List[np.ndarray] = []
    row_off = 0

    # Eq rows
    n_eq = len(eq_rows)
    if n_eq > 0:
        er, ec, ev = [], [], []
        b_eq = np.empty(n_eq, dtype=np.float64)
        for ri, (rhs_v, cdict) in enumerate(eq_rows):
            b_eq[ri] = rhs_v
            for k, v in cdict.items():
                er.append(row_off + ri)
                ec.append(k)
                ev.append(v)
        rows_A.append(np.array(er, dtype=np.int32))
        cols_A.append(np.array(ec, dtype=np.int32))
        vals_A.append(np.array(ev, dtype=np.float64))
        b_parts.append(b_eq)
        row_off += n_eq
    eq_rows.clear()

    # Ineq rows: rhs - a^T x >= 0 => a^T x + s = rhs
    n_ineq = len(ineq_rows)
    if n_ineq > 0:
        ir, ic, iv = [], [], []
        b_in = np.empty(n_ineq, dtype=np.float64)
        for ri, (rhs_v, cdict) in enumerate(ineq_rows):
            b_in[ri] = rhs_v
            for k, v in cdict.items():
                ir.append(row_off + ri)
                ic.append(k)
                iv.append(v)
        rows_A.append(np.array(ir, dtype=np.int32))
        cols_A.append(np.array(ic, dtype=np.int32))
        vals_A.append(np.array(iv, dtype=np.float64))
        b_parts.append(b_in)
        row_off += n_ineq
    ineq_rows.clear()
    seen_ineq.clear()
    gc.collect()

    # PSD cones in SCS convention: LOWER-triangular column-major with sqrt(2) on r > c!
    # Wait: let's double check SCS lower-triangular column-major:
    # For 0 <= c <= r < dim: pos(r, c) = c * dim - c*(c-1)//2 + (r - c)
    # Wait: verify! c=0: r=0..dim-1 -> 0..dim-1. c=1: r=1..dim-1 -> dim .. 2*dim-2.
    # Yes: for sym matrix M = C + sum_k x_k M_k >> 0, we put A_psd x + s_psd = b_psd where
    # b_psd = svec(C), A_psd x = -svec(sum_k x_k M_k), so s_psd = svec(M) in S_+.
    s2 = math.sqrt(2.0)
    s_dims: List[int] = []
    if G_size == 1:
        # Direct fast upper/lower svec assembly on 1749 x 1749 without block matrices!
        dim = n_mat
        s_dims.append(dim)
        svec_dim = dim * (dim + 1) // 2
        b_psd = np.zeros(svec_dim, dtype=np.float64)
        b_psd[0] = 1.0  # (0, 0) = 1.0
        # Build COO for (c <= r)
        # Note: loop over columns c=0..dim-1, vectorized per column!
        pr_list, pc_list, pv_list = [], [], []
        for c in range(dim):
            col_vars = pair_to_var[c:, c]
            valid = np.where(col_vars >= 0)[0]
            if len(valid) == 0:
                continue
            rs = c + valid
            pos = c * dim - (c * (c - 1)) // 2 + valid
            scales = np.where(rs == c, -1.0, -s2)
            pr_list.append((row_off + pos).astype(np.int32))
            pc_list.append(col_vars[valid].astype(np.int32))
            pv_list.append(scales)
        rows_A.append(np.concatenate(pr_list))
        cols_A.append(np.concatenate(pc_list))
        vals_A.append(np.concatenate(pv_list))
        b_parts.append(b_psd)
        row_off += svec_dim
    else:
        # Stab(R_o) block projection: each block b has orb_Q[oid]
        # Precompute mapping from orb_id -> column indices inside block b
        for blk in blocks:
            dim = int(blk["dim"])
            if dim == 0:
                continue
            s_dims.append(dim)
            svec_dim = dim * (dim + 1) // 2
            b_psd = np.zeros(svec_dim, dtype=np.float64)
            is_triv = bool(blk["is_triv"])
            orb_Q: Dict[int, np.ndarray] = blk["orb_Q"]  # type: ignore
            cids = sorted(orb_Q.keys())
            col_offsets: Dict[int, int] = {}
            cur = 0
            for cid in cids:
                col_offsets[cid] = cur
                cur += orb_Q[cid].shape[1]
            if is_triv:
                b_psd[0] = 1.0  # (0, 0) = 1.0

            # Accumulate (var_id, r, c, val) for r >= c in this block
            # For each pair of orbits (cid_a <= cid_b), project pair_to_var[va, vb] via Qa^T (.) Qb!
            # Remember: M_b = sum_k x_k (Q_b^T E_k Q_b).
            # Since pair_to_var is G-invariant, for each unique vid in sub-block (va, vb):
            # if cid_a == cid_b: (Q_a^T S_vid Q_a) contributes once to diagonal block;
            # if cid_a < cid_b: (Q_a^T S_vid Q_b) contributes to (rows_b, cols_a) AND transpose to (rows_a, cols_b)!
            # Actually, we want lower-triangle entries (r >= c), which correspond to cid_b <= cid_a!
            # Wait: let's collect into a dict (r, c, vid) or sparse arrays for r >= c:
            br_list, bc_list, bv_list = [], [], []
            for cid_a in cids:
                va = np.array(orb_verts[cid_a], dtype=np.int64)
                Qa = orb_Q[cid_a]
                off_a = col_offsets[cid_a]
                for cid_b in cids:
                    if cid_b > cid_a:
                        continue  # guarantees off_b <= off_a -> lower triangle when cid_b < cid_a!
                    vb = np.array(orb_verts[cid_b], dtype=np.int64)
                    Qb = orb_Q[cid_b]
                    off_b = col_offsets[cid_b]
                    pmat = pair_to_var[np.ix_(va, vb)]
                    rr, cc = np.where(pmat >= 0)
                    if len(rr) == 0:
                        continue
                    vids = pmat[rr, cc]
                    # Unique vids in this orbit-pair block
                    # Often there are many vids if |Oa|=6, |Ob|=6 (up to 6 or 12 vids)!
                    # Sort by vid to group efficiently!
                    order = np.argsort(vids)
                    vids_s = vids[order]
                    rr_s = rr[order]
                    cc_s = cc[order]
                    splits = np.flatnonzero(np.diff(vids_s)) + 1
                    starts = np.concatenate(([0], splits))
                    ends = np.concatenate((splits, [len(vids_s)]))
                    for st, en in zip(starts, ends):
                        vid = int(vids_s[st])
                        sub_r = rr_s[st:en]
                        sub_c = cc_s[st:en]
                        # Compute Qa[sub_r].T @ Qb[sub_c] -> shape (ka, kb)
                        blk_val = Qa[sub_r].T @ Qb[sub_c]
                        if cid_a == cid_b:
                            # Lower triangle within diagonal sub-block
                            for ia in range(Qa.shape[1]):
                                for ib in range(ia + 1):
                                    val = float(blk_val[ia, ib])
                                    if abs(val) > 1e-12:
                                        r_glob = off_a + ia
                                        c_glob = off_b + ib
                                        pos = c_glob * dim - (c_glob * (c_glob - 1)) // 2 + (r_glob - c_glob)
                                        br_list.append(row_off + pos)
                                        bc_list.append(vid)
                                        bv_list.append(-val * (1.0 if r_glob == c_glob else s2))
                        else:
                            # Strictly lower block (off_a > off_b, so r_glob > c_glob always!)
                            for ia in range(Qa.shape[1]):
                                for ib in range(Qb.shape[1]):
                                    val = float(blk_val[ia, ib])
                                    if abs(val) > 1e-12:
                                        r_glob = off_a + ia
                                        c_glob = off_b + ib
                                        pos = c_glob * dim - (c_glob * (c_glob - 1)) // 2 + (r_glob - c_glob)
                                        br_list.append(row_off + pos)
                                        bc_list.append(vid)
                                        bv_list.append(-val * s2)
            rows_A.append(np.array(br_list, dtype=np.int32))
            cols_A.append(np.array(bc_list, dtype=np.int32))
            vals_A.append(np.array(bv_list, dtype=np.float64))
            b_parts.append(b_psd)
            row_off += svec_dim

    del pair_to_var
    A_scs = sp.csc_matrix(
        (np.concatenate(vals_A), (np.concatenate(rows_A), np.concatenate(cols_A))),
        shape=(row_off, n_vars),
    )
    del rows_A, cols_A, vals_A
    b_scs = np.concatenate(b_parts)
    del b_parts
    c_scs = -c_max
    gc.collect()

    t_asm = time.perf_counter() - t0
    t1 = time.perf_counter()

    # Solve with SCS (CPU_INDIRECT + acceleration_lookback=3 keeps peak RSS <= 2 GiB)
    use_indirect = True
    sol = scs.solve(
        {"A": A_scs, "b": b_scs, "c": c_scs},
        {"z": n_eq, "l": n_ineq, "s": s_dims},
        eps_abs=eps,
        eps_rel=eps,
        max_iters=max_iters,
        linear_solver=scs.LinearSolver.CPU_INDIRECT,
        acceleration_lookback=3,
        verbose=False,
    )
    t_solve = time.perf_counter() - t1

    x_sol = np.array(sol["x"], dtype=np.float64)
    y_dual = np.array(sol["y"], dtype=np.float64)
    s_slack = np.array(sol["s"], dtype=np.float64)
    primal_obj = 33.0 + float(c_max @ x_sol)
    dual_obj_raw = 33.0 + float(b_scs @ y_dual)

    # Rigorous residual & eigenvalue-shifted dual upper bound check
    # Stationarity: res_stat = A^T y_dual + c_scs
    res_stat = A_scs.T @ y_dual + c_scs
    stat_linf = float(np.max(np.abs(res_stat)))
    # Primal eq/ineq residual: A x + s - b
    primal_res = A_scs @ x_sol + s_slack - b_scs
    primal_res_linf = float(np.max(np.abs(primal_res)))
    del primal_res, x_sol

    # Check eigenvalues of primal PSD blocks and dual PSD blocks (shifted!)
    p_pos = n_eq + n_ineq
    min_primal_eig = float("inf")
    min_dual_eig = float("inf")
    for dim in s_dims:
        svec_dim = dim * (dim + 1) // 2
        sp_vec = s_slack[p_pos:p_pos + svec_dim]
        yd_vec = y_dual[p_pos:p_pos + svec_dim]
        p_pos += svec_dim
        Mp = np.zeros((dim, dim), dtype=np.float64)
        Zd = np.zeros((dim, dim), dtype=np.float64)
        for col_c in range(dim):
            start = col_c * dim - (col_c * (col_c - 1)) // 2
            seg_p = sp_vec[start:start + (dim - col_c)]
            seg_z = yd_vec[start:start + (dim - col_c)]
            Mp[col_c, col_c] = seg_p[0]
            Zd[col_c, col_c] = seg_z[0]
            if dim - col_c > 1:
                Mp[col_c + 1:, col_c] = Mp[col_c, col_c + 1:] = seg_p[1:] / s2
                Zd[col_c + 1:, col_c] = Zd[col_c, col_c + 1:] = seg_z[1:] / s2
        min_primal_eig = min(min_primal_eig, float(np.min(np.linalg.eigvalsh(Mp))))
        min_dual_eig = min(min_dual_eig, float(np.min(np.linalg.eigvalsh(Zd))))
    del s_slack, Mp, Zd
    gc.collect()

    # Recompute rigorous dual UB with shifted Zd and clamped y_ineq >= 0:
    y_shifted = y_dual
    if n_ineq > 0:
        y_shifted[n_eq:n_eq + n_ineq] = np.maximum(0.0, y_shifted[n_eq:n_eq + n_ineq])

    # For G_size == 1, absorb off-diagonal stationarity residual on vid >= n_x directly into Z_1
    if G_size == 1:
        p_pos_0 = n_eq + n_ineq
        g_lin = A_scs[:p_pos_0, :].T @ y_shifted[:p_pos_0] + c_scs
        # In CSC format, each col j in n_x..n_vars-1 has its unique PSD entry as the LAST entry of column j
        last_idx = A_scs.indptr[n_x + 1:] - 1
        psd_rows = A_scs.indices[last_idx]
        valid_mask = psd_rows >= p_pos_0
        y_shifted[psd_rows[valid_mask]] = g_lin[n_x:][valid_mask] / s2

    p_pos = n_eq + n_ineq
    for dim in s_dims:
        svec_dim = dim * (dim + 1) // 2
        yd_vec = y_shifted[p_pos:p_pos + svec_dim]
        Zd = np.zeros((dim, dim), dtype=np.float64)
        for col_c in range(dim):
            start = col_c * dim - (col_c * (col_c - 1)) // 2
            seg_z = yd_vec[start:start + (dim - col_c)]
            Zd[col_c, col_c] = seg_z[0]
            if dim - col_c > 1:
                Zd[col_c + 1:, col_c] = Zd[col_c, col_c + 1:] = seg_z[1:] / s2
        min_z = float(np.min(np.linalg.eigvalsh(Zd)))
        eps_b = max(0.0, -min_z)
        if eps_b > 0.0:
            for col_c in range(dim):
                start = col_c * dim - (col_c * (col_c - 1)) // 2
                y_shifted[p_pos + start] += eps_b
        p_pos += svec_dim
    res_shifted = A_scs.T @ y_shifted + c_scs
    # Since every moment x_k in [0, 1] for any independent set:
    rigorous_dual_ub = 33.0 + float(b_scs @ y_shifted) + float(np.sum(np.maximum(0.0, -res_shifted)))

    return {
        "orbit_id": oid,
        "stab_size": G_size,
        "s0_bounds": list(s0_bounds),
        "n_vars": n_vars,
        "n_eq": n_eq,
        "n_ineq": n_ineq,
        "s_dims": s_dims,
        "A_nnz": int(A_scs.nnz),
        "use_indirect": use_indirect,
        "status": str(sol["info"]["status"]),
        "iters": int(sol["info"]["iter"]),
        "primal_obj": primal_obj,
        "dual_obj_raw": dual_obj_raw,
        "rigorous_dual_ub": rigorous_dual_ub,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "stat_linf": stat_linf,
        "primal_res_linf": primal_res_linf,
        "asm_time_s": t_asm,
        "solve_time_s": t_solve,
        "vm_hwm_kib": vm_hwm_kib(),
    }


def main() -> None:
    t_start = time.perf_counter()
    os.makedirs(SCRATCH_DIR, exist_ok=True)
    orbits = load_orbits(ORBITS_PATH)
    orb_by_id = {oid: (stab, verts) for oid, stab, verts in orbits}

    # Find first 5-ten-band orbit (excluding already selected ids)
    target_ids = [467, 206, 542, 577, 781, 0]
    five_tb_id = None
    for oid, stab, verts in orbits:
        if oid in target_ids:
            continue
        if count_ten_bands_3d(verts) == 5:
            five_tb_id = oid
            break
    if five_tb_id is None:
        for oid, stab, verts in orbits:
            if count_ten_bands_3d(verts) == 5:
                five_tb_id = oid
                break
    assert five_tb_id is not None, "No 5-ten-band orbit found!"
    if five_tb_id not in target_ids:
        target_ids.append(five_tb_id)

    results: Dict[str, object] = {
        "script": "search/upper/u1_anchored_sdp.py",
        "solver": "SCS",
        "eps": 1e-6,
        "max_iters": 10000,
        "five_ten_band_orbit": five_tb_id,
        "runs": [],
    }

    for oid in target_ids:
        stab, verts = orb_by_id[oid]
        tb_cnt = count_ten_bands_3d(verts)
        for s0_bounds in ((14, 16), (16, 16)):
            res = solve_anchored_orbit(oid, verts, s0_bounds, eps=1e-6, max_iters=10000)
            res["ten_bands"] = tb_cnt
            results["runs"].append(res)
            results["vm_hwm_kib"] = vm_hwm_kib()
            results["peak_rss_kib"] = peak_rss_kib()
            with open(OUT_JSON, "w", encoding="utf-8") as fh:
                json.dump(results, fh, indent=2)
            print(
                f"orbit #{oid:3d} (|Stab|={stab}, 10b={tb_cnt}, s0={s0_bounds}): "
                f"primal={res['primal_obj']:.6f}, dual_raw={res['dual_obj_raw']:.6f}, "
                f"rigorous_ub={res['rigorous_dual_ub']:.6f}, status={res['status']} "
                f"({res['iters']} iters, {res['solve_time_s']:.1f}s, VmHWM={res['vm_hwm_kib']} KiB)",
                flush=True,
            )

    results["vm_hwm_kib"] = vm_hwm_kib()
    results["peak_rss_kib"] = peak_rss_kib()
    results["total_elapsed_s"] = float(time.perf_counter() - t_start)
    assert results["vm_hwm_kib"] <= 2097152, f"VmHWM exceeded 2 GiB: {results['vm_hwm_kib']}"
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"Saved {OUT_JSON} | vm_hwm_kib={results['vm_hwm_kib']} | peak_rss_kib={results['peak_rss_kib']} | total={results['total_elapsed_s']:.1f}s")


if __name__ == "__main__":
    main()
