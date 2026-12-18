#!/home/callard/shannon/.venv/bin/python -B
r"""
Wave 3 Phase A (`@geometer-e8-torus` — Plane 3: `P3-H3.v3` + `P3-H2.v3`):
  1. `P3-H3.v3` (Coupled Multi-Axis Hub-Star Cycle Neighborhoods & MILP Chamber-Cut Prototype):
     - Extracts exact |S|=20 hub-star cycle neighborhoods (with ALL near-cutoff dist < 1.55 pairs
       accounted for upfront to prevent MS-W2-8 lazy avalanches!) around jammed 7/8 disclination
       hubs across d=6 (1,110), d=7 (3,687), and d=8 (12,128).
     - Exploits Exact Pinned-Boundary Collapse (collapsing thousands of linear dist < 1.55 pinned
       exterior constraints into exact 2*|S|*d scalar bounds with zero approximation!) so HiGHS
       solves coupled multi-axis + winding-jump hub-star MILPs cleanly across d=6, 7, AND 8!
     - Plugs every simultaneous MILP hub-star reassignment back into the FULL global N-particle
       Howard Chamber LP + mandatory zero-cutoff lazy separation + Referee zero-cutoff audit.
  2. `P3-H2.v3` (K = 32..64 Multi-Fiber Spinor-128 LNS / CP-SAT in circ7m(2) & circ7m(4)):
     - Strictly past sealed K <= 16 (MS-W2-7): builds coordinated K=33..64 multi-fiber Spinor-128
       neighborhoods in Z/14Z (m=2, sep>=4) and Z/28Z (m=4, sep>=8), seeded from Plane 4 #24's
       `esc_d8_spinor_odd_z14_12127` & top-8 Spinor-128 odd shifts (plus d=6, d=7 escaped cores).
     - Tracks BOTH N+1 breakthroughs AND Q_0 > 0 non-maximal polymorph escapes (exact zero-float
       audited via `referee_audit_kit_w2.verify_circ7m_witness_zero_float`).

100% FIXED-ITERATION / BITWISE DETERMINISTIC:
  - Uses explicit fixed seeds, fixed HiGHS node_limit, and CP-SAT max_deterministic_time.
  - Zero wall-clock stopping rules anywhere in the script.

Strictly writes ONLY inside `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane3/`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from ortools.sat.python import cp_model

# Read-only imports of Wave 3 referee audit kit & Wave 2 Phase B Howard/PackedChamber engine
REF_W3_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/referee")
W2_P3_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3")
for _p in (str(REF_W3_DIR), str(W2_P3_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import referee_audit_kit_w3 as refkit3  # noqa: E402
import p3_h3_v2_benders_wallcrossing as w2h3  # noqa: E402

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane3")
CORE_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/crack3_asym_quotients")
W1_P4_HANDOFF = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/p4_h3_escape_vectors_for_plane3.json")
W2_P4_HANDOFF_B = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_handoff_for_plane3.json")

FIXED_SEED = 20260501


# ---------------------------------------------------------------------------
# Part A1: Exact |S|=20 Hub-Star Extraction & Coupled Multi-Axis MILP Prototype
# ---------------------------------------------------------------------------

def extract_hubstar_neighborhood(
    st: w2h3.PackedChamberState,
    target_size: int = 20,
    near_cutoff: float = 1.55,
) -> Dict[str, Any]:
    """
    Identify the primary jammed 7/8 disclination hub and extract an exact |S|=target_size
    hub-star cycle neighborhood S together with ALL internal (S x S) and boundary (S x E)
    pairs having torus L_inf < near_cutoff (1.55) upfront!
    """
    n, d = st.n, st.d
    X_lp = st.X_lp

    # 1. Score every particle by appearance in r_j < 1.0 bottleneck cycles + tight (<0.95) spokes
    cycle_hits = np.zeros(n, dtype=np.int32)
    cycle_nodes_all: List[int] = []
    jammed_axes = [j for j in range(d) if st.r_per_axis[j] < 1.0 - 1e-6]
    for j in jammed_axes:
        cn = st.howard_res[j]["cycle_nodes"]
        for u in cn:
            cycle_hits[u] += 1
        cycle_nodes_all.extend(cn)

    # Also score tight active pairs (< 0.99) incident to bottleneck cycle nodes
    c_set = set(cycle_nodes_all)
    spoke_score = np.zeros(n, dtype=np.int32)
    if c_set:
        # Check pairs incident to any cycle node with gap < 1.02
        c_mask = np.zeros(n, dtype=bool)
        c_mask[list(c_set)] = True
        inc = c_mask[st.pair_u] | c_mask[st.pair_v]
        iu = st.pair_u[inc]
        iv = st.pair_v[inc]
        # Compute L_inf on X_lp for these pairs
        diff = np.abs(X_lp[iv] - X_lp[iu])
        mx = np.max(np.minimum(diff, 3.5 - diff), axis=1)
        tight = mx < 1.01
        np.add.at(spoke_score, iu[tight], 1)
        np.add.at(spoke_score, iv[tight], 1)

    # Primary hub = lexicographic max of (cycle_hits, spoke_score, -idx)
    hub_order = sorted(range(n), key=lambda u: (-int(cycle_hits[u]), -int(spoke_score[u]), u))
    hub_id = int(hub_order[0])

    # 2. Grow S deterministically from hub_id + bottleneck cycle nodes touching hub_id + tightest neighbors!
    S_list: List[int] = [hub_id]
    S_set = {hub_id}
    # Add all cycle nodes on jammed cycles containing hub_id first, then other jammed cycle nodes
    for j in jammed_axes:
        cn = st.howard_res[j]["cycle_nodes"]
        if hub_id in cn:
            for u in cn:
                if u not in S_set and len(S_list) < target_size:
                    S_list.append(int(u))
                    S_set.add(int(u))
    # Add the newly inserted (N-1)-th particle if it's close to hub_id
    if (n - 1) not in S_set and len(S_list) < target_size:
        d_ins = float(np.max(np.minimum(np.abs(X_lp[n - 1] - X_lp[hub_id]), 3.5 - np.abs(X_lp[n - 1] - X_lp[hub_id]))))
        if d_ins < near_cutoff:
            S_list.append(int(n - 1))
            S_set.add(int(n - 1))
    # Fill remaining slots by highest tight-link count to current S, tie-breaking by L_inf to hub_id & node id
    diff_h = np.abs(X_lp - X_lp[hub_id][None, :])
    dist_h = np.max(np.minimum(diff_h, 3.5 - diff_h), axis=1)
    while len(S_list) < target_size:
        s_arr = np.asarray(S_list, dtype=np.int32)
        # Vectorized distance from all nodes to current S
        # Restrict candidate pool to nodes within L_inf < near_cutoff of hub_id or any S node
        cands = np.flatnonzero((dist_h < near_cutoff + 0.35) & (~np.isin(np.arange(n), s_arr)))
        if len(cands) == 0:
            cands = np.flatnonzero(~np.isin(np.arange(n), s_arr))
        A = X_lp[cands]
        B = X_lp[s_arr]
        dd = np.abs(A[:, None, :] - B[None, :, :])
        mx_ab = np.max(np.minimum(dd, 3.5 - dd), axis=2)
        tight_cnt = np.sum(mx_ab < 1.02, axis=1)
        near_cnt = np.sum(mx_ab < near_cutoff, axis=1)
        min_d = np.min(mx_ab, axis=1)
        # Pick best candidate deterministically
        best_pos = min(
            range(len(cands)),
            key=lambda k: (-int(cycle_hits[cands[k]]), -int(tight_cnt[k]), -int(near_cnt[k]), round(float(min_d[k]), 6), int(cands[k])),
        )
        nxt = int(cands[best_pos])
        S_list.append(nxt)
        S_set.add(nxt)

    S_arr = np.asarray(sorted(S_list), dtype=np.int32)
    m_s = len(S_arr)
    s_mask = np.zeros(n, dtype=bool)
    s_mask[S_arr] = True
    E_arr = np.flatnonzero(~s_mask).astype(np.int32)

    # 3. Extract ALL internal pairs (S x S) with L_inf(X_lp) < near_cutoff
    XS = X_lp[S_arr]  # (m_s, d)
    int_pairs = []
    for a in range(m_s):
        for b in range(a + 1, m_s):
            raw = XS[b] - XS[a]
            td = np.minimum(np.abs(raw), 3.5 - np.abs(raw))
            linf = float(np.max(td))
            if linf < near_cutoff:
                u_g, v_g = int(S_arr[a]), int(S_arr[b])
                p_idx = st.find_pair_index(u_g, v_g)
                cur_j = int(st.pair_j[p_idx]) if p_idx >= 0 else int(np.argmax(td))
                int_pairs.append({
                    "a": a,
                    "b": b,
                    "u": u_g,
                    "v": v_g,
                    "linf_lp": round(linf, 6),
                    "cur_axis": cur_j,
                    "in_initial_lp": bool(p_idx >= 0),
                    "gaps_lp": [round(float(x), 6) for x in td.tolist()],
                })

    # 4. Extract ALL boundary pairs (S x E) with L_inf(X_lp) < near_cutoff in fast vectorized chunks!
    bnd_a_list, bnd_w_list, bnd_linf_list, bnd_j_list, bnd_dl_list = [], [], [], [], []
    chunk_e = 512
    for s0 in range(0, len(E_arr), chunk_e):
        Ew = E_arr[s0 : s0 + chunk_e]
        XE = X_lp[Ew]  # (be, d)
        raw = XE[None, :, :] - XS[:, None, :]  # (m_s, be, d)
        td = np.minimum(np.abs(raw), 3.5 - np.abs(raw))
        mx = np.max(td, axis=2)
        ai, ei = np.where(mx < near_cutoff)
        if len(ai) == 0:
            continue
        w_ids = Ew[ei]
        linf_v = mx[ai, ei]
        j_best = np.argmax(td[ai, ei], axis=1).astype(np.int8)
        # Check if pair already exists in st to honor its exact current chamber axis
        raw_sel = raw[ai, ei, :]  # (K, d)
        # Vectorized lookup in st.pair_keys
        uu = np.minimum(S_arr[ai], w_ids)
        vv = np.maximum(S_arr[ai], w_ids)
        q_keys = (uu.astype(np.uint64) << np.uint64(16)) | vv.astype(np.uint64)
        pos = np.searchsorted(st.pair_keys, q_keys)
        exists = (pos < len(st.pair_keys)) & (st.pair_keys[np.minimum(pos, max(0, len(st.pair_keys) - 1))] == q_keys)
        j_cur = np.where(exists, st.pair_j[np.minimum(pos, max(0, len(st.pair_keys) - 1))], j_best)
        raw_j = raw_sel[np.arange(len(ai)), j_cur]
        dl_rel = np.mod(raw_j, 3.5)
        bnd_a_list.append(ai.astype(np.int32))
        bnd_w_list.append(w_ids.astype(np.int32))
        bnd_linf_list.append(linf_v.astype(np.float64))
        bnd_j_list.append(j_cur.astype(np.int8))
        bnd_dl_list.append(dl_rel.astype(np.float64))

    bnd_a = np.concatenate(bnd_a_list) if bnd_a_list else np.empty(0, dtype=np.int32)
    bnd_w = np.concatenate(bnd_w_list) if bnd_w_list else np.empty(0, dtype=np.int32)
    bnd_linf = np.concatenate(bnd_linf_list) if bnd_linf_list else np.empty(0, dtype=np.float64)
    bnd_j = np.concatenate(bnd_j_list) if bnd_j_list else np.empty(0, dtype=np.int8)
    bnd_dl = np.concatenate(bnd_dl_list) if bnd_dl_list else np.empty(0, dtype=np.float64)

    n_bnd_lt_105 = int(np.sum(bnd_linf < 1.05))
    n_bnd_105_145 = int(np.sum((bnd_linf >= 1.05) & (bnd_linf < 1.45)))
    n_bnd_145_155 = int(np.sum((bnd_linf >= 1.45) & (bnd_linf < near_cutoff)))

    return {
        "hub_id": hub_id,
        "hub_cycle_hits": int(cycle_hits[hub_id]),
        "hub_spoke_score": int(spoke_score[hub_id]),
        "S_nodes": S_arr.tolist(),
        "XS_lp": [[round(float(x), 6) for x in row] for row in XS.tolist()],
        "near_cutoff": near_cutoff,
        "n_internal_pairs_lt_cutoff": len(int_pairs),
        "n_internal_pairs_lt_105": int(sum(1 for p in int_pairs if p["linf_lp"] < 1.05)),
        "n_boundary_pairs_lt_cutoff": int(len(bnd_a)),
        "n_boundary_lt_105": n_bnd_lt_105,
        "n_boundary_105_145": n_bnd_105_145,
        "n_boundary_145_155_lazy_shield": n_bnd_145_155,
        "internal_pairs": int_pairs,
        "_S_arr": S_arr,
        "_bnd_a": bnd_a,
        "_bnd_w": bnd_w,
        "_bnd_linf": bnd_linf,
        "_bnd_j": bnd_j,
        "_bnd_dl": bnd_dl,
    }


def solve_coupled_hubstar_cpsat(
    st: w2h3.PackedChamberState,
    hs: Dict[str, Any],
    dx_bound: float = 0.45,
    max_bnd_binary_hinges: int = 48,
    max_det_time: float = 3.0,
) -> Dict[str, Any]:
    """
    Exact Coupled Multi-Axis Hub-Star CP-SAT Chamber Cut (1 thread, ZERO Big-M looseness via
    OnlyEnforceIf, ZERO wall-clock cap via max_deterministic_time, +0 kB VmSize overhead!):
      - Jointly optimizes integer-scaled displacements DX[a, j] (scale=10000, resolution 1e-4)
        for ALL a in S, radius R in [floor(r0*10000), 10500], and discrete chamber choices
        (axis j, winding k) for:
          (a) ALL internal S x S pairs with dist < 1.55 (all d axes + order-swap windings!),
          (b) Top `max_bnd_binary_hinges` jammed/tight boundary hinge pairs (S x E, dist < 1.05)
              allowing multi-axis boundary re-routing across top-4 feasible axes,
      - Collapses ALL remaining linear boundary pairs (including 100% of the [1.05, 1.55)
        lazy-avalanche shield!) via Exact Pinned-Boundary Collapse into 2*|S|*d exact scalar bounds!
    Then plugs the simultaneous CP-SAT hub-star chamber reassignment into the FULL global N-particle
    Howard Chamber LP + mandatory zero-cutoff lazy separation + Wave 3 Referee zero-cutoff audit!
    """
    t0 = time.perf_counter()
    d = st.d
    S_arr = hs["_S_arr"]
    m_s = len(S_arr)
    XS = st.X_lp[S_arr]  # (m_s, d)
    r0 = float(np.min(st.r_per_axis))
    jammed_set = {j for j in range(d) if st.r_per_axis[j] < 1.0 - 1e-6}

    bnd_a = hs["_bnd_a"]
    bnd_w = hs["_bnd_w"]
    bnd_linf = hs["_bnd_linf"]
    bnd_j = hs["_bnd_j"]
    bnd_dl = hs["_bnd_dl"]

    # Partition boundary pairs into binary hinge candidates vs Exact Pinned-Boundary Collapse shield
    is_jam_pair = (bnd_linf < 0.995) | (
        (bnd_linf < 1.02) & np.isin(bnd_j, list(jammed_set))
    )
    hinge_idx = np.flatnonzero(is_jam_pair)
    if len(hinge_idx) > max_bnd_binary_hinges:
        ord_h = sorted(hinge_idx.tolist(), key=lambda idx: (round(float(bnd_linf[idx]), 6), int(bnd_a[idx]), int(bnd_w[idx])))
        hinge_idx = np.asarray(ord_h[:max_bnd_binary_hinges], dtype=np.int32)
    hinge_mask = np.zeros(len(bnd_a), dtype=bool)
    hinge_mask[hinge_idx] = True

    U_bnd = np.full((m_s, d), 3.5, dtype=np.float64)
    L_bnd = np.full((m_s, d), 3.5, dtype=np.float64)
    lin_idx = np.flatnonzero(~hinge_mask)
    if len(lin_idx) > 0:
        la = bnd_a[lin_idx]
        lj = bnd_j[lin_idx]
        ldl = bnd_dl[lin_idx]
        np.minimum.at(U_bnd, (la, lj), ldl)
        np.minimum.at(L_bnd, (la, lj), 3.5 - ldl)

    SCALE = 10000
    dx_lim = int(round(dx_bound * SCALE))
    r0_int = max(0, int(math.floor(r0 * SCALE)) - 2)
    r_max_int = int(round(1.05 * SCALE))

    model = cp_model.CpModel()
    DX = [[model.NewIntVar(-dx_lim, dx_lim, f"dx_{a}_{j}") for j in range(d)] for a in range(m_s)]
    R_var = model.NewIntVar(r0_int, r_max_int, "r")

    # 1. Exact Pinned-Boundary Collapse scalar bounds (2 * m_s * d constraints covering ALL linear pairs < 1.55!)
    n_collapsed_rows = 0
    for a in range(m_s):
        for j in range(d):
            if U_bnd[a, j] < 3.49:
                model.Add(DX[a][j] + R_var <= int(math.floor(U_bnd[a, j] * SCALE)))
                n_collapsed_rows += 1
            if L_bnd[a, j] < 3.49:
                model.Add(-DX[a][j] + R_var <= int(math.floor(L_bnd[a, j] * SCALE)))
                n_collapsed_rows += 1

    # 2. Binary chamber choices with exact OnlyEnforceIf indicator constraints (ZERO Big-M looseness!)
    bin_vars: List[cp_model.IntVar] = []
    bin_meta: List[Tuple[str, int, int, int, float]] = []

    # (a) Internal S x S pairs (< 1.55)
    for p_k, p in enumerate(hs["internal_pairs"]):
        a, b = int(p["a"]), int(p["b"])
        cur_j = int(p["cur_axis"])
        grp_z = []
        for j in range(d):
            dl_j = float((XS[b, j] - XS[a, j]) % 3.5)
            opts = [dl_j]
            if dl_j < 0.45:
                opts.append(dl_j + 3.5)
            if dl_j > 3.05:
                opts.append(dl_j - 3.5)
            for oi, dl_opt in enumerate(opts):
                lo_z = max(-2.0 * dx_bound, dl_opt - 3.5 + r0 - 0.01)
                hi_z = min(2.0 * dx_bound, dl_opt - r0 + 0.01)
                if lo_z <= hi_z + 1e-9:
                    z = model.NewBoolVar(f"zi_{p_k}_{j}_{oi}")
                    u_rhs = int(math.floor(dl_opt * SCALE))
                    l_rhs = int(math.floor((3.5 - dl_opt) * SCALE))
                    model.Add(DX[a][j] - DX[b][j] + R_var <= u_rhs).OnlyEnforceIf(z)
                    model.Add(DX[b][j] - DX[a][j] + R_var <= l_rhs).OnlyEnforceIf(z)
                    if j == cur_j and oi == 0:
                        model.AddHint(z, 1)
                    else:
                        model.AddHint(z, 0)
                    bin_vars.append(z)
                    bin_meta.append(("int", a, b, j, dl_opt))
                    grp_z.append(z)
        assert len(grp_z) >= 1, f"Internal pair ({a},{b}) had 0 feasible options!"
        model.AddExactlyOne(grp_z)

    # (b) Boundary hinge pairs: top-4 feasible axes per hinge pair
    for hk, idx_h in enumerate(hinge_idx.tolist()):
        a = int(bnd_a[idx_h])
        w = int(bnd_w[idx_h])
        j_cur_h = int(bnd_j[idx_h])
        raw_w = st.X_lp[w] - XS[a]
        td_w = np.minimum(np.abs(raw_w), 3.5 - np.abs(raw_w))
        ax_order = sorted(range(d), key=lambda j: (0 if j == j_cur_h else 1, -float(td_w[j]), j))
        grp_z = []
        for j in ax_order[:4]:
            dl_j = float(raw_w[j] % 3.5)
            lo_z = max(-dx_bound, dl_j - 3.5 + r0 - 0.01)
            hi_z = min(dx_bound, dl_j - r0 + 0.01)
            if lo_z <= hi_z + 1e-9:
                z = model.NewBoolVar(f"zb_{hk}_{j}")
                u_rhs = int(math.floor(dl_j * SCALE))
                l_rhs = int(math.floor((3.5 - dl_j) * SCALE))
                model.Add(DX[a][j] + R_var <= u_rhs).OnlyEnforceIf(z)
                model.Add(-DX[a][j] + R_var <= l_rhs).OnlyEnforceIf(z)
                model.AddHint(z, 1 if j == j_cur_h else 0)
                bin_vars.append(z)
                bin_meta.append(("bnd", a, w, j, dl_j))
                grp_z.append(z)
        assert len(grp_z) >= 1
        model.AddExactlyOne(grp_z)

    for a in range(m_s):
        for j in range(d):
            model.AddHint(DX[a][j], 0)
    model.AddHint(R_var, r0_int)
    model.Maximize(R_var)

    # 100% DETERMINISTIC 1-THREAD CP-SAT (ZERO wall-clock cap, +0 kB VmSize!)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = FIXED_SEED
    solver.parameters.max_deterministic_time = float(max_det_time)
    st_cp = solver.Solve(model)

    has_sol = st_cp in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    n_bool_vars_total = len(bin_vars)
    cpsat_r = float(solver.Value(R_var)) / float(SCALE) if has_sol else r0
    cpsat_optimal = bool(st_cp == cp_model.OPTIMAL)
    cpsat_status = str(solver.StatusName(st_cp))

    n_int_switched = 0
    n_bnd_switched = 0
    X_after_local = st.X_lp.copy()
    global_r_after = r0
    global_axes_after = [round(float(x), 6) for x in st.r_per_axis]
    global_lazy_added = 0
    ref_local_min = r0
    ref_global_min = r0
    hubstar_audit_passed = False

    if has_sol:
        dx_sol = np.array([[float(solver.Value(DX[a][j])) / float(SCALE) for j in range(d)] for a in range(m_s)], dtype=np.float64)
        X_after_local[S_arr] = np.mod(st.X_lp[S_arr] + dx_sol, 3.5)

        chosen_reassignments = []
        for z_v, meta in zip(bin_vars, bin_meta):
            if solver.Value(z_v) == 1:
                chosen_reassignments.append(meta)

        # Free CP-SAT model memory immediately before building global Howard state!
        del model, solver, DX, bin_vars, bin_meta
        gc.collect()

        # Apply simultaneous CP-SAT hub-star reassignments in FULL global N-particle Howard LP!
        st_new = w2h3.PackedChamberState(X_after_local, initial_cutoff=1.45)
        for kind, a, b_or_w, j, _dl_opt in chosen_reassignments:
            u_g = int(S_arr[a])
            v_g = int(S_arr[b_or_w]) if kind == "int" else int(b_or_w)
            p_idx = st_new.find_pair_index(u_g, v_g)
            if p_idx >= 0:
                old_j = int(st_new.pair_j[p_idx])
                if old_j != j:
                    if kind == "int":
                        n_int_switched += 1
                    else:
                        n_bnd_switched += 1
                pu, pv = int(st_new.pair_u[p_idx]), int(st_new.pair_v[p_idx])
                raw_new = float(st_new.X[pv, j] - st_new.X[pu, j])
                k_w = math.floor(raw_new / 3.5)
                st_new.pair_j[p_idx] = j
                st_new.pair_dl[p_idx] = raw_new - 3.5 * k_w

        viol_g = st_new.enforce_lazy_separation()
        assert viol_g == 0
        global_r_after = float(np.min(st_new.r_per_axis))
        global_axes_after = [round(float(x), 6) for x in st_new.r_per_axis]
        global_lazy_added = int(st_new.total_lazy_added)
        X_glb_out = st_new.X_lp.copy()
        del st_new
        gc.collect()

        # Fast exact zero-cutoff local min_Linf check on X_after_local (<10 MB)
        ref_local_min = 3.5
        chk_sz = 256
        for i0 in range(0, st.n, chk_sz):
            i1 = min(st.n, i0 + chk_sz)
            A = X_after_local[i0:i1]
            diff = np.abs(A[:, None, :] - X_after_local[None, :, :])
            linf = np.max(np.minimum(diff, 3.5 - diff), axis=2)
            for rr in range(i1 - i0):
                linf[rr, i0 + rr] = 3.5
            cur_m = float(np.min(linf))
            if cur_m < ref_local_min:
                ref_local_min = cur_m

        # Independent Wave 3 Referee Zero-Cutoff Hub-Star Audit on the final global result!
        aud_glb = refkit3.audit_hub_star_chamber_move(
            st.X_lp, X_glb_out, period=3.5, lp_cutoff=1.55, claimed_r_star=global_r_after
        )
        assert aud_glb["r_star_verified"] and aud_glb["n_missed_cutoff_below_rstar"] == 0
        ref_global_min = float(aud_glb["min_linf_after_exact_allpairs"])
        hubstar_audit_passed = bool(aud_glb["hub_star_audit_passed"])

    return {
        "n_int_vars": m_s * d + 1,
        "n_bool_vars": n_bool_vars_total,
        "n_collapsed_boundary_rows": n_collapsed_rows,
        "raw_linear_boundary_pairs_collapsed": int(len(lin_idx)),
        "binary_boundary_hinges": int(len(hinge_idx)),
        "max_deterministic_time": float(max_det_time),
        "cpsat_status": cpsat_status,
        "cpsat_optimal_proven": cpsat_optimal,
        "r_init": round(r0, 6),
        "r_hubstar_cpsat": round(cpsat_r, 6),
        "delta_r_hubstar": round(cpsat_r - r0, 6),
        "ref_local_allpairs_min_linf": round(ref_local_min, 6),
        "n_int_edges_rerouted": n_int_switched,
        "n_bnd_hinges_rerouted": n_bnd_switched,
        "global_r_after_cpsat_reseed": round(global_r_after, 6),
        "global_axes_after_cpsat_reseed": global_axes_after,
        "global_lazy_pairs_added": global_lazy_added,
        "ref_global_allpairs_min_linf": round(ref_global_min, 6),
        "hub_star_audit_passed": hubstar_audit_passed,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def run_part_a1_hubstars(rng: np.random.Generator) -> Dict[str, Any]:
    print("\n--- Part A1 (`P3-H3.v3`): Exact |S|=20 Hub-Star Neighborhoods & Coupled Multi-Axis MILP Prototype ---")
    p4_w1 = json.loads(W1_P4_HANDOFF.read_text(encoding="utf-8"))

    Y6 = w2h3.load_core_txt(CORE_DIR / "core_d6_1109.txt", 6)
    Y6_esc = w2h3.make_w1_escaped_polymorph(Y6, 6, p4_w1["cores"]["core_d6_1109"], sched_seed=9006)
    Y7 = w2h3.load_core_txt(CORE_DIR / "core_d7_3686.txt", 7)
    Y7_esc = w2h3.make_w1_escaped_polymorph(Y7, 7, p4_w1["cores"]["core_d7_3686"], sched_seed=9007)
    Y8 = w2h3.load_core_txt(CORE_DIR / "core_d8_12127.txt", 8)
    Y8_esc = w2h3.make_w1_escaped_polymorph(Y8, 8, p4_w1["cores"]["core_d8_12127"], sched_seed=9008)

    specs = [
        ("d6_core_1110_pk0", Y6, 6, True),
        ("d6_escaped_1110_pk0", Y6_esc, 6, True),
        ("d7_core_3687_pk0", Y7, 7, True),
        ("d7_escaped_3687_pk0", Y7_esc, 7, True),
        ("d8_core_12128_pk0", Y8, 8, True),
        ("d8_escaped_12128_pk0", Y8_esc, 8, True),
    ]

    out_cases = {}
    for cname, Yb, d, run_milp in specs:
        pkw = w2h3.get_deepest_pockets(Yb, d, k_top=1)[0]
        X_seed = w2h3.build_augmented_seed(Yb.astype(np.float64) * 0.5, pkw, rng)
        st = w2h3.PackedChamberState(X_seed, initial_cutoff=1.45)
        viol0 = st.enforce_lazy_separation()
        assert viol0 == 0

        hs = extract_hubstar_neighborhood(st, target_size=20, near_cutoff=1.55)
        cp_res = solve_coupled_hubstar_cpsat(
            st, hs, dx_bound=0.45, max_bnd_binary_hinges=(40 if d < 8 else 24), max_det_time=(3.0 if d < 8 else 2.0)
        ) if run_milp else None

        # Strip private numpy arrays and free st before next case!
        r_init_v = round(float(np.min(st.r_per_axis)), 6)
        axes_init_v = [round(float(x), 6) for x in st.r_per_axis]
        cycs_init_v = st.cycle_summary_dict()
        n_v = int(st.n)
        del st
        gc.collect()

        hs_clean = {k: v for k, v in hs.items() if not k.startswith("_")}
        out_cases[cname] = {
            "N": n_v,
            "d": int(d),
            "r_init": r_init_v,
            "axes_init": axes_init_v,
            "cycles_init": cycs_init_v,
            "hubstar_neighborhood": hs_clean,
            "coupled_cpsat_prototype": cp_res,
        }
        assert cp_res is not None
        print(
            f"  [{cname:21s}] hub={hs['hub_id']:5d} (hits={hs['hub_cycle_hits']}, spk={hs['hub_spoke_score']:3d}) | "
            f"int<1.55={hs['n_internal_pairs_lt_cutoff']:3d}, bnd<1.55={hs['n_boundary_pairs_lt_cutoff']:5d} "
            f"(shield={hs['n_boundary_145_155_lazy_shield']:4d} -> {cp_res['n_collapsed_boundary_rows']} bnd rows) | "
            f"CP-SAT r*: {cp_res['r_init']:.4f}->{cp_res['r_hubstar_cpsat']:.4f} (st={cp_res['cpsat_status']}, "
            f"loc_ref={cp_res['ref_local_allpairs_min_linf']:.4f}, glb_r={cp_res['global_r_after_cpsat_reseed']:.4f}, "
            f"lazy=+{cp_res['global_lazy_pairs_added']}, {cp_res['elapsed_s']:.1f}s)"
        )
    return out_cases


# ---------------------------------------------------------------------------
# Part A2: `P3-H2.v3` K = 32..64 Multi-Fiber Spinor-128 LNS / CP-SAT
#          in Zero-Loss circ7m(2) (Z/14Z) & circ7m(4) (Z/28Z)
# ---------------------------------------------------------------------------

def batch_safe_mod_q(cands: np.ndarray, E: np.ndarray, q: int, th: int) -> np.ndarray:
    c = np.asarray(cands, dtype=np.int16) % q
    e = np.asarray(E, dtype=np.int16) % q
    out = np.zeros(len(c), dtype=bool)
    bstep = max(1, min(64, 300000 // max(1, len(e))))
    for s in range(0, len(c), bstep):
        blk = c[s : s + bstep]
        diff = np.abs(blk[:, None, :] - e[None, :, :])
        mx = np.max(np.minimum(diff, q - diff), axis=2)
        out[s : s + bstep] = np.all(mx >= th, axis=1)
    return out


def extract_slice_fibers(p4_entry: Dict[str, Any], d: int) -> List[List[int]]:
    slice_axes = tuple(int(a) for a in p4_entry["slice_axes_R15_2"])
    sz_target = 3 if d == 6 else (10 if d == 7 else 33)
    seen = set()
    fibers = []
    for zm in p4_entry["zero_mode_clusters"]:
        if int(zm["axis"]) in slice_axes and len(zm["all_indices"]) == sz_target:
            fs = tuple(sorted(zm["all_indices"]))
            if fs not in seen:
                seen.add(fs)
                fibers.append(list(fs))
    assert len(fibers) == 32
    return fibers


def cpsat_multifiber_spinor_lns(
    label: str,
    U: np.ndarray,
    m: int,
    B_idx: np.ndarray,
    spinor_shifts_q: np.ndarray,
    rng: np.random.Generator,
    max_det_time: float = 2.5,
) -> Dict[str, Any]:
    """
    100% DETERMINISTIC (max_deterministic_time, ZERO wall-clock cap!) CP-SAT K=32..64
    Multi-Fiber Spinor-128 LNS in circ7m(m) (Z/14Z or Z/28Z).
    Tracks BOTH N+1 breakthroughs AND Q_0 > 0 non-maximal polymorph escapes!
    """
    t0 = time.perf_counter()
    n, d = U.shape
    q = 7 * m
    th = 2 * m
    K = len(B_idx)
    assert K >= 32, f"MS-W2-7 violation guard: K={K} must be >= 32!"

    in_B = np.zeros(n, dtype=bool)
    in_B[B_idx] = True
    B = U[B_idx]
    E = U[~in_B]

    # Build rich Spinor-128 + quarter/half-step + D_d candidate pool around the K-vertex multi-fiber neighborhood!
    shifts_parts = []
    # 1. Exact Plane 4 top-8 Spinor-128 shifts (both +s and -s mod q!)
    shifts_parts.append(spinor_shifts_q % q)
    shifts_parts.append((-spinor_shifts_q) % q)
    # 2. Single-coord shifts (±1, ±2, and ±m for C_7 step)
    s1 = []
    for j in range(d):
        for step_v in sorted({-m, -1, 1, m, -2, 2}):
            v = np.zeros(d, dtype=np.int32)
            v[j] = step_v
            s1.append(v)
    shifts_parts.append(np.array(s1, dtype=np.int32) % q)
    # 3. Pairwise ±1 / ±(m//2) D_d half-steps
    s2 = []
    hs_step = max(1, m // 2)
    for j1 in range(d):
        for j2 in range(j1 + 1, d):
            for sg1 in (-hs_step, hs_step):
                for sg2 in (-hs_step, hs_step):
                    v = np.zeros(d, dtype=np.int32)
                    v[j1] = sg1
                    v[j2] = sg2
                    s2.append(v)
    shifts_parts.append(np.array(s2, dtype=np.int32) % q)
    shifts_all = np.unique(np.vstack(shifts_parts) % q, axis=0)

    shifted = ((B[:, None, :] + shifts_all[None, :, :]) % q).reshape(-1, d)
    # Also add pairwise midpoints between closest pairs in B
    mids = []
    for a in range(K):
        diff_b = np.abs(B[a + 1 :] - B[a : a + 1])
        linf_b = np.max(np.minimum(diff_b, q - diff_b), axis=1)
        near_b = np.flatnonzero(linf_b <= th + 2)
        for rel in near_b[:6]:
            b = a + 1 + int(rel)
            dl = (B[b] - B[a] + (q // 2)) % q - (q // 2)
            mids.append((B[a] + (dl // 2)) % q)
    cand_blocks = [B.copy(), shifted]
    if mids:
        cand_blocks.append(np.array(mids, dtype=np.int32))
    raw_cands = np.unique(np.vstack(cand_blocks), axis=0)

    # Filter strictly safe (>= th mod q) against ENTIRE exterior E!
    safe_ext = batch_safe_mod_q(raw_cands, E, q, th)
    cands = raw_cands[safe_ext]
    n_safe_total = len(cands)
    assert n_safe_total >= K

    # Deterministically cap candidate graph to <= 650 nodes (keeping ALL of B + non-multiple-of-m Spinor shifts!)
    b_set = {tuple(x.tolist()) for x in B}
    is_b = np.array([tuple(x.tolist()) in b_set for x in cands], dtype=bool)
    is_non_c7 = np.any((cands % m) != 0, axis=1)
    if len(cands) > 650:
        # Lexicographic deterministic selection: B first, then non-C7 Spinor shifts, then rest
        b_ids = np.flatnonzero(is_b)
        non_b = np.flatnonzero(~is_b)
        non_b_odd = non_b[is_non_c7[non_b]]
        non_b_evn = non_b[~is_non_c7[non_b]]
        rem_slots = 650 - len(b_ids)
        take_odd = min(len(non_b_odd), int(rem_slots * 0.75))
        take_evn = min(len(non_b_evn), rem_slots - take_odd)
        if take_odd + take_evn < rem_slots:
            take_odd = min(len(non_b_odd), rem_slots - take_evn)
        sel_odd = non_b_odd[rng.choice(len(non_b_odd), size=take_odd, replace=False)] if take_odd < len(non_b_odd) else non_b_odd
        sel_evn = non_b_evn[rng.choice(len(non_b_evn), size=take_evn, replace=False)] if take_evn < len(non_b_evn) else non_b_evn
        keep = np.sort(np.concatenate([b_ids, sel_odd, sel_evn]))
        cands = cands[keep]
        is_b = is_b[keep]
        is_non_c7 = is_non_c7[keep]

    n_c = len(cands)
    # Build exact circ7m(m) conflict graph
    diff_c = np.abs(cands[:, None, :] - cands[None, :, :])
    linf_c = np.max(np.minimum(diff_c, q - diff_c), axis=2)
    iu, iv = np.triu_indices(n_c, k=1)
    ce = linf_c[iu, iv] < th
    eu, ev = iu[ce], iv[ce]

    # Solve Exact MIS via 100% DETERMINISTIC CP-SAT (max_deterministic_time, NO wall-clock limit!)
    # Secondary objective rewards moving off original B onto non-C7 Spinor-128 polymorphs to probe Q_0 > 0!
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x_{i}") for i in range(n_c)]
    for a_e, b_e in zip(eu.tolist(), ev.tolist()):
        model.Add(xs[a_e] + xs[b_e] <= 1)
    # Hint original valid B so CP-SAT ALWAYS has a valid size-K incumbent at op 0!
    for i in range(n_c):
        model.AddHint(xs[i], 1 if bool(is_b[i]) else 0)
    weights = [10000 + (0 if bool(is_b[i]) else (3 if bool(is_non_c7[i]) else 1)) for i in range(n_c)]
    model.Maximize(sum(weights[i] * xs[i] for i in range(n_c)))

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = FIXED_SEED
    solver.parameters.max_deterministic_time = float(max_det_time)
    st = solver.Solve(model)

    chosen = [i for i in range(n_c) if solver.Value(xs[i]) == 1]
    new_pts = cands[chosen]
    new_sz = len(chosen)
    delta = new_sz - K
    n_non_c7_chosen = int(np.sum(np.any((new_pts % m) != 0, axis=1)))

    old_snap = {tuple((x // m).tolist()) for x in B}
    new_snap = {tuple((x // m).tolist()) for x in new_pts}
    n_moved_c7 = len(new_snap - old_snap)

    U_new = np.vstack([E, new_pts]).astype(np.int32)
    # Audit zero-float via Wave 3 referee audit kit + check exact Q_0 non-maximal escape!
    aud = refkit3.audit_spinor_lns_move_circ7m(U, U_new, m=m, label=label, enforce_k_gt_16=False)
    assert aud["valid"] and aud["lean_quotient_c7_verified"]
    Y_new = (U_new // m) % 7
    c7_cert = w2h3.verify_c7_unitcell_exact(Y_new, d)
    q0_after = int(c7_cert["free_addable_Q0"])

    bt_path = None
    if delta > 0 or q0_after > 0:
        bp = OUT_DIR / f"breakthrough_spinor_{label}_n{len(Y_new)}_q0_{q0_after}.txt"
        lines = [str(len(Y_new))] + [" ".join(str(int(x)) for x in row) for row in Y_new]
        bp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        bt_path = str(bp)
        print(f"  *** BREAKTHROUGH / Q0>0 ESCAPE on {label}: N={len(Y_new)}, delta={delta:+d}, Q0={q0_after} -> {bp} ***")

    return {
        "label": label,
        "m": m,
        "modulus_q": q,
        "sep_threshold": th,
        "N_base": int(n),
        "d": int(d),
        "K_removed": int(K),
        "n_safe_cands_total": int(n_safe_total),
        "n_cands_in_cpsat": int(n_c),
        "n_conflict_edges": int(len(eu)),
        "max_deterministic_time": float(max_det_time),
        "cpsat_status": str(solver.StatusName(st)),
        "optimal_proven": bool(st == cp_model.OPTIMAL),
        "best_repack_size": int(new_sz),
        "delta": int(delta),
        "non_c7_spinor_chosen": int(n_non_c7_chosen),
        "distinct_moved_c7_words": int(n_moved_c7),
        "free_addable_Q0_after": q0_after,
        "min_linf_q_verified": int(aud["min_linf_mod_7m"]),
        "lean_quotient_c7_verified": True,
        "breakthrough_path": bt_path,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def run_part_a2_spinor_k32_64(rng: np.random.Generator) -> Dict[str, Any]:
    print("\n--- Part A2 (`P3-H2.v3`): K = 32..64 Multi-Fiber Spinor-128 CP-SAT in circ7m(2) & circ7m(4) ---")
    p4_w1 = json.loads(W1_P4_HANDOFF.read_text(encoding="utf-8"))
    p4_w2b = json.loads(W2_P4_HANDOFF_B.read_text(encoding="utf-8"))

    # Top-8 Spinor-128 odd shifts from Plane 4 #24 handoff!
    top8_z14 = np.array([e["circ14_odd_shift"] for e in p4_w2b["top_8_spinor128_circ14_shifts_esc_d8"]], dtype=np.int32)
    top8_z28 = np.array([e["circ28_odd_shift"] for e in p4_w2b["top_8_spinor128_circ14_shifts_esc_d8"]], dtype=np.int32)
    # Quarter-step (odd mod 28!) Spinor-128 shifts in circ7m(4) = Z/28Z!
    top8_z28_qtr = np.array([[(1 if s > 0 else 27) for s in e["spinor_sign_vec"]] for e in p4_w2b["top_8_spinor128_circ14_shifts_esc_d8"]], dtype=np.int32)
    shifts_d8_m2 = top8_z14
    shifts_d8_m4 = np.vstack([top8_z28, top8_z28_qtr])

    # 1. Reconstruct Plane 4's exact `esc_d8_spinor_odd_z14_12127` (m=2) AND its m=4 lift (Z/28Z)!
    Y8 = w2h3.load_core_txt(CORE_DIR / "core_d8_12127.txt", 8)
    Y8_esc = w2h3.make_w1_escaped_polymorph(Y8, 8, p4_w1["cores"]["core_d8_12127"], sched_seed=9008)
    fib8 = extract_slice_fibers(p4_w1["cores"]["core_d8_12127"], 8)
    sp_slice3 = np.array(p4_w2b["circ7m_m2_prototypes"]["esc_d8_spinor_odd_z14_12127"]["spinor_slice3_shift"], dtype=np.int32)

    U8_m2 = (2 * Y8_esc) % 14
    for idxs in fib8[:16]:
        U8_m2[idxs, :3] = (U8_m2[idxs, :3] + sp_slice3[None, :]) % 14
    aud8_m2 = refkit3.verify_circ7m_witness_zero_float(U8_m2, m=2, label="seed_esc_d8_spinor_z14", check_c7_quotient=True)
    assert aud8_m2["valid"] and aud8_m2["lean_quotient_c7_verified"]

    U8_m4 = (2 * U8_m2) % 28  # exact circ7m(4) lift (min_28 = 8)
    aud8_m4 = refkit3.verify_circ7m_witness_zero_float(U8_m4, m=4, label="seed_esc_d8_spinor_z28", check_c7_quotient=True)
    assert aud8_m4["valid"] and aud8_m4["lean_quotient_c7_verified"]

    # 2. Build escaped d=7 (3,686) and d=6 (1,109) Spinor seeds in m=2 and m=4!
    Y7 = w2h3.load_core_txt(CORE_DIR / "core_d7_3686.txt", 7)
    Y7_esc = w2h3.make_w1_escaped_polymorph(Y7, 7, p4_w1["cores"]["core_d7_3686"], sched_seed=9007)
    fib7 = extract_slice_fibers(p4_w1["cores"]["core_d7_3686"], 7)
    U7_m2 = (2 * Y7_esc) % 14
    for idxs in fib7[:16]:
        U7_m2[idxs, 5:] = (U7_m2[idxs, 5:] + np.array([1, 1], dtype=np.int32)[None, :]) % 14
    U7_m4 = (2 * U7_m2) % 28

    Y6 = w2h3.load_core_txt(CORE_DIR / "core_d6_1109.txt", 6)
    Y6_esc = w2h3.make_w1_escaped_polymorph(Y6, 6, p4_w1["cores"]["core_d6_1109"], sched_seed=9006)
    fib6 = extract_slice_fibers(p4_w1["cores"]["core_d6_1109"], 6)
    U6_m2 = (2 * Y6_esc) % 14
    for idxs in fib6[:16]:
        U6_m2[idxs, 5] = (U6_m2[idxs, 5] + 1) % 14
    U6_m4 = (2 * U6_m2) % 28

    # Construct strictly K = 32..64 coordinated multi-fiber neighborhoods!
    # d=6: 12 interacting 3-vertex fibers (6 odd-shifted + 6 even) -> K = 36
    B6_36 = np.asarray(sorted(sum(fib6[0:6] + fib6[16:22], [])), dtype=np.int32)
    # d=7: 4 interacting 10-vertex fibers (2 odd-shifted + 2 even) -> K = 40
    B7_40 = np.asarray(sorted(sum(fib7[0:2] + fib7[16:18], [])), dtype=np.int32)
    # d=8 (K=33): 1 full odd-shifted 33-vertex fiber; (K=64): 2 interacting fibers (1 odd + 1 even, 64 of 66)
    B8_33 = np.asarray(sorted(fib8[0]), dtype=np.int32)
    B8_64 = np.asarray(sorted(fib8[0] + fib8[16])[:64], dtype=np.int32)

    trials = [
        ("d6_esc_m2_K36_12fibers", U6_m2, 2, B6_36, top8_z14[:, :6], 2.5),
        ("d6_esc_m4_K36_12fibers", U6_m4, 4, B6_36, shifts_d8_m4[:, :6], 2.5),
        ("d7_esc_m2_K40_4fibers", U7_m2, 2, B7_40, top8_z14[:, :7], 2.5),
        ("d7_esc_m4_K40_4fibers", U7_m4, 4, B7_40, shifts_d8_m4[:, :7], 2.5),
        ("d8_spinor_m2_K33_1fiber", U8_m2, 2, B8_33, shifts_d8_m2, 2.5),
        ("d8_spinor_m4_K33_1fiber", U8_m4, 4, B8_33, shifts_d8_m4, 2.5),
        ("d8_spinor_m2_K64_2fibers", U8_m2, 2, B8_64, shifts_d8_m2, 2.5),
        ("d8_spinor_m4_K64_2fibers", U8_m4, 4, B8_64, shifts_d8_m4, 2.5),
    ]

    results = []
    for label, U_seed, m_val, B_idx, sp_sh, det_t in trials:
        rec = cpsat_multifiber_spinor_lns(label, U_seed, m_val, B_idx, sp_sh, rng, max_det_time=det_t)
        results.append(rec)
        print(
            f"  [{label:26s}] m={m_val} (Z/{7*m_val:2d}Z) K={rec['K_removed']:2d} | cands={rec['n_cands_in_cpsat']:3d}/{rec['n_safe_cands_total']:4d} "
            f"| st={rec['cpsat_status']:8s} delta={rec['delta']:+d} | nonC7={rec['non_c7_spinor_chosen']:2d}/{rec['K_removed']} "
            f"| moved_C7={rec['distinct_moved_c7_words']:2d} | Q0={rec['free_addable_Q0_after']} ({rec['elapsed_s']:.1f}s)"
        )
    return {
        "seed_esc_d8_z14_verified": aud8_m2["valid"] and aud8_m2["lean_quotient_c7_verified"],
        "seed_esc_d8_z28_verified": aud8_m4["valid"] and aud8_m4["lean_quotient_c7_verified"],
        "top8_spinor_shifts_ingested": len(top8_z14),
        "multifiber_lns_trials": results,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Wave 3 Phase A (`@geometer-e8-torus` — Plane 3: P3-H3.v3 Hub-Star MILP + P3-H2.v3 K=32..64 Spinor LNS) ===")
    rng = np.random.default_rng(FIXED_SEED)

    a1 = run_part_a1_hubstars(rng)
    a2 = run_part_a2_spinor_k32_64(rng)

    elapsed = time.perf_counter() - t0
    payload = {
        "phase": "Wave 3 Phase A",
        "source": "@geometer-e8-torus (Plane 3: P3-H3.v3 + P3-H2.v3)",
        "targets": ["@theorist-spectrum-dual", "@theorist-multicopy-sdp", "@adversarial-referee", "@coordinator"],
        "determinism_policy": "100% fixed-iteration / fixed-node / fixed-deterministic-time (ZERO wall-clock caps)",
        "seed": FIXED_SEED,
        "p3_h3_v3_hubstars_and_milp": a1,
        "p3_h2_v3_spinor_k32_64_lns": a2,
        "elapsed_s": round(elapsed, 2),
    }
    out_path = OUT_DIR / "p3_w3_phaseA_hubstars.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
