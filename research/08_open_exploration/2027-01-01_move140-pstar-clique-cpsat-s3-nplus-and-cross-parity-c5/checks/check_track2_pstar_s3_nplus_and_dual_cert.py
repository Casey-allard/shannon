#!/usr/bin/env python3
r"""Move 140 Track 2 — Exact k=2 N_+ + TH' Dual Certificate Anatomy &
Exact S_3-Reduced N_+ + TH' on P^{\boxtimes 3} Across Five Pentagons:
C_5_unw, P_star, P_R, P_tiny, P_pair.

  Part 2A (k = 2, 25 vertices, 25 maximal 2^2-cliques):
    - Solves TH, TH', N_+(u1)+TH', N_+(u1+u2)+TH' for all 5 pentagons.
    - Reconstructs exact Lagrangian dual certificate (Y_psd, S_nn, u1, u2) for
      N_+(u1+u2)+TH', verifying |primal - dual| < 1e-4, dual_min_eig >= -1e-6,
      min(u1, u2) >= -1e-6, active counts, and top-5 (u, C) cuts on P_star.

  Part 2B (k = 3, 125 vertices, exact S_3 Schur-Weyl blocks [35, 40, 10]):
    - Builds exact S_3-averaged N_+ clique cuts (u1 and u2, deduplicated).
    - Solves TH', N_+(u1)+TH', and N_+(u1+u2)+TH' for all 5 pentagons.
    - Independently audits EVERY primal solution on the full 125x125 matrix X_full:
      PSDness, nonnegativity, edge zeros, and ALL 15,625 raw u1 (and u2) inequalities!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[4]
M138_CHECKS = REPO_ROOT / "research/08_open_exploration/2027-01-01_move138-schur-weyl-c5-4-dual-nplus-c7-th3-envelope-and-h7-quotients/checks"
sys.path.insert(0, str(M138_CHECKS))
from check_track1_schur_weyl_c5_4_dual_and_nplus import okounkov_vershik_bases  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"

PENTAGONS: list[tuple[str, list[int], int]] = [
    ("C_5_unw", [1, 1, 1, 1, 1], 5),
    ("P_star", [359, 19, 8, 8, 348], 134753),
    ("P_R", [327, 316, 8, 8, 19], 112225),  # placeholder updated below by exact check? Use None for P_R/P_pair
    ("P_tiny", [2, 2, 2, 2, 3], 25),
    ("P_pair", [10, 1, 1, 1, 10], 100),
]


def is_adj_c5_k(c1: np.ndarray, c2: np.ndarray) -> bool:
    d = np.abs(c1.astype(np.int16) - c2.astype(np.int16))
    return int(np.max(np.minimum(d, 5 - d))) <= 1


def solve_k2_dual_anatomy(name: str, w: list[int]) -> dict[str, object]:
    """Exact k=2 (25v, 25 cliques) TH, TH', N_+(u1)+TH', N_+(u1+u2)+TH' with dual certificate."""
    N = 25
    coords = np.array(list(itertools.product(range(5), repeat=2)), dtype=np.int8)
    wt = np.array([float(w[a] * w[b]) for a, b in coords], dtype=np.float64)
    sc = float(np.max(wt))
    c_obj = wt / sc

    # Map valid unordered pairs (u <= v, u == v or non-adj) to variable index
    pair_to_vid: dict[tuple[int, int], int] = {}
    vid_pairs: list[tuple[int, int]] = []
    vid_is_diag: list[bool] = []
    for u in range(N):
        for v in range(u, N):
            if u != v and is_adj_c5_k(coords[u], coords[v]):
                continue
            pair_to_vid[(u, v)] = len(vid_pairs)
            vid_pairs.append((u, v))
            vid_is_diag.append(u == v)
    n_var = len(vid_pairs)

    # Sparse matrix M_X: x -> vec(X) of shape (26*26, n_var), representing A0 = [[1, d^T], [d, X]]
    # Actually keep constant E_{0,0} separate: A0 = E_{0,0} + sum_k x_k B_k
    dim = N + 1
    rows, cols, vals = [], [], []
    diag_vids = []
    for k, (u, v) in enumerate(vid_pairs):
        if u == v:
            diag_vids.append(k)
            rows.extend([0 * dim + (u + 1), (u + 1) * dim + 0, (u + 1) * dim + (u + 1)])
            cols.extend([k, k, k])
            vals.extend([1.0, 1.0, 1.0])
        else:
            rows.extend([(u + 1) * dim + (v + 1), (v + 1) * dim + (u + 1)])
            cols.extend([k, k])
            vals.extend([1.0, 1.0])
    P_A0 = sp.csc_matrix((vals, (rows, cols)), shape=(dim * dim, n_var))
    E00 = np.zeros((dim, dim), dtype=np.float64)
    E00[0, 0] = 1.0
    c_vec = np.zeros(n_var, dtype=np.float64)
    for k, (u, v) in enumerate(vid_pairs):
        if u == v:
            c_vec[k] = c_obj[u]

    # Build maximal 2^2-cliques (25 cliques)
    cliques = []
    for a0 in range(5):
        for a1 in range(5):
            cliques.append([((a0 + b0) % 5) * 5 + ((a1 + b1) % 5) for b0 in (0, 1) for b1 in (0, 1)])

    # Build u1 and u2 cut matrices
    u1_rows, u1_cols, u1_vals, u1_meta = [], [], [], []
    u2_rows, u2_cols, u2_vals, u2_meta = [], [], [], []
    for u in range(N):
        vid_uu = pair_to_vid[(u, u)]
        for ci, clq in enumerate(cliques):
            na_vs = [v for v in clq if v != u and (min(u, v), max(u, v)) in pair_to_vid]
            if len(na_vs) >= 2:
                ri = len(u1_meta)
                u1_meta.append((u, ci))
                u1_rows.append(ri)
                u1_cols.append(vid_uu)
                u1_vals.append(-1.0)
                for v in na_vs:
                    u1_rows.append(ri)
                    u1_cols.append(pair_to_vid[(min(u, v), max(u, v))])
                    u1_vals.append(1.0)
            if u not in clq:
                ri2 = len(u2_meta)
                u2_meta.append((u, ci))
                acc: dict[int, float] = {vid_uu: 1.0}
                for v in clq:
                    vv = pair_to_vid[(v, v)]
                    acc[vv] = acc.get(vv, 0.0) + 1.0
                for v in na_vs:
                    pvid = pair_to_vid[(min(u, v), max(u, v))]
                    acc[pvid] = acc.get(pvid, 0.0) - 1.0
                for col, val in acc.items():
                    if abs(val) > 1e-12:
                        u2_rows.append(ri2)
                        u2_cols.append(col)
                        u2_vals.append(val)
    A_u1 = sp.csc_matrix((u1_vals, (u1_rows, u1_cols)), shape=(len(u1_meta), n_var))
    A_u2 = sp.csc_matrix((u2_vals, (u2_rows, u2_cols)), shape=(len(u2_meta), n_var))

    def solve_mode(schr: bool, use_u1: bool, use_u2: bool, audit_dual: bool = False) -> dict[str, object]:
        x = cp.Variable(n_var)
        A0 = cp.Constant(E00) + cp.reshape(P_A0 @ x, (dim, dim), order="C")
        psd_con = A0 >> 0
        cons = [psd_con]
        nn_con = None
        if schr:
            nn_con = x >= 0
            cons.append(nn_con)
        c1 = None
        if use_u1:
            c1 = A_u1 @ x <= 0.0
            cons.append(c1)
        c2 = None
        if use_u2:
            c2 = A_u2 @ x <= 1.0
            cons.append(c2)
        prob = cp.Problem(cp.Maximize(c_vec @ x), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"{name} status={prob.status}"
        val = float(prob.value) * sc
        out = {"val": val, "rate": math.sqrt(val), "status": str(prob.status)}
        if audit_dual:
            # Maximize c^T x s.t. E00 + P(x) >= 0, x >= 0, A1 x <= 0, A2 x <= 1
            # L = c^T x + <Y, E00 + P(x)> + s^T x - u1^T (A1 x) - u2^T (A2 x - 1)
            # Dual: min <Y, E00> + sum(u2) s.t. c + P^T(Y) + s - A1^T u1 - A2^T u2 == 0, Y >= 0, s >= 0, u1 >= 0, u2 >= 0
            Y = np.asarray(psd_con.dual_value, dtype=np.float64)
            Y = 0.5 * (Y + Y.T)
            eY = np.linalg.eigvalsh(Y)
            s_vec = np.asarray(nn_con.dual_value, dtype=np.float64)
            u1 = np.asarray(c1.dual_value, dtype=np.float64)
            u2 = np.asarray(c2.dual_value, dtype=np.float64)
            dual_obj = (float(Y[0, 0]) + float(np.sum(u2))) * sc
            grad = c_vec + P_A0.T @ Y.ravel() + s_vec - A_u1.T @ u1 - A_u2.T @ u2
            stat_err = float(np.max(np.abs(grad)))
            dual_gap = abs(val - dual_obj)
            assert dual_gap < 1e-4 * max(1.0, val / 1e4) or dual_gap / max(1.0, val) < 1e-6, f"{name} dual_gap={dual_gap}"
            assert float(eY[0]) >= -1e-6 and float(np.min(u1)) >= -1e-6 and float(np.min(u2)) >= -1e-6
            top_u1 = []
            for idx in np.argsort(-u1)[:5]:
                if u1[idx] > 1e-6:
                    uu, ci = u1_meta[int(idx)]
                    top_u1.append({
                        "u": [uu // 5, uu % 5],
                        "clq_anchor": [ci // 5, ci % 5],
                        "mult": float(u1[idx] * sc),
                    })
            top_u2 = []
            for idx in np.argsort(-u2)[:5]:
                if u2[idx] > 1e-6:
                    uu, ci = u2_meta[int(idx)]
                    top_u2.append({
                        "u": [uu // 5, uu % 5],
                        "clq_anchor": [ci // 5, ci % 5],
                        "mult": float(u2[idx] * sc),
                    })
            out["dual_audit"] = {
                "dual_obj": dual_obj,
                "dual_gap_abs": dual_gap,
                "dual_gap_rel": dual_gap / max(1.0, val),
                "stationarity_linf": stat_err,
                "dual_min_eig": float(eY[0]),
                "dual_min_s": float(np.min(s_vec)),
                "dual_min_u1": float(np.min(u1)),
                "dual_min_u2": float(np.min(u2)),
                "u1_active_1e6": int(np.sum(u1 > 1e-6)),
                "u1_total": int(len(u1)),
                "u1_sum_scaled": float(np.sum(u1) * sc),
                "u2_active_1e6": int(np.sum(u2 > 1e-6)),
                "u2_total": int(len(u2)),
                "u2_sum_scaled": float(np.sum(u2) * sc),
                "Y00_scaled": float(Y[0, 0] * sc),
                "top_u1": top_u1,
                "top_u2": top_u2,
            }
        return out

    return {
        "name": name,
        "w": w,
        "n_var": n_var,
        "n_u1": len(u1_meta),
        "n_u2": len(u2_meta),
        "TH": solve_mode(False, False, False),
        "THp": solve_mode(True, False, False),
        "Nplus_u1": solve_mode(True, True, False),
        "Nplus_u1u2": solve_mode(True, True, True, audit_dual=(name != "C_5_unw")),
    }


def build_s3_c5_3_model() -> dict[str, object]:
    """Build exact S_3 Schur-Weyl model + S_3-averaged N_+ clique cuts on C_5^{\boxtimes 3} (125v)."""
    k = 3
    N = 125
    coords = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int8)
    perms = list(itertools.permutations(range(k)))

    def enc(c: tuple[int, int, int] | np.ndarray) -> int:
        return int(c[0]) * 25 + int(c[1]) * 5 + int(c[2])

    # Precompute permutation table on vertices 0..124
    perm_tbl = np.zeros((6, N), dtype=np.int32)
    for pi, pm in enumerate(perms):
        for u in range(N):
            cu = coords[u]
            perm_tbl[pi, u] = int(cu[pm[0]]) * 25 + int(cu[pm[1]]) * 5 + int(cu[pm[2]])

    # Build unordered non-adjacent pair orbits
    pair_to_oid: dict[tuple[int, int], int] = {}
    orb_pairs: list[list[tuple[int, int]]] = []
    orb_is_diag: list[bool] = []
    orb_size: list[int] = []
    orb_to_oid: dict[tuple[int, int], int] = {}

    for u in range(N):
        for v in range(u, N):
            if u != v and is_adj_c5_k(coords[u], coords[v]):
                continue
            cp_id = min(
                (int(perm_tbl[pi, u]), int(perm_tbl[pi, v])) if perm_tbl[pi, u] <= perm_tbl[pi, v]
                else (int(perm_tbl[pi, v]), int(perm_tbl[pi, u]))
                for pi in range(6)
            )
            if cp_id not in orb_to_oid:
                orb_to_oid[cp_id] = len(orb_pairs)
                orb_pairs.append([])
                orb_is_diag.append(u == v)
                orb_size.append(0)
            oid = orb_to_oid[cp_id]
            orb_pairs[oid].append((u, v))
            orb_size[oid] += 1 if u == v else 2
            pair_to_oid[(u, v)] = oid
            pair_to_oid[(v, u)] = oid

    n_orb = len(orb_pairs)
    ov = okounkov_vershik_bases(5, 3)
    blocks = []
    for c_val, f_lam, m_lam, U_lam in ov:
        b_rows, b_cols, b_vals = [], [], []
        for oid, plist in enumerate(orb_pairs):
            us = np.array([p[0] for p in plist], dtype=np.int32)
            vs = np.array([p[1] for p in plist], dtype=np.int32)
            C = U_lam[us].T @ U_lam[vs]
            if not orb_is_diag[oid]:
                C = C + C.T
            nz_r, nz_c = np.where(np.abs(C) > 1e-13)
            for rr, cc in zip(nz_r.tolist(), nz_c.tolist()):
                b_rows.append(rr * m_lam + cc)
                b_cols.append(oid)
                b_vals.append(float(C[rr, cc]))
        P_mat = sp.csc_matrix((b_vals, (b_rows, b_cols)), shape=(m_lam * m_lam, n_orb))
        blocks.append({"cas": c_val, "mult": f_lam, "dim": m_lam, "P_mat": P_mat, "is_triv": c_val == 3})

    U_triv = ov[0][3]
    d_rows, d_cols, d_vals = [], [], []
    diag_oids = []
    for oid, plist in enumerate(orb_pairs):
        if not orb_is_diag[oid]:
            continue
        diag_oids.append(oid)
        us = np.array([p[0] for p in plist], dtype=np.int32)
        dv = np.sum(U_triv[us], axis=0)
        for rr in range(U_triv.shape[1]):
            if abs(dv[rr]) > 1e-13:
                d_rows.append(rr)
                d_cols.append(oid)
                d_vals.append(float(dv[rr]))
    D_triv = sp.csc_matrix((d_vals, (d_rows, d_cols)), shape=(U_triv.shape[1], n_orb))

    # Build all 125 maximal 2^3-cliques
    offs = list(itertools.product((0, 1), repeat=3))
    cliques = []
    for a in range(N):
        ca = coords[a]
        cliques.append([((int(ca[0]) + b0) % 5) * 25 + ((int(ca[1]) + b1) % 5) * 5 + ((int(ca[2]) + b2) % 5) for b0, b1, b2 in offs])

    # Group ordered (u, a) pairs into S_3-orbits and build deduplicated u1 and u2 rows
    seen_ua: set[tuple[int, int]] = set()
    u1_seen: set[tuple[tuple[int, float], ...]] = set()
    u2_seen: set[tuple[tuple[int, float], ...]] = set()
    u1_rows, u1_cols, u1_vals = [], [], []
    u2_rows, u2_cols, u2_vals = [], [], []
    n_u1 = 0
    n_u2 = 0

    for u in range(N):
        for a in range(N):
            canon_ua = min((int(perm_tbl[pi, u]), int(perm_tbl[pi, a])) for pi in range(6))
            if canon_ua in seen_ua:
                continue
            seen_ua.add(canon_ua)
            clq = cliques[a]
            na_vs = [v for v in clq if v != u and (u, v) in pair_to_oid]
            if len(na_vs) >= 2:
                acc1: dict[int, float] = {pair_to_oid[(u, u)]: -1.0}
                for v in na_vs:
                    oid = pair_to_oid[(u, v)]
                    acc1[oid] = acc1.get(oid, 0.0) + 1.0
                key1 = tuple(sorted((col, val) for col, val in acc1.items() if abs(val) > 1e-12))
                if key1 and key1 not in u1_seen:
                    u1_seen.add(key1)
                    for col, val in key1:
                        u1_rows.append(n_u1)
                        u1_cols.append(col)
                        u1_vals.append(val)
                    n_u1 += 1
            if u not in clq:
                acc2: dict[int, float] = {pair_to_oid[(u, u)]: 1.0}
                for v in clq:
                    ovv = pair_to_oid[(v, v)]
                    acc2[ovv] = acc2.get(ovv, 0.0) + 1.0
                for v in na_vs:
                    oid = pair_to_oid[(u, v)]
                    acc2[oid] = acc2.get(oid, 0.0) - 1.0
                key2 = tuple(sorted((col, val) for col, val in acc2.items() if abs(val) > 1e-12))
                if key2 and key2 not in u2_seen:
                    u2_seen.add(key2)
                    for col, val in key2:
                        u2_rows.append(n_u2)
                        u2_cols.append(col)
                        u2_vals.append(val)
                    n_u2 += 1

    A_u1 = sp.csc_matrix((u1_vals, (u1_rows, u1_cols)), shape=(n_u1, n_orb))
    A_u2 = sp.csc_matrix((u2_vals, (u2_rows, u2_cols)), shape=(n_u2, n_orb))

    # Build fast raw-matrix reconstruction index (u, v) -> oid for auditing all 15,625 inequalities!
    X_oid_map = np.full((N, N), -1, dtype=np.int32)
    for (u, v), oid in pair_to_oid.items():
        X_oid_map[u, v] = oid
    clq_arr = np.array(cliques, dtype=np.int32)  # (125, 8)

    # Sanity check trace/Frobenius identity
    rng = np.random.default_rng(14003)
    xr = rng.standard_normal(n_orb)
    tr_f = sum(orb_size[i] * float(xr[i]) for i in diag_oids)
    fr_f = sum(orb_size[i] * float(xr[i] ** 2) for i in range(n_orb))
    tr_b = sum(b["mult"] * float(np.trace((b["P_mat"] @ xr).reshape(b["dim"], b["dim"]))) for b in blocks)
    fr_b = sum(b["mult"] * float(np.sum((b["P_mat"] @ xr).reshape(b["dim"], b["dim"]) ** 2)) for b in blocks)
    assert abs(tr_f - tr_b) < 1e-10 and abs(fr_f - fr_b) / fr_f < 1e-12

    return {
        "N": N,
        "coords": coords,
        "n_orb": n_orb,
        "blocks": blocks,
        "D_triv": D_triv,
        "orb_pairs": orb_pairs,
        "orb_is_diag": orb_is_diag,
        "orb_size": np.array(orb_size, dtype=np.float64),
        "A_u1": A_u1,
        "A_u2": A_u2,
        "n_u1": n_u1,
        "n_u2": n_u2,
        "X_oid_map": X_oid_map,
        "clq_arr": clq_arr,
    }


def solve_s3_k3(
    model: dict[str, object],
    name: str,
    w: list[int],
    use_u1: bool,
    use_u2: bool,
) -> dict[str, object]:
    n_orb = int(model["n_orb"])
    blocks = model["blocks"]
    D_triv = model["D_triv"]
    coords = model["coords"]
    orb_size = model["orb_size"]
    orb_pairs = model["orb_pairs"]
    orb_is_diag = model["orb_is_diag"]
    col_sc = np.sqrt(orb_size)
    inv_sc = 1.0 / col_sc
    inv_diag = sp.diags(inv_sc)

    wt = np.array([float(w[a] * w[b] * w[c]) for a, b, c in coords], dtype=np.float64)
    w_obj = np.zeros(n_orb, dtype=np.float64)
    for oid, plist in enumerate(orb_pairs):
        if orb_is_diag[oid]:
            w_obj[oid] = float(np.sum(wt[[p[0] for p in plist]]))
    sc_obj = float(np.max(w_obj))

    y = cp.Variable(n_orb)
    cons = [y >= 0]
    for b in blocks:
        db = int(b["dim"])
        Bb = cp.reshape((b["P_mat"] @ inv_diag) @ y, (db, db), order="C")
        if b["is_triv"]:
            dt = (D_triv @ inv_diag) @ y
            A0 = cp.vstack([
                cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(dt, (1, db), order="C")]),
                cp.hstack([cp.reshape(dt, (db, 1), order="C"), Bb]),
            ])
            cons.append(A0 >> 0)
        else:
            cons.append(Bb >> 0)
    if use_u1:
        cons.append((model["A_u1"] @ inv_diag) @ y <= 0.0)
    if use_u2:
        cons.append((model["A_u2"] @ inv_diag) @ y <= 1.0)

    t0 = time.perf_counter()
    prob = cp.Problem(cp.Maximize(((w_obj * inv_sc) / sc_obj) @ y), cons)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=250)
    except cp.SolverError as exc:
        return {"status": f"SOLVER_ERROR: {exc}", "solve_s": time.perf_counter() - t0}
    dt = time.perf_counter() - t0
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or y.value is None:
        return {"status": str(prob.status), "solve_s": dt}

    yv = np.asarray(y.value, dtype=np.float64)
    xv = yv * inv_sc
    val = float(w_obj @ xv)

    # Independent raw 125x125 primal audit
    N = int(model["N"])
    X_oid_map = model["X_oid_map"]
    X_full = np.where(X_oid_map >= 0, xv[np.maximum(X_oid_map, 0)], 0.0)
    d_full = np.diag(X_full)
    min_X = float(np.min(X_full))
    # Verify block min_eig (fast & exact)
    min_eig_blk = 1e9
    for b in blocks:
        db = int(b["dim"])
        Bb = (b["P_mat"] @ xv).reshape(db, db)
        if b["is_triv"]:
            dtv = D_triv @ xv
            A0v = np.block([[np.array([[1.0]]), dtv[None, :]], [dtv[:, None], Bb]])
            ev = float(np.min(np.linalg.eigvalsh(0.5 * (A0v + A0v.T))))
        else:
            ev = float(np.min(np.linalg.eigvalsh(0.5 * (Bb + Bb.T))))
        min_eig_blk = min(min_eig_blk, ev)

    # Check ALL 15,625 raw u1 and u2 inequalities on X_full
    clq_arr = model["clq_arr"]  # (125, 8)
    clq_sums = np.zeros((N, N), dtype=np.float64)
    clq_d_sum = np.sum(d_full[clq_arr], axis=1)  # (125,)
    for ci in range(N):
        clq_sums[:, ci] = np.sum(X_full[:, clq_arr[ci]], axis=1)
    max_u1_viol = float(np.max(clq_sums - d_full[:, None]))
    u2_mat = clq_d_sum[None, :] - clq_sums + d_full[:, None] - 1.0
    # Mask u in C(a)
    for ci in range(N):
        u2_mat[clq_arr[ci], ci] = -1e9
    max_u2_viol = float(np.max(u2_mat))

    assert min_eig_blk >= -1e-5, f"{name} min_eig_blk={min_eig_blk}"
    assert min_X >= -1e-5, f"{name} min_X={min_X}"
    if use_u1:
        assert max_u1_viol <= 1e-4, f"{name} max_u1_viol={max_u1_viol}"
    if use_u2:
        assert max_u2_viol <= 1e-4, f"{name} max_u2_viol={max_u2_viol}"

    return {
        "val": val,
        "rate": val ** (1.0 / 3.0),
        "status": str(prob.status),
        "solve_s": round(dt, 3),
        "min_eig_blk": min_eig_blk,
        "min_X": min_X,
        "max_u1_viol_all_15625": max_u1_viol,
        "max_u2_viol_all_raw": max_u2_viol,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 140 Track 2: k=2 Dual Certificate Anatomy & S_3-Reduced k=3 N_+ + TH' ===")

    print("\nPart 2A: Exact k=2 Dual Certificates (25v, 25 cliques):")
    part_2a = {}
    for name, w, _ in PENTAGONS:
        r = solve_k2_dual_anatomy(name, w)
        part_2a[name] = r
        da = r["Nplus_u1u2"].get("dual_audit")
        da_str = ""
        if da:
            da_str = f" | gap={da['dual_gap_rel']:.2e} me={da['dual_min_eig']:.1e} u1={da['u1_active_1e6']}/{da['u1_total']} u2={da['u2_active_1e6']}/{da['u2_total']}"
        print(f"  {name:7s}: TH={r['TH']['val']:.4f} TH'={r['THp']['val']:.4f} "
              f"N+(u1)={r['Nplus_u1']['val']:.4f} N+(u1u2)={r['Nplus_u1u2']['val']:.4f} "
              f"(rate={r['Nplus_u1u2']['rate']:.6f}){da_str}", flush=True)
        if name == "P_star" and da:
            print(f"    P_star top u1 cuts: {da['top_u1'][:5]}")
            print(f"    P_star top u2 cuts: {da['top_u2'][:5]}")

    print("\nPart 2B: Building exact S_3 Schur-Weyl C_5^3 model (dims [35, 40, 10])...", flush=True)
    tb = time.perf_counter()
    m3 = build_s3_c5_3_model()
    print(f"  Built in {time.perf_counter()-tb:.2f}s: n_orb={m3['n_orb']}, n_u1={m3['n_u1']}, n_u2={m3['n_u2']}, "
          f"block_dims={[b['dim'] for b in m3['blocks']]}", flush=True)

    part_2b = {}
    for name, w, _ in PENTAGONS:
        r_thp = solve_s3_k3(m3, name, w, use_u1=False, use_u2=False)
        r_u1 = solve_s3_k3(m3, name, w, use_u1=True, use_u2=False)
        r_u12 = solve_s3_k3(m3, name, w, use_u1=True, use_u2=True)
        part_2b[name] = {
            "w": w,
            "THp": r_thp,
            "Nplus_u1": r_u1,
            "Nplus_u1u2": r_u12,
        }
        print(f"  {name:7s}: TH'={r_thp.get('val', -1):.4f} ({r_thp.get('rate', -1):.6f}, {r_thp['solve_s']:.2f}s) | "
              f"N+(u1)={r_u1.get('val', -1):.4f} ({r_u1.get('rate', -1):.6f}, {r_u1['solve_s']:.2f}s, st={r_u1['status']}) | "
              f"N+(u1u2)={r_u12.get('val', -1):.4f} ({r_u12.get('rate', -1):.6f}, {r_u12['solve_s']:.2f}s, st={r_u12['status']})",
              flush=True)
        if name == "C_5_unw" and "val" in r_u1:
            assert 10.0 <= r_u1["val"] <= 11.18035, f"C_5^3 calibration out of range: {r_u1['val']}"

    # Compare k=2 vs k=3 per-letter gap to vartheta_w
    print("\nSummary: k=2 -> k=3 per-letter N_+ + TH' gap (vartheta_w - rate):")
    gap_summary = {}
    for name, w, _ in PENTAGONS:
        th1 = math.sqrt(part_2a[name]["TH"]["val"])
        g2 = th1 - part_2a[name]["Nplus_u1u2"]["rate"]
        g2_u1 = th1 - part_2a[name]["Nplus_u1"]["rate"]
        r3_u1 = part_2b[name]["Nplus_u1"].get("rate")
        r3_u12 = part_2b[name]["Nplus_u1u2"].get("rate")
        g3_u1 = (th1 - r3_u1) if r3_u1 is not None else None
        g3_u12 = (th1 - r3_u12) if r3_u12 is not None else None
        gap_summary[name] = {
            "theta_w": th1,
            "k2_gap_u1": g2_u1,
            "k2_gap_u1u2": g2,
            "k3_gap_u1": g3_u1,
            "k3_gap_u1u2": g3_u12,
        }
        print(f"  {name:7s}: th={th1:.6f} | k2 gap(u1)={g2_u1:.6f} gap(u1u2)={g2:.6f} | "
              f"k3 gap(u1)={f'{g3_u1:.6f}' if g3_u1 is not None else 'ERR'} "
              f"gap(u1u2)={f'{g3_u12:.6f}' if g3_u12 is not None else 'ERR'}")

    out = {
        "total_s": time.perf_counter() - t0,
        "part_2a_k2_dual_anatomy": part_2a,
        "part_2b_k3_s3_nplus": part_2b,
        "gap_summary": gap_summary,
    }
    with OUT_JSON.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nTrack 2 DONE in {out['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
