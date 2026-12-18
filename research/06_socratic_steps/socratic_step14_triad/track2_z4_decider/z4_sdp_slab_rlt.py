#!/usr/bin/env python3
"""Step 14 Track 2A — Exact N/H-Block-Diagonalized Schrijver-Moment + Geometric-RLT SDP on Z4_H150_152_4D!
Tests the exact hierarchy on the 566-vertex, |N/H|=16 symmetry-reduced moment matrix M = [[1, x^T], [x, Y]] >> 0:
  Stage 0: Pure Schrijver theta' (exact check against Stage 22/23!)
  Stage 1: Moment M >> 0 + ALL 3,056 cliques + slab3 + slab2 + tube1 + 1-slice (linear!)
  Stage 2: + Exact Vertex-RLT on slab3 & 1-slice (a^T Y_{:,v} <= b x_v and a^T (x - Y_{:,v}) <= b(1-x_v))
             + Pairwise Quadratic RLT ((b1 - a1^T x)(b2 - a2^T x) >= 0 and a1^T Y a2 <= b1 b2)!
  Stage 3: + Exact Vertex-RLT on ALL 233 clique orbits (sum_{u in C} Y_{uv} <= x_v) & slab2!
Verifies EVERY single constraint against the known 26-IS witness wit26 (soundness check)!
If Stage 1/2/3 drops < 27.0000 -> ONE-SHOT GLOBAL DUAL SDP PROOF of alpha(Z4_H150_152_4D) = 26 EXACT!
Strictly -B -W error clean!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

import cvxpy as cp
import numpy as np
from scipy.sparse import coo_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from z4_cut_supercharge import build_orb_pts_exact

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    orb_pts = build_orb_pts_exact()
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]

    # Build exact 1-slice cuts (proved OPTIMAL in z4_cut_supercharge.py: <= 15 (gcd 2), 30, 30, 16)
    slice1_cuts = []
    for t, g, ub in [(0, 2, 15), (1, 1, 30), (2, 1, 30), (3, 1, 16)]:
        for ax in range(4):
            for tv in sorted({t, (-t) % 7}):
                ea = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                ea = [(u, c // g) for u, c in ea if c > 0]
                slice1_cuts.append((ea, ub))

    # Verify N/H group (16 perms) preserves edges
    assert len(perms) == 16
    for pm in perms:
        for u in range(n):
            for v in adj[u]:
                assert pm[v] in adj[pm[u]]

    # 1. Exact pair orbits under N/H (diag + nonedge + edge)
    pair_to_oid = {}
    pair_orbs = []  # (is_diag, is_edge, list of (u, v) with u <= v)
    for u in range(n):
        for v in range(u, n):
            if (u, v) in pair_to_oid:
                continue
            oid = len(pair_orbs)
            orb = sorted({(min(pm[u], pm[v]), max(pm[u], pm[v])) for pm in perms})
            for p in orb:
                pair_to_oid[p] = oid
            pair_orbs.append((u == v, (v in adj[u]), orb))

    diag_oids = [i for i, (d_, e_, _) in enumerate(pair_orbs) if d_]
    nonedge_oids = [i for i, (d_, e_, _) in enumerate(pair_orbs) if (not d_) and (not e_)]
    active_oids = diag_oids + nonedge_oids
    oid_to_var = {oid: i for i, oid in enumerate(active_oids)}
    n_diag = len(diag_oids)
    n_vars = len(active_oids)
    assert n_diag == 52
    print(f"Z4 N/H pair orbits: diag={n_diag}, nonedge={len(nonedge_oids)}, active_vars={n_vars} ({time.time()-t0:.2f}s)", flush=True)

    # Map every vertex u -> its diag var index, and every unordered pair (u, v) -> var index (or -1 if edge)
    v_to_dvar = np.array([oid_to_var[pair_to_oid[(u, u)]] for u in range(n)], dtype=np.int32)
    pair_var = np.full((n, n), -1, dtype=np.int32)
    for vi, oid in enumerate(active_oids):
        for u, v in pair_orbs[oid][2]:
            pair_var[u, v] = vi
            pair_var[v, u] = vi

    # Compute exact N/H-averaged moment vector y_wit26 for SOUNDNESS CHECK!
    x_w = np.zeros(n, dtype=np.float64)
    x_w[wit26] = 1.0
    Y_w_avg = np.zeros((n, n), dtype=np.float64)
    for pm in perms:
        xp = x_w[pm]
        Y_w_avg += np.outer(xp, xp)
    Y_w_avg /= len(perms)
    y_wit = np.zeros(n_vars, dtype=np.float64)
    for vi, oid in enumerate(active_oids):
        u0, v0 = pair_orbs[oid][2][0]
        y_wit[vi] = Y_w_avg[u0, v0]
    orb_sz = np.array([len(pair_orbs[oid][2]) for oid in diag_oids], dtype=np.float64)
    assert abs(float(orb_sz @ y_wit[:n_diag]) - 26.0) < 1e-10, "y_wit sum != 26!"
    print(f"  [SOUNDNESS] y_wit26 sum = {orb_sz @ y_wit[:n_diag]:.6f} (exact 26!)", flush=True)

    # 2. Exact real isotypic block-diagonalization of N/H (separating trivial block B_0 explicitly!)
    # Trivial block B_0 (n x 52): normalized indicator vectors of the 52 vertex orbits!
    B0 = np.zeros((n, n_diag), dtype=np.float64)
    for k, oid in enumerate(diag_oids):
        us = [u for u, _ in pair_orbs[oid][2]]
        B0[us, k] = 1.0 / math.sqrt(len(us))
    # Orthogonal complement of B0 via random symmetrized commutant matrix projected onto (I - B0 B0^T)
    P_perp = np.eye(n) - B0 @ B0.T
    rng = np.random.default_rng(202614)
    C_rand = np.zeros((n, n), dtype=np.float64)
    for k in range(len(pair_orbs)):
        w = rng.normal()
        for u, v in pair_orbs[k][2]:
            C_rand[u, v] += w
            if u != v:
                C_rand[v, u] += w
    C_perp = P_perp @ C_rand @ P_perp
    C_perp = 0.5 * (C_perp + C_perp.T)
    evals, evecs = np.linalg.eigh(C_perp)
    # Remove the 52 zero eigenvalues corresponding to B0!
    nz_mask = np.abs(evals) > 1e-5
    ev_nz = evals[nz_mask]
    vec_nz = evecs[:, nz_mask]
    assert vec_nz.shape[1] == n - n_diag

    # Also check: inside C_perp, group by exact commutant? Wait: N/H is order 16 -> let's check if abelian or D_8/Q_8!
    # Wait: generic C_rand in the centralizer algebra End_G(R^n) has DISTINCT eigenvalues on distinct irreps,
    # and if an irrep has dim d_i > 1, a symmetric matrix in End_G(R^n) has eigenvalue multiplicity d_i!
    # Even simpler: verify B_r^T A_k B_s == 0 for r != s across all active_oids!
    # Better: use the exact group-ring center Z(R[G]) = span of conjugacy-class sums to split into isotypic components!
    perm_mats = []
    for pm in perms:
        P = np.zeros((n, n), dtype=np.float64)
        P[pm, np.arange(n)] = 1.0
        perm_mats.append(P)
    # Conjugacy classes of N/H
    # First check if abelian
    is_ab = all(np.array_equal(pm1 @ pm2, pm2 @ pm1) for pm1 in perm_mats for pm2 in perm_mats)
    # Build random element of CENTER of R[G]: sum_g P_g R P_g^T? No: sum_{g in G} P_g (P_h) P_g^{-1} for random h!
    Z_rand = np.zeros((n, n), dtype=np.float64)
    for Ph in perm_mats:
        w = rng.normal()
        # conjugacy class sum of Ph + Ph^T (symmetric central element!)
        cls_sum = np.zeros((n, n), dtype=np.float64)
        for Pg in perm_mats:
            cls_sum += Pg @ Ph @ Pg.T
        Z_rand += w * (cls_sum + cls_sum.T)
    Z_perp = P_perp @ Z_rand @ P_perp
    Z_perp = 0.5 * (Z_perp + Z_perp.T)
    ze, zv = np.linalg.eigh(Z_perp)
    # Keep eigenvectors orthogonal to B0 (check ||B0^T v|| < 1e-6)
    keep = np.linalg.norm(B0.T @ zv, axis=0) < 1e-6
    ze_k = ze[keep]
    zv_k = zv[:, keep]
    assert zv_k.shape[1] == n - n_diag

    blocks = [B0]
    idx = 0
    while idx < len(ze_k):
        j = idx + 1
        while j < len(ze_k) and abs(ze_k[j] - ze_k[idx]) < 1e-4:
            j += 1
        blocks.append(zv_k[:, idx:j])
        idx = j
    # Check if any block is a 2D irrep (multiplicity 2 copy -> can halve via a random non-central element of R[G]!)
    # First check cross-block leakage on a random G-invariant matrix
    Q_all = np.hstack(blocks)
    M_test = Q_all.T @ C_rand @ Q_all
    off_norm = 0.0
    pos = 0
    for B in blocks:
        db = B.shape[1]
        M_test[pos:pos + db, pos:pos + db] = 0.0
        pos += db
    off_norm = float(np.max(np.abs(M_test)))
    assert off_norm < 1e-7, f"Block-diagonalization leakage {off_norm}!"
    print(f"  N/H abelian={is_ab} | exact isotypic blocks ({len(blocks)}): {[b.shape[1] for b in blocks]} (max_leak={off_norm:.2e})", flush=True)

    # Check if big blocks (>= 80) come from 2D real irreps of non-abelian order-16 group -> split in half!
    # For a 2D real irrep, an element of R[G] (like a reflection P_h + P_h^T) has eigenvalues +lambda, -lambda on the 2 copies!
    refined_blocks = [blocks[0]]
    for B in blocks[1:]:
        if B.shape[1] <= 80:
            refined_blocks.append(B)
            continue
        # Try splitting using a symmetric element of R[G] (which commutes with ALL G-invariant matrices A_k?
        # CAREFUL: A_k commutes with R[G] (P_g A_k P_g^T = A_k)! So ANY symmetric element S in R[G] commutes with ALL A_k!!
        # Therefore the eigenspaces of S = sum w_g (P_g + P_g^T) inside B are ALWAYS invariant under ALL A_k,
        # AND identical copies of a 2D irrep give IDENTICAL PSD blocks (we only need ONE copy!)!!
        S_g = np.zeros((n, n), dtype=np.float64)
        for Pg in perm_mats:
            S_g += rng.normal() * (Pg + Pg.T)
        S_sub = B.T @ S_g @ B
        S_sub = 0.5 * (S_sub + S_sub.T)
        se, sv = np.linalg.eigh(S_sub)
        sub_b = []
        ii = 0
        while ii < len(se):
            jj = ii + 1
            while jj < len(se) and abs(se[jj] - se[ii]) < 1e-4:
                jj += 1
            sub_b.append(B @ sv[:, ii:jj])
            ii = jj
        # Verify ZERO leakage between sub_b on C_rand!
        Q_s = np.hstack(sub_b)
        Mt = Q_s.T @ C_rand @ Q_s
        pp = 0
        for sb in sub_b:
            d = sb.shape[1]; Mt[pp:pp + d, pp:pp + d] = 0.0; pp += d
        assert float(np.max(np.abs(Mt))) < 1e-7
        # If two sub-blocks are isomorphic copies (same dim & identical spectrum on C_rand), keep ONLY ONE!
        kept = []
        kept_specs = []
        for sb in sub_b:
            sp = np.sort(np.linalg.eigvalsh(sb.T @ C_rand @ sb))
            if any(len(sp) == len(ks) and np.max(np.abs(sp - ks)) < 1e-5 for ks in kept_specs):
                continue
            kept.append(sb)
            kept_specs.append(sp)
        refined_blocks.extend(kept)

    print(f"  Refined unique PSD blocks ({len(refined_blocks)}): {[b.shape[1] for b in refined_blocks]} ({time.time()-t0:.2f}s)", flush=True)

    # 3. Build CVXPY moment matrix constraints on y (n_vars):
    #    y[0..51] = diagonal entries x_u (one per vertex orbit), y[52..n_vars-1] = non-edge Y_uv!
    y = cp.Variable(n_vars)
    obj_expr = orb_sz @ y[:n_diag]

    # Precompute block projections M_blk @ y = vec(B^T Y B)
    psd_cons = []
    # Block 0 (trivial block): [[1, (B0^T x)^T], [B0^T x, B0^T Y B0]] >> 0!
    # Note: (B0^T x)_k = sqrt(|O_k|) * y[k]!
    d0 = refined_blocks[0].shape[1]
    assert d0 == n_diag
    M0 = np.zeros((d0 * d0, n_vars), dtype=np.float64)
    for vi, oid in enumerate(active_oids):
        is_d, _, orb = pair_orbs[oid]
        if is_d:
            us = [u for u, _ in orb]
            Bu = B0[us, :]
            acc = Bu.T @ Bu
        else:
            us = [u for u, v in orb]; vs = [v for u, v in orb]
            tmp = B0[us, :].T @ B0[vs, :]
            acc = tmp + tmp.T
        M0[:, vi] = acc.reshape(-1)
    Y0_expr = cp.reshape(M0 @ y, (d0, d0), order="C")
    x0_vec = cp.multiply(np.sqrt(orb_sz), y[:n_diag])
    M_top = cp.bmat([[np.ones((1, 1)), cp.reshape(x0_vec, (1, d0), order="C")],
                     [cp.reshape(x0_vec, (d0, 1), order="C"), Y0_expr]])
    psd_cons.append(M_top >> 0)

    # Verify M_top(y_wit) >> 0!
    Y0_w = (M0 @ y_wit).reshape(d0, d0)
    x0_w = np.sqrt(orb_sz) * y_wit[:n_diag]
    M_top_w = np.block([[np.ones((1, 1)), x0_w[None, :]], [x0_w[:, None], Y0_w]])
    assert float(np.min(np.linalg.eigvalsh(M_top_w))) >= -1e-9

    # Non-trivial blocks B_r: B_r^T Y B_r >> 0!
    for B in refined_blocks[1:]:
        db = B.shape[1]
        Mb = np.zeros((db * db, n_vars), dtype=np.float64)
        for vi, oid in enumerate(active_oids):
            is_d, _, orb = pair_orbs[oid]
            if is_d:
                us = [u for u, _ in orb]
                acc = B[us, :].T @ B[us, :]
            else:
                us = [u for u, v in orb]; vs = [v for u, v in orb]
                tmp = B[us, :].T @ B[vs, :]
                acc = tmp + tmp.T
            Mb[:, vi] = acc.reshape(-1)
        assert float(np.min(np.linalg.eigvalsh((Mb @ y_wit).reshape(db, db)))) >= -1e-9
        psd_cons.append(cp.reshape(Mb @ y, (db, db), order="C") >> 0)

    # Basic box / Schrijver / binary RLT inequalities:
    # 0 <= y[vi] <= y[dvar(u)] and y[dvar(u)] + y[dvar(v)] - y[vi] <= 1!
    rows_b, cols_b, vals_b, rhs_b = [], [], [], []
    ci = 0
    for vi in range(n_diag, n_vars):
        u0, v0 = pair_orbs[active_oids[vi]][2][0]
        du, dv = int(v_to_dvar[u0]), int(v_to_dvar[v0])
        # y[vi] - y[du] <= 0
        rows_b += [ci, ci]; cols_b += [vi, du]; vals_b += [1.0, -1.0]; rhs_b.append(0.0); ci += 1
        if dv != du:
            rows_b += [ci, ci]; cols_b += [vi, dv]; vals_b += [1.0, -1.0]; rhs_b.append(0.0); ci += 1
        # y[du] + y[dv] - y[vi] <= 1
        if du == dv:
            rows_b += [ci, ci]; cols_b += [du, vi]; vals_b += [2.0, -1.0]; rhs_b.append(1.0); ci += 1
        else:
            rows_b += [ci, ci, ci]; cols_b += [du, dv, vi]; vals_b += [1.0, 1.0, -1.0]; rhs_b.append(1.0); ci += 1
    A_box = coo_matrix((vals_b, (rows_b, cols_b)), shape=(ci, n_vars)).tocsc()
    b_box = np.array(rhs_b, dtype=np.float64)
    assert float(np.max(A_box @ y_wit - b_box)) <= 1e-9

    # Helper to build deduplicated sparse linear constraint matrix A y <= b + verify against y_wit!
    def build_lin_matrix(cut_list):
        """cut_list: list of (dict var_idx -> coeff, rhs)."""
        seen_rows = {}
        rr, cc, vv, bb = [], [], [], []
        idx_r = 0
        for d_c, rhs in cut_list:
            items = tuple(sorted((k, round(float(v), 10)) for k, v in d_c.items() if abs(v) > 1e-11))
            if not items:
                assert rhs >= -1e-9
                continue
            if items in seen_rows:
                old_i = seen_rows[items]
                if rhs < bb[old_i]:
                    bb[old_i] = float(rhs)
                continue
            seen_rows[items] = idx_r
            for k, v in items:
                rr.append(idx_r); cc.append(k); vv.append(v)
            bb.append(float(rhs))
            idx_r += 1
        if idx_r == 0:
            return None, None
        A = coo_matrix((vv, (rr, cc)), shape=(idx_r, n_vars)).tocsc()
        b = np.array(bb, dtype=np.float64)
        viol = float(np.max(A @ y_wit - b))
        assert viol <= 1e-8, f"SOUNDNESS VIOLATION on y_wit: max viol = {viol}"
        return A, b

    # Stage 0: Pure Moment Schrijver SDP (check against Stage 22 theta'!)
    print(f"\n--- STAGE 0: Pure Moment Schrijver SDP (M >> 0, y >= 0, binary box) ---", flush=True)
    p0 = cp.Problem(cp.Maximize(obj_expr), psd_cons + [y >= 0, y[:n_diag] <= 1, A_box @ y <= b_box])
    p0.solve(solver=cp.CLARABEL, verbose=False)
    print(f"  STAGE 0 = {float(p0.value):.6f} (status={p0.status}, {time.time()-t0:.1f}s)", flush=True)

    # Stage 1: Add LINEAR cliques + slab3 + slab2 + tube1 + 1-slice!
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_linear_cuts = clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts + slice1_cuts
    lin_rows = []
    for ents, rhs in all_linear_cuts:
        d = {}
        for u, c in ents:
            du = int(v_to_dvar[u])
            d[du] = d.get(du, 0.0) + float(c)
        lin_rows.append((d, float(rhs)))
    A_lin, b_lin = build_lin_matrix(lin_rows)
    print(f"\n--- STAGE 1: + {A_lin.shape[0]} Unique Linear Cuts (cliques + slab3/2/tube1/1-slice) ---", flush=True)
    t1 = time.time()
    p1 = cp.Problem(cp.Maximize(obj_expr), psd_cons + [y >= 0, y[:n_diag] <= 1, A_box @ y <= b_box, A_lin @ y <= b_lin])
    p1.solve(solver=cp.CLARABEL, verbose=False)
    print(f"  STAGE 1 = {float(p1.value):.6f} (status={p1.status}, {time.time()-t1:.2f}s)", flush=True)

    # Stage 2: Add EXACT VERTEX-RLT + PAIRWISE QUADRATIC RLT on slab3 + 1-slice + cliques!!
    # First: Vertex-RLT on ALL slab3 (8) + 1-slice (28) + ALL slab2 (76) against all 52 vertex-orbit reps!
    # Wait: for each linear cut (a^T x <= b) and each vertex v:
    #   (i)  sum_u a_u Y_{uv} - b x_v <= 0
    #   (ii) sum_u a_u (x_u - Y_{uv}) + b x_v <= b
    # Since Y is N/H-invariant, we only need ONE representative cut per N/H-orbit of cuts, multiplied by ALL 566 v?
    # Even simpler: multiply EVERY cut in slab3 + 1-slice (36 cuts) by EVERY vertex orbit rep?
    # Wait: CAREFUL! If you only pick one v in orbit O_k, different vertices in O_k see the cut differently!
    # So pick ONE representative cut per N/H-orbit of cuts (only 4 slab3 reps + 4 1-slice reps!), and multiply by ALL 566 vertices v!
    # Wait: multiplying by ALL 566 vertices v gives at most 8 * 566 = 4,528 rows, which deduplicate cleanly via N/H!
    rlt_rows = []
    rep_cuts_major = slab3_cuts[:4] + [slice1_cuts[0], slice1_cuts[4], slice1_cuts[12], slice1_cuts[20]]
    # Verify those 4 slice1_cuts are indeed t=0,1,2,3 on ax=0!
    rep_slice1 = []
    for t, g, ub in [(0, 2, 15), (1, 1, 30), (2, 1, 30), (3, 1, 16)]:
        ea = [(u, sum(1 for p in orb_pts[u] if p[0] == t)) for u in range(n)]
        ea = [(u, c // g) for u, c in ea if c > 0]
        rep_slice1.append((ea, ub))
    rep_cuts_major = slab3_cuts[:4] + rep_slice1

    for ents, b in rep_cuts_major:
        for v in range(n):
            dv = int(v_to_dvar[v])
            # (i) sum_u c_u Y_{u,v} - b x_v <= 0
            d1 = {dv: -float(b)}
            # (ii) sum_u c_u x_u - sum_u c_u Y_{u,v} + b x_v <= b
            d2 = {dv: float(b)}
            for u, c in ents:
                du = int(v_to_dvar[u])
                pv = int(pair_var[u, v])
                d2[du] = d2.get(du, 0.0) + float(c)
                if pv >= 0:
                    d1[pv] = d1.get(pv, 0.0) + float(c)
                    d2[pv] = d2.get(pv, 0.0) - float(c)
            rlt_rows.append((d1, 0.0))
            rlt_rows.append((d2, float(b)))

    # Pairwise quadratic RLT across ALL 36 major cuts (8 slab3 + 28 1-slice):
    #   (b1 - a1^T x)(b2 - a2^T x) >= 0  <=>  b1 a2^T x + b2 a1^T x - a1^T Y a2 <= b1 b2
    #   AND a1^T Y a2 <= b1 b2!
    all_major = slab3_cuts + slice1_cuts
    for i in range(len(all_major)):
        e1, b1 = all_major[i]
        for j in range(i, len(all_major)):
            e2, b2 = all_major[j]
            d_prod = {}
            d_slack = {}
            for u, c1 in e1:
                du = int(v_to_dvar[u])
                d_slack[du] = d_slack.get(du, 0.0) + float(b2 * c1)
            for v, c2 in e2:
                dv = int(v_to_dvar[v])
                d_slack[dv] = d_slack.get(dv, 0.0) + float(b1 * c2)
            for u, c1 in e1:
                for v, c2 in e2:
                    pv = int(pair_var[u, v])
                    if pv >= 0:
                        w12 = float(c1 * c2)
                        d_prod[pv] = d_prod.get(pv, 0.0) + w12
                        d_slack[pv] = d_slack.get(pv, 0.0) - w12
            rlt_rows.append((d_prod, float(b1 * b2)))
            rlt_rows.append((d_slack, float(b1 * b2)))

    A_rlt2, b_rlt2 = build_lin_matrix(rlt_rows)
    print(f"\n--- STAGE 2: + {A_rlt2.shape[0]} Unique Slab3/1-Slice Vertex-RLT & Quadratic-RLT Cuts ---", flush=True)
    t2 = time.time()
    p2 = cp.Problem(cp.Maximize(obj_expr), psd_cons + [y >= 0, y[:n_diag] <= 1, A_box @ y <= b_box, A_lin @ y <= b_lin, A_rlt2 @ y <= b_rlt2])
    p2.solve(solver=cp.CLARABEL, verbose=False)
    val2 = float(p2.value)
    print(f"  STAGE 2 = {val2:.6f} (status={p2.status}, {time.time()-t2:.2f}s)", flush=True)

    # Stage 3: Add EXACT VERTEX-RLT on ALL 233 N/H-orbits of maximal cliques (sum_{u in C} Y_{uv} <= x_v)
    #          + ALL N/H-orbits of slab2 & tube1!
    # Wait: first check how many unique clique-orbit reps exist!
    clq_seen = set()
    clq_reps = []
    for clq in cliques:
        cs = tuple(sorted(clq))
        if cs in clq_seen:
            continue
        clq_reps.append(cs)
        for pm in perms:
            clq_seen.add(tuple(sorted(pm[u] for u in cs)))
    print(f"\n  Unique clique N/H-orbits: {len(clq_reps)} (building selective violated RLT cuts from Stage 2 solution!)", flush=True)

    # Cutting-plane RLT separation on Stage 2 solution y_cur! (WAY cleaner & faster than adding 200,000 rows!)
    y_cur = y.value.copy()
    sep_cuts = []
    for rnd in range(1, 7):
        added = 0
        # 1. Check ALL clique-vertex RLT cuts: sum_{u in C} Y_{uv} - x_v <= 0 (only violated > 1e-4!)
        for clq in clq_reps:
            for v in range(n):
                if v in clq:
                    continue
                dv = int(v_to_dvar[v])
                lhs = -y_cur[dv]
                for u in clq:
                    pv = int(pair_var[u, v])
                    if pv >= 0:
                        lhs += y_cur[pv]
                if lhs > 5e-4:
                    d = {dv: -1.0}
                    for u in clq:
                        pv = int(pair_var[u, v])
                        if pv >= 0:
                            d[pv] = d.get(pv, 0.0) + 1.0
                    sep_cuts.append((d, 0.0))
                    added += 1
        # 2. Check ALL slab2 & tube1 vertex-RLT cuts (only violated > 1e-3!)
        for ents, b in slab2_cuts + tube1_cuts:
            for v in range(n):
                dv = int(v_to_dvar[v])
                lhs1 = -b * y_cur[dv]
                for u, c in ents:
                    pv = int(pair_var[u, v])
                    if pv >= 0:
                        lhs1 += c * y_cur[pv]
                if lhs1 > 2e-3:
                    d1 = {dv: -float(b)}
                    for u, c in ents:
                        pv = int(pair_var[u, v])
                        if pv >= 0:
                            d1[pv] = d1.get(pv, 0.0) + float(c)
                    sep_cuts.append((d1, 0.0))
                    added += 1
        # 3. Check ALL triangle/odd-hole / 3-independent-set? Wait: test clique-RLT + slab2/tube1-RLT first!
        if added == 0:
            print(f"  [Round {rnd}] 0 violated clique/slab2/tube1 RLT cuts — converged!", flush=True)
            break
        A_sep, b_sep = build_lin_matrix(sep_cuts)
        ts = time.time()
        ps = cp.Problem(cp.Maximize(obj_expr), psd_cons + [
            y >= 0, y[:n_diag] <= 1, A_box @ y <= b_box, A_lin @ y <= b_lin, A_rlt2 @ y <= b_rlt2, A_sep @ y <= b_sep
        ])
        ps.solve(solver=cp.CLARABEL, verbose=False)
        vs = float(ps.value)
        y_cur = y.value.copy()
        print(f"  [STAGE 3 Round {rnd}] +{added:5d} raw -> {A_sep.shape[0]:5d} uniq RLT cuts | SDP = {vs:.6f} (st={ps.status}, {time.time()-ts:.2f}s)", flush=True)
        if vs < 26.999:
            print(f"\n  *** BOOM!! GLOBAL MOMENT-SDP + RLT PROVED alpha(Z4_H150_152_4D) <= {vs:.6f} < 27 => EXACT 26!! ***", flush=True)
            break

    print(f"\nTotal elapsed: {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
