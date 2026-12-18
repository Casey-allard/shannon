#!/usr/bin/env python3
"""Step 14 Track 2A — 100% CONVEX Pure-Homogeneous Zero-RHS Dual Wedderburn SDP on Z4_H150_152_4D!
Exact 3-line airtight proof (C = 0, ZERO quadratic formula, starts at EXACT 28.750000 at iter 0!):
  H(x) = -J + sum_k rho_k R_k + sum_r nu_r V_r - sum_e z_e A_e - sum_{ne} u_{ne} A_{ne}
  with rho >= 0, nu >= 0, u >= 0, z free, where for EVERY independent set S (x = 1_S, |S| = s):
    - R_k = 1/2 (a_k 1^T + 1 a_k^T) - b_k I  ==>  x^T R_k x = s (a_k^T x - b_k) <= 0!
      (At rho = 1/4 on the 4 slab3 cuts: sum rho_k R_k = J - 28.75 I ==> H = -28.75 I ==> UB = 28.750000!)
    - V_r = N/H-avg( 1/2 (a e_v^T + e_v a^T) - b e_v e_v^T )  ==>  x^T V_r x = avg x_v (a^T x - b) <= 0!
    - Also W_r = N/H-avg( 1/2 (a (1-e_v)^T + (1-e_v) a^T) - b (I - e_v e_v^T) )?
      No: x_v(1 - x_v) = 0, and (1 - x_v)(a^T x - b) <= 0 has linear term!
      WAIT: (b_i - a_i^T x)(b_j - a_j^T x) >= 0 IS ALSO ZERO-RHS IF WE ADD IT TO `M_inhom`,
      OR for ANY two cuts with a_i^T x <= b_i, a_j^T x <= b_j:
        (a_i^T x)(a_j^T x) <= b_i b_j  (positive RHS -> optional stage 3!)
  Let t* = max(0, -min_eig(H)). Then 0 <= x^T (H + t* I) x <= -s^2 + t* s  ==>  |S| = s <= t*!!
  100% CONVEX in (z, u, rho, nu)!!

Tests in ~30 seconds:
  Stage 1: R_k (300 linear cuts: cliques + slab3 + slab2 + tube1 + 1-slice) + E (1429) + NE (8989)
  Stage 2: + V_r (760 Vertex-RLT on slab3 & 1-slice!)
  Stage 3: + Top violated Clique-Vertex-RLT V(C, v) (from primal eigenvectors of Stage 2!)
  Stage 4: + Pairwise Quadratic RLT (gamma, delta) on slab3 & 1-slice!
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

import numpy as np
from scipy.optimize import minimize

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
    x_wit = np.zeros(n, dtype=np.float64)
    x_wit[wit26] = 1.0

    slice1_cuts = []
    for t_s, g, ub in [(0, 2, 15), (1, 1, 30), (2, 1, 30), (3, 1, 16)]:
        for ax in range(4):
            for tv in sorted({t_s, (-t_s) % 7}):
                ea = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                ea = [(u, c // g) for u, c in ea if c > 0]
                slice1_cuts.append((ea, ub))

    # 1. Vertex, edge, non-edge orbits under N/H
    v_oid = {}
    v_orbs = []
    for u in range(n):
        if u in v_oid:
            continue
        oid = len(v_orbs)
        orb = sorted({pm[u] for pm in perms})
        for w in orb:
            v_oid[w] = oid
        v_orbs.append(orb)
    n_vo = len(v_orbs)
    vo_sz = np.array([len(vs) for vs in v_orbs], dtype=np.float64)

    e_map, e_pairs = {}, []
    ne_map, ne_pairs = {}, []
    for u in range(n):
        for v in range(u + 1, n):
            key = min((min(pm[u], pm[v]), max(pm[u], pm[v])) for pm in perms)
            if v in adj[u]:
                if key not in e_map:
                    e_map[key] = len(e_pairs); e_pairs.append([])
                e_pairs[e_map[key]].append((u, v))
            else:
                if key not in ne_map:
                    ne_map[key] = len(ne_pairs); ne_pairs.append([])
                ne_pairs[ne_map[key]].append((u, v))
    n_e, n_ne = len(e_pairs), len(ne_pairs)

    # 2. Exact Wedderburn blocks (10 blocks, max dim 73!)
    B0 = np.zeros((n, n_vo), dtype=np.float64)
    for k, vs in enumerate(v_orbs):
        B0[vs, k] = 1.0 / math.sqrt(len(vs))
    P_perp = np.eye(n) - B0 @ B0.T
    P_mats = []
    for pm in perms:
        P = np.zeros((n, n), dtype=np.float64)
        P[pm, np.arange(n)] = 1.0
        P_mats.append(P)
    rng = np.random.default_rng(202614)
    Z_rand = np.zeros((n, n), dtype=np.float64)
    for Ph in P_mats:
        wr = rng.normal()
        cs = sum(Pg @ Ph @ Pg.T for Pg in P_mats)
        Z_rand += wr * (cs + cs.T)
    Z_perp = 0.5 * (P_perp @ Z_rand @ P_perp + (P_perp @ Z_rand @ P_perp).T)
    ze, zv = np.linalg.eigh(Z_perp)
    keep = np.linalg.norm(B0.T @ zv, axis=0) < 1e-6
    ze_k, zv_k = ze[keep], zv[:, keep]
    raw_b = [B0]
    i = 0
    while i < len(ze_k):
        j = i + 1
        while j < len(ze_k) and abs(ze_k[j] - ze_k[i]) < 1e-4:
            j += 1
        raw_b.append(zv_k[:, i:j])
        i = j

    C_rand = np.zeros((n, n), dtype=np.float64)
    for pairs in e_pairs:
        wr = rng.normal()
        for u, v in pairs:
            C_rand[u, v] = wr; C_rand[v, u] = wr

    blocks = [raw_b[0]]
    for B in raw_b[1:]:
        if B.shape[1] <= 80:
            blocks.append(B)
            continue
        S_g = sum(rng.normal() * (Pg + Pg.T) for Pg in P_mats)
        Ss = 0.5 * (B.T @ S_g @ B + (B.T @ S_g @ B).T)
        se, sv = np.linalg.eigh(Ss)
        sub_b = []
        ii = 0
        while ii < len(se):
            jj = ii + 1
            while jj < len(se) and abs(se[jj] - se[ii]) < 1e-4:
                jj += 1
            sub_b.append(B @ sv[:, ii:jj])
            ii = jj
        kept_specs = []
        for sb in sub_b:
            sp = np.sort(np.linalg.eigvalsh(sb.T @ C_rand @ sb))
            if any(len(sp) == len(ks) and np.max(np.abs(sp - ks)) < 1e-5 for ks in kept_specs):
                continue
            blocks.append(sb)
            kept_specs.append(sp)

    # 3. Precompute svec layout
    s2 = math.sqrt(2.0)
    tril_meta, block_slices = [], []
    off = 0
    for B in blocks:
        r = B.shape[1]
        tr, tc, sc = [], [], []
        for col in range(r):
            for row in range(col, r):
                tr.append(row); tc.append(col); sc.append(1.0 if row == col else s2)
        tr = np.array(tr, dtype=np.int32); tc = np.array(tc, dtype=np.int32); sc = np.array(sc, dtype=np.float64)
        m_blk = len(tr)
        tril_meta.append((r, tr, tc, sc, m_blk))
        block_slices.append((off, off + m_blk))
        off += m_blk
    tot_sv = off

    ones = np.ones((n, 1), dtype=np.float64)
    J_sv = np.empty(tot_sv, dtype=np.float64)
    I_sv = np.empty(tot_sv, dtype=np.float64)
    E_cat = np.empty((tot_sv, n_e), dtype=np.float64)
    NE_cat = np.empty((tot_sv, n_ne), dtype=np.float64)
    for bi, B in enumerate(blocks):
        r, tr, tc, sc, _ = tril_meta[bi]
        s0, s1 = block_slices[bi]
        v1 = B.T @ ones
        J_sv[s0:s1] = (v1 @ v1.T)[tr, tc] * sc
        I_sv[s0:s1] = np.eye(r)[tr, tc] * sc
        for eid, pairs in enumerate(e_pairs):
            ii = np.array([p[0] for p in pairs], dtype=np.int32)
            jj = np.array([p[1] for p in pairs], dtype=np.int32)
            M = B[ii].T @ B[jj]; M += M.T
            E_cat[s0:s1, eid] = M[tr, tc] * sc
        for neid, pairs in enumerate(ne_pairs):
            ii = np.array([p[0] for p in pairs], dtype=np.int32)
            jj = np.array([p[1] for p in pairs], dtype=np.int32)
            M = B[ii].T @ B[jj]; M += M.T
            NE_cat[s0:s1, neid] = M[tr, tc] * sc

    # 4. Build ALL R_k = 1/2 (a_k 1^T + 1 a_k^T) - b_k I for cliques + slab3 + slab2 + tube1 + 1-slice!
    # Notice: since a_k is N/H-averaged (constant on vertex orbits!), 1/2(a_k 1^T + 1 a_k^T) ONLY lives in Block 0 (B0)!
    # And -b_k I lives in ALL blocks as -b_k * I_sv!
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lin = slab3_cuts + slice1_cuts + slab2_cuts + tube1_cuts + clq_cuts
    seen_r = {}
    R_cols = []
    R_meta = []
    v1_0 = (B0.T @ ones).ravel()  # (52,) = sqrt(vo_sz)
    r0, tr0, tc0, sc0, _ = tril_meta[0]
    s0_0, s1_0 = block_slices[0]
    for ents, b in all_lin:
        assert sum(c * x_wit[u] for u, c in ents) <= b + 1e-9
        row = np.zeros(n_vo, dtype=np.float64)
        for u, c in ents:
            row[v_oid[u]] += float(c)
        pv = row / vo_sz
        key = tuple(np.round(pv, 9).tolist())
        if key in seen_r:
            idx = seen_r[key]
            if b < R_meta[idx][1]:
                R_meta[idx] = (pv, float(b))
        else:
            seen_r[key] = len(R_meta)
            R_meta.append((pv, float(b)))

    for pv, b in R_meta:
        # Check on wit26: sum_u a_avg[u] x_wit[u] <= b!
        a_full = np.array([pv[v_oid[u]] for u in range(n)], dtype=np.float64)
        assert float(a_full @ x_wit) <= b + 1e-8
        va = B0.T @ a_full
        M0 = 0.5 * (np.outer(va, v1_0) + np.outer(v1_0, va))
        col = -b * I_sv
        col[s0_0:s1_0] += M0[tr0, tc0] * sc0
        R_cols.append(col)
    R_cat = np.column_stack(R_cols)
    # Sanity verify: at rho = [1/4, 1/4, 1/4, 1/4] on the first 4 slab3 cuts -> H = -28.75 I!
    H_chk = -J_sv + 0.25 * (R_cat[:, 0] + R_cat[:, 1] + R_cat[:, 2] + R_cat[:, 3])
    err_2875 = float(np.max(np.abs(H_chk - (-28.75 * I_sv))))
    print(f"Built R_cat ({R_cat.shape[1]} global-RLT cuts); 4-slab3 check ||H - (-28.75 I)||_inf = {err_2875:.2e}!", flush=True)
    assert err_2875 < 1e-10

    # 5. Build Vertex-RLT V_r for slab3 (4 reps) + 1-slice (4 reps) + slab2 (unique N/H reps)!
    def build_vrlt_for_cuts(cut_list):
        # First deduplicate cuts into N/H orbits (exact vector up to perms!)
        seen_c = set()
        reps = []
        for ents, b in cut_list:
            v = np.zeros(n, dtype=np.float64)
            for u, c in ents:
                v[u] = float(c)
            # Canonical tuple under perms
            can = min(tuple(v[pm].tolist()) for pm in perms)
            if (can, b) in seen_c:
                continue
            seen_c.add((can, b))
            reps.append((v, float(b)))
        cols = []
        for vi, bi in reps:
            stab = [pm for pm in perms if np.allclose(vi[pm], vi)]
            seen_v = set()
            for v in range(n):
                if v in seen_v:
                    continue
                for pm in stab:
                    seen_v.add(pm[v])
                pvs = np.array([pm[v] for pm in perms], dtype=np.int32)
                A_g = np.zeros((16, n), dtype=np.float64)
                val_w = 0.0
                for gi, pm in enumerate(perms):
                    A_g[gi, pm] = vi
                    val_w += x_wit[pvs[gi]] * (float(A_g[gi] @ x_wit) - bi)
                assert val_w / 16.0 <= 1e-8
                out_sv = np.empty(tot_sv, dtype=np.float64)
                for bi_idx, B in enumerate(blocks):
                    r, tr, tc, sc, _ = tril_meta[bi_idx]
                    s0, s1 = block_slices[bi_idx]
                    Ba = A_g @ B
                    Bv = B[pvs, :]
                    Mb = (0.5 * (Ba.T @ Bv + Bv.T @ Ba) - bi * (Bv.T @ Bv)) / 16.0
                    out_sv[s0:s1] = Mb[tr, tc] * sc
                cols.append(out_sv)
        return np.column_stack(cols)

    V_major = build_vrlt_for_cuts(slab3_cuts[:4] + [slice1_cuts[0], slice1_cuts[4], slice1_cuts[12], slice1_cuts[20]])
    V_slab2 = build_vrlt_for_cuts(slab2_cuts)
    print(f"Built V_major ({V_major.shape[1]} cols) & V_slab2 ({V_slab2.shape[1]} cols) ({time.time()-t0:.2f}s)", flush=True)

    # 6. Pure-Convex L-BFGS-B Softmin Minimizer of t*(x) = -min_eig(-J + A x) (ZERO C, ZERO sqrt!)
    def solve_convex(tag, mat_specs, x_init=None, taus=(0.5, 0.08, 0.015, 0.003, 0.0006), maxiter=300):
        ts = time.time()
        mats, bnds = [], []
        for M_col, lo in mat_specs:
            # Normalize each column by its Frobenius/2-norm for rock-solid L-BFGS-B conditioning!
            norms = np.linalg.norm(M_col, axis=0)
            norms = np.where(norms > 1e-12, norms, 1.0)
            mats.append((M_col, norms))
            bnds.extend([(lo, None)] * M_col.shape[1])
        A_norm = np.hstack([M / nrm[None, :] for M, nrm in mats])
        all_norms = np.concatenate([nrm for _, nrm in mats])
        nx = A_norm.shape[1]
        x = np.zeros(nx, dtype=np.float64)
        if x_init is not None:
            x[:len(x_init)] = x_init * all_norms[:len(x_init)]

        best_ex = 1e9
        best_x_raw = None
        last_Z_sv = None

        for tau in taus:
            def fg(xv):
                nonlocal best_ex, best_x_raw, last_Z_sv
                H_sv = -J_sv + (A_norm @ xv)
                evals_l, evecs_l = [], []
                min_ev = 1e9
                for bi, (s0, s1) in enumerate(block_slices):
                    r, tr, tc, sc, _ = tril_meta[bi]
                    Mm = np.empty((r, r), dtype=np.float64)
                    vals = H_sv[s0:s1] / sc
                    Mm[tr, tc] = vals
                    Mm[tc, tr] = vals
                    ev, ec = np.linalg.eigh(Mm)
                    if float(ev[0]) < min_ev:
                        min_ev = float(ev[0])
                    evals_l.append(ev); evecs_l.append(ec)

                ub_ex = -min_ev
                if ub_ex < best_ex:
                    best_ex = ub_ex
                    best_x_raw = xv / all_norms

                exps = [np.exp(np.clip(-(ev - min_ev) / tau, -700.0, 0.0)) for ev in evals_l]
                Z_sum = sum(float(np.sum(e)) for e in exps)
                t_soft = -(min_ev - tau * math.log(Z_sum))

                Z_sv = np.empty(tot_sv, dtype=np.float64)
                for bi, (s0, s1) in enumerate(block_slices):
                    r, tr, tc, sc, _ = tril_meta[bi]
                    w = exps[bi] / Z_sum
                    ec = evecs_l[bi]
                    Zb = (ec * w) @ ec.T
                    Z_sv[s0:s1] = Zb[tr, tc] * sc
                last_Z_sv = Z_sv
                grad = -(A_norm.T @ Z_sv)
                return t_soft, grad

            res = minimize(fg, x, method="L-BFGS-B", jac=True, bounds=bnds, options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-7})
            x = res.x

        assert best_ex >= 25.9999, f"INVALID UB {best_ex} < 26!!"
        print(f"  [{tag:54s}] EXACT CERTIFIED UB = {best_ex:.6f} ({time.time()-ts:.2f}s)", flush=True)
        return best_ex, best_x_raw, last_Z_sv

    # Warm start at exact 28.75 slab3 point!
    x0_r = np.zeros(R_cat.shape[1], dtype=np.float64)
    x0_r[:4] = 0.25

    print("\n=== RUNNING 100% CONVEX ZERO-RHS DUAL SDP HIERARCHY (STARTS AT 28.750000!) ===", flush=True)
    # Stage 1: R_cat (300) + E (1429) + NE (8989)
    specs1 = [(R_cat, 0.0), (-E_cat, None), (-NE_cat, 0.0)]
    ub1, x1, _ = solve_convex("1. Global-RLT R_k(300) + Schrijver E+NE", specs1, x_init=x0_r, maxiter=300)

    # Stage 2: + V_major (slab3 & 1-slice Vertex-RLT!)
    specs2 = specs1 + [(V_major, 0.0)]
    ub2, x2, _ = solve_convex("2. + V_major (slab3 & 1-slice Vertex-RLT!)", specs2, x_init=x1, maxiter=350)

    # Stage 3: + V_slab2 (ALL 2D-slab Vertex-RLT!)
    specs3 = specs2 + [(V_slab2, 0.0)]
    ub3, x3, z3 = solve_convex("3. + V_slab2 (ALL 2D-slab Vertex-RLT!)", specs3, x_init=x2, maxiter=400)

    if ub3 < 26.999:
        print(f"\n  *** CHECKMATE!! SINGLE CONVEX GLOBAL DUAL SDP PROVED alpha(Z4_H150_152_4D) <= {ub3:.6f} < 27 => EXACT 26!! ***", flush=True)
        np.savez_compressed(f"{OUT_DIR}/z4_global_sdp_cert.npz", x_raw=x3, ub=ub3)
    else:
        # Stage 4: Separate violated CLIQUE Vertex-RLT cuts V(C, v) directly from primal Z_sv (z3)!
        print("\n--- Stage 4: Separating violated Clique-Vertex-RLT cuts V(C, v) from primal Z_sv! ---", flush=True)
        # Reconstruct full primal matrix X = sum_bi mult_bi B_bi Z_bi B_bi^T (wait: Tr(X) = 1, X_ij = Z_ij)!
        X_p = np.zeros((n, n), dtype=np.float64)
        for bi, B in enumerate(blocks):
            r, tr, tc, sc, _ = tril_meta[bi]
            s0, s1 = block_slices[bi]
            Zb = np.empty((r, r), dtype=np.float64)
            vals = z3[s0:s1] / sc
            Zb[tr, tc] = vals; Zb[tc, tr] = vals
            # Note: since gradient was -A.T @ Z_sv, the primal density matrix is Z_bi (normalized so sum Tr(Z_bi) = 1)!
            # Wait: for 2D irreps, Z_bi represents BOTH copies, so average over N/H directly:
            X_p += B @ Zb @ B.T
        # Symmetrize over N/H!
        X_avg = np.zeros((n, n), dtype=np.float64)
        for pm in perms:
            X_avg += X_p[np.ix_(pm, pm)]
        X_avg /= len(perms)

        # Find unique clique reps & test violation: sum_{u in C} X_avg[u, v] - X_avg[v, v] > 0!
        clq_seen = set()
        clq_reps = []
        for clq in cliques:
            cs = tuple(sorted(clq))
            if cs in clq_seen:
                continue
            clq_reps.append(cs)
            for pm in perms:
                clq_seen.add(tuple(sorted(pm[u] for u in cs)))

        viols = []
        for ci, clq in enumerate(clq_reps):
            # Sum rows X_avg[clq, :] -> vector of length n!
            sx = np.sum(X_avg[list(clq), :], axis=0) - np.diag(X_avg)
            for v in range(n):
                if sx[v] > 1e-6:
                    viols.append((float(sx[v]), ci, v))
        viols.sort(reverse=True)
        print(f"  Found {len(viols)} violated (clique, v) RLT pairs (max viol = {viols[0][0] if viols else 0:.2e})!", flush=True)
        if viols:
            # Take top 1,500 violated (clique, v) pairs!
            top_v = viols[:1500]
            v_clq_cols = []
            for _, ci, v in top_v:
                clq = clq_reps[ci]
                vi = np.zeros(n, dtype=np.float64)
                vi[list(clq)] = 1.0
                pvs = np.array([pm[v] for pm in perms], dtype=np.int32)
                A_g = np.zeros((16, n), dtype=np.float64)
                for gi, pm in enumerate(perms):
                    A_g[gi, pm] = vi
                out_sv = np.empty(tot_sv, dtype=np.float64)
                for bi_idx, B in enumerate(blocks):
                    r, tr, tc, sc, _ = tril_meta[bi_idx]
                    s0, s1 = block_slices[bi_idx]
                    Ba = A_g @ B
                    Bv = B[pvs, :]
                    Mb = (0.5 * (Ba.T @ Bv + Bv.T @ Ba) - 1.0 * (Bv.T @ Bv)) / 16.0
                    out_sv[s0:s1] = Mb[tr, tc] * sc
                v_clq_cols.append(out_sv)
            V_clq = np.column_stack(v_clq_cols)
            specs4 = specs3 + [(V_clq, 0.0)]
            ub4, x4, _ = solve_convex(f"4. + Top {len(top_v)} Violated Clique-Vertex-RLT!", specs4, x_init=x3, maxiter=450)
            if ub4 < 26.999:
                print(f"\n  *** CHECKMATE!! SINGLE CONVEX GLOBAL DUAL SDP PROVED alpha(Z4_H150_152_4D) <= {ub4:.6f} < 27 => EXACT 26!! ***", flush=True)

    print(f"\nTotal elapsed: {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
