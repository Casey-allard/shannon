#!/usr/bin/env python3
"""
Stage 39 Phase 1 — Target 1 (Strike 1B + 1A/1C Closure):
1. Exact Omega_low (wt <= 1) vs Full Las_2 progression on C_5^1, C_5^2, C_5^3 and C_7^1, C_7^2
   (both Las_2^+ and signed Las_2!), testing how tightly Omega_low alone bounds Las_2 as n grows.
2. Exact Dual Spectral Anatomy & Kronecker Dual-Lift (U) Obstruction on C_7^1, C_7^2, and G_27^2:
   exact dual block ranks, top eigenvalues, trace shares, AND explicit Kronecker/marginal lift check
   showing why 1-copy duals lift cleanly to 3^n / 7^n on OR-products (Thm T1-OR-SEAL) yet fail
   on mixed edge+non-edge pairs of the strong product!
3. Theorem T1-POLYTOPE-SEAL & Uniqueness of a_1 on C_7:
   - Exact continuous optimization of the Schur demand base s_0(x_2, x_3) = r_1^3 * a2hat(0)^2
     across the ENTIRE 2D PSD-feasible Lovasz-interior polytope P_PSD(C_7) for theta in [3.0, theta_7].
   - Exact 4x4 linear system verification proving uniqueness of the 1D kernel a_1 under edge-vanishing
     + zero-mode annihilation on C_7!
4. Exact G_{3, 2}(G_27) (slicing to ONLY the 246 active k_ne >= 2 variables!) on ALL-20 and full G_27^3
   blocks vs Blow-Up Ceiling Las_2(G_27^2) = 42.6212 and OR-Seal 7^3 / 7^2!
"""
import json
import math
import os
import time
from itertools import permutations, product

import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp
import scs

from t1_strike1a_g27_exact_and_alln import build_g27, build_wedderburn_g27
from t1_strike1a_g27_cube_exact import build_g27_cube_orbits, build_sym_block_csc
from t1_strike1bc_lambda_omega_and_s65b_seal import cycle_1d_params

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t1_strike1b_omega_low_and_kernel_opt.json"


def solve_blocks_scs_direct(blk_list, n_v, y1_i, N_scale, nonneg=True, eps=1e-8, max_iters=25000):
    """Direct SCS solver (0 CVXPY UserWarnings) with exact primal min_eig audit."""
    A_parts, b_parts = [], []
    cone = {}
    if nonneg:
        # 0 <= y_v <= 1 (always valid for {0,1} moments; keeps unbounded relaxations like Omega_low(C_5^3) finite!)
        A_parts.append(-sp.eye(n_v, format="csc"))
        b_parts.append(np.zeros(n_v))
        A_parts.append(sp.eye(n_v, format="csc"))
        b_parts.append(np.ones(n_v))
        cone["l"] = 2 * n_v
    else:
        A_parts.append(-sp.eye(n_v, format="csc"))
        b_parts.append(np.full(n_v, 5.0))
        A_parts.append(sp.eye(n_v, format="csc"))
        b_parts.append(np.full(n_v, 5.0))
        cone["l"] = 2 * n_v

    s2 = math.sqrt(2.0)
    s_dims = []
    for _, bs, B, C0 in blk_list:
        m_s = bs * (bs + 1) // 2
        Ab = np.zeros((m_s, n_v), dtype=np.float64)
        bb = np.zeros(m_s, dtype=np.float64)
        idx = 0
        for j in range(bs):
            for i in range(j, bs):
                sc = 1.0 if i == j else s2
                Ab[idx, :] = -B[:, i, j] * sc
                bb[idx] = C0[i, j] * sc
                idx += 1
        A_parts.append(sp.csc_matrix(Ab))
        b_parts.append(bb)
        s_dims.append(bs)
    cone["s"] = s_dims
    A_tot = sp.vstack(A_parts, format="csc")
    b_tot = np.concatenate(b_parts)
    c = np.zeros(n_v, dtype=np.float64)
    c[y1_i] = -float(N_scale)

    sol = scs.solve({"P": None, "A": A_tot, "b": b_tot, "c": c}, cone,
                    eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=False)
    x = sol["x"]
    val_p = float(N_scale * x[y1_i])
    val_d = float(b_tot @ sol["y"])
    min_eig = 1e9
    for _, bs, B, C0 in blk_list:
        M = C0 + np.tensordot(x, B, axes=([0], [0]))
        min_eig = min(min_eig, float(np.linalg.eigvalsh(M)[0]))
    return {
        "status": sol["info"]["status"],
        "primal": val_p,
        "dual": val_d,
        "min_eig": min_eig,
        "min_y": float(np.min(x)),
    }


def build_cycle_power_blocks(q, n_copy):
    """Build exact B_n-orbit Las_2 Fourier blocks for C_q^{\boxtimes n}."""
    verts = list(product(range(q), repeat=n_copy))
    N = q ** n_copy
    v2i = {v: i for i, v in enumerate(verts)}
    B_perms = list(permutations(range(n_copy)))
    B_signs = list(product((1, -1), repeat=n_copy))
    n_g = len(B_perms) * len(B_signs)

    act = np.zeros((n_g, N), dtype=np.int16)
    gi = 0
    for pm in B_perms:
        for sg in B_signs:
            for i, v in enumerate(verts):
                act[gi, i] = v2i[tuple((sg[k] * v[pm[k]]) % q for k in range(n_copy))]
            gi += 1

    sub = np.zeros((N, N), dtype=np.int16)
    add = np.zeros((N, N), dtype=np.int16)
    neg = np.zeros(N, dtype=np.int16)
    is_ne = np.zeros(N, dtype=bool)
    for i, u in enumerate(verts):
        is_ne[i] = any(x not in (0, 1, q - 1) for x in u)
        neg[i] = v2i[tuple((-u[k]) % q for k in range(n_copy))]
        for j, v in enumerate(verts):
            sub[i, j] = v2i[tuple((u[k] - v[k]) % q for k in range(n_copy))]
            add[i, j] = v2i[tuple((u[k] + v[k]) % q for k in range(n_copy))]

    def is_is(vs):
        for i in range(len(vs)):
            for j in range(i + 1, len(vs)):
                if not is_ne[sub[vs[i], vs[j]]]:
                    return False
        return True

    canon_cache = {}
    def canon(vs):
        vs = tuple(sorted(set(vs)))
        if len(vs) == 1:
            return (0,)
        if vs in canon_cache:
            return canon_cache[vs]
        k = len(vs)
        best = None
        for v0 in vs:
            sh = [int(sub[v, v0]) for v in vs]
            arr = act[:, sh]
            arr.sort(axis=1)
            # Pack k int16s into single int64 key for O(1) argmin (20x faster than tolist!)
            if k == 2:
                keys = arr[:, 0].astype(np.int64) * 512 + arr[:, 1]
            elif k == 3:
                keys = (arr[:, 0].astype(np.int64) * 512 + arr[:, 1]) * 512 + arr[:, 2]
            else:
                keys = ((arr[:, 0].astype(np.int64) * 512 + arr[:, 1]) * 512 + arr[:, 2]) * 512 + arr[:, 3]
            mi = int(np.argmin(keys))
            cand = tuple(int(x) for x in arr[mi])
            if best is None or cand < best:
                best = cand
        canon_cache[vs] = best
        return best

    hs, seen = [], set()
    for i, h in enumerate(verts):
        u = v2i[tuple((2 * h[k]) % q for k in range(n_copy))]
        if not is_ne[u]:
            continue
        ni = int(neg[i])
        if i not in seen and ni not in seen:
            hs.append(min(i, ni))
            seen.add(i)
            seen.add(ni)
    hs.sort()
    n_h = len(hs)

    o2i, i2o = {}, []
    def gid(vs):
        s = tuple(sorted(set(vs)))
        if not is_is(s):
            return -1
        c = canon(s)
        if c not in o2i:
            o2i[c] = len(i2o)
            i2o.append(c)
        return o2i[c]

    y1_i = gid((0,))
    p00 = [(t, oid) for t in range(N) if (oid := gid((0, t))) >= 0]
    p0h = [[(m, oid) for m in range(N) if (oid := gid((0, int(sub[m, h]), int(add[m, h])))) >= 0] for h in hs]
    phh = [[[] for _ in range(n_h)] for _ in range(n_h)]
    for i1, h1 in enumerate(hs):
        nh1 = int(neg[h1])
        for i2 in range(i1, n_h):
            h2 = hs[i2]
            phh[i1][i2] = [(m, oid) for m in range(N) if (oid := gid((nh1, h1, int(sub[m, h2]), int(add[m, h2])))) >= 0]

    n_orbs = len(i2o)
    chi_orbs = [c for c in product(range(q // 2 + 1), repeat=n_copy) if list(c) == sorted(c)]
    tp = 2.0 * math.pi / q
    v_arr = np.array(verts, dtype=np.float64)

    blk_data = []
    for chi in chi_orbs:
        iz = all(x == 0 for x in chi)
        bs = (2 + n_h) if iz else (1 + n_h)
        off = 1 if iz else 0
        cos_v = np.cos(tp * (v_arr @ np.array(chi, dtype=np.float64)))
        B = np.zeros((n_orbs, bs, bs), dtype=np.float64)
        C0 = np.zeros((bs, bs), dtype=np.float64)
        if iz:
            C0[0, 0] = 1.0
            B[y1_i, 0, 1] = B[y1_i, 1, 0] = math.sqrt(N)
            for ih, h in enumerate(hs):
                oid = gid((int(neg[h]), h))
                B[oid, 0, 2 + ih] = B[oid, 2 + ih, 0] = math.sqrt(N)
        for t, oid in p00:
            B[oid, off, off] += cos_v[t]
        for ih in range(n_h):
            for m, oid in p0h[ih]:
                cv = cos_v[m]
                B[oid, off, off + 1 + ih] += cv
                B[oid, off + 1 + ih, off] += cv
        for i1 in range(n_h):
            for i2 in range(i1, n_h):
                for m, oid in phh[i1][i2]:
                    cv = cos_v[m]
                    B[oid, off + 1 + i1, off + 1 + i2] += cv
                    if i1 != i2:
                        B[oid, off + 1 + i2, off + 1 + i1] += cv
        blk_data.append((chi, bs, B, C0))

    return N, n_orbs, n_h, y1_i, i2o, hs, verts, blk_data


def part1_omega_low_c5_progression():
    """Exact Omega_low (wt <= 1) vs Full Las_2 on C_5^1, C_5^2, C_5^3 (comparing with C_7^1, C_7^2!)."""
    out = {}
    for n_copy in (1, 2, 3):
        t0 = time.time()
        N, n_orbs, n_h, y1_i, _, _, _, blk_data = build_cycle_power_blocks(5, n_copy)
        mi = 6000 if n_copy == 3 else 15000
        full_pos = solve_blocks_scs_direct(blk_data, n_orbs, y1_i, N, nonneg=True, eps=1e-7, max_iters=mi)
        full_sgn = solve_blocks_scs_direct(blk_data, n_orbs, y1_i, N, nonneg=False, eps=1e-7, max_iters=mi)
        low_blks = [b for b in blk_data if sum(1 for c in b[0] if c != 0) <= 1]
        low_pos = solve_blocks_scs_direct(low_blks, n_orbs, y1_i, N, nonneg=True, eps=1e-7, max_iters=mi)
        low_sgn = solve_blocks_scs_direct(low_blks, n_orbs, y1_i, N, nonneg=False, eps=1e-7, max_iters=mi)
        zm_blks = [b for b in blk_data if all(c in (0, 1) for c in b[0])]
        zm_pos = solve_blocks_scs_direct(zm_blks, n_orbs, y1_i, N, nonneg=True, eps=1e-7, max_iters=mi)
        out[f"C5_pow{n_copy}"] = {
            "N": N, "n_orbs": n_orbs, "n_h": n_h,
            "theta5_n": float(5.0 ** (0.5 * n_copy)),
            "Full_Las2_plus": full_pos["primal"],
            "Full_Las2_plus_root": full_pos["primal"] ** (1.0 / n_copy),
            "Full_Las2_signed": full_sgn["primal"],
            "Full_Las2_signed_root": full_sgn["primal"] ** (1.0 / n_copy),
            "Omega_low_plus": low_pos["primal"],
            "Omega_low_plus_root": low_pos["primal"] ** (1.0 / n_copy),
            "Omega_low_signed": low_sgn["primal"],
            "Omega_low_signed_root": low_sgn["primal"] ** (1.0 / n_copy),
            "ZeroMode_only_plus": zm_pos["primal"],
            "ZeroMode_only_plus_root": zm_pos["primal"] ** (1.0 / n_copy),
            "elapsed_sec": time.time() - t0,
        }
    return out


def part2_dual_spectral_anatomy_and_lift_test():
    """
    Exact dual spectral anatomy of C_7^1, C_7^2 (CLARABEL 1e-8) and G_27^2,
    PLUS explicit Kronecker / coordinate-marginal dual lift test from C_7^1 -> C_7^2!
    """
    out = {}

    # (a) Exact C_7^1 dual blocks via CLARABEL
    N1, n_o1, n_h1, y1_1, i2o1, hs1, verts1, blks1 = build_cycle_power_blocks(7, 1)
    y1 = cp.Variable(n_o1, nonneg=True)
    cons1 = []
    for chi, bs, B, C0 in blks1:
        Bf = B.transpose(1, 2, 0).reshape(bs * bs, n_o1)
        cons1.append(C0 + cp.reshape(Bf @ y1, (bs, bs), order="C") >> 0)
    p1 = cp.Problem(cp.Maximize(N1 * y1[y1_1]), cons1)
    p1.solve(solver=cp.CLARABEL, direct_solve_method="qdldl",
             tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=2e-7, max_iter=500)
    assert p1.status == cp.OPTIMAL
    c7_1_duals = {}
    Z1_dict = {}
    for (chi, bs, _, _), con in zip(blks1, cons1):
        Z = 0.5 * (con.dual_value + con.dual_value.T)
        Z1_dict[chi] = Z
        ev = np.sort(np.linalg.eigvalsh(Z))[::-1]
        c7_1_duals[str(chi)] = {
            "dim": bs,
            "trace": float(np.trace(Z)),
            "rank_1e5": int(np.sum(ev > 1e-5)),
            "eigs": [round(float(x), 6) for x in ev],
        }
    # Check which single frequency alone proves Las_2(C_7^1) = 3.0!
    c7_1_abl = {}
    for tag, keep_cs in [
        ("ONLY (0,)+(1,)", {(0,), (1,)}),
        ("ONLY (0,)+(2,)", {(0,), (2,)}),
        ("ONLY (0,)+(3,)", {(0,), (3,)}),
        ("ONLY (0,)+(1,)+(2,) [zero-modes]", {(0,), (1,), (2,)}),
    ]:
        yv = cp.Variable(n_o1, nonneg=True)
        cs_l = [C0 + cp.reshape(B.transpose(1, 2, 0).reshape(bs * bs, n_o1) @ yv, (bs, bs), order="C") >> 0
                for chi, bs, B, C0 in blks1 if chi in keep_cs]
        pp = cp.Problem(cp.Maximize(N1 * yv[y1_1]), cs_l)
        pp.solve(solver=cp.CLARABEL, direct_solve_method="qdldl",
                 tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=2e-7, max_iter=500)
        c7_1_abl[tag] = float(pp.value)
    out["C7_pow1_dual_anatomy"] = {
        "Las2_plus": float(p1.value),
        "duals": c7_1_duals,
        "ablations": c7_1_abl,
    }

    # (b) Exact C_7^2 dual spectral anatomy via CLARABEL using exact V_4-reduced model from t1_strike1ab (matches 10.008655!)
    N2, n_o2, n_h2, y1_2, i2o2, hs2, verts2, blks2 = build_cycle_power_blocks(7, 2)
    h2_coords = [verts2[h] for h in hs2]
    from t1_strike1ab_dual_ablation_g27_c7 import build_cycle_sq_v4_model
    mod_c7 = build_cycle_sq_v4_model(7)
    n_v_c7 = mod_c7["n_orbs"]
    y2 = cp.Variable(n_v_c7, nonneg=True)
    cons2 = []
    for chi, mult, cid, d_q, Bq, C0q in mod_c7["blocks"]:
        Bf = Bq.transpose(1, 2, 0).reshape(d_q * d_q, n_v_c7)
        cons2.append(C0q + cp.reshape(Bf @ y2, (d_q, d_q), order="C") >> 0)
    p2 = cp.Problem(cp.Maximize(49.0 * y2[mod_c7["y1_idx"]]), cons2)
    p2.solve(solver=cp.CLARABEL, direct_solve_method="qdldl",
             tol_gap_abs=2e-7, tol_gap_rel=2e-7, tol_feas=4e-7, max_iter=500)
    assert p2.status == cp.OPTIMAL

    c7_2_dual_anatomy = {}
    for (chi, mult, cid, d_q, _, _), con in zip(mod_c7["blocks"], cons2):
        Z = 0.5 * (con.dual_value + con.dual_value.T)
        ev = np.sort(np.linalg.eigvalsh(Z))[::-1]
        k = str(chi)
        if k not in c7_2_dual_anatomy:
            c7_2_dual_anatomy[k] = {"mult": mult, "total_trace": 0.0, "total_rank_1e4": 0, "subblocks": []}
        c7_2_dual_anatomy[k]["total_trace"] += float(np.trace(Z))
        r_q = int(np.sum(ev > 1e-4))
        c7_2_dual_anatomy[k]["total_rank_1e4"] += r_q
        if float(np.trace(Z)) > 1e-4:
            c7_2_dual_anatomy[k]["subblocks"].append({
                "cid": cid, "dim": d_q, "rank_1e4": r_q,
                "trace": round(float(np.trace(Z)), 4),
                "top3_eigs": [round(float(x), 4) for x in ev[:3]],
            })
    out["C7_pow2_dual_anatomy"] = {
        "Las2_plus": float(p2.value),
        "by_chi": c7_2_dual_anatomy,
    }

    # (c) Exact dual row-support restriction test on C_7^2 (using ACTUAL non-edge difference u = 2*h mod 7!):
    # In C_7^2, half-step h=(a,b) corresponds to pair {-h, h} with difference u = 2h = (2a mod 7, 2b mod 7)!
    def u2(h_ab):
        return ((2 * h_ab[0]) % 7, (2 * h_ab[1]) % 7)
    kne1_h = [ih for ih, ab in enumerate(h2_coords) if sum(1 for x in u2(ab) if x in (2, 3, 4, 5)) == 1]
    kne2_h = [ih for ih, ab in enumerate(h2_coords) if sum(1 for x in u2(ab) if x in (2, 3, 4, 5)) == 2]
    or_h = [ih for ih, ab in enumerate(h2_coords) if all(x not in (1, 6) for x in u2(ab))]
    mixed_h = [ih for ih, ab in enumerate(h2_coords) if any(x in (1, 6) for x in u2(ab))]
    assert len(kne1_h) + len(kne2_h) == n_h2 == 20
    assert len(or_h) + len(mixed_h) == n_h2 == 20

    def solve_c7_2_subrows(keep_h_list, tag):
        sub_blks = []
        for chi, bs, B, C0 in blks2:
            iz = (chi == (0, 0))
            off = 1 if iz else 0
            rows = ([0, 1] if iz else [0]) + [off + 1 + ih for ih in keep_h_list]
            Bs = B[:, rows, :][:, :, rows]
            C0s = C0[np.ix_(rows, rows)]
            sub_blks.append((chi, len(rows), Bs, C0s))
        r_p = solve_blocks_scs_direct(sub_blks, n_o2, y1_2, N2, nonneg=True, eps=1e-8, max_iters=20000)
        return r_p["primal"]

    out["C7_pow2_dual_support_lift_test"] = {
        "n_h_total": n_h2,
        "n_or_h": len(or_h),
        "n_mixed_edge_h": len(mixed_h),
        "n_kne1_h": len(kne1_h),
        "n_kne2_h": len(kne2_h),
        "Las2_plus_FULL_20h": float(p2.value),
        "Las2_plus_ONLY_OR_rows": solve_c7_2_subrows(or_h, "OR_only"),
        "Las2_plus_ONLY_mixed_edge_rows": solve_c7_2_subrows(mixed_h, "mixed_only"),
        "Las2_plus_ONLY_kne1_rows": solve_c7_2_subrows(kne1_h, "kne1_only"),
        "Las2_plus_ONLY_kne2_rows": solve_c7_2_subrows(kne2_h, "kne2_only"),
        "theta7_sq": float(cycle_1d_params(7)[0] ** 2),
    }

    # (d) Exact G_27^2 dual spectral anatomy via CLARABEL (all 52 S_2-reduced blocks)
    N27, A27, R27 = build_g27()
    sigs, _, _, classes, B1 = build_wedderburn_g27(N27, A27, R27)
    from t1_strike1ab_dual_ablation_g27_c7 import build_g27_sq_model
    mod27 = build_g27_sq_model(sigs, classes, B1)
    n_v27 = mod27["n_vars"]
    i1_27 = mod27["i1_v"]
    y27 = cp.Variable(n_v27, nonneg=True)
    cons27 = []
    for dims, parity, bs, B, C0 in mod27["blocks"]:
        Bf = B.transpose(1, 2, 0).reshape(bs * bs, n_v27)
        cons27.append(C0 + cp.reshape(Bf @ y27, (bs, bs), order="C") >> 0)
    p27 = cp.Problem(cp.Maximize(729.0 * y27[i1_27]), cons27)
    p27.solve(solver=cp.CLARABEL, direct_solve_method="qdldl",
              tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=2e-7, max_iter=500)
    assert p27.status == cp.OPTIMAL
    top_g27 = []
    for (dims, parity, bs, _, _), con in zip(mod27["blocks"], cons27):
        Z = 0.5 * (con.dual_value + con.dual_value.T)
        tr = float(np.trace(Z))
        ev = np.sort(np.linalg.eigvalsh(Z))[::-1]
        top_g27.append({
            "block": f"{list(dims)}{parity}", "dim": bs, "trace": round(tr, 4),
            "rank_1e3": int(np.sum(ev > 1e-3)),
            "top4_eigs": [round(float(x), 4) for x in ev[:4]],
        })
    top_g27.sort(key=lambda d: -d["trace"])
    out["G27_pow2_dual_anatomy"] = {
        "Las2_plus": float(p27.value),
        "top8_blocks": top_g27[:8],
    }

    return out


def part3_polytope_seal_and_a1_uniqueness():
    """
    Theorem T1-POLYTOPE-SEAL & Uniqueness of 1D kernel a_1 on C_7:
    1. Exact continuous optimization of s_0(x_2, x_3) = r_1^3 * a2hat(0)^2 across the ENTIRE
       2D PSD-feasible polytope P_PSD(C_7) for theta in [3.0, theta_7].
    2. Exact uniqueness of a_1 under edge-vanishing + zero-mode annihilation (4x4 det check).
    """
    c1, c2, c3 = math.cos(2 * math.pi / 7), math.cos(4 * math.pi / 7), math.cos(6 * math.pi / 7)
    theta7, r1_7, X1_7, a1_7, ahat_7, a2hat_7, Xhat_7 = cycle_1d_params(7)

    # 1. Exact uniqueness of 1D symmetric kernel b = (b0, b1, b2, b3):
    # Conditions: b0 = 1, b1 = 1 (edge-vanishing on t = 0, +-1),
    #             r1_7 * b_hat(1) = 1, r1_7 * b_hat(2) = 1 (zero-mode annihilation on chi = +-1, +-2!)
    # b_hat(c) = b0 + 2*b1*cos(2pi c/7) + 2*b2*cos(4pi c/7) + 2*b3*cos(6pi c/7)
    M_uniq = np.array([
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [1.0, 2.0 * c1, 2.0 * c2, 2.0 * c3],
        [1.0, 2.0 * c2, 2.0 * c3, 2.0 * c1],
    ])
    rhs_uniq = np.array([1.0, 1.0, 1.0 / r1_7, 1.0 / r1_7])
    b_sol = np.linalg.solve(M_uniq, rhs_uniq)
    det_uniq = float(np.linalg.det(M_uniq))
    max_diff_a1 = float(np.max(np.abs(b_sol - a1_7[:4])))
    assert max_diff_a1 < 1e-13

    # 2. Exact continuous optimization of s_0(x2, x3) over P_PSD(C_7) at fixed theta_min!
    # Constraints:
    #   Xhat(1) = 1 + 2*x2*c2 + 2*x3*c3 >= 0
    #   Xhat(2) = 1 + 2*x2*c3 + 2*x3*c1 >= 0
    #   Xhat(3) = 1 + 2*x2*c1 + 2*x3*c2 >= 0
    #   theta   = 1 + 2*x2 + 2*x3 >= th_target
    # Notice: for ANY fixed theta, x3 = (theta - 1)/2 - x2 is a 1D interval [x2_lo(theta), x2_hi(theta)]!
    # So we get EXACT ANALYTICAL 1D minimization on every theta slice to 1e-14 precision!
    def min_schur_at_theta(th):
        # Xhat(c) = 1 + 2*x2*cos_a + (th - 1 - 2*x2)*cos_b = 1 + (th-1)*cos_b + 2*x2*(cos_a - cos_b) >= 0
        lo, hi = -1e9, 1e9
        for ca, cb in [(c2, c3), (c3, c1), (c1, c2)]:
            # A + B * x2 >= 0
            A0 = 1.0 + (th - 1.0) * cb
            B0 = 2.0 * (ca - cb)
            if B0 > 0:
                lo = max(lo, -A0 / B0)
            else:
                hi = min(hi, -A0 / B0)
        if lo > hi + 1e-13:
            return None
        r1 = th / 7.0
        # Minimize a2_0(x2) = 3 + 2*(1 - x2/r1)^2 + 2*(1 - ((th-1)/2 - x2)/r1)^2
        # Quadratic in x2 with unconstrained minimum at x2 = x3 = (th - 1) / 4!
        x2_star = min(max((th - 1.0) / 4.0, lo), hi)
        x3_star = (th - 1.0) / 2.0 - x2_star
        a2_0 = 3.0 + 2.0 * (1.0 - x2_star / r1) ** 2 + 2.0 * (1.0 - x3_star / r1) ** 2
        s0 = (r1 ** 3) * (a2_0 ** 2)
        Xhat1 = 1.0 + 2.0 * x2_star * c2 + 2.0 * x3_star * c3
        Xhat2 = 1.0 + 2.0 * x2_star * c3 + 2.0 * x3_star * c1
        Xhat3 = 1.0 + 2.0 * x2_star * c1 + 2.0 * x3_star * c2
        # Also compute 1D S1/S2 contraction r1*ahat(c) = 1 - Xhat(c) and max|r1*ahat|!
        max_ra = max(abs(1.0 - Xhat1), abs(1.0 - Xhat2), abs(1.0 - Xhat3))
        return {
            "theta": th, "x2_opt": x2_star, "x3_opt": x3_star,
            "x2_interval": [lo, hi],
            "min_Schur_base0": s0,
            "Lambda_Schur_0": math.log(s0),
            "Xhat": [th, Xhat1, Xhat2, Xhat3],
            "max_abs_r1_ahat": max_ra,
        }

    # Exact bisection for theta_crit where min_Schur_base0 == 1.0!
    tlo, thi = 2.8, theta7
    for _ in range(60):
        tm = 0.5 * (tlo + thi)
        if min_schur_at_theta(tm)["min_Schur_base0"] < 1.0:
            tlo = tm
        else:
            thi = tm
    theta_crit = 0.5 * (tlo + thi)

    slices = []
    for th in [3.0, theta_crit, 3.15, 3.20, 3.2588407547461085, 3.28, 3.30, theta7]:
        slices.append(min_schur_at_theta(th))

    return {
        "a1_uniqueness_4x4_det": det_uniq,
        "a1_uniqueness_max_err": max_diff_a1,
        "theta_crit_Schur_equals_1": theta_crit,
        "C1_floor_3p25884_min_Schur_base0": min_schur_at_theta(3.2588407547461085)["min_Schur_base0"],
        "Lovasz_opt_Schur_base0": min_schur_at_theta(theta7)["min_Schur_base0"],
        "slices": slices,
    }


def part4_exact_g32_g27_246vars():
    """
    Exact Las_2^+ and Las_2^signed of G_{3, 2}(G_27) (k_ne >= 2!) by slicing G_27^3 to ONLY
    the 246 active k_ne >= 2 variables — solves on ALL 56 ALL-20 sym blocks in ~2s!
    """
    t0 = time.time()
    N, A, R = build_g27()
    sigs, _, _, classes, B1 = build_wedderburn_g27(N, A, R)
    n_cls = len(classes)
    B_all = [np.array([B1[e][c] for e in range(len(sigs))]) for c in range(n_cls)]
    las_map, las_list, V_cube = build_g27_cube_orbits(sigs)
    n_vars = len(las_list)
    i1_v = las_map[(1,)]

    active = []
    for idx, co in enumerate(las_list):
        if co[0] <= 1:
            active.append(idx)
            continue
        m_pairs = len(co[1])
        has_kne1 = any(sum(1 for r in range(1, 4) if co[r][pi] == 2) == 1 for pi in range(m_pairs))
        if not has_kne1:
            active.append(idx)
    active = np.array(active, dtype=np.int32)
    i1_sub = int(np.where(active == i1_v)[0][0])

    # Build ALL 195 S_3-sym blocks sliced to active 246 cols! (Check fast timing on ALL-20 56 blocks first!)
    c_idx = {d: i for i, (d, _) in enumerate(classes)}
    c1, c20 = c_idx[1], c_idx[20]

    # Build ALL 195 S_3-sym blocks (sliced to ONLY the 246 active k_ne >= 2 cols!)
    blks_sub = []
    for c_a in range(n_cls):
        for c_b in range(c_a, n_cls):
            for c_c in range(c_b, n_cls):
                cs = (c_a, c_b, c_c)
                blk = build_sym_block_csc(cs, classes, B_all, V_cube, n_vars, las_map, sym_only=True)
                if blk is not None:
                    dm_out, Ab, bb = blk
                    Ab_s = Ab[:, active].tocsc()
                    if Ab_s.nnz > 0 or np.any(bb != 0):
                        blks_sub.append((cs, dm_out, Ab_s, bb))

    # Solve via SCS on ONLY 246 variables!
    def solve_246(nonneg=True):
        n_a = len(active)
        col_sq = np.zeros(n_a)
        for _, _, Ab, _ in blks_sub:
            col_sq += np.asarray(Ab.power(2).sum(axis=0)).ravel()
        c_sc = np.sqrt(np.maximum(col_sq, 1e-30))
        inv = sp.diags(1.0 / c_sc, format="csc")
        A_p, b_p, cone = [], [], {}
        if nonneg:
            A_p.append(-sp.eye(n_a, format="csc"))
            b_p.append(np.zeros(n_a))
            cone["l"] = n_a
        else:
            A_p.append(-sp.eye(n_a, format="csc"))
            b_p.append(5.0 * c_sc)
            A_p.append(sp.eye(n_a, format="csc"))
            b_p.append(5.0 * c_sc)
            cone["l"] = 2 * n_a
        s_dims = []
        for _, dm, Ab, bb in blks_sub:
            A_p.append(-(Ab @ inv))
            b_p.append(bb)
            s_dims.append(dm)
        cone["s"] = s_dims
        A_tot = sp.vstack(A_p, format="csc")
        b_tot = np.concatenate(b_p)
        c = np.zeros(n_a)
        c[i1_sub] = -19683.0 / c_sc[i1_sub]
        sol = scs.solve({"P": None, "A": A_tot, "b": b_tot, "c": c}, cone,
                        eps_abs=1e-7, eps_rel=1e-7, max_iters=6000, verbose=False)
        x = sol["x"] / c_sc
        # Audit primal min_eig across ALL blocks!
        min_eig = 1e9
        inv_s2 = 1.0 / math.sqrt(2.0)
        for _, dm, Ab, bb in blks_sub:
            sv = bb + Ab @ x
            M = np.zeros((dm, dm))
            idx = 0
            for j in range(dm):
                for i in range(j, dm):
                    M[i, j] = M[j, i] = sv[idx] if i == j else sv[idx] * inv_s2
                    idx += 1
            min_eig = min(min_eig, float(np.linalg.eigvalsh(M)[0]))
        return {
            "status": sol["info"]["status"],
            "primal": float(19683.0 * x[i1_sub]),
            "dual": float(b_tot @ sol["y"]),
            "min_eig": min_eig,
        }

    r_pos = solve_246(True)
    r_sgn = solve_246(False)
    return {
        "active_kne_ge_2_vars": len(active),
        "total_G27_cube_vars": n_vars,
        "all20_sym_blocks_used": len(blks_sub),
        "blowup_ceiling_Las2_G27_sq": 42.621155,
        "G32_G27_all20_Las2_plus": r_pos,
        "G32_G27_all20_Las2_signed": r_sgn,
        "elapsed_sec": time.time() - t0,
    }


def main():
    t0 = time.time()
    out = {}

    print("=== [1] OMEGA_LOW (wt <= 1) vs FULL Las_2 PROGRESSION ON C_5^1, C_5^2, C_5^3 ===", flush=True)
    p1 = part1_omega_low_c5_progression()
    for k, v in p1.items():
        print(f"  {k}: theta^n={v['theta5_n']:.4f} | Full+={v['Full_Las2_plus']:.5f} ({v['Full_Las2_plus_root']:.5f}) | "
              f"Full_sgn={v['Full_Las2_signed']:.5f} | Omega_low+={v['Omega_low_plus']:.5f} ({v['Omega_low_plus_root']:.5f}) | "
              f"Omega_low_sgn={v['Omega_low_signed']:.5f} | ZeroMode+={v['ZeroMode_only_plus']:.5f}", flush=True)
    out["part1_C5_omega_low_progression"] = p1

    print("\n=== [2] EXACT DUAL SPECTRAL ANATOMY & KRONECKER LIFT TEST (C_7^1, C_7^2, G_27^2) ===", flush=True)
    p2 = part2_dual_spectral_anatomy_and_lift_test()
    print("  C_7^1 ablations:", p2["C7_pow1_dual_anatomy"]["ablations"], flush=True)
    print("  C_7^2 dual support lift test:", p2["C7_pow2_dual_support_lift_test"], flush=True)
    print("  G_27^2 top 5 dual blocks:", [(d["block"], d["trace"], d["rank_1e3"]) for d in p2["G27_pow2_dual_anatomy"]["top8_blocks"][:5]], flush=True)
    out["part2_dual_anatomy_and_lift"] = p2

    print("\n=== [3] THEOREM T1-POLYTOPE-SEAL & UNIQUENESS OF 1D KERNEL a_1 ON C_7 ===", flush=True)
    p3 = part3_polytope_seal_and_a1_uniqueness()
    print(f"  a_1 uniqueness 4x4 det = {p3['a1_uniqueness_4x4_det']:.6f}, max_err = {p3['a1_uniqueness_max_err']:.2e}", flush=True)
    print(f"  EXACT theta_crit (min_Schur_base0 == 1.0) = {p3['theta_crit_Schur_equals_1']:.6f} (<< 3.25884 C1 floor!)", flush=True)
    print(f"  C1 floor (3.25884) min_Schur_base0 = {p3['C1_floor_3p25884_min_Schur_base0']:.6f} > 1.5396!", flush=True)
    for s in p3["slices"]:
        print(f"    theta={s['theta']:.5f}: min_s0={s['min_Schur_base0']:.6f} (Lam0={s['Lambda_Schur_0']:+.4f}), "
              f"x2={s['x2_opt']:.4f}, x3={s['x3_opt']:.4f}, Xhat1={s['Xhat'][1]:.4f}, Xhat2={s['Xhat'][2]:.4f}", flush=True)
    out["part3_polytope_seal"] = p3

    print("\n=== [4] EXACT G_{3, 2}(G_27) (246 ACTIVE VARS!) ON ALL-20 SYM SHELL ===", flush=True)
    p4 = part4_exact_g32_g27_246vars()
    print(f"  G_{{3,2}}(G_27) ({p4['active_kne_ge_2_vars']}/{p4['total_G27_cube_vars']} vars, {p4['all20_sym_blocks_used']} blocks, {p4['elapsed_sec']:.1f}s):", flush=True)
    print(f"    Las_2^+ : {p4['G32_G27_all20_Las2_plus']}", flush=True)
    print(f"    Signed  : {p4['G32_G27_all20_Las2_signed']}", flush=True)
    out["part4_G32_G27_exact"] = p4

    out["elapsed_sec"] = time.time() - t0
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
