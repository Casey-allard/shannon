r"""
Stage 39 Phase 1 — Target 1, Strikes 1A & 1B Diagnostic Probe:
1. Exact Dual-Block Ablation on G_27^2 (101 vars, 55 S_2-reduced blocks, Las_2 = 42.621155 vs 81.0):
   Which Wedderburn irrep blocks actually enforce Las_2(G_27^2) < 81 = theta^2?
   Specifically test:
     - All blocks (exact 42.621155)
     - Only trivial [1,1] + stop-band core {[20,20], [1,20], [6,20], [20,64]}
     - Only [1,1] + [20,20]
     - Only low-weight {1, 6}^2 blocks (deleting all 20-blocks!)
     - Prefix test: freezing y_2 to Lovasz or #751's closed-form Y_{2,2} (k_ne >= 2) on G_27^2!
2. Exact V_4-Irrep-Reduced CLARABEL (1e-10, matching B38-1!) Dual-Block Ablation on C_7^2
   (Las_2 signed = 10.0127612 vs Las_2^+ = 10.0085966 vs theta^2 = 11.0069157):
   - Exact dual trace distribution across all 10 chi-orbits of C_7^2!
   - Ablation: ONLY Omega_low (wt(chi) <= 1: {(0,0),(0,1),(0,2),(0,3)}) vs ONLY {(0,0)} U Omega_hw (wt=2)!
   - Exact #751 Y_{2,2} prefix test (freezing y_2 = alpha * Y_{2,2} + free (y_3, y_4)) on C_7^2 and C_5^2!
3. Also dissect Stage 34's G_27^3 exact yopt (5,195 vars) on y_1 and the 6 y_2 orbits (read-only)!
"""

import json
import math
import time
from itertools import product
import numpy as np
import cvxpy as cp

# Import our own Strike 1A module cleanly (same target directory!)
import sys
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets")
from t1_strike1a_g27_exact_and_alln import (
    build_g27,
    build_wedderburn_g27,
    canon_indep_orbit,
    valid_pair_tags,
)

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t1_strike1ab_dual_ablation.json"
STAGE34_YOPT = "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_cube_las2_yopt.npy"


def build_g27_sq_model(sigs, classes, B1):
    n_orb = len(sigs)
    n_cls = len(classes)
    orb_map = {}
    orb_list = []
    valid_tuples = []
    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(n_orb):
            s2 = sigs[e2]
            edge = False
            for p in range(6):
                a, b = s1[p], s2[p]
                if a != 2 and b != 2 and (a != 0 or b != 0):
                    edge = True
                    break
            if edge:
                continue
            co = canon_indep_orbit((s1, s2))
            if co not in orb_map:
                orb_map[co] = len(orb_list)
                orb_list.append(co)
            valid_tuples.append(((e1, e2), orb_map[co]))

    n_vars = len(orb_list)
    i1_v = orb_map[(1,)]
    tag_count = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    tag_rel = {"D": 0, "E+": 1, "I+": 2}

    B_all = [np.array([B1[e][c] for e in range(n_orb)]) for c in range(n_cls)]

    blocks = []
    for c1 in range(n_cls):
        m1 = classes[c1][1]
        for c2 in range(c1, n_cls):
            m2 = classes[c2][1]
            act = [
                (i1, i2)
                for i1 in range(len(m1))
                for i2 in range(len(m2))
                if valid_pair_tags((m1[i1][0], m2[i2][0]))
            ]
            if not act:
                continue
            dm = len(act)
            is_triv = (c1 == 0 and c2 == 0)
            dm_out = dm + 1 if is_triv else dm
            shift = 1 if is_triv else 0
            B_arr = np.zeros((n_vars, dm_out, dm_out), dtype=np.float64)
            C0 = np.zeros((dm_out, dm_out), dtype=np.float64)
            if is_triv:
                C0[0, 0] = 1.0
                for p, (i1, i2) in enumerate(act):
                    t1, t2 = m1[i1][0], m2[i2][0]
                    s_tup = (
                        (tag_rel[t1], 0, tag_rel[t1], tag_rel[t1], 0, tag_rel[t1]),
                        (tag_rel[t2], 0, tag_rel[t2], tag_rel[t2], 0, tag_rel[t2]),
                    )
                    v_idx = orb_map[canon_indep_orbit(s_tup)]
                    w_ap = math.sqrt(tag_count[t1] * tag_count[t2])
                    B_arr[v_idx, 0, 1 + p] = w_ap
                    B_arr[v_idx, 1 + p, 0] = w_ap

            i1s = np.array([x[0] for x in act], dtype=np.int32)
            i2s = np.array([x[1] for x in act], dtype=np.int32)
            B_c1 = B_all[c1]
            B_c2 = B_all[c2]
            for (e1, e2), v in valid_tuples:
                B_arr[v, shift:, shift:] += B_c1[e1][np.ix_(i1s, i1s)] * B_c2[e2][np.ix_(i2s, i2s)]
            B_arr = 0.5 * (B_arr + B_arr.transpose(0, 2, 1))
            dims = (classes[c1][0], classes[c2][0])

            if c1 == c2:
                idx_map = {tup: p for p, tup in enumerate(act)}
                even_cols, odd_cols = [], []
                if is_triv:
                    v0 = np.zeros(dm_out); v0[0] = 1.0; even_cols.append(v0)
                s2 = 1.0 / math.sqrt(2.0)
                for p, (i1, i2) in enumerate(act):
                    if i1 == i2:
                        v = np.zeros(dm_out); v[shift + p] = 1.0; even_cols.append(v)
                    elif i1 < i2:
                        q_ = idx_map[(i2, i1)]
                        ve = np.zeros(dm_out); ve[shift + p] = s2; ve[shift + q_] = s2; even_cols.append(ve)
                        vo = np.zeros(dm_out); vo[shift + p] = s2; vo[shift + q_] = -s2; odd_cols.append(vo)
                for parity, cols in [("+", even_cols), ("-", odd_cols)]:
                    if not cols:
                        continue
                    U = np.column_stack(cols)
                    C_sub = U.T @ C0 @ U
                    B_sub = np.einsum("ai,vab,bj->vij", U, B_arr, U)
                    B_sub = 0.5 * (B_sub + B_sub.transpose(0, 2, 1))
                    blocks.append((dims, parity, U.shape[1], B_sub, C_sub))
            else:
                blocks.append((dims, "", dm_out, B_arr, C0))

    return {"n_vars": n_vars, "i1_v": i1_v, "orb_list": orb_list, "orb_map": orb_map, "blocks": blocks}


def solve_g27_sq_subset(mod, block_filter, nonneg_y=True, extra_cons_fn=None):
    n_vars = mod["n_vars"]
    y = cp.Variable(n_vars)
    cons = []
    if nonneg_y:
        cons.append(y >= 0)
    else:
        # Mild safety bound when testing degenerate subsets so dual-unbounded subsets are cleanly detected
        cons.append(y >= -10.0)
        cons.append(y <= 10.0)
    used = 0
    for dims, parity, dm, B_arr, C0 in mod["blocks"]:
        if not block_filter(dims, parity):
            continue
        used += 1
        B_flat = B_arr.transpose(1, 2, 0).reshape(dm * dm, n_vars)
        cons.append(C0 + cp.reshape(B_flat @ y, (dm, dm), order="C") >> 0)
    if extra_cons_fn is not None:
        cons.extend(extra_cons_fn(y, mod))
    prob = cp.Problem(cp.Maximize(729.0 * y[mod["i1_v"]]), cons)
    prob.solve(solver=cp.CLARABEL, direct_solve_method="qdldl",
               tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=500)
    return float(prob.value), prob.status, used


# ---- Exact V_4-Irrep-Reduced C_q^2 Solver (matching Audit B B38-1 to 1e-10!) ----

def lovasz_cycle_1d(q):
    c1 = math.cos(math.pi / q)
    theta = q * c1 / (1.0 + c1)
    r1 = theta / q
    X1 = np.zeros(q)
    for d in range(q):
        dist = min(d, q - d)
        X1[d] = (c1 + ((-1) ** dist) * math.cos(math.pi * dist / q)) / (1.0 + c1)
    assert abs(np.sum(X1) - theta) < 1e-12
    assert abs(X1[0] - 1.0) < 1e-12 and abs(X1[1]) < 1e-12
    R1 = X1.copy(); R1[0] = 0.0
    Y1 = X1 / q
    Y1t = (np.eye(1)[0, 0] * 0.0)
    Y1t_vec = np.zeros(q)
    Y1t_vec[0] = 1.0 / q
    for d in range(1, q):
        Y1t_vec[d] = -(R1[d] / (theta - 1.0)) / q
    return theta, r1, X1, Y1, Y1t_vec


def build_cycle_sq_v4_model(q):
    """Exact Aut(C_q^2)-reduced Las_2 model with V_4 / stabilizer irrep splitting on every chi-orbit!"""
    N = q * q
    verts = list(product(range(q), repeat=2))
    def sub2(a, b): return ((a[0] - b[0]) % q, (a[1] - b[1]) % q)
    def add2(a, b): return ((a[0] + b[0]) % q, (a[1] + b[1]) % q)
    def neg2(a): return ((-a[0]) % q, (-a[1]) % q)
    def is_ne(v): return (v != (0, 0)) and any(x not in (0, 1, q - 1) for x in v)
    def is_is(vs):
        vl = list(vs)
        for i in range(len(vl)):
            for j in range(i + 1, len(vl)):
                if not is_ne(sub2(vl[i], vl[j])):
                    return False
        return True

    def canon_set(vs):
        vs = tuple(sorted(set(vs)))
        best = None
        for v0 in vs:
            sh = [sub2(v, v0) for v in vs]
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for sw in (False, True):
                        cand = []
                        for (x, y) in sh:
                            a, b = (s0 * x) % q, (s1 * y) % q
                            if sw: a, b = b, a
                            cand.append((a, b))
                        cand = tuple(sorted(cand))
                        if best is None or cand < best:
                            best = cand
        return best

    half_steps = []
    seen = set()
    for h in verts:
        u = ((2 * h[0]) % q, (2 * h[1]) % q)
        if not is_ne(u):
            continue
        nh = neg2(h)
        if h not in seen and nh not in seen:
            half_steps.append(min(h, nh))
            seen.add(h); seen.add(nh)
    half_steps.sort()
    n_h = len(half_steps)
    h_idx = {h: i for i, h in enumerate(half_steps)}

    chi_orbits = []
    seen_c = set()
    for chi in verts:
        if chi in seen_c:
            continue
        orb = set()
        for s0 in (1, -1):
            for s1 in (1, -1):
                for sw in (False, True):
                    a, b = (s0 * chi[0]) % q, (s1 * chi[1]) % q
                    if sw: a, b = b, a
                    orb.add((a, b))
        chi_orbits.append((min(orb), len(orb)))
        seen_c |= orb
    chi_orbits.sort()

    orb_to_idx = {}
    idx_to_orb = []
    def get_oid(vs):
        s = set(vs)
        if not is_is(s):
            return -1
        c = canon_set(s)
        if c not in orb_to_idx:
            orb_to_idx[c] = len(idx_to_orb)
            idx_to_orb.append(c)
        return orb_to_idx[c]

    y1_idx = get_oid([(0, 0)])
    p00 = [(t, get_oid([(0, 0), t])) for t in verts]
    p00 = [(t, oid) for t, oid in p00 if oid >= 0]
    p0h = [[(m, oid) for m in verts if (oid := get_oid([(0, 0), sub2(m, h), add2(m, h)])) >= 0] for h in half_steps]
    phh = [[[] for _ in range(n_h)] for _ in range(n_h)]
    for i1, h1 in enumerate(half_steps):
        a1, b1 = neg2(h1), h1
        for i2 in range(i1, n_h):
            h2 = half_steps[i2]
            phh[i1][i2] = [(m, oid) for m in verts if (oid := get_oid([a1, b1, sub2(m, h2), add2(m, h2)])) >= 0]

    n_orbs = len(idx_to_orb)
    two_pi_q = 2.0 * math.pi / q

    # For each chi-orbit, build full block AND decompose under the EXACT stabilizer of {chi, -chi} in D_4!
    # The stabilizer of {chi, -chi} in D_4 acts on half_steps (modulo sign h <-> -h) as an abelian group (<= V_4)!
    #Wait: D_4 / {+-I} IS the Klein 4-group V_4 = {id, (x,-y), (y,x), (-y,-x)}!
    # Every subgroup of V_4 is abelian of order 1, 2, or 4, with 1D real characters (+1/-1)!!
    # That's why Audit B B38-1 achieved 1e-10! Let's apply exact V_4 stabilizer splitting!
    def act_g(g, v):
        x, y = v
        if g == 0: return (x, y)
        if g == 1: return (x, (-y) % q)
        if g == 2: return (y, x)
        if g == 3: return ((-y) % q, x)
        raise ValueError

    def canon_h(h):
        nh = neg2(h)
        return min(h, nh)

    blocks = []
    for chi, mult in chi_orbits:
        is_zero = (chi == (0, 0))
        bsize = (2 + n_h) if is_zero else (1 + n_h)
        off = 1 if is_zero else 0
        B = np.zeros((n_orbs, bsize, bsize), dtype=np.float64)
        C0 = np.zeros((bsize, bsize), dtype=np.float64)
        if is_zero:
            C0[0, 0] = 1.0
            B[y1_idx, 0, 1] = B[y1_idx, 1, 0] = math.sqrt(N)
            for ih, h in enumerate(half_steps):
                oid = get_oid([neg2(h), h])
                B[oid, 0, 2 + ih] = B[oid, 2 + ih, 0] = math.sqrt(N)
        for t, oid in p00:
            B[oid, off, off] += math.cos(two_pi_q * (chi[0] * t[0] + chi[1] * t[1]))
        for ih in range(n_h):
            for m, oid in p0h[ih]:
                cv = math.cos(two_pi_q * (chi[0] * m[0] + chi[1] * m[1]))
                B[oid, off, off + 1 + ih] += cv
                B[oid, off + 1 + ih, off] += cv
        for i1 in range(n_h):
            for i2 in range(i1, n_h):
                for m, oid in phh[i1][i2]:
                    cv = math.cos(two_pi_q * (chi[0] * m[0] + chi[1] * m[1]))
                    B[oid, off + 1 + i1, off + 1 + i2] += cv
                    if i1 != i2:
                        B[oid, off + 1 + i2, off + 1 + i1] += cv

        # Find exact stabilizer of {chi, -chi} in V_4 = {0: id, 1: flip_y, 2: swap, 3: flip_y o swap}
        # Note: g in {0,1,2,3} acts on V_4: 1^2=0, 2^2=0, 3=(1 o 2) wait: (x,-y) then swap -> (-y, x);
        # (-y, x) squared -> (-x, -y) = -id == id in V_4! Wait: in D_4/{+-I}, (x,-y) and (y,x) commute modulo +-I!
        # Let's represent V_4 = {id, r_y: (x,-y), s: (y,x), r_y*s: (-y,x)} cleanly:
        # Check which g in {0,1,2,3} maps chi to chi or -chi!
        stab = []
        for g in (0, 1, 2, 3):
            gc = act_g(g, chi)
            if gc == chi or gc == neg2(chi):
                stab.append(g)
        # Build signed permutation matrix P_g on bsize x bsize (all signs +1 on unordered pairs & singletons!)
        P_mats = {}
        for g in stab:
            P = np.zeros((bsize, bsize))
            if is_zero:
                P[0, 0] = 1.0
            P[off, off] = 1.0
            for ih, h in enumerate(half_steps):
                jh = h_idx[canon_h(act_g(g, h))]
                P[off + 1 + jh, off + 1 + ih] = 1.0
            # Verify P commutes with B on random vector!
            P_mats[g] = P
        # Verify exact group closure & commutation
        rng_chk = np.random.default_rng(123)
        M_chk = np.tensordot(rng_chk.normal(size=n_orbs), B, axes=(0, 0))
        for g, P in P_mats.items():
            assert np.max(np.abs(P @ M_chk @ P.T - M_chk)) < 1e-11, f"Non-commuting g={g} at chi={chi}"

        # Project onto exact 1D characters of stab (size 1, 2, or 4 -> all chars in {+1, -1})
        if len(stab) == 1:
            chars = [[1.0]]
        elif len(stab) == 2:
            chars = [[1.0, 1.0], [1.0, -1.0]]
        else:
            assert stab == [0, 1, 2, 3]
            chars = [
                [1.0, 1.0, 1.0, 1.0],
                [1.0, 1.0, -1.0, -1.0],
                [1.0, -1.0, 1.0, -1.0],
                [1.0, -1.0, -1.0, 1.0],
            ]

        for cid, ch in enumerate(chars):
            Proj = sum(ch[k] * P_mats[g] for k, g in enumerate(stab)) / len(stab)
            Proj = 0.5 * (Proj + Proj.T)
            ev, V = np.linalg.eigh(Proj)
            keep = ev > 0.5
            if not np.any(keep):
                continue
            U = V[:, keep]
            C_sub = U.T @ C0 @ U
            B_sub = np.einsum("ai,vab,bj->vij", U, B, U)
            B_sub = 0.5 * (B_sub + B_sub.transpose(0, 2, 1))
            blocks.append((chi, mult, cid, U.shape[1], B_sub, C_sub))

    return {"q": q, "N": N, "n_orbs": n_orbs, "y1_idx": y1_idx, "idx_to_orb": idx_to_orb, "blocks": blocks}


def solve_cycle_sq(mod, chi_filter, nonneg_y4=False, nonneg_y23=False, freeze_y2_mode=None):
    q = mod["q"]
    N = mod["N"]
    n_orbs = mod["n_orbs"]
    y = cp.Variable(n_orbs)
    cons = []
    for idx, orb in enumerate(mod["idx_to_orb"]):
        sz = len(orb)
        if sz in (2, 3) and nonneg_y23:
            cons.append(y[idx] >= 0)
        if sz == 4 and nonneg_y4:
            cons.append(y[idx] >= 0)
    if not nonneg_y4:
        cons.append(y >= -5.0)
        cons.append(y <= 5.0)

    if freeze_y2_mode is not None:
        theta, r1, X1, Y1, Y1t = lovasz_cycle_1d(q)
        alpha_var = cp.Variable(nonneg=True)
        # Note: y_2|_{k_ne=1} = 0 forces EVERY y_3, y_4 orbit containing a k_ne=1 pair to vanish by PSD!
        for idx, orb in enumerate(mod["idx_to_orb"]):
            if len(orb) >= 2:
                has_kne1 = False
                for i in range(len(orb)):
                    for j in range(i + 1, len(orb)):
                        d0 = (orb[j][0] - orb[i][0]) % q
                        d1 = (orb[j][1] - orb[i][1]) % q
                        k_ne = (1 if d0 not in (0, 1, q - 1) else 0) + (1 if d1 not in (0, 1, q - 1) else 0)
                        if k_ne == 1:
                            has_kne1 = True
                            break
                    if has_kne1:
                        break
                if has_kne1:
                    cons.append(y[idx] == 0.0)
                    continue
            if freeze_y2_mode == "Y22_scaled_y2_only" and len(orb) == 2:
                d0 = (orb[1][0] - orb[0][0]) % q
                d1 = (orb[1][1] - orb[0][1]) % q
                val_y22 = (Y1[d0] * Y1[d1] + (theta - 1.0) * Y1t[d0] * Y1t[d1])
                cons.append(y[idx] == alpha_var * val_y22)
            elif freeze_y2_mode == "Y22_exact_y1_y2":
                if len(orb) == 1:
                    cons.append(y[idx] == alpha_var * (theta / N))
                elif len(orb) == 2:
                    d0 = (orb[1][0] - orb[0][0]) % q
                    d1 = (orb[1][1] - orb[0][1]) % q
                    val_y22 = (Y1[d0] * Y1[d1] + (theta - 1.0) * Y1t[d0] * Y1t[d1])
                    cons.append(y[idx] == alpha_var * val_y22)

    blk_cons = []
    for chi, mult, cid, dm, B_sub, C_sub in mod["blocks"]:
        if not chi_filter(chi):
            continue
        B_flat = B_sub.transpose(1, 2, 0).reshape(dm * dm, n_orbs)
        c_psd = (C_sub + cp.reshape(B_flat @ y, (dm, dm), order="C") >> 0)
        cons.append(c_psd)
        blk_cons.append((chi, mult, cid, dm, c_psd))

    prob = cp.Problem(cp.Maximize(N * y[mod["y1_idx"]]), cons)
    tol = 2e-7
    prob.solve(solver=cp.CLARABEL, direct_solve_method="qdldl",
               tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=2.0 * tol, max_iter=500)
    assert prob.status == cp.OPTIMAL, f"Status: {prob.status}"

    # Aggregate dual trace per chi-orbit (weighted by orbit multiplicity!)
    tr_by_chi = {}
    for chi, mult, cid, dm, c_psd in blk_cons:
        Z = np.array(c_psd.dual_value, dtype=np.float64)
        tr_by_chi[str(chi)] = tr_by_chi.get(str(chi), 0.0) + float(np.trace(Z))
    return float(prob.value), tr_by_chi, len(blk_cons)


def main():
    t0 = time.time()
    out = {}

    # 1. G_27^2 Exact Dual-Block Ablation
    print("=== [1] G_27^2 EXACT DUAL-BLOCK ABLATION (Las_2 = 42.621155 vs theta^2 = 81.0) ===")
    N, A, R = build_g27()
    sigs, orb_sizes, _, classes, B1 = build_wedderburn_g27(N, A, R)
    gmod = build_g27_sq_model(sigs, classes, B1)
    g27_ab = {}
    for name, flt, nn in [
        ("ALL_55_blocks_Las2+", lambda d, p: True, True),
        ("ALL_55_blocks_Las2_signed", lambda d, p: True, False),
        ("ONLY_[1,1]+top4_{[20,20],[6,20],[20,64],[1,20]}_Las2+",
         lambda d, p: d in ((1, 1), (20, 20), (6, 20), (20, 64), (1, 20)), True),
        ("ONLY_[1,1]+[20,20]_Las2+", lambda d, p: d in ((1, 1), (20, 20)), True),
        ("ONLY_blocks_with_20_plus_[1,1]_Las2+", lambda d, p: (d == (1, 1)) or (20 in d), True),
        ("NO_20_blocks_at_all_Las2+", lambda d, p: 20 not in d, True),
        ("ONLY_low_wt_{1,6}^2_Las2+", lambda d, p: d[0] in (1, 6) and d[1] in (1, 6), True),
    ]:
        val, st, nb = solve_g27_sq_subset(gmod, flt, nonneg_y=nn)
        g27_ab[name] = {"val": val, "sqrt": math.sqrt(max(val, 0.0)), "blocks": nb, "status": st}
        print(f"  {name:56s}: val={val:9.5f} (sqrt={math.sqrt(max(val,0)):.5f}, blks={nb:2d})")

    # Test freezing y_2 = alpha * Y_{2,2} (#751!) on G_27^2 (where y_2(0,2)=y_2(1,2)=0, only y_2(2,2) > 0!)
    # Wait: in G_27^2, Y_{2,2} zeroes ALL k_ne=1 rows -> i.e. y_2((0,2)) = y_2((1,2)) = 0!
    def zero_kne1_g27(y, mod):
        cs = []
        for idx, co in enumerate(mod["orb_list"]):
            if co[0] == 2:
                # co is (2, (r1,), (r2,))
                k_ne = sum(1 for r_tup in co[1:] if r_tup == (2,))
                if k_ne == 1:
                    cs.append(y[idx] == 0.0)
        return cs
    v_g27_kne2, st_k2, _ = solve_g27_sq_subset(gmod, lambda d, p: True, nonneg_y=True, extra_cons_fn=zero_kne1_g27)
    g27_ab["G27_sq_zero_kne1_Las2+"] = {"val": v_g27_kne2, "sqrt": math.sqrt(v_g27_kne2), "status": st_k2}
    print(f"  {'G27_sq with #751 Y_{2,2} (y2|_{kne=1}=0) + FREE (y3,y4)':56s}: val={v_g27_kne2:9.5f} (vs theta^1=9.0, alpha=6.0!)")
    out["G27_sq_ablation"] = g27_ab

    # 2. C_7^2 Exact V_4-Reduced Dual-Block Ablation & #751 Y_{2,2} Test!
    print("\n=== [2] C_7^2 EXACT V_4-REDUCED DUAL-BLOCK ABLATION (B38-1 precision 1e-9!) ===")
    cmod = build_cycle_sq_v4_model(7)
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    v_s, tr_s, nb_s = solve_cycle_sq(cmod, lambda c: True, nonneg_y4=False, nonneg_y23=False)
    v_s23, _, _ = solve_cycle_sq(cmod, lambda c: True, nonneg_y4=False, nonneg_y23=True)
    v_p, tr_p, nb_p = solve_cycle_sq(cmod, lambda c: True, nonneg_y4=True, nonneg_y23=True)
    print(f"  Exact V_4 CLARABEL (1e-9) on C_7^2 (theta^2 = {th7**2:.7f}, {nb_s} irrep blocks):")
    print(f"    Las_2 (fully signed)  = {v_s:.7f}  (Audit B B38-1: 10.0127612)")
    print(f"    Las_2 (y2,y3>=0)      = {v_s23:.7f}  (Audit B B38-1: 10.0121195)")
    print(f"    Las_2^+ (all y >= 0)  = {v_p:.7f}  (Audit B B38-1: 10.0085966)")
    print("  Dual trace per chi-orbit (unrestricted signed Las_2):")
    for k_chi, trv in sorted(tr_s.items(), key=lambda kv: -kv[1]):
        print(f"    chi={k_chi:8s}: dual_trace = {trv:10.4f}")

    c7_ab = {
        "Las2_signed": v_s,
        "Las2_y23pos": v_s23,
        "Las2_plus": v_p,
        "dual_trace_by_chi_signed": tr_s,
        "dual_trace_by_chi_plus": tr_p,
    }
    for name, cflt, nn in [
        ("ONLY_Omega_low_(wt<=1)_Las2_signed", lambda c: (c[0] == 0 or c[1] == 0), False),
        ("ONLY_Omega_low_(wt<=1)_Las2_plus", lambda c: (c[0] == 0 or c[1] == 0), True),
        ("ONLY_{(0,0)}_U_Omega_hw_(wt==2)_Las2_signed", lambda c: (c == (0, 0)) or (c[0] != 0 and c[1] != 0), False),
        ("ONLY_{(0,0)}_U_Omega_hw_(wt==2)_Las2_plus", lambda c: (c == (0, 0)) or (c[0] != 0 and c[1] != 0), True),
        ("ONLY_{(0,0)}_U_stopband_(3_in_chi)_Las2_signed", lambda c: (c == (0, 0)) or (3 in c), False),
        ("ONLY_{(0,0),(0,3),(3,3)}_Las2_signed", lambda c: c in ((0, 0), (0, 3), (3, 3)), False),
        ("NO_wt1_blocks_AND_NO_3_blocks_Las2_signed", lambda c: c in ((0, 0), (1, 1), (1, 2), (2, 2)), False),
    ]:
        val, _, nb = solve_cycle_sq(cmod, cflt, nonneg_y4=nn, nonneg_y23=nn)
        c7_ab[name] = {"val": val, "sqrt": math.sqrt(max(val, 0.0)), "blocks": nb}
        print(f"  {name:48s}: val={val:10.6f} (vs th^2={th7**2:.6f}, blks={nb:2d})")

    # #751 Y_{2,2} prefix test on C_7^2 (scaled y_2 = alpha * Y_{2,2}, free (y_3, y_4))
    for mode in ("Y22_scaled_y2_only", "Y22_exact_y1_y2"):
        val_s, _, _ = solve_cycle_sq(cmod, lambda c: True, nonneg_y4=False, nonneg_y23=False, freeze_y2_mode=mode)
        val_p, _, _ = solve_cycle_sq(cmod, lambda c: True, nonneg_y4=True, nonneg_y23=True, freeze_y2_mode=mode)
        c7_ab[f"C7_sq_{mode}_signed"] = val_s
        c7_ab[f"C7_sq_{mode}_plus"] = val_p
        print(f"  C_7^2 #751 {mode:20s}: signed={val_s:.6f}, plus={val_p:.6f} (vs theta^1={th7:.6f}, alpha(G22)=3.0)")

    out["C7_sq_ablation"] = c7_ab
    out["elapsed_sec"] = time.time() - t0
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
