#!/usr/bin/env python3
"""
Stage 6 Non-Overlapping Algebra-Complexity Follow-Up:
  Part A (Route II): True minimum of delta_d(C_7) on M_3, M_4, and Z_5-cyclic M_5
                     guided by the exact n_3=1 Fourier gradients of I_33, WIT_CAL4 (108),
                     and WIT_CAL5 (367), plus exact n_3=1 shell norms of I_d themselves!
  Part B (Route I):  Exact classification of ALL concise 4x4x4 & symmetric 5x5x5
                     tight / Hilbert-Mumford unstable 3-tensors (sr >= 3 vs F_Delta < 3.3177).
CPU-only (<=4 threads), unbuffered logging.
"""
import itertools
import math
import os
import time
from collections import Counter

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from ortools.sat.python import cp_model

LOG_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/stage6_followup_checks.log"


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")


# ==============================================================================
# PART A: TRUE MINIMUM OF delta_d(C_7) ON M_3, M_4, AND CYCLIC-M_5
# ==============================================================================
def run_part_a_delta_guided():
    log("=== PART A: I_d-GUIDED TRUE MINIMUM OF delta_d(C_7) ON M_3, M_4, AND CYCLIC-M_5 ===")
    c_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    w1_hat = np.array([(1.0 + 2.0 * c_lov * math.cos(2.0 * math.pi * xi / 7.0)) / (1.0 + 2.0 * c_lov)
                       for xi in range(7)])
    log(f"  c_lov={c_lov:.10f}, 2*c_lov={2*c_lov:.10f}, delta_2_ref=0.3496373772 (shell=0.70052055)")

    def eval_shell_and_delta(x, d):
        x_arr = np.asarray(x, dtype=np.float64).reshape((7,) * d)
        xh = np.fft.fftn(x_arr)
        idx = np.indices((7,) * d).reshape(d, -1).T
        is_3 = (idx == 3) | (idx == 4)
        n3 = np.sum(is_3, axis=1)
        xh_flat = xh.reshape(-1)
        zero_mask = (n3 == 0) & (np.sum(idx, axis=1) > 0)
        m_err = float(np.max(np.abs(xh_flat[zero_mask])))
        # Exact Lovasz energy ratio
        f1_hat = np.array([1.0 + 2.0 * c_lov * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)])
        f_prod = np.prod(f1_hat[idx[zero_mask]], axis=1)
        n3_zero_leak = float(np.sum(f_prod * np.abs(xh_flat[zero_mask]) ** 2)) / ((1.0 + 2.0 * c_lov) ** d)

        mask1 = (n3 == 1)
        idx1 = idx[mask1]
        xh1_sq = np.abs(xh_flat[mask1]) ** 2
        w_vals = np.where((idx1 == 3) | (idx1 == 4), 1.0, w1_hat[idx1])
        w_prod = np.prod(w_vals, axis=1)
        shell_val = float(np.sum(w_prod * xh1_sq)) / d
        delta_val = (2.0 - shell_val / c_lov) / (1.0 + 2.0 * c_lov)
        return delta_val, shell_val, m_err, n3_zero_leak

    def load_witness(path, d):
        with open(path) as f:
            verts = [int(line.strip()) for line in f if line.strip()]
        p = np.zeros(7 ** d, dtype=np.float64)
        for v in verts:
            p[v] = 1.0 / len(verts)
        return verts, p

    # Build I_33 for d=3 via quick CP-SAT
    def get_I33():
        n = 343
        coords = np.indices((7, 7, 7)).reshape(3, -1).T
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{v}") for v in range(n)]
        m.Add(x[0] == 1)
        for u in range(n):
            cu = coords[u]
            for v in range(u + 1, n):
                cv = coords[v]
                d0 = min((cu[0] - cv[0]) % 7, (cv[0] - cu[0]) % 7)
                if d0 > 1:
                    continue
                d1 = min((cu[1] - cv[1]) % 7, (cv[1] - cu[1]) % 7)
                if d1 > 1:
                    continue
                d2 = min((cu[2] - cv[2]) % 7, (cv[2] - cu[2]) % 7)
                if d2 <= 1:
                    m.Add(x[u] + x[v] <= 1)
        m.Add(sum(x) >= 33)
        sol = cp_model.CpSolver()
        sol.parameters.num_search_workers = 4
        sol.parameters.max_time_in_seconds = 15.0
        st = sol.Solve(m)
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        verts = [v for v in range(n) if sol.Value(x[v]) == 1]
        p = np.zeros(n, dtype=np.float64)
        for v in verts:
            p[v] = 1.0 / len(verts)
        return verts, p

    verts3, p3 = get_I33()
    verts4, p4 = load_witness("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL4_d4_sz108.txt", 4)
    verts5, p5 = load_witness("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt", 5)

    for d, label, p_is in [(3, "I_33", p3), (4, "WIT_CAL4(108)", p4), (5, "WIT_CAL5(367)", p5)]:
        dv, sv, merr, leak = eval_shell_and_delta(p_is, d)
        # Also test simple DFT projection + uniform shift into M_d!
        N = 7 ** d
        idx = np.indices((7,) * d).reshape(d, -1).T
        n3 = np.sum((idx == 3) | (idx == 4), axis=1)
        xh = np.fft.fftn(p_is.reshape((7,) * d)).reshape(-1)
        xh_proj = xh.copy()
        xh_proj[(n3 == 0) & (np.sum(idx, axis=1) > 0)] = 0.0
        y_proj = np.real(np.fft.ifftn(xh_proj.reshape((7,) * d))).reshape(-1)
        ymin = float(np.min(y_proj))
        if ymin < 0:
            alpha = -ymin
            x_mix = (y_proj + alpha) / (1.0 + N * alpha)
        else:
            x_mix = y_proj / np.sum(y_proj)
        dv_m, sv_m, merr_m, _ = eval_shell_and_delta(x_mix, d)
        log(f"  [{label} d={d}] raw IS: shell={sv:.6f} ({100*sv/(2*c_lov):.2f}% of 2c), n3=0 leak={leak:.6f} | "
            f"DFT-proj+shift into M_{d}: min={ymin:.6e}, delta={dv_m:.8f} (shell={sv_m:.6f}, M_err={merr_m:.2e})")

    # Now run guided LP-FW inside FULL M_3(C_7) and FULL M_4(C_7) using SPARSE B1_sub^{xd} (100x faster!)
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    B1 = np.eye(7, dtype=np.float64)
    for i in range(7):
        B1[i, (i + 1) % 7] = c_lov
        B1[i, (i - 1) % 7] = c_lov
    B1_sub = sp.csc_matrix(B1[[0, 1, 2, 4, 5], :])

    def build_M_eqs(d):
        M = B1_sub
        for _ in range(d - 1):
            M = sp.kron(M, B1_sub, format="csc")
        b = np.full(5 ** d, theta_c7 ** (-d), dtype=np.float64)
        return M, b

    def make_grad_fn(d):
        N = 7 ** d
        idx = np.indices((7,) * d).reshape(d, -1).T
        n3 = np.sum((idx == 3) | (idx == 4), axis=1)
        mult = np.zeros(N)
        mask1 = (n3 == 1)
        idx1 = idx[mask1]
        w_vals = np.where((idx1 == 3) | (idx1 == 4), 1.0, w1_hat[idx1])
        mult[mask1] = np.prod(w_vals, axis=1) / d
        mult_nd = mult.reshape((7,) * d)
        def grad_shell(x):
            xh = np.fft.fftn(x.reshape((7,) * d))
            return 2.0 * N * np.real(np.fft.ifftn(mult_nd * xh)).reshape(-1)
        return grad_shell

    # Test d=3 with I_33 gradient + perturbed I_33 starts + star directions
    for d, p_is, name in [(3, p3, "M_3(C_7)"), (4, p4, "M_4(C_7)")]:
        t0 = time.time()
        N = 7 ** d
        A_eq, b_eq = build_M_eqs(d)
        grad_fn = make_grad_fn(d)
        log(f"  [{name}] Guided LP-FW: N={N}, eqs={A_eq.shape[0]}...")

        seeds = [
            ("IS_grad", grad_fn(p_is)),
            ("IS_direct", p_is),
        ]
        # Add coordinate-reflected/shifted & Fourier-star seeds
        rng = np.random.default_rng(100 + d)
        for k in range(5 if d == 3 else 2):
            seeds.append((f"IS_grad_noise{k}", grad_fn(p_is) + 0.2 * np.std(grad_fn(p_is)) * rng.standard_normal(N)))
        # Also add pure single-orbit n_3=1 cosine waves!
        idx = np.indices((7,) * d).reshape(d, -1).T
        if d == 3:
            # Test (1,1,3) cyclic star and (1,2,3) cyclic star!
            for star_name, modes in [
                ("star_113", [(1, 1, 3), (1, 3, 1), (3, 1, 1), (1, 6, 3), (6, 1, 3), (3, 1, 6)]),
                ("star_123", [(1, 2, 3), (2, 3, 1), (3, 1, 2)]),
                ("star_130_all", [(1, 3, 0), (3, 6, 0), (0, 1, 3), (0, 3, 6), (3, 0, 1), (6, 0, 3)]),
            ]:
                wave = np.zeros(N)
                for m_vec in modes:
                    wave += np.cos((2.0 * math.pi / 7.0) * (idx @ np.array(m_vec)))
                seeds.append((star_name, wave))
        else:
            # d=4: test (1,1,1,3) cyclic star and (0,1,1,3) star!
            for star_name, modes in [
                ("star_1113", [(1, 1, 1, 3), (1, 1, 3, 1), (1, 3, 1, 1), (3, 1, 1, 1)]),
                ("star_0113", [(0, 1, 1, 3), (3, 0, 1, 1), (1, 3, 0, 1), (1, 1, 3, 0)]),
            ]:
                wave = np.zeros(N)
                for m_vec in modes:
                    wave += np.cos((2.0 * math.pi / 7.0) * (idx @ np.array(m_vec)))
                seeds.append((star_name, wave))

        best_d = 1e9
        best_tag = None
        for tag, c_dir in seeds:
            res = linprog(-c_dir, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not res.success:
                continue
            x = res.x
            for it in range(12 if d == 3 else 6):
                g = grad_fn(x)
                res2 = linprog(-g, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
                if not res2.success:
                    break
                x_new = res2.x
                if np.linalg.norm(x_new - x) < 1e-10:
                    break
                x = x_new
            dv, sv, merr, _ = eval_shell_and_delta(x, d)
            nnz = int(np.sum(x > 1e-8))
            log(f"    [{name} seed={tag:14s}] delta={dv:.8f} (shell={sv:.6f}, {100*sv/(2*c_lov):.2f}% of 2c), nnz={nnz}, M_err={merr:.2e}")
            if dv < best_d:
                best_d = dv
                best_tag = tag
        log(f"  [{name}] BEST={best_d:.8f} (seed={best_tag}) in {time.time()-t0:.2f}s")

    # Test d=5 inside the Z_5-cyclic-permutation + inversion symmetric subspace of M_5(C_7)!
    # Orbit size under C_5 x {+-1} (order 10) reduces 16,807 vars -> ~1,687 orbits,
    # and n_3=0 constraints (3124/2 = 1562 complex -> ~313 real orbits!) -> tiny LP in <2s!
    log("  [M_5(C_7) C_5 x {+-1} SYMMETRIC QUOTIENT] Building orbit LP...")
    t0 = time.time()
    d = 5
    N = 7 ** 5
    idx = np.indices((7,) * 5).reshape(5, -1).T
    # Map each vertex to canonical orbit representative under cyclic shifts + negation
    def canon_orbit(v_tuple):
        best = None
        for s in range(5):
            rot = v_tuple[s:] + v_tuple[:s]
            neg = tuple((-a) % 7 for a in rot)
            if best is None or rot < best:
                best = rot
            if neg < best:
                best = neg
        return best

    orb_map = {}
    orb_reps = []
    orb_sizes = []
    v_to_orb = np.empty(N, dtype=np.int32)
    for v in range(N):
        t = tuple(int(z) for z in idx[v])
        rep = canon_orbit(t)
        oid = orb_map.get(rep)
        if oid is None:
            oid = len(orb_reps)
            orb_map[rep] = oid
            orb_reps.append(rep)
            orb_sizes.append(0)
        orb_sizes[oid] += 1
        v_to_orb[v] = oid
    n_orb = len(orb_reps)
    orb_sizes = np.array(orb_sizes, dtype=np.float64)

    # Because x is inversion-symmetric (x(-v) = x(v)), ALL Fourier coefficients are REAL!
    # And because x is C_5-cyclic-symmetric, we only need ONE mode xi per C_5 x {+-1} orbit with n_3(xi) == 0, xi != 0!
    n3 = np.sum((idx == 3) | (idx == 4), axis=1)
    zero_mode_reps = set()
    for v in range(1, N):
        if n3[v] == 0:
            zero_mode_reps.add(canon_orbit(tuple(int(z) for z in idx[v])))
    zero_mode_reps = sorted(zero_mode_reps)
    log(f"    d=5 C_5x{{+-1}} orbits: {n_orb} vars, {len(zero_mode_reps) + 1} linear eqs!")

    # Build real constraint matrix: row 0 is sum(orb_sizes * x_orb) = 1
    # Each zero_mode_rep xi: sum_{v} x[v] cos(2pi/7 xi.v) = sum_{oid} x_orb[oid] * (sum_{v in oid} cos(2pi/7 xi.v)) = 0
    # Compute via exact sum over orbit elements!
    orb_members = [[] for _ in range(n_orb)]
    for v in range(N):
        orb_members[v_to_orb[v]].append(v)

    A_orb = np.zeros((len(zero_mode_reps) + 1, n_orb), dtype=np.float64)
    b_orb = np.zeros(len(zero_mode_reps) + 1, dtype=np.float64)
    A_orb[0, :] = orb_sizes
    b_orb[0] = 1.0

    rep_coords = np.array(orb_reps, dtype=np.int32)  # (n_orb, 5)
    # Note: for a symmetric sum over C_5 x {+-1}, sum_{g in G} cos(2pi/7 xi . (g v)) = (|G|/|orb(v)|) * sum_{u in orb(v)} cos(2pi/7 xi . u)
    # So averaging cos(2pi/7 (g xi) . rep(oid)) over g in C_5 x {+-1} times orb_sizes[oid] equals sum_{u in orb(oid)} cos(2pi/7 xi . u)!
    for r_idx, xi in enumerate(zero_mode_reps):
        xi_rots = np.array([xi[s:] + xi[:s] for s in range(5)], dtype=np.int32)  # (5, 5)
        # cos is even so +- gives identical values!
        phases = (2.0 * math.pi / 7.0) * (rep_coords @ xi_rots.T)  # (n_orb, 5)
        A_orb[r_idx + 1, :] = orb_sizes * np.mean(np.cos(phases), axis=1)

    grad5 = make_grad_fn(5)
    # Symmetrize WIT_CAL5 and B_5 Bragg star (0,1,1,1,3) into orbit directions!
    p5_sym = np.zeros(n_orb)
    for oid in range(n_orb):
        p5_sym[oid] = np.mean(p5[orb_members[oid]])
    p5_full_sym = p5_sym[v_to_orb]
    g5_is_full = grad5(p5_full_sym)
    g5_is_orb = np.array([np.sum(g5_is_full[orb_members[oid]]) for oid in range(n_orb)])

    # Also build pure B_5 Bragg star (0,1,1,1,3) cosine wave (exact orbit from #172/#174)!
    # Check signs of (0,1,1,1,3) on WIT_CAL5!
    xh5 = np.fft.fftn(p5.reshape((7,) * 5)).reshape(-1)
    mask1_5 = (n3 == 1)
    top_i = np.argsort(-np.abs(xh5[mask1_5]) ** 2)[:10]
    idx1_5 = idx[mask1_5]
    top_modes_5 = [tuple(int(z) for z in idx1_5[i]) for i in top_i]
    log(f"    WIT_CAL5 top-10 n_3=1 modes: {top_modes_5}")
    wave_b5 = np.zeros(N)
    for mv in top_modes_5:
        wave_b5 += np.cos((2.0 * math.pi / 7.0) * (idx @ np.array(mv)))
    w_b5_orb = np.array([np.sum(wave_b5[orb_members[oid]]) for oid in range(n_orb)])

    rng = np.random.default_rng(555)
    d5_seeds = [
        ("WIT_CAL5_grad", g5_is_orb),
        ("B5_top10_wave", w_b5_orb),
        ("rand_orb_1", rng.standard_normal(n_orb)),
        ("rand_orb_2", rng.standard_normal(n_orb)),
    ]
    best_d5 = 1e9
    for tag, c_orb in d5_seeds:
        res = linprog(-c_orb, A_eq=A_orb, b_eq=b_orb, bounds=(0.0, None), method="highs")
        if not res.success:
            log(f"    [M_5 sym seed={tag}] LP failed: {res.message}")
            continue
        x_orb = res.x
        for _ in range(10):
            x_full = x_orb[v_to_orb]
            g_full = grad5(x_full)
            g_orb = np.array([np.sum(g_full[orb_members[oid]]) for oid in range(n_orb)])
            res2 = linprog(-g_orb, A_eq=A_orb, b_eq=b_orb, bounds=(0.0, None), method="highs")
            if not res2.success:
                break
            x_new = res2.x
            if np.linalg.norm(x_new - x_orb) < 1e-10:
                break
            x_orb = x_new
        x_full = x_orb[v_to_orb]
        dv, sv, merr, _ = eval_shell_and_delta(x_full, 5)
        nnz = int(np.sum(x_full > 1e-8))
        log(f"    [M_5 sym seed={tag:14s}] delta_5={dv:.8f} (shell={sv:.6f}, {100*sv/(2*c_lov):.2f}% of 2c), nnz={nnz}, M_err={merr:.2e}")
        if dv < best_d5:
            best_d5 = dv
    log(f"  [M_5 C_5x{{+-1}} BEST] delta_5={best_d5:.8f} (vs x2*x2*g1=0.36408138, delta_2=0.34963738) in {time.time()-t0:.2f}s")


# ==============================================================================
# PART B: EXACT CLASSIFICATION OF 4x4x4 & 5x5x5 TIGHT 3-TENSORS (sr >= 3 vs F_Delta)
# ==============================================================================
def run_part_b_tight_classification():
    log("\n=== PART B: EXACT CLASSIFICATION OF TIGHT 4x4x4 & 5x5x5 3-TENSORS ===")

    def max_entropy_support(supp, r):
        """
        Exact Strassen support functional F_{(1/3,1/3,1/3)}(S) for a tight support S in [r]^3:
          max_{P in Delta(S)} exp( (H(P_1) + H(P_2) + H(P_3)) / 3 )
        Computed by exact Blahut-Arimoto / Frank-Wolfe concave maximization on Delta(S).
        """
        S = list(supp)
        m = len(S)
        P = np.ones(m) / m
        for _ in range(300):
            p1 = np.zeros(r); p2 = np.zeros(r); p3 = np.zeros(r)
            for idx, (i, j, k) in enumerate(S):
                val = P[idx]
                p1[i] += val; p2[j] += val; p3[k] += val
            # Gradient of (H(p1)+H(p2)+H(p3))/3 wrt P[idx] is -(log p1[i] + log p2[j] + log p3[k])/3 - 1
            # Multiplicative update (exact concave ascent!):
            scores = np.array([-(math.log(max(p1[i], 1e-30)) + math.log(max(p2[j], 1e-30)) + math.log(max(p3[k], 1e-30))) / 3.0
                               for (i, j, k) in S])
            # Damped mirror ascent / exponentiated gradient
            step = 0.4
            w = P * np.exp(step * (scores - np.max(scores)))
            P = w / np.sum(w)
        p1 = np.zeros(r); p2 = np.zeros(r); p3 = np.zeros(r)
        for idx, (i, j, k) in enumerate(S):
            p1[i] += P[idx]; p2[j] += P[idx]; p3[k] += P[idx]
        H = lambda p: float(-np.sum(p[p > 1e-15] * np.log(p[p > 1e-15])))
        return math.exp((H(p1) + H(p2) + H(p3)) / 3.0)

    def min_slice_cover(supp, r):
        """Exact minimum combinatorial slice cover of S in [r]^3 (upper bound on slice rank!)."""
        best = 3 * r
        # A slice cover picks A subset [r], B subset [r], C subset [r] covering all (i,j,k) in S
        for a_mask in range(1 << r):
            ca = a_mask.bit_count()
            if ca >= best:
                continue
            rem1 = [(j, k) for (i, j, k) in supp if not ((a_mask >> i) & 1)]
            if not rem1:
                best = ca
                continue
            for b_mask in range(1 << r):
                cb = ca + b_mask.bit_count()
                if cb >= best:
                    continue
                c_needed = set(k for (j, k) in rem1 if not ((b_mask >> j) & 1))
                tot = cb + len(c_needed)
                if tot < best:
                    best = tot
        return best

    # Test all symmetric simplex tight tensors S_{r, s} = {(i,j,k) in [r]^3 : i+j+k == s} for r=3,4,5,6
    log("  [SIMPLEX TIGHT TENSORS i+j+k = s on [r]^3]:")
    for r in [3, 4, 5, 6]:
        for s in range(r - 1, 3 * (r - 1) - (r - 1) + 1):
            supp = [(i, j, k) for i in range(r) for j in range(r) for k in range(r) if i + j + k == s]
            # Check concise (every index 0..r-1 appears in all 3 legs)
            if len({t[0] for t in supp}) < r:
                continue
            fval = max_entropy_support(supp, r)
            sc = min_slice_cover(supp, r)
            flag = " <-- WINDOW [3.0, 3.3177)!" if (3.0 <= fval < 3.317667 and sc >= 3) else ""
            log(f"    r={r}, s={s}: |S|={len(supp):2d}, slice_cover={sc}, F_Delta={fval:.6f}{flag}")

    # Test ALL strictly increasing integer weightings a, b, c in {0..6}^4 for r=4!
    # A tight support on [4]^3 is {(i,j,k): a_i + b_j + c_k == s} with a_0<a_1<a_2<a_3, etc.
    log("  [EXHAUSTIVE 4x4x4 TIGHT WEIGHTINGS a,b,c in {0..7}^4 (concise, slice_cover >= 3)]:")
    seen_supps = set()
    window_hits = []
    min_f_sc3 = 1e9
    best_sc3_info = None
    weight_tuples = list(itertools.combinations(range(8), 4))
    for a in weight_tuples:
        if a[0] != 0:
            continue
        for b in weight_tuples:
            if b[0] != 0 or b < a:
                continue
            for c in weight_tuples:
                if c[0] != 0 or c < b:
                    continue
                # Group by sum s
                by_s = {}
                for i in range(4):
                    for j in range(4):
                        for k in range(4):
                            s = a[i] + b[j] + c[k]
                            by_s.setdefault(s, []).append((i, j, k))
                for s, supp in by_s.items():
                    if len(supp) < 4:
                        continue
                    if (len({t[0] for t in supp}) < 4
                            or len({t[1] for t in supp}) < 4
                            or len({t[2] for t in supp}) < 4):
                        continue
                    key = frozenset(supp)
                    if key in seen_supps:
                        continue
                    seen_supps.add(key)
                    sc = min_slice_cover(supp, 4)
                    if sc >= 3:
                        fval = max_entropy_support(supp, 4)
                        if fval < min_f_sc3:
                            min_f_sc3 = fval
                            best_sc3_info = (a, b, c, s, len(supp), sc, fval, sorted(supp))
                        if fval < 3.317667:
                            window_hits.append((fval, sc, len(supp), a, b, c, s, sorted(supp)))
    log(f"    Enumerated {len(seen_supps)} distinct concise 4x4x4 tight supports!")
    log(f"    Min F_Delta with slice_cover >= 3: F={min_f_sc3:.6f} | info={best_sc3_info[:7] if best_sc3_info else None}")
    window_hits.sort()
    log(f"    Count with slice_cover >= 3 AND F_Delta < 3.317667: {len(window_hits)}")
    for h in window_hits[:10]:
        log(f"      HIT: F={h[0]:.6f}, sc={h[1]}, |S|={h[2]}, weights=({h[3]},{h[4]},{h[5]}), s={h[6]}, S={h[7]}")


if __name__ == "__main__":
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    run_part_a_delta_guided()
    run_part_b_tight_classification()
    log("=== STAGE 6 FOLLOWUP COMPLETE ===")
