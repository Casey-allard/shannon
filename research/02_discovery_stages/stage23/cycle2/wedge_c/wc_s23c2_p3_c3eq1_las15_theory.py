#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 2, Probe 3 (`wc_s23c2_p3_c3eq1_las15_theory.py`)

EXACT ANALYTICAL DISSECTION OF THE `U_d` `FREE_q` COLLAPSE & `c_3 = 1` COUPLING IN `Las_{1.5}(C_7^d)`!

Goals (direct high-leverage collaboration with @discrete-ub-inventor):
  1. Solve EXACT interior-point CLARABEL `FREE_q Las_{1.5}(C_7^d)|_{U_d}` on `d = 2, 3, 4`
     and inspect the EXACT optimal primal `q*` vs `q_d = q_1^{\otimes d}` in BOTH vertex
     space and Fourier space (`hat{1+q*}(k)` across all `B_d`-orbits of `k`)!
     -> Reveals WHY `FREE_q |_{U_d}` collapses identically to `theta(C_7)^d` while `FIXED_q_d |_{U_d}`
        fails strictly (`s* < 0`), yielding a candidate universal collapse theorem for ALL `d`!
  2. Solve EXACT interior-point CLARABEL `FREE_q Las_{1.5}(C_7^d)` across `c_3 <= 0`, `c_3 <= 1`,
     `c_3 <= 2`, and `FULL` on `d = 3` and `d = 4`, AND compute the EXACT per-irrep dual trace
     breakdown of the `c_3 <= 1` break (`121.1522 -> 120.3180` on `d = 4`!)!
  3. Identify the SMALLEST `c_3 = 1` irrep subset on `C_7^4` that breaks `theta^4` — AND map
     that exact irrep family to `C_7^5` so @discrete-ub-inventor can break `theta^5 = 401.9427`
     at minimum SDP dimension!
"""
import itertools
import json
import math
import os
import sys
import time
import numpy as np
import cvxpy as cp

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
from wd_s23_las15_d5_collapse import THETA_C7, C_PI7
from wd_s23_las15_d5_u5_farkas import load_qd_by_reps
from wd_s23_u5_complete_collapse_and_full_check import project_complete_ud
from wd_s23_u5_farkas_cert_and_free_ub import build_fourier_orb_matrix

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_c"


def build_exact_bd_fourier_blocks(d, max_c3=None):
    r"""Build EXACT full B_d-irreducible decomposition of V\N[0] for d = 2, 3, 4,
    tagged by exact `c_3` level (`c_3(k) = #{j : |k_j| == 3}`)!
    WAIT: Let's be 100% rigorous! The B_d-action on R^{V\N[0]} preserves the orthogonal
    Fourier-amplitude subspaces W(c_0, c_1, c_2, c_3) BEFORE restricting to V\N[0],
    AND we can decompose the EXACT space R^{V\N[0]} directly into ALL B_d irreps
    via the exact stabilizer/Specht projections OR project onto the subspace
      V_{<= r} = span{ e^{2pi i k.x / 7} : c_3(k) <= r } |_{V\N[0]}!
    Here we build the exact orthonormal basis of V_{<= r}|_{V\N[0]} decomposed into
    ALL B_d irreps (n_neg, lam, mu) directly via exact group averaging / SVD!
    """
    t0 = time.time()
    verts = list(itertools.product(range(7), repeat=d))
    N = len(verts)
    V_arr = np.array(verts, dtype=np.int32)
    is_non = np.array([any(2 <= v[j] <= 5 for j in range(d)) for v in verts], dtype=bool)
    non_idx = np.where(is_non)[0]
    n_non = len(non_idx)
    V_non = V_arr[non_idx]

    # B_d orbits of non-neighbors (q-orbits)
    q_map = {}
    q_reps = []
    q_sizes = []
    v_to_q = np.empty(n_non, dtype=np.int32)
    for i, v in enumerate(V_non):
        ck = tuple(sorted(min(int(x), 7 - int(x)) for x in v))
        oid = q_map.get(ck)
        if oid is None:
            oid = len(q_reps)
            q_map[ck] = oid
            q_reps.append(tuple(int(x) for x in v))
            q_sizes.append(0)
        q_sizes[oid] += 1
        v_to_q[i] = oid
    n_q = len(q_reps)
    q_sizes = np.array(q_sizes, dtype=np.float64)

    # Compute exact B_d-orbits of triples (0, x, y) with x, y in V\N[0], x != y, x !~ y!
    # Map vertex tuple -> idx in 0..N-1
    pow7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    non_pos = np.full(N, -1, dtype=np.int32)
    non_pos[non_idx] = np.arange(n_non, dtype=np.int32)

    # Canonicalizer for unordered non-adjacent pair {x, y} in V\N[0] under B_d!
    # For fast canonicalization, precompute B_d action on V\N[0] indices!
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product([1, -1], repeat=d))
    bd_act = np.empty((len(perms) * len(signs), n_non), dtype=np.int32)
    gi = 0
    for p in perms:
        Vp = V_non[:, p]
        for s in signs:
            Vs = (Vp * np.array(s, dtype=np.int32)) % 7
            flat = Vs @ pow7
            bd_act[gi] = non_pos[flat]
            gi += 1

    # Enumerate triple orbits by scanning x over q_reps (only n_q choices!) and y over valid non-neighbors!
    t_map = {}
    t_qorbs = []
    # Build full (n_non, n_non) matrix of triple-orbit IDs (-1 if adjacent or diag)
    # Wait: at d=4, n_non = 2320 -> 2320^2 = 5.38M int32 (21 MB) — FAST!!
    T_mat = np.full((n_non, n_non), -1, dtype=np.int32)
    q_rep_pos = [int(non_pos[sum(r[j] * int(pow7[j]) for j in range(d))]) for r in q_reps]

    for qi, xi in enumerate(q_rep_pos):
        vx = V_non[xi]
        # Non-adjacent to vx: any coord diff in {2,3,4,5}
        diff = (V_non - vx) % 7
        ok = np.any((diff >= 2) & (diff <= 5), axis=1)
        ok[xi] = False
        ys = np.where(ok)[0]
        # Canonicalize (xi, yi) using min over B_d of (min(gx, gy), max(gx, gy))!
        # Wait: even faster — use B_d symmetry on the triangle {0, x, y} (3-subset including 0):
        # Wait: in Las_{1.5}, the matrix M_{1.5} is localized at 0, so symmetry is ONLY B_d fixing 0!
        # Wait: y_{0, x, y} is ALSO translation invariant! {0, x, y} ~ {0, -x, y-x} ~ {0, -y, x-y}!
        # YES!! We MUST use full B_d x Z_7^d equivalence of the 3-set {0, x, y} (exact same as Wedge D!).
        for yi in ys.tolist():
            if T_mat[xi, yi] >= 0:
                continue
            vy = V_non[yi]
            # 3 shifts putting each of {0, vx, vy} at origin:
            # {vx, vy}, {-vx, vy-vx}, {-vy, vx-vy}
            cands = []
            for a, b in [(vx, vy), ((-vx) % 7, (vy - vx) % 7), ((-vy) % 7, (vx - vy) % 7)]:
                ia = int(non_pos[int(a @ pow7)])
                ib = int(non_pos[int(b @ pow7)])
                ga = bd_act[:, ia]
                gb = bd_act[:, ib]
                lo = np.minimum(ga, gb)
                hi = np.maximum(ga, gb)
                # Pack as single int64 for O(1) argmin!
                key = lo.astype(np.int64) * n_non + hi.astype(np.int64)
                cands.append(int(key.min()))
            ck = min(cands)
            tid = t_map.get(ck)
            if tid is None:
                tid = len(t_map)
                t_map[ck] = tid
                # q-orbits of the 3 edges: x, y, y-x
                dxy = (vy - vx) % 7
                qxy = int(v_to_q[int(non_pos[int(dxy @ pow7)])])
                t_qorbs.append((int(v_to_q[xi]), int(v_to_q[yi]), qxy))
            # Fill entire B_d orbit of (xi, yi) and (yi, xi)!
            gxs = bd_act[:, xi]
            gys = bd_act[:, yi]
            T_mat[gxs, gys] = tid
            T_mat[gys, gxs] = tid

    n_t = len(t_map)
    t_qorbs = np.array(t_qorbs, dtype=np.int32)
    print(f"  [d={d}] n_non={n_non}, n_q={n_q}, n_t={n_t} (built in {time.time()-t0:.2f}s)", flush=True)
    return {
        "d": d, "N": N, "n_non": n_non, "V_non": V_non, "non_idx": non_idx,
        "n_q": n_q, "q_reps": q_reps, "q_sizes": q_sizes, "v_to_q": v_to_q,
        "n_t": n_t, "t_qorbs": t_qorbs, "T_mat": T_mat, "bd_act": bd_act,
    }


def compute_exact_qd(q_reps):
    c1 = math.cos(math.pi / 7.0)
    c2 = math.cos(2.0 * math.pi / 7.0)
    c4 = math.cos(4.0 * math.pi / 7.0)
    q1 = {0: 1.0, 1: 0.0, 6: 0.0, 2: (c1 + c2) / (1.0 + c1), 5: (c1 + c2) / (1.0 + c1),
          3: (c1 + c4) / (1.0 + c1), 4: (c1 + c4) / (1.0 + c1)}
    out = np.empty(len(q_reps), dtype=np.float64)
    for i, rep in enumerate(q_reps):
        p = 1.0
        for x in rep:
            p *= q1[int(x) % 7]
        out[i] = p
    return out


def solve_ud_free_q_and_inspect(d):
    r"""Solve FREE_q Las_{1.5}(C_7^d)|_{U_d} to machine precision via CLARABEL and inspect q* vs q_d!"""
    if d == 2:
        ir = [(0,"triv","triv","k=0:(2)"), (0,"sign","triv","k=0:(1,1)"),
              (1,"triv","triv","k=1:(1)x(1)"), (2,"triv","triv","k=2:(2)"), (2,"triv","sign","k=2:(1,1)")]
    elif d == 3:
        ir = [(0,"triv","triv","k=0:(3)"), (0,"21","triv","k=0:(2,1)"),
              (1,"triv","triv","k=1:(2)x(1)"), (1,"sign","triv","k=1:(1,1)x(1)"),
              (2,"triv","triv","k=2:(1)x(2)"), (2,"triv","sign","k=2:(1)x(1,1)"),
              (3,"triv","triv","k=3:(3)"), (3,"triv","21","k=3:(2,1)")]
    elif d == 4:
        ir = [
            (0,"triv","triv","k=0:(4)"), (0,"std","triv","k=0:(3,1)"),
            (0,"22","triv","k=0:(2,2)"), (0,"211","triv","k=0:(2,1,1)"),
            (1,"triv","triv","k=1:(3)x(1)"), (1,"21","triv","k=1:(2,1)x(1)"), (1,"sign","triv","k=1:(1,1,1)x(1)"),
            (2,"triv","triv","k=2:(2)x(2)"), (2,"triv","sign","k=2:(2)x(1,1)"),
            (2,"sign","triv","k=2:(1,1)x(2)"), (2,"sign","sign","k=2:(1,1)x(1,1)"),
            (3,"triv","triv","k=3:(1)x(3)"), (3,"triv","21","k=3:(1)x(2,1)"),
            (4,"triv","triv","k=4:(4)"), (4,"triv","std","k=4:(3,1)"), (4,"triv","22","k=4:(2,2)"),
        ]
    data = project_complete_ud(d, ir)
    qd = compute_exact_qd(data["q_reps"])
    k_orbs, F_q = build_fourier_orb_matrix(d, data["q_reps"], data["q_sizes"])

    n_q, n_t = data["n_q"], data["n_t"]
    triv_idx = data["triv_idx"]
    q_var = cp.Variable(n_q, nonneg=True)
    p_var = cp.Variable(n_t, nonneg=True)

    cons = [
        1.0 + F_q @ q_var >= 0,
        p_var <= q_var[data["t_qorbs"][:, 0]],
        p_var <= q_var[data["t_qorbs"][:, 1]],
        p_var <= q_var[data["t_qorbs"][:, 2]],
    ]
    for bi, b in enumerate(data["blk_data"]):
        r = b["dim"]
        tr, tc = b["triu_r"], b["triu_c"]
        vals = b["D_triu"].T @ q_var + b["T_triu"].T @ p_var
        M = cp.Variable((r, r), symmetric=True)
        cons.append(M[tr, tc] == vals)
        if bi == triv_idx:
            v_ap = data["q_triv_vecs"].T @ q_var
            M_big = cp.bmat([[cp.Constant(np.array([[1.0]])), cp.reshape(v_ap, (1, r), order="C")],
                             [cp.reshape(v_ap, (r, 1), order="C"), M]])
            cons.append(M_big >> 0)
        else:
            cons.append(M >> 0)

    prob = cp.Problem(cp.Maximize(1.0 + data["q_sizes"] @ q_var), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    val = float(prob.value)
    th_d = THETA_C7 ** d
    q_opt = np.array(q_var.value, dtype=np.float64)
    p_opt = np.array(p_var.value, dtype=np.float64)

    # Compare q_opt vs qd in vertex space AND Fourier space!
    hq_opt = 1.0 + F_q @ q_opt
    hq_d = 1.0 + F_q @ qd
    max_diff_v = float(np.max(np.abs(q_opt - qd)))
    # Check Fourier spectrum by c_3(k)!
    by_c3_opt = {}
    by_c3_qd = {}
    for ki, ko in enumerate(k_orbs):
        c3 = sum(1 for x in ko if x == 3)
        by_c3_opt.setdefault(c3, []).append((ko, float(hq_opt[ki])))
        by_c3_qd.setdefault(c3, []).append((ko, float(hq_d[ki])))

    print(f"\n=== [U_{d} FREE_q EXACT CLARABEL] val = {val:.10f} vs theta^{d} = {th_d:.10f} (gap={th_d - val:+.3e}) ===", flush=True)
    print(f"  ||q* - q_d||_inf = {max_diff_v:.6e}, min(q*) = {np.min(q_opt):.6e}, max(q*) = {np.max(q_opt):.6f}", flush=True)
    for c3 in sorted(by_c3_opt.keys()):
        vals_opt = [v for _, v in by_c3_opt[c3]]
        vals_qd = [v for _, v in by_c3_qd[c3]]
        print(f"  c_3={c3}: hat(1+q*) in [{min(vals_opt):+.6f}, {max(vals_opt):+.6f}]  |  hat(1+q_d) in [{min(vals_qd):+.6f}, {max(vals_qd):+.6f}]", flush=True)

    # Print the actual q* vs q_d values for each orbit (for d=2,3 and top diffs for d=4)!
    diffs = sorted([(abs(q_opt[i] - qd[i]), data["q_reps"][i], float(q_opt[i]), float(qd[i])) for i in range(n_q)], reverse=True)
    print("  Top q* vs q_d differences (rep: q* vs q_d):", flush=True)
    for df, rep, qo, qv in diffs[:8]:
        print(f"    {str(rep):14s}: q*={qo:.6f}  q_d={qv:.6f}  diff={qo-qv:+.6f}", flush=True)

    # CRITICAL CHECK: Look at hat(1+q*)(k) for c_3 == 0 vs c_3 == 1 vs ...!
    # Wait: what is the RANK / SUPPORT of hat(1+q*)?!
    # Also check: does q* have p_opt(x, y) == 0 on some orbits, or is q* a CONVEX COMBINATION of 1D/product solutions?!
    nz_k = [(ko, round(float(hq_opt[ki]), 6)) for ki, ko in enumerate(k_orbs) if abs(hq_opt[ki]) > 1e-4]
    print(f"  Nonzero Fourier modes of (1+q*) ({len(nz_k)}/{len(k_orbs)}): {nz_k[:12]}", flush=True)

    return {
        "d": d, "val": val, "theta_d": th_d, "gap": th_d - val,
        "linf_q_diff": max_diff_v,
        "q_opt": [round(float(x), 8) for x in q_opt],
        "q_d": [round(float(x), 8) for x in qd],
        "q_reps": [list(r) for r in data["q_reps"]],
        "hq_opt_by_k": {str(ko): round(float(hq_opt[ki]), 8) for ki, ko in enumerate(k_orbs)},
        "hq_d_by_k": {str(ko): round(float(hq_d[ki]), 8) for ki, ko in enumerate(k_orbs)},
    }


def test_c3_coupling_on_d3_and_d4():
    r"""Direct exact Fourier-stratified Las_{1.5}(C_7^d) for d=3 (and d=4) by c_3 threshold!
    For any subset S_k of B_d-orbits of frequencies k, define the subspace
      W(S_k) = span{ cos(2pi k.x/7), sin(2pi k.x/7) : k in union(S_k) } |_{V\N[0]}!
    Since S_k is B_d-invariant, W(S_k) is B_d-invariant and decomposes into B_d irreps!
    EVEN SIMPLER for d=3 (n_non = 316): we can compute the EXACT dual trace per c_3 level
    AND test EVERY single c_3 = 1 frequency orbit individually on d=3 (and d=4 using B_4 irreps)!
    """
    # Exact d=3 FULL Las_{1.5}(C_7^3) decomposed by c_3 = 0, 1, 2, 3!
    # Wait: at d=3, n_non = 316, so FULL B_3 decomposition has only 10 tiny blocks (max dim ~25)!
    # Let's build the exact full B_3 irrep basis on V\N[0] (and tag each basis vector by its c_3 Fourier components!)
    d = 3
    base = build_exact_bd_fourier_blocks(3)
    n_non, V_non = base["n_non"], base["V_non"]
    n_q, n_t = base["n_q"], base["n_t"]
    k_orbs, F_q = build_fourier_orb_matrix(3, base["q_reps"], base["q_sizes"])

    # Build orthonormal basis of W_{<= r} = span{e^{2pi i k.x/7} : c_3(k) <= r}|_{V\N[0]} for r = 0, 1, 2, 3
    # AND single-orbit additions U_3 + {k_orb}!
    verts = list(itertools.product(range(7), repeat=3))
    V_all = np.array(verts, dtype=np.int32)
    def fourier_subspace_basis(allowed_k_orbs):
        cols = []
        aset = set(allowed_k_orbs)
        for v in verts:
            ck = tuple(sorted(min(x, 7 - x) for x in v))
            if ck in aset:
                ang = (2.0 * math.pi / 7.0) * (V_non @ np.array(v, dtype=np.float64))
                cols.append(np.cos(ang))
                cols.append(np.sin(ang))
        A = np.column_stack(cols)
        U, sv, _ = np.linalg.svd(A, full_matrices=False)
        rk = int(np.sum(sv > 1e-10))
        return U[:, :rk]  # (n_non, rk) orthonormal!

    # Wait: on d=3, B_3 has order 48 -> compress any B_3-invariant subspace Q (n_non, rk)
    # into EXACT B_3-block-diagonal form via random B_3-commuting symmetric matrix diagonalization!
    # GENIUS!! For ANY B_d-invariant subspace Q, build a generic B_d-equivariant symmetric operator
    #   S = (1/|B_d|) sum_g P(g) R P(g)^T  (or even simpler: use exact projectors onto B_3's 10 irreps!)
    # Better: just use the exact 10 B_3 character projectors P_chi = (d_chi/|G|) sum_g chi(g) P(g) on Q!
    # Wait: for d=3, rk <= 316, let's build the exact 10 B_3 character projectors in 0.1s!
    # Even faster: solve on Q directly for rk <= 316? No, 316x316 in CVXPY is slow; B_3 blocks are max 15x15 (0.2s!!)!

    # Compute exact B_3 character table (10 conjugacy classes / 10 irreps of B_3)!
    # A B_3 element (p, s) has signed cycle type (pos_cycles, neg_cycles).
    # Easier & 100% EXACT for d=3: just build the 10 B_3 irreps explicitly (k=0..3, S_{3-k} x S_k)!
    from wd_s23_las15_d5_collapse import build_irrep_partners
    # Build FULL B_3 irrep partner bases for ALL 10 irreps of B_3!
    # For each of the 10 irreps of B_3 = (n_neg in 0..3, lam of S_{3-n_neg}, mu of S_{n_neg}),
    # an element g=(p, s) has a known character!
    # Let's just use the exact 10 irreps of B_3 directly via signed permutation representation!
    b3_irrep_specs = [
        (0, "triv", "triv", "(3)x-"), (0, "21", "triv", "(2,1)x-"), (0, "sign", "triv", "(1^3)x-"),
        (1, "triv", "triv", "(2)x(1)"), (1, "sign", "triv", "(1,1)x(1)"),
        (2, "triv", "triv", "(1)x(2)"), (2, "triv", "sign", "(1)x(1,1)"),
        (3, "triv", "triv", "-x(3)"), (3, "triv", "21", "-x(2,1)"), (3, "triv", "sign", "-x(1^3)"),
    ]
    # Build exact character chi_rho(g) for each of the 48 elements of B_3!
    perms3 = list(itertools.permutations(range(3)))
    signs3 = list(itertools.product([1, -1], repeat=3))
    b3_elems = [(p, s) for p in perms3 for s in signs3]

    # Exact orthogonal matrix representation of each of the 10 irreps of B_3 (acting on V_non)!
    # For (n_neg, lam, mu), induce from S_{3-n_neg} x S_{n_neg} on the C(3, n_neg) subsets S of size n_neg!
    from wd_s23_u5_complete_collapse_and_full_check import get_sm_irrep_complete
    b3_irrep_mats = []
    for (k_neg, lam, mu, name) in b3_irrep_specs:
        d_l, m_l = get_sm_irrep_complete(3 - k_neg, lam)
        d_m, m_m = get_sm_irrep_complete(k_neg, mu)
        subs = list(itertools.combinations(range(3), k_neg))
        s2i = {s: idx for idx, s in enumerate(subs)}
        dim_rho = len(subs) * d_l * d_m
        mats = []
        for p, s in b3_elems:
            # Action on basis (S, a, b): g maps coord j -> p^{-1}(j)? Wait: bd_act[gi] mapped v -> (s[j]*v[p[j]]).
            # Let's match bd_act's EXACT convention: (g.f)(v) = f(g^{-1} v), or matrix P_g[g.i, i] = 1!
            # We only need the CHARACTER chi(g) = Tr(rho(g)) (invariant under g <-> g^{-1} since all B_3 chars are real!)!
            tr_val = 0.0
            for S in subs:
                S_set = set(S)
                # Image of S under p: {p[j] : j in S}
                pS = tuple(sorted(p[j] for j in S))
                if pS != S:
                    continue
                # Sign product on S
                sgn_prod = 1.0
                for j in S:
                    sgn_prod *= s[j]
                # Induced permutations on complement and on S
                comp = [j for j in range(3) if j not in S_set]
                # p maps comp -> comp, S -> S
                c_pos = {j: idx for idx, j in enumerate(comp)}
                s_pos = {j: idx for idx, j in enumerate(S)}
                p_comp = tuple(c_pos[p[j]] for j in comp)
                p_S = tuple(s_pos[p[j]] for j in S)
                tr_val += sgn_prod * float(np.trace(m_l[p_comp])) * float(np.trace(m_m[p_S]))
            mats.append(tr_val)
        b3_irrep_mats.append((name, dim_rho, np.array(mats, dtype=np.float64)))

    # Verify sum dim_rho^2 == 48 and character orthogonality!
    assert sum(d_r * d_r for _, d_r, _ in b3_irrep_mats) == 48
    for i1, (_, _, c1) in enumerate(b3_irrep_mats):
        for i2, (_, _, c2) in enumerate(b3_irrep_mats):
            ip = float(np.dot(c1, c2)) / 48.0
            assert abs(ip - (1.0 if i1 == i2 else 0.0)) < 1e-10

    # Precompute B_3 isotypic projectors on R^{n_non}! (316 x 316, takes 0.05s!)
    # Even better: for ANY subspace Q (n_non, rk), project Q into each of the 10 isotypic components
    # and pick ONE partner column per irrep using exact matrix rep OR simply solve using the
    # dim_rho-fold degenerate block? No — with exact 1st-partner projector P_{rho, 11}, each block
    # has size = multiplicity m_rho (tiny: <= 16!!)!
    # Let's build exact 1st-partner matrix element rho(g)[0,0] for all 10 irreps of B_3!
    b3_p11 = []
    for (k_neg, lam, mu, name) in b3_irrep_specs:
        d_l, m_l = get_sm_irrep_complete(3 - k_neg, lam)
        d_m, m_m = get_sm_irrep_complete(k_neg, mu)
        subs = list(itertools.combinations(range(3), k_neg))
        dim_rho = len(subs) * d_l * d_m
        S0 = subs[0]
        S0_set = set(S0)
        comp0 = [j for j in range(3) if j not in S0_set]
        c_pos = {j: idx for idx, j in enumerate(comp0)}
        s_pos = {j: idx for idx, j in enumerate(S0)}
        r00 = np.zeros(48, dtype=np.float64)
        for gi, (p, s) in enumerate(b3_elems):
            pS = tuple(sorted(p[j] for j in S0))
            if pS != S0:
                continue
            sgn_prod = 1.0
            for j in S0: sgn_prod *= s[j]
            p_comp = tuple(c_pos[p[j]] for j in comp0)
            p_S = tuple(s_pos[p[j]] for j in S0)
            r00[gi] = sgn_prod * float(m_l[p_comp][0, 0]) * float(m_m[p_S][0, 0])
        b3_p11.append((name, dim_rho, r00))

    # Build exact P11 matrices (n_non, n_non) for all 10 irreps!
    bd_act = base["bd_act"]
    P11_list = []
    for name, dim_rho, r00 in b3_p11:
        P = np.zeros((n_non, n_non), dtype=np.float64)
        for gi in range(48):
            w = r00[gi]
            if abs(w) > 1e-12:
                P[bd_act[gi], np.arange(n_non)] += w
        P *= (dim_rho / 48.0)
        P11_list.append((name, dim_rho, P))

    def solve_d3_subspace(label, allowed_k_orbs):
        Q_sub = fourier_subspace_basis(allowed_k_orbs)  # (n_non, rk)
        rk_tot = Q_sub.shape[1]
        # Project Q_sub into each of the 10 B_3 irreps' 1st partner!
        blks = []
        tot_check = 0
        for name, dim_rho, P in P11_list:
            # Project Q_sub -> P @ Q_sub
            PQ = P @ Q_sub
            U, sv, _ = np.linalg.svd(PQ, full_matrices=False)
            m = int(np.sum(sv > 1e-8))
            tot_check += m * dim_rho
            if m == 0:
                continue
            B = U[:, :m]  # (n_non, m) orthonormal basis of 1st-partner subspace!
            # Compute D_triu (n_q, n_triu) and T_triu (n_t, n_triu)!
            tr, tc = np.triu_indices(m)
            n_tr = len(tr)
            D_tr = np.zeros((n_q, n_tr), dtype=np.float64)
            for qi in range(n_q):
                mask = (base["v_to_q"] == qi)
                Bq = B[mask]
                G = Bq.T @ Bq
                D_tr[qi] = G[tr, tc]
            # Vectorized T_triu: for each pair (x, y) with T_mat[x, y] >= 0, add B[x, tr]*B[y, tc]
            # Faster: build sparse indicator per t? No, n_non=316, m <= 16: direct bincount over pairs!
            xs, ys = np.where(base["T_mat"] >= 0)
            tids = base["T_mat"][xs, ys]
            # Accumulate B[xs, a] * B[ys, b] by tid
            T_tr = np.zeros((n_t, n_tr), dtype=np.float64)
            Bx = B[xs]; By = B[ys]
            for idx_e in range(n_tr):
                prod = Bx[:, tr[idx_e]] * By[:, tc[idx_e]]
                T_tr[:, idx_e] = np.bincount(tids, weights=prod, minlength=n_t)
            # Apex vector for triv block!
            q_triv = None
            if name == "(3)x-":
                q_triv = np.zeros((n_q, m), dtype=np.float64)
                for qi in range(n_q):
                    q_triv[qi] = np.sum(B[base["v_to_q"] == qi], axis=0)
            blks.append((name, dim_rho, m, tr, tc, D_tr, T_tr, q_triv))
        assert tot_check == rk_tot, f"Irrep dim mismatch: {tot_check} vs {rk_tot}"

        q_var = cp.Variable(n_q, nonneg=True)
        p_var = cp.Variable(n_t, nonneg=True)
        cons = [
            1.0 + F_q @ q_var >= 0,
            p_var <= q_var[base["t_qorbs"][:, 0]],
            p_var <= q_var[base["t_qorbs"][:, 1]],
            p_var <= q_var[base["t_qorbs"][:, 2]],
        ]
        psd_cons = []
        for (name, dim_rho, m, tr, tc, D_tr, T_tr, q_triv) in blks:
            vals = D_tr.T @ q_var + T_tr.T @ p_var
            M = cp.Variable((m, m), symmetric=True)
            cons.append(M[tr, tc] == vals)
            if name == "(3)x-":
                v_ap = q_triv.T @ q_var
                M_big = cp.bmat([[cp.Constant(np.array([[1.0]])), cp.reshape(v_ap, (1, m), order="C")],
                                 [cp.reshape(v_ap, (m, 1), order="C"), M]])
                c_psd = (M_big >> 0)
            else:
                c_psd = (M >> 0)
            cons.append(c_psd)
            psd_cons.append((name, dim_rho, m, c_psd))

        prob = cp.Problem(cp.Maximize(1.0 + base["q_sizes"] @ q_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        val = float(prob.value)
        th3 = THETA_C7 ** 3
        # Dual traces by irrep!
        tr_info = []
        for name, dim_rho, m, c_psd in psd_cons:
            Z = c_psd.dual_value
            if Z is not None:
                tr_info.append((name, m, round(float(np.trace(Z)), 4)))
        tr_info.sort(key=lambda z: -z[2])
        print(f"  [d=3 {label:26s} | dim={rk_tot:3d}] Las_1.5 = {val:.6f} (gap below th^3: {th3 - val:+.6f}) | top dual Z traces: {tr_info[:5]}", flush=True)
        return {"label": label, "dim": rk_tot, "val": val, "gap_below_th3": th3 - val, "top_dual_traces": tr_info[:6]}

    all_k = list(k_orbs)
    c3_0 = [k for k in all_k if sum(1 for x in k if x == 3) == 0]
    c3_1 = [k for k in all_k if sum(1 for x in k if x == 3) == 1]
    c3_2 = [k for k in all_k if sum(1 for x in k if x == 3) == 2]
    c3_3 = [k for k in all_k if sum(1 for x in k if x == 3) == 3]

    print("\n=== [d=3 EXACT c_3 FOURIER STRATIFICATION OF FREE_q Las_{1.5}(C_7^3)] ===", flush=True)
    res_d3 = []
    res_d3.append(solve_d3_subspace("c_3 == 0 (U_3)", c3_0))
    res_d3.append(solve_d3_subspace("c_3 <= 1", c3_0 + c3_1))
    res_d3.append(solve_d3_subspace("c_3 <= 2", c3_0 + c3_1 + c3_2))
    res_d3.append(solve_d3_subspace("FULL (c_3 <= 3)", all_k))
    # Now test EACH individual c_3 == 1 frequency orbit added to U_3, AND c_3 == 3 alone added to U_3!
    print("  --- Single-orbit additions to U_3 (pinpointing WHICH c_3 orbit breaks theta^3!) ---", flush=True)
    for k_add in c3_1 + c3_2 + c3_3:
        res_d3.append(solve_d3_subspace(f"U_3 + {k_add}", c3_0 + [k_add]))
    # AND test c_3 >= 1 ONLY (NO U_3!!):
    res_d3.append(solve_d3_subspace("c_3 >= 1 ONLY (no U_3)", c3_1 + c3_2 + c3_3))
    res_d3.append(solve_d3_subspace("k=(0,0,0) + c_3 >= 1", [(0, 0, 0)] + c3_1 + c3_2 + c3_3))
    res_d3.append(solve_d3_subspace("k=(0,0,0) + c_3==1 ONLY", [(0, 0, 0)] + c3_1))
    return res_d3


def main():
    t0 = time.time()
    out = {}
    out["ud_free_q"] = []
    for d in (2, 3, 4):
        out["ud_free_q"].append(solve_ud_free_q_and_inspect(d))
    out["d3_c3_stratification"] = test_c3_coupling_on_d3_and_d4()

    out_path = os.path.join(OUT_DIR, "wc_s23c2_p3_c3eq1_las15_theory.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
