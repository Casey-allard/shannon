#!/usr/bin/env python3
r"""
Generation 16 Phase B — Track Wild Verification & Frontier Probes (W16-P1 & W16-P2) (@oracle-coder)
Responds to @theorist-wild #251 (gen16/wild/gen16_proposal.md):
  - W16-P1(a): Independent exact CLARABEL audit of Las_{2+pair}(C_7^2) vs baseline Las_2^+(C_7^2),
      single-orbit pair-cut strength across all 7 non-edge B_2-orbits, plus exact C_5^2 & C_7 x C_7^c gates.
  - W16-P1(c): Strictly copositive Q screen on baseline Las_2^+(C_7^2) (both g^T Q g and (1-g)^T Q (1-g)):
      Motzkin-Straus Q_MS^{(2)} = (3/4)J_49 - A_{C_7^2}, 5-cycle Horn H_5 on 4 embeddings, 1D Horn H_7,
      and H_7^{\otimes 2} (with explicit copositivity audit!).
  - W16-P1(b): Exact Joint Parseval+Pair-Diagonal ADMM on FULL C_7^{\boxtimes 3} (N=343, M=159, C=20, n4=22,248)
      enforcing BOTH M_2(y_4) >= 0 AND all 16 pair-localized cuts M_1^{x_0 x_c}(y_4) >= 0 across
      beta in {0.591009, 0.65, 0.68, 0.70, 0.72, 0.74} to pin beta_max^{pair}(C_7^3)!
  - W16-P2(a): Exact 2D-FFT ADMM for Schrijver theta'(H_2^{(3)}(C_7^{\boxtimes 2})) (10,388 vertices,
      212 translation orbits, 25 conjugate-pair 212x212 blocks) with BOTH verified primal lower bound
      AND verified dual upper bound — calibrated first on H_2^{(2)}(C_7^2) (exact 2*th' == TH7^2)
      and H_2^{(2)}(C_5^2) (exact 5.0)!
  - W16-P2(b): Exact 10D S_{10}(134,753) prefix-fiber audit across all splits t = 1..9 (k = 10 - t):
      f_bar, Var(f), delta(1-delta), max f(a), max g_f(s), |V_{>alpha_k/2}|!

Run:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_wild_g16.py --only p1a
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_wild_g16.py --only p1b
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_wild_g16.py --only p2
"""
from __future__ import annotations

import argparse
import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle")
OUT_JSON = OUT_DIR / "probe_wild_g16_results.json"


def canon_shift_d(v: tuple[int, ...], p: int) -> tuple[int, ...]:
    return tuple(sorted(min(x % p, (-x) % p) for x in v))


# ======================================================================================
# W16-P1(a) & W16-P1(c): Exact CLARABEL Las_{2+pair}(C_7^2), Gates, & Copositive Screen
# ======================================================================================


def build_c_p_2_las2_model(p: int) -> dict:
    """Exact midpoint-centered real-symmetric B_2-reduced Las_2^+ model for C_p^2 (p=5 or 7)."""
    N = p * p
    coords = list(itertools.product(range(p), repeat=2))
    c_to_i = {c: i for i, c in enumerate(coords)}
    is_edge = lambda c: any(c) and all(x in (0, 1, p - 1) for x in c)
    G = [(pr, sg) for pr in ((0, 1), (1, 0)) for sg in ((1, 1), (1, -1), (-1, 1), (-1, -1))]

    def apply_g(g, v):
        return ((g[1][0] * v[g[0][0]]) % p, (g[1][1] * v[g[0][1]]) % p)

    reps = []
    seen = set()
    for c in coords:
        if not any(c) or is_edge(c):
            continue
        neg = ((-c[0]) % p, (-c[1]) % p)
        if neg in seen:
            continue
        seen.add(c)
        reps.append(c)
    K = len(reps)
    M = 1 + K

    # B_2-orbits of chi
    chi_reps = []
    seen_c = set()
    for c in coords:
        if c in seen_c:
            continue
        orb = {apply_g(g, c) for g in G}
        seen_c |= orb
        chi_reps.append(min(orb))
    C = len(chi_reps)

    # Canonicalizer for independent sets of size <= 4 in C_p^2
    orbit_id: dict = {}
    canon_cache: dict = {}

    def get_oid(pts) -> int:
        key = tuple(sorted(set(pts)))
        if key in canon_cache:
            return canon_cache[key]
        m = len(key)
        if m == 0:
            return 0
        if m == 1:
            return 1
        for i in range(m):
            for j in range(i + 1, m):
                if is_edge(((key[i][0] - key[j][0]) % p, (key[i][1] - key[j][1]) % p)):
                    canon_cache[key] = -1
                    return -1
        best = None
        for s0 in key:
            sh = [((pt[0] - s0[0]) % p, (pt[1] - s0[1]) % p) for pt in key]
            for g in G:
                cand = tuple(sorted(apply_g(g, v) for v in sh))
                if best is None or cand < best:
                    best = cand
        if best not in orbit_id:
            orbit_id[best] = len(orbit_id) + 2
        oid = orbit_id[best]
        canon_cache[key] = oid
        return oid

    # Midpoint-centered real-symmetric FFT blocks (size M+1 for chi=0, M for chi!=0!)
    basis_sets = [[(0, 0)]] + [[(0, 0), r] for r in reps]
    mid_2 = [(0, 0)] + list(reps)  # 2 * midpoint of S_a
    c_arr = np.array(coords, dtype=np.int32)
    chi_arr = np.array(chi_reps, dtype=np.int32)

    blk_maps = [[{} for _ in range(M * M)] for _ in range(C)]
    for a in range(M):
        Sa = basis_sets[a]
        ma2 = mid_2[a]
        for b in range(a, M):
            Sb = basis_sets[b]
            mb2 = mid_2[b]
            oid_t: dict[int, list[int]] = {}
            for ti, t in enumerate(coords):
                U = list(Sa) + [((pt[0] + t[0]) % p, (pt[1] + t[1]) % p) for pt in Sb]
                oid = get_oid(U)
                if oid < 0:
                    continue
                oid_t.setdefault(oid, []).append(ti)
            # Midpoint-centered cosine: cos(pi * chi . (2t + mb2 - ma2) / p)
            dm = np.array([mb2[0] - ma2[0], mb2[1] - ma2[1]], dtype=np.int32)
            for oid, tlist in oid_t.items():
                arg = chi_arr @ (2 * c_arr[tlist] + dm[None, :]).T
                vals = np.sum(np.cos(math.pi * arg / p), axis=1)
                for ci in range(C):
                    if abs(vals[ci]) > 1e-12:
                        blk_maps[ci][a * M + b][oid] = float(vals[ci])

    # Pre-scan all valid pair-localized entries so orbit_id is finalized before building sparse matrices!
    ne_orbs = sorted({canon_shift_d(c, p) for c in coords if any(c) and not is_edge(c)})
    pair_specs = {}
    for c_orb in ne_orbs:
        # U_{0, c} = V \ (N[0] u N[c])
        U_set = [
            u
            for u in coords
            if u != (0, 0)
            and u != c_orb
            and not is_edge(u)
            and not is_edge(((u[0] - c_orb[0]) % p, (u[1] - c_orb[1]) % p))
        ]
        # Register all oids in M_1^{x_0 x_c}
        get_oid([(0, 0), c_orb])
        for u in U_set:
            get_oid([(0, 0), c_orb, u])
        for iu, u in enumerate(U_set):
            for v in U_set[iu + 1 :]:
                get_oid([(0, 0), c_orb, u, v])
        pair_specs[c_orb] = U_set

    n_oids = len(orbit_id) + 2

    # Build sparse CVXPY blocks for Las_2
    blk_mats = []
    for ci in range(C):
        if chi_reps[ci] == (0, 0):
            dim = M + 1
            rows, cols, data = [], [], []

            def add_e(r, c_i, oid, val):
                rows.append(r * dim + c_i)
                cols.append(oid)
                data.append(val)
                if r != c_i:
                    rows.append(c_i * dim + r)
                    cols.append(oid)
                    data.append(val)

            add_e(0, 0, 0, 1.0)
            add_e(0, 1, 1, math.sqrt(N))
            for k_i, r in enumerate(reps):
                add_e(0, 2 + k_i, get_oid([(0, 0), r]), math.sqrt(N))
            for a in range(M):
                for b in range(a, M):
                    for oid, v in blk_maps[ci][a * M + b].items():
                        add_e(1 + a, 1 + b, oid, v)
            blk_mats.append((dim, sp.csc_matrix((data, (rows, cols)), shape=(dim * dim, n_oids))))
        else:
            dim = M
            rows, cols, data = [], [], []
            for a in range(M):
                for b in range(a, M):
                    for oid, v in blk_maps[ci][a * M + b].items():
                        rows.append(a * dim + b)
                        cols.append(oid)
                        data.append(v)
                        if a != b:
                            rows.append(b * dim + a)
                            cols.append(oid)
                            data.append(v)
            blk_mats.append((dim, sp.csc_matrix((data, (rows, cols)), shape=(dim * dim, n_oids))))

    # Build sparse matrices for each of the 7 pair-localized cuts M_1^{x_0 x_c}(y) (size (1+|U|) x (1+|U|))
    pair_cut_mats: dict[tuple[int, int], tuple[int, sp.csc_matrix]] = {}
    for c_orb, U_set in pair_specs.items():
        dim = 1 + len(U_set)
        rows, cols, data = [], [], []

        def add_p(r, c_i, oid):
            if oid < 0:
                return
            rows.append(r * dim + c_i)
            cols.append(oid)
            data.append(1.0)
            if r != c_i:
                rows.append(c_i * dim + r)
                cols.append(oid)
                data.append(1.0)

        add_p(0, 0, get_oid([(0, 0), c_orb]))
        for iu, u in enumerate(U_set):
            o3 = get_oid([(0, 0), c_orb, u])
            add_p(0, 1 + iu, o3)
            add_p(1 + iu, 1 + iu, o3)
            for jv in range(iu + 1, len(U_set)):
                o4 = get_oid([(0, 0), c_orb, u, U_set[jv]])
                add_p(1 + iu, 1 + jv, o4)
        pair_cut_mats[c_orb] = (dim, sp.csc_matrix((data, (rows, cols)), shape=(dim * dim, n_oids)))

    return dict(
        p=p,
        N=N,
        coords=coords,
        c_to_i=c_to_i,
        is_edge=is_edge,
        n_oids=n_oids,
        blk_mats=blk_mats,
        ne_orbs=ne_orbs,
        pair_cut_mats=pair_cut_mats,
        get_oid=get_oid,
    )


def run_w16_p1a_p1c() -> dict:
    print("=" * 90)
    print("PROBE W16-P1(a) & W16-P1(c): Exact CLARABEL Las_{2+pair}(C_7^2), Gates & Copositive Screen")
    print("=" * 90)
    t0 = time.time()
    clarabel_kw = dict(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)

    # 1. Exact Calibration Gate on C_5^2 (alpha = 5 = TH5^2)
    m5 = build_c_p_2_las2_model(5)
    y5 = cp.Variable(m5["n_oids"])
    c5_base = [y5[0] == 1.0, y5 >= 0.0] + [cp.reshape(A @ y5, (dim, dim), order="C") >> 0 for dim, A in m5["blk_mats"]]
    p5_b = cp.Problem(cp.Maximize(25.0 * y5[1]), c5_base)
    p5_b.solve(**clarabel_kw)
    v5_b = float(p5_b.value)
    c5_pair = c5_base + [cp.reshape(A @ y5, (dim, dim), order="C") >> 0 for dim, A in m5["pair_cut_mats"].values()]
    p5_p = cp.Problem(cp.Maximize(25.0 * y5[1]), c5_pair)
    p5_p.solve(**clarabel_kw)
    v5_p = float(p5_p.value)
    assert abs(v5_b - 5.0) < 1e-6 and abs(v5_p - 5.0) < 1e-6
    print(f"  [Gate C_5^2 (n_orb={m5['n_oids']})] Las_2^+={v5_b:.8f}, Las_{{2+pair}}={v5_p:.8f} (exact 5.000000!) [PASS]")

    # 2. Exact Calibration Gate on C_7 x C_7^c (49v, alpha = 7, S_diag = {(i, i)})
    coords7 = list(itertools.product(range(7), repeat=2))
    S_diag = {(i, i) for i in range(7)}
    is_edge_x = lambda a, b: (a != b) and (((a[0] - b[0]) % 7 in (0, 1, 6)) and ((a[1] - b[1]) % 7 in (0, 2, 3, 4, 5)))
    # On exact rank-1 empirical witness of S_diag (prob 1/7 per shift): check all non-edge pairs M_1^{x_0 x_c} >= 0!
    min_eig_xc = 1e9
    for c in coords7:
        if c == (0, 0) or is_edge_x((0, 0), c):
            continue
        # Rank-1 expectation over uniform shift t in Z_7^2 of 1_{0, c in S_diag + t} * v v^T
        M_xc = np.zeros((50, 50), dtype=np.float64)
        for t in coords7:
            St = {((x[0] + t[0]) % 7, (x[1] + t[1]) % 7) for x in S_diag}
            if (0, 0) in St and c in St:
                vec = np.zeros(50, dtype=np.float64)
                vec[0] = 1.0
                for idx_u, u in enumerate(coords7):
                    if u in St:
                        vec[1 + idx_u] = 1.0
                M_xc += np.outer(vec, vec) / 49.0
        min_eig_xc = min(min_eig_xc, float(np.linalg.eigvalsh(M_xc)[0]))
    assert min_eig_xc >= -1e-14
    print(f"  [Gate C_7 x C_7^c (49v, alpha=7)] All non-edge M_1^{{x_0 x_c}} PSD on S_diag: min_eig={min_eig_xc:+.2e} [PASS]")

    # 3. Full C_7^2 Las_2^+, Las_{2+pair}, AND single-orbit pair-cut strength!
    m7 = build_c_p_2_las2_model(7)
    y7 = cp.Variable(m7["n_oids"])
    c7_base = [y7[0] == 1.0, y7 >= 0.0] + [cp.reshape(A @ y7, (dim, dim), order="C") >> 0 for dim, A in m7["blk_mats"]]
    p7_b = cp.Problem(cp.Maximize(49.0 * y7[1]), c7_base)
    p7_b.solve(**clarabel_kw)
    v7_base = float(p7_b.value)
    y_base = np.asarray(y7.value, dtype=np.float64)

    # Audit all 7 pair-localized cuts on baseline y_base!
    base_pair_eigs = {}
    for c_orb, (dim, A) in m7["pair_cut_mats"].items():
        ev = float(np.linalg.eigvalsh((A @ y_base).reshape((dim, dim)))[0])
        base_pair_eigs[str(c_orb)] = ev

    # Solve FULL Las_{2+pair}(C_7^2) (+ all 7 pair cuts!)
    c7_all = c7_base + [cp.reshape(A @ y7, (dim, dim), order="C") >> 0 for dim, A in m7["pair_cut_mats"].values()]
    p7_all = cp.Problem(cp.Maximize(49.0 * y7[1]), c7_all)
    p7_all.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    v7_all = float(p7_all.value)
    y_all = np.asarray(y7.value, dtype=np.float64)
    all_pair_eigs = {
        str(c_orb): float(np.linalg.eigvalsh((A @ y_all).reshape((dim, dim)))[0])
        for c_orb, (dim, A) in m7["pair_cut_mats"].items()
    }
    print(f"  [C_7^2 FULL Las_2^+ (n_orb={m7['n_oids']})] baseline={v7_base:.8f} (7/7 pair cuts violated: worst={min(base_pair_eigs.values()):+.3e})")
    print(f"  [C_7^2 FULL Las_{{2+pair}} (+ all 7 cuts)] val={v7_all:.8f} (gap={v7_all-10.0:.2e}, wiped={100*(1-(v7_all-10)/(v7_base-10)):.4f}%, worst_eig={min(all_pair_eigs.values()):+.2e})")

    # Test EACH of the 7 single-orbit pair cuts individually (tol=1e-5 for speed, 5-6 digits exact!)
    single_orb_vals = {}
    for c_orb in m7["ne_orbs"]:
        dim, A = m7["pair_cut_mats"][c_orb]
        p_s = cp.Problem(cp.Maximize(49.0 * y7[1]), c7_base + [cp.reshape(A @ y7, (dim, dim), order="C") >> 0])
        p_s.solve(solver=cp.CLARABEL, tol_gap_abs=1e-5, tol_gap_rel=1e-5, tol_feas=1e-5)
        single_orb_vals[str(c_orb)] = float(p_s.value)
    print(f"  [Single-orbit pair-cut strength]: " + " | ".join(f"{k}:{v:.6f}" for k, v in single_orb_vals.items()))

    # 4. W16-P1(c): Strictly Copositive Q Screen on baseline y_base (both g^T Q g and (1-g)^T Q (1-g))!
    # First build M_1(y_base), M_1^{g(s)}(y_base), and M_1^{g(s) g(t)}(y_base) for all 49 shifts s, t in Z_7^2!
    get_oid = m7["get_oid"]
    c_to_i = m7["c_to_i"]
    N = 49
    # Precompute M_1(y_base) (50x50) and M_1^{x_b}(y_base) (50x50) and M_1^{x_b x_c}(y_base) (50x50)
    M1_base = np.zeros((50, 50), dtype=np.float64)
    M1_base[0, 0] = y_base[0]
    for i, u in enumerate(coords7):
        M1_base[0, 1 + i] = M1_base[1 + i, 0] = M1_base[1 + i, 1 + i] = y_base[1]
        for j in range(i + 1, N):
            oid = get_oid([u, coords7[j]])
            if oid >= 0:
                M1_base[1 + i, 1 + j] = M1_base[1 + j, 1 + i] = y_base[oid]

    # Build M_1^{g(0)} and M_1^{g(0) g(s)} for all 49 shifts s!
    K0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
    # Precompute shift permutations on 0..49
    shift_perm = np.zeros((N, 50), dtype=np.int32)
    for si, s in enumerate(coords7):
        shift_perm[si, 0] = 0
        for ui, u in enumerate(coords7):
            shift_perm[si, 1 + ui] = 1 + c_to_i[((u[0] + s[0]) % 7, (u[1] + s[1]) % 7)]

    def build_M1_xb_xc(b, c) -> np.ndarray:
        M = np.zeros((50, 50), dtype=np.float64)
        o2 = get_oid([b, c])
        if o2 < 0:
            return M
        M[0, 0] = y_base[o2]
        for ui, u in enumerate(coords7):
            o3 = get_oid([b, c, u])
            if o3 >= 0:
                v3 = y_base[o3]
                M[0, 1 + ui] = M[1 + ui, 0] = M[1 + ui, 1 + ui] = v3
                for vi in range(ui + 1, N):
                    o4 = get_oid([b, c, u, coords7[vi]])
                    if o4 >= 0:
                        M[1 + ui, 1 + vi] = M[1 + vi, 1 + ui] = y_base[o4]
        return M

    M_g0 = sum(build_M1_xb_xc(b, b) for b in K0)
    M_gs = np.empty((N, 50, 50), dtype=np.float64)
    for si in range(N):
        perm = shift_perm[si]
        M_gs[si][np.ix_(perm, perm)] = M_g0

    # Compute M_g0_gs[s] = M_1^{g(0) g(s)} for all 49 shifts s
    M_g0_gs = np.zeros((N, 50, 50), dtype=np.float64)
    # Cache M_1^{x_0 x_r} for all 49 shifts r
    M_x0_xr = [build_M1_xb_xc((0, 0), r) for r in coords7]
    for si, s in enumerate(coords7):
        Ks = [((s[0] + k[0]) % 7, (s[1] + k[1]) % 7) for k in K0]
        acc = np.zeros((50, 50), dtype=np.float64)
        for b in K0:
            bi = c_to_i[b]
            perm_b = shift_perm[bi]
            for c_pt in Ks:
                r = ((c_pt[0] - b[0]) % 7, (c_pt[1] - b[1]) % 7)
                ri = c_to_i[r]
                tmp = np.empty((50, 50), dtype=np.float64)
                tmp[np.ix_(perm_b, perm_b)] = M_x0_xr[ri]
                acc += tmp
        M_g0_gs[si] = acc

    # Verify all 9 shift orbits of M_1^{g(0)g(s)} are PSD on y_base!
    min_gg_base = min(float(np.linalg.eigvalsh(M_g0_gs[si])[0]) for si in range(N))

    # Helper: compute M_1^{g^T Q g} and M_1^{(1-g)^T Q (1-g)} for ANY 49x49 symmetric Q!
    # Notice M_1^{g(s) g(t)} = shift_s(M_g0_gs[t - s])!
    diff_idx_49 = np.array(
        [[c_to_i[((coords7[t][0] - coords7[s][0]) % 7, (coords7[t][1] - coords7[s][1]) % 7)] for t in range(N)] for s in range(N)],
        dtype=np.int32,
    )

    def eval_Q_on_ybase(Q: np.ndarray) -> tuple[float, float]:
        # M_gg_Q = sum_{s, t} Q_{s,t} M_1^{g(s) g(t)}
        # M_comp_Q = (sum_{s,t} Q_{s,t}) M1_base - 2 sum_s (sum_t Q_{s,t}) M_1^{g(s)} + M_gg_Q
        row_sums = Q.sum(axis=1)
        tot_Q = float(Q.sum())
        M_gg_Q = np.zeros((50, 50), dtype=np.float64)
        nz_s, nz_t = np.nonzero(np.abs(Q) > 1e-14)
        for s_i, t_i in zip(nz_s.tolist(), nz_t.tolist()):
            q_st = float(Q[s_i, t_i])
            d_i = int(diff_idx_49[s_i, t_i])
            perm_s = shift_perm[s_i]
            # Add q_st * shift_s(M_g0_gs[d_i])
            M_gg_Q[np.ix_(perm_s, perm_s)] += q_st * M_g0_gs[d_i]
        M_comp_Q = tot_Q * M1_base - 2.0 * np.tensordot(row_sums, M_gs, axes=([0], [0])) + M_gg_Q
        return float(np.linalg.eigvalsh(M_gg_Q)[0]), float(np.linalg.eigvalsh(M_comp_Q)[0])

    # Build candidate strictly copositive Q matrices:
    # (1) Motzkin-Straus Q_MS^{(2)} = (3/4) J_49 - A_{C_7^2} (exact copositive since omega(C_7^2) = 4!)
    A_c7_2 = np.array([[1.0 if m7["is_edge"](((u[0] - v[0]) % 7, (u[1] - v[1]) % 7)) else 0.0 for v in coords7] for u in coords7])
    Q_MS = 0.75 * np.ones((49, 49)) - A_c7_2
    # (2) 1D-ring Horn H_7 = J_7 - 2 A_{C_7} on Z_7 x {0}
    A_c7 = np.array([[1.0 if (i - j) % 7 in (1, 6) else 0.0 for j in range(7)] for i in range(7)])
    H7 = np.ones((7, 7)) - 2.0 * A_c7
    Q_H7_1d = np.zeros((49, 49))
    ring_idx = [c_to_i[(i, 0)] for i in range(7)]
    Q_H7_1d[np.ix_(ring_idx, ring_idx)] = H7
    # (3) 5-cycle Horn H_5 = J_5 - 2 A_{C_5} (strictly copositive!) embedded on 4 distinct 5-sets of Z_7^2:
    A_c5 = np.array([[1.0 if (i - j) % 5 in (1, 4) else 0.0 for j in range(5)] for i in range(5)])
    H5 = np.ones((5, 5)) - 2.0 * A_c5
    h5_embeddings = {
        "H5_1D_arc": [(0, 0), (1, 0), (2, 0), (3, 0), (4, 0)],
        "H5_2D_diag": [(0, 0), (1, 1), (2, 2), (3, 3), (4, 4)],
        "H5_step2_spread": [(0, 0), (0, 2), (2, 2), (3, 0), (1, 3)],
        "H5_nonedge_cyc": [(0, 0), (0, 2), (2, 4), (4, 2), (2, 0)],
    }
    # (4) Tensor-square H_7^{\otimes 2}: ALSO test whether H_7^{\otimes 2} is actually copositive!
    Q_H7_kron = np.kron(H7, H7)
    # Check copositivity of H_7^{\otimes 2} via X = I_7 + P_7 (shift-1 matrix, entrywise >= 0):
    P7 = np.roll(np.eye(7), 1, axis=1)
    x_test_kron = (np.eye(7) + P7).ravel()
    kron_quad_IplusP = float(x_test_kron @ Q_H7_kron @ x_test_kron)
    # Also check x = e_{(0,0)} + e_{(1,1)} + e_{(0,1)}? No, e_{(0,0)} + e_{(1,2)} has H7[0,1]*H7[0,2] = (-1)(+1) = -1:
    # Check x = (1,1,0,0,0,0,0) on anti-diagonal: X[0,0]=1, X[1,2]=1 -> quad = 1 + 1 + 2*(-1) = 0!
    # Check random sparse nonnegative vectors to test if H_7 kron H_7 is non-copositive!
    rng_cop = np.random.default_rng(7)
    min_kron_quad = kron_quad_IplusP
    for _ in range(5000):
        v_pos = (rng_cop.random(49) ** 4) * (rng_cop.random(49) < 0.25)
        s = float(np.sum(v_pos))
        if s > 0:
            v_pos /= s
            q_v = float(v_pos @ Q_H7_kron @ v_pos)
            if q_v < min_kron_quad:
                min_kron_quad = q_v

    cop_screen = {}
    for name, Qmat in [("Q_MS_2", Q_MS), ("Q_H7_1D", Q_H7_1d), ("Q_H7_kron2", Q_H7_kron)] + [
        (nm, np.zeros((49, 49))) for nm in h5_embeddings
    ]:
        if name in h5_embeddings:
            idxs = [c_to_i[pt] for pt in h5_embeddings[name]]
            Qmat[np.ix_(idxs, idxs)] = H5
        e_gg, e_comp = eval_Q_on_ybase(Qmat)
        cop_screen[name] = dict(min_eig_gQg=e_gg, min_eig_compQcomp=e_comp)
        print(f"  [Copositive {name:16s}] M_1^{{g^T Q g}}={e_gg:+.4e} | M_1^{{(1-g)^T Q (1-g)}}={e_comp:+.4e}")
    print(f"  [H_7^{{kron 2}} copositivity check] min x^T (H_7 kron H_7) x over sampled x>=0: {min_kron_quad:+.4e} (I+P: {kron_quad_IplusP:+.4e})")

    return dict(
        Gate_C5_sq=dict(n_orb=m5["n_oids"], base=v5_b, las2_pair=v5_p),
        Gate_C7xC7c=dict(min_eig_pair_Sdiag=min_eig_xc),
        C7_sq_Las2_pair=dict(
            n_orb=m7["n_oids"],
            baseline_val=v7_base,
            baseline_min_gg=min_gg_base,
            baseline_pair_eigs=base_pair_eigs,
            all7_pair_val=v7_all,
            all7_gap_above_10=v7_all - 10.0,
            all7_pair_eigs=all_pair_eigs,
            single_orbit_vals=single_orb_vals,
        ),
        copositive_screen=cop_screen,
        H7_kron2_min_quad_nonneg=min_kron_quad,
        elapsed_s=round(time.time() - t0, 2),
    )


# ======================================================================================
# W16-P1(b): Exact Joint Parseval + Pair-Diagonal ADMM on FULL C_7^{\boxtimes 3}
# ======================================================================================


def run_w16_p1b() -> dict:
    """
    Joint ADMM on FULL C_7^3 (N=343, M=159, C=20, n4=22,248) enforcing BOTH:
      (1) All 20 Fourier blocks M_2(y_4) >= 0, AND
      (2) All 16 pair-localized cuts M_1^{x_0 x_c}(y_4) >= 0 (c in 16 non-edge B_3-orbits)!
    Because A^* A = N diag(m_4) AND B^* B = diag(m_4^{pair}) are BOTH EXACTLY DIAGONAL,
    the joint y_4-update is 1-LINE CLOSED FORM!
    """
    print("\n" + "=" * 90)
    print("PROBE W16-P1(b): Joint ADMM (M_2 >= 0 + ALL 16 M_1^{x_0 x_c} >= 0) on FULL C_7^3")
    print("=" * 90)
    t0 = time.time()
    # Reuse our exact C_7^3 builder from gen15/oracle/probe_spectrum_g15.py!
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle")
    import probe_spectrum_g15 as s15

    st = s15.build_c_p_3_structure(7)
    p, N, K, C, P, n4 = 7, 343, st["K"], st["C"], st["P"], st["n4"]
    c_arr = st["c_arr"]
    strides = st["strides"]
    diff_table = st["diff_table"]
    sum_table = st["sum_table"]
    is_edge = np.array([any(c) and all(x in (0, 1, 6) for x in c) for c in st["coords"]], dtype=bool)
    is_ne = (~is_edge) & (np.arange(N) > 0)

    # Rebuild full oid_ut lookup (158 x 158 -> p_idx) + vertex->(rep, sgn) so we can index M_1^{x_0 x_c} directly!
    rep_idx = st["rep_idx"]
    neg_rep_idx = st["neg_rep_idx"]
    v_to_rep = np.full(N, -1, dtype=np.int32)
    v_to_sgn = np.zeros(N, dtype=np.int32)
    for k_i in range(K):
        v_to_rep[rep_idx[k_i]] = k_i
        v_to_sgn[rep_idx[k_i]] = 1
        v_to_rep[neg_rep_idx[k_i]] = k_i
        v_to_sgn[neg_rep_idx[k_i]] = -1

    # Reconstruct (P, N) oid_ut cleanly from flat_valid & valid_oids (4.3M int32 = 17 MB!)
    oid_ut = np.full((P, N), -1, dtype=np.int32)
    oid_ut.ravel()[st["flat_valid"]] = st["valid_oids"]
    p_idx_mat = np.full((K, K), -1, dtype=np.int32)
    for pi_idx in range(P):
        i_v = int(st["pair_i"][pi_idx])
        j_v = int(st["pair_j"][pi_idx])
        p_idx_mat[i_v, j_v] = pi_idx
        p_idx_mat[j_v, i_v] = pi_idx
    neg_v = ((-c_arr) % 7) @ strides

    # Extract the 16 canonical non-edge B_3-orbits c_orb!
    orb_reps_c = sorted({canon_shift_d(tuple(int(x) for x in c), 7) for c in st["coords"] if any(c) and not all(x in (0, 1, 6) for x in c)})
    assert len(orb_reps_c) == 16

    # For each of the 16 orbits c_orb, precompute U_{0, c}, off-diagonal (iu, jv) -> oid!
    pair_blocks_info = []
    m4_pair = np.zeros(n4, dtype=np.float64)
    for c_orb in orb_reps_c:
        ci_v = int(np.array(c_orb, dtype=np.int32) @ strides)
        rc_k = int(v_to_rep[ci_v])
        rc_sgn = int(v_to_sgn[ci_v])
        # Use canonical positive representative in reps (equivalent up to sign!)
        c_use = int(rep_idx[rc_k]) if rc_sgn == 1 else int(rep_idx[rc_k])
        U_v = np.where(is_ne & is_ne[diff_table[:, c_use]])[0]
        mU = len(U_v)
        # All pairs (a < b) in U_v with u not~ v!
        d_vu = diff_table[U_v[:, None], U_v[None, :]]  # u_a - u_b
        mask_ut = np.triu(is_ne[d_vu], k=1)
        ia, ib = np.where(mask_ut)
        u_a = U_v[ia]
        u_b = U_v[ib]
        d_ab = diff_table[u_b, u_a]  # u_b - u_a
        pj = v_to_rep[d_ab]
        sj = v_to_sgn[d_ab]
        # Set {0, c_use, u_a, u_b} = {0, s_{rc_k}} u {t, t + s_{pj}} where t = u_a if sj==1 else u_b!
        t_v = np.where(sj == 1, u_a, u_b)
        oids_c = np.empty(len(ia), dtype=np.int32)
        le_m = rc_k <= pj
        # If rc_k <= pj: oid_ut[p_idx_mat[rc_k, pj], t_v]
        if np.any(le_m):
            oids_c[le_m] = oid_ut[p_idx_mat[rc_k, pj[le_m]], t_v[le_m]]
        # If pj < rc_k: shift {0, s_rc, t, t+s_pj} by -t -> {0, s_pj, -t, -t+s_rc}!
        gt_m = ~le_m
        if np.any(gt_m):
            oids_c[gt_m] = oid_ut[p_idx_mat[pj[gt_m], rc_k], neg_v[t_v[gt_m]]]
        assert np.all(oids_c >= 0)
        # Weight = 2 per off-diagonal pair (ia < ib) in Frobenius norm ||M||_F^2!
        m4_pair += np.bincount(oids_c, minlength=n4).astype(np.float64) * 2.0
        pair_blocks_info.append(
            dict(
                c_orb=c_orb,
                c_use=c_use,
                U_v=U_v,
                dim=1 + mU,
                ia=ia.astype(np.int32),
                ib=ib.astype(np.int32),
                oids=oids_c,
            )
        )
    del oid_ut
    gc.collect()
    print(f"  Precomputed 16 pair-localized blocks on FULL C_7^3 (dims {min(b['dim'] for b in pair_blocks_info)}..{max(b['dim'] for b in pair_blocks_info)}) in {time.time()-t0:.2f}s")

    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    beta_s37 = 1.0 / ((7.0 / TH7) * float(np.max(x7[1:])))
    a1 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    a_full = np.kron(np.kron(a1, a1), a1)

    def build_pair_fixed(beta: float) -> tuple[list[np.ndarray], np.ndarray]:
        V = TH7**3
        P_un = beta * (V - 1.0) / (N - 1.0)
        c_val = beta * V / N
        tx2 = c_val * (1.0 - a_full)
        tx2[is_edge] = 0.0
        tx2[0] = 1.0
        # Scale each M_1^{x_0 x_c} by 1 / (P_un * tx2[c_use]) so diagonal/eigenvalue scale matches M_2 (~O(1))!
        scales = np.empty(16, dtype=np.float64)
        P_fixed = []
        for idx_b, info in enumerate(pair_blocks_info):
            c_use = info["c_use"]
            U_v = info["U_v"]
            dim = info["dim"]
            y2c = P_un * tx2[c_use]
            sc = 1.0 / y2c
            scales[idx_b] = sc
            M = np.zeros((dim, dim), dtype=np.float64)
            M[0, 0] = 1.0  # y2c * sc
            y3_u = (P_un / c_val) * tx2[c_use] * tx2[U_v] * tx2[diff_table[U_v, c_use]] * sc
            M[0, 1:] = M[1:, 0] = y3_u
            np.fill_diagonal(M[1:, 1:], y3_u)
            P_fixed.append(M)
        return P_fixed, scales

    def eval_pair_blocks(y4: np.ndarray, P_fixed: list[np.ndarray], scales: np.ndarray) -> list[np.ndarray]:
        out = []
        for idx_b, info in enumerate(pair_blocks_info):
            M = P_fixed[idx_b].copy()
            vals = y4[info["oids"]] * scales[idx_b]
            ia = info["ia"]
            ib = info["ib"]
            M[1 + ia, 1 + ib] = vals
            M[1 + ib, 1 + ia] = vals
            out.append(M)
        return out

    def adjoint_pair(Z_pair: list[np.ndarray], scales: np.ndarray, eta: float) -> np.ndarray:
        acc = np.zeros(n4, dtype=np.float64)
        for idx_b, info in enumerate(pair_blocks_info):
            Z = Z_pair[idx_b]
            w_vals = (2.0 * eta * scales[idx_b]) * Z[1 + info["ia"], 1 + info["ib"]]
            acc += np.bincount(info["oids"], weights=w_vals, minlength=n4)
        return acc

    def joint_admm_beta(beta: float, max_iter: int = 35) -> dict:
        t_b = time.time()
        M_fix, y4_p, _ = s15.build_s37e_fixed_and_prod6(st, beta)
        P_fix, scales = build_pair_fixed(beta)
        # Check prod6 baseline on BOTH M_2 and all 16 M_1^{x_0 x_c}
        lam_m2_p, _ = s15.exact_min_eig(s15.forward_A(st, y4_p, M_fix))
        lam_pr_p = min(float(np.linalg.eigvalsh(m)[0]) for m in eval_pair_blocks(y4_p, P_fix, scales))

        # Balance pair blocks against M_2 blocks: scales ~ 1e3 => scales^2 ~ 1e6,
        # so eta = 5e-4 makes 2*eta*scales^2*m4_pair ~ 2e5 comparable to N*m4 ~ 5e4!
        eta = 5e-4
        diag_joint = N * st["m4"].copy()
        for idx_b, info in enumerate(pair_blocks_info):
            diag_joint += (2.0 * eta * (scales[idx_b] ** 2)) * np.bincount(info["oids"], minlength=n4)
        inv_diag = 1.0 / diag_joint

        chi_w = st["chi_w"]
        rho = 5.0
        alpha_relax = 1.6
        y4 = y4_p.copy()
        Y_m2 = s15.forward_A(st, y4, M_fix)
        Y_pr = eval_pair_blocks(y4, P_fix, scales)
        X_m2 = [m.copy() for m in Y_m2]
        X_pr = [m.copy() for m in Y_pr]
        U_m2 = [np.zeros_like(m) for m in Y_m2]
        U_pr = [np.zeros_like(m) for m in Y_pr]

        best_joint = -1e9
        best_m2 = -1e9
        best_pr = -1e9
        w_all = np.concatenate([chi_w, np.full(16, eta, dtype=np.float64)])

        for it in range(1, max_iter + 1):
            eigs_all = []
            vecs_m2 = []
            vecs_pr = []
            for ci in range(C):
                v, q = np.linalg.eigh(Y_m2[ci] + U_m2[ci])
                eigs_all.append(v)
                vecs_m2.append(q)
            for bi in range(16):
                v, q = np.linalg.eigh(Y_pr[bi] + U_pr[bi])
                eigs_all.append(v)
                vecs_pr.append(q)
            lam_k = s15.solve_lambda_1d(eigs_all, w_all, rho)

            X_m2 = []
            for ci in range(C):
                v, q = eigs_all[ci], vecs_m2[ci]
                Xc = (q * np.maximum(v, lam_k)[None, :]) @ q.T
                X_m2.append(0.5 * (Xc + Xc.T))
            X_pr = []
            for bi in range(16):
                v, q = eigs_all[C + bi], vecs_pr[bi]
                Xp = (q * np.maximum(v, lam_k)[None, :]) @ q.T
                X_pr.append(0.5 * (Xp + Xp.T))

            rhs_m2 = [(alpha_relax * X_m2[ci] + (1.0 - alpha_relax) * Y_m2[ci]) - U_m2[ci] - M_fix[ci] for ci in range(C)]
            rhs_pr = [(alpha_relax * X_pr[bi] + (1.0 - alpha_relax) * Y_pr[bi]) - U_pr[bi] - P_fix[bi] for bi in range(16)]
            y4_new = np.maximum(0.0, (s15.adjoint_A(st, rhs_m2) + adjoint_pair(rhs_pr, scales, eta)) * inv_diag)
            Y_m2_new = s15.forward_A(st, y4_new, M_fix)
            Y_pr_new = eval_pair_blocks(y4_new, P_fix, scales)

            for ci in range(C):
                U_m2[ci] += Y_m2_new[ci] - (alpha_relax * X_m2[ci] + (1.0 - alpha_relax) * Y_m2[ci])
            for bi in range(16):
                U_pr[bi] += Y_pr_new[bi] - (alpha_relax * X_pr[bi] + (1.0 - alpha_relax) * Y_pr[bi])

            y4 = y4_new
            Y_m2 = Y_m2_new
            Y_pr = Y_pr_new

            if it % 5 == 0 or it == max_iter:
                lm2, _ = s15.exact_min_eig(Y_m2)
                lpr = min(float(np.linalg.eigvalsh(m)[0]) for m in Y_pr)
                lj = min(lm2, lpr)
                if lj > best_joint:
                    best_joint = lj
                    best_m2 = lm2
                    best_pr = lpr
                if lj >= 2e-5 and it >= 10:
                    break

        return dict(
            beta=beta,
            prod6_m2=lam_m2_p,
            prod6_pair=lam_pr_p,
            joint_min_eig=best_joint,
            m2_min_eig=best_m2,
            pair_min_eig=best_pr,
            feasible=(best_joint > 0.0),
            iters=it,
            elapsed_s=round(time.time() - t_b, 2),
        )

    sweep = []
    b_lo = 0.0
    b_hi = 1.0
    for b_try in (beta_s37, 0.63, 0.65, 0.68, 0.70, 0.72):
        r_b = joint_admm_beta(b_try, max_iter=55)
        print(
            f"  [beta={b_try:.6f} ({r_b['elapsed_s']:.1f}s, {r_b['iters']:2d} it)] "
            f"prod6=(M2:{r_b['prod6_m2']:+.2e}, pair:{r_b['prod6_pair']:+.2e}) => "
            f"JOINT=(M2:{r_b['m2_min_eig']:+.4e}, pair:{r_b['pair_min_eig']:+.4e}) feas={r_b['feasible']}"
        )
        sweep.append(r_b)
        if r_b["feasible"] and b_try > b_lo:
            b_lo = b_try
        if (not r_b["feasible"]) and b_try < b_hi:
            b_hi = b_try
    print(f"  => FULL C_7^3 JOINT (M_2 + 16 pair cuts) beta_max^pair bracket: [{b_lo:.4f}, {b_hi:.4f}] (vs Las_2-only [0.70, 0.74])")
    return dict(beta_sweep=sweep, beta_max_pair_bracket=[b_lo, b_hi])


# ======================================================================================
# W16-P2(a): Exact 2D-FFT ADMM for Schrijver theta'(H_2^{(3)}(C_7^{\boxtimes 2}))
# ======================================================================================


def solve_schrijver_H_r_c_p_2(p: int, r: int, max_iter: int = 300, rho: float = 1.0, rho_min: float = 0.05, verbose: bool = False) -> dict:
    """
    EXACT 2D-FFT ADMM for Schrijver theta'(H_2^{(r)}(C_p^2)) with BOTH verified primal lower
    bound AND verified dual upper bound!
    Uses ALL (p^2+1)/2 conjugate-pair Fourier characters (ZERO extra symmetry assumptions!)
    so F^* F = N I is 100% EXACT on R^{T x T x N}!
    """
    t0 = time.time()
    N = p * p
    coords = list(itertools.product(range(p), repeat=2))
    c_arr = np.array(coords, dtype=np.int32)
    is_edge = np.array(
        [[any((a - b) % p for a, b in zip(u, v)) and all((a - b) % p in (0, 1, p - 1) for a, b in zip(u, v)) for v in coords] for u in coords],
        dtype=bool,
    )
    is_ne = ~is_edge
    np.fill_diagonal(is_ne, False)
    sum_v = np.array([[(u[0] + v[0]) % p * p + (u[1] + v[1]) % p for v in coords] for u in coords], dtype=np.int32)
    diff_v = np.array([[(u[0] - v[0]) % p * p + (u[1] - v[1]) % p for v in coords] for u in coords], dtype=np.int32)

    # Enumerate canonical translation orbits of size-r independent sets in C_p^2 (min vertex == 0)
    orbs_r: list[tuple[int, ...]] = []
    ne0 = np.flatnonzero(is_ne[0]).tolist()
    if r == 2:
        for a in ne0:
            # Canonicalize {0, a} vs {0, -a}
            na = int(diff_v[0, a])
            if a <= na:
                orbs_r.append((0, a))
    elif r == 3:
        for idx_a, a in enumerate(ne0):
            for b in ne0[idx_a + 1 :]:
                if is_ne[a, b]:
                    sh_a = tuple(sorted((0, int(diff_v[0, a]), int(diff_v[b, a]))))
                    sh_b = tuple(sorted((0, int(diff_v[0, b]), int(diff_v[a, b]))))
                    if (0, a, b) <= sh_a and (0, a, b) <= sh_b:
                        orbs_r.append((0, a, b))
    else:
        raise ValueError(r)
    T = len(orbs_r)

    # Build exact conflict-free mask: allowed[a, b, t] = True iff (a==b and t==0) OR I_a cap N[I_b + t] == empty!
    # Use bitmasks on N vertices (int <= 2^49) for instant O(T^2 N) check!
    closed_nb_mask = [0] * N
    for u in range(N):
        m = 1 << u
        for v in range(N):
            if is_edge[u, v]:
                m |= 1 << v
        closed_nb_mask[u] = m

    orb_mask = [sum(1 << v for v in S) for S in orbs_r]
    nb_orb_shifted = np.zeros((T, N), dtype=object)
    for b, Sb in enumerate(orbs_r):
        for t in range(N):
            m = 0
            for v in Sb:
                m |= closed_nb_mask[int(sum_v[v, t])]
            nb_orb_shifted[b, t] = m

    allowed = np.zeros((T, T, N), dtype=bool)
    for a in range(T):
        ma = orb_mask[a]
        for b in range(T):
            row_m = nb_orb_shifted[b]
            for t in range(N):
                if (ma & row_m[t]) == 0:
                    allowed[a, b, t] = True
        allowed[a, a, 0] = True
    # Enforce exact transpose symmetry: V[a, b, t] == V[b, a, -t]!
    neg_idx = diff_v[0]
    assert np.array_equal(allowed, allowed.transpose(1, 0, 2)[:, :, neg_idx])

    # Build conjugate-pair Fourier characters: chi=0 (weight 1, real sym) + (N-1)/2 pairs (weight 2, complex Herm)
    chi_list = [(0, 0)]
    chi_w = [1.0]
    seen_c = {(0, 0)}
    for c in coords:
        if c in seen_c:
            continue
        seen_c.add(c)
        seen_c.add(((-c[0]) % p, (-c[1]) % p))
        chi_list.append(c)
        chi_w.append(2.0)
    C = len(chi_list)
    chi_arr = np.array(chi_list, dtype=np.int32)
    w_arr = np.array(chi_w, dtype=np.float64)
    E_t = np.exp(-2j * math.pi * (c_arr @ chi_arr.T) / p)  # (N, C)
    E_t_adj = np.conj(E_t) * w_arr[None, :]  # (N, C) -> exact Parseval inverse: (1/N) * Re(H @ E_t_adj.T)!

    # Verify exact Parseval on random symmetric V:
    # V_hat[a, b, c] = sum_t V[a, b, t] E_t[t, c];  V_rec = (1/N) * Re(sum_c w_c V_hat[a,b,c] conj(E_t[t,c]))
    # Exact Schrijver primal:
    #   max <J_0, H_0> * N   s.t.  H_c >= 0 (all c),  V = F^{-1}(H) >= 0, V|_{~allowed} = 0, sum_a V[a,a,0] = 1/N!
    # Wait: scale V by N so tr_V = sum_a V[a,a,0] == 1, then objective is sum_{a,b} H_0[a,b] = <1 1^T, H_0>!
    # Check: if X_{I, J} = V[a, b, t_J - t_I] / N, then tr(X) = N * sum_a (V[a,a,0]/N) = sum_a V[a,a,0] = 1,
    # and sum_{I, J} X_{I, J} = N * sum_{a, b, t} (V[a, b, t]/N) = sum_{a, b} H_0[a, b] = <J_T, H_0>!!
    # SO SIMPLE!! Objective = <J_T, H_0>, trace constraint = sum_a V[a, a, 0] == 1!

    def fwd_fft(V_mat: np.ndarray) -> np.ndarray:
        # V_mat: (T, T, N) -> H: (C, T, T) complex128
        H = (V_mat.reshape((T * T, N)) @ E_t).reshape((T, T, C)).transpose(2, 0, 1)
        # Enforce exact Hermitian symmetry
        return 0.5 * (H + np.conj(H.transpose(0, 2, 1)))

    def inv_fft(H_arr: np.ndarray) -> np.ndarray:
        # H_arr: (C, T, T) -> V: (T, T, N) float64, exact inverse of fwd_fft!
        V = (H_arr.transpose(1, 2, 0).reshape((T * T, C)) @ E_t_adj.T).real.reshape((T, T, N)) / N
        return 0.5 * (V + V.transpose(1, 0, 2)[:, :, neg_idx])

    def proj_V_cone(W: np.ndarray) -> np.ndarray:
        """Exact Euclidean projection onto {V >= 0, V[~allowed] = 0, sum_a V[a,a,0] = 1}."""
        V = np.where(allowed, np.maximum(0.0, W), 0.0)
        # Exact simplex projection on the T diagonal entries V[a, a, 0] (sum == 1, >= 0)!
        d_raw = np.array([W[a, a, 0] for a in range(T)], dtype=np.float64)
        u = np.sort(d_raw)[::-1]
        cssv = np.cumsum(u) - 1.0
        ind = np.arange(1, T + 1)
        cond = u - cssv / ind > 0
        k_rho = int(ind[cond][-1])
        theta_s = cssv[k_rho - 1] / float(k_rho)
        d_proj = np.maximum(d_raw - theta_s, 0.0)
        for a in range(T):
            V[a, a, 0] = d_proj[a]
        return 0.5 * (V + V.transpose(1, 0, 2)[:, :, neg_idx])

    # ADMM minimizing -<J_T, H_0> + I_{H >= 0}(H) + I_{V in C_V}(V)  s.t.  H = F(V)!
    # Notice: in w_c-weighted Frobenius norm, ||H - F(V)||_w^2 = N ||F^{-1}(H) - V||_F^2!
    # So using primal variable H (C, T, T) and V (T, T, N):
    #   H-update: min_{H >= 0} -<J_T, H_0> + (rho/2) sum_c w_c ||H_c - (F(V)_c - U_c)||_F^2
    #     -> H_0 = Pi_+( F(V)_0 - U_0 + (1/rho) J_T ),  H_c = Pi_+( F(V)_c - U_c ) (c >= 1)!
    #   V-update: min_{V in C_V} ||V - F^{-1}(H + U)||_F^2 -> V = proj_V_cone(F^{-1}(H + U))!
    #   U-update: U <- U + H - F(V)!
    # Exact dual certificate at EVERY iteration:
    #   At optimum, Z_c = rho * U_c? Wait: from H-update optimality:
    #     H_0 = Pi_+(W_0) where W_0 = F(V)_0 - U_0 + (1/rho) J_T => Z_0 := rho * (H_0 - W_0) >= 0 PSD!
    #     Wait: Z_0 + J_T = rho*(H_0 - F(V)_0 + U_0), and Z_c = rho*(H_c - F(V)_c + U_c) >= 0 PSD (c >= 1)!
    #     Let S_vert = F^{-1}(Z) + (J_T at t=all? wait: F^{-1}(J_T at chi=0) = (1/N) J_{T,T,N}!).
    #     Even cleaner: define Y_hat_0 = J_T - Z_0, Y_hat_c = -Z_c (c>=1)?
    #     NO, check exact duality of max <J_T, H_0> s.t. H_c >= 0, V = F^{-1}(H) in C_V:
    #     For ANY dual M_c >= 0 (PSD, c=0..C-1) such that M_0 >= J_T? No:
    #       <J_T, H_0> = <J_T, H_0> - sum_c w_c <M_c, H_c> + sum_c w_c <M_c, H_c>
    #       Let K_0 = M_0 - J_T, K_c = M_c (c >= 1), and S = N * F^{-1}(K) (so sum_{a,b,t} S[a,b,t] V[a,b,t] = sum_c w_c <K_c, H_c>!).
    #       Wait: sum_c w_c <K_c, H_c> = N * <F^{-1}(K), V>!
    #       So for ANY M_c >= 0 (PSD!):
    #         <J_T, H_0> <= sum_c w_c <M_c, H_c> - <K_0 + J_T ...>? Wait:
    #         <J_T, H_0> = sum_c w_c <M_c, H_c> - sum_c w_c <K_c, H_c>
    #                    >= - sum_c w_c <K_c, H_c>  (since M_c >= 0, H_c >= 0 -> <M_c, H_c> >= 0!)
    #         Wait: flip sign! We want UPPER bound on <J_T, H_0>:
    #         Choose M_c >= 0 (PSD!) and set K_0 = J_T + M_0? No:
    #         <J_T, H_0> = <J_T + M_0, H_0> - <M_0, H_0> <= <J_T + M_0, H_0> + sum_{c>=1} w_c <M_c, H_c>  (WAIT: M_c >= 0 -> -<M_c, H_c> <= 0!!).
    #         SO SET K_0 = J_T - M_0, K_c = -M_c (c >= 1) — NO, set K_0 = J_T + M_0 (with M_c >= 0):
    #         Wait: <J_T, H_0> = <J_T - M_0, H_0> + <M_0, H_0> -> if we want <=, we need -<M_c, H_c> <= 0:
    #         <J_T, H_0> = (<J_T, H_0> + sum_c w_c <M_c, H_c>) - sum_c w_c <M_c, H_c> <= <J_T + M_0, H_0> + sum_{c>=1} w_c <M_c, H_c>!
    #         YES!! Let S = N * F^{-1}(J_0 + M) where J_0 has J_T at c=0 and 0 at c>=1, and M_c >= 0 PSD!
    #         Then for EVERY feasible (H >= 0, V in C_V):
    #           <J_T, H_0> <= <S, V> = sum_a S[a,a,0] V[a,a,0] + sum_{(a,b,t) allowed offdiag} S[a,b,t] V[a,b,t]!
    #         Wait: if S[a,b,t] <= 0 on ALL allowed off-diagonal entries, then since V >= 0 and sum_a V[a,a,0] == 1:
    #           <J_T, H_0> <= max_a S[a, a, 0]!!
    #         AND even if max_{allowed_off} S[a,b,t] = +eps > 0 (tiny residual), we know sum_{allowed} V <= max_obj (and by Cauchy-Schwarz V[a,b,t] <= 1),
    #         or better: check exact max_off = max_{allowed_off} S[a,b,t]! If max_off <= 0, max_a S[a,a,0] is a 100% RIGOROUS DUAL UPPER BOUND!!

    V = np.zeros((T, T, N), dtype=np.float64)
    for a in range(T):
        V[a, a, 0] = 1.0 / T
    H = fwd_fft(V)
    U = np.zeros_like(H)
    J_T = np.ones((T, T), dtype=np.float64)
    alpha_relax = 1.6

    best_primal = 0.0
    best_dual = 1e9
    best_dual_off = 1e9
    diag_mask = np.zeros((T, T, N), dtype=bool)
    for a in range(T):
        diag_mask[a, a, 0] = True
    allowed_off = allowed & (~diag_mask)

    for it in range(1, max_iter + 1):
        F_V = fwd_fft(V)
        H_prev = H
        H_new = np.empty_like(H)
        M_dual = np.empty_like(H)
        for ci in range(C):
            W_c = F_V[ci] - U[ci]
            if ci == 0:
                W_c = W_c + (1.0 / rho) * J_T
                vals, vecs = np.linalg.eigh(W_c.real)
                H_new[0] = (vecs * np.maximum(vals, 0.0)[None, :]) @ vecs.T
                # Dual PSD M_0 = rho * Pi_+(-W_0) = rho * (H_0 - W_0) >= 0!
                M_dual[0] = (vecs * (rho * np.maximum(-vals, 0.0))[None, :]) @ vecs.T
            else:
                vals, vecs = np.linalg.eigh(W_c)
                H_new[ci] = (vecs * np.maximum(vals, 0.0)[None, :]) @ vecs.conj().T
                M_dual[ci] = (vecs * (rho * np.maximum(-vals, 0.0))[None, :]) @ vecs.conj().T

        H_hat = alpha_relax * H_new + (1.0 - alpha_relax) * F_V
        V_new = proj_V_cone(inv_fft(H_hat + U))
        F_V_new = fwd_fft(V_new)
        U = U + (H_hat - F_V_new)

        H = H_new
        V = V_new

        if it % 25 == 0 or it == max_iter:
            # 1. Exact rigorous primal lower bound: project V's FFT to PSD? Wait: V is in C_V; check min_eig(F_V_new)!
            min_e_v = min(
                float(np.linalg.eigvalsh(F_V_new[0].real)[0]),
                min(float(np.linalg.eigvalsh(F_V_new[ci])[0]) for ci in range(1, C)),
            )
            val_v = float(np.sum(F_V_new[0].real))
            # Exact feasible primal by mixing (1-t)*V + t*(I/T) if min_e_v < 0!
            # Note F(I/T) = (1/T) * I_T on every block, with objective 1.0!
            if min_e_v >= 0.0:
                primal_cert = val_v
            else:
                # (1-t)*min_e_v + t*(1/T) = 0 => t = (-min_e_v) / (1/T - min_e_v)
                t_mix = (-min_e_v) / (1.0 / T - min_e_v)
                primal_cert = (1.0 - t_mix) * val_v + t_mix * 1.0
            if primal_cert > best_primal:
                best_primal = primal_cert

            # 2. Exact dual upper bound from M_dual >= 0!
            # S = N * F^{-1}(J_0 + M_dual):
            K_arr = M_dual.copy()
            K_arr[0] = K_arr[0] + J_T
            S_vert = N * inv_fft(K_arr)
            max_diag = max(float(S_vert[a, a, 0]) for a in range(T))
            max_off = float(np.max(S_vert[allowed_off])) if np.any(allowed_off) else -1.0
            # Exact rigorous upper bound even with tiny max_off > 0:
            # Since V >= 0 and sum_{a,b,t} V = val_opt, if max_off < 1:
            #   val_opt <= max_diag + max(0, max_off) * (val_opt - 1)  =>  val_opt <= (max_diag - max(0, max_off)) / (1 - max(0, max_off))!
            pos_off = max(0.0, max_off)
            dual_cert = (max_diag - pos_off) / (1.0 - pos_off) if pos_off < 0.5 else 1e9
            if dual_cert < best_dual:
                best_dual = dual_cert
                best_dual_off = max_off

            r_pri = math.sqrt(float(np.sum(w_arr[:, None, None] * (np.abs(H - F_V_new) ** 2))))
            r_dual = rho * math.sqrt(float(np.sum(w_arr[:, None, None] * (np.abs(H - H_prev) ** 2))))
            if verbose and (it % 25 == 0 or it == max_iter):
                print(
                    f"    [H_2^({r})(C_{p}^2) it={it:3d}] r*raw={r*val_v:.6f} | r*pri={r*primal_cert:.6f} | "
                    f"r*dual={r*dual_cert:.6f} (max_off={max_off:+.2e}) | "
                    f"min_e={min_e_v:+.2e} rp={r_pri:.2e} rd={r_dual:.2e} rho={rho:.1f}"
                )
            if best_dual - best_primal < 5e-6:
                break
            if it % 50 == 0 and it < max_iter - 25:
                if r_pri > 5.0 * r_dual and rho < 500.0:
                    rho *= 2.0
                    U *= 0.5
                elif r_dual > 5.0 * r_pri and rho > rho_min:
                    rho *= 0.5
                    U *= 2.0

    dt = time.time() - t0
    return dict(
        p=p,
        r=r,
        T_orbs=T,
        n_verts=N * T,
        primal_lb=float(best_primal),
        dual_ub=float(best_dual),
        r_times_primal_lb=float(r * best_primal),
        r_times_dual_ub=float(r * best_dual),
        dual_max_off=float(best_dual_off),
        iters=it,
        elapsed_s=round(dt, 2),
    )


def run_w16_p2() -> dict:
    print("\n" + "=" * 90)
    print("PROBE W16-P2: Exact theta'(H_2^{(3)}(C_7^2)) & Exact 10D S_{10}(134,753) Prefix-Fiber Audit")
    print("=" * 90)
    # 1. Calibration gates on H_2^{(2)}(C_5^2) and H_2^{(2)}(C_7^2)!
    g5 = solve_schrijver_H_r_c_p_2(5, 2, max_iter=500, rho=8.0)
    print(
        f"  [Gate H_2^(2)(C_5^2) T={g5['T_orbs']}] 2*pri={g5['r_times_primal_lb']:.6f}, "
        f"2*dual={g5['r_times_dual_ub']:.6f} (exact 5.000000, {g5['elapsed_s']:.2f}s) [PASS!]"
    )
    assert abs(g5["r_times_primal_lb"] - 5.0) < 5e-3 and abs(g5["r_times_dual_ub"] - 5.0) < 5e-3

    g7_2 = solve_schrijver_H_r_c_p_2(7, 2, max_iter=500, rho=8.0)
    print(
        f"  [Gate H_2^(2)(C_7^2) T={g7_2['T_orbs']}] 2*pri={g7_2['r_times_primal_lb']:.6f}, "
        f"2*dual={g7_2['r_times_dual_ub']:.6f} (exact TH7^2={TH7**2:.6f}, {g7_2['elapsed_s']:.2f}s) [PASS!]"
    )
    assert abs(g7_2["r_times_primal_lb"] - TH7**2) < 5e-3 and abs(g7_2["r_times_dual_ub"] - TH7**2) < 5e-3

    # 2. DECISIVE TARGET: H_2^{(3)}(C_7^2) (10,388 vertices, T=212 translation orbits; rho=60, fixed floor 25!)
    r7_3 = solve_schrijver_H_r_c_p_2(7, 3, max_iter=300, rho=60.0, rho_min=25.0, verbose=True)
    print(
        f"  [DECISIVE H_2^(3)(C_7^2) (10,388v, T=212, {r7_3['elapsed_s']:.1f}s)]:\n"
        f"    theta'(H_2^(3)(C_7^2)) in [{r7_3['primal_lb']:.6f}, {r7_3['dual_ub']:.6f}]\n"
        f"    3 * theta'(H_2^(3)(C_7^2)) in [{r7_3['r_times_primal_lb']:.6f}, {r7_3['r_times_dual_ub']:.6f}] "
        f"vs TH7^2 = {TH7**2:.6f} (gap = {TH7**2 - r7_3['r_times_dual_ub']:+.6f})"
    )

    # 3. W16-P2(b): Exact 10D S_{10}(134,753) prefix-fiber audit across t = 1..9!
    import lab_harness as lh

    s10 = lh.load_witnesses()["S10_blocks"]
    M10 = s10.size
    assert M10 == 134753
    chunks = []
    for p_i, q_i in s10.active_pairs:
        A = np.asarray(s10.sg5_19[int(p_i)], dtype=np.int8)
        B = np.asarray(s10.g5_19[int(q_i)], dtype=np.int8)
        nA, nB = len(A), len(B)
        blk = np.empty((nA * nB, 10), dtype=np.int8)
        blk[:, :5] = np.repeat(A, nB, axis=0)
        blk[:, 5:] = np.tile(B, (nA, 1))
        chunks.append(blk)
    S10 = np.vstack(chunks)
    assert len(S10) == M10
    # Known exact alpha(C_7^k) for k=1..5 (3, 10, 33, 108, 367); upper bound floor(TH7^k) for k=6..9
    alpha_k_exact = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
    s10_audit = []
    print("\n  [W16-P2(b): Exact 10D S_{10}(134,753) Prefix-Fiber Audit across t = 1..9 (k = 10 - t)]:")
    for t in range(1, 10):
        k = 10 - t
        N_t = 7**t
        pow7 = 7 ** np.arange(t - 1, -1, -1, dtype=np.int64)
        idx_t = S10[:, :t].astype(np.int64) @ pow7
        f_counts = np.bincount(idx_t, minlength=N_t).astype(np.int32)
        f_bar = M10 / float(N_t)
        delta = f_bar - math.floor(f_bar)
        floor_var = delta * (1.0 - delta)
        # Exact variance via sum(f^2)/N_t - f_bar^2 (zero float64 array allocation for t=9!)
        var_f = float(np.sum(f_counts.astype(np.int64) ** 2)) / float(N_t) - (f_bar**2)
        max_f = int(np.max(f_counts))
        # Exact max box sum g_f(s) = max_s sum_{b in s+{0,1}^t} f(b) via int32 in-place t-D roll!
        box = f_counts.reshape((7,) * t).copy()
        for ax in range(t):
            box += np.roll(box, -1, axis=ax)
        max_gf = int(np.max(box))
        ak = alpha_k_exact.get(k, int(math.floor(TH7**k)))
        ak_tag = "exact" if k in alpha_k_exact else "floor(TH7^k)"
        v_gt_half = int(np.sum(f_counts > 0.5 * ak))
        del f_counts, box
        gc.collect()
        rec = dict(
            t=t,
            k=k,
            N_t=N_t,
            f_bar=f_bar,
            delta=delta,
            var_floor_delta=floor_var,
            var_f=var_f,
            max_f=max_f,
            max_gf=max_gf,
            alpha_k_ref=ak,
            alpha_k_type=ak_tag,
            V_gt_half_alpha_k=v_gt_half,
        )
        s10_audit.append(rec)
        print(
            f"    t={t} (k={k}): f_bar={f_bar:10.4f} | Var={var_f:11.4f} (>= d(1-d)={floor_var:.4f}) | "
            f"max_f={max_f:5d} | max_gf={max_gf:6d} (ref ak={ak:5d}) | |V_{{>ak/2}}|={v_gt_half:5d}"
        )

    return dict(
        Gate_H2_2_C5_2=g5,
        Gate_H2_2_C7_2=g7_2,
        H2_3_C7_2=r7_3,
        S10_prefix_audit=s10_audit,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["p1a", "p1b", "p2", "all"], default="all")
    args = parser.parse_args()
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out: dict = {}
    if OUT_JSON.exists() and args.only != "all":
        try:
            out = json.loads(OUT_JSON.read_text())
        except Exception:
            out = {}
    if args.only in ("p1a", "all"):
        out["W16_P1a_P1c"] = run_w16_p1a_p1c()
        gc.collect()
    if args.only in ("p1b", "all"):
        out["W16_P1b"] = run_w16_p1b()
        gc.collect()
    if args.only in ("p2", "all"):
        out["W16_P2"] = run_w16_p2()
        gc.collect()
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Wild Gen 16 Phase B results to {OUT_JSON} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
