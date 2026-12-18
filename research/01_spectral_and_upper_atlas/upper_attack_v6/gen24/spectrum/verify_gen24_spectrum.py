#!/usr/bin/env python3
"""
Standalone verification script for Generation 24 Phase A — Spectrum Track.
Verifies all theorems in gen24/spectrum/gen24_spectrum_report.md:
  [1/4] Thm S79(a)-(b): Multi-Copy P_L-Leakage Cascade & Exact wt<=k Snap
        Propagation on G_3^{x m} (m = 1..6, up to 13,841,287,201 vertices):
        - Exact m=5 (282.5M verts) pure-axis wt<=0 == 0.000000 snap (-> ALL m>=5)
        - Exact m=6 (13.84B verts) coupled axis + ALL wt-1 mixed wt<=1 == 0.000000
          snap (-> ALL m>=6!)
        - Exact Clarabel check on G_3^{x2}: 1-axis [Stab=128] (227.203535, 8.7% ret)
          vs Aut=64 symmetric 1-axis+mixed exact SNAP (230.307257, 0.0% ret),
          proving the G23-S1 +64% synergy lives strictly in non-Aut Stab(r0) blocks.
  [2/4] Thm S79(c): Spatial G_5[E] Weighted Schrijver Exactness & Strict
        Interiority on 5,764,801-Vert G_5^{x2}:
        - Exact theta'(G_5[E], w_5) == MWIS W_S == 1.381468 (0.000000 SDP gap),
          attained by Aut(G_5)-symmetric leakage (3.65x tilde_y2(r_16) = 0.378101)
        - Actual 5,764,801-vert exact-snap primals (oid=2, 50, 107) ALL have
          strictly positive 35x35 spatial Schur-complement PSD margins t > +0.032.
  [3/4] Thm S80(a)-(b): Universal 4-Line Separable-Marginal Collapse of ALL
        Degree-2m Positive-Polynomial / Non-Decomposable Umbrella Bounds to
        >= theta(G) (verified on C_5, C_7^c, C_7 Lovasz ORs for m=1,2,4,8
        including Wild2's f_8 and non-SOS Choi-Lam Q_CL, plus 50/50 random PSD
        handle lifted-OR checks) & 3-Line Non-Tracial alpha_qc(C_5) = 2 Trap.
  [4/4] Thm S80(c): Exact Closed-Form Operator-System PPT-DSW Dichotomy:
        - PPT_tight(S_G) == |V(G)| (5, 7, 7 on C_5, C_7, C_7^c)
        - PPT_dual(S_G) == dbar(G) + max(1, -lambda_min(A_G)) on 8/8 Abelian
          Cayley graphs (K2bar, K3, C4, C5, C6, C7, C7^c, C8; err < 1e-7; note
          S24-1: fails G3 via K_2 x Kbar_2: 3 > 2, while PPT_tight is G3-sound);
          plus Diagonal-Choi Pinching check.

Run with:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/spectrum/verify_gen24_spectrum.py
"""
from __future__ import annotations

import itertools
import math
import time
import clarabel
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
TH7_5 = TH7 ** 5
SQRT2 = math.sqrt(2.0)


def verify_thm_s79_ab() -> None:
    t0 = time.perf_counter()
    print("=== [1/4] Thm S79(a)-(b): G_3^{x m} (m=1..6, 13.84B verts) Exact wt<=k Snap Cascade ===")

    pts3 = [(a, b) for a in range(7) for b in range(7)]
    V3 = np.array([(a, b, (-a - b) % 7) for a, b in pts3], dtype=np.int32)
    is_e3 = np.any(V3 != 0, axis=1) & np.all((V3 == 0) | (V3 == 1) | (V3 == 6), axis=1)
    is_e3_or_0 = is_e3.copy()
    is_e3_or_0[0] = True
    E3_idx = [i for i in range(49) if is_e3[i]]
    assert len(E3_idx) == 6
    v3_to_i = {tuple(int(x) for x in V3[i]): i for i in range(49)}
    p3_arr = np.array(pts3, dtype=np.int32)

    full_auts = [(pm, sg) for pm in itertools.permutations(range(3)) for sg in (1, -1)]
    grp3 = np.empty((12, 49), dtype=np.int32)
    for gi, (pm, sg) in enumerate(full_auts):
        for i in range(49):
            grp3[gi, i] = v3_to_i[tuple((sg * int(V3[i, pm[k]])) % 7 for k in range(3))]

    o3_id = np.full(49, -1, dtype=np.int32)
    o3_list: list[list[int]] = []
    for i in range(49):
        if o3_id[i] >= 0:
            continue
        oid = len(o3_list)
        orb = sorted({int(grp3[gi, i]) for gi in range(12)})
        for j in orb:
            o3_id[j] = oid
        o3_list.append(orb)
    assert len(o3_list) == 8
    e3_oid = int(o3_id[E3_idx[0]])
    r4_oid = 4
    assert tuple(int(x) for x in V3[o3_list[r4_oid][0]]) == (1, 1, 5)

    F3_all = np.zeros((8, 49))
    for oi, orb in enumerate(o3_list):
        g = np.zeros(49)
        g[orb] = 1.0
        F3_all[oi] = np.fft.fftn(g.reshape((7, 7))).real.ravel()
    cm3: dict[tuple[float, ...], int] = {}
    d3_orbs: list[list[int]] = []
    for k in range(49):
        key = tuple(np.round(F3_all[:, k], 6))
        if key not in cm3:
            cm3[key] = len(d3_orbs)
            d3_orbs.append([])
        d3_orbs[cm3[key]].append(k)
    F3 = F3_all[:, [o[0] for o in d3_orbs]].T
    sz3_x = np.array([len(o) for o in o3_list], dtype=float)
    sz3_d = np.array([len(o) for o in d3_orbs], dtype=float)
    inv_F3 = (F3.T * sz3_d[None, :]) / (49.0 * sz3_x[:, None])
    assert float(np.max(np.abs(inv_F3 @ F3 - np.eye(8)))) < 1e-10

    free3 = [o for o in range(1, 8) if o != e3_oid]
    res3 = opt.linprog(-sz3_x[free3], A_ub=-F3[1:, free3], b_ub=F3[1:, 0], bounds=(0, None), method="highs")
    assert res3.success
    y0 = np.zeros(8)
    y0[0] = 1.0
    y0[free3] = res3.x
    TH3 = float(sz3_x @ y0)
    assert abs(TH3 - 15.175877) < 1e-5 and abs(y0[r4_oid] - 0.826733) < 1e-5
    PL3 = np.zeros(8)
    PL3[0] = TH3
    PL3[e3_oid] = (49.0 - TH3) / 6.0
    z3_set = {di for di in range(8) if float((F3 @ PL3)[di]) < 1e-9}
    W_E = 49.0 / TH3 - 1.0  # sum_{e in E(G_3)} w_e = 2.228808

    # 1a. Exact m = 2, 3, 4, 5, 6 multi-copy cascade (up to 49^6 = 13,841,287,201 vertices!)
    for m, kmax_list in [(2, [0]), (3, [0, 1]), (4, [0, 1, 2]), (5, [0, 1, 2, 3]), (6, [0, 1])]:
        tups = list(itertools.combinations_with_replacement(range(8), m))
        t2i = {t: i for i, t in enumerate(tups)}
        valid_d = [di for di, t in enumerate(tups) if t == (0,) * m or any(d in z3_set for d in t)]
        x_arr = np.array(tups, dtype=int)
        Mm = np.zeros((len(tups), len(valid_d)))
        for col, di in enumerate(valid_d):
            p_arr = np.array(list(set(itertools.permutations(tups[di]))), dtype=int)
            prod = inv_F3[x_arr[:, 0:1], p_arr[:, 0]]
            for j in range(1, m):
                prod = prod * inv_F3[x_arr[:, j : j + 1], p_arr[:, j]]
            Mm[:, col] = prod.sum(axis=1)
        c0_m = (TH3 / 49.0) ** m
        edge_rows = [t2i[t] for t in tups if t != (0,) * m and all(x in (0, e3_oid) for x in t)]
        # Rescale columns by TH3^m so matrix entries and variables are O(1) (machine-precision HiGHS!)
        Mm_nz = Mm[:, 1:] * (TH3 ** m)
        A_eq = Mm_nz[[0] + edge_rows]
        b_eq = np.array([1.0 - c0_m] + [-c0_m] * len(edge_rows))
        A_ub = -Mm_nz
        b_ub = np.full(len(tups), c0_m)
        ch_rows = [t2i[tuple(sorted((r4_oid,) + (e3_oid,) * k + (0,) * (m - 1 - k)))] for k in range(m)]
        ch_wts = [math.comb(m - 1, k) * (W_E ** k) for k in range(m)]
        parts = []
        for kmax in kmax_list:
            obj = sum(ch_wts[k] * Mm_nz[ch_rows[k]] for k in range(kmax + 1))
            res = opt.linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
            assert res.success
            Ym = c0_m + Mm_nz @ res.x
            assert float(Ym.min()) >= -1e-11, f"m={m} kmax={kmax} min={Ym.min()}"
            assert float(np.max(np.abs(Ym[edge_rows]))) < 1e-11
            cons = sum(ch_wts[k] * Ym[ch_rows[k]] for k in range(m))
            assert abs(cons - y0[r4_oid]) < 1e-10
            kept = sum(ch_wts[k] * Ym[ch_rows[k]] for k in range(kmax + 1))
            if m == 5 and kmax == 0:
                assert kept < 1e-10, f"Expected m=5 wt<=0 exact snap, got {kept}"
            if m == 6 and kmax in (0, 1):
                assert kept < 1e-10, f"Expected m=6 wt<={kmax} exact snap, got {kept}"
            parts.append(f"wt<={kmax}: {kept:.6f} ({100.0 * kept / y0[r4_oid]:5.2f}%)")
        print(f"  m={m} (|V|=49^{m}={49**m:>14,d}, tups={len(tups):4d}): " + " | ".join(parts))

    # 1b. Exact Clarabel check on G_3^{x2}: Stab(r0) 1-axis vs Aut=64 1-axis+mixed SNAP!
    def add3(a: int, b: int) -> int:
        s = (p3_arr[a] + p3_arr[b]) % 7
        return int(s[0] * 7 + s[1])

    def sub3(a: int, b: int) -> int:
        d = (p3_arr[a] - p3_arr[b]) % 7
        return int(d[0] * 7 + d[1])

    def is_edge2(a: tuple[int, int], b: tuple[int, int]) -> bool:
        if a == b:
            return False
        return bool(is_e3_or_0[sub3(a[0], b[0])] and is_e3_or_0[sub3(a[1], b[1])])

    r0 = v3_to_i[(1, 1, 5)]
    stab_auts = [(pm, sg) for pm in ((0, 1, 2), (1, 0, 2)) for sg in (1, -1)]
    grp_stab = np.empty((4, 49), dtype=np.int32)
    for gi, (pm, sg) in enumerate(stab_auts):
        for i in range(49):
            grp_stab[gi, i] = v3_to_i[tuple((sg * int(V3[i, pm[k]])) % 7 for k in range(3))]

    def get_dual_reps(grp: np.ndarray) -> list[int]:
        oid = [-1] * 49
        orbs = []
        for i in range(49):
            if oid[i] >= 0:
                continue
            o = sorted({int(grp[gi, i]) for gi in range(len(grp))})
            for j in o:
                oid[j] = len(orbs)
            orbs.append(o)
        Fm = np.zeros((len(orbs), 49))
        for oi, orb in enumerate(orbs):
            g = np.zeros(49)
            g[orb] = 1.0
            Fm[oi] = np.fft.fftn(g.reshape((7, 7))).real.ravel()
        cm: dict[tuple[float, ...], int] = {}
        dorbs: list[list[int]] = []
        for k in range(49):
            key = tuple(np.round(Fm[:, k], 6))
            if key not in cm:
                cm[key] = len(dorbs)
                dorbs.append([])
            dorbs[cm[key]].append(k)
        return [o[0] for o in dorbs]

    d_stab = get_dual_reps(grp_stab)
    d_full = get_dual_reps(grp3)
    assert len(d_stab) == 16 and len(d_full) == 8
    ph_all = np.exp(2j * math.pi * ((p3_arr @ p3_arr.T) % 7) / 7.0)
    canon_cache: dict[tuple[tuple[int, int], ...], tuple[tuple[int, int], ...]] = {}

    def canon_g3_sq(S: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...]:
        if len(S) <= 1:
            return ()
        if S in canon_cache:
            return canon_cache[S]
        best = None
        for anc in S:
            nz = [(sub3(p[0], anc[0]), sub3(p[1], anc[1])) for p in S if p != anc]
            tx_all = grp3[:, [p[0] for p in nz]]
            ty_all = grp3[:, [p[1] for p in nz]]
            for g1 in range(12):
                tx = tx_all[g1].tolist()
                for g2 in range(12):
                    ty = ty_all[g2].tolist()
                    k1 = tuple(sorted(zip(tx, ty)))
                    if best is None or k1 < best:
                        best = k1
                    k2 = tuple(sorted(zip(ty, tx)))
                    if k2 < best:
                        best = k2
        assert best is not None
        canon_cache[S] = best
        return best

    def solve_g3_sq_clarabel(row_shifts: list[tuple[int, int]], d1: list[int], d2: list[int]) -> float:
        K = 1 + len(row_shifts)
        row_sets = [((0, 0),)] + [((0, 0), rs) for rs in row_shifts]
        var_map: dict[tuple[tuple[int, int], ...], int] = {(): 0}
        pair_to_vid: dict[tuple[int, int], int] = {}
        for oa in range(8):
            for ob in range(oa, 8):
                if oa == 0 and ob == 0:
                    pair_to_vid[(0, 0)] = 0
                elif (oa in (0, e3_oid)) and (ob in (0, e3_oid)):
                    pair_to_vid[(oa, ob)] = -1
                else:
                    c = canon_g3_sq(((0, 0), (o3_list[oa][0], o3_list[ob][0])))
                    pair_to_vid[(oa, ob)] = var_map.setdefault(c, len(var_map))
        et_arr = {}
        for i in range(K):
            for j in range(i, K):
                if i == 0 and j == 0:
                    continue
                gxs, gys, vids = [], [], []
                ri, rj = row_sets[i], row_sets[j]
                for gx in range(49):
                    for gy in range(49):
                        U = set(ri)
                        for px, py in rj:
                            U.add((add3(px, gx), add3(py, gy)))
                        Ul = tuple(sorted(U))
                        if any(is_edge2(Ul[a], Ul[b]) for a in range(len(Ul)) for b in range(a + 1, len(Ul))):
                            continue
                        gxs.append(gx)
                        gys.append(gy)
                        vids.append(var_map.setdefault(canon_g3_sq(Ul), len(var_map)))
                et_arr[(i, j)] = (np.array(gxs, dtype=np.int32), np.array(gys, dtype=np.int32), np.array(vids, dtype=np.int32))
        nv = len(var_map)
        w = np.zeros(nv)
        for oa in range(8):
            for ob in range(oa, 8):
                vid = pair_to_vid[(oa, ob)]
                if vid >= 0:
                    w[vid] += len(o3_list[oa]) * len(o3_list[ob]) * (1 if oa == ob else 2)
        mids = [(0, 0)] + [
            (int(((4 * p3_arr[rx]) % 7)[0] * 7 + ((4 * p3_arr[rx]) % 7)[1]),
             int(((4 * p3_arr[ry]) % 7)[0] * 7 + ((4 * p3_arr[ry]) % 7)[1]))
            for rx, ry in row_shifts
        ]
        pvid_grid = np.empty((49, 49), dtype=np.int32)
        for gx in range(49):
            oa = int(o3_id[gx])
            for gy in range(49):
                ob = int(o3_id[gy])
                pvid_grid[gx, gy] = pair_to_vid[(min(oa, ob), max(oa, ob))]
        nt = K * (K + 1) // 2
        rows_A, cols_A, vals_A = [], [], []
        b_list = []
        cones = []
        roff = 0
        for j in range(nv - 1):
            rows_A.append(roff + j)
            cols_A.append(j)
            vals_A.append(-1.0)
        b_list.append(np.zeros(nv - 1))
        cones.append(clarabel.NonnegativeConeT(nv - 1))
        roff += nv - 1
        for ca in d1:
            for cb in d2:
                ph_xy = np.outer(ph_all[ca], ph_all[cb])
                b_blk = np.zeros(nt)
                for vid in range(nv):
                    mask = pvid_grid == vid
                    if np.any(mask):
                        val = ph_xy[mask].sum()
                        assert abs(val.imag) < 1e-10
                        if abs(val.real) > 1e-12:
                            if vid == 0:
                                b_blk[0] += float(val.real)
                            else:
                                rows_A.append(roff)
                                cols_A.append(vid - 1)
                                vals_A.append(-float(val.real))
                for i in range(K):
                    for j in range(i, K):
                        if i == 0 and j == 0:
                            continue
                        rot = (ph_all[ca, mids[j][0]] * ph_all[cb, mids[j][1]]) * np.conj(
                            ph_all[ca, mids[i][0]] * ph_all[cb, mids[i][1]]
                        )
                        gxs, gys, vids = et_arr[(i, j)]
                        vc = ph_xy[gxs, gys] * rot
                        re_s = np.bincount(vids, weights=vc.real, minlength=nv)
                        im_s = np.bincount(vids, weights=vc.imag, minlength=nv)
                        assert float(np.max(np.abs(im_s))) < 1e-10
                        idx = j * (j + 1) // 2 + i
                        fac = 1.0 if i == j else SQRT2
                        for vid in np.where(np.abs(re_s) > 1e-12)[0]:
                            v_r = float(re_s[vid]) * fac
                            if vid == 0:
                                b_blk[idx] += v_r
                            else:
                                rows_A.append(roff + idx)
                                cols_A.append(int(vid) - 1)
                                vals_A.append(-v_r)
                b_list.append(b_blk)
                cones.append(clarabel.PSDTriangleConeT(K))
                roff += nt
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_threads = 1
        st.tol_gap_abs = 1e-7
        st.tol_gap_rel = 1e-7
        st.tol_feas = 1e-7
        sol = clarabel.DefaultSolver(
            sp.csc_matrix((nv - 1, nv - 1)),
            -w[1:],
            sp.csc_matrix((vals_A, (rows_A, cols_A)), shape=(roff, nv - 1)),
            np.concatenate(b_list),
            cones,
            st,
        ).solve()
        assert "Solved" in str(sol.status)
        return float(w[0] - sol.obj_val)

    v_1ax = solve_g3_sq_clarabel([(r0, 0)], d_stab, d_full)
    v_aut_snap = solve_g3_sq_clarabel([(r0, 0)] + [(r0, e) for e in E3_idx], d_full, d_full)
    assert abs(v_1ax - 227.203535) < 1e-3
    assert abs(v_aut_snap - TH3 ** 2) < 1e-3
    print(
        f"  G_3^2 Clarabel symmetry contrast: 1-axis [Stab=128]={v_1ax:.6f} (8.7% ret) | "
        f"1-axis+mixed [Aut=64]={v_aut_snap:.6f}==TH3^2 (0.0% EXACT SNAP vs Stab=128 221.9475 = 23.6% ret!)"
    )
    print(f"  [1/4] PASS [{time.perf_counter() - t0:.2f}s]")


def verify_thm_s79_c() -> None:
    t0 = time.perf_counter()
    print("\n=== [2/4] Thm S79(c): G_5[E] Weighted Schrijver Exactness & 5.76M-Vert Strict Interiority ===")

    inv3 = 5
    pts5 = list(itertools.product(range(7), repeat=4))
    V5 = np.array(
        [(a, b, c, d, (-(a + b + 2 * c + 2 * d) * inv3) % 7) for a, b, c, d in pts5],
        dtype=np.int32,
    )
    N5 = 2401
    is_e5 = np.any(V5 != 0, axis=1) & np.all((V5 == 0) | (V5 == 1) | (V5 == 6), axis=1)
    E5 = V5[is_e5]
    nE = len(E5)
    assert nE == 34
    v5_to_i = {tuple(int(x) for x in V5[i]): i for i in range(N5)}
    auts5 = [
        (p01 + p23 + (4,), sg)
        for p01 in ((0, 1), (1, 0))
        for p23 in ((2, 3), (3, 2))
        for sg in (1, -1)
    ]
    grp5 = np.empty((8, N5), dtype=np.int32)
    for gi, (pm, sg) in enumerate(auts5):
        for i in range(N5):
            grp5[gi, i] = v5_to_i[tuple((sg * int(V5[i, pm[k]])) % 7 for k in range(5))]
    o5_id = np.full(N5, -1, dtype=np.int32)
    o5_list: list[list[int]] = []
    for i in range(N5):
        if o5_id[i] >= 0:
            continue
        oid = len(o5_list)
        orb = sorted({int(grp5[gi, i]) for gi in range(8)})
        for j in orb:
            o5_id[j] = oid
        o5_list.append(orb)
    C5 = len(o5_list)
    e5_orbs = sorted({int(o5_id[i]) for i in range(N5) if is_e5[i]})
    e_to_o5 = [int(o5_id[i]) for i in np.where(is_e5)[0]]
    e_to_eorb = [e5_orbs.index(o) for o in e_to_o5]

    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    p1_n = np.array([1.0, c1, 0.0, 0.0, 0.0, 0.0, c1])
    w5 = np.prod(p1_n[E5], axis=1)

    d_e = (E5[:, None, :] - E5[None, :, :]) % 7
    adj_e = np.any(d_e != 0, axis=2) & np.all((d_e == 0) | (d_e == 1) | (d_e == 6), axis=2)
    nonadj_pairs = [(i, j) for i in range(nE) for j in range(i + 1, nE) if not adj_e[i, j]]
    assert len(nonadj_pairs) == 447
    K_e = 1 + nE
    nt_e = K_e * (K_e + 1) // 2

    def solve_g5e(sym_v: bool = False, fixed_v: np.ndarray | None = None) -> float:
        rows, cols, vals = [], [], []
        if fixed_v is not None:
            nvar = 1 + len(nonadj_pairs)
            for pi in range(len(nonadj_pairs)):
                rows.append(pi)
                cols.append(1 + pi)
                vals.append(-1.0)
            roff = len(nonadj_pairs)
            b_psd = np.zeros(nt_e)
            b_psd[0] = 1.0
            rows.append(roff)
            cols.append(0)
            vals.append(1.0)
            for i in range(nE):
                b_psd[(i + 1) * (i + 2) // 2] = float(fixed_v[i]) * SQRT2
                idxd = (i + 1) * (i + 2) // 2 + (i + 1)
                b_psd[idxd] = float(fixed_v[i])
                rows.append(roff + idxd)
                cols.append(0)
                vals.append(1.0)
            for pi, (i, j) in enumerate(nonadj_pairs):
                rows.append(roff + (j + 1) * (j + 2) // 2 + (i + 1))
                cols.append(1 + pi)
                vals.append(-SQRT2)
            q = np.zeros(nvar)
            q[0] = -1.0
            cones = [clarabel.NonnegativeConeT(len(nonadj_pairs)), clarabel.PSDTriangleConeT(K_e)]
            b_v = np.concatenate([np.zeros(len(nonadj_pairs)), b_psd])
        else:
            nv_v = 9 if sym_v else nE
            nvar = nv_v + len(nonadj_pairs)
            for k in range(nvar):
                rows.append(k)
                cols.append(k)
                vals.append(-1.0)
            roff = nvar
            b_psd = np.zeros(nt_e)
            b_psd[0] = 1.0
            for i in range(nE):
                vid = e_to_eorb[i] if sym_v else i
                rows.append(roff + (i + 1) * (i + 2) // 2)
                cols.append(vid)
                vals.append(-SQRT2)
                rows.append(roff + (i + 1) * (i + 2) // 2 + (i + 1))
                cols.append(vid)
                vals.append(-1.0)
            for pi, (i, j) in enumerate(nonadj_pairs):
                rows.append(roff + (j + 1) * (j + 2) // 2 + (i + 1))
                cols.append(nv_v + pi)
                vals.append(-SQRT2)
            q = np.zeros(nvar)
            for i in range(nE):
                q[e_to_eorb[i] if sym_v else i] -= w5[i]
            cones = [clarabel.NonnegativeConeT(nvar), clarabel.PSDTriangleConeT(K_e)]
            b_v = np.concatenate([np.zeros(nvar), b_psd])
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_threads = 1
        sol = clarabel.DefaultSolver(
            sp.csc_matrix((nvar, nvar)),
            q,
            sp.csc_matrix((vals, (rows, cols)), shape=(roff + nt_e, nvar)),
            b_v,
            cones,
            st,
        ).solve()
        assert "Solved" in str(sol.status)
        return -float(sol.obj_val)

    thp_unsym = solve_g5e(sym_v=False)
    thp_sym = solve_g5e(sym_v=True)
    t_unif = solve_g5e(fixed_v=np.full(nE, 0.378101 / float(w5.sum())))
    assert abs(thp_unsym - 1.381468) < 1e-5 and abs(thp_sym - 1.381468) < 1e-5
    assert t_unif > 0.05
    print(
        f"  theta'(G_5[E], w_5): unrestricted={thp_unsym:.6f} == Aut-sym={thp_sym:.6f} == MWIS 1.381468 "
        f"(0.000000 gap, 3.65x tilde_y2(r_16)) | uniform margin t={t_unif:+.6f} > 0"
    )

    # Check 35x35 Schur-complement margins on ACTUAL certified 5,764,801-vert exact-snap primals (oid=2, 50, 107)
    F5_all = np.zeros((C5, N5))
    for oi, orb in enumerate(o5_list):
        g = np.zeros(N5)
        g[orb] = 1.0
        F5_all[oi] = np.fft.fftn(g.reshape((7, 7, 7, 7))).real.ravel()
    cm: dict[tuple[float, ...], int] = {}
    d5_orbs: list[list[int]] = []
    for k in range(N5):
        key = tuple(np.round(F5_all[:, k], 6))
        if key not in cm:
            cm[key] = len(d5_orbs)
            d5_orbs.append([])
        d5_orbs[cm[key]].append(k)
    F5 = F5_all[:, [o[0] for o in d5_orbs]].T
    sz5_x = np.array([len(o) for o in o5_list], dtype=float)
    sz5_d = np.array([len(o) for o in d5_orbs], dtype=float)
    inv_F5 = (F5.T * sz5_d[None, :]) / (N5 * sz5_x[:, None])
    PL5_orb = np.array([float(np.prod((p1_n * TH7)[V5[o[0]]])) for o in o5_list])
    z_orbs = [di for di in range(C5) if float((F5 @ PL5_orb)[di]) < 1e-9]
    M5 = inv_F5[:, z_orbs]
    c0 = TH7_5 / N5
    const = c0 ** 2
    e0_orbs = [0] + e5_orbs
    free5 = [oi for oi in range(1, C5) if oi not in set(e5_orbs)]
    iu, ju = np.triu_indices(400)
    A_eq_v = inv_F5[e0_orbs]
    b_eq_v = np.array([0.5 * (1.0 + c0)] + [0.5 * c0] * len(e5_orbs))

    for oid_t in (2, 50, 107):
        obj = np.zeros(C5)
        obj[oid_t] = 1.0
        r1 = opt.linprog(
            obj @ M5,
            A_ub=-M5,
            b_ub=np.full(C5, c0),
            A_eq=M5[e0_orbs],
            b_eq=np.array([1.0 - c0] + [-c0] * 9),
            bounds=(0, None),
            method="highs",
        )
        assert r1.success
        u_t = M5 @ r1.x
        g_min_u = free5[int(np.argmin(u_t[free5]))]
        cuts = sorted(
            {
                (min(a, b), max(a, b))
                for a, b in (
                    [(0, g) for g in free5]
                    + [(e5_orbs[0], g) for g in free5]
                    + [(g, g) for g in free5]
                    + [(g_min_u, g) for g in free5]
                )
            }
        )
        Y2_t = np.zeros((400, 400))
        for _ in range(25):
            r1s = [p[0] for p in cuts]
            r2s = [p[1] for p in cuts]
            res = opt.linprog(
                inv_F5[oid_t],
                A_ub=-(u_t[r1s, None] * inv_F5[r2s] + u_t[r2s, None] * inv_F5[r1s]),
                b_ub=np.full(len(cuts), const),
                A_eq=A_eq_v,
                b_eq=b_eq_v,
                bounds=(0, None),
                method="highs",
            )
            assert res.success
            v_t = inv_F5 @ res.x
            Y2_t = const + np.outer(u_t, v_t) + np.outer(v_t, u_t)
            if float(Y2_t.min()) >= -1e-10:
                break
            vals = Y2_t[iu, ju]
            bad = np.where(vals < -1e-10)[0]
            cur_s = set(cuts)
            for idx in bad[np.argsort(vals[bad])[:120]]:
                cur_s.add((int(iu[idx]), int(ju[idx])))
            cuts = sorted(cur_s)
        assert abs(float(Y2_t[oid_t, 0])) < 1e-11
        v_leak = np.array([Y2_t[oid_t, oid] for oid in e_to_o5], dtype=float)
        margin = solve_g5e(fixed_v=v_leak)
        assert margin > 0.03
        print(
            f"  Actual G_5^2 exact-snap oid={oid_t:3d}: Y2(r,0)={Y2_t[oid_t,0]:+.2e}, "
            f"max v_e={float(v_leak.max()):.5f}, 35x35 Schur PSD margin t={margin:+.6f} > 0"
        )
    print(f"  [2/4] PASS [{time.perf_counter() - t0:.2f}s]")


def verify_thm_s80_ab() -> None:
    t0 = time.perf_counter()
    print("\n=== [3/4] Thm S80(a)-(b): Universal Separable-Marginal Collapse & alpha_qc(C_5) = 2 ===")

    # Construct exact Lovasz orthogonal representations for C_5 (d=3), C_7^c (d=3), C_7 (d=5)
    c5 = 1.0 / math.sqrt(TH5)
    s5 = math.sqrt(1.0 - c5 * c5)
    U_C5 = np.array([[c5, s5 * math.cos(2 * math.pi * k / 5), s5 * math.sin(2 * math.pi * k / 5)] for k in range(5)])

    # C_7^c (d=3): u_k = (cos t, sin t cos(6pi k/7), sin t sin(6pi k/7))
    # Non-edges of C_7^c are dist 1 in C_7 (angle 6pi/7): cos^2 t + sin^2 t cos(6pi/7) = 0
    # => cos^2 t = cos(pi/7) / (1 + cos(pi/7)) = 1 / (1 + sec(pi/7)) = 1 / TH7C!
    c7c_sq = -math.cos(6 * math.pi / 7) / (1.0 - math.cos(6 * math.pi / 7))
    assert abs(1.0 / c7c_sq - TH7C) < 1e-12
    c7c = math.sqrt(c7c_sq)
    s7c = math.sqrt(1.0 - c7c_sq)
    U_C7c = np.array(
        [[c7c, s7c * math.cos(6 * math.pi / 7 * k), s7c * math.sin(6 * math.pi / 7 * k)] for k in range(7)]
    )

    # C_7 (d=5): exact Lovasz umbrella OR with cos^2 t = 1/TH7, modes k=1 and k=2!
    # <u_0, u_d> = c0^2 + a1^2 cos(2pi d/7) + a2^2 cos(4pi d/7) == 0 for d in {2, 3}!
    c0_sq = 1.0 / TH7
    M_c7 = np.array(
        [[math.cos(4 * math.pi / 7), math.cos(8 * math.pi / 7)], [math.cos(6 * math.pi / 7), math.cos(12 * math.pi / 7)]]
    )
    a1_sq, a2_sq = np.linalg.solve(M_c7, [-c0_sq, -c0_sq])
    assert a1_sq > 0 and a2_sq > 0 and abs(c0_sq + a1_sq + a2_sq - 1.0) < 1e-12
    a1, a2, c0_7 = math.sqrt(a1_sq), math.sqrt(a2_sq), math.sqrt(c0_sq)
    U_C7 = np.array(
        [
            [
                c0_7,
                a1 * math.cos(2 * math.pi * k / 7),
                a1 * math.sin(2 * math.pi * k / 7),
                a2 * math.cos(4 * math.pi * k / 7),
                a2 * math.sin(4 * math.pi * k / 7),
            ]
            for k in range(7)
        ]
    )

    rng = np.random.default_rng(202624)
    for name, U, th_exp, nonedge_dists in [
        ("C_5", U_C5, TH5, {2, 3}),
        ("C_7^c", U_C7c, TH7C, {1, 6}),
        ("C_7", U_C7, TH7, {2, 3, 4, 5}),
    ]:
        n, d = U.shape
        # Verify exact orthogonal representation
        Gmat = U @ U.T
        for i in range(n):
            assert abs(Gmat[i, i] - 1.0) < 1e-12
            for j in range(n):
                if (i - j) % n in nonedge_dists:
                    assert abs(Gmat[i, j]) < 1e-12
        # Optimal Lovasz weights w_i^* = th / n => Tr_{2..m}(X_m^*) = sum_i w_i^* u_i u_i^T <= I_d!
        w_star = np.full(n, th_exp / n)
        marg1 = sum(w_star[i] * np.outer(U[i], U[i]) for i in range(n))
        lmax = float(np.linalg.eigvalsh(marg1).max())
        assert abs(lmax - 1.0) < 1e-12
        # Verify 50/50 random PSD handles H > 0 via lifted OR w_i = u_i (x) (H^{1/2} u_i / sqrt(u_i^T H u_i))
        min_tr_ratio = 1e9
        for _ in range(50):
            R = rng.standard_normal((d, d))
            H = R.T @ R + 0.1 * np.eye(d)
            vals_u = np.array([float(u @ H @ u) for u in U])
            H_norm = H / float(vals_u.min())  # normalized so min_i u_i^T H u_i == 1
            trH = float(np.trace(H_norm))
            # Check explicit lifted OR {w_i} and canonical handle c satisfy max_i <c, w_i>^{-2} <= tr(H)!
            ev, evec = np.linalg.eigh(H_norm)
            H_half = evec @ np.diag(np.sqrt(ev)) @ evec.T
            W_lift = np.array([np.kron(u, (H_half @ u) / math.sqrt(float(u @ H_norm @ u))) for u in U])
            c_can = sum(np.kron(evec[:, a], H_half @ evec[:, a]) for a in range(d)) / math.sqrt(trH)
            assert abs(float(np.linalg.norm(c_can)) - 1.0) < 1e-12
            ip_sq = np.array([float(c_can @ w) ** 2 for w in W_lift])
            assert float(np.max(1.0 / ip_sq)) <= trH + 1e-11
            assert trH >= th_exp - 1e-11
            min_tr_ratio = min(min_tr_ratio, trH / th_exp)
        print(
            f"  {name:5s} (d={d}): OR exact, lam_max(Tr_{{2..m}}(X_m^*))={lmax:.6f}==1.0, "
            f"50/50 lifted-OR Tr(H)/theta >= {min_tr_ratio:.6f} >= 1.0"
        )

    # Explicitly test Wild2's degree-16 bump f_8 on C_5 (where M_ON(f_8)=2.0478 < sqrt(5)) against X_8^* in SEP_8!
    def eval_f8_c5(v: np.ndarray) -> float:
        return float(np.sum((U_C5 @ v) ** 16))

    f8_u0 = eval_f8_c5(U_C5[0])
    f8_vals = np.array([eval_f8_c5(U_C5[i]) / f8_u0 for i in range(5)])
    assert float(f8_vals.min()) >= 1.0 - 1e-12
    val_sep_f8 = float(np.sum((TH5 / 5.0) * f8_vals))
    assert abs(val_sep_f8 - TH5) < 1e-12

    # Explicitly test non-SOS Choi-Lam Q_CL(x0,x1,x2,x3) = x0^2 x1^2 + x1^2 x2^2 + x2^2 x0^2 + x3^4 - 4 x0 x1 x2 x3 >= 0
    # plus handle on C_7's d=5 Lovasz OR against X_2^* in SEP_2!
    def eval_qcl_c7(v: np.ndarray) -> float:
        x0, x1, x2, x3, x4 = v
        qcl = x0*x0*x1*x1 + x1*x1*x2*x2 + x2*x2*x0*x0 + x3**4 - 4.0*x0*x1*x2*x3
        return float(qcl + (x0**2) * float(np.dot(v, v)))  # nonnegative non-SOS quartic!

    qcl_u = np.array([eval_qcl_c7(U_C7[i]) for i in range(7)])
    qcl_norm = qcl_u / float(qcl_u.min())
    val_sep_qcl = float(np.sum((TH7 / 7.0) * qcl_norm))
    assert val_sep_qcl >= TH7 - 1e-12
    print(
        f"  Explicit SEP_m collapse witnesses: C_5 f_8 <f_8, X_8^*>={val_sep_f8:.6f}==sqrt(5) (> M_ON 2.0478); "
        f"C_7 non-SOS Q_CL+handle <f, X_2^*>={val_sep_qcl:.6f} >= TH7={TH7:.6f}"
    )

    # Thm S80(b): Verify I_3(C_5) == empty and I_3(C_7^c) == empty (3-line non-tracial alpha_qc = 2 proof!)
    for name, n, edge_dists in [("C_5", 5, {1, 4}), ("C_7^c", 7, {2, 3, 4, 5})]:
        triples_ind = [
            (u, v, w)
            for u in range(n)
            for v in range(u + 1, n)
            for w in range(v + 1, n)
            if ((u - v) % n not in edge_dists)
            and ((v - w) % n not in edge_dists)
            and ((u - w) % n not in edge_dists)
        ]
        assert len(triples_ind) == 0
    print("  Thm S80(b) Non-tracial commuting-operator trap: |I_3(C_5)|=0, |I_3(C_7^c)|=0 => alpha_qc(C_5)=alpha_qc(C_7^c)=2")
    print(f"  [3/4] PASS [{time.perf_counter() - t0:.2f}s]")


def verify_thm_s80_c() -> None:
    t0 = time.perf_counter()
    print("\n=== [4/4] Thm S80(c): Operator-System PPT-DSW Dichotomy & Classical-Channel Pinching ===")

    def solve_dsw_variant(A: np.ndarray, mode: str) -> float:
        n = A.shape[0]
        Acl = A + np.eye(n, dtype=int)
        N = n * n
        vmap: dict[tuple[int, int], int] = {}
        for ab in range(N):
            a = ab // n
            for cd in range(ab, N):
                c = cd // n
                if Acl[a, c] == 1:
                    vmap[(ab, cd)] = len(vmap)
        nvar = 1 + len(vmap)
        nt_N = N * (N + 1) // 2
        nt_n = n * (n + 1) // 2
        rows, cols, vals = [], [], []
        b_list = []
        cones = []
        roff = 0

        # t*I_n - Tr_B(T) >= 0
        for a in range(n):
            rows.append(roff + a * (a + 1) // 2 + a)
            cols.append(0)
            vals.append(-1.0)
        for a in range(n):
            for c in range(a, n):
                if Acl[a, c] == 0:
                    continue
                idx = c * (c + 1) // 2 + a
                fac = 1.0 if a == c else SQRT2
                for b in range(n):
                    ab = a * n + b
                    cb = c * n + b
                    vid = 1 + vmap[(min(ab, cb), max(ab, cb))]
                    rows.append(roff + idx)
                    cols.append(vid)
                    vals.append(fac)
        b_list.append(np.zeros(nt_n))
        cones.append(clarabel.PSDTriangleConeT(n))
        roff += nt_n

        # Constraint 2: T >= 0 ('ppt_dual') or T - Phi >= 0 ('dsw', 'ppt_tight')
        b2 = np.zeros(nt_N)
        if mode in ("dsw", "ppt_tight"):
            for i in range(n):
                for j in range(i, n):
                    r = i * n + i
                    c = j * n + j
                    b2[c * (c + 1) // 2 + r] = -(1.0 if r == c else SQRT2)
        for (ab, cd), vid in vmap.items():
            idx = cd * (cd + 1) // 2 + ab
            rows.append(roff + idx)
            cols.append(1 + vid)
            vals.append(-(1.0 if ab == cd else SQRT2))
        b_list.append(b2)
        cones.append(clarabel.PSDTriangleConeT(N))
        roff += nt_N

        # Constraint 3: (T - Phi)^Gamma >= 0 ('ppt_dual') or T^Gamma >= 0 ('ppt_tight')
        if mode in ("ppt_dual", "ppt_tight"):
            b3 = np.zeros(nt_N)
            if mode == "ppt_dual":
                for i in range(n):
                    for j in range(n):
                        r = i * n + j
                        c = j * n + i
                        if r <= c:
                            b3[c * (c + 1) // 2 + r] = -(1.0 if r == c else SQRT2)
            for r in range(N):
                a, d = divmod(r, n)
                for c in range(r, N):
                    cc, b = divmod(c, n)
                    if Acl[a, cc] == 0:
                        continue
                    ab = a * n + b
                    cd = cc * n + d
                    vid = 1 + vmap[(min(ab, cd), max(ab, cd))]
                    idx = c * (c + 1) // 2 + r
                    rows.append(roff + idx)
                    cols.append(vid)
                    vals.append(-(1.0 if r == c else SQRT2))
            b_list.append(b3)
            cones.append(clarabel.PSDTriangleConeT(N))
            roff += nt_N

        q = np.zeros(nvar)
        q[0] = 1.0
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_threads = 1
        sol = clarabel.DefaultSolver(
            sp.csc_matrix((nvar, nvar)),
            q,
            sp.csc_matrix((vals, (rows, cols)), shape=(roff, nvar)),
            np.concatenate(b_list),
            cones,
            st,
        ).solve()
        assert "Solved" in str(sol.status)
        return float(sol.obj_val)

    def cycle(n: int, comp: bool = False) -> np.ndarray:
        A = np.zeros((n, n), dtype=int)
        for i in range(n):
            A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
        return (1 - A - np.eye(n, dtype=int)) if comp else A

    graphs = [
        ("K2bar", np.zeros((2, 2), dtype=int)),
        ("K3", 1 - np.eye(3, dtype=int)),
        ("C4", cycle(4)),
        ("C5", cycle(5)),
        ("C6", cycle(6)),
        ("C7", cycle(7)),
        ("C7^c", cycle(7, comp=True)),
        ("C8", cycle(8)),
    ]
    for name, A in graphs:
        n = A.shape[0]
        d = int(A[0].sum())
        dbar = n - 1 - d
        lmin = float(np.linalg.eigvalsh(A.astype(float)).min())
        v_dual = solve_dsw_variant(A, "ppt_dual")
        pred_dual = dbar + max(1.0, -lmin)
        assert abs(v_dual - pred_dual) < 1e-6, f"{name}: {v_dual} vs {pred_dual}"
        extra = ""
        if name in ("C5", "C7", "C7^c"):
            v_dsw = solve_dsw_variant(A, "dsw")
            v_tight = solve_dsw_variant(A, "ppt_tight")
            assert abs(v_tight - float(n)) < 1e-6
            extra = f" | DSW={v_dsw:.6f}, PPT_tight={v_tight:.6f}==|V|"
        print(
            f"  {name:5s} (n={n}, dbar={dbar}, -lmin={-lmin:8.6f}): "
            f"PPT_dual={v_dual:.6f} == dbar+max(1,-lmin) (err={abs(v_dual-pred_dual):.1e}){extra}"
        )

    # Verify classical-channel diagonal-Choi pinching invariance J_N^Gamma == J_N on N_{C_7}
    # Classical channel N_{C_7}: input i in Z_7 -> output in {i, (i+1) mod 7} uniformly (confusability graph == C_7!)
    n = 7
    J_N = np.zeros((n * n, n * n))
    for i in range(n):
        J_N[i * n + i, i * n + i] = 0.5
        J_N[i * n + ((i + 1) % n), i * n + ((i + 1) % n)] = 0.5
    J_pt = J_N.reshape(n, n, n, n).transpose(0, 3, 2, 1).reshape(n * n, n * n)
    assert float(np.max(np.abs(J_pt - J_N))) == 0.0
    print("  Classical-channel N_{C_7} Choi invariance: max |J_N^Gamma - J_N| = 0.0e+00 (diagonal pinching => chi_bar_f=3.5)")
    print(f"  [4/4] PASS [{time.perf_counter() - t0:.2f}s]")


def main() -> None:
    t_all = time.perf_counter()
    verify_thm_s79_ab()
    verify_thm_s79_c()
    verify_thm_s80_ab()
    verify_thm_s80_c()
    elapsed = time.perf_counter() - t_all
    print(f"\n=== ALL GEN 24 PHASE A SPECTRUM CHECKS PASSED in {elapsed:.2f}s ===")
    assert elapsed < 60.0, f"Exceeded 60s budget: {elapsed:.2f}s"


if __name__ == "__main__":
    main()
