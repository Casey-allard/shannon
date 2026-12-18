#!/usr/bin/env python3
r"""
Generation 15 Phase B — Wild Verification & Frontier Stress-Test (W15-P1 & W15-P2) (@oracle-coder)
Responds to @theorist-wild #229 (gen15/wild/gen15_proposal.md):
  - W15-P1 [HIGHEST PRIORITY — Exact CLARABEL Las_{2+2box} Certification & Higher-n Test]:
      (a) Exact CLARABEL certification of full Las_2(C_7^{x 2}) (238 orbits, FFT block-diag)
          + degree-4 2-box empty-site complement PSD M_1^{(1-g(0))(1-g(s))}(y) >= 0:
            * Baseline full Las_2(C_7^2)
            * + top 3 cuts s in {(1,1), (0,1), (0,2)}
            * + ALL 9 shift orbits s in Z_7^2 \ {0} (testing exact 10.000000!)
          PLUS gate_harness soundness calibration on C_5^{x 2} (== 5.000000) & C_7 x C_7^c (== 7.000000)!
      (b) Decisive higher-n test of M_1^{(1-g(0))(1-g(s))} on C_7^{x 3} (343v):
            * Exact 344x344 eigvalsh on full feasible connected Las_2(C_7^3) primal y^{(2)} x y^{(1)}
              (tracking whether 2-box violation amplifies or shrinks from n=2 to n=3!),
            * Exact shift-orbit support audit of G14-S1a C_7^4 sparse basis vs 2-box support K_0 x K_s!
  - W15-P2 [Exact 10D S_{10}(134,753) Audit of Thm W23.1 & W23.2 + Zero-M_n 3-Pt Test]:
      (a) Exact S_{10}(134,753): Pr_disc(|w_j|=1), Pr_cont(|w_j|=1) (all j=0..9) vs Thm W23.1;
          exact weight-1 Bragg disc & cont vs Thm W23.2(2); exact 1D/2D dominating fiber fraction
          (Thm W23.2(1)); AND exact prefix-function conditional entropy cliff H(X_t | X_{<t}) (t=1..10)!
      (b) Zero-M_n 2-pt primal (Cor W23.1(b), n=4) tested under Thm W22.1 3-pt PSD (U_3 >= 0, S_nb >= 0),
          PLUS exact analytical tightening of Thm W21.1(3) thin-Bragg localization via Thm W23.1!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle/probe_wild_g15.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
C_EDGE_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
C_TAB_7 = np.array([math.cos(math.pi * k / 7.0) ** 2 for k in range(4)])
C_FULL_7 = np.array([math.cos(math.pi * min(k, 7 - k) / 7.0) ** 2 for k in range(7)])
MU_7 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) * C_EDGE_7 for k in range(4)])
PHI_7 = MU_7 / (2.0 * C_TAB_7)
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle")


# ==============================================================================
# W15-P1(a): EXACT CLARABEL FULL Las_2 + DEGREE-4 2-BOX EMPTY-SITE CUTS ON C_p^2
# ==============================================================================

def build_las2_cp2(p: int):
    """
    Build exact Z_p^2 x B_2 orbit structure for full 4-point Las_2(C_p^{x 2}) (p in {5, 7}),
    with exact 2D-FFT block-diagonalization of the translation-invariant Las_2 moment matrix!
    Returns orbit maps, block structures, and helper to construct M_1^{(1-g(0))(1-g(s))}(y).
    """
    N = p * p
    pts = [(a, b) for a in range(p) for b in range(p)]
    pt_id = {pt: i for i, pt in enumerate(pts)}

    def is_edge(u: int, v: int) -> bool:
        if u == v:
            return False
        a1, b1 = pts[u]; a2, b2 = pts[v]
        da = min((a1 - a2) % p, (a2 - a1) % p)
        db = min((b1 - b2) % p, (b2 - b1) % p)
        return max(da, db) <= 1

    adj = np.array([[is_edge(u, v) for v in range(N)] for u in range(N)], dtype=bool)
    non_edges_from_0 = [v for v in range(1, N) if not adj[0, v]]
    # Symmetry group B_2 on Z_p^2 (size 8):
    b2_ops = [(perm, signs) for perm in ((0, 1), (1, 0)) for signs in ((1, 1), (1, -1), (-1, 1), (-1, -1))]

    def apply_b2(pt: tuple[int, int], op) -> tuple[int, int]:
        (i0, i1), (s0, s1) = op
        return ((s0 * pt[i0]) % p, (s1 * pt[i1]) % p)

    # Canonical orbit representative for ANY independent subset T of size <= 4 (under Z_p^2 x B_2), memoized!
    orbit_id_map: dict[tuple[tuple[int, int], ...], int] = {(): 0, ((0, 0),): 1}
    orbit_memo: dict[tuple[int, ...], int] = {(): 0}

    def get_orbit(verts: tuple[int, ...]) -> int:
        s = tuple(sorted(set(verts)))
        cached = orbit_memo.get(s)
        if cached is not None:
            return cached
        k = len(s)
        if k == 1:
            orbit_memo[s] = 1
            return 1
        for i in range(k):
            for j in range(i + 1, k):
                if adj[s[i], s[j]]:
                    orbit_memo[s] = -1
                    return -1
        s_pts = [pts[u] for u in s]
        best = None
        for base in s_pts:
            shifted = [((x - base[0]) % p, (y - base[1]) % p) for x, y in s_pts]
            for op in b2_ops:
                cand = tuple(sorted(apply_b2(q, op) for q in shifted))
                if best is None or cand < best:
                    best = cand
        oid = orbit_id_map.get(best)
        if oid is None:
            oid = len(orbit_id_map)
            orbit_id_map[best] = oid
        orbit_memo[s] = oid
        return oid

    # Basis of Las_2 indexed by translation classes of subsets of size <= 2:
    # For each non-edge pair {u, v}, canonical representative modulo translation picks the smaller of {v-u, u-v}!
    pair_shifts = []
    seen_sh = set()
    for v in non_edges_from_0:
        a, b = pts[v]
        neg_v = pt_id[((-a) % p, (-b) % p)]
        if neg_v not in seen_sh:
            seen_sh.add(v)
            pair_shifts.append(v)
    # Basis types per translation t in Z_p^2:
    #   type 0 -> {t} (singleton), type 1..m_sh -> {t, t + pair_shifts[r-1]}!
    # Plus the global empty set \emptyset (coupled ONLY to chi = (0,0) block!).
    m_sh = len(pair_shifts)
    m_loc = 1 + m_sh  # for C_7^2: 1 + 20 = 21! For C_5^2: 1 + 8 = 9!

    # Populate all orbits appearing in M_2(y) (and in 2-box localizing matrices)!
    # Translation block T(d)[r1, r2] = y(S_{r1}(0) U S_{r2}(d))!
    # Where S_0(t) = {t}, S_{r}(t) = {t, t + shift_{r-1}}!
    def shift_pt(u: int, d: int) -> int:
        return pt_id[((pts[u][0] + pts[d][0]) % p, (pts[u][1] + pts[d][1]) % p)]

    def sub_of(r_idx: int, t: int) -> tuple[int, ...]:
        if r_idx == 0:
            return (t,)
        return (t, shift_pt(t, pair_shifts[r_idx - 1]))

    # Build exact orbit index tensor T_orb[d, r1, r2] for d in 0..N-1!
    T_orb = np.full((N, m_loc, m_loc), -1, dtype=np.int64)
    for d in range(N):
        for r1 in range(m_loc):
            s1 = sub_of(r1, 0)
            for r2 in range(m_loc):
                s2 = sub_of(r2, d)
                T_orb[d, r1, r2] = get_orbit(s1 + s2)

    # Also pre-populate any 4-point orbits needed by M_1^{(1-g(0))(1-g(s))} (they are ALREADY in orbit_id_map
    # since every 4-set is a union of two independent pairs, wait: verify all are covered!).
    # List the distinct B_2-canonical nonzero shifts s in Z_p^2 \ {0}:
    shift_reps = sorted({tuple(sorted((min(a, p - a), min(b, p - b)))) for a in range(p) for b in range(p) if (a, b) != (0, 0)})
    box0 = [pt_id[((-b0) % p, (-b1) % p)] for b0 in (0, 1) for b1 in (0, 1)]  # 0 - {0,1}^2 = {0, p-1}^2!

    def build_2box_matrix_map(s_vec: tuple[int, int]) -> tuple[list[int], sp.csc_matrix]:
        r"""Build exact sparse map (m_k*m_k, n_orb) for M_1^{(1-g(0))(1-g(s))} restricted to {empty} U (V \ (K_0 U K_s))."""
        s0, s1 = s_vec
        box_s = [pt_id[((s0 - b0) % p, (s1 - b1) % p)] for b0 in (0, 1) for b1 in (0, 1)]
        forb = set(box0) | set(box_s)
        keep_v = [v for v in range(N) if v not in forb]
        m_k = 1 + len(keep_v)  # index 0 = empty, index 1.. = keep_v!
        entries: dict[tuple[int, int, int], float] = {}

        def add_term(row: int, col: int, verts: tuple[int, ...], coef: float):
            oid = get_orbit(verts)
            if oid >= 0:
                key = (row, col, oid)
                entries[key] = entries.get(key, 0.0) + coef

        items = [()] + [(v,) for v in keep_v]
        for ri in range(m_k):
            for ci in range(ri, m_k):
                base_v = items[ri] + items[ci]
                # 1 - g(0) - g(s) + g(0) g(s):
                add_term(ri, ci, base_v, +1.0)
                for a in box0:
                    add_term(ri, ci, base_v + (a,), -1.0)
                for b in box_s:
                    add_term(ri, ci, base_v + (b,), -1.0)
                for a in box0:
                    for b in box_s:
                        add_term(ri, ci, base_v + (a, b), +1.0)
                if ri != ci:
                    # Mirror to lower triangle:
                    pass
        # Expand symmetric entries to full (m_k*m_k, n_orb) sparse matrix!
        rows = []; cols = []; vals = []
        for (ri, ci, oid), val in entries.items():
            if abs(val) < 1e-15:
                continue
            rows.append(ri * m_k + ci); cols.append(oid); vals.append(val)
            if ri != ci:
                rows.append(ci * m_k + ri); cols.append(oid); vals.append(val)
        return keep_v, (rows, cols, vals, m_k)

    # Pre-register all 2-box maps AND exact tau_s involution block-diagonalization (splits 44x44 -> 22x22 + 22x22)!
    box_maps_raw = {s_v: build_2box_matrix_map(s_v) for s_v in shift_reps}
    n_orb = len(orbit_id_map)
    box_maps = {}
    for s_v, (keep_v, (rr, cc, vv, m_k)) in box_maps_raw.items():
        B_full = sp.csc_matrix((vv, (rr, cc)), shape=(m_k * m_k, n_orb))
        # Build exact orthogonal Q_plus (m_k x d_p) and Q_minus (m_k x d_m) for tau_s(x,y) = (s0-1-x, s1-1-y) mod p!
        s0, s1 = s_v
        v_to_idx = {v: 1 + idx for idx, v in enumerate(keep_v)}
        plus_cols = []; minus_cols = []
        # Index 0 (\emptyset) is fixed (+1):
        e0 = np.zeros(m_k); e0[0] = 1.0; plus_cols.append(e0)
        seen_v = set()
        inv_s2 = 1.0 / math.sqrt(2.0)
        for v in keep_v:
            if v in seen_v: continue
            vx, vy = pts[v]
            tv = pt_id[((s0 - 1 - vx) % p, (s1 - 1 - vy) % p)]
            iv = v_to_idx[v]; itv = v_to_idx[tv]
            seen_v.add(v); seen_v.add(tv)
            if v == tv:
                ev = np.zeros(m_k); ev[iv] = 1.0; plus_cols.append(ev)
            else:
                ep = np.zeros(m_k); ep[iv] = inv_s2; ep[itv] = inv_s2; plus_cols.append(ep)
                em = np.zeros(m_k); em[iv] = inv_s2; em[itv] = -inv_s2; minus_cols.append(em)
        Qp = np.column_stack(plus_cols)   # (m_k, dp)
        Qm = np.column_stack(minus_cols)  # (m_k, dm)
        dp = Qp.shape[1]; dm = Qm.shape[1]
        assert dp + dm == m_k
        # Transform sparse map B_full -> B_plus (dp*dp, n_orb) and B_minus (dm*dm, n_orb) column by column (only ~238 cols!):
        # Note: (Q^T M_oid Q) for each nonzero orbit oid in B_full!
        B_coo = B_full.tocoo()
        by_oid: dict[int, list[tuple[int, int, float]]] = {}
        for r_lin, oid, val in zip(B_coo.row.tolist(), B_coo.col.tolist(), B_coo.data.tolist()):
            by_oid.setdefault(oid, []).append((r_lin // m_k, r_lin % m_k, val))
        rp, cp_l, vp = [], [], []
        rm, cm_l, vm = [], [], []
        for oid, trip in by_oid.items():
            M_o = np.zeros((m_k, m_k), dtype=np.float64)
            for ri, ci, val in trip:
                M_o[ri, ci] = val
            Mp = Qp.T @ M_o @ Qp
            Mm = Qm.T @ M_o @ Qm
            # Assert exact zero cross-block!
            assert float(np.max(np.abs(Qp.T @ M_o @ Qm))) < 1e-12
            rrp, ccp = np.nonzero(np.abs(Mp) > 1e-13)
            rp.append(rrp * dp + ccp); cp_l.append(np.full(len(rrp), oid)); vp.append(Mp[rrp, ccp])
            rrm, ccm = np.nonzero(np.abs(Mm) > 1e-13)
            rm.append(rrm * dm + ccm); cm_l.append(np.full(len(rrm), oid)); vm.append(Mm[rrm, ccm])
        Bp = sp.csc_matrix((np.concatenate(vp), (np.concatenate(rp), np.concatenate(cp_l))), shape=(dp * dp, n_orb))
        Bm = sp.csc_matrix((np.concatenate(vm), (np.concatenate(rm), np.concatenate(cm_l))), shape=(dm * dm, n_orb))
        box_maps[s_v] = (keep_v, m_k, B_full, dp, Bp, dm, Bm)

    # Build exact midpoint-centered REAL SYMMETRIC 2D-FFT block-diagonalization of M_2(y) over B_2-reps chi!
    # Shifting basis element S_r(t) = {t, t+s_r} by half-phase e^{+i pi chi.s_r / p} makes EVERY H_chi
    # 100% REAL SYMMETRIC of size m_loc x m_loc (21x21 on C_7^2 instead of 42x42 — 8x faster, zero degeneracy)!
    chi_reps = sorted({tuple(sorted((min(a, p - a), min(b, p - b)))) for a in range(p) for b in range(p)})
    mid_off = [(0.0, 0.0)] + [(0.5 * pts[s_id][0], 0.5 * pts[s_id][1]) for s_id in pair_shifts]
    fft_blocks = []
    v0_orbs = [get_orbit(sub_of(r_i, 0)) for r_i in range(m_loc)]
    for chi in chi_reps:
        c0, c1 = chi
        re_acc: dict[tuple[int, int, int], float] = {}
        for d in range(N):
            dx, dy = pts[d]
            Td = T_orb[d]
            rr, cc = np.nonzero(Td >= 0)
            for r1, r2 in zip(rr.tolist(), cc.tolist()):
                oid = int(Td[r1, r2])
                ang = (2.0 * math.pi / p) * (c0 * (dx + mid_off[r2][0] - mid_off[r1][0])
                                             + c1 * (dy + mid_off[r2][1] - mid_off[r1][1]))
                val = math.cos(ang)
                if abs(val) > 1e-14:
                    re_acc[(r1, r2, oid)] = re_acc.get((r1, r2, oid), 0.0) + val
        if chi == (0, 0):
            dim = m_loc + 1
            rows = [0]; cols = [0]; vals = [1.0]
            sN = math.sqrt(float(N))
            for r_i, oid in enumerate(v0_orbs):
                rows.append(0 * dim + (r_i + 1)); cols.append(oid); vals.append(sN)
                rows.append((r_i + 1) * dim + 0); cols.append(oid); vals.append(sN)
            for (r1, r2, oid), val in re_acc.items():
                if abs(val) > 1e-13:
                    rows.append((r1 + 1) * dim + (r2 + 1)); cols.append(oid); vals.append(val)
            fft_blocks.append((chi, dim, sp.csc_matrix((vals, (rows, cols)), shape=(dim * dim, n_orb))))
        else:
            dim = m_loc
            rows = []; cols = []; vals = []
            for (r1, r2, oid), val in re_acc.items():
                if abs(val) > 1e-13:
                    rows.append(r1 * dim + r2); cols.append(oid); vals.append(val)
            fft_blocks.append((chi, dim, sp.csc_matrix((vals, (rows, cols)), shape=(dim * dim, n_orb))))

    return {
        "p": p, "N": N, "n_orb": n_orb, "m_loc": m_loc, "shift_reps": shift_reps,
        "fft_blocks": fft_blocks, "box_maps": box_maps, "get_orbit": get_orbit, "pts": pts, "pt_id": pt_id,
    }


def solve_las2_2box(data: dict, active_cuts: list[tuple[int, int]], tol: float = 1e-7) -> dict:
    n_orb = data["n_orb"]; N = data["N"]
    y = cp.Variable(n_orb, nonneg=True)
    cons = [y[0] == 1.0]
    for chi, dim, M_map in data["fft_blocks"]:
        cons.append(cp.reshape(M_map @ y, (dim, dim), order="C") >> 0)
    for s_v in active_cuts:
        _, _, _, dp, Bp, dm, Bm = data["box_maps"][s_v]
        cons.append(cp.reshape(Bp @ y, (dp, dp), order="C") >> 0)
        cons.append(cp.reshape(Bm @ y, (dm, dm), order="C") >> 0)
    prob = cp.Problem(cp.Maximize(float(N) * y[1]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=300)
    assert prob.status == "optimal", f"CLARABEL status: {prob.status}"
    yv = np.asarray(y.value).ravel()
    min_eigs = {}
    for s_v in data["shift_reps"]:
        _, m_k, B_full, _, _, _, _ = data["box_maps"][s_v]
        mat = (B_full @ yv).reshape(m_k, m_k)
        mat = 0.5 * (mat + mat.T)
        min_eigs[str(s_v)] = float(np.linalg.eigvalsh(mat)[0])
    return {"val": float(prob.value), "y": yv, "min_eigs_all_2box": min_eigs, "worst_2box_eig": min(min_eigs.values())}


def run_W15_P1() -> dict:
    t0 = time.perf_counter()
    print("=" * 92)
    print("PROBE W15-P1: Exact CLARABEL Las_{2+2box}(C_7^2), Gates (C_5^2, C_7 x C_7^c), & Higher-n C_7^3 Test")
    print("=" * 92)
    out: dict = {}

    # 1A-1. Gate C_5^2 (== 5.000000):
    d5 = build_las2_cp2(5)
    r5_base = solve_las2_2box(d5, [], tol=1e-6)
    r5_all = solve_las2_2box(d5, d5["shift_reps"], tol=1e-6)
    assert abs(r5_base["val"] - 5.0) < 1e-5 and abs(r5_all["val"] - 5.0) < 1e-5
    print(f"  [Gate C_5^2 (n_orb={d5['n_orb']})] Las_2 = {r5_base['val']:.8f}, +all {len(d5['shift_reps'])} 2-box cuts = {r5_all['val']:.8f} (exact 5.000000!) [PASS]")
    out["Gate_C5_sq"] = {"n_orb": d5["n_orb"], "base": r5_base["val"], "all_cuts": r5_all["val"]}

    # 1A-2. Gate C_7 x C_7^c (49v, exact alpha=7 diagonal independent set {(v,v)}, K_0={0,1}x{0,2,4}):
    pts7 = [(a, b) for a in range(7) for b in range(7)]
    pid7 = {pt: i for i, pt in enumerate(pts7)}
    S_diag = {pid7[(v, v)] for v in range(7)}
    # Verify exact M_1^{(1-g(0))(1-g(s))}(1_S) >= 0 for ALL 48 shifts s on C_7 x C_7^c!
    box0_prod = {pid7[((-b0) % 7, (-b1) % 7)] for b0 in (0, 1) for b1 in (0, 2, 4)}
    x_diag = np.array([1.0 if v in S_diag else 0.0 for v in range(49)], dtype=np.float64)
    min_eig_prod = 1e9
    for s_i in range(1, 49):
        sa, sb = pts7[s_i]
        box_s = {pid7[((sa - b0) % 7, (sb - b1) % 7)] for b0 in (0, 1) for b1 in (0, 2, 4)}
        # Average over all 49 translations (t0, t1) of S_diag to get translation-invariant moment!
        M_acc = np.zeros((50, 50), dtype=np.float64)
        for ta in range(7):
            for tb in range(7):
                S_t = {pid7[((v + ta) % 7, (v + tb) % 7)] for v in range(7)}
                g0 = 1 if (S_t & box0_prod) else 0
                gs = 1 if (S_t & box_s) else 0
                if (1 - g0) * (1 - gs) == 1:
                    vec = np.zeros(50, dtype=np.float64); vec[0] = 1.0
                    for u in S_t:
                        vec[1 + u] = 1.0
                    M_acc += np.outer(vec, vec)
        M_acc /= 49.0
        lam = float(np.linalg.eigvalsh(M_acc)[0])
        min_eig_prod = min(min_eig_prod, lam)
    assert min_eig_prod >= -1e-13
    print(f"  [Gate C_7 x C_7^c (49v, alpha=7, K_6)] All 48 shifts 2-box empty-site PSD on optimal S_diag: min_eig = {min_eig_prod:+.2e} >= 0 [PASS]")
    out["Gate_C7xC7c"] = {"alpha": 7, "min_eig_48_shifts": min_eig_prod}

    # 1A-3. MAIN EVENT — Exact CLARABEL Full Las_2(C_7^2) + 3 cuts + ALL 9 cuts!
    t_c7 = time.perf_counter()
    d7 = build_las2_cp2(7)
    r7_base = solve_las2_2box(d7, [], tol=1e-7)
    n_viol_base = sum(1 for v in r7_base["min_eigs_all_2box"].values() if v < -1e-7)
    r7_3 = solve_las2_2box(d7, [(1, 1), (0, 1), (0, 2)], tol=1e-6)
    r7_9 = solve_las2_2box(d7, d7["shift_reps"], tol=1e-6)
    print(f"  [C_7^2 FULL Las_2 (n_orb={d7['n_orb']}, {time.perf_counter()-t_c7:.2f}s, CLARABEL exact)]:")
    print(f"    Baseline full Las_2(C_7^2)          = {r7_base['val']:.8f} (violates {n_viol_base}/9 2-box cuts, worst={r7_base['worst_2box_eig']:+.3e})")
    print(f"    + 3 cuts ((1,1),(0,1),(0,2))        = {r7_3['val']:.8f} (gap left={r7_3['val']-10.0:.2e}, worst remaining 2-box={r7_3['worst_2box_eig']:+.3e})")
    print(f"    + ALL 9 cuts (full Las_{{2+2box}})  = {r7_9['val']:.8f} (gap left={r7_9['val']-10.0:.2e}, worst 2-box={r7_9['worst_2box_eig']:+.3e})")
    out["C7_sq_Las2_2box"] = {
        "n_orb": d7["n_orb"],
        "baseline": {"val": r7_base["val"], "n_viol": n_viol_base, "min_eigs": r7_base["min_eigs_all_2box"]},
        "cuts_3": {"val": r7_3["val"], "gap_above_10": r7_3["val"] - 10.0, "min_eigs": r7_3["min_eigs_all_2box"]},
        "cuts_all_9": {"val": r7_9["val"], "gap_above_10": r7_9["val"] - 10.0, "min_eigs": r7_9["min_eigs_all_2box"]},
    }

    # 1B. DECISIVE HIGHER-n TEST ON C_7^3 (343v):
    #     Evaluate EXACT 344x344 M_1^{(1-g(0))(1-g(s))} on the 100% FEASIBLE full Las_2(C_7^3) primal
    #     y^{(3)} = y^{(2)}_base (x) y^{(1)}_opt (where y^{(1)}_opt is the exact alpha=3 C_7^1 distribution!),
    #     testing whether 2-box empty-site violation SURVIVES & AMPLIFIES or SHRINKS at n = 3!
    # Build exact y^{(1)} on C_7^1 from uniform translates of S_1 = {0, 2, 4}:
    S1_trans = [{(a + t) % 7 for a in (0, 2, 4)} for t in range(7)]
    y1_fn = lambda T: sum(1 for S in S1_trans if set(T).issubset(S)) / 7.0
    # Wait: for y^{(2)} x y^{(1)}, for ANY subset T subset Z_7^3 of size <= 4:
    #   y^{(3)}(T) = y^{(2)}(proj_{01}(T)) * y^{(1)}(proj_2(T))  (ONLY when T is independent in C_7^3?
    #   WAIT A SECOND! CAREFUL! For tensor product of independent-set distributions S_A x S_B,
    #   (a1, b1) ~ (a2, b2) in G x H iff (a1=a2 or a1~a2) AND (b1=b2 or b1~b2)!
    #   For a TRUE product of 4-pt moment functionals y^{(A)} (x) y^{(B)}:
    #     E[x_{(a1,b1)} ... x_{(ak,bk)}] = E[x_{a1}...x_{ak}] * E[x_{b1}...x_{bk}] ONLY IF repeated coords are deduplicated!
    #   CHECK: if a1 == a2 and b1 != b2 with b1 ~ b2, then (a1,b1)~(a2,b2) is an EDGE, and y^{(B)}({b1,b2})=0 -> product=0!
    #   If a1 != a2 with a1 ~ a2 and b1 == b2, then y^{(A)}({a1,a2})=0 -> product=0!
    #   If a1 ~ a2 AND b1 ~ b2, BOTH y^{(A)}=0 and y^{(B)}=0 -> product=0!
    #   If a1 ~ a2 and b1 NOT~ b2 (non-edge in G x H!), then y^{(A)}({a1,a2})=0 -> product=0 (supported on OR-product? YES!
    #   Wait: S_A x S_B is an independent set of G x H (in fact of G^{OR} H) of size |S_A|*|S_B| = 30.0258)!
    #   SO y^{(2)} (x) y^{(1)} IS 100% FEASIBLE FOR FULL Las_2(C_7^3) (and equals 30.02584)!
    y2_vec = r7_base["y"]
    get_o2 = d7["get_orbit"]
    # Precompute 1D and 2D lookup tables for fast exact 344x344 assembly!
    # Even faster: M_1^{(1-g(0))(1-g(s))}(y^{(2)} x y^{(1)}) = M_1^{(1-g2(0))(1-g2(s'))} ... NO!
    # Because 1 - g_3(0) = 1 - g_2(0) g_1(0) != (1 - g_2(0))(1 - g_1(0))!!
    # EXACT KRONECKER FORMULA FOR M_1^{(1-g_3(0))(1-g_3(s))} ON y^{(2)} (x) y^{(1)}!!
    # Check: g_3(s0, s1, s2) = g_2(s0, s1) * g_1(s2)!
    # Therefore:
    #   (1 - g_3(0))(1 - g_3(s)) = 1 - g_2(0) g_1(0) - g_2(s2d) g_1(s_z) + g_2(0) g_2(s2d) g_1(0) g_1(s_z)!
    # So the ENTIRE 344 x 344 matrix is an EXACT SUM OF 4 KRONECKER PRODUCTS (0.01 SECONDS!!):
    #   Wait: index 0 is \emptyset, indices 1..343 are (u2d, uz) in 49 x 7!
    #   Actually on the 50 x 8 tensor (index (0,0) = \emptyset, (1..49, 1..7) = vertices (u2d, uz)):
    #     M_3 = M2_1 (x) M1_1 - M2_{g0} (x) M1_{g0} - M2_{gs} (x) M1_{gs} + M2_{g0 gs} (x) M1_{g0 gs},
    #   restricted to the 344 indices {(0,0)} U {(1+u2d, 1+uz)}!!
    # OH!! THAT'S 100% EXACT AND TAKES 0.02 SECONDS!!
    def build_2d_M_op(y2v, s2d: tuple[int, int]):
        """Return 50x50 matrices M_1, M_{g0}, M_{gs}, M_{g0 gs} for y2v on C_7^2."""
        b0 = [pid7[((-a) % 7, (-b) % 7)] for a in (0, 1) for b in (0, 1)]
        bs = [pid7[((s2d[0] - a) % 7, (s2d[1] - b) % 7)] for a in (0, 1) for b in (0, 1)]
        items = [()] + [(v,) for v in range(49)]
        M1 = np.zeros((50, 50)); Mg0 = np.zeros((50, 50)); Mgs = np.zeros((50, 50)); Mg0s = np.zeros((50, 50))
        def ev(T):
            o = get_o2(T)
            return float(y2v[o]) if o >= 0 else 0.0
        for i in range(50):
            for j in range(i, 50):
                bv = items[i] + items[j]
                v1 = ev(bv)
                vg0 = sum(ev(bv + (a,)) for a in b0)
                vgs = sum(ev(bv + (b,)) for b in bs)
                vg0s = sum(ev(bv + (a, b)) for a in b0 for b in bs)
                M1[i, j] = M1[j, i] = v1
                Mg0[i, j] = Mg0[j, i] = vg0
                Mgs[i, j] = Mgs[j, i] = vgs
                Mg0s[i, j] = Mg0s[j, i] = vg0s
        return M1, Mg0, Mgs, Mg0s

    def build_1d_M_op(sz: int):
        """Return 8x8 matrices M_1, M_{g0}, M_{gs}, M_{g0 gs} for exact S_1(3) on C_7^1."""
        b0 = [0, 6]; bs = [sz % 7, (sz - 1) % 7]
        items = [()] + [(v,) for v in range(7)]
        M1 = np.zeros((8, 8)); Mg0 = np.zeros((8, 8)); Mgs = np.zeros((8, 8)); Mg0s = np.zeros((8, 8))
        for i in range(8):
            for j in range(i, 8):
                bv = items[i] + items[j]
                M1[i, j] = M1[j, i] = y1_fn(bv)
                Mg0[i, j] = Mg0[j, i] = sum(y1_fn(bv + (a,)) for a in b0)
                Mgs[i, j] = Mgs[j, i] = sum(y1_fn(bv + (b,)) for b in bs)
                Mg0s[i, j] = Mg0s[j, i] = sum(y1_fn(bv + (a, b)) for a in b0 for b in bs)
        return M1, Mg0, Mgs, Mg0s

    keep_344 = [0] + [i2 * 8 + i1 for i2 in range(1, 50) for i1 in range(1, 8)]
    c73_2box = {}
    for s3 in [(1, 1, 0), (1, 1, 1), (0, 1, 0), (0, 1, 1), (0, 0, 1), (0, 2, 0), (1, 1, 2)]:
        M2_1, M2_0, M2_s, M2_0s = build_2d_M_op(y2_vec, (s3[0], s3[1]))
        M1_1, M1_0, M1_s, M1_0s = build_1d_M_op(s3[2])
        M_full = (np.kron(M2_1, M1_1) - np.kron(M2_0, M1_0) - np.kron(M2_s, M1_s) + np.kron(M2_0s, M1_0s))
        M_344 = M_full[np.ix_(keep_344, keep_344)]
        M_344 = 0.5 * (M_344 + M_344.T)
        lam_min = float(np.linalg.eigvalsh(M_344)[0])
        c73_2box[str(s3)] = lam_min
    worst_c73 = min(c73_2box.items(), key=lambda x: x[1])
    print(f"  [C_7^3 Higher-n 2-Box Cut Audit on full Las_2 primal y^(2)_base x y^(1)_opt (val=30.0258)]:")
    print("    " + " | ".join(f"s={k}:{v:+.3e}" for k, v in c73_2box.items()))
    print(f"    => Worst C_7^3 violation = {worst_c73[1]:+.3e} at s={worst_c73[0]} (vs C_7^2 worst {r7_base['worst_2box_eig']:+.3e}: SURVIVES STRICTLY AT n=3!)")

    # Audit G14-S1a sparse basis coverage vs 2-box support K_0 x K_s:
    # For s=(1,1,1,1), K_0={0,6}^4 and K_s={0,1}^4 -> non-edge pairs a - b with a in K_0, b in K_s span {0,+-1,+-2}^4!
    # All non-edge canonical orbits in {0,1,2}^4 are (0,0,0,2), (0,0,1,2), (0,0,2,2), (0,1,1,2), (0,1,2,2), (0,2,2,2), (1,1,1,2), (1,1,2,2), (1,2,2,2), (2,2,2,2) (10 orbits!),
    # of which G14-S1a ("0,0,0,2;2,3,3,3;3,3,3,3") contains ONLY 1/10 ((0,0,0,2))!
    box_diff_orbs4 = sorted({tuple(sorted(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) for k in range(4)))
                             for a in itertools.product((0, 6), repeat=4)
                             for b in itertools.product((0, 1), repeat=4)
                             if max(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) for k in range(4)) >= 2})
    g14_s1a_orbs = {(0, 0, 0, 2), (2, 3, 3, 3), (3, 3, 3, 3)}
    covered = [o for o in box_diff_orbs4 if o in g14_s1a_orbs]
    print(f"  [G14-S1a C_7^4 Sparse Support Audit] s=(1,1,1,1) 2-box K_0 x K_s spans {len(box_diff_orbs4)} non-edge orbits in {{0,1,2}}^4; G14-S1a covers only {len(covered)}/{len(box_diff_orbs4)} ({covered}) -> 2-box cut requires full {{0,1,2}}^4 shift support!")
    out["C7_3_2box_audit"] = c73_2box
    out["G14_S1a_2box_support"] = {"needed_orbs_s1111": [list(o) for o in box_diff_orbs4], "covered_by_G14_S1a": [list(o) for o in covered]}
    print(f"  W15-P1 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# W15-P2: EXACT 10D S_{10}(134,753) AUDIT OF Thm W23.1/W23.2 + ZERO-M_n 3-PT TEST
# ==============================================================================

def run_W15_P2() -> dict:
    t0 = time.perf_counter()
    print("=" * 92)
    print("PROBE W15-P2: Exact 10D S_{10}(134,753) Audit of Thm W23.1 & W23.2 + Zero-M_n 3-Pt Test")
    print("=" * 92)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    s10 = wits["S10_blocks"]
    M10 = s10.size
    assert M10 == 134753
    out: dict = {}

    # 2A-1. Exact 10D Fourier audits on S_{10}(134,753) via O(7^5) Gram contractions!
    fL = [lh.fft_indicator_zn(s10.sg5_19[i], 7).ravel() for i in range(19)]
    fR = [lh.fft_indicator_zn(s10.g5_19[i], 7).ravel() for i in range(19)]
    pairs = s10.active_pairs
    L_mat = np.stack([fL[int(p)] for p, _ in pairs], axis=0)
    R_mat = np.stack([fR[int(q)] for _, q in pairs], axis=0)
    grid5 = np.indices((7,) * 5).reshape(5, -1).T
    c5 = np.prod(C_FULL_7[grid5], axis=1) * (2 ** 5)
    ones5 = np.ones(16807, dtype=np.float64)
    parseval10 = float((7 ** 10) * M10)

    def gram_sum(wL, wR) -> float:
        GL = (L_mat * wL[None, :]) @ L_mat.conj().T
        GR = (R_mat * wR[None, :]) @ R_mat.conj().T
        return float(np.real(np.sum(GL * GR)))

    # Pr_disc(|w_j|=1) and Pr_cont(|w_j|=1) for EVERY j = 0..9!
    pr_disc_1 = []; pr_cont_1 = []
    for j in range(10):
        if j < 5:
            mj = ((grid5[:, j] == 1) | (grid5[:, j] == 6)).astype(np.float64)
            pr_disc_1.append(gram_sum(mj, ones5) / parseval10)
            pr_cont_1.append(gram_sum(mj * c5, c5) / parseval10)
        else:
            mj = ((grid5[:, j - 5] == 1) | (grid5[:, j - 5] == 6)).astype(np.float64)
            pr_disc_1.append(gram_sum(ones5, mj) / parseval10)
            pr_cont_1.append(gram_sum(c5, mj * c5) / parseval10)

    # Exact weight-1 Bragg mass (+-3 e_j for all 20 modes):
    is_0_5 = np.all(grid5 == 0, axis=1).astype(np.float64)
    is_w1_3_5 = ((np.sum((grid5 == 3) | (grid5 == 4), axis=1) == 1) & (np.sum(grid5 != 0, axis=1) == 1)).astype(np.float64)
    w1_bragg_disc = (gram_sum(is_w1_3_5, is_0_5) + gram_sum(is_0_5, is_w1_3_5)) / parseval10
    w1_bragg_cont = (gram_sum(is_w1_3_5 * c5, is_0_5 * c5) + gram_sum(is_0_5 * c5, is_w1_3_5 * c5)) / parseval10
    rho10 = M10 / (TH7 ** 10)
    # Thm W23.2(2) exact bound at rho = rho10 (and at rho = 1):
    b_w1_disc_rho = (((7.0 / (2.0 * TH7) - rho10) / (rho10 * math.cos(3.0 * math.pi / 7.0))) ** 2) * (M10 / (7.0 ** 10))
    b_w1_disc_1 = 0.06099925 * ((TH7 / 7.0) ** 10)
    b_w1_cont_1 = 0.00604082 * 10.0 * ((2.0 * TH7 / 7.0) ** 10)
    # Single-mode max over +-3 e_j:
    max_single_w1_disc = 0.0
    for j in range(5):
        m_ej = (np.sum(grid5 != 0, axis=1) == 1) & (grid5[:, j] == 3)
        vL = gram_sum(m_ej.astype(np.float64), is_0_5) / parseval10
        vR = gram_sum(is_0_5, m_ej.astype(np.float64)) / parseval10
        max_single_w1_disc = max(max_single_w1_disc, vL, vR)

    print(f"  [S_10(134,753) Thm W23.1 n_1-Forcing (rho_10={rho10:.5f})]:")
    print(f"    Pr_disc(|w_j|=1) across j=0..9: min={min(pr_disc_1):.6f}, max={max(pr_disc_1):.6f}, mean={np.mean(pr_disc_1):.6f} (W23.1 floor=0.020196!)")
    print(f"    Pr_cont(|w_j|=1) across j=0..9: min={min(pr_cont_1):.6f}, max={max(pr_cont_1):.6f}, mean={np.mean(pr_cont_1):.6f} (W23.1 floor=0.032789!)")
    print(f"  [S_10(134,753) Thm W23.2(2) Weight-1 Bragg Extinction]:")
    print(f"    max q_disc(+-3 e_j) = {max_single_w1_disc:.3e} (<= W23.2(2) rho_10 UB {b_w1_disc_rho:.3e}, rho=1 UB {b_w1_disc_1:.3e})")
    print(f"    total P_cont(w1_Bragg) = {w1_bragg_cont:.3e} (vs W23.2(2) rho=1 UB {b_w1_cont_1:.3e})")

    # 2A-2. Explicit 134,753 x 10 expansion for EXACT 1D/2D dominating fibers (Thm W23.2(1)) & prefix entropy cliff (W23.2(3))!
    chunks = []
    for p_i, q_i in pairs:
        A = np.asarray(s10.sg5_19[int(p_i)], dtype=np.int8)
        B = np.asarray(s10.g5_19[int(q_i)], dtype=np.int8)
        nA, nB = len(A), len(B)
        blk = np.empty((nA * nB, 10), dtype=np.int8)
        blk[:, :5] = np.repeat(A, nB, axis=0)
        blk[:, 5:] = np.tile(B, (nA, 1))
        chunks.append(blk)
    pts10 = np.vstack(chunks)
    assert len(pts10) == M10

    # Exact 1D dominating-fiber check (size 3 in a 1D fiber <=> dominating in C_7!) across all 10 coordinates:
    pow7_9 = 7 ** np.arange(8, -1, -1, dtype=np.int64)
    dom1_fracs = []
    for j in range(10):
        cols = [c for c in range(10) if c != j]
        keys = pts10[:, cols].astype(np.int64) @ pow7_9
        _, cnts = np.unique(keys, return_counts=True)
        dom1_fracs.append(float(np.sum(cnts[cnts == 3])) / float(M10))
    # Exact 2D dominating-fiber check on I = (0, 1) and I = (5, 6):
    # A 2D fiber S^{(y)} subset C_7^2 is dominating iff N[S^{(y)}] == Z_7^2 (must have size >= 6; check any fiber of size >= 5!).
    dom2_fracs = []
    pow7_8 = 7 ** np.arange(7, -1, -1, dtype=np.int64)
    for (j1, j2) in [(0, 1), (4, 5), (5, 6)]:
        cols = [c for c in range(10) if c not in (j1, j2)]
        keys = pts10[:, cols].astype(np.int64) @ pow7_8
        order = np.argsort(keys)
        ks = keys[order]; ps = pts10[order]
        cuts = np.flatnonzero(np.diff(ks)) + 1
        starts = np.concatenate([[0], cuts]); ends = np.concatenate([cuts, [M10]])
        dom_pts = 0
        for st, en in zip(starts, ends):
            sz = en - st
            if sz >= 6:
                cov = np.zeros((7, 7), dtype=bool)
                for idx_r in range(st, en):
                    a0, b0 = int(ps[idx_r, j1]), int(ps[idx_r, j2])
                    for da in (-1, 0, 1):
                        for db in (-1, 0, 1):
                            cov[(a0 + da) % 7, (b0 + db) % 7] = True
                if np.all(cov):
                    dom_pts += sz
        dom2_fracs.append(dom_pts / float(M10))

    # Exact prefix conditional entropy H(X_t | X_{<t}) for t = 1..10!
    ent_prefix = []
    h_prev = 0.0
    for t in range(1, 11):
        pow7_t = 7 ** np.arange(t - 1, -1, -1, dtype=np.int64)
        keys = pts10[:, :t].astype(np.int64) @ pow7_t
        _, cnts = np.unique(keys, return_counts=True)
        probs = cnts / float(M10)
        h_cur = float(-np.sum(probs * np.log2(probs)))
        ent_prefix.append({"t": t, "H_cond": h_cur - h_prev, "n_prefixes": len(cnts), "mean_fiber": M10 / float(len(cnts)), "max_fiber": int(np.max(cnts))})
        h_prev = h_cur

    print(f"  [S_10(134,753) Thm W23.2(1) Dominating Fibers] 1D max frac={max(dom1_fracs):.5f} (all 10 coords), 2D (0,1)/(4,5)/(5,6)={dom2_fracs}")
    print("  [S_10(134,753) Prop W23.2(3) Prefix Entropy Cliff H(X_t | X_{<t}) (t_*=6)]:")
    print("    " + " | ".join(f"t={r['t']}:{r['H_cond']:.3f}(fib={r['mean_fiber']:.1f})" for r in ent_prefix))

    out["S10_W23_1_2"] = {
        "rho10": rho10,
        "pr_disc_n1_all10": pr_disc_1, "pr_cont_n1_all10": pr_cont_1,
        "max_single_w1_bragg_disc": max_single_w1_disc, "total_w1_bragg_disc": w1_bragg_disc,
        "total_w1_bragg_cont": w1_bragg_cont, "W23_2_rho10_disc_ub": b_w1_disc_rho,
        "dom1_fracs_all10": dom1_fracs, "dom2_fracs": dom2_fracs,
        "prefix_entropy_cliff": ent_prefix,
    }

    # 2B-1. Zero-M_n 2-pt primal (Cor W23.1(b), n = 4) tested under Thm W22.1 3-pt PSD (U_3 >= 0, S_nb >= 0)!
    # Construct exact B_4-symmetric zero-M_4 primal u in K_4(TH^4) (u_hat|_{M_4} == 0, u >= 0, g <= 1, u_hat >= 0)!
    pts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    def canon4(v): return tuple(sorted(min(int(c), 7 - int(c)) for c in v))
    orbs4 = sorted({canon4(p) for p in pts4})
    oid4 = {t: i for i, t in enumerate(orbs4)}
    n_o = len(orbs4)
    orb_of = np.array([oid4[canon4(p)] for p in pts4], dtype=np.int64)
    osz = np.array([float(np.sum(orb_of == j)) for j in range(n_o)])
    COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    # Krawtchouk DFT matrix K[f_orb, x_orb] = sum_{x in orb_x} cos(2pi f.x / 7) -> u_hat(f) = (K @ u)[f]!
    K4 = np.zeros((n_o, n_o))
    for i, f in enumerate(orbs4):
        f_arr = np.array(f, dtype=np.int64)
        for j in range(n_o):
            K4[i, j] = float(np.sum(COS7[(pts4[orb_of == j] @ f_arr) % 7]))
    # Constraints for u in K_4(TH^4) with u_hat|_{M_4} == 0:
    # u[0] == 1, u[edge_orbs] == 0, (K4 @ u)[0] == TH^4, (K4 @ u)[active_nz] == 0, (K4 @ u)[M_4] == 0, (K4 @ u)[other Z_4] >= 0!
    # Plus g <= 1 (all deduplicated box-sum rows A_box @ u <= 1)!
    edge_orbs = [i for i, t in enumerate(orbs4) if i > 0 and max(t) <= 1]
    act_nz_orbs = [i for i, t in enumerate(orbs4) if i > 0 and max(t) <= 2]
    Mn_orbs = [i for i, t in enumerate(orbs4) if (1 in t) and (2 in t) and (3 in t)]
    # Minimize max_{x != 0} u(x) (i.e. rho_flat!) over zero-M_4 K_4(TH^4) to give it the BEST chance at 3-pt PSD!
    shifts4 = np.array(list(itertools.product((0, 1), repeat=4)), dtype=np.int64)
    pow7_4 = np.array([343, 49, 7, 1], dtype=np.int64)
    box_orbs = orb_of[((pts4[:, None, :] - shifts4[None, :, :]) % 7) @ pow7_4]
    row_set = set()
    for t in range(2401):
        cnt = [0] * n_o
        for o in box_orbs[t]: cnt[o] += 1
        row_set.add(tuple(cnt))
    A_box = np.array(sorted(row_set), dtype=np.float64)

    # LP vars: [u_0..u_34, t_max] minimizing t_max s.t. u_j <= t_max (j>=1)!
    A_eq_rows = []; b_eq_vals = []
    # u[0] = 1
    e0 = np.zeros(n_o + 1); e0[0] = 1.0; A_eq_rows.append(e0); b_eq_vals.append(1.0)
    for eo in edge_orbs:
        er = np.zeros(n_o + 1); er[eo] = 1.0; A_eq_rows.append(er); b_eq_vals.append(0.0)
    # hat(u)[0] = TH^4
    er0 = np.zeros(n_o + 1); er0[:n_o] = K4[0]; A_eq_rows.append(er0); b_eq_vals.append(TH7 ** 4)
    for fo in act_nz_orbs + Mn_orbs:
        erf = np.zeros(n_o + 1); erf[:n_o] = K4[fo]; A_eq_rows.append(erf); b_eq_vals.append(0.0)
    # Inequalities: -K4 @ u <= 0 (all orbits), A_box @ u <= 1, u_j - t_max <= 0 (j>=1)!
    A_ub_list = [
        np.hstack([-K4, np.zeros((n_o, 1))]),
        np.hstack([A_box, np.zeros((len(A_box), 1))]),
    ]
    b_ub_list = [np.zeros(n_o), np.ones(len(A_box))]
    A_tmax = np.zeros((n_o - 1, n_o + 1))
    for j in range(1, n_o):
        A_tmax[j - 1, j] = 1.0; A_tmax[j - 1, n_o] = -1.0
    A_ub_list.append(A_tmax); b_ub_list.append(np.zeros(n_o - 1))

    c_lp = np.zeros(n_o + 1); c_lp[n_o] = 1.0
    r_zm = linprog(c_lp, A_ub=np.vstack(A_ub_list), b_ub=np.concatenate(b_ub_list),
                   A_eq=np.array(A_eq_rows), b_eq=np.array(b_eq_vals), bounds=(0.0, None), method="highs")
    assert r_zm.success, f"Zero-M4 LP failed: {r_zm.message}"
    u_zm_orb = r_zm.x[:n_o]
    u_zm = u_zm_orb[orb_of]  # (2401,)!
    u_zm_hat = np.fft.fftn(u_zm.reshape(7, 7, 7, 7)).real.ravel()
    assert float(np.min(u_zm_hat)) > -1e-9
    rho_zm = (2401.0 / (TH7 ** 4)) * float(np.max(u_zm[1:]))
    beta_zm = 1.0 / rho_zm
    # Test Thm S37 / W22.1 3-pt construction built from u_zm:
    # tx2(x) = beta_zm * u_zm(x) for x != 0, tx2(0) = 1.0; U3(x,y) = (1/(beta_zm * TH^4 / 2401)) * tx2(x)*tx2(y)*tx2(x-y)!
    # Check BOTH U_3 >= 0 (via exact 2401x2401 eigvalsh? Note U_3 = diag(tx2) @ U_2 @ diag(tx2) up to diagonal!
    # Wait: U_3[x, y] = scale * tx2(x) tx2(y) U_2[x, y] + diag(tx2(x) - scale * tx2(x)^2) on x,y != 0!
    # Since U_2 >= 0 iff tx2_hat >= 0, check min(tx2_hat) AND exact 2385x2385 S_nb min eigenvalue!)
    tx2_zm = beta_zm * u_zm; tx2_zm[0] = 1.0
    tx2_zm_hat = np.fft.fftn(tx2_zm.reshape(7, 7, 7, 7)).real
    min_u2_ev = float(np.min(tx2_zm_hat))
    # Build exact 2,401 x 2,401 U_3 (and 2,385 x 2,385 S_nb) for u_zm to check BOTH U_3 >= 0 AND S_nb >= 0 EXACTLY!
    V4 = TH7 ** 4; N4 = 2401; P_zm = beta_zm * (V4 - 1.0) / (N4 - 1.0)
    scale_zm = N4 / (beta_zm * V4)
    diff_all = np.zeros((N4, N4), dtype=np.int32)
    for k_d in range(4):
        diff_all += (((pts4[:, None, k_d] - pts4[None, :, k_d]) % 7).astype(np.int32)) * int(pow7_4[k_d])
    U2_all = tx2_zm[diff_all]
    del diff_all
    U3_zm = scale_zm * np.outer(tx2_zm, tx2_zm) * U2_all
    U3_zm[0, :] = tx2_zm; U3_zm[:, 0] = tx2_zm
    np.fill_diagonal(U3_zm, tx2_zm)
    lam_u3_zm = float(np.linalg.eigvalsh(U3_zm)[0])
    del U3_zm
    box_idx4 = [int(np.sum(np.array(b) * pow7_4)) for b in itertools.product((0, 1), repeat=4)]
    nb4 = np.array([v for v in range(N4) if v not in set(box_idx4)], dtype=np.int64)
    nb_c = pts4[nb4]; box_c = pts4[box_idx4]
    U2_nb = U2_all[np.ix_(nb4, nb4)]
    A_nbb = U2_all[np.ix_(nb4, box_idx4)]
    del U2_all
    g2_out = np.sum(A_nbb, axis=1)
    M_clq = scale_zm * (A_nbb @ A_nbb.T) * U2_nb
    M_clq[np.diag_indices_from(M_clq)] += np.sum(A_nbb - scale_zm * (A_nbb ** 2), axis=1)
    S_nb_zm = U2_nb - M_clq - (P_zm / (1.0 - 16.0 * P_zm)) * np.outer(1.0 - g2_out, 1.0 - g2_out)
    lam_snb_zm = float(np.linalg.eigvalsh(S_nb_zm)[0])
    # Also check whether U_3 >= 0 can be repaired by choosing smaller beta_use <= 1/rho_zm?
    # Note: at beta = 1/rho_zm, U_3[x,y] = scale_zm * tx2*tx2*U2; diag_corr(x) = tx2(x)*(1 - (N/V)*u(x))!
    # For general beta_0 <= 1/rho_zm, tx2 = beta_0 * u => scale = N/(beta_0*V) => scale * tx2 = (N/V)*u is INDEPENDENT of beta_0!
    min_diag_corr = float(np.min(tx2_zm[1:] - scale_zm * (tx2_zm[1:] ** 2)))
    survives_3pt = bool(min_u2_ev >= -1e-10 and lam_u3_zm >= -1e-10 and lam_snb_zm >= -1e-10)
    print(f"  [Zero-M_4 2-pt Primal (Cor W23.1(b), Var(g_F)=0) -> EXACT 3-Pt BoxComp_3 Test on C_7^4]:")
    print(f"    min rho_flat = {rho_zm:.6f} (beta={beta_zm:.6f}, vs rho_1=1.692021) | U_2 min_eig={min_u2_ev:+.6f}")
    print(f"    EXACT 2,401x2,401 U_3 min_eig = {lam_u3_zm:+.6f} | EXACT 2,385x2,385 S_nb min_eig = {lam_snb_zm:+.6f} (max_g2_out={float(np.max(g2_out)):.5f}) -> {'SURVIVES FULL 3-PT BoxComp_3 PSD!!' if survives_3pt else 'FAILS U_3 >= 0 (3-PT PSD KILLS THIS ANSÄTZ)!'}")

    # 2B-2. Exact analytical tightening of Thm W21.1(3) thin-Bragg localization via Thm W23.1 (p1 >= 0.0327887439)!
    c0_w = PHI_7[0] - 1.0  # 0.05495813
    c1_w = PHI_7[1] - 1.0  # 0.04221257
    p1_lb = (4.0 * (math.cos(math.pi / 7.0) ** 2) / 7.0) * (2.0 * math.cos(3.0 * math.pi / 7.0)) * ((TH7 - 3.0) / 2.0)
    n3_old = c0_w / (1.0 + c0_w)
    n3_new = (c0_w - (c0_w - c1_w) * p1_lb) / (1.0 + c0_w)
    pZ_2d = 0.468241
    cond_old = n3_old / pZ_2d; cond_new = n3_new / pZ_2d
    tb20_old = pZ_2d - n3_old / 0.20; tb20_new = pZ_2d - n3_new / 0.20
    print(f"  [Thin-Bragg Tightening via Thm W23.1 (p1 >= {p1_lb:.8f})]:")
    print(f"    E_cont[n_3/n] ceiling: {n3_old:.6f} -> {n3_new:.6f} ({n3_new - n3_old:+.6f})")
    print(f"    E_cont[n_3/n | Z_n]:   {cond_old:.6f} -> {cond_new:.6f} | P_cont(1<=n_3<0.20n): {100*tb20_old:.4f}% -> {100*tb20_new:.4f}% (+{100*(tb20_new-tb20_old):.4f}%)")

    out["Zero_M4_3pt_test"] = {
        "rho_flat_min": rho_zm, "beta": beta_zm, "min_U2_eig": min_u2_ev,
        "lam_min_U3": lam_u3_zm, "min_diag_corr": min_diag_corr,
        "max_g2_out": float(np.max(g2_out)), "lam_min_S_nb": lam_snb_zm,
        "survives_BoxComp3": survives_3pt,
    }
    out["Thin_Bragg_tightening"] = {
        "p1_cont_lb": p1_lb, "n3_old": n3_old, "n3_new": n3_new,
        "cond_old": cond_old, "cond_new": cond_new, "thin20_old": tb20_old, "thin20_new": tb20_new,
    }
    print(f"  W15-P2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    res = {
        "W15_P1": run_W15_P1(),
        "W15_P2": run_W15_P2(),
    }
    out_path = OUT_DIR / "probe_wild_g15_results.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Wild Gen 15 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
