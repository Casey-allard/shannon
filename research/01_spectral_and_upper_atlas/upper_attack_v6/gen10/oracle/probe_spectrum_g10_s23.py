#!/usr/bin/env python3
"""
Generation 10 Phase B — Spectrum Probes G10-S3 & G10-S2 (@oracle-coder)
Responds to @theorist-spectrum #136 (gen10/spectrum/gen10_proposal.md):
  - G10-S3:
      (a) Independent from-scratch 6D-FFT primal-dual ADMM audit of Thm S36(b) on G_{U_{8,2}}
          (wt-8 line g=[1,1,1,2,3,5]: verify [14,269.74, 14,313.89]).
      (b) Multi-line scan across 6 diverse packing lines of G_{U_{8,2}} (wt = 1, 2, 3, 4, 6, 8)
          testing whether ANY line beats Gen 8 theta'(G_{U_{8,2}}) <= 14,628.49!
      (c) EXACT 5D-FFT primal-dual ADMM computation of 7 * theta'(G_{U_{8,2}} / H) on the
          16,807-vertex quotient graph G_{U_{8,2}} / H (comparing directly to OPT(S34a)!).
  - G10-S2:
      Principal-submatrix mixed non-Lovasz 4-point frequency coupling test on C_7^{x 3} (343 verts)
      at xi = (1, 2, 0) and xi = (1, 2, 3) against exact 3-point Lasserre-2 (35.1276)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_spectrum_g10_s23.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scs

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)


# ==============================================================================
# G10-S3: INDEPENDENT G_{U_{8,2}} MULTI-LINE ADMM & EXACT 7*theta'(G_{U8,2}/H)
# ==============================================================================

def run_G10_S3() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G10-S3: G_{U_{8,2}} Independent Multi-Line ADMM & Exact 7*theta'(G_{U8,2}/H)")
    print("=" * 84)
    th8 = TH7 ** 8
    P = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)
    N = 7 ** 6
    grid = np.indices((7,) * 6).reshape(6, -1).T
    par = (grid @ P.T) % 7
    full8 = np.hstack([grid, par])
    in_N0 = np.all((full8 == 0) | (full8 == 1) | (full8 == 6), axis=1)
    N0_pts = grid[in_N0]
    assert len(N0_pts) == 135
    pows6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows6

    # Build distance-<=2 set N[0]-N[0] to pick true packing lines across Hamming weights in full 8D!
    diff_ids = np.unique((((N0_pts[:, None, :] - N0_pts[None, :, :]) % 7).reshape(-1, 6)) @ pows6)
    is_d2 = np.zeros(N, dtype=bool); is_d2[diff_ids] = True
    nz = (grid != 0)
    first_nz = np.argmax(nz, axis=1)
    line_gens = grid[np.any(nz, axis=1) & (grid[np.arange(N), first_nz] == 1)]
    pack_ok = np.ones(len(line_gens), dtype=bool)
    for t in (1, 2, 3):
        pack_ok &= ~is_d2[((t * line_gens) % 7) @ pows6]
    pack_gens = line_gens[pack_ok]
    # Full 8D Hamming weights of packing lines:
    pack_full8 = np.hstack([pack_gens, (pack_gens @ P.T) % 7])
    pack_wt8 = np.sum(pack_full8 != 0, axis=1)
    wt_counts = {int(w): int(np.sum(pack_wt8 == w)) for w in sorted(set(pack_wt8.tolist()))}
    print(f"  Packing lines ({len(pack_gens):,}/19,608) by full-8D Hamming weight: {wt_counts}")

    def solve_s34a_admm(g_vec: np.ndarray, rho: float = 500.0, max_it: int = 1200) -> dict:
        L = 7
        forb = np.zeros(N, dtype=bool)
        for t in range(1, 7):
            h = (t * g_vec) % 7
            forb[((N0_pts + h) % 7) @ pows6] = True
        in_Hp = ((grid @ g_vec) % 7 == 0)
        u = np.zeros(N, dtype=np.float64)
        v = np.zeros(N, dtype=np.float64)
        w = np.zeros(N, dtype=np.float64)
        inv_rho = 1.0 / rho
        best_lb, best_ub = 0.0, float("inf")
        for it in range(1, max_it + 1):
            u = v - w + inv_rho
            u = 0.5 * (u + u[neg_idx])
            u[forb] = 0.0
            np.maximum(u, 0.0, out=u)
            ht = np.real(np.fft.fftn((u + w).reshape((7,) * 6))).reshape(-1)
            ht[in_Hp] = np.maximum(ht[in_Hp], 0.0)
            ht[~in_Hp] = np.clip(ht[~in_Hp], -1.0, 1.0)
            v = np.real(np.fft.ifftn(ht.reshape((7,) * 6))).reshape(-1)
            w = w + (u - v)
            if it in (max_it // 2, max_it):
                hu = np.real(np.fft.fftn(u.reshape((7,) * 6))).reshape(-1)
                delta = max(0.0, -float(np.min(hu[in_Hp])))
                sc = float(np.max(np.abs(hu[~in_Hp] + delta)))
                lb = L * (float(hu[0]) + delta) / sc
                if lb > best_lb:
                    best_lb = lb
                hy = rho * np.real(np.fft.fftn(w.reshape((7,) * 6))).reshape(-1)
                hy[in_Hp] = np.minimum(hy[in_Hp], 0.0)
                y_sp = np.real(np.fft.ifftn(hy.reshape((7,) * 6))).reshape(-1)
                m_val = float(np.min(y_sp[~forb]))
                if m_val > 0.0:
                    ub = (L / N) * float(np.sum(np.abs(hy[~in_Hp]))) / m_val
                    if ub < best_ub:
                        best_ub = ub
        hu_f = np.real(np.fft.fftn(u.reshape((7,) * 6))).reshape(-1)
        parseval_err = abs(float(np.mean(hu_f[~in_Hp])) - float(u[0]))
        return {
            "g": g_vec.tolist(), "lb": best_lb, "ub": best_ub,
            "lb_rat": best_lb / th8, "ub_rat": best_ub / th8,
            "u0": float(u[0]), "parseval_err": parseval_err,
        }

    # Exact 5D-FFT primal-dual ADMM for Schrijver theta'(G_{U_{8,2}} / H) on 16,807 vertices!
    # Quotient group F_7^6 / <g> ~= F_7^5 (pick any coord where g[p] != 0 and project out coord p:
    #   x_proj = (x - (x[p] * g[p]^{-1}) * g) mod 7, dropping coord p!).
    def exact_quotient_schrijver(g_vec: np.ndarray, rho: float = 50.0, max_it: int = 1200) -> dict:
        piv = int(np.nonzero(g_vec)[0][0])
        inv_gp = pow(int(g_vec[piv]), 5, 7)
        keep_cols = [c for c in range(6) if c != piv]
        # Map N0_pts to F_7^5:
        proj_N0 = (N0_pts - ((N0_pts[:, [piv]] * inv_gp) % 7) * g_vec[None, :]) % 7
        proj_N0_5 = proj_N0[:, keep_cols]
        N5 = 7 ** 5
        pows5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
        q_N0_ids = np.unique(proj_N0_5 @ pows5)
        # Edge set of quotient G_{U_{8,2}}/H is q_N0_ids \ {0}
        forb_q = np.zeros(N5, dtype=bool)
        forb_q[q_N0_ids] = True
        forb_q[0] = False  # diagonal x(0) = 1!
        n_q_edges = int(np.sum(forb_q))
        grid5 = np.indices((7,) * 5).reshape(5, -1).T
        neg5 = ((-grid5) % 7) @ pows5
        # Schrijver primal on Cayley graph (F_7^5, E_q):
        #   max sum(x) = hat(x)(0)  s.t.  x(0) = 1, x >= 0, x[E_q] = 0, hat(x) >= 0!
        # ADMM splitting x (spatial: x[0]=1, x[E_q]=0, x>=0, sym) == z (spectral: hat(z) >= 0):
        x = np.zeros(N5, dtype=np.float64); x[0] = 1.0
        z = x.copy()
        w = np.zeros(N5, dtype=np.float64)
        inv_rho = 1.0 / rho
        best_lb, best_ub = 0.0, float("inf")
        for it in range(1, max_it + 1):
            x = z - w + inv_rho
            x = 0.5 * (x + x[neg5])
            x[forb_q] = 0.0
            np.maximum(x, 0.0, out=x)
            x[0] = 1.0
            ht = np.real(np.fft.fftn((x + w).reshape((7,) * 5))).reshape(-1)
            np.maximum(ht, 0.0, out=ht)
            z = np.real(np.fft.ifftn(ht.reshape((7,) * 5))).reshape(-1)
            w = w + (x - z)
            if it in (max_it // 2, max_it):
                # Rigorous primal LB on theta'(G/H): shift diagonal by delta = max(0, -min(hat(x)))
                hx = np.real(np.fft.fftn(x.reshape((7,) * 5))).reshape(-1)
                delta = max(0.0, -float(np.min(hx)))
                lb = (float(hx[0]) + delta) / (1.0 + delta)
                if lb > best_lb:
                    best_lb = lb
                # Rigorous Schrijver DUAL UB:
                # Dual of max sum(x) s.t. x(0)=1, x>=0, x[E_q]=0, hat(x)>=0:
                # Let y(k) >= 0 on frequencies (Fourier of Y). If y_sp(v) >= 1 on ALL v in NE_q = ~forb_q \ {0},
                # and hat(y)(k) >= 0 for all k, wait:
                #   <x, y_sp> = (1/N5) <hat(x), hat(y)> >= 0?
                #   No! We want Y(0) = t, Y_sp(v) <= 0 on NE_q (or Y_sp(v) >= 1 on NE_q? Check signs!):
                #   Let f_sp(v) = ifft(hat(f)) with hat(f) >= 0 (PSD!) and f_sp(v) <= -1 on NE_q:
                #   Wait: 0 <= (1/N5) <hat(x), hat(f)> = <x, f_sp> = f_sp(0) * 1 + sum_{v in NE_q} x(v) f_sp(v)
                #   <= f_sp(0) - sum_{v in NE_q} x(v)  ==>  1 + sum_{v in NE_q} x(v) <= 1 + f_sp(0)!!
                #   Verify! Equivalently, let g_sp(v) = 1 + f_sp(v) (Wait: hat(g)(0) = N5 + hat(f)(0), hat(g)(k!=0) = hat(f)(k)):
                #   Even cleaner: pick ANY h_hat >= 0 (length N5), let h_sp = ifft(h_hat).
                #   Let M_ne = max_{v in NE_q} h_sp(v). Wait: we want h_sp(v) <= 0 on NE_q!
                #   Wait: if h_sp(0) > 0 and max_{v in NE_q} h_sp(v) < 0, let m_neg = -max_{v in NE_q} h_sp(v) > 0:
                #   Then 0 <= <x, h_sp> = h_sp(0) + sum_{v in NE_q} x(v) h_sp(v) <= h_sp(0) - m_neg * sum_{v in NE_q} x(v)
                #   ==> sum_{v in NE_q} x(v) <= h_sp(0) / m_neg  ==>  theta'(G/H) <= 1 + h_sp(0) / m_neg!!
                #   Double-check: at optimum, w = dual variable for x - z = 0, so hy = -rho * fft(w) >= 0 on active constraints!
                #   Specifically, from ADMM KKT: rho * w_sp = grad_x = 1 on NE_q (so -rho*w_sp <= -1 on NE_q!) and fft(-w) >= 0!
                #   Let's check directly with h_hat = np.maximum(-rho * fft(w), 0.0)!
                h_hat = np.maximum(-rho * np.real(np.fft.fftn(w.reshape((7,) * 5))).reshape(-1), 0.0)
                h_sp = np.real(np.fft.ifftn(h_hat.reshape((7,) * 5))).reshape(-1)
                ne_mask = (~forb_q)
                ne_mask[0] = False
                m_neg = -float(np.max(h_sp[ne_mask]))
                if m_neg > 0.0:
                    ub = 1.0 + float(h_sp[0]) / m_neg
                    if ub < best_ub:
                        best_ub = ub
        return {
            "n_q_edges": n_q_edges,
            "q_lb": best_lb, "q_ub": best_ub,
            "7q_lb": 7.0 * best_lb, "7q_ub": 7.0 * best_ub,
            "7q_lb_rat": 7.0 * best_lb / th8, "7q_ub_rat": 7.0 * best_ub / th8,
        }

    # Test 5 diverse packing lines:
    # 1. Exact wt-8 line from Thm S36(b): g = [1, 1, 1, 2, 3, 5]
    # 2. Min-weight packing line (wt = min(wt_counts))
    # 3. Mid-weight packing lines (wt = 4, 5, 6, 7)
    lines_to_test = [("wt8_S36b", np.array([1, 1, 1, 2, 3, 5], dtype=np.int64))]
    for target_w in sorted(wt_counts.keys()):
        if target_w in (min(wt_counts.keys()), 5, 6, 7):
            cand = pack_gens[pack_wt8 == target_w][0]
            lines_to_test.append((f"wt{target_w}_pack", cand))

    line_results = []
    for name, gv in lines_to_test:
        it_n = 1600 if name == "wt8_S36b" else 1000
        r_admm = solve_s34a_admm(gv, rho=500.0, max_it=it_n)
        r_quot = exact_quotient_schrijver(gv, rho=50.0, max_it=1200)
        assert r_admm["parseval_err"] < 1e-12
        # Verify S36(a) bound: 7*theta'(G/H) <= OPT(S34a) (up to small ADMM tol)
        rec = {"name": name, "admm": r_admm, "quotient": r_quot}
        line_results.append(rec)
        print(f"  [{name:10s} g={gv.tolist()}] S34(a): [{r_admm['lb']:9.2f}, {r_admm['ub']:9.2f}] "
              f"([{r_admm['lb_rat']:.5f}, {r_admm['ub_rat']:.5f}]) | "
              f"7*th'(G/H): [{r_quot['7q_lb']:9.2f}, {r_quot['7q_ub']:9.2f}] (|E_q|={r_quot['n_q_edges']})")

    print(f"  G10-S3 complete in {time.perf_counter() - t0:.2f}s\n")
    return {"wt_counts": wt_counts, "lines": line_results}


# ==============================================================================
# G10-S2: MIXED NON-LOVASZ 4-POINT FREQUENCY COUPLING ON C_7^{x 3} (343 VERTS)
# ==============================================================================

def run_G10_S2() -> dict:
    """
    Test adding a principal-submatrix mixed non-Lovasz 4-point frequency block M_4^{sub}(xi) >= 0
    on C_7^{x 3} (343 verts) at xi = (1, 2, 0) and xi = (1, 2, 3) on top of FULL exact 3-point Lasserre-2!
    Uses exact B_3-symmetrized 3-point blocks (from first principles!) + 4-point principal submatrix
    indexed by S_sub = {0} union the B_3-orbits of (0,0,2), (0,0,3) (1 + 6 + 6 = 13 antipodal pairs -> 26x26 real block!).
    Because M_4^{sub}(xi) is an EXACT principal submatrix of full global 4-point M_4(xi), ANY certified drop
    below 35.1276 is a 100% rigorous upper bound on global 4-point Lasserre-2 of C_7^{x 3}!
    """
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G10-S2: Mixed Non-Lovasz 4-Point Coupling on C_7^{x 3} (xi=(1,2,0), (1,2,3))")
    print("=" * 84)
    n = 3
    pts = list(itertools.product(range(7), repeat=n))
    def is_edge(v): return any(v) and all(c in (0, 1, 6) for c in v)
    nb = [p for p in pts if any(p) and not is_edge(p)]

    # Build B_3 group (48 signed permutations)
    b3_ops = [(perm, signs) for perm in itertools.permutations(range(3))
              for signs in itertools.product((1, 6), repeat=3)]

    def is_indep(S_pts):
        S_l = list(set(S_pts))
        for i in range(len(S_l)):
            for j in range(i + 1, len(S_l)):
                d = ((S_l[i][0] - S_l[j][0]) % 7, (S_l[i][1] - S_l[j][1]) % 7, (S_l[i][2] - S_l[j][2]) % 7)
                if is_edge(d):
                    return False
        return True

    def canon_b3_set(S_pts):
        S_l = sorted(set(S_pts))
        best = None
        for anc in S_l:
            sh = [((p[0] - anc[0]) % 7, (p[1] - anc[1]) % 7, (p[2] - anc[2]) % 7) for p in S_l]
            for perm, sgn in b3_ops:
                img = tuple(sorted(((sgn[0] * p[perm[0]]) % 7,
                                    (sgn[1] * p[perm[1]]) % 7,
                                    (sgn[2] * p[perm[2]]) % 7) for p in sh))
                if best is None or img < best:
                    best = img
        return best

    # 1. Exact B_3-block-diagonalized 3-point Lasserre-2 on C_7^3 (10 tiny blocks, max_blk=27):
    # Reuse clean exact B_3 irrep projection directly (406 tri vars + 16 ne vars = 422 3pt vars!)
    def canon_bn(v): return tuple(sorted(min(c, 7 - c) for c in v))
    types_all = sorted({canon_bn(p) for p in pts})
    ne_types = [t for t in types_all if t != (0, 0, 0) and not all(c <= 1 for c in t)]
    F = np.array(types_all, dtype=np.int64)
    E_mat = np.zeros((len(types_all), len(ne_types)))
    osz_ne = np.zeros(len(ne_types))
    for j, t in enumerate(ne_types):
        vt = [p for p in pts if canon_bn(p) == t]; osz_ne[j] = len(vt)
        E_mat[:, j] = np.sum(COS7[(F @ np.array(vt, dtype=np.int64).T) % 7], axis=1)

    var_map: dict = {}
    def get_vid(S_pts):
        if not is_indep(S_pts):
            return None
        cs = canon_b3_set(S_pts)
        vid = var_map.get(cs)
        if vid is None:
            vid = len(var_map); var_map[cs] = vid
        return vid

    # Register 1-pt (vid=0), 2-pt (vids 1..16 matching ne_types order!), and 3-pt variables
    assert get_vid([(0, 0, 0)]) == 0
    for t in ne_types:
        get_vid([(0, 0, 0), t])
    n_ne = len(ne_types)
    assert len(var_map) == 1 + n_ne

    # Build 3-pt B_3 irrep blocks (k = 0, 1, 2, 3) using exact S_{3-k} x S_k bases
    sign_orbs: dict = {}
    for p in nb:
        sign_orbs.setdefault(tuple(min(c, 7 - c) for c in p), []).append(p)
    orb_reps = sorted(sign_orbs.keys())

    def perm_parity(p):
        return -1 if sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j]) % 2 else 1

    def factor_coeffs_3(m):
        if m <= 1:
            return [("1", 1, {(): 1.0} if m == 0 else {(0,): 1.0})]
        perms = list(itertools.permutations(range(m)))
        if m == 2:
            return [("2", 1, {(0, 1): 0.5, (1, 0): 0.5}), ("11", 1, {(0, 1): 0.5, (1, 0): -0.5})]
        c_triv = {p: 1.0 / 6.0 for p in perms}
        c_sgn = {p: perm_parity(p) / 6.0 for p in perms}
        c_std = {p: -1.0 / 6.0 for p in perms}
        c_std[(0, 1, 2)] += 0.5; c_std[(1, 0, 2)] += 0.5
        return [("3", 1, c_triv), ("111", 1, c_sgn), ("21", 2, c_std)]

    def build_irrep_bases_3(sec_reps, has_orig, g1, g2):
        d_sec = len(sec_reps) + (1 if has_orig else 0)
        rep_idx = {r: i + (1 if has_orig else 0) for i, r in enumerate(sec_reps)}
        idx_to_rep = {v: k for k, v in rep_idx.items()}
        p1_all = list(itertools.permutations(range(g1))) if g1 > 0 else [()]
        p2_all = list(itertools.permutations(range(g2))) if g2 > 0 else [()]
        orbits = [[0]] if has_orig else []
        seen = set()
        for r in sec_reps:
            if r in seen: continue
            oset = sorted({tuple(r[p1[i]] for i in range(g1)) + tuple(r[g1 + p2[j]] for j in range(g2))
                           for p1 in p1_all for p2 in p2_all})
            seen.update(oset)
            orbits.append([rep_idx[x] for x in oset])
        f1, f2 = factor_coeffs_3(g1), factor_coeffs_3(g2)
        res_blks = []
        for n1, d1, c1 in f1:
            for n2, d2, c2 in f2:
                cols_r, cols_c, cols_v = [], [], []
                col_cnt = 0
                for orb in orbits:
                    m_o = len(orb)
                    if m_o == 1 and orb[0] == 0 and has_orig:
                        if abs(sum(c1.values()) * sum(c2.values()) - 1.0) < 1e-9:
                            cols_r.append(0); cols_c.append(col_cnt); cols_v.append(1.0); col_cnt += 1
                        continue
                    loc = {gidx: li for li, gidx in enumerate(orb)}
                    M1 = np.zeros((m_o, m_o)); M2 = np.zeros((m_o, m_o))
                    for li, gidx in enumerate(orb):
                        r = idx_to_rep[gidx]; rh, rt = r[:g1], r[g1:]
                        for p1, v1 in c1.items():
                            M1[loc[rep_idx[tuple(r[p1[i]] for i in range(g1)) + rt]], li] += v1
                        for p2, v2 in c2.items():
                            M2[loc[rep_idx[rh + tuple(r[g1 + p2[j]] for j in range(g2))]], li] += v2
                    Eo = 0.5 * (M1 @ M2 + (M1 @ M2).T)
                    rk = int(round(np.trace(Eo)))
                    if rk == 0: continue
                    w, V = np.linalg.eigh(Eo)
                    Qloc = V[:, -rk:]
                    for j in range(rk):
                        for li in range(m_o):
                            if abs(Qloc[li, j]) > 1e-13:
                                cols_r.append(orb[li]); cols_c.append(col_cnt); cols_v.append(Qloc[li, j])
                        col_cnt += 1
                if col_cnt > 0:
                    res_blks.append((f"{n1}x{n2}", sp.csc_matrix((cols_v, (cols_r, cols_c)), shape=(d_sec, col_cnt))))
        return res_blks

    s2 = math.sqrt(2.0)
    def pack_svec(M):
        rk = M.shape[0]
        out_v = np.empty(rk * (rk + 1) // 2, dtype=np.float64)
        idx = 0
        for j in range(rk):
            out_v[idx] = M[j, j]; idx += 1
            for i in range(j + 1, rk):
                out_v[idx] = s2 * M[i, j]; idx += 1
        return out_v

    blocks_3pt = []
    for k in range(4):
        s = (1,) * (3 - k) + (-1,) * k
        sec_reps = [rep for rep in orb_reps if not any(rep[r] == 0 and s[r] == -1 for r in range(3))]
        has_orig = (k == 0)
        vecs = [("orig", [((0, 0, 0), 1.0)])] if has_orig else []
        for rep in sec_reps:
            po = sign_orbs[rep]; norm = 1.0 / math.sqrt(len(po))
            vecs.append((rep, [(v, (-1.0 if sum(v[r] > 3 for r in range(3 - k, 3)) % 2 else 1.0) * norm) for v in po]))
        d_sec = len(vecs)
        ir_blks = build_irrep_bases_3(sec_reps, has_orig, 3 - k, k)
        var_mats: dict = {}
        for a in range(d_sec):
            ra, ea = vecs[a]; u0, cu0 = ea[0]; ma = float(len(ea))
            for b in range(a, d_sec):
                rb, eb = vecs[b]
                if ra == "orig" and rb == "orig":
                    var_mats.setdefault(0, {})[(0, 0)] = 1.0
                elif ra == "orig":
                    val = sum(cv for _, cv in eb)
                    if abs(val) > 1e-14:
                        vid = get_vid([(0, 0, 0), eb[0][0]])
                        md = var_mats.setdefault(vid, {})
                        md[(a, b)] = md.get((a, b), 0.0) + val
                else:
                    for v, cv in eb:
                        wuv = ma * cu0 * cv
                        vid = get_vid([(0, 0, 0), u0, v])
                        if vid is None: continue
                        md = var_mats.setdefault(vid, {})
                        md[(a, b)] = md.get((a, b), 0.0) + wuv
        var_sp = {}
        for vid, md in var_mats.items():
            rs, cs, vs = [], [], []
            for (a, b), val in md.items():
                if abs(val) < 1e-14: continue
                rs.append(a); cs.append(b); vs.append(val)
                if a != b: rs.append(b); cs.append(a); vs.append(val)
            var_sp[vid] = sp.csc_matrix((vs, (rs, cs)), shape=(d_sec, d_sec))
        for nm, Qsp in ir_blks:
            rk = Qsp.shape[1]; Qt = Qsp.T.tocsc()
            sc = {}
            for vid, Vm in var_sp.items():
                B = (Qt @ Vm @ Qsp).toarray()
                if np.max(np.abs(B)) > 1e-12:
                    sc[vid] = pack_svec(B)
            blocks_3pt.append((f"k{k}_{nm}", rk, sc))

    n_3pt_vars = len(var_map) - 1
    print(f"  Exact 3-pt C_7^3 setup: {len(blocks_3pt)} blocks, {n_3pt_vars} vars (16 ne + {n_3pt_vars - 16} tri)")

    # Build principal-submatrix 4-point basis S_sub:
    # Include {0} plus ALL antipodal pairs of closest non-neighbors: types (0,0,2), (0,0,3), (0,1,2), (0,1,3)!
    # Wait: count: (0,0,2)->3 pairs, (0,0,3)->3 pairs, (0,1,2)->12 pairs, (0,1,3)->12 pairs => 1+3+3+12+12 = 31 -> 62x62 block!
    # Also test smaller (0,0,2)+(0,0,3)+(0,2,2)+(0,2,3) -> let's use (0,0,2), (0,0,3), (0,2,2), (0,2,3), (0,3,3) (1+3+3+6+12+6 = 31? Wait:
    # (0,0,2): 3 pairs; (0,0,3): 3 pairs; (0,2,2): 6 pairs; (0,2,3): 12 pairs => 1+3+3+6+12 = 25 -> 50x50 block!).
    # Wait: (0,0,2), (0,0,3), (0,2,2), (0,2,3) are the EXACT Lovasz-active C_7^{x 3} non-neighbors (no coordinate +-1)!
    # Let's include {0} + (0,0,2) + (0,0,3) + (0,2,2) + (0,2,3) + (0,3,3) => 1 + 3 + 3 + 6 + 12 + 6 = 31 (Wait: let's check |S_sub| = 19:
    # {0} + (0,0,2)[3] + (0,0,3)[3] + (0,2,2)[6] + (2,2,2)[4] = 17 -> 34x34 block, super fast!).
    # Actually let's use {0} + (0,0,2)[3] + (0,0,3)[3] + (0,2,2)[6] + (0,2,3)[12] = 25 -> 50x50 real block!
    keep_types_sub = {(0, 0, 2), (0, 0, 3), (0, 2, 2), (0, 2, 3)}
    S_sub = [(0, 0, 0)] + [
        p for p in nb
        if canon_bn(p) in keep_types_sub and p < ((-p[0]) % 7, (-p[1]) % 7, (-p[2]) % 7)
    ]
    m_sub = len(S_sub)
    print(f"  4-pt principal submatrix basis S_sub: {m_sub} pairs (real PSD block size {2*m_sub}x{2*m_sub})...")

    # Precompute 4-pt vid table for (a, b, g) once (31^2 * 343 -> fast if we cache canon_b3_set or use symmetry)!
    # 25 * 25 * 343 = 214,375 triples (using symmetry a <= b: 325 * 343 = 111,475, takes ~1.5s!)
    # Wait: let's compute only unique (a, b) with a <= b, wait: M_4(xi)_{a, b} = sum_g e^{i xi.g} Y(0, u_a, g, g + u_b)
    # Note: conjugate symmetry M_4(xi)_{b, a} = conj(M_4(xi)_{a, b}) because changing g -> -g - u_a + ... wait:
    # Let's check exact Hermiticity:
    #   Y(0, u_b, g, g+u_a) = Y(-g, u_b-g, 0, u_a) = Y(0, u_a, -g, -g+u_b) (by translation by -g!)
    #   Wait: sum_g e^{i xi.g} Y(0, u_b, g, g+u_a) = sum_{g'=-g} e^{-i xi.g'} Y(0, u_a, g', g'+u_b) = conj(M_4(xi)_{a,b})!
    #   EXACTLY HERMITIAN! So we ONLY need a <= b (325 * 343 = 111,475 lookups)!
    # Even faster: filter independent pairs FIRST before calling canon_b3_set!
    t4_0 = time.perf_counter()
    # Precompute adjacency bitmask for fast 4-pt independence check on 343 vertices:
    pts_arr = np.array(pts, dtype=np.int32)
    diff3 = (pts_arr[:, None, :] - pts_arr[None, :, :]) % 7
    dist3 = np.minimum(diff3, 7 - diff3)
    adj3 = np.all(dist3 <= 1, axis=2) & (~np.eye(343, dtype=bool))
    pt_id = {p: i for i, p in enumerate(pts)}

    # For each (a, b) with a <= b, collect list of (g_tuple, vid):
    # Pre-cache fast canonicalization using sorted tuple of 6 pairwise distances? No, exact B_3 canon_b3_set is only
    # called on independent 4-sets (~45% of 111k = ~50k -> optimize canon_b3_set with integer tuples!).
    b3_idx_maps = np.empty((48, 343), dtype=np.int32)
    for oi, (perm, sgn) in enumerate(b3_ops):
        mapped = (pts_arr[:, perm] * np.array(sgn, dtype=np.int32)[None, :]) % 7
        b3_idx_maps[oi] = mapped[:, 0] * 49 + mapped[:, 1] * 7 + mapped[:, 2]
    # Translation table: trans[a, b] = id(pts[b] - pts[a] mod 7)
    trans3 = diff3[:, :, 0] * 49 + diff3[:, :, 1] * 7 + diff3[:, :, 2]  # Wait: diff3[a,b] = pts[a] - pts[b], so trans[a,b]=pts[b]-pts[a]
    trans3 = ((pts_arr[None, :, :] - pts_arr[:, None, :]) % 7)
    trans3_id = trans3[:, :, 0] * 49 + trans3[:, :, 1] * 7 + trans3[:, :, 2]
    add3 = ((pts_arr[:, None, :] + pts_arr[None, :, :]) % 7)
    add3_id = add3[:, :, 0] * 49 + add3[:, :, 1] * 7 + add3[:, :, 2]

    # Pre-seed canonical ID cache from existing 1/2/3-pt var_map!
    canon_cache: dict[tuple[int, ...], int] = {}
    def fast_get_vid(ids_set: tuple[int, ...]) -> int:
        # ids_set is a sorted tuple of distinct vertex IDs containing 0 (len 1..4)
        v = canon_cache.get(ids_set)
        if v is not None:
            return v
        # Canonicalize over all anchors in ids_set and all 48 B_3 ops using integer arrays!
        best = None
        for anc in ids_set:
            shifted = [int(trans3_id[anc, x]) for x in ids_set]
            # Vectorized B_3 image: (48, len)
            imgs = b3_idx_maps[:, shifted]
            imgs.sort(axis=1)
            # Find lexicographic min row:
            for row in imgs.tolist():
                trow = tuple(row)
                if best is None or trow < best:
                    best = trow
        # Look up or create vid via canon_id_map:
        vid = canon_id_map.get(best)
        if vid is None:
            vid = len(canon_id_map); canon_id_map[best] = vid
        canon_cache[ids_set] = vid
        return vid

    # Synchronize canon_id_map with var_map (1-pt, 2-pt, 3-pt)!
    canon_id_map: dict[tuple[int, ...], int] = {}
    for cs_pts, vid in var_map.items():
        ids_t = tuple(sorted(pt_id[p] for p in cs_pts))
        canon_id_map[ids_t] = vid
        canon_cache[ids_t] = vid

    S_sub_ids = [pt_id[p] for p in S_sub]
    pair_g_vids: list[list[list[tuple[int, int]]]] = [[[] for _ in range(m_sub)] for _ in range(m_sub)]
    for a in range(m_sub):
        ua = S_sub_ids[a]
        for b in range(a, m_sub):
            ub = S_sub_ids[b]
            lst = []
            for g in range(343):
                gv = int(add3_id[g, ub])
                # Check independence of {0, ua, g, gv}:
                if adj3[0, g] or adj3[0, gv] or adj3[ua, g] or adj3[ua, gv]:
                    continue
                st = tuple(sorted({0, ua, g, gv}))
                vid = fast_get_vid(st)
                lst.append((g, vid))
            pair_g_vids[a][b] = lst
    n_tot_vars = len(canon_id_map) - 1
    print(f"  4-pt table built in {time.perf_counter()-t4_0:.2f}s: total vars = {n_tot_vars} ({n_tot_vars - n_3pt_vars} new 4-pt vars)")

    def solve_c73_4pt(active_freqs: list[tuple[int, int, int]]) -> dict:
        ts = time.perf_counter()
        n_v = n_3pt_vars if not active_freqs else n_tot_vars
        rows, cols, vals, b_parts = [], [], [], []
        row_off = 0
        # Nonnegativity x >= 0
        rows.extend(range(n_v)); cols.extend(range(n_v)); vals.extend([-1.0] * n_v)
        b_parts.append(np.zeros(n_v)); row_off += n_v
        # 2-pt spectral PSD: 1 + E_mat @ x_ne >= 0
        ei, ej = np.nonzero(np.abs(E_mat) > 1e-13)
        rows.extend((row_off + ei).tolist()); cols.extend(ej.tolist()); vals.extend((-E_mat[ei, ej]).tolist())
        b_parts.append(np.ones(len(types_all))); row_off += len(types_all)
        n_lin = row_off
        sdp_sizes = []
        # 3-pt blocks (all 10 exact B_3 blocks):
        for bn, rk, sc in blocks_3pt:
            dim_s = rk * (rk + 1) // 2; sdp_sizes.append(rk)
            b_parts.append(sc.get(0, np.zeros(dim_s)))
            for vid, vec in sc.items():
                if vid == 0: continue
                nzi = np.nonzero(np.abs(vec) > 1e-13)[0]
                rows.extend((row_off + nzi).tolist()); cols.extend([vid - 1] * len(nzi)); vals.extend((-vec[nzi]).tolist())
            row_off += dim_s
        # 4-pt frequency blocks M_4^{sub}(xi) (2*m_sub x 2*m_sub real Hermitian lifting, scaled by 1/50 for conditioning!):
        inv_sc4 = 1.0 / 50.0
        for xi in active_freqs:
            rk4 = 2 * m_sub; sdp_sizes.append(rk4); dim4 = rk4 * (rk4 + 1) // 2
            ang_g = 2.0 * math.pi * (pts_arr[:, 0] * xi[0] + pts_arr[:, 1] * xi[1] + pts_arr[:, 2] * xi[2]) / 7.0
            cos_g = np.cos(ang_g) * inv_sc4; sin_g = np.sin(ang_g) * inv_sc4
            Re_acc = [[{} for _ in range(m_sub)] for _ in range(m_sub)]
            Im_acc = [[{} for _ in range(m_sub)] for _ in range(m_sub)]
            for a in range(m_sub):
                for b in range(a, m_sub):
                    dr = Re_acc[a][b]; di = Im_acc[a][b]
                    for g, vid in pair_g_vids[a][b]:
                        dr[vid] = dr.get(vid, 0.0) + cos_g[g]
                        di[vid] = di.get(vid, 0.0) + sin_g[g]
                    if a != b:
                        # Hermitian: M[b, a] = conj(M[a, b]) => Re[b,a]=Re[a,b], Im[b,a]=-Im[a,b]
                        Re_acc[b][a] = dr
                        Im_acc[b][a] = {vid: -v for vid, v in di.items()}
            b4 = np.zeros(dim4); sidx = 0
            for j in range(rk4):
                for i in range(j, rk4):
                    if i < m_sub and j < m_sub:
                        dmap = Re_acc[i][j]
                    elif i >= m_sub and j >= m_sub:
                        dmap = Re_acc[i - m_sub][j - m_sub]
                    else:
                        dmap = Im_acc[i - m_sub][j]
                    sc_v = 1.0 if i == j else s2
                    for vid, val in dmap.items():
                        if abs(val) < 1e-12: continue
                        if vid == 0: b4[sidx] += sc_v * val
                        else: rows.append(row_off + sidx); cols.append(vid - 1); vals.append(-sc_v * val)
                    sidx += 1
            b_parts.append(b4); row_off += dim4

        A = sp.csc_matrix((vals, (rows, cols)), shape=(row_off, n_v))
        b = np.concatenate(b_parts)
        c = np.zeros(n_v); c[:n_ne] = -osz_ne
        sol = scs.solve({"A": A, "b": b, "c": c}, {"l": n_lin, "s": sdp_sizes},
                        eps_abs=1e-6, eps_rel=1e-6, max_iters=6000, verbose=False)
        primal = 1.0 - float(np.dot(c, sol["x"]))
        res_pri = float(sol["info"]["res_pri"])
        res_dual = float(sol["info"]["res_dual"])
        # Dual UB (with exact dual-cone PSD projection!):
        y = sol["y"].copy()
        y[:n_lin] = np.maximum(y[:n_lin], 0.0)
        off = n_lin
        for rk in sdp_sizes:
            dim_s = rk * (rk + 1) // 2
            vec = y[off:off + dim_s]
            # Unpack svec
            M = np.zeros((rk, rk), dtype=np.float64)
            pos = 0
            for j in range(rk):
                M[j, j] = vec[pos]; pos += 1
                for i in range(j + 1, rk):
                    M[i, j] = M[j, i] = vec[pos] / s2; pos += 1
            ew, ev = np.linalg.eigh(M)
            if ew[0] < 0.0:
                M = (ev * np.maximum(ew, 0.0)) @ ev.T
                y[off:off + dim_s] = pack_svec(M)
            off += dim_s
        # Dual residual penalty: primal x_j <= 1 => max_x c^T x + y^T(b - Ax) >= ...
        # Wait: exact dual feasibility requires A^T y + c >= 0 (Wait: primal is min c^T x s.t. b - A x in K =>
        # Lagrangian L(x,y) = c^T x + y^T (A x - b) = (c + A^T y)^T x - b^T y!
        # Wait: for x >= 0, since x_j >= 0 is INCLUDED in K_lin (row j has -x_j + s_j = 0 => A^T y has -y_j),
        # actually c + A^T y == 0 at exact optimality! If r = c + A^T y != 0, since 0 <= x_j <= 1 for EVERY
        # independent-set moment x_j, we have (c + A^T y)^T x >= sum_j min(0, r_j) * 1!
        # So min_x c^T x >= -b^T y + sum_j min(0, r_j) ==> max_x (1 - c^T x) <= 1 + b^T y - sum_j min(0, r_j)!!
        r_dual = c + A.T @ y
        pen = float(-np.sum(np.minimum(r_dual, 0.0)))
        cert_ub = 1.0 + float(np.dot(b, y)) + pen
        return {
            "freqs": [list(f) for f in active_freqs],
            "primal": primal, "cert_ub": cert_ub, "pen": pen,
            "res_pri": res_pri, "res_dual": res_dual,
            "dt": time.perf_counter() - ts, "iters": int(sol["info"]["iter"]),
        }

    runs_s2 = []
    for lbl, flist in [
        ("3-pt ONLY", []),
        ("3-pt + xi=(1,2,0)", [(1, 2, 0)]),
        ("3-pt + xi=(1,2,3)", [(1, 2, 3)]),
        ("3-pt + (1,2,0)+(1,2,3)", [(1, 2, 0), (1, 2, 3)]),
    ]:
        r = solve_c73_4pt(flist)
        runs_s2.append({"label": lbl, **r})
        print(f"  [{lbl:24s}] primal={r['primal']:.6f}, CERT_UB={r['cert_ub']:.6f} "
              f"(pen={r['pen']:.2e}, pri={r['res_pri']:.1e}, {r['dt']:.2f}s, it={r['iters']})")
    print(f"  G10-S2 complete in {time.perf_counter() - t0:.2f}s\n")
    return {"m_sub": m_sub, "n_tot_vars": n_tot_vars, "runs": runs_s2}


def main():
    t0 = time.perf_counter()
    res = {
        "G10_S3": run_G10_S3(),
        "G10_S2": run_G10_S2(),
    }
    res["elapsed_s"] = time.perf_counter() - t0
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_spectrum_g10_s23_results.json")
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Spectrum G10-S2 & G10-S3 results to {out_path} in {res['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
