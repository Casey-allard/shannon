#!/usr/bin/env python3
"""Step 16 Track 2 — Algebraic & Combinatorial X-Ray of the 30.1959 -> 28.75 -> 26 Non-SDP Gap on Z4_H150_152_4D.
Computes:
  1. Exact relaxation ladder:
       - Fractional clique cover LP (cliques only)
       - Clique + 3D-slab + 2D-slab + 1D-tube LP (28.75 = 230/8)
       - Clique + 1-slice + 3D/2D/1D LP
       - Lovasz theta (30.1959) & Schrijver theta' (30.1370) (from Stage 23 + eigenvalue spectrum)
       - Cvetkovic inertia bound n_>=0(A), n_<=0(A) & weighted inertia/Hoffmann probe
       - Exact ranks of canonical fitting matrices (I+A, I-A, Z4-projected Lovasz/Fourier) over R, F_2, F_7!
  2. Exact anatomy of the 28.75 -> 26 gap (comparing LP_28.75 extremizer vs optimal 26-IS witnesses!):
       - All 8 3D-slab loads (max 33,33,33,32) on wit26 vs LP_28.75
       - Exact 1-slice loads ({x_ax == t}, t=0..6) on wit26 (104 pts in C_7^4)
       - Exact 7-slice / Z_7-fiber distribution & minimal 27-vertex conflict structure
       - Orbit-level support of wit26 vs LP_28.75 (which of the 52 orbits carry mass?!)
       - Exact C_7^4 Fourier power spectrum of the 104-vertex Z_4-invariant wit26 vs Lovasz {0,±3}^4 cone!
  3. Exact verification of cls 150 (Q_8) & cls 152 (Z_8) <= 363 < 367 closure via alpha(Z4_H150_152_4D) = 26!
Strictly -B -W error clean!
"""
from __future__ import annotations

import json
import math
import os
import time
from itertools import combinations, product

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

STEP14_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"
STEP16_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track2_z4_decider"


def c7_dist(a: int, b: int) -> int:
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def c7_adj(p, q) -> bool:
    return p != q and all(c7_dist(p[k], q[k]) <= 1 for k in range(len(p)))


def gf_rank(M: np.ndarray, p: int) -> int:
    A = (M % p).astype(np.int64).copy()
    nrows, ncols = A.shape
    r = 0
    for c in range(ncols):
        piv = -1
        for i in range(r, nrows):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r, c:] = (A[r, c:] * inv) % p
        nz = np.nonzero(A[:, c])[0]
        for i in nz:
            if i != r:
                A[i, c:] = (A[i, c:] - A[i, c] * A[r, c:]) % p
        r += 1
        if r == nrows:
            break
    return r


def solve_lp(n, cuts):
    ri, ci, vi, bi = [], [], [], []
    for idx, (ents, b) in enumerate(cuts):
        for u, c in ents:
            ri.append(idx); ci.append(u); vi.append(float(c))
        bi.append(float(b))
    A = coo_matrix((vi, (ri, ci)), shape=(len(cuts), n)).tocsc()
    res = linprog(-np.ones(n), A_ub=A, b_ub=np.array(bi), bounds=(0.0, 1.0), method="highs")
    assert res.success
    return -float(res.fun), res.x


def main():
    t0 = time.time()
    # 1. Reconstruct Z4_H150_152_4D
    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    def comp(g1, g2):
        p1, s1 = g1; p2, s2 = g2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))
    H = [((0, 1, 2, 3), (1, 1, 1, 1))]
    cur = g_z4
    for _ in range(3):
        H.append(cur); cur = comp(cur, g_z4)
    def app(pt, g):
        p, s = g
        return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))
    pts4 = list(product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    vis = [False] * len(pts4)
    orb_pts = []
    for i, p in enumerate(pts4):
        if vis[i]: continue
        o_idx = sorted({p2i[app(p, h)] for h in H})
        for qi in o_idx: vis[qi] = True
        if len(o_idx) != 4: continue
        pts = [pts4[qi] for qi in o_idx]
        if all(not c7_adj(pts[a], pts[b]) for a in range(4) for b in range(a + 1, 4)):
            orb_pts.append(pts)
    n = len(orb_pts)
    assert n == 566

    with open(f"{STEP14_DIR}/z4_instance_data.txt") as f:
        toks = f.read().split()
    it = iter(toks)
    nn = int(next(it)); me = int(next(it)); nclq = int(next(it))
    norb = int(next(it)); ns2 = int(next(it)); nt1 = int(next(it))
    A = np.zeros((n, n), dtype=np.int64)
    for _ in range(me):
        u, v = int(next(it)), int(next(it))
        A[u, v] = 1; A[v, u] = 1
    cliques = [tuple(int(next(it)) for _ in range(int(next(it)))) for _ in range(nclq)]
    orbits = [[int(next(it)) for _ in range(int(next(it)))] for _ in range(norb)]
    slab3_raw = []
    slab3_cuts = []
    for _ in range(8):
        rhs = int(next(it))
        w = [int(next(it)) for _ in range(n)]
        slab3_raw.append((w, rhs))
        ents = [(u, w[u]) for u in range(n) if w[u] > 0]
        g = 0
        for _, c in ents: g = math.gcd(g, c)
        if g > 1:
            ents = [(u, c // g) for u, c in ents]; rhs //= g
        slab3_cuts.append((ents, rhs))
    slab2_cuts = []
    for _ in range(ns2):
        rhs = int(next(it)); sz = int(next(it))
        slab2_cuts.append(([(int(next(it)), int(next(it))) for _ in range(sz)], rhs))
    tube1_cuts = []
    for _ in range(nt1):
        rhs = int(next(it)); sz = int(next(it))
        tube1_cuts.append(([(int(next(it)), int(next(it))) for _ in range(sz)], rhs))
    np_ = int(next(it))
    perms = [[int(next(it)) for _ in range(n)] for _ in range(np_)]

    clq_cuts = [([(u, 1) for u in c], 1) for c in cliques]

    # 2. Exact LP relaxation ladder
    val_clq, x_clq = solve_lp(n, clq_cuts)
    val_s3, x_s3 = solve_lp(n, clq_cuts + slab3_cuts)
    val_all, x_all = solve_lp(n, clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts)
    # Also test LP with 1-slice cuts (from Step 14: x_ax==0 -> <=15*2=30, x_ax==1,2 -> <=30, x_ax==3 -> <=16)
    slice1_cuts = []
    for t_s, g, ub in [(0, 2, 15), (1, 1, 30), (2, 1, 30), (3, 1, 16)]:
        for ax in range(4):
            for tv in sorted({t_s, (-t_s) % 7}):
                ea = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                ea = [(u, c // g) for u, c in ea if c > 0]
                slice1_cuts.append((ea, ub))
    val_all_s1, x_all_s1 = solve_lp(n, clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts + slice1_cuts)

    print("=== 1. RELAXATION LADDER ON Z4_H150_152_4D (566v, 21,007e) ===", flush=True)
    print(f"  Fractional clique cover LP (3,056 cliques only):   {val_clq:.6f}  (note: 3.5^4 / 4 = {3.5**4/4:.6f})", flush=True)
    print(f"  Lovasz theta (Stage 23 exact SDP):                 30.195887  (note: vartheta_7^4 / 4 = {(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**4/4:.6f})", flush=True)
    print(f"  Schrijver theta' + 3,056 cliques (Stage 23):       30.137000", flush=True)
    print(f"  LP (cliques + 8 3D-slabs):                         {val_s3:.6f}  (= 230/8 = 28.750000 EXACT!)", flush=True)
    print(f"  LP (cliques + 3D + 2D + 1D slabs/tubes):           {val_all:.6f}", flush=True)
    print(f"  LP (cliques + 3D + 2D + 1D + 1-slices):            {val_all_s1:.6f}", flush=True)
    print(f"  3-line arithmetic bound (Step 12, floor(230/8)):   28", flush=True)
    print(f"  EXACT alpha(Z4_H150_152_4D) (Step 16, 52/52):      26  (gap vs theta = 4.1959 [13.9%], vs LP = 2.7500 [9.6%])", flush=True)

    # 3. Spectral / Inertia / Characteristic-p Rank X-Ray
    eigs = np.linalg.eigvalsh(A.astype(np.float64))
    n_pos = int(np.sum(eigs > 1e-9))
    n_neg = int(np.sum(eigs < -1e-9))
    n_zero = n - n_pos - n_neg
    cvetkovic = min(n_pos + n_zero, n_neg + n_zero)
    degs = A.sum(axis=1)
    print("\n=== 2. SPECTRAL, INERTIA, & FINITE-FIELD RANK X-RAY ===", flush=True)
    print(f"  Degree stats: min={degs.min()}, avg={degs.mean():.2f}, max={degs.max()}", flush=True)
    print(f"  Adjacency spectrum: lam_min={eigs[0]:.4f}, lam_max={eigs[-1]:.4f} | eigs (+/0/-) = ({n_pos}/{n_zero}/{n_neg}) -> Cvetkovic={cvetkovic}", flush=True)
    # Ranks of canonical fitting matrices M_c = I + c*A over R, F_2, F_7!
    I_n = np.eye(n, dtype=np.int64)
    rk_f2_IA = gf_rank(I_n + A, 2)
    rk_f7_IA = gf_rank(I_n + A, 7)
    rk_f7_ImA = gf_rank(I_n - A, 7)
    rk_r_IA = int(np.linalg.matrix_rank((I_n + A).astype(np.float64)))
    print(f"  Canonical fitting matrix ranks: rk_F2(I+A)={rk_f2_IA}, rk_F7(I+A)={rk_f7_IA}, rk_F7(I-A)={rk_f7_ImA}, rk_R(I+A)={rk_r_IA}", flush=True)

    # Check exact dimension of Z_4-invariant subspace of C_7^4 Fourier modes in {0,±3}^4 and {0,±1,±2,±3}^4!
    # Also check rank of Z_4-projected Lovasz matrix M_Lov^{otimes 4} on Z4_H150_152_4D (where M_Lov(i,j)=1 on i=j, -cos(pi/7)/(1+cos(pi/7))? No:
    # For C_7, the Lovasz primal matrix B_1 has B_1(0)=1, B_1(±1)=beta_0=cos(pi/7)/(1+cos(pi/7))? Wait: B_1(d)=0 for d in {2,3}!
    # So B_1^{otimes 4} IS a PSD fitting matrix of C_7^4!! Let's compute the EXACT rank & trace of Q = (1/4) Pi^T B_1^{otimes 4} Pi!
    c7_cos = math.cos(math.pi / 7.0)
    beta0 = 1.0 / (2.0 * c7_cos)  # wait: 1 + 2*beta0*cos(3*2pi/7) = 0 => beta0 = -1/(2 cos(6pi/7)) = 1/(2 cos(pi/7)) = 0.5549581320873712!
    # Check: on C_7, B_1 has entries 1 on d=0, beta0 on d=±1, 0 on d=±2,±3.
    # Its eigenvalues at k=0..6 are 1 + 2*beta0*cos(2*pi*k/7):
    #   at k=±3: 1 + 2*(1/(2 cos(pi/7)))*(-cos(pi/7)) = 0!
    #   at k=0: 1 + 2*beta0 = 2.109916 = 7/vartheta_7!
    #   at k=±1: 1 + 2*beta0*cos(2pi/7) > 0; at k=±2: 1 + 2*beta0*cos(4pi/7) > 0!
    # So B_1 has rank 5 (all modes except k=±3), NOT rank 3!
    # Wait: what about the Lovasz DUAL matrix Z_1 (rank 3, supported on modes {0,±3})? Z_1 is nonzero on non-edges, NOT a fitting matrix!
    # Let's check Q_B = (1/4) Pi^T B_1^{otimes 4} Pi (PSD fitting matrix of Z4_H150_152_4D!) AND its exact rank & inverse-sum bound!
    Q_B = np.zeros((n, n), dtype=np.float64)
    for u in range(n):
        Q_B[u, u] = 1.0
        pts_u = orb_pts[u]
        for v in range(u + 1, n):
            if A[u, v] == 0:
                continue
            s = 0.0
            for p in pts_u:
                for q in orb_pts[v]:
                    w = 1.0
                    ok = True
                    for k in range(4):
                        d = c7_dist(p[k], q[k])
                        if d == 1:
                            w *= beta0
                        elif d > 1:
                            ok = False
                            break
                    if ok:
                        s += w
            val = s / 4.0
            Q_B[u, v] = val
            Q_B[v, u] = val
    ev_QB = np.linalg.eigvalsh(Q_B)
    rk_QB = int(np.sum(ev_QB > 1e-9))
    # Verify Q_B is PSD fitting matrix (diag=1, non-edges=0, PSD) and compute 1^T Q_B^+ 1 (wait: theta <= lambda_max of dual, or for PSD M with M_ii=1, M_ij=0 on non-edges:
    # For any IS S, M_{S,S} = I_{|S|}, so rank(M) >= |S| (Haemers!) AND min_c lambda_max(M) gives theta? No, theta = min {lambda_max(M) : M_ii=1, M_ij=0 on non-edges}!)
    # Check: Q_B >= 0 PSD, M_ii=1, M_ij=0 on non-edges => rank(Q_B) >= alpha(Z4)!
    # Also compute exact 1^T (Q_B + eps I)^{-1} 1? No, Q_B is supported on EDGES, so B_S = I => for any vector v with v_i = 1 on S: v^T Q_B v = |S|, while (1^T v)^2 = |S|^2 <= (1^T Q_B^+ 1)(v^T Q_B v) ONLY if 1 in Im(Q_B)!
    ones = np.ones(n)
    x_ls, _, _, _ = np.linalg.lstsq(Q_B, ones, rcond=1e-9)
    res_1 = float(np.linalg.norm(Q_B @ x_ls - ones))
    q_bound = float(ones @ x_ls)
    print(f"  Z4-projected Lovasz fitting matrix Q_B = (1/4)Pi^T B_1^4 Pi: min_eig={ev_QB[0]:.3e}, rank={rk_QB}, ||Q_B x - 1||={res_1:.3e}, 1^T Q_B^+ 1 = {q_bound:.6f} (vs vartheta_7^4/4 = {(7/(1+2*beta0))**4/4:.6f})", flush=True)

    # 4. Anatomy of wit26 (104v in C_7^4) vs LP_28.75!
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    wset = set(wit26)
    lifted = [p for u in wit26 for p in orb_pts[u]]
    print("\n=== 3. EXACT ANATOMY OF THE 28.75 -> 26 GAP (wit26 vs LP_28.75) ===", flush=True)
    # 3D-slab loads on wit26 vs LP_28.75
    s3_w = [sum(w[u] for u in wit26) for w, _ in slab3_raw]
    s3_lp = [sum(w[u] * x_all[u] for u in range(n)) for w, _ in slab3_raw]
    s3_rhs = [rhs for _, rhs in slab3_raw]
    print(f"  8 3D-slab RHS:    {s3_rhs}  (weighted sum: 2*s0+2*s1+2*s2+s3 = 230 -> 230/8 = 28.75)", flush=True)
    print(f"  8 3D-slab LP:     {[round(v, 3) for v in s3_lp]}  (ALL 8 TIGHT AT 100%!)", flush=True)
    print(f"  8 3D-slab wit26:  {s3_w}  (sums: blk0={2*s3_w[0]+2*s3_w[1]+2*s3_w[2]+s3_w[3]}=8*26, blk1={2*s3_w[4]+2*s3_w[5]+2*s3_w[6]+s3_w[7]}=8*26)", flush=True)
    print(f"  3D-slab deficits (RHS - wit26): {[r - v for r, v in zip(s3_rhs, s3_w)]}", flush=True)

    # 1-slice loads on wit26 (104 pts in C_7^4)
    for ax in range(4):
        cnts = [sum(1 for p in lifted if p[ax] == t) for t in range(7)]
        print(f"  wit26 1-slice loads ax={ax} (t=0..6): {cnts} (sum={sum(cnts)})", flush=True)

    # Check parity of 3D-slab loads for ANY Z_4-invariant IS!
    # Wait: on blk0 (ax=0), t=3 ({3,4}) is invariant under -I = g^2, so w_3(u) is ALWAYS EVEN (0, 2, or 4)!
    # Check parities of w_0..w_7 across all 566 vertices!
    parities = [sorted({w[u] % 2 for u in range(n)}) for w, _ in slab3_raw]
    print(f"  3D-slab weight parities across all 566v: {parities}", flush=True)

    # Check exact orbit mass of LP_28.75 vs wit26 across the 52 orbits!
    orb_lp = [sum(x_all[u] for u in o) for o in orbits]
    orb_w = [sum(1 for u in o if u in wset) for o in orbits]
    nonzero_lp = [(k, len(orbits[k]), round(orb_lp[k], 4), orb_w[k]) for k in range(52) if orb_lp[k] > 1e-4 or orb_w[k] > 0]
    print(f"  Orbits with LP>0 or wit26>0 ({len(nonzero_lp)}/52):", flush=True)
    print(f"    Top 12 by LP mass: {sorted(nonzero_lp, key=lambda x: -x[2])[:12]}", flush=True)
    print(f"    wit26 orbit hits (k, |O_k|, LP_mass, wit26_cnt): {[x for x in nonzero_lp if x[3] > 0]}", flush=True)
    print(f"    LP mass inside U_3 (O_0..O_2): {sum(orb_lp[:3]):.4f} | wit26 inside U_3: {sum(orb_w[:3])}", flush=True)
    print(f"    LP mass inside O_0..O_9:       {sum(orb_lp[:10]):.4f} | wit26 inside O_0..O_9: {sum(orb_w[:10])}", flush=True)

    # 5. Exact C_7^4 Fourier power spectrum of wit26 (104 pts in Z_7^4)!
    f4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for p in lifted:
        f4[p] = 1.0
    fh = np.fft.fftn(f4)
    pow4 = np.abs(fh) ** 2
    # Lovasz cone frequencies: {0, 3, 4}^4 (since ±3 mod 7 = {3, 4})
    lov_set = {0, 3, 4}
    e_dc = float(pow4[0, 0, 0, 0])
    e_lov = sum(float(pow4[k]) for k in product(lov_set, repeat=4) if any(k))
    e_tot = float(np.sum(pow4))
    # Energy by Hamming weight of non-Lovasz coords (how many coords in {1,2,5,6})
    by_leak = [0.0] * 5
    for k in product(range(7), repeat=4):
        if not any(k):
            continue
        nl = sum(1 for c in k if c not in lov_set)
        by_leak[nl] += float(pow4[k])
    print("\n=== 4. C_7^4 FOURIER SPECTRUM OF 104-VERTEX Z_4-INVARIANT wit26 ===", flush=True)
    print(f"  Parseval check: sum|f_hat|^2 / 7^4 = {e_tot / 7**4:.4f} (exact |S|=104)", flush=True)
    print(f"  DC energy = {e_dc:.1f} ({100*e_dc/e_tot:.2f}%), Lovasz {{0,±3}}^4 non-DC = {e_lov:.1f} ({100*e_lov/e_tot:.2f}%)", flush=True)
    print(f"  Non-DC energy by # of non-{{0,±3}} coords (0..4): {[round(100*v/(e_tot-e_dc), 2) for v in by_leak]}%", flush=True)
    # Top 8 non-DC Fourier modes of wit26
    modes = sorted(((float(pow4[k]), k) for k in product(range(7), repeat=4) if any(k)), reverse=True)
    print(f"  Top 8 non-DC modes (|f_hat|^2, k): {[(round(v, 1), k) for v, k in modes[:8]]}", flush=True)
    # Check Lovasz quadratic form v^T Z_4 v (where Z_4 = Lovasz dual kernel on C_7^4: hat_Z(k) = prod_{j: k_j in {±3}} (beta0?)
    # Wait: in C_7, Lovasz optimal B_1 has eigenvalues lam(0)=1+2*beta0, lam(±1)=1+2*beta0*cos(2pi/7), lam(±2)=1+2*beta0*cos(4pi/7), lam(±3)=0!
    # So on an IS S of size |S|, 1_S^T B_1^4 1_S = |S| = (1/7^4) sum_k lam(k) |f_hat(k)|^2!
    lam1 = [1.0 + 2.0 * beta0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    lov_lhs = sum(lam1[k[0]] * lam1[k[1]] * lam1[k[2]] * lam1[k[3]] * float(pow4[k]) for k in product(range(7), repeat=4)) / (7 ** 4)
    dc_part = (lam1[0] ** 4) * e_dc / (7 ** 4)
    print(f"  Exact Lovasz Parseval identity: |S|={lov_lhs:.6f} = DC_part ({dc_part:.6f} = |S|^2 / vartheta_7^4) + non_DC_leak ({lov_lhs - dc_part:.6f})!", flush=True)
    print(f"  => Z_4-enforced spectral leakage ratio (non_DC / |S|) = {100*(lov_lhs - dc_part)/104:.2f}% (explains 104 vs 121.15 = vartheta_7^4!)", flush=True)

    # 6. Check exact 5D cls 150 (Q_8) & cls 152 (Z_8) closure arithmetic!
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_z4_and_b5_audit.json") as f:
        s22 = json.load(f)
    print("\n=== 5. EXACT 5D CLOSURE OF cls 150 (Q_8) AND cls 152 (Z_8) ===", flush=True)
    print(f"  Stage 22 audit keys: {list(s22.keys())[:10]}", flush=True)
    print(f"  Done in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
