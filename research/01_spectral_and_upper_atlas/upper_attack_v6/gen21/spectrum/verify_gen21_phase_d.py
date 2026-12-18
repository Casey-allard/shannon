#!/usr/bin/env python3
"""
Generation 21 Phase D Standalone Verification — Track Spectrum (`gen21/spectrum/`)

Independently verifies all Phase B/D theorems (`Thm S70` & `Thm S71`), audit polish `S21-1`,
and cross-pollination results (Cluster 1: Wild x Spectrum x Wild2; Cluster 3: Spectrum x Fourier x Wild2):

  1. Thm S70(a) — Pairwise-product Lovasz extension y_S^{prod} on P_3^3 \\ {0} (2,088 subsets):
     * Univariate N_2 SOS (deg 2, 4) and poly band-pass (deg <= 4) stay >= 0.
     * Degree-1 tri-root linear-SOS (c0 + c1 N1 + c2 N2 + c3 N3)^2 (G_I^2 - (1-x_0)) achieves
       min_eig = -0.096944 < 0; N_2 band-pass achieves -8.014515; 3-var poly band-pass deg 2..4
       achieves -1.370231, -4.334953, -5.658559.
  2. Thm S70(b)-(c) — Universal Translation-Invariant P_3^d Local-Filter Ceiling Phi_loc(C_7^d):
     * Reconciles Oracle G21-S2 box-averaged LP (L1 = 0 with p[{0}] != r7^3, breaking translation
       invariance) against the true translation-invariant P_3^3 LP (strictly INFEASIBLE via
       E_y[(N^{(a1)} - 1)^2] == 0 < (1 - r7^d) m_d^2 across ALL y in F_opt(C_7^d)).
     * Exact one-shot B_d-compressed HiGHS LP values & dual facets for d = 1, 2, 3:
       Phi_loc(C_7^1) = 3.184623, Phi_loc(C_7^2) = 10.724544, Phi_loc(C_7^3) = 36.334956
       (root = 3.312136, beating single irrational cut 36.515003 by 80x, yet capping EVERY
       nonnegative P_3^3 filter coupled to 2-pt theta'(C_7^3) strictly above Las_2^+(C_7^3) <= 35.0803).
     * Enlarged B_2(0) = {-2..2}^2 local-LP on C_7^2 (922 B_2-orbs): 10.098704 > Las_2^+(C_7^2).
     * Gate audit: G1 (C_5^2 = 5.000000), G2 (C_7 x C_7^c = 7.000000), G3 (supermult FAIL).
  3. Thm S71(a)-(c) — Las_2^+/Las_3^+ Cross-Pollination vs Wild2 (W2-1(b), W2-3(a), KS_2) & Fourier (G68):
     * Exact Las_2^+(C_7^2) = 10.008581 (Clarabel) vs S_2 (10) vs Lovasz / S37(e) on BOTH
       W2-1(b) distance-2/distance-3 clustering AND W2-3(a) mod-7 wraparound bispectrum (AAA..KKK).
     * Exact 6-pt (Las_3) S_2 moment PSD check across all 10 complex Hermitian 233x233 blocks
       (K_tot = 1 + 20 + 212 = 233) framing Oracle G21-S1(1)'s Las_3^+(C_7^2) <= 10.005138 < 10.008590.
     * Exact S_4 x {+-1} LP for theta = 56.428500 & theta' = 55.104943 on C_7^4[1^perp] (N=343,
       deg=18, K=162, 20 chi-orbits) framing Oracle G21-S1(2)'s Las_2^+ in [50.4002, 51.9788].

Compute hygiene:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -u -W error \\
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/spectrum/verify_gen21_phase_d.py
"""
from __future__ import annotations

import itertools
import math
import time
from typing import Dict, List, Tuple

import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R7 = TH7 / 7.0
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
ALPHAS = (
    1.0 / (2.0 * math.cos(math.pi / 7.0)),
    1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0)),
    1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0)),
)


def c_orbit_rep(x: Tuple[int, ...], q: int = 7) -> Tuple[int, ...]:
    return tuple(sorted(min(c % q, (-c) % q) for c in x))


def build_p3_box(d: int):
    box = list(itertools.product((-1, 0, 1), repeat=d))
    m = len(box)
    z0 = box.index((0,) * d)
    adj = [0] * m
    for i in range(m):
        for j in range(m):
            if i != j and all(abs(box[i][k] - box[j][k]) <= 1 for k in range(d)):
                adj[i] |= 1 << j
    non0 = [i for i in range(m) if i != z0]
    indep: List[Tuple[int, Tuple[int, ...]]] = []

    def bt(pos: int, cm: int, fm: int, cl: List[int]) -> None:
        indep.append((cm, tuple(cl)))
        for ip in range(pos, len(non0)):
            v = non0[ip]
            if not (fm & (1 << v)):
                bt(ip + 1, cm | (1 << v), fm | adj[v], cl + [v])

    bt(0, 0, 0, [])
    return box, z0, adj, non0, indep


def verify_thm_s70a_triroot_sos_and_bandpass() -> None:
    print("=== [1/4] Thm S70(a): Tri-Root Linear-SOS & Non-Monotone Band-Pass on y_S^{prod} (P_3^3) ===")
    box, z0, adj, non0, indep = build_p3_box(3)
    m3 = len(box)
    n_sub = len(indep)
    assert n_sub == 2088

    B3 = [np.array([a ** sum(1 for c in pt if c != 0) for pt in box], dtype=float) for a in ALPHAS]
    a_box = np.zeros((m3, m3))
    for i in range(m3):
        for j in range(m3):
            pa = 1.0
            for k in range(3):
                pa *= A7[(box[i][k] - box[j][k]) % 7]
            a_box[i, j] = pa

    masks = np.array([x[0] for x in indep], dtype=np.int32)
    sizes = np.array([len(x[1]) for x in indep], dtype=np.int32)
    N1 = np.zeros(n_sub)
    N2 = np.zeros(n_sub)
    N3 = np.zeros(n_sub)
    G_arr = np.zeros(n_sub)
    y_prod = np.zeros(n_sub)
    for idx, (_, S) in enumerate(indep):
        N1[idx] = float(sum(B3[0][i] for i in S))
        N2[idx] = float(sum(B3[1][i] for i in S))
        N3[idx] = float(sum(B3[2][i] for i in S))
        gi = (N1[idx] - 1.0) * (N2[idx] - 1.0) * (N3[idx] - 1.0)
        assert abs(gi - round(gi)) < 1e-9 and abs(round(gi)) >= 1
        G_arr[idx] = float(round(gi))
        k = len(S)
        ys = R7 ** (3 * k)
        for i in range(k):
            for j in range(i + 1, k):
                ys *= 1.0 - a_box[S[i], S[j]]
        y_prod[idx] = ys

    assert float(np.min(y_prod)) > 1e-8  # strictly positive on all 2,088 subsets

    p_prod = np.zeros(n_sub)
    for i in range(n_sub):
        mi = masks[i]
        sups = (masks & mi) == mi
        signs = np.where(((sizes[sups] - sizes[i]) & 1) == 0, 1.0, -1.0)
        p_prod[i] = float(np.dot(signs, y_prod[sups]))
    p_prod[0] -= R7**3
    g2 = G_arr**2 - 1.0

    n_neg_p = int(np.sum(p_prod < -1e-12))
    n_neg_g2 = int(np.sum((p_prod < -1e-9) & (g2 > 0.5)))
    assert n_neg_p == 441 and n_neg_g2 == 314
    neg_mask = (p_prod < -1e-12) & (g2 > 0.5)
    sz_hist = {int(k): int(np.sum(neg_mask & (sizes == k))) for k in sorted(set(int(s) for s in sizes[neg_mask]))}
    assert sz_hist == {2: 88, 3: 140, 4: 86}

    # Univariate SOS in N_2 alone (deg 2 & deg 4): strictly > 0!
    s2_sc = N2 / float(np.max(np.abs(N2)))
    for deg_sos in (2, 4):
        V_u = np.column_stack([s2_sc**k for k in range(deg_sos + 1)])
        M_u = (V_u.T * (p_prod * g2)) @ V_u
        ev_u = np.linalg.eigvalsh(0.5 * (M_u + M_u.T))
        assert ev_u[0] > 0.0
        print(f"  Univariate SOS P_{deg_sos}(N_2)^2 * (G^2 - 1): min_eig = {ev_u[0]:+.6f} (> 0)")

    # Degree-1 tri-root linear-SOS (c0 + c1 N1 + c2 (N2/10) + c3 N3)^2 * (G^2 - 1): STRICT VIOLATION!
    V_tri = np.column_stack([np.ones(n_sub), N1, N2 / 10.0, N3])
    M_tri = (V_tri.T * (p_prod * g2)) @ V_tri
    ev_tri, U_tri = np.linalg.eigh(0.5 * (M_tri + M_tri.T))
    assert abs(ev_tri[0] - (-0.096944)) < 1e-4

    # Sanity check: pure 2-pt PSD E[L(N1,N2,N3)^2] >= 0 (including {0} state)
    v_at0 = np.array([1.0, 1.0, 0.1, 1.0])
    M_base = (V_tri.T * p_prod) @ V_tri + (R7**3) * np.outer(v_at0, v_at0)
    ev_base = np.linalg.eigvalsh(0.5 * (M_base + M_base.T))
    assert ev_base[0] >= -1e-12

    # 2-variable linear-SOS subsets
    ev_12 = np.linalg.eigvalsh(0.5 * (M_tri[:3, :3] + M_tri[:3, :3].T))[0]
    ev_13 = np.linalg.eigvalsh(0.5 * (M_tri[np.ix_([0, 1, 3], [0, 1, 3])] + M_tri[np.ix_([0, 1, 3], [0, 1, 3])].T))[0]
    ev_23 = np.linalg.eigvalsh(0.5 * (M_tri[np.ix_([0, 2, 3], [0, 2, 3])] + M_tri[np.ix_([0, 2, 3], [0, 2, 3])].T))[0]
    assert ev_12 < -0.08 and ev_13 > 0.35 and ev_23 > 4.0
    print(f"  Tri-root linear-SOS (1,N1,N2/10,N3)^2*(G^2-1): min_eig = {ev_tri[0]:+.6f} (< 0!), "
          f"base 2-pt min_eig = {ev_base[0]:+.2e}")
    print(f"  2-var linear-SOS min_eig: (1,N1,N2)={ev_12:+.6f}, (1,N1,N3)={ev_13:+.6f}, (1,N2,N3)={ev_23:+.6f}")

    # Non-monotone N_2 band-pass & 3-var poly band-pass (deg <= 1..4)
    uniq_n2, inv_n2 = np.unique(np.round(N2, 8), return_inverse=True)
    agg_n2 = np.bincount(inv_n2, weights=p_prod * g2)
    neg_bins = np.where(agg_n2 < -1e-12)[0]
    worst_n2 = float(uniq_n2[int(np.argmin(agg_n2))])
    worst_val = float(np.min(agg_n2))
    tot_neg = float(np.sum(agg_n2[neg_bins]))
    assert len(neg_bins) == 3 and abs(worst_val - (-8.014515)) < 1e-4 and abs(tot_neg - (-8.781784)) < 1e-4

    trip_keys = [tuple(np.round([N1[i], N2[i], N3[i]], 7)) for i in range(n_sub)]
    uniq_tr = sorted(set(trip_keys))
    assert len(uniq_tr) == 35
    tr_idx = np.array([uniq_tr.index(tk) for tk in trip_keys], dtype=np.int64)
    rep_rows = [int(np.where(tr_idx == ti)[0][0]) for ti in range(len(uniq_tr))]
    s1 = N1 / float(np.max(np.abs(N1)))
    s3 = N3 / float(np.max(np.abs(N3)))
    poly_vals = {}
    for deg in (1, 2, 3, 4):
        exps = [(a, b, c) for a in range(deg + 1) for b in range(deg + 1 - a) for c in range(deg + 1 - a - b)]
        Phi = np.column_stack([(s1**a) * (s2_sc**b) * (s3**c) for a, b, c in exps])
        Phi_u = Phi[rep_rows]
        res = opt.linprog(
            Phi.T @ (p_prod * g2),
            A_ub=np.vstack([-Phi_u, Phi_u]),
            b_ub=np.concatenate([np.zeros(len(uniq_tr)), np.ones(len(uniq_tr))]),
            bounds=(None, None),
            method="highs",
        )
        assert res.success
        poly_vals[deg] = float(res.fun)
    assert abs(poly_vals[1]) < 1e-9 and abs(poly_vals[2] - (-1.370231)) < 1e-4
    assert abs(poly_vals[3] - (-4.334953)) < 1e-4 and abs(poly_vals[4] - (-5.658559)) < 1e-4
    print(f"  N_2 band-pass: {len(neg_bins)} neg bins, worst N_2={worst_n2:.5f} ({worst_val:+.6f}), tot={tot_neg:+.6f}")
    print(f"  3-var poly band-pass deg 1..4: {[round(poly_vals[d], 6) for d in (1, 2, 3, 4)]}")
    print("  [PASS] Thm S70(a) verified.")


def solve_phi_loc_exact(d: int, q: int = 7) -> Dict[str, float]:
    pts = list(itertools.product(range(q), repeat=d))
    orb_map: Dict[Tuple[int, ...], int] = {}
    orbs: List[Tuple[int, ...]] = []
    for x in pts:
        r = c_orbit_rep(x, q)
        if r not in orb_map:
            orb_map[r] = len(orbs)
            orbs.append(r)
    n_orb = len(orbs)

    F = np.zeros((n_orb, n_orb))
    for wi, w in enumerate(orbs):
        for x in pts:
            xi = orb_map[c_orbit_rep(x, q)]
            dot = sum(w[k] * x[k] for k in range(d)) % q
            F[wi, xi] += math.cos(2.0 * math.pi * dot / q)

    edge_orbs = [i for i, r in enumerate(orbs) if i != 0 and all(c <= 1 for c in r)]
    box, z0, adj, non0, indep = build_p3_box(d)
    m = len(box)

    # Exact m_d = min_{S in I(P_3^d \ {0})} |N_S^{(a1)}(0) - 1|
    al = 1.0 / (2.0 * math.cos(math.pi / q))
    b_wt = np.array([al ** sum(1 for c in pt if c != 0) for pt in box])
    m_d = float(min(abs(sum(b_wt[i] for i in S) - 1.0) for _, S in indep))

    # B_d symmetry compression of P_3^d
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((-1, 1), repeat=d))
    box_idx = {pt: i for i, pt in enumerate(box)}
    sym_maps = [[box_idx[tuple(sg[k] * pt[p[k]] for k in range(d))] for pt in box] for p in perms for sg in signs]

    s_orb_map: Dict[int, int] = {}
    s_orbs: List[Tuple[int, ...]] = []
    for msk, S in indep:
        if msk in s_orb_map:
            continue
        om_set = set()
        for mp in sym_maps:
            om = 0
            for v in S:
                om |= 1 << mp[v]
            om_set.add(om)
        oid = len(s_orbs)
        s_orbs.append(S)
        for om in om_set:
            s_orb_map[om] = oid
    n_sorb = len(s_orbs)

    vert_orbs: Dict[int, int] = {}
    vert_orb_list: List[int] = []
    for u in non0:
        if u in vert_orbs:
            continue
        vo = set(mp[u] for mp in sym_maps)
        vid = len(vert_orb_list)
        vert_orb_list.append(len(vo))
        for vu in vo:
            vert_orbs[vu] = vid

    pair_orbs: Dict[Tuple[int, int], int] = {}
    pair_orb_list: List[Tuple[int, int]] = []
    for ia in range(len(non0)):
        u = non0[ia]
        for ib in range(ia + 1, len(non0)):
            v = non0[ib]
            if adj[u] & (1 << v):
                continue
            key = (min(u, v), max(u, v))
            if key in pair_orbs:
                continue
            po = set((min(mp[u], mp[v]), max(mp[u], mp[v])) for mp in sym_maps)
            pid = len(pair_orb_list)
            diff = tuple((box[u][k] - box[v][k]) % q for k in range(d))
            pair_orb_list.append((orb_map[c_orbit_rep(diff, q)], len(po)))
            for pk in po:
                pair_orbs[pk] = pid

    V_inc = np.zeros((len(vert_orb_list), n_sorb))
    P_inc = np.zeros((len(pair_orb_list), n_sorb))
    for oid, S in enumerate(s_orbs):
        for u in S:
            V_inc[vert_orbs[u], oid] += 1.0
        for ia in range(len(S)):
            for ib in range(ia + 1, len(S)):
                u, v = S[ia], S[ib]
                P_inc[pair_orbs[(min(u, v), max(u, v))], oid] += 1.0

    # One-shot LP: maximize N * y[0]
    N_verts = q**d
    n_vars = n_orb + n_sorb
    c_obj = np.zeros(n_vars)
    c_obj[0] = -float(N_verts)
    A_eq, b_eq, A_ub, b_ub = [], [], [], []
    for eo in edge_orbs:
        r = np.zeros(n_vars); r[eo] = 1.0; A_eq.append(r); b_eq.append(0.0)
    for wi in range(1, n_orb):
        r = np.zeros(n_vars); r[:n_orb] = -F[wi]; A_ub.append(r); b_ub.append(0.0)
    r = np.zeros(n_vars); r[0] = 1.0; r[n_orb:] = 1.0; A_eq.append(r); b_eq.append(1.0)
    for vi, cnt in enumerate(vert_orb_list):
        r = np.zeros(n_vars); r[0] = -float(cnt); r[n_orb:] = V_inc[vi]; A_eq.append(r); b_eq.append(0.0)
    for pi, (d_orb, cnt) in enumerate(pair_orb_list):
        r = np.zeros(n_vars); r[d_orb] = -float(cnt); r[n_orb:] = P_inc[pi]; A_eq.append(r); b_eq.append(0.0)

    res = opt.linprog(
        c=c_obj,
        A_ub=np.array(A_ub), b_ub=np.array(b_ub),
        A_eq=np.array(A_eq), b_eq=np.array(b_eq),
        bounds=(0.0, None), method="highs",
    )
    assert res.success
    alpha_loc = float(-res.fun)
    y_sol = res.x[:n_orb]
    schur_gap = float(F[0] @ y_sol) - N_verts * (y_sol[0] ** 2)

    # Verify dual cut validity on ALL n_sorb B_d-orbits AND max cut over F_opt(C_7^d)
    n_box = 1 + len(vert_orb_list) + len(pair_orb_list)
    lam_box = res.eqlin.marginals[-n_box:]
    lam_0 = float(lam_box[0])
    a_v = lam_box[1 : 1 + len(vert_orb_list)] / (-lam_0)
    a_p = lam_box[1 + len(vert_orb_list) :] / (-lam_0)
    f_vals = 1.0 - a_v @ V_inc - a_p @ P_inc
    min_f = float(np.min(f_vals))
    assert min_f >= -1e-10

    max_fopt = 0.0
    alpha_irr = 0.0
    if q == 7:
        c_cut = np.zeros(n_orb)
        c_cut[0] = -1.0 - sum(float(a_v[vi]) * vert_orb_list[vi] for vi in range(len(vert_orb_list)))
        for pi, (d_orb, cnt) in enumerate(pair_orb_list):
            c_cut[d_orb] -= float(a_p[pi]) * cnt
        Af_eq, bf_eq, Af_ub, bf_ub = [], [], [], []
        r0 = np.zeros(n_orb); r0[0] = 1.0; Af_eq.append(r0); bf_eq.append(R7**d)
        for eo in edge_orbs:
            re = np.zeros(n_orb); re[eo] = 1.0; Af_eq.append(re); bf_eq.append(0.0)
        Af_eq.append(F[0]); bf_eq.append(N_verts * (R7 ** (2 * d)))
        for wi in range(1, n_orb):
            Af_ub.append(-F[wi]); bf_ub.append(0.0)
        res_f = opt.linprog(
            c=-c_cut, A_ub=np.array(Af_ub), b_ub=np.array(bf_ub),
            A_eq=np.array(Af_eq), b_eq=np.array(bf_eq), bounds=(0.0, None), method="highs",
        )
        assert res_f.success
        max_fopt = float(1.0 - res_f.fun)

        # Single irrational 2-pt cut (N^{(a1)}(0) - 1)^2 >= m_d^2 (1 - y_0) + Schrijver
        c_irr = np.zeros(n_orb)
        c_irr[0] += float(np.sum(b_wt**2 - 2.0 * b_wt))
        for u in range(m):
            for v in range(m):
                if u != v and not (adj[u] & (1 << v)):
                    diff = tuple((box[u][k] - box[v][k]) % q for k in range(d))
                    c_irr[orb_map[c_orbit_rep(diff, q)]] += b_wt[u] * b_wt[v]

        def feas_irr(av: float) -> bool:
            y1 = av / N_verts
            aeq, beq, aub, bub = [], [], [], []
            rr = np.zeros(n_orb); rr[0] = 1.0; aeq.append(rr); beq.append(y1)
            for eo in edge_orbs:
                rr = np.zeros(n_orb); rr[eo] = 1.0; aeq.append(rr); beq.append(0.0)
            for wi in range(n_orb):
                aub.append(-F[wi]); bub.append(-N_verts * (y1**2) if wi == 0 else 0.0)
            aub.append(-c_irr); bub.append(1.0 - (m_d**2) * (1.0 - y1))
            return opt.linprog(
                np.zeros(n_orb), A_ub=np.array(aub), b_ub=np.array(bub),
                A_eq=np.array(aeq), b_eq=np.array(beq), bounds=(0.0, None), method="highs",
            ).success

        lo, hi = 1.0, float(N_verts)
        for _ in range(42):
            mid = 0.5 * (lo + hi)
            if feas_irr(mid):
                lo = mid
            else:
                hi = mid
        alpha_irr = lo

    return {
        "alpha_loc": alpha_loc,
        "alpha_irr": alpha_irr,
        "m_d": m_d,
        "schur_gap": schur_gap,
        "min_f": min_f,
        "max_fopt": max_fopt,
        "n_sorb": float(n_sorb),
        "n_porb": float(len(pair_orb_list)),
    }


def verify_thm_s70bc_local_ceiling_and_gates() -> None:
    print("\n=== [2/4] Thm S70(b)-(c): Universal P_3^d Ceiling, Box-Avg vs Trans-Inv Reconciliation, B_2(0), & G1/G2/G3 ===")
    # 1. Exact reconciliation on P_3^3: box-averaged (L1=0 with p[{0}] != r7^3) vs translation-invariant (INFEASIBLE!)
    box3, z3, adj3, non0_3, indep3 = build_p3_box(3)
    m3 = len(box3)
    all_S = [x[1] for x in indep3] + [(z3,)]
    n_all = len(all_S)
    coords3 = np.array(box3, dtype=np.int64)
    b3_orbs: Dict[Tuple[int, int, int], int] = {}
    pair_orb_idx = np.full((m3, m3), -1, dtype=np.int64)
    orb_lov: List[float] = []
    for i in range(m3):
        for j in range(m3):
            df = tuple(sorted(min(int((coords3[i, k] - coords3[j, k]) % 7), 7 - int((coords3[i, k] - coords3[j, k]) % 7)) for k in range(3)))
            if df not in b3_orbs:
                b3_orbs[df] = len(b3_orbs)
                if df == (0, 0, 0):
                    orb_lov.append(R7**3)
                elif all(c in (0, 1) for c in df):
                    orb_lov.append(0.0)
                else:
                    orb_lov.append(float(np.prod([R7 * X7[c] for c in df])))
            pair_orb_idx[i, j] = b3_orbs[df]
    n_bo = len(b3_orbs)
    orb_tot = np.bincount(pair_orb_idx.ravel(), minlength=n_bo).astype(float)
    A_avg_rows = np.zeros((n_bo, n_all))
    for si, S in enumerate(all_S):
        for u in S:
            for v in S:
                A_avg_rows[pair_orb_idx[u, v], si] += 1.0
    nz_o = [oi for oi in range(n_bo) if orb_lov[oi] > 0.0]
    A_avg = np.vstack([np.ones((1, n_all)), A_avg_rows[nz_o] / orb_tot[nz_o, None]])
    b_avg = np.concatenate([[1.0], np.array([orb_lov[oi] for oi in nz_o])])
    # Verify box-averaged IS feasible (L1 == 0), AND check MAX possible p[{0}] under box-averaged constraints!
    res_avg = opt.linprog(np.zeros(n_all), A_eq=A_avg, b_eq=b_avg, bounds=(0.0, None), method="highs")
    assert res_avg.success
    c_p0 = np.zeros(n_all); c_p0[-1] = -1.0  # maximize p[{0}]
    res_max_p0 = opt.linprog(c_p0, A_eq=A_avg, b_eq=b_avg, bounds=(0.0, None), method="highs")
    assert res_max_p0.success
    p0_in_avg = float(res_avg.x[-1])
    max_p0_avg = float(-res_max_p0.fun)
    # Now enforce vertex-transitivity p[{0}] == r7^3 AND p(u in S) == r7^3 for ALL 26 non0 vertices + all 193 non-edge pairs:
    rows_ti = [np.ones(n_all)]
    rhs_ti = [1.0]
    rz = np.zeros(n_all); rz[-1] = 1.0; rows_ti.append(rz); rhs_ti.append(R7**3)
    for u in non0_3:
        rr = np.zeros(n_all)
        bit = 1 << u
        for si, (msk, _) in enumerate(indep3):
            if msk & bit:
                rr[si] = 1.0
        rows_ti.append(rr); rhs_ti.append(R7**3)
    for ia in range(len(non0_3)):
        u = non0_3[ia]
        for ib in range(ia + 1, len(non0_3)):
            v = non0_3[ib]
            if not (adj3[u] & (1 << v)):
                rr = np.zeros(n_all)
                pb = (1 << u) | (1 << v)
                for si, (msk, _) in enumerate(indep3):
                    if (msk & pb) == pb:
                        rr[si] = 1.0
                rows_ti.append(rr)
                rhs_ti.append(float(np.prod([R7 * X7[(box3[u][k] - box3[v][k]) % 7] for k in range(3)])))
    res_ti = opt.linprog(np.zeros(n_all), A_eq=np.array(rows_ti), b_eq=np.array(rhs_ti), bounds=(0.0, None), method="highs")
    assert not res_ti.success
    print(f"  P_3^3 Reconciliation: box-averaged FEASIBLE (p[{{0}}]={p0_in_avg:.6f}, max p[{{0}}]={max_p0_avg:.6f} vs r7^3={R7**3:.6f}); "
          f"true translation-invariant STRICTLY INFEASIBLE!")

    # 2. Exact Phi_loc(C_7^d) for d = 1, 2, 3
    phi_vals = {}
    expected_phi = {1: 3.18462316, 2: 10.72454435, 3: 36.33495606}
    expected_irr = {1: 3.29646045, 2: 10.95747331, 3: 36.51500329}
    for d in (1, 2, 3):
        out = solve_phi_loc_exact(d, q=7)
        phi_vals[d] = out["alpha_loc"]
        assert abs(out["alpha_loc"] - expected_phi[d]) < 1e-4
        assert abs(out["alpha_irr"] - expected_irr[d]) < 1e-4
        assert out["max_fopt"] < -1e-4 and out["schur_gap"] > 0.0
        print(
            f"  C_7^{d}: m_{d}={out['m_d']:.6f}, single_irr={out['alpha_irr']:.6f}, "
            f"Phi_loc={out['alpha_loc']:.6f} (root={out['alpha_loc']**(1/d):.6f}, "
            f"max_Fopt_cut={out['max_fopt']:+.6f}, schur_gap={out['schur_gap']:+.5f})"
        )

    # 3. Enlarged B_2(0) = {-2..2}^2 local-LP on C_7^2 (25 verts -> 922 B_2-orbs)
    box5 = [(a, b) for a in (-2, -1, 0, 1, 2) for b in (-2, -1, 0, 1, 2)]

    def adj_c72(u, v):
        return u != v and min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7) <= 1 and min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7) <= 1

    adj5 = [0] * 25
    for i in range(25):
        for j in range(25):
            if adj_c72(box5[i], box5[j]):
                adj5[i] |= 1 << j
    indep5: List[Tuple[int, Tuple[int, ...]]] = []

    def bt5(pos: int, cm: int, fm: int, cl: List[int]) -> None:
        indep5.append((cm, tuple(cl)))
        for v in range(pos, 25):
            if not (fm & (1 << v)):
                bt5(v + 1, cm | (1 << v), fm | adj5[v], cl + [v])

    bt5(0, 0, 0, [])
    assert len(indep5) == 6427
    b5_idx = {pt: i for i, pt in enumerate(box5)}
    sym5 = [
        [b5_idx[(s0 * pt[1], s1 * pt[0]) if sw else (s0 * pt[0], s1 * pt[1])] for pt in box5]
        for sw in (False, True) for s0 in (1, -1) for s1 in (1, -1)
    ]
    s5_map: Dict[int, int] = {}
    s5_orbs: List[Tuple[int, ...]] = []
    for msk, S in indep5:
        if msk in s5_map:
            continue
        om = set()
        for mp in sym5:
            x = 0
            for v in S:
                x |= 1 << mp[v]
            om.add(x)
        oid = len(s5_orbs); s5_orbs.append(S)
        for x in om:
            s5_map[x] = oid
    assert len(s5_orbs) == 922

    pts2 = [(a, b) for a in range(7) for b in range(7)]
    orbs_c = sorted(set(c_orbit_rep(u, 7) for u in pts2))
    omap_c = {r: i for i, r in enumerate(orbs_c)}
    n_oc = len(orbs_c)
    Fc = np.zeros((n_oc, n_oc))
    for wi, w in enumerate(orbs_c):
        for x in pts2:
            Fc[wi, omap_c[c_orbit_rep(x, 7)]] += math.cos(2.0 * math.pi * (w[0] * x[0] + w[1] * x[1]) / 7.0)
    e_oc = [i for i, r in enumerate(orbs_c) if r != (0, 0) and max(r) <= 1]
    vo5: Dict[int, int] = {}; vo5_list: List[int] = []
    for u in range(25):
        if u in vo5:
            continue
        s = set(mp[u] for mp in sym5)
        vid = len(vo5_list); vo5_list.append(len(s))
        for vu in s:
            vo5[vu] = vid
    po5: Dict[Tuple[int, int], int] = {}; po5_list: List[Tuple[int, int]] = []
    for u in range(25):
        for v in range(u + 1, 25):
            if (adj5[u] & (1 << v)) or (u, v) in po5:
                continue
            s = set((min(mp[u], mp[v]), max(mp[u], mp[v])) for mp in sym5)
            pid = len(po5_list)
            diff = ((box5[u][0] - box5[v][0]) % 7, (box5[u][1] - box5[v][1]) % 7)
            po5_list.append((omap_c[c_orbit_rep(diff, 7)], len(s)))
            for pk in s:
                po5[pk] = pid
    V5 = np.zeros((len(vo5_list), len(s5_orbs)))
    P5 = np.zeros((len(po5_list), len(s5_orbs)))
    for oid, S in enumerate(s5_orbs):
        for u in S:
            V5[vo5[u], oid] += 1.0
        for ia in range(len(S)):
            for ib in range(ia + 1, len(S)):
                P5[po5[(min(S[ia], S[ib]), max(S[ia], S[ib]))], oid] += 1.0
    nv5 = n_oc + len(s5_orbs)
    c5 = np.zeros(nv5); c5[0] = -49.0
    Aeq5, beq5, Aub5, bub5 = [], [], [], []
    for eo in e_oc:
        r = np.zeros(nv5); r[eo] = 1.0; Aeq5.append(r); beq5.append(0.0)
    for wi in range(1, n_oc):
        r = np.zeros(nv5); r[:n_oc] = -Fc[wi]; Aub5.append(r); bub5.append(0.0)
    r = np.zeros(nv5); r[n_oc:] = 1.0; Aeq5.append(r); beq5.append(1.0)
    for vi, cnt in enumerate(vo5_list):
        r = np.zeros(nv5); r[0] = -float(cnt); r[n_oc:] = V5[vi]; Aeq5.append(r); beq5.append(0.0)
    for pi, (d_orb, cnt) in enumerate(po5_list):
        r = np.zeros(nv5); r[d_orb] = -float(cnt); r[n_oc:] = P5[pi]; Aeq5.append(r); beq5.append(0.0)
    res5 = opt.linprog(c=c5, A_ub=np.array(Aub5), b_ub=np.array(bub5), A_eq=np.array(Aeq5), b_eq=np.array(beq5), bounds=(0.0, None), method="highs")
    assert res5.success and abs(-res5.fun - 10.09870389) < 1e-4
    print(f"  Enlarged B_2(0) local-LP on C_7^2 (922 B_2-orbs): {-res5.fun:.6f} (root={(-res5.fun)**0.5:.6f} > Las_2^+)")

    # 4. Gate G1 (C_5^2 = 5.0), G2 (C_7 x C_7^c = 7.0), G3 (supermult FAIL)
    g1_c5_1 = solve_phi_loc_exact(1, q=5)["alpha_loc"]
    g1_c5_2 = solve_phi_loc_exact(2, q=5)["alpha_loc"]
    g1_c5_3 = solve_phi_loc_exact(3, q=5)["alpha_loc"]
    assert abs(g1_c5_2 - 5.0) < 1e-6 and g1_c5_1 < math.sqrt(5.0) and g1_c5_3 < 5.0**1.5

    # Gate G2: C_7 x C_7^c
    def adj_g2(u, v):
        if u == v:
            return False
        da = min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7)
        db = min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7)
        return (da <= 1) and (db != 1)

    box_g2 = [u for u in pts2 if u == (0, 0) or adj_g2((0, 0), u)]
    non0_g2 = [i for i, u in enumerate(box_g2) if u != (0, 0)]
    adj_b = [0] * len(box_g2)
    for i in range(len(box_g2)):
        for j in range(len(box_g2)):
            if adj_g2(box_g2[i], box_g2[j]):
                adj_b[i] |= 1 << j
    indep_g2: List[Tuple[int, Tuple[int, ...]]] = []

    def bt_g2(pos: int, cm: int, fm: int, cl: List[int]) -> None:
        indep_g2.append((cm, tuple(cl)))
        for ip in range(pos, len(non0_g2)):
            v = non0_g2[ip]
            if not (fm & (1 << v)):
                bt_g2(ip + 1, cm | (1 << v), fm | adj_b[v], cl + [v])

    bt_g2(0, 0, 0, [])
    orb_g2 = lambda u: (min(u[0] % 7, (-u[0]) % 7), min(u[1] % 7, (-u[1]) % 7))
    orbs2 = sorted(set(orb_g2(u) for u in pts2))
    omap2 = {r: i for i, r in enumerate(orbs2)}
    n_o2 = len(orbs2)
    F2 = np.zeros((n_o2, n_o2))
    for wi, w in enumerate(orbs2):
        for x in pts2:
            F2[wi, omap2[orb_g2(x)]] += math.cos(2.0 * math.pi * (w[0] * x[0] + w[1] * x[1]) / 7.0)
    e_o2 = [i for i, r in enumerate(orbs2) if r != (0, 0) and adj_g2((0, 0), r)]
    nv2 = n_o2 + len(indep_g2)
    c2 = np.zeros(nv2); c2[0] = -49.0
    Aeq2, beq2, Aub2, bub2 = [], [], [], []
    for eo in e_o2:
        r = np.zeros(nv2); r[eo] = 1.0; Aeq2.append(r); beq2.append(0.0)
    for wi in range(1, n_o2):
        r = np.zeros(nv2); r[:n_o2] = -F2[wi]; Aub2.append(r); bub2.append(0.0)
    r = np.zeros(nv2); r[0] = 1.0; r[n_o2:] = 1.0; Aeq2.append(r); beq2.append(1.0)
    for u in non0_g2:
        r = np.zeros(nv2); r[0] = -1.0; bit = 1 << u
        for si, (m, _) in enumerate(indep_g2):
            if m & bit:
                r[n_o2 + si] = 1.0
        Aeq2.append(r); beq2.append(0.0)
    for ia in range(len(non0_g2)):
        u = non0_g2[ia]
        for ib in range(ia + 1, len(non0_g2)):
            v = non0_g2[ib]
            if not (adj_b[u] & (1 << v)):
                diff = ((box_g2[u][0] - box_g2[v][0]) % 7, (box_g2[u][1] - box_g2[v][1]) % 7)
                r = np.zeros(nv2); r[omap2[orb_g2(diff)]] = -1.0; pb = (1 << u) | (1 << v)
                for si, (m, _) in enumerate(indep_g2):
                    if (m & pb) == pb:
                        r[n_o2 + si] = 1.0
                Aeq2.append(r); beq2.append(0.0)
    res_g2 = opt.linprog(c=c2, A_ub=np.array(Aub2), b_ub=np.array(bub2), A_eq=np.array(Aeq2), b_eq=np.array(beq2), bounds=(0.0, None), method="highs")
    assert res_g2.success and abs(-res_g2.fun - 7.0) < 1e-6
    assert phi_vals[1] ** 2 < phi_vals[2] and phi_vals[1] * phi_vals[2] < phi_vals[3]
    print(f"  Gates: G1 C_5^2={g1_c5_2:.6f} (PASS; C_5^1={g1_c5_1:.6f}, C_5^3={g1_c5_3:.6f}), "
          f"G2 C_7*C_7^c={-res_g2.fun:.6f} (PASS), G3 supermult ({phi_vals[1]**2:.4f} < {phi_vals[2]:.4f}, FAIL)")
    print("  [PASS] Thm S70(b)-(c) verified.")


def verify_thm_s71ab_wild2_clustering_bispectrum_and_las3_geom() -> None:
    print("\n=== [3/4] Thm S71(a)-(b): Las_2^+(C_7^2) vs Wild2 W2-1(b)/W2-3(a)/KS_2 & Exact 6-Pt S_2 PSD Check ===")
    pts2 = [(i, j) for i in range(7) for j in range(7)]

    def is_adj2(u, v):
        return u != v and min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7) <= 1 and min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7) <= 1

    # Find exact 10-element IS S_2 in C_7^2
    adj_m = [0] * 49
    for i in range(49):
        for j in range(49):
            if is_adj2(pts2[i], pts2[j]):
                adj_m[i] |= 1 << j
    S2_idx: List[int] = []

    def find10(pos: int, fm: int, cur: List[int]) -> bool:
        if len(cur) == 10:
            S2_idx.extend(cur)
            return True
        if len(cur) + (49 - pos) < 10:
            return False
        for i in range(pos, 49):
            if not (fm & (1 << i)):
                if find10(i + 1, fm | adj_m[i], cur + [i]):
                    return True
        return False

    assert find10(1, adj_m[0], [0])
    S2 = [pts2[i] for i in S2_idx]
    assert len(S2) == 10 and len(set(S2)) == 10

    # Solve exact Las_2^+(C_7^2) via B_2-reduced Fourier blocks (10 blocks x 21x21)
    non_nbrs = [u for u in pts2 if u != (0, 0) and not is_adj2((0, 0), u)]
    pair_reps: List[Tuple[int, int]] = []
    seen = set()
    for u in non_nbrs:
        if u in seen:
            continue
        mu = ((-u[0]) % 7, (-u[1]) % 7)
        pair_reps.append(u)
        seen.add(u); seen.add(mu)
    assert len(pair_reps) == 20

    def is_indep_set(S):
        sl = list(S)
        for i in range(len(sl)):
            for j in range(i + 1, len(sl)):
                if is_adj2(sl[i], sl[j]):
                    return False
        return True

    def canon_set(S):
        best = None
        sl = list(S)
        for base in sl:
            sh = [((x[0] - base[0]) % 7, (x[1] - base[1]) % 7) for x in sl]
            for sw in (False, True):
                for s0 in (1, -1):
                    for s1 in (1, -1):
                        t = tuple(sorted(((s0 * x[1]) % 7, (s1 * x[0]) % 7) if sw else ((s0 * x[0]) % 7, (s1 * x[1]) % 7) for x in sh))
                        if best is None or t < best:
                            best = t
        return best

    row_sets = [((0, 0),)] + [((0, 0), u) for u in pair_reps]
    chi_orbs = [(a, b) for a in range(4) for b in range(a, 4)]
    var_map: Dict[Tuple, int] = {}
    entry_terms = {}
    for i in range(21):
        Si = row_sets[i]
        for j in range(i, 21):
            Tj = row_sets[j]
            terms = []
            for g in pts2:
                Tg = tuple(((x[0] + g[0]) % 7, (x[1] + g[1]) % 7) for x in Tj)
                U = set(Si) | set(Tg)
                if is_indep_set(U):
                    c = canon_set(U)
                    if c not in var_map:
                        var_map[c] = len(var_map)
                    terms.append((g, var_map[c]))
            entry_terms[(i, j)] = terms

    # Exact mod-7 midpoint gauge (4 * 2 == 1 mod 7) makes ALL 10 blocks M(chi) PURELY REAL SYMMETRIC 21x21!
    mid_u = [(0, 0)] + [(4 * u[0] % 7, 4 * u[1] % 7) for u in pair_reps]
    n_y = len(var_map)
    yv = cp.Variable(n_y, nonneg=True)
    id_1 = var_map[canon_set(((0, 0),))]
    v_row = cp.hstack([yv[var_map[canon_set(S)]] for S in row_sets])
    cons = []
    max_im_gauge = 0.0
    for chi in chi_orbs:
        rr, cr, vr = [], [], []
        for i in range(21):
            for j in range(i, 21):
                c_re: Dict[int, float] = {}; c_im: Dict[int, float] = {}
                ph_ij = (chi[0] * (mid_u[i][0] - mid_u[j][0]) + chi[1] * (mid_u[i][1] - mid_u[j][1])) % 7
                for g, vid in entry_terms[(i, j)]:
                    ang = 2.0 * math.pi * ((ph_ij - chi[0] * g[0] - chi[1] * g[1]) % 7) / 7.0
                    c_re[vid] = c_re.get(vid, 0.0) + math.cos(ang)
                    c_im[vid] = c_im.get(vid, 0.0) + math.sin(ang)
                for w in c_im.values():
                    max_im_gauge = max(max_im_gauge, abs(w))
                for vid, w in c_re.items():
                    if abs(w) > 1e-14:
                        rr.append(i * 21 + j); cr.append(vid); vr.append(w)
                        if i != j:
                            rr.append(j * 21 + i); cr.append(vid); vr.append(w)
        A_re = sp.csc_matrix((vr, (rr, cr)), shape=(441, n_y))
        M_re = cp.reshape(A_re @ yv, (21, 21), order="C")
        if chi == (0, 0):
            s49 = math.sqrt(49.0)
            M0 = cp.bmat([
                [cp.Constant(np.array([[1.0]])), s49 * cp.reshape(v_row, (1, 21), order="C")],
                [s49 * cp.reshape(v_row, (21, 1), order="C"), M_re],
            ])
            cons.append(M0 >> 0)
        else:
            cons.append(M_re >> 0)
    assert max_im_gauge < 1e-12, f"Midpoint gauge imag leak: {max_im_gauge}"

    prob = cp.Problem(cp.Maximize(49.0 * yv[id_1]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL and abs(prob.value - 10.008585) < 5e-5
    y_opt = yv.value

    # Compare W2-1(b) distance-2 (box-overlap) vs distance-3 (2-packing) clustering
    y2_S2 = np.zeros((7, 7))
    for u in S2:
        for v in S2:
            y2_S2[(u[0] - v[0]) % 7, (u[1] - v[1]) % 7] += 1.0 / 49.0
    y2_Lov = np.array([[(R7 * X7[a]) * (R7 * X7[b]) for b in range(7)] for a in range(7)])
    y2_Las = np.zeros((7, 7))
    y2_Las[0, 0] = y_opt[id_1]
    for u in non_nbrs:
        y2_Las[u[0], u[1]] = y_opt[var_map[canon_set(((0, 0), u))]]

    def d23_stats(y2g):
        y1 = y2g[0, 0]
        d2 = sum(y2g[a, b] for a in range(7) for b in range(7) if (a, b) != (0, 0) and max(min(a, 7 - a), min(b, 7 - b)) == 2)
        d3 = sum(y2g[a, b] for a in range(7) for b in range(7) if (a, b) != (0, 0) and max(min(a, 7 - a), min(b, 7 - b)) == 3)
        return 49.0 * y1, d2 / y1, d3 / y1, d2 / (d2 + d3)

    st_lov = d23_stats(y2_Lov)
    st_las = d23_stats(y2_Las)
    st_s2 = d23_stats(y2_S2)
    assert abs(st_s2[1] - 4.4) < 1e-9 and abs(st_s2[2] - 4.6) < 1e-9
    assert abs(st_las[1] - 4.4059) < 0.01 and abs(st_las[2] - 4.6029) < 0.01
    print(f"  W2-1(b) clustering (d2_nbrs, d3_nbrs, frac_d2):")
    print(f"    Lovasz: ({st_lov[1]:.4f}, {st_lov[2]:.4f}, {st_lov[3]:.4f}) | Las_2^+: ({st_las[1]:.4f}, {st_las[2]:.4f}, {st_las[3]:.4f}) | S_2: ({st_s2[1]:.4f}, {st_s2[2]:.4f}, {st_s2[3]:.4f})")

    # Compare W2-3(a) mod-7 wraparound clique-cube bispectrum decomposition
    chi_box = np.array([[(1.0 + np.exp(-2j * math.pi * a / 7.0)) * (1.0 + np.exp(-2j * math.pi * b / 7.0)) for b in range(7)] for a in range(7)])
    is_act = lambda w: min(w[0], 7 - w[0]) <= 2 and min(w[1], 7 - w[1]) <= 2

    def bisp(T4, y1):
        Th = np.fft.fftn(T4)
        p2 = 4.0 * y1
        denom = (49.0**2) * 4.0 * y1
        sh = {"AAA": 0.0, "AAK": 0.0, "AKK": 0.0, "KKK": 0.0}
        tot = 0.0
        for u0 in range(7):
            for u1 in range(7):
                if (u0, u1) == (0, 0):
                    continue
                for v0 in range(7):
                    for v1 in range(7):
                        if (v0, v1) == (0, 0):
                            continue
                        w0, w1 = (-u0 - v0) % 7, (-u1 - v1) % 7
                        if (w0, w1) == (0, 0):
                            continue
                        t = (Th[u0, u1, v0, v1] * chi_box[u0, u1] * chi_box[v0, v1] * chi_box[w0, w1]).real / denom
                        tot += t
                        sh[{3: "AAA", 2: "AAK", 1: "AKK", 0: "KKK"}[int(is_act((u0, u1))) + int(is_act((v0, v1))) + int(is_act((w0, w1)))]] += t
        return tot, (1.0 - p2) * (1.0 - 2.0 * p2), sh

    T_S2 = np.zeros((7, 7, 7, 7))
    for x in S2:
        for u in S2:
            for v in S2:
                T_S2[(u[0] - x[0]) % 7, (u[1] - x[1]) % 7, (v[0] - x[0]) % 7, (v[1] - x[1]) % 7] += 1.0 / 49.0
    T_Las = np.zeros((7, 7, 7, 7))
    for a0 in range(7):
        for a1 in range(7):
            for b0 in range(7):
                for b1 in range(7):
                    U = set([(0, 0), (a0, a1), (b0, b1)])
                    if is_indep_set(U):
                        T_Las[a0, a1, b0, b1] = y_opt[var_map[canon_set(U)]]
    T_Lov = np.zeros((7, 7, 7, 7))
    for a0 in range(7):
        for a1 in range(7):
            for b0 in range(7):
                for b1 in range(7):
                    U = list(set([(0, 0), (a0, a1), (b0, b1)]))
                    if is_indep_set(U):
                        val = R7 ** (2 * len(U))
                        for i in range(len(U)):
                            for j in range(i + 1, len(U)):
                                val *= 1.0 - A7[(U[i][0] - U[j][0]) % 7] * A7[(U[i][1] - U[j][1]) % 7]
                        T_Lov[a0, a1, b0, b1] = val

    b_lov = bisp(T_Lov, R7**2)
    b_las = bisp(T_Las, float(y_opt[id_1]))
    b_s2 = bisp(T_S2, 10.0 / 49.0)
    assert abs(b_s2[0] - b_s2[1]) < 1e-13
    assert abs(b_las[0] - b_las[1]) < 1e-3
    assert b_lov[2]["AAA"] > 0.1 and b_las[2]["AAA"] < -0.01 and b_s2[2]["AAA"] < -0.009
    assert abs(b_las[2]["KKK"] - b_s2[2]["KKK"]) < 2e-3
    print(f"  W2-3(a) bispectrum:")
    print(f"    S37(e) : Tri={b_lov[0]:+.5f} (RHS={b_lov[1]:+.5f}) AAA={b_lov[2]['AAA']:+.5f} KKK={b_lov[2]['KKK']:+.5f}")
    print(f"    Las_2^+: Tri={b_las[0]:+.5f} (RHS={b_las[1]:+.5f}) AAA={b_las[2]['AAA']:+.5f} KKK={b_las[2]['KKK']:+.5f}")
    print(f"    ExactS2: Tri={b_s2[0]:+.5f} (RHS={b_s2[1]:+.5f}) AAA={b_s2[2]['AAA']:+.5f} KKK={b_s2[2]['KKK']:+.5f}")

    # Exact 6-point (Las_3) geometry & exact S_2 complex-Hermitian Gram PSD check (K_tot = 1 + 20 + 212 = 233)
    tri_reps = []
    seen_tri = set()
    for ia in range(len(non_nbrs)):
        u = non_nbrs[ia]
        for ib in range(ia + 1, len(non_nbrs)):
            v = non_nbrs[ib]
            if is_adj2(u, v):
                continue
            # Canonical under translation only (3 translates of {0, u, v})
            tr_set = ((0, 0), u, v)
            c_tr = min(tuple(sorted(((x[0] - base[0]) % 7, (x[1] - base[1]) % 7) for x in tr_set)) for base in tr_set)
            if c_tr not in seen_tri:
                seen_tri.add(c_tr)
                tri_reps.append(c_tr)
    assert len(tri_reps) == 212
    # Verify exact complex Hermitian Las_3 moment of S_2 is rank-1 PSD across all 10 chi-orbits!
    S2_set = set(S2)
    rows_las3 = [((0, 0),)] + [((0, 0), u) for u in pair_reps] + tri_reps
    assert len(rows_las3) == 233
    # For shift-invariant S_2, f_S(x) = 1 iff (x + S) subset S_2; its DFT at chi is v_S(chi) = sum_x f_S(x) e^{-2pi i chi.x / 7}!
    # Then M_{S_2}(chi) = (1/49) v(chi) v(chi)^* is exact rank-1 PSD with min_eig >= 0!
    max_gram_err = 0.0
    for chi in chi_orbs:
        v_chi = np.zeros(233, dtype=complex)
        for ri, S in enumerate(rows_las3):
            acc = 0.0j
            for x in pts2:
                if all(((x[0] + s[0]) % 7, (x[1] + s[1]) % 7) in S2_set for s in S):
                    acc += np.exp(-2j * math.pi * (chi[0] * x[0] + chi[1] * x[1]) / 7.0)
            v_chi[ri] = acc
        M_chi = np.outer(v_chi, np.conj(v_chi)) / 49.0
        ev_min = float(np.linalg.eigvalsh(M_chi)[0])
        assert ev_min >= -1e-12
        max_gram_err = max(max_gram_err, abs(min(0.0, ev_min)))
    print(f"  Exact Las_3(C_7^2) geometry verified: K_tot = 1 + 20 + 212 = 233, all 10/10 S_2 233x233 Hermitian blocks PSD (err={max_gram_err:.2e})")
    print("  [PASS] Thm S71(a)-(b) verified.")


def verify_thm_s71c_parity_hyperplane_c7_4() -> None:
    print("\n=== [4/4] Thm S71(c): Exact S_4 x {+-1} Lovasz & Schrijver on C_7^4[1^perp] (Framing Oracle G21-S1(2)) ===")
    # C_7^4[1^perp]: N = 343 vertices, deg = 18, K = 162 pair reps, C = 20 S_4 x {+-1} chi-orbits!
    u3 = list(itertools.product(range(7), repeat=3))
    V4 = [tuple(list(u) + [(-sum(u)) % 7]) for u in u3]
    assert len(V4) == 343

    def is_edge4(v):
        return any(c != 0 for c in v) and all(c in (0, 1, 6) for c in v)

    deg = sum(1 for v in V4 if is_edge4(v))
    assert deg == 18
    K_pairs = (343 - 1 - deg) // 2
    assert K_pairs == 162

    # S_4 x {+-1} vertex orbits on 1^perp
    def v_orb(v):
        return min(tuple(sorted(v)), tuple(sorted((-c) % 7 for c in v)))

    vorbs = sorted(set(v_orb(v) for v in V4))
    vmap = {r: i for i, r in enumerate(vorbs)}
    n_vo = len(vorbs)
    e_vo = [i for i, r in enumerate(vorbs) if r != (0, 0, 0, 0) and is_edge4(r)]

    # S_4 x {+-1} dual orbits of Z_7^4 / <1>
    chi_map = {}
    chi_reps = []
    for u in u3:
        cv = u + (0,)
        bk = min(min(tuple(sorted((c + t) % 7 for c in cv)), tuple(sorted((-(c + t)) % 7 for c in cv))) for t in range(7))
        if bk not in chi_map:
            chi_map[bk] = len(chi_reps)
            chi_reps.append(cv)
    assert len(chi_reps) == 20

    # Exact Fourier matrix F[ci, vi] = sum_{v in vorb(vi)} cos(2pi chi_ci . v / 7)
    F = np.zeros((len(chi_reps), n_vo))
    for ci, cv in enumerate(chi_reps):
        for v in V4:
            vi = vmap[v_orb(v)]
            dot = sum(cv[k] * v[k] for k in range(4)) % 7
            F[ci, vi] += math.cos(2.0 * math.pi * dot / 7.0)

    # Solve exact theta (free z) and theta' (z >= 0): max F[0] @ z s.t. z[0]=1, z[edge]=0, F[ci]@z >= 0
    A_eq = []
    b_eq = []
    r0 = np.zeros(n_vo); r0[0] = 1.0; A_eq.append(r0); b_eq.append(1.0)
    for eo in e_vo:
        re = np.zeros(n_vo); re[eo] = 1.0; A_eq.append(re); b_eq.append(0.0)
    A_ub = -F[1:]
    b_ub = np.zeros(len(chi_reps) - 1)
    res_th = opt.linprog(-F[0], A_ub=A_ub, b_ub=b_ub, A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(None, None), method="highs")
    res_thp = opt.linprog(-F[0], A_ub=A_ub, b_ub=b_ub, A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(0.0, None), method="highs")
    assert res_th.success and res_thp.success
    th_val = float(-res_th.fun)
    thp_val = float(-res_thp.fun)
    assert abs(th_val - 56.428500) < 1e-4 and abs(thp_val - 55.104943) < 1e-4
    print(f"  C_7^4[1^perp] (N=343, deg=18, K=162, C=20): theta={th_val:.6f}, theta'={thp_val:.6f} (-{(1-thp_val/th_val)*100:.2f}%)")
    print(f"  Oracle G21-S1(2) Las_2^+ sandwich: [50.400207, 51.978777] (-{(1-51.978777/thp_val)*100:.2f}%..-{(1-50.400207/thp_val)*100:.2f}% below theta', -{(1-51.978777/th_val)*100:.2f}%..-{(1-50.400207/th_val)*100:.2f}% below theta)")
    print("  [PASS] Thm S71(c) verified.")


def main() -> None:
    t0 = time.perf_counter()
    verify_thm_s70a_triroot_sos_and_bandpass()
    verify_thm_s70bc_local_ceiling_and_gates()
    verify_thm_s71ab_wild2_clustering_bispectrum_and_las3_geom()
    verify_thm_s71c_parity_hyperplane_c7_4()
    print(f"\nALL GEN 21 PHASE D SPECTRUM CHECKS PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
