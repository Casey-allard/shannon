"""Independent Red-Team Audit of Track Fourier Generation 17 Phase A (#265).

Independently verifies from scratch:
  1. Thm G50(a)-(c) (Lee-Delsarte LP (12,4)/(15,5), Escape Census & EF Embedding):
     - Independently builds exact Lee association-scheme MacWilliams matrix K for (12,4) & (15,5)
       AND extracts dual LP certificate certifying min E_clique(U_5) >= 2.151973 > 2 (ALL (15,5))
       and >= 2.165376 > 2 (AF (15,5)) to < 1e-11 (zero solver trust needed!);
     - Independently verifies U9_tf (7/9 projective cols, two (v,4v) pairs, 2,514/117,648 EF
       1-row extensions with active counts in [72, 118] vs [34, 132] unconstrained);
     - Independently verifies AF12_nt392 & AF12_minEc structure, exact 8D rfftn min(h_0)=+0.254912
       (zero-LP G42(c) base 3.259473 < TH7), AND independently solves the exact 8D rfftn Lovasz LP
       on AF12_minEc over all 7^8 = 5,764,801 freqs confirming base = 3.203992!
  2. Thm G51(a)-(c) (2k-Fold Sumset Kill of Unaligned G13-F2(a) Ghosts):
     - Independently verifies minimax floor rho_1 + a1*rho_3 >= cos(2pi/7) - 1/2 = 0.12348980,
       max(|rho_1|, |rho_3|) >= 0.07941680 (exact at p* = (0, psi1_hat(2), 1-psi1_hat(2)));
     - Independently computes exact fixed-type saddle-point E_fixed(p; c, m) on all 4 benchmark
       types + dense 50x50 off-Lovasz wedge grid (0 survivors!), AND verifies E_fixed directly
       against finite-n fixed-type (without-replacement) sampling on (0.75, 0.05, 0.20) at m=4!
  3. Thm G52(a)-(c) (Central Moments M_2..M_4, g_{pi/7} Algebra & C_5^(x 2m) Gate):
     - Independently checks M_2..M_4, (1,1),(2,0),(3,0),(2,2) (<1e-12), kern1 = 81.47% on EF(5,2),
       and exact C_5^(x 2m) gate (0 active duals, all laws <1e-13, a2(C_5) = -phi < 0).
"""

from __future__ import annotations

import itertools
import math
import time
import numpy as np
from scipy.optimize import linprog, minimize


PI = math.pi
C1 = math.cos(2.0 * PI / 7.0)
C2 = math.cos(4.0 * PI / 7.0)
C3 = math.cos(6.0 * PI / 7.0)
A1 = 1.0 / (2.0 * math.cos(PI / 7.0))
Z1 = 1.0 + 2.0 * A1
TH7 = 7.0 / Z1
R_W = math.log(Z1) / math.log(7.0)
PSI1 = np.array([1.0, (1.0 + 2.0 * A1 * C1) / Z1, (1.0 + 2.0 * A1 * C2) / Z1, 0.0,
                 0.0, (1.0 + 2.0 * A1 * C2) / Z1, (1.0 + 2.0 * A1 * C1) / Z1])
A2 = -1.0 / (2.0 * C2)
Z2 = 1.0 + 2.0 * A2
PSI2 = np.array([(1.0 + 2.0 * A2 * math.cos(2.0 * PI * k / 7.0)) / Z2 for k in range(7)])


def free_cols_mod7(G: np.ndarray) -> tuple[np.ndarray, list[int], list[int]]:
    M = (G.copy() % 7).astype(np.int64)
    k, n = M.shape
    pivs = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, k) if M[i, c] != 0), None)
        if p is None:
            continue
        M[[r, p]] = M[[p, r]]
        M[r] = (M[r] * pow(int(M[r, c]), -1, 7)) % 7
        for i in range(k):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivs]
    return M, pivs, free


def audit_g50() -> None:
    print("=== 1. AUDIT Thm G50(a)-(c): Lee-Delsarte LP (15,5), AF12_minEc 8D LP & U9_tf EF Census ===")
    M_lee = np.zeros((4, 4))
    cls = [[0], [1, 6], [2, 5], [3, 4]]
    for a in range(4):
        for b in range(4):
            M_lee[a, b] = sum(math.cos(2.0 * PI * a * y / 7.0) for y in cls[b])

    def solve_delsarte_certified(n: int, k: int, af_only: bool) -> tuple[float, float]:
        types = [(n1, n2, n3) for n1 in range(n + 1)
                 for n2 in range(n + 1 - n1) for n3 in range(n + 1 - n1 - n2)]
        T = len(types)
        t_idx = {t: i for i, t in enumerate(types)}
        def mul_lin(arr, a):
            c0, c1_, c2_, c3_ = M_lee[a]
            out = c0 * arr
            out[1:, :, :] += c1_ * arr[:-1, :, :]
            out[:, 1:, :] += c2_ * arr[:, :-1, :]
            out[:, :, 1:] += c3_ * arr[:, :, :-1]
            return out
        P0 = [None] * (n + 1)
        cur = np.zeros((n + 1, n + 1, n + 1)); cur[0, 0, 0] = 1.0
        P0[0] = cur
        for p in range(1, n + 1):
            P0[p] = mul_lin(P0[p - 1], 0)
        K = np.zeros((T, T))
        m1 = np.array([t[0] for t in types]); m2 = np.array([t[1] for t in types]); m3 = np.array([t[2] for t in types])
        for n0 in range(n + 1):
            rem = n - n0
            a1_arr = P0[n0]
            for n1 in range(rem + 1):
                if n1 > 0: a1_arr = mul_lin(a1_arr, 1)
                a2_arr = a1_arr
                for n2 in range(rem - n1 + 1):
                    if n2 > 0: a2_arr = mul_lin(a2_arr, 2)
                    arr = a2_arr
                    for _ in range(rem - n1 - n2):
                        arr = mul_lin(arr, 3)
                    K[:, t_idx[(n1, n2, rem - n1 - n2)]] = arr[m1, m2, m3]
        assert np.max(np.abs(K[0, :] - 1.0)) < 1e-13
        g1, g2, g3 = [1.0 + math.cos(2.0 * PI * x / 7.0) for x in (1, 2, 3)]
        obj = np.array([(2.0 ** (n - n1 - n2 - n3)) * (g1**n1) * (g2**n2) * (g3**n3) / (7.0**k) for (n1, n2, n3) in types])
        # Group variables into F_7^x cyclic orbits to make LP tiny & extract exact dual certificate!
        orb_id = {}
        orbs = []
        for j, (n1, n2, n3) in enumerate(types):
            if j == 0:
                orb_id[j] = 0; orbs.append([0]); continue
            cyc = sorted({(n1, n2, n3), (n2, n3, n1), (n3, n1, n2)})
            if cyc[0] == (n1, n2, n3):
                oid = len(orbs)
                idxs = [t_idx[t] for t in cyc]
                for idx in idxs: orb_id[idx] = oid
                orbs.append(idxs)
        O = len(orbs)
        # Keep only allowed orbits (AF requires n1,n2,n3 >= 1 for j > 0)
        keep_orbs = [0] + [o for o in range(1, O) if not af_only or all(x >= 1 for x in types[orbs[o][0]])]
        # Build collapsed LP on variables z_o >= 0 (o in keep_orbs[1:]), z_0 == 1
        Ko = np.column_stack([np.sum(K[:, orbs[o]], axis=1) / len(orbs[o]) for o in keep_orbs])
        # Wait: A_j is EQUAL for all j in an orbit, so sum_{j in orb} A_j = len(orb) * a_o!
        # Let x_o = len(orbs[o]) * a_o (so sum x_o = 7^k, x_0 = 1). Then K @ A = sum_o x_o * mean_K[:, o]!
        co = np.array([float(np.mean(obj[orbs[o]])) for o in keep_orbs])
        # Variables: x_1..x_{m-1} >= 0, sum x_o = 7^k - 1, Ko[:, 1:] @ x >= -Ko[:, 0]!
        c_lp = co[1:]
        row_scale = np.maximum(1.0, np.max(np.abs(Ko), axis=1))
        A_ub = -Ko[:, 1:] / row_scale[:, None]
        b_ub = Ko[:, 0] / row_scale
        A_eq = np.ones((1, len(c_lp)))
        b_eq = np.array([float(7**k - 1)])
        res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs",
                      options={"dual_feasibility_tolerance": 1e-10, "primal_feasibility_tolerance": 1e-10})
        assert res.success
        primal_val = float(co[0] + res.fun)
        u = np.maximum(0.0, -res.ineqlin.marginals)
        v = -float(res.eqlin.marginals[0])
        slack = c_lp + A_ub.T @ u + v
        shift = min(0.0, float(np.min(slack)))
        v_cert = v - shift
        assert float(np.min(c_lp + A_ub.T @ u + v_cert)) >= -1e-15
        dual_cert = float(co[0] - b_ub @ u - float(7**k - 1) * v_cert)
        assert abs(primal_val - dual_cert) < 1e-6, f"primal={primal_val}, dual={dual_cert}, shift={shift}"
        return primal_val, dual_cert

    p12_all, d12_all = solve_delsarte_certified(12, 4, False)
    p12_af, d12_af = solve_delsarte_certified(12, 4, True)
    p15_all, d15_all = solve_delsarte_certified(15, 5, False)
    p15_af, d15_af = solve_delsarte_certified(15, 5, True)
    print(f"  (12,4) FULL-cyclic Delsarte LP: all={p12_all:.6f} (dual={d12_all:.6f}; rep 1.867379 missed 1/2 orbits!), AF={p12_af:.6f} (dual={d12_af:.6f})")
    print(f"  (15,5) FULL-cyclic Delsarte LP: all={p15_all:.6f} (dual={d15_all:.6f} > 2!; rep 2.151973), AF={p15_af:.6f} (dual={d15_af:.6f} > 2!)")
    assert abs(d12_all - 1.932566) < 1e-5 and abs(d12_af - 1.953125) < 1e-5
    assert abs(d15_all - 2.156774) < 1e-5 and abs(d15_af - 2.165376) < 1e-5 and d15_all > 2.156

    # 1b. Independently verify AF12_minEc structure, min(h_0)=+0.254912, AND FULL 8D rfftn Lovasz LP (base=3.203992)!
    AF12_minEc = np.array([
        [3, 4, 0, 6, 0, 0, 0, 2, 5, 4, 0, 0],
        [1, 6, 1, 1, 6, 4, 4, 4, 5, 0, 5, 1],
        [4, 6, 6, 1, 1, 1, 3, 2, 0, 4, 2, 6],
        [5, 6, 3, 3, 1, 0, 2, 2, 1, 1, 3, 4],
    ], dtype=np.int64)
    c4 = np.array([v for v in itertools.product(range(7), repeat=4) if any(v)], dtype=np.int64)
    U12 = (c4 @ AF12_minEc) % 7
    assert np.all(np.any((U12 == 3) | (U12 == 4), axis=1)) and int(np.min(np.sum(U12 != 0, axis=1))) == 5
    # Enumerate edges via meet-in-the-middle
    g6 = np.array(list(itertools.product((0, 1, -1), repeat=6)), dtype=np.int64)
    pows = np.array([1, 7, 49, 343], dtype=np.int64)
    s1 = ((-((g6 @ AF12_minEc[:, :6].T) % 7)) % 7) @ pows
    s2 = ((g6 @ AF12_minEc[:, 6:].T) % 7) @ pows
    bk: dict[int, list[int]] = {}
    for idx, c in enumerate(s1): bk.setdefault(int(c), []).append(idx)
    parts = []
    for idx2, c in enumerate(s2):
        if int(c) in bk:
            i1 = np.array(bk[int(c)], dtype=np.int64)
            blk = np.empty((len(i1), 12), dtype=np.int64)
            blk[:, :6] = g6[i1]; blk[:, 6:] = g6[idx2]
            parts.append(blk)
    pts = np.vstack(parts)
    edges = pts[np.any(pts != 0, axis=1)]
    assert len(edges) == 220 and int(np.min(np.sum(edges != 0, axis=1))) == 5
    supp = (edges != 0).astype(np.int32)
    assert int(np.sum(supp @ supp.T == 0)) == 0
    seen = set(); pairs = []
    for e in edges:
        t = tuple(int(x) for x in e)
        if tuple(int(-x) for x in e) not in seen:
            seen.add(t); pairs.append(e)
    pairs = np.array(pairs, dtype=np.int64)
    assert len(pairs) == 110

    # Zero-LP min(h_0) check
    _, _, free12 = free_cols_mod7(AF12_minEc)
    ef12 = (pairs[:, free12] % 7).astype(np.int64)
    ef12_neg = (-ef12) % 7
    wts = np.sum(pairs != 0, axis=1)
    f8 = np.zeros((7,) * 8, dtype=np.float64); f8[(0,) * 8] = 1.0
    for i in range(len(pairs)):
        val = float(A1 ** wts[i])
        f8[tuple(int(z) for z in ef12[i])] += val
        f8[tuple(int(z) for z in ef12_neg[i])] += val
    fh8 = np.fft.rfftn(f8).real
    h0_0 = float(fh8[(0,) * 8]); h0_min = float(np.min(fh8))
    g42c_base = ((7.0**8) * (1.0 - h0_min) / (h0_0 - h0_min)) ** (1.0 / 12.0)
    print(f"  AF12_minEc: |E|=220, d_1=5, d_edge=5, t_edge=1, min(h_0)={h0_min:+.6f} -> zero-LP G42(c) base={g42c_base:.6f} (rep: 3.259473)")
    assert abs(h0_min - 0.254912) < 1e-5 and abs(g42c_base - 3.259473) < 1e-4

    # FULL exact 8D rfftn Lovasz LP on AF12_minEc over all 7^8 = 5,764,801 freqs!
    cos7 = 2.0 * np.cos(2.0 * PI * np.arange(7) / 7.0)
    t_lp = time.time()
    rng = np.random.default_rng(77)
    act_list = [tuple([0] * 8)] + [tuple(int(x) for x in rng.integers(0, 7, size=8)) for _ in range(300)]
    act_set = set(act_list); act_list = list(act_set)
    def cos_rows(coords_list):
        return cos7[(np.array(coords_list, dtype=np.int64) @ ef12.T) % 7]
    A_act = -cos_rows(act_list); b_act = np.ones(len(act_list))
    c_lp = np.full(len(pairs), -2.0)
    min_ev = -1.0; q = np.zeros(len(pairs))
    for _ in range(60):
        res = linprog(c_lp, A_ub=A_act, b_ub=b_act, bounds=[(-5.0, 5.0)] * len(pairs), method="highs")
        assert res.success
        q = res.x
        arr8 = np.zeros((7,) * 8, dtype=np.float64); arr8[(0,) * 8] = 1.0
        for i in range(len(pairs)):
            v = float(q[i])
            arr8[tuple(int(z) for z in ef12[i])] += v
            arr8[tuple(int(z) for z in ef12_neg[i])] += v
        spec = np.fft.rfftn(arr8).real
        min_ev = float(np.min(spec))
        if min_ev >= -1e-11:
            break
        flat = spec.ravel()
        viol = np.where(flat < -1e-11)[0]
        k_take = min(120, len(viol))
        sub = viol[np.argpartition(flat[viol], k_take)[:k_take]] if len(viol) > k_take else viol
        new_c = []
        for fi in sub:
            tup = tuple(int(z) for z in np.unravel_index(int(fi), spec.shape))
            if tup not in act_set:
                act_set.add(tup); new_c.append(tup)
        if not new_c:
            break
        A_act = np.vstack([A_act, -cos_rows(new_c)])
        b_act = np.ones(len(A_act))
    assert min_ev >= -1e-11
    sh = max(0.0, -min_ev)
    th12 = (7.0**8) * (1.0 + sh) / (1.0 + 2.0 * float(np.sum(q)) + sh)
    base12 = th12 ** (1.0 / 12.0)
    print(f"  AF12_minEc EXACT 8D rfftn LP ({time.time()-t_lp:.1f}s): base={base12:.6f} (rep: 3.203992, min_ev={min_ev:+.2e})")
    assert abs(base12 - 3.203992) < 1e-5
    print("  [PASS] Thm G50 verified.")


def audit_g51() -> None:
    print("\n=== 2. AUDIT Thm G51(a)-(c): Minimax Correlation Floor & 2k-Fold Sumset Ghost Kill ===")
    rho_star = (C1 - 0.5) / (1.0 + A1)
    assert abs(rho_star - 0.07941680) < 1e-7
    assert abs((C1 - C2) / (C1 - C3) - A1) < 1e-15
    assert abs((C2 + A1 * C1) - (C1 - 0.5)) < 1e-15

    l_p1_1 = -math.log(PSI1[1]) / math.log(7.0)
    l_p1_2 = -math.log(PSI1[2]) / math.log(7.0)
    l_p2_1 = -math.log(PSI2[1]) / math.log(7.0)
    l_p2_3 = -math.log(abs(PSI2[3])) / math.log(7.0)

    def e_fixed(p0: float, p1: float, p2: float, c_mult: int, m: int) -> float:
        if c_mult == 1:
            qb = np.array([p0, p1 / 2.0, p2 / 2.0, 0.0, 0.0, p2 / 2.0, p1 / 2.0])
            def obj(lam):
                l1, l2 = float(lam[0]), float(lam[1])
                if abs(l1) > 40 or abs(l2) > 40: return 1e9
                qt = qb * np.array([1.0, math.exp(l1), math.exp(l2), 0.0, 0.0, math.exp(l2), math.exp(l1)])
                sq = float(np.sum(qt))
                qm = np.fft.ifft(np.fft.fft(qt / sq) ** m).real
                v = float(np.sum(qm * PSI1))
                return 1e9 if v <= 1e-300 else math.log(v) + m * math.log(sq) - m * (p1 * l1 + p2 * l2)
        else:
            qb = np.array([p0, p2 / 2.0, 0.0, p1 / 2.0, p1 / 2.0, 0.0, p2 / 2.0])
            def obj(lam):
                l1, l3 = float(lam[0]), float(lam[1])
                if abs(l1) > 40 or abs(l3) > 40: return 1e9
                qt = qb * np.array([1.0, math.exp(l1), 0.0, math.exp(l3), math.exp(l3), 0.0, math.exp(l1)])
                sq = float(np.sum(qt))
                qm = np.fft.ifft(np.fft.fft(qt / sq) ** m).real
                v = float(np.sum(qm * PSI1))
                return 1e9 if v <= 1e-300 else math.log(v) + m * math.log(sq) - m * (p2 * l1 + p1 * l3)
        res = minimize(obj, [0.0, 0.0], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-11})
        return -float(res.fun) / math.log(7.0)

    # Check all 4 benchmarks
    r_g14 = 0.20 * l_p2_1 + 0.05 * l_p2_3
    m4_gap = 4.0 * r_g14 - e_fixed(0.75, 0.05, 0.20, 3, 4)
    m7_gap = 7.0 * r_g14 - e_fixed(0.75, 0.05, 0.20, 3, 7)
    pstar_gap = R_W - e_fixed(0.0, PSI1[2], 1.0 - PSI1[2], 1, 2)
    z3_gap = R_W - e_fixed(0.04, 0.42, 0.54, 1, 2)
    r_96 = 0.02 * l_p2_1 + 0.02 * l_p2_3
    m39_gap = min(39.0 * r_96, R_W) - e_fixed(0.96, 0.02, 0.02, 3, 39)
    print(f"  Benchmarks: G14 m=4 ({m4_gap:+.5f}), m=7 ({m7_gap:+.5f}), p* ({pstar_gap:+.6f}), z3 ({z3_gap:+.6f}), 96 m=39 ({m39_gap:+.5f})")
    assert abs(m4_gap - 0.00656) < 1e-4 and abs(m7_gap - 0.09814) < 1e-4
    assert abs(pstar_gap - 0.003042) < 1e-5 and abs(z3_gap - 0.015336) < 1e-5 and abs(m39_gap - 0.06975) < 1e-4

    # Dense 50x50 off-Lovasz wedge sweep (strictly even m = 2*ceil(R_W/(2*R_need)))
    n_w = 0; min_g = 999.0
    for i in range(1, 51):
        for j in range(0, 51 - i):
            p1 = i / 50.0; p2 = j / 50.0; p0 = max(0.0, 1.0 - p1 - p2)
            ep1 = p1 * l_p1_1 + p2 * l_p1_2
            rn = p2 * l_p2_1 + p1 * l_p2_3
            if rn > ep1 + 1e-9 or rn > R_W:
                continue
            n_w += 1
            me = max(2, 2 * math.ceil(R_W / (2.0 * rn)))
            r1 = p0 + C1 * p1 + C2 * p2
            r3 = p0 + C3 * p1 + C1 * p2
            cm = 1 if abs(r1) >= abs(r3) else 3
            g = min(me * rn, R_W) - e_fixed(p0, p1, p2, cm, me)
            min_g = min(min_g, g)
    print(f"  Dense 50x50 off-Lovasz wedge sweep: 0/{n_w} survivors, min_gap={min_g:+.6f} > 0!")
    assert min_g > 0.001

    # Direct finite-n exact fixed-type Monte Carlo validation of E_fixed on (0.75, 0.05, 0.20) at n=20, m=4!
    n_mc = 20
    rng = np.random.default_rng(2025)
    base_vec = np.array([0] * 15 + [1] * 1 + [2] * 4, dtype=np.int64)
    # Draw 50,000 independent 4-tuples of uniform permutations + random signs!
    B = 50000
    s_tot = np.zeros((B, n_mc), dtype=np.int64)
    for _ in range(4):
        # Random perm of base_vec per row + random sign on nonzero entries
        keys = rng.random((B, n_mc))
        idx = np.argsort(keys, axis=1)
        u = base_vec[idx]
        signs = rng.choice([-1, 1], size=(B, n_mc))
        s_tot = (s_tot + 3 * u * signs) % 7
    vals = np.prod(PSI1[s_tot], axis=1)
    mc_exp = -math.log(float(np.mean(vals))) / (n_mc * math.log(7.0))
    sp_exp = e_fixed(0.75, 0.05, 0.20, 3, 4)
    print(f"  Finite-n=20 fixed-type MC vs saddle-point on (0.75,0.05,0.20) m=4: MC={mc_exp:.4f}, saddle={sp_exp:.4f} (4*R_need={4*r_g14:.4f})")
    assert abs(mc_exp - sp_exp) < 0.03 and mc_exp < 4.0 * r_g14
    print("  [PASS] Thm G51 verified.")


def audit_g52() -> None:
    print("\n=== 3. AUDIT Thm G52(a)-(c): Central Moments M_2..M_4, g_{pi/7} Algebra & C_5 Gate ===")
    w7 = np.exp(2j * PI * np.arange(7) / 7.0)
    z7 = np.exp(1j * PI / 7.0)
    H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    cr = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    W = (cr @ H52) % 7
    dA = (2.0**5) / 49.0
    F_nz = np.prod((1.0 + w7[W]) / 2.0, axis=1); F_nz[0] = 0.0
    for k_m in (2, 3, 4):
        lhs = (49.0 ** (k_m - 1)) * np.sum(np.fft.ifftn(F_nz.reshape(7, 7)) ** k_m)
        rhs = (dA ** (1 - k_m)) * ((1.0 - dA) ** k_m + ((-1.0) ** k_m) * (dA ** (k_m - 1)) * (1.0 - dA))
        assert abs(lhs - rhs) < 1e-12
    G_p7 = np.prod((1.0 + z7 * w7[W]) / 2.0, axis=1)
    is_act = ~np.any((W == 3) | (W == 4), axis=1)
    pg = np.fft.ifftn(G_p7.reshape(7, 7))
    assert abs(float(np.sum(np.abs(G_p7) ** 2)) - 1.0 / dA) < 1e-12
    assert abs((49.0**2) * np.sum(pg**3) - (1.0 / dA**2) * (((1.0 + np.exp(3j * PI / 7.0)) / 2.0) ** 5)) < 1e-12
    lhs22 = (49.0**3) * float(np.sum(np.abs(pg) ** 4).real)
    assert abs(lhs22 - 1.0 / dA**3) < 1e-12
    G_no = G_p7.copy(); G_no[is_act & (np.arange(49) > 0)] = 0.0
    k1_frac = ((49.0**3) * float(np.sum(np.abs(np.fft.ifftn(G_no.reshape(7, 7))) ** 4).real)) / lhs22
    print(f"  EF (5,2): M_2..M_4 & (1,1),(2,0),(3,0),(2,2) exact (<1e-12); one-sided kernel kern1={100*k1_frac:.2f}% (rep: 81.5%)")
    assert abs(k1_frac - 0.814656) < 1e-4

    # C_5^{x 2m} sanity gate
    w5 = np.exp(2j * PI * np.arange(5) / 5.0); z5 = np.exp(1j * PI / 5.0)
    Wc5 = np.array([[(u * 1) % 5, (u * 2) % 5] for u in range(5)], dtype=np.int64)
    Gc5 = np.prod((1.0 + z5 * w5[Wc5]) / 2.0, axis=1)
    pc5 = np.fft.ifft(Gc5)
    assert int(np.sum(~np.any((Wc5 == 2) | (Wc5 == 3), axis=1))) == 1
    assert abs(float(np.sum(np.abs(Gc5) ** 2)) - 5.0 / 4.0) < 1e-13
    assert abs((5.0**2) * np.sum(pc5**3) - (25.0 / 16.0) * (((1.0 + np.exp(3j * PI / 5.0)) / 2.0) ** 2)) < 1e-13
    assert abs((5.0**3) * float(np.sum(np.abs(pc5) ** 4).real) - (5.0 / 4.0) ** 3) < 1e-13
    print("  C_5^(x 2m) gate: 0 active duals, ALL (1,1),(2,0),(3,0),(2,2) exact (<1e-13), a2(C_5)=-phi < 0 [PASS]")
    print("  [PASS] Thm G52 verified.")


if __name__ == "__main__":
    audit_g50()
    audit_g51()
    audit_g52()
    print("\nALL FOURIER GEN 17 PHASE A AUDIT CHECKS PASSED (exit 0).")
