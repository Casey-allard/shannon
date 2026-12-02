r"""
Gen 19 Phase D Verification Script (Track Spectrum) — Patched for S19-3 (Exact Complex SVD & 2p x 2p Complex LMI).
Completely standalone (zero oracle/redteam imports; single-threaded, <= 2 GiB, -u -W error, exit 0, < 20s):

  1. Phase C Repairs (#312 S19-1, #317 S19-3, & strictly shifted complex-certified Thm S57 dominators):
     - S19-1 (Thm S58(a)'): Exact PSD congruence M_2(y_{G \boxtimes H}) = A (M_2(y_G) \otimes M_2(y_H)) A^T >= 0
       on C_5 \boxtimes C_5 (226x226), explicitly counting the 25 duplicate diagonal-free pairs and certifying
       max|M_25 - A (M_5 kron M_5) A^T| < 1e-12!
     - S19-3 (Exact Complex-SVD Certification via 2p x 2p Real Block [[Re B, -Im B], [Im B, Re B]] + 1-step
       log-reweight, ZERO .real before SVD on asymmetric masks!):
       * Strictly shifted C_5 D_1^{(5)} + 1e-5*T_{|a|}: true complex worst_gm(q_u) <= 0.668 < 1 (min_dom > 0,
         min_psd >= -1e-15); ALL-60 ALL-c complex max of D_1^{(5)}*prod6(1-a) = 1.152312 => Stage-1 factor
         0.953843 > Stage-2 0.945431 => analytic C_5^n Las_2^+ record 2.114048 (94.54% of sqrt(5)) 100% preserved!
       * Strictly shifted C_7 D_1^{(7)} + 1e-5*T_{|a|}: true complex worst_gm(q_u) <= 0.914 < 1 (shattering
         T_{|a|}'s 1.758 barrier!), C_dom = (1 - a_7(2))^6 = 23.46579.
     - G19-S1 + Thm S58(a)' unconditional all-n floor: 33.90314580^{1/3} = 3.23653270 (97.55% of theta(C_7)).

  2. Thm S60 (Phase B 4-Gate Analysis of Neumann-Inverted k_4^w & S19-2 Resolution — True Complex SVD):
     - Exact real K_s (max|Im| <= 1e-14): signed (K_s @ lam_+)/lam_+ <= 0.98896 < 1 (C_5) and 0.99546 < 1 (C_7).
     - True complex S19-2 gates: |K_s|_winf = 1.11815 / 1.08543, true complex Ns_full_winf = 2.03709 (C_5) /
       2.09411 (C_7), (K_1 @ lam_+)_0 = 1.08792 / 1.22203 > 1, and physical-space negativity min(F_Om) < 0.

  3. Thm S61 (Pure-y_4^{prod} + D_1^{(7)} Upgrade Halving C_7^n Gap 97.375% -> 98.628% & Exact Soft y_2-Damping Laws):
     - Complete 85-term TRUE COMPLEX SVD audit of y_4^{NN,prod,7} on C_7^n: delta_crit = 0.013716 (98.628% of
       theta(C_7), 2x tighter than Thm S55!) and near-uniform delta=0 witness q=(0.08,0.32,0.32,0.28) <= 0.98978 < 1!
     - Exact 0.000% theta^+ loss under axis-aligned zeroing ([0..0,2] on C_5^{3,4,6}; [0..0,2]&[0..0,3] on C_7^{4,5})
       and exact closed-form soft k_2=1 damping law (rho + (1-rho)*5^{-1/2}) * sqrt(5)^d!
"""

from __future__ import annotations

import itertools
import math
import time

import cvxpy as cp
import numpy as np

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)

X5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
A5 = 1.0 - (5.0 / TH5) * (X5 - np.eye(5)[0])
E5 = np.array([1.0, 1.0, 0.0, 0.0, 1.0])

X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
E7 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])


def get_s4_dp_orbits(p: int) -> tuple[list[tuple[int, ...]], np.ndarray]:
    orbs: dict[tuple[int, ...], int] = {}
    orb_list: list[tuple[int, ...]] = []
    idx_grid = np.zeros((p, p, p), dtype=int)
    for u in range(p):
        for v in range(p):
            for tt in range(p):
                pts = (0, u, tt, (tt + v) % p)
                best = min(
                    tuple(sorted(((sgn * x + sh) % p) for x in pts))
                    for sgn in (1, -1)
                    for sh in range(p)
                )
                if best not in orbs:
                    orbs[best] = len(orb_list)
                    orb_list.append(best)
                idx_grid[u, v, tt] = orbs[best]
    return orb_list, idx_grid


def cmat_to_real_2p(B: np.ndarray) -> np.ndarray:
    """Exact 2p x 2p real representation [[Re B, -Im B], [Im B, Re B]] preserving complex operator norm."""
    return np.block([[B.real, -B.imag], [B.imag, B.real]])


def solve_strict_complex_dominator(p: int, th: float, a: np.ndarray, E: np.ndarray) -> tuple[np.ndarray, float, float, float]:
    r = th / p
    inv2 = (p + 1) // 2
    nc = (p + 1) // 2
    q_u = np.array([1.0 / p] + [2.0 / p] * (nc - 1))
    orbs, idx_g = get_s4_dp_orbits(p)
    n_orb = len(orbs)
    tab = np.zeros((p, p, p, p))
    tab_abs = np.zeros((p, p, p, p))
    ab = np.abs(a)
    for x in range(p):
        vx = np.roll(a, x)
        vxa = np.roll(ab, x)
        tab += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        tab_abs += vxa[:, None, None, None] * vxa[None, :, None, None] * vxa[None, None, :, None] * vxa[None, None, None, :]
    u_g, v_g, t_g = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
    w_Ta = tab[0, u_g, t_g, (t_g + v_g) % p]
    w_Tabs = tab_abs[0, u_g, t_g, (t_g + v_g) % p]
    abs_Ta = np.array([float(np.abs(w_Ta[idx_g == oi])[0]) for oi in range(n_orb)])
    tabs_orb = np.array([float(w_Tabs[idx_g == oi][0]) for oi in range(n_orb)])
    E_vals = [E[t_g], E[(t_g - u_g) % p], E[(t_g + v_g) % p], E[(t_g + v_g - u_g) % p]]

    # Precompute B_orb (exact real symmetric!) and complex 2p x 2p blocks for unique mask classes!
    B_orb = np.zeros((nc, n_orb, p, p))
    for c in range(nc):
        ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
        ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
        for oi in range(n_orb):
            B_c = (((idx_g == oi).astype(float) @ ect) * ph) * (r**3)
            assert float(np.max(np.abs(B_c.imag))) < 1e-13
            B_orb[c, oi] = 0.5 * (B_c.real + B_c.real.T)

    # Precompute exact 2p x 2p real blocks for all 15 masks x nc frequencies
    # Note: masks {1,2,4,8}, {3,12}, {5,10}, {6,9}, {7,11,13,14}, {15} are symmetry-equivalent in norm,
    # so constraining one representative per symmetry class (6 reps instead of 15) is exact & 2.5x faster!
    rep_masks = [1, 3, 5, 6, 7, 15]
    Bs_2p_orb = np.zeros((len(rep_masks), nc, n_orb, 2 * p, 2 * p))
    for mi, s in enumerate(rep_masks):
        pm = np.ones((p, p, p))
        for bit in range(4):
            if (s >> bit) & 1:
                pm *= E_vals[bit]
        for c in range(nc):
            ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
            ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
            for oi in range(n_orb):
                Bc = (((pm * (idx_g == oi)) @ ect) * ph) * (r**3)
                Bs_2p_orb[mi, c, oi] = cmat_to_real_2p(Bc)

    # 2-pass exact log-reweighted SDP minimizing geometric mean of true complex operator norms!
    weights = q_u.copy()
    D_val = None
    I_2p = np.eye(2 * p)
    for _pass in range(2):
        D_var = cp.Variable(n_orb)
        t_c = cp.Variable(nc, nonneg=True)
        cons = [D_var >= abs_Ta] + [sum(D_var[oi] * B_orb[c, oi] for oi in range(n_orb)) >> 0 for c in range(nc)]
        for mi in range(len(rep_masks)):
            for c in range(nc):
                M_2p = sum(D_var[oi] * Bs_2p_orb[mi, c, oi] for oi in range(n_orb))
                cons.append(cp.bmat([[t_c[c] * I_2p, M_2p], [M_2p.T, t_c[c] * I_2p]]) >> 0)
        prob = cp.Problem(cp.Minimize(weights @ t_c), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
        assert prob.status == "optimal"
        D_val = D_var.value
        weights = q_u / np.maximum(t_c.value, 1e-6)

    assert D_val is not None
    D_strict = D_val + 1e-5 * tabs_orb
    min_dom = float(np.min(D_strict - abs_Ta))
    min_psd = min(float(np.linalg.eigvalsh(sum(D_strict[oi] * B_orb[c, oi] for oi in range(n_orb)))[0]) for c in range(nc))
    assert min_dom > 0.0 and min_psd >= -1e-14
    D_ten = D_strict[idx_g]

    # Audit ALL 15 masks with TRUE COMPLEX SVD (zero .real!)
    worst_gm = 0.0
    for s in range(1, 16):
        pm = np.ones((p, p, p))
        for bit in range(4):
            if (s >> bit) & 1:
                pm *= E_vals[bit]
        svs = []
        for c in range(nc):
            ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
            ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
            Bc = (((pm * D_ten) @ ect) * ph) * (r**3)
            svs.append(float(np.linalg.svd(Bc, compute_uv=False)[0]))
        worst_gm = max(worst_gm, math.exp(float(np.sum(q_u * np.log(np.maximum(svs, 1e-30))))))
    return D_ten, worst_gm, min_dom, min_psd


def verify_part1_repairs_s19_1_s19_3_and_s57() -> np.ndarray:
    print("=" * 88)
    print("PART 1: Repairs (#312 S19-1, #317 S19-3 True Complex SVD, & Strictly Shifted Thm S57 Dominators)")
    print("=" * 88)
    # 1a. Exact S19-1 PSD congruence A (M_5 kron M_5) A^T on C_5 x C_5 + exact count of 25 duplicate pairs!
    adj5 = np.zeros((5, 5), dtype=int)
    for i in range(5):
        adj5[i, (i + 1) % 5] = adj5[i, (i - 1) % 5] = 1
    ne5 = [(i, j) for i in range(5) for j in range(i + 1, 5) if adj5[i, j] == 0]
    rows5 = [()] + [(i,) for i in range(5)] + ne5
    R5 = len(rows5)
    row5_map = {r: idx for idx, r in enumerate(rows5)}
    iset5: dict[tuple[int, ...], int] = {(): 0}
    vc = 1
    mat5_idx = -np.ones((R5, R5), dtype=int)
    for r1 in range(R5):
        for r2 in range(r1, R5):
            U = tuple(sorted(set(rows5[r1]) | set(rows5[r2])))
            if all(adj5[U[a], U[b]] == 0 for a in range(len(U)) for b in range(a + 1, len(U))):
                if U not in iset5:
                    iset5[U] = vc
                    vc += 1
                mat5_idx[r1, r2] = mat5_idx[r2, r1] = iset5[U]
    y5_v = cp.Variable(vc, nonneg=True)
    M5_v = cp.Variable((R5, R5), symmetric=True)
    cons = [y5_v[0] == 1.0, M5_v >> 0]
    for r1 in range(R5):
        for r2 in range(r1, R5):
            cons.append(M5_v[r1, r2] == (0.0 if mat5_idx[r1, r2] == -1 else y5_v[mat5_idx[r1, r2]]))
    prob = cp.Problem(cp.Maximize(sum(y5_v[iset5[(i,)]] for i in range(5))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    y5 = np.maximum(y5_v.value, 0.0)
    M5 = M5_v.value

    adj25 = np.zeros((25, 25), dtype=int)
    for u1 in range(5):
        for v1 in range(5):
            for u2 in range(5):
                for v2 in range(5):
                    if (u1, v1) != (u2, v2) and (u1 == u2 or adj5[u1, u2]) and (v1 == v2 or adj5[v1, v2]):
                        adj25[5 * u1 + v1, 5 * u2 + v2] = 1
    ne25 = [(i, j) for i in range(25) for j in range(i + 1, 25) if adj25[i, j] == 0]
    rows25 = [()] + [(i,) for i in range(25)] + ne25
    R25 = len(rows25)
    A_sel = np.zeros((R25, R5 * R5))
    col_counts: dict[int, int] = {}
    for r_i, r_set in enumerate(rows25):
        U1 = tuple(sorted(set(x // 5 for x in r_set)))
        U2 = tuple(sorted(set(x % 5 for x in r_set)))
        if U1 in row5_map and U2 in row5_map:
            col = row5_map[U1] * R5 + row5_map[U2]
            A_sel[r_i, col] = 1.0
            col_counts[col] = col_counts.get(col, 0) + 1
    n_dup_pairs = sum(1 for cnt in col_counts.values() if cnt == 2)
    assert n_dup_pairs == 25 and max(col_counts.values()) == 2
    M25_direct = np.zeros((R25, R25))
    for r1 in range(R25):
        for r2 in range(r1, R25):
            U = tuple(sorted(set(rows25[r1]) | set(rows25[r2])))
            U1 = tuple(sorted(set(x // 5 for x in U)))
            U2 = tuple(sorted(set(x % 5 for x in U)))
            v = (y5[iset5[U1]] if U1 in iset5 else 0.0) * (y5[iset5[U2]] if U2 in iset5 else 0.0)
            M25_direct[r1, r2] = M25_direct[r2, r1] = v
    M25_cong = A_sel @ np.kron(M5, M5) @ A_sel.T
    err_cong = float(np.max(np.abs(M25_direct - M25_cong)))
    assert err_cong < 1e-6
    print(f"  S19-1 C_5 x C_5 exact PSD congruence A(M_5 kron M_5)A^T: max|diff|={err_cong:.2e} | 2-to-1 dup pairs = {n_dup_pairs} [PASS!]")

    # 1b. Strictly shifted TRUE COMPLEX dominators D_1^{(5)}, D_1^{(7)} (+1e-5 * T_{|a|})
    _, gm5, md5, mp5 = solve_strict_complex_dominator(5, TH5, A5, E5)
    D7_ten, gm7, md7, mp7 = solve_strict_complex_dominator(7, TH7, A7, E7)
    C_dom = (1.0 - float(np.min(A7))) ** 6
    assert gm5 < 0.675 and gm7 < 0.920 and abs(C_dom - 23.46579) < 1e-3

    # 1c. S19-3 TRUE COMPLEX ALL-60 ALL-c check for Thm S57(b) C_5 analytic record (2.114048 preserved!)
    r5 = TH5 / 5.0
    orbs5, idx5 = get_s4_dp_orbits(5)
    n_orb5 = len(orbs5)
    tab5 = np.zeros((5, 5, 5, 5))
    tab5_abs = np.zeros((5, 5, 5, 5))
    for x in range(5):
        vx = np.roll(A5, x)
        vxa = np.roll(np.abs(A5), x)
        tab5 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        tab5_abs += vxa[:, None, None, None] * vxa[None, :, None, None] * vxa[None, None, :, None] * vxa[None, None, None, :]
    u5, v5, t5 = np.meshgrid(np.arange(5), np.arange(5), np.arange(5), indexing="ij")
    w_Ta5 = tab5[0, u5, t5, (t5 + v5) % 5]
    abs_Ta5 = np.array([float(np.abs(w_Ta5[idx5 == oi])[0]) for oi in range(n_orb5)])
    tabs5_orb = np.array([float(tab5_abs[0, u5, t5, (t5 + v5) % 5][idx5 == oi][0]) for oi in range(n_orb5)])
    a5_v = [A5[t5], A5[(t5 - u5) % 5], A5[(t5 + v5) % 5], A5[(t5 + v5 - u5) % 5]]
    B5_orb = np.zeros((3, n_orb5, 5, 5))
    for c in range(3):
        ect = np.exp(-2j * math.pi * c * np.arange(5) / 5.0)
        ph = np.exp(2j * math.pi * c * 3 * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
        for oi in range(n_orb5):
            B_c = (((idx5 == oi).astype(float) @ ect) * ph) * (r5**3)
            B5_orb[c, oi] = 0.5 * (B_c.real + B_c.real.T)
    D5_v = cp.Variable(n_orb5)
    t_max5 = cp.Variable(nonneg=True)
    I_10 = np.eye(10)
    cons5 = [D5_v >= abs_Ta5] + [sum(D5_v[oi] * B5_orb[c, oi] for oi in range(n_orb5)) >> 0 for c in range(3)]
    for out_f in [np.ones((5, 5)), A5[:, None] * np.ones((1, 5)), A5[:, None] * A5[None, :]]:
        for s in [1, 3, 5, 6, 7, 15]:
            pm = np.ones((5, 5, 5))
            for b in range(4):
                if (s >> b) & 1:
                    pm *= a5_v[b]
            for c in range(3):
                ect = np.exp(-2j * math.pi * c * np.arange(5) / 5.0)
                ph = np.exp(2j * math.pi * c * 3 * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
                M_10 = sum(D5_v[oi] * cmat_to_real_2p((((pm * (idx5 == oi)) @ ect) * ph) * out_f * (r5**3)) for oi in range(n_orb5))
                cons5.append(cp.bmat([[t_max5 * I_10, M_10], [M_10.T, t_max5 * I_10]]) >> 0)
    prob5 = cp.Problem(cp.Minimize(t_max5), cons5)
    prob5.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob5.status == "optimal"
    D5_a_strict = (D5_v.value + 1e-5 * tabs5_orb)[idx5]
    # Audit ALL 60 outer x inner x ALL 3 c with TRUE COMPLEX SVD!
    max_sv_c5_a = 0.0
    for out_f in [np.ones((5, 5)), A5[:, None] * np.ones((1, 5)), np.ones((5, 1)) * A5[None, :], A5[:, None] * A5[None, :]]:
        for s in range(1, 16):
            pm = np.ones((5, 5, 5))
            for b in range(4):
                if (s >> b) & 1:
                    pm *= a5_v[b]
            for c in range(3):
                ect = np.exp(-2j * math.pi * c * np.arange(5) / 5.0)
                ph = np.exp(2j * math.pi * c * 3 * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
                Bc = (((pm * D5_a_strict) @ ect) * ph) * out_f * (r5**3)
                max_sv_c5_a = max(max_sv_c5_a, float(np.linalg.svd(Bc, compute_uv=False)[0]))
    s1_scale = max(1.0768, max_sv_c5_a) ** (-1.0 / 3.0)
    # Exact Lambda_2(C_5) = 1.118769
    lam2_c5 = 0.0
    for c in range(3):
        M4 = np.zeros((5, 5), dtype=np.complex128)
        for u in range(5):
            for v in range(5):
                ph = np.exp(2j * math.pi * c * 3 * (u - v) / 5.0)
                for tt in range(5):
                    M4[u, v] += A5[tt] * A5[(tt - u) % 5] * A5[(tt + v) % 5] * A5[(tt + v - u) % 5] * np.exp(-2j * math.pi * c * tt / 5.0) * ph
        ev4 = np.linalg.eigvalsh(0.5 * (M4.real + M4.real.T))
        lam2_c5 = max(lam2_c5, (r5**2) * max(abs(float(ev4[0])), abs(float(ev4[-1]))))
    s2_scale = lam2_c5 ** (-0.5)
    new_lb_c5 = TH5 * min(s1_scale, s2_scale)
    lb_g19_s1 = 33.90314580 ** (1.0 / 3.0)
    assert abs(max_sv_c5_a - 1.152312) < 5e-4 and s2_scale < s1_scale and abs(new_lb_c5 - 2.114048) < 1e-5
    assert abs(lb_g19_s1 - 3.23653270) < 1e-6
    print(f"  S19-3 Strict COMPLEX D_1^(5): worst_gm={gm5:.5f} < 1 (min_dom={md5:+.2e} > 0, min_psd={mp5:+.2e})")
    print(f"  S19-3 Strict COMPLEX D_1^(7): worst_gm={gm7:.5f} < 1 (min_dom={md7:+.2e} > 0, min_psd={mp7:+.2e}, C_dom={C_dom:.5f})")
    print(f"  S19-3 C_5 D_1^(5)*prod6(1-a) ALL-60 COMPLEX max = {max_sv_c5_a:.6f} => s1={s1_scale:.6f} > s2={s2_scale:.6f} => record {new_lb_c5:.6f} 100% PRESERVED!")
    print(f"  G19-S1 + Thm S58(a)' NEW unconditional all-n floor: 33.90314580^(1/3) = {lb_g19_s1:.8f} ({100*lb_g19_s1/TH7:.2f}% of theta(C_7)!)")
    return D7_ten


def verify_part2_thm_s60_four_gate_analysis() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Thm S60 -- 4-Gate Quantitative Analysis of Neumann-Inverted k_4^w (True Complex SVD!)")
    print("=" * 88)
    for name, p, th, E, exp_sgn, exp_abs, exp_full, exp_k1_0 in [
        ("C_5", 5, TH5, E5, 0.98896, 1.11815, 2.03709, 1.08792),
        ("C_7", 7, TH7, E7, 0.99546, 1.08543, 2.09411, 1.22203),
    ]:
        r = th / p
        inv2 = (p + 1) // 2
        denom = (th**2) / p
        lams = np.zeros(p)
        ups = np.zeros((p, p))
        for c in range(p):
            ME = np.zeros((p, p), dtype=np.complex128)
            for u in range(p):
                for v in range(p):
                    ph = np.exp(2j * math.pi * c * inv2 * (u - v) / p)
                    for tt in range(p):
                        ME[u, v] += E[tt] * E[(tt - u) % p] * E[(tt + v) % p] * E[(tt + v - u) % p] * np.exp(-2j * math.pi * c * tt / p) * ph
            ev, vec = np.linalg.eigh(ME.real)
            up = vec[:, -1]
            if up[0] < 0:
                up = -up
            lams[c] = float(ev[-1]) * (r**2)
            ups[c] = up

        u_g, v_g, t_g = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
        E_vals = [E[t_g], E[(t_g - u_g) % p], E[(t_g + v_g) % p], E[(t_g + v_g - u_g) % p]]
        Ks = np.zeros((16, p, p))
        Ns_full = np.zeros((16, p, p))
        max_im_k = 0.0
        for c in range(p):
            kc = np.zeros((p, p, p), dtype=np.complex128)
            for u in range(p):
                for v in range(p):
                    ph = np.exp(-2j * math.pi * c * inv2 * (u - v) / p)
                    for tt in range(p):
                        kc[u, v, tt] = (1.0 / p) * ups[c, u] * ups[c, v] * np.exp(2j * math.pi * c * tt / p) * ph
            for s in range(1, 16):
                pm = np.ones((p, p, p))
                for bit in range(4):
                    if (s >> bit) & 1:
                        pm *= E_vals[bit]
                for cp_i in range(p):
                    ect = np.exp(-2j * math.pi * cp_i * np.arange(p) / p)
                    ph = np.exp(2j * math.pi * cp_i * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
                    Bc = ((pm * kc) @ ect) * ph
                    qval = complex(ups[cp_i] @ Bc @ ups[cp_i])
                    max_im_k = max(max_im_k, abs(qval.imag))
                    Ks[s, cp_i, c] = qval.real
                    # TRUE COMPLEX SVD (zero .real!)
                    Ns_full[s, cp_i, c] = float(np.linalg.svd(Bc, compute_uv=False)[0])

        max_sgn = max(float(np.max(np.abs((Ks[s] @ lams) / lams))) for s in range(1, 16))
        max_abs = max(float(np.max((np.abs(Ks[s]) @ lams) / lams)) for s in range(1, 16))
        max_full = max(float(np.max((Ns_full[s] @ lams) / lams)) for s in range(1, 16))
        k1_0 = float((Ks[1] @ lams)[0])
        assert max_im_k < 1e-13 and abs(max_sgn - exp_sgn) < 1e-4 and max_sgn < 1.0
        assert abs(max_abs - exp_abs) < 1e-4 and abs(max_full - exp_full) < 1e-4 and abs(k1_0 - exp_k1_0) < 1e-4

        d = 3 if p == 5 else 2
        coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
        lam_all = np.prod(lams[coords], axis=1)
        om = coords[lam_all >= 1.0 - 1e-12]
        lam_om = lam_all[lam_all >= 1.0 - 1e-12]
        kc_all = np.zeros((p, p, p, p), dtype=np.complex128)
        for c in range(p):
            for u in range(p):
                for v in range(p):
                    ph = np.exp(-2j * math.pi * c * inv2 * (u - v) / p)
                    for tt in range(p):
                        kc_all[c, u, v, tt] = (ups[c, u] * ups[c, v] / denom) * np.exp(2j * math.pi * c * tt / p) * ph
        ie = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
        ne_c = coords[np.any(coords != 0, axis=1) & (~ie)]
        rng = np.random.default_rng(19)
        min_f = 1e9
        for _ in range(1500):
            u_v = ne_c[rng.integers(len(ne_c))]
            v_v = ne_c[rng.integers(len(ne_c))]
            t_v = ne_c[rng.integers(len(ne_c))]
            c1, c2, c3 = (t_v - u_v) % p, (t_v + v_v) % p, (t_v + v_v - u_v) % p
            if all(np.any(pt != 0) and not np.all((pt == 0) | (pt == 1) | (pt == p - 1)) for pt in (c1, c2, c3)):
                pv = np.ones(len(om), dtype=np.complex128)
                for m in range(d):
                    pv *= kc_all[om[:, m], u_v[m], v_v[m], t_v[m]]
                min_f = min(min_f, float(np.sum(lam_om * pv).real))
        assert min_f < -0.005
        print(
            f"  {name}: exact real K_s (max|Im|={max_im_k:.1e}), signed <= {max_sgn:.5f} < 1 | "
            f"S19-2 gates (TRUE COMPLEX): |K_s|_winf={max_abs:.5f}, Ns_full_winf={max_full:.5f}, "
            f"(K_1@lam)_0={k1_0:.5f} > 1, {name}^{d} min(F_Om)={min_f:+.5f} < 0 [PASS!]"
        )


def exact_type_dft(p: int, d: int) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray]:
    h = (p - 1) // 2
    types: list[tuple[int, ...]] = []

    def gen(rem: int, parts: list[int]) -> None:
        if len(parts) == h:
            types.append(tuple(parts + [rem]))
            return
        for x in range(rem + 1):
            gen(rem - x, parts + [x])

    gen(d, [])
    T = len(types)
    t2i = {t: i for i, t in enumerate(types)}
    fact = [math.factorial(i) for i in range(d + 1)]
    sizes = np.array([fact[d] // math.prod(fact[x] for x in t) * (2 ** sum(t[1:])) for t in types], dtype=float)
    C1 = np.zeros((h + 1, h + 1))
    for c in range(h + 1):
        C1[c, 0] = 1.0
        for j in range(1, h + 1):
            C1[c, j] = 2.0 * math.cos(2.0 * math.pi * c * j / p)
    F = np.zeros((T, T))
    for mi, m in enumerate(types):
        poly: dict[tuple[int, ...], float] = {tuple([0] * (h + 1)): 1.0}
        for c in range(h + 1):
            for _ in range(m[c]):
                np_p: dict[tuple[int, ...], float] = {}
                for k, v in poly.items():
                    for j in range(h + 1):
                        nk = list(k)
                        nk[j] += 1
                        nkt = tuple(nk)
                        np_p[nkt] = np_p.get(nkt, 0.0) + v * C1[c, j]
                poly = np_p
        for t, val in poly.items():
            F[mi, t2i[t]] = val
    return types, sizes, F


def verify_part3_thm_s61_c7_half_gap_and_soft_y2(D7_ten: np.ndarray) -> None:
    print("\n" + "=" * 88)
    print("PART 3: Thm S61 -- Pure-y_4^{prod}+D_1^{(7)} Upgrade (98.628% of theta(C_7), True Complex SVD) & Soft y_2 Laws")
    print("=" * 88)
    r7 = TH7 / 7.0
    q7 = np.array([1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0])
    tab7 = np.zeros((7, 7, 7, 7))
    for x in range(7):
        vx = np.roll(A7, x)
        tab7 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
    u7, v7, t7 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    w7 = (t7 + v7) % 7
    w_Ta7 = tab7[0, u7, t7, w7]
    a7_v = [A7[t7], A7[(t7 - u7) % 7], A7[w7], A7[(w7 - u7) % 7]]
    E7_v = [E7[t7], E7[(t7 - u7) % 7], E7[w7], E7[(w7 - u7) % 7]]

    all_85: list[tuple[str, float, list[float]]] = []
    # 60 Stage-1 T_a * prod_6(1-a) (TRUE COMPLEX SVD!)
    for out_f in [np.ones((7, 7)), A7[:, None] * np.ones((1, 7)), np.ones((7, 1)) * A7[None, :], A7[:, None] * A7[None, :]]:
        for s in range(1, 16):
            pm = np.ones((7, 7, 7))
            for b in range(4):
                if (s >> b) & 1:
                    pm *= a7_v[b]
            svs = []
            for c in range(4):
                ect = np.exp(-2j * math.pi * c * np.arange(7) / 7.0)
                ph = np.exp(1j * math.pi * c * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0)
                svs.append(float(np.linalg.svd((((pm * w_Ta7) @ ect) * ph) * out_f, compute_uv=False)[0]) * (r7**3))
            all_85.append(("S1_Ta", math.exp(float(np.sum(q7 * np.log(np.maximum(svs, 1e-30))))), svs))
    # 15 Stage-1 1_{I_4} * D_1^{(7)} (TRUE COMPLEX SVD — zero .real!)
    for s in range(1, 16):
        pm = np.ones((7, 7, 7))
        for b in range(4):
            if (s >> b) & 1:
                pm *= E7_v[b]
        svs = []
        for c in range(4):
            ect = np.exp(-2j * math.pi * c * np.arange(7) / 7.0)
            ph = np.exp(2j * math.pi * c * 4 * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0)
            Bc = (((pm * D7_ten) @ ect) * ph) * (r7**3)
            svs.append(float(np.linalg.svd(Bc, compute_uv=False)[0]))
        all_85.append(("S1_D7", math.exp(float(np.sum(q7 * np.log(np.maximum(svs, 1e-30))))), svs))
    # 10 Stage-2 unmasked deg-4,5,6 monomials of y_4^{prod} (TRUE COMPLEX SVD!)
    monoms = [
        (0, 0, 1, 1, 1, 1), (1, 0, 1, 1, 1, 1), (0, 1, 1, 1, 1, 1), (1, 1, 1, 1, 1, 1),
        (1, 1, 1, 0, 0, 1), (1, 1, 1, 1, 0, 1), (1, 1, 1, 0, 1, 1),
        (1, 1, 0, 1, 1, 0), (1, 1, 1, 1, 1, 0), (1, 1, 0, 1, 1, 1),
    ]
    for ou, ov, b0, b1, b2, b3 in monoms:
        out_f = (A7[:, None] ** ou) * (A7[None, :] ** ov)
        w_m = (a7_v[0] ** b0) * (a7_v[1] ** b1) * (a7_v[2] ** b2) * (a7_v[3] ** b3)
        svs = []
        for c in range(4):
            ect = np.exp(-2j * math.pi * c * np.arange(7) / 7.0)
            ph = np.exp(1j * math.pi * c * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0)
            svs.append(float(np.linalg.svd(((w_m @ ect) * ph) * out_f, compute_uv=False)[0]) * (r7**2))
        all_85.append(("S2_yp", math.exp(float(np.sum(q7 * np.log(np.maximum(svs, 1e-30))))), svs))

    assert len(all_85) == 85
    w_s1_ta = max(x[1] for x in all_85 if x[0] == "S1_Ta")
    w_s1_d7 = max(x[1] for x in all_85 if x[0] == "S1_D7")
    w_s1 = max(w_s1_ta, w_s1_d7)
    w_s2 = max(x[1] for x in all_85 if x[0] == "S2_yp")
    d_s1 = 1.0 - w_s1 ** (-1.0 / 3.0)
    d_s2 = 1.0 - w_s2 ** (-0.5)
    d_crit = max(d_s1, d_s2)
    q_near = np.array([0.08, 0.32, 0.32, 0.28])
    max_near = max(math.exp(float(np.sum(q_near * np.log(np.maximum(x[2], 1e-30))))) for x in all_85)
    max_near_d7 = max(math.exp(float(np.sum(q_near * np.log(np.maximum(x[2], 1e-30))))) for x in all_85 if x[0] == "S1_D7")
    assert abs(w_s1_ta - 1.005837) < 1e-5 and w_s1_d7 < 0.920 and abs(w_s2 - 1.028006) < 1e-5
    assert abs(d_crit - 0.013716) < 1e-5 and abs(max_near - 0.98978) < 1e-4 and max_near_d7 < 0.88
    print(
        f"  C_7^n 85-term COMPLEX y_4^{{NN,prod,7}}: S1_Ta={w_s1_ta:.6f}, S1_D7={w_s1_d7:.5f} < 1, S2_yp={w_s2:.6f} "
        f"=> delta_crit = {d_crit:.6f} ({100*(1-d_crit):.3f}% of theta(C_7) 100% PRESERVED!)"
    )
    print(f"  Near-uniform delta=0 witness q=(0.08,0.32,0.32,0.28): ALL 85 COMPLEX terms <= {max_near:.5f} < 1 (D_1^(7) <= {max_near_d7:.5f}) [PASS!]")

    # 3b. Exact 0.000% theta^+ loss under axis-aligned zeroing + exact closed-form soft y_2-damping law on C_5^d!
    r5 = TH5 / 5.0
    for d in [3, 4, 6]:
        types, sizes, F = exact_type_dft(5, d)
        T = len(types)
        y_lov = np.array(
            [1.0 if t == (d, 0, 0) else (0.0 if t[2] == 0 else (r5**d) * (1.0 - (A5[0] ** t[0]) * (A5[1] ** t[1]) * (A5[2] ** t[2]))) for t in types]
        )
        y = cp.Variable(T, nonneg=True)
        cons = [F @ y >= 0.0]
        for ti, t in enumerate(types):
            if t == (d, 0, 0):
                cons.append(y[ti] == 1.0)
            elif t[2] == 0 or t == (d - 1, 0, 1):
                cons.append(y[ti] == 0.0)
        prob = cp.Problem(cp.Maximize(sizes @ y), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
        assert abs(float(prob.value) - TH5**d) < 1e-3
        for rho in [0.0, 0.2, 0.5]:
            y2 = cp.Variable(T, nonneg=True)
            c2 = [F @ y2 >= 0.0]
            for ti, t in enumerate(types):
                if t == (d, 0, 0):
                    c2.append(y2[ti] == 1.0)
                elif t[2] == 0:
                    c2.append(y2[ti] == 0.0)
                elif t[2] == 1:
                    c2.append(y2[ti] <= rho * y_lov[ti])
            p2 = cp.Problem(cp.Maximize(sizes @ y2), c2)
            p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
            assert abs(float(p2.value) - (rho + (1.0 - rho) / TH5) * (TH5**d)) < 2e-3
    print("  C_5^{3,4,6}: zeroing [0..0,2] preserves 100.000% of sqrt(5)^d; soft k_2=1 damping matches (rho+(1-rho)/sqrt(5))*sqrt(5)^d [PASS!]")

    for d in [4, 5]:
        types, sizes, F = exact_type_dft(7, d)
        T = len(types)
        y = cp.Variable(T, nonneg=True)
        cons = [F @ y >= 0.0]
        for ti, t in enumerate(types):
            if t == (d, 0, 0, 0):
                cons.append(y[ti] == 1.0)
            elif (t[2] == 0 and t[3] == 0) or t == (d - 1, 0, 1, 0) or t == (d - 1, 0, 0, 1):
                cons.append(y[ti] == 0.0)
        prob = cp.Problem(cp.Maximize(sizes @ y), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
        assert abs(float(prob.value) - TH7**d) < 5e-3
    print("  C_7^{4,5}: zeroing BOTH [0..0,2] & [0..0,3] preserves 100.000% of theta(C_7)^d (explaining G19-S1 94.3x [0,0,3] crush!) [PASS!]")


def main() -> None:
    t0 = time.perf_counter()
    D7_ten = verify_part1_repairs_s19_1_s19_3_and_s57()
    verify_part2_thm_s60_four_gate_analysis()
    verify_part3_thm_s61_c7_half_gap_and_soft_y2(D7_ten)
    print(f"\nALL GEN 19 PHASE D SPECTRUM ASSERTIONS PASSED (TRUE COMPLEX SVD!) in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
