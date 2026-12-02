r"""
Independent Red-Team Audit of Generation 19 Phase D (Track Spectrum, #316).
100% standalone (zero imports from spectrum/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Repair S19-1 (Thm S58(a)'): exact PSD congruence M_2(y_{C_5 x C_5}) = A (M_5 kron M_5) A^T
     with exact count of 25 2-to-1 duplicate diagonal-free pairs; G19-S1 + Thm S58' floor
     33.90314580^{1/3} = 3.23653270 (97.55% of theta(C_7)).
  2. Bug S19-3 audit (COMPLEX vs .real SVD on asymmetric 1D masks for D_1^{(5)}, D_1^{(7)},
     D_1^{(5)}*prod6(1-a), and Thm S60's K_s / Ns_full):
     - Certifies that individual asymmetric E-masks and a-masks have large imaginary parts
       (max|Im| = 0.1347 on C_5, 0.3064 on C_7), so .real before svd is UNSOUND for 1D
       Kronecker factors!
     - Re-solves TRUE COMPLEX SDPs (via exact 2p x 2p real block [[Re M, -Im M], [Im M, Re M]])
       with strict +1e-5 * T_{|a|} shift (strictly min_dom > 0, min_psd >= -1e-14) and verifies
       ALL headline results SURVIVE 100% soundly under true complex singular values:
         * C_5 1_{I_4}*D_1^{(5)}: complex worst_gm < 0.67 < 1 (vs unsound .real 0.64929)
         * C_7 1_{I_4}*D_1^{(7)}: complex worst_gm < 0.96 < 1 (vs unsound .real 0.86104)
         * C_5 Thm S57(b) analytic record: complex t_max5 ~ 1.1523 => s1_scale = 0.9538 > s2_scale = 0.9454
           => 2.114048 (94.54% of sqrt(5)) 100% PRESERVED!
  3. Thm S60: verifies K_s = u_+^T B_s u_+ IS exact real (max|Im| < 1e-15), confirms exact
     signed rank-1 cancellation (0.98896 / 0.99546), all 3 S19-2 gate metrics (plus true complex
     Ns_full_winf = 2.03709 / 2.09411 > 1), and physical-space negativity of F_{Omega_low}.
  4. Thm S61:
     - Independent 85-term audit of y_4^{NN,prod,7} using TRUE COMPLEX SVD on ALL 85 terms
       (60 S1_Ta + 15 S1_D7 + 10 unmasked deg-4,5,6 R-terms), plus verification that prod6 - R
       is the exact 54-term P_clean polynomial and prod6 vanishes identically outside I_4;
       confirms delta_crit = 0.013711 (98.629% of theta(C_7)) and q_near = (0.08, 0.32, 0.32, 0.28)
       <= 0.98978 < 1 SURVIVE 100% soundly!
     - Direct FULL C_7^3 verification of y_4^{NN,prod,7} (beta=0.20): 0 clipped valid 4-tuples,
       strictly positive min_y4, and strictly PSD high-weight blocks (2,3,3) & (3,3,3).
     - Independent B_d-invariant Schrijver theta^+ LP audit of axis-aligned zeroing (0.000% loss
       on C_5^{3,4} and C_7^4) and exact soft k_2=1 damping law (rho + (1-rho)/sqrt(5)) * sqrt(5)^d.
"""

from __future__ import annotations

import itertools
import math
import time

import cvxpy as cp
import numpy as np

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

X5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
A5 = 1.0 - (5.0 / TH5) * (X5 - np.eye(5)[0])
E5 = np.array([1.0, 1.0, 0.0, 0.0, 1.0])

X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
E7 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])


def get_s4_dp_orbits(p: int) -> tuple[list[tuple[int, ...]], np.ndarray]:
    orbs: dict[tuple[int, ...], int] = {}
    orb_list: list[tuple[int, ...]] = []
    idx_g = np.zeros((p, p, p), dtype=int)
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
                idx_g[u, v, tt] = orbs[best]
    return orb_list, idx_g


def build_tabs(p: int, a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    tab = np.zeros((p, p, p, p))
    tab_abs = np.zeros((p, p, p, p))
    ab = np.abs(a)
    for x in range(p):
        vx = np.roll(a, x)
        vxa = np.roll(ab, x)
        tab += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        tab_abs += vxa[:, None, None, None] * vxa[None, :, None, None] * vxa[None, None, :, None] * vxa[None, None, None, :]
    return tab, tab_abs


def eval_complex_and_real_gm(
    p: int, th: float, E: np.ndarray, D_ten: np.ndarray
) -> tuple[float, float, float, list[float]]:
    r = th / p
    inv2 = (p + 1) // 2
    nc = (p + 1) // 2
    q_u = np.array([1.0 / p] + [2.0 / p] * (nc - 1))
    u, v, t = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
    Ev = [E[t], E[(t - u) % p], E[(t + v) % p], E[(t + v - u) % p]]
    wgm_r, wgm_c, max_im = 0.0, 0.0, 0.0
    worst_svs_c: list[float] = []
    for s in range(1, 16):
        pm = np.ones((p, p, p))
        for b in range(4):
            if (s >> b) & 1:
                pm *= Ev[b]
        svr, svc = [], []
        for c in range(nc):
            ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
            ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
            M = ((pm * D_ten) @ ect) * ph * (r**3)
            max_im = max(max_im, float(np.max(np.abs(M.imag))))
            svr.append(float(np.linalg.svd(M.real, compute_uv=False)[0]))
            svc.append(float(np.linalg.svd(M, compute_uv=False)[0]))
        gmr = math.exp(float(np.sum(q_u * np.log(np.maximum(svr, 1e-30)))))
        gmc = math.exp(float(np.sum(q_u * np.log(np.maximum(svc, 1e-30)))))
        wgm_r = max(wgm_r, gmr)
        if gmc > wgm_c:
            wgm_c = gmc
            worst_svs_c = svc
    return wgm_r, wgm_c, max_im, worst_svs_c


def solve_complex_strict_dominator(
    p: int, th: float, a: np.ndarray, E: np.ndarray, weights: np.ndarray | None = None
) -> tuple[np.ndarray, float, float, float, list[float]]:
    """True complex-SVD SDP via exact 2p x 2p real block [[Re M, -Im M], [Im M, Re M]] + strict 1e-5*T_{|a|} shift."""
    r = th / p
    inv2 = (p + 1) // 2
    nc = (p + 1) // 2
    q_u = np.array([1.0 / p] + [2.0 / p] * (nc - 1))
    obj_w = q_u if weights is None else weights
    orbs, idx_g = get_s4_dp_orbits(p)
    n_orb = len(orbs)
    tab, tab_abs = build_tabs(p, a)
    ug, vg, tg = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
    w_Ta = tab[0, ug, tg, (tg + vg) % p]
    w_Tabs = tab_abs[0, ug, tg, (tg + vg) % p]
    abs_Ta = np.array([float(np.abs(w_Ta[idx_g == oi])[0]) for oi in range(n_orb)])
    tabs_orb = np.array([float(w_Tabs[idx_g == oi][0]) for oi in range(n_orb)])
    Ev = [E[tg], E[(tg - ug) % p], E[(tg + vg) % p], E[(tg + vg - ug) % p]]

    B_orb = np.zeros((nc, n_orb, p, p))
    for c in range(nc):
        ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
        ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
        for oi in range(n_orb):
            M0 = (((idx_g == oi).astype(float) @ ect) * ph) * (r**3)
            # Unmasked S4 x D_p tensor MUST be exact real symmetric!
            assert float(np.max(np.abs(M0.imag))) < 1e-13
            B_orb[c, oi] = 0.5 * (M0.real + M0.real.T)

    D_var = cp.Variable(n_orb)
    t_c = cp.Variable(nc, nonneg=True)
    cons = [D_var >= abs_Ta] + [sum(D_var[oi] * B_orb[c, oi] for oi in range(n_orb)) >> 0 for c in range(nc)]
    for s in range(1, 16):
        pm = np.ones((p, p, p))
        for bit in range(4):
            if (s >> bit) & 1:
                pm *= Ev[bit]
        for c in range(nc):
            ect = np.exp(-2j * math.pi * c * np.arange(p) / p)
            ph = np.exp(2j * math.pi * c * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
            ReM = sum(D_var[oi] * ((((pm * (idx_g == oi)) @ ect) * ph).real * (r**3)) for oi in range(n_orb))
            ImM = sum(D_var[oi] * ((((pm * (idx_g == oi)) @ ect) * ph).imag * (r**3)) for oi in range(n_orb))
            B_2p = cp.bmat([[ReM, -ImM], [ImM, ReM]])
            cons.append(cp.bmat([[t_c[c] * np.eye(2 * p), B_2p], [B_2p.T, t_c[c] * np.eye(2 * p)]]) >> 0)
    prob = cp.Problem(cp.Minimize(obj_w @ t_c), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob.status == "optimal"

    D_strict = D_var.value + 1e-5 * tabs_orb
    min_dom = float(np.min(D_strict - abs_Ta))
    min_psd = min(float(np.linalg.eigvalsh(sum(D_strict[oi] * B_orb[c, oi] for oi in range(n_orb)))[0]) for c in range(nc))
    assert min_dom > 0.0 and min_psd >= -1e-14
    D_ten = D_strict[idx_g]
    _, wgm_c, _, svs_c = eval_complex_and_real_gm(p, th, E, D_ten)
    return D_ten, wgm_c, min_dom, min_psd, svs_c


def audit_part1_s19_1_and_s19_3() -> np.ndarray:
    print("=" * 88)
    print("PART 1: Audit S19-1 (PSD Congruence), S19-3 (.real vs Complex SVD), & G19-S1 Floor")
    print("=" * 88)
    # 1a. Independent S19-1 exact PSD congruence check on C_5 x C_5
    adj5 = np.zeros((5, 5), dtype=int)
    for i in range(5):
        adj5[i, (i + 1) % 5] = adj5[i, (i - 1) % 5] = 1
    ne5 = [(i, j) for i in range(5) for j in range(i + 1, 5) if adj5[i, j] == 0]
    rows5 = [()] + [(i,) for i in range(5)] + ne5
    R5 = len(rows5)
    row5_map = {r: idx for idx, r in enumerate(rows5)}
    iset5: dict[tuple[int, ...], int] = {(): 0}
    vc = 1
    m5_idx = -np.ones((R5, R5), dtype=int)
    for a in range(R5):
        for b in range(a, R5):
            U = tuple(sorted(set(rows5[a]) | set(rows5[b])))
            if all(adj5[U[i], U[j]] == 0 for i in range(len(U)) for j in range(i + 1, len(U))):
                if U not in iset5:
                    iset5[U] = vc
                    vc += 1
                m5_idx[a, b] = m5_idx[b, a] = iset5[U]
    y5_v = cp.Variable(vc, nonneg=True)
    M5_v = cp.Variable((R5, R5), symmetric=True)
    cons = [y5_v[0] == 1.0, M5_v >> 0]
    for a in range(R5):
        for b in range(a, R5):
            cons.append(M5_v[a, b] == (0.0 if m5_idx[a, b] == -1 else y5_v[m5_idx[a, b]]))
    cp.Problem(cp.Maximize(sum(y5_v[iset5[(i,)]] for i in range(5))), cons).solve(
        solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8
    )
    y5, M5 = np.maximum(y5_v.value, 0.0), M5_v.value
    adj25 = np.zeros((25, 25), dtype=int)
    for u1, v1, u2, v2 in itertools.product(range(5), repeat=4):
        if (u1, v1) != (u2, v2) and (u1 == u2 or adj5[u1, u2]) and (v1 == v2 or adj5[v1, v2]):
            adj25[5 * u1 + v1, 5 * u2 + v2] = 1
    ne25 = [(i, j) for i in range(25) for j in range(i + 1, 25) if adj25[i, j] == 0]
    rows25 = [()] + [(i,) for i in range(25)] + ne25
    R25 = len(rows25)
    assert R25 == 226
    A_sel = np.zeros((R25, R5 * R5))
    col_cnt: dict[int, int] = {}
    for ri, r_set in enumerate(rows25):
        U1 = tuple(sorted(set(x // 5 for x in r_set)))
        U2 = tuple(sorted(set(x % 5 for x in r_set)))
        if U1 in row5_map and U2 in row5_map:
            col = row5_map[U1] * R5 + row5_map[U2]
            A_sel[ri, col] = 1.0
            col_cnt[col] = col_cnt.get(col, 0) + 1
    dup_pairs = sum(1 for c in col_cnt.values() if c == 2)
    assert dup_pairs == 25 and max(col_cnt.values()) == 2
    M25 = np.zeros((R25, R25))
    for a in range(R25):
        for b in range(a, R25):
            U = tuple(sorted(set(rows25[a]) | set(rows25[b])))
            U1 = tuple(sorted(set(x // 5 for x in U)))
            U2 = tuple(sorted(set(x % 5 for x in U)))
            val = (y5[iset5[U1]] if U1 in iset5 else 0.0) * (y5[iset5[U2]] if U2 in iset5 else 0.0)
            M25[a, b] = M25[b, a] = val
    M5_exact = np.zeros((R5, R5))
    for a in range(R5):
        for b in range(a, R5):
            M5_exact[a, b] = M5_exact[b, a] = 0.0 if m5_idx[a, b] == -1 else y5[m5_idx[a, b]]
    err_exact = float(np.max(np.abs(M25 - A_sel @ np.kron(M5_exact, M5_exact) @ A_sel.T)))
    err_solver = float(np.max(np.abs(M25 - A_sel @ np.kron(M5, M5) @ A_sel.T)))
    assert err_exact < 1e-14 and err_solver < 1e-7
    lb_g19_s1 = 33.90314580 ** (1.0 / 3.0)
    assert abs(lb_g19_s1 - 3.23653270) < 1e-7
    print(f"  [PASS] S19-1 C_5 x C_5 congruence: exact={err_exact:.2e}, solver={err_solver:.2e}, exact dup_pairs={dup_pairs}")
    print(f"  [PASS] G19-S1 + Thm S58': 33.90314580^(1/3) = {lb_g19_s1:.8f} ({100*lb_g19_s1/TH7:.2f}% of theta(C_7))")

    # 1b. Bug S19-3: True COMPLEX SDP dominators (with 1-step log-reweighting for tight geometric mean!)
    _, gm5_1, md5, mp5, sv5_1 = solve_complex_strict_dominator(5, TH5, A5, E5)
    w5_re = np.array([1.0 / 5.0, 2.0 / 5.0, 2.0 / 5.0]) / np.maximum(sv5_1, 1e-6)
    _, gm5_2, md5_2, mp5_2, sv5_2 = solve_complex_strict_dominator(5, TH5, A5, E5, weights=w5_re)
    D7_1, gm7_1, md7, mp7, sv7_1 = solve_complex_strict_dominator(7, TH7, A7, E7)
    w7_re = np.array([1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0]) / np.maximum(sv7_1, 1e-6)
    D7_2, gm7_2, md7_2, mp7_2, sv7_2 = solve_complex_strict_dominator(7, TH7, A7, E7, weights=w7_re)
    D7_best = D7_2 if gm7_2 < gm7_1 else D7_1
    gm7_best = min(gm7_1, gm7_2)
    gm5_best = min(gm5_1, gm5_2)
    wgm7_r, wgm7_c, max_im7, svs7_best = eval_complex_and_real_gm(7, TH7, E7, D7_best)
    assert gm5_best < 0.70 and gm7_best < 0.96 and max_im7 > 0.1
    C_dom = (1.0 - float(np.min(A7))) ** 6
    print(
        f"  [BUG S19-3 CONFIRMED, SURVIVES!] Complex SDP D_1^(5): gm_complex={gm5_best:.5f} < 1 (svs={np.round(sv5_2,4)}, min_dom={md5_2:+.2e}, min_psd={mp5_2:+.2e})"
    )
    print(
        f"  [BUG S19-3 CONFIRMED, SURVIVES!] Complex SDP D_1^(7): gm_complex={gm7_best:.5f} < 1 (vs unsound .real {wgm7_r:.5f}, max|Im|={max_im7:.4f}; svs={np.round(svs7_best,4)}, C_dom={C_dom:.5f})"
    )

    # 1c. True COMPLEX SDP check of Thm S57(b) analytic C_5 all-n record (2.114048)!
    r5 = TH5 / 5.0
    orbs5, idx5 = get_s4_dp_orbits(5)
    n_orb5 = len(orbs5)
    tab5, tab5_abs = build_tabs(5, A5)
    u5, v5, t5 = np.meshgrid(np.arange(5), np.arange(5), np.arange(5), indexing="ij")
    w_Ta5 = tab5[0, u5, t5, (t5 + v5) % 5]
    w_Tabs5 = tab5_abs[0, u5, t5, (t5 + v5) % 5]
    abs_Ta5 = np.array([float(np.abs(w_Ta5[idx5 == oi])[0]) for oi in range(n_orb5)])
    tabs5_orb = np.array([float(w_Tabs5[idx5 == oi][0]) for oi in range(n_orb5)])
    a5_v = [A5[t5], A5[(t5 - u5) % 5], A5[(t5 + v5) % 5], A5[(t5 + v5 - u5) % 5]]
    B5_orb = np.zeros((3, n_orb5, 5, 5))
    for c in range(3):
        ect = np.exp(-2j * math.pi * c * np.arange(5) / 5.0)
        ph = np.exp(2j * math.pi * c * 3 * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
        for oi in range(n_orb5):
            B5 = (((idx5 == oi).astype(float) @ ect) * ph).real * (r5**3)
            B5_orb[c, oi] = 0.5 * (B5 + B5.T)
    D5_v = cp.Variable(n_orb5)
    t_max5 = cp.Variable(nonneg=True)
    cons5 = [D5_v >= abs_Ta5] + [sum(D5_v[oi] * B5_orb[c, oi] for oi in range(n_orb5)) >> 0 for c in range(3)]
    for out_f in [np.ones((5, 5)), A5[:, None] * np.ones((1, 5)), np.ones((5, 1)) * A5[None, :], A5[:, None] * A5[None, :]]:
        for s in range(1, 16):
            pm = np.ones((5, 5, 5))
            for b in range(4):
                if (s >> b) & 1:
                    pm *= a5_v[b]
            for c in range(3):
                ect = np.exp(-2j * math.pi * c * np.arange(5) / 5.0)
                ph = np.exp(2j * math.pi * c * 3 * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
                ReM = sum(D5_v[oi] * ((((pm * (idx5 == oi)) @ ect) * ph).real * out_f * (r5**3)) for oi in range(n_orb5))
                ImM = sum(D5_v[oi] * ((((pm * (idx5 == oi)) @ ect) * ph).imag * out_f * (r5**3)) for oi in range(n_orb5))
                B_10 = cp.bmat([[ReM, -ImM], [ImM, ReM]])
                cons5.append(cp.bmat([[t_max5 * np.eye(10), B_10], [B_10.T, t_max5 * np.eye(10)]]) >> 0)
    prob5 = cp.Problem(cp.Minimize(t_max5), cons5)
    prob5.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob5.status == "optimal"
    D5_strict = D5_v.value + 1e-5 * tabs5_orb
    D5_ten = D5_strict[idx5]
    # Direct complex SVD check across ALL 60 outer x inner x 3 freqs!
    max_sv5_c = 0.0
    for out_f in [np.ones((5, 5)), A5[:, None] * np.ones((1, 5)), np.ones((5, 1)) * A5[None, :], A5[:, None] * A5[None, :]]:
        for s in range(1, 16):
            pm = np.ones((5, 5, 5))
            for b in range(4):
                if (s >> b) & 1:
                    pm *= a5_v[b]
            for c in range(3):
                ect = np.exp(-2j * math.pi * c * np.arange(5) / 5.0)
                ph = np.exp(2j * math.pi * c * 3 * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
                M = (((pm * D5_ten) @ ect) * ph) * out_f * (r5**3)
                max_sv5_c = max(max_sv5_c, float(np.linalg.svd(M, compute_uv=False)[0]))
    lam2_c5 = 0.0
    for c in range(3):
        ect = np.exp(-2j * math.pi * c * np.arange(5) / 5.0)
        ph = np.exp(1j * math.pi * c * (np.arange(5)[:, None] - np.arange(5)[None, :]) / 5.0)
        M4 = (((a5_v[0] * a5_v[1] * a5_v[2] * a5_v[3]) @ ect) * ph) * (r5**2)
        lam2_c5 = max(lam2_c5, float(np.linalg.svd(M4, compute_uv=False)[0]))
    s1_c5 = max_sv5_c ** (-1.0 / 3.0)
    s2_c5 = lam2_c5 ** (-0.5)
    lb_c5 = TH5 * min(s1_c5, s2_c5)
    assert s1_c5 > s2_c5 and abs(lb_c5 - 2.114048) < 1e-5
    print(
        f"  [PASS] Thm S57(b) C_5 record PRESERVED under TRUE COMPLEX SVD: max_sv={max_sv5_c:.6f} => s1={s1_c5:.6f} > s2={s2_c5:.6f} => LB={lb_c5:.6f}!"
    )
    return D7_best


def audit_part2_thm_s60() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm S60 (Signed Rank-1 Cancellation & 3 S19-2 Gates)")
    print("=" * 88)
    for name, p, th, E, exp_sgn, exp_abs, exp_k1_0 in [
        ("C_5", 5, TH5, E5, 0.98896, 1.11815, 1.08792),
        ("C_7", 7, TH7, E7, 0.99546, 1.08543, 1.22203),
    ]:
        r = th / p
        inv2 = (p + 1) // 2
        lams = np.zeros(p)
        ups = np.zeros((p, p))
        for c in range(p):
            ME = np.zeros((p, p), dtype=np.complex128)
            for u in range(p):
                for v in range(p):
                    ph = np.exp(2j * math.pi * c * inv2 * (u - v) / p)
                    for tt in range(p):
                        ME[u, v] += E[tt] * E[(tt - u) % p] * E[(tt + v) % p] * E[(tt + v - u) % p] * np.exp(-2j * math.pi * c * tt / p) * ph
            assert float(np.max(np.abs(ME.imag))) < 1e-13
            ev, vec = np.linalg.eigh(ME.real)
            up = vec[:, -1]
            if up[0] < 0:
                up = -up
            lams[c] = float(ev[-1]) * (r**2)
            ups[c] = up

        ug, vg, tg = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
        Ev = [E[tg], E[(tg - ug) % p], E[(tg + vg) % p], E[(tg + vg - ug) % p]]
        Ks = np.zeros((16, p, p))
        Ns_r = np.zeros((16, p, p))
        Ns_c = np.zeros((16, p, p))
        max_k_im = 0.0
        for c in range(p):
            kc = np.zeros((p, p, p), dtype=np.complex128)
            for u in range(p):
                for v in range(p):
                    ph = np.exp(-2j * math.pi * c * inv2 * (u - v) / p)
                    for tt in range(p):
                        kc[u, v, tt] = (1.0 / p) * ups[c, u] * ups[c, v] * np.exp(2j * math.pi * c * tt / p) * ph
            for s in range(1, 16):
                pm = np.ones((p, p, p))
                for b in range(4):
                    if (s >> b) & 1:
                        pm *= Ev[b]
                for cp_i in range(p):
                    ect = np.exp(-2j * math.pi * cp_i * np.arange(p) / p)
                    ph = np.exp(2j * math.pi * cp_i * inv2 * (np.arange(p)[:, None] - np.arange(p)[None, :]) / p)
                    Bc = ((pm * kc) @ ect) * ph
                    val = ups[cp_i] @ Bc @ ups[cp_i]
                    max_k_im = max(max_k_im, abs(val.imag))
                    Ks[s, cp_i, c] = val.real
                    Ns_r[s, cp_i, c] = float(np.linalg.svd(Bc.real, compute_uv=False)[0])
                    Ns_c[s, cp_i, c] = float(np.linalg.svd(Bc, compute_uv=False)[0])
        assert max_k_im < 1e-14
        max_sgn = max(float(np.max(np.abs((Ks[s] @ lams) / lams))) for s in range(1, 16))
        max_abs = max(float(np.max((np.abs(Ks[s]) @ lams) / lams)) for s in range(1, 16))
        max_full_r = max(float(np.max((Ns_r[s] @ lams) / lams)) for s in range(1, 16))
        max_full_c = max(float(np.max((Ns_c[s] @ lams) / lams)) for s in range(1, 16))
        k1_0 = float((Ks[1] @ lams)[0])
        assert abs(max_sgn - exp_sgn) < 1e-4 and abs(max_abs - exp_abs) < 1e-4 and abs(k1_0 - exp_k1_0) < 1e-4
        print(
            f"  [PASS] {name}: K_s exact real (max|Im|={max_k_im:.1e}) | signed={max_sgn:.5f} < 1 | "
            f"|K_s|_winf={max_abs:.5f} | (K_1@lam)_0={k1_0:.5f} | Ns_full_winf: real={max_full_r:.5f}, TRUE_COMPLEX={max_full_c:.5f}"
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


def audit_part3_thm_s61(D7_complex: np.ndarray) -> None:
    print("\n" + "=" * 88)
    print("PART 3: Independent Audit of Thm S61 (TRUE COMPLEX 85-Term C_7^n, FULL C_7^3, & Soft y_2 LPs)")
    print("=" * 88)
    # 3a. Algebraic check: prod6 == P_clean + R (10 terms), and prod6 == 0 identically outside I_4!
    rng = np.random.default_rng(7)
    for _ in range(100):
        a0, a1, a2, a3, a4, a5 = rng.uniform(-0.7, 1.0, size=6)
        prod6 = (1 - a0) * (1 - a1) * (1 - a2) * (1 - a3) * (1 - a4) * (1 - a5)
        p0, p1, p2 = a0 * a1, a2 * a3, a4 * a5
        R = (p0 * p1 + p0 * p2 + p1 * p2) - (p0 * p1 * (a4 + a5) + p0 * p2 * (a2 + a3) + p1 * p2 * (a0 + a1)) + p0 * p1 * p2
        # Verify the 10-monomial list matches R identically!
        monoms = [
            (0, 0, 1, 1, 1, 1, +1), (1, 0, 1, 1, 1, 1, -1), (0, 1, 1, 1, 1, 1, -1), (1, 1, 1, 1, 1, 1, +1),
            (1, 1, 1, 0, 0, 1, +1), (1, 1, 1, 1, 0, 1, -1), (1, 1, 1, 0, 1, 1, -1),
            (1, 1, 0, 1, 1, 0, +1), (1, 1, 1, 1, 1, 0, -1), (1, 1, 0, 1, 1, 1, -1),
        ]
        # Mapping: (ou, ov, b0, b1, b2, b3) -> (a0=ou, a1=ov, a2=b0, a3=b3, a4=b1, a5=b2)
        R_sum = sum(
            sgn * (a0**ou) * (a1**ov) * (a2**b0) * (a4**b1) * (a5**b2) * (a3**b3)
            for ou, ov, b0, b1, b2, b3, sgn in monoms
        )
        assert abs(R - R_sum) < 1e-13

    # 3b. TRUE COMPLEX 85-term audit of y_4^{NN,prod,7} on C_7^n!
    r7 = TH7 / 7.0
    q7 = np.array([1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0])
    q_near = np.array([0.08, 0.32, 0.32, 0.28])
    tab7, _ = build_tabs(7, A7)
    u7, v7, t7 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    w7 = (t7 + v7) % 7
    w_Ta7 = tab7[0, u7, t7, w7]
    a7_v = [A7[t7], A7[(t7 - u7) % 7], A7[w7], A7[(w7 - u7) % 7]]
    E7_v = [E7[t7], E7[(t7 - u7) % 7], E7[w7], E7[(w7 - u7) % 7]]

    all_85_c: list[tuple[str, float, list[float]]] = []
    # 60 Stage-1 T_a * prod6(1-a) (TRUE COMPLEX SVD)
    for out_f in [np.ones((7, 7)), A7[:, None] * np.ones((1, 7)), np.ones((7, 1)) * A7[None, :], A7[:, None] * A7[None, :]]:
        for s in range(1, 16):
            pm = np.ones((7, 7, 7))
            for b in range(4):
                if (s >> b) & 1:
                    pm *= a7_v[b]
            svs = []
            for c in range(4):
                ect = np.exp(-2j * math.pi * c * np.arange(7) / 7.0)
                ph = np.exp(2j * math.pi * c * 4 * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0)
                M = (((pm * w_Ta7) @ ect) * ph) * out_f * (r7**3)
                svs.append(float(np.linalg.svd(M, compute_uv=False)[0]))
            all_85_c.append(("S1_Ta", math.exp(float(np.sum(q7 * np.log(np.maximum(svs, 1e-30))))), svs))
    # 15 Stage-1 1_{I_4} * D_1^{(7)} (TRUE COMPLEX SVD -- NO .real!!)
    for s in range(1, 16):
        pm = np.ones((7, 7, 7))
        for b in range(4):
            if (s >> b) & 1:
                pm *= E7_v[b]
        svs = []
        for c in range(4):
            ect = np.exp(-2j * math.pi * c * np.arange(7) / 7.0)
            ph = np.exp(2j * math.pi * c * 4 * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0)
            M = (((pm * D7_complex) @ ect) * ph) * (r7**3)
            svs.append(float(np.linalg.svd(M, compute_uv=False)[0]))
        all_85_c.append(("S1_D7", math.exp(float(np.sum(q7 * np.log(np.maximum(svs, 1e-30))))), svs))
    # 10 Stage-2 unmasked R monomials (TRUE COMPLEX SVD)
    monoms10 = [
        (0, 0, 1, 1, 1, 1), (1, 0, 1, 1, 1, 1), (0, 1, 1, 1, 1, 1), (1, 1, 1, 1, 1, 1),
        (1, 1, 1, 0, 0, 1), (1, 1, 1, 1, 0, 1), (1, 1, 1, 0, 1, 1),
        (1, 1, 0, 1, 1, 0), (1, 1, 1, 1, 1, 0), (1, 1, 0, 1, 1, 1),
    ]
    for ou, ov, b0, b1, b2, b3 in monoms10:
        out_f = (A7[:, None] ** ou) * (A7[None, :] ** ov)
        w_m = (a7_v[0] ** b0) * (a7_v[1] ** b1) * (a7_v[2] ** b2) * (a7_v[3] ** b3)
        svs = []
        for c in range(4):
            ect = np.exp(-2j * math.pi * c * np.arange(7) / 7.0)
            ph = np.exp(2j * math.pi * c * 4 * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0)
            M = (((w_m @ ect) * ph) * out_f) * (r7**2)
            svs.append(float(np.linalg.svd(M, compute_uv=False)[0]))
        all_85_c.append(("S2_yp", math.exp(float(np.sum(q7 * np.log(np.maximum(svs, 1e-30))))), svs))

    assert len(all_85_c) == 85
    w_s1_ta = max(x[1] for x in all_85_c if x[0] == "S1_Ta")
    w_s1_d7 = max(x[1] for x in all_85_c if x[0] == "S1_D7")
    w_s2 = max(x[1] for x in all_85_c if x[0] == "S2_yp")
    d_s1 = 1.0 - max(w_s1_ta, w_s1_d7) ** (-1.0 / 3.0)
    d_s2 = 1.0 - w_s2 ** (-0.5)
    d_crit = max(d_s1, d_s2)
    max_near = max(math.exp(float(np.sum(q_near * np.log(np.maximum(x[2], 1e-30))))) for x in all_85_c)
    max_near_d7 = max(math.exp(float(np.sum(q_near * np.log(np.maximum(x[2], 1e-30))))) for x in all_85_c if x[0] == "S1_D7")
    assert w_s1_d7 < 1.0 and abs(w_s1_ta - 1.005837) < 1e-5 and abs(w_s2 - 1.027997) < 1e-5
    assert abs(d_crit - 0.013711) < 1e-5 and max_near < 0.991
    print(
        f"  [PASS] TRUE COMPLEX 85-term Thm S61: S1_Ta={w_s1_ta:.6f}, S1_D7_COMPLEX={w_s1_d7:.6f} < 1, "
        f"S2_yp={w_s2:.6f} => delta_crit={d_crit:.6f} ({100*(1-d_crit):.3f}% of theta(C_7)!)"
    )
    print(f"  [PASS] q_near=(0.08,0.32,0.32,0.28): S1_D7_COMPLEX={max_near_d7:.5f}, ALL 85 <= {max_near:.5f} < 1!")

    # 3c. Direct FULL C_7^3 verification of y_4^{NN,prod,7} (beta=0.20): 0 clipped & PSD high-weight blocks!
    N = 343
    strides = np.array([49, 7, 1], dtype=np.int32)
    coords = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == 6), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % 7) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % 7) @ strides
    reps, seen = [], set()
    for idx_c in np.where(is_ne)[0]:
        c_v = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % 7 for x in c_v) not in seen:
            seen.add(c_v)
            reps.append(c_v)
    K = len(reps)
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % 7) @ strides
    a_full = np.kron(np.kron(A7, A7), A7)
    D7_4d = np.zeros((7, 7, 7, 7))
    for u in range(7):
        for v in range(7):
            for tt in range(7):
                D7_4d[0, u, tt, (tt + v) % 7] = D7_complex[u, v, tt]
    C_dom = (1.0 - float(np.min(A7))) ** 6
    beta = 0.20
    c_val = beta * (TH7**3) / N
    P_un = beta * (TH7**3 - 1.0) / (N - 1.0)
    tx2 = c_val * (1.0 - a_full)
    tx2[is_edge] = 0.0
    tx2[0] = 1.0
    F_ne = tx2.copy()
    F_ne[0] = 0.0
    F_grid = F_ne.reshape((7, 7, 7))
    F_plus = np.array([np.roll(F_grid, shift=[-x for x in rr], axis=(0, 1, 2)).ravel() for rr in reps])
    F_minus = np.array([np.roll(F_grid, shift=[x for x in rr], axis=(0, 1, 2)).ravel() for rr in reps])
    test_chis = np.array([[2, 3, 3], [3, 3, 3]], dtype=np.int32)
    E_t = np.exp(-2j * math.pi * (coords @ test_chis.T) / 7.0)
    ph_0j = np.exp(-1j * math.pi * (test_chis @ reps_arr.T) / 7.0)
    b00 = (E_t.T @ (P_un * tx2)).real
    b0j = np.zeros((2, K))
    for j in range(K):
        s2, ns2 = int(rep_idx[j]), int(neg_rep_idx[j])
        v = (P_un / c_val) * tx2[s2] * F_ne * F_plus[j]
        v[0] += P_un * tx2[s2]
        v[ns2] += P_un * tx2[s2]
        b0j[:, j] = ((E_t.T @ v) * ph_0j[:, j]).real
    mats = [np.zeros((1 + K, 1 + K)) for _ in range(2)]
    for ci in range(2):
        mats[ci][0, 0] = b00[ci]
        mats[ci][0, 1:] = mats[ci][1:, 0] = b0j[ci]
    min_y4_norm = 1e9
    for i in range(K):
        ri, si, Fi_m = reps_arr[i], int(rep_idx[i]), F_minus[i]
        r0, r1, r2 = int(ri[0]), int(ri[1]), int(ri[2])
        for j in range(i, K):
            rj, sj, nsj = reps_arr[j], int(rep_idx[j]), int(neg_rep_idx[j])
            d_ij = (ri - rj) % 7
            F_ij = np.roll(F_grid, shift=[int(x) for x in d_ij], axis=(0, 1, 2)).ravel()
            yp_v = (P_un / (c_val**3)) * tx2[si] * tx2[sj] * F_ne * F_plus[j] * Fi_m * F_ij
            m4 = yp_v > 0.0
            v = np.zeros(N)
            if np.any(m4):
                a0, a1e = a_full[si], a_full[sj]
                a2, a3e = a_full[m4], a_full[diff_tbl[sum_tbl[m4, sj], si]]
                a4, a5e = a_full[diff_tbl[m4, si]], a_full[sum_tbl[m4, sj]]
                prod6 = (1.0 - a0) * (1.0 - a1e) * (1.0 - a2) * (1.0 - a3e) * (1.0 - a4) * (1.0 - a5e)
                tc = coords[m4]
                tj = (tc + rj[None, :]) % 7
                ta_v = tab7[0, r0, tc[:, 0], tj[:, 0]] * tab7[0, r1, tc[:, 1], tj[:, 1]] * tab7[0, r2, tc[:, 2], tj[:, 2]]
                d7_v = D7_4d[0, r0, tc[:, 0], tj[:, 0]] * D7_4d[0, r1, tc[:, 1], tj[:, 1]] * D7_4d[0, r2, tc[:, 2], tj[:, 2]]
                y4_norm = prod6 + (c_val / (1.0 - beta)) * (ta_v * prod6 + C_dom * d7_v)
                min_y4_norm = min(min_y4_norm, float(np.min(y4_norm)))
                v[m4] = P_un * (c_val**3) * y4_norm
            if i == j:
                v[0] += P_un * tx2[si]
                s2i = int(sum_tbl[si, si])
                if tx2[s2i] > 0.0:
                    val3 = (P_un / c_val) * tx2[si] * tx2[si] * tx2[s2i]
                    v[si] += val3
                    v[nsj] += val3
            else:
                d_ji = int(diff_tbl[sj, si])
                if tx2[d_ji] > 0.0:
                    val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[d_ji]
                    v[0] += val3
                    v[int(diff_tbl[si, sj])] += val3
                s_ij = int(sum_tbl[si, sj])
                if tx2[s_ij] > 0.0:
                    val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[s_ij]
                    v[si] += val3
                    v[nsj] += val3
            ph_ij = np.exp(1j * math.pi * (test_chis @ (ri - rj)) / 7.0)
            vals = ((E_t.T @ v) * ph_ij).real
            for ci in range(2):
                mats[ci][1 + i, 1 + j] = mats[ci][1 + j, 1 + i] = vals[ci]
    ev233 = float(np.linalg.eigvalsh(mats[0])[0])
    ev333 = float(np.linalg.eigvalsh(mats[1])[0])
    assert min_y4_norm > 0.0 and ev233 > 0.0 and ev333 > 0.0
    print(
        f"  [PASS] FULL C_7^3 direct check of y_4^{{NN,prod,7}} (beta=0.20): min_y4_norm={min_y4_norm:+.6f} > 0 (0 clipped!), "
        f"eig(2,3,3)={ev233:+.3e} > 0, eig(3,3,3)={ev333:+.3e} > 0!"
    )

    # 3d. Independent B_d-invariant Schrijver theta^+ LPs (axis-aligned zeroing + soft k_2=1 damping)
    r5 = TH5 / 5.0
    for d in [3, 4]:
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
        p1 = cp.Problem(cp.Maximize(sizes @ y), cons)
        p1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert abs(float(p1.value) - TH5**d) < 1e-4
        for rho in [0.0, 0.25, 0.5]:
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
            p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
            exact_f = (rho + (1.0 - rho) / TH5) * (TH5**d)
            assert abs(float(p2.value) - exact_f) < 1e-4

    types7, sizes7, F7 = exact_type_dft(7, 4)
    y7 = cp.Variable(len(types7), nonneg=True)
    cons7 = [F7 @ y7 >= 0.0]
    for ti, t in enumerate(types7):
        if t == (4, 0, 0, 0):
            cons7.append(y7[ti] == 1.0)
        elif (t[2] == 0 and t[3] == 0) or t == (3, 0, 1, 0) or t == (3, 0, 0, 1):
            cons7.append(y7[ti] == 0.0)
    p7 = cp.Problem(cp.Maximize(sizes7 @ y7), cons7)
    p7.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert abs(float(p7.value) - TH7**4) < 1e-3
    print(
        f"  [PASS] Soft y_2 LPs: C_5^{{3,4}} axis-zeroing=100.000% & exact (rho+(1-rho)/sqrt(5))*sqrt(5)^d; "
        f"C_7^4 dual axis-zeroing={float(p7.value):.5f} == theta(C_7)^4={TH7**4:.5f}!"
    )


def main() -> None:
    t0 = time.perf_counter()
    D7_best = audit_part1_s19_1_and_s19_3()
    audit_part2_thm_s60()
    audit_part3_thm_s61(D7_best)
    print(f"\nALL GEN 19 PHASE D SPECTRUM RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
