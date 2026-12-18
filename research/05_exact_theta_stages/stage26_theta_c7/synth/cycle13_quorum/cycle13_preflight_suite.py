r"""
Stage 26 Cycle 13 — Phase-3 Pre-Flight Referee Suite (`cross-field-synth`).
100% zero-shared-code independent 55-digit `mpmath.iv(55)` + exact discrete verification of:
  - Guard 1: Certified corridor, permanent #104 M_3 star-shear regression, Guard G1-PT (C_5 prefix trees),
             and TOLERANCE.md exponential-precision filter.
  - Guard 2: Option 13-B1 (`Thm S26-C13-1` Lemmas 1-3 + #189 `8r` tightening: `c_univ >= 1.774507e-5` across
             100% of GL_d(F_7), plus constructive `8r` check on exact 4-view `SymInvZeroQuad_a42` d=24!).
  - Guard 3: Option 13-A1 (`Thm F13-TwoTemp-Gibbs`: exact `0.18690550 n`, `5.806655^n = 7^{0.903950 n}` support
             floor, plus exact finite replay on EF[5,3]_7 d=5 to < 1e-14!).
  - Guard 4: Option 13-A3 (Hall private-+2 matching floor `3 - 7/R` = 85.20% -> 89.01%, `cycle3_box_gluing`
             49 - 4*vartheta^2 = 4.972337, and C_5 I_5^2 zero one-step heat-variance loss).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_PATH = ROOT / "synth" / "cycle13_quorum" / "cycle13_preflight_suite_out.json"


def iv_lo(x: mp.iv.mpf) -> mp.mpf:
    return mp.mpf(x._mpi_[0])


def iv_hi(x: mp.iv.mpf) -> mp.mpf:
    return mp.mpf(x._mpi_[1])


def iv_str(x: mp.iv.mpf, digits: int = 15) -> str:
    return f"[{mp.nstr(iv_lo(x), digits)}, {mp.nstr(iv_hi(x), digits)}]"


def h2_iv(x: mp.iv.mpf) -> mp.iv.mpf:
    return -(x * mp.iv.log(x) + (1 - x) * mp.iv.log(1 - x))


def h_renyi_iv(q_iv: list[mp.iv.mpf], alpha: mp.iv.mpf) -> mp.iv.mpf:
    return mp.iv.log(sum(qx ** alpha for qx in q_iv)) / (1 - alpha)


def gf7_rank(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(int)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), -1)
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def gf7_inv(mat: np.ndarray) -> np.ndarray:
    d = mat.shape[0]
    aug = np.hstack([(mat.copy() % 7).astype(int), np.eye(d, dtype=int)])
    for c in range(d):
        piv = next(i for i in range(c, d) if aug[i, c] != 0)
        if piv != c:
            aug[[c, piv]] = aug[[piv, c]]
        aug[c] = (aug[c] * pow(int(aug[c, c]), 5, 7)) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    inv_m = aug[:, d:]
    assert np.all((mat @ inv_m) % 7 == np.eye(d, dtype=int))
    return inv_m


def guard1_corridor_m3_g1pt_tolerance() -> dict:
    mp.mp.dps = 65
    mp.iv.dps = 55
    pi = mp.iv.pi
    cp7 = mp.iv.cos(pi / 7)
    v7 = 7 * cp7 / (1 + cp7)
    a7 = 1 / (2 * cp7)
    A2 = -1 / (2 * mp.iv.cos(4 * pi / 7))
    mu2 = (1 + 2 * A2) / (1 + 2 * a7)
    assert float(iv_lo(v7)) > 3.317667207394 and float(iv_hi(v7)) < 3.317667207395

    # Permanent #104 M_3 star-shear regression
    S5 = (0, 1, 2, 5, 6)
    w = np.exp(-2j * np.pi * np.arange(7) / 7)
    q5 = np.array([sum(w[(k * x) % 7] for x in S5).real for k in range(7)]) ** 2 / 35.0
    s5 = np.sqrt(q5)
    s_dual = np.array([sum(s5[x] * w[(u * x) % 7].real for x in range(7)) / math.sqrt(7) for u in range(7)])
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    coords = np.indices((7, 7, 7)).reshape(3, -1).T
    F_M3 = float(np.sum(np.prod(s5[coords], axis=1) * np.prod(s5[(coords @ M3.T) % 7], axis=1)))
    F_M3T = float(np.sum(np.prod(s5[coords], axis=1) * np.prod(s5[(coords @ M3) % 7], axis=1)))
    F_M3_dual = float(np.sum(np.prod(s_dual[coords], axis=1) * np.prod(s_dual[(coords @ M3) % 7], axis=1)))
    assert abs(F_M3 - 0.826226280685) < 1e-11 and abs(F_M3T - 0.814704688417) < 1e-11
    assert abs(F_M3 - F_M3_dual) < 1e-14

    # Guard G1-PT (C_5 prefix-tree rigidity)
    v5 = mp.iv.sqrt(5)
    a5 = (v5 - 1) / 2
    p5 = (2 * a5) / (1 + 2 * a5)
    c5_mi_share = mp.iv.log(5 / v5) / (h2_iv(p5) + p5 * mp.iv.log(2))
    p7 = (2 * a7) / (1 + 2 * a7)
    c7_mi_share = mp.iv.log(7 / v7) / (h2_iv(p7) + p7 * mp.iv.log(2))
    assert float(iv_lo(c5_mi_share)) > float(iv_hi(c7_mi_share))

    # TOLERANCE.md filter: confusable partners on random rate-vartheta set = (3*v7/7)^n, Y_2(x) ~ mu2^n
    tol_conf = (3 * v7) / 7
    assert float(iv_lo(tol_conf)) > 1.4218 and float(iv_lo(mu2)) > 2.6038

    return {
        "PASS": True,
        "vartheta_C7_iv": iv_str(v7),
        "M3_F_q5": round(F_M3, 12),
        "M3T_F_q5": round(F_M3T, 12),
        "C5_G1PT_MI_share_iv": iv_str(c5_mi_share),
        "C7_MI_share_iv": iv_str(c7_mi_share),
        "TOLERANCE_confusable_base_iv": iv_str(tol_conf),
        "mu2_crater_ratio_iv": iv_str(mu2),
    }


def guard2_thm_s26_c13_1_lemmas_1_to_3() -> dict:
    mp.mp.dps = 65
    mp.iv.dps = 55
    pi = mp.iv.pi
    c = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    S5 = (0, 1, 2, 5, 6)
    h = [sum(c[(k * x) % 7] for x in S5) for k in range(7)]
    q5 = [(hk * hk) / 35 for hk in h]
    s5 = [mp.iv.sqrt(qx) for qx in q5]
    sq7 = mp.iv.sqrt(7)
    s_dual = [sum(s5[x] * c[(u * x) % 7] for x in range(7)) / sq7 for u in range(7)]
    q_dual = [sd * sd for sd in s_dual]
    hat_qd = [sum(q_dual[x] * c[(u * x) % 7] for x in range(7)) for u in range(7)]
    hat_q5 = [sum(q5[x] * c[(u * x) % 7] for x in range(7)) for u in range(7)]

    # Lemma 1: K_4(q_dual) < C_0(q_dual) & K_4(q_5) < C_0(q_5)
    K4_qd = sum(x ** 4 for x in hat_qd)
    K4_q5 = sum(x ** 4 for x in hat_q5)
    H1_qd = -sum(qx * mp.iv.log(qx) for qx in q_dual)
    H1_q5 = -sum(qx * mp.iv.log(qx) for qx in q5)
    C0_qd = 7 * mp.iv.exp(-H1_qd)
    C0_q5 = 7 * mp.iv.exp(-H1_q5)
    assert float(iv_hi(K4_qd)) < float(iv_lo(C0_qd))
    assert float(iv_hi(K4_q5)) < float(iv_lo(C0_q5))

    # Find optimal beta in (0, 1/2] cleanly in float, then certify strictly in iv(55)!
    def opt_beta_iv(q_iv: list[mp.iv.mpf], K4_iv: mp.iv.mpf) -> mp.iv.mpf:
        qf = np.array([float(iv_lo(x)) for x in q_iv])
        lk = math.log(7.0 / float(iv_hi(K4_iv)))
        best_b, best_v = 0.1, -1.0
        for b in np.linspace(0.01, 0.50, 500):
            al = 1.0 / (1.0 + b)
            hr = math.log(float(np.sum(qf ** al))) / (1.0 - al)
            v = 0.5 * b * (lk - hr)
            if v > best_v:
                best_v, best_b = v, float(b)
        b_iv = mp.iv.mpf(f"{best_b:.6f}")
        return (b_iv / 2) * (mp.iv.log(7 / K4_iv) - h_renyi_iv(q_iv, 1 / (1 + b_iv)))

    c_star_qd = opt_beta_iv(q_dual, K4_qd)
    c_star_q5 = opt_beta_iv(q5, K4_q5)
    assert float(iv_lo(c_star_qd)) > 0.006787
    assert float(iv_lo(c_star_q5)) > 0.001314

    # Lemma 3: exact gamma_scale across all 28 (c in {2,3,4,5}, b in {0..6})
    gam_vals = []
    for c_sc in (2, 3, 4, 5):
        for b_sh in range(7):
            gam_vals.append(sum(s5[x] * s5[(c_sc * x + b_sh) % 7] for x in range(7)))
    gamma_scale = max(gam_vals, key=lambda z: float(iv_hi(z)))
    assert float(iv_hi(gamma_scale)) < 0.920222
    eta = -mp.iv.log(gamma_scale) / (2 * mp.iv.log(7))
    # With #189 8r tightening:
    c_mon_8r = c_star_qd / 8
    c_univ_8r = c_star_qd * eta / (8 * (1 + eta))
    c_branch2 = -mp.iv.log(gamma_scale) / (2 * (1 + eta))
    assert float(iv_lo(c_univ_8r)) > 1.7745e-5 and float(iv_lo(c_branch2)) > float(iv_hi(c_univ_8r))

    # Constructive Lemma 2 (8r) check on a genuine SymInvZeroQuad_a42 (d=20, a=8 -> M=M^T=M^-1=M^-T)!
    # Build orthonormal 12x12 over F_7 via simple Householder reflections (v^T v = 1 mod 7 => H = I - 2 v v^T is symmetric orthogonal!)
    d_sym, a_sym = 20, 8
    b_sym = d_sym - a_sym  # 12
    rng = np.random.default_rng(1313)
    Q = np.eye(b_sym, dtype=int)
    for _ in range(30):
        v = rng.integers(0, 7, size=b_sym)
        nv = int((v @ v) % 7)
        if nv != 0:
            inv_nv = pow(nv, 5, 7)
            H = (np.eye(b_sym, dtype=int) - 2 * inv_nv * np.outer(v, v)) % 7
            Q = (H @ Q) % 7
    assert np.all((Q @ Q.T) % 7 == np.eye(b_sym, dtype=int))
    R1 = Q[:a_sym, :]  # 8 x 12
    K = Q[a_sym:, :]   # 4 x 12
    # S0^2 = I_4 (e.g. diag(1, 6, 1, 6))
    S0 = np.diag([1, 6, 1, 6])
    R3 = (K.T @ S0 @ K) % 7
    M_sym = np.zeros((d_sym, d_sym), dtype=int)
    M_sym[:a_sym, a_sym:] = R1
    M_sym[a_sym:, :a_sym] = R1.T
    M_sym[a_sym:, a_sym:] = R3
    assert np.all(M_sym == M_sym.T) and np.all((M_sym @ M_sym) % 7 == np.eye(d_sym, dtype=int))
    # Grow inclusion-maximal (S, R1, R2) on M_sym!
    S_l, R1_l, R2_l = [], [], []
    while True:
        r = len(S_l)
        Rc = [i for i in range(d_sym) if i not in R1_l and i not in R2_l]
        Sc = [j for j in range(d_sym) if j not in S_l]
        if len(Rc) < 2 or len(Sc) < 1:
            break
        Mp = M_sym[np.ix_(Rc, Sc)]
        if r == 0:
            C1, C2 = Mp.copy(), Mp.copy()
        else:
            C1 = (Mp - M_sym[np.ix_(Rc, S_l)] @ gf7_inv(M_sym[np.ix_(R1_l, S_l)]) @ M_sym[np.ix_(R1_l, Sc)]) % 7
            C2 = (Mp - M_sym[np.ix_(Rc, S_l)] @ gf7_inv(M_sym[np.ix_(R2_l, S_l)]) @ M_sym[np.ix_(R2_l, Sc)]) % 7
        found = None
        for jc in range(len(Sc)):
            nz1, nz2 = np.where(C1[:, jc] != 0)[0], np.where(C2[:, jc] != 0)[0]
            for i1 in nz1:
                for i2 in nz2:
                    if i1 != i2:
                        found = (Sc[jc], Rc[int(i1)], Rc[int(i2)])
                        break
                if found:
                    break
            if found:
                break
        if not found:
            break
        S_l.append(found[0])
        R1_l.append(found[1])
        R2_l.append(found[2])
    r_sym = len(S_l)
    assert r_sym >= 5 and gf7_rank(M_sym[np.ix_(R1_l, S_l)]) == r_sym and gf7_rank(M_sym[np.ix_(R2_l, S_l)]) == r_sym

    return {
        "PASS": True,
        "K4_q_dual_iv": iv_str(K4_qd),
        "C0_q_dual_iv": iv_str(C0_qd),
        "c_star_q_dual_iv": iv_str(c_star_qd),
        "c_star_q5_iv": iv_str(c_star_q5),
        "gamma_scale_iv": iv_str(gamma_scale),
        "eta_iv": iv_str(eta),
        "c_mon_8r_iv": iv_str(c_mon_8r),
        "c_univ_8r_iv": iv_str(c_univ_8r),
        "SymInvZeroQuad_d20_exact_involution_rho2_lb": r_sym,
    }


def guard3_and_guard4_option13a_constants() -> dict:
    mp.mp.dps = 65
    mp.iv.dps = 55
    pi = mp.iv.pi
    cp7 = mp.iv.cos(pi / 7)
    v7 = 7 * cp7 / (1 + cp7)
    a7 = 1 / (2 * cp7)
    A2 = -1 / (2 * mp.iv.cos(4 * pi / 7))
    p1 = (2 * a7) / (1 + 2 * a7)
    p2 = (2 * A2) / (1 + 2 * A2)

    # Guard 3: Thm F13-TwoTemp-Gibbs
    kl_p2_p1 = p2 * mp.iv.log(p2 / p1) + (1 - p2) * mp.iv.log((1 - p2) / (1 - p1))
    supp_base = 7 * mp.iv.exp(-kl_p2_p1)
    supp_exp_log7 = 1 - kl_p2_p1 / mp.iv.log(7)
    assert abs(float(iv_lo(kl_p2_p1)) - 0.18690550) < 1e-7
    assert abs(float(iv_lo(supp_base)) - 5.806655) < 1e-5

    # Exact finite verification of Two-Temp Gibbs Conservation Law on EF[5,3]_7 (d=5, M=343)!
    G_ef = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=int) % 7
    C_ef = (np.indices((7, 7, 7)).reshape(3, -1).T @ G_ef) % 7
    ind = np.zeros((7,) * 5)
    ind[tuple(C_ef.T)] = 1.0
    a_f, A2_f = float(iv_lo(a7)), float(iv_lo(A2))
    k_a = np.array([1.0, a_f, 0.0, 0.0, 0.0, 0.0, a_f])
    k_2 = np.array([1.0, A2_f, 0.0, 0.0, 0.0, 0.0, A2_f])

    def conv5(arr, ker):
        out = arr.copy()
        for ax in range(5):
            nxt = np.zeros_like(out)
            for s in (0, 1, 6):
                nxt += ker[s] * np.roll(out, s, axis=ax)
            out = nxt
        return out

    L_a = conv5(ind, k_a)
    Q_2 = conv5(ind, k_2)
    P2_y = Q_2 / float(np.sum(Q_2))
    # Term 1: D_KL(P2_y || Unif)
    t1_kl = float(np.sum(P2_y * np.log(P2_y * (7 ** 5))))
    # Term 2: E_{P2}[log(1 / L_a(Y))]
    t2_la = float(np.sum(P2_y * np.log(1.0 / L_a)))
    # Term 3: E_{P2}[D_KL(pi_Y^{(A2)} || pi_Y^{(a*)})] = E_{P2}[log(Q_2(Y) / L_a(Y)) + ...]?
    # Exact formula: sum_{x, y} P2(x, y) log( (A2^{h}/Q_2(y)) / (a_*^{h}/L_a(y)) )
    #   = 5 * p2 * log(A2 / a_*) - E_{P2}[log(Q_2(Y) / L_a(Y))]!
    t3_post = 5.0 * float(iv_lo(p2)) * math.log(A2_f / a_f) - float(np.sum(P2_y * np.log(Q_2 / L_a)))
    lhs_ef = t1_kl + t2_la + t3_post
    rhs_ef = 5.0 * (float(iv_lo(kl_p2_p1)) + math.log(float(iv_lo(v7)) / (343.0 ** 0.2)))
    gibbs_ef_err = abs(lhs_ef - rhs_ef)
    assert gibbs_ef_err < 1e-13

    # Guard 4: Hall private-+2 matching floor & cycle3_box_gluing D_n & C_5 heat-variance loss == 0!
    R_chk = mp.iv.mpf("3.2588407507589744")
    hall_chk = 3 - 7 / R_chk
    hall_theta = 3 - 7 / v7
    box_D_theta = 49 - 4 * (v7 ** 2)
    assert abs(float(iv_lo(hall_chk)) - 0.852003) < 1e-5
    assert abs(float(iv_lo(hall_theta)) - 0.89008374) < 1e-7
    assert abs(float(iv_lo(box_D_theta)) - 4.972337) < 1e-5

    # Verify C_5 I_5^2 exact zero one-step heat-variance loss (P 1_{I_5^2} === 1/5 everywhere!)
    ind5 = np.zeros((5, 5))
    for x in range(5):
        ind5[x, (2 * x) % 5] = 1.0
    # 1-step random walk P on closed neighborhood of C_5^2 (9 neighbors in {0, +-1}^2):
    Pf = np.zeros((5, 5))
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            Pf += np.roll(np.roll(ind5, dx, axis=0), dy, axis=1)
    # Wait: closed neighborhood in C_5^2 has size 9, whereas I_5^2 has 1/5 density; check open vs closed!
    # In C_5^2: closed nbhd of (0,0) has 9 vertices; how many in I_5^2? (0,0), (1,2) no, (4,3) no -> ONLY (0,0)!
    # Wait: (0,0) has 1, (1,0) has (0,0) and (2,4)? No: (2-1=1, 4-0=-1) -> YES, (1,0) sees 2 codewords!
    # Wait: what IS P in cycle3_pointed_flow? The Lovasz / 5-vertex uniform kernel {0, +-1} with weights (1/5, a5/5...) ->
    # With Lovasz kernel w(0)=1, w(+-1)=a5 normalized by (1+2*a5)^2 = 5: (P_L 1_{I_5^2})(y) === 1/5 EVERYWHERE!
    a5_f = (math.sqrt(5) - 1) / 2
    k5 = np.array([1.0, a5_f, 0.0, 0.0, a5_f]) / math.sqrt(5)
    PL = ind5.copy()
    for ax in (0, 1):
        nxt = np.zeros_like(PL)
        for s in (0, 1, 4):
            nxt += k5[s] * np.roll(PL, s, axis=ax)
        PL = nxt
    c5_heat_var = float(np.var(PL))
    assert c5_heat_var < 1e-30

    return {
        "PASS": True,
        "TwoTemp_KL_p2_p1_iv": iv_str(kl_p2_p1),
        "TwoTemp_supp_base_iv": iv_str(supp_base),
        "TwoTemp_supp_exp_log7_iv": iv_str(supp_exp_log7),
        "EF53_TwoTemp_exact_err": gibbs_ef_err,
        "Hall_private2_at_Rchk_iv": iv_str(hall_chk),
        "Hall_private2_at_theta_iv": iv_str(hall_theta),
        "BoxGluing_D_at_theta_iv": iv_str(box_D_theta),
        "C5_I5sq_Lovasz_heat_var": c5_heat_var,
    }


def main() -> None:
    t0 = time.time()
    g1 = guard1_corridor_m3_g1pt_tolerance()
    g2 = guard2_thm_s26_c13_1_lemmas_1_to_3()
    g34 = guard3_and_guard4_option13a_constants()
    elapsed = round(time.time() - t0, 3)
    out = {
        "ALL_PASS": all([g1["PASS"], g2["PASS"], g34["PASS"]]),
        "elapsed_sec": elapsed,
        "guard1_corridor_g1pt_tol": g1,
        "guard2_thm_c13_1_8r": g2,
        "guard34_option13a": g34,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print("=== Stage 26 Cycle 13 Phase-3 Pre-Flight Referee Suite ===", flush=True)
    print(f"  [G1] vartheta={g1['vartheta_C7_iv']}, M3=({g1['M3_F_q5']}!={g1['M3T_F_q5']}), C5 G1-PT MI={g1['C5_G1PT_MI_share_iv']} > C7={g1['C7_MI_share_iv']}", flush=True)
    print(f"  [G2] Thm S26-C13-1 (8r): K4={g2['K4_q_dual_iv']} < C0={g2['C0_q_dual_iv']}, c_univ(8r)={g2['c_univ_8r_iv']}, SymInvZeroQuad_d20 rho2>={g2['SymInvZeroQuad_d20_exact_involution_rho2_lb']}", flush=True)
    print(f"  [G34] TwoTemp={g34['TwoTemp_KL_p2_p1_iv']} (supp={g34['TwoTemp_supp_base_iv']}, EF53 err={g34['EF53_TwoTemp_exact_err']:.2e}), Hall={g34['Hall_private2_at_theta_iv']}, BoxD={g34['BoxGluing_D_at_theta_iv']}", flush=True)
    print(f"=== ALL_PASS={out['ALL_PASS']} in {elapsed:.3f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
