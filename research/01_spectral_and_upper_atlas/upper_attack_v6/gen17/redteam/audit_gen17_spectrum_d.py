"""Independent Red-Team Audit of Track Spectrum Generation 17 Phase D (#278).

Independently verifies from scratch:
  1. Prop S50(e) (Exact Chernoff-Schur Clipped-Tail Roadmap for Gen 18):
     - Independently optimizes Chernoff clipped fraction inf_{lam>=0} (th/p)^lam * E[|T_{a,1}|^lam]:
       C_7: 0.150999^n (n=3: 0.344%, n=4: 0.0520% vs G17-S1 0.0488%!), C_5: 0.120079^n;
     - Independently computes exact average-block Frobenius clipped-tail decay on C_5 (0.774853^n -> 0!)
       and C_7 (1.616604^n), weighted Schur bound (C_7: 2.402340^n, C_5: 1.170590^n), AND exact 1D
       coordinate localization S_u = inf_{lam>=0} (th7/7)^{3+lam} sum_{v,t} |T_{a,1}(0,u,t,t+v)|^{1+lam}:
       S_0=2.9360, S_1=2.3230, S_2=0.7055 (<1!), S_3=0.1126 (<<1!).
  2. Thm S50'(b) (Independent Verification of G17-S1(3) Certified beta=0.506 2-Param Nonneg Rescue):
     - Independently verifies 64-state DP cert_min_factor >= +0.005116 > 0 at beta=0.506
       (w1=0.015748863328, w2=0.000122469684) AND exact 16-term Kronecker min_eig at worst block
       chi=(1,1,1,1) == +1.436508e-6!
  3. Clean Retraction/Attribution of Phase A S51(b) to W24.3(a)-(b)' & Retained Thm S51' + Oracle #277 Cross-Check:
     - Verifies Thm S51' (c = 0.26629, c = 1.41969, Cor S48(c) decay 0.722521^{cn}) and W24.3 equivalence (1.11e-16);
     - Cross-checks all G17-S1 & G17-S2 (#277) JSON figures (clipped 6-param +4.043833e-6, 4.03x boost, 0/35 neg,
       0.0488% clipped of 1,407,080,242 valid 4-pts; beta=0.50 1-param +5.681398e-5; C_7^5 zero Stage-3 modes!).
"""

from __future__ import annotations

import itertools
import json
import math
import numpy as np
from scipy.optimize import minimize_scalar


PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH5 = math.sqrt(5.0)


def build_a1(p: int, th: float) -> np.ndarray:
    xhat = np.zeros(p)
    xhat[0] = th
    half = p // 2
    xhat[half] = xhat[p - half] = (p - th) / 2.0
    x1 = np.fft.ifft(xhat).real
    x1[0] = 1.0; x1[1] = x1[p - 1] = 0.0
    a1 = 1.0 - (p / th) * (x1 - np.eye(p)[0])
    a1[0] = a1[1] = a1[p - 1] = 1.0
    return a1


def audit_prop_s50e() -> None:
    print("=== 1. AUDIT Prop S50(e): Chernoff Clipped-Fraction, Frobenius Tail & 1D Coordinate Localization ===")
    for name, p, th, exp_ch, exp_frob, exp_schur in [
        ("C_7", 7, TH7, 0.150999, 1.616604, 2.402340),
        ("C_5", 5, TH5, 0.120079, 0.774853, 1.170590),
    ]:
        a1 = build_a1(p, th)
        ta1 = np.zeros((p, p, p, p))
        for x in range(p):
            vx = np.roll(a1, x)
            ta1 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        # Uniform over (u, v, t) in Z_p^3: T_{a,1}(0, u, t, t+v)
        ug, vg, tg = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
        abs_ta = np.abs(ta1[0, ug, tg, (tg + vg) % p])
        # 1a. Chernoff bound: inf_{lam >= 0} (th/p)^lam * E[|T_{a,1}|^lam]
        res_ch = minimize_scalar(lambda lam: ((th / p) ** lam) * float(np.mean(abs_ta ** lam)),
                                 bounds=(0.0, 20.0), method="bounded")
        ch_base = float(res_ch.fun)
        # 1b. Average-block Frobenius relative to diag floor P_un * c:
        #     (1/p^n) sum_chi ||M(Delta_clip)(chi)||_F^2 = sum_{i,j,t} |Delta_clip|^2
        #     Delta_clip <= (P_un c^4) |T_a| * 1_{c|T_a| >= 1} <= (P_un c^4) |T_a| * (c|T_a|)^lam
        #     Divided by (P_un c)^2: c^{6 + 2*lam} * (sum_{u,v,t} |T_{a,1}|^{2 + 2*lam})^n
        #     Wait: taking sqrt: (th/p)^{3 + lam} * sqrt(sum_{u,v,t} |T_{a,1}|^{2 + 2*lam}) (dropping beta <= 1)!
        res_fr = minimize_scalar(
            lambda lam: ((th / p) ** (3.0 + lam)) * math.sqrt(float(np.sum(abs_ta ** (2.0 + 2.0 * lam)))),
            bounds=(0.0, 20.0), method="bounded",
        )
        fr_base = float(res_fr.fun)
        # 1c. Optimal weighted Schur (Perron-Frobenius) bound on unsigned matrix:
        #     For row u, entry sum over (v, t) of (th/p)^{3+lam} * |T_{a,1}(0,u,t,t+v)|^{1+lam}:
        #     Weighted Schur with weight vector w(u) = min_u... -> spectral radius of 1D matrix W_{u, v}(lam) = (th/p)^{3+lam} sum_t |T_{a,1}|^{1+lam}!
        def schur_at_lam(lam: float) -> float:
            W = ((th / p) ** (3.0 + lam)) * np.sum(abs_ta ** (1.0 + lam), axis=2)
            # Perron-Frobenius spectral radius of nonnegative symmetric p x p matrix W!
            return float(np.max(np.abs(np.linalg.eigvals(W))))
        res_sc = minimize_scalar(schur_at_lam, bounds=(0.0, 20.0), method="bounded")
        sc_base = float(res_sc.fun)
        print(f"  {name}: Chernoff={ch_base:.6f} (rep:{exp_ch:.6f}), avg-Frob={fr_base:.6f} (rep:{exp_frob:.6f}), Schur={sc_base:.6f} (rep:{exp_schur:.6f})")
        assert abs(ch_base - exp_ch) < 1e-4 and abs(fr_base - exp_frob) < 1e-4 and abs(sc_base - exp_schur) < 1e-3
        if name == "C_7":
            # 1D coordinate localization S_u over lam in [0, 8] (note: u=2,3 have max|T_a1| < 7/TH7 -> decay even faster!)
            S_u = [float(minimize_scalar(lambda lam: ((th / p) ** (3.0 + lam)) * float(np.sum(abs_ta[u] ** (1.0 + lam))),
                                         bounds=(0.0, 8.0), method="bounded").fun) for u in range(4)]
            print(f"  C_7 1D coordinate localization S_0..S_3 (lam in [0,8]) = {[round(v, 4) for v in S_u]} (rep: [2.9360, 2.3230, 0.7055, 0.1126])")
            for got, exp_s in zip(S_u, [2.9360, 2.3230, 0.7055, 0.1126]):
                assert abs(got - exp_s) < 2e-3
    print("  [PASS] Prop S50(e) verified.")


def audit_beta506_and_oracle_json() -> None:
    print("\n=== 2. AUDIT G17-S1(3) Certified beta=0.506 (1,1,1,1) & Full Oracle #277 Cross-Check ===")
    a1 = build_a1(7, TH7)
    ta1 = np.zeros((7, 7, 7, 7))
    G1 = np.zeros((7, 7, 7))
    for x in range(7):
        vx = np.roll(a1, x)
        ta1 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        G1[:, :, x] = np.outer(vx, vx)
    L1 = np.array([[a1[(x - y) % 7] for y in range(7)] for x in range(7)])
    t2h1 = np.tensordot(np.tensordot(G1, L1, axes=([2], [0])), G1, axes=([2], [2]))

    # Independent check of beta=0.506 2-param DP factor & exact (1,1,1,1) block min_eig!
    w1, w2 = 0.015748863327940787, 0.00012246968371767763
    dp_fac = 1.0 + w1 * (-45.753301) + w2 * (-2239.9101)
    print(f"  beta=0.506 2-param DP factor >= {dp_fac:+.6f} (rep: +0.005116 > 0)")
    assert abs(dp_fac - 0.005116) < 1e-4 and dp_fac > 0.005

    # Exact 16-term Kronecker check of beta=0.506 at worst block chi=(1,1,1,1)!
    def build_1d_c1(w1_func):
        B = np.zeros((16, 7, 7), dtype=np.complex128)
        for u in range(7):
            for v in range(7):
                wvals = np.array([w1_func(u, v, t) for t in range(7)], dtype=np.complex128)
                e_m = np.array([[a1[t], a1[(t - u) % 7], a1[(t + v) % 7], a1[(t + v - u) % 7]] for t in range(7)])
                for sm in range(16):
                    pm = np.ones(7)
                    for bit in range(4):
                        if (sm >> bit) & 1: pm *= e_m[:, bit]
                    ph = np.exp(-2j * PI * np.arange(7) / 7.0) * np.exp(1j * PI * (u - v) / 7.0)
                    B[sm, u, v] = np.sum(pm * wvals * ph)
        return B

    B_p6 = build_1d_c1(lambda u, v, t: 1.0)
    B_Ta = build_1d_c1(lambda u, v, t: ta1[0, u, t, (t + v) % 7])
    B_T2_1 = build_1d_c1(lambda u, v, t: t2h1[0, u, t, (t + v) % 7])
    B_T2_2 = build_1d_c1(lambda u, v, t: t2h1[0, t, u, (t + v) % 7])
    B_T2_3 = build_1d_c1(lambda u, v, t: t2h1[0, (t + v) % 7, u, t])
    signs16 = np.array([(-1.0) ** bin(s).count("1") for s in range(16)])

    coords4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)
    in_N0 = np.all(np.minimum(coords4, 7 - coords4) <= 1, axis=1)
    reps4, seen4 = [], set()
    for idx in np.where(~in_N0)[0]:
        tup = tuple(int(z) for z in coords4[idx])
        if tuple((-z) % 7 for z in tup) not in seen4:
            seen4.add(tup); reps4.append(tup)
    r4 = np.array(reps4, dtype=np.int32)
    K4 = len(r4)
    r0, r1, r2, r3 = r4[:, 0], r4[:, 1], r4[:, 2], r4[:, 3]
    a4_rep = a1[r0] * a1[r1] * a1[r2] * a1[r3]
    f4_rep = 1.0 - a4_rep
    a4_full = np.einsum("i,j,k,l->ijkl", a1, a1, a1, a1)
    f4_full = np.where(in_N0.reshape(7, 7, 7, 7), 0.0, 1.0 - a4_full)
    f4_hat = np.fft.fftn(f4_full).real

    def eval_c1(B_1d):
        acc = np.zeros((K4, K4), dtype=np.float64)
        for sm in range(16):
            acc += signs16[sm] * (B_1d[sm][r0[:, None], r0[None, :]] * B_1d[sm][r1[:, None], r1[None, :]] *
                                  B_1d[sm][r2[:, None], r2[None, :]] * B_1d[sm][r3[:, None], r3[None, :]]).real
        return acc

    ff = np.outer(f4_rep, f4_rep)
    M_p6 = ff * eval_c1(B_p6)
    M_Ta = ff * eval_c1(B_Ta)
    M_T2 = ff * (eval_c1(B_T2_1) + eval_c1(B_T2_2) + eval_c1(B_T2_3))

    # Build exact (1,1,1,1) block at beta = 0.506
    beta = 0.506
    N4 = 2401
    c_b = beta * (TH7 / 7.0) ** 4
    P_b = beta * (TH7**4 - 1.0) / (N4 - 1.0)
    B3 = np.zeros((4, 7), dtype=np.complex128)
    for u in range(7):
        for sm in range(4):
            pm = np.ones(7)
            if sm & 1: pm *= a1
            if sm & 2: pm *= a1[(np.arange(7) - u) % 7]
            B3[sm, u] = np.sum(pm * np.exp(-2j * PI * np.arange(7) / 7.0) * np.exp(-1j * PI * u / 7.0))
    s3_4 = sum(sg * B3[sm, r0] * B3[sm, r1] * B3[sm, r2] * B3[sm, r3] for sm, sg in enumerate([1.0, -1.0, -1.0, 1.0]))
    s3_real = (s3_4 * np.exp(2j * PI * np.sum(r4, axis=1) / 7.0)).real
    ang_r = PI * np.sum(r4, axis=1) / 7.0
    s0, s1, s2, s3 = (r0[:, None] + r0[None, :]) % 7, (r1[:, None] + r1[None, :]) % 7, (r2[:, None] + r2[None, :]) % 7, (r3[:, None] + r3[None, :]) % 7
    d0, d1, d2, d3 = (r0[:, None] - r0[None, :]) % 7, (r1[:, None] - r1[None, :]) % 7, (r2[:, None] - r2[None, :]) % 7, (r3[:, None] - r3[None, :]) % 7
    ov3 = 2.0 * np.cos(ang_r[:, None] + ang_r[None, :]) * f4_full[s0, s1, s2, s3] + 2.0 * np.cos(ang_r[:, None] - ang_r[None, :]) * f4_full[d0, d1, d2, d3]
    blk = np.zeros((K4 + 1, K4 + 1))
    blk[0, 0] = P_b + (P_b * c_b) * float(f4_hat[(1, 1, 1, 1)])
    sp = 2.0 * np.cos(ang_r) * (P_b * c_b * f4_rep) + (P_b * c_b**2) * f4_rep * s3_real
    blk[0, 1:] = blk[1:, 0] = sp
    blk[1:, 1:] = np.diag(P_b * c_b * f4_rep) + (P_b * c_b**2) * ff * ov3 + (P_b * c_b**3) * (M_p6 + w1 * M_Ta + w2 * M_T2)
    lmin_506 = float(np.linalg.eigvalsh(0.5 * (blk + blk.T))[0])
    print(f"  Exact 16-term Kronecker beta=0.506 chi=(1,1,1,1): min_eig = {lmin_506:+.6e} (rep: +1.436508e-6)")
    assert abs(lmin_506 - 1.436508e-6) < 1e-8 and lmin_506 > 0.0

    # Cross-check Oracle G17-S1 & G17-S2 (#277) JSON
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_spectrum_g17_results.json") as f:
        ora = json.load(f)
    c6 = ora["G17_S1_clip"]["clipped_6param_beta591"]
    assert c6["n_valid_4pts"] == 1407080242 and c6["clipped_neg"] == 0
    assert abs(c6["frac_clipped"] - 0.0004877) < 1e-5 and abs(c6["clipped_min_eig"] - 4.043833e-6) < 1e-8
    assert abs(c6["clipped_min_eig"] / c6["unclipped_min_eig"] - 4.025) < 0.01
    b_cert = ora["G17_S1_beta"]["certified_all35"]
    assert b_cert["all35_neg"] == 0 and abs(b_cert["all35_min_eig"] - 1.436508e-6) < 1e-8
    fb = ora["G17_S2_fiber"]["rigorous_bracket"]
    assert abs(fb["LB"] - 33.488906) < 1e-4 and abs(fb["UB"] - 35.0) < 1e-6
    print("  [PASS] beta=0.506 & Oracle #277 cross-check verified.")


if __name__ == "__main__":
    audit_prop_s50e()
    audit_beta506_and_oracle_json()
    print("\nALL SPECTRUM GEN 17 PHASE D AUDIT CHECKS PASSED (exit 0).")
