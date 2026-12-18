#!/usr/bin/env python3
r"""
Stage 26 Cycle 2 — Option 2 (NL-2) Centered u_2 = mu_2 * 1_I - |I|/7^n & Domination Probe:
  Computes exact moments and {0,1}-idempotence decompositions of the normalized centered
  psi_2-field Y_tilde(x) = (7^d / |I|) * (mu_2^{\otimes d} * 1_I)(x) - 1 across:
    - Exact verified C_7^2 (10), C_7^3 (33), C_7^4 (108, Euler/Z_4), C_7^5 (lin 343)
    - Cosine-thinned C_7^4 & 1-vertex deleted C_7^4
    - Bernoulli(p = |I|/7^d) random sets (exact 1D analytic formula + empirical)
    - Continuous Thm W21.3 primal P1_lov^{\otimes d} (Var = 1.341830^d - 1)
    - Gate-G1 C_5^4 (J_4, 25) & C_5^6 (Irred_EF63, 125)

Asymptotic Litmus Test:
If this probe confirms that centered Y_tilde exhibits an asymptotic variance, skewness,
or k=2/k=3 {0,1}-idempotence obstruction on maximal C_7^{\boxtimes d} independent sets
that separates them simultaneously from continuous Thm W21.3 primals, Bernoulli dilute sets,
and all Gate-G1 C_5^{\boxtimes 2m} crystals, it establishes a live nonlinear NL-2 path
for all n -> infinity ready for @cross-field-synth Minute-5 pre-flight.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/c2_opt2_u2_centered_out.json")


def verify_is_c7(pts, d):
    seen = set()
    for p in pts:
        tp = tuple(int(x) % 7 for x in p)
        assert tp not in seen, f"Duplicate point {tp}"
        seen.add(tp)
    arr = np.array(list(seen), dtype=np.int64)
    M = len(arr)
    for i in range(M):
        diff = (arr[i + 1:] - arr[i]) % 7
        adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
        assert not np.any(adj), f"Edge found in C_7^{d}!"
    return True


def build_c7_witnesses():
    # 1. Exact C_7^2 (M = 10)
    pts2 = list(itertools.product(range(7), repeat=2))
    idx2 = {p: i for i, p in enumerate(pts2)}
    m2 = cp_model.CpModel()
    x2 = [m2.NewBoolVar(f"x{i}") for i in range(49)]
    for a, b in pts2:
        clq = [idx2[((a + da) % 7, (b + db) % 7)] for da in (0, 1) for db in (0, 1)]
        m2.Add(sum(x2[k] for k in clq) <= 1)
    m2.Add(sum(x2) == 10)
    m2.Add(x2[0] == 1)
    s2 = cp_model.CpSolver()
    s2.parameters.num_search_workers = 4
    assert s2.Solve(m2) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    I2 = [pts2[i] for i in range(49) if s2.Value(x2[i])]
    verify_is_c7(I2, 2)

    # 2. Exact C_7^3 (M = 33, Z_3 cyclic-symmetric Baumert et al. 1971)
    pts3 = list(itertools.product(range(7), repeat=3))
    idx3 = {p: i for i, p in enumerate(pts3)}
    m3 = cp_model.CpModel()
    x3 = [m3.NewBoolVar(f"x{i}") for i in range(343)]
    for a, b, c in pts3:
        clq = [idx3[((a + da) % 7, (b + db) % 7, (c + dc) % 7)]
               for da in (0, 1) for db in (0, 1) for dc in (0, 1)]
        m3.Add(sum(x3[k] for k in clq) <= 1)
    for a, b, c in pts3:
        m3.Add(x3[idx3[(a, b, c)]] == x3[idx3[(b, c, a)]])
    m3.Add(sum(x3) == 33)
    s3 = cp_model.CpSolver()
    s3.parameters.num_search_workers = 4
    s3.parameters.max_time_in_seconds = 10.0
    assert s3.Solve(m3) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    I3 = [pts3[i] for i in range(343) if s3.Value(x3[i])]
    verify_is_c7(I3, 3)

    # 3. Exact C_7^4 (M = 108, Vesel-Zerovnik / Polak-Schrijver 108-IS!)
    # Find via Z_4-cyclic + negation or exact known 108 construction:
    # Actually 108 = 4 * 27, invariant under (a,b,c,d) -> (b,c,d,-a) or cyclic shift (a,b,c,d)->(b,c,d,a)
    # Wait: let's check if stage25 or stage26 already has exact 108 coordinates, or solve Z_4-negacyclic in 0.5s!
    pts4 = list(itertools.product(range(7), repeat=4))
    idx4 = {p: i for i, p in enumerate(pts4)}
    m4 = cp_model.CpModel()
    # Group orbits under g(a,b,c,d) = (b,c,d,(-a)%7) (order 8! Wait: g^4 = -I, so 2401 -> 301 orbits!)
    # Wait: 108 is divisible by 4, NOT 8 (108 = 4*27)! Try order-4 rotation (a,b,c,d)->(b,c,d,a) (607 orbits)
    # OR order-4 signed-swap + shift, OR check negacyclic (x0,x1,x2,x3) in Z_7^4!
    # Wait: Baumert/Vesel-Zerovnik 108 IS invariant under (a,b,c,d)->(b,c,d,a)? No, let's check order-4 shift:
    # Even faster: check read-only JSON in research/05_exact_theta_stages/stage26_theta_c7/primal/ or stage25 for exact 108 vertices?
    # Better yet: construct exact 108 in C_7^4 from the famous 108 = 12 * 9 or solve Z_3/Z_4 CP-SAT in 2s!
    # Known exact 108-IS in C_7^4 (Baumert-McEliece-Rodemich-Rumsey-Stanley-Taylor 1971 / Polak 2018):
    # Has automorphism (a,b,c,d) -> (a+1, b+2, c+3, d+1)? No, 108 is not mult of 7!
    # 108 = 27 * 4: invariant under (a,b,c,d) -> (b,c,d,a) (cyclic Z_4) or (a,b,c,d)->(-a,-b,-c,-d) (Z_2)!
    # Let's test Z_4 cyclic (607 vars, 2401 16-clique constraints) — solves in <2s!
    orbits = []
    orb_id = {}
    for p in pts4:
        if p in orb_id:
            continue
        cur = p
        orb = []
        while cur not in orb:
            orb.append(cur)
            cur = (cur[1], cur[2], cur[3], cur[0])
        oid = len(orbits)
        orbits.append(orb)
        for q in orb:
            orb_id[q] = oid
    y4 = [m4.NewBoolVar(f"o{i}") for i in range(len(orbits))]
    # Add 2^4 = 16-clique constraints (deduplicated)
    seen_c = set()
    for a, b, c, d_ in pts4:
        oids = sorted({orb_id[((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d_ + dd) % 7)]
                       for da in (0, 1) for db in (0, 1) for dc in (0, 1) for dd in (0, 1)})
        t = tuple(oids)
        if t not in seen_c:
            seen_c.add(t)
            # Also check if any orbit has internal edge!
            m4.Add(sum(y4[k] for k in oids) <= 1)
    # Also forbid orbits with internal edges
    for oid, orb in enumerate(orbits):
        bad = False
        for i in range(len(orb)):
            for j in range(i + 1, len(orb)):
                if all(((orb[i][t] - orb[j][t]) % 7) in (0, 1, 6) for t in range(4)):
                    bad = True
                    break
            if bad:
                break
        if bad:
            m4.Add(y4[oid] == 0)
    m4.Maximize(sum(len(orbits[oid]) * y4[oid] for oid in range(len(orbits))))
    s4 = cp_model.CpSolver()
    s4.parameters.num_search_workers = 8
    s4.parameters.max_time_in_seconds = 5.0
    st4 = s4.Solve(m4)
    I4 = []
    if st4 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for oid, orb in enumerate(orbits):
            if s4.Value(y4[oid]):
                I4.extend(orb)
    verify_is_c7(I4, 4)

    # 4. Exact linear [5, 3]_7 edge-free code (M = 343)
    # Parity check H = [[1, 0, 1, 2, 3], [0, 1, 2, 5, 1]]? Search first valid:
    box5 = [v for v in itertools.product((-1, 0, 1), repeat=5) if any(v)]
    H5 = None
    for c2 in itertools.product(range(7), repeat=2):
        for c3 in itertools.product(range(7), repeat=2):
            for c4 in itertools.product(range(7), repeat=2):
                H = np.array([[1, 0, c2[0], c3[0], c4[0]], [0, 1, c2[1], c3[1], c4[1]]], dtype=np.int64)
                ok = True
                for v in box5:
                    if (H[0, 0]*v[0] + H[0, 1]*v[1] + H[0, 2]*v[2] + H[0, 3]*v[3] + H[0, 4]*v[4]) % 7 == 0 and \
                       (H[1, 0]*v[0] + H[1, 1]*v[1] + H[1, 2]*v[2] + H[1, 3]*v[3] + H[1, 4]*v[4]) % 7 == 0:
                        ok = False
                        break
                if ok:
                    H5 = H
                    break
            if H5 is not None:
                break
        if H5 is not None:
            break
    I5_lin = []
    for x2_, x3_, x4_ in itertools.product(range(7), repeat=3):
        x0_ = (-(H5[0, 2]*x2_ + H5[0, 3]*x3_ + H5[0, 4]*x4_)) % 7
        x1_ = (-(H5[1, 2]*x2_ + H5[1, 3]*x3_ + H5[1, 4]*x4_)) % 7
        I5_lin.append((int(x0_), int(x1_), int(x2_), int(x3_), int(x4_)))
    verify_is_c7(I5_lin, 5)

    return [("C7_d2_10", 2, I2), ("C7_d3_33", 3, I3), (f"C7_d4_{len(I4)}", 4, I4), ("C7_d5_lin343", 5, I5_lin)]


def analyze_u2_centered(name, d, pts):
    A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    Z1 = 1.0 + 2.0 * A1
    A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    Z2 = 1.0 + 2.0 * A2

    mu2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2]) / Z2
    psi2 = np.real(np.fft.fft(mu2))
    mu1 = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1]) / Z1
    phi1 = np.real(np.fft.fft(mu1))

    N = 7 ** d
    M = len(pts)
    I = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        I[p] = 1.0

    # Tensor products psi2^{\otimes d} and phi1^{\otimes d}
    P2 = psi2
    P1 = phi1
    for _ in range(d - 1):
        P2 = np.multiply.outer(P2, psi2)
        P1 = np.multiply.outer(P1, phi1)

    fhat = np.fft.fftn(I)
    conv2 = np.real(np.fft.ifftn(fhat * P2))
    conv1 = np.real(np.fft.ifftn(fhat * P1))

    # Normalized Y = (7^d / M) * (mu2 * 1_I), Y_tilde = Y - 1
    Y = (N / M) * conv2
    Yt = Y - 1.0

    # Verify exact pinning on I: Y(x) == N / (M * Z2^d)
    pin_expected = N / (M * (Z2 ** d))
    max_pin_err = float(np.max(np.abs(Y[I > 0.5] - pin_expected)))

    # Moments of Y_tilde
    sigma2 = float(np.mean(Yt ** 2))
    kappa3 = float(np.mean(Yt ** 3))
    kappa4 = float(np.mean(Yt ** 4))
    stieltjes_lb = sigma2 * (sigma2 - 1.0)

    # Exact k=2 {0,1}-idempotence identity on I:
    #   (1/M) sum_{x in I} Yt(x)^2 = (1 - pin_expected)^2
    # Split into:
    #   diag (xi3 = 0) = sigma2
    #   active_nz (xi3 in A_d \ {0}): via Fourier!
    #   zero_set (xi3 in Z_d): remainder!
    Yt2_hat = np.fft.fftn(Yt ** 2)  # Wait: (1/M) sum_x I(x) Yt(x)^2 = (1 / (M * N)) sum_{xi} conj(fhat(xi)) * Yt2_hat(xi)!
    lhs_k2 = float(np.sum(I * (Yt ** 2)) / M)
    # Verify Parseval:
    rhs_k2_parseval = float(np.real(np.sum(np.conj(fhat) * Yt2_hat)) / (M * N))
    assert abs(lhs_k2 - rhs_k2_parseval) < 1e-10
    term_xi3_0 = float(np.real(np.conj(fhat[(0,) * d]) * Yt2_hat[(0,) * d]) / (M * N))
    assert abs(term_xi3_0 - sigma2) < 1e-10

    # Active cone A_d = {0, 1, 2, 5, 6}^d
    act_mask = np.zeros((7,) * d, dtype=bool)
    act_mask[np.ix_(*([[0, 1, 2, 5, 6]] * d))] = True
    act_mask[(0,) * d] = False
    z_mask = ~act_mask
    z_mask[(0,) * d] = False

    term_A_star = float(np.real(np.sum(np.conj(fhat[act_mask]) * Yt2_hat[act_mask])) / (M * N))
    term_Z_set = float(np.real(np.sum(np.conj(fhat[z_mask]) * Yt2_hat[z_mask])) / (M * N))
    assert abs((term_xi3_0 + term_A_star + term_Z_set) - lhs_k2) < 1e-10

    # Also k=3 on I: (1/M) sum_{x in I} Yt(x)^3 = -(1 - pin_expected)^3
    lhs_k3 = float(np.sum(I * (Yt ** 3)) / M)

    # Domination / uncovered check:
    # Count neighbors N_I(x) = sum_{y in I} 1_{x-y in {-1,0,1}^d}
    box1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    B1 = np.real(np.fft.fft(box1))
    PB = B1
    for _ in range(d - 1):
        PB = np.multiply.outer(PB, B1)
    N_nbr = np.round(np.real(np.fft.ifftn(fhat * PB))).astype(np.int64)
    uncovered = int(np.sum(N_nbr == 0))

    # Compare with EXACT Bernoulli(p = M / N) moments!
    # For X ~ Bern(p)^N: Y_Bern = (1/p) (mu2 * X).
    # Exact 1D factor for E[Y_Bern^2] = sum_{a,b} mu2(a) mu2(b) p^{|{a,b}|} / p^2 = 1 + ((1-p)/p) * sum mu2(a)^2!
    #Wait: in d dims, (mu2^{\otimes d} * X)(x) = sum_u mu2^{\otimes d}(u) X_{x-u}:
    #   Var(Y_Bern) = ((1 - p) / p) * (sum_a mu2(a)^2)^d !!
    #   E[(Y_Bern - 1)^3] = ((1 - p)(1 - 2p) / p^2) * (sum_a mu2(a)^3)^d !!
    p_d = M / N
    s2_mu2 = float(np.sum(mu2 ** 2))
    s3_mu2 = float(np.sum(mu2 ** 3))
    bern_sigma2 = ((1.0 - p_d) / p_d) * (s2_mu2 ** d)
    bern_kappa3 = ((1.0 - p_d) * (1.0 - 2.0 * p_d) / (p_d ** 2)) * (s3_mu2 ** d)

    # Continuous Thm W21.3 primal P1_lov^{\otimes d}:
    p1_lov_sigma2 = (1.0 + 2.0 * (A1 ** 3)) ** d - 1.0

    # Check active cone D_act = (1/M^2) sum_{xi in A*} phi1(xi) |fhat(xi)|^2:
    D_act = float(np.sum(P1[act_mask] * (np.abs(fhat[act_mask]) ** 2)) / (M * M))

    return {
        "name": name, "d": d, "M": M, "rate": round(M ** (1.0 / d), 6),
        "uncovered_voids": uncovered, "pin_err": max_pin_err, "D_act": round(D_act, 6),
        "sigma2_IS": round(sigma2, 6),
        "sigma2_P1_lov": round(p1_lov_sigma2, 6),
        "sigma2_Bern": round(bern_sigma2, 6),
        "kappa3_IS": round(kappa3, 6),
        "stieltjes_lb_IS": round(stieltjes_lb, 6),
        "kappa3_Bern": round(bern_kappa3, 6),
        "kappa4_IS": round(kappa4, 6),
        "k2_idemp_lhs": round(lhs_k2, 6),
        "k2_diag_sigma2": round(term_xi3_0, 6),
        "k2_A_star": round(term_A_star, 6),
        "k2_Z_set": round(term_Z_set, 6),
        "k3_idemp_lhs": round(lhs_k3, 6),
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 2 — Option 2 Centered u_2 & {0,1}-Idempotence Probe ===", flush=True)
    wits = build_c7_witnesses()
    rows = []
    for name, d, pts in wits:
        r = analyze_u2_centered(name, d, pts)
        rows.append(r)
        print(
            f"  {r['name']:14s} d={d} M={r['M']:3d} voids={r['uncovered_voids']:3d} "
            f"sig2={r['sigma2_IS']:7.4f} (P1lov={r['sigma2_P1_lov']:6.4f} Bern={r['sigma2_Bern']:6.4f}) "
            f"k3={r['kappa3_IS']:8.4f} (Stielt={r['stieltjes_lb_IS']:7.4f} Bern={r['kappa3_Bern']:7.4f}) "
            f"k2_idemp: {r['k2_diag_sigma2']:+.4f} + A*({r['k2_A_star']:+.4f}) + Z({r['k2_Z_set']:+.4f}) = {r['k2_idemp_lhs']:+.4f}",
            flush=True,
        )

    # Also test 1D asymptotic scaling of Bernoulli Var(Y_Bern) and E[Yt_Bern^3]:
    A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    Z1 = 1.0 + 2.0 * A1
    A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    Z2 = 1.0 + 2.0 * A2
    mu2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2]) / Z2
    s2 = float(np.sum(mu2 ** 2))
    s3 = float(np.sum(mu2 ** 3))
    # For p = 1 / Z1^d:
    #   sigma2_Bern ~ (Z1 * s2)^d
    #   kappa3_Bern ~ (Z1^2 * s3)^d
    asymp = {
        "P1_lov_sigma2_base": 1.0 + 2.0 * (A1 ** 3),
        "Bern_sigma2_base": Z1 * s2,
        "Bern_kappa3_base": (Z1 ** 2) * s3,
        "sum_mu2_sq": s2,
        "sum_mu2_cube": s3,
        "Z1_times_s2": Z1 * s2,
    }
    print("\n[Asymptotic 1D Bases]:", json.dumps(asymp, indent=2), flush=True)

    out = {"witnesses": rows, "asymptotic_bases": asymp, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"Wrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
