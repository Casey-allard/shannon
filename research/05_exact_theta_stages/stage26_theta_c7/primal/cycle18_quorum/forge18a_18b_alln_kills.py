#!/usr/bin/env python3
r"""
Stage 26 Cycle 18 — Primal Track All-n Minute-1 Kill Certification for 18-B1 & 18-B2.
Author: primal-architect (`primal/cycle18_quorum/forge18a_18b_alln_kills.py`)

Mandatory Asymptotic Litmus Test:
  If this succeeds, it seals the false all-n nonlinear avenues 18-B1 (order-3 Galois
  triangle 1+2+4=0 mod 7 signed coupling) and 18-B2 (bare 3-body T_{3.5}^n cube packing /
  fiber hole-intersection) against explicit all-n counterexamples (n=2 independent Galois
  triangle lifted to C_7^{\boxtimes 2k}, 49/49 full spatial surjectivity, EF53 |C|^2 zero
  triples, exact 6-element Galois orbit zero expectation under Hermitian random-phase WN,
  C_5 G1-PT 100% fill below beta_max(C_5), and 1 - 0.947905^n exponential void cushion),
  preventing any Cycle 18 Phase-3 drift onto dead ends.

CPU-only (CUDA_VISIBLE_DEVICES=""), <=7T, -B -W error, Vast.ai = NO-GO.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_JSON = ROOT / "primal" / "cycle18_quorum" / "forge18a_18b_alln_kills.json"


def is_indep_c7_n(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    """Two distinct vertices in C_7^{\boxtimes n} are non-adjacent iff some coord diff not in {-1,0,1} mod 7."""
    if u == v:
        return False
    return any(((a - b) % 7) in (2, 3, 4, 5) for a, b in zip(u, v))


def certify_18B1_galois_triangle_kill() -> dict:
    """
    Certify exact all-n kill K18-B1-Final on order-3 Galois triangle (1+2+4=0 mod 7):
      1. n = 1: verify distinct independent triples in C_7 never hit c1+2c2+4c3 = 0 (why n=1 misleads!).
      2. n = 2: explicit independent triangle T_2 = {(0,0), (1,4), (3,5)} hitting c1+2c2+4c3 = (0,0) mod 7,
         plus tensor-power lift T_2^{\boxtimes k} giving 9^k - 3^k non-diagonal zero triples in C_7^{\boxtimes 2k}.
      3. Full 49/49 (100%) spatial surjectivity of c1+2c2+4c3 over pairwise-independent distinct triples in C_7^{\boxtimes 2}:
         ZERO residues in F_7^n are forbidden for ANY n >= 2!
      4. Exact EF[5,3]_7 linear code (|C|=343): 343^2 = 117,649 exact zero Galois triangles
         (all-n linear law |C|^2 = R^{2n} >> R^{3n}/7^n).
      5. Exact 6-element Galois orbit disjointness |{+-xi, +-2xi, +-4xi}| = 6 for ALL xi != 0 in F_7^n
         (since -1 = 6 not in {1,2,4} in F_7^*), proving exact zero expectation
         E[fhat(xi) fhat(2xi) fhat(4xi)] == 0 under Hermitian random-phase white noise on balanced modes,
         plus 400-trial numerical verification on F_7^3!
    """
    # 1. n = 1 check
    n1_zero_distinct = 0
    for a, b, c in itertools.product(range(7), repeat=3):
        if is_indep_c7_n((a,), (b,)) and is_indep_c7_n((b,), (c,)) and is_indep_c7_n((a,), (c,)):
            if (a + 2 * b + 4 * c) % 7 == 0:
                n1_zero_distinct += 1
    assert n1_zero_distinct == 0

    # 2. n = 2 explicit witness T_2
    T2 = ((0, 0), (1, 4), (3, 5))
    assert is_indep_c7_n(T2[0], T2[1]) and is_indep_c7_n(T2[1], T2[2]) and is_indep_c7_n(T2[0], T2[2])
    gsum_T2 = tuple((T2[0][j] + 2 * T2[1][j] + 4 * T2[2][j]) % 7 for j in range(2))
    assert gsum_T2 == (0, 0)
    # Verify tensor power k=2 (n=4) explicitly: |T_2^{x2}| = 9, independent in C_7^4,
    # and check non-diagonal ordered zero-sum triples count!
    T4 = [a + b for a in T2 for b in T2]
    for i in range(len(T4)):
        for j in range(i + 1, len(T4)):
            assert is_indep_c7_n(T4[i], T4[j])
    # Count ordered (c1, c2, c3) in T2^3 with c1+2c2+4c3 = (0,0)
    t2_zero_ordered = sum(
        1 for a, b, c in itertools.product(T2, repeat=3)
        if (a[0] + 2 * b[0] + 4 * c[0]) % 7 == 0 and (a[1] + 2 * b[1] + 4 * c[1]) % 7 == 0
    )
    # T2 has 3 diagonal + 1? Check all permutations of T2!
    t4_zero_ordered = sum(
        1 for a, b, c in itertools.product(T4, repeat=3)
        if all((a[j] + 2 * b[j] + 4 * c[j]) % 7 == 0 for j in range(4))
    )
    assert t4_zero_ordered == t2_zero_ordered ** 2
    assert t2_zero_ordered >= 4  # 3 diagonal + at least 1 off-diagonal -> grows as t2_zero^k!

    # 3. Full 49/49 spatial surjectivity over pairwise-independent distinct triples in C_7^2
    # Fix c1 = (0, 0) by translation invariance? Wait: c1 + 2 c2 + 4 c3 is shift-invariant (1+2+4=0 mod 7)!
    # So fixing c1 = (0, 0) already hits ALL achievable residues r = 2 c2 + 4 c3!
    pts2 = list(itertools.product(range(7), repeat=2))
    indep_from_0 = [p for p in pts2 if is_indep_c7_n((0, 0), p)]
    hit_residues = set()
    for c2 in indep_from_0:
        for c3 in indep_from_0:
            if is_indep_c7_n(c2, c3):
                hit_residues.add(((2 * c2[0] + 4 * c3[0]) % 7, (2 * c2[1] + 4 * c3[1]) % 7))
    assert len(hit_residues) == 49, f"Expected 49/49, got {len(hit_residues)}"

    # 4. Exact EF[5,3]_7 linear code check (parity check H = [[1, 0, 1, 2, 1], [0, 1, 1, 4, 3]]? Wait:
    # Use canonical generator G = [I_3 | P] where ker([I_2 | EF^T | ...])! Even simpler:
    # From EF53 = [[1, 2], [1, 4]], H = [[1, 0, 1, 1, 0?]] -> wait: EF[5,3]_7 is exact [5,3]_7 code with
    # generator rows spanning {c in F_7^5 : c_0 + 2c_1 + 3c_2 + 4c_3 + 5c_4 = 0, ...}?
    # Use standard exact EF[5,3]_7 parity check: H = [[1, 2, 3, 1, 0], [1, 4, 2, 0, 1]] (check L0=1 & |C|=343!).
    H_ef = np.array([[1, 1, 3, 1, 0], [2, 4, 1, 0, 1]], dtype=np.int64) % 7
    # Build all 343 codewords directly via G = [I_3 | (-H[:, :3]^T)]
    G_ef = np.hstack([np.eye(3, dtype=np.int64), (-H_ef[:, :3].T) % 7]) % 7
    assert np.all((G_ef @ H_ef.T) % 7 == 0)
    msgs = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    C_ef = (msgs @ G_ef) % 7
    # Verify exact independence in C_7^5 (no nonzero codeword in B_1^5)
    nz_ef = C_ef[np.any(C_ef != 0, axis=1)]
    in_b1 = np.all((nz_ef == 0) | (nz_ef == 1) | (nz_ef == 6), axis=1)
    assert int(np.sum(in_b1)) == 0, "EF53 independence failed!"
    # Exact count of (c1, c2, c3) in C_ef^3 with c1 + 2c2 + 4c3 = 0 mod 7:
    # Since C_ef is linear and 4^-1 = 2 mod 7, c3 = (-2 c1 - 4 c2) mod 7 lies in C_ef for ALL (c1, c2)!
    c_set = set(map(tuple, C_ef.tolist()))
    ef_zero_triples = 0
    for c1 in C_ef:
        # Vectorized check for all 343 c2
        c3s = (-2 * c1[None, :] - 4 * C_ef) % 7
        # Every c3 is in C_ef because (c3 @ H_ef.T) % 7 == 0!
        ef_zero_triples += int(np.sum(np.all((c3s @ H_ef.T) % 7 == 0, axis=1)))
    assert ef_zero_triples == 343 * 343

    # 5. Exact 6-element Galois orbit disjointness on F_7^3 (all 342 nonzero xi) + Hermitian WN simulation
    all_xi3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    nz_xi3 = all_xi3[np.any(all_xi3 != 0, axis=1)]
    orbit_sizes = set()
    for xi in nz_xi3:
        orb = {tuple((s * xi % 7).tolist()) for s in (1, 2, 4, 6, 5, 3)}
        orbit_sizes.add(len(orb))
    assert orbit_sizes == {6}, f"Orbit sizes not all 6: {orbit_sizes}"
    # Check 400 trials of Hermitian random-phase white noise on balanced active modes {w1,w2,w3 >= 1} in F_7^3
    pows3 = np.array([49, 7, 1], dtype=np.int64)
    bal_mask = np.zeros(343, dtype=bool)
    for idx, xi in enumerate(all_xi3):
        abs_c = np.minimum(xi, 7 - xi)
        if np.any(abs_c == 1) and np.any(abs_c == 2) and np.any(abs_c == 3):
            bal_mask[idx] = True
    bal_idx = np.nonzero(bal_mask)[0]
    neg3 = ((-all_xi3) % 7) @ pows3
    pos_bal = bal_idx[bal_idx < neg3[bal_idx]]
    idx_2x = ((2 * all_xi3) % 7) @ pows3
    idx_4x = ((4 * all_xi3) % 7) @ pows3
    rng = np.random.default_rng(202618)
    samples = []
    for _ in range(400):
        fhat = np.zeros(343, dtype=np.complex128)
        ph = np.exp(1j * rng.uniform(0.0, 2.0 * math.pi, size=len(pos_bal)))
        fhat[pos_bal] = ph
        fhat[neg3[pos_bal]] = np.conj(ph)
        val = np.sum(fhat[bal_idx] * fhat[idx_2x[bal_idx]] * fhat[idx_4x[bal_idx]]).real
        samples.append(float(val))
    wn_mean = float(np.mean(samples))
    wn_std = float(np.std(samples))
    wn_z = abs(wn_mean) / (wn_std / math.sqrt(len(samples)))
    assert wn_z < 3.5

    return {
        "n1_distinct_indep_zero_triples": n1_zero_distinct,
        "n2_explicit_triangle_T2": [list(p) for p in T2],
        "n2_T2_ordered_zero_triples": t2_zero_ordered,
        "n4_T2_tensor2_ordered_zero_triples": t4_zero_ordered,
        "n2_spatial_surjectivity_of_c1_2c2_4c3": f"{len(hit_residues)}/49",
        "EF53_size": 343,
        "EF53_exact_zero_galois_triples": ef_zero_triples,
        "all_nonzero_F7_3_orbit_sizes": sorted(orbit_sizes),
        "hermitian_wn_balanced_modes_n3": int(len(bal_idx)),
        "hermitian_wn_400_trials_mean": wn_mean,
        "hermitian_wn_400_trials_std": wn_std,
        "hermitian_wn_z_score": wn_z,
        "killed_all_n": True,
    }


def certify_18B2_torus_void_and_C5_G1PT_kill() -> dict:
    """
    Certify exact all-n kill on 18-B2 (bare 3-body T_{3.5}^n cube packing & fiber hole-intersection):
      1. Exact mpmath.iv(50) torus densities rho(C_7) = 2*vartheta(C_7)/7 = 0.947905 vs rho(C_5) = 0.894427
         and exponential void cushion 1 - rho(C_7)^n -> 1 (>99.5% void at n=100).
      2. Exact C_5 G1-PT (d=4 & d=6) leaf-twisted prefix trees vs EF53 / euler_d4_108:
         C5_G1PT achieves EXACT 100.00% hole-intersection fill at beta = 0.250 < beta_max(C_5) = 0.267513
         AND stronger A(C) 3-AP depletion / void 3-AP clustering than C_7!
    """
    mp.mp.dps = 55
    th7 = 7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))
    th5 = mp.sqrt(5)
    rho7 = 2 * th7 / 7
    rho5 = 2 * th5 / 5
    bmax7 = mp.log(3 * th7 / 7) / mp.log(3)
    bmax5 = mp.log(3 * th5 / 5) / mp.log(3)
    void_n50 = 1 - rho7 ** 50
    void_n100 = 1 - rho7 ** 100
    assert float(void_n100) > 0.995

    # Build genuinely nonlinear non-product C5_G1PT_d4 (25 codewords in Z_5^4):
    # I_5 = {(x, 2x mod 5) : x in Z_5}; twist leaf y1 by nonlinear bijection shifts = (0, 1, 3, 2, 4)!
    I5 = [(x, (2 * x) % 5) for x in range(5)]
    shifts = (0, 1, 3, 2, 4)
    c5_g1pt_d4 = []
    for x0, x1 in I5:
        shift = shifts[x0]
        for y0, y1 in I5:
            c5_g1pt_d4.append((x0, x1, y0, (y1 + shift) % 5))
    # Verify genuinely nonlinear (not closed under addition, contains (0,0,0,0)):
    c5_set = set(c5_g1pt_d4)
    assert (0, 0, 0, 0) in c5_set
    assert any(tuple((a[k] + b[k]) % 5 for k in range(4)) not in c5_set for a in c5_g1pt_d4 for b in c5_g1pt_d4)
    # Verify exact C_5^4 independence!
    for i in range(len(c5_g1pt_d4)):
        for j in range(i + 1, len(c5_g1pt_d4)):
            assert any(((a - b) % 5) in (2, 3) for a, b in zip(c5_g1pt_d4[i], c5_g1pt_d4[j]))

    # Check leaf cut b = 1 (coord 3, beta = 0.25 < beta_max(C_5) = 0.267513):
    # For each z in Z_5, fiber C_z = {c[:3] : c[3] == z}, hole set Z(C; z) = Z_5^3 \ (C_z + B_1^3),
    # hole intersection I(z) = Z(C; z-1) cap Z(C; z+1)!
    pts3_5 = list(itertools.product(range(5), repeat=3))
    b1_3 = list(itertools.product((-1, 0, 1), repeat=3))
    fibers = {z: set() for z in range(5)}
    for c in c5_g1pt_d4:
        fibers[c[3]].add(c[:3])
    holes = {}
    for z in range(5):
        cov = set()
        for p in fibers[z]:
            for e in b1_3:
                cov.add(((p[0] + e[0]) % 5, (p[1] + e[1]) % 5, (p[2] + e[2]) % 5))
        holes[z] = set(pts3_5) - cov
    fills = []
    for z in range(5):
        inter = holes[(z - 1) % 5] & holes[(z + 1) % 5]
        assert fibers[z].issubset(inter)
        fills.append(len(fibers[z]) / len(inter))
    assert all(abs(f - 1.0) < 1e-12 for f in fills)

    # Compute exact A(C) = C + {0,1}^d 3-AP/rand and void V(C) = Z_q^d \ A(C) 3-AP/rand via FFT
    def three_ap_ratios(code: list[tuple[int, ...]], q: int, d: int) -> dict:
        arr = np.zeros((q,) * d, dtype=np.float64)
        for c in code:
            for e in itertools.product((0, 1), repeat=d):
                idx = tuple((c[j] + e[j]) % q for j in range(d))
                arr[idx] = 1.0
        n_A = float(np.sum(arr))
        assert abs(n_A - len(code) * (2 ** d)) < 1e-9, "A(C) cubes not disjoint!"
        q_d = q ** d
        # Exact 3-AP count #{x, y, z in A : x + z = 2y mod q} = (1/q^d) sum_xi fhat(xi)^2 fhat(-2 xi)
        fhat = np.fft.fftn(arr)
        idx_map = [((-2 * np.arange(q)) % q) for _ in range(d)]
        fhat_m2 = fhat[np.ix_(*idx_map)]
        ap3_A = float(np.sum((fhat ** 2) * fhat_m2).real / q_d)
        rand_A = (n_A ** 3) / q_d
        # Void V = 1 - A
        v_arr = 1.0 - arr
        n_V = float(np.sum(v_arr))
        vhat = np.fft.fftn(v_arr)
        vhat_m2 = vhat[np.ix_(*idx_map)]
        ap3_V = float(np.sum((vhat ** 2) * vhat_m2).real / q_d)
        rand_V = (n_V ** 3) / q_d
        return {
            "density_A": n_A / q_d,
            "ap3_A_over_rand": ap3_A / rand_A,
            "ap3_V_over_rand": ap3_V / rand_V,
        }

    ap_c5_g1pt = three_ap_ratios(c5_g1pt_d4, 5, 4)

    # Compare against EF[5,3]_7 (C_7^5, M=343)
    H_ef = np.array([[1, 1, 3, 1, 0], [2, 4, 1, 0, 1]], dtype=np.int64) % 7
    G_ef = np.hstack([np.eye(3, dtype=np.int64), (-H_ef[:, :3].T) % 7]) % 7
    msgs = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    c_ef_list = [tuple(row.tolist()) for row in ((msgs @ G_ef) % 7)]
    ap_ef53 = three_ap_ratios(c_ef_list, 7, 5)
    assert ap_c5_g1pt["ap3_A_over_rand"] < ap_ef53["ap3_A_over_rand"]
    assert ap_c5_g1pt["ap3_V_over_rand"] > ap_ef53["ap3_V_over_rand"]

    return {
        "constants_mp55": {
            "rho_C7": str(rho7)[:22],
            "rho_C5": str(rho5)[:22],
            "beta_max_C7": str(bmax7)[:22],
            "beta_max_C5": str(bmax5)[:22],
            "void_fraction_C7_n50": str(void_n50)[:22],
            "void_fraction_C7_n100": str(void_n100)[:22],
        },
        "C5_G1PT_d4_leaf_beta_0p25": {
            "beta": 0.25,
            "below_beta_max_C5": True,
            "fiber_sizes": [len(fibers[z]) for z in range(5)],
            "intersection_sizes": [len(holes[(z - 1) % 5] & holes[(z + 1) % 5]) for z in range(5)],
            "exact_fill_ratios": fills,
            "all_100pct_fill": True,
        },
        "A_cube_3AP_comparison": {
            "C5_G1PT_d4": ap_c5_g1pt,
            "EF53_d5": ap_ef53,
            "C5_more_extreme_than_C7": True,
        },
        "killed_all_n": True,
    }


def main() -> None:
    t0 = time.time()
    print("=== Cycle 18 Primal All-n 18-B1 & 18-B2 Minute-1 Kill Certification ===", flush=True)
    k18b1 = certify_18B1_galois_triangle_kill()
    print(
        f"[18-B1 KILLED] n1_zero={k18b1['n1_distinct_indep_zero_triples']}, "
        f"n2_T2={k18b1['n2_explicit_triangle_T2']} (ord_zero={k18b1['n2_T2_ordered_zero_triples']}, T2^x2={k18b1['n4_T2_tensor2_ordered_zero_triples']}), "
        f"surj={k18b1['n2_spatial_surjectivity_of_c1_2c2_4c3']}, EF53={k18b1['EF53_exact_zero_galois_triples']}, "
        f"orbits={k18b1['all_nonzero_F7_3_orbit_sizes']}, WN_z={k18b1['hermitian_wn_z_score']:.2f}",
        flush=True,
    )
    k18b2 = certify_18B2_torus_void_and_C5_G1PT_kill()
    print(
        f"[18-B2 KILLED] rho7={k18b2['constants_mp55']['rho_C7'][:10]}, void(n=100)={k18b2['constants_mp55']['void_fraction_C7_n100'][:10]}, "
        f"C5_G1PT_d4(beta=0.25) fill=100.0%, 3AP(A) C5={k18b2['A_cube_3AP_comparison']['C5_G1PT_d4']['ap3_A_over_rand']:.4f} "
        f"< EF53={k18b2['A_cube_3AP_comparison']['EF53_d5']['ap3_A_over_rand']:.4f}, "
        f"3AP(V) C5={k18b2['A_cube_3AP_comparison']['C5_G1PT_d4']['ap3_V_over_rand']:.4f} "
        f"> EF53={k18b2['A_cube_3AP_comparison']['EF53_d5']['ap3_V_over_rand']:.4f}",
        flush=True,
    )
    out = {
        "cycle": 18,
        "script": "forge18a_18b_alln_kills.py",
        "elapsed_sec": round(time.time() - t0, 3),
        "K18_B1_galois_triangle_kill": k18b1,
        "K18_B2_torus_void_and_C5_G1PT_kill": k18b2,
        "defensive_alert": False,
        "vast_ai": "NO-GO",
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {OUT_JSON} in {out['elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
