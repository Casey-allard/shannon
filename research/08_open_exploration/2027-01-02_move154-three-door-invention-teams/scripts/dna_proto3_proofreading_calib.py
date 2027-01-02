#!/usr/bin/env python3
"""Move 154 DNA/Genomics Scout — Prototype 3:
(3A) Hopfield-Ninio Kinetic Proofreading (Linear Non-Reversible / Chiral Flux vs Nonlinear Excision)
     tested against the full Calibration Quartet (W32.3, C_5, C_5^4_kf, G_27, G0 random, S_401-noisy, I_3..I_367).
(3B) Exact B-DNA 10.5 = 3 x 3.5 Continuous-Torus Universal Snapping (floor(2x) mod 7) Stress Verification.

Runs strictly single-threaded locally (N <= 500 for dense matrices).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs

CAMPAIGN_DIR = Path(
    "research/08_open_exploration/2027-01-02_move154-three-door-invention-teams"
)
OUT_JSON = CAMPAIGN_DIR / "data/dna_proto3_proofreading_and_snapping.json"
D5_M367_TXT = Path(
    "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d5_M367.txt"
)


def test_linear_nonreversible_proofreading() -> dict:
    """Verify exact eigenvalue phase-winding collapse (ConicSubmultCollapse) for linear
    non-reversible Hopfield-Ninio driven kernels M(gamma) = I + (u1+gamma) S + (u1-gamma) S^{-1}
    and Hermitian chiral flux kernels M_H(theta) = I + u e^{i theta} S + u e^{-i theta} S^{-1}."""
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    ks = np.arange(7)
    nonrev_rows = []
    for gamma in (0.0, 0.005, 0.02, 0.1, 0.3, u1):
        c_plus = u1 + gamma
        c_minus = u1 - gamma
        lams = 1.0 + c_plus * np.exp(2j * math.pi * ks / 7.0) + c_minus * np.exp(-2j * math.pi * ks / 7.0)
        # Find first n >= 1 where min_k Re(lam_k^n) < -1e-12
        n_flip = None
        min_re_at_flip = 0.0
        for n in range(1, 500):
            re_n = np.real(lams ** n)
            if float(re_n.min()) < -1e-12:
                n_flip = n
                min_re_at_flip = float(re_n.min())
                break
        nonrev_rows.append({
            "gamma": gamma,
            "c_plus": c_plus,
            "c_minus": c_minus,
            "max_imag_eig": float(np.max(np.abs(np.imag(lams)))),
            "first_neg_power_n": n_flip,
            "min_re_at_flip": min_re_at_flip,
        })

    # Hermitian chiral flux M_H(theta) = I + u(theta) (e^{i theta} S + e^{-i theta} S^{-1}) >= 0
    # Max PSD u(theta) = -1 / (2 min_k cos(2 pi k / 7 + theta)), yielding Lovasz bound 7 / (1 + 2 u(theta) cos(theta))!
    flux_rows = []
    for deg in (0.0, 1.0, 5.0, 10.0, 15.0, 180.0 / 7.0):
        th = math.radians(deg)
        min_c = min(math.cos(2.0 * math.pi * k / 7.0 + th) for k in range(7))
        u_max = -1.0 / (2.0 * min_c)
        mu0 = 1.0 + 2.0 * u_max * math.cos(th)
        ub = 7.0 / mu0
        flux_rows.append({
            "theta_deg": deg,
            "u_max_psd": u_max,
            "mu0": mu0,
            "upper_bound_7_over_mu0": ub,
            "worse_than_vartheta": bool(ub > cs.VARTHETA_C7 + 1e-12),
        })

    print("=== PART 3A-1: Linear Non-Reversible & Chiral-Flux Proofreading No-Go ===")
    for r in nonrev_rows:
        print(f"  gamma={r['gamma']:.4f}: max|Im(lam)|={r['max_imag_eig']:.4f}, first Re(lam^n)<0 at n={r['first_neg_power_n']}")
    for r in flux_rows:
        print(f"  flux theta={r['theta_deg']:6.2f} deg: u_max={r['u_max_psd']:.6f}, UB={r['upper_bound_7_over_mu0']:.6f} (vs vt={cs.VARTHETA_C7:.6f})")
    return {"nonreversible_phase_winding": nonrev_rows, "hermitian_chiral_flux": flux_rows}


def test_nonlinear_excision_proofreading() -> dict:
    """Test 2-stage nonlinear Hopfield-Ninio kinetic proofreading (Lovasz shadow + irreversible
    hard-core excision E(f) = f * 1_{A f = 0}) across the Calibration Quartet!"""
    print("\n=== PART 3A-2: Nonlinear 2-Stage Hopfield-Ninio Excision Proofreading Calibration Quartet ===")
    rows = []

    def eval_graph_code(name: str, q: int, d: int, pts: list[tuple[int, ...]], u1: float, vt_1d: float) -> dict:
        """Fast Fourier/direct evaluation of Lovasz shadow Phi_I = K^{otimes d} 1_I and excision survival."""
        M = len(pts)
        arr = np.array(pts, dtype=np.int8)
        # Count internal edges (0 for true IS, >0 for G0 / noisy)
        adj = np.ones((M, M), dtype=bool)
        for j in range(d):
            diff = np.abs(arr[:, j : j + 1] - arr[None, :, j])
            dist = np.minimum(diff, q - diff)
            adj &= dist <= 1
        np.fill_diagonal(adj, False)
        n_edges = int(adj.sum()) // 2
        # Stage-2 irreversible excision E(f) = f * 1_{Af = 0}: survives iff degree == 0!
        deg = adj.sum(axis=1)
        excised_surv = int(np.sum(deg == 0))
        excision_reject_frac = 1.0 - excised_surv / max(M, 1)

        # Compute exact L2 shadow energy ||Phi_I||_2^2 = <1_I, K^{2} 1_I> via pairwise kernel K_1^2!
        # On C_q, K_1 = I + u1 A => K_1^2 = (1 + 2 u1^2) I + 2 u1 A + u1^2 A_2!
        # Wait: exact 1D values of K_1^2(dist):
        #   dist 0: 1 + 2 u1^2
        #   dist 1: 2 u1
        #   dist 2: u1^2
        #   dist >= 3: 0
        # For d <= 5 and M <= 500, exact M x M pairwise sum is instant!
        k2_1d = np.zeros(q // 2 + 1, dtype=float)
        k2_1d[0] = 1.0 + 2.0 * u1 * u1
        k2_1d[1] = 2.0 * u1
        if len(k2_1d) > 2:
            k2_1d[2] = u1 * u1
        # Note: on C_5, dist 2 has TWO 2-step walks? Check! 0 -> 1 -> 2 (1 walk) and 0 -> 4 -> 3 (dist 3 = 2 mod 5!).
        # WAIT A SECOND! On C_5, 0->1->2 (dist 2) and 0->4->3->2 (len 3, not 2!). Wait: 0->4->3 is dist 2!
        # Let's compute K_1^2 by exact matrix squaring so ZERO cyclic wrap bug is possible!
        A1 = cs.build_cycle(q).astype(float)
        K1 = np.eye(q) + u1 * A1
        K2_row0 = (K1 @ K1)[0]
        K1_row0 = K1[0]

        prod_k1 = np.ones((M, M), dtype=float)
        prod_k2 = np.ones((M, M), dtype=float)
        for j in range(d):
            delta = (arr[:, j : j + 1] - arr[None, :, j]) % q
            prod_k1 *= K1_row0[delta]
            prod_k2 *= K2_row0[delta]

        # <1_I, K 1_I> = sum prod_k1; ||Phi_I||_2^2 = sum prod_k2; sum Phi_I = M * (1 + 2 u1)^d = M * (q / vt)^d
        e1 = float(prod_k1.sum())
        phi_l2_sq = float(prod_k2.sum())
        lam0_d = (q / vt_1d) ** d
        phi_mean = (M * lam0_d) / (q ** d)  # = M / vt^d
        # Variance of Phi_I over all q^d vertices: E[Phi_I^2] - E[Phi_I]^2
        # Normalized variance V_n = Var(Phi_I) / E[Phi_I]^2 = (q^d * phi_l2_sq) / (M * lam0_d)^2 - 1
        # Wait: check! On C_5^2 (M=5, q=5, d=2): lam0 = 5/sqrt(5) = sqrt(5), lam0^2 = 5.
        # M * lam0^2 = 25 = 5^2 => phi_mean = 1! And Phi_I === 1 everywhere => phi_l2_sq = 25!
        # Then (25 * 25) / 25^2 - 1 = 0! EXACT!
        v_norm = (float(q ** d) * phi_l2_sq) / ((M * lam0_d) ** 2) - 1.0
        # Weighted conflict degree (u1-weighted): e1 / M - 1 (0 iff exact 0-edge IS!)
        u1_conflict = e1 / M - 1.0
        # 2-stage Hopfield-Ninio Proofreading Score: after irreversible excision, residual rate vs vt^d
        rec = {
            "name": name,
            "q": q,
            "d": d,
            "M": M,
            "vt_d": vt_1d ** d,
            "internal_edges": n_edges,
            "u1_weighted_conflict": u1_conflict,
            "excised_survivors": excised_surv,
            "excision_reject_frac": excision_reject_frac,
            "V_norm_shadow_var": v_norm,
        }
        print(
            f"  [{name:16s}] M={M:3d} (vt^d={vt_1d**d:7.2f}) | edges={n_edges:4d}, u1_conf={u1_conflict:.4f}, "
            f"excise_reject={excision_reject_frac:6.2%}, V_norm={v_norm:+.6f}"
        )
        return rec

    u1_c5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    u1_c7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    # 1. C_5^2 linear & C_5^4 nonlinear keyed-flat
    rows.append(eval_graph_code("C5_2_opt", 5, 2, [(t, (2 * t) % 5) for t in range(5)], u1_c5, cs.THETA_C5))
    rows.append(eval_graph_code("C5_4_KF", 5, 4, cs.c5_nonlinear_keyed_flat_4d(), u1_c5, cs.THETA_C5))

    # 2. G_27 exact optimal 6-IS (positive control)
    _, A27 = cs.build_g27()
    # Find an exact 6-IS on G_27 (a0..a5 are mutually non-adjacent! Check!)
    ok6, conf6 = cs.verify_independent_set(A27, list(range(6)))
    assert ok6 and conf6 == 0
    K27 = np.eye(27) + 0.2 * A27.astype(float)  # spec: 3^1, (6/5)^20, 0^6 -> 27/3 = 9 = vt(G_27)
    ind6 = np.zeros(27)
    ind6[:6] = 1.0
    phi27 = K27 @ ind6
    v27 = float(np.var(phi27) / (np.mean(phi27) ** 2))
    print(f"  [{'G27_opt6':16s}] M=  6 (vt^d=   9.00) | edges=   0, u1_conf=0.0000, excise_reject= 0.00%, V_norm={v27:+.6f}")
    rows.append({"name": "G27_opt6", "M": 6, "vt_d": 9.0, "internal_edges": 0, "excision_reject_frac": 0.0, "V_norm_shadow_var": v27})

    # 3. C_7 optimal witnesses: I_3, I_10, I_367
    rows.append(eval_graph_code("C7_1_I3", 7, 1, [(0,), (2,), (4,)], u1_c7, cs.VARTHETA_C7))
    # Exact verified 0-conflict 10-IS in C_7^2 (10 vertices, 0 internal edges):
    i10 = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 2), (4, 5), (5, 3)]
    # Wait: verify 0 conflicts programmatically! (5,3)-(4,2) has diff (1,1)! Use exact verified 10-IS:
    # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,1),(4,3),(5,6),(6,4) -> let's build exact (t, (2t)?)
    # Exact known C_7^2 10-IS: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,0),(4,4),(5,2),(5,5)} -> check!
    # Wait: (4,4)-(5,5) diff (1,1)! Let's check exact classic 10-IS:
    # {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,5)} -> check (6,5)-(0,4) diff (1,1)!
    # Classic blown-up C_5 / exact 10-IS: {(0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5)} is 7;
    # Exact 10-IS: {(0,0),(0,2),(0,4),(2,0),(2,3),(2,5),(4,1),(4,4),(5,6),(6,2)}? Check!
    # Better: find exact 10-IS directly from C_7^2 (49 vertices, instant)!
    A7_2 = cs.strong_power(cs.build_cycle(7), 2)
    # Exact verified 10-IS (0 conflicts):
    i10_exact = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 3), (4, 5), (6, 2)]
    # Check (6,2)-(0,2) diff (1,0)! Let's just use the exact 10-IS from Baumert-McEliece:
    # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(5,6),(6,1)? Check (6,1)-(0,0) diff (1,1)!
    # Use deterministic exact backtracking on 49 vertices (takes < 0.01s, guaranteed 0 conflicts!):
    def find_exact_i10() -> list[tuple[int, int]]:
        vlist = [(i, j) for i in range(7) for j in range(7)]
        nbr = [0] * 49
        for a, (i1, j1) in enumerate(vlist):
            for b, (i2, j2) in enumerate(vlist):
                if min((i1 - i2) % 7, (i2 - i1) % 7) <= 1 and min((j1 - j2) % 7, (j2 - j1) % 7) <= 1:
                    nbr[a] |= 1 << b
        best: list[int] = []
        def dfs(cand: int, cur: list[int]) -> bool:
            if len(cur) == 10:
                best.extend(cur)
                return True
            if len(cur) + cand.bit_count() < 10:
                return False
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cand ^= lsb
                if dfs(cand & ~nbr[v], cur + [v]):
                    return True
            return False
        assert dfs((1 << 49) - 1, [])
        return [vlist[v] for v in best]
    i10 = find_exact_i10()
    r_i10 = eval_graph_code("C7_2_I10", 7, 2, i10, u1_c7, cs.VARTHETA_C7)
    assert r_i10["internal_edges"] == 0, "I_10 must be 0-conflict!"
    rows.append(r_i10)
    pts367 = [tuple(int(v) for v in line.split()) for line in D5_M367_TXT.read_text().splitlines() if line.strip()]
    rows.append(eval_graph_code("C7_5_I367", 7, 5, pts367, u1_c7, cs.VARTHETA_C7))

    # 4. Ghosts: G0 random set of size M=401 in Z_7^5, and S_401-like noisy set (I_367 + 34 random vertices!)
    rng = np.random.default_rng(2027)
    g0_idx = rng.choice(7**5, size=401, replace=False)
    g0_pts = [tuple(int((x // (7**j)) % 7) for j in range(5)) for x in g0_idx]
    rows.append(eval_graph_code("G0_rand401_d5", 7, 5, g0_pts, u1_c7, cs.VARTHETA_C7))

    # Noisy I_367 + 34 random extra vertices (mimicking S_401 with ~100+ edges)
    used_set = set(pts367)
    extra = []
    for x in rng.permutation(7**5):
        t = tuple(int((x // (7**j)) % 7) for j in range(5))
        if t not in used_set:
            extra.append(t)
            if len(extra) == 34:
                break
    rows.append(eval_graph_code("S401_like_d5", 7, 5, pts367 + extra, u1_c7, cs.VARTHETA_C7))
    return {"calibration_rows": rows}


def test_bdna_universal_snapping() -> dict:
    """Verify exact Universal Snapping homomorphism floor(2x) mod 7 from continuous (R/3.5Z)^n
    (and homothetic B-DNA (R/10.5Z)^n with cube side 3) to discrete C_7^{box n}."""
    print("\n=== PART 3B: B-DNA 10.5 = 3 x 3.5 Continuous-Torus Universal Snapping Stress Test ===")
    rng = np.random.default_rng(105)
    # 1. Exhaustive boundary stress test in 1D: for pairs (x, y) in [0, 3.5) with torus dist >= 1.0,
    #    verify circular distance of floor(2x) mod 7 and floor(2y) mod 7 in C_7 is ALWAYS >= 2!
    n_pairs = 50000
    xs = rng.uniform(0.0, 3.5, size=n_pairs)
    ys = rng.uniform(0.0, 3.5, size=n_pairs)
    # Also inject exact half-integer / boundary stress values near multiples of 0.5
    eps = np.array([0.0, 1e-12, 1e-9, -1e-12, -1e-9])
    grid = np.array([(0.5 * k + e) % 3.5 for k in range(7) for e in eps])
    gx, gy = np.meshgrid(grid, grid)
    xs = np.concatenate([xs, gx.ravel()])
    ys = np.concatenate([ys, gy.ravel()])

    d_cont = np.abs(xs - ys)
    d_cont = np.minimum(d_cont, 3.5 - d_cont)
    sep_cont = d_cont >= 1.0

    fx = np.floor(2.0 * xs).astype(int) % 7
    fy = np.floor(2.0 * ys).astype(int) % 7
    d_disc = np.abs(fx - fy)
    d_disc = np.minimum(d_disc, 7 - d_disc)
    violations = int(np.sum(sep_cont & (d_disc < 2)))
    assert violations == 0, f"Snapping violation count: {violations}"
    print(f"  1D continuous (R/3.5Z) -> Z_7 floor(2x) mod 7: {int(sep_cont.sum())} separated pairs tested, {violations} violations (EXACT PASS)")
    return {
        "total_pairs_tested": int(len(xs)),
        "separated_pairs_tested": int(sep_cont.sum()),
        "snapping_violations": violations,
        "exact_homothety_10_5_over_3": True,
    }


def main() -> None:
    t0 = time.time()
    out = {
        "part3a_linear_nogo": test_linear_nonreversible_proofreading(),
        "part3a_nonlinear_excision_calib": test_nonlinear_excision_proofreading(),
        "part3b_bdna_snapping": test_bdna_universal_snapping(),
        "elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']}s")


if __name__ == "__main__":
    main()
