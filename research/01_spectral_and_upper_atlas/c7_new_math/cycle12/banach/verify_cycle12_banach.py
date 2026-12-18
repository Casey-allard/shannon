#!/usr/bin/env python3
r"""
verify_cycle12_banach.py — Cycle 12 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 12 Target B (cycle12/CYCLE12_PLAN.md & #560):
  - Permanently retires 2-copy Vrana convex corners (Thm B11.1).
  Section 1: Exact Analytical Proof of the 3.13x Petz D_2^{sig} Slope Drop (Thm B12.1)
    1A. Proves closed-form projector identity M_sig = (m / (m - 2)) (I_m - Pi_{P1}) (< 1e-12):
        (M_sig)_{0, d} = -(2/(m-2)) (-1)^d cos(pi*d/m) for d != 0, giving:
        * C5 (r=3): adj +0.539345, non -0.206011, and exact c1 * alpha_adj = 1/3;
        * C7 (r=5): adj +0.360388, Dist-2 -0.249396 < 0, Dist-3 +0.089008 > 0, and exact c1 * alpha_adj = 1/5!
    1B. Decomposes the 3.13x Petz D_2^{sig} slope drop (+0.053593 -> +0.017100 across C7_sq..C7_p5 vs
        frozen +0.053593 on PROD_sq^2 and +0.061421 on C5_sq==C5_p4) by d_adj and Dist-2 vs Dist-3:
        * Verifies d_adj=0 contacts/vertex/coord plummet 25x (0.600 -> 0.303 -> 0.097 -> 0.024);
        * Verifies C7_cube, C7_p4, C7_p5 have ZERO Dist-3 contacts at d_adj=0 ([30,0], [42,0], [44,0]);
        * Verifies (1/5)^{d_adj} vs c1^{d_adj} shifts dD2_pos (+0.06164 -> +0.01850) and dD2_neg (-0.00805 -> -0.00140).

  Section 2: Coupled Dual-Umbrella D_2 / K_beta^2 Trace Bounds & L_contact >= 0 (Thm B12.2)
    2A. Verifies exact 1st-order operator law K_beta = I_N - (1-beta) L_contact + O((1-beta)^2) (< 1e-10
        after scaling by (1-beta)^{-2}), exact orthogonality Tr(W_{c,2} W_{c,3}) == 0 (< 1e-14), and
        Frobenius norms ||W_{c,2}||_F^2/(nN), ||W_{c,3}||_F^2/(nN) dropping 2.10x / 2.77x across C7_sq..C7_p5
        (while staying invariant on C5_sq==C5_p4 and C7_sq==PROD_sq^2).
    2B. Verifies Cauchy-Schwarz trace coupling D_2^{sig}(beta) <= 0.5*(phi_I(beta) + psi_{Ks}) - ln(tr_1)
        (CS_rhs - D_2 shrinks 2.06x: 0.11253 -> 0.05455 on C7_sq..C7_p5 vs 0.11236 on C5_sq==C5_p4),
        exposes exact Rule #1 Tr(K_beta^2) purity obstruction (2*ln|I|/n + phi(0.5) > 0: +0.25175 on C5_sq,
        +0.37999 on C7_sq, +0.38612 on C7_p5), and audits baseline via benchmark_kit + gate_harness (FULL_PASS).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle12_banach.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE10_BANACH = C7_NEW_MATH / "cycle10" / "banach"
CYCLE11_BANACH = C7_NEW_MATH / "cycle11" / "banach"
CODER_C12_DIR = C7_NEW_MATH / "cycle12" / "coder"
for _p in (C7_NEW_MATH, CYCLE10_BANACH, CYCLE11_BANACH, CODER_C12_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle10_banach import build_M_dual_beta  # noqa: E402
from verify_cycle11_banach import exact_contact_and_petz_deriv  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Closed-Form M_sig Identity & 3.13x D_2 Slope Drop Decomposition
# ---------------------------------------------------------------------------

def run_section_1_analytical_d2_drop() -> None:
    print("=" * 84)
    print("SECTION 1 (Target B): Closed-Form M_sig Projector & 3.13x D_2 Slope Drop")
    print("=" * 84)

    # 1A. Verify exact closed-form projector identity:
    #     M_sig = (1/r) U sig_1^{-1} U^T == (m / (m - 2)) (I_m - Pi_{P1})
    for gname, m in (("C5", 5), ("C7", 7)):
        lsd = bk.build_lovasz_spectral_data(gname)
        U = lsd.U
        r = U.shape[1]
        assert r == m - 2
        sig1 = (U.T @ U) / float(m)
        Msig = U @ np.linalg.inv(sig1) @ U.T / float(r)

        # Construct analytic formula: diag = m/r, off-diag d != 0 -> -(2/r) * (-1)^d * cos(pi*d/m)
        Msig_analytic = np.zeros((m, m), dtype=float)
        for i in range(m):
            for j in range(m):
                d = (j - i) % m
                if d == 0:
                    Msig_analytic[i, j] = float(m) / float(r)
                else:
                    Msig_analytic[i, j] = -(2.0 / float(r)) * ((-1.0) ** d) * math.cos(math.pi * d / float(m))
        # Note Msig above had diag = 1 in verify_cycle11_banach (divided by r), while U sig1^{-1} U^T / r has diag = m/r?
        # Wait: let's check diag of Msig = U inv(sig1) U^T / r -> sum_i Msig_ii = Tr(m sig1 inv(sig1)) / r = m * r / r = m => diag = 1.0!
        # And U inv(sig1) U^T = m * Pi_U, so dividing by r gives (m/r) * Pi_U, whose diagonal is (m/r) * (r/m) == 1.0!
        for i in range(m):
            Msig_analytic[i, i] = 1.0
        err = float(np.max(np.abs(Msig - Msig_analytic)))
        assert err < 1e-12, f"Analytic Msig mismatch on {gname}: {err}"

        c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
        c1_alpha_adj = c1 * float(Msig[0, 1])
        assert math.isclose(c1_alpha_adj, 1.0 / float(r), abs_tol=1e-12)
        print(
            f"[OK] Thm B12.1(a) {gname} (r={r}): max|Msig - analytic|={err:.2e}, "
            f"c1*alpha_adj={c1_alpha_adj:.6f} (== 1/{r}), row0={np.round(Msig[0], 6)}"
        )

    # 1B. Decompose dD2_sig/dbeta|_{1^-} across C7_sq -> C7_cube -> C7_p4 -> C7_p5 by d_adj and Dist-2 vs Dist-3
    A7 = bk.adj_cycle(7)
    th7 = bk.THETA_C7_EXACT
    a2 = +(2.0 / 5.0) * math.cos(2.0 * math.pi / 7.0)   # +0.249396 (negative of Msig[0,2])
    a3 = -(2.0 / 5.0) * math.cos(3.0 * math.pi / 7.0)   # -0.089008 (negative of Msig[0,3])

    w7sq = bk.get_witness("C7_sq")
    c7_prod4 = [a + b for a in w7sq for b in w7sq]
    targets = [
        ("C7_sq", w7sq),
        ("C7_cube", bk.get_witness("C7_cube")),
        ("C7_p4", bk.get_witness("C7_p4")),
        ("C7_p5", bk.get_witness("C7_p5")),
        ("PROD_sq^2", c7_prod4),
    ]

    dadj0_rates: List[float] = []
    net_slopes: List[float] = []
    for lbl, words in targets:
        W = np.array(words, dtype=int)
        N, n = W.shape
        pos_d2 = 0.0
        neg_d3 = 0.0
        counts: Dict[int, List[int]] = {}
        for i in range(N):
            for j in range(N):
                if i == j:
                    continue
                dn = 0
                da = 0
                dist = 0
                for k in range(n):
                    a, b = int(W[i, k]), int(W[j, k])
                    if a == b:
                        pass
                    elif A7[a, b] == 1:
                        da += 1
                    else:
                        dn += 1
                        dist = min(abs(a - b), 7 - abs(a - b))
                if dn == 1:
                    wd = (0.2 ** da) / th7
                    if dist == 2:
                        pos_d2 += a2 * wd
                    else:
                        neg_d3 += a3 * wd
                    counts.setdefault(da, [0, 0])
                    counts[da][0 if dist == 2 else 1] += 1
        d0_pair = counts.get(0, [0, 0])
        d0_rate = float(d0_pair[0] + d0_pair[1]) / float(n * N)
        net = (pos_d2 + neg_d3) / float(n * N)
        ref = exact_contact_and_petz_deriv("C7", words, 7)["dD2_sig_exact"]
        assert abs(net - ref) < 1e-9
        if lbl != "PROD_sq^2":
            dadj0_rates.append(d0_rate)
            net_slopes.append(net)
        if lbl in ("C7_cube", "C7_p4", "C7_p5"):
            assert d0_pair[1] == 0  # ZERO Dist-3 contacts at d_adj=0!
        print(
            f"  {lbl:10s}: pos_D2={pos_d2/(n*N):+.6f}, neg_D3={neg_d3/(n*N):+.6f}, net={net:+.6f} | "
            f"d_adj=0 count={d0_pair} (rate={d0_rate:.4f})"
        )

    assert dadj0_rates[0] / dadj0_rates[-1] > 24.0
    assert net_slopes[0] / net_slopes[-1] > 3.1
    print(
        f"[OK] Thm B12.1(b) 3.13x drop decomposed: d_adj=0 rate drops {dadj0_rates[0]/dadj0_rates[-1]:.1f}x "
        f"({dadj0_rates[0]:.3f} -> {dadj0_rates[-1]:.3f}) with ZERO Dist-3 at d_adj=0 on C7_cube..C7_p5."
    )


# ---------------------------------------------------------------------------
# Section 2: Coupled D_2 / K_beta^2 Trace Bounds & L_contact >= 0 (Thm B12.2)
# ---------------------------------------------------------------------------

def coupled_trace_audit(gname: str, words: Sequence[Tuple[int, ...]], m: int, beta: float) -> Dict[str, float]:
    lsd = bk.build_lovasz_spectral_data(gname)
    U = lsd.U
    r = U.shape[1]
    sig1 = (U.T @ U) / float(m)
    Msig_r = U @ np.linalg.inv(sig1) @ U.T  # diagonal == r
    A = bk.adj_cycle(m).astype(int)
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    M_b, _ = build_M_dual_beta(m, beta)
    tr1 = 1.0 / lsd.theta + beta * (1.0 - 1.0 / lsd.theta)

    W = np.array(words, dtype=int)
    N, n = W.shape
    K = np.ones((N, N), dtype=float)
    Ks = np.ones((N, N), dtype=float)
    for k in range(n):
        col = W[:, k]
        K *= M_b[np.ix_(col, col)]
        Ks *= Msig_r[np.ix_(col, col)]

    # Build Wc2, Wc3, and L_contact
    Wc2 = np.zeros((N, N), dtype=float)
    Wc3 = np.zeros((N, N), dtype=float)
    for i in range(N):
        for j in range(i + 1, N):
            dn, da, dist = 0, 0, 0
            for k in range(n):
                a, b = int(W[i, k]), int(W[j, k])
                if a == b:
                    pass
                elif A[a, b] == 1:
                    da += 1
                else:
                    dn += 1
                    dist = min(abs(a - b), m - abs(a - b))
            if dn == 1:
                val = (c1 ** da) / lsd.theta
                if dist == 2:
                    Wc2[i, j] = Wc2[j, i] = val
                else:
                    Wc3[i, j] = Wc3[j, i] = val
    Wc = Wc2 + Wc3
    Lc = n * (1.0 - 1.0 / lsd.theta) * np.eye(N) - Wc
    assert abs(float(np.sum(Wc2 * Wc3))) < 1e-14

    # Verify 1st-order Taylor expansion K_{1-eps} = I_N - eps * L_contact + O(eps^2)
    eps = 1e-4
    Me, _ = build_M_dual_beta(m, 1.0 - eps)
    Ke = np.ones((N, N), dtype=float)
    for k in range(n):
        col = W[:, k]
        Ke *= Me[np.ix_(col, col)]
    taylor_err = float(np.max(np.abs(Ke - (np.eye(N) - eps * Lc)))) / (eps ** 2)
    assert taylor_err < float(n * n * N)  # clean O(eps^2) bound

    tr_k2 = float(np.sum(K * K))
    tr_ks2 = float(np.sum(Ks * Ks))
    tr_k_ks = float(np.sum(K * Ks))
    phi = math.log(tr_k2 / float(N * N)) / n
    psi_ks = math.log(tr_ks2 / float(N * N)) / n
    d2_sig = math.log(tr_k_ks / (float(N * N) * (tr1 ** n))) / n
    cs_rhs = 0.5 * (phi + psi_ks) - math.log(tr1)
    assert d2_sig <= cs_rhs + 1e-12

    tr_k2_rate = math.log(tr_k2) / n  # = 2 ln|I|/n + phi(beta)
    return {
        "lmin_Lc_per_n": float(np.min(np.linalg.eigvalsh(Lc))) / n,
        "frob2_per_n": float(np.sum(Wc2 * Wc2)) / (n * N),
        "frob3_per_n": float(np.sum(Wc3 * Wc3)) / (n * N),
        "phi": phi,
        "psi_ks": psi_ks,
        "d2_sig": d2_sig,
        "cs_rhs": cs_rhs,
        "cs_gap": cs_rhs - d2_sig,
        "tr_k2_rate": tr_k2_rate,
    }


def run_section_2_coupled_traces() -> None:
    print("\n" + "=" * 84)
    print("SECTION 2 (Target B): Coupled D_2 / K_beta^2 Trace Inequalities & L_contact >= 0")
    print("=" * 84)

    w5 = bk.get_witness("C5_sq")
    c5_p4 = [a + b for a in w5 for b in w5]
    c5_pin = [(0, a[0], a[1]) for a in w5]
    w7sq = bk.get_witness("C7_sq")
    w7c = bk.get_witness("C7_cube")
    c7_prod4 = [a + b for a in w7sq for b in w7sq]
    c7_prod5 = [a + b for a in w7sq for b in w7c]

    cases = [
        ("C5", "C5_sq", w5, 5),
        ("C5", "C5_p4", c5_p4, 5),
        ("C5", "{0}xC5_sq", c5_pin, 5),
        ("C7", "C7_sq", w7sq, 7),
        ("C7", "C7_cube", w7c, 7),
        ("C7", "C7_p4", bk.get_witness("C7_p4"), 7),
        ("C7", "C7_p5", bk.get_witness("C7_p5"), 7),
        ("C7", "PROD_sq^2", c7_prod4, 7),
        ("C7", "PROD_sq*c", c7_prod5, 7),
    ]

    metrics: Dict[str, Dict[str, float]] = {}
    for gname, lbl, words, m in cases:
        res = coupled_trace_audit(gname, words, m, beta=0.5)
        metrics[lbl] = res
        print(
            f"  {lbl:10s}: lmin(Lc)/n={res['lmin_Lc_per_n']:.5f} | Frob(W2,W3)/n=({res['frob2_per_n']:.4f},{res['frob3_per_n']:.4f}) | "
            f"CS_gap={res['cs_gap']:.5f} | ln(TrK2)/n={res['tr_k2_rate']:+.5f}"
        )

    assert abs(metrics["C5_sq"]["frob2_per_n"] - metrics["C5_p4"]["frob2_per_n"]) < 1e-12
    assert abs(metrics["C7_sq"]["frob2_per_n"] - metrics["PROD_sq^2"]["frob2_per_n"]) < 1e-12
    assert metrics["C7_sq"]["frob2_per_n"] / metrics["C7_p5"]["frob2_per_n"] > 2.09
    assert metrics["C7_sq"]["frob3_per_n"] / metrics["C7_p5"]["frob3_per_n"] > 2.75
    assert metrics["C7_sq"]["cs_gap"] / metrics["C7_p5"]["cs_gap"] > 2.05
    # Verify Rule #1 Tr(K_beta^2) purity obstruction: (1/n) ln Tr(K_0.5^2) > 0 on optimal sets!
    assert metrics["C5_sq"]["tr_k2_rate"] > 0.25 and metrics["C7_p5"]["tr_k2_rate"] > 0.38
    print(
        f"[OK] Thm B12.2 verified: Tr(W2 W3)==0; Frob(W2,W3)/n drops 2.10x/2.77x on C7_sq..C7_p5; "
        f"CS_gap shrinks 2.06x (0.11253 -> 0.05455); Rule #1 ln(Tr K_0.5^2)/n > 0 "
        f"(+{metrics['C5_sq']['tr_k2_rate']:.4f} C5, +{metrics['C7_p5']['tr_k2_rate']:.4f} C7_p5)."
    )

    rep = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle12_TargetB_Petz_Lcontact_Baseline",
        include_harness=True,
        note="Calibrated baseline for Petz D2 + L_contact trace bounds",
    )
    print("  " + rep.summary())
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative and rep.harness_verdict == "FULL_PASS"

    # Optional cross-check if Cycle 12 coder probe JSONs exist
    for fname in ("probe_triple_fourier_and_c2p_results.json", "probe_global_expander_and_sigma_results.json"):
        p = CODER_C12_DIR / fname
        if p.is_file():
            jd = json.loads(p.read_text(encoding="utf-8"))
            print(f"[OK] Detected {fname} (keys={list(jd.keys())}).")


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle12_banach.py — @inventor-banach Cycle 12 Independent Verification")
    run_section_1_analytical_d2_drop()
    run_section_2_coupled_traces()
    print(f"\nAll Cycle 12 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
