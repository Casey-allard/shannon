#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 — Phase A Minute-5 Killer Pre-Flight Verification of #90 (`primal-architect`) & #91 (`dual-theorist`):
  1. Independently verify `Thm S26-C9-3` (2-Line Universal Submatrix-Flatness Theorem, BOTH q_5 and q_dual versions)
     from first principles AND test it across ALL 10/10 of Primal's #90 non-block/Householder/nilpotent/RG2 bosses
     (`primal/cycle9_breakthrough/forge9a_nonblock_and_signed_m6.json`)!
  2. Independently verify `Thm S26-C9-5` (alpha = A_2 = 2.246980, 2v in A_n Active-Cone Spectral Collapse for p >= 3)
     AND check exact M_{2k}^{(A_2)}(H) for 2k = 2, 4, 6, 8, 10 on EF[5,3]_7, AdvEF_MinM2_d4_n10, and Rand_Dense3Blk_d6_n16
     to test the large-k Gaussian threshold (-0.383701 / k vs M_2^{(A_2)})!
  3. Cross-check #90's Forge 9B discrete N_4-quiet & off-half-lattice witnesses (zero overlap / exact N_4 max!).

Runtime hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

PRIMAL_C9 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough")
PRIMAL_C8 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough")
OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle9_breakthrough/preflight_beat1_dual_primal_out.json")

S5 = [0, 1, 2, 5, 6]
PSI_7 = np.array([sum(math.cos(2.0 * math.pi * t * x / 7.0) for x in S5) / 5.0 for t in range(7)], dtype=np.float64)
S_7 = np.sqrt((5.0 / 7.0) * (PSI_7 ** 2))
SD_7 = np.real(np.fft.fft(S_7)) / math.sqrt(7.0)
Q5_HAT = np.real(np.fft.fft(S_7 ** 2))  # Exact [1.0, 0.8, 0.6, 0.6, 0.6, 0.6, 0.8]!
FSH_I1 = np.array([float(np.sum(S_7 * np.roll(S_7, -t))) for t in range(7)], dtype=np.float64)


def mat_inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    aug = np.hstack([(M % 7).astype(int), np.eye(d, dtype=int)])
    for col in range(d):
        piv = next(r for r in range(col, d) if aug[r, col] % 7 != 0)
        if piv != col:
            aug[[col, piv]] = aug[[piv, col]]
        aug[col] = (aug[col] * pow(int(aug[col, col]), 5, 7)) % 7
        for r in range(d):
            if r != col and aug[r, col] != 0:
                aug[r] = (aug[r] - aug[r, col] * aug[col]) % 7
    return aug[:, d:]


def test_thm_c9_3_on_forge9a() -> dict:
    """Test #91 Thm S26-C9-3 (both q_5 and q_dual 2-line formulas) across ALL 10/10 of Primal's #90 non-block bosses!"""
    # First verify Q5_HAT is exact [1, 4/5, 3/5, 3/5, 3/5, 3/5, 4/5]!
    assert float(np.max(np.abs(Q5_HAT - np.array([1.0, 0.8, 0.6, 0.6, 0.6, 0.6, 0.8])))) < 1e-14
    f9a = json.loads((PRIMAL_C9 / "forge9a_nonblock_and_signed_m6.json").read_text())
    bosses = f9a["nonblock_bosses"]
    assert len(bosses) == 10

    rows = []
    n_killed = 0
    for b in bosses:
        nm = b["name"]
        M = np.array(b["M"], dtype=int) % 7
        d = M.shape[0]
        Minv = mat_inv_mod7(M)
        F_rep = b["F"]
        # Try s' = 1, 2, 3 columns (first s' columns, or best greedy columns) across all 4 views {M, M^T, Minv, Minv^T}!
        views = [M, M.T, Minv, Minv.T]
        best_ub = 1e9
        best_tag = ""
        for vi, Vm in enumerate(views):
            for sp in (1, 2, 3):
                W = Vm[:, :sp]  # d x sp
                xi = np.indices((7,) * sp).reshape(sp, -1)  # (sp, 7^sp)
                Wxi = (W @ xi) % 7  # (d, 7^sp)
                # q_5 version: s_dual(0)^sp * sqrt(sum_xi prod_j Q5_HAT[(W xi)_j])
                ub_q5 = (float(SD_7[0]) ** sp) * math.sqrt(float(np.sum(np.prod(Q5_HAT[Wxi], axis=0))))
                # q_dual version: (5/7)^(sp/2) * sqrt(sum_xi prod_j FSH_I1[(W xi)_j])
                ub_qd = ((5.0 / 7.0) ** (0.5 * sp)) * math.sqrt(float(np.sum(np.prod(FSH_I1[Wxi], axis=0))))
                if ub_q5 < best_ub:
                    best_ub = ub_q5
                    best_tag = f"v{vi}_s{sp}_q5"
                if ub_qd < best_ub:
                    best_ub = ub_qd
                    best_tag = f"v{vi}_s{sp}_qd"
        assert F_rep <= best_ub + 1e-10, f"{nm}: VIOLATION F={F_rep} > ub={best_ub}!"
        killed = best_ub < 1.0
        if killed:
            n_killed += 1
        rows.append({
            "name": nm, "d": d, "F_root": round(F_rep ** (1.0 / d), 5),
            "BC_can": round(b.get("BC_can", -1.0), 5),
            "C9_3_ub": round(best_ub, 5), "C9_3_root": round(best_ub ** (1.0 / d), 5),
            "best_tag": best_tag, "KILLED": killed,
        })
        print(f"  [Thm C9-3 {nm:28s}] d={d} F_rt={F_rep**(1/d):.4f} | BC_can={b.get('BC_can', -1):.4f} | C9-3_ub={best_ub:.5f} ({best_ub**(1/d):.4f}^d, {best_tag}) KILLED={killed}", flush=True)
    return {"n_bosses": len(bosses), "n_killed": n_killed, "rows": rows}


def test_thm_c9_5_and_large_k_a2() -> dict:
    """Verify #91 Thm S26-C9-5 (2v in A_n at alpha=A_2) & check M_{2k}^{(A_2)} (2k=2..10) on EF[5,3]_7 & Forge 8B!"""
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    c7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    phi7 = (1.0 + 2.0 * u1 * c7) / (1.0 + 2.0 * u1)
    phi7[3] = phi7[4] = 0.0
    mu_a2 = (1.0 + 2.0 * A2 * c7) / (1.0 + 2.0 * A2)
    mu_a2[2] = mu_a2[5] = 0.0

    # Verify exact coordinate ratios for p = 3, 6, 10!
    ratios = {}
    for p in (2, 3, 6, 10):
        r1 = (abs(mu_a2[1]) ** p) / phi7[2]
        r3 = (abs(mu_a2[3]) ** p) / phi7[1]
        ratios[p] = {"r1": round(r1, 6), "r3": round(r3, 6)}
    assert abs(ratios[3]["r1"] - 0.928575) < 1e-5 and abs(ratios[3]["r3"] - 0.213128) < 1e-5
    assert abs(ratios[6]["r1"] - 0.307734) < 1e-5 and abs(ratios[10]["r1"] - 0.070576) < 1e-5

    # Test on EF[5,3]_7 and selected Forge 8B 3-block codes!
    f8b = json.loads((PRIMAL_C8 / "forge8b_barrier_o12_3block.json").read_text())
    H_list = [("EF[5,3]_7", np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=int))]
    for nm in ("EF_5_3_oplus2_d4_n10", "AdvEF_MinM2_d4_n10", "Rand_Dense3Blk_d6_n16"):
        e = next(x for x in f8b["codes"] if x["name"] == nm)
        H_list.append((nm, np.array(e["H"], dtype=int)))

    rows = []
    for nm, H in H_list:
        d, n = H.shape
        shape = (7,) * d
        u_grid = np.indices(shape).reshape(d, -1)
        xi = (u_grid.T @ H) % 7
        wt = np.sum(xi != 0, axis=1)
        d_min_V = int(wt[wt > 0].min())
        D_act = float(np.sum(np.prod(phi7[xi[wt > 0]], axis=1)))
        spec_a2 = np.prod(mu_a2[xi], axis=1)
        # Check Thm C9-5 for p = 3, 6, 10!
        for p in (3, 6, 10):
            lhs = float(np.sum(np.abs(spec_a2[wt > 0]) ** p))
            ub = (ratios[p]["r1"] ** d_min_V) * D_act
            assert lhs <= ub + 1e-12, f"{nm} p={p}: {lhs} > {ub}"
        # Compute exact M_{2k}^{(A_2)} = E[(Y_2 - 1)^{2k}] for 2k = 2, 4, 6, 8, 10!
        Y2 = np.real(np.fft.ifftn(spec_a2.reshape(shape))) * (7 ** d)
        Z = Y2 - 1.0
        m_logs = {}
        for k2 in (2, 4, 6, 8, 10):
            mv = float(np.mean(Z ** k2))
            m_logs[f"log7_M{k2}_n"] = round(math.log(mv, 7.0) / n, 5)
        # Note floor = -d / n (for EF codes, -0.400; for Rand [16,10], -0.375; target -R_W* = -0.38370!)
        rows.append({"name": nm, "d": d, "n": n, "d_min_V": d_min_V, "D_act": round(D_act, 4), **m_logs})
        print(f"  [Thm C9-5 {nm:22s}] d_min={d_min_V} | log7(M_2,4,6,8,10)/n = ({m_logs['log7_M2_n']:+.4f}, {m_logs['log7_M4_n']:+.4f}, {m_logs['log7_M6_n']:+.4f}, {m_logs['log7_M8_n']:+.4f}, {m_logs['log7_M10_n']:+.4f}) | -d/n={-d/n:+.4f}", flush=True)
    return {"ratios": ratios, "rows": rows}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 9 Phase A Minute-5 Pre-Flight: #90 Forge 9A + #91 Thm C9-3 & Thm C9-5 ===", flush=True)
    r1 = test_thm_c9_3_on_forge9a()
    r2 = test_thm_c9_5_and_large_k_a2()
    elapsed = round(time.perf_counter() - t0, 2)
    out = {"elapsed_sec": elapsed, "thm_c9_3_on_forge9a": r1, "thm_c9_5_large_k": r2}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== COMPLETE in {elapsed:.2f}s (Thm C9-3 killed {r1['n_killed']}/{r1['n_bosses']} Forge 9A bosses!) -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
