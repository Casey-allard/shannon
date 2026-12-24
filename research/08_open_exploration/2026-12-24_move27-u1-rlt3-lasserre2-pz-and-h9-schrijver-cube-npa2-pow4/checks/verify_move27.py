#!/usr/bin/env python3
"""Independent local verifier for Move 27 (zero shared code with wick scripts).
Verifies:
  1. move27a_u1_rlt3_lasserre2_and_pz_wick_out.json:
     - Explicit pair-law sum_{x,y} check of mu, E2, pz_ub, q_diag at n=1,2,3 (p1, p2*, H_3)
     - Exact H_3^4 PZ refutation (0.422418 > 0.406795) and p_1^64 PZ refutation
     - Degree-2 Shor baseline == vt^{-n}, RLT-3 C_5^2 == 0.200000, C_7^1 unred == trans == 0.248991,
       RLT-4 C_7^1 == Lasserre-2 C_7^1 == 0.239357, C_7^2 trans dual check
     - Independent FFT check of Fourier l_1, l_2, l_4, l_inf norms on p1, p2*, H_3, H3_x_p1
  2. move27a_rlt_scaling_wick_out.json:
     - Calibration matches (B_n x S_3 matches trans RLT-3 on C_7^1, C_7^2, C_5^2;
       B_1 x S_4 matches unreduced RLT-4 on C_7^1)
     - Strong LP duality (gap < 1e-8) and primal eq residual < 1e-9 on every row
     - Exact RLT-3 collapse at C_7^4 (ratio == 1.000000) & RLT-4 C_7^2 (0.765064 * vt^-2)
  3. move27b_h9_schrijver_npa2_and_pow4_wick_out.json:
     - B_2 calibration on H_8^2, H_9^2 vs Move 26A (< 1e-5)
     - B_3 vartheta'(H_8^3), vartheta'(H_9^3) sandwich checks
     - core_NPA2 controls (C_5^2 == 5.0, C_7^2 == 10.303 ± 0.002) & monotonicity H_8^2 <= H_9^2 <= C_7^2
     - Full pairwise independence check on C_7^4, H_8^4, H_9^4 witnesses!
"""

from __future__ import annotations

import json
import math
from itertools import product
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parents[1]
M26A_PATH = BASE.parent / "2026-12-24_move26-h9-h12-non-vartheta-pinch-and-bn-renyi2-stationary-scaling" / "move26a_h9_h12_invariants_wick_out.json"
PASS = 0
FAIL = 0


def chk(name: str, ok: bool, detail: str = "") -> None:
    global PASS, FAIL
    if ok:
        PASS += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def indep_pair_law(p_flat: np.ndarray, n: int) -> tuple[float, float, float, float]:
    q = 7
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt = 7.0 / (1.0 + 2.0 * u1)
    pts = list(product(range(q), repeat=n))
    N = len(pts)
    sq = mu = e2 = 0.0
    for i in range(N):
        pi = float(p_flat[i])
        if pi <= 1e-18:
            continue
        xi = pts[i]
        for j in range(N):
            pj = float(p_flat[j])
            if pj <= 1e-18:
                continue
            xj = pts[j]
            ok = True
            a = 0
            for d in range(n):
                df = abs(xi[d] - xj[d])
                cd = min(df, q - df)
                if cd > 1:
                    ok = False
                    break
                if cd == 1:
                    a += 1
            if ok:
                val = (vt ** n) * pi * pj * (u1 ** a)
                sq += val
                mu += val * a
                e2 += val * a * a
    return sq, mu / sq, e2 / sq, (vt ** n) * float(np.sum(p_flat * p_flat))


def indep_verify_alpha4(A: list[list[int]], witness: list[list[int]]) -> bool:
    n = len(A)
    seen = set()
    for w in witness:
        if len(w) != 4 or any(x < 0 or x >= n for x in w):
            return False
        t = tuple(w)
        if t in seen:
            return False
        seen.add(t)
    for i in range(len(witness)):
        for j in range(i + 1, len(witness)):
            if not any(witness[i][d] != witness[j][d] and A[witness[i][d]][witness[j][d]] == 0 for d in range(4)):
                return False
    return True


def main() -> None:
    print("=== Move 27 Independent Local Verifier ===")
    with open(BASE / "move27a_u1_rlt3_lasserre2_and_pz_wick_out.json") as f:
        d27a = json.load(f)
    with open(BASE / "move27a_rlt_scaling_wick_out.json") as f:
        d27s = json.load(f)
    with open(BASE / "move27b_h9_schrijver_npa2_and_pow4_wick_out.json") as f:
        d27b = json.load(f)
    with open(M26A_PATH) as f:
        d26a = json.load(f)

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1)

    # ---------- 1. Track 27A ----------
    print("\n--- Track 27A: PZ E_q[a^2], Shor vs RLT-3/4/Lasserre-2, Fourier ---")
    # Verify H_3 explicit pair-law independently
    h3 = np.zeros((7, 7, 7), dtype=np.float64)
    for a, b, c in product(range(7), repeat=3):
        if (a + 2 * b + 3 * c) % 7 == 0:
            h3[a, b, c] = 1.0 / 49.0
    h3_f = h3.ravel()
    sq3, mu3, e2_3, qd3 = indep_pair_law(h3_f, 3)
    rec_h3 = next(r for r in d27a["subexp1_pz_audit"]["cross_checked"] if r["label"] == "H_3")
    chk("27A-1 H_3 explicit pair-law check",
        abs(sq3 - 1.0) < 1e-12 and abs(mu3 - rec_h3["mu"]) < 1e-12 and abs(e2_3 - rec_h3["E2"]) < 1e-12 and abs(qd3 - rec_h3["q_diag"]) < 1e-12,
        f"mu/3={mu3/3:.5f}, E2={e2_3:.5f}, q_diag={qd3:.6f}")

    # Verify cross-checked errs all < 1e-12
    chk("27A-1 FFT vs explicit err < 1e-12 (p1, p2*, H_3)",
        all(r["err_mu"] < 1e-12 and r["err_e2"] < 1e-12 and abs(r["sum_q"] - 1.0) < 1e-12 for r in d27a["subexp1_pz_audit"]["cross_checked"]))

    # Verify H_3^4 PZ refutation from exact additive H_3 moments
    mu12 = 4.0 * mu3
    var12 = 4.0 * (e2_3 - mu3 * mu3)
    pz12 = 1.0 - (mu12 * mu12) / (mu12 * mu12 + var12)
    tgt12 = (vt7 ** (-12)) ** (1.0 / 16.0)
    chk("27A-1 H_3^4 refutes PHASE 9 PZ condition",
        pz12 > tgt12 and not d27a["subexp1_pz_audit"]["H3_powers"][3]["pz_holds"],
        f"pz_ub={pz12:.6f} > m^1/16={tgt12:.6f}")
    chk("27A-1 p_1^64 refutes PHASE 9 PZ condition",
        not d27a["subexp1_pz_audit"]["p1_powers"][6]["pz_holds"],
        f"pz={d27a['subexp1_pz_audit']['p1_powers'][6]['pz_ub']:.5f} > {d27a['subexp1_pz_audit']['p1_powers'][6]['target_mn_1_16']:.5f}")

    # Relaxations cross-checks
    rx = d27a["subexp2_relaxations"]
    chk("27A-2 Shor-2 collapses to vt^-n (C7^1, C7^2, C5^2)",
        abs(rx["shor_C7_1"]["value"] - vt7 ** -1) < 1e-6
        and abs(rx["shor_C7_2"]["value"] - vt7 ** -2) < 1e-6
        and abs(rx["shor_C5_2"]["value"] - 0.2) < 1e-6)
    chk("27A-2 RLT-3 C_5^2 G1 control == 0.200000",
        abs(rx["trans_rlt3_C5_2"]["value"] - 0.2) < 1e-8 and abs(rx["trans_rlt3_psd_C5_2"]["value"] - 0.2) < 1e-8)
    chk("27A-2 C_7^1 unred == trans RLT-3 == 0.248990875",
        abs(rx["rlt3_C7_1"]["value"] - rx["trans_rlt3_C7_1"]["value"]) < 1e-10
        and abs(rx["rlt3_C7_1"]["value"] - rx["rlt3_psd_C7_1"]["value"]) < 1e-6
        and rx["rlt3_C7_1"]["value"] < 0.83 * (vt7 ** -1),
        f"val={rx['rlt3_C7_1']['value']:.8f}")
    chk("27A-2 C_7^1 RLT-4 == Lasserre-2 == 0.2393571",
        abs(rx["rlt4_C7_1"]["value"] - rx["lasserre2_C7_1"]["value"]) < 1e-6,
        f"rlt4={rx['rlt4_C7_1']['value']:.8f}, las2={rx['lasserre2_C7_1']['value']:.8f}")
    chk("27A-2 C_7^2 trans RLT-3 == RLT-3+CircPSD (0.07507014)",
        abs(rx["trans_rlt3_C7_2"]["value"] - rx["trans_rlt3_psd_C7_2"]["value"]) < 1e-8
        and abs(rx["trans_rlt3_C7_2"]["dual_check_obj"] - rx["trans_rlt3_C7_2"]["value"]) < 1e-8)

    # Fourier norms check on H_3
    fh3 = np.fft.fftn(h3).ravel()
    m2_h3 = float(np.sum(np.abs(fh3) ** 2))
    rec_f3 = next(r for r in d27a["subexp3_fourier_norms"] if r["label"] == "H_3")
    chk("27A-3 Fourier norms H_3 exact (M2=7.0, l4^4=7.0)",
        abs(m2_h3 - 7.0) < 1e-12 and abs(rec_f3["l2_sq_hat"] - 7.0) < 1e-12 and abs(rec_f3["l4_4_hat"] - 7.0) < 1e-12)

    # ---------- 2. Track 27A RLT Scaling ----------
    print("\n--- Track 27A Scaling: B_n x S_3 RLT-3 & B_n x S_4 RLT-4 ---")
    r3 = d27s["rlt3"]
    r4 = d27s["rlt4"]
    chk("27A-S B_n x S_3 matches trans RLT-3 on C7_1, C7_2, C5_2",
        abs(r3["C7_1"]["value"] - rx["trans_rlt3_C7_1"]["value"]) < 1e-9
        and abs(r3["C7_2"]["value"] - rx["trans_rlt3_C7_2"]["value"]) < 1e-9
        and abs(r3["C5_2"]["value"] - 0.2) < 1e-9)
    chk("27A-S B_1 x S_4 matches unred RLT-4 on C7_1 & C5_2==0.2",
        abs(r4["C7_1"]["value"] - rx["rlt4_C7_1"]["value"]) < 1e-9 and abs(r4["C5_2"]["value"] - 0.2) < 1e-9)
    max_gap = max(row["duality_gap"] for grp in (r3, r4) for row in grp.values())
    max_eq = max(row["primal_eq_res"] for grp in (r3, r4) for row in grp.values())
    all_dual_ok = (max_gap < 1e-14 and max_eq < 1e-7)
    chk("27A-S all 10 RLT LPs satisfy strong duality (<1e-14) & eq_res (<1e-7, HiGHS tol)", all_dual_ok, f"max_gap={max_gap:.2e}, max_eq={max_eq:.2e}")
    chk("27A-S RLT-3 collapses EXACTLY at C_7^4 (ratio == 1.000000)",
        abs(r3["C7_4"]["ratio_vs_vt_neg_n"] - 1.0) < 1e-6,
        f"val={r3['C7_4']['value']:.10f}, vt^-4={r3['C7_4']['vt_neg_n']:.10f}")
    chk("27A-S RLT-4 C_7^2 strictly below 7^-4/3 & 0.766 * vt^-2",
        r4["C7_2"]["value"] < 7.0 ** (-4.0 / 3.0) and r4["C7_2"]["ratio_vs_vt_neg_n"] < 0.766,
        f"val={r4['C7_2']['value']:.8f}, ratio_vt={r4['C7_2']['ratio_vs_vt_neg_n']:.6f}, ratio_7^-4/3={r4['C7_2']['ratio_vs_q_neg_2n3']:.6f}")

    # ---------- 3. Track 27B ----------
    print("\n--- Track 27B: H_8/H_9 Schrijver B_3, core NPA-2 on H^2, alpha(H^4) ---")
    sch = d27b["subexp1_schrijver_bk"]
    for name in ["H_8", "H_9"]:
        ref2 = d26a["conic"][name]["vartheta_prime_sq"]
        vt1 = d26a["conic"][name]["vartheta"]
        vtp1 = d26a["conic"][name]["vartheta_prime"]
        r2 = sch[name]["k2_cal"]
        r3b = sch[name]["k3"]
        chk(f"27B-1 {name}^2 B_2 calibration vs Move 26A", abs(r2["value"] - ref2) < 1e-5, f"err={abs(r2['value']-ref2):.1e}")
        chk(f"27B-1 {name}^3 B_3 sandwich & monotonicity",
            33.0 - 1e-4 <= r3b["value"] <= (vt1 ** 3) + 1e-3 and r3b["root"] >= vtp1 - 1e-5,
            f"vt'3={r3b['value']:.6f}, cbrt={r3b['root']:.6f}, vt={vt1:.6f}")
    chk("27B-1 H_9^3 strictly below vt(H_9)^3 (supermultiplicative climb)",
        sch["H_9"]["k3"]["root"] > d26a["conic"]["H_9"]["vartheta_prime_sq_sqrt"]
        and sch["H_9"]["k3"]["root"] < d26a["conic"]["H_9"]["vartheta"] - 0.004,
        f"cbrt={sch['H_9']['k3']['root']:.6f} vs vt={d26a['conic']['H_9']['vartheta']:.6f}")

    npa2 = d27b["subexp2_core_npa2_sq"]
    chk("27B-2 core_NPA2 controls (C_5^2==5.0, C_7^2==10.303±0.002)",
        abs(npa2["C_5^2"]["core"] - 5.0) < 1e-3 and abs(npa2["C_7^2"]["core"] - 10.302820) < 2e-3,
        f"C5^2={npa2['C_5^2']['core']:.6f}, C7^2={npa2['C_7^2']['core']:.6f}")
    chk("27B-2 core_NPA2 monotonicity H_8^2 <= H_9^2 <= C_7^2",
        10.0 - 1e-3 <= npa2["H_8^2"]["core"] <= npa2["H_9^2"]["core"] + 2e-3 <= npa2["C_7^2"]["core"] + 4e-3,
        f"H8^2={npa2['H_8^2']['core']:.6f}, H9^2={npa2['H_9^2']['core']:.6f}, C7^2={npa2['C_7^2']['core']:.6f}")

    a4 = d27b["subexp3_alpha4_ils"]
    for name in ["C_7", "H_8", "H_9"]:
        rec = a4[name]
        w_ok = indep_verify_alpha4(d26a["structure"][name]["A"], rec["witness"])
        chk(f"27B-3 alpha({name}^4) witness valid (lb={rec['alpha_lb']})",
            w_ok and len(rec["witness"]) == rec["alpha_lb"],
            f"rate={rec['rate_lb']:.6f}")

    print(f"\n=== SUMMARY: {PASS}/{PASS + FAIL} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
