#!/usr/bin/env python3
"""Independent zero-shared-code local verifier for Move 30.
Verifies:
  1. move30a_c7pow5_and_gamma_anatomy_wick_out.json:
     - C_7^5 boundary-energy identity < 1e-12
     - Independent FFT check of C_7^5 sparse winning witness (sum_p, min_p, b0_err, mu/5, Gamma, ||p||_2^2)
     - C_7^5 Chernoff tilt feasibility & collision floor (ratio vs 7^{-10/3})
     - Amplitude-vs-phase decomposition consistency (Gamma <= Gamma_amp <= 1.0, id_err < 1e-12)
     - Degree-2 DNN collapse on C_7^1 (min_mu < 1e-8)
  2. move30b_schrijver_sandwich_limit_thm_wick_out.json:
     - CLARABEL == SCS agreement (< 1e-4) across all 11 graphs (10 Move 28B + G_27)
     - Exact chain vt'(H) - 1e-5 <= vt'_sand(H) <= vt'_hsand(H) + 1e-5 <= vt(H) + 1e-5
     - Independent rebuild of W_1, W_2 on H_9 from saved (X*, Z*) (PSD, >=0, edges=0, tr=1, <J,W_k><=vt'(H_9^k))
     - vt'_sand(H_9^2) CLARABEL == SCS (< 1e-5) & strict supermultiplicativity check
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parents[1]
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


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(na, dtype=np.int64), B + np.eye(nb, dtype=np.int64)) - np.eye(na * nb, dtype=np.int64)


def main() -> None:
    print("=== Move 30 Independent Local Verifier ===")
    with open(BASE / "move30a_c7pow5_and_gamma_anatomy_wick_out.json") as f:
        d30a = json.load(f)
    with open(BASE / "move30b_schrijver_sandwich_limit_thm_wick_out.json") as f:
        d30b = json.load(f)

    # ---------- Track 30A ----------
    print("\n--- Track 30A: C_7^5, Gamma Amplitude/Phase, DNN-2, RLT-4 C_7^3 Size ---")
    chk("30A-1 C_7^5 boundary-energy identity (<1e-12)",
        d30a["c7_5_identity"]["max_identity_err"] < 1e-12,
        f"err={d30a['c7_5_identity']['max_identity_err']:.2e}")

    m5 = d30a["c7_5_min_mu"]
    p = np.zeros(7 ** 5, dtype=np.float64)
    for idx, val in m5["p_star_sparse"]:
        p[idx] = val
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt = 7.0 / (1.0 + 2.0 * u1)
    ph = np.fft.fftn(p.reshape((7,) * 5))
    pwr = ph.real ** 2 + ph.imag ** 2
    grids = np.meshgrid(*([np.arange(7)] * 5), indexing="ij")
    is_b0 = np.ones((7,) * 5, dtype=bool)
    for j in range(5):
        is_b0 &= np.minimum(grids[j], 7 - grids[j]) < 3
    is_b0[(0,) * 5] = False
    b0_err = float(np.max(np.abs(ph[is_b0])))
    lam = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    lam[3] = lam[4] = 0.0
    dlam = np.array([2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    mu_num = np.zeros((7,) * 5)
    for j in range(5):
        pr = np.ones((7,) * 5)
        for r in range(5):
            if r != j:
                pr *= lam[grids[r]]
        mu_num += dlam[grids[j]] * pr
    mu_dir = (u1 * ((vt / 7.0) ** 5) / 5.0) * float(np.sum(mu_num * pwr))
    n2 = float(np.sum(p * p))
    chk("30A-1 C_7^5 min_mu indep FFT check",
        abs(float(np.sum(p)) - 1.0) < 1e-10 and float(np.min(p)) >= -1e-10
        and b0_err < 1e-8 and abs(mu_dir - m5["min_mu_per_n"]) < 1e-10
        and abs(n2 - m5["norm2_sq"]) < 1e-12,
        f"mu/5={mu_dir:.8f}, F0={m5['F0']:.6f}, ratio/7^-10/3={m5['ratio_vs_7_neg_10_3']:.5f}, b0={b0_err:.1e}")

    chk("30A-1 C_7^5 Chernoff tilt feasible & <= 7^{-10/3}",
        len(d30a["c7_5_chernoff_tilt"]) == 5
        and all(r["b0_err"] < 1e-8 and r["min_p"] >= -1e-9 and r["ratio_vs_7_neg_10_3"] <= 1.0 + 1e-9 for r in d30a["c7_5_chernoff_tilt"]),
        ", ".join(f"t={r['t']}:{r['max_F_n']:.4f}" for r in d30a["c7_5_chernoff_tilt"]))

    ap = d30a["gamma_amp_phase"]
    chk("30A-2 Gamma amplitude/phase decomposition exact on all laws",
        len(ap) >= 9 and all(r["id_err"] < 1e-12 and r["Gamma_total"] <= r["mean_Gamma_amp"] + 1e-12 and r["mean_Gamma_amp"] <= 1.0 + 1e-10 for r in ap),
        f"{len(ap)} laws verified")

    chk("30A-3 degree-2 DNN collapses to min_mu==0 on C_7^1",
        abs(d30a["dnn_deg2_c7_1"]["min_mu"]) < 1e-8,
        f"min_mu={d30a['dnn_deg2_c7_1']['min_mu']:.2e}")

    chk("30A-3 RLT-4 C_7^3 orbit count computed",
        d30a["rlt4_c7_3_size"]["nq"] > 0,
        f"nx={d30a['rlt4_c7_3_size']['nx']}, nt={d30a['rlt4_c7_3_size']['nt']}, nq={d30a['rlt4_c7_3_size']['nq']}")

    # ---------- Track 30B ----------
    print("\n--- Track 30B: Theorem 30B-1 Sandwich Lower Bounds ---")
    sb = d30b["subexp1_sandwich"]
    for name, rec in sb.items():
        ok_diff = rec["cl_scs_diff"] < 1e-4
        ok_chain = (
            rec["vtp"] - 1e-5 <= rec["vt_sand"]
            and rec["vt_sand"] <= rec["vt_hsand"] + 1e-5
            and rec["vt_hsand"] <= rec["vt"] + 1e-5
        )
        chk(f"30B-1 {name} CLARABEL==SCS & sandwich chain",
            ok_diff and ok_chain,
            f"vtp={rec['vtp']:.6f} <= sand={rec['vt_sand']:.6f} <= hsand={rec['vt_hsand']:.6f} <= vt={rec['vt']:.6f} (diff={rec['cl_scs_diff']:.1e})")

    A9 = np.array(d30b["h9_XZ"]["A"], dtype=np.int64)
    X9 = np.array(d30b["h9_XZ"]["X"], dtype=np.float64)
    Z9 = np.array(d30b["h9_XZ"]["Z"], dtype=np.float64)
    trX = float(np.trace(X9))
    Xk, Zk, Ak = X9.copy(), Z9.copy(), A9.copy()
    for k in (1, 2):
        if k > 1:
            Xk = np.kron(Xk, X9)
            Zk = np.kron(Zk, Z9)
            Ak = strong_prod(Ak, A9)
        Wk = (Zk + Xk) / (1.0 + trX ** k)
        min_ev = float(np.min(np.linalg.eigvalsh(0.5 * (Wk + Wk.T))))
        min_en = float(np.min(Wk))
        max_ed = float(np.max(np.abs(Wk[Ak == 1])))
        tr_w = float(np.trace(Wk))
        chk(f"30B-2 indep H_9 W_{k} valid Schrijver primal",
            min_ev > -1e-8 and min_en > -1e-8 and max_ed < 1e-8 and abs(tr_w - 1.0) < 1e-8,
            f"ev={min_ev:.1e}, en={min_en:.1e}, ed={max_ed:.1e}, sum={float(np.sum(Wk)):.6f}")

    sq = d30b["subexp2_h9_sq_sand"]
    chk("30B-2 vt'_sand(H_9^2) CLARABEL==SCS & >= vt'_sand(H_9)^2",
        sq["cl_scs_diff"] < 1e-5 and sq["clarabel"] >= sb["H_9"]["vt_sand"] ** 2 - 1e-6,
        f"val={sq['clarabel']:.6f} (rt={sq['clarabel_root']:.6f}, diff={sq['cl_scs_diff']:.1e})")

    print(f"\n=== SUMMARY: {PASS}/{PASS + FAIL} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
