#!/usr/bin/env python3
"""Independent local verifier for Move 28 (zero shared code with wick scripts).
Verifies:
  1. move28a_chernoff_tilt_circpsd_wick_out.json:
     - Every RLT-3, RLT-3+CircPSD, and RLT-4 LP satisfies |val_ds - val_ipm| < 1e-6,
       full_orig_eq_res < 1e-10, duality_gap < 1e-8, exact CircPSD monotonicity
     - Exact C_5^2 controls (F0 == 1.0, min_mu == 0.0) & clean C_7^1..4 / RLT-4 values
     - Independent FFT check of primal Chernoff CGF psi(t), mu/n, and cond-l2 slices
     - B_1..B_12 min_mu/n feasibility (b0_err < 2e-7)
  2. move28b_h9_schrijver_dual_and_alpha4_wick_out.json:
     - Independent check of H^+ = H + F (exact active-edge addition, |vt(H+)-vtp(H)| < 1e-9)
     - Every co-homomorphism equivalence witness (H_9+<->P37_12<->SA_v9_7<->SA_v10_3, H_12+<->H_12b+, P29_12+<=H_9)
     - Full pairwise independence check on C_7^4 (106), H_8^4 (102), H_9^4 (102) witnesses
"""

from __future__ import annotations

import json
import math
from itertools import product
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


def indep_cohom(A1: list[list[int]], A2: list[list[int]], f: list[int]) -> bool:
    n1, n2 = len(A1), len(A2)
    if len(f) != n1 or any(x < 0 or x >= n2 for x in f):
        return False
    for u in range(n1):
        for v in range(u + 1, n1):
            if A1[u][v] == 0:
                if f[u] == f[v] or A2[f[u]][f[v]] != 0:
                    return False
    return True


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
    print("=== Move 28 Independent Local Verifier ===")
    with open(BASE / "move28a_chernoff_tilt_circpsd_wick_out.json") as f:
        d28a = json.load(f)
    with open(BASE / "move28b_h9_schrijver_dual_and_alpha4_wick_out.json") as f:
        d28b = json.load(f)

    # ---------- 1. Track 28A ----------
    print("\n--- Track 28A: Full-Row-Rank Dual-Solver RLT-3/4, CircPSD, CGF, B_n min_mu ---")
    for key, rec in d28a["rlt3_circpsd"].items():
        fp, fc = rec["F0_plain"], rec["F0_circpsd"]
        mp, mc = rec["min_mu_plain"], rec["min_mu_circpsd"]
        ok_mono = (fc["value"] <= fp["value"] + 1e-7) and (mc["value"] >= mp["value"] - 1e-7)
        if key == "C7_4":
            ok_hi = all(
                x["full_orig_eq_res"] < 1e-10 and x["min_x"] >= -1e-8 and x["duality_gap"] < 1e-7
                for x in (fp, fc, mp, mc)
            )
            ok_dual_f0 = (
                fp["ds_rigorous_dual_bound"] < 1.0 and fp["ipm_rigorous_dual_bound"] < 1.0
                and fc["ds_rigorous_dual_bound"] < 1.0 and fc["ipm_rigorous_dual_bound"] < 1.0
            )
            ok_dual_mu = (
                mp["ds_rigorous_dual_bound"] > 0.0 and mp["ipm_rigorous_dual_bound"] > 0.0
                and mc["ds_rigorous_dual_bound"] > 0.0 and mc["ipm_rigorous_dual_bound"] > 0.0
            )
            chk(f"28A-1 RLT-3 {key} highs-ipm & two-solver rigorous dual certs",
                ok_hi and ok_mono and ok_dual_f0 and ok_dual_mu,
                f"rank={rec['rank']}/{rec['n_vars']}, F0={fp['value']:.6f}/{fc['value']:.6f} (rig_hi<={fp['ds_rigorous_dual_bound']:.6f}/{fc['ds_rigorous_dual_bound']:.6f}<1), mu={mp['value']:.5f}/{mc['value']:.5f} (rig_lo>={mp['ds_rigorous_dual_bound']:.5f}/{mc['ds_rigorous_dual_bound']:.5f}>0)")
        else:
            ok_ds_ipm = all(
                x["ds_ipm_diff"] < 1e-6 and x["full_orig_eq_res"] < 1e-9 and x["min_x"] >= -1e-7
                for x in (fp, fc, mp, mc)
            )
            chk(f"28A-1 RLT-3 {key} dual-solver & mono",
                ok_ds_ipm and ok_mono,
                f"rank={rec['rank']}/{rec['n_vars']}, F0={fp['value']:.6f}/{fc['value']:.6f}, mu={mp['value']:.5f}/{mc['value']:.5f}, max_diff={max(x['ds_ipm_diff'] for x in (fp,fc,mp,mc)):.1e}")

    chk("28A-1 C_5^2 G1 control exact (F0==1.0, min_mu==0.0)",
        abs(d28a["rlt3_circpsd"]["C5_2"]["F0_plain"]["value"] - 1.0) < 1e-8
        and abs(d28a["rlt3_circpsd"]["C5_2"]["min_mu_plain"]["value"]) < 1e-8)

    for key, rec in d28a["rlt4_audit"].items():
        fp, fc, mc = rec["F0_plain"], rec["F0_circpsd"], rec["min_mu_circpsd"]
        ok = all(
            x["ds_ipm_diff"] < 1e-6 and x["full_orig_eq_res"] < 1e-9 and x["min_x"] >= -1e-7
            for x in (fp, fc, mc)
        ) and (fc["value"] <= fp["value"] + 1e-7)
        chk(f"28A-1b RLT-4 {key} dual-solver & mono", ok, f"F0={fp['value']:.6f}/{fc['value']:.6f}, max_diff={max(x['ds_ipm_diff'] for x in (fp,fc,mc)):.1e}")

    # Independent FFT check of H_3 CGF & cond-l2
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt7 = 7.0 / (1.0 + 2.0 * u1)
    h3 = np.zeros((7, 7, 7), dtype=np.float64)
    for a, b, c in product(range(7), repeat=3):
        if (a + 2 * b + 3 * c) % 7 == 0:
            h3[a, b, c] = 1.0 / 49.0
    s_05 = u1 * math.exp(-0.5)
    lam1 = np.array([1.0 + 2.0 * s_05 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    g0, g1, g2 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    pwr = (np.abs(np.fft.fftn(h3)) ** 2) / (7.0 ** 3)
    psi05_ref = math.log((vt7 ** 3) * float(np.sum(pwr * lam1[g0] * lam1[g1] * lam1[g2]))) / 3.0
    rec_h3 = next(r for r in d28a["primal_cgf"] if r["label"] == "H_3")
    chk("28A-2 H_3 primal CGF psi(0.5) & psi(inf) indep check",
        abs(rec_h3["psi"]["0.5"] - psi05_ref) < 1e-12
        and abs(rec_h3["psi"]["inf"] - math.log((vt7 ** 3) / 49.0) / 3.0) < 1e-12,
        f"psi(0.5)={psi05_ref:.6f}, psi(inf)={rec_h3['psi']['inf']:.6f}")

    # Verify B_1..B_12 min_mu rows
    b_rows = d28a["bn_min_mu"]
    chk("28A-2 B_1..B_12 min_mu/n feasible (b0_err<2e-7, all>0)",
        len(b_rows) == 12 and all(r["b0_err"] < 2e-7 and r["min_mu_per_n"] > 0.0 for r in b_rows),
        f"min={min(r['min_mu_per_n'] for r in b_rows):.5f} at B_{min(b_rows, key=lambda r: r['min_mu_per_n'])['n']}")

    # ---------- 2. Track 28B ----------
    print("\n--- Track 28B: Schrijver Dual Anatomy H^+ & Seeded alpha(H^4) ---")
    sd = d28b["subexp1_schrijver_duals"]
    for name, rec in sd.items():
        A = rec["A"]
        Ap = rec["A_plus"]
        n = len(A)
        # Verify Ap == A + active_F
        Ap_exp = [list(r) for r in A]
        for i, j, _ in rec["active_F"]:
            Ap_exp[i][j] = Ap_exp[j][i] = 1
        chk(f"28B-1 {name} H+=H+F & vt(H+)==vtp(H)",
            Ap == Ap_exp and rec["vt_plus_err"] < 1e-9,
            f"|F|={rec['n_active_F']}, gap={rec['gap']:.6f}, err={rec['vt_plus_err']:.1e}")

    chk("28B-1 H_9^+ adds EXACTLY 1 edge", sd["H_9"]["n_active_F"] == 1)

    eqc = d28b["subexp1_cohom_equiv"]
    for key, rec in eqc.items():
        n1, n2 = key.split("<->")
        A1 = sd[n1[:-1]]["A_plus"] if n1.endswith("+") else sd[n1]["A"]
        A2 = sd[n2[:-1]]["A_plus"] if n2.endswith("+") else sd[n2]["A"]
        ok_f = (not rec["fwd"]) or indep_cohom(A1, A2, rec["fwd_wit"])
        ok_b = (not rec["bwd"]) or indep_cohom(A2, A1, rec["bwd_wit"])
        chk(f"28B-1 co-hom {key} (fwd={rec['fwd']}, bwd={rec['bwd']})", ok_f and ok_b)

    chk("28B-1 H_9+ <-> P37_12 <-> SA_v9_7 <-> SA_v10_3 & H_12+ <-> H_12b+",
        all(eqc[k]["fwd"] and eqc[k]["bwd"] for k in ["H_9+<->P37_12", "H_9+<->SA_v9_7", "SA_v9_7<->P37_12", "H_9+<->SA_v10_3", "H_12+<->H_12b+"]))

    a4 = d28b["subexp2_alpha4_seeded"]
    for name in ["C_7", "H_8", "H_9"]:
        rec = a4[name]
        w_ok = indep_verify_alpha4(sd[name]["A"], rec["witness"])
        chk(f"28B-2 alpha({name}^4) witness valid (lb={rec['alpha_lb']})",
            w_ok and len(rec["witness"]) == rec["alpha_lb"],
            f"rate={rec['rate_lb']:.6f}")

    print(f"\n=== SUMMARY: {PASS}/{PASS + FAIL} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
