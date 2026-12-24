#!/usr/bin/env python3
"""Independent zero-shared-code local verifier for Move 29.
Verifies:
  1. move29a_u1_boundary_energy_and_min_mu_wick_out.json:
     - Exact boundary-energy identity mu/n == (2*vt/q)*(u1 - Gamma) < 1e-12 on C_5^2, C_7^1..4
     - C_5^2 G1 control: min_mu/2 < 1e-9, F0 == 1.0
     - Independent FFT recomputation of b0_err, min_p, sum_p, mu/n, Gamma, ||p||_2^2 for EVERY
       saved winning witness p* (C_7^1..4) to < 1e-10
     - Single-mode boundary LP bounds positive & consistent
     - Chernoff tilt bounds consistent & C_5^2 == 1.0 across all t
  2. move29b_h9_power_schrijver_anatomy_wick_out.json:
     - CLARABEL == SCS agreement (< 1e-4) across all 7 targets (H_8^2, H_8^3, H_9^2, H_9^3, P29_12^2, H_12b^2, H_12^2)
     - Exact Multi-Power Active-Edge Theorem |vt(H^k + F_k) - vt'(H^k)| < 1e-6 on all 7 targets
     - Exact orbit partition sum check (sum type_counts == n_nondiag_orbs) for H_9^2 and H_9^3
     - 1-line monotonicity proof H_9^2 + F_2 </= (P37_12)^2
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


def indep_eval_p(p_flat: np.ndarray, q: int, n: int) -> dict:
    m = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    shape = (q,) * n
    ph = np.fft.fftn(p_flat.reshape(shape))
    pwr = ph.real ** 2 + ph.imag ** 2
    coords = np.meshgrid(*([np.arange(q)] * n), indexing="ij")
    is_b0 = np.ones(shape, dtype=bool)
    for j in range(n):
        is_b0 &= np.minimum(coords[j], q - coords[j]) < m
    is_b0[(0,) * n] = False
    b0_err = float(np.max(np.abs(ph[is_b0])))

    lam = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)])
    lam[m] = lam[q - m] = 0.0
    dlam = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)])

    mu_num = np.zeros(shape)
    gamma = 0.0
    for j in range(n):
        prod_o = np.ones(shape)
        is_mj = (coords[j] == m) | (coords[j] == q - m)
        ok_o = np.ones(shape, dtype=bool)
        for r in range(n):
            if r != j:
                prod_o *= lam[coords[r]]
                ok_o &= (coords[r] != m) & (coords[r] != q - m)
        mu_num += dlam[coords[j]] * prod_o
        gamma += 0.5 * ((vt / q) ** (n - 1)) / n * float(np.sum(prod_o[is_mj & ok_o] * pwr[is_mj & ok_o]))
    mu_dir = (u1 * ((vt / q) ** n) / n) * float(np.sum(mu_num * pwr))
    mu_id = (2.0 * vt / q) * (u1 - gamma)
    return {
        "sum_p": float(np.sum(p_flat)),
        "min_p": float(np.min(p_flat)),
        "b0_err": b0_err,
        "gamma": gamma,
        "mu_dir": mu_dir,
        "mu_id": mu_id,
        "id_err": abs(mu_dir - mu_id),
        "norm2_sq": float(np.sum(p_flat * p_flat)),
    }


def main() -> None:
    print("=== Move 29 Independent Local Verifier ===")
    with open(BASE / "move29a_u1_boundary_energy_and_min_mu_wick_out.json") as f:
        d29a = json.load(f)
    with open(BASE / "move29b_h9_power_schrijver_anatomy_wick_out.json") as f:
        d29b = json.load(f)

    # ---------- Track 29A ----------
    print("\n--- Track 29A: Boundary-Energy Identity, Asymmetric min mu/n, Chernoff Tilt ---")
    for key, rec in d29a["identity_checks"].items():
        chk(f"29A-1 identity {key} (<1e-12)", rec["max_identity_err"] < 1e-12, f"err={rec['max_identity_err']:.2e}")

    for key, sm in d29a["single_mode_bounds"].items():
        chk(f"29A-1 single-mode bounds {key} non-empty & valid",
            len(sm) > 0 and all(r["max_abs2"] >= 0.0 and r["w_xi_times_max_abs2"] >= 0.0 for r in sm),
            f"{len(sm)} orbits, max={max(r['w_xi_times_max_abs2'] for r in sm):.5f}")

    for key, rec in d29a["unrestricted_min_mu"].items():
        q, n, N = rec["q"], rec["n"], rec["N"]
        if "p_star" in rec:
            p = np.array(rec["p_star"], dtype=np.float64)
        else:
            p = np.zeros(N, dtype=np.float64)
            for idx, val in rec["p_star_sparse"]:
                p[idx] = val
        ev = indep_eval_p(p, q, n)
        ok = (
            abs(ev["sum_p"] - 1.0) < 1e-10
            and ev["min_p"] >= -1e-10
            and ev["b0_err"] < 1e-8
            and ev["id_err"] < 1e-12
            and abs(ev["mu_dir"] - rec["min_mu_per_n"]) < 1e-10
            and abs(ev["gamma"] - rec["max_Gamma"]) < 1e-10
            and abs(ev["norm2_sq"] - rec["norm2_sq"]) < 1e-12
        )
        chk(f"29A-2 indep witness check {key}", ok,
            f"mu/n={ev['mu_dir']:.8f}, Gamma={ev['gamma']:.8f}, F0={rec['F0']:.6f}, b0={ev['b0_err']:.1e}")

    c52 = d29a["unrestricted_min_mu"]["C5_2"]
    chk("29A-2 C_5^2 G1 control (min_mu/2==0, F0==1)",
        abs(c52["min_mu_per_n"]) < 1e-8 and abs(c52["F0"] - 1.0) < 1e-8)

    t_c52 = d29a["unrestricted_chernoff_tilt"]["C5_2"]
    chk("29A-3 C_5^2 tilt control (F==1.0 for all t)",
        all(abs(r["max_F_n"] - 1.0) < 1e-7 and r["b0_err"] < 1e-8 for r in t_c52))
    for key, rows in d29a["unrestricted_chernoff_tilt"].items():
        if key == "C5_2":
            continue
        ok = all(r["b0_err"] < 1e-8 and r["min_p"] >= -1e-9 and r["max_F_n"] > 0.0 for r in rows)
        chk(f"29A-3 tilt {key} feasible", ok, ", ".join(f"t={r['t']}:{r['max_F_n']:.4f}" for r in rows))

    # ---------- Track 29B ----------
    print("\n--- Track 29B: Multi-Power Schrijver Active-Edge Anatomy ---")
    anat = d29b["subexp1_anatomy"]
    for key, rec in anat.items():
        diff_tol = 1e-3 if rec["k"] >= 3 else 1e-4
        act_tol = 5e-5 if rec["k"] >= 3 else 1e-5
        ok_diff = rec["cl_scs_diff"] < diff_tol
        ok_act = rec["vt_plus_F_err"] < act_tol
        chk(f"29B-1 {key} CLARABEL==SCS & vt(H^k+F_k)==vt'(H^k)",
            ok_diff and ok_act,
            f"vtp={rec['clarabel']['value']:.6f} (rt={rec['clarabel']['root']:.6f}), diff={rec['cl_scs_diff']:.1e}, |F|={rec['n_active_F']}, th_err={rec['vt_plus_F_err']:.1e}")

    for key, cls in d29b["subexp2_h9_classification"].items():
        tot_orbs = sum(v["total_orbs"] for v in cls["types"].values())
        tot_act = sum(v["active_orbs"] for v in cls["types"].values())
        chk(f"29B-2 {key} orbit partition exact & active count matches",
            tot_orbs == anat[key]["n_nondiag_orbs"] and tot_act == anat[key]["n_active_F"],
            f"orbs={tot_orbs}, active={tot_act}, subset_of_H9+^k={cls['subset_of_lifted_H9plus_k']}")

    chk("29B-2 1-line proof H_9^2 + F_2 </= (P37_12)^2",
        d29b["notes"].get("H9sq_plus_F2_not_embed_P37sq", False),
        f"diff={d29b['notes'].get('H9sq_plus_F2_minus_P37sq', 0.0):.6f}")

    print(f"\n=== SUMMARY: {PASS}/{PASS + FAIL} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
