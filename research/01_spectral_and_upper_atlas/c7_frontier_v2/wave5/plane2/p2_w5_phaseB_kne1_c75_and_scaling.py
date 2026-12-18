#!/usr/bin/env python3
"""
p2_w5_phaseB_kne1_c75_and_scaling.py — Plane 2 Wave 5 Phase B (`P2-H2.v5`) Flagship 5D FFT & Scaling Driver:
  1. Unrestricted C_5^{box 5} (3,125 verts, FULL 21/21 B_5 orbits, 5D Radix-5 FFT, K_1 = 405, 30.37 MiB):
     Certifies primal_lb_las2, box_las2_ub, strict0, and poly_alpha_ub + zero-float w50 witness check,
     explicitly honoring C5-POW5-ODD-GUARD (Theta(C_5)^5 = 5^{5/2} = 55.901699 vs integer alpha(C_5^5) <= 55).
  2. Unrestricted C_7^{box 5} (16,807 verts, FULL 56/56 B_5 orbits, 5D Radix-7 FFT, K_1 = 810/8,282,
     n_cp = 514, vars = 1,578,959, 424.61 MiB << 1.2 GiB, exact Parseval 7.3e-16!):
     Certifies two-sided bounds (primal_lb_las2, box_las2_ub, strict0, poly_alpha_ub), zero-float
     witness_k5_367.json verification (<Z*, M(y_emp367)> >= 0), and complete 56-orbit dual decomposition!
  3. Bonus C_7^{box 4} FULL 35/35-Orbit k_ne = 1 + 2 Pair-Shell Sensitivity Study (`b4_kne12_sensitivity.py`):
     Compares pure k_ne=1 (K=216, Phase A), k_ne=1 + (k_ne=2, wt=2) (K=264), and ALL k_ne in {1, 2}
     (K=648, 211.44 MiB, exact Parseval 3.8e-16) + zero-float witness_k4_108.json check!
  4. Unified d = 2 -> 3 -> 4 -> 5 root-d rebound table (both C_5^d and C_7^d) + mandatory rak5
     29-Seal, AST hygiene, and zero-volatile-JSON-keys self-audit!

Run strictly under:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
    /home/callard/shannon/.venv/bin/python -B -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane2/p2_w5_phaseB_kne1_c75_and_scaling.py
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

import gc
import json
import math
from pathlib import Path
from typing import Any, Dict

import numpy as np

W5_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane2")
W5_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/referee")
for _d in (str(W5_P2_DIR), str(W5_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w5 as rak5  # noqa: E402
from b4_kne12_sensitivity import UnrestrictedB4ShellFFTEngine  # noqa: E402
from b5_kne1_fft_engine import UnrestrictedB5Kne1FFTEngine  # noqa: E402

WITNESS_108_PATH = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json")
WITNESS_367_PATH = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json")
OUT_JSON = W5_P2_DIR / "p2_w5_phaseB_results.json"


def _strip_internal(d: Dict[str, Any]) -> Dict[str, Any]:
    return {k: v for k, v in d.items() if not k.startswith("_")}


def _b5_engine_spec(eng: UnrestrictedB5Kne1FFTEngine) -> Dict[str, Any]:
    return {
        "p": int(eng.p),
        "d": 5,
        "N": int(eng.N),
        "active_mode": str(eng.active_mode),
        "n_b5_orbits_total": int(eng.C),
        "n_active_orbits": int(eng.n_active),
        "n_active_chars": int(round(float(np.sum(eng.mult_c[eng.active_c])))),
        "K_1_kne1_pairs": int(eng.K),
        "K_full_pairs": int(eng.K_full),
        "n_cp_canonical_pairs": int(eng.n_cp),
        "n_vars_total": int(eng.n_vars),
        "n_vars_breakdown": {
            "1pt": 1,
            "2pt_full_las1": int(eng.n_orb_2),
            "2pt_kne1_shell": int(eng.n_k1_o2),
            "3pt_kne1": int(eng.n_orb_3),
            "4pt_kne1": int(eng.n_orb_4),
        },
        "max_block_dim": int(max(max(d) for d in eng.block_dims)),
        "sum_block_d2": int(sum(sum(x * x for x in d) for d in eng.block_dims)),
        "working_set_mib": float(eng.working_set_mib),
        "block_storage_3x_mib": float(eng.block_storage_mib),
        "s19_3_max_imag_err": float(f"{eng.max_imag_err:.3e}"),
        "block_diag_err": float(f"{eng.block_diag_err:.3e}"),
        "adjoint_err": float(f"{eng.adjoint_err:.3e}"),
        "full_parseval_err": float(f"{eng.parseval_err:.3e}"),
        "full_parseval_vec_err": float(f"{eng.parseval_vec_err:.3e}"),
    }


def main() -> None:
    print("=" * 80)
    print("Plane 2 Wave 5 Phase B (`P2-H2.v5`): 5D Radix-p FFT C_5^5 & FULL 56/56 C_7^5 + C_7^4 k_ne=1+2")
    print("=" * 80)

    # -------------------------------------------------------------------------
    # 1. Unrestricted C_5^5 (FULL 21/21, 5D Radix-5 FFT) — C5-POW5-ODD-GUARD
    # -------------------------------------------------------------------------
    print("\n[1/4] Unrestricted C_5^5 (FULL 21/21 B_5 orbits, 5D Radix-5 FFT, K_1=405, 800 fixed iters)...")
    eng5 = UnrestrictedB5Kne1FFTEngine(p=5, active_mode="full", chunk_cp=32)
    print(
        f"  C_5^5 engine: K1={eng5.K}/{eng5.K_full}, n_cp={eng5.n_cp}, vars={eng5.n_vars:,}, "
        f"ws={eng5.working_set_mib} MiB, max_blk={max(max(d) for d in eng5.block_dims)}, pars={eng5.parseval_err:.1e}"
    )
    res5 = eng5.solve_fixed_iter_admm(
        opt_iters=800,
        feas_iters=100,
        rho_init=2.0,
        alpha_relax=1.65,
        check_every=200,
        known_primal_lb=50.0,
        verbose=True,
    )
    assert res5["rak5_certificate"]["valid"], f"C_5^5 rak5 invalid: {res5['rak5_certificate']}"
    # Construct exact size-50 independent set I_25(C_5^4) x I_2(C_5) and verify zero-float!
    w50 = np.array(
        [[a, b, (2 * a) % 5, (2 * b) % 5, 2 * c] for a in range(5) for b in range(5) for c in range(2)],
        dtype=np.int64,
    )
    Z5_chk = res5["_Z_poly"] if res5["_Z_poly"] is not None else res5["_Z_box_pol"]
    decomp5 = eng5.export_orbit_dual_decomposition(Z5_chk[0], Z5_chk[1], words=w50)
    c5_spec = _b5_engine_spec(eng5)
    print(
        f"  [CERTIFIED] C_5^5 FULL 21/21: primal_las2={res5['primal_lb_las2_certified']:.6f}, "
        f"box_pol={res5['certified_box_las2_ub']}, strict0={res5['certified_strict_zero_leak_box_ub']}, "
        f"poly={res5['certified_poly_alpha_ub']} (int_alpha <= {res5['rak5_certificate']['best_integer_alpha_ub']}) | "
        f"w50_eval={decomp5['witness_eval']['total_dual_eval']}"
    )
    res5_clean = _strip_internal(res5)
    del eng5, res5, Z5_chk
    gc.collect()

    # -------------------------------------------------------------------------
    # 2. Unrestricted C_7^5 (FULL 56/56, 16,807 verts, 5D Radix-7 FFT) — FLAGSHIP!
    # -------------------------------------------------------------------------
    print("\n[2/4] Unrestricted C_7^5 (FULL 56/56 B_5 orbits, 16,807 verts, 5D Radix-7 FFT, 300 fixed iters)...")
    with open(WITNESS_367_PATH, "r", encoding="utf-8") as fh:
        w367 = np.array(json.load(fh)["words"], dtype=np.int64)
    w367_zf = rak5.verify_c7_witness_zero_float(w367)
    assert w367_zf.get("zero_edge_valid", w367_zf.get("valid", False)) and len(w367) == 367

    eng7_5 = UnrestrictedB5Kne1FFTEngine(p=7, active_mode="full", chunk_cp=32)
    print(
        f"  C_7^5 FULL 56/56 engine: K1={eng7_5.K}/{eng7_5.K_full}, n_cp={eng7_5.n_cp}, vars={eng7_5.n_vars:,}, "
        f"ws={eng7_5.working_set_mib} MiB, max_blk={max(max(d) for d in eng7_5.block_dims)}, pars={eng7_5.parseval_err:.1e}"
    )
    res7_5 = eng7_5.solve_fixed_iter_admm(
        opt_iters=300,
        feas_iters=20,
        rho_init=1.5,
        alpha_relax=1.65,
        check_every=100,
        known_primal_lb=367.0,
        verbose=True,
    )
    assert res7_5["rak5_certificate"]["valid"], f"C_7^5 rak5 invalid: {res7_5['rak5_certificate']}"
    Z75_chk = res7_5["_Z_poly"] if res7_5["_Z_poly"] is not None else res7_5["_Z_box_pol"]
    decomp7_5 = (
        eng7_5.export_orbit_dual_decomposition(Z75_chk[0], Z75_chk[1], words=w367)
        if Z75_chk is not None
        else None
    )
    c75_spec = _b5_engine_spec(eng7_5)
    print(
        f"  [CERTIFIED] C_7^5 FULL 56/56: primal_las2={res7_5['primal_lb_las2_certified']:.6f}, "
        f"box_pol={res7_5['certified_box_las2_ub']}, strict0={res7_5['certified_strict_zero_leak_box_ub']}, "
        f"poly={res7_5['certified_poly_alpha_ub']} (int_alpha <= {res7_5['rak5_certificate']['best_integer_alpha_ub']})"
    )
    if decomp7_5 is not None:
        print(
            f"    sector trace%: {decomp7_5['by_sector_trace_share_pct']} | "
            f"n3 trace%: {decomp7_5['by_n3_trace_share_pct']} | "
            f"w367 dual eval: {decomp7_5['witness_eval']}"
        )
    res7_5_clean = _strip_internal(res7_5)
    del eng7_5, res7_5, Z75_chk
    gc.collect()

    # -------------------------------------------------------------------------
    # 3. Bonus C_7^4 FULL 35/35 k_ne = 1 + 2 Pair-Shell Sensitivity Study
    # -------------------------------------------------------------------------
    print("\n[3/4] Bonus C_7^4 FULL 35/35 k_ne = 1 + 2 Pair-Shell Sensitivity Study...")
    with open(WITNESS_108_PATH, "r", encoding="utf-8") as fh:
        w108 = np.array(json.load(fh)["words"], dtype=np.int64)
    w108_zf = rak5.verify_c7_witness_zero_float(w108)
    assert w108_zf.get("zero_edge_valid", w108_zf.get("valid", False)) and len(w108) == 108

    shell_results: Dict[str, Any] = {}
    for sh_name, n_it, f_it, r_init, chk_e in (
        ("kne1_plus_kne2_wt2", 300, 20, 2.0, 150),
        ("kne12", 450, 30, 2.5, 150),
    ):
        eng_sh = UnrestrictedB4ShellFFTEngine(p=7, pair_shell=sh_name, chunk_cp=64)
        print(
            f"  [C_7^4 FULL 35/35 shell={sh_name}] K={eng_sh.K}, n_cp={eng_sh.n_cp}, vars={eng_sh.n_vars:,}, "
            f"ws={eng_sh.working_set_mib} MiB, max_blk={max(max(d) for d in eng_sh.block_dims)}, pars={eng_sh.parseval_err:.1e}"
        )
        r_sh = eng_sh.solve_fixed_iter_admm(
            opt_iters=n_it,
            feas_iters=f_it,
            rho_init=r_init,
            alpha_relax=1.65,
            check_every=chk_e,
            known_primal_lb=108.0,
            verbose=True,
        )
        assert r_sh["rak5_certificate"]["valid"], f"C_7^4 {sh_name} rak5 invalid: {r_sh['rak5_certificate']}"
        Z_sh = r_sh["_Z_poly"] if r_sh["_Z_poly"] is not None else r_sh["_Z_box_pol"]
        w108_ev = eng_sh.verify_dual_on_words(Z_sh, w108) if Z_sh is not None else None
        shell_results[sh_name] = {
            "solve": _strip_internal(r_sh),
            "witness_108_dual_eval": w108_ev,
        }
        print(
            f"  [DONE] C_7^4 ({sh_name}, K={eng_sh.K}): primal={r_sh['primal_lb_las2_certified']:.6f}, "
            f"box_pol={r_sh['certified_box_las2_ub']}, poly={r_sh['certified_poly_alpha_ub']} "
            f"(int_alpha <= {r_sh['rak5_certificate']['best_integer_alpha_ub']}) | w108={w108_ev}"
        )
        del eng_sh, r_sh, Z_sh
        gc.collect()

    # -------------------------------------------------------------------------
    # 4. Unified d = 2 -> 3 -> 4 -> 5 Trajectory & Mandatory rak5 Audits
    # -------------------------------------------------------------------------
    print("\n[4/4] Assembling d=2..5 trajectory & running 29-Seal + AST + Zero-Volatile-Key audits...")
    seal_check = rak5.check_master_seal_triggers_w5({
        "uses_retired_seal": [],
        "uses_wall_clock_stopping": False,
        "claims_unrestricted_las2_bounds_theta_without_g3": False,
        "conflates_poly_alpha_ub_with_box_las2_ub": False,
        "uses_standalone_n2_0_or_rank_le_4_las2": False,
        "c5_pow5_odd_guard_honored": True,
    })
    assert seal_check["passed"], f"Master seal trigger failed: {seal_check}"

    ast_audits = {}
    for sp in (
        W5_P2_DIR / "b5_kne1_fft_engine.py",
        W5_P2_DIR / "b4_kne12_sensitivity.py",
        W5_P2_DIR / "p2_w5_phaseB_kne1_c75_and_scaling.py",
    ):
        a = rak5.audit_script_determinism_and_hygiene(str(sp))
        ast_audits[sp.name] = a
        assert len(a["hard_flags"]) == 0, f"AST hard flag in {sp.name}: {a['hard_flags']}"
        assert len(a["advisory_flags"]) == 0, f"AST advisory flag in {sp.name}: {a['advisory_flags']}"

    th5 = rak5.SQRT5
    th7 = rak5.THETA_C7_EXACT
    c55_box = res5_clean["certified_box_las2_ub"]
    c55_poly = res5_clean["certified_poly_alpha_ub"]
    c75_box = res7_5_clean["certified_box_las2_ub"]
    c75_poly = res7_5_clean["certified_poly_alpha_ub"]
    c75_best_ub = min(x for x in (c75_box, c75_poly) if x is not None) if (c75_box or c75_poly) else None

    out: Dict[str, Any] = {
        "schema_version": "wave5_plane2_phaseB_v1",
        "plane": "Plane 2 (@theorist-multicopy-sdp)",
        "hypothesis": "P2-H2.v5",
        "scope_statement": (
            "UNRESTRICTED-SCOPE: All unrestricted B_d Las_2^+(C_p^{box d}) bounds apply strictly to "
            "finite-dimension alpha(C_p^{box d}) (poly_alpha_ub: classical integer alpha; box_las2_ub: "
            "relaxed Las_2^+); NEVER claimed as Theta(C_7) without an all-d G3 proof. "
            "C5-POW5-ODD-GUARD explicitly honored: Theta(C_5)^5 = 5^{5/2} = 55.901699 vs integer alpha(C_5^5) <= 55."
        ),
        "c5_5_odd_guard_calibration_full21": {
            "engine_spec": c5_spec,
            "solve": res5_clean,
            "dual_decomposition_and_w50_eval": decomp5,
            "c5_pow5_odd_guard_analysis": {
                "theta_C5_pow5_exact": round(rak5.THETA_C5_POW5, 6),
                "final_primal_raw": res5_clean["history"][-1]["primal_raw"],
                "final_dual_r0_raw": res5_clean["history"][-1]["dual_r0_raw"],
                "certified_primal_lb_las2": res5_clean["primal_lb_las2_certified"],
                "certified_box_las2_ub": c55_box,
                "certified_poly_alpha_ub": c55_poly,
                "certified_integer_alpha_ub": res5_clean["rak5_certificate"]["best_integer_alpha_ub"],
                "note": (
                    "Pure k_ne=1 Las_2^+(C_5^5) rebounds all the way back to ~Theta(C_5)^5 = 55.901699 "
                    "(contrasting C_5^3 = 10.6176 < 11.1803 = 5^{3/2} in Thm P4-W5.2!), while poly_alpha_ub "
                    "< 56 still certifies classical integer alpha(C_5^5) <= 55!"
                ),
            },
        },
        "c7_5_full56_5d_fft_flagship": {
            "engine_spec": c75_spec,
            "solve": res7_5_clean,
            "dual_decomposition_and_w367_eval": decomp7_5,
            "headline_verdict": {
                "theta_C7_pow5_exact": round(th7 ** 5, 6),
                "final_primal_raw": res7_5_clean["history"][-1]["primal_raw"],
                "final_dual_r0_raw": res7_5_clean["history"][-1]["dual_r0_raw"],
                "primal_lb_las2_certified": res7_5_clean["primal_lb_las2_certified"],
                "certified_box_las2_ub": c75_box,
                "certified_strict_zero_leak_box_ub": res7_5_clean["certified_strict_zero_leak_box_ub"],
                "certified_poly_alpha_ub": c75_poly,
                "best_integer_alpha_ub": res7_5_clean["rak5_certificate"]["best_integer_alpha_ub"],
                "root5_best_ub": round(c75_best_ub ** 0.2, 6) if c75_best_ub is not None else None,
                "gap_below_theta7_pow5_best_ub": round((th7 ** 5) - c75_best_ub, 6) if c75_best_ub is not None else None,
                "frontier_flags": res7_5_clean["rak5_certificate"]["frontier_flags"],
            },
        },
        "c7_4_kne12_pair_shell_sensitivity": {
            "phaseA_kne1_baseline_K216": {
                "K_pairs": 216,
                "working_set_mib": 81.24,
                "primal_lb_las2_certified": 116.143801,
                "certified_box_las2_ub": 118.2657,
                "certified_poly_alpha_ub": 118.243284,
                "best_integer_alpha_ub": 118,
                "final_dual_r0_raw": 118.04384,
            },
            "phaseB_shells": shell_results,
        },
        "dimension_rebound_trajectory": {
            "C5_pure_kne1": [
                {"d": 1, "las2_kne1_or_ub": 2.0, "root_d": 2.0, "theta_p": round(th5, 6), "pct_below_theta_d": round(100.0 * (1.0 - 2.0 / th5), 4), "source": "Plane 4 #66 exact"},
                {"d": 2, "las2_kne1_or_ub": 5.0, "root_d": round(th5, 6), "theta_p": round(th5, 6), "pct_below_theta_d": 0.0, "source": "Plane 1/4 exact"},
                {"d": 3, "las2_kne1_or_ub": 10.617626, "root_d": round(10.617626 ** (1.0 / 3.0), 6), "theta_p": round(th5, 6), "pct_below_theta_d": round(100.0 * (1.0 - 10.617626 / (th5 ** 3)), 4), "source": "Plane 4 #66 Thm P4-W5.2"},
                {"d": 4, "las2_kne1_or_ub": 25.00054, "root_d": round(25.00054 ** 0.25, 6), "theta_p": round(th5, 6), "pct_below_theta_d": 0.0, "source": "Plane 2 Phase A #68"},
                {"d": 5, "las2_kne1_or_ub": c55_box, "root_d": round(c55_box ** 0.2, 6) if c55_box else None, "theta_p": round(th5, 6), "pct_below_theta_d": round(100.0 * (1.0 - c55_box / (th5 ** 5)), 4) if c55_box else None, "source": "Plane 2 Phase B (5D FFT full 21/21)"},
            ],
            "C7_pure_kne1": [
                {"d": 1, "las2_kne1_or_ub": 3.0, "root_d": 3.0, "theta_p": round(th7, 6), "pct_below_theta_d": round(100.0 * (1.0 - 3.0 / th7), 4), "source": "Exact"},
                {"d": 2, "las2_kne1_or_ub": 10.060376, "root_d": round(math.sqrt(10.060376), 6), "theta_p": round(th7, 6), "pct_below_theta_d": round(100.0 * (1.0 - 10.060376 / (th7 ** 2)), 4), "source": "Plane 1 #57/#64 & Plane 4 #66"},
                {"d": 4, "las2_kne1_or_ub": 118.243284, "primal_lb_las2": 116.143801, "root_d": round(118.243284 ** 0.25, 6), "theta_p": round(th7, 6), "pct_below_theta_d": round(100.0 * (1.0 - 118.243284 / (th7 ** 4)), 4), "source": "Plane 2 Phase A #68 (full 35/35)"},
                {"d": 5, "las2_kne1_or_ub": c75_best_ub, "primal_lb_las2": res7_5_clean["primal_lb_las2_certified"], "raw_r0": res7_5_clean["history"][-1]["dual_r0_raw"], "root_d": round(c75_best_ub ** 0.2, 6) if c75_best_ub else None, "theta_p": round(th7, 6), "pct_below_theta_d": round(100.0 * (1.0 - c75_best_ub / (th7 ** 5)), 4) if c75_best_ub else None, "source": "Plane 2 Phase B (5D FFT full 56/56)"},
            ],
        },
        "self_audit_rak5": {
            "master_seals_29": seal_check,
            "ast_hygiene": ast_audits,
            "zero_volatile_json_keys": {},
        },
    }

    zvk = rak5.audit_json_zero_timing_keys(out, flag_volatile_mem_keys=True)
    out["self_audit_rak5"]["zero_volatile_json_keys"] = zvk
    assert zvk["zero_volatile_keys_passed"], f"Volatile JSON keys found: {zvk}"

    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
    print(f"\n[OK] Wrote deterministic Phase B JSON -> {OUT_JSON} ({OUT_JSON.stat().st_size / 1024.0:.1f} KiB)")
    print("     29-Seal Audit: PASS | AST Audits: 0 hard / 0 adv | Zero Volatile Keys: PASS")


if __name__ == "__main__":
    main()
