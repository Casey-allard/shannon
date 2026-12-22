#!/usr/bin/env python3
"""Dual-certified CLARABEL check on P_4(3.300) + ADMM-discovered active cuts!

Directly answers whether P_4(3.300) is rigorously broken (dual_lb(E_edge) > 0)
by the exact violating orbit faces discovered by ADMM (P4_330_Lx_x01my1my_A1,
P4_3305_Lx_DNN, z_330_maxPhi, z_330_a1a2a3).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

OUT_DIR = Path(__file__).resolve().parent
if str(OUT_DIR) not in sys.path:
    sys.path.insert(0, str(OUT_DIR))

import certify_farkas_p4 as cf  # noqa: E402
import script as m  # noqa: E402

CERT330_JSON = OUT_DIR / "cert_3300_results.json"


def main() -> int:
    t0 = time.perf_counter()
    print("=== Dual-certified CLARABEL check: P_4(3.300) + ADMM-discovered cuts ===", flush=True)
    d4_330 = m.w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True, verbose=True)
    vg4, phv4 = m.aa.build_fourier_triple_vid_map(d4_330)

    # Real-code soundness check of A1 on M=108
    m108_pts = m.load_code_file(m.SEED_D4_M108)
    d4_108 = m.rescale_terwilliger_data(d4_330, 108.0 ** 0.25)
    z_m108 = m.aa.code_to_bd_fourier_vector(m108_pts, d4_108)
    A1_108, b1_108, _ = m.ayf.build_A1_rows(d4_108, vg4)
    a1_m108_min = float((b1_108 - A1_108 @ z_m108).min())
    assert a1_m108_min >= -1e-11, f"A1 failed M108: {a1_m108_min}"

    c1_cache = np.load(m.M_STAR_CACHE)
    c2_cache = np.load(m.Z_A123_CACHE)
    p3_cache = np.load(OUT_DIR / "phase3_z.npz")

    seen: set[tuple[str, Any]] = set()
    A_acc: list[np.ndarray] = []
    b_acc: list[float] = []
    counts_all: dict[str, dict[str, int]] = {}

    A1_r, b1_r, _ = m.ayf.build_A1_rows(d4_330, vg4)
    for i in range(len(b1_r)):
        A_acc.append(A1_r[i])
        b_acc.append(float(b1_r[i]))

    for src_nm, z_src, caps in (
        ("c1_maxPhi", c1_cache["z_330_maxPhi"], {"t_ge_0": 40, "clq3_pos": 40, "x0_1my1my": 25, "y3_100": 5}),
        ("c2_a123", c2_cache["z_330_a1a2a3"], {"t_ge_0": 50, "clq3_pos": 40, "x0_1my1my": 20, "y3_100": 5}),
        ("admm_3305", p3_cache["P4_3305_Lx_DNN"], {"t_ge_0": 0, "clq3_pos": 60, "x0_1my1my": 25, "y3_100": 5}),
        ("admm_3300", p3_cache["P4_330_Lx_x01my1my_A1"], {"t_ge_0": 0, "clq3_pos": 20, "x0_1my1my": 15, "y3_100": 5}),
    ):
        Ar, br, cnt = cf.harvest_violated_orbits_from_z(d4_330, vg4, phv4, z_src, caps, seen, tol_viol=3e-5)
        A_acc.extend(Ar)
        b_acc.extend(br)
        counts_all[src_nm] = cnt

    A_mat = np.asarray(A_acc, dtype=float)
    b_vec = np.asarray(b_acc, dtype=float)
    print(f"  Harvested {len(b_vec)} total cuts (A1={len(b1_r)}): {counts_all}", flush=True)

    # Solve P_4(3.300) + cuts min_E_edge (CLARABEL + Ruiz-10, tol=1e-8)
    r_ee = m.aa.solve_clarabel_ruiz(d4_330, "min_E_edge", extra_A_ub=A_mat, extra_b_ub=b_vec, ruiz_iters=10, tol=1e-8)
    print(
        f"  P_4(3.300) +{len(b_vec)} cuts: min_E={r_ee.get('E_edge')} dual_lb={r_ee.get('dual_value')} "
        f"Phi={r_ee.get('Phi')} status={r_ee['status']} ({r_ee['solve_time_s']:.1f}s) "
        f"deig={r_ee.get('min_dual_eig')} eq={r_ee.get('max_eq_residual')} gap={r_ee.get('duality_gap')}",
        flush=True,
    )

    out: dict[str, Any] = {
        "n_cuts": len(b_vec),
        "n_A1_cuts": len(b1_r),
        "cut_counts": counts_all,
        "a1_m108_min_slack": a1_m108_min,
        "min_E_result": m.ayf.strip_sol(r_ee),
        "infeasible_E0_certified": bool(
            r_ee.get("dual_value") is not None
            and r_ee.get("dual_value") > 1e-5
            and r_ee.get("min_dual_eig", -1.0) >= -1e-9
        ),
    }

    if "x" in r_ee:
        z_new = r_ee["x"]
        np.savez_compressed(OUT_DIR / "z_3300_cert_cuts.npz", z=z_new)
        prob_aud = m.build_admm_problem(
            7, 4, 3.30, eff_only=False, data=d4_330, vg=vg4, phv=phv4,
            include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
            include_y_dnn=True, include_A1=True, fix_phi1_ee0=False,
        )
        out["post_audit"] = m.eval_full_state(prob_aud, z_new)
        print(f"  Post-solve audit: { {k: round(v, 6) if isinstance(v, float) else v for k, v in out['post_audit'].items()} }", flush=True)

    out["total_time_s"] = time.perf_counter() - t0
    with open(CERT330_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {CERT330_JSON}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
