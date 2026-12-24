#!/usr/bin/env python3
"""Move 32 — Tight 4-point rigorous certificate for V_4(C_7) near vartheta(C_7)^4 = 121.152180."""
from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

from move32_c74_parseval_admm_wick import build_cycle_with_copies, solve_parseval_admm

_ST: dict = {}


def _init() -> None:
    mod, P_orth, bsl, s_o, iso = build_cycle_with_copies(7, 4)
    _ST.update(mod=mod, P_orth=P_orth, bsl=bsl, s_o=s_o, iso=iso)


def _eval(k_val: float) -> dict:
    return solve_parseval_admm(
        _ST["mod"], _ST["P_orth"], _ST["bsl"], _ST["s_o"],
        k_val, coupled=True, max_iters=10000, tol_gap=5e-4, rho_init=2.0,
        verbose_tag=f"cert_{k_val:.5f}",
    )


def main() -> None:
    t0 = time.perf_counter()
    out_path = Path(__file__).with_name("move32_multicoord_v3_v4_qh2_wick_out.json")
    results = json.loads(out_path.read_text())
    ks = [121.1400, 121.1480, 121.1505, 121.15218]
    print(f"=== Tight C_7^4 V_4 Certs (4 workers x 4t, 10k iters): {ks} ===", flush=True)
    evals = []
    with ProcessPoolExecutor(max_workers=4, initializer=_init) as pool:
        for r in pool.map(_eval, ks):
            print(
                f"  DONE k={r['k']:.5f} st={r['status']} feas={r['feas']} raw={r['sumW']:.4f} "
                f"UB={r['UB_rig']:.4f} tgt={r['target']:.4f} meig={r['min_peig']:.1e} "
                f"rp={r['p_res']:.1e} rd={r['d_res']:.1e} it={r['iters']} s={r['elapsed_s']}",
                flush=True,
            )
            evals.append(r)

    # Also record Wave 1 summary cleanly
    wave1_ref = [
        {"k": 120.99218, "raw": 14417.3763, "UB": 14417.5449, "tgt": 14398.1233},
        {"k": 121.04451, "raw": 14423.7620, "UB": 14423.7534, "tgt": 14410.6852},
        {"k": 121.09685, "raw": 14430.0106, "UB": 14430.0402, "tgt": 14423.2526},
        {"k": 121.14918, "raw": 14436.3649, "UB": 14436.3406, "tgt": 14435.8255},
    ]
    ok_pts = [e for e in evals if e["feas"]]
    best_lo = max(ok_pts, key=lambda e: e["k"]) if ok_pts else None
    fail_above = [e for e in evals if (not e["feas"]) and (best_lo is None or e["k"] > best_lo["k"])]
    best_hi = min(fail_above, key=lambda e: e["k"]) if fail_above else None
    hi_v = best_hi["k"] if best_hi else 121.15218
    lo_v = best_lo["k"] if best_lo else 121.09685

    results["cases"]["C7_4"]["V_ADMM"] = {
        "V_lo": lo_v, "V_hi": hi_v,
        "V_root_lo": lo_v ** 0.25, "V_root_hi": hi_v ** 0.25,
        "last_ok": best_lo, "last_fail": best_hi,
        "wave1_summary": wave1_ref,
        "cert_evals": evals,
    }
    results["c74_cert_s"] = round(time.perf_counter() - t0, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(
        f"\nDONE C_7^4 V_4 cert: [{lo_v:.5f}, {hi_v:.5f}] "
        f"(rt=[{lo_v**0.25:.6f}, {hi_v**0.25:.6f}]) in {results['c74_cert_s']}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
