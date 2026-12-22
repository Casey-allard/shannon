#!/opt/homebrew/opt/python@3.15/bin/python3
"""Fast exact k=15 [pure] test of 4-layer distance-3 `t4_cond03` (15D)
on top of P_3 + 3pt + tc_a0..a3 (with optional single final check of t3_a0_e02!).
Also runs a fast B_3 P_3(k=15) outer-approximation screening of the 953 LP-open k=15 profiles
(saving ALL 10 required residual fields on every SDP solve!).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
C11 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk11/alpha_d6_anew_2color")
C12 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_d6_anew_t3c0")
for _p in (str(HERE), str(C12), str(C11), str(C10), str(C9), str(C8)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import t4_cond03_exact as t4  # noqa: E402
import twocolor_slab as tc  # noqa: E402
import t3c0_exact as t3x  # noqa: E402
import test_t4_cond03_k15 as tt4  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402


def main() -> None:
    t0 = time.perf_counter()
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    tc.compile_pricing_lib(force=False)
    meta = tc.build_c7sq_meta()
    u0_sym = t3x.build_u0_packed(meta, use_d4_sym=True)
    tcseps = {nm: tc.TwoColorSeparator(tc.build_packed_cover(meta, nm, use_z2_sym=True), meta, n_seed=60, n_threads=8)
              for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3")}
    sep_t4 = t4.T4Cond03Separator(meta, u0_sym, n_seed=40, n_threads=8)

    ctx15 = ek.build_ctx_fast(15, V7)
    tcmaps15 = tc.build_2color_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    mp_t4 = t4.build_t4_cond03_map(ctx15["data"], ctx15["lin"], ctx15["phys"])

    print(f"=== k=15 [pure]: P_3 + 3pt + tc_a0..a3 + EXACT 4-layer t4_cond03 (15D) (tau={tau:+.9f}) ===", flush=True)
    r_p = tt4.run_k15_t4(
        ctx15, a_p, tcmaps15, tcseps, mp_t4, sep_t4,
        mp_e02=None, sep_e02=None, label="pure_tc_t4cond03", max_rounds=22,
    )
    out = {"tau": tau, "k15_pure_tc_t4cond03": r_p, "elapsed_s": time.perf_counter() - t0}
    (HERE / "test_t4_cond03_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    br = r_p["best_strict_rig"]
    print(f"\nDONE k=15 [pure_tc_t4cond03] in {out['elapsed_s']:.1f}s: "
          f"final_dv={r_p['final']['dual_UB_proj']:+.6f} best_RIG={br['RIG_UB']:+.6f} "
          f"cuts={r_p['poly_cut_counts']}", flush=True)


if __name__ == "__main__":
    main()
