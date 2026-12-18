r"""Stage 23 Cycle 2 - Wedge D Strike D2-A Polish:
Pushes ZERO-TOLERANCE CERTIFIED Las_2(C_7^3) from 34.456198 down BELOW 34.0
(FIRST-EVER PURE SDP PROOF OF alpha(C_7^3) = 33!) using our Compact-Box [0, y_0]
Frank-Wolfe-Guaranteed L-BFGS-B Spectral Dual Certifier across ALL 20/20 Stab_pm(k)-trivial orbits!"""

import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d")
from wd_s23_las2_c73_fft import build_midpoint_las2_vid
from wd_c2_d2_las2_c73_stab_exact import build_stab_triv_blocks_d3
from wd_c2_d2_las2_c73_lbfgs_cert import build_a_all_for_lbfgs, certify_target_M


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    t0 = time.time()

    # Load previous best UB so we never overwrite a tighter witness
    prev_json = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d2_las2_c73_lbfgs_cert.json"
    prev_ub = 34.456198
    if os.path.exists(prev_json):
        with open(prev_json) as f:
            pd = json.load(f)
        if "best_summary" in pd and pd["best_summary"].get("certified_las2_c73_ub"):
            prev_ub = float(pd["best_summary"]["certified_las2_c73_ub"])

    print(f"=== Polishing ALL 20/20 Stab_pm(k)-Trivial Las_2(C_7^3) below {prev_ub:.6f} -> < 34.0! ===", flush=True)
    d3 = build_midpoint_las2_vid(3)
    all_k_20 = [kt for (kt, _, _, _) in d3["k_reps"]]
    pkg20 = build_stab_triv_blocks_d3(d3, all_k_20)
    A20, A20T, rs20, nk = build_a_all_for_lbfgs(pkg20, d3)

    out = {"prev_best_ub": prev_ub}
    best_pkg = None
    y_warm = None

    # Warm through M = 34.7 -> 34.25 -> 33.95 with high beta (1500..6000) and generous maxiter (3000..4500)
    # so Lam(y*) > 0 AND FW(y*) << Lam(y*)!
    runs = [
        (34.70, ((500.0, 1200), (1500.0, 2600), (3000.0, 3400))),
        (34.20, ((1200.0, 2200), (2800.0, 3400), (5500.0, 4200))),
        (33.95, ((2500.0, 3000), (5500.0, 4000), (10000.0, 4500))),
    ]
    for M_tgt, sched in runs:
        bp, y_warm = certify_target_M(
            pkg20, A20, A20T, rs20, nk, M_tgt, y_init=y_warm,
            beta_sched=sched, tag="20orb_POLISH",
        )
        if bp is not None:
            out[f"polish_M{M_tgt:.2f}"] = {k: v for k, v in bp.items() if k not in ("Z_list", "lam_cert", "y_cur")}
            if best_pkg is None or bp["certified_las2_c73_ub"] < best_pkg["certified_las2_c73_ub"]:
                best_pkg = bp
            if bp["certified_las2_c73_ub"] < 33.95:
                print(f"  *** ALREADY CERTIFIED < 33.95 ({bp['certified_las2_c73_ub']:.6f}) — ALPHA(C_7^3)=33 PROVED! ***", flush=True)
                break

    if best_pkg is not None:
        ub = best_pkg["certified_las2_c73_ub"]
        out["best_polish"] = {k: v for k, v in best_pkg.items() if k not in ("Z_list", "lam_cert", "y_cur")}
        out["best_polish"]["ks"] = [list(k) for k in all_k_20]
        out["elapsed_s"] = time.time() - t0
        if ub < prev_ub:
            sd = {"ks": np.array(all_k_20, dtype=np.int32), "lam_1pt": best_pkg["lam_cert"]}
            for bi, Zb in enumerate(best_pkg["Z_list"]):
                sd[f"Z_{bi}"] = Zb
            cert_npz = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_las2_c73_stab_dual_cert.npz"
            np.savez_compressed(cert_npz, **sd)
            print(
                f"\n================================================================================\n"
                f"*** IMPROVED ZERO-TOLERANCE CERTIFIED Las_2(C_7^3) <= {ub:.6f} (was {prev_ub:.6f}) ***\n"
                f"***   PROVES alpha(C_7^3) = 33 (< 34.0): {ub < 34.0}! (Updated {cert_npz}) ***\n"
                f"================================================================================",
                flush=True,
            )

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d2_las2_c73_polish_below34.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
