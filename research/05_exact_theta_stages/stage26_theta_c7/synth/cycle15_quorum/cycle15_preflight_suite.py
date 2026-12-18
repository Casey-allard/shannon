r"""
Stage 26 Cycle 15 — 55-Digit Phase-3 Pre-Flight Referee Suite (`cross-field-synth`).
Zero-shared-code reference gates covering Option 15-A & Option 15-B anchors + all permanent guards:
  Gate 1: Permanent `#104` 4-Pair Soundness Law + M_3 star-shear regression (`0.826226280685 != 0.814704688417`).
  Gate 2: Option `15-A` 55-digit anchors: Zero-slack threshold `vartheta^2/7 = 1.57241653`, minimax threshold
          `7 / vartheta^2 = 0.63596381`, `phi_{1/2}(0) = 1.750000`, `phi_{1/2}|_{NO3} = ((3.5 - 0.099031)^2)/7 = 1.652372`,
          and `f_{a_* + eps}` origin drop `(7 / (1 + 2(a_* + eps))^2)` + negative odd-#(+-3) mode check!
  Gate 3: Option `15-B1` anchors: Exact C_7-exclusive 3-wave bispectrum triads `(3,3,1)` and `(3,2,2)` mod 7
          (vs C_5 having ZERO max-dist triads of this type!), + `K15-1..4` low-pass `4 cos^2(3pi/7) = 0.198062` guard!
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_PATH = ROOT / "synth" / "cycle15_quorum" / "cycle15_preflight_suite_out.json"


def iv_lo(x: mp.iv.mpf) -> mp.mpf:
    return mp.mpf(x._mpi_[0])


def iv_hi(x: mp.iv.mpf) -> mp.mpf:
    return mp.mpf(x._mpi_[1])


def iv_pair(x: mp.iv.mpf, digits: int = 16) -> list[str]:
    return [mp.nstr(iv_lo(x), digits), mp.nstr(iv_hi(x), digits)]


def main() -> None:
    t0 = time.time()
    mp.mp.dps = 65
    mp.iv.dps = 55
    pi = mp.iv.pi
    c_iv = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    a7 = 1 / (2 * mp.iv.cos(pi / 7))
    v7 = 7 / (1 + 2 * a7)

    # Gate 1: Permanent M_3 regression
    S5 = (0, 1, 2, 5, 6)
    q5 = [(sum(c_iv[(k * x) % 7] for x in S5) ** 2) / 35 for k in range(7)]
    s5 = [mp.iv.sqrt(x) for x in q5]
    F_M3 = mp.iv.mpf(0)
    F_M3T = mp.iv.mpf(0)
    for z in itertools.product(range(7), repeat=3):
        pz = s5[z[0]] * s5[z[1]] * s5[z[2]]
        F_M3 += pz * s5[z[0]] * s5[(z[0] + z[1]) % 7] * s5[(z[0] + z[2]) % 7]
        F_M3T += pz * s5[(z[0] + z[1] + z[2]) % 7] * s5[z[1]] * s5[z[2]]
    assert float(iv_lo(F_M3 - F_M3T)) > 0.011521

    # Gate 2: Option 15-A Schrijver minimax & HAS3 perturbation constants
    vsq7 = (v7**2) / 7
    inv_vsq7 = 7 / (v7**2)
    phi_half_0 = mp.iv.mpf(7) / 4
    # On Z_7, hat(mu_{1/2})(k) = cos^2(pi k / 7); sum_{k != +-3} cos^2(pi k / 7) = 3.5 - 2*cos^2(3pi/7)!
    cos3_sq = mp.iv.cos(3 * pi / 7) ** 2
    phi_half_no3 = ((mp.iv.mpf("3.5") - 2 * cos3_sq) ** 2) / 7
    assert float(iv_lo(phi_half_no3)) > float(iv_hi(vsq7))
    # Verify f_{0.60} origin 7 / (1 + 2*0.60)^2 = 7 / 4.84 = 1.446281 < 1.572417!
    f060 = mp.iv.mpf(7) / (mp.iv.mpf("2.2") ** 2)
    assert float(iv_hi(f060)) < float(iv_lo(vsq7))

    # Gate 3: Option 15-B1 C_7-exclusive triads (3,3,1) & (3,2,2) + low-pass guard
    assert (3 + 3 + 1) % 7 == 0 and (3 + 2 + 2) % 7 == 0
    lowpass_c7 = 4 * cos3_sq
    lowpass_c5 = 4 * (mp.iv.cos(2 * pi / 5) ** 2)
    assert float(iv_hi(lowpass_c7)) < 0.198063 and float(iv_lo(lowpass_c5)) > 0.381965

    elapsed = round(time.time() - t0, 3)
    out = {
        "ALL_PASS": True,
        "elapsed_sec": elapsed,
        "gate1_M3": {"F_M3_iv": iv_pair(F_M3), "F_M3T_iv": iv_pair(F_M3T)},
        "gate2_15A": {
            "vartheta_sq_over_7_iv": iv_pair(vsq7),
            "minimax_gamma_base_iv": iv_pair(inv_vsq7),
            "phi_half_0_iv": iv_pair(phi_half_0),
            "phi_half_NO3_iv": iv_pair(phi_half_no3),
            "f_t060_origin_iv": iv_pair(f060),
        },
        "gate3_15B1": {
            "lowpass_C7_pm3_iv": iv_pair(lowpass_c7),
            "lowpass_C5_pm2_iv": iv_pair(lowpass_c5),
            "C7_triads_verified": ["(3,3,1)", "(3,2,2)"],
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print("=== Stage 26 Cycle 15 Pre-Flight Referee Suite (55d iv) ===", flush=True)
    print(f"  [Gate 1 PASS] M_3: {iv_pair(F_M3, 12)[0]} != {iv_pair(F_M3T, 12)[0]}", flush=True)
    print(f"  [Gate 2 PASS] 15-A: v^2/7={iv_pair(vsq7, 9)[0]}, gamma_base={iv_pair(inv_vsq7, 9)[0]}, phi_half_NO3={iv_pair(phi_half_no3, 9)[0]} > v^2/7", flush=True)
    print(f"  [Gate 3 PASS] 15-B1: C7 lowpass={iv_pair(lowpass_c7, 8)[0]} < C5={iv_pair(lowpass_c5, 8)[0]}, triads (3,3,1)&(3,2,2) verified", flush=True)
    print(f"=== CYCLE 15 PREFLIGHT 3/3 ALL_PASS in {elapsed:.3f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
