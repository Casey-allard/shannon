r"""Stage 40 Move 3 - Strike 3.1b:
Exact Hamming-Weight Shell & Weight-3 Subtype Fourier Decomposition across C_7^{3..7}
Champions vs. Size-Pushed Random-MIS Nulls, explaining the d=3 -> d>=4 4-Diagonal
(3,3,3) Phase Inversion (1.85x amplification at d=3 -> 4x-9x suppression at d>=4).

Outputs JSON receipt: m3_strike1b_fourier_shells.json
"""

from __future__ import annotations

import json
import pathlib
import time
from typing import Any

import numpy as np

from m3_strike1_4diag_fourier_and_sheets import (
    LEAN_I33,
    build_c7_d5_linear_b343,
    random_greedy_mis,
    verify_independent_set,
)


SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
OUT_JSON = SCRIPT_DIR / "m3_strike1b_fourier_shells.json"


def shell_decomposition(pts: np.ndarray, q: int, name: str) -> dict[str, Any]:
    pts = np.asarray(pts, dtype=np.int16) % q
    n, d = pts.shape
    _, nu, ne = verify_independent_set(pts, q)
    assert nu == n and ne == 0

    grid = np.zeros((q,) * d, dtype=np.float64)
    grid[tuple(pts[:, j] for j in range(d))] = 1.0
    fhat = np.fft.fftn(grid)
    power = fhat.real**2 + fhat.imag**2
    total_nz = float(n * (q**d - n))
    global_mean = total_nz / (q**d - 1)

    idx_grids = np.indices((q,) * d, dtype=np.int8)
    cd = np.minimum(idx_grids, q - idx_grids)  # cyclic abs value in {0, 1, ..., (q-1)//2}
    hw = np.sum(cd != 0, axis=0)

    # 1. Exact energy fraction & mean R_global by Hamming weight w = 1..d
    by_weight: dict[str, Any] = {}
    for w in range(1, d + 1):
        mask = hw == w
        cnt = int(mask.sum())
        e_sum = float(power[mask].sum())
        mean_p = e_sum / cnt
        by_weight[f"w={w}"] = {
            "n_modes": cnt,
            "energy_frac": e_sum / total_nz,
            "mean_power": mean_p,
            "R_global": mean_p / global_mean,
        }

    # 2. Exact weight-3 subtype breakdown: sorted nonzero cyclic values (a >= b >= c >= 1)
    # Count frequencies of each subtype among hw == 3 modes
    w3_mask = hw == 3
    w3_coords = np.stack([cd[j][w3_mask] for j in range(d)], axis=1)  # (N_w3, d)
    w3_power = power[w3_mask]
    # Sort descending along axis 1 -> first 3 columns are the 3 nonzero cyclic distances!
    w3_sorted = np.sort(w3_coords, axis=1)[:, -3:][:, ::-1]  # (N_w3, 3)
    w3_mean = float(w3_power.mean())

    # Subtypes for q=7: all (a,b,c) with 3 >= a >= b >= c >= 1 (10 subtypes)
    subtypes: dict[str, Any] = {}
    half_q = (q - 1) // 2
    for a in range(half_q, 0, -1):
        for b in range(a, 0, -1):
            for c in range(b, 0, -1):
                smask = (
                    (w3_sorted[:, 0] == a)
                    & (w3_sorted[:, 1] == b)
                    & (w3_sorted[:, 2] == c)
                )
                cnt = int(smask.sum())
                if cnt == 0:
                    continue
                mp = float(w3_power[smask].mean())
                subtypes[f"({a},{b},{c})"] = {
                    "n_modes": cnt,
                    "mean_power": mp,
                    "R_global": mp / global_mean,
                    "R_shell3": (mp / w3_mean) if w3_mean > 1e-12 else None,
                    "has_stop_band": (a == half_q),
                }

    # Rank subtypes by R_global descending
    ranked = sorted(subtypes.items(), key=lambda kv: kv[1]["R_global"], reverse=True)
    rank_of_333 = next(
        (idx + 1 for idx, (k, _) in enumerate(ranked) if k == f"({half_q},{half_q},{half_q})"),
        None,
    )

    return {
        "name": name,
        "q": q,
        "d": d,
        "size": n,
        "by_hamming_weight": by_weight,
        "weight3_subtypes": subtypes,
        "rank_of_pure_diag_stop_mode_in_w3": rank_of_333,
        "n_w3_subtypes": len(subtypes),
    }


def main() -> None:
    t0 = time.perf_counter()
    b5_raw = json.loads(
        pathlib.Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json").read_text()
    )
    i_tandon = np.array([[(v // (7**j)) % 7 for j in range(5)] for v in b5_raw["I_tandon"]], dtype=np.int16)
    d4_108 = np.array(
        json.loads(
            pathlib.Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json").read_text()
        )["vertices"],
        dtype=np.int16,
    )
    d6_1118 = np.array(
        json.loads(
            pathlib.Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json").read_text()
        )["vertices"],
        dtype=np.int16,
    )
    npz6 = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d6_N1109.npz")
    d6_1109 = np.rint(2.0 * npz6["X"]).astype(np.int16)
    d7_lines = pathlib.Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt").read_text().splitlines()
    d7_3686 = np.array([[int(x) for x in ln.split()] for ln in d7_lines if ln.strip()], dtype=np.int16)

    items = [
        ("C7_d3_I33_lean", LEAN_I33),
        ("C7_d3_greedy_s0", random_greedy_mis(7, 3, 4000)),
        ("C7_d4_108", d4_108),
        ("C7_d4_greedy_s0", random_greedy_mis(7, 4, 5000)),
        ("C7_d5_I_tandon_367", i_tandon),
        ("C7_d5_B343_linear", build_c7_d5_linear_b343()),
        ("C7_d5_greedy_s0", random_greedy_mis(7, 5, 6000)),
        ("C7_d6_1118", d6_1118),
        ("C7_d6_1109", d6_1109),
        ("C7_d7_3686", d7_3686),
    ]

    out: dict[str, Any] = {"items": {}}
    for name, pts in items:
        r = shell_decomposition(pts, 7, name)
        out["items"][name] = r
        w_str = " ".join(
            f"w{w}:{r['by_hamming_weight'][f'w={w}']['energy_frac']:.3f}(R={r['by_hamming_weight'][f'w={w}']['R_global']:.2f})"
            for w in range(1, r["d"] + 1)
        )
        s333 = r["weight3_subtypes"]["(3,3,3)"]["R_global"]
        s332 = r["weight3_subtypes"]["(3,3,2)"]["R_global"]
        s331 = r["weight3_subtypes"]["(3,3,1)"]["R_global"]
        s321 = r["weight3_subtypes"]["(3,2,1)"]["R_global"]
        print(
            f"{name:19s} rank(3,3,3)={r['rank_of_pure_diag_stop_mode_in_w3']:2d}/10 | "
            f"R_glob: (3,3,3)={s333:.3f} (3,3,2)={s332:.3f} (3,3,1)={s331:.3f} (3,2,1)={s321:.3f} | {w_str}"
        )

    out["elapsed_s"] = round(time.perf_counter() - t0, 3)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"=== Done in {out['elapsed_s']}s -> {OUT_JSON} ===")


if __name__ == "__main__":
    main()
