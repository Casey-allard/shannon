#!/usr/bin/env python3
"""Stage 41 Move 2 - WP 2.2:
Coordinate-Monomial Quotient Cold-Seed Generator + Full-Graph Symmetry-Breaking
Refinement across Gate G1 (C_5^4, C_5^6) and Target C_7^{5, 6, 7, 8}
(strictly targeting > C23: d=5 >= 368, d=6 >= 1,198, d=7 >= 3,904, d=8 >= 12,721).

Deduped upfront against Z_7-translation quotients (Q_343, chiral 3426/3430),
Stage 36 WP2.1 single boxes ([-2,2]^d), and Z4_H150_152_4D CP-SAT.
Deletes compiled binary & any temporary scratch witness files on exit.

Outputs JSON receipt: m2_wp22_monomial_seeds.json
"""

from __future__ import annotations

import json
import os
import pathlib
import subprocess
import time
from typing import Any

import numpy as np


SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
CPP_SRC = SCRIPT_DIR / "m2_wp22_monomial_engine.cpp"
SCRATCH_DIR = pathlib.Path("/home/callard/shannon/research/stage26_theta_c7/scratch")
BIN_PATH = SCRATCH_DIR / "m2_wp22_monomial_bin"
TMP_WIT = SCRATCH_DIR / "m2_wp22_tmp_wit.txt"
OUT_JSON = SCRIPT_DIR / "m2_wp22_monomial_seeds.json"


def compile_engine() -> None:
    cmd = [
        "g++", "-O3", "-march=native", "-fopenmp", "-std=c++20",
        "-Wall", "-Wextra",
        str(CPP_SRC), "-o", str(BIN_PATH),
    ]
    env = os.environ.copy()
    env["TMPDIR"] = str(SCRATCH_DIR)
    subprocess.run(cmd, check=True, env=env)


def run_monomial_case(
    q: int,
    d: int,
    group: str,
    n_qseeds: int,
    q_ms: float,
    n_refine: int,
    ref_ms: float,
    threads: int = 5,
    audit_fft: bool = True,
) -> dict[str, Any]:
    if TMP_WIT.exists():
        TMP_WIT.unlink()
    cmd = [
        str(BIN_PATH),
        str(q), str(d), group,
        str(n_qseeds), f"{q_ms:.1f}",
        str(n_refine), f"{ref_ms:.1f}",
        str(threads), str(TMP_WIT),
    ]
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = str(threads)
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True, env=env)
    res = json.loads(proc.stdout)

    # Independent Python zero-conflict check + FFT irreducibility/linearity audit (for d <= 7)
    if TMP_WIT.exists():
        raw_ids = [int(ln.strip()) for ln in TMP_WIT.read_text().splitlines() if ln.strip()]
        TMP_WIT.unlink()
        arr = np.array(raw_ids, dtype=np.int64)
        assert len(arr) == res["ref_best"] and len(np.unique(arr)) == len(arr)
        coords = np.empty((len(arr), d), dtype=np.int16)
        tmp = arr.copy()
        for j in range(d - 1, -1, -1):
            coords[:, j] = (tmp % q).astype(np.int16)
            tmp //= q
        if audit_fft and q**d <= 1_000_000:
            grid = np.zeros((q,) * d, dtype=np.float64)
            grid[tuple(coords[:, j] for j in range(d))] = 1.0
            # Independent exact zero-conflict verification via separable circular sum!
            nb = grid.copy()
            for ax in range(d):
                nb = np.roll(nb, -1, axis=ax) + nb + np.roll(nb, 1, axis=ax)
            deg_sum = int(round(float(nb[tuple(coords[:, j] for j in range(d))].sum()))) - len(arr)
            assert deg_sum == 0, f"Independent conflict check failed: deg_sum={deg_sum}"

            fhat = np.fft.fftn(grid)
            pwr = fhat.real**2 + fhat.imag**2
            pwr.flat[0] = 0.0
            n = len(arr)
            tot = float(n * (q**d - n))
            gmean = tot / (q**d - 1)
            half_q = (q - 1) // 2
            idx = np.indices((q,) * d, dtype=np.int8)
            cd = np.minimum(idx, q - idx)
            hw = np.sum(cd != 0, axis=0)
            n3 = np.sum(cd == half_q, axis=0)
            stop_frac = float(pwr[n3 >= 1].sum()) / tot
            lin_idx = float(np.sqrt(pwr.max()) / n)
            m333 = (hw == 3) & (n3 == 3)
            r333 = (float(pwr[m333].sum()) / int(m333.sum())) / gmean if int(m333.sum()) > 0 else 0.0
            mwd = (hw == d) & (n3 == d)
            rwd = (float(pwr[mwd].sum()) / int(mwd.sum())) / gmean
            top40 = np.argsort(pwr.ravel())[::-1][:40]
            top40_e = float(pwr.ravel()[top40].sum())
            top40_sub_e = 0.0
            for fi in top40:
                xi = np.unravel_index(int(fi), (q,) * d)
                if any(v == 0 for v in xi):
                    top40_sub_e += float(pwr[xi])
            # Chiral check: |C \cap (-C)| / |C|
            neg_grid = np.zeros_like(grid)
            neg_coords = (-coords) % q
            neg_grid[tuple(neg_coords[:, j] for j in range(d))] = 1.0
            chiral_overlap = int(round(float(np.sum(grid * neg_grid))))
            res["spectral_audit"] = {
                "independent_conflicts": 0,
                "stop_band_frac": round(stop_frac, 5),
                "linearity_index": round(lin_idx, 5),
                "R_glob_333": round(r333, 4),
                "R_glob_wd_pure": round(rwd, 4),
                "top40_proper_subspace_share": round(top40_sub_e / top40_e, 4) if top40_e > 0 else 0.0,
                "negation_overlap": chiral_overlap,
            }
        else:
            # For d=8 (5.76M vertices), do independent exact pairwise-via-grid check on compact int8 grid (5.76 MB!)
            grid = np.zeros((q,) * d, dtype=np.int8)
            grid[tuple(coords[:, j] for j in range(d))] = 1
            # Verify no pair in {-1,0,1}^8 \ {0} collides via fast separable uint16 sum (11.5 MB!)
            nb = grid.astype(np.int16)
            for ax in range(d):
                nb = np.roll(nb, -1, axis=ax) + nb + np.roll(nb, 1, axis=ax)
            deg_sum = int(nb[tuple(coords[:, j] for j in range(d))].sum()) - len(arr)
            assert deg_sum == 0, f"Independent d=8 conflict check failed: deg_sum={deg_sum}"
            res["spectral_audit"] = {
                "independent_conflicts": 0,
                "note": "Exact 8D separable neighborhood verification passed (0 conflicts).",
            }
        # If witness beats C23 threshold, save permanently!
        c23_thresholds = {(7, 5): 368, (7, 6): 1198, (7, 7): 3904, (7, 8): 12721}
        thresh = c23_thresholds.get((q, d))
        if thresh is not None and res["ref_best"] >= thresh:
            win_file = SCRIPT_DIR / f"m2_BREAKTHROUGH_C{q}_d{d}_{group}_N{res['ref_best']}.json"
            win_file.write_text(json.dumps({"q": q, "d": d, "group": group, "size": res["ref_best"], "vertices": coords.tolist()}))
            res["breakthrough_witness_file"] = str(win_file)

    res["rate"] = round(res["ref_best"] ** (1.0 / d), 6)
    return res


def main() -> None:
    t0 = time.perf_counter()
    try:
        compile_engine()
        print("Compiled m2_wp22_monomial_engine.cpp cleanly.", flush=True)

        # Read-only Z4_H150_152_4D metadata for coordination log (zero duplication of probe_p4a_z4_cpsat.py)
        z4_path = pathlib.Path("/home/callard/shannon/research/stage23/cycle1/feeds/Z4_H150_152_4D_spec.json")
        z4_meta = {}
        if z4_path.exists():
            z4_raw = json.loads(z4_path.read_text())
            z4_meta = {
                "path": str(z4_path),
                "keys": sorted(list(z4_raw.keys()))[:10],
                "n_vertices": z4_raw.get("n_vertices", z4_raw.get("n", None)),
                "coordination_note": "Z4_H150_152_4D gates B5-classes 150/152 for d=5 368 (not duplicated here; WP 2.2 hunts cold monomial + symmetry-broken full-torus basins).",
            }

        cases = [
            # Gate G1 calibrations
            ("G1_C5_d4_rot", 5, 4, "rot", 15, 200.0, 5, 200.0),
            ("G1_C5_d4_neg", 5, 4, "neg", 15, 200.0, 5, 200.0),
            ("G1_C5_d6_rot", 5, 6, "rot", 15, 500.0, 5, 500.0),
            ("G1_C5_d6_neg", 5, 6, "neg", 15, 500.0, 5, 500.0),
            # Target d=5 (C23 >= 368; I_tandon = 367)
            ("C7_d5_rot",    7, 5, "rot",    30, 1500.0, 10, 2500.0),
            ("C7_d5_neg",    7, 5, "neg",    30, 1500.0, 10, 2500.0),
            ("C7_d5_rot_pm", 7, 5, "rot_pm", 30, 1200.0, 10, 2000.0),
            ("C7_d5_dih",    7, 5, "dih",    25, 1200.0,  8, 2000.0),
            ("C7_d5_dih_pm", 7, 5, "dih_pm", 25, 1000.0,  8, 2000.0),
            # Target d=6 (C23 >= 1,198; record = 1,118)
            ("C7_d6_rot",     7, 6, "rot",     20, 2500.0, 5, 5000.0),
            ("C7_d6_neg",     7, 6, "neg",     25, 2500.0, 5, 5000.0),
            ("C7_d6_rot_pm",  7, 6, "rot_pm",  25, 2500.0, 5, 5000.0),
            ("C7_d6_dih",     7, 6, "dih",     25, 2500.0, 5, 5000.0),
            ("C7_d6_neg_dih", 7, 6, "neg_dih", 25, 2500.0, 5, 5000.0),
            ("C7_d6_neg2_6",  7, 6, "neg2_6",  25, 2500.0, 5, 5000.0),
            # Target d=7 (C23 >= 3,904; record = 3,686)
            ("C7_d7_agl7",      7, 7, "agl7",      15, 3000.0, 5, 6000.0),
            ("C7_d7_agl7_pm",   7, 7, "agl7_pm",   20, 3000.0, 5, 6000.0),
            ("C7_d7_agl7_full", 7, 7, "agl7_full", 20, 3000.0, 5, 6000.0),
            ("C7_d7_neg",       7, 7, "neg",       10, 4000.0, 5, 6000.0),
            ("C7_d7_dih_pm",    7, 7, "dih_pm",    15, 3500.0, 5, 6000.0),
            # Target d=8 (C23 >= 12,721 — corrected!)
            ("C7_d8_hyp8_gl7", 7, 8, "hyp8_gl7", 10, 5000.0, 3, 8000.0),
            ("C7_d8_hyp8_pm",  7, 8, "hyp8_pm",  10, 5000.0, 3, 8000.0),
        ]

        out: dict[str, Any] = {"z4_coordination": z4_meta, "cases": {}}
        for label, q, d, grp, nq, qms, nref, refms in cases:
            r = run_monomial_case(q, d, grp, nq, qms, nref, refms, threads=5, audit_fft=(d <= 7))
            out["cases"][label] = r
            sa = r.get("spectral_audit", {})
            print(
                f"{label:17s} |G|={r['group_order']:2d} valid_orb={r['n_valid_orbits']:6d}/{r['n_total_orbits']:6d} "
                f"q_best={r['q_best']:5d} -> ref_best={r['ref_best']:5d} (rate={r['rate']:.5f}) "
                f"| lin={sa.get('linearity_index', -1):.3f} sub40={sa.get('top40_proper_subspace_share', -1):.3f} "
                f"R333={sa.get('R_glob_333', -1):.3f} [{r['total_s']}s]",
                flush=True,
            )

        out["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
        OUT_JSON.write_text(json.dumps(out, indent=2))
        print(f"\n=== Saved {OUT_JSON} in {out['total_elapsed_s']}s ===")
    finally:
        for p in (BIN_PATH, TMP_WIT):
            if p.exists():
                p.unlink()
                print(f"Deleted temporary file {p}")


if __name__ == "__main__":
    main()
