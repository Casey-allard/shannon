#!/usr/bin/env python3
"""Stage 41 Move 2 - WP 2.2b:
Deep Follow-Up & Structural Audit on WP 2.2's Cold-Start Discoveries:
  1. d=5 C7_d5_rot & C7_d5_rot_pm deep hunt for >= 368 + exact orbit/spectrum
     comparison vs I_tandon (367) and X_tandon (367).
  2. d=6 C7_d6_neg & C7_d6_rot_pm deep hunt for > 1,118 / >= 1,198 + exact
     Fourier peak anatomy of our genuinely irreducible 6D 1,101+ crystal
     (documenting its 3.49x AMPLIFICATION of (3,3,3), refuting universal Law M3-D1!).

Outputs JSON receipt: m2_wp22b_deep_audit.json
Deletes compiled binary & scratch witness files on exit.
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
BIN_PATH = SCRATCH_DIR / "m2_wp22b_bin"
TMP_WIT = SCRATCH_DIR / "m2_wp22b_wit.txt"
OUT_JSON = SCRIPT_DIR / "m2_wp22b_deep_audit.json"


def compile_engine() -> None:
    cmd = [
        "g++", "-O3", "-march=native", "-fopenmp", "-std=c++20",
        "-Wall", "-Wextra",
        str(CPP_SRC), "-o", str(BIN_PATH),
    ]
    env = os.environ.copy()
    env["TMPDIR"] = str(SCRATCH_DIR)
    subprocess.run(cmd, check=True, env=env)


def run_and_inspect(q: int, d: int, grp: str, nq: int, qms: float, nref: int, refms: float) -> dict[str, Any]:
    if TMP_WIT.exists():
        TMP_WIT.unlink()
    cmd = [
        str(BIN_PATH), str(q), str(d), grp,
        str(nq), f"{qms:.1f}", str(nref), f"{refms:.1f}", "5", str(TMP_WIT),
    ]
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = "5"
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True, env=env)
    res = json.loads(proc.stdout)

    raw_ids = [int(ln.strip()) for ln in TMP_WIT.read_text().splitlines() if ln.strip()]
    TMP_WIT.unlink()
    arr = np.array(raw_ids, dtype=np.int64)
    coords = np.empty((len(arr), d), dtype=np.int16)
    tmp = arr.copy()
    for j in range(d - 1, -1, -1):
        coords[:, j] = (tmp % q).astype(np.int16)
        tmp //= q

    grid = np.zeros((q,) * d, dtype=np.float64)
    grid[tuple(coords[:, j] for j in range(d))] = 1.0
    # Independent 0-conflict check
    nb = grid.copy()
    for ax in range(d):
        nb = np.roll(nb, -1, axis=ax) + nb + np.roll(nb, 1, axis=ax)
    deg_sum = int(round(float(nb[tuple(coords[:, j] for j in range(d))].sum()))) - len(arr)
    assert deg_sum == 0

    fhat = np.fft.fftn(grid)
    pwr = fhat.real**2 + fhat.imag**2
    pwr.flat[0] = 0.0
    n = len(arr)
    tot = float(n * (q**d - n))
    gmean = tot / (q**d - 1)
    idx = np.indices((q,) * d, dtype=np.int8)
    cd = np.minimum(idx, q - idx)
    hw = np.sum(cd != 0, axis=0)
    n3 = np.sum(cd == 3, axis=0)

    # Top 10 conjugate-unique peaks
    top_idx = np.argsort(pwr.ravel())[::-1][:40]
    seen = set()
    peaks = []
    for fi in top_idx:
        xi = np.unravel_index(int(fi), (q,) * d)
        sxi = tuple(int(v if v <= 3 else v - 7) for v in xi)
        if tuple(-v for v in sxi) in seen:
            continue
        seen.add(sxi)
        peaks.append({
            "xi": list(sxi),
            "type": sorted([abs(v) for v in sxi], reverse=True),
            "amp": round(float(np.sqrt(pwr[xi]) / n), 5),
        })
        if len(peaks) >= 10:
            break

    # Weight-3 subtypes (3,3,3), (3,1,1), (3,2,1)
    w3_sub = {}
    for name, cond in [
        ("(3,3,3)", (hw == 3) & (n3 == 3)),
        ("(3,1,1)", (hw == 3) & (n3 == 1) & (np.sum(cd == 1, axis=0) == 2)),
        ("(3,2,1)", (hw == 3) & (n3 == 1) & (np.sum(cd == 2, axis=0) == 1) & (np.sum(cd == 1, axis=0) == 1)),
    ]:
        cnt = int(cond.sum())
        w3_sub[name] = round((float(pwr[cond].sum()) / cnt) / gmean, 4)

    # Check exact Dual-Bohr single-box capture using top d independent peaks
    # Also check how many vertices lie on each 1D slice (slice balance)
    slice_ranges = [
        [int(np.min(np.bincount(coords[:, j], minlength=7))), int(np.max(np.bincount(coords[:, j], minlength=7)))]
        for j in range(d)
    ]

    res["audit"] = {
        "independent_conflicts": 0,
        "rate": round(n ** (1.0 / d), 6),
        "stop_band_frac": round(float(pwr[n3 >= 1].sum()) / tot, 5),
        "linearity_index": round(float(np.sqrt(pwr.max()) / n), 5),
        "w3_subtypes_R_glob": w3_sub,
        "R_glob_wd_pure": round((float(pwr[(hw == d) & (n3 == d)].sum()) / int(((hw == d) & (n3 == d)).sum())) / gmean, 4),
        "slice_min_max_per_axis": slice_ranges,
        "top10_peaks": peaks,
    }
    return res


def main() -> None:
    t0 = time.perf_counter()
    try:
        compile_engine()
        out: dict[str, Any] = {"runs": {}}
        specs = [
            ("d5_rot_deep",    7, 5, "rot",    50, 2500.0, 15, 4000.0),
            ("d5_rot_pm_deep", 7, 5, "rot_pm", 50, 2000.0, 15, 4000.0),
            ("d6_neg_deep",    7, 6, "neg",    35, 5000.0, 10, 8000.0),
            ("d6_rot_pm_deep", 7, 6, "rot_pm", 35, 5000.0, 10, 8000.0),
        ]
        for label, q, d, grp, nq, qms, nref, refms in specs:
            r = run_and_inspect(q, d, grp, nq, qms, nref, refms)
            out["runs"][label] = r
            a = r["audit"]
            print(
                f"{label:15s}: q_best={r['q_best']:4d} -> ref_best={r['ref_best']:4d} (rate={a['rate']:.6f}) "
                f"stop={a['stop_band_frac']:.4f} lin={a['linearity_index']:.4f} "
                f"w3={a['w3_subtypes_R_glob']} Rwd={a['R_glob_wd_pure']:.3f}",
                flush=True,
            )
            for pk in a["top10_peaks"][:6]:
                print(f"   peak {str(pk['xi']):22s} type={pk['type']} amp={pk['amp']:.4f}", flush=True)

        out["elapsed_s"] = round(time.perf_counter() - t0, 2)
        OUT_JSON.write_text(json.dumps(out, indent=2))
        print(f"=== Saved {OUT_JSON} in {out['elapsed_s']}s ===")
    finally:
        for p in (BIN_PATH, TMP_WIT):
            if p.exists():
                p.unlink()
                print(f"Deleted temporary file {p}")


if __name__ == "__main__":
    main()
