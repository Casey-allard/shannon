#!/usr/bin/env python3
"""Move 129 Track 2 verifier:
  - Compiles checks/d6_unfreeze_lns.c into scratch/d6_unfreeze_lns (clang -O3), runs single-threaded:
      * Run A: Melt d6_M1120's frozen axis-0 basin [197,145,208,84,213,122,151] (14s)
      * Run B: Balanced I_33 x I_33 (1,089), I_108 x I_10 (1,080), & fresh RANDOM (16s total)
  - Deletes compiled binary and all scratch files unconditionally in try...finally.
  - Independently verifies every returned witness in pure Python (exact pairwise conflict check),
    computes its 6D FFT Psi_I anatomy, 3-way {0,1}-splitting decomposition, and 6-axis slice counts,
    and saves data/track2_d6_unfreezing_and_psi_lns.json (plus data/d6_best_witness.json if M > 1120).
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
SRC_C = CAMPAIGN_DIR / "checks" / "d6_unfreeze_lns.c"
SCRATCH_DIR = REPO_ROOT / "scratch"
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_d6_unfreezing_and_psi_lns.json"
BEST_JSON = CAMPAIGN_DIR / "data" / "d6_best_witness.json"


def check_is_c7_6(pts: list[tuple[int, ...]]) -> bool:
    n = len(pts)
    if len(set(pts)) != n:
        return False
    arr = np.array(pts, dtype=np.int8)
    for i in range(n - 1):
        diff = np.abs(arr[i + 1:] - arr[i])
        diff = np.minimum(diff, 7 - diff)
        # Conflict iff ALL 6 coords have diff <= 1
        if np.any(np.all(diff <= 1, axis=1)):
            return False
    return True


def psi_6d_stats(label: str, pts: list[tuple[int, ...]]) -> dict[str, object]:
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu = 1.0 + 2.0 * u1 * np.cos(2.0 * np.pi * np.arange(7, dtype=float) / 7.0)
    mu[mu < 1e-12] = 0.0
    sq = np.sqrt(mu)
    N = 7 ** 6
    M = len(pts)
    arr = np.zeros([7] * 6, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)
    Fpsi = F.copy()
    for ax in range(6):
        sh = [1] * 6
        sh[ax] = 7
        Fpsi *= sq.reshape(sh)
    psi = np.fft.ifftn(Fpsi).real
    mean_u = float(np.mean(psi))
    var_u = float(np.var(psi))
    var_ex = (M / N) * (1.0 - M / (vt7 ** 6))
    var_err = abs(var_u - var_ex)
    assert var_err < 1e-12
    mask_I = arr > 0.5
    psi_I = psi[mask_I]
    psi_Ic = psi[~mask_I]
    E_I = float(np.mean(psi_I)) / mean_u
    tot = var_u / (mean_u ** 2)
    betw = (M / (N - M)) * ((E_I - 1.0) ** 2)
    wI = (M / N) * (float(np.var(psi_I)) / (mean_u ** 2))
    wIc = ((N - M) / N) * (float(np.var(psi_Ic)) / (mean_u ** 2))
    assert abs(tot - (betw + wI + wIc)) < 1e-12
    pts_arr = np.array(pts, dtype=np.int32)
    slices = [[int(np.sum(pts_arr[:, ax] == r)) for r in range(7)] for ax in range(6)]
    return {
        "label": label,
        "M": M,
        "root": M ** (1.0 / 6.0),
        "gap_pct": 100.0 * (1.0 - (M ** (1.0 / 6.0)) / vt7),
        "var_err": var_err,
        "std_over_mean": float(np.std(psi) / mean_u),
        "E_I_over_mean": E_I,
        "min_in_I_over_mean": float(np.min(psi_I) / mean_u),
        "max_in_I_over_mean": float(np.max(psi_I) / mean_u),
        "neg_frac": float(np.mean(psi < 0.0)),
        "share_between": betw / tot,
        "share_within_I": wI / tot,
        "share_within_Ic": wIc / tot,
        "axis_slices": slices,
        "axis0_span": max(slices[0]) - min(slices[0]),
    }


def write_seed(path: Path, pts: list[tuple[int, ...]]) -> None:
    with path.open("w") as f:
        for pt in pts:
            f.write(" ".join(str(c) for c in pt) + "\n")


def read_pts(path: Path) -> list[tuple[int, ...]]:
    pts = []
    with path.open() as f:
        for line in f:
            s = line.strip()
            if s:
                pts.append(tuple(int(c) for c in s.split()))
    return pts


def build_i10_c7() -> list[tuple[int, int]]:
    pts49 = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i in range(49):
        for j in range(49):
            if i == j:
                continue
            d0 = min((pts49[i][0] - pts49[j][0]) % 7, (pts49[j][0] - pts49[i][0]) % 7)
            d1 = min((pts49[i][1] - pts49[j][1]) % 7, (pts49[j][1] - pts49[i][1]) % 7)
            if max(d0, d1) <= 1:
                adj[i] |= 1 << j
    sol: list[list[tuple[int, int]] | None] = [None]

    def dfs(cur: list[int], avail: int) -> None:
        if sol[0] is not None:
            return
        if len(cur) == 10:
            sol[0] = [pts49[i] for i in cur]
            return
        if len(cur) + avail.bit_count() < 10:
            return
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            avail ^= lsb
            dfs(cur + [v], avail & ~adj[v])
            if sol[0] is not None:
                return

    dfs([0], ((1 << 49) - 1) & ~1 & ~adj[0])
    assert sol[0] is not None
    return sol[0]


def main() -> int:
    t0 = time.perf_counter()
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    bin_path = SCRATCH_DIR / "d6_unfreeze_lns"
    tmp_files = [bin_path]

    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    assert len(d6_1120) == 1120 and check_is_c7_6(d6_1120)

    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    i33x33 = [a + b for a in i33 for b in i33]
    assert len(i33x33) == 1089 and check_is_c7_6(i33x33)

    i108 = read_pts(REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt")
    i10 = build_i10_c7()
    i108x10 = [a + b for a in i108 for b in i10]
    assert len(i108x10) == 1080 and check_is_c7_6(i108x10)

    i367 = read_pts(REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt")
    i367x3 = [a + (z,) for a in i367 for z in (0, 2, 4)]
    assert len(i367x3) == 1101 and check_is_c7_6(i367x3)

    runs_info = []
    best_overall = (len(d6_1120), "d6_M1120_baseline", d6_1120)

    try:
        subprocess.run(["clang", "-O3", "-Wall", "-Wextra", "-std=c99", str(SRC_C), "-lm", "-o", str(bin_path)], check=True)

        seed_1120 = SCRATCH_DIR / "seed_1120.txt"
        seed_33x33 = SCRATCH_DIR / "seed_33x33.txt"
        seed_108x10 = SCRATCH_DIR / "seed_108x10.txt"
        write_seed(seed_1120, d6_1120)
        write_seed(seed_33x33, i33x33)
        write_seed(seed_108x10, i108x10)
        tmp_files.extend([seed_1120, seed_33x33, seed_108x10])

        jobs = [
            ("RunA_melt_1120_s1", "melt", str(seed_1120), 12.0, "129001"),
            ("RunB_bal_33x33", "balanced", str(seed_33x33), 6.0, "129002"),
            ("RunB_bal_108x10", "balanced", str(seed_108x10), 6.0, "129003"),
            ("RunB_bal_random", "balanced", "RANDOM", 6.0, "129004"),
        ]
        for label, mode, spath, secs, rseed in jobs:
            out_p = SCRATCH_DIR / f"out_{label}.txt"
            tmp_files.append(out_p)
            proc = subprocess.run([str(bin_path), mode, spath, str(out_p), str(secs), rseed], check=True, capture_output=True, text=True)
            pts = read_pts(out_p)
            assert check_is_c7_6(pts), f"INVALID IS returned by {label}!"
            st = psi_6d_stats(label, pts)
            st["solver_log"] = proc.stdout.strip()
            runs_info.append(st)
            if len(pts) > best_overall[0]:
                best_overall = (len(pts), label, pts)
    finally:
        for p in tmp_files:
            if p.exists():
                p.unlink()

    baselines = [
        psi_6d_stats("I33_x_I33", i33x33),
        psi_6d_stats("I108_x_I10", i108x10),
        psi_6d_stats("I367_x_I3", i367x3),
        psi_6d_stats("d6_M1120", d6_1120),
    ]

    if best_overall[0] > 1120:
        with BEST_JSON.open("w") as f:
            json.dump({"label": best_overall[1], "M": best_overall[0], "points": [list(pt) for pt in best_overall[2]]}, f, indent=2)

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "best_M": best_overall[0],
        "best_label": best_overall[1],
        "beat_1120": best_overall[0] > 1120,
        "beat_ocean_1198": best_overall[0] >= 1198,
        "ocean_target_d6": 1198,
        "inv_d_target_d6": 1210,
        "baselines": baselines,
        "lns_runs": runs_info,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Move 129 Track 2 PASS] elapsed={elapsed:.2f}s | best_M={best_overall[0]} ({best_overall[1]}) | beat_1120={best_overall[0] > 1120}")
    for r in baselines + runs_info:
        extra = f" | {r['solver_log']}" if "solver_log" in r else ""
        print(f"  {r['label']:18s}: M={r['M']:4d} (root={r['root']:.5f}, gap={r['gap_pct']:.2f}%) | E_I={r['E_I_over_mean']:.4f} neg={r['neg_frac']:.4f} ax0_span={r['axis0_span']:3d} slices0={r['axis_slices'][0]}{extra}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
