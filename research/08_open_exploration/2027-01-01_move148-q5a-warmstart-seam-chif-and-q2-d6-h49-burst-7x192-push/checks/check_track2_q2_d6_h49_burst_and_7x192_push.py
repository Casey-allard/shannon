r"""
Move 148 Track 2 — Q2 Explicit Symmetry-Breaking Burst Release of Stage 25
H_49 2-Covered Crystal (1,078, m=1 count == 0) + Multi-Seed 2D_7x192 Fast-BLS
Push Toward 1,120.

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binary compiled transiently into repo/scratch/ and deleted before commit.
  - Independently verifies 0 pairwise conflicts on EVERY witness.
  - Saves witness JSON ONLY if overall_best_M > 1,120.
"""
from __future__ import annotations

import json
import random
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track2_results.json"
C_SRC = Path(__file__).resolve().parent / "d6_burst_bls.c"
C_BIN = REPO_ROOT / "scratch" / "d6_burst_bls"
H49_WITNESS_PATH = (
    REPO_ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "d6_ladder_best.json"
)

M146_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move146-q5a-dfz-meet-lp-f2-f3-noncirc-and-q2-d6-coprime-2d-fast-bls"
    / "checks"
)
if str(M146_DIR) not in sys.path:
    sys.path.insert(0, str(M146_DIR))
import check_track2_q2_d6_coprime_2d_fast_bls as m146_t2  # noqa: E402

M147_7X192 = {
    "N1": 7,
    "N2": 192,
    "a": [6, 3, 4, 1, 4, 2],
    "b": [0, 148, 187, 51, 182, 167],
    "phi": [0.285714, 0.0, 0.357143, 0.571429, 0.0, 0.0],
}


def compile_c() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    res = subprocess.run(
        ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def run_c_burst_bls(init_arg: str, out_path: Path, tl: float, seed: int, kick_mode: int, burst_k: int) -> dict:
    res = subprocess.run(
        [str(C_BIN), "fast_bls", "6", init_arg, str(out_path), f"{tl:.2f}", str(seed), str(kick_mode), str(burst_k)],
        capture_output=True, text=True, timeout=tl + 60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def run_c_beatty2d_sa(N1: int, N2: int, iters: int, seed: int) -> dict:
    res = subprocess.run(
        [str(C_BIN), "beatty2d_sa", "6", str(N1), str(N2), str(iters), str(seed)],
        capture_output=True, text=True, timeout=60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def make_two_pocket_punched(pts: list[tuple[int, ...]], pocket_k: int, seed: int) -> list[tuple[int, ...]]:
    rng = random.Random(seed)
    c1 = rng.choice(pts)
    # Pick c2 farthest from c1 in L_1 torus distance
    def l1(a: tuple[int, ...], b: tuple[int, ...]) -> int:
        return sum(min((a[j] - b[j]) % 7, (b[j] - a[j]) % 7) for j in range(6))

    c2 = max(pts, key=lambda p: l1(p, c1))
    d1 = sorted(pts, key=lambda p: (l1(p, c1), rng.random()))[:pocket_k]
    rem_set = set(d1)
    d2 = sorted([p for p in pts if p not in rem_set], key=lambda p: (l1(p, c2), rng.random()))[:pocket_k]
    rem_set.update(d2)
    return [p for p in pts if p not in rem_set]


def main() -> None:
    t0 = time.time()
    compile_c()
    scratch = REPO_ROOT / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)

    print("=== Part 2A: Explicit Burst Release of Stage 25 H_49 Crystal (1,078) ===")
    h49_pts = [tuple(int(v) for v in p) for p in json.loads(H49_WITNESS_PATH.read_text())["vertices"]]
    assert len(h49_pts) == 1078
    m146_t2.verify_independent_set(h49_pts, 6)
    ip_h49 = scratch / "m148_h49_1078.txt"
    m146_t2.write_init_file(ip_h49, h49_pts)

    burst_runs = []
    overall_best_pts: list[tuple[int, ...]] = []
    overall_best_label = ""

    specs_2a = [
        (f"H49_burst_k{k}_km{i%3}", str(ip_h49), i % 3, k, 14801 + i)
        for i, k in enumerate((6, 10, 14, 18, 24, 32))
    ]
    for tp_i in range(2):
        punched = make_two_pocket_punched(h49_pts, pocket_k=8, seed=14850 + tp_i)
        pp = scratch / f"m148_h49_twopocket_{tp_i}.txt"
        m146_t2.write_init_file(pp, punched)
        specs_2a.append((f"H49_twopocket_8x2_s{tp_i}", str(pp), tp_i + 1, 0, 14807 + tp_i))

    for lbl, iarg, km, bk, sd in specs_2a:
        op = scratch / f"m148_out_{lbl}.txt"
        res = run_c_burst_bls(iarg, op, 30.0, sd, km, bk)
        pts_w = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts_w, 6)
        assert res["steps"] > 1000, f"{lbl} stayed locked: steps={res['steps']}"
        anat = m146_t2.anatomy_summary(lbl, pts_w)
        rec = {
            "label": lbl, "kick_mode": km, "init_burst_k": bk, "seed": sd,
            "init_M": res["init_M"], "best_M": res["best_M"],
            "steps": res["steps"], "steps_per_sec": res["steps_per_sec"],
            "kicks": res["kicks"], "imp_23": res["imp_23"],
            "max_span": res["max_span"], "trajectory": res["trajectory"], "anatomy": anat,
        }
        burst_runs.append(rec)
        print(
            f"  [30s] {lbl:24s}: {res['init_M']:4d} -> {res['best_M']:4d} "
            f"({res['steps']:,} steps, {res['steps_per_sec']:.0f}/s, kicks={res['kicks']}, span={res['max_span']}, "
            f"V6={anat['V_6']:.5f}, R2={anat['R2_mult_Ic']:.5f}, wt/d={anat['wt_over_d']:.4f})"
        )
        if len(pts_w) > len(overall_best_pts):
            overall_best_pts = pts_w
            overall_best_label = lbl

    print("\n=== Part 2B: Multi-Seed 2D_7x192 Fast-BLS Push (6 x 35s) ===")
    pts_m147 = m146_t2.eval_beatty2d_points(M147_7X192["N1"], M147_7X192["N2"], M147_7X192["a"], M147_7X192["b"], M147_7X192["phi"])
    mis_m147, _ = m146_t2.solve_sparse_mis_highs(pts_m147, 6, time_limit=4.0)
    m146_t2.verify_independent_set(mis_m147, 6)
    ip_m147 = scratch / "m148_7x192_m147.txt"
    m146_t2.write_init_file(ip_m147, mis_m147)

    push_runs = []
    # 3 seeds from Move 147 champion
    for i in range(3):
        lbl = f"2D_7x192_M147_s{i}_km{i}"
        op = scratch / f"m148_out_{lbl}.txt"
        res = run_c_burst_bls(str(ip_m147), op, 35.0, 14811 + i, i, 0)
        pts_w = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts_w, 6)
        anat = m146_t2.anatomy_summary(lbl, pts_w)
        rec = {
            "label": lbl, "source": "M147_7x192", "kick_mode": i, "seed": 14811 + i,
            "init_M": res["init_M"], "best_M": res["best_M"],
            "steps": res["steps"], "steps_per_sec": res["steps_per_sec"],
            "kicks": res["kicks"], "imp_23": res["imp_23"],
            "max_span": res["max_span"], "trajectory": res["trajectory"], "anatomy": anat,
        }
        push_runs.append(rec)
        print(
            f"  [35s] {lbl:24s}: {res['init_M']:4d} -> {res['best_M']:4d} "
            f"({res['steps']:,} steps, {res['steps_per_sec']:.0f}/s, span={res['max_span']}, "
            f"V6={anat['V_6']:.5f}, R2={anat['R2_mult_Ic']:.5f}, wt/d={anat['wt_over_d']:.4f})"
        )
        if len(pts_w) > len(overall_best_pts):
            overall_best_pts = pts_w
            overall_best_label = lbl

    # 3 fresh 7x192 SA seeds (iters=30,000) -> 35s burst_bls
    for i in range(3):
        sa = run_c_beatty2d_sa(7, 192, 30000, 148200 + i)
        pts_sa = m146_t2.eval_beatty2d_points(7, 192, sa["a"], sa["b"], sa["phi"])
        mis_sa, mst = m146_t2.solve_sparse_mis_highs(pts_sa, 6, time_limit=4.0)
        m146_t2.verify_independent_set(mis_sa, 6)
        lbl = f"2D_7x192_fresh{i}_km{i}"
        ip_sa = scratch / f"m148_init_{lbl}.txt"
        m146_t2.write_init_file(ip_sa, mis_sa)
        op = scratch / f"m148_out_{lbl}.txt"
        res = run_c_burst_bls(str(ip_sa), op, 35.0, 14821 + i, i, 0)
        pts_w = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts_w, 6)
        anat = m146_t2.anatomy_summary(lbl, pts_w)
        rec = {
            "label": lbl, "source": "fresh_SA_30k", "sa_edges": sa["edges"], "mis_status": mst,
            "a": sa["a"], "b": sa["b"], "phi": sa["phi"],
            "kick_mode": i, "seed": 14821 + i,
            "init_M": res["init_M"], "best_M": res["best_M"],
            "steps": res["steps"], "steps_per_sec": res["steps_per_sec"],
            "kicks": res["kicks"], "imp_23": res["imp_23"],
            "max_span": res["max_span"], "trajectory": res["trajectory"], "anatomy": anat,
        }
        push_runs.append(rec)
        print(
            f"  [35s] {lbl:24s}: edges={sa['edges']} mis={res['init_M']:4d} -> {res['best_M']:4d} "
            f"({res['steps']:,} steps, {res['steps_per_sec']:.0f}/s, span={res['max_span']}, "
            f"V6={anat['V_6']:.5f}, wt/d={anat['wt_over_d']:.4f})"
        )
        if len(pts_w) > len(overall_best_pts):
            overall_best_pts = pts_w
            overall_best_label = lbl

    print(f"\n=== Part 2C: 20 Anisotropic 3D/4D Tubular Slab-Cavity HiGHS MILPs on {overall_best_label} (M={len(overall_best_pts)}) ===")
    cav_pts, cav_stats = m146_t2.run_anisotropic_slab_cavities(overall_best_pts, n_cavities=20, time_limit=2.0, seed=148)
    m146_t2.verify_independent_set(cav_pts, 6)
    final_anat = m146_t2.anatomy_summary(f"{overall_best_label}_after_slabs", cav_pts)
    print(f"  Slab cavities: {cav_stats} -> final M={len(cav_pts)} (rate={len(cav_pts)**(1/6):.6f})")

    overall_best_M = len(cav_pts)
    saved_witness = None
    if overall_best_M > 1120:
        wpath = CAMP_DIR / "data" / f"d6_M{overall_best_M}_witness.json"
        wpath.write_text(json.dumps({"M": overall_best_M, "label": overall_best_label, "pts": [list(p) for p in cav_pts]}) + "\n")
        saved_witness = str(wpath.relative_to(REPO_ROOT))
        print(f"  [NEW >1120!] Saved witness -> {saved_witness}")

    for fp in scratch.glob("m148_*.txt"):
        fp.unlink()

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "part_2a_h49_burst_releases": burst_runs,
        "part_2b_7x192_push": push_runs,
        "part_2c_slab_cavities": {
            "base_label": overall_best_label,
            "base_M": len(overall_best_pts),
            "stats": cav_stats,
            "final_M": overall_best_M,
            "final_rate": round(overall_best_M ** (1.0 / 6.0), 6),
            "anatomy_final": final_anat,
        },
        "overall_best_label": overall_best_label,
        "overall_best_M": overall_best_M,
        "overall_best_rate": round(overall_best_M ** (1.0 / 6.0), 6),
        "beat_1095": overall_best_M > 1095,
        "beat_1120": overall_best_M > 1120,
        "beat_ocean_1198": overall_best_M >= 1198,
        "saved_witness": saved_witness,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 2 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
