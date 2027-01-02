r"""
Move 150 Track 2 — Q2:
  - Controlled d=4 calibration of d6_psi_bls.c (3 x 3 runs x 3.0s, pg in {-1, 0, +1}).
  - Part 2A: 16 x 25s multi-seed coprime fast-BLS sweep (d6_v2_bls):
             * 8 x 25s on M147_7x192 (2 seeds each of km=1/rm=0, km=3/rm=1, km=4/rm=1, km=5/rm=1)
             * 4 x 25s on M146_7x191 (2 seeds each of km=3/rm=1, km=4/rm=1)
             * 4 new coprime pairs near 1,334: (7,190), (7,193), (11,121), (17,79)
  - Part 2B: Controlled d=6 signed phi_1^{tensor 6} E_I-guided A/B test (5 x 45s):
             * 3 x 45s on M147_7x192 (pg = -1, 0, +1; km=4, rm=1, K=4)
             * 1 x 45s pg=-1 on M146_7x191 (km=3, rm=1, K=4)
             * 1 x 45s pg=-1 warm-started from Part 2A best (km=5, rm=1, K=4)
  - Part 2C: 25 anisotropic 3D/4D tubular slab-cavity HiGHS MILPs on overall best.

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binaries compiled transiently into scratch/ and deleted before commit.
  - Saves witness JSON ONLY if overall_best_M > 1,120.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track2_results.json"

M149_C_SRC = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move149-q5a-chib-cores-wrap-lp-and-q2-d6-tabu-largekick-h49-dislocate"
    / "checks"
    / "d6_v2_bls.c"
)
PSI_C_SRC = Path(__file__).resolve().parent / "d6_psi_bls.c"
V2_BIN = REPO_ROOT / "scratch" / "d6_v2_bls"
PSI_BIN = REPO_ROOT / "scratch" / "d6_psi_bls"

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
    "N1": 7, "N2": 192,
    "a": [6, 3, 4, 1, 4, 2],
    "b": [0, 148, 187, 51, 182, 167],
    "phi": [0.285714, 0.0, 0.357143, 0.571429, 0.0, 0.0],
}
M146_7X191 = {
    "N1": 7, "N2": 191,
    "a": [6, 3, 6, 4, 4, 3],
    "b": [0, 114, 68, 92, 153, 132],
    "phi": [0.571429, 0.571429, 0.428571, 0.071429, 0.571429, 0.071429],
}


def compile_bin(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    res = subprocess.run(
        ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(src), "-lm", "-o", str(dst)],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed for {src.name}:\n{res.stderr}")


def run_v2(init_arg: str, out_path: Path, tl: float, seed: int, km: int, rm: int) -> dict:
    res = subprocess.run(
        [str(V2_BIN), "fast_bls", "6", init_arg, str(out_path), f"{tl:.2f}", str(seed), str(km), "0", str(rm)],
        capture_output=True, text=True, timeout=tl + 60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def run_sa(N1: int, N2: int, iters: int, seed: int) -> dict:
    res = subprocess.run(
        [str(V2_BIN), "beatty2d_sa", "6", str(N1), str(N2), str(iters), str(seed)],
        capture_output=True, text=True, timeout=90.0, check=True,
    )
    return json.loads(res.stdout.strip())


def run_psi(d: int, init_arg: str, out_path: Path, tl: float, seed: int, km: int, rm: int, pg: int, K: int) -> dict:
    res = subprocess.run(
        [str(PSI_BIN), "psi_bls", str(d), init_arg, str(out_path), f"{tl:.2f}", str(seed), str(km), str(rm), str(pg), str(K)],
        capture_output=True, text=True, timeout=tl + 60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def main() -> None:
    t0 = time.time()
    compile_bin(M149_C_SRC, V2_BIN)
    compile_bin(PSI_C_SRC, PSI_BIN)
    scratch = REPO_ROOT / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)

    print("=== Calibration: d=4 Controlled psi_guide (-1, 0, +1) x 3 seeds x 3.0s ===", flush=True)
    cal_runs = []
    cal_by_pg: dict[int, list[dict]] = {-1: [], 0: [], 1: []}
    for pg in (-1, 0, 1):
        for s in range(3):
            op = scratch / f"m150_d4_pg{pg}_s{s}.txt"
            rec = run_psi(4, "RANDOM", op, 3.0, 15000 + 10 * (pg + 2) + s, 3, 1, pg, 4)
            pts = m146_t2.read_witness_file(op, 4)
            m146_t2.verify_independent_set(pts, 4)
            cal_runs.append(rec)
            cal_by_pg[pg].append(rec)
        ms = [r["best_M"] for r in cal_by_pg[pg]]
        eis = [round(r["best_E_I"], 4) for r in cal_by_pg[pg]]
        sps = [int(r["steps_per_sec"]) for r in cal_by_pg[pg]]
        print(f"  pg={pg:+d}: best_M={ms} (mean={sum(ms)/3:.2f}) | E_I={eis} | sps={sps}", flush=True)
    max_cal_m = max(r["best_M"] for r in cal_runs)
    assert max_cal_m >= 106, f"d=4 calibration failed: max_M={max_cal_m} < 106"

    print("\n=== Part 2A: 16 x 25s Multi-Seed Coprime Fast-BLS Sweep ===", flush=True)
    pts_192 = m146_t2.eval_beatty2d_points(M147_7X192["N1"], M147_7X192["N2"], M147_7X192["a"], M147_7X192["b"], M147_7X192["phi"])
    mis_192, _ = m146_t2.solve_sparse_mis_highs(pts_192, 6, time_limit=4.0)
    m146_t2.verify_independent_set(mis_192, 6)
    ip_192 = scratch / "m150_7x192.txt"
    m146_t2.write_init_file(ip_192, mis_192)

    pts_191 = m146_t2.eval_beatty2d_points(M146_7X191["N1"], M146_7X191["N2"], M146_7X191["a"], M146_7X191["b"], M146_7X191["phi"])
    mis_191, _ = m146_t2.solve_sparse_mis_highs(pts_191, 6, time_limit=4.0)
    m146_t2.verify_independent_set(mis_191, 6)
    ip_191 = scratch / "m150_7x191.txt"
    m146_t2.write_init_file(ip_191, mis_191)

    sweep_runs = []
    best_2a_pts: list[tuple[int, ...]] = []
    best_2a_lbl = ""

    fixed_specs = []
    for km, rm in ((1, 0), (3, 1), (4, 1), (5, 1)):
        for s in range(2):
            fixed_specs.append((f"7x192_km{km}_rm{rm}_s{s}", str(ip_192), km, rm, 150100 + 10 * km + s))
    for km, rm in ((3, 1), (4, 1)):
        for s in range(2):
            fixed_specs.append((f"7x191_km{km}_rm{rm}_s{s}", str(ip_191), km, rm, 150200 + 10 * km + s))

    for lbl, iarg, km, rm, sd in fixed_specs:
        op = scratch / f"m150_out_{lbl}.txt"
        rec = run_v2(iarg, op, 25.0, sd, km, rm)
        pts = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts, 6)
        anat = m146_t2.anatomy_summary(lbl, pts)
        entry = {
            "label": lbl, "kick_mode": km, "refill_mode": rm, "seed": sd,
            "init_M": rec["init_M"], "best_M": rec["best_M"], "steps": rec["steps"],
            "steps_per_sec": rec["steps_per_sec"], "kicks": rec["kicks"],
            "max_span": rec["max_span"], "anatomy": anat,
        }
        sweep_runs.append(entry)
        print(
            f"  [25s] {lbl:20s}: {rec['init_M']:4d} -> {rec['best_M']:4d} "
            f"({rec['steps_per_sec']:6.0f}/s, span={rec['max_span']:2d}, V6={anat['V_6']:.5f}, E_I={anat['E_I']:.4f})",
            flush=True,
        )
        if len(pts) > len(best_2a_pts):
            best_2a_pts = pts
            best_2a_lbl = lbl

    # 4 new coprime pairs near 1,334
    for idx, (n1, n2) in enumerate([(7, 190), (7, 193), (11, 121), (17, 79)]):
        sa = run_sa(n1, n2, 30000, 150300 + idx)
        pts_sa = m146_t2.eval_beatty2d_points(n1, n2, sa["a"], sa["b"], sa["phi"])
        mis_sa, mst = m146_t2.solve_sparse_mis_highs(pts_sa, 6, time_limit=4.0)
        m146_t2.verify_independent_set(mis_sa, 6)
        lbl = f"new_{n1}x{n2}_km3_rm1"
        ip_sa = scratch / f"m150_init_{lbl}.txt"
        m146_t2.write_init_file(ip_sa, mis_sa)
        op = scratch / f"m150_out_{lbl}.txt"
        rec = run_v2(str(ip_sa), op, 25.0, 150310 + idx, 3, 1)
        pts = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts, 6)
        anat = m146_t2.anatomy_summary(lbl, pts)
        entry = {
            "label": lbl, "N1": n1, "N2": n2, "sa_edges": sa["edges"], "mis_status": mst,
            "a": sa["a"], "b": sa["b"], "phi": sa["phi"],
            "init_M": rec["init_M"], "best_M": rec["best_M"], "steps": rec["steps"],
            "steps_per_sec": rec["steps_per_sec"], "kicks": rec["kicks"],
            "max_span": rec["max_span"], "anatomy": anat,
        }
        sweep_runs.append(entry)
        print(
            f"  [25s] {lbl:20s}: edges={sa['edges']:4d} mis={rec['init_M']:4d} -> {rec['best_M']:4d} "
            f"({rec['steps_per_sec']:6.0f}/s, span={rec['max_span']:2d}, V6={anat['V_6']:.5f})",
            flush=True,
        )
        if len(pts) > len(best_2a_pts):
            best_2a_pts = pts
            best_2a_lbl = lbl

    print(f"\n=== Part 2B: Controlled d=6 Signed phi_1^6 E_I-Guided A/B Test (5 x 45s) ===", flush=True)
    ip_2a_best = scratch / "m150_2a_best.txt"
    m146_t2.write_init_file(ip_2a_best, best_2a_pts)
    psi_specs = [
        ("7x192_psi_pg-1_K4", str(ip_192), 4, 1, -1, 4, 150400),
        ("7x192_psi_pg0_K4",  str(ip_192), 4, 1,  0, 4, 150400),
        ("7x192_psi_pg+1_K4", str(ip_192), 4, 1,  1, 4, 150400),
        ("7x191_psi_pg-1_K4", str(ip_191), 3, 1, -1, 4, 150410),
        (f"warm_psi_pg-1_from_{best_2a_lbl}", str(ip_2a_best), 5, 1, -1, 4, 150420),
    ]
    psi_runs = []
    overall_pts = list(best_2a_pts)
    overall_lbl = best_2a_lbl
    for lbl, iarg, km, rm, pg, K, sd in psi_specs:
        op = scratch / f"m150_out_{lbl}.txt"
        rec = run_psi(6, iarg, op, 45.0, sd, km, rm, pg, K)
        pts = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts, 6)
        anat = m146_t2.anatomy_summary(lbl, pts)
        entry = {
            "label": lbl, "psi_guide": pg, "sample_k": K, "kick_mode": km, "refill_mode": rm, "seed": sd,
            "init_M": rec["init_M"], "best_M": rec["best_M"], "best_E_I_c": rec["best_E_I"],
            "steps": rec["steps"], "steps_per_sec": rec["steps_per_sec"],
            "kicks": rec["kicks"], "max_span": rec["max_span"], "trajectory": rec["trajectory"], "anatomy": anat,
        }
        psi_runs.append(entry)
        print(
            f"  [45s] {lbl:32s}: {rec['init_M']:4d} -> {rec['best_M']:4d} "
            f"({rec['steps_per_sec']:6.0f}/s, span={rec['max_span']:2d}, V6={anat['V_6']:.5f}, "
            f"E_I={anat['E_I']:.4f}, R2={anat['R2_mult_Ic']:.5f}, wt/d={anat['wt_over_d']:.4f})",
            flush=True,
        )
        if len(pts) > len(overall_pts):
            overall_pts = pts
            overall_lbl = lbl

    print(f"\n=== Part 2C: 25 Anisotropic 3D/4D Slab-Cavity HiGHS MILPs on {overall_lbl} (M={len(overall_pts)}) ===", flush=True)
    cav_pts, cav_stats = m146_t2.run_anisotropic_slab_cavities(overall_pts, n_cavities=25, time_limit=2.0, seed=150)
    m146_t2.verify_independent_set(cav_pts, 6)
    final_anat = m146_t2.anatomy_summary(f"{overall_lbl}_after_slabs", cav_pts)
    print(f"  Slab cavities: {cav_stats} -> final M={len(cav_pts)} (rate={len(cav_pts)**(1/6):.6f})", flush=True)

    overall_best_M = len(cav_pts)
    saved_witness = None
    if overall_best_M > 1120:
        wpath = CAMP_DIR / "data" / f"d6_M{overall_best_M}_witness.json"
        wpath.write_text(json.dumps({"M": overall_best_M, "label": overall_lbl, "pts": [list(p) for p in cav_pts]}) + "\n")
        saved_witness = str(wpath.relative_to(REPO_ROOT))
        print(f"  [NEW >1120!] Saved witness -> {saved_witness}", flush=True)

    for fp in scratch.glob("m150_*.txt"):
        fp.unlink()

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "d4_psi_calibration": cal_runs,
        "part_2a_multiseed_sweep": sweep_runs,
        "part_2a_best_label": best_2a_lbl,
        "part_2a_best_M": len(best_2a_pts),
        "part_2b_psi_ab_test": psi_runs,
        "part_2c_slab_cavities": {
            "base_label": overall_lbl,
            "base_M": len(overall_pts),
            "stats": cav_stats,
            "final_M": overall_best_M,
            "final_rate": round(overall_best_M ** (1.0 / 6.0), 6),
            "anatomy_final": final_anat,
        },
        "overall_best_label": overall_lbl,
        "overall_best_M": overall_best_M,
        "overall_best_rate": round(overall_best_M ** (1.0 / 6.0), 6),
        "beat_1101": overall_best_M > 1101,
        "beat_1120": overall_best_M > 1120,
        "beat_ocean_1198": overall_best_M >= 1198,
        "saved_witness": saved_witness,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 2 in {dt:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
