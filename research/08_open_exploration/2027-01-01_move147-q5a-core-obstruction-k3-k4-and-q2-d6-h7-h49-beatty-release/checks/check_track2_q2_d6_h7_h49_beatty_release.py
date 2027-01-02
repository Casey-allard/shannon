r"""
Move 147 Track 2 — Q2 d = 6 Release of Stage 25 H_49 (1,078) + 7xN_2 / 49xN_3
Abelian Beatty Fast-BLS Beyond 1,083 Toward 1,120.

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binary compiled transiently into repo/scratch/ and deleted before commit.
  - Independently verifies 0 pairwise conflicts on EVERY witness.
  - Saves witness JSON ONLY if overall_best_M > 1,120.
"""
from __future__ import annotations

import json
import math
import random
import subprocess
import sys
import time
from itertools import product
from pathlib import Path

import highspy
import numpy as np
from scipy.sparse import coo_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track2_results.json"
C_SRC = Path(__file__).resolve().parent / "d6_h7_h49_fast_bls.c"
C_BIN = REPO_ROOT / "scratch" / "d6_h7_h49_bls"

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

M146_7X191 = {
    "N1": 7,
    "N2": 191,
    "a": [6, 3, 6, 4, 4, 3],
    "b": [0, 114, 68, 92, 153, 132],
    "phi": [0.571429, 0.571429, 0.428571, 0.071429, 0.571429, 0.071429],
}

N2_SWEEP = [185, 187, 188, 189, 190, 191, 192, 193, 194, 195, 197, 199]


def compile_c() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def run_c_beatty2d_sa(N1: int, N2: int, iters: int, seed: int) -> dict:
    res = subprocess.run(
        [str(C_BIN), "beatty2d_sa", "6", str(N1), str(N2), str(iters), str(seed)],
        capture_output=True, text=True, timeout=60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def run_c_fast_bls(init_arg: str, out_path: Path, time_limit: float, seed: int, kick_mode: int = 0) -> dict:
    res = subprocess.run(
        [str(C_BIN), "fast_bls", "6", init_arg, str(out_path), f"{time_limit:.2f}", str(seed), str(kick_mode)],
        capture_output=True, text=True, timeout=time_limit + 60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def build_h49_subgroup(g1: tuple[int, ...], g2: tuple[int, ...]) -> list[tuple[int, ...]]:
    pts = []
    for a in range(7):
        for b in range(7):
            pts.append(tuple((a * g1[j] + b * g2[j]) % 7 for j in range(6)))
    assert len(set(pts)) == 49, f"Not 49 distinct points for {g1}, {g2}"
    # Verify 0 internal edges in C_7^6
    for i in range(1, 49):
        if all(pts[i][j] in (0, 1, 6) for j in range(6)):
            raise AssertionError(f"Internal edge in H_49: {pts[i]}")
    return pts


def find_zero_collision_h49_pairs(n_pairs: int = 2, seed: int = 147) -> list[tuple[tuple[int, ...], tuple[int, ...], list[tuple[int, ...]]]]:
    rng = random.Random(seed)
    # Seed with known good candidate first, then search
    presets = [((1, 2, 3, 1, 2, 3), (1, 4, 2, 5, 3, 6))]
    out = []
    seen = set()
    for g1, g2 in presets:
        try:
            pts = build_h49_subgroup(g1, g2)
            out.append((g1, g2, pts))
            seen.add(frozenset(pts))
        except AssertionError:
            pass
    tries = 0
    while len(out) < n_pairs and tries < 20000:
        tries += 1
        g1 = tuple(rng.randrange(7) for _ in range(6))
        g2 = tuple(rng.randrange(7) for _ in range(6))
        if not any(g1) or not any(g2):
            continue
        try:
            pts = build_h49_subgroup(g1, g2)
            fs = frozenset(pts)
            if fs not in seen:
                seen.add(fs)
                out.append((g1, g2, pts))
        except AssertionError:
            continue
    assert len(out) >= n_pairs, f"Only found {len(out)} zero-collision H_49 subgroups"
    return out


def build_h49_beatty_seed(h49: list[tuple[int, ...]], n3: int, seed: int) -> tuple[list[tuple[int, ...]], list[int], int]:
    r"""Pair an H_49 subgroup with an N_3-step 1D Beatty coset trajectory minimizing edges."""
    rng = random.Random(seed)
    best_w = None
    best_edges = 10**9
    best_pts: list[tuple[int, ...]] = []
    h49_arr = np.array(h49, dtype=np.int16)
    for _ in range(60):
        w = [rng.randrange(1, n3) for _ in range(6)]
        # Generate N_3 coset representatives
        reps = []
        for t in range(n3):
            reps.append([((7 * ((t * w[j]) % n3)) // n3) for j in range(6)])
        r_arr = np.array(reps, dtype=np.int16)
        # Union of cosets (49 * n3 points)
        all_arr = (h49_arr[:, None, :] + r_arr[None, :, :]) % 7
        all_arr = all_arr.reshape(-1, 6)
        # Deduplicate
        p7 = np.array([16807, 2401, 343, 49, 7, 1], dtype=np.int32)
        flat = all_arr @ p7
        _, uidx = np.unique(flat, return_index=True)
        uniq = all_arr[uidx]
        if len(uniq) < 1200:
            continue
        # Fast edge count using chunked broadcast
        edges = 0
        m = len(uniq)
        for i in range(0, m, 250):
            ei = min(m, i + 250)
            diffs = (uniq[i:ei, None, :] - uniq[None, :, :]) % 7
            adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
            edges += int(np.sum(adj)) - (ei - i)
            if edges // 2 >= best_edges:
                break
        edges //= 2
        if edges < best_edges:
            best_edges = edges
            best_w = w
            best_pts = [tuple(int(v) for v in row) for row in uniq]
    assert best_w is not None
    return best_pts, best_w, best_edges


def main() -> None:
    t0 = time.time()
    compile_c()
    scratch = REPO_ROOT / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    out_tmp = scratch / "m147_out_tmp.txt"

    print("=== Part 2A: 7 x N_2 H_7-Orbit Beatty Sweep & 49 x N_3 H_49-Orbit Beatty Seeds ===")
    n2_candidates = []
    for idx_n, n2 in enumerate(N2_SWEEP):
        best_sa = None
        for s_i in range(2):
            sa = run_c_beatty2d_sa(7, n2, 20000, 147100 + idx_n * 10 + s_i)
            if best_sa is None or sa["edges"] < best_sa["edges"]:
                best_sa = sa
        pts = m146_t2.eval_beatty2d_points(7, n2, best_sa["a"], best_sa["b"], best_sa["phi"])
        mis, mst = m146_t2.solve_sparse_mis_highs(pts, 6, time_limit=4.0)
        m146_t2.verify_independent_set(mis, 6)
        rec = {
            "label": f"2D_7x{n2}_SA",
            "family": "7xN2",
            "N1": 7, "N2": n2, "N": 7 * n2,
            "uniq": len(pts), "edges": best_sa["edges"], "proxy": best_sa["proxy"],
            "mis": len(mis), "mis_status": mst,
            "a": best_sa["a"], "b": best_sa["b"], "phi": best_sa["phi"],
            "screen_bls_M": None, "screen_sps": None, "screen_imp_23": None,
        }
        n2_candidates.append((rec, mis))
        print(f"  [7xN2] 7x{n2:3d} (N={7*n2}): uniq={len(pts)} edges={best_sa['edges']} mis={len(mis)} ({mst})")

    # Screen top 6 7xN2 pairs (by MIS, tie-broken by fewer edges)
    n2_candidates.sort(key=lambda x: (-x[0]["mis"], x[0]["edges"]))
    for rec, mis in n2_candidates[:6]:
        ip = scratch / f"m147_init_{rec['label']}.txt"
        m146_t2.write_init_file(ip, mis)
        scr = run_c_fast_bls(str(ip), out_tmp, 4.0, 147200 + rec["N2"], kick_mode=0)
        m146_t2.verify_independent_set(m146_t2.read_witness_file(out_tmp, 6), 6)
        rec["screen_bls_M"] = scr["best_M"]
        rec["screen_sps"] = scr["steps_per_sec"]
        rec["screen_imp_23"] = scr["imp_23"]
        print(f"  [4s]   {rec['label']:14s}: mis={rec['mis']} -> 4s fast_bls={scr['best_M']} ({scr['steps_per_sec']:.0f}/s)")

    # 4 unpolarized H_49 (49 x N_3, N_3 in {27, 28}) Beatty seeds
    h49_pairs = find_zero_collision_h49_pairs(n_pairs=2, seed=147)
    h49_candidates = []
    for hi, (g1, g2, h49_pts) in enumerate(h49_pairs):
        for n3 in (27, 28):
            pts, w, edges = build_h49_beatty_seed(h49_pts, n3, seed=147300 + hi * 10 + n3)
            mis, mst = m146_t2.solve_sparse_mis_highs(pts, 6, time_limit=4.0)
            m146_t2.verify_independent_set(mis, 6)
            lbl = f"H49_{hi}_x{n3}"
            ip = scratch / f"m147_init_{lbl}.txt"
            m146_t2.write_init_file(ip, mis)
            scr = run_c_fast_bls(str(ip), out_tmp, 4.0, 147400 + hi * 10 + n3, kick_mode=0)
            m146_t2.verify_independent_set(m146_t2.read_witness_file(out_tmp, 6), 6)
            rec = {
                "label": lbl, "family": "49xN3", "g1": list(g1), "g2": list(g2), "N3": n3, "w": w,
                "uniq": len(pts), "edges": edges, "mis": len(mis), "mis_status": mst,
                "screen_bls_M": scr["best_M"], "screen_sps": scr["steps_per_sec"], "screen_imp_23": scr["imp_23"],
            }
            h49_candidates.append((rec, mis))
            print(f"  [H49]  {lbl:12s} (N={49*n3}): uniq={len(pts)} edges={edges} mis={len(mis)} ({mst}) -> 4s fast_bls={scr['best_M']}")

    # Prepare Stage 25 H_49 1,078 witness & exact Move 146 7x191 witness
    print("\n=== Part 2B: H_49 1,078 Release + 5 Deep 45s Fast-BLS Trajectories ===")
    h49_data = json.loads(H49_WITNESS_PATH.read_text())
    h49_1078_pts = [tuple(int(v) for v in p) for p in h49_data["vertices"]]
    assert len(h49_1078_pts) == 1078
    m146_t2.verify_independent_set(h49_1078_pts, 6)
    h49_init_anat = m146_t2.anatomy_summary("d6_ladder_best_init", h49_1078_pts)
    print(f"  [INIT] d6_ladder_best.json: M={h49_init_anat['M']} span={h49_init_anat['max_span']} V6={h49_init_anat['V_6']:.5f} R2={h49_init_anat['R2_mult_Ic']:.5f} wt/d={h49_init_anat['wt_over_d']:.4f}")
    ip_h49 = scratch / "m147_init_H49_1078.txt"
    m146_t2.write_init_file(ip_h49, h49_1078_pts)

    pts_m146 = m146_t2.eval_beatty2d_points(M146_7X191["N1"], M146_7X191["N2"], M146_7X191["a"], M146_7X191["b"], M146_7X191["phi"])
    mis_m146, _ = m146_t2.solve_sparse_mis_highs(pts_m146, 6, time_limit=4.0)
    m146_t2.verify_independent_set(mis_m146, 6)
    ip_m146 = scratch / "m147_init_M146_7x191.txt"
    m146_t2.write_init_file(ip_m146, mis_m146)

    # Pick top #1 new 7xN2 and top #2 new (7xN2 or 49xN3) from Part 2A screens
    n2_screened = sorted([r for r, _ in n2_candidates if r["screen_bls_M"] is not None], key=lambda r: (-r["screen_bls_M"], -r["mis"]))
    top1_n2 = n2_screened[0]
    pool_2nd = sorted(
        [r for r in n2_screened[1:]] + [r for r, _ in h49_candidates],
        key=lambda r: (-r["screen_bls_M"], -r["mis"]),
    )
    top2_any = pool_2nd[0]

    deep_specs = [
        ("H49_ladder_1078_std", str(ip_h49), 0, 14701),
        ("H49_ladder_1078_largekick", str(ip_h49), 1, 14702),
        ("2D_7x191_M146_deep", str(ip_m146), 2, 14703),
        (top1_n2["label"], str(scratch / f"m147_init_{top1_n2['label']}.txt"), 0, 14704),
        (top2_any["label"], str(scratch / f"m147_init_{top2_any['label']}.txt"), 2, 14705),
    ]

    deep_runs = []
    overall_best_pts: list[tuple[int, ...]] = []
    overall_best_label = ""
    for lbl, iarg, km, sd in deep_specs:
        op = scratch / f"m147_deep_{lbl}.txt"
        res = run_c_fast_bls(iarg, op, 45.0, sd, kick_mode=km)
        pts_w = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts_w, 6)
        anat = m146_t2.anatomy_summary(lbl, pts_w)
        rec = {
            "label": lbl, "kick_mode": km, "seed": sd,
            "init_M": res["init_M"], "best_M": res["best_M"],
            "steps": res["steps"], "elapsed": res["elapsed"],
            "steps_per_sec": res["steps_per_sec"], "imp_23": res["imp_23"],
            "kicks": res["kicks"], "max_span": res["max_span"],
            "trajectory": res["trajectory"], "anatomy": anat,
        }
        deep_runs.append(rec)
        print(
            f"  [45s] {lbl:26s} (km={km}): {res['init_M']:4d} -> {res['best_M']:4d} "
            f"({res['steps']:,} steps, {res['steps_per_sec']:.0f}/s, span={res['max_span']}, "
            f"V6={anat['V_6']:.5f}, R2={anat['R2_mult_Ic']:.5f}, wt/d={anat['wt_over_d']:.4f})"
        )
        if len(pts_w) > len(overall_best_pts):
            overall_best_pts = pts_w
            overall_best_label = lbl

    print(f"\n=== Part 2C: 15 Anisotropic 3D/4D Tubular Slab-Cavity HiGHS MILPs on {overall_best_label} (M={len(overall_best_pts)}) ===")
    cav_pts, cav_stats = m146_t2.run_anisotropic_slab_cavities(overall_best_pts, n_cavities=15, time_limit=2.0, seed=147)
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

    for fp in scratch.glob("m147_*.txt"):
        fp.unlink()

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "h49_ladder_init_anatomy": h49_init_anat,
        "part_2a_7xN2_sweep": [r for r, _ in n2_candidates],
        "part_2a_49xN3_seeds": [r for r, _ in h49_candidates],
        "part_2b_deep_45s_runs": deep_runs,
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
        "beat_1083": overall_best_M > 1083,
        "beat_1120": overall_best_M > 1120,
        "beat_ocean_1198": overall_best_M >= 1198,
        "saved_witness": saved_witness,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 2 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
