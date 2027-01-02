r"""
Move 149 Track 2 — Q2:
  - d=4 calibration check (must reach >= 105 in 2.0s, 0 conflicts).
  - Part 2A-i: Exact HiGHS m=2-cluster ball-cavity MILPs on Stage 25 H_49 (1,078)
               (10 cavities, k_rem in {20, 28, 36, 44}, BOTH unconstrained and
               dislocation cut sum_{u in removed} x_u <= k_rem - 2).
  - Part 2A-ii: 4 x 45s C99 non-greedy dislocation bursts + fast_bls on H_49
                (burst_k in {16, 32, 48} + best HiGHS-dislocated patch).
  - Part 2B: Deep largekick + tabu two-pass refill + simultaneous 2x kicks on
             M147_7x192 (4 x 90s) and M146_7x191 (2 x 60s), plus 1 x 60s warm
             polish from the best witness.
  - Part 2C: 25 anisotropic 3D/4D tubular slab-cavity HiGHS MILPs on overall best.

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binary compiled transiently into repo/scratch/ and deleted before commit.
  - Saves witness JSON ONLY if overall_best_M > 1,120.
"""
from __future__ import annotations

import json
import random
import subprocess
import sys
import time
from pathlib import Path

import highspy
import numpy as np
from scipy.sparse import coo_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track2_results.json"
C_SRC = Path(__file__).resolve().parent / "d6_v2_bls.c"
C_BIN = REPO_ROOT / "scratch" / "d6_v2_bls"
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

M146_7X191 = {
    "N1": 7,
    "N2": 191,
    "a": [6, 3, 6, 4, 4, 3],
    "b": [0, 114, 68, 92, 153, 132],
    "phi": [0.571429, 0.571429, 0.428571, 0.071429, 0.571429, 0.071429],
}

P7 = (16807, 2401, 343, 49, 7, 1)


def compile_c() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    res = subprocess.run(
        ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def run_c_v2_bls(
    d: int, init_arg: str, out_path: Path, tl: float, seed: int, km: int, bk: int, rm: int
) -> dict:
    res = subprocess.run(
        [str(C_BIN), "fast_bls", str(d), init_arg, str(out_path), f"{tl:.2f}", str(seed), str(km), str(bk), str(rm)],
        capture_output=True, text=True, timeout=tl + 60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def pt_to_idx(pt: tuple[int, ...]) -> int:
    return sum(pt[i] * P7[i] for i in range(6))


def idx_to_pt(idx: int) -> tuple[int, ...]:
    out = [0] * 6
    for i in range(5, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def is_adj_6(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    for j in range(6):
        df = (a[j] - b[j]) % 7
        if df in (2, 3, 4, 5):
            return False
    return a != b


def l1_6(a: tuple[int, ...], b: tuple[int, ...]) -> int:
    return sum(min((a[j] - b[j]) % 7, (b[j] - a[j]) % 7) for j in range(6))


def compute_mult_and_nt(pts: list[tuple[int, ...]]) -> tuple[np.ndarray, int]:
    """Compute exact blocking multiplicity mult[v] over all 117,649 vertices + nt (m==1 count)."""
    N = 117649
    mult = np.zeros(N, dtype=np.int16)
    in_set = np.zeros(N, dtype=bool)
    offs = np.array(
        np.unravel_index(np.arange(729), (3, 3, 3, 3, 3, 3)), dtype=np.int16
    ).T - 1
    offs = offs[np.any(offs != 0, axis=1)]
    p7a = np.array(P7, dtype=np.int32)
    for p in pts:
        in_set[pt_to_idx(p)] = True
        nb = ((np.array(p, dtype=np.int16)[None, :] + offs) % 7) @ p7a
        mult[nb] += 1
    nt = int(np.sum((~in_set) & (mult == 1)))
    return mult, nt


def solve_cavity_mis(
    free_pts: list[tuple[int, ...]],
    removed_orig: list[tuple[int, ...]],
    disloc_cut: int | None,
    time_limit: float = 3.0,
) -> tuple[list[tuple[int, ...]], str]:
    """Exact HiGHS MIS MILP on free_pts with optional cut sum_{u in removed_orig} x_u <= k_rem - disloc_cut."""
    n = len(free_pts)
    if n == 0:
        return [], "kOptimal"
    rr, cc = [], []
    # Build pairwise conflict edges (sparse)
    for i in range(n):
        pi = free_pts[i]
        for j in range(i + 1, n):
            if is_adj_6(pi, free_pts[j]):
                rr.append(i)
                cc.append(j)
    n_edges = len(rr)
    row_r, row_c, row_v = [], [], []
    for ei in range(n_edges):
        row_r.extend([ei, ei])
        row_c.extend([rr[ei], cc[ei]])
        row_v.extend([1.0, 1.0])
    rhs = [1.0] * n_edges
    n_rows = n_edges
    if disloc_cut is not None:
        rem_set = set(removed_orig)
        rem_idx = [i for i, p in enumerate(free_pts) if p in rem_set]
        for idx in rem_idx:
            row_r.append(n_rows)
            row_c.append(idx)
            row_v.append(1.0)
        rhs.append(float(len(removed_orig) - disloc_cut))
        n_rows += 1

    A = coo_matrix((row_v, (row_r, row_c)), shape=(n_rows, n)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_abs_gap", 0.99)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.ones(n, dtype=np.int32))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -np.ones(n))
    if n_rows > 0:
        h.addRows(
            n_rows,
            np.full(n_rows, -highspy.kHighsInf),
            np.array(rhs, dtype=np.float64),
            A.nnz,
            A.indptr[:-1].astype(np.int32),
            A.indices.astype(np.int32),
            A.data,
        )
    h.run()
    st = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    sol = np.array(h.getSolution().col_value, dtype=np.float64) if h.getInfo().primal_solution_status != 0 else None
    if sol is None:
        return list(removed_orig), st
    chosen = [free_pts[i] for i in range(n) if sol[i] > 0.5]
    return chosen, st


def run_part_2a_h49_dislocate(scratch: Path) -> tuple[dict, list[tuple[int, ...]], str]:
    print("=== Part 2A: H_49 (1,078) m=2-Cluster Cavity MILPs & Non-Greedy Dislocation Bursts ===")
    h49_pts = [tuple(int(v) for v in p) for p in json.loads(H49_WITNESS_PATH.read_text())["vertices"]]
    assert len(h49_pts) == 1078
    m146_t2.verify_independent_set(h49_pts, 6)

    mult0, nt0 = compute_mult_and_nt(h49_pts)
    m2_count = int(np.sum(mult0 == 2))
    assert nt0 == 0
    print(f"  H_49 baseline: M=1,078, nt={nt0}, m==2 count={m2_count}")

    # Score H_49 codewords by number of adjacent m==2 vertices
    offs = np.array(np.unravel_index(np.arange(729), (3, 3, 3, 3, 3, 3)), dtype=np.int16).T - 1
    offs = offs[np.any(offs != 0, axis=1)]
    p7a = np.array(P7, dtype=np.int32)
    m2_mask = (mult0 == 2)
    cw_m2_scores = []
    for i, p in enumerate(h49_pts):
        nb = ((np.array(p, dtype=np.int16)[None, :] + offs) % 7) @ p7a
        cw_m2_scores.append((int(np.sum(m2_mask[nb])), i, p))
    cw_m2_scores.sort(reverse=True)
    top_m2_score = cw_m2_scores[0][0]
    print(f"  Max adjacent m==2 vertices per codeword: {top_m2_score}")

    # 2A-i: 10 exact HiGHS m=2-cluster ball-cavity MILPs
    rng = random.Random(14910)
    k_schedule = [20, 20, 28, 28, 28, 36, 36, 36, 44, 44]
    cav_results = []
    best_disloc_pts = list(h49_pts)
    best_disloc_key = (-1, -1)  # (M, nt)
    best_overall_pts: list[tuple[int, ...]] = list(h49_pts)
    best_overall_label = "H49_init"

    for ci, k_rem in enumerate(k_schedule):
        # Pick distinct centers among top m==2 codewords (jittered)
        center = cw_m2_scores[(ci * 47) % len(cw_m2_scores)][2]
        ordered = sorted(h49_pts, key=lambda p: (l1_6(p, center), rng.random()))
        rem = ordered[:k_rem]
        rem_set = set(rem)
        keep = [p for p in h49_pts if p not in rem_set]
        # Compute free vertices after removing rem
        mk = mult0.copy()
        for p in rem:
            nb = ((np.array(p, dtype=np.int16)[None, :] + offs) % 7) @ p7a
            mk[nb] -= 1
        keep_idx = {pt_to_idx(p) for p in keep}
        free_idx = [int(v) for v in np.where(mk == 0)[0] if int(v) not in keep_idx]
        free_pts = [idx_to_pt(v) for v in free_idx]

        ch_u, st_u = solve_cavity_mis(free_pts, rem, disloc_cut=None, time_limit=3.0)
        full_u = keep + ch_u
        m146_t2.verify_independent_set(full_u, 6)

        ch_d, st_d = solve_cavity_mis(free_pts, rem, disloc_cut=2, time_limit=3.0)
        full_d = keep + ch_d
        m146_t2.verify_independent_set(full_d, 6)
        _, nt_d = compute_mult_and_nt(full_d)
        ham_d = len(set(full_d) ^ set(h49_pts))

        rec = {
            "cav_idx": ci, "k_rem": k_rem, "n_free": len(free_pts),
            "M_uncon": len(full_u), "status_uncon": st_u,
            "M_disloc": len(full_d), "status_disloc": st_d,
            "disloc_nt": nt_d, "disloc_hamming": ham_d,
        }
        cav_results.append(rec)
        print(
            f"  [cav {ci:2d}] k={k_rem:2d} free={len(free_pts):3d}: "
            f"uncon={len(full_u):4d}({st_u[:4]}) | disloc={len(full_d):4d}({st_d[:4]}, nt={nt_d:4d}, ham={ham_d:2d})"
        )
        if len(full_u) > len(best_overall_pts):
            best_overall_pts = full_u
            best_overall_label = f"H49_cav{ci}_uncon"
        if (len(full_d), nt_d) > best_disloc_key:
            best_disloc_key = (len(full_d), nt_d)
            best_disloc_pts = full_d

    # 2A-ii: 4 x 45s C99 non-greedy dislocation bursts + fast_bls
    ip_h49 = scratch / "m149_h49_1078.txt"
    m146_t2.write_init_file(ip_h49, h49_pts)
    ip_patch = scratch / "m149_h49_disloc_patch.txt"
    m146_t2.write_init_file(ip_patch, best_disloc_pts)

    specs = [
        ("H49_disloc_k16_km3_rm1", str(ip_h49), 3, 16, 1, 14901),
        ("H49_disloc_k32_km4_rm1", str(ip_h49), 4, 32, 1, 14902),
        ("H49_disloc_k48_km5_rm1", str(ip_h49), 5, 48, 1, 14903),
        ("H49_highs_patch_km3_rm1", str(ip_patch), 3, 0, 1, 14904),
    ]
    bls_runs = []
    for lbl, iarg, km, bk, rm, sd in specs:
        op = scratch / f"m149_out_{lbl}.txt"
        res = run_c_v2_bls(6, iarg, op, 45.0, sd, km, bk, rm)
        pts_w = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts_w, 6)
        anat = m146_t2.anatomy_summary(lbl, pts_w)
        rec = {
            "label": lbl, "kick_mode": km, "init_burst_k": bk, "refill_mode": rm, "seed": sd,
            "init_M": res["init_M"], "post_burst_M": res["post_burst_M"],
            "post_burst_nt": res["post_burst_nt"], "post_burst_hamming": res["post_burst_hamming"],
            "best_M": res["best_M"], "steps": res["steps"], "steps_per_sec": res["steps_per_sec"],
            "kicks": res["kicks"], "nt0_kicks": res["nt0_kicks"], "max_span": res["max_span"],
            "trajectory": res["trajectory"], "anatomy": anat,
        }
        bls_runs.append(rec)
        print(
            f"  [45s] {lbl:25s}: post=({res['post_burst_M']}, nt={res['post_burst_nt']}, ham={res['post_burst_hamming']}) "
            f"-> best={res['best_M']:4d} ({res['steps']:,} steps, {res['steps_per_sec']:.0f}/s, "
            f"nt0={res['nt0_kicks']}, span={res['max_span']}, V6={anat['V_6']:.5f})"
        )
        if len(pts_w) > len(best_overall_pts):
            best_overall_pts = pts_w
            best_overall_label = lbl

    return {
        "h49_m2_count": m2_count,
        "max_adj_m2_per_cw": top_m2_score,
        "cavity_milps": cav_results,
        "best_disloc_patch_M_nt": list(best_disloc_key),
        "bls_runs": bls_runs,
    }, best_overall_pts, best_overall_label


def main() -> None:
    t0 = time.time()
    compile_c()
    scratch = REPO_ROOT / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)

    # Mandatory d=4 calibration (2.0s, must reach >= 105, 0 conflicts)
    cal_out = scratch / "m149_d4_cal.txt"
    cal = run_c_v2_bls(4, "RANDOM", cal_out, 2.0, 14900, 3, 0, 1)
    cal_pts = m146_t2.read_witness_file(cal_out, 4)
    m146_t2.verify_independent_set(cal_pts, 4)
    print(f"[CALIB d=4] 2.0s km=3 rm=1: best_M={cal['best_M']} ({cal['steps']:,} steps, {cal['steps_per_sec']:.0f}/s)")
    assert cal["best_M"] >= 105, f"d=4 calibration failed: {cal['best_M']} < 105"

    p2a, best_pts, best_lbl = run_part_2a_h49_dislocate(scratch)

    print("\n=== Part 2B: Deep largekick + Tabu Refill + Simultaneous 2x Kicks (M147_7x192 & M146_7x191) ===")
    pts_192 = m146_t2.eval_beatty2d_points(M147_7X192["N1"], M147_7X192["N2"], M147_7X192["a"], M147_7X192["b"], M147_7X192["phi"])
    mis_192, st_192 = m146_t2.solve_sparse_mis_highs(pts_192, 6, time_limit=4.0)
    m146_t2.verify_independent_set(mis_192, 6)
    ip_192 = scratch / "m149_7x192_m147.txt"
    m146_t2.write_init_file(ip_192, mis_192)

    pts_191 = m146_t2.eval_beatty2d_points(M146_7X191["N1"], M146_7X191["N2"], M146_7X191["a"], M146_7X191["b"], M146_7X191["phi"])
    mis_191, st_191 = m146_t2.solve_sparse_mis_highs(pts_191, 6, time_limit=4.0)
    m146_t2.verify_independent_set(mis_191, 6)
    ip_191 = scratch / "m149_7x191_m146.txt"
    m146_t2.write_init_file(ip_191, mis_191)
    print(f"  Seeds: M147_7x192 mis={len(mis_192)} ({st_192}) | M146_7x191 mis={len(mis_191)} ({st_191})")

    specs_2b = [
        ("2D_7x192_M147_90s_km1_rm0", str(ip_192), 90.0, 14911, 1, 0, 0),
        ("2D_7x192_M147_90s_km3_rm1", str(ip_192), 90.0, 14912, 3, 0, 1),
        ("2D_7x192_M147_90s_km4_rm1", str(ip_192), 90.0, 14913, 4, 0, 1),
        ("2D_7x192_M147_90s_km5_rm1", str(ip_192), 90.0, 14914, 5, 0, 1),
        ("2D_7x191_M146_60s_km3_rm1", str(ip_191), 60.0, 14921, 3, 0, 1),
        ("2D_7x191_M146_60s_km4_rm1", str(ip_191), 60.0, 14922, 4, 0, 1),
    ]
    push_runs = []
    b2b_pts: list[tuple[int, ...]] = []
    b2b_lbl = ""

    for lbl, iarg, tl, sd, km, bk, rm in specs_2b:
        op = scratch / f"m149_out_{lbl}.txt"
        res = run_c_v2_bls(6, iarg, op, tl, sd, km, bk, rm)
        pts_w = m146_t2.read_witness_file(op, 6)
        m146_t2.verify_independent_set(pts_w, 6)
        anat = m146_t2.anatomy_summary(lbl, pts_w)
        rec = {
            "label": lbl, "time_limit": tl, "kick_mode": km, "refill_mode": rm, "seed": sd,
            "init_M": res["init_M"], "best_M": res["best_M"],
            "steps": res["steps"], "steps_per_sec": res["steps_per_sec"],
            "kicks": res["kicks"], "nt0_kicks": res["nt0_kicks"], "imp_23": res["imp_23"],
            "max_span": res["max_span"], "trajectory": res["trajectory"], "anatomy": anat,
        }
        push_runs.append(rec)
        print(
            f"  [{tl:4.0f}s] {lbl:27s}: {res['init_M']:4d} -> {res['best_M']:4d} "
            f"({res['steps']:,} steps, {res['steps_per_sec']:.0f}/s, kicks={res['kicks']}, "
            f"span={res['max_span']}, V6={anat['V_6']:.5f}, R2={anat['R2_mult_Ic']:.5f}, wt/d={anat['wt_over_d']:.4f})"
        )
        if len(pts_w) > len(b2b_pts):
            b2b_pts = pts_w
            b2b_lbl = lbl
        if len(pts_w) > len(best_pts):
            best_pts = pts_w
            best_lbl = lbl

    # 1 x 60s warm-restart polish from best of runs 1-6
    ip_warm = scratch / "m149_warm_polish.txt"
    m146_t2.write_init_file(ip_warm, b2b_pts)
    lbl_wp = f"warm_polish_60s_from_{b2b_lbl}"
    op_wp = scratch / "m149_out_warm_polish.txt"
    res_wp = run_c_v2_bls(6, str(ip_warm), op_wp, 60.0, 14999, 5, 0, 1)
    pts_wp = m146_t2.read_witness_file(op_wp, 6)
    m146_t2.verify_independent_set(pts_wp, 6)
    anat_wp = m146_t2.anatomy_summary(lbl_wp, pts_wp)
    push_runs.append({
        "label": lbl_wp, "time_limit": 60.0, "kick_mode": 5, "refill_mode": 1, "seed": 14999,
        "init_M": res_wp["init_M"], "best_M": res_wp["best_M"],
        "steps": res_wp["steps"], "steps_per_sec": res_wp["steps_per_sec"],
        "kicks": res_wp["kicks"], "nt0_kicks": res_wp["nt0_kicks"], "imp_23": res_wp["imp_23"],
        "max_span": res_wp["max_span"], "trajectory": res_wp["trajectory"], "anatomy": anat_wp,
    })
    print(
        f"  [  60s] {lbl_wp:27s}: {res_wp['init_M']:4d} -> {res_wp['best_M']:4d} "
        f"({res_wp['steps']:,} steps, {res_wp['steps_per_sec']:.0f}/s, span={res_wp['max_span']}, "
        f"V6={anat_wp['V_6']:.5f}, R2={anat_wp['R2_mult_Ic']:.5f}, wt/d={anat_wp['wt_over_d']:.4f})"
    )
    if len(pts_wp) > len(best_pts):
        best_pts = pts_wp
        best_lbl = lbl_wp

    print(f"\n=== Part 2C: 25 Anisotropic 3D/4D Tubular Slab-Cavity HiGHS MILPs on {best_lbl} (M={len(best_pts)}) ===")
    cav_pts, cav_stats = m146_t2.run_anisotropic_slab_cavities(best_pts, n_cavities=25, time_limit=2.0, seed=149)
    m146_t2.verify_independent_set(cav_pts, 6)
    final_anat = m146_t2.anatomy_summary(f"{best_lbl}_after_slabs", cav_pts)
    print(f"  Slab cavities: {cav_stats} -> final M={len(cav_pts)} (rate={len(cav_pts)**(1/6):.6f})")

    overall_best_M = len(cav_pts)
    saved_witness = None
    if overall_best_M > 1120:
        wpath = CAMP_DIR / "data" / f"d6_M{overall_best_M}_witness.json"
        wpath.write_text(
            json.dumps({"M": overall_best_M, "label": best_lbl, "pts": [list(p) for p in cav_pts]}) + "\n"
        )
        saved_witness = str(wpath.relative_to(REPO_ROOT))
        print(f"  [NEW >1120!] Saved witness -> {saved_witness}")

    for fp in scratch.glob("m149_*.txt"):
        fp.unlink()

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "d4_calibration": cal,
        "part_2a_h49_dislocate": p2a,
        "part_2b_deep_push": push_runs,
        "part_2c_slab_cavities": {
            "base_label": best_lbl,
            "base_M": len(best_pts),
            "stats": cav_stats,
            "final_M": overall_best_M,
            "final_rate": round(overall_best_M ** (1.0 / 6.0), 6),
            "anatomy_final": final_anat,
        },
        "overall_best_label": best_lbl,
        "overall_best_M": overall_best_M,
        "overall_best_rate": round(overall_best_M ** (1.0 / 6.0), 6),
        "beat_1101": overall_best_M > 1101,
        "beat_1120": overall_best_M > 1120,
        "beat_ocean_1198": overall_best_M >= 1198,
        "saved_witness": saved_witness,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 2 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
