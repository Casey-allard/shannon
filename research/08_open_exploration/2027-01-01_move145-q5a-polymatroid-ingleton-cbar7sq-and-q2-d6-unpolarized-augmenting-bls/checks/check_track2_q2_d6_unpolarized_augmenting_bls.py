r"""
Move 145 Track 2 — Q2 Upgraded 1-2/2-3 Augmenting Unpolarized 6D C99 BLS +
Interleaved Targeted HiGHS 2^6-Clique Cavity-MILP Beyond 1,120.

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99)
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binary compiled transiently into repo/scratch/ and deleted before commit.
  - Independently verifies 0 pairwise conflicts on EVERY witness.
  - Saves a witness JSON ONLY if overall_best_M > 1,120.
"""
from __future__ import annotations

import json
import math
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
C_SRC = Path(__file__).resolve().parent / "d6_augmenting_bls.c"
C_BIN = REPO_ROOT / "scratch" / "d6_aug_bls"

M142_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage"
    / "checks"
)
if str(M142_DIR) not in sys.path:
    sys.path.insert(0, str(M142_DIR))
import check_track1_c7_gap_spectral_and_realspace_anatomy as m142_t1  # noqa: E402

OCEAN_RATE = 3.258858884021
OCEAN_POW6 = OCEAN_RATE ** 6


def ensure_c_binary() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror",
        str(C_SRC), "-lm", "-o", str(C_BIN),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def run_c_bls(d: int, init_arg: str, out_path: Path, time_limit: float, seed: int) -> dict:
    res = subprocess.run(
        [str(C_BIN), str(d), init_arg, str(out_path), f"{time_limit:.2f}", str(seed)],
        capture_output=True, text=True, timeout=time_limit + 45.0, check=True,
    )
    return json.loads(res.stdout.strip())


def idx_to_coords(idx: int, d: int) -> tuple[int, ...]:
    out = [0] * d
    for k in range(d - 1, -1, -1):
        out[k] = idx % 7
        idx //= 7
    return tuple(out)


def coords_to_idx(c: tuple[int, ...]) -> int:
    r = 0
    for v in c:
        r = r * 7 + v
    return r


def verify_independent_set(pts: list[tuple[int, ...]], d: int) -> None:
    assert len(set(pts)) == len(pts), "Duplicate vertices!"
    arr = np.array(pts, dtype=np.int16)
    assert arr.shape[1] == d
    assert np.all((arr >= 0) & (arr < 7))
    m = len(pts)
    for i in range(0, m, 200):
        ei = min(m, i + 200)
        diffs = (arr[i:ei, None, :] - arr[None, :, :]) % 7
        adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        for r in range(ei - i):
            adj[r, i + r] = False
        assert not np.any(adj), f"Conflict detected in witness at block {i}!"


def solve_sparse_mis_highs(pts_uniq: list[tuple[int, ...]], d: int, time_limit: float = 4.0) -> list[tuple[int, ...]]:
    n = len(pts_uniq)
    if n == 0:
        return []
    arr = np.array(pts_uniq, dtype=np.int16)
    adj_sets = [set() for _ in range(n)]
    edges = []
    for i in range(0, n, 200):
        ei = min(n, i + 200)
        diffs = (arr[i:ei, None, :] - arr[None, :, :]) % 7
        adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        rs, cs = np.nonzero(adj)
        for r, c in zip(rs.tolist(), cs.tolist()):
            u = i + r
            if u < c:
                edges.append((u, c))
                adj_sets[u].add(c)
                adj_sets[c].add(u)
    if not edges:
        return pts_uniq
    covered = set()
    cliques = []
    for u, v in edges:
        if (u, v) in covered:
            continue
        clq = [u, v]
        for w in sorted(adj_sets[u] & adj_sets[v]):
            if all(w in adj_sets[x] for x in clq):
                clq.append(w)
        for a in range(len(clq)):
            for b in range(a + 1, len(clq)):
                x, y = (clq[a], clq[b]) if clq[a] < clq[b] else (clq[b], clq[a])
                covered.add((x, y))
        cliques.append(clq)
    rows, cols, vals = [], [], []
    for ri, clq in enumerate(cliques):
        for v in clq:
            rows.append(ri); cols.append(v); vals.append(1.0)
    A = coo_matrix((vals, (rows, cols)), shape=(len(cliques), n)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", float(time_limit))
    inf = highspy.kHighsInf
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.ones(n, dtype=np.int32))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -np.ones(n, dtype=np.float64))
    h.addRows(len(cliques), np.full(len(cliques), -inf), np.ones(len(cliques)), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data.astype(np.float64))
    h.run()
    sol = h.getSolution()
    if sol.col_value is None or len(sol.col_value) != n:
        return []
    chosen = [pts_uniq[i] for i, val in enumerate(sol.col_value) if val > 0.5]
    verify_independent_set(chosen, d)
    return chosen


def beatty2d_points(d: int, n1: int, n2: int, a: list[int], b: list[int], phi: list[float]) -> list[tuple[int, ...]]:
    pts = set()
    for t1 in range(n1):
        for t2 in range(n2):
            tup = []
            for j in range(d):
                r = ((t1 * a[j]) % n1) / n1 + ((t2 * b[j]) % n2) / n2 + phi[j]
                r -= math.floor(r)
                tup.append(min(6, max(0, int(7.0 * r))))
            pts.add(tuple(tup))
    return sorted(pts)


def read_witness_file(path: Path, d: int) -> list[tuple[int, ...]]:
    with path.open("r") as f:
        nums = [int(line.strip()) for line in f if line.strip()]
    return [idx_to_coords(v, d) for v in nums[1:]]


def write_witness_file(path: Path, pts: list[tuple[int, ...]]) -> None:
    with path.open("w") as f:
        f.write(f"{len(pts)}\n")
        for p in pts:
            f.write(f"{coords_to_idx(p)}\n")


def targeted_cavity_milps_d6(
    pts_in: list[tuple[int, ...]],
    coords: np.ndarray,
    box_off: np.ndarray,
    p7: np.ndarray,
    n_cavities: int = 12,
    k_range: tuple[int, int] = (28, 36),
    seed: int = 0,
) -> tuple[list[tuple[int, ...]], int, int]:
    r"""Targeted HiGHS clique-cover cavity-MILPs (k_rem in [28, 36], capped 500 free verts)."""
    rng = np.random.default_rng(seed)
    d = 6
    n_verts = 7 ** d
    in_set = np.zeros(n_verts, dtype=bool)
    mult = np.zeros(n_verts, dtype=np.int16)
    for p in pts_in:
        v = coords_to_idx(p)
        in_set[v] = True
        nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
        mult[nb] += 1

    imps = 0
    solved = 0
    for ci in range(n_cavities):
        if ci % 2 == 0:
            cands = np.flatnonzero((~in_set) & (mult == 1))
        else:
            max_m = int(np.max(mult[~in_set]))
            cands = np.flatnonzero((~in_set) & (mult >= max(8, max_m - 3)))
        if len(cands) == 0:
            cands = np.flatnonzero(in_set)
        center = int(cands[int(rng.integers(0, len(cands)))])
        cc = coords[center]
        ind_v = np.flatnonzero(in_set)
        diff = np.abs(coords[ind_v].astype(np.int16) - cc.astype(np.int16)[None, :])
        tdist = np.minimum(diff, 7 - diff)
        l1 = tdist.sum(axis=1)
        order = np.argsort(l1 + rng.uniform(0, 0.5, size=len(ind_v)))
        k_rem = int(rng.integers(k_range[0], k_range[1] + 1))
        rem_v = ind_v[order[:k_rem]]

        in_set[rem_v] = False
        for v in rem_v:
            nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
            mult[nb] -= 1
        free_v = np.flatnonzero((~in_set) & (mult == 0))
        if len(free_v) <= k_rem:
            for v in rem_v:
                in_set[v] = True
                nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
                mult[nb] += 1
            continue

        nf = len(free_v)
        if nf > 500:
            df = np.abs(coords[free_v].astype(np.int16) - cc.astype(np.int16)[None, :])
            lf = np.minimum(df, 7 - df).sum(axis=1)
            free_v = free_v[np.argsort(lf)[:500]]
            nf = 500
        f_arr = coords[free_v].astype(np.int16)
        edges = []
        adj_sets = [set() for _ in range(nf)]
        for i in range(nf):
            dd = (f_arr[i + 1 :] - f_arr[i][None, :]) % 7
            hit = np.flatnonzero(np.all((dd == 0) | (dd == 1) | (dd == 6), axis=1))
            for h_idx in hit.tolist():
                j = i + 1 + h_idx
                edges.append((i, j))
                adj_sets[i].add(j)
                adj_sets[j].add(i)
        cliques = []
        covered = set()
        for u, v in edges:
            if (u, v) in covered:
                continue
            clq = [u, v]
            for w in sorted(adj_sets[u] & adj_sets[v]):
                if all(w in adj_sets[x] for x in clq):
                    clq.append(w)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    x, y = (clq[a], clq[b]) if clq[a] < clq[b] else (clq[b], clq[a])
                    covered.add((x, y))
            cliques.append(clq)
        if not cliques:
            sol_v = free_v
            solved += 1
        else:
            rows, cols, vals = [], [], []
            for ri, clq in enumerate(cliques):
                for v in clq:
                    rows.append(ri); cols.append(v); vals.append(1.0)
            A = coo_matrix((vals, (rows, cols)), shape=(len(cliques), nf)).tocsr()
            h = highspy.Highs()
            h.setOptionValue("output_flag", False)
            h.setOptionValue("threads", 1)
            h.setOptionValue("time_limit", 1.5)
            inf = highspy.kHighsInf
            h.addVars(nf, np.zeros(nf), np.ones(nf))
            h.changeColsIntegrality(nf, np.arange(nf, dtype=np.int32), np.ones(nf, dtype=np.int32))
            h.changeColsCost(nf, np.arange(nf, dtype=np.int32), -np.ones(nf, dtype=np.float64))
            h.addRows(len(cliques), np.full(len(cliques), -inf), np.ones(len(cliques)), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data.astype(np.float64))
            h.run()
            solved += 1
            sol = h.getSolution()
            if sol.col_value is None or len(sol.col_value) != nf:
                sol_v = rem_v
            else:
                sol_v = free_v[np.array(sol.col_value) > 0.5]

        if len(sol_v) > len(rem_v):
            for v in sol_v:
                in_set[v] = True
                nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
                mult[nb] += 1
            imps += len(sol_v) - len(rem_v)
        else:
            for v in rem_v:
                in_set[v] = True
                nb = ((coords[v][None, :] + box_off) % 7).astype(np.int32) @ p7
                mult[nb] += 1

    out_pts = [idx_to_coords(int(v), d) for v in np.flatnonzero(in_set)]
    verify_independent_set(out_pts, d)
    return out_pts, solved, imps


def gap_anatomy(name: str, pts: list[tuple[int, ...]]) -> dict:
    res = m142_t1.analyze_cycle_witness(name, 7, 6, pts)
    arr = np.array(pts, dtype=np.int16)
    spans = []
    for ax in range(6):
        cnts = [int(np.sum(arr[:, ax] == i)) for i in range(7)]
        spans.append(max(cnts) - min(cnts))
    return {
        "name": name,
        "M": res["M"],
        "rate": round(res["rate"], 6),
        "V_6": round(res["V_d"], 6),
        "within_Ic": round(res["realspace"]["within_Ic"], 6),
        "R2_mult_Ic": round(res["realspace"]["R2_mult_Ic"], 5),
        "E_I": round(res["realspace"]["E_I"], 5),
        "wt_over_d": round(res["spectral"]["mean_wt_over_d"], 5),
        "ax_spans": spans,
        "max_span": max(spans),
    }


def main() -> None:
    t0 = time.time()
    ensure_c_binary()

    # 1. d = 4 Calibration (3 cold random seeds, 2.0s each; compare to Move 133 mean=105.00)
    print("=== Part 2A: d = 4 Calibration (1-2/2-3 Augmenting C99 BLS) ===")
    d4_runs = []
    for s in (7, 42, 133):
        fout = REPO_ROOT / "scratch" / f"d4_cal_{s}.txt"
        try:
            r = run_c_bls(4, "RANDOM", fout, 2.0, 14500 + s)
            pts = read_witness_file(fout, 4)
            verify_independent_set(pts, 4)
            assert len(pts) == r["best_M"]
        finally:
            if fout.exists():
                fout.unlink()
        d4_runs.append(r)
        print(f"  d=4 seed={s:3d}: {r['init_M']} -> {r['best_M']} (steps={r['steps']}, imp12={r['imp_12']}, imp23={r['imp_23']}, kicks={r['kicks']})")
    d4_mean = sum(r["best_M"] for r in d4_runs) / len(d4_runs)
    print(f"  d=4 mean = {d4_mean:.2f} (vs Move 133 neutral mean 105.00)")

    # Precompute d = 6 geometry for cavity MILPs
    d = 6
    n_verts = 7 ** d
    coords = np.empty((n_verts, d), dtype=np.int8)
    tmp = np.arange(n_verts, dtype=np.int32)
    for k in range(d - 1, -1, -1):
        coords[:, k] = tmp % 7
        tmp //= 7
    p7 = (7 ** np.arange(d - 1, -1, -1, dtype=np.int32))
    box_off = np.array(list(product((-1, 0, 1), repeat=d)), dtype=np.int8)
    box_off = box_off[np.any(box_off != 0, axis=1)]

    # 2. Construct 4 distinct unpolarized d = 6 seeds
    print("\n=== Part 2B: 4 Diverse Unpolarized d = 6 Basins (BLS + Interleaved Cavity-MILP) ===")
    p2d_13_103 = beatty2d_points(6, 13, 103, [5, 0, 12, 4, 10, 2], [23, 54, 39, 26, 68, 94], [0.0] * 6)
    mis_13_103 = solve_sparse_mis_highs(p2d_13_103, 6, 4.0)
    p2d_35_37 = beatty2d_points(6, 35, 37, [1, 0, 32, 18, 11, 19], [22, 36, 31, 9, 5, 15], [0.0] * 6)
    mis_35_37 = solve_sparse_mis_highs(p2d_35_37, 6, 4.0)

    basins = [
        ("2D_13x103_cont", mis_13_103, 145001),
        ("Cold_Random_A", None, 145002),
        ("Cold_Random_B", None, 145003),
        ("2D_35x37_cont", mis_35_37, 145004),
    ]

    basin_results = []
    overall_best = {"label": "", "pts": []}

    for b_name, seed_pts, b_seed in basins:
        cur_pts = seed_pts
        rounds_log = []
        best_pts_b: list[tuple[int, ...]] = []
        for rd in range(3):
            f_in = REPO_ROOT / "scratch" / f"m145_in_{b_name}_{rd}.txt"
            f_out = REPO_ROOT / "scratch" / f"m145_out_{b_name}_{rd}.txt"
            try:
                if cur_pts is None:
                    init_arg = "RANDOM"
                else:
                    write_witness_file(f_in, cur_pts)
                    init_arg = str(f_in)
                bls_r = run_c_bls(6, init_arg, f_out, 8.0, b_seed + 100 * rd)
                pts_bls = read_witness_file(f_out, 6)
                verify_independent_set(pts_bls, 6)
            finally:
                for p in (f_in, f_out):
                    if p.exists():
                        p.unlink()
            pts_cav, n_cav, cav_gain = targeted_cavity_milps_d6(
                pts_bls, coords, box_off, p7, n_cavities=12, k_range=(28, 36), seed=b_seed + 1000 + rd,
            )
            cur_pts = pts_cav
            if len(cur_pts) > len(best_pts_b):
                best_pts_b = list(cur_pts)
            rounds_log.append({
                "round": rd + 1,
                "bls_init": bls_r["init_M"],
                "bls_best": bls_r["best_M"],
                "bls_steps": bls_r["steps"],
                "imp_12": bls_r["imp_12"],
                "imp_23": bls_r["imp_23"],
                "kicks": bls_r["kicks"],
                "cav_solved": n_cav,
                "cav_gain": cav_gain,
                "after_cav": len(pts_cav),
                "max_span": bls_r["max_span"],
            })
        anat = gap_anatomy(b_name, best_pts_b)
        basin_results.append({"basin": b_name, "best_M": len(best_pts_b), "rounds": rounds_log, "anatomy": anat})
        print(
            f"  {b_name:16s}: {[r['after_cav'] for r in rounds_log]} "
            f"(2-3 aug={[r['imp_23'] for r in rounds_log]}, cav_gain={[r['cav_gain'] for r in rounds_log]}) "
            f"-> best={len(best_pts_b)} | V6={anat['V_6']:.5f}, R2m={anat['R2_mult_Ic']:.4f}, wt/d={anat['wt_over_d']:.4f}, max_span={anat['max_span']}"
        )
        if len(best_pts_b) > len(overall_best["pts"]):
            overall_best = {"label": b_name, "pts": best_pts_b}

    # 3. Extra polish push on the single best unpolarized witness across all 4 basins
    print(f"\n=== Part 2C: Final 25s Augmenting BLS + 20 Cavity-MILP Push on {overall_best['label']} ({len(overall_best['pts'])}) ===")
    f_in = REPO_ROOT / "scratch" / "m145_final_in.txt"
    f_out = REPO_ROOT / "scratch" / "m145_final_out.txt"
    try:
        write_witness_file(f_in, overall_best["pts"])
        p_bls = run_c_bls(6, str(f_in), f_out, 25.0, 145999)
        pts_pb = read_witness_file(f_out, 6)
        verify_independent_set(pts_pb, 6)
    finally:
        for p in (f_in, f_out):
            if p.exists():
                p.unlink()
    pts_final, fc_solved, fc_gain = targeted_cavity_milps_d6(
        pts_pb, coords, box_off, p7, n_cavities=20, k_range=(28, 36), seed=145888,
    )
    anat_final = gap_anatomy(f"{overall_best['label']}_final", pts_final)
    print(
        f"  FINAL PUSH: {len(overall_best['pts'])} -> BLS {p_bls['best_M']} "
        f"(steps={p_bls['steps']}, imp12={p_bls['imp_12']}, imp23={p_bls['imp_23']}, kicks={p_bls['kicks']}) "
        f"-> CavMILP {len(pts_final)} (+{fc_gain}) | V6={anat_final['V_6']:.5f}, R2m={anat_final['R2_mult_Ic']:.4f}, "
        f"wt/d={anat_final['wt_over_d']:.4f}, max_span={anat_final['max_span']}"
    )

    overall_m = len(pts_final)
    saved_witness = None
    if overall_m > 1120:
        wpath = CAMP_DIR / "data" / f"d6_M{overall_m}_witness.json"
        wpath.write_text(json.dumps({"M": overall_m, "label": overall_best["label"], "pts": pts_final}, indent=1) + "\n")
        saved_witness = str(wpath.name)
        print(f"  *** NEW D=6 WITNESS SAVED: {wpath} (M={overall_m}, rate={overall_m**(1/6):.6f}, Ocean^6={OCEAN_POW6:.2f}) ***")

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "ocean_pow6": round(OCEAN_POW6, 4),
        "d4_calibration": {"runs": d4_runs, "mean": round(d4_mean, 4)},
        "d6_basins": basin_results,
        "final_push": {
            "source_basin": overall_best["label"],
            "init_M": len(overall_best["pts"]),
            "bls": p_bls,
            "cavity_solved": fc_solved,
            "cavity_gain": fc_gain,
            "final_M": overall_m,
            "final_rate": round(overall_m ** (1.0 / 6.0), 6),
            "anatomy": anat_final,
            "beat_1120": overall_m > 1120,
            "beat_ocean_1198": overall_m >= 1198,
            "saved_witness": saved_witness,
        },
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 2 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
