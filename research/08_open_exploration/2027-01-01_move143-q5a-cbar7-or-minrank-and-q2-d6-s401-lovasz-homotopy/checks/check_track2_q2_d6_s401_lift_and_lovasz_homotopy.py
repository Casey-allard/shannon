#!/usr/bin/env python3
r"""Move 143 Track 2 — Q2 / Path 1:
  Part 2A: Exact HiGHS 6th-coordinate lift of S_401 and soft-edge 5D cores S_M
           (S_M \boxtimes C_7 inside C_7^{\boxtimes 6}).
  Part 2B: Single-threaded C99 Lovasz-homotopy unpolarized global search on full
           C_7^{\boxtimes 6} (N = 117,649) across M_target in {1150, 1180, 1200, 1220}
           and diverse unpolarized seeds (RANDOM, S_401_lift, I_33xI_33, Z[i]_1014).
  Part 2C: Exact HiGHS 2^6-clique cavity-MILP polish on best unpolarized witnesses
           + exact Move-142 6D FFT gap-anatomy comparison vs d6_M1120 and I_367.

Zero dense float64 matrices with N > 500; single-threaded; deletes C binary from scratch/.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import subprocess
import sys
import time
from pathlib import Path

import highspy
import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
M142_CHECKS = ROOT / "research/08_open_exploration/2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage/checks"
M132_DATA = ROOT / "research/08_open_exploration/2027-01-01_move132-trackm-proportional-rank-s1-entropy-and-d6-cavity-milp/data"
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"
BEST_WITNESS_JSON = CAMPAIGN_DIR / "data" / "best_d6_witness.json"
C_SRC = CAMPAIGN_DIR / "checks" / "d6_lovasz_homotopy.c"
C_BIN = ROOT / "scratch" / "d6_lovasz_homotopy_m143"

sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(M142_CHECKS))
import check_track1_c7_gap_spectral_and_realspace_anatomy as m142_t1  # noqa: E402

P7_6 = np.array([16807, 2401, 343, 49, 7, 1], dtype=np.int32)
P7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)


def coords6_to_ids(pts: list[tuple[int, ...]]) -> list[int]:
    return [int(sum(c * p for c, p in zip(pt, P7_6))) for pt in pts]


def ids_to_coords6(ids: list[int]) -> list[tuple[int, ...]]:
    out = []
    for v in ids:
        tmp = int(v)
        cs_v = [0] * 6
        for k in range(5, -1, -1):
            cs_v[k] = tmp % 7
            tmp //= 7
        out.append(tuple(cs_v))
    return out


def build_soft_5d_core(i367: list[tuple[int, ...]], M_target: int, sa_iters: int, seed: int) -> tuple[list[tuple[int, ...]], float, int]:
    """Minimize V_free(S) on Z_7^5 (N = 16,807) at cardinality M_target, warm-started from I_367."""
    u1 = m142_t1.u1_cycle(7)
    vt5 = m142_t1.vt_cycle(7) ** 5
    N5 = 7 ** 5
    # Precompute 242 offsets in {-1,0,1}^5 \ {0}
    offs = []
    wts = []
    for dvec in itertools.product((-1, 0, 1), repeat=5):
        wt = sum(x != 0 for x in dvec)
        if wt > 0:
            offs.append(dvec)
            wts.append(u1 ** wt)
    offs_arr = np.array(offs, dtype=np.int32)
    wts_arr = np.array(wts, dtype=np.float64)

    coords5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int32)

    def nb_of(v: int) -> tuple[np.ndarray, np.ndarray]:
        c = coords5[v]
        nc = (c[None, :] + offs_arr) % 7
        return nc @ P7_5, wts_arr

    # Cache neighbor indices lazily
    nb_cache: dict[int, np.ndarray] = {}

    def get_nb(v: int) -> np.ndarray:
        res = nb_cache.get(v)
        if res is None:
            res = ((coords5[v][None, :] + offs_arr) % 7) @ P7_5
            nb_cache[v] = res
        return res

    rng = random.Random(seed)
    in_S = np.zeros(N5, dtype=bool)
    deg = np.zeros(N5, dtype=np.int32)
    field = np.zeros(N5, dtype=np.float64)
    S_list: list[int] = []
    S_pos = np.full(N5, -1, dtype=np.int32)
    cur_edges = 0
    cur_wsum = 0.0

    def add_v(v: int) -> None:
        nonlocal cur_edges, cur_wsum
        in_S[v] = True
        S_pos[v] = len(S_list)
        S_list.append(v)
        cur_edges += int(deg[v])
        cur_wsum += float(field[v])
        nbs = get_nb(v)
        deg[nbs] += 1
        field[nbs] += wts_arr

    def rem_v(v: int) -> None:
        nonlocal cur_edges, cur_wsum
        in_S[v] = False
        pos = int(S_pos[v])
        last = S_list.pop()
        if pos < len(S_list):
            S_list[pos] = last
            S_pos[last] = pos
        S_pos[v] = -1
        nbs = get_nb(v)
        deg[nbs] -= 1
        field[nbs] -= wts_arr
        cur_edges -= int(deg[v])
        cur_wsum -= float(field[v])

    for pt in i367:
        add_v(int(sum(c * p for c, p in zip(pt, P7_5))))

    # Greedy min-field inflation up to M_target
    while len(S_list) < M_target:
        avail = np.where(~in_S)[0]
        # sample 200 or full min for small gap
        if M_target - len(S_list) <= 50:
            v = int(avail[np.argmin(field[avail])])
        else:
            cand = avail[rng.sample(range(len(avail)), min(250, len(avail)))]
            v = int(cand[np.argmin(field[cand])])
        add_v(v)

    if M_target == len(i367):
        v_free = (vt5 / (M_target * M_target)) * (M_target + 2.0 * cur_wsum) - 1.0
        return [tuple(int(c) for c in coords5[v]) for v in S_list], float(v_free), int(cur_edges)

    best_wsum = cur_wsum
    best_edges = cur_edges
    best_S = list(S_list)

    for it in range(sa_iters):
        frac = it / max(1, sa_iters - 1)
        temp = 0.08 * ((0.004 / 0.08) ** frac)
        u = S_list[rng.randrange(len(S_list))]
        v = rng.randrange(N5)
        while in_S[v]:
            v = rng.randrange(N5)
        diff = np.abs(coords5[u] - coords5[v])
        cd = np.minimum(diff, 7 - diff)
        if int(np.max(cd)) <= 1:
            w_uv = u1 ** int(np.sum(cd == 1))
            adj_uv = 1
        else:
            w_uv = 0.0
            adj_uv = 0
        d_w = float(field[v] - field[u] - w_uv)
        if d_w <= 0.0 or rng.random() < math.exp(-d_w / temp):
            rem_v(u)
            add_v(v)
            if cur_wsum < best_wsum:
                best_wsum = cur_wsum
                best_edges = cur_edges
                best_S = list(S_list)

    v_free = (vt5 / (M_target * M_target)) * (M_target + 2.0 * best_wsum) - 1.0
    return [tuple(int(c) for c in coords5[v]) for v in best_S], float(v_free), int(best_edges)


def exact_lift_sm_times_c7(pts5: list[tuple[int, ...]], time_limit: float = 15.0) -> tuple[list[tuple[int, ...]], int, str, float]:
    r"""Solve EXACT maximum independent set in (S_M \boxtimes C_7) subset C_7^6 via HiGHS (threads=1)."""
    t0 = time.time()
    M = len(pts5)
    n_vars = 7 * M
    arr5 = np.array(pts5, dtype=np.int16)

    # Precompute 5D adjacency pairs (including i==j)
    adj_pairs: list[tuple[int, int]] = []
    for i in range(M):
        diff = np.abs(arr5[i] - arr5[i + 1:])
        cd = np.minimum(diff, 7 - diff)
        js = np.where(np.max(cd, axis=1) <= 1)[0] + (i + 1)
        for j in js:
            adj_pairs.append((i, int(j)))

    # Add constraints:
    # (1) For every i in [M] and every c in Z_7: x_{i,c} + x_{i,c+1} <= 1
    # (2) For every adjacent pair (i, j) in S_M and every c in Z_7:
    #     x_{i,c} + x_{i,c+1} + x_{j,c} + x_{j,c+1} <= 1  (strong 4-clique subsuming all 4 edges!)
    starts = [0]
    idxs: list[int] = []
    for i in range(M):
        for c in range(7):
            idxs.extend([7 * i + c, 7 * i + ((c + 1) % 7)])
            starts.append(len(idxs))
    for i, j in adj_pairs:
        for c in range(7):
            c1 = (c + 1) % 7
            idxs.extend([7 * i + c, 7 * i + c1, 7 * j + c, 7 * j + c1])
            starts.append(len(idxs))

    n_rows = len(starts) - 1
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", time_limit)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)

    h.addCols(
        n_vars,
        -np.ones(n_vars, dtype=np.float64),
        np.zeros(n_vars, dtype=np.float64),
        np.ones(n_vars, dtype=np.float64),
        0,
        np.zeros(1, dtype=np.int32),
        np.zeros(0, dtype=np.int32),
        np.zeros(0, dtype=np.float64),
    )
    h.changeColsIntegrality(
        n_vars,
        np.arange(n_vars, dtype=np.int32),
        np.full(n_vars, highspy.HighsVarType.kInteger, dtype=highspy.HighsVarType),
    )
    h.addRows(
        n_rows,
        np.full(n_rows, -highspy.kHighsInf, dtype=np.float64),
        np.ones(n_rows, dtype=np.float64),
        len(idxs),
        np.array(starts[:-1], dtype=np.int32),
        np.array(idxs, dtype=np.int32),
        np.ones(len(idxs), dtype=np.float64),
    )
    h.run()
    status = h.modelStatusToString(h.getModelStatus())
    sol = h.getSolution()
    lifted: list[tuple[int, ...]] = []
    if sol.value_valid:
        vals = sol.col_value
        for i in range(M):
            for c in range(7):
                if vals[7 * i + c] > 0.5:
                    lifted.append(pts5[i] + (c,))
    m142_t1.verify_cycle_is(7, 6, lifted)
    return lifted, len(adj_pairs), status, time.time() - t0


def build_balanced_i33x33_and_zi_seeds(i33: list[tuple[int, ...]]) -> dict[str, list[tuple[int, ...]]]:
    seeds: dict[str, list[tuple[int, ...]]] = {}
    seeds["I33xI33"] = [a + b for a in i33 for b in i33]
    # Check if Move 132 left Z[i]_1014 or similar in JSON; otherwise use simple unpolarized seed
    t2_132 = M132_DATA / "track2_results.json"
    if t2_132.exists():
        d = json.loads(t2_132.read_text())
        for key in ("best_points", "Z[i]_993_points", "zi_1014"):
            if key in d and isinstance(d[key], list) and len(d[key]) > 900:
                pts = [tuple(int(c) for c in pt) for pt in d[key]]
                m142_t1.verify_cycle_is(7, 6, pts)
                seeds["M132_unpol"] = pts
                break
    return seeds


def run_c_homotopy(
    seed_pts: list[tuple[int, ...]] | None,
    M_target: int,
    gamma: float,
    iters_stage: int,
    polish_steps: int,
    rng_seed: int,
    tmp_dir: Path,
) -> tuple[list[tuple[int, ...]], dict[str, object]]:
    seed_file = tmp_dir / f"seed_{rng_seed}.txt"
    out_file = tmp_dir / f"out_{rng_seed}.txt"
    try:
        if seed_pts is None:
            seed_arg = "RANDOM"
        else:
            ids = coords6_to_ids(seed_pts)
            seed_file.write_text("\n".join(str(v) for v in ids) + "\n")
            seed_arg = str(seed_file)
        t0 = time.time()
        res = subprocess.run(
            [str(C_BIN), seed_arg, str(M_target), f"{gamma:.6f}", str(iters_stage), str(polish_steps), str(rng_seed), str(out_file)],
            capture_output=True,
            text=True,
            check=True,
        )
        dt = time.time() - t0
        lines = out_file.read_text().strip().splitlines()
        hdr = lines[0].split()
        best_sz = int(hdr[0])
        pruned_sz = int(hdr[1])
        edges_before = int(hdr[2])
        st0_wsum = float(hdr[3])
        final_wsum = float(hdr[4])
        span_before = int(hdr[5])
        ids_out = [int(x) for x in lines[1:]]
        assert len(ids_out) == best_sz
        pts_out = ids_to_coords6(ids_out)
        m142_t1.verify_cycle_is(7, 6, pts_out)
        meta = {
            "M_target": M_target,
            "gamma": gamma,
            "iters_stage": iters_stage,
            "polish_steps": polish_steps,
            "rng_seed": rng_seed,
            "elapsed_s": dt,
            "pruned_sz": pruned_sz,
            "best_sz": best_sz,
            "edges_before_prune": edges_before,
            "st0_wsum": st0_wsum,
            "final_wsum_before_prune": final_wsum,
            "max_slice_span_before_prune": span_before,
        }
        return pts_out, meta
    finally:
        if seed_file.exists():
            seed_file.unlink()
        if out_file.exists():
            out_file.unlink()


def cavity_milp_polish(
    pts: list[tuple[int, ...]], n_cavities: int, seed: int, time_per_cav: float = 1.5
) -> tuple[list[tuple[int, ...]], int, int]:
    """Exact HiGHS 2^6-clique cavity-MILP LNS polish on C_7^6."""
    rng = random.Random(seed)
    N6 = 7 ** 6
    offsets6 = np.array(list(itertools.product((0, 1), repeat=6)), dtype=np.int32)
    cur_set = set(coords6_to_ids(pts))
    best_set = set(cur_set)
    in_S = np.zeros(N6, dtype=bool)
    deg = np.zeros(N6, dtype=np.int32)
    offs_nb = np.array([d for d in itertools.product((-1, 0, 1), repeat=6) if any(d)], dtype=np.int32)
    coords6 = np.array(list(itertools.product(range(7), repeat=6)), dtype=np.int32)

    for v in cur_set:
        in_S[v] = True
        nbs = ((coords6[v][None, :] + offs_nb) % 7) @ P7_6
        deg[nbs] += 1

    improvements = 0
    solved = 0
    for it in range(n_cavities):
        # Choose a cavity: either random 2-axis slab OR Lee ball around random vertex
        mode = it % 2
        if mode == 0:
            a1, a2 = rng.sample(range(6), 2)
            r1 = rng.randrange(7)
            r2 = rng.randrange(7)
            cav_mask = (coords6[:, a1] == r1) & (
                (coords6[:, a2] == r2) | (coords6[:, a2] == (r2 + 1) % 7)
            )
            cav_S = [v for v in cur_set if cav_mask[v]]
        else:
            center = coords6[rng.randrange(N6)]
            cd = np.minimum(np.abs(coords6 - center[None, :]), 7 - np.abs(coords6 - center[None, :]))
            l1 = np.sum(cd, axis=1)
            cav_S = [v for v in cur_set if l1[v] <= 4]
        if len(cav_S) < 8 or len(cav_S) > 80:
            # trim/sample nearest
            center = coords6[rng.choice(list(cur_set))]
            cd = np.minimum(np.abs(coords6 - center[None, :]), 7 - np.abs(coords6 - center[None, :]))
            l1 = np.sum(cd, axis=1)
            cav_S = sorted(cur_set, key=lambda v: (int(l1[v]), rng.random()))[:22]

        # Temporarily remove cav_S
        for v in cav_S:
            in_S[v] = False
            nbs = ((coords6[v][None, :] + offs_nb) % 7) @ P7_6
            deg[nbs] -= 1

        free_ids = np.where((~in_S) & (deg == 0))[0]
        if len(free_ids) <= len(cav_S) or len(free_ids) > 1800:
            # restore
            for v in cav_S:
                in_S[v] = True
                nbs = ((coords6[v][None, :] + offs_nb) % 7) @ P7_6
                deg[nbs] += 1
            continue

        # Build ONLY 2^6-clique constraints touching >= 2 free_ids!
        id_to_col = np.full(N6, -1, dtype=np.int32)
        for ci, vid in enumerate(free_ids):
            id_to_col[int(vid)] = ci
        clq_to_cols: dict[int, list[int]] = {}
        for ci, vid in enumerate(free_ids):
            vc = coords6[int(vid)]
            # all cliques containing vc: x = (vc - delta) % 7 for delta in {0,1}^6
            xs = ((vc[None, :] - offsets6) % 7) @ P7_6
            for xid in xs:
                xi = int(xid)
                lst = clq_to_cols.get(xi)
                if lst is None:
                    clq_to_cols[xi] = [ci]
                else:
                    lst.append(ci)
        rows = [cols for cols in clq_to_cols.values() if len(cols) >= 2]
        if not rows:
            for v in cav_S:
                in_S[v] = True
                nbs = ((coords6[v][None, :] + offs_nb) % 7) @ P7_6
                deg[nbs] += 1
            continue

        n_vars = len(free_ids)
        # Tiny tie-breaking jitter preserving exact integer cardinality (sum |eps| < 0.1)
        obj = np.array([-1.0 - rng.uniform(0.0, 1e-4 / max(1, n_vars)) for _ in range(n_vars)], dtype=np.float64)
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("time_limit", time_per_cav)
        h.addCols(
            n_vars, obj, np.zeros(n_vars), np.ones(n_vars),
            0, np.zeros(1, dtype=np.int32), np.zeros(0, dtype=np.int32), np.zeros(0),
        )
        h.changeColsIntegrality(
            n_vars, np.arange(n_vars, dtype=np.int32),
            np.full(n_vars, highspy.HighsVarType.kInteger, dtype=highspy.HighsVarType),
        )
        starts = [0]
        idxs: list[int] = []
        for cols in rows:
            idxs.extend(cols)
            starts.append(len(idxs))
        nr = len(rows)
        h.addRows(
            nr, np.full(nr, -highspy.kHighsInf), np.ones(nr),
            len(idxs), np.array(starts[:-1], dtype=np.int32), np.array(idxs, dtype=np.int32),
            np.ones(len(idxs)),
        )
        h.run()
        solved += 1
        sol = h.getSolution()
        if sol.value_valid:
            chosen = [int(free_ids[ci]) for ci, v in enumerate(sol.col_value) if v > 0.5]
            if len(chosen) >= len(cav_S):
                # accept (plateau drift on ==, improvement on >)
                new_set = (cur_set - set(cav_S)) | set(chosen)
                for v in chosen:
                    in_S[v] = True
                    nbs = ((coords6[v][None, :] + offs_nb) % 7) @ P7_6
                    deg[nbs] += 1
                cur_set = new_set
                if len(cur_set) > len(best_set):
                    best_set = set(cur_set)
                    improvements += 1
                continue
        # restore
        for v in cav_S:
            in_S[v] = True
            nbs = ((coords6[v][None, :] + offs_nb) % 7) @ P7_6
            deg[nbs] += 1

    best_pts = ids_to_coords6(sorted(best_set))
    m142_t1.verify_cycle_is(7, 6, best_pts)
    return best_pts, solved, improvements


def axis_stats(pts: list[tuple[int, ...]]) -> dict[str, object]:
    arr = np.array(pts, dtype=np.int32)
    slices = []
    spans = []
    for ax in range(6):
        cnt = [int(np.sum(arr[:, ax] == r)) for r in range(7)]
        slices.append(cnt)
        spans.append(max(cnt) - min(cnt))
    return {"slices": slices, "spans": spans, "max_span": max(spans)}


def main() -> None:
    t0 = time.time()
    suite = m142_t1.load_c7_witnesses()
    by_name = {nm: pts for nm, _, _, pts in suite}
    i367 = by_name["C7_I367"]
    i33 = by_name["C7_I33"]
    d6_1120 = by_name["C7_d6_M1120"]

    # Part 2A: Exact HiGHS 6th-coordinate lift of soft-edge 5D cores S_M
    print("[2A] Building soft-edge 5D cores S_M and running exact HiGHS 6th-coord lifts...", flush=True)
    lifts = []
    s401_lift_pts: list[tuple[int, ...]] = []
    s401_lift_sz = -1
    for M_5, sa_it in [(367, 0), (401, 45000), (450, 45000), (500, 45000), (600, 45000)]:
        s_pts, v_free, edges5 = build_soft_5d_core(i367, M_5, sa_it, seed=14310 + M_5)
        lifted, n_adj5, status, dt_l = exact_lift_sm_times_c7(s_pts, time_limit=12.0)
        print(f"  S_{M_5}: V_free={v_free:.5f}, edges5={edges5}, lift_M={len(lifted)} ({status}, {dt_l:.2f}s)", flush=True)
        lifts.append({
            "M_5": M_5,
            "V_free_5d": v_free,
            "edges_5d": edges5,
            "lift_6d_M": len(lifted),
            "highs_status": status,
            "elapsed_s": dt_l,
        })
        if len(lifted) > s401_lift_sz:
            s401_lift_sz = len(lifted)
            s401_lift_pts = lifted

    # Part 2B: Compile & run C99 single-threaded Lovasz-homotopy on full C_7^6
    print("[2B] Compiling single-threaded C99 Lovasz-homotopy solver...", flush=True)
    tmp_dir = ROOT / "scratch"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    homotopy_runs = []
    best_pts = list(s401_lift_pts)
    best_label = f"S_lift_{len(s401_lift_pts)}"
    try:
        subprocess.run(
            ["clang", "-O3", "-Wall", "-Wextra", "-std=c99", str(C_SRC), "-lm", "-o", str(C_BIN)],
            check=True,
        )
        seeds = build_balanced_i33x33_and_zi_seeds(i33)
        schedule = [
            ("RANDOM_M1180_g0.02", None, 1180, 0.02, 50000, 120000, 14321),
            ("RANDOM_M1200_g0.02", None, 1200, 0.02, 50000, 120000, 14322),
            ("RANDOM_M1200_g0.05", None, 1200, 0.05, 50000, 120000, 14323),
            ("RANDOM_M1220_g0.02", None, 1220, 0.02, 50000, 120000, 14324),
            ("RANDOM_M1150_g0.00", None, 1150, 0.00, 50000, 120000, 14325),
            ("Slift_M1200_g0.01", s401_lift_pts, 1200, 0.01, 50000, 120000, 14326),
            ("I33x33_M1200_g0.01", seeds["I33xI33"], 1200, 0.01, 50000, 120000, 14327),
        ]
        if "M132_unpol" in seeds:
            schedule.append(("M132_M1200_g0.02", seeds["M132_unpol"], 1200, 0.02, 50000, 120000, 14328))

        for label, s_pts, M_tgt, gam, it_st, pol_st, rseed in schedule:
            pts_out, meta = run_c_homotopy(s_pts, M_tgt, gam, it_st, pol_st, rseed, tmp_dir)
            ax = axis_stats(pts_out)
            meta["label"] = label
            meta["max_span_final"] = ax["max_span"]
            homotopy_runs.append(meta)
            print(f"  {label:20s}: pruned={meta['pruned_sz']:4d} -> polished={meta['best_sz']:4d} "
                  f"(edges_pre={meta['edges_before_prune']:3d}, span={ax['max_span']:3d}, {meta['elapsed_s']:.2f}s)", flush=True)
            if len(pts_out) > len(best_pts):
                best_pts = pts_out
                best_label = label
    finally:
        if C_BIN.exists():
            C_BIN.unlink()

    # Part 2C: Exact HiGHS 2^6-clique cavity-MILP polish on best unpolarized witness
    print(f"[2C] Exact HiGHS 2^6-clique cavity-MILP polish on {best_label} (M={len(best_pts)})...", flush=True)
    pre_polish_M = len(best_pts)
    pol_pts, cav_solved, cav_imp = cavity_milp_polish(best_pts, n_cavities=18, seed=14350, time_per_cav=1.5)
    print(f"  Cavity polish: {pre_polish_M} -> {len(pol_pts)} ({cav_imp} improvements / {cav_solved} solved)", flush=True)

    # Exact Move-142 6D FFT gap-anatomy comparison
    anat_best = m142_t1.analyze_cycle_witness(f"M143_{best_label}_pol", 7, 6, pol_pts)
    anat_1120 = m142_t1.analyze_cycle_witness("C7_d6_M1120", 7, 6, d6_1120)
    ax_best = axis_stats(pol_pts)
    ax_1120 = axis_stats(d6_1120)

    corridor_moved = len(pol_pts) >= 1198
    beat_1120 = len(pol_pts) > 1120
    if beat_1120:
        BEST_WITNESS_JSON.write_text(json.dumps({
            "label": best_label,
            "M": len(pol_pts),
            "rate": len(pol_pts) ** (1.0 / 6.0),
            "corridor_moved": corridor_moved,
            "points": [list(pt) for pt in pol_pts],
        }, indent=2) + "\n")

    dt = time.time() - t0
    out = {
        "elapsed_s": dt,
        "part2a_soft_lifts": lifts,
        "part2b_homotopy_runs": homotopy_runs,
        "part2c_cavity_polish": {
            "seed_label": best_label,
            "pre_polish_M": pre_polish_M,
            "final_M": len(pol_pts),
            "final_rate": len(pol_pts) ** (1.0 / 6.0),
            "cavities_solved": cav_solved,
            "improvements": cav_imp,
            "beat_1120": beat_1120,
            "beat_ocean_1198": corridor_moved,
        },
        "gap_anatomy_comparison": {
            "best_M143": {
                "M": len(pol_pts),
                "V_6": anat_best["V_d"],
                "within_Ic_pct": anat_best["realspace"]["within_Ic_pct"],
                "R2_mult": anat_best["realspace"]["R2_mult_Ic"],
                "E_I": anat_best["realspace"]["E_I"],
                "neg_frac_Ic": anat_best["realspace"]["neg_frac_Ic"],
                "wt_over_d": anat_best["spectral"]["mean_wt_over_d"],
                "n2_ge1_share": anat_best["spectral"]["n2_ge1_share"],
                "N_eff_frac": anat_best["spectral"]["N_eff_frac"],
                "axis_stats": ax_best,
            },
            "d6_M1120": {
                "M": len(d6_1120),
                "V_6": anat_1120["V_d"],
                "within_Ic_pct": anat_1120["realspace"]["within_Ic_pct"],
                "R2_mult": anat_1120["realspace"]["R2_mult_Ic"],
                "E_I": anat_1120["realspace"]["E_I"],
                "neg_frac_Ic": anat_1120["realspace"]["neg_frac_Ic"],
                "wt_over_d": anat_1120["spectral"]["mean_wt_over_d"],
                "n2_ge1_share": anat_1120["spectral"]["n2_ge1_share"],
                "N_eff_frac": anat_1120["spectral"]["N_eff_frac"],
                "axis_stats": ax_1120,
            },
        },
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"PASS Track 2 in {dt:.2f}s (best_M={len(pol_pts)}, beat_1120={beat_1120}, beat_1198={corridor_moved}) -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
