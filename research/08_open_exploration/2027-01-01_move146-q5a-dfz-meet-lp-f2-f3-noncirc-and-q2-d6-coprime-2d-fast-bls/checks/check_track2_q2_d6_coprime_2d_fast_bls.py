r"""
Move 146 Track 2 — Q2 Fast 1-1 C99 BLS (~370k steps/s, 2-3 gated < 1,020),
Coprime 2D Abelian Beatty Sweep near theta_7^6 = 1,333.6, and Anisotropic
3D/4D Tubular Slab-Cavity HiGHS MILPs.

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binary compiled transiently into repo/scratch/ and deleted before commit.
  - Independently verifies 0 pairwise conflicts on EVERY witness.
  - Saves a witness JSON ONLY if overall_best_M > 1,120.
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
C_SRC = Path(__file__).resolve().parent / "d6_fast_bls_and_coprime.c"
C_BIN = REPO_ROOT / "scratch" / "d6_fast_bls"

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
THETA7_POW6 = (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) ** 6

# Exact Move 144 2D_13x103 champion seed
M144_13X103 = {
    "N1": 13,
    "N2": 103,
    "a": [5, 0, 12, 4, 10, 2],
    "b": [23, 54, 39, 26, 68, 94],
    "phi": [0.0] * 6,
}

COPRIME_PAIRS = [
    (7, 191),
    (8, 167),
    (9, 148),
    (10, 133),
    (11, 121),
    (13, 103),
    (13, 101),
    (14, 95),
    (15, 89),
    (16, 83),
    (17, 79),
    (19, 71),
]


def compile_c() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def idx_to_coords(idx: int, d: int = 6) -> tuple[int, ...]:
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


def verify_independent_set(pts: list[tuple[int, ...]], d: int = 6) -> None:
    assert len(set(pts)) == len(pts), "Duplicate vertices!"
    arr = np.array(pts, dtype=np.int16)
    m = len(pts)
    for i in range(0, m, 200):
        ei = min(m, i + 200)
        diffs = (arr[i:ei, None, :] - arr[None, :, :]) % 7
        adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        for r in range(ei - i):
            adj[r, i + r] = False
        assert not np.any(adj), f"Conflict detected at block {i}!"


def write_init_file(path: Path, pts: list[tuple[int, ...]]) -> None:
    with path.open("w") as f:
        f.write(f"{len(pts)}\n")
        for p in pts:
            f.write(f"{coords_to_idx(p)}\n")


def read_witness_file(path: Path, d: int = 6) -> list[tuple[int, ...]]:
    lines = path.read_text().strip().splitlines()
    m = int(lines[0])
    pts = [idx_to_coords(int(line), d) for line in lines[1 : 1 + m]]
    assert len(pts) == m
    return pts


def eval_beatty2d_points(N1: int, N2: int, a: list[int], b: list[int], phi: list[float], d: int = 6) -> list[tuple[int, ...]]:
    seen = set()
    pts = []
    for t1 in range(N1):
        for t2 in range(N2):
            c = []
            for j in range(d):
                r = ((t1 * a[j]) % N1) / N1 + ((t2 * b[j]) % N2) / N2 + phi[j]
                r -= math.floor(r)
                dig = min(6, max(0, int(7.0 * r)))
                c.append(dig)
            tc = tuple(c)
            if tc not in seen:
                seen.add(tc)
                pts.append(tc)
    return pts


def solve_sparse_mis_highs(pts_uniq: list[tuple[int, ...]], d: int = 6, time_limit: float = 4.0) -> tuple[list[tuple[int, ...]], str]:
    n = len(pts_uniq)
    if n == 0:
        return [], "kOptimal"
    arr = np.array(pts_uniq, dtype=np.int16)
    edges = []
    adj_sets = [set() for _ in range(n)]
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
        return pts_uniq, "kOptimal"
    covered = set()
    cliques = []
    for u, v in edges:
        if (u, v) in covered:
            continue
        clq = [u, v]
        cand = adj_sets[u] & adj_sets[v]
        for w in sorted(cand):
            if all(w in adj_sets[x] for x in clq):
                clq.append(w)
        cliques.append(clq)
        for a_i in range(len(clq)):
            for b_i in range(a_i + 1, len(clq)):
                x, y = clq[a_i], clq[b_i]
                covered.add((x, y) if x < y else (y, x))
    rr, cc, dd = [], [], []
    for ri, clq in enumerate(cliques):
        for v in clq:
            rr.append(ri)
            cc.append(v)
            dd.append(1.0)
    A = coo_matrix((dd, (rr, cc)), shape=(len(cliques), n)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", time_limit)
    h.addVars(n, np.zeros(n), np.ones(n))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.ones(n, dtype=np.int32))
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -np.ones(n))
    h.addRows(len(cliques), np.full(len(cliques), -highspy.kHighsInf), np.ones(len(cliques)), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data)
    h.run()
    st = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    sol = np.array(h.getSolution().col_value)
    if sol.size == n:
        out = [pts_uniq[i] for i in range(n) if sol[i] > 0.5]
    else:
        out = []
    return out, st


def run_c_beatty2d_sa(N1: int, N2: int, iters: int, seed: int) -> dict:
    res = subprocess.run(
        [str(C_BIN), "beatty2d_sa", "6", str(N1), str(N2), str(iters), str(seed)],
        capture_output=True, text=True, timeout=60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def run_c_fast_bls(init_arg: str, out_path: Path, time_limit: float, seed: int) -> dict:
    res = subprocess.run(
        [str(C_BIN), "fast_bls", "6", init_arg, str(out_path), f"{time_limit:.2f}", str(seed)],
        capture_output=True, text=True, timeout=time_limit + 45.0, check=True,
    )
    return json.loads(res.stdout.strip())


def anatomy_summary(name: str, pts: list[tuple[int, ...]]) -> dict:
    res = m142_t1.analyze_cycle_witness(name, 7, 6, pts)
    arr = np.array(pts, dtype=np.int16)
    spans = []
    for ax in range(6):
        cnt = np.bincount(arr[:, ax], minlength=7)
        spans.append(int(cnt.max() - cnt.min()))
    return {
        "name": name,
        "M": res["M"],
        "rate": round(float(res["rate"]), 6),
        "V_6": round(float(res["V_d"]), 6),
        "within_Ic": round(float(res["realspace"]["within_Ic"]), 6),
        "R2_mult_Ic": round(float(res["realspace"]["R2_mult_Ic"]), 6),
        "E_I": round(float(res["realspace"]["E_I"]), 5),
        "wt_over_d": round(float(res["spectral"]["mean_wt_over_d"]), 5),
        "ax_spans": spans,
        "max_span": max(spans),
    }


def run_anisotropic_slab_cavities(pts_init: list[tuple[int, ...]], n_cavities: int = 15, time_limit: float = 2.0, seed: int = 146) -> tuple[list[tuple[int, ...]], dict]:
    r"""Run anisotropic 3D/4D tubular slab-cavity HiGHS 2^6-clique MILPs.

    Removes codewords inside a thick tubular slab defined by fixing 2 or 3
    coordinates to cyclic intervals of width w in {3, 4, 5} (leaving a 3D or 4D
    tube free!), capping free vertices <= 550 and k_rem in [35, 55].
    """
    rng = random.Random(seed)
    n6 = 117649
    p7 = np.array([16807, 2401, 343, 49, 7, 1], dtype=np.int32)
    offsets6 = np.array(list(product((0, 1), repeat=6)), dtype=np.int8)
    off3 = np.array([o for o in product((-1, 0, 1), repeat=6) if any(o)], dtype=np.int8)

    cur = list(pts_init)
    in_s = np.zeros(n6, dtype=np.bool_)
    blk = np.zeros(n6, dtype=np.uint16)
    for p in cur:
        idx = coords_to_idx(p)
        in_s[idx] = True
        nb = ((np.array(p, dtype=np.int8)[None, :] + off3) % 7) @ p7
        blk[nb] += 1

    solved = 0
    gains = 0
    total_gain = 0
    max_free = 0
    k_rems = []
    statuses: dict[str, int] = {}

    for ci in range(n_cavities):
        if not cur:
            break
        center = rng.choice(cur)
        # Choose 2 or 3 coordinates to constrain to a cyclic slab (leaving 4D or 3D tube)
        n_fix = 2 if (ci % 2 == 0) else 3
        fix_axes = rng.sample(range(6), n_fix)
        rad = rng.choice((1, 2))  # width 3 or 5 mod 7
        target_k = rng.randint(35, 55)

        # Find codewords inside the slab, ranked by closeness in the remaining coords
        inside = []
        for p in cur:
            ok = True
            for ax in fix_axes:
                dd = (p[ax] - center[ax]) % 7
                if dd > 3:
                    dd = 7 - dd
                if dd > rad:
                    ok = False
                    break
            if ok:
                rem_dist = sum(min((p[ax] - center[ax]) % 7, (center[ax] - p[ax]) % 7) for ax in range(6) if ax not in fix_axes)
                inside.append((rem_dist + rng.uniform(0, 1.2), p))
        if len(inside) < 12:
            # Fallback: widen slightly to pick closest along slab metric
            inside = []
            for p in cur:
                d_fix = sum(min((p[ax] - center[ax]) % 7, (center[ax] - p[ax]) % 7) for ax in fix_axes)
                d_free = sum(min((p[ax] - center[ax]) % 7, (center[ax] - p[ax]) % 7) for ax in range(6) if ax not in fix_axes)
                inside.append((3.0 * d_fix + 0.5 * d_free + rng.uniform(0, 1.0), p))
        inside.sort(key=lambda x: x[0])
        rem_pts = [p for _, p in inside[:target_k]]
        rem_idx = [coords_to_idx(p) for p in rem_pts]

        # Temporarily remove rem_pts and collect freed vertices
        for p, idx in zip(rem_pts, rem_idx):
            in_s[idx] = False
            nb = ((np.array(p, dtype=np.int8)[None, :] + off3) % 7) @ p7
            blk[nb] -= 1
        freed = np.nonzero((~in_s) & (blk == 0))[0]
        # Cap free vertices <= 550 by keeping vertices most connected/closest to removed set
        while len(freed) > 550 and len(rem_pts) > 12:
            # Restore the farthest removed vertex
            p_back = rem_pts.pop()
            i_back = rem_idx.pop()
            in_s[i_back] = True
            nb = ((np.array(p_back, dtype=np.int8)[None, :] + off3) % 7) @ p7
            blk[nb] += 1
            freed = np.nonzero((~in_s) & (blk == 0))[0]

        n_free = len(freed)
        k_rem = len(rem_pts)
        k_rems.append(k_rem)
        if n_free > max_free:
            max_free = n_free

        if n_free <= k_rem or n_free > 550:
            # Restore
            for p, idx in zip(rem_pts, rem_idx):
                in_s[idx] = True
                nb = ((np.array(p, dtype=np.int8)[None, :] + off3) % 7) @ p7
                blk[nb] += 1
            continue

        # Build exact 2^6-clique rows induced on freed vertices
        f_coords = np.array([idx_to_coords(int(v)) for v in freed], dtype=np.int8)
        f_map = {int(v): i for i, v in enumerate(freed.tolist())}
        # For each freed vertex, only cliques whose anchor lies in (p - {0,1}^6) can contain >= 2 freed verts
        # Fast sparse build via dict of clique anchors -> list of free var indices
        clq_dict: dict[int, list[int]] = {}
        for vi in range(n_free):
            fc = f_coords[vi]
            ancs = ((fc[None, :] - offsets6) % 7) @ p7
            for a in ancs.tolist():
                clq_dict.setdefault(a, []).append(vi)
        rr, cc, dd = [], [], []
        rn = 0
        for members in clq_dict.values():
            if len(members) >= 2:
                for vi in members:
                    rr.append(rn)
                    cc.append(vi)
                    dd.append(1.0)
                rn += 1
        # Also ensure pairwise adjacency if any clique missed (no: 2^6 cliques cover EVERY edge of C_7^6!)
        A = coo_matrix((dd, (rr, cc)), shape=(rn, n_free)).tocsr() if rn > 0 else coo_matrix((0, n_free)).tocsr()
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("time_limit", time_limit)
        h.addVars(n_free, np.zeros(n_free), np.ones(n_free))
        h.changeColsIntegrality(n_free, np.arange(n_free, dtype=np.int32), np.ones(n_free, dtype=np.int32))
        h.changeColsCost(n_free, np.arange(n_free, dtype=np.int32), -np.ones(n_free))
        if rn > 0:
            h.addRows(rn, np.full(rn, -highspy.kHighsInf), np.ones(rn), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data)
        h.run()
        st = str(h.getModelStatus()).replace("HighsModelStatus.", "")
        statuses[st] = statuses.get(st, 0) + 1
        solved += 1
        sol = np.array(h.getSolution().col_value)
        chosen = [int(freed[i]) for i in range(n_free) if sol.size == n_free and sol[i] > 0.5]
        if len(chosen) > k_rem:
            # Verify chosen vertices form a valid IS before accepting!
            chosen_pts = [idx_to_coords(v) for v in chosen]
            rem_set = set(rem_idx)
            kept = [p for p in cur if coords_to_idx(p) not in rem_set]
            cand_all = kept + chosen_pts
            try:
                verify_independent_set(cand_all, 6)
                for v in chosen:
                    in_s[v] = True
                    nb = ((np.array(idx_to_coords(v), dtype=np.int8)[None, :] + off3) % 7) @ p7
                    blk[nb] += 1
                cur = cand_all
                gain = len(chosen) - k_rem
                gains += 1
                total_gain += gain
                print(f"    [slab cavity {ci+1}/{n_cavities}] +{gain} ({k_rem} -> {len(chosen)}, free={n_free}) => M={len(cur)}")
                continue
            except AssertionError:
                pass
        # Restore removed vertices
        for p, idx in zip(rem_pts, rem_idx):
            in_s[idx] = True
            nb = ((np.array(p, dtype=np.int8)[None, :] + off3) % 7) @ p7
            blk[nb] += 1

    return cur, {
        "n_attempted": n_cavities,
        "n_solved": solved,
        "gains": gains,
        "total_gain": total_gain,
        "max_free_verts": max_free,
        "mean_k_rem": round(sum(k_rems) / len(k_rems), 2) if k_rems else 0.0,
        "statuses": statuses,
    }


def main() -> None:
    t0 = time.time()
    compile_c()
    scratch = REPO_ROOT / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)

    print("=== Part 2A: Coprime 2D Abelian Beatty Sweep near theta_7^6 = 1,333.6 ===")
    sweep_results = []
    # 1. Always evaluate exact Move 144 13x103 champion seed first
    pts_m144 = eval_beatty2d_points(M144_13X103["N1"], M144_13X103["N2"], M144_13X103["a"], M144_13X103["b"], M144_13X103["phi"])
    mis_m144, st_m144 = solve_sparse_mis_highs(pts_m144, 6, time_limit=4.0)
    verify_independent_set(mis_m144, 6)
    init_p = scratch / "m146_init_m144.txt"
    out_p = scratch / "m146_out_tmp.txt"
    write_init_file(init_p, mis_m144)
    scr_m144 = run_c_fast_bls(str(init_p), out_p, 4.0, 14600)
    pts_scr = read_witness_file(out_p, 6)
    verify_independent_set(pts_scr, 6)
    sweep_results.append({
        "label": "2D_13x103_M144",
        "N1": 13, "N2": 103, "N": 1339,
        "uniq": len(pts_m144), "mis": len(mis_m144), "mis_status": st_m144,
        "a": M144_13X103["a"], "b": M144_13X103["b"], "phi": M144_13X103["phi"],
        "screen_bls_M": scr_m144["best_M"], "screen_steps": scr_m144["steps"],
        "screen_sps": scr_m144["steps_per_sec"], "screen_imp_23": scr_m144["imp_23"],
    })
    print(f"  [M144] 13x103: uniq={len(pts_m144)} mis={len(mis_m144)} ({st_m144}) -> 4s fast_bls={scr_m144['best_M']} ({scr_m144['steps_per_sec']:.0f} steps/s)")

    # 2. Fresh SA across all 12 coprime 2D Beatty pairs
    sa_candidates = []
    for idx_p, (n1, n2) in enumerate(COPRIME_PAIRS):
        sa = run_c_beatty2d_sa(n1, n2, 15000, 146100 + idx_p)
        pts = eval_beatty2d_points(n1, n2, sa["a"], sa["b"], sa["phi"])
        mis, mst = solve_sparse_mis_highs(pts, 6, time_limit=4.0)
        verify_independent_set(mis, 6)
        rec = {
            "label": f"2D_{n1}x{n2}_SA",
            "N1": n1, "N2": n2, "N": n1 * n2,
            "uniq": len(pts), "edges": sa["edges"], "proxy": sa["proxy"],
            "mis": len(mis), "mis_status": mst,
            "a": sa["a"], "b": sa["b"], "phi": sa["phi"],
            "screen_bls_M": None, "screen_steps": None, "screen_sps": None, "screen_imp_23": None,
        }
        sa_candidates.append((rec, mis))
        print(f"  [SA]   {n1:2d}x{n2:3d} (N={n1*n2}): uniq={len(pts)} edges={sa['edges']} mis={len(mis)} ({mst})")

    # Screen top 6 distinct pairs (by MIS) with 4.0s fast_bls
    sa_candidates.sort(key=lambda x: -x[0]["mis"])
    for rec, mis in sa_candidates[:6]:
        ip = scratch / f"m146_init_{rec['label']}.txt"
        write_init_file(ip, mis)
        scr = run_c_fast_bls(str(ip), out_p, 4.0, 146200 + rec["N1"] * 31 + rec["N2"])
        pts_s = read_witness_file(out_p, 6)
        verify_independent_set(pts_s, 6)
        rec["screen_bls_M"] = scr["best_M"]
        rec["screen_steps"] = scr["steps"]
        rec["screen_sps"] = scr["steps_per_sec"]
        rec["screen_imp_23"] = scr["imp_23"]
        print(f"  [4s]   {rec['label']:14s}: mis={rec['mis']} -> 4s fast_bls={scr['best_M']} ({scr['steps_per_sec']:.0f} steps/s, imp23={scr['imp_23']})")
    sweep_results.extend([rec for rec, _ in sa_candidates])

    print("\n=== Part 2B: 4 Deep 30s Fast-BLS Trajectories (~11M steps/seed) ===")
    # Select seeds: (1) M144 13x103 A, (2) M144 13x103 B, (3) top #2 coprime 2D, (4) top #3 (or RANDOM if < 3 > 1040)
    screened_sa = sorted(
        [(r, m) for r, m in sa_candidates if r["screen_bls_M"] is not None],
        key=lambda x: (-x[0]["screen_bls_M"], -x[0]["mis"]),
    )
    deep_specs = [
        ("2D_13x103_M144_seedA", str(init_p), 14601),
        ("2D_13x103_M144_seedB", str(init_p), 14602),
    ]
    used_pairs = {(13, 103)}
    added_extra = 0
    for rec, mis in screened_sa:
        if (rec["N1"], rec["N2"]) in used_pairs:
            continue
        if rec["screen_bls_M"] > 1040:
            ip = scratch / f"m146_init_{rec['label']}.txt"
            deep_specs.append((rec["label"], str(ip), 14603 + added_extra))
            used_pairs.add((rec["N1"], rec["N2"]))
            added_extra += 1
            if len(deep_specs) == 4:
                break
    # Also fill with next-best distinct SA seed if > 1040 yielded < 2 extras (wait: plan says RANDOM if < 3 exceed 1,040)
    while len(deep_specs) < 4:
        deep_specs.append((f"RANDOM_cold_{len(deep_specs)+1}", "RANDOM", 14610 + len(deep_specs)))

    deep_runs = []
    overall_best_pts: list[tuple[int, ...]] = []
    overall_best_label = ""
    for lbl, iarg, sd in deep_specs:
        op = scratch / f"m146_deep_{lbl}.txt"
        res = run_c_fast_bls(iarg, op, 30.0, sd)
        pts_w = read_witness_file(op, 6)
        verify_independent_set(pts_w, 6)
        anat = anatomy_summary(lbl, pts_w)
        rec = {
            "label": lbl,
            "seed": sd,
            "init_M": res["init_M"],
            "best_M": res["best_M"],
            "steps": res["steps"],
            "elapsed": res["elapsed"],
            "steps_per_sec": res["steps_per_sec"],
            "imp_23": res["imp_23"],
            "kicks": res["kicks"],
            "max_span": res["max_span"],
            "trajectory": res["trajectory"],
            "anatomy": anat,
        }
        deep_runs.append(rec)
        print(
            f"  [30s] {lbl:22s}: {res['init_M']:4d} -> {res['best_M']:4d} "
            f"({res['steps']:,} steps, {res['steps_per_sec']:.0f}/s, span={res['max_span']}, "
            f"V6={anat['V_6']:.5f}, R2={anat['R2_mult_Ic']:.5f}, wt/d={anat['wt_over_d']:.4f})"
        )
        if len(pts_w) > len(overall_best_pts):
            overall_best_pts = pts_w
            overall_best_label = lbl

    print(f"\n=== Part 2C: 15 Anisotropic 3D/4D Tubular Slab-Cavity HiGHS MILPs on {overall_best_label} (M={len(overall_best_pts)}) ===")
    cav_pts, cav_stats = run_anisotropic_slab_cavities(overall_best_pts, n_cavities=15, time_limit=2.0, seed=146)
    verify_independent_set(cav_pts, 6)
    final_anat = anatomy_summary(f"{overall_best_label}_after_slabs", cav_pts)
    print(f"  Slab cavities: {cav_stats} -> final M={len(cav_pts)} (rate={len(cav_pts)**(1/6):.6f})")

    overall_best_M = len(cav_pts)
    saved_witness = None
    if overall_best_M > 1120:
        wpath = CAMP_DIR / "data" / f"d6_M{overall_best_M}_witness.json"
        wpath.write_text(json.dumps({"M": overall_best_M, "label": overall_best_label, "pts": [list(p) for p in cav_pts]}) + "\n")
        saved_witness = str(wpath.relative_to(REPO_ROOT))
        print(f"  [NEW >1120!] Saved witness -> {saved_witness}")

    # Clean transient scratch files created by Track 2
    for fp in scratch.glob("m146_*.txt"):
        fp.unlink()

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "theta7_pow6": round(THETA7_POW6, 4),
        "ocean_pow6": round(OCEAN_POW6, 4),
        "part_2a_coprime_2d_sweep": sweep_results,
        "part_2b_deep_30s_runs": deep_runs,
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
        "beat_1120": overall_best_M > 1120,
        "beat_ocean_1198": overall_best_M >= 1198,
        "saved_witness": saved_witness,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 2 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
