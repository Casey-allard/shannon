#!/usr/bin/env python3
"""
Phase 4A Step 2: Unquotiented A ⊠ W_{55555} (w = [1, 1]) Superfluid Strike (d = 6, 7, 8).
Reuses factor_wmis.cpp (Factorized Min-Conflict Superfluid Tabu) with zero Z_5 quotient on W_{55555}
(3,125v, avg deg 37.64, exact 367-IS seed), preserving full diagonal (A, B) shearing freedom.
"""
import json
import os
import struct
import subprocess
import time
from itertools import product

import numpy as np
from ortools.sat.python import cp_model

SCR = "/home/callard/.gemini/antigravity-cli/brain/7e1df843-bb45-4a20-a790-66d50292dfd9/scratch"
CPP_PATH = "/home/callard/shannon/research/03_charter_probes/charter_p3/factor_wmis.cpp"
OUT_DIR = "/home/callard/shannon/research/03_charter_probes/charter_p4"
OUT_JSON = os.path.join(OUT_DIR, "p4a_unq_w55555_out.json")

W5_META = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds/c7_5_W55555_3125v.meta.json"
W5_SEED_TXT = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/witness_wa_s23_d5_W55555_cold.txt"

RECORDS = {6: 1109, 7: 3686, 8: 12143}
W26_RATE = 3.258840066218353


def c7_closed_adj(V):
    n = len(V)
    adj_c = [[] for _ in range(n)]
    edges = []
    for i in range(n):
        adj_c[i].append(i)
        if i + 1 < n:
            diff = (V[i + 1:] - V[i]) % 7
            cd = np.minimum(diff, 7 - diff)
            nbrs = np.nonzero(np.all(cd <= 1, axis=1))[0] + (i + 1)
            for j in nbrs.tolist():
                adj_c[i].append(j)
                adj_c[j].append(i)
                edges.append((i, j))
    adj_c = [sorted(lst) for lst in adj_c]
    return adj_c, edges


def solve_unweighted_mis_cpsat(n, edges, max_s=15.0):
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for u, v in edges:
        m.Add(x[u] + x[v] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = max_s
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL, f"CP-SAT not optimal: {s.StatusName(st)}"
    return [i for i in range(n) if s.Value(x[i]) == 1]


def build_c7p(d):
    V = np.array(list(product(range(7), repeat=d)), dtype=np.int32)
    adj_c, edges = c7_closed_adj(V)
    coords = [tuple(row.tolist()) for row in V]
    return {"name": f"C_7^{d}" if d > 1 else "C_7", "d": d, "n": len(V), "V": V, "coords": coords, "adj_c": adj_c, "edges": edges}


def build_wl():
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    pts = [
        p for p in product(range(7), repeat=3)
        if all((M_L[r, 0] * p[0] + M_L[r, 1] * p[1] + M_L[r, 2] * p[2]) % 7 in (0, 1, 2, 5, 6) for r in range(3))
    ]
    V = np.array(pts, dtype=np.int32)
    assert len(V) == 125
    adj_c, edges = c7_closed_adj(V)
    seed_idx = solve_unweighted_mis_cpsat(len(V), edges)
    assert len(seed_idx) == 33
    coords = [tuple(row.tolist()) for row in V]
    return {"name": "W_L", "d": 3, "n": 125, "V": V, "coords": coords, "adj_c": adj_c, "seed": seed_idx}


def build_unq_w55555():
    m5 = json.load(open(W5_META))
    V5 = np.array(m5["vertices"], dtype=np.int32)
    assert len(V5) == 3125
    adj_c, edges = c7_closed_adj(V5)
    assert len(edges) == m5["n_edges"], f"Expected {m5['n_edges']} edges, got {len(edges)}"
    coords = [tuple(row.tolist()) for row in V5]
    vmap = {c: i for i, c in enumerate(coords)}

    seed_pts = [tuple(map(int, line.split())) for line in open(W5_SEED_TXT) if line.strip()]
    assert len(seed_pts) == 367 and len(set(seed_pts)) == 367
    seed_idx = [vmap[pt] for pt in seed_pts]
    adj_sets = [set(lst) for lst in adj_c]
    seed_set = set(seed_idx)
    for u in seed_idx:
        for v in adj_sets[u]:
            assert v == u or v not in seed_set, f"Conflict inside W55555 seed: {u}-{v}"

    return {
        "name": "W_55555_unq",
        "d": 5,
        "n": 3125,
        "w": [1] * 3125,
        "orbits": [[c] for c in coords],
        "adj_c": adj_c,
        "seed": sorted(seed_idx),
    }


def export_factor_bin(path, adjA_c, adjB_c, wB, seed_list):
    offA = [0]
    nbrA = []
    for lst in adjA_c:
        nbrA.extend(lst)
        offA.append(len(nbrA))
    offB = [0]
    nbrB = []
    for lst in adjB_c:
        nbrB.extend(lst)
        offB.append(len(nbrB))
    with open(path, "wb") as f:
        f.write(struct.pack("<iii", len(adjA_c), len(adjB_c), len(seed_list)))
        f.write(np.array(offA, dtype=np.int32).tobytes())
        f.write(np.array(nbrA, dtype=np.int32).tobytes())
        f.write(np.array(offB, dtype=np.int32).tobytes())
        f.write(np.array(nbrB, dtype=np.int32).tobytes())
        f.write(np.array(wB, dtype=np.int32).tobytes())
        if seed_list:
            f.write(np.array(seed_list, dtype=np.int32).tobytes())


def verify_expanded_z7d(d, sol_ids, coordsA, orbitsB, wB, adjA_sets, adjB_sets):
    nB = len(orbitsB)
    sel_set = set(sol_ids)
    assert len(sel_set) == len(sol_ids), "Duplicate vertex IDs!"
    weight_sum = 0
    pts = []
    for x in sol_ids:
        u, v = x // nB, x % nB
        weight_sum += wB[v]
        ca = coordsA[u]
        for cb in orbitsB[v]:
            pts.append(ca + cb)
        for y in sol_ids:
            if y <= x:
                continue
            u2, v2 = y // nB, y % nB
            if u2 in adjA_sets[u] and v2 in adjB_sets[v]:
                raise AssertionError(f"Product edge: ({u},{v}) - ({u2},{v2})")

    assert len(pts) == weight_sum
    assert len(set(pts)) == weight_sum, f"Duplicate expanded points: {len(pts)} vs {len(set(pts))}"

    P = np.array(pts, dtype=np.int8)
    assert P.shape == (weight_sum, d)
    chunk = 64
    for i0 in range(0, weight_sum, chunk):
        i1 = min(weight_sum, i0 + chunk)
        diff = (P[None, :, :] - P[i0:i1, None, :]) % 7
        adj = np.all((diff <= 1) | (diff == 6), axis=2)
        for k in range(i1 - i0):
            adj[k, i0 + k] = False
        if np.any(adj):
            r, c = np.argwhere(adj)[0]
            raise AssertionError(f"C_7^{d} edge between {P[i0+r].tolist()} and {P[c].tolist()}!")
    return weight_sum, pts


def run_target(bin_exe, label, d_tot, A, B, seed_pair_list, seconds, rng_seed):
    nB = B["n"]
    seed_ids = [u * nB + v for (u, v) in seed_pair_list]
    print(f"\n=== TARGET {label} (d={d_tot}, N={A['n']}x{nB}={A['n']*nB:,}, seed={len(seed_ids)}, {seconds}s) ===", flush=True)
    gbin = os.path.join(SCR, f"graph_{label}.bin")
    sol_txt = os.path.join(SCR, f"sol_{label}.txt")
    adjA_sets = [set(lst) for lst in A["adj_c"]]
    adjB_sets = [set(lst) for lst in B["adj_c"]]

    try:
        export_factor_bin(gbin, A["adj_c"], B["adj_c"], B["w"], seed_ids)
        t0 = time.time()
        subprocess.run([bin_exe, gbin, str(seconds), sol_txt, str(rng_seed)], check=True)
        el = time.time() - t0
        with open(sol_txt) as f:
            sol_ids = [int(line.strip()) for line in f if line.strip()]
        verified_w, pts = verify_expanded_z7d(d_tot, sol_ids, A["coords"], B["orbits"], B["w"], adjA_sets, adjB_sets)
        rec = RECORDS[d_tot]
        beats = verified_w > rec
        rate = verified_w ** (1.0 / d_tot)
        print(f"  [VERIFIED {label}] W={verified_w:,} rate={rate:.7f} rec={rec} beats_record={beats} ({el:.1f}s)", flush=True)
        res = {
            "label": label,
            "d": d_tot,
            "nA": A["n"],
            "nB": nB,
            "N": A["n"] * nB,
            "seed_W": len(seed_ids),
            "verified_W": verified_w,
            "rate": round(rate, 7),
            "record": rec,
            "beats_record": beats,
            "beats_w26_rate": rate > W26_RATE,
            "elapsed_sec": round(el, 2),
        }
        if beats:
            w_path = os.path.join(OUT_DIR, f"p4a_record_d{d_tot}_{label}_{verified_w}.json")
            with open(w_path, "w") as wf:
                json.dump({"label": label, "d": d_tot, "W": verified_w, "sol_ids": sol_ids, "pts": pts}, wf)
            res["witness_file"] = w_path
            print(f"  *** RECORD BROKEN FOR d={d_tot}: {verified_w} > {rec}! Saved -> {w_path} ***", flush=True)
        return res
    finally:
        for p in (gbin, sol_txt):
            if os.path.exists(p):
                os.remove(p)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(SCR, exist_ok=True)
    bin_exe = os.path.join(SCR, "factor_wmis")
    t_all = time.time()

    print("=== COMPILING factor_wmis.cpp (32-Thread OpenMP) ===", flush=True)
    subprocess.run([
        "g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", "-Wall", "-Wextra",
        CPP_PATH, "-o", bin_exe,
    ], check=True)

    results = []
    try:
        print("=== BUILDING UNQUOTIENTED FACTORS ===", flush=True)
        C7_1 = build_c7p(1)
        C7_1["seed"] = [0, 2, 4]
        C7_2 = build_c7p(2)
        C7_2["seed"] = solve_unweighted_mis_cpsat(C7_2["n"], C7_2["edges"])
        assert len(C7_2["seed"]) == 10
        WL = build_wl()
        W5_unq = build_unq_w55555()
        print(f"Factors ready in {time.time() - t_all:.2f}s: C7(7), C7^2(49), W_L(125), W_55555_unq(3125, seed=367)", flush=True)

        def save_partial():
            with open(OUT_JSON, "w") as f:
                json.dump({"elapsed_sec": round(time.time() - t_all, 2), "runs": results}, f, indent=2)

        def prod_seed(A, B):
            return [(u, v) for u in A["seed"] for v in B["seed"]]

        r6 = run_target(bin_exe, "d6_C7xW55555", 6, C7_1, W5_unq, prod_seed(C7_1, W5_unq), seconds=60, rng_seed=701)
        results.append(r6); save_partial()

        r7 = run_target(bin_exe, "d7_C72xW55555", 7, C7_2, W5_unq, prod_seed(C7_2, W5_unq), seconds=150, rng_seed=702)
        results.append(r7); save_partial()

        r8 = run_target(bin_exe, "d8_WLxW55555", 8, WL, W5_unq, prod_seed(WL, W5_unq), seconds=240, rng_seed=703)
        results.append(r8); save_partial()

        # Conditional adaptive push (240s) on winning target if any crosses breakout threshold
        candidates = []
        if r6["verified_W"] > 1106:
            candidates.append((r6["verified_W"] / r6["seed_W"], r6, C7_1))
        if r7["verified_W"] > 3675:
            candidates.append((r7["verified_W"] / r7["seed_W"], r7, C7_2))
        if r8["verified_W"] > 12125:
            candidates.append((r8["verified_W"] / r8["seed_W"], r8, WL))

        if candidates:
            candidates.sort(key=lambda t: t[0], reverse=True)
            _, win_r, A_win = candidates[0]
            r_push = run_target(bin_exe, win_r["label"] + "_push", win_r["d"], A_win, W5_unq, prod_seed(A_win, W5_unq), seconds=240, rng_seed=801)
            results.append(r_push); save_partial()

    finally:
        if os.path.exists(bin_exe):
            os.remove(bin_exe)

    print(f"\n=== ALL PHASE 4A UNQUOTIENTED W55555 RUNS COMPLETE ({time.time() - t_all:.2f}s) -> {OUT_JSON} ===", flush=True)


if __name__ == "__main__":
    main()
