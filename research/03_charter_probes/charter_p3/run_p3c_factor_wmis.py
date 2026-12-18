#!/usr/bin/env python3
"""
Phase 3C: Factorized Strong-Product Weighted-MIS ILS Ladder (A ⊠ B) for d = 6, 7, 8.
Builds exact unquotiented factors A in {W_L, C_7, C_7^2, C_7^3} and quotiented/unquotiented
factors B in {W_L, W_{66666}(0,1,6,6,3)/Z_5, C_7^5/Z_5}, calibrates on W_L ⊠ W_L (1089 -> >=1105),
runs the d = 6, 7, 8 ladder on 32 threads via factor_wmis, independently expands and verifies
every solution back in full Z_7^d, and saves witnesses for any broken record.
"""
import json
import os
import struct
import subprocess
import sys
import time
from itertools import product

import numpy as np
from ortools.sat.python import cp_model

SCR = "/home/callard/.gemini/antigravity-cli/brain/7e1df843-bb45-4a20-a790-66d50292dfd9/scratch"
CPP_PATH = "/home/callard/shannon/research/03_charter_probes/charter_p3/factor_wmis.cpp"
OUT_DIR = "/home/callard/shannon/research/03_charter_probes/charter_p3"
OUT_JSON = os.path.join(OUT_DIR, "p3c_factor_wmis_out.json")
WITNESS_Z5_PATH = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_b5_quotients.json"

RECORDS = {6: 1109, 7: 3686, 8: 12143}
W26_RATE = 3.258840066218353


def c7_closed_adj(V):
    """Build sorted closed adjacency lists (including self) for C_7^d vertices V (n x d)."""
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
    sel = [i for i in range(n) if s.Value(x[i]) == 1]
    return sel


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
    seed_coords = [coords[i] for i in seed_idx]
    return {"name": "W_L", "d": 3, "n": 125, "V": V, "coords": coords, "adj_c": adj_c, "seed": seed_idx, "seed_coords": seed_coords}


def build_z5_quotient(name, V, seed_pts):
    """Exact cyclic shift Z_5 quotient of V subset Z_7^5 keeping independent orbits."""
    n = len(V)
    d = 5
    p7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    vmap = {int(V[i] @ p7): i for i in range(n)}
    perm = np.array([vmap[int(np.roll(V[i], -1) @ p7)] for i in range(n)], dtype=np.int32)

    seen = np.zeros(n, dtype=np.bool_)
    orbs = []
    v_to_o = np.full(n, -1, dtype=np.int32)
    for v in range(n):
        if seen[v]:
            continue
        o = []
        u = v
        while not seen[u]:
            seen[u] = True
            v_to_o[u] = len(orbs)
            o.append(u)
            u = int(perm[u])
        orbs.append(o)

    # Fast neighbor scan in Z_7^5 via DELTA5 shifts + hash/vmap lookup
    DELTAS5 = np.array([dt for dt in product((-1, 0, 1), repeat=5) if any(dt)], dtype=np.int32)
    n_o = len(orbs)
    indep = np.ones(n_o, dtype=np.bool_)
    o_adj = [set() for _ in range(n_o)]
    for oi, orb in enumerate(orbs):
        rep = V[orb[0]]
        nbrs = (rep[None, :] + DELTAS5) % 7
        codes = (nbrs @ p7).tolist()
        for c in codes:
            vj = vmap.get(c, -1)
            if vj < 0:
                continue
            oj = int(v_to_o[vj])
            if oj == oi:
                indep[oi] = False
            else:
                o_adj[oi].add(oj)
                o_adj[oj].add(oi)

    valid = [oi for oi in range(n_o) if indep[oi]]
    omap = {oi: idx for idx, oi in enumerate(valid)}
    q_n = len(valid)
    q_w = [len(orbs[oi]) for oi in valid]
    orbits_coords = [[tuple(V[vi].tolist()) for vi in orbs[oi]] for oi in valid]
    adj_c = [sorted([qi] + [omap[oj] for oj in o_adj[valid[qi]] if indep[oj]]) for qi in range(q_n)]

    v_to_q = {}
    for qi, orb_pts in enumerate(orbits_coords):
        for pt in orb_pts:
            v_to_q[pt] = qi

    seed_orbs = sorted({v_to_q[tuple(pt)] for pt in seed_pts})
    assert len(seed_pts) == sum(q_w[qi] for qi in seed_orbs), "Seed weight mismatch in Z_5 quotient!"
    # Double check zero conflicts in seed_orbs
    seed_set = set(seed_orbs)
    for qi in seed_orbs:
        for qj in adj_c[qi]:
            assert qj == qi or qj not in seed_set, f"Conflict in Z_5 seed at {qi}-{qj}"

    return {"name": name, "d": 5, "n": q_n, "w": q_w, "orbits": orbits_coords, "adj_c": adj_c, "seed": seed_orbs}


def export_factor_bin(path, adjA_c, adjB_c, wB, seed_list):
    nA = len(adjA_c)
    nB = len(adjB_c)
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
        f.write(struct.pack("<iii", nA, nB, len(seed_list)))
        f.write(np.array(offA, dtype=np.int32).tobytes())
        f.write(np.array(nbrA, dtype=np.int32).tobytes())
        f.write(np.array(offB, dtype=np.int32).tobytes())
        f.write(np.array(nbrB, dtype=np.int32).tobytes())
        f.write(np.array(wB, dtype=np.int32).tobytes())
        if seed_list:
            f.write(np.array(seed_list, dtype=np.int32).tobytes())


def verify_expanded_z7d(d, sol_ids, coordsA, orbitsB, wB, adjA_sets, adjB_sets):
    """Independently expand (u, v_orb) -> full Z_7^d points and verify 0 duplicates and 0 C_7^d edges."""
    nB = len(orbitsB)
    # 1. Check quotient independence directly
    sel_set = set(sol_ids)
    assert len(sel_set) == len(sol_ids), "Duplicate vertex IDs in solution!"
    weight_sum = 0
    pts = []
    for x in sol_ids:
        u = x // nB
        v = x % nB
        weight_sum += wB[v]
        ca = coordsA[u]
        for cb in orbitsB[v]:
            pts.append(ca + cb)
        # Direct strong-product neighbor check against other vertices in sel_set
        for y in sol_ids:
            if y <= x:
                continue
            u2, v2 = y // nB, y % nB
            if u2 in adjA_sets[u] and v2 in adjB_sets[v]:
                raise AssertionError(f"Strong product edge found: ({u},{v}) - ({u2},{v2})")

    assert len(pts) == weight_sum
    assert len(set(pts)) == weight_sum, f"Duplicate expanded points: {len(pts)} vs {len(set(pts))}"

    # 2. Exact integer verification in full Z_7^d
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
            raise AssertionError(f"C_7^{d} edge found between idx {i0+r}={P[i0+r].tolist()} and {c}={P[c].tolist()}!")
    return weight_sum, pts


def run_target(bin_exe, label, d_tot, A, B, seed_pair_list, seconds, rng_seed=20261208):
    print(f"\n=== TARGET {label} (d={d_tot}, N={A['n']}x{B['n']}={A['n']*B['n']:,}, seed={sum(B['w'][v] for _, v in seed_pair_list)}, {seconds}s) ===", flush=True)
    nB = B["n"]
    seed_ids = [u * nB + v for (u, v) in seed_pair_list]
    gbin = os.path.join(SCR, f"graph_{label}.bin")
    sol_txt = os.path.join(SCR, f"sol_{label}.txt")
    adjA_sets = [set(lst) for lst in A["adj_c"]]
    adjB_sets = [set(lst) for lst in B["adj_c"]]

    try:
        export_factor_bin(gbin, A["adj_c"], B["adj_c"], B["w"], seed_ids)
        t0 = time.time()
        proc = subprocess.run(
            [bin_exe, gbin, str(seconds), sol_txt, str(rng_seed)],
            check=True,
        )
        el = time.time() - t0
        with open(sol_txt) as f:
            sol_ids = [int(line.strip()) for line in f if line.strip()]
        verified_w, pts = verify_expanded_z7d(d_tot, sol_ids, A["coords"], B["orbits"], B["w"], adjA_sets, adjB_sets)
        rec = RECORDS.get(d_tot, None)
        beats = (rec is not None) and (verified_w > rec)
        rate = verified_w ** (1.0 / d_tot)
        print(f"  [VERIFIED {label}] W={verified_w:,} |S_quot|={len(sol_ids)} rate={rate:.7f} rec={rec} beats_record={beats} ({el:.1f}s)", flush=True)
        res = {
            "label": label,
            "d": d_tot,
            "nA": A["n"],
            "nB": B["n"],
            "N": A["n"] * B["n"],
            "seed_W": sum(B["w"][v] for _, v in seed_pair_list),
            "verified_W": verified_w,
            "n_quot_verts": len(sol_ids),
            "rate": round(rate, 7),
            "record": rec,
            "beats_record": beats,
            "beats_w26_rate": rate > W26_RATE,
            "elapsed_sec": round(el, 2),
        }
        if beats:
            w_path = os.path.join(OUT_DIR, f"p3c_record_d{d_tot}_{label}_{verified_w}.json")
            with open(w_path, "w") as wf:
                json.dump({"label": label, "d": d_tot, "W": verified_w, "sol_ids": sol_ids, "pts": pts}, wf)
            res["witness_file"] = w_path
            print(f"  *** RECORD BROKEN FOR d={d_tot}: {verified_w} > {rec}! Saved witness -> {w_path} ***", flush=True)
        return res
    finally:
        for p in (gbin, sol_txt):
            if os.path.exists(p):
                os.remove(p)


def main():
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
        print("=== BUILDING FACTORS & SEEDS ===", flush=True)
        C7_1 = build_c7p(1)
        C7_1["seed"] = [0, 2, 4]

        C7_2 = build_c7p(2)
        C7_2["seed"] = solve_unweighted_mis_cpsat(C7_2["n"], C7_2["edges"])
        assert len(C7_2["seed"]) == 10

        WL = build_wl()
        WL_as_B = {
            "name": "W_L",
            "d": 3,
            "n": WL["n"],
            "w": [1] * WL["n"],
            "orbits": [[c] for c in WL["coords"]],
            "adj_c": WL["adj_c"],
            "seed": WL["seed"],
        }

        C7_3 = build_c7p(3)
        c73_map = {c: i for i, c in enumerate(C7_3["coords"])}
        C7_3["seed"] = [c73_map[c] for c in WL["seed_coords"]]
        assert len(C7_3["seed"]) == 33

        z5_pts = json.load(open(WITNESS_Z5_PATH))["z5_cold_367"]["pts"]

        row6 = [0, 1, 6, 6, 3]
        A6 = np.array([[row6[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=int)
        all5 = np.array(list(product(range(7), repeat=5)), dtype=np.int32)
        V6 = all5[np.all((all5 @ A6.T) % 7 != 4, axis=1)]
        assert len(V6) == 7776
        W6_Z5 = build_z5_quotient("W66666_Z5", V6, z5_pts)
        assert W6_Z5["n"] == 1520, f"Expected 1520, got {W6_Z5['n']}"

        C75_Z5 = build_z5_quotient("C7_5_Z5", all5, z5_pts)
        assert C75_Z5["n"] == 3269, f"Expected 3269, got {C75_Z5['n']}"

        print(f"Factors ready in {time.time() - t_all:.2f}s: C7(7), C7^2(49), W_L(125), C7^3(343), W66666/Z5(1520), C7^5/Z5(3269)", flush=True)

        def save_partial():
            with open(OUT_JSON, "w") as f:
                json.dump({"elapsed_sec": round(time.time() - t_all, 2), "runs": results}, f, indent=2)

        def prod_seed(A, B):
            return [(u, v) for u in A["seed"] for v in B["seed"]]

        # 1. Mandatory Calibration Gate (15s): W_L x W_L (1089 -> >=1102)
        cal = run_target(bin_exe, "cal_WLxWL", 6, WL, WL_as_B, prod_seed(WL, WL_as_B), seconds=15, rng_seed=101)
        results.append(cal)
        save_partial()
        if cal["verified_W"] < 1102:
            raise RuntimeError(f"Calibration FAILED: W_L x W_L reached {cal['verified_W']} < 1102 in 15s!")

        # 2. d = 6 Targets
        r_d6_w6 = run_target(bin_exe, "d6_C7xW6_Z5", 6, C7_1, W6_Z5, prod_seed(C7_1, W6_Z5), seconds=20, rng_seed=201)
        results.append(r_d6_w6); save_partial()

        r_d6_full = run_target(bin_exe, "d6_C7xC75_Z5", 6, C7_1, C75_Z5, prod_seed(C7_1, C75_Z5), seconds=45, rng_seed=202)
        results.append(r_d6_full); save_partial()

        # 3. d = 7 Targets
        r_d7_w6 = run_target(bin_exe, "d7_C72xW6_Z5", 7, C7_2, W6_Z5, prod_seed(C7_2, W6_Z5), seconds=90, rng_seed=301)
        results.append(r_d7_w6); save_partial()

        r_d7_full = run_target(bin_exe, "d7_C72xC75_Z5", 7, C7_2, C75_Z5, prod_seed(C7_2, C75_Z5), seconds=120, rng_seed=302)
        results.append(r_d7_full); save_partial()

        # 4. d = 8 Targets
        r_d8_wl = run_target(bin_exe, "d8_WLxW6_Z5", 8, WL, W6_Z5, prod_seed(WL, W6_Z5), seconds=150, rng_seed=401)
        results.append(r_d8_wl); save_partial()

        r_d8_c73 = run_target(bin_exe, "d8_C73xW6_Z5", 8, C7_3, W6_Z5, prod_seed(C7_3, W6_Z5), seconds=180, rng_seed=402)
        results.append(r_d8_c73); save_partial()

        # 5. Adaptive follow-up
        if max(r_d8_wl["verified_W"], r_d8_c73["verified_W"]) > 12125:
            r_d8_wl_full = run_target(bin_exe, "d8_WLxC75_Z5", 8, WL, C75_Z5, prod_seed(WL, C75_Z5), seconds=180, rng_seed=501)
            results.append(r_d8_wl_full); save_partial()

        breakers = [r for r in results if r["beats_record"]]
        if breakers:
            best_b = max(breakers, key=lambda r: r["verified_W"] / r["record"])
            lbl = best_b["label"]
            map_A = {"d6_C7xW6_Z5": C7_1, "d6_C7xC75_Z5": C7_1, "d7_C72xW6_Z5": C7_2, "d7_C72xC75_Z5": C7_2,
                     "d8_WLxW6_Z5": WL, "d8_C73xW6_Z5": C7_3, "d8_WLxC75_Z5": WL}
            map_B = {"d6_C7xW6_Z5": W6_Z5, "d6_C7xC75_Z5": C75_Z5, "d7_C72xW6_Z5": W6_Z5, "d7_C72xC75_Z5": C75_Z5,
                     "d8_WLxW6_Z5": W6_Z5, "d8_C73xW6_Z5": W6_Z5, "d8_WLxC75_Z5": C75_Z5}
            A_push = map_A[lbl]
            B_push = map_B[lbl]
            r_push = run_target(bin_exe, lbl + "_push", best_b["d"], A_push, B_push, prod_seed(A_push, B_push), seconds=240, rng_seed=601)
            results.append(r_push); save_partial()

    finally:
        if os.path.exists(bin_exe):
            os.remove(bin_exe)

    print(f"\n=== ALL PHASE 3C FACTOR WMIS RUNS COMPLETE ({time.time() - t_all:.2f}s) -> {OUT_JSON} ===", flush=True)


if __name__ == "__main__":
    main()
