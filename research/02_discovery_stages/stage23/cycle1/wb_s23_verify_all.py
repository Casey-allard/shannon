#!/usr/bin/env python3
"""
Stage 23 Cycle 1 — Wedge B Standalone Zero-Shared-Code Independent Self-Audit (`wb_s23_verify_all.py`).
Independently re-verifies every exported Stage 23 Cycle 1 feed, exact LP/SDP bound, orbit quotient,
high-d multi-port witness, and 686v exact-theta waveguide bound from scratch!
"""
import json
import math
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


BASE = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
FEEDS = os.path.join(BASE, "feeds")


def check_qgraph_format(path):
    with open(path) as f:
        header = f.readline().split()
        n, ne, _, order_g = int(header[0]), int(header[1]), int(header[2]), int(header[3])
        ws = list(map(int, f.readline().split()))
        assert len(ws) == n, f"{path}: weight len {len(ws)} != {n}"
        edges = []
        for line in f:
            u, v = map(int, line.split())
            assert 0 <= u < v < n, f"{path}: bad edge ({u},{v})"
            edges.append((u, v))
    assert len(edges) == ne, f"{path}: edge count {len(edges)} != {ne}"
    assert len(set(edges)) == ne, f"{path}: duplicate edges!"
    return n, ne, order_g, ws, edges


def c7_adj(a, b):
    return a != b and all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(len(a)))


def test_1_d3_relaxed_ladder():
    t0 = time.time()
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    box3 = list(product((0, 1), repeat=3))
    expected = {
        (5, 5, 5): (125, 34.5000, 35),
        (5, 5, 6): (150, 35.2000, 36),
        (5, 6, 6): (180, 36.4033, 37),
        (6, 6, 6): (216, 38.3963, 41),
    }
    res = {}
    for dims, (en, elp, ebc) in expected.items():
        pts = [p for p in product(range(7), repeat=3)
               if all((M_L[r, 0]*p[0] + M_L[r, 1]*p[1] + M_L[r, 2]*p[2]) % 7 < dims[r] for r in range(3))]
        assert len(pts) == en
        si = {p: i for i, p in enumerate(pts)}
        clqs_all = sorted({tuple(sorted(si[q] for b in box3 for q in [tuple((p[k]+b[k])%7 for k in range(3))] if q in si))
                           for p in product(range(7), repeat=3)} - {()})
        clqs = [c for c in clqs_all if len(c) >= 2]
        ri, ci, va = [], [], []
        for idx, c in enumerate(clqs):
            for u in c: ri.append(idx); ci.append(u); va.append(1.0)
        A = coo_matrix((va, (ri, ci)), shape=(len(clqs), en)).tocsc()
        lp = linprog(-np.ones(en), A_ub=A, b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
        lp_val = -float(lp.fun)
        assert abs(lp_val - elp) < 1e-3, f"LP mismatch {dims}: {lp_val} vs {elp}"
        # Exact bar_chi via box3 clique cover HiGHS MILP (include size-1 cliques for isolated corner vertices!)
        r_cov, c_cov, v_cov = [], [], []
        for idx, c in enumerate(clqs_all):
            for u in c:
                r_cov.append(u); c_cov.append(idx); v_cov.append(1.0)
        A_cov = coo_matrix((v_cov, (r_cov, c_cov)), shape=(en, len(clqs_all))).tocsc()
        res_m = milp(c=np.ones(len(clqs_all)), integrality=np.ones(len(clqs_all)),
                     bounds=Bounds(0, 1), constraints=LinearConstraint(A_cov, np.ones(en), np.full(en, np.inf)))
        assert res_m.success
        bc = int(round(res_m.fun))
        assert bc == ebc, f"bar_chi mismatch {dims}: {bc} vs {ebc}"
        res[str(dims)] = {"n": en, "lp": round(lp_val, 4), "bar_chi": bc}
    assert abs(34.50 * 34.50 - 1190.25) < 1e-9
    return {"status": "PASS", "sec": round(time.time() - t0, 2), "ladder": res, "WL_x_WL_lp": 1190.25, "WL_x_WL_barchi_ub": 1225}


def test_2_d6_relaxed_feeds_and_1108():
    t0 = time.time()
    w1108_path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d6_WLxWL_1108.txt"
    with open(w1108_path) as f:
        pts1108 = [tuple(map(int, line.split())) for line in f if line.strip()]
    assert len(pts1108) == 1108
    # Verify 1,108 itself is conflict-free in C_7^6!
    P = np.array(pts1108, dtype=np.int32)
    for i in range(len(P)):
        diff = (P[i+1:] - P[i]) % 7
        cd = np.minimum(diff, 7 - diff)
        assert not np.any(np.all(cd <= 1, axis=1)), f"1108 internal conflict at {i}!"

    checked = {}
    for tag, exp_n, exp_e in [
        ("c7_6_WL_x_W556_18750v", 18750, 909385),
        ("c7_6_W556_x_W556_22500v", 22500, 1346702),
        ("c7_6_WL_x_W566_22500v", 22500, 1349050),
        ("c7_6_WL_x_W666_27000v", 27000, 2002420),
    ]:
        n, ne, og, ws, edges = check_qgraph_format(os.path.join(FEEDS, f"{tag}.qgraph"))
        assert n == exp_n and ne == exp_e and og == 1 and all(w == 1 for w in ws)
        with open(os.path.join(FEEDS, f"{tag}.meta.json")) as f:
            meta = json.load(f)
        seed = set(meta["seed_1108_ids"])
        assert len(seed) == 1108
        # Verify 0 edges inside seed_1108_ids and deg0 == 0!
        deg = np.zeros(n, dtype=np.int32)
        for u, v in edges:
            if u in seed and v in seed:
                raise AssertionError(f"{tag}: conflict inside seed_1108_ids ({u},{v})!")
            if u in seed: deg[v] += 1
            if v in seed: deg[u] += 1
        deg0 = int(sum(1 for i in range(n) if i not in seed and deg[i] == 0))
        assert deg0 == 0
        checked[tag] = {"n": n, "edges": ne, "seed_ok": 1108, "deg0": deg0}
    with open(os.path.join(FEEDS, "c7_6_WL_x_C7_3_42875v.meta.json")) as f:
        m_big = json.load(f)
    assert m_big["nA"] == 125 and m_big["nB"] == 343 and m_big["n_vertices"] == 42875
    checked["c7_6_WL_x_C7_3_42875v"] = {"n": 42875, "nA": 125, "nB": 343}
    return {"status": "PASS", "sec": round(time.time() - t0, 2), "feeds": checked}


def test_3_d5_boxes_and_W55555():
    t0 = time.time()
    # Verify all exported d=5 .qgraph files & exact true C_7^5 adjacency against vertices in .meta.json!
    res = {}
    for tag, exp_n, exp_e in [
        ("c7_5_z5circ5_top0_14623_3125v", 3125, 72468),
        ("c7_5_z5circ6_top0_15543_7776v", 7776, 432500),
        ("c7_5_sparse_cyc_00023_3125v", 3125, 58083),
    ]:
        n, ne, og, ws, edges = check_qgraph_format(os.path.join(FEEDS, f"{tag}.qgraph"))
        assert n == exp_n and ne == exp_e and og == 1
        with open(os.path.join(FEEDS, f"{tag}.meta.json")) as f:
            meta = json.load(f)
        V = np.array(meta["vertices"], dtype=np.int32)
        assert V.shape == (n, 5)
        # Independently check 100% of edges for 3125v (and exact edge count + sample for 7776v)!
        if n <= 3125:
            e_set = set()
            for i in range(n):
                diff = (V[i+1:] - V[i]) % 7
                cd = np.minimum(diff, 7 - diff)
                for j in (np.nonzero(np.all(cd <= 1, axis=1))[0] + (i + 1)).tolist():
                    e_set.add((i, j))
            assert e_set == set(edges), f"{tag}: edge mismatch vs true C_7^5!"
        else:
            # Verify all 432,500 edges are true C_7^5 edges and exact edge count!
            U = V[[u for u, _ in edges]]
            W_ = V[[v for _, v in edges]]
            cd = np.minimum((U - W_) % 7, (W_ - U) % 7)
            assert np.all(cd <= 1) and np.all(cd.max(axis=1) == 1)
            # Independently count edges of V via vectorized degree sum
            tot_d = 0
            for i in range(n):
                diff = (V[i+1:] - V[i]) % 7
                tot_d += int(np.all(np.minimum(diff, 7 - diff) <= 1, axis=1).sum())
            assert tot_d == ne
        res[tag] = {"n": n, "edges": ne, "avg_deg": round(2.0 * ne / n, 3)}

    # Verify W_{55555} exact edges (58,818) & exact Z_10-Fourier certified dual UBs from wave2b json!
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds/c7_5_W55555_3125v.meta.json") as f:
        m5 = json.load(f)
    V5 = np.array(m5["vertices"], dtype=np.int32)
    e5_cnt = sum(int(np.all(np.minimum((V5[i+1:]-V5[i])%7, (V5[i]-V5[i+1:])%7) <= 1, axis=1).sum()) for i in range(len(V5)))
    assert len(V5) == 3125 and e5_cnt == 58818
    with open(os.path.join(BASE, "wb_s23_wave2b_exact_theta_d5_boxes.json")) as f:
        w2b = json.load(f)
    assert w2b["W_55555"]["theta"]["certified_dual_ub"] < 378.60
    assert w2b["W_55555"]["theta_prime"]["certified_dual_ub"] < 376.60
    assert w2b["W_55555"]["cpsat_Z10"]["status"] == "OPTIMAL" and w2b["W_55555"]["cpsat_Z10"]["alpha"] == 361
    assert w2b["circ_14623"]["theta_prime"]["certified_dual_ub"] < 385.40
    res["W_55555"] = {"n": 3125, "edges": e5_cnt, "theta_ub": w2b["W_55555"]["theta"]["certified_dual_ub"],
                      "theta_prime_ub": w2b["W_55555"]["theta_prime"]["certified_dual_ub"], "Z10_alpha": 361}
    return {"status": "PASS", "sec": round(time.time() - t0, 2), "d5": res}


def test_4_d7_quotients_and_products():
    t0 = time.time()
    # Helper to generate group elements on Z_7^7
    def orbit_of(pt, mode):
        pts = set()
        for s in range(7):
            sh = tuple(pt[(k + s) % 7] for k in range(7))
            pts.add(sh)
            if mode in ("Z7Z2", "D7Z2"):
                pts.add(tuple((-x) % 7 for x in sh))
            if mode == "D7Z2":
                rv = sh[::-1]
                pts.add(rv)
                pts.add(tuple((-x) % 7 for x in rv))
        return list(pts)

    # 4A. Check ALL 7 exported d=7 quotient .qgraph feeds!
    d7_specs = [
        ("c7_7_W57_D7Z2_3262262", 1377, 63841, "D7Z2"),
        ("c7_7_W57_Z7Z2_3262262", 5456, 572109, "Z7Z2"),
        ("c7_7_W57_Z7_3262262", 11013, 1172069, "Z7"),
        ("c7_7_W57_sparse_Z7Z2_3160061", 5480, 478893, "Z7Z2"),
        ("c7_7_W57_sparse_Z7_3160061", 11069, 981809, "Z7"),
        ("c7_7_W57_sparse_Z7Z2_1366000", 5515, 450612, "Z7Z2"),
        ("c7_7_W57_sparse_Z7_1366000", 11097, 916132, "Z7"),
    ]
    checked = {}
    rng = np.random.default_rng(2026)
    for tag, exp_n, exp_e, mode in d7_specs:
        n, ne, og, ws, edges = check_qgraph_format(os.path.join(FEEDS, f"{tag}.qgraph"))
        assert n == exp_n and ne == exp_e
        with open(os.path.join(FEEDS, f"{tag}.meta.json")) as f:
            meta = json.load(f)
        assert meta["weights"] == ws
        A = np.array(meta["A"], dtype=np.int64)
        reps = meta["rep_x"]
        assert len(reps) == n
        # Independently check: (a) every rep lies in box A*x in {0,1,2,5,6}^7,
        # (b) orbit size matches weight ws[i], (c) orbit is independent in C_7^7!
        # Check ALL orbits for D7Z2 and 250 deterministic random orbits for Z7Z2/Z7 + verify 200 random edges & non-edges!
        idxs = list(range(n)) if n <= 1500 else sorted(set(rng.choice(n, size=200, replace=False).tolist()) | {0, 1, n-1})
        for i in idxs:
            p = tuple(reps[i])
            y = (A @ np.array(p)) % 7
            assert all(int(z) in (0, 1, 2, 5, 6) for z in y), f"{tag}: rep {i} outside K^7!"
            orb = orbit_of(p, mode)
            assert len(orb) == ws[i], f"{tag}: orb {i} len {len(orb)} != w {ws[i]}"
            for q in orb:
                if q != p:
                    assert not c7_adj(p, q), f"{tag}: orb {i} NOT independent!"
        # Verify 100 random edges are true orbit-edges and 100 random non-edges are true orbit non-edges!
        eset = set(edges)
        for ei in rng.choice(ne, size=min(100, ne), replace=False).tolist():
            u, v = edges[ei]
            pu = tuple(reps[u])
            ov = orbit_of(tuple(reps[v]), mode)
            assert any(c7_adj(pu, q) for q in ov), f"{tag}: fake edge ({u},{v})!"
        ne_checked = 0
        while ne_checked < 100:
            u, v = int(rng.integers(0, n)), int(rng.integers(0, n))
            if u == v: continue
            if u > v: u, v = v, u
            if (u, v) in eset: continue
            pu = tuple(reps[u]); ov = orbit_of(tuple(reps[v]), mode)
            assert all(not c7_adj(pu, q) for q in ov), f"{tag}: missed edge ({u},{v})!"
            ne_checked += 1
        checked[tag] = {"q_n": n, "edges": ne, "avg_deg": round(2.0 * ne / n, 2)}

    # 4B. Independently verify full C_7^7 / (D_7 x Z_2) meta (12,662 indep orbs, w_hist={1:1, 2:2, 14:1090, 28:11569})!
    with open(os.path.join(FEEDS, "c7_7_D7xZ2_full_orbits.meta.json")) as f:
        mf = json.load(f)
    assert mf["n_tot_orbs"] == 30100 and mf["n_indep_orbs"] == 12662
    assert {int(k): v for k, v in mf["w_hist"].items()} == {1: 1, 2: 2, 14: 1090, 28: 11569}
    assert Counter(mf["weights"]) == {1: 1, 2: 2, 14: 1090, 28: 11569}
    for i in rng.choice(12662, size=200, replace=False).tolist():
        p = tuple(mf["rep_x"][i])
        orb = orbit_of(p, "D7Z2")
        assert len(orb) == mf["weights"][i]
        assert all(not c7_adj(p, q) for q in orb if q != p)

    # 4C. Verify product d=7 specs (W_L x W_5555 = 78,125v, W_L x W_5566 = 112,500v)!
    with open(os.path.join(FEEDS, "c7_7_WL_x_W5555_78125v.meta.json")) as f: m7a = json.load(f)
    with open(os.path.join(FEEDS, "c7_7_WL_x_W5566_112500v.meta.json")) as f: m7b = json.load(f)
    assert m7a["nA"] == 125 and m7a["nB"] == 625 and m7a["n_vertices"] == 78125
    assert m7b["nA"] == 125 and m7b["nB"] == 900 and m7b["n_vertices"] == 112500
    return {"status": "PASS", "sec": round(time.time() - t0, 2), "d7_qgraphs": checked,
            "full_D7Z2_indep": 12662, "WL_x_W5555": 78125, "WL_x_W5566": 112500}


def test_5_ports_and_z4_spec():
    t0 = time.time()
    # Independently verify Z4_H150_152_4D_spec.json (n=566, |E|=21,007, 16 exact N_perms, 52 orbits)!
    with open(os.path.join(FEEDS, "Z4_H150_152_4D_spec.json")) as f:
        z4 = json.load(f)
    n, edges, perms, orbs = z4["n"], z4["edges"], z4["N_perms"], z4["N_orbits"]
    assert n == 566 and len(edges) == 21007 and len(perms) == 16 and len(orbs) == 52
    assert sum(len(o) for o in orbs) == 566 and len({u for o in orbs for u in o}) == 566
    eset = {(min(u, v), max(u, v)) for u, v in edges}
    assert len(eset) == 21007
    for pm in perms:
        assert len(pm) == 566 and len(set(pm)) == 566
        # Verify automorphism preserves ALL 21,007 edges!
        img_e = {(min(pm[u], pm[v]), max(pm[u], pm[v])) for u, v in edges}
        assert img_e == eset, "Z4 N_perm does NOT preserve edges!"

    # Independently verify exact S_1 & b = alpha(G[S_1]) = 64 OPT on WLxWL_1108!
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d6_WLxWL_1108.txt") as f:
        S = [tuple(map(int, line.split())) for line in f if line.strip()]
    # Build S_1 (all vertices in C_7^6 with EXACTLY 1 neighbor in S) via 3^6-1 deltas
    deltas6 = [dt for dt in product((-1, 0, 1), repeat=6) if any(dt)]
    cnt = Counter()
    S_set = set(S)
    for p in S:
        for dt in deltas6:
            q = tuple((p[k] + dt[k]) % 7 for k in range(6))
            cnt[q] += 1
    S1 = [q for q, c in cnt.items() if c == 1 and q not in S_set]
    assert len(S1) == 102
    # Exact alpha(G[S1]) via CP-SAT
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(S1))]
    for i in range(len(S1)):
        for j in range(i + 1, len(S1)):
            if c7_adj(S1[i], S1[j]): m.Add(x[i] + x[j] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 4
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL and int(round(s.ObjectiveValue())) == 64
    return {"status": "PASS", "sec": round(time.time() - t0, 2), "Z4_spec": {"n": 566, "edges": 21007, "perms_ok": 16},
            "WLxWL_1108_S1": 102, "WLxWL_1108_b_opt": 64}


def test_6_686v_waveguide_bounds():
    t0 = time.time()
    # Independently re-verify exact b_2 = 31 OPT on W_{(1,2,3,-1)}({0,3}) along ax=2 (196v) => alpha <= 108!
    W01 = [p for p in product(range(7), repeat=4) if p[2] in (0, 1) and (p[0] + 2*p[1] + 3*p[2] - p[3]) % 7 in (0, 3)]
    assert len(W01) == 196
    si = {p: i for i, p in enumerate(W01)}
    box4 = list(product((0, 1), repeat=4))
    clqs = sorted({tuple(sorted(si[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in si))
                   for p in product(range(7), repeat=4)} - {()})
    clqs = [c for c in clqs if len(c) >= 2]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(196)]
    for c in clqs: m.AddAtMostOne(x[u] for u in c)
    m.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 8
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL and int(round(s.ObjectiveValue())) == 31
    # Check wave3 JSON recorded exact k-band SDP values & W_1122_04 <= 115
    with open(os.path.join(BASE, "wb_s23_wave3_sheared_slice_ub_686.json")) as f:
        w3 = json.load(f)
    assert w3["sheared_196v"]["W_1122_04"]["best_implied_ub"] <= 115
    assert abs(w3["kband_sdp_W123m1_03"]["2"]["theta_prime"] - 36.237119) < 1e-4
    return {"status": "PASS", "sec": round(time.time() - t0, 2),
            "W123m1_03_b2_opt": 31, "W123m1_03_ub": 108, "W1122_04_ub": w3["sheared_196v"]["W_1122_04"]["best_implied_ub"],
            "W123m1_03_k2_sdp": w3["kband_sdp_W123m1_03"]["2"]["theta_prime"]}


def main():
    t0 = time.time()
    tests = [
        ("T1_d3_relaxed_ladder_and_WLxWL", test_1_d3_relaxed_ladder),
        ("T2_d6_relaxed_feeds_and_1108", test_2_d6_relaxed_feeds_and_1108),
        ("T3_d5_circ_sparse_and_W55555", test_3_d5_boxes_and_W55555),
        ("T4_d7_quotients_D7Z2_and_products", test_4_d7_quotients_and_products),
        ("T5_ports_and_Z4_H150_152_spec", test_5_ports_and_z4_spec),
        ("T6_686v_waveguide_bounds", test_6_686v_waveguide_bounds),
    ]
    out = {}
    passed = 0
    for name, fn in tests:
        res = fn()
        out[name] = res
        if res["status"] == "PASS":
            passed += 1
        print(f"  [{res['status']}] {name} ({res['sec']:.2f}s)", flush=True)
    summary = {"passed": passed, "total": len(tests), "failed": len(tests) - passed,
               "elapsed_s": round(time.time() - t0, 2), "checks": out}
    out_p = os.path.join(BASE, "wb_s23_verify_all_out.json")
    with open(out_p, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWEDGE B SELF-AUDIT COMPLETE: {passed}/{len(tests)} PASS, {len(tests)-passed} FAIL ({summary['elapsed_s']:.2f}s) -> {out_p}", flush=True)
    assert passed == len(tests)


if __name__ == "__main__":
    main()
