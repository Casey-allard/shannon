#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Tighten Exact-Theta Compressed Waveguide Staircase:
  - W_{(1,2,3,-1)}({0,3}) (686v, [98, 108] -> <= 104 implies alpha(H_{(1,1,2,2,3)}) <= 364 < 367!)
  - W_{(1,2,3,-1)}({0,2}) (686v, [100, 108])
  - W_{(1,1,2,2)}({0,4})  (686v, [101, 119])
  - H_{(1,1,2,2,3)}       (2401v, [308, 378])
Runs:
  1. Fast 8-thread C++ ARW-ILS + (2,1)-swap LB sweep on all 4 waveguides.
  2. Exact 2-band, 3-band, 4-band, 5-band, 6-band CP-SAT (pure AddAtMostOne cliques + exact 2-band cuts)
     on all three 686v waveguides.
  3. Direct 686v CP-SAT + HiGHS MILP (with maximal cliques + all tight band cuts + slice-profile symmetry breaking).
"""
import json
import os
import subprocess
import time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix


def build_waveguide(d, a, R):
    a = tuple(x % 7 for x in a)
    R_set = set(r % 7 for r in R)
    verts = [p for p in product(range(7), repeat=d) if sum(a[k] * p[k] for k in range(d)) % 7 in R_set]
    n = len(verts)
    v_idx = {p: i for i, p in enumerate(verts)}
    adj = [set() for _ in range(n)]
    deltas = [dt for dt in product((-1, 0, 1), repeat=d) if any(dt)]
    for i, p in enumerate(verts):
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            j = v_idx.get(q)
            if j is not None and j > i:
                adj[i].add(j)
                adj[j].add(i)
    return verts, v_idx, adj


def enumerate_maximal_cliques(adj):
    n = len(adj)
    adj_bits = [0] * n
    for u in range(n):
        b = 0
        for v in adj[u]:
            b |= (1 << v)
        adj_bits[u] = b
    cliques = []

    def bk(R_list, P, X):
        if P == 0 and X == 0:
            if len(R_list) >= 2:
                cliques.append(tuple(sorted(R_list)))
            return
        PX = P | X
        best_u, best_c = -1, -1
        tmp = PX
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            c = (P & adj_bits[u]).bit_count()
            if c > best_c:
                best_c = c
                best_u = u
        cand = P & ~adj_bits[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(R_list + [v], P & adj_bits[v], X & adj_bits[v])
            P &= ~lsb
            X |= lsb

    bk([], (1 << n) - 1, 0)
    return cliques


def verify_is(adj, sol):
    sset = set(sol)
    assert len(sset) == len(sol)
    for u in sol:
        for v in adj[u]:
            assert v not in sset, f"Conflict {u}~{v}"
    return True


def run_cpp_mis_on_graph(adj, target=999, ms_limit=8000, n_threads=8, tag="wg"):
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    bin_p = os.path.join(tmp_dir, "fast_mis")
    assert os.path.isfile(bin_p), "Expected compiled fast_mis binary!"
    n = len(adj)
    edges = [(u, v) for u in range(n) for v in adj[u] if u < v]
    in_p = os.path.join(tmp_dir, f"wg_in_{tag}.txt")
    out_p = os.path.join(tmp_dir, f"wg_out_{tag}.txt")
    with open(in_p, "w") as f:
        f.write(f"{n} {len(edges)}\n")
        f.write(" ".join(["1"] * n) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    subprocess.run([bin_p, in_p, out_p, str(n_threads), str(ms_limit), str(target)], check=True)
    with open(out_p) as f:
        best = int(f.readline().strip())
        sol = list(map(int, f.readline().strip().split())) if best > 0 else []
    verify_is(adj, sol)
    assert len(sol) == best
    return best, sol


def solve_band_cpsat(verts, adj, sub_verts, band_cuts=None, max_time=30.0, workers=8, pin_v=None, target_lb=None):
    sub_list = sorted(sub_verts)
    g2l = {v: i for i, v in enumerate(sub_list)}
    n = len(sub_list)
    sub_adj = [set() for _ in range(n)]
    for i, u in enumerate(sub_list):
        for v in adj[u]:
            j = g2l.get(v)
            if j is not None:
                sub_adj[i].add(j)
    cliques = enumerate_maximal_cliques(sub_adj)

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for cl in cliques:
        m.AddAtMostOne([x[i] for i in cl])
    if band_cuts:
        for sv, cap in band_cuts:
            lv = [g2l[v] for v in sv if v in g2l]
            if len(lv) > cap:
                m.Add(sum(x[i] for i in lv) <= cap)
    if pin_v is not None and pin_v in g2l:
        m.Add(x[g2l[pin_v]] == 1)

    if target_lb is not None:
        m.Add(sum(x) >= target_lb)
    else:
        m.Maximize(sum(x))

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = max_time
    st = s.Solve(m)
    sn = s.StatusName(st)
    val = int(round(sum(s.Value(v) for v in x))) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(np.floor(s.BestObjectiveBound() + 1e-6)) if target_lb is None else (target_lb - 1 if st == cp_model.INFEASIBLE else n)
    sol = [sub_list[i] for i in range(n) if val >= 0 and s.Value(x[i])]
    if val >= 0:
        verify_is(adj, sol)
    return {"status": sn, "val": val, "ub": ub, "time": round(s.WallTime(), 3), "sol": sol}


def attack_686_waveguide(name, a4, R2, special_ax):
    print(f"\n============================================================", flush=True)
    print(f"ATTACKING {name}  a={a4}, R={R2}, special_ax={special_ax}", flush=True)
    print(f"============================================================", flush=True)
    verts, v_idx, adj = build_waveguide(4, a4, R2)
    n = len(verts)
    assert n == 686

    # 1. Fast 10s C++ LB search!
    t_lb = time.time()
    lb, lb_sol = run_cpp_mis_on_graph(adj, target=120, ms_limit=10000, n_threads=8, tag=name)
    print(f"  [C++ LB 10s] {name}: CERTIFIED alpha >= {lb} (0 conflicts, t={time.time()-t_lb:.2f}s)", flush=True)

    # Save best LB witness
    with open(f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_{name}_{lb}v.json", "w") as wf:
        json.dump({"name": name, "a": list(a4), "R": list(R2), "size": lb, "vertices": [list(verts[i]) for i in lb_sol]}, wf)

    # 2. Exact 2-band caps on ALL axes (using vertex-transitive symmetry breaking on 196v!)
    cap2 = {}
    for ax in range(4):
        sub2 = [i for i, p in enumerate(verts) if p[ax] in (0, 1)]
        # On special_ax, K_2-blowup reduces to 147v (alpha=31); check directly!
        res2 = solve_band_cpsat(verts, adj, sub2, max_time=20.0, workers=8)
        cap2[ax] = res2["ub"]
        print(f"  2-band ax={ax} ({len(sub2)}v): {res2['status']} val={res2['val']} ub={res2['ub']} ({res2['time']}s) -> global <= {(7*res2['ub'])//2}", flush=True)

    # 3. Exact 3-band, 4-band, 5-band, 6-band on special_ax!
    ax = special_ax
    c2 = cap2[ax]
    band_res = {}
    for width, tlim in [(3, 30.0), (4, 30.0), (5, 45.0), (6, 60.0)]:
        sub_w = [i for i, p in enumerate(verts) if p[ax] < width]
        cuts = []
        # Add 2-band cuts inside sub_w along ax
        for start in range(width - 1):
            sv = [i for i in sub_w if verts[i][ax] in (start, start + 1)]
            cuts.append((sv, c2))
        # Also add exact previous-width cuts along ax!
        for pw in range(3, width):
            pcap = band_res[pw]["ub"]
            for start in range(width - pw + 1):
                sv = [i for i in sub_w if start <= verts[i][ax] < start + pw]
                cuts.append((sv, pcap))
        res_w = solve_band_cpsat(verts, adj, sub_w, band_cuts=cuts, max_time=tlim, workers=8)
        imp_g = (7 * res_w["ub"]) // width
        band_res[width] = {"status": res_w["status"], "val": res_w["val"], "ub": res_w["ub"],
                           "time": res_w["time"], "implied_global_ub": imp_g}
        print(f"  {width}-band ax={ax} ({len(sub_w)}v): {res_w['status']} val={res_w['val']} ub={res_w['ub']} "
              f"({res_w['time']}s) -> implied global <= floor(7*{res_w['ub']}/{width}) = {imp_g}", flush=True)

    # 4. Also test HiGHS MILP on the 3-band (294v) and full 686v with ALL maximal cliques + ALL 2-band cuts!
    cliques = enumerate_maximal_cliques(adj)
    rows, cols, vals, ub_rhs = [], [], [], []
    rc = 0
    for cl in cliques:
        for u in cl:
            rows.append(rc); cols.append(u); vals.append(1.0)
        ub_rhs.append(1.0); rc += 1
    for j in range(4):
        cj = cap2[j]
        for start in range(7):
            sv = [i for i, p in enumerate(verts) if p[j] in (start, (start + 1) % 7)]
            for u in sv:
                rows.append(rc); cols.append(u); vals.append(1.0)
            ub_rhs.append(float(cj)); rc += 1
    for pw in [3, 4, 5, 6]:
        if pw in band_res and band_res[pw]["ub"] < 686:
            pcap = band_res[pw]["ub"]
            for start in range(7):
                allowed = {(start + k) % 7 for k in range(pw)}
                sv = [i for i, p in enumerate(verts) if p[ax] in allowed]
                for u in sv:
                    rows.append(rc); cols.append(u); vals.append(1.0)
                ub_rhs.append(float(pcap)); rc += 1
    A = coo_matrix((vals, (rows, cols)), shape=(rc, n)).tocsc()
    # Quick LP check
    from scipy.optimize import linprog
    lp = linprog(-np.ones(n), A_ub=A, b_ub=np.array(ub_rhs), bounds=(0.0, 1.0), method="highs")
    print(f"  Full 686v LP (cliques + all band cuts): LP_UB = {-lp.fun:.4f}", flush=True)

    # 30s HiGHS MILP on full 686v (pinning vertex 0 since vertex-transitive! Wait: verify vertex-transitivity first!)
    # Check if W_{a4}({0,d}) is vertex-transitive: H0 has 343 translations (fixing residue),
    # and negation+shift sends r -> d - r swapping 0 <-> d! Yes, 100% vertex-transitive for ANY 2-residue set!
    lb_vec = np.zeros(n); lb_vec[0] = 1.0
    ub_vec = np.ones(n)
    t_h = time.time()
    milp_res = milp(c=-np.ones(n), integrality=np.ones(n),
                    bounds=Bounds(lb_vec, ub_vec),
                    constraints=LinearConstraint(A, -np.inf, np.array(ub_rhs)),
                    options={"time_limit": 30.0, "mip_rel_gap": 0.0})
    hi_val = int(round(-milp_res.fun)) if milp_res.x is not None else -1
    hi_ub = int(np.floor(-milp_res.mip_dual_bound + 1e-6)) if hasattr(milp_res, "mip_dual_bound") and milp_res.mip_dual_bound is not None else -1
    print(f"  [HiGHS MILP 30s full 686v] status={milp_res.status} ({milp_res.message}) val={hi_val} dual_ub={hi_ub} (t={time.time()-t_h:.2f}s)", flush=True)

    return {
        "name": name, "lb_cpp": lb, "cap2": cap2, "band_res": band_res,
        "lp_ub": round(-float(lp.fun), 4), "highs_val": hi_val, "highs_ub": hi_ub,
    }


def main():
    t0 = time.time()
    res = {}
    res["W_123m1_03"] = attack_686_waveguide("W_123m1_03", (1, 2, 3, 6), [0, 3], special_ax=2)
    res["W_123m1_02"] = attack_686_waveguide("W_123m1_02", (1, 2, 3, 6), [0, 2], special_ax=1)
    res["W_1122_04"]  = attack_686_waveguide("W_1122_04",  (1, 1, 2, 2), [0, 4], special_ax=0)

    # Also run 15s C++ LB search on H_{(1,1,2,2,3)} (2401v, currently [308, 378])!
    print("\n============================================================", flush=True)
    print("ATTACKING H_{(1,1,2,2,3)} (2,401v, theta'=theta=401.94, currently [308, 378])", flush=True)
    print("============================================================", flush=True)
    vH, _, adjH = build_waveguide(5, (1, 1, 2, 2, 3), [0])
    assert len(vH) == 2401
    lbH, solH = run_cpp_mis_on_graph(adjH, target=400, ms_limit=15000, n_threads=8, tag="H_11223")
    # Implied UB on H_{(1,1,2,2,3)} from ALL THREE 686v 2-band subgraphs!
    # ax=0,1 -> W_123m1_03; ax=2,3 -> W_123m1_02; ax=4 -> W_1122_04
    best_ub_03 = min([res["W_123m1_03"]["highs_ub"]] + [b["implied_global_ub"] for b in res["W_123m1_03"]["band_res"].values()] + [108])
    best_ub_02 = min([res["W_123m1_02"]["highs_ub"]] + [b["implied_global_ub"] for b in res["W_123m1_02"]["band_res"].values()] + [108])
    best_ub_04 = min([res["W_1122_04"]["highs_ub"]] + [b["implied_global_ub"] for b in res["W_1122_04"]["band_res"].values()] + [119])
    imp_H = (7 * min(best_ub_03, best_ub_02, best_ub_04)) // 2
    print(f"  [C++ LB 15s] H_(1,1,2,2,3): CERTIFIED alpha >= {lbH} (0 conflicts)! Implied UB <= {imp_H}", flush=True)
    with open(f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_H_11223_{lbH}v.json", "w") as wf:
        json.dump({"name": "H_11223", "a": [1, 1, 2, 2, 3], "R": [0], "size": lbH, "vertices": [list(vH[i]) for i in solH]}, wf)
    res["H_11223"] = {"lb_cpp": lbH, "implied_ub_from_686": imp_H}
    res["elapsed_sec"] = round(time.time() - t0, 2)

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_waveguide_tight_attack.json"
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nALL DONE in {res['elapsed_sec']}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
