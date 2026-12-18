#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-2a (Fast Exact d_{23} > 0 X-Deletion CP-SAT on C_5 x C_7^5):
Upgraded fast formulation:
  - Uses explicit del[x] in {0,1} (x in X) with sum(del) == d23_target (d23 in {0, 1, 2, 3, 4})
    and side[x] in {0,1} (0 => U_2, 1 => U_3 when del[x]==0):
      - in1[c] + (1 - side[x]) - del[x] <= 1  <=>  in1[c] <= side[x] + del[x]
      - in4[c] + side[x] - del[x] <= 1        <=>  in4[c] <= 1 - side[x] + del[x]
    Notice: when del[x] == 0, this collapses to exact 2-literal implications in1[c] <= side[x]
    and in4[c] <= 1 - side[x] (matching Cycle 1's 8-second exact solve speed!!).
  - Enforces Lemma B2-0a (in1[c] + in4[c] <= 1, 100% lossless!)
  - Enforces exact feasibility test b >= 9 + d23 (i.e. b - d23 >= 9, instant alpha(C_7^10) >= 134,761!)
    PLUS exact max(b) at each d23 = 1, 2, 3, 4!
  - Uses greedy maximal clique cuts on cands and tests g_base, g_base_neg, g_frob2, g_inv!
"""
import json, os, re, time
from itertools import product
from ortools.sat.python import cp_model

N5 = 7**5
COORDS = []
for idx in range(N5):
    x = idx; c = []
    for _ in range(5): c.append(x % 7); x //= 7
    COORDS.append(tuple(c))
COORD_TO_IDX = {c: i for i, c in enumerate(COORDS)}
DELTAS5 = list(product((-1, 0, 1), repeat=5))

def parse_trie5(src, name):
    m = re.search(rf'^def {name} : Trie7 5 := (.*)$', src, re.M)
    assert m, name
    tokens = re.findall(r'\.node|\.empty|\.leaf|\(|\)', m.group(1))
    idx = 0; out = set()
    def go(p):
        nonlocal idx
        t = tokens[idx]; idx += 1
        if t == '(': go(p); idx += 1
        elif t == '.leaf': out.add(tuple(p))
        elif t == '.node':
            for d in range(7): go(p + [d])
    go([])
    return [COORD_TO_IDX[v] for v in sorted(out)]

def closed_nbrs_set(v_idx):
    c = COORDS[v_idx]
    return [COORD_TO_IDX[tuple((c[k] + d[k]) % 7 for k in range(5))] for d in DELTAS5]

def verify_c5_c7_5(fibers):
    for h in range(5):
        fh = set(fibers[h])
        assert len(fh) == len(fibers[h])
        for v in fh:
            for nb in closed_nbrs_set(v):
                if nb != v: assert nb not in fh
        h2 = (h + 1) % 5
        fh2 = set(fibers[h2])
        for v in fh:
            for nb in closed_nbrs_set(v):
                assert nb not in fh2
    cnts = [len(fibers[h]) for h in range(5)]
    w_b5 = 359*cnts[0] + 341*cnts[1] + 8*(cnts[2]+cnts[3]) + 26*cnts[4]
    q0 = cnts[0]**2 + (cnts[1]+cnts[4])*(cnts[2]+cnts[3])
    return cnts, w_b5, q0

def run_fast_d23(I_W, X, name, kmax=3, d23_lim=1, target_surplus=9, asym_mode=False, time_s=30.0):
    t0 = time.time()
    IW_set = set(I_W)
    X_list = sorted(X)
    X_pos = {v: i for i, v in enumerate(X_list)}

    iw_conf = {}
    for i, w in enumerate(I_W):
        for nb in closed_nbrs_set(w):
            if nb not in IW_set:
                iw_conf.setdefault(nb, []).append(i)
    cands = sorted(v for v, cs in iw_conf.items() if len(cs) <= kmax)
    cand_pos = {v: i for i, v in enumerate(cands)}

    # Precompute cand conflicts and cand-X conflicts
    cand_adj = [set() for _ in range(len(cands))]
    cx_nbrs = [[] for _ in range(len(cands))]
    for i, u in enumerate(cands):
        for nb in closed_nbrs_set(u):
            if nb in cand_pos and cand_pos[nb] != i:
                cand_adj[i].add(cand_pos[nb])
            if nb in X_pos:
                cx_nbrs[i].append(X_pos[nb])

    # Greedy edge-covering cliques on cands
    cliques = []
    covered = set()
    for u in range(len(cands)):
        for v in cand_adj[u]:
            if u < v and (u, v) not in covered:
                cl = [u, v]
                common = cand_adj[u] & cand_adj[v]
                while common:
                    w = max(common, key=lambda x: len(cand_adj[x] & common))
                    cl.append(w)
                    common = common & cand_adj[w]
                cliques.append(cl)
                for a_i in range(len(cl)):
                    for b_i in range(a_i+1, len(cl)):
                        a, b = cl[a_i], cl[b_i]
                        covered.add((a, b) if a < b else (b, a))

    # NOTE: if a candidate u has >= 1 neighbor in X that is adjacent to u, AND u has TWO neighbors x1, x2 in X,
    # u can STILL be in U_1 if BOTH x1, x2 are in U_3 (side=1) or deleted (del=1)!
    # Pre-prune impossible pairs: if c is in U_1, every x in cx_nbrs[c] must have side[x]=1 or del[x]=1.
    m = cp_model.CpModel()
    drop = [m.NewBoolVar(f"dr_{i}") for i in range(len(I_W))]
    in1  = [m.NewBoolVar(f"u1_{i}") for i in range(len(cands))]
    in4  = [m.NewBoolVar(f"u4_{i}") for i in range(len(cands))]
    side = [m.NewBoolVar(f"sd_{j}") for j in range(len(X_list))]  # 0=U2, 1=U3
    dl   = [m.NewBoolVar(f"dl_{j}") for j in range(len(X_list))]  # 1=deleted from X

    # IMPORTANT: Also remember vertices of I_W ITSELF can be in U_1 or U_4!!
    # Wait: in baseR5, tPH5 = 5 verts from (I_W \ tB5) + 3 verts from S_1(I_W),
    # and tPV5 = 3 verts from (I_W \ tB5) + 5 verts from S_1(I_W)!!
    # OH!! CRITICAL FIX!! In Cycle 1's two-sided model, a dropped vertex w of I_W can stay in U_1 OR in U_4!!
    # If w in I_W is dropped from U_0, it is STILL disjoint from U_0 = I_W \ drop, so it CAN go into U_1 OR U_4!
    iw_in1 = [m.NewBoolVar(f"iw1_{i}") for i in range(len(I_W))]
    iw_in4 = [m.NewBoolVar(f"iw4_{i}") for i in range(len(I_W))]
    for i in range(len(I_W)):
        # A vertex of I_W is either in U_0 (drop=0), or in U_1 (iw_in1=1), or in U_4 (iw_in4=1), or completely dropped!
        m.Add(iw_in1[i] + iw_in4[i] <= drop[i])
    # Conflicts between I_W (when in U_1 or U_4) and cands (in same fiber U_1 or U_4):
    for ci, u in enumerate(cands):
        for wi in iw_conf[u]:
            # u conflicts with I_W[wi] => u cannot be in U_0 (drop[wi]==0) AND cannot be in same fiber as I_W[wi]!
            # So in1[ci] <= drop[wi] - iw_in1[wi]  and  in4[ci] <= drop[wi] - iw_in4[wi]!!
            m.Add(in1[ci] + iw_in1[wi] <= drop[wi])
            m.Add(in4[ci] + iw_in4[wi] <= drop[wi])
    # Conflicts between I_W (when in U_1 or U_4) and X!
    for wi, w in enumerate(I_W):
        for nb in closed_nbrs_set(w):
            if nb in X_pos:
                xj = X_pos[nb]
                m.Add(iw_in1[wi] <= side[xj] + dl[xj])
                m.Add(iw_in4[wi] <= 1 - side[xj] + dl[xj])
    # Lemma B2-0a on cands: in1 + in4 <= 1
    for ci in range(len(cands)):
        m.Add(in1[ci] + in4[ci] <= 1)
    # Clique independence on cands
    for cl in cliques:
        m.Add(sum(in1[ci] for ci in cl) <= 1)
        m.Add(sum(in4[ci] for ci in cl) <= 1)
    # Cand - X separation
    for ci in range(len(cands)):
        for xj in cx_nbrs[ci]:
            m.Add(in1[ci] <= side[xj] + dl[xj])
            m.Add(in4[ci] <= 1 - side[xj] + dl[xj])

    c0 = 367 - sum(drop)
    c1 = sum(in1) + sum(iw_in1)
    c4 = sum(in4) + sum(iw_in4)
    d23 = sum(dl)
    c23 = 367 - d23
    m.Add(d23 <= d23_lim)

    # Note: since U_0 + U_1 is indep in C_7^5, c0 + c1 <= 367 <=> c1 <= sum(drop); similarly c4 <= sum(drop).
    # Wait: for baseR5, tPH5 has size 8 = |drop|, and 5 of those 8 are iw_in1 while 3 are in1!
    # Wait: if w is in iw_in1, w is dropped from U_0, so drop[w]=1 AND iw_in1[w]=1 -> c0 + c1 = 367 - |drop| + |in1| + |iw_in1|!
    # Check: if w is in U_0 (drop=0), it contributes 1 to c0. If w is moved to U_1 (drop=1, iw_in1=1), c0 drops by 1 and c1 rises by 1 (b = |drop| rises by 1, c0 + c1 stays 367!).
    # Wait: if we move w to U_1 AND don't replace w in U_4, then c0 + c4 drops by 1 unless some OTHER vertex enters U_4!
    # That's why tPH5 = 5 from (I_W\tB) + 3 from S_1, tPV5 = 3 from (I_W\tB) + 5 from S_1: |drop|=8, |iw_in1|=5, |in1|=3 -> c1=8; |iw_in4|=3, |in4|=5 -> c4=8!
    # OH!! THAT WAS THE BUG IN THE PREVIOUS SCRIPT — IT FORGOT iw_in1 AND iw_in4, WHICH IS WHY EVEN baseR5 WAS INFEASIBLE IN THE OLD SCRIPT!!
    m.Add(c1 <= sum(drop))
    m.Add(c4 <= sum(drop))

    if not asym_mode:
        m.Add(c1 == sum(drop))
        m.Add(c4 == sum(drop))
        surplus = sum(drop) - d23
        if target_surplus is not None:
            m.Add(surplus >= target_surplus)
        m.Maximize(surplus)
    else:
        obj = 359 * c0 + 341 * c1 + 8 * c23 + 26 * c4
        if target_surplus is not None:
            m.Add(obj >= 134689 + 8 * target_surplus)
        m.Maximize(obj)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    res = {
        "name": name, "kmax": kmax, "d23_lim": d23_lim, "target_surplus": target_surplus,
        "asym_mode": asym_mode, "n_cands": len(cands), "status": solver.StatusName(st),
        "sec": round(time.time() - t0, 2), "best_bound": int(solver.BestObjectiveBound()),
    }
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        u0 = [I_W[i] for i in range(len(I_W)) if solver.Value(drop[i]) == 0]
        u1 = [I_W[i] for i in range(len(I_W)) if solver.Value(iw_in1[i]) == 1] + [cands[i] for i in range(len(cands)) if solver.Value(in1[i]) == 1]
        u4 = [I_W[i] for i in range(len(I_W)) if solver.Value(iw_in4[i]) == 1] + [cands[i] for i in range(len(cands)) if solver.Value(in4[i]) == 1]
        u2 = [X_list[j] for j in range(len(X_list)) if solver.Value(dl[j]) == 0 and solver.Value(side[j]) == 0]
        u3 = [X_list[j] for j in range(len(X_list)) if solver.Value(dl[j]) == 0 and solver.Value(side[j]) == 1]
        cnts, w_b5, q0 = verify_c5_c7_5([u0, u1, u2, u3, u4])
        b_v = 367 - cnts[0]
        d23_v = 367 - (cnts[2] + cnts[3])
        res.update({"counts": cnts, "b": b_v, "d23": d23_v, "b_minus_d23": b_v - d23_v, "baseR5_lift": w_b5, "self_Q0": q0})
        print(f"  [{name}] st={res['status']} ({res['sec']}s) counts={cnts} b={b_v} d23={d23_v} b-d23={b_v-d23_v} baseR5={w_b5:,} Q0={q0:,}", flush=True)
        if w_b5 > 134753 or q0 > 134753:
            wpath = f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_pow10_{max(w_b5,q0)}_{name}.json"
            with open(wpath, "w") as f:
                json.dump({"name": name, "counts": cnts, "baseR5_lift": w_b5, "self_Q0": q0,
                           "vertices": [[h, list(COORDS[v])] for h, fib in enumerate([u0, u1, u2, u3, u4]) for v in fib]}, f)
            print(f"  *** NEW D=10 WORLD RECORD SAVED -> {wpath} ***", flush=True)
    else:
        print(f"  [{name}] st={res['status']} ({res['sec']}s) ub={res['best_bound']}", flush=True)
    return res

def main():
    t0 = time.time()
    with open("/home/callard/shannon/ShannonC7/TandonDataLower.lean") as f:
        src = f.read()
    tB = parse_trie5(src, "tB5")
    X = sorted(set(parse_trie5(src, "tX05")) | set(parse_trie5(src, "tXH5")) | set(parse_trie5(src, "tXV5")))
    cX = tuple((sum(COORDS[v][k] for v in X) * 5) % 7 for k in range(5))
    Xc = [tuple((COORDS[v][k] - cX[k]) % 7 for k in range(5)) for v in X]

    twists = [
        ("g_base",     ((0,3,1,4,2), (1,1,-1,-1,1))),
        ("g_base_neg", ((0,3,1,4,2), (-1,-1,1,1,-1))),
        ("g_frob2",    ((0,2,4,1,3), (1,-1,1,1,-1))),
        ("g_inv",      ((0,1,2,3,4), (-1,-1,-1,-1,-1))),
    ]
    results = []
    for tname, (perm, signs) in twists:
        IW = sorted(COORD_TO_IDX[tuple((cX[k] + signs[k] * v[perm[k]]) % 7 for k in range(5))] for v in Xc)
        print(f"\n=== Twist {tname}: |IW & X|={len(set(IW)&set(X))}, |IW & tB|={len(set(IW)&set(tB))} ===", flush=True)
        # Sanity calibration at d23_lim=0 (must hit b=8 OPT on g_base in <10s!)
        if tname == "g_base":
            results.append(run_fast_d23(IW, X, f"{tname}_cal_d23_0", kmax=3, d23_lim=0, target_surplus=None, asym_mode=False, time_s=25.0))
        # Now test d23_lim = 1, 2, 3, 4 targeting surplus >= 9 (instant d=10 record!)
        for dl in [1, 2, 3, 4]:
            r = run_fast_d23(IW, X, f"{tname}_k3_d23le{dl}_ge9", kmax=3, d23_lim=dl, target_surplus=9, asym_mode=False, time_s=35.0)
            results.append(r)
        # Also test asymmetric baseR5 objective at d23_lim=2, 4!
        for dl in [2, 4]:
            r = run_fast_d23(IW, X, f"{tname}_k3_d23le{dl}_asymB5", kmax=3, d23_lim=dl, target_surplus=9, asym_mode=True, time_s=35.0)
            results.append(r)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b22a_baseR5_d23.json"
    with open(out_path, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "results": results}, f, indent=2)
    print(f"\nDONE B2-2a in {time.time()-t0:.1f}s -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
