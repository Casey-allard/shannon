#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-3 (C_5 x C_7^4 Record Push: 39,676 -> 39,684+ & d=19: 5.360B+):
Loads Wedge A's certified 39,676 witness ([101, 7, 60, 46, 7], b=7, d23=2, b-d23=5)
and attacks C_5 x C_7^4 via exact CP-SAT fiber-optimization & multi-fiber LNS:
  - Enforces Lemma B2-0a (U_1 cap U_4 = empty, 100% lossless for baseR5 AND strictly improving for s15_p0!)
  - Maximizes BOTH exact asymmetric baseR5 objective:
      W_baseR5(U) = 359 c_0 + 341 c_1 + 8(c_2 + c_3) + 26 c_4
    AND exact asymmetric s15_p0 objective:
      W_s15(U)    = 46990439 c_0 + 41253285 c_1 + 2504616(c_2 + c_3) + 8180458 c_4
  - Step 1: Fix (U_0, U_1, U_4) -> exact CP-SAT max |U_2| + |U_3| (instant 39,684 check!)
  - Step 2: Fix U_0 (or U_0 minus random/boundary subset) -> exact CP-SAT on (U_0_var, U_1, U_2, U_3, U_4)
  - Step 3: Fix (U_2, U_3) -> exact CP-SAT on (U_0, U_1, U_4) (pushes b upward!)
  - Step 4: Iterated alternating exact CP-SAT LNS with diverse random 108-set seeds and port unfreezing!
"""
import json, os, random, time
from itertools import product
from ortools.sat.python import cp_model

# Precompute C_7^4 (2401 vertices)
N4 = 7**4
COORDS = []
for idx in range(N4):
    x = idx
    c = []
    for _ in range(4):
        c.append(x % 7)
        x //= 7
    COORDS.append(tuple(c))
COORD_TO_IDX = {c: i for i, c in enumerate(COORDS)}

# Closed neighborhood of each vertex (size 81)
CLOSED_NBRS = []
DELTAS = list(product((-1, 0, 1), repeat=4))
for idx in range(N4):
    c = COORDS[idx]
    nb = [COORD_TO_IDX[tuple((c[k] + d[k]) % 7 for k in range(4))] for d in DELTAS]
    CLOSED_NBRS.append(nb)

# All 2401 maximal 16-cliques (2x2x2x2 boxes) in C_7^4
BOX_CLIQUES = []
BOX_DELTAS = list(product((0, 1), repeat=4))
for idx in range(N4):
    c = COORDS[idx]
    BOX_CLIQUES.append([COORD_TO_IDX[tuple((c[k] + d[k]) % 7 for k in range(4))] for d in BOX_DELTAS])

W_B5 = (359, 341, 8, 8, 26)
# Note: in s15SepP0 C5 embedding: U_0=46990439, U_1=2504616, U_2=41253285, U_3=8180458, U_4=2504616
# Paired via tau(h) = 2h mod 5: v_0*U_0 + v_1*U_2 + v_2*U_4 + v_3*U_1 + v_4*U_3
W_S15 = (46990439, 41253285, 2504616, 2504616, 8180458)

def verify_c5_c7_4(fibers):
    # Check 0 conflicts in C_5 x C_7^4
    nbr_sets = [set(CLOSED_NBRS[v]) for v in range(N4)]
    for h in range(5):
        fh = fibers[h]
        assert len(fh) == len(set(fh)), f"dup in fiber {h}"
        for i in range(len(fh)):
            u = fh[i]
            for j in range(i+1, len(fh)):
                assert fh[j] not in nbr_sets[u], f"intra-fiber conflict {h}: {u},{fh[j]}"
        h2 = (h + 1) % 5
        for u in fh:
            for v in fibers[h2]:
                assert v not in nbr_sets[u], f"cross-fiber conflict {h}-{h2}: {u},{v}"
    cnts = [len(fibers[h]) for h in range(5)]
    w_b5 = sum(W_B5[h] * cnts[h] for h in range(5))
    w_s15 = sum(W_S15[h] * cnts[h] for h in range(5))
    return cnts, w_b5, w_s15

def save_witness(fibers, path, tag):
    cnts, w_b5, w_s15 = verify_c5_c7_4(fibers)
    verts = []
    for h in range(5):
        for v in sorted(fibers[h]):
            verts.append([h, list(COORDS[v])])
    obj = {
        "tag": tag,
        "target_graph": "C_7^9 / C_7^19",
        "catalyst_graph": "C_5 x C_7^4",
        "H": "C5",
        "d": 4,
        "size": sum(cnts),
        "h_counts": cnts,
        "baseR5_lift_size": w_b5,
        "s15_lift_size": w_s15,
        "vertices": verts,
    }
    with open(path, "w") as f:
        json.dump(obj, f)
    print(f"  [SAVED NEW RECORD!] {tag}: counts={cnts} baseR5={w_b5:,} s15={w_s15:,} -> {path}", flush=True)

def solve_u23_given_u014(u0, u1, u4, time_s=45.0, init_u2=None, init_u3=None):
    """Exact CP-SAT maximizing |U_2| + |U_3| given fixed (U_0, U_1, U_4)."""
    blk2 = set()
    for v in u1: blk2.update(CLOSED_NBRS[v])
    blk3 = set()
    for v in u4: blk3.update(CLOSED_NBRS[v])
    cand2 = [v for v in range(N4) if v not in blk2]
    cand3 = [v for v in range(N4) if v not in blk3]
    in2 = {v: i for i, v in enumerate(cand2)}
    in3 = {v: i for i, v in enumerate(cand3)}
    m = cp_model.CpModel()
    x2 = [m.NewBoolVar(f"x2_{i}") for i in range(len(cand2))]
    x3 = [m.NewBoolVar(f"x3_{i}") for i in range(len(cand3))]
    # Strongest clique formulation: for every 2x2x2x2 box in C_7^4, at most 1 vertex from U_2 union U_3!
    # Because U_2 union U_3 is an independent set in C_7^4!
    # Wait: every pair of adjacent vertices in C_7^4 lies in at least one 2x2x2x2 box!
    # Proof: if |a_k - b_k| <= 1 mod 7, there is a shift c_k such that both a_k, b_k in {c_k, c_k+1 mod 7}!
    # So the 2401 16-box constraints are 100% EXACT and COMPLETE for independence of U_2 union U_3!!
    for box in BOX_CLIQUES:
        lits = []
        for v in box:
            if v in in2: lits.append(x2[in2[v]])
            if v in in3: lits.append(x3[in3[v]])
        if len(lits) >= 2:
            m.Add(sum(lits) <= 1)
    if init_u2 is not None:
        s2, s3 = set(init_u2), set(init_u3)
        for v, i in in2.items(): m.AddHint(x2[i], 1 if v in s2 else 0)
        for v, i in in3.items(): m.AddHint(x3[i], 1 if v in s3 else 0)
    m.Maximize(sum(x2) + sum(x3))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    u2_new = [cand2[i] for i in range(len(cand2)) if solver.Value(x2[i])]
    u3_new = [cand3[i] for i in range(len(cand3)) if solver.Value(x3[i])]
    return solver.StatusName(st), u2_new, u3_new, int(solver.BestObjectiveBound())

def solve_u014_given_u23(u2, u3, weights, time_s=45.0, init_fibers=None, disjoint_14=True):
    """Exact CP-SAT maximizing w0*|U_0| + w1*|U_1| + w4*|U_4| given fixed (U_2, U_3).
    Note: U_0 can be ANY vertex in C_7^4; U_1 avoids N[U_2]; U_4 avoids N[U_3].
    Constraints: U_0 union U_1 is indep (2401 boxes), U_0 union U_4 is indep (2401 boxes),
    and optionally U_1 cap U_4 = empty (Lemma B2-0a, lossless for baseR5/s15)."""
    blk1 = set()
    for v in u2: blk1.update(CLOSED_NBRS[v])
    blk4 = set()
    for v in u3: blk4.update(CLOSED_NBRS[v])
    cand1 = [v for v in range(N4) if v not in blk1]
    cand4 = [v for v in range(N4) if v not in blk4]
    in1 = {v: i for i, v in enumerate(cand1)}
    in4 = {v: i for i, v in enumerate(cand4)}
    m = cp_model.CpModel()
    x0 = [m.NewBoolVar(f"x0_{v}") for v in range(N4)]
    x1 = [m.NewBoolVar(f"x1_{i}") for i in range(len(cand1))]
    x4 = [m.NewBoolVar(f"x4_{i}") for i in range(len(cand4))]
    for box in BOX_CLIQUES:
        lits01 = [x0[v] for v in box] + [x1[in1[v]] for v in box if v in in1]
        m.Add(sum(lits01) <= 1)
        lits04 = [x0[v] for v in box] + [x4[in4[v]] for v in box if v in in4]
        m.Add(sum(lits04) <= 1)
    if disjoint_14:
        for v, i1 in in1.items():
            if v in in4:
                m.Add(x1[i1] + x4[in4[v]] <= 1)
    if init_fibers is not None:
        s0, s1, s4 = set(init_fibers[0]), set(init_fibers[1]), set(init_fibers[4])
        for v in range(N4): m.AddHint(x0[v], 1 if v in s0 else 0)
        for v, i in in1.items(): m.AddHint(x1[i], 1 if v in s1 else 0)
        for v, i in in4.items(): m.AddHint(x4[i], 1 if v in s4 else 0)
    m.Maximize(weights[0]*sum(x0) + weights[1]*sum(x1) + weights[4]*sum(x4))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    u0_new = [v for v in range(N4) if solver.Value(x0[v])]
    u1_new = [cand1[i] for i in range(len(cand1)) if solver.Value(x1[i])]
    u4_new = [cand4[i] for i in range(len(cand4)) if solver.Value(x4[i])]
    return solver.StatusName(st), u0_new, u1_new, u4_new

def solve_joint_lns(fibers, fix_u0_frac, fix_u23_frac, weights, rng, time_s=45.0, min_target=None):
    """Jointly optimize ALL 5 fibers simultaneously while fixing a random subset of U_0 and U_2/U_3!
    Uses the EXACT 2401-box clique formulation for all 5 C_5 edges!"""
    u0, u1, u2, u3, u4 = fibers
    keep0 = set(rng.sample(u0, int(len(u0) * fix_u0_frac))) if fix_u0_frac > 0 else set()
    keep2 = set(rng.sample(u2, int(len(u2) * fix_u23_frac))) if fix_u23_frac > 0 else set()
    keep3 = set(rng.sample(u3, int(len(u3) * fix_u23_frac))) if fix_u23_frac > 0 else set()

    # Forbidden sets from fixed vertices
    forb = [set() for _ in range(5)]
    def mark_keep(h, kset):
        for v in kset:
            for nb in CLOSED_NBRS[v]:
                if nb != v:
                    forb[h].add(nb)
                forb[(h-1)%5].add(nb)
                forb[(h+1)%5].add(nb)
    mark_keep(0, keep0)
    mark_keep(2, keep2)
    mark_keep(3, keep3)

    m = cp_model.CpModel()
    x = [{} for _ in range(5)]
    for h in range(5):
        kset = keep0 if h == 0 else (keep2 if h == 2 else (keep3 if h == 3 else set()))
        for v in range(N4):
            if v in kset:
                x[h][v] = m.NewConstant(1)
            elif v not in forb[h]:
                x[h][v] = m.NewBoolVar(f"x_{h}_{v}")
    # 5 C_5 edges: (0,1), (1,2), (2,3), (3,4), (4,0), each enforced by the 2401 16-box cliques!
    for h in range(5):
        h2 = (h + 1) % 5
        xh, xh2 = x[h], x[h2]
        for box in BOX_CLIQUES:
            lits = []
            const1 = 0
            for v in box:
                if v in xh:
                    if v in (keep0 if h==0 else (keep2 if h==2 else (keep3 if h==3 else ()))):
                        const1 += 1
                    else:
                        lits.append(xh[v])
                if v in xh2:
                    if v in (keep0 if h2==0 else (keep2 if h2==2 else (keep3 if h2==3 else ()))):
                        const1 += 1
                    else:
                        lits.append(xh2[v])
            if const1 == 0 and len(lits) >= 2:
                m.Add(sum(lits) <= 1)
            elif const1 == 1 and len(lits) >= 1:
                for lit in lits:
                    m.Add(lit == 0)
    # Lemma B2-0a: U_1 cap U_4 = empty (lossless for baseR5 and s15!)
    for v in range(N4):
        if v in x[1] and v in x[4]:
            m.Add(x[1][v] + x[4][v] <= 1)

    # Hints from current solution
    cur_sets = [set(fibers[h]) for h in range(5)]
    for h in range(5):
        kset = keep0 if h == 0 else (keep2 if h == 2 else (keep3 if h == 3 else set()))
        for v, var in x[h].items():
            if v not in kset:
                m.AddHint(var, 1 if v in cur_sets[h] else 0)

    obj_expr = sum(weights[h] * var for h in range(5) for var in x[h].values())
    if min_target is not None:
        m.Add(obj_expr >= min_target)
    m.Maximize(obj_expr)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        new_f = [[v for v, var in x[h].items() if solver.Value(var) == 1] for h in range(5)]
        return solver.StatusName(st), new_f
    return solver.StatusName(st), None

def main():
    t0 = time.time()
    wit_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d4_pow9_39676.json"
    with open(wit_path) as f:
        w = json.load(f)
    fibers = [[] for _ in range(5)]
    for h, coord in w["vertices"]:
        fibers[h].append(COORD_TO_IDX[tuple(coord)])
    cnts, best_b5, best_s15 = verify_c5_c7_4(fibers)
    best_b5_fibers = [list(f) for f in fibers]
    best_s15_fibers = [list(f) for f in fibers]
    print(f"Loaded seed 39676: counts={cnts} baseR5={best_b5:,} s15={best_s15:,}", flush=True)

    log = {"seed_counts": cnts, "seed_baseR5": best_b5, "seed_s15": best_s15, "steps": []}

    # STEP 1: Exact CP-SAT max |U_2|+|U_3| given fixed (U_0, U_1, U_4)
    print("\n=== STEP 1: Exact CP-SAT max |U_2|+|U_3| given fixed (U_0, U_1, U_4) ===", flush=True)
    st, u2n, u3n, ub23 = solve_u23_given_u014(fibers[0], fibers[1], fibers[4], time_s=45.0, init_u2=fibers[2], init_u3=fibers[3])
    cand = [fibers[0], fibers[1], u2n, u3n, fibers[4]]
    c1, wb1, ws1 = verify_c5_c7_4(cand)
    print(f"  Step 1 result: st={st} |U_2|+|U_3|={len(u2n)+len(u3n)} (ub={ub23}) counts={c1} baseR5={wb1:,} s15={ws1:,}", flush=True)
    log["steps"].append({"step": "fix_u014_exact_u23", "status": st, "counts": c1, "ub23": ub23, "baseR5": wb1, "s15": ws1})
    if wb1 > best_b5:
        best_b5, best_b5_fibers = wb1, cand
        save_witness(cand, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb1}.json", f"pow9_{wb1}")
    if ws1 > best_s15:
        best_s15, best_s15_fibers = ws1, cand
        save_witness(cand, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow19_{ws1}.json", f"pow19_{ws1}")

    # STEP 2: Exact alternating (U_0, U_1, U_4) <-> (U_2, U_3) under BOTH baseR5 and s15 weights!
    print("\n=== STEP 2: Alternating exact CP-SAT (U014 <-> U23) under baseR5 & s15 ===", flush=True)
    for mode, wts in [("baseR5", W_B5), ("s15", (470, 413, 25, 25, 82))]:
        cur = [list(f) for f in best_b5_fibers]
        for it in range(5):
            st_a, u0n, u1n, u4n = solve_u014_given_u23(cur[2], cur[3], wts, time_s=30.0, init_fibers=cur)
            cur = [u0n, u1n, cur[2], cur[3], u4n]
            c_a, wb_a, ws_a = verify_c5_c7_4(cur)
            print(f"  [{mode} alt {it} U014] st={st_a} counts={c_a} baseR5={wb_a:,} s15={ws_a:,}", flush=True)
            if wb_a > best_b5:
                best_b5, best_b5_fibers = wb_a, [list(f) for f in cur]
                save_witness(cur, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb_a}.json", f"pow9_{wb_a}")
            if ws_a > best_s15:
                best_s15, best_s15_fibers = ws_a, [list(f) for f in cur]
                save_witness(cur, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow19_{ws_a}.json", f"pow19_{ws_a}")
            st_b, u2n, u3n, _ = solve_u23_given_u014(cur[0], cur[1], cur[4], time_s=30.0, init_u2=cur[2], init_u3=cur[3])
            cur_new = [cur[0], cur[1], u2n, u3n, cur[4]]
            c_b, wb_b, ws_b = verify_c5_c7_4(cur_new)
            print(f"  [{mode} alt {it} U23 ] st={st_b} counts={c_b} baseR5={wb_b:,} s15={ws_b:,}", flush=True)
            if wb_b > best_b5:
                best_b5, best_b5_fibers = wb_b, [list(f) for f in cur_new]
                save_witness(cur_new, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb_b}.json", f"pow9_{wb_b}")
            if ws_b > best_s15:
                best_s15, best_s15_fibers = ws_b, [list(f) for f in cur_new]
                save_witness(cur_new, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow19_{ws_b}.json", f"pow19_{ws_b}")
            if c_b == c_a and set(cur_new[2]) == set(cur[2]) and set(cur_new[3]) == set(cur[3]):
                break
            cur = cur_new

    # STEP 3: Joint 5-Fiber CP-SAT LNS (fixing 65%-85% of U_0 and 50%-75% of U_2/U_3, unfreezing ALL ports + boundary!)
    print("\n=== STEP 3: Joint 5-Fiber CP-SAT LNS (24 rounds) ===", flush=True)
    rng = random.Random(20261207)
    cur_f = [list(f) for f in best_b5_fibers]
    schedule = [
        (0.85, 0.70, W_B5, 25.0),
        (0.80, 0.65, W_B5, 25.0),
        (0.75, 0.60, W_B5, 30.0),
        (0.70, 0.50, W_B5, 30.0),
        (0.80, 0.00, W_B5, 30.0),   # fix 80% U_0, FREE ALL of U_1, U_2, U_3, U_4!
        (0.75, 0.00, W_B5, 30.0),
        (0.00, 0.75, W_B5, 30.0),   # fix 75% U_2/U_3, FREE ALL of U_0, U_1, U_4!
        (0.00, 0.70, W_B5, 30.0),
    ]
    for rd in range(24):
        f0, f23, wts, ts = schedule[rd % len(schedule)]
        # Every 4th round, optimize s15 weights directly!
        use_s15 = (rd % 4 == 3)
        if use_s15:
            wts = (470, 413, 25, 25, 82)
            base_f = best_s15_fibers
        else:
            base_f = cur_f
        st, nf = solve_joint_lns(base_f, f0, f23, wts, rng, time_s=ts)
        if nf is not None:
            cn, wbn, wsn = verify_c5_c7_4(nf)
            improved = ""
            if wbn > best_b5:
                best_b5, best_b5_fibers = wbn, [list(f) for f in nf]
                cur_f = [list(f) for f in nf]
                improved += " [NEW POW9 RECORD!]"
                save_witness(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wbn}.json", f"pow9_{wbn}")
            elif wbn == best_b5 and not use_s15:
                cur_f = [list(f) for f in nf]  # plateau walk!
            if wsn > best_s15:
                best_s15, best_s15_fibers = wsn, [list(f) for f in nf]
                improved += " [NEW POW19 RECORD!]"
                save_witness(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow19_{wsn}.json", f"pow19_{wsn}")
            print(f"  [LNS rd={rd:02d} {'s15' if use_s15 else 'b5 ':3s} f0={f0} f23={f23}] st={st} counts={cn} baseR5={wbn:,} s15={wsn:,}{improved}", flush=True)
            log["steps"].append({"rd": rd, "mode": "s15" if use_s15 else "b5", "f0": f0, "f23": f23, "status": st, "counts": cn, "baseR5": wbn, "s15": wsn})
        else:
            print(f"  [LNS rd={rd:02d}] st={st} None", flush=True)

    log["best_baseR5"] = best_b5
    log["best_baseR5_counts"] = [len(f) for f in best_b5_fibers]
    log["best_s15"] = best_s15
    log["best_s15_counts"] = [len(f) for f in best_s15_fibers]
    log["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b23_c5_c7_4_push.json"
    with open(out_path, "w") as f:
        json.dump(log, f, indent=2)
    print(f"\nDONE in {log['elapsed_sec']}s: best_baseR5={best_b5:,} best_s15={best_s15:,} -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
