#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-3 (Unrounded Exact W_S15 + W_B5 Push on C_5 x C_7^4):
Fixes the rounded-weight bug in wb_c2_b23_c5_c7_4_push.py (where (470,413,25,25,82) zeroed out
s15_p0's exact -61,312 * d_{23} gradient!!).
Exact linear objectives (both fit cleanly in int64: max ~ 5.4e9 << 9e18):
  - W_B5(U)  = 359 c0 + 341 c1 + 8(c2 + c3) + 26 c4
               = 39,636 + 8(b - d_{23}) - 341 d_{01} - 26 d_{04}
      Target: >= 39,677 (=> b - d_{23} >= 6 => 39,684+ NEW d=9 WORLD RECORD!)
  - W_S15(U) = 46990439 c0 + 41253285 c1 + 2504616(c2 + c3) + 8180458 c4
               = 5,345,465,940 + 2,443,304(b - d_{23}) - 61,312 d_{23} - ...
      Target: >= 5,357,559,837 (beating 5,357,559,836 via EITHER:
        (a) b=6, d23=1 => 5,357,621,148 (+61,312 over A2-2, +4,825,296 over Main.lean!),
        (b) b=5, d23=0 => 5,357,682,460 (+122,624 over A2-2!), OR
        (c) b - d_{23} >= 6 => 5,360,003,140+ (+2.44M over A2-2 AND 39,684+ on d=9!!)).
Also enforces Lemma B2-0a (U_1 cap U_4 = empty, 100% lossless for baseR5 and strictly improving +61,312*s for s15!).
"""
import json, os, random, time
from itertools import product
from ortools.sat.python import cp_model

N4 = 7**4
COORDS = []
for idx in range(N4):
    x = idx; c = []
    for _ in range(4): c.append(x % 7); x //= 7
    COORDS.append(tuple(c))
COORD_TO_IDX = {c: i for i, c in enumerate(COORDS)}
DELTAS = list(product((-1, 0, 1), repeat=4))
CLOSED_NBRS = [[COORD_TO_IDX[tuple((COORDS[idx][k]+d[k])%7 for k in range(4))] for d in DELTAS] for idx in range(N4)]
BOX_DELTAS = list(product((0, 1), repeat=4))
BOX_CLIQUES = [[COORD_TO_IDX[tuple((COORDS[idx][k]+d[k])%7 for k in range(4))] for d in BOX_DELTAS] for idx in range(N4)]

W_B5  = (359, 341, 8, 8, 26)
W_S15 = (46990439, 41253285, 2504616, 2504616, 8180458)

def verify_c5_c7_4(fibers):
    nbr_sets = [set(CLOSED_NBRS[v]) for v in range(N4)]
    for h in range(5):
        fh = fibers[h]
        assert len(fh) == len(set(fh))
        for i in range(len(fh)):
            u = fh[i]
            for j in range(i+1, len(fh)):
                assert fh[j] not in nbr_sets[u]
        h2 = (h + 1) % 5
        for u in fh:
            for v in fibers[h2]:
                assert v not in nbr_sets[u]
    cnts = [len(fibers[h]) for h in range(5)]
    return cnts, sum(W_B5[h]*cnts[h] for h in range(5)), sum(W_S15[h]*cnts[h] for h in range(5))

def save_wit(fibers, path, tag):
    cnts, wb, ws = verify_c5_c7_4(fibers)
    verts = [[h, list(COORDS[v])] for h in range(5) for v in sorted(fibers[h])]
    with open(path, "w") as f:
        json.dump({
            "tag": tag, "target_graph": "C_7^9 / C_7^19", "catalyst_graph": "C_5 x C_7^4",
            "H": "C5", "d": 4, "size": sum(cnts), "h_counts": cnts,
            "baseR5_lift_size": wb, "s15_lift_size": ws, "vertices": verts
        }, f)
    print(f"  *** [SAVED RECORD!] {tag}: counts={cnts} baseR5={wb:,} s15={ws:,} -> {path} ***", flush=True)

def solve_lns(fibers, fix_u0_frac, fix_u23_frac, weights, rng, time_s=35.0, min_target=None, fix_u01_set=None):
    """Joint 5-fiber exact CP-SAT LNS with exact 2401 16-box clique cuts + Lemma B2-0a."""
    u0, u1, u2, u3, u4 = fibers
    if fix_u01_set is not None:
        # Fix the 108-set S108 = U_0 union U_1, optimize partition (U_0, U_1) + full (U_2, U_3, U_4)!
        S108 = set(fix_u01_set)
        keep0 = set()
        keep2 = set(rng.sample(u2, int(len(u2) * fix_u23_frac))) if (fix_u23_frac > 0 and u2) else set()
        keep3 = set(rng.sample(u3, int(len(u3) * fix_u23_frac))) if (fix_u23_frac > 0 and u3) else set()
    else:
        S108 = None
        keep0 = set(rng.sample(u0, int(len(u0) * fix_u0_frac))) if fix_u0_frac > 0 else set()
        keep2 = set(rng.sample(u2, int(len(u2) * fix_u23_frac))) if fix_u23_frac > 0 else set()
        keep3 = set(rng.sample(u3, int(len(u3) * fix_u23_frac))) if fix_u23_frac > 0 else set()

    forb = [set() for _ in range(5)]
    def mark_keep(h, kset):
        for v in kset:
            for nb in CLOSED_NBRS[v]:
                if nb != v: forb[h].add(nb)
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
            if S108 is not None and h in (0, 1):
                if v in S108 and v not in forb[h]:
                    x[h][v] = m.NewBoolVar(f"x_{h}_{v}")
                continue
            if v in kset:
                x[h][v] = m.NewConstant(1)
            elif v not in forb[h]:
                x[h][v] = m.NewBoolVar(f"x_{h}_{v}")

    if S108 is not None:
        # Force every vertex of S108 into U_0 or U_1 (d_{01} = 0!)
        for v in S108:
            if v in x[0] and v in x[1]:
                m.Add(x[0][v] + x[1][v] == 1)
            elif v in x[0]:
                m.Add(x[0][v] == 1)
            elif v in x[1]:
                m.Add(x[1][v] == 1)
            else:
                return "INFEASIBLE_PRE", None
        # And U_4 cannot use S108 (disjoint from U_0 and U_1 by C_5 + Lemma B2-0a)
        for v in S108:
            if v in x[4]:
                m.Add(x[4][v] == 0)

    ksets = [keep0, set(), keep2, keep3, set()]
    for h in range(5):
        h2 = (h + 1) % 5
        xh, xh2 = x[h], x[h2]
        kh, kh2 = ksets[h], ksets[h2]
        for box in BOX_CLIQUES:
            lits = []
            c1 = 0
            for v in box:
                if v in xh:
                    if v in kh: c1 += 1
                    else: lits.append(xh[v])
                if v in xh2:
                    if v in kh2: c1 += 1
                    else: lits.append(xh2[v])
            if c1 == 0 and len(lits) >= 2:
                m.Add(sum(lits) <= 1)
            elif c1 == 1 and len(lits) >= 1:
                for lit in lits: m.Add(lit == 0)
            elif c1 >= 2:
                return "INFEASIBLE_PRE", None

    # Lemma B2-0a: U_1 cap U_4 = empty (100% lossless for W_B5 and strictly +61,312*s for W_S15!)
    for v in range(N4):
        if v in x[1] and v in x[4]:
            m.Add(x[1][v] + x[4][v] <= 1)

    # Warm-start hints from fibers
    cur_sets = [set(fibers[h]) for h in range(5)]
    for h in range(5):
        kh = ksets[h]
        for v, var in x[h].items():
            if v not in kh:
                m.AddHint(var, 1 if v in cur_sets[h] else 0)

    obj = sum(weights[h] * var for h in range(5) for var in x[h].values())
    if min_target is not None:
        m.Add(obj >= min_target)
    m.Maximize(obj)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        nf = [[v for v, var in x[h].items() if solver.Value(var) == 1] for h in range(5)]
        return solver.StatusName(st), nf
    return solver.StatusName(st), None

def main():
    t0 = time.time()
    wit_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d4_pow9_39676.json"
    with open(wit_path) as f:
        w = json.load(f)
    seed_f = [[] for _ in range(5)]
    for h, coord in w["vertices"]:
        seed_f[h].append(COORD_TO_IDX[tuple(coord)])
    cnts, best_b5, best_s15 = verify_c5_c7_4(seed_f)
    best_b5_f = [list(f) for f in seed_f]
    best_s15_f = [list(f) for f in seed_f]
    print(f"Loaded seed: counts={cnts} baseR5={best_b5:,} s15={best_s15:,}", flush=True)

    rng = random.Random(2026120799)
    steps = []

    # PHASE 1: Exact UNROUNDED W_S15 optimization fixing S108 = U_0 union U_1 (testing if SAME 108-set
    # admits b=6, d23=1 -> 5,357,621,148 or b=5, d23=0 -> 5,357,682,460 or b-d23 >= 6 -> 39,684+!!)!
    print("\n=== PHASE 1: Fixed S108 = U_0 U U_1 under EXACT UNROUNDED W_S15 and W_B5 ===", flush=True)
    S108_seed = sorted(set(seed_f[0]) | set(seed_f[1]))
    for tag, wts, f23, ts, tgt in [
        ("S108_exact_s15_freeU23", W_S15, 0.0, 60.0, None),
        ("S108_exact_s15_keep50U23", W_S15, 0.5, 45.0, None),
        ("S108_exact_b5_ge39684", W_B5, 0.0, 60.0, 39677),
    ]:
        st, nf = solve_lns(best_s15_f, 0.0, f23, wts, rng, time_s=ts, min_target=tgt, fix_u01_set=S108_seed)
        if nf is not None:
            cn, wb, ws = verify_c5_c7_4(nf)
            print(f"  [{tag}] st={st} counts={cn} baseR5={wb:,} s15={ws:,}", flush=True)
            steps.append({"tag": tag, "st": st, "counts": cn, "baseR5": wb, "s15": ws})
            if wb > best_b5:
                best_b5, best_b5_f = wb, nf
                save_wit(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb}.json", f"pow9_{wb}")
            if ws > best_s15:
                best_s15, best_s15_f = ws, nf
                save_wit(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow19_{ws}.json", f"pow19_{ws}")
        else:
            print(f"  [{tag}] st={st} None", flush=True)
            steps.append({"tag": tag, "st": st})

    # PHASE 2: 20 rounds of UNROUNDED exact W_S15 LNS (actively hunting b=6,d23=1 / b=5,d23=0 / b-d23>=6!)
    # AND alternating with W_B5 + random 60%-80% fixing!
    print("\n=== PHASE 2: 24 Rounds Exact Unrounded W_S15 & W_B5 Joint 5-Fiber LNS ===", flush=True)
    cur_s15 = [list(f) for f in best_s15_f]
    sched = [
        ("s15", W_S15, 0.80, 0.65, 30.0),
        ("s15", W_S15, 0.75, 0.55, 35.0),
        ("s15", W_S15, 0.70, 0.45, 35.0),
        ("s15", W_S15, 0.85, 0.00, 35.0),
        ("s15", W_S15, 0.00, 0.80, 35.0),
        ("b5",  W_B5,  0.65, 0.45, 35.0),
        ("b5",  W_B5,  0.60, 0.40, 35.0),
        ("s15", W_S15, 0.65, 0.50, 35.0),
    ]
    for rd in range(24):
        mode, wts, f0, f23, ts = sched[rd % len(sched)]
        base = cur_s15 if mode == "s15" else best_b5_f
        st, nf = solve_lns(base, f0, f23, wts, rng, time_s=ts)
        if nf is not None:
            cn, wb, ws = verify_c5_c7_4(nf)
            imp = ""
            if wb > best_b5:
                best_b5, best_b5_f = wb, [list(f) for f in nf]
                imp += " [NEW POW9 RECORD!!]"
                save_wit(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb}.json", f"pow9_{wb}")
            if ws > best_s15:
                best_s15, best_s15_f = ws, [list(f) for f in nf]
                cur_s15 = [list(f) for f in nf]
                imp += f" [NEW POW19 RECORD +{ws-5357559836:,}!!]"
                save_wit(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow19_{ws}.json", f"pow19_{ws}")
            elif ws == best_s15 and mode == "s15":
                cur_s15 = [list(f) for f in nf]
            print(f"  [rd={rd:02d} {mode:3s} f0={f0} f23={f23}] st={st} counts={cn} baseR5={wb:,} s15={ws:,}{imp}", flush=True)
            steps.append({"rd": rd, "mode": mode, "st": st, "counts": cn, "baseR5": wb, "s15": ws})

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b23_c5_c7_4_exact_push.json"
    with open(out_path, "w") as f:
        json.dump({"best_baseR5": best_b5, "best_s15": best_s15,
                   "best_baseR5_counts": [len(f) for f in best_b5_f],
                   "best_s15_counts": [len(f) for f in best_s15_f],
                   "elapsed_sec": round(time.time() - t0, 2), "steps": steps}, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f}s: best_baseR5={best_b5:,} best_s15={best_s15:,} -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
