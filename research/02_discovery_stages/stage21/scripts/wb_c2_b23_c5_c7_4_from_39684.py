#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-3 (Seeded from Wedge A's new 39,684 [95,13,64,37,13] witness!):
Targets TWO simultaneous world-record pushes on C_5 x C_7^4:
  1. Push b - d_{23} from 6 -> >= 7 => alpha(C_7^9) >= 39,692 (+8 over 39,684!) AND alpha(C_7^{19}) >= 5.362B+!
  2. Even at b - d_{23} == 6 (39,684), walk DOWN d_{23} from 7 -> 6, 5, 4, 3, 2 under EXACT UNROUNDED W_S15
     (every -1 step in d_{23} at fixed b - d_{23} = 6 IMMEDIATELY adds +61,312 to alpha(C_7^{19}) above 5,359,696,580!!).
First tests exact CP-SAT on (U_2, U_3) given fixed (U_0, U_1, U_4), then alternating (U014 <-> U23),
then 24 rounds of joint 5-fiber CP-SAT LNS with exact unrounded W_S15 and W_B5 + Lemma B2-0a!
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
    b = 108 - cnts[0]
    d23 = 108 - (cnts[2] + cnts[3])
    with open(path, "w") as f:
        json.dump({
            "record_id": tag, "target_graph": "C_7^9 / C_7^19", "catalyst_graph": "C_5 x C_7^4",
            "H": "C5", "H_size": 5, "c5_adj": "std_014", "d": 4, "size": sum(cnts),
            "h_counts": cnts, "b_ports": b, "dh_deficit": d23, "b_minus_dh": b - d23,
            "baseR5_lift_size": wb, "s15_lift_size": ws, "vertices": verts
        }, f)
    print(f"  *** [NEW WORLD RECORD SAVED!] {tag}: counts={cnts} (b={b}, d23={d23}, b-d23={b-d23}) baseR5={wb:,} s15={ws:,} -> {path} ***", flush=True)

def solve_u23_given_u014(fibers, time_s=30.0):
    u0, u1, u2, u3, u4 = fibers
    blk2 = set(); blk3 = set()
    for v in u1: blk2.update(CLOSED_NBRS[v])
    for v in u4: blk3.update(CLOSED_NBRS[v])
    cand2 = [v for v in range(N4) if v not in blk2]
    cand3 = [v for v in range(N4) if v not in blk3]
    in2 = {v: i for i, v in enumerate(cand2)}
    in3 = {v: i for i, v in enumerate(cand3)}
    m = cp_model.CpModel()
    x2 = [m.NewBoolVar(f"x2_{i}") for i in range(len(cand2))]
    x3 = [m.NewBoolVar(f"x3_{i}") for i in range(len(cand3))]
    for box in BOX_CLIQUES:
        lits = []
        for v in box:
            if v in in2: lits.append(x2[in2[v]])
            if v in in3: lits.append(x3[in3[v]])
        if len(lits) >= 2: m.Add(sum(lits) <= 1)
    s2, s3 = set(u2), set(u3)
    for v, i in in2.items(): m.AddHint(x2[i], 1 if v in s2 else 0)
    for v, i in in3.items(): m.AddHint(x3[i], 1 if v in s3 else 0)
    m.Maximize(sum(x2) + sum(x3))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    u2n = [cand2[i] for i in range(len(cand2)) if solver.Value(x2[i])]
    u3n = [cand3[i] for i in range(len(cand3)) if solver.Value(x3[i])]
    return solver.StatusName(st), [u0, u1, u2n, u3n, u4]

def solve_lns(fibers, fix_u0_frac, fix_u23_frac, weights, rng, time_s=35.0):
    u0, u1, u2, u3, u4 = fibers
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
    ksets = [keep0, set(), keep2, keep3, set()]
    for h in range(5):
        kh = ksets[h]
        for v in range(N4):
            if v in kh: x[h][v] = m.NewConstant(1)
            elif v not in forb[h]: x[h][v] = m.NewBoolVar(f"x_{h}_{v}")
    for h in range(5):
        h2 = (h + 1) % 5
        xh, xh2 = x[h], x[h2]
        kh, kh2 = ksets[h], ksets[h2]
        for box in BOX_CLIQUES:
            lits = []; c1 = 0
            for v in box:
                if v in xh:
                    if v in kh: c1 += 1
                    else: lits.append(xh[v])
                if v in xh2:
                    if v in kh2: c1 += 1
                    else: lits.append(xh2[v])
            if c1 == 0 and len(lits) >= 2: m.Add(sum(lits) <= 1)
            elif c1 == 1 and len(lits) >= 1:
                for lit in lits: m.Add(lit == 0)
    # Lemma B2-0a: U_1 cap U_4 = empty (lossless for baseR5, strictly +61,312*s for s15!)
    for v in range(N4):
        if v in x[1] and v in x[4]:
            m.Add(x[1][v] + x[4][v] <= 1)
    cur_sets = [set(fibers[h]) for h in range(5)]
    for h in range(5):
        kh = ksets[h]
        for v, var in x[h].items():
            if v not in kh: m.AddHint(var, 1 if v in cur_sets[h] else 0)
    m.Maximize(sum(weights[h] * var for h in range(5) for var in x[h].values()))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return solver.StatusName(st), [[v for v, var in x[h].items() if solver.Value(var) == 1] for h in range(5)]
    return solver.StatusName(st), None

def main():
    t0 = time.time()
    wit_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json"
    with open(wit_path) as f:
        w = json.load(f)
    fibers = [[] for _ in range(5)]
    for h, coord in w["vertices"]:
        fibers[h].append(COORD_TO_IDX[tuple(coord)])
    cnts, best_b5, best_s15 = verify_c5_c7_4(fibers)
    best_b5_f = [list(f) for f in fibers]
    best_s15_f = [list(f) for f in fibers]
    print(f"Loaded Wedge A 39,684 seed: counts={cnts} baseR5={best_b5:,} s15={best_s15:,}", flush=True)

    steps = []
    # STEP 1: Exact CP-SAT on (U_2, U_3) given fixed (U_0, U_1, U_4)!
    st, nf = solve_u23_given_u014(fibers, time_s=40.0)
    cn, wb, ws = verify_c5_c7_4(nf)
    print(f"  [Step 1 fix_u014_u23] st={st} counts={cn} baseR5={wb:,} s15={ws:,}", flush=True)
    steps.append({"step": "fix_u014_u23", "st": st, "counts": cn, "baseR5": wb, "s15": ws})
    if wb > best_b5:
        best_b5, best_b5_f = wb, nf
        save_wit(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb}_pow19_{ws}.json", f"wb_c2_pow9_{wb}")
    if ws > best_s15:
        best_s15, best_s15_f = ws, nf
        save_wit(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb}_pow19_{ws}.json", f"wb_c2_pow19_{ws}")

    # STEP 2: 24 Rounds of Exact Unrounded W_S15 (walks d_{23} DOWN from 7 -> 6,5,4... AND pushes b-d_{23} -> 7!)
    rng = random.Random(2026120777)
    cur = [list(f) for f in best_s15_f]
    sched = [
        ("s15", W_S15, 0.80, 0.65, 30.0),
        ("s15", W_S15, 0.75, 0.55, 30.0),
        ("s15", W_S15, 0.70, 0.45, 35.0),
        ("s15", W_S15, 0.85, 0.00, 35.0),
        ("s15", W_S15, 0.00, 0.80, 35.0),
        ("s15", W_S15, 0.65, 0.45, 35.0),
        ("b5",  W_B5,  0.70, 0.45, 35.0),
        ("s15", W_S15, 0.60, 0.40, 35.0),
    ]
    for rd in range(24):
        mode, wts, f0, f23, ts = sched[rd % len(sched)]
        st, nf = solve_lns(cur, f0, f23, wts, rng, time_s=ts)
        if nf is not None:
            cn, wb, ws = verify_c5_c7_4(nf)
            imp = ""
            if wb > best_b5:
                best_b5, best_b5_f = wb, [list(f) for f in nf]
                cur = [list(f) for f in nf]
                imp += f" [NEW POW9 {wb:,}!!]"
                save_wit(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb}_pow19_{ws}.json", f"wb_c2_pow9_{wb}")
            if ws > best_s15:
                best_s15, best_s15_f = ws, [list(f) for f in nf]
                cur = [list(f) for f in nf]
                imp += f" [NEW POW19 {ws:,} (+{ws-5359696580:,})!!]"
                save_wit(nf, f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d4_pow9_{wb}_pow19_{ws}.json", f"wb_c2_pow19_{ws}")
            elif ws == best_s15:
                cur = [list(f) for f in nf]
            print(f"  [rd={rd:02d} {mode:3s} f0={f0} f23={f23}] st={st} counts={cn} baseR5={wb:,} s15={ws:,}{imp}", flush=True)
            steps.append({"rd": rd, "mode": mode, "st": st, "counts": cn, "baseR5": wb, "s15": ws})

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b23_c5_c7_4_from_39684.json"
    with open(out_path, "w") as f:
        json.dump({"seed_baseR5": 39684, "seed_s15": 5359696580, "best_baseR5": best_b5, "best_s15": best_s15,
                   "best_baseR5_counts": [len(f) for f in best_b5_f], "best_s15_counts": [len(f) for f in best_s15_f],
                   "elapsed_sec": round(time.time() - t0, 2), "steps": steps}, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f}s: best_baseR5={best_b5:,} best_s15={best_s15:,} -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
