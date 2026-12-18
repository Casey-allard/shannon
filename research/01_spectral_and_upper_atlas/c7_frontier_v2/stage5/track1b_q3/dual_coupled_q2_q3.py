#!/usr/bin/env python3
"""
WEAPON B: Dual Fixed-X Coupled 2-Replica (q=2) & 3-Replica (q=3 LB-AC4) Collective Cavity Solver!
Key Breakthroughs Combined:
1. Unfreezes BOTH I_0 and I_1 (and I_2 for q=3!) simultaneously on an expanded candidate pool W
   (B_5 K=3 + ALL cnt<=2 soft-network vertices of the entire 16,807-vertex torus!), abolishing
   ValidTuple and single-site self_mem completely!
2. Exploits the discovered magic interlocking of B_5 orientations oi=369 (ref367) and oi=220 (X_tandon),
   solving BOTH directions:
   - Direction 1: (I_0, I_1 [, I_2]) on oi=369 expanded pool vs FIXED X = X_tandon (warm-started with baseR5!)
   - Direction 2: (I_0, I_1 [, I_2]) on oi=220 expanded pool vs FIXED X = ref367
3. Tests BOTH full-367 AND below-jamming sacrificial regimes:
   - q=2: (367, 367), (367, 366), (367, 365), (367, 364) -> pure-BPZ > 3.2588391806 OR card10 >= 135,092!
   - q=3 (LB-AC4): (367, 367, 367), (367, 366, 366), (367, 365, 365) -> card15 >= 49,652,960!
4. Live CP-SAT callback evaluates EXACT pure-BPZ / card10 / card15 on EVERY improving solution and
   immediately verifies & saves any WORLD RECORD!
"""
import json, math, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d,
    score_q2_asym, score_q3_lb_ac4, eval_bpz_tower_rate,
    verify_indep_5d, verify_sep_5d, log, WAVE25_RATE, TARGET_D10, TARGET_D15
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

REF367 = [int(x) for x in D["I_tandon"]]
XTAN = [int(x) for x in D["X_tandon"]]
BASE_I0 = sorted([int(x) for x in D["tB5"]] + [int(x) for x in D["tPH5"]])
BASE_I1 = sorted([int(x) for x in D["tB5"]] + [int(x) for x in D["tPV5"]])
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]

T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv_382[:, 0]
B5_INT382 = np.array(sorted({tuple(((k * c0) % 382).tolist()) for k in range(382)}), dtype=np.int64)

def build_expanded_pool(seed_I, perm, sm, phi, K=3, include_soft_cnt2=True, extra_verts=None):
    """Build candidate pool W = B_5(perm, sm, phi) K-nearest corners ∪ seed_I ∪ all cnt<=2 soft vertices."""
    Q = B5_INT382[:, perm].copy()
    for d in range(5):
        if (sm >> d) & 1:
            Q[:, d] = (382 - Q[:, d]) % 382
    pts = (Q.astype(np.float64) * (7.0 / 382.0) + np.array(phi, dtype=np.float64)) % 7.0
    pool = set(int(v) for v in seed_I)
    if extra_verts:
        pool.update(int(v) for v in extra_verts)
    for i in range(382):
        p = pts[i]
        fl = np.floor(p).astype(int)
        fr = p - fl
        base_m = 0
        dists = []
        for d in range(5):
            if fr[d] >= 0.5: base_m |= (1 << d)
            dists.append((abs(fr[d] - 0.5), d))
        dists.sort()
        cm = [base_m] + [base_m ^ (1 << d) for _, d in dists]
        if K >= 4:
            cm.append(base_m ^ (1 << dists[0][1]) ^ (1 << dists[1][1]))
        for m in cm[:K]:
            pool.add(int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)])))
    if include_soft_cnt2:
        cnt = [0]*16807
        for u in seed_I:
            for w in NBR_LIST[u]:
                cnt[w] += 1
        for v in range(16807):
            if cnt[v] <= 2:
                pool.add(v)
    return sorted(pool)

def save_verified_q2(tag, B, P0, P1, X, q2, bpz_r, bpz_info):
    okB, _ = verify_indep_5d(B); ok0, _ = verify_indep_5d(P0); ok1, _ = verify_indep_5d(P1); okX, _ = verify_indep_5d(X)
    okS0, _ = verify_sep_5d(B, P0); okS1, _ = verify_sep_5d(B, P1)
    assert okB and ok0 and ok1 and okX and okS0 and okS1, "Q2 Standalone verification FAILED!"
    outp = os.path.join(OUT_DIR, f"WORLD_RECORD_DUALQ2_{tag}_b{len(P0)}_{len(P1)}_N{q2['N']}.json")
    with open(outp, "w") as f:
        json.dump({"tag": tag, "B": B, "P0": P0, "P1": P1, "X": X,
                   "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
    log(f"    🔥🔥🔥 SAVED 100% VERIFIED Q2 WORLD RECORD TO {outp} 🔥🔥🔥")

def save_verified_q3(tag, B, P0, P1, P2, X, q3):
    for name, S in [("B", B), ("P0", P0), ("P1", P1), ("P2", P2), ("X", X)]:
        ok, bad = verify_indep_5d(S)
        assert ok, f"Q3 Indep failed on {name}: {bad}"
    for name, P in [("P0", P0), ("P1", P1), ("P2", P2)]:
        ok, bad = verify_sep_5d(B, P)
        assert ok, f"Q3 Sep(B,{name}) failed: {bad}"
    outp = os.path.join(OUT_DIR, f"WORLD_RECORD_DUALQ3_{tag}_b{len(P0)}_{len(P1)}_{len(P2)}_c15_{q3['card15']}.json")
    with open(outp, "w") as f:
        json.dump({"tag": tag, "B": B, "P0": P0, "P1": P1, "P2": P2, "X": X, "q3": q3}, f)
    log(f"    🔥🔥🔥 SAVED 100% VERIFIED Q3 WORLD RECORD TO {outp} 🔥🔥🔥")

class Q2Monitor(cp_model.CpSolverSolutionCallback):
    def __init__(self, W, x_vars, y_vars, X_pts, tag):
        super().__init__()
        self.W = W; self.x = x_vars; self.y = y_vars; self.X = X_pts; self.tag = tag
        self.best_bpz = 0.0; self.best_c10 = 0; self.found_wr = False; self.nsol = 0

    def on_solution_callback(self):
        self.nsol += 1
        I0 = [v for v in self.W if self.Value(self.x[v]) == 1]
        I1 = [v for v in self.W if self.Value(self.y[v]) == 1]
        s0, s1 = set(I0), set(I1)
        B = sorted(s0 & s1); P0 = sorted(s0 - s1); P1 = sorted(s1 - s0)
        q2 = score_q2_asym(B, P0, P1, self.X)
        bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
        is_wr = (bpz_r > WAVE25_RATE) or (q2["card10"] >= TARGET_D10)
        if bpz_r > self.best_bpz + 1e-8 or q2["card10"] > self.best_c10 or is_wr:
            if bpz_r > self.best_bpz: self.best_bpz = bpz_r
            if q2["card10"] > self.best_c10: self.best_c10 = q2["card10"]
            log(f"    [{self.tag} sol#{self.nsol} @{self.WallTime():.1f}s] |I0|={len(I0)} |I1|={len(I1)} b=({len(P0)},{len(P1)}) "
                f"drop={q2['dropped_both']} N={q2['N']} A={q2['X1']} D={q2['X0']} card10={q2['card10']} pure-BPZ={bpz_r:.10f}"
                + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if is_wr else ""))
            if is_wr and not self.found_wr:
                self.found_wr = True
                save_verified_q2(self.tag, B, P0, P1, self.X, q2, bpz_r, bpz_info)

class Q3Monitor(cp_model.CpSolverSolutionCallback):
    def __init__(self, W, x_vars, y_vars, z_vars, X_pts, tag):
        super().__init__()
        self.W = W; self.x = x_vars; self.y = y_vars; self.z = z_vars; self.X = X_pts; self.tag = tag
        self.best_c15 = 0; self.found_wr = False; self.nsol = 0

    def on_solution_callback(self):
        self.nsol += 1
        I0 = [v for v in self.W if self.Value(self.x[v]) == 1]
        I1 = [v for v in self.W if self.Value(self.y[v]) == 1]
        I2 = [v for v in self.W if self.Value(self.z[v]) == 1]
        s0, s1, s2 = set(I0), set(I1), set(I2)
        B = sorted(s0 & s1 & s2)
        P0 = sorted(s0 - set(B)); P1 = sorted(s1 - set(B)); P2 = sorted(s2 - set(B))
        q3 = score_q3_lb_ac4(B, P0, P1, P2, self.X)
        is_wr = (q3["card15"] >= TARGET_D15)
        if q3["card15"] > self.best_c15 or is_wr:
            self.best_c15 = q3["card15"]
            log(f"    [{self.tag} sol#{self.nsol} @{self.WallTime():.1f}s] |I|=({len(I0)},{len(I1)},{len(I2)}) "
                f"b={q3['b']} drop3={q3['dropped_triple']} N={q3['N']} D1={q3['D1']} D2={q3['D2']} "
                f"card15={q3['card15']} rate15={q3['rate15']:.10f}"
                + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if is_wr else ""))
            if is_wr and not self.found_wr:
                self.found_wr = True
                save_verified_q3(self.tag, B, P0, P1, P2, self.X, q3)

def solve_dual_q2(W, X_pts, sz0, sz1, w_b, tag, time_limit=30.0, workers=8, hint_I0=None, hint_I1=None, min_b0=9, max_drop=0):
    model = cp_model.CpModel()
    W_set = set(W)
    x = {v: model.NewBoolVar(f"x{v}") for v in W}
    y = {v: model.NewBoolVar(f"y{v}") for v in W}
    p0 = {v: model.NewBoolVar(f"p0_{v}") for v in W}
    p1 = {v: model.NewBoolVar(f"p1_{v}") for v in W}

    # Independence on W for x (I_0) and y (I_1)
    for u in W:
        xu, yu = x[u], y[u]
        for w in NBR_LIST[u]:
            if w > u and w in W_set:
                model.AddBoolOr([xu.Not(), x[w].Not()])
                model.AddBoolOr([yu.Not(), y[w].Not()])
        # p0[u] == x[u] AND NOT y[u], p1[u] == y[u] AND NOT x[u]
        model.Add(p0[u] <= xu)
        model.Add(p0[u] + yu <= 1)
        model.Add(p0[u] >= xu - yu)
        model.Add(p1[u] <= yu)
        model.Add(p1[u] + xu <= 1)
        model.Add(p1[u] >= yu - xu)

    model.Add(sum(x.values()) == sz0)
    model.Add(sum(y.values()) == sz1)
    model.Add(sum(p0.values()) >= min_b0)

    # Fixed X shadow constraints
    h0 = {}
    h1 = {}
    drops = []
    for xi in X_pts:
        Wx = [v for v in NBR_LIST[xi] if v in W_set]
        if not Wx:
            continue
        h0[xi] = model.NewBoolVar(f"h0_{xi}")
        h1[xi] = model.NewBoolVar(f"h1_{xi}")
        for v in Wx:
            model.AddImplication(p0[v], h0[xi])
            model.AddImplication(p1[v], h1[xi])
        if max_drop == 0:
            model.AddBoolOr([h0[xi].Not(), h1[xi].Not()])
        else:
            dr = model.NewBoolVar(f"dr_{xi}")
            model.Add(dr >= h0[xi] + h1[xi] - 1)
            drops.append(dr)
    if max_drop > 0 and drops:
        model.Add(sum(drops) <= max_drop)

    # Maximize w_b * b0 - sum(h0 + h1) - 100 * sum(drops)
    obj = w_b * sum(p0.values()) - sum(h0.values()) - sum(h1.values())
    if drops:
        obj = obj - 100 * sum(drops)
    model.Maximize(obj)

    if hint_I0 is not None and hint_I1 is not None:
        s0, s1 = set(hint_I0), set(hint_I1)
        for v in W:
            xv = 1 if v in s0 else 0
            yv = 1 if v in s1 else 0
            model.AddHint(x[v], xv)
            model.AddHint(y[v], yv)
            model.AddHint(p0[v], 1 if (xv == 1 and yv == 0) else 0)
            model.AddHint(p1[v], 1 if (yv == 1 and xv == 0) else 0)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    mon = Q2Monitor(W, x, y, X_pts, tag)
    st = solver.Solve(model, mon)
    log(f"  [{tag}] finished: status={solver.StatusName(st)} ({solver.WallTime():.1f}s) | best_bpz={mon.best_bpz:.10f} best_c10={mon.best_c10}")
    return mon.found_wr, mon.best_bpz

def solve_dual_q3(W, X_pts, sz0, sz1, sz2, tag, time_limit=45.0, workers=8, hard_d2_max=None, min_b0=12):
    model = cp_model.CpModel()
    W_set = set(W)
    x = {v: model.NewBoolVar(f"x{v}") for v in W}
    y = {v: model.NewBoolVar(f"y{v}") for v in W}
    z = {v: model.NewBoolVar(f"z{v}") for v in W}
    blk = {v: model.NewBoolVar(f"b{v}") for v in W}
    p0 = {v: model.NewBoolVar(f"p0_{v}") for v in W}
    p1 = {v: model.NewBoolVar(f"p1_{v}") for v in W}
    p2 = {v: model.NewBoolVar(f"p2_{v}") for v in W}

    for u in W:
        xu, yu, zu, bu = x[u], y[u], z[u], blk[u]
        for w in NBR_LIST[u]:
            if w > u and w in W_set:
                model.AddBoolOr([xu.Not(), x[w].Not()])
                model.AddBoolOr([yu.Not(), y[w].Not()])
                model.AddBoolOr([zu.Not(), z[w].Not()])
        # blk = x AND y AND z
        model.Add(bu <= xu); model.Add(bu <= yu); model.Add(bu <= zu)
        model.Add(bu >= xu + yu + zu - 2)
        # p_r = r - blk (so p_r == 1 iff u in I_r \ B)
        model.Add(p0[u] == xu - bu)
        model.Add(p1[u] == yu - bu)
        model.Add(p2[u] == zu - bu)

    model.Add(sum(x.values()) == sz0)
    model.Add(sum(y.values()) == sz1)
    model.Add(sum(z.values()) == sz2)
    model.Add(sum(p0.values()) >= min_b0)
    # Prevent trivial collapse (P0, P1, P2 pairwise distinct -> forbid vertices in 2 ports to kill D2 bloat!)
    # Exact pairwise-disjoint ports constraint: p0[u] + p1[u] + p2[u] <= 1!
    # Wait: by our exact D2 theorem, ANY vertex shared by 2 ports dumps ~5.3 X-verts into D2 for +1 b!
    for u in W:
        model.Add(p0[u] + p1[u] + p2[u] <= 1)

    h0, h1, h2, d2 = {}, {}, {}, {}
    for xi in X_pts:
        Wx = [v for v in NBR_LIST[xi] if v in W_set]
        if not Wx:
            continue
        h0[xi] = model.NewBoolVar(f"h0_{xi}")
        h1[xi] = model.NewBoolVar(f"h1_{xi}")
        h2[xi] = model.NewBoolVar(f"h2_{xi}")
        d2[xi] = model.NewBoolVar(f"d2_{xi}")
        for v in Wx:
            model.AddImplication(p0[v], h0[xi])
            model.AddImplication(p1[v], h1[xi])
            model.AddImplication(p2[v], h2[xi])
        # Hard drop3 = 0: h0 + h1 + h2 <= 2
        model.Add(h0[xi] + h1[xi] + h2[xi] <= 2)
        # d2 = 1 iff h0 + h1 + h2 == 2
        model.Add(d2[xi] >= h0[xi] + h1[xi] + h2[xi] - 1)

    if hard_d2_max is not None:
        model.Add(sum(d2.values()) <= hard_d2_max)

    # Exact LB-AC4 driver: maximize 20 * (b0 - D2) - sum(h0 + h1 + h2)
    model.Maximize(20 * (sum(p0.values()) - sum(d2.values())) - sum(h0.values()) - sum(h1.values()) - sum(h2.values()))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    mon = Q3Monitor(W, x, y, z, X_pts, tag)
    st = solver.Solve(model, mon)
    log(f"  [{tag}] finished: status={solver.StatusName(st)} ({solver.WallTime():.1f}s) | best_c15={mon.best_c15}")
    return mon.found_wr, mon.best_c15

def main():
    log("=== WEAPON B: Dual Fixed-X Coupled q=2 & q=3 (LB-AC4) Collective Cavity Engine ===")
    # Pool 1: oi=369 (ref367), perm=(0,4,3,2,1), sm=1, phi=[5.8325, 5.8809, 1.1045, 0.7858, 0.4461]
    W1 = build_expanded_pool(REF367, (0,4,3,2,1), 1, [5.8325, 5.8809, 1.1045, 0.7858, 0.4461],
                             K=3, include_soft_cnt2=True, extra_verts=BASE_I0 + BASE_I1)
    # Pool 2: oi=220 (X_tandon), perm=(0,3,1,4,2), sm=12, phi=[0.0994, 1.9372, 5.267, 0.7278, 1.5287]
    W2 = build_expanded_pool(XTAN, (0,3,1,4,2), 12, [0.0994, 1.9372, 5.267, 0.7278, 1.5287],
                             K=3, include_soft_cnt2=True)
    log(f"  Pool W1 (oi=369 + cnt<=2): {len(W1)} vertices | Pool W2 (oi=220 + cnt<=2): {len(W2)} vertices")

    # === PHASE 1: q=2 Unfrozen Collective Cavity vs X_tandon (warm-started with baseR5!) ===
    log("--- Phase 1: q=2 Unfrozen Collective Cavity on W1 vs X=X_tandon ---")
    for (sz0, sz1, w_b, min_b, tl) in [
        (367, 367, 15, 8, 30.0),
        (367, 367, 30, 9, 30.0),
        (367, 366, 20, 10, 35.0),
        (367, 365, 20, 14, 35.0),
        (367, 364, 20, 16, 35.0),
    ]:
        wr, _ = solve_dual_q2(
            W1, XTAN, sz0, sz1, w_b, f"W1_q2_{sz0}_{sz1}_wb{w_b}",
            time_limit=tl, workers=8,
            hint_I0=BASE_I0 if sz0 == 367 else None,
            hint_I1=BASE_I1 if sz1 == 367 else None,
            min_b0=min_b, max_drop=0
        )
        if wr: return

    # === PHASE 2: Swapped Twin — q=2 on W2 (X_tandon's 10-port lattice!) vs X=ref367 ===
    log("--- Phase 2: q=2 Swapped Twin on W2 (oi=220) vs X=ref367 ---")
    for (sz0, sz1, w_b, min_b, tl) in [
        (367, 367, 15, 8, 30.0),
        (367, 366, 20, 10, 30.0),
        (367, 365, 20, 14, 30.0),
    ]:
        wr, _ = solve_dual_q2(
            W2, REF367, sz0, sz1, w_b, f"W2_q2_{sz0}_{sz1}_wb{w_b}",
            time_limit=tl, workers=8, min_b0=min_b, max_drop=0
        )
        if wr: return

    # === PHASE 3: Direct q=3 (LB-AC4) 3-Replica Pairwise-Disjoint Collective Cavity! ===
    log("--- Phase 3: Direct q=3 (LB-AC4) 3-Replica Solver on W1 (vs X_tandon) & W2 (vs ref367) ---")
    for name, W, X_pts in [("W1", W1, XTAN), ("W2", W2, REF367)]:
        for (s0, s1, s2, d2max, minb, tl) in [
            (367, 367, 367, 0, 10, 35.0),
            (367, 367, 367, 15, 12, 40.0),
            (367, 366, 366, 0, 14, 40.0),
            (367, 366, 366, 15, 16, 45.0),
            (367, 365, 365, 10, 18, 45.0),
        ]:
            wr, _ = solve_dual_q3(
                W, X_pts, s0, s1, s2, f"{name}_q3_{s0}_{s1}_{s2}_d2m{d2max}",
                time_limit=tl, workers=8, hard_d2_max=d2max, min_b0=minb
            )
            if wr: return

    log("=== WEAPON B COMPLETE ===")

if __name__ == "__main__":
    main()
