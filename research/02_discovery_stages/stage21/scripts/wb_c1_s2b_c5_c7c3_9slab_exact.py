#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2B-1 (EXACT 9-Slab Anchored Certificate!):
Pigeonhole Theorem:
  In C_5 ⊠ (C_7^c)^3, each of the 7 cyclic K_3-slabs T_a = {a, a+2, a+4} on Axis 0
  has alpha(C_5 ⊠ K_3 ⊠ (C_7^c)^2) = alpha(C_5 ⊠ (C_7^c)^2) = 9 (Stage20Records.lean).
  For ANY 20-vertex IS U, sum_{a=0}^6 |U cap T_a| = 3 * 20 = 60 > 7 * 8 = 56,
  so AT LEAST 4 slabs have EXACT size 9. WLOG T_0 = {0, 2, 4} has size 9, and its
  projection W onto C_5 ⊠ (C_7^c)^2 is a 9-vertex IS!
  Moreover, since alpha((C_7^c)^3) = 8, every C_5-slice k of U has exact size 4!
Procedure:
  1. Exhaustively enumerate ALL Aut(C_5 ⊠ (C_7^c)^2)-orbits of 9-sets in C_5 ⊠ (C_7^c)^2 (245v).
  2. For EACH orbit rep W, solve exact CP-SAT on C_5 ⊠ (C_7^c)^3 with layers {0,2,4}
     restricted strictly to W (each w in W picks a_w in {0, 2, 4}) and total size = 20 (c_k = 4).
  Complete, 100% rigorous, Lean-4-certifiable decision of alpha(C_5 ⊠ (C_7^c)^3) in {19, 20}!
"""
import itertools, json, os, time
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
os.makedirs(OUT_DIR, exist_ok=True)

def c7c_compat(a, b):
    return ((a - b) % 7) in (0, 2, 3, 4, 5)

def verify_c5_c7c3(verts):
    for i in range(len(verts)):
        p = verts[i]
        for j in range(i + 1, len(verts)):
            q = verts[j]
            assert p != q, "dup"
            if ((p[0] - q[0]) % 5) in (0, 1, 4) and all(c7c_compat(p[d], q[d]) for d in (1, 2, 3)):
                raise AssertionError(f"CONFLICT {p} vs {q}")
    return True

def canon_9set(pts):
    """Canonical form of a 9-set in C_5 ⊠ (C_7^c)^2 under full Aut = D_5 x (D_7 wr S_2) (order 3,920)."""
    best = None
    # Anchor each vertex to (0, 0, 0), apply D_5 (2 signs) x D_7^2 (4 signs) x S_2 (2 swaps) = 16 maps!
    for (k0, a0, b0) in pts:
        sh = [((k - k0) % 5, (a - a0) % 7, (b - b0) % 7) for (k, a, b) in pts]
        for sk in (1, -1):
            for sa in (1, -1):
                for sb in (1, -1):
                    c1 = tuple(sorted(((sk * k) % 5, (sa * a) % 7, (sb * b) % 7) for (k, a, b) in sh))
                    if best is None or c1 < best:
                        best = c1
                    c2 = tuple(sorted(((sk * k) % 5, (sb * b) % 7, (sa * a) % 7) for (k, a, b) in sh))
                    if c2 < best:
                        best = c2
    return best

def enumerate_all_9set_orbits():
    """Enumerate ALL 9-sets in C_5 ⊠ (C_7^c)^2 containing (0,0,0) with slice 0 = max slice,
    deduplicated under full Aut = D_5 x (D_7 wr S_2)."""
    t0 = time.time()
    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{k}_{a}_{b}") for b in range(7)] for a in range(7)] for k in range(5)]
    m.Add(x[0][0][0] == 1)
    tris = [(a, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
    for k in range(5):
        k2 = (k + 1) % 5
        for t1 in tris:
            for t2 in tris:
                m.Add(sum(x[kk][a][b] for kk in (k, k2) for a in t1 for b in t2) <= 1)
    c = [sum(x[k][a][b] for a in range(7) for b in range(7)) for k in range(5)]
    for k in range(5):
        m.Add(c[k] + c[(k + 1) % 5] <= 4)
    # WLOG c[0] >= c[k] for all k (every 9-set has a max slice of size >= 2, move it to k=0 & translate a vertex to (0,0)!)
    for k in range(1, 5):
        m.Add(c[0] >= c[k])
    # Also break C_5 reflection (swap 1<->4, 2<->3): c[1] >= c[4]
    m.Add(c[1] >= c[4])
    # Break axis sign flips & swap on (0,0,0)? Better keep simple so 100% obviously WLOG!
    m.Add(sum(c) == 9)

    class Collector(cp_model.CpSolverSolutionCallback):
        def __init__(self):
            super().__init__()
            self.orbits = {}
            self.count = 0
        def on_solution_callback(self):
            self.count += 1
            pts = [(k, a, b) for k in range(5) for a in range(7) for b in range(7) if self.Value(x[k][a][b]) == 1]
            can = canon_9set(pts)
            if can not in self.orbits:
                self.orbits[can] = pts

    s = cp_model.CpSolver()
    s.parameters.enumerate_all_solutions = True
    s.parameters.num_search_workers = 1  # required by enumerate_all_solutions
    cb = Collector()
    st = s.Solve(m, cb)
    assert st == cp_model.OPTIMAL, f"Expected OPTIMAL enumeration, got {s.StatusName(st)}"
    print(f"[9-set enum] Enumerated {cb.count} solutions -> {len(cb.orbits)} distinct Aut-orbits of 9-sets in C_5 ⊠ (C_7^c)^2 in {time.time()-t0:.2f}s!", flush=True)
    for oi, can in enumerate(sorted(cb.orbits.keys())):
        cnts = [sum(1 for p in can if p[0] == k) for k in range(5)]
        print(f"  Orbit #{oi}: counts={cnts}, rep={list(can)}", flush=True)
    return sorted(cb.orbits.keys())

def test_anchored_9set(W, oi):
    """Test whether a 20-vertex IS U in C_5 ⊠ (C_7^c)^3 exists whose projection on T_0 = {0, 2, 4} is W."""
    t0 = time.time()
    m = cp_model.CpModel()
    # Layers {0, 2, 4}: ONLY vertices (k, a, b, c) with (k, b, c) in W can be 1!
    # Each w = (k, b, c) in W must appear in EXACTLY ONE layer a in {0, 2, 4}!
    W_set = set(W)
    x = [[[[None for _ in range(7)] for _ in range(7)] for _ in range(7)] for _ in range(5)]
    for k in range(5):
        for a in range(7):
            for b in range(7):
                for c in range(7):
                    if a in (0, 2, 4):
                        if (k, b, c) in W_set:
                            x[k][a][b][c] = m.NewBoolVar(f"x_{k}_{a}_{b}_{c}")
                    else:
                        x[k][a][b][c] = m.NewBoolVar(f"x_{k}_{a}_{b}_{c}")

    # Every w in W appears ONCE in {0, 2, 4}
    for (k, b, c) in W:
        m.Add(x[k][0][b][c] + x[k][2][b][c] + x[k][4][b][c] == 1)

    # Exact slice counts c_k == 4 for all k=0..4!
    for k in range(5):
        lits = [x[k][a][b][c] for a in range(7) for b in range(7) for c in range(7) if x[k][a][b][c] is not None]
        m.Add(sum(lits) == 4)

    tris = [(a, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
    # 1. All 54-cliques (only over active vars!)
    for k in range(5):
        k2 = (k + 1) % 5
        for t0_ in tris:
            for t1_ in tris:
                for t2_ in tris:
                    lits = [x[kk][a][b][c] for kk in (k, k2) for a in t0_ for b in t1_ for c in t2_ if x[kk][a][b][c] is not None]
                    if len(lits) >= 2:
                        m.Add(sum(lits) <= 1)

    # 2. Certified C_5 x K_3-slab cuts <= 9!
    for t_ in tris:
        for axis in range(3):
            if axis == 0:
                lits = [x[k][a][b][c] for k in range(5) for a in t_ for b in range(7) for c in range(7) if x[k][a][b][c] is not None]
            elif axis == 1:
                lits = [x[k][a][b][c] for k in range(5) for a in range(7) for b in t_ for c in range(7) if x[k][a][b][c] is not None]
            else:
                lits = [x[k][a][b][c] for k in range(5) for a in range(7) for b in range(7) for c in t_ if x[k][a][b][c] is not None]
            if len(lits) > 9:
                m.Add(sum(lits) <= 9)

    # 3. Certified C_5 x K_3^2-tube cuts <= 4!
    for t1_ in tris:
        for t2_ in tris:
            l0 = [x[k][a][b][c] for k in range(5) for a in t1_ for b in t2_ for c in range(7) if x[k][a][b][c] is not None]
            if len(l0) > 4: m.Add(sum(l0) <= 4)
            l1 = [x[k][a][b][c] for k in range(5) for a in t1_ for b in range(7) for c in t2_ if x[k][a][b][c] is not None]
            if len(l1) > 4: m.Add(sum(l1) <= 4)
            l2 = [x[k][a][b][c] for k in range(5) for a in range(7) for b in t1_ for c in t2_ if x[k][a][b][c] is not None]
            if len(l2) > 4: m.Add(sum(l2) <= 4)

    # 4. K_2(C_5) x K_3-slab <= 4!
    for k in range(5):
        k2 = (k + 1) % 5
        for t_ in tris:
            l0 = [x[kk][a][b][c] for kk in (k, k2) for a in t_ for b in range(7) for c in range(7) if x[kk][a][b][c] is not None]
            if len(l0) > 4: m.Add(sum(l0) <= 4)
            l1 = [x[kk][a][b][c] for kk in (k, k2) for a in range(7) for b in t_ for c in range(7) if x[kk][a][b][c] is not None]
            if len(l1) > 4: m.Add(sum(l1) <= 4)
            l2 = [x[kk][a][b][c] for kk in (k, k2) for a in range(7) for b in range(7) for c in t_ if x[kk][a][b][c] is not None]
            if len(l2) > 4: m.Add(sum(l2) <= 4)

    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 60.0
    s.parameters.num_search_workers = 16
    st = s.Solve(m)
    sname = s.StatusName(st)
    el = time.time() - t0
    print(f"  [Orbit #{oi}] Status={sname} in {el:.3f}s (branches={s.NumBranches()}, conflicts={s.NumConflicts()})", flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        verts = [[k, a, b, c] for k in range(5) for a in range(7) for b in range(7) for c in range(7)
                 if x[k][a][b][c] is not None and s.Value(x[k][a][b][c]) == 1]
        verify_c5_c7c3(verts)
        assert len(verts) == 20
        return sname, el, verts
    return sname, el, None

def main():
    t_all = time.time()
    orbits = enumerate_all_9set_orbits()
    results = []
    witness = None
    all_infeas = True
    for oi, W in enumerate(orbits):
        sname, el, verts = test_anchored_9set(W, oi)
        results.append({"orbit_idx": oi, "W": [list(p) for p in W], "status": sname, "sec": round(el, 3)})
        if verts is not None:
            witness = verts
            all_infeas = False
            print("!!! BREAKTHROUGH: alpha(C_5 ⊠ (C_7^c)^3) = 20 VERIFIED -> alpha((C_7^c)^6) >= 80 -> 2.0758 !!!", flush=True)
            with open(f"{OUT_DIR}/witness_wb_c1_c5_c7c3_M20.json", "w") as f:
                json.dump({"M": 20, "c5_adj": "std_014", "vertices": verts}, f, indent=2)
            break
        if sname != "INFEASIBLE":
            all_infeas = False

    out = {
        "graph": "C_5 ⊠ (C_7^c)^3",
        "method": "Exact 9-Slab Pigeonhole Anchor (all Aut-orbits of 9-sets in C_5 ⊠ (C_7^c)^2)",
        "n_9set_orbits": len(orbits),
        "all_infeasible": all_infeas,
        "alpha": 20 if witness else (19 if all_infeas else "UNKNOWN"),
        "orbit_results": results,
        "total_sec": round(time.time() - t_all, 3),
    }
    with open(f"{OUT_DIR}/wb_c1_s2b_c5_c7c3_9slab_exact.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"[DONE] Exact alpha(C_5 ⊠ (C_7^c)^3) = {out['alpha']} in {out['total_sec']}s!", flush=True)

if __name__ == "__main__":
    main()
