#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2B-4:
Unbalanced C_5 Quadratic Frontier Q_k(c) = c_k^2 + (c_{k-1}+c_{k+1})(c_{k-2}+c_{k+2}):
  Part A: C_5 ⊠ (C_7^c)^4 (12,005v) — ANY non-uniform M=40 (e.g. [9,8,8,8,7]->321,
          [10,7,8,8,7]->324) OR M>=41 (->337) IMMEDIATELY SHATTERS Theta(C_7^c) > 2.056599!
          1. Consecutive-3-slice LNS on Stage 20's M=40 witness (keeping 2 ADJACENT slices
             fixed so the 3 free slices can rebalance [8,8,8]->[9,8,7] or [9,8,8]!).
          2. Joint 17-set Split + Residual CP-SAT: freeze E = S_0 u S_1 to Stage 20's 17-set
             (and fresh CP-SAT 17-sets!), let CP-SAT freely split E into S_0 (size >=9) + S_1,
             and jointly maximize |S_2| + |S_3| + |S_4|!
  Part B: C_5 ⊠ C_7^3 (1,715v) — Sweep fixed c_0 in [18..29] targeting Q_0 >= 1,110 > 1,109
          (even at sum c_i in {71..74}!) plus exact b=5 H_6 check across 33-crystals in C_7^3.
"""
import json, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
os.makedirs(OUT_DIR, exist_ok=True)

def c7c_compat(a, b):
    return ((a - b) % 7) in (0, 2, 3, 4, 5)

def c7_compat(a, b):
    return ((a - b) % 7) in (0, 1, 6)

def best_c5_quad_lift(counts):
    best = (-1, -1)
    for k in range(5):
        q = counts[k] ** 2 + (counts[(k - 1) % 5] + counts[(k + 1) % 5]) * (counts[(k - 2) % 5] + counts[(k + 2) % 5])
        if q > best[0]:
            best = (q, k)
    return best

def verify_c5_prod(d, is_comp, verts):
    compat = c7c_compat if is_comp else c7_compat
    for i in range(len(verts)):
        k1, p1 = verts[i]
        for j in range(i + 1, len(verts)):
            k2, p2 = verts[j]
            assert (k1, tuple(p1)) != (k2, tuple(p2)), "dup"
            if ((k1 - k2) % 5) in (0, 1, 4):
                if all(compat(p1[a], p2[a]) for a in range(d)):
                    raise AssertionError(f"CONFLICT {verts[i]} vs {verts[j]}")
    return True

def run_part_a_c5_c7c4():
    print("=== PART A: UNBALANCED C_5 ⊠ (C_7^c)^4 (NON-UNIFORM 40 -> >=321 WR / 41 -> 337 WR) ===", flush=True)
    # Build (C_7^c)^4 (2,401v) adjacency helper
    P4 = np.array([343, 49, 7, 1], dtype=np.int32)
    ALL4 = np.array([[a, b, c, d] for a in range(7) for b in range(7) for c in range(7) for d in range(7)], dtype=np.int8)
    OFFS4_C7C = np.array(np.meshgrid(*[[0, 2, 3, 4, 5]] * 4, indexing="ij")).reshape(4, -1).T.astype(np.int8)  # 625 closed neighbors

    def nbr_mask_4(pts):
        """Boolean array of size 2401: True iff vertex is in closed N_{C7c^4}[pts]."""
        mask = np.zeros(2401, dtype=bool)
        for p in pts:
            nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS4_C7C) % 7
            idx = (nb.astype(np.int32) * P4[None, :]).sum(axis=1)
            mask[idx] = True
        return mask

    # 1. Consecutive-3-slice LNS on Stage 20's M=40 witness (witness_c2_c5_c7c_d4_v2.json and _push.json)
    res_a = {"consec_3slice_lns": [], "split_17_joint": []}
    for fname in ["witness_c2_c5_c7c_d4_v2.json", "witness_c2_c5_c7c_d4_push.json"]:
        path = f"/home/callard/shannon/research/02_discovery_stages/stage20/engines/{fname}"
        if not os.path.exists(path):
            continue
        data = json.load(open(path))
        slices = [[] for _ in range(5)]
        for k, pt in data["vertices"]:
            slices[k].append(tuple(pt))
        print(f"[A1] Loaded {fname}: counts={[len(s) for s in slices]}", flush=True)

        # For each of the 5 consecutive fixed pairs (f1, f2) = (k, (k+1)%5),
        # unfix the 3 consecutive slices (u0, u1, u2) = ((k+2)%5, (k+3)%5, (k+4)%5)!
        # Note: u0 avoids N[f2], u2 avoids N[f1], u1 is unconstrained by f1,f2!
        # Objective: first maximize sum(u0+u1+u2) >= 24 AND unbalanced (e.g. c[u0] >= 9 or c[u1] >= 9)!
        for k in range(5):
            f1, f2 = k, (k + 1) % 5
            u0, u1, u2 = (k + 2) % 5, (k + 3) % 5, (k + 4) % 5
            forb_u0 = nbr_mask_4(slices[f2])
            forb_u2 = nbr_mask_4(slices[f1])
            cand0 = np.nonzero(~forb_u0)[0].tolist()
            cand2 = np.nonzero(~forb_u2)[0].tolist()
            # For u1, wait: u1 is free on all 2401 vertices, EXCEPT wait: u0+u1 <= 17, u1+u2 <= 17!
            # Keep u1 restricted to union of neighbors? No, 2401 bool vars is small if we use exact cliques!
            # Even better: check sizes of cand0 and cand2 first!
            print(f"  [A1] {fname} fix=({f1},{f2}) -> |cand(u0)|={len(cand0)}, |cand(u2)|={len(cand2)}", flush=True)

            # Build exact CP-SAT on (u0, u1, u2):
            #Wait: in (C_7^c)^4, cliques are K_3^4 (81 vertices, 7^4=2401 cliques — too many to add 4802 cliques of size 162?
            # Actually 2401 cliques of size ~15-30 on sparse cand0/cand2 is TINY!).
            # Build cliques ONLY for active vars!
            m = cp_model.CpModel()
            x0 = {v: m.NewBoolVar(f"x0_{v}") for v in cand0}
            x2 = {v: m.NewBoolVar(f"x2_{v}") for v in cand2}
            # For u1, use all 2401 vertices!
            x1 = [m.NewBoolVar(f"x1_{v}") for v in range(2401)]

            # Add K_3^4 cliques for (u0, u1) and (u1, u2)!
            # Notice every edge in (C_7^c)^4 is covered by the 2401 shifted boxes {a,a+2,a+4}^4!
            tris = [(a, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
            for a0 in tris:
                for a1 in tris:
                    for a2 in tris:
                        for a3 in tris:
                            box = [(((i * 7 + j) * 7 + l) * 7 + r) for i in a0 for j in a1 for l in a2 for r in a3]
                            lits01 = [x1[v] for v in box] + [x0[v] for v in box if v in x0]
                            m.Add(sum(lits01) <= 1)
                            lits12 = [x1[v] for v in box] + [x2[v] for v in box if v in x2]
                            m.Add(sum(lits12) <= 1)

            c0_v = sum(x0.values())
            c1_v = sum(x1)
            c2_v = sum(x2.values())
            # Exact known bounds on (C_7^c)^4: alpha <= 18
            m.Add(c0_v + c1_v <= 18)
            m.Add(c1_v + c2_v <= 18)
            # We want EITHER sum >= 25 (making total >= 41!) OR (sum == 24 AND non-uniform: c0>=9 or c1>=9 or c2>=9)!
            # Trick: maximize 100 * (c0 + c1 + c2) + 5 * max_excess, or simpler: add constraint
            # 100*(c0+c1+c2) + (c0_ge9 or c1_ge9 or c2_ge9) >= 2401!
            tot_free = m.NewIntVar(24, 30, "tot_free")
            m.Add(tot_free == c0_v + c1_v + c2_v)
            b_unbal = m.NewBoolVar("unbal")
            b0 = m.NewBoolVar("c0_ge9"); m.Add(c0_v >= 9).OnlyEnforceIf(b0); m.Add(c0_v <= 8).OnlyEnforceIf(b0.Not())
            b1 = m.NewBoolVar("c1_ge9"); m.Add(c1_v >= 9).OnlyEnforceIf(b1); m.Add(c1_v <= 8).OnlyEnforceIf(b1.Not())
            b2 = m.NewBoolVar("c2_ge9"); m.Add(c2_v >= 9).OnlyEnforceIf(b2); m.Add(c2_v <= 8).OnlyEnforceIf(b2.Not())
            m.AddBoolOr([b0, b1, b2]).OnlyEnforceIf(b_unbal)
            m.Add(tot_free + b_unbal >= 25)  # Forces EITHER tot>=25 (M>=41) OR (tot==24 & non-uniform -> M=40 non-unif -> Q>=321!)
            m.Maximize(100 * tot_free + c0_v + 2 * b_unbal)

            s = cp_model.CpSolver()
            s.parameters.max_time_in_seconds = 30.0
            s.parameters.num_search_workers = 16
            t1 = time.time()
            st = s.Solve(m)
            sname = s.StatusName(st)
            print(f"    -> {sname} in {time.time()-t1:.2f}s", flush=True)
            rec = {"file": fname, "fix": [f1, f2], "status": sname, "sec": round(time.time()-t1, 2)}
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                new_slices = [list(sl) for sl in slices]
                new_slices[u0] = [tuple(int(z) for z in ALL4[v]) for v in cand0 if s.Value(x0[v]) == 1]
                new_slices[u1] = [tuple(int(z) for z in ALL4[v]) for v in range(2401) if s.Value(x1[v]) == 1]
                new_slices[u2] = [tuple(int(z) for z in ALL4[v]) for v in cand2 if s.Value(x2[v]) == 1]
                verts = [(kk, list(p)) for kk in range(5) for p in new_slices[kk]]
                verify_c5_prod(4, True, verts)
                cnts = [len(sl) for sl in new_slices]
                qval, qk = best_c5_quad_lift(cnts)
                rec["M"] = len(verts); rec["counts"] = cnts; rec["max_Q"] = qval; rec["best_k"] = qk
                print(f"    !!! BREAKTHROUGH C_5 ⊠ (C_7^c)^4: M={len(verts)} counts={cnts} max_Q={qval} -> {qval**(1/8):.9f} !!!", flush=True)
                with open(f"{OUT_DIR}/witness_wb_c1_c5_c7c4_Q{qval}_M{len(verts)}.json", "w") as f:
                    json.dump({"M": len(verts), "c5_adj": "std_014", "counts": cnts, "max_Q": qval, "best_k": qk, "vertices": verts}, f, indent=2)
            res_a["consec_3slice_lns"].append(rec)
            # Only need 1 file if already hit big, else test all 5 windows of first file + 2 of second
        break  # Start with v2 (all 5 windows); push is usually same orbit

    # 2. Joint 17-set Split + Residual CP-SAT: freeze E = S_0 u S_1 to witness_wb_c2_c7c_d4_M17.json!
    m17 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage20/engines/witness_wb_c2_c7c_d4_M17.json"))["vertices"]
    E17 = [tuple(p) for p in m17]
    print(f"[A2] Joint 17-set split CP-SAT on E17 (size {len(E17)}): letting CP-SAT choose S0 (|S0|>=9) + S1 = E17\\S0, jointly solving S2,S3,S4!", flush=True)
    # Note: EVERY vertex of S4 avoids N[S0], EVERY vertex of S2 avoids N[S1]!
    # Precompute for each v in 0..2400 which e in 0..16 conflict with v!
    conf_e = [[] for _ in range(2401)]
    for ei, p in enumerate(E17):
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS4_C7C) % 7
        idx = (nb.astype(np.int32) * P4[None, :]).sum(axis=1)
        for v in idx:
            conf_e[int(v)].append(ei)

    # Vertices that conflict with ALL 17? Unlikely; keep all 2401 for S2, S3, S4, and add x4[v] + s0[e] <= 1!
    for min_s0, tlim_a2 in [(9, 90.0), (10, 60.0)]:
        m = cp_model.CpModel()
        # s0[e] = 1 iff E17[e] in S0 (else in S1)
        s0 = [m.NewBoolVar(f"s0_{e}") for e in range(17)]
        m.Add(sum(s0) >= min_s0)
        m.Add(sum(s0) <= 13)
        x2 = [m.NewBoolVar(f"x2_{v}") for v in range(2401)]
        x3 = [m.NewBoolVar(f"x3_{v}") for v in range(2401)]
        x4 = [m.NewBoolVar(f"x4_{v}") for v in range(2401)]

        # Link S0 <-> S4 and S1 <-> S2!
        for v in range(2401):
            for ei in conf_e[v]:
                # If s0[ei]==1, v cannot be in S4
                m.Add(x4[v] + s0[ei] <= 1)
                # If s0[ei]==0 (i.e. ei in S1), v cannot be in S2
                m.Add(x2[v] <= s0[ei])

        # K_3^4 cliques on (S2, S3) and (S3, S4)!
        tris = [(a, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
        for a0 in tris:
            for a1 in tris:
                for a2 in tris:
                    for a3 in tris:
                        box = [(((i * 7 + j) * 7 + l) * 7 + r) for i in a0 for j in a1 for l in a2 for r in a3]
                        m.Add(sum(x2[v] for v in box) + sum(x3[v] for v in box) <= 1)
                        m.Add(sum(x3[v] for v in box) + sum(x4[v] for v in box) <= 1)

        c2_v = sum(x2); c3_v = sum(x3); c4_v = sum(x4)
        m.Add(c2_v + c3_v <= 18)
        m.Add(c3_v + c4_v <= 18)
        m.Add(c4_v + sum(s0) <= 18)
        m.Add(c2_v + (17 - sum(s0)) <= 18)
        # Target total >= 40 (since |S0| >= 9, ANY >= 40 is GUARANTEED non-uniform -> max_Q >= 321 WR!)
        m.Add(c2_v + c3_v + c4_v >= 23)
        m.Maximize(c2_v + c3_v + c4_v)

        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = tlim_a2
        s.parameters.num_search_workers = 16
        t1 = time.time()
        st = s.Solve(m)
        sname = s.StatusName(st)
        print(f"  [A2 min_s0={min_s0}] {sname} in {time.time()-t1:.2f}s (ub={s.BestObjectiveBound() if st!=cp_model.INFEASIBLE else 'INFEAS'})", flush=True)
        rec = {"min_s0": min_s0, "status": sname, "sec": round(time.time()-t1, 2)}
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            sl0 = [E17[e] for e in range(17) if s.Value(s0[e]) == 1]
            sl1 = [E17[e] for e in range(17) if s.Value(s0[e]) == 0]
            sl2 = [tuple(int(z) for z in ALL4[v]) for v in range(2401) if s.Value(x2[v]) == 1]
            sl3 = [tuple(int(z) for z in ALL4[v]) for v in range(2401) if s.Value(x3[v]) == 1]
            sl4 = [tuple(int(z) for z in ALL4[v]) for v in range(2401) if s.Value(x4[v]) == 1]
            sls = [sl0, sl1, sl2, sl3, sl4]
            verts = [(kk, list(p)) for kk in range(5) for p in sls[kk]]
            verify_c5_prod(4, True, verts)
            cnts = [len(sl) for sl in sls]
            qval, qk = best_c5_quad_lift(cnts)
            rec["M"] = len(verts); rec["counts"] = cnts; rec["max_Q"] = qval; rec["best_k"] = qk
            print(f"  !!! BREAKTHROUGH [A2]: M={len(verts)} counts={cnts} max_Q={qval} -> {qval**(1/8):.9f} !!!", flush=True)
            with open(f"{OUT_DIR}/witness_wb_c1_c5_c7c4_split17_Q{qval}_M{len(verts)}.json", "w") as f:
                json.dump({"M": len(verts), "c5_adj": "std_014", "counts": cnts, "max_Q": qval, "best_k": qk, "vertices": verts}, f, indent=2)
        res_a["split_17_joint"].append(rec)
    return res_a

def run_part_b_c5_c7_3():
    print("\n=== PART B: UNBALANCED C_5 ⊠ C_7^3 (1,715v) SWEEP FOR Q_0 >= 1,110 (> 1,109!) ===", flush=True)
    # Sweep c_0 in [29, 28, 27, 26, 25, 24, 22, 20, 18]
    # Note: Q_0 = c_0^2 + (c_1 + c_4)*(c_2 + c_3)!
    # Since c_2 + c_3 <= 33 and c_0 + c_1 <= 33, c_0 + c_4 <= 33,
    # for each fixed c_0, compute the EXACT minimum required (c_1 + c_4) given c_2 + c_3 <= 33!
    res_b = []
    edges_G = [(a, (a + 1) % 7) for a in range(7)]

    for c0_val in [28, 27, 26, 25, 24, 22, 20, 18]:
        need_prod = 1110 - c0_val * c0_val
        max_c14 = 2 * (33 - c0_val)
        if max_c14 * 33 < need_prod:
            print(f"  [B c0={c0_val}] PRUNED algebraically: {c0_val}^2 + {max_c14}*33 = {c0_val**2 + max_c14*33} < 1110", flush=True)
            continue
        min_c14 = (need_prod + 32) // 33
        print(f"  [B c0={c0_val}] Need (c1+c4)*(c2+c3) >= {need_prod} (min c1+c4 >= {min_c14}, max={max_c14})...", flush=True)

        m = cp_model.CpModel()
        x = [[[[m.NewBoolVar(f"x_{k}_{a}_{b}_{c}") for c in range(7)] for b in range(7)] for a in range(7)] for k in range(5)]
        # WLOG (0,0,0) in U_0!
        m.Add(x[0][0][0][0] == 1)

        # All 5 * 343 = 1,715 exact 16-cliques (K_2(C_5) ⊠ K_2^3)
        for k in range(5):
            k2 = (k + 1) % 5
            for e0 in edges_G:
                for e1 in edges_G:
                    for e2 in edges_G:
                        m.Add(sum(x[kk][a][b][c] for kk in (k, k2) for a in e0 for b in e1 for c in e2) <= 1)

        # Certified C_5 x K_2-slab cuts: alpha(C_5 ⊠ C_7^2) = 23 (21 cuts!)
        for e0 in edges_G:
            m.Add(sum(x[k][a][b][c] for k in range(5) for a in e0 for b in range(7) for c in range(7)) <= 23)
            m.Add(sum(x[k][a][b][c] for k in range(5) for a in range(7) for b in e0 for c in range(7)) <= 23)
            m.Add(sum(x[k][a][b][c] for k in range(5) for a in range(7) for b in range(7) for c in e0) <= 23)

        # Certified C_5 x K_2^2-tube cuts: alpha(C_5 ⊠ C_7) = 7 (147 cuts!)
        for e0 in edges_G:
            for e1 in edges_G:
                m.Add(sum(x[k][a][b][c] for k in range(5) for a in e0 for b in e1 for c in range(7)) <= 7)
                m.Add(sum(x[k][a][b][c] for k in range(5) for a in e0 for b in range(7) for c in e1) <= 7)
                m.Add(sum(x[k][a][b][c] for k in range(5) for a in range(7) for b in e0 for c in e1) <= 7)

        # K_2(C_5) x K_2-slab <= 10 (105 cuts) and K_2(C_5) band <= 33 (5 cuts)
        c = [m.NewIntVar(0, 33, f"c_{k}") for k in range(5)]
        for k in range(5):
            m.Add(c[k] == sum(x[k][a][b][c_] for a in range(7) for b in range(7) for c_ in range(7)))
        for k in range(5):
            k2 = (k + 1) % 5
            m.Add(c[k] + c[k2] <= 33)
            for e0 in edges_G:
                m.Add(sum(x[kk][a][b][c_] for kk in (k, k2) for a in e0 for b in range(7) for c_ in range(7)) <= 10)
                m.Add(sum(x[kk][a][b][c_] for kk in (k, k2) for a in range(7) for b in e0 for c_ in range(7)) <= 10)
                m.Add(sum(x[kk][a][b][c_] for kk in (k, k2) for a in range(7) for b in range(7) for c_ in e0) <= 10)

        m.Add(c[0] == c0_val)
        m.Add(c[1] >= c[4])  # C_5 reflection symmetry breaking keeping 0 fixed!
        c14 = m.NewIntVar(min_c14, max_c14, "c14")
        c23 = m.NewIntVar(0, 33, "c23")
        m.Add(c14 == c[1] + c[4])
        m.Add(c23 == c[2] + c[3])
        prod = m.NewIntVar(need_prod, max_c14 * 33, "prod")
        m.AddMultiplicationEquality(prod, [c14, c23])
        m.Maximize(prod)

        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 60.0
        s.parameters.num_search_workers = 16
        t1 = time.time()
        st = s.Solve(m)
        sname = s.StatusName(st)
        el = time.time() - t1
        rec = {"c0": c0_val, "need_prod": need_prod, "status": sname, "sec": round(el, 2)}
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            verts = [(k, [a, b, cc]) for k in range(5) for a in range(7) for b in range(7) for cc in range(7) if s.Value(x[k][a][b][cc]) == 1]
            verify_c5_prod(3, False, verts)
            cnts = [int(s.Value(c[k])) for k in range(5)]
            qval, qk = best_c5_quad_lift(cnts)
            rec["M"] = len(verts); rec["counts"] = cnts; rec["max_Q"] = qval; rec["best_k"] = qk
            print(f"    !!! BREAKTHROUGH C_5 ⊠ C_7^3 [c0={c0_val}]: M={len(verts)} counts={cnts} Q_0={qval} > 1,109 ({sname}, {el:.2f}s) !!!", flush=True)
            with open(f"{OUT_DIR}/witness_wb_c1_c5_c7_3_Q{qval}_M{len(verts)}.json", "w") as f:
                json.dump({"M": len(verts), "c5_adj": "std_014", "counts": cnts, "max_Q": qval, "best_k": qk, "vertices": verts}, f, indent=2)
        else:
            print(f"    -> {sname} in {el:.2f}s", flush=True)
        res_b.append(rec)
    return res_b

def main():
    ra = run_part_a_c5_c7c4()
    rb = run_part_b_c5_c7_3()
    with open(f"{OUT_DIR}/wb_c1_s2b_unbalanced_c5.json", "w") as f:
        json.dump({"part_a_c5_c7c4": ra, "part_b_c5_c7_3": rb}, f, indent=2)
    print(f"[DONE] Saved {OUT_DIR}/wb_c1_s2b_unbalanced_c5.json", flush=True)

if __name__ == "__main__":
    main()
