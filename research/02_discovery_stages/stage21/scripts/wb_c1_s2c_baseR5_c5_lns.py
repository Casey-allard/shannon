#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2C(2):
Exact CP-SAT Sub-Slice LNS around baseR5 embedded inside C_5 ⊠ C_7^5 (84,035v)
optimizing the exact unbalanced quadratic lift Q_0(c) = c_0^2 + (c_1 + c_4)*(c_2 + c_3)!
At step 0: U_0 = B5 (359), U_1 = PH5 (8), U_4 = PV5 (8), U_2 = N1 u D (183), U_3 = N2 u A (184)
achieves Q_0 = 359^2 + 16*367 = 134,753 EXACTLY!
Unlike Wall 33C's rigid H_6 Realisation, C_5 ⊠ C_7^5 allows:
  - U_1 cap U_4 != empty (1 and 4 are non-adjacent in C_5!)
  - Asymmetric c_1 != c_4
  - Dynamic re-partitioning of X = U_2 u U_3 AND swapping vertices between U_0, U_1, U_4!
Tests:
  1. Exact fixed-U_0(359) / fixed-(U_2 u U_3) joint optimization over (U_1, U_4) + re-split of X (allowing U_1 cap U_4 != empty)!
  2. Exact k-drop LNS on U_0 (drop up to r in {1,2,3,4} vertices of B5, optimize U_1, U_4, and X-split jointly)!
  3. Exact neighborhood-ball LNS around PH5 u PV5 unfixing (U_0, U_1, U_4) locally while re-partitioning X!
"""
import json, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import (
    ALL_PTS, P7, OFFS5, NV5, enc5, dec5, load_baseR5
)

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"

def nbr_mask(pts):
    m = np.zeros(NV5, dtype=bool)
    for p in pts:
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
        m[(nb.astype(np.int32) * P7[None, :]).sum(axis=1)] = True
    return m

def verify_c5_c7_5(slices):
    """Verify 5 slices form a valid IS in C_5 ⊠ C_7^5."""
    for k in range(5):
        pts = slices[k] + slices[(k + 1) % 5]
        s = set(pts)
        assert len(s) == len(pts), f"overlap between adj slices {k},{(k+1)%5}"
        for p in pts:
            nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
            for row in nb:
                q = (int(row[0]), int(row[1]), int(row[2]), int(row[3]), int(row[4]))
                if q != p and q in s:
                    raise AssertionError(f"CONFLICT in slices ({k},{(k+1)%5}): {p} vs {q}")
    return True

def main():
    t0 = time.time()
    B5, PH5, PV5, X05, XH5, XV5 = load_baseR5()
    X = X05 + XH5 + XV5
    # Verify which of XH5, XV5 is separated from PH5 vs PV5!
    mPH = nbr_mask(PH5); mPV = nbr_mask(PV5)
    xh_hits_ph = sum(1 for p in XH5 if mPH[enc5(p)])
    xh_hits_pv = sum(1 for p in XH5 if mPV[enc5(p)])
    xv_hits_ph = sum(1 for p in XV5 if mPH[enc5(p)])
    xv_hits_pv = sum(1 for p in XV5 if mPV[enc5(p)])
    print(f"[Cal] XH5 hits PH={xh_hits_ph}, PV={xh_hits_pv}; XV5 hits PH={xv_hits_ph}, PV={xv_hits_pv}", flush=True)
    # In C_5: U1=PH5 adj to U2, so U2 must avoid PH5; U4=PV5 adj to U3, so U3 must avoid PV5!
    D_pts = XV5 if xv_hits_ph == 0 else XH5
    A_pts = XH5 if xh_hits_pv == 0 else XV5
    U2_init = X05[:len(X05)//2] + D_pts
    U3_init = X05[len(X05)//2:] + A_pts
    verify_c5_c7_5([B5, PH5, U2_init, U3_init, PV5])
    c_init = [len(B5), len(PH5), len(U2_init), len(U3_init), len(PV5)]
    q_init = c_init[0]**2 + (c_init[1]+c_init[4])*(c_init[2]+c_init[3])
    print(f"[Cal] baseR5 embedded in C_5 ⊠ C_7^5 VERIFIED: counts={c_init}, Q_0={q_init}", flush=True)

    results = {"init_counts": c_init, "init_Q0": q_init, "experiments": []}

    # EXPERIMENT 1: Fix U_0 = B5 (all 359) and X = U_2 u U_3 (all 367),
    # find ALL external candidates v not in N[B5], and jointly optimize U_1, U_4 (allowing U_1 cap U_4 != empty!)
    # AND re-partitioning of X into (U_2, U_3) (plus optional dropping of dh vertices from X!)
    mB5 = nbr_mask(B5)
    ext_B5 = [dec5(int(v)) for v in np.nonzero(~mB5)[0]]
    print(f"[Exp 1] External candidates outside N[B5]: {len(ext_B5)} vertices", flush=True)
    # Build conflict edges among ext_B5 and between ext_B5 and X!
    ext_enc = [enc5(p) for p in ext_B5]
    ext_map = {e: i for i, e in enumerate(ext_enc)}
    x_enc = [enc5(p) for p in X]
    x_map = {e: i for i, e in enumerate(x_enc)}
    ext_adj = [set() for _ in range(len(ext_B5))]
    ext_hits_x = [[] for _ in range(len(ext_B5))]
    for i, p in enumerate(ext_B5):
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
        for u in (nb.astype(np.int32) * P7[None, :]).sum(axis=1):
            ui = int(u)
            j = ext_map.get(ui)
            if j is not None and j > i:
                ext_adj[i].add(j); ext_adj[j].add(i)
            xi = x_map.get(ui)
            if xi is not None:
                ext_hits_x[i].append(xi)

    # Exact CP-SAT: choose u1[i], u4[i] in {0,1} (independent sets in ext_B5, ALLOWED to overlap!),
    # and for each x in X choose x2[j] + x3[j] <= 1 (whether x goes to U2, U3, or is dropped!):
    # If u1[i]==1 and j in ext_hits_x[i], then x2[j]==0!
    # If u4[i]==1 and j in ext_hits_x[i], then x3[j]==0!
    m = cp_model.CpModel()
    u1 = [m.NewBoolVar(f"u1_{i}") for i in range(len(ext_B5))]
    u4 = [m.NewBoolVar(f"u4_{i}") for i in range(len(ext_B5))]
    x2 = [m.NewBoolVar(f"x2_{j}") for j in range(367)]
    x3 = [m.NewBoolVar(f"x3_{j}") for j in range(367)]
    for i in range(len(ext_B5)):
        for j in ext_adj[i]:
            if i < j:
                m.Add(u1[i] + u1[j] <= 1)
                m.Add(u4[i] + u4[j] <= 1)
        for xi in ext_hits_x[i]:
            m.Add(u1[i] + x2[xi] <= 1)
            m.Add(u4[i] + x3[xi] <= 1)
    for j in range(367):
        m.Add(x2[j] + x3[j] <= 1)
    c14 = m.NewIntVar(0, 60, "c14")
    c23 = m.NewIntVar(350, 367, "c23")
    m.Add(c14 == sum(u1) + sum(u4))
    m.Add(c23 == sum(x2) + sum(x3))
    prod = m.NewIntVar(0, 60 * 367, "prod")
    m.AddMultiplicationEquality(prod, [c14, c23])
    m.Maximize(prod)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 30.0
    s.parameters.num_search_workers = 8
    t1 = time.time()
    st = s.Solve(m)
    sname = s.StatusName(st)
    q1 = 359**2 + int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    print(f"[Exp 1] Fixed U0=B5, X=baseX (allowing U1 cap U4 != empty & asym c1!=c4 & dh): {sname} max_Q0={q1} (c1={sum(s.Value(v) for v in u1)}, c4={sum(s.Value(v) for v in u4)}, c23={s.Value(c23)}) in {time.time()-t1:.2f}s", flush=True)
    results["experiments"].append({"name": "exp1_fixed_B5_X", "status": sname, "max_Q0": q1, "c1": int(sum(s.Value(v) for v in u1)), "c4": int(sum(s.Value(v) for v in u4)), "c23": int(s.Value(c23)), "sec": round(time.time()-t1, 2)})

    # EXPERIMENT 2: Allow dropping up to K_drop vertices from B5 (unrestricted k-tightness on B5!)
    # AND adding ANY vertices outside N[remaining B5] (using k<=3 tight externals of B5, allowing
    # U1 cap U4 != empty, asymmetric c1 != c4, AND X-drops dh!)
    # Compute all vertices v with |N[v] cap B5| <= 3!
    b5_occ = np.zeros(NV5, dtype=np.int16)
    b5_blockers = [[] for _ in range(NV5)]
    for bi, p in enumerate(B5):
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
        for u in (nb.astype(np.int32) * P7[None, :]).sum(axis=1):
            ui = int(u)
            b5_occ[ui] += 1
            if b5_occ[ui] <= 4:
                b5_blockers[ui].append(bi)

    cands_k3 = [int(v) for v in np.nonzero(b5_occ <= 3)[0]]
    # Exclude vertices IN B5 itself? Wait: a vertex IN B5 can be moved out of U0 into U1 and/or U4!
    # So INCLUDE B5 vertices (they have b5_occ == 1, blocker = themselves!)!!
    print(f"[Exp 2] Candidates with <=3 blockers in B5 (including B5 itself!): {len(cands_k3)}", flush=True)
    cand_pts = [dec5(v) for v in cands_k3]
    cand_map = {v: i for i, v in enumerate(cands_k3)}
    nc = len(cands_k3)
    # Build conflict edges among cands_k3 (grouped into greedy cliques for fast CP-SAT!) and hits to X!
    c_adj = [set() for _ in range(nc)]
    c_hits_x = [[] for _ in range(nc)]
    for i, p in enumerate(cand_pts):
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
        for u in (nb.astype(np.int32) * P7[None, :]).sum(axis=1):
            ui = int(u)
            j = cand_map.get(ui)
            if j is not None and j > i:
                c_adj[i].add(j); c_adj[j].add(i)
            xi = x_map.get(ui)
            if xi is not None:
                c_hits_x[i].append(xi)

    # Greedy clique cover of c_adj
    uncov = set((i, j) for i in range(nc) for j in c_adj[i] if i < j)
    cliques = []
    for u in sorted(range(nc), key=lambda z: -len(c_adj[z])):
        nbs = [v for v in c_adj[u] if (min(u, v), max(u, v)) in uncov]
        while nbs:
            v0 = max(nbs, key=lambda v: len(c_adj[v]))
            clq = [u, v0]
            pool = c_adj[u] & c_adj[v0]
            while pool:
                nxt = max(pool, key=lambda w: len(c_adj[w] & pool))
                clq.append(nxt); pool = pool & c_adj[nxt]
            cliques.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [v for v in nbs if (min(u, v), max(u, v)) in uncov]
    print(f"[Exp 2] Built {len(cliques)} greedy cliques over {nc} candidates.", flush=True)

    # Sweep fixed c_0 in [359, 358, 357, 356, 355, 354, 353] (dropping r = 359 - c_0 vertices from B5!)
    for r_drop in [1, 2, 3, 4, 5, 6]:
        c0_val = 359 - r_drop
        need_prod = 134754 - c0_val * c0_val  # strictly beat 134,753!
        m = cp_model.CpModel()
        drop = [m.NewBoolVar(f"d_{bi}") for bi in range(359)]
        m.Add(sum(drop) == r_drop)
        u1 = [m.NewBoolVar(f"u1_{i}") for i in range(nc)]
        u4 = [m.NewBoolVar(f"u4_{i}") for i in range(nc)]
        x2 = [m.NewBoolVar(f"x2_{j}") for j in range(367)]
        x3 = [m.NewBoolVar(f"x3_{j}") for j in range(367)]

        for i, v in enumerate(cands_k3):
            for bi in b5_blockers[v]:
                m.Add(u1[i] <= drop[bi])
                m.Add(u4[i] <= drop[bi])
        for clq in cliques:
            m.Add(sum(u1[i] for i in clq) <= 1)
            m.Add(sum(u4[i] for i in clq) <= 1)
        for i in range(nc):
            for xi in c_hits_x[i]:
                m.Add(u1[i] + x2[xi] <= 1)
                m.Add(u4[i] + x3[xi] <= 1)
        for j in range(367):
            m.Add(x2[j] + x3[j] <= 1)

        # Since c0 + c1 <= 367 and c0 + c4 <= 367, c1, c4 <= 8 + r_drop!
        max_c14 = 2 * (8 + r_drop)
        c14 = m.NewIntVar(0, max_c14, "c14")
        c23 = m.NewIntVar(355, 367, "c23")
        m.Add(c14 == sum(u1) + sum(u4))
        m.Add(c23 == sum(x2) + sum(x3))
        prod = m.NewIntVar(need_prod, max_c14 * 367, "prod")
        m.AddMultiplicationEquality(prod, [c14, c23])
        m.Maximize(prod)

        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 30.0
        s.parameters.num_search_workers = 16
        t1 = time.time()
        st = s.Solve(m)
        sname = s.StatusName(st)
        el = time.time() - t1
        rec = {"name": f"exp2_drop{r_drop}", "c0": c0_val, "need_prod": need_prod, "status": sname, "sec": round(el, 2)}
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            qval = c0_val**2 + int(round(s.ObjectiveValue()))
            s0 = [B5[bi] for bi in range(359) if s.Value(drop[bi]) == 0]
            s1 = [cand_pts[i] for i in range(nc) if s.Value(u1[i]) == 1]
            s4 = [cand_pts[i] for i in range(nc) if s.Value(u4[i]) == 1]
            s2 = [X[j] for j in range(367) if s.Value(x2[j]) == 1]
            s3 = [X[j] for j in range(367) if s.Value(x3[j]) == 1]
            verify_c5_c7_5([s0, s1, s2, s3, s4])
            cnts = [len(s0), len(s1), len(s2), len(s3), len(s4)]
            ov14 = len(set(s1) & set(s4))
            rec.update({"Q0": qval, "counts": cnts, "ov_U1_U4": ov14})
            print(f"  !!! BREAKTHROUGH [Exp 2 drop={r_drop}]: Q_0={qval} > 134,753!! counts={cnts}, |U1 cap U4|={ov14} ({sname}, {el:.2f}s) !!!", flush=True)
            with open(f"{OUT_DIR}/witness_wb_c1_c5_c7_5_Q{qval}.json", "w") as f:
                json.dump({"Q0": qval, "counts": cnts, "slices": [[list(p) for p in sl] for sl in [s0, s1, s2, s3, s4]]}, f)
        else:
            print(f"  [Exp 2 drop={r_drop} (c0={c0_val}, need Q0>=134754)] -> {sname} ({el:.2f}s)", flush=True)
        results["experiments"].append(rec)

    with open(f"{OUT_DIR}/wb_c1_s2c_baseR5_c5_lns.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"[DONE 2C(2)] Elapsed {time.time()-t0:.2f}s", flush=True)

if __name__ == "__main__":
    main()
