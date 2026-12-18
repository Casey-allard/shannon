#!/usr/bin/env python3
r"""
Cycle 1 Part 3:
1. Test pure Box-Void nonnegativity G_V >= 0 (from S = B_d 1_I in {0,1}) + Boolean 3-pt cuts WITHOUT slab cuts on C_7^4 & C_7^3!
2. Inspect why C_7^3 drops 35 -> 33 and test CG / weighted templates / slice-pair compatibility / local clique-flowers on C_7^3 & C_7^4.
3. Also test 1 + Schrijver_SDP(C_7^3 \ N[0]) + slabs on C_7^3 (using SCS on 317x317 or symmetrized SDP).
"""

import json
import math
import os
from itertools import combinations, product

import highspy
import numpy as np
from ortools.sat.python import cp_model

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def build_orbit_system(n, d):
    orbits = {}
    orb_pts = []
    pt_to_orb = {}
    for pt in product(range(n), repeat=d):
        sig = tuple(sorted(min(x, n - x) for x in pt))
        if sig not in orbits:
            orbits[sig] = len(orb_pts)
            orb_pts.append([])
        oid = orbits[sig]
        orb_pts[oid].append(pt)
        pt_to_orb[pt] = oid
    sigs = [None] * len(orb_pts)
    for sig, oid in orbits.items():
        sigs[oid] = sig
    mults = np.array([len(ps) for ps in orb_pts], dtype=np.int32)
    m = len(sigs)
    K = np.zeros((m, m), dtype=np.float64)
    for o_xi in range(m):
        xi = orb_pts[o_xi][0]
        for o_z in range(m):
            s = 0.0
            for z in orb_pts[o_z]:
                dot = sum(xi[k] * z[k] for k in range(d)) % n
                s += math.cos(2.0 * math.pi * dot / n)
            K[o_xi, o_z] = s
    return sigs, orb_pts, pt_to_orb, mults, K


def test_pure_void_delsarte(n, d, M_grid):
    """Test Delsarte + ONLY S in {0,1} (G_V >= 0, G_S <= 2^d, Bool3 on I/S/V) WITHOUT slab cuts!"""
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(n, d)
    m = len(sigs)
    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0,) * d for sig in sigs], dtype=bool)
    N_tot = n ** d
    two_d = 2 ** d

    B_mat = np.zeros((m, m), dtype=np.float64)
    Kd = {}
    for w in product((-1, 0, 1), repeat=d):
        val = 1
        for c in w:
            if c == 0:
                val *= 2
        Kd[w] = val
    for oz in range(m):
        z0 = orb_pts[oz][0]
        for w, kval in Kd.items():
            u = tuple((z0[i] - w[i]) % n for i in range(d))
            B_mat[oz, pt_to_orb[u]] += float(kval)

    reps = [orb_pts[o][0] for o in range(m)]
    triples = []
    seen_tr = set()
    for oa in range(1, m):
        a = reps[oa]
        for ob in range(oa, m):
            b = reps[ob]
            c = tuple((b[i] - a[i]) % n for i in range(d))
            oc = pt_to_orb[c]
            key = tuple(sorted((oa, ob, oc)))
            if key not in seen_tr:
                seen_tr.add(key)
                triples.append((oa, ob, oc))

    def check_M(M_val, use_bool3=True):
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("solver", "simplex")
        h.setOptionValue("primal_feasibility_tolerance", 1e-10)
        lb = np.zeros(m); ub = np.ones(m)
        for o in range(m):
            if sigs[o] == (0,) * d:
                lb[o] = 1.0
            elif is_edge[o]:
                ub[o] = 0.0
        h.addCols(m, mults.astype(np.float64), lb, ub, 0,
                  np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        starts, idxs, vals, lo, hi = [], [], [], [], []
        for r in range(m):
            starts.append(len(idxs))
            for c in range(m):
                if abs(K[r, c]) > 1e-13:
                    idxs.append(c); vals.append(K[r, c])
            lo.append(0.0); hi.append(highspy.kHighsInf)
        # sum f = M_val
        starts.append(len(idxs))
        for c in range(m):
            idxs.append(c); vals.append(float(mults[c]))
        lo.append(float(M_val)); hi.append(float(M_val))
        # G_V >= 0 <=> G_S >= 2*2^d - N/M, G_S <= 2^d
        lo_gs = 2.0 * two_d - float(N_tot) / float(M_val)
        for oz in range(m):
            starts.append(len(idxs))
            for c in range(m):
                if abs(B_mat[oz, c]) > 1e-13:
                    idxs.append(c); vals.append(B_mat[oz, c])
            lo.append(lo_gs); hi.append(float(two_d))

        if use_bool3:
            rhs_I = 3.0 - float(N_tot) / float(M_val)
            rhs_S = 3.0 * two_d - float(N_tot) / float(M_val)
            for oa, ob, oc in triples:
                if rhs_I > 0:
                    starts.append(len(idxs))
                    for c_i in (oa, ob, oc):
                        pass
                    # Careful if oa==ob or ob==oc
                    mp = {}
                    for c_i in (oa, ob, oc): mp[c_i] = mp.get(c_i, 0.0) + 1.0
                    for c_i, v_i in mp.items(): idxs.append(c_i); vals.append(v_i)
                    lo.append(rhs_I); hi.append(highspy.kHighsInf)
                # G_S sum >= rhs_S
                cS = B_mat[oa] + B_mat[ob] + B_mat[oc]
                starts.append(len(idxs))
                for c_i in range(m):
                    if abs(cS[c_i]) > 1e-13: idxs.append(c_i); vals.append(float(cS[c_i]))
                lo.append(rhs_S); hi.append(highspy.kHighsInf)
                # Triangle metrics on G_S
                for x1, x2, x3 in ((oa, ob, oc), (ob, oc, oa), (oc, oa, ob)):
                    cm = B_mat[x1] + B_mat[x2] - B_mat[x3]
                    starts.append(len(idxs))
                    for c_i in range(m):
                        if abs(cm[c_i]) > 1e-13: idxs.append(c_i); vals.append(float(cm[c_i]))
                    lo.append(-highspy.kHighsInf); hi.append(float(two_d))

        h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
                  np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
        h.run()
        return h.modelStatusToString(h.getModelStatus())

    return {str(Mv): {"void_only": check_M(Mv, False), "void+bool3": check_M(Mv, True)} for Mv in M_grid}


def test_c7_3_weighted_dual_and_cg():
    """
    Search for compact/structured cuts on C_7^3 (343 verts) that beat 35.0!
    1) Check slice profiles of ALL 1,016 33-orbits of C_7^3!
    2) Check Rank-1 CG cuts from Grid343 (slabs<=10, tubes<=3, boxes<=1, lines<=3) via MILP separation around x = (34/343)*1 or (35/343)*1!
    3) Test 3-layer (3x7x7) / 4-layer (4x7x7) / 5-layer (5x7x7) / weighted odd-7-cycle patterns w on C_7^3!
    """
    # 1. Slice profiles of all 1,016 33-orbits
    slice_hists = set()
    all_orbs = []
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            pts = []
            sc = [0] * 7
            for z in range(7):
                m = int(parts[3 + z], 16)
                cnt = m.bit_count()
                sc[z] = cnt
                for b in range(49):
                    if (m >> b) & 1:
                        pts.append((z, b // 7, b % 7))
            all_orbs.append(pts)
            slice_hists.add(tuple(sorted(sc)))

    # 2. Check small weighted motifs on C_7^3:
    # Wait: For any template w: Z_7^3 -> Z>=0, we want 343 * alpha_w / sum(w) < 35!
    # Wait: Check 7x7x7 with NON-UNIFORM weights? No, if w is constant on C_7^3 it just asks alpha(C_7^3)=33!
    # What if w is supported on a subset, e.g., a 3D motif like:
    #   (a) complement of a small hole (say minus 1 vertex, or minus 1 edge, or minus a 2x2x2 box)? Wait: 343-8=335!
    #   (b) 3-coordinate symmetric weight w(x0,x1,x2) depending ONLY on slice-indices, e.g. w = c_{x0} (1D profile)?
    #       Wait: ANY w(x0,x1,x2) = a(x0) has sum(w) = 49 * sum a(t), and max IS <= sum_{t} a(t) * s_t where s_t <= 10! Wait: max IS of C_7^2 slices with weights a_t on C_7:
    #       Wait: For a(t) = [1, 1, 1, 1, 1, 1, 1], sum a = 7, max sum s_t = 33 -> 33/7!
    #       What about a(t) = [1, 1, 0, 1, 1, 0, 1] or [2, 1, 2, 1, 2, 1, 1]?!
    #   (c) Wait: what about CG cuts of Grid343? Let's test MILP for a Rank-1 CG cut separating x = (34.5/343)*1 from Grid343!
    #       Wait: In Rank-1 CG of A x <= b: u >= 0, w = floor(u^T A), cut is sum_v w_v x_v <= floor(u^T b).
    #       At x* = c * 1, violation is c * sum_v floor(u^T A)_v - floor(u^T b) > 0!
    #       Let's test this directly in small MILP/LP on C_7^3!
    # Build Grid343 rows: slabs(21, <=10), tubes(147, <=3), boxes(343, <=1), 1D-lines(147, <=3)
    pts3 = list(product(range(7), repeat=3))
    idx3 = {p: i for i, p in enumerate(pts3)}
    rows = []
    rhs = []
    # slabs (21)
    for ax in range(3):
        for st in range(7):
            vs = [idx3[p] for p in pts3 if p[ax] in (st, (st + 1) % 7)]
            rows.append(vs); rhs.append(10)
    # tubes (147)
    for fax in range(3):
        other = [a for a in range(3) if a != fax]
        for a, b in product(range(7), repeat=2):
            vs = [idx3[p] for p in pts3 if p[other[0]] in (a, (a+1)%7) and p[other[1]] in (b, (b+1)%7)]
            rows.append(vs); rhs.append(3)
    # boxes (343)
    for a, b, c in product(range(7), repeat=3):
        vs = [idx3[((a+da)%7, (b+db)%7, (c+dc)%7)] for da, db, dc in product((0, 1), repeat=3)]
        rows.append(vs); rhs.append(1)
    # 1D lines (147)
    for fax in range(3):
        other = [a for a in range(3) if a != fax]
        for a, b in product(range(7), repeat=2):
            vs = [idx3[p] for p in pts3 if p[other[0]] == a and p[other[1]] == b]
            rows.append(vs); rhs.append(3)

    # First check Grid343 LP value and test CG cut separation via OR-Tools MILP!
    # Wait: for a CG cut separating x* = c*1 (say c = 34.5/343):
    # Note: u >= 0, u^T A >= w (integer), u^T b < U + 1 (so floor(u^T b) <= U).
    # Actually, exact CG separator for point x*:
    #   max (w . x* - U)  s.t.  w <= u^T A (w in Z^343), U >= u^T b - 1 + eps (U in Z), u >= 0, 0 <= u <= 1!
    #Wait: for c = 34.5/343, w_v <= u^T A_v and u^T b <= U + 0.9999 -> we want sum(w) * c - U > 0!
    # Since 658 rows is small, let's check if ANY Rank-1 CG cut of Grid343 can violate x* = (34.5/343)*1!
    model = cp_model.CpModel()
    # Use scaled integer multipliers with denominator Q = 12 (or Q = 6, or Q = 2, 3, 4, 5, 6, 7)!
    Q = 6
    n_rows = len(rows)
    u = [model.NewIntVar(0, Q, f"u{r}") for r in range(n_rows)]
    w = [model.NewIntVar(0, 6 * Q, f"w{v}") for v in range(343)]
    U = model.NewIntVar(0, 1000, "U")
    col_rows = [[] for _ in range(343)]
    for r, vs in enumerate(rows):
        for v in vs:
            col_rows[v].append(r)
    for v in range(343):
        model.Add(Q * w[v] <= sum(u[r] for r in col_rows[v]))
    # floor(u^T b / Q) <= U <=> sum(u[r]*rhs[r]) <= Q * U + (Q - 1)
    model.Add(sum(u[r] * rhs[r] for r in range(n_rows)) <= Q * U + (Q - 1))
    # Require sum(w) > 0 and bound <= 34.9: 343 * U <= 34 * sum(w) -> let's maximize sum(w) * 345 - 3430 * U (cuts 34.5!)
    # Wait: test if sum(w) >= 1 and 343 * U < 35 * sum(w)!
    model.Add(sum(w) >= 1)
    model.Add(343 * U <= 35 * sum(w) - 1)
    model.Maximize(35 * sum(w) - 343 * U)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = 6.0
    st = solver.Solve(model)
    cg_res = {"status": solver.StatusName(st)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sw = sum(solver.Value(wv) for wv in w)
        Uv = solver.Value(U)
        nz_u = [(r, solver.Value(u[r]), rhs[r]) for r in range(n_rows) if solver.Value(u[r]) > 0]
        cg_res.update({
            "sum_w": sw, "U": Uv, "implied_bound": round(343.0 * Uv / sw, 4),
            "nnz_u": len(nz_u), "nz_sample": nz_u[:10],
        })
    return sorted(slice_hists), cg_res


def main():
    print("=== 1. PURE VOID POSITIVITY G_V >= 0 (NO SLABS) IN DELSARTE ===")
    for name, n, d, grid in [
        ("C5^4", 5, 4, [25.0, 25.1, 26.0]),
        ("C7^3", 7, 3, [36.517, 36.5, 36.0, 35.5, 35.0, 34.0, 33.0]),
        ("C7^4", 7, 4, [121.152, 121.15, 121.0, 120.0, 119.0, 118.0, 115.5]),
    ]:
        r = test_pure_void_delsarte(n, d, grid)
        print(f"  {name}: {r}")

    print("\n=== 2. C7^3 (343) 33-ORBIT SLICE PROFILES & RANK-1 CG SEPARATION (Q=6) ===")
    sh, cg = test_c7_3_weighted_dual_and_cg()
    print(f"  All 1,016 33-orbit slice profiles: {sh}")
    print(f"  Rank-1 CG (Q=6) below 35.0 on Grid343: {cg}")

    with open(os.path.join(OUTDIR, "c1_toy_c7_3.json"), "w") as f:
        json.dump({"slice_profiles_33": [list(x) for x in sh], "cg_q6": cg}, f, indent=2)


if __name__ == "__main__":
    main()
