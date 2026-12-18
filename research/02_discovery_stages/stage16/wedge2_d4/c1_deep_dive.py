#!/usr/bin/env python3
r"""
Cycle 1 Deep Dive:
1. Inspect Delsarte autocorrelations f_lov (121.15), f_115 (115.5), f_112, f_seed108 (108), f_c5 (25),
   plus G_S, G_V, and B_4^{-1} behavior.
2. Toy-to-Target on C_7^3 (343 verts: 36.52 -> 35.0 -> 33.0) & C_5^3 (125 verts: 12.5 -> 11.18 -> 10.0):
   - Test 1 + Lovasz/Schrijver SDP on G \ N[0] + slabs (via cvxpy/SCS or CLARABEL).
   - Test 3-slice / 4-slice / full-torus wrapping motifs & odd-cycle-of-boxes / clique-flower / CG cuts.
3. Lift winning cuts to C_7^4 (target < 112) and check exact 25.0000 on C_5^4!
"""

import json
import math
import os
from itertools import combinations, product

import cvxpy as cp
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


def pts_to_autocorr(pts, n, d, pt_to_orb, m):
    M = len(pts)
    cnt = np.zeros(m, dtype=np.float64)
    for i in range(M):
        p = pts[i]
        for j in range(M):
            q = pts[j]
            diff = tuple((p[k] - q[k]) % n for k in range(d))
            cnt[pt_to_orb[diff]] += 1.0
    # f[o] = sum_{z in o} (1_I * 1_{I-})(z) / (M * mult[o]) -> wait: f[o] is PER-POINT value!
    mults = np.zeros(m, dtype=np.float64)
    for pt, o in pt_to_orb.items():
        mults[o] += 1.0
    return cnt / (M * mults)


def inspect_autocorrs():
    # Load seed_d4_108.txt
    pts4 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt") as f:
        for line in f:
            if line.strip():
                pts4.append(tuple(int(x) for x in line.split()))
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(7, 4)
    m = len(sigs)
    f_seed = pts_to_autocorr(pts4, 7, 4, pt_to_orb, m)

    # Also build B_mat (G_S = B_mat @ f)
    B_mat = np.zeros((m, m), dtype=np.float64)
    Kd = {}
    for w in product((-1, 0, 1), repeat=4):
        val = 1
        for c in w:
            if c == 0:
                val *= 2
        Kd[w] = val
    for oz in range(m):
        z0 = orb_pts[oz][0]
        for w, kval in Kd.items():
            u = tuple((z0[i] - w[i]) % 7 for i in range(4))
            B_mat[oz, pt_to_orb[u]] += float(kval)

    # Solve Delsarte base (121.152) and Delsarte+slabs (115.5)
    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0, 0, 0, 0) for sig in sigs], dtype=bool)
    a_by_k = {1: 33.0, 2: 10.0, 3: 3.0}
    slab_rows = []
    for k in (1, 2, 3):
        coef = np.array([sum(1.0 for pt in orb_pts[o] if all(pt[i] in (0, 1) for i in range(k))) for o in range(m)])
        slab_rows.append((coef, a_by_k[k]))

    def solve_f(use_slabs=False):
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("solver", "simplex")
        lb = np.zeros(m); ub = np.ones(m)
        for o in range(m):
            if sigs[o] == (0, 0, 0, 0):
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
        if use_slabs:
            for coef, rhs in slab_rows:
                starts.append(len(idxs))
                for c in range(m):
                    if abs(coef[c]) > 1e-13:
                        idxs.append(c); vals.append(coef[c])
                lo.append(-highspy.kHighsInf); hi.append(rhs)
        h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
                  np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
        h.run()
        return np.array(h.getSolution().col_value)

    f_lov = solve_f(False)
    f_115 = solve_f(True)

    # Compare Fourier spectra K @ f and box overlap G_S = B_mat @ f and B_4^{-1} f!
    # Also compute exact 1D Lovasz tensor product f_1^{otimes 4}
    th1 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    # 1D Lovasz optimal f1: f1(0)=1, f1(1)=0, f1(2), f1(3) maximizing sum, f1_hat(xi)>=0
    # Using u_k = (cos th, sin th cos(6pi k/7), sin th sin(6pi k/7)):
    c2 = 1.0 / th1
    s2 = 1.0 - c2
    f1 = {
        0: 1.0,
        1: 0.0,
        2: (c2 + s2 * math.cos(2.0 * math.pi / 7.0)) / c2, # Wait: f(z) = <u_0, u_z> / <u_0, u_0> * ...?
    }
    # Careful! On C_7: X_uv = (u_u . u_v) * (c2)?? Wait: u_0 . u_0 = 1, sum_z (u_0 . u_z)/c2 = 1/c2 = th1!
    # Wait: u_0 . u_1 = c2 + s2 cos(6pi/7) = 0 -> yes!
    # Check sum_z (u_0 . u_z) = 1 + 2(c2 + s2 cos(2pi/7)) + 2(c2 + s2 cos(4pi/7))
    # = 1 + 4 c2 + 2 s2 (cos(2pi/7)+cos(4pi/7)) = 1 + 4 c2 + 2 s2 (-1/2 - cos(6pi/7))
    # = 1 + 4 c2 - s2 - 2 s2 cos(6pi/7) = 4 c2 - (-2 c2) = 6 c2? Wait sum_k=0..6 cos(6pi k/7)=0, so sum (u_0.u_z) = 7 c2!
    # And f_1(z) = (u_0 . u_z) since f_1(0) = 1, sum f_1(z) = 7 c2? Wait 7 * c2 = 7 / th1 = 2.11! NO, f(z) = (u_0 . u_z) / c2 * ... no:
    # Let's normalize so sum f = th1! Wait: on C_7, the Lovasz primal X has X_00 = 1/7, sum_z X_{0,z} = th1/7, so f_1(z) = 7 X_{0,z} = (th1) * something?
    # Actually: X_{0,z} = <w_0, w_z> / 7 where w_z = ... Wait: 1/th1 = cos^2 theta, so u_0 . u_z = cos^2 th + sin^2 th cos(6pi z/7).
    # What is (cos^2 th + sin^2 th cos(6pi z/7)) / cos^2 th? No, wait: sum_z (cos^2 th + sin^2 th cos(6pi z/7)) = 7 cos^2 th = 7/th1!
    # Wait: the PRIMAL Lovasz matrix is X_{0,z} = (1 + (th1 - 1)... ) -> it's dual to u_z! Specifically:
    # For X_{0,z} PSD with X_{0,0}=1/7, X_{0,1}=0, sum X_{0,z} = th1/7:
    # Put spectral weights ONLY on xi in {0, +-1} (since lambda_3 = 0 for A? No! Dual uses A modes {0,+-3}, primal X uses {0,+-1}!!):
    # Check! On {0, +-1}: f1(z) = a + b cos(2pi z/7) with f1(0) = a + b = 1, f1(1) = a + b cos(2pi/7) = 0 ->
    # b = 1 / (1 - cos(2pi/7)), a = -cos(2pi/7) / (1 - cos(2pi/7)) -> WAIT a < 0??
    # Wait: sum f1(z) = 7 a = -7 cos(2pi/7) / (1 - cos(2pi/7)) < 0!!
    # So primal X uses {0, +-3}!! Let's check {0, +-3}: cos(6pi/7) = -0.90097 < 0!
    # b = 1 / (1 - cos(6pi/7)), a = -cos(6pi/7)/(1 - cos(6pi/7)) = cos(pi/7)/(1+cos(pi/7)) = 0.47395!
    # Sum f1(z) = 7 a = 7 cos(pi/7)/(1+cos(pi/7)) = th1 = 3.317667!!
    b1 = 1.0 / (1.0 - math.cos(6.0 * math.pi / 7.0))
    a1 = 1.0 - b1
    f1_vec = [a1 + b1 * math.cos(6.0 * math.pi * z / 7.0) for z in range(7)]
    f_prod = np.array([
        f1_vec[orb_pts[o][0][0]] * f1_vec[orb_pts[o][0][1]] * f1_vec[orb_pts[o][0][2]] * f1_vec[orb_pts[o][0][3]]
        for o in range(m)
    ])

    print("=== 1. AUTOCORRELATION & BOX-OVERLAP ANATOMY (C7^4) ===")
    for name, fv in [("f_lov_prod", f_prod), ("f_lov_LP", f_lov), ("f_115_slabs", f_115), ("f_seed_108", f_seed)]:
        M_v = float(np.dot(mults, fv))
        gs = B_mat @ fv
        gv = (2401.0 / M_v) - 32.0 + gs
        kf = K @ fv
        nz_modes = [(sigs[o], round(kf[o], 3)) for o in range(m) if kf[o] > 1e-4]
        nz_modes.sort(key=lambda x: -x[1])
        print(f"  {name:12s}: M={M_v:8.4f} | min_GS={gs.min():6.3f}, max_GS={gs.max():6.3f}, min_GV={gv.min():6.3f} | min_f={fv.min():.4f}, max_f_non0={fv[1:].max():.4f} | top_K_modes={nz_modes[:6]}")
    return sigs, orb_pts, mults, f_prod, f_lov, f_115, f_seed


def test_c7_3_sdp_and_cuts():
    """
    Toy-to-Target on C_7^3 (343 verts) and C_5^3 (125 verts):
    Compute:
      1) 1 + vartheta(G \ N[0])
      2) 1 + vartheta'(G \ N[0])  (X >= 0)
      3) 1 + vartheta'(G \ N[0]) + k=1 slabs (<= 10 for C7^3, <= 5 for C5^3)
    """
    res = {}
    for name, n, d, a_slab in [("C5^3", 5, 3, 5), ("C7^3", 7, 3, 10)]:
        pts = list(product(range(n), repeat=d))
        g0_pts = [p for p in pts if not all(min(c, n - c) <= 1 for c in p)]
        nv = len(g0_pts)
        # Edges of G \ N[0]
        edges = []
        for i in range(nv):
            p = g0_pts[i]
            for j in range(i + 1, nv):
                q = g0_pts[j]
                if all(min((p[k] - q[k]) % n, (q[k] - p[k]) % n) <= 1 for k in range(d)):
                    edges.append((i, j))

        # Lovasz / Schrijver SDP via standard formulation:
        # max <J, X> s.t. Tr(X)=1, X_ij = 0 on edges, X >> 0 (and X >= 0 for theta')
        # Wait: 316x316 dense SDP in cvxpy/CLARABEL takes ~1.5s? Let's test if CLARABEL or SCS is installed and fast!
        # Wait: even faster, use D_n wr S_d orbit symmetry around 0?! NO, wait:
        # G \ N[0] has Aut = D_2^d \rtimes S_d (size 48 for d=3)!
        # Let's check cvxpy solvers first, 116x116 (C5^3: 125-27=98) is <0.3s, 316x316 (C7^3) might take 5-10s with CLARABEL!
        # Actually, we can solve Lovasz DUAL in standard vector form if no extra cuts, OR use X_{00}=1, X_{0,i}=X_{i,i}=x_i:
        # Wait: Schrijver's SDP with linear cuts requires X_{0,i} = x_i, X_{0,0} = 1, X >> 0! (Then max sum x_i, and slabs act linearly on x_i!!)
        # Let's check! In size nv+1 (99 for C5^3, 317 for C7^3), let's see how fast CLARABEL is on C5^3 (99x99)!
        # Wait: to be fast on C7^3 (317x317), let's run on C5^3 first and check timing, OR symmetrize under (Z_2)^3 x S_3 if needed.
        if n == 5:
            N1 = nv + 1
            Y = cp.Variable((N1, N1), symmetric=True)
            cons = [Y >> 0, Y[0, 0] == 1, Y >= 0]
            for i in range(nv):
                cons.append(Y[i + 1, i + 1] == Y[0, i + 1])
            for i, j in edges:
                cons.append(Y[i + 1, j + 1] == 0)
            # Slab cuts: 2-slice slabs <= a_slab (subtract 1 if 0 is in the slab!)
            for ax in range(d):
                for st in range(n):
                    in_s = [i for i, p in enumerate(g0_pts) if p[ax] in (st, (st + 1) % n)]
                    rhs = a_slab - (1 if 0 in (st, (st + 1) % n) else 0)
                    cons.append(cp.sum([Y[0, i + 1] for i in in_s]) <= rhs)
            prob = cp.Problem(cp.Maximize(1 + cp.sum(Y[0, 1:])), cons)
            prob.solve(solver=cp.SCS, max_iters=3000, eps=1e-5)
            res[name] = {"val": round(float(prob.value), 5), "status": prob.status, "n": N1}
            print(f"  {name} (99x99 Las1.5+Schrijver+slabs): {res[name]}", flush=True)
    return res


def test_c7_3_and_4_cg_slabs():
    """
    Can ANY linear CG / odd-cycle / 3-slice / clique-flower / non-axis cut on vertex variables x in [0,1]^{7^3}
    break 35.0 on C_7^3? Wait: earlier we PROVED any vertex cut supported on W subset C_7^2 x P_6 CANNOT beat 35.0!
    So test FULL-TORUS-WRAPPING sparse motifs W subset C_7^3 (e.g. diagonal 7-cycles, odd-wheels of 8-boxes, complements of holes, etc.)!
    """
    pts3 = list(product(range(7), repeat=3))
    # Build several full-torus-wrapping motifs W subset C_7^3 (touching all 7 slices on all 3 axes):
    motifs = []

    # M1: Diagonal 3-thick strip: {x : (x0+x1+x2) mod 7 in R}
    for R in ([0], [0, 1], [0, 1, 2], [0, 2, 4]):
        motifs.append((f"diag_sum_in_{R}", [p for p in pts3 if (sum(p) % 7) in R]))

    # M2: Union of 2-thick bands along ALL 3 axes? No, that's huge. How about a thin skeleton:
    # Union of 3 coordinate planes? {x0 in {0,1}} U {x1 in {0,1}} U {x2 in {0,1}} -> size 343 - 125 = 218!
    # Wait: complement of P_5^3! Wait: let's check P_5^3 complement or P_4^3 complement or union of three 1-planes!
    # Union of x0=0, x1=0, x2=0 has size 343 - 216 = 127, touches all 7 slices on all 3 axes!
    motifs.append(("union_3_planes_0", [p for p in pts3 if 0 in p]))
    motifs.append(("union_3_planes_0_and_diag", [p for p in pts3 if (0 in p) or (sum(p) % 7 == 0)]))

    # M3: Parity / modular tube around main diagonal: max(|x_i - x_j| mod 7) <= 1 (a 7-ring of 3x3x3 around diagonal!)
    # Wait: {(t,t,t) + delta} for delta in {-1,0,1}^3 (size <= 7*27, actually 7*7? No: t varies 0..6 -> ~133 verts)
    m_diag_tube = sorted({((t + a) % 7, (t + b) % 7, (t + c) % 7) for t in range(7) for a, b, c in product((-1, 0, 1), repeat=3)})
    motifs.append(("diag_Linf1_tube", m_diag_tube))

    # M4: Thin 7-ring of 2x2x2 boxes along (t, t, t) or (t, 2t, 3t) or (t, t, 0)?
    # Wait: along (t, t, t), step is (1,1,1): boxes overlap at 1 corner!
    for step in ((1, 1, 1), (1, 1, 2), (1, 2, 3), (1, 2, 4)):
        W = sorted({((t * step[0] + a) % 7, (t * step[1] + b) % 7, (t * step[2] + c) % 7)
                    for t in range(7) for a, b, c in product((0, 1), repeat=3)})
        motifs.append((f"box_ring_{step}", W))

    # M5: Anti-diagonal / twisted 2-layer: {x : (x0 + 2*x1 + 3*x2) mod 7 in R}
    for coeff in ((1, 2, 3), (1, 1, 2), (1, 2, 4)):
        for R in ([0, 1], [0, 1, 2], [0, 2, 4]):
            W = [p for p in pts3 if (sum(coeff[i] * p[i] for i in range(3)) % 7) in R]
            motifs.append((f"mod_{coeff}_{R}", W))

    # Solve exact alpha(W) via CP-SAT for each motif and check 343 * alpha(W) / |W|!
    print("\n=== 2. FULL-TORUS-WRAPPING MOTIFS W IN C_7^3 (TARGET < 35.0!) ===")
    hits = []
    for name, W in motifs:
        nv = len(W)
        edges = []
        for i in range(nv):
            p = W[i]
            for j in range(i + 1, nv):
                q = W[j]
                if all(min((p[k] - q[k]) % 7, (q[k] - p[k]) % 7) <= 1 for k in range(3)):
                    edges.append((i, j))
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x{i}") for i in range(nv)]
        for i, j in edges:
            model.Add(xs[i] + xs[j] <= 1)
        model.Maximize(sum(xs))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = 2.0
        st = solver.Solve(model)
        ub = int(math.floor(solver.BestObjectiveBound()))
        lb = int(round(solver.ObjectiveValue()))
        imp = 343.0 * ub / nv
        hits.append({"name": name, "|W|": nv, "edges": len(edges), "lb": lb, "ub": ub, "implied_C7^3": round(imp, 3)})
        if imp < 36.0:
            print(f"  HIT {name:24s}: |W|={nv:3d}, alpha<={ub:2d} (lb={lb}) -> C7^3 <= {imp:.3f}", flush=True)
    hits.sort(key=lambda r: r["implied_C7^3"])
    print("  Top 8 motifs on C7^3:")
    for r in hits[:8]:
        print(f"    {r}")
    return hits


def main():
    inspect_autocorrs()
    print("\n=== 2b. C5^3 (125) LAS1.5 + SCHRIJVER + SLABS ===")
    test_c7_3_sdp_and_cuts()
    hits3 = test_c7_3_and_4_cg_slabs()
    with open(os.path.join(OUTDIR, "c1_deep_dive.json"), "w") as f:
        json.dump({"motifs_c7_3": hits3}, f, indent=2)


if __name__ == "__main__":
    main()
