#!/usr/bin/env python3
r"""
Cycle 1 Part 2: Testing conceptual cuts & duals on C_7^4 (108 vs 115.5 vs 121.15) and C_5^4 (25).
1. Exact Delsarte LP check (fixing tolerances) + Band/Slab/Tube + Boolean triangle + (u-r)(u-r-1)>=0 cuts.
2. Modular hyperplane & multi-coset window alpha(W) sweep (wrapping 3-4 axes around C_7^4).
3. Toy-to-target check on C_7^3 (33 vs 35 vs 36.52) and C_5^3 (10 vs 11.18 vs 12.5), plus C_7^4 CG/2-layer cuts.
"""

import json
import math
import os
from collections import defaultdict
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


def compute_K_box(n, d, pt_to_orb, m):
    """Build exact linear map G_S = M_box @ f where G_S(z) = (B_d * B_{d-} * f)(z)."""
    # K_d(w) = |{0,1}^d \cap ({0,1}^d + w)| = prod_i (2 - |w_i|) for w in {-1,0,1}^d
    Kd = {}
    for w in product((-1, 0, 1), repeat=d):
        Kd[w] = 1
        for c in w:
            if c == 0:
                Kd[w] *= 2
    # Wait: G_S(z_rep) = sum_w K_d(w) f(z_rep - w)
    # Build matrix B_mat[o_z, o_u] so G_S[o_z] = sum_{o_u} B_mat[o_z, o_u] * f[o_u]
    return Kd


def test_delsarte_parametric(n, d, a_by_k):
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(n, d)
    m = len(sigs)
    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0,) * d for sig in sigs], dtype=bool)

    # First check exact base Delsarte with tight simplex solver & tolerance
    def make_highs():
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("parallel", "off")
        h.setOptionValue("solver", "simplex")
        h.setOptionValue("primal_feasibility_tolerance", 1e-10)
        h.setOptionValue("dual_feasibility_tolerance", 1e-10)
        return h

    def run_lp(extra_rows, fixed_M=None):
        h = make_highs()
        lb = np.zeros(m, dtype=np.float64)
        ub = np.full(m, highspy.kHighsInf, dtype=np.float64)
        for o in range(m):
            if sigs[o] == (0,) * d:
                lb[o] = 1.0; ub[o] = 1.0
            elif is_edge[o]:
                lb[o] = 0.0; ub[o] = 0.0
            else:
                ub[o] = 1.0  # f(z) <= 1 ALWAYS holds for f(z) = |I \cap (I+z)| / M!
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

        if fixed_M is not None:
            starts.append(len(idxs))
            for c in range(m):
                idxs.append(c); vals.append(float(mults[c]))
            lo.append(float(fixed_M)); hi.append(float(fixed_M))

        for coef, l_val, u_val in extra_rows:
            starts.append(len(idxs))
            for c in range(m):
                if abs(coef[c]) > 1e-13:
                    idxs.append(c); vals.append(float(coef[c]))
            lo.append(float(l_val)); hi.append(float(u_val))

        h.addRows(len(lo), np.array(lo, np.float64), np.array(hi, np.float64),
                  len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
        st = h.run()
        status = h.modelStatusToString(h.getModelStatus())
        if "Optimal" not in status:
            return status, None, None
        sol = h.getSolution()
        f = np.array(sol.col_value, dtype=np.float64)
        return status, float(np.dot(mults, f)), f

    _, base_val, f_base = run_lp([])
    min_kf = float(np.min(K @ f_base))

    # Build Band (k=1), Slab (k=2), Tube (k=3) linear inequalities on f:
    # For fixed coordinate subset of size k:
    #   sum_{z : z_S = 0} f(z) + 1/2 sum_{|z_S|_1=1} f(z) + ... = 1/M sum_{t} s_t (2^{-k} sum_{q in {0,1}^k} ...)?
    # Careful! For k=1: sum_{t} s_t (s_t + s_{t+1}) = M * [sum_{z0=0} f(z) + 1/2 sum_{z0=+-1} f(z)] <= alpha(C_n^{d-1}) * M
    # Wait: for k=2: sum_{t1,t2} u_{t1,t2} * (sum_{q in {0,1}^2} u_{t1+q1, t2+q2})
    # = M * [ sum_{z0=0,z1=0} f + 1/2 sum_{|z0|+|z1|=1...} ] -> let's write exact shift coefficients!
    # Wait: u_{t} = sum_{x_S = t} 1_I(x). Then sum_t u_t (sum_{q in {0,1}^k} u_{t+q})
    # = sum_{q in {0,1}^k} sum_{x,y in I : y_S - x_S = q} 1
    # Notice: for each q in {0,1}^k, sum_{x,y in I: y_S - x_S = q} 1 = M * sum_{z : z_S = q} f(z).
    # Since f(z) = f(-z), for q != 0, sum_{z_S = q} f(z) = 1/2 sum_{z_S in {q, -q}} f(z)!
    slab_cuts = []
    for k in range(1, min(d, 4)):
        rhs = float(a_by_k[k])
        coef = np.zeros(m, dtype=np.float64)
        # Note: sum_{z} f(z) * |{q in {0,1}^k : z_{0..k-1} == q}|?
        # Wait: sum_{q in {0,1}^k} sum_{z : z_{0..k-1} == q} f(z) = sum_{z : z_{0..k-1} in {0,1}^k} f(z)!
        # WAIT: Is sum_{z : z_{0..k-1} in {0,1}^k} f(z) invariant? Each z in orb_pts[o] contributes 1 if z[:k] in {0,1}^k!
        for o in range(m):
            cnt = sum(1 for pt in orb_pts[o] if all(pt[i] in (0, 1) for i in range(k)))
            coef[o] = float(cnt)
        slab_cuts.append((f"slab_k={k}_le_{int(rhs)}", coef, -highspy.kHighsInf, rhs))

    _, with_slabs, f_slabs = run_lp([(c, lo, hi) for _, c, lo, hi in slab_cuts])

    # Also build G_S = B_mat @ f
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

    # Test parametric M values with G_V >= 0, G_S <= 2^d, Boolean 3-pt on I/S/V, and (s_t - r)(s_t - r - 1) >= 0!
    N_tot = n ** d
    two_d = 2 ** d

    # Slice squared sum coef: sum_{z0=0} f(z) = 1/M sum_t s_t^2
    coef_s2 = np.array([sum(1.0 for pt in orb_pts[o] if pt[0] == 0) for o in range(m)], dtype=np.float64)
    # 2-band squared sum: sum_t (s_t + s_{t+1})^2 = 2 sum s_t^2 + 2 sum s_t s_{t+1} = M * (2 sum_{z0=0} f + sum_{z0 in {1, n-1}} f)
    coef_b2 = np.array([sum(2.0 if pt[0] == 0 else (1.0 if pt[0] in (1, n - 1) else 0.0) for pt in orb_pts[o]) for o in range(m)], dtype=np.float64)
    # 2D slab squared sum: sum_t u_t^2 where u_t = |I \cap {x0=t0, x1=t1}|
    coef_u2 = np.array([sum(1.0 for pt in orb_pts[o] if pt[0] == 0 and pt[1] == 0) for o in range(m)], dtype=np.float64)

    # Precompute a handful of Boolean 3-point triangle combinations (a, b) -> {a, b, b-a}
    # Use orbit reps for a, b! Choose diverse shifts a, b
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

    def test_fixed_M(M_val, use_slabs=True, use_void=True, use_bool3=True, use_intvar=True):
        rows = []
        if use_slabs:
            for _, c, lo, hi in slab_cuts:
                rows.append((c, lo, hi))
        if use_void:
            # 0 <= G_V(z) <= 2^d ? Wait: G_S(z) in [32 - N/M, 2^d]
            lo_gs = 2.0 * two_d - float(N_tot) / float(M_val)
            for oz in range(m):
                rows.append((B_mat[oz], lo_gs, float(two_d)))
        if use_bool3:
            # 1) On I: f(a) + f(b) + f(c) >= 3 - N/M
            rhs_I = 3.0 - float(N_tot) / float(M_val)
            # 2) On S: G_S(a) + G_S(b) + G_S(c) >= 3*2^d - N/M
            rhs_S = 3.0 * two_d - float(N_tot) / float(M_val)
            # 3) On V: G_V(a) + G_V(b) + G_V(c) >= 3*(N/M - 2^d) - N/M = 2*N/M - 3*2^d
            # Wait: G_V = N/M - 2*2^d + G_S -> sum G_S >= 3*(2*2^d - N/M) + (2*N/M - 3*2^d) = 3*2^d - N/M (SAME as S!)
            # Wait! What about 2-complement inequality on S:
            # S(x) + S(x+a) + (1-S(x+b)) >= ... -> S(x)S(x+a) - S(x)S(x+b) - S(x+a)S(x+b) + S(x+b) >= 0!
            # Check u in {0,1}: S_0 S_a - S_0 S_b - S_a S_b + S_b:
            # if S_b=0: S_0 S_a >= 0!
            # if S_b=1: S_0 S_a - S_0 - S_a + 1 = (1-S_0)(1-S_a) >= 0!!
            # Summed over x / M: G_S(a) - G_S(b) - G_S(c) + 2^d >= 0  (and permutations!) -> G_S(b) + G_S(c) - G_S(a) <= 2^d!!
            # SAME FOR I: f(b) + f(c) - f(a) <= 1!
            for oa, ob, oc in triples:
                if rhs_I > 0:
                    cI = np.zeros(m, dtype=np.float64)
                    cI[oa] += 1.0; cI[ob] += 1.0; cI[oc] += 1.0
                    rows.append((cI, rhs_I, highspy.kHighsInf))
                cS = B_mat[oa] + B_mat[ob] + B_mat[oc]
                rows.append((cS, rhs_S, highspy.kHighsInf))
                # Triangle metrics: G_S(b) + G_S(c) - G_S(a) <= 2^d (all 3 perms)
                rows.append((B_mat[ob] + B_mat[oc] - B_mat[oa], -highspy.kHighsInf, float(two_d)))
                rows.append((B_mat[oa] + B_mat[oc] - B_mat[ob], -highspy.kHighsInf, float(two_d)))
                rows.append((B_mat[oa] + B_mat[ob] - B_mat[oc], -highspy.kHighsInf, float(two_d)))
                # Same triangle metric on I: f(b)+f(c)-f(a) <= 1
                for x1, x2, x3 in ((oa, ob, oc), (ob, oc, oa), (oc, oa, ob)):
                    cm = np.zeros(m, dtype=np.float64)
                    cm[x1] += 1.0; cm[x2] += 1.0; cm[x3] -= 1.0
                    rows.append((cm, -highspy.kHighsInf, 1.0))
        if use_intvar:
            # 1) slice s_t in Z: sum s_t^2 >= (2r+1) M - r(r+1)*n
            r_s = int(math.floor(M_val / n))
            rhs_s2 = ((2 * r_s + 1) * M_val - r_s * (r_s + 1) * n) / M_val
            rows.append((coef_s2, rhs_s2, highspy.kHighsInf))
            # 2) band b_t = s_t + s_{t+1} in Z: sum b_t^2 >= (2r+1)(2M) - r(r+1)*n
            r_b = int(math.floor(2.0 * M_val / n))
            rhs_b2 = ((2 * r_b + 1) * (2.0 * M_val) - r_b * (r_b + 1) * n) / M_val
            rows.append((coef_b2, rhs_b2, highspy.kHighsInf))
            # Also upper bound on sum b_t^2 since b_t in [0, a1]?! Wait b_t <= a1 and sum b_t = 2M -> max sum b_t^2 <= ...
            # Wait: for 2D slice u_t (n^2 slices, sum u_t = M):
            r_u = int(math.floor(M_val / (n * n)))
            rhs_u2 = ((2 * r_u + 1) * M_val - r_u * (r_u + 1) * (n * n)) / M_val
            rows.append((coef_u2, rhs_u2, highspy.kHighsInf))

        st, val, _ = run_lp(rows, fixed_M=M_val)
        return st

    M_grid = [25.0, 26.0] if n == 5 else [121.15, 118.0, 115.5, 115.0, 114.0, 113.0, 112.0, 111.0, 110.0, 108.0]
    param_res = {str(Mv): test_fixed_M(Mv) for Mv in M_grid}

    return {
        "n": n, "d": d,
        "base_Delsarte_tight": round(base_val, 8),
        "min_Kf": min_kf,
        "with_slab_cuts": round(with_slabs, 8) if with_slabs is not None else None,
        "param_feas": param_res,
    }


def alpha_cpsat(verts, n, d, time_limit=3.0):
    nv = len(verts)
    edges = []
    for i in range(nv):
        p = verts[i]
        for j in range(i + 1, nv):
            q = verts[j]
            if all(min((p[k] - q[k]) % n, (q[k] - p[k]) % n) <= 1 for k in range(d)):
                edges.append((i, j))
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(nv)]
    for i, j in edges:
        model.Add(xs[i] + xs[j] <= 1)
    model.Maximize(sum(xs))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    if st == cp_model.OPTIMAL:
        return int(round(solver.ObjectiveValue())), int(round(solver.ObjectiveValue())), len(edges)
    return int(round(solver.ObjectiveValue())), int(math.floor(solver.BestObjectiveBound())), len(edges)


def sweep_modular_motifs(n=7, d=4):
    """
    Test hyperplanes c.x in R (mod n) and 2D subtorus fibers wrapping all 4 axes!
    Wait: for each canonical c in {0..3}^4 with c != 0:
      - 1-coset H_c({0}) (343 verts)
      - 2-coset H_c({0,1}) (686 verts)
      - 2-coset H_c({0,2}) and H_c({0,3})
    """
    # Canonical reps c mod D_n wr S_d: first nonzero = 1, sorted? Careful: gcd(c_i, n)=1 so scale first nonzero to 1, others in {0..n//2}?
    # Actually signs flip c_i -> n - c_i, so take c_0 <= c_1 <= c_2 <= c_3 in {0..3} with gcd=1 (not all 0)
    cands = []
    for c in product(range(n // 2 + 1), repeat=d):
        if any(c) and tuple(sorted(c)) == c:
            cands.append(c)
    results = []
    all_pts = list(product(range(n), repeat=d))
    for c in cands:
        # 1-coset R={0} (size n^{d-1} = 343)
        w1 = [pt for pt in all_pts if sum(c[i] * pt[i] for i in range(d)) % n == 0]
        lb1, ub1, e1 = alpha_cpsat(w1, n, d, time_limit=1.0)
        b1 = (n ** d) * ub1 / len(w1)
        # 2-coset R={0,1} (size 686) -> test quickly on tightest or small-e? Wait, 686 verts with few edges takes >2s unless structured,
        # Check R={0,1} only if 1-coset bound <= 140 or small c!
        results.append({
            "c": list(c), "R": [0], "|W|": len(w1), "edges": e1,
            "alpha_lb": lb1, "alpha_ub": ub1, "implied_bound": round(b1, 3),
        })
    results.sort(key=lambda r: r["implied_bound"])

    # Also test 2-dim linear subspaces (size 49!) and 2-coset / 3-coset unions (98, 147 verts!)
    #Wait: any 2D subspace L^perp (codim 2 -> 49 verts) wraps axes, fast to solve!
    # Pick pairs of generators (c1, c2) with entries in {0,1,2,3}
    sub2_res = []
    small_vecs = [(1,0,0,0),(0,1,0,0),(1,1,0,0),(1,2,0,0),(1,3,0,0),(1,1,1,0),(1,1,2,0),(1,1,3,0),(1,1,1,1),(1,1,2,3),(1,2,2,3)]
    seen_sub = set()
    for i in range(len(small_vecs)):
        for j in range(i + 1, len(small_vecs)):
            v1, v2 = small_vecs[i], small_vecs[j]
            w_sub = frozenset(pt for pt in all_pts if sum(v1[k]*pt[k] for k in range(d)) % n == 0 and sum(v2[k]*pt[k] for k in range(d)) % n == 0)
            if len(w_sub) != n ** (d - 2) or w_sub in seen_sub:
                continue
            seen_sub.add(w_sub)
            lb, ub, ed = alpha_cpsat(list(w_sub), n, d, time_limit=1.0)
            sub2_res.append({
                "vecs": [list(v1), list(v2)], "|W|": len(w_sub), "edges": ed,
                "alpha": ub, "implied_bound": round((n ** d) * ub / len(w_sub), 3),
            })
    sub2_res.sort(key=lambda r: r["implied_bound"])
    return results, sub2_res


def check_c7_3_toy_and_cg(n=7, d=3):
    """
    On C_7^3 (343 verts, alpha=33 vs LP(slabs)=35 vs Delsarte=36.52):
    What minimal extra cuts (e.g. Delsarte + slabs, or 2-layer / parity / CG / Lovasz+box) cut 35 -> 33?
    """
    res_d = test_delsarte_parametric(n, d, {1: 10, 2: 3, 3: 1})
    return res_d


def main():
    print("=== 1. DELSARTE PARAMETRIC + SLABS + VOID + BOOL3 + INTVAR ===")
    d_c5_3 = test_delsarte_parametric(5, 3, {1: 5, 2: 2, 3: 1})
    d_c5_4 = test_delsarte_parametric(5, 4, {1: 10, 2: 5, 3: 2, 4: 1})
    d_c7_3 = test_delsarte_parametric(7, 3, {1: 10, 2: 3, 3: 1})
    d_c7_4 = test_delsarte_parametric(7, 4, {1: 33, 2: 10, 3: 3, 4: 1})
    for name, r in [("C5^3", d_c5_3), ("C5^4", d_c5_4), ("C7^3", d_c7_3), ("C7^4", d_c7_4)]:
        print(f"  {name}: base={r['base_Delsarte_tight']} (minKf={r['min_Kf']:.2e}) -> +slabs={r['with_slab_cuts']} | param={r['param_feas']}")

    print("\n=== 2. MODULAR HYPERPLANE & 2D SUBSPACE MOTIF SWEEP ON C7^4 ===")
    hyp_res, sub2_res = sweep_modular_motifs(7, 4)
    print("  Top 10 1-coset hyperplanes (343 verts):")
    for r in hyp_res[:10]:
        print(f"    {r}")
    print("  Top 10 2D subspaces (49 verts):")
    for r in sub2_res[:10]:
        print(f"    {r}")

    # Also test 2-coset R={0,1} for the tightest non-axis hyperplanes!
    print("\n=== 3. 2-COSET R={0,1} TEST ON TIGHTEST HYPERPLANES ===")
    all_pts = list(product(range(7), repeat=4))
    two_coset_res = []
    for r in hyp_res[:4]:
        c = r["c"]
        for R in ([0, 1], [0, 2], [0, 3]):
            w2 = [pt for pt in all_pts if (sum(c[i] * pt[i] for i in range(4)) % 7) in R]
            lb2, ub2, e2 = alpha_cpsat(w2, 7, 4, time_limit=1.5)
            b2 = 2401.0 * ub2 / len(w2)
            row = {"c": c, "R": R, "|W|": len(w2), "edges": e2, "alpha_lb": lb2, "alpha_ub": ub2, "implied_bound": round(b2, 3)}
            two_coset_res.append(row)
            print(f"    {row}", flush=True)

    out = {
        "delsarte_param": {"C5^3": d_c5_3, "C5^4": d_c5_4, "C7^3": d_c7_3, "C7^4": d_c7_4},
        "hyp_1coset": hyp_res, "sub2": sub2_res, "hyp_2coset": two_coset_res,
    }
    with open(os.path.join(OUTDIR, "c1_cuts_and_duals.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved c1_cuts_and_duals.json")


if __name__ == "__main__":
    main()
