#!/usr/bin/env python3
r"""
Cycle 1 Part 5:
1. Exact binary search for max M of Delsarte + G_V >= 0 (pure box-void positivity, NO slabs) on C_7^3, C_7^4, C_5^4.
2. Exact binary search for max M of Delsarte + slabs + Bool3 + ALL IntVar (slices, bands, 2x2 slabs, 2x2x2 tubes) on C_7^4.
3. Exact C_7^2 5-set compatibility / blocking shadow & C_7^3 -> C_7^4 port/void structure of seed_d4_108 and seed_d5_367.
"""

import json
import math
import os
from collections import Counter
from itertools import combinations, product

import highspy
import numpy as np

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


def exact_max_M_delsarte(n, d, a_by_k=None, use_void=True, use_bool3=True, use_all_intvar=False):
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

    slab_rows = []
    if a_by_k is not None:
        for k in range(1, min(d, 4)):
            rhs = float(a_by_k[k])
            coef = np.array([sum(1.0 for pt in orb_pts[o] if all(pt[i] in (0, 1) for i in range(k))) for o in range(m)])
            slab_rows.append((coef, rhs))

    # Intvar coefficients for k-slices (codim k: x_0..x_{k-1} = 0) and k-thick bands (x_0..x_{k-1} in {0,1})
    # Note: for k-thick band u_t = |I cap (t + {0,1}^k x Z_n^{d-k})|, sum_t u_t = 2^k * M, and there are n^k boxes!
    # Wait: sum_t u_t^2 = M * sum_{z} f(z) * prod_{i=0}^{k-1} (2 if z_i=0 else (1 if z_i in {1, n-1} else 0))!
    # Let's double check: sum_t (sum_{q in {0,1}^k} s_{t+q})^2 = sum_{x,y in I} |{t : x_{:k} - t in {0,1}^k and y_{:k} - t in {0,1}^k}|
    # = sum_{x,y in I} prod_{i=0}^{k-1} K_1(x_i - y_i)!! YES! Because K_1(0)=2, K_1(+-1)=1, K_1(other)=0!
    kband_coefs = {}
    kslice_coefs = {}
    for k in range(1, d):
        c_band = np.zeros(m, dtype=np.float64)
        c_sl = np.zeros(m, dtype=np.float64)
        for o in range(m):
            for pt in orb_pts[o]:
                # band weight
                w_b = 1.0
                for i in range(k):
                    if pt[i] == 0:
                        w_b *= 2.0
                    elif pt[i] in (1, n - 1):
                        w_b *= 1.0
                    else:
                        w_b = 0.0
                        break
                c_band[o] += w_b
                if all(pt[i] == 0 for i in range(k)):
                    c_sl[o] += 1.0
        kband_coefs[k] = c_band
        kslice_coefs[k] = c_sl

    def is_feas(M_val):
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
        starts.append(len(idxs))
        for c in range(m):
            idxs.append(c); vals.append(float(mults[c]))
        lo.append(float(M_val)); hi.append(float(M_val))
        for coef, rhs in slab_rows:
            starts.append(len(idxs))
            for c in range(m):
                if abs(coef[c]) > 1e-13:
                    idxs.append(c); vals.append(float(coef[c]))
            lo.append(-highspy.kHighsInf); hi.append(float(rhs))
        if use_void:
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
                    mp = {}
                    for c_i in (oa, ob, oc): mp[c_i] = mp.get(c_i, 0.0) + 1.0
                    for c_i, v_i in mp.items(): idxs.append(c_i); vals.append(v_i)
                    lo.append(rhs_I); hi.append(highspy.kHighsInf)
                cS = B_mat[oa] + B_mat[ob] + B_mat[oc]
                starts.append(len(idxs))
                for c_i in range(m):
                    if abs(cS[c_i]) > 1e-13: idxs.append(c_i); vals.append(float(cS[c_i]))
                lo.append(rhs_S); hi.append(highspy.kHighsInf)
                for x1, x2, x3 in ((oa, ob, oc), (ob, oc, oa), (oc, oa, ob)):
                    cm = B_mat[x1] + B_mat[x2] - B_mat[x3]
                    starts.append(len(idxs))
                    for c_i in range(m):
                        if abs(cm[c_i]) > 1e-13: idxs.append(c_i); vals.append(float(cm[c_i]))
                    lo.append(-highspy.kHighsInf); hi.append(float(two_d))
        if use_all_intvar:
            for k in range(1, d):
                # 1) slice sum_t s_t = M across n^k slices
                num_s = n ** k
                r_s = int(math.floor(M_val / num_s))
                rhs_s = ((2 * r_s + 1) * M_val - r_s * (r_s + 1) * num_s) / M_val
                starts.append(len(idxs))
                for c in range(m):
                    if abs(kslice_coefs[k][c]) > 1e-13: idxs.append(c); vals.append(float(kslice_coefs[k][c]))
                lo.append(rhs_s); hi.append(highspy.kHighsInf)
                # 2) k-band sum_t b_t = 2^k * M across n^k bands (also upper bounded by a_by_k[k] if known!)
                tot_b = (2 ** k) * M_val
                r_b = int(math.floor(tot_b / num_s))
                rhs_b = ((2 * r_b + 1) * tot_b - r_b * (r_b + 1) * num_s) / M_val
                starts.append(len(idxs))
                for c in range(m):
                    if abs(kband_coefs[k][c]) > 1e-13: idxs.append(c); vals.append(float(kband_coefs[k][c]))
                lo.append(rhs_b); hi.append(highspy.kHighsInf)

        h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
                  np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
        h.run()
        return "Optimal" in h.modelStatusToString(h.getModelStatus())

    # Binary search on M
    lo_m = 1.0
    hi_m = float((7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) ** d + 0.1) if n == 7 else 26.0
    for _ in range(28):
        mid = 0.5 * (lo_m + hi_m)
        if is_feas(mid):
            lo_m = mid
        else:
            hi_m = mid
    return lo_m


def analyze_c7_2_five_sets():
    """Why can't seven 5-sets (or 4,5,5,5,5,5,5) chain around C_7^3?"""
    pts2 = list(product(range(7), repeat=2))
    # Find ALL independent sets in C_7^2 of size 10 and see their 5+5 splits, or find all indep sets of size 5!
    # Wait: how many indep sets of size 10 exist in C_7^2? Small! Let's enumerate via backtracking!
    adj = [set() for _ in range(49)]
    for i, (a, b) in enumerate(pts2):
        for j, (c, e) in enumerate(pts2):
            if i != j and min((a-c)%7, (c-a)%7) <= 1 and min((b-e)%7, (e-b)%7) <= 1:
                adj[i].add(j)
    adj_mask = [0] * 49
    for i in range(49):
        m = 0
        for j in adj[i]: m |= (1 << j)
        adj_mask[i] = m

    # Find ALL 10-sets in C_7^2 (only a few hundred!)
    tens = []
    def dfs10(start, cand, chosen):
        if len(chosen) == 10:
            tens.append(tuple(chosen))
            return
        if len(chosen) + (cand >> start).bit_count() < 10:
            return
        for v in range(start, 49):
            if (cand >> v) & 1:
                dfs10(v + 1, cand & ~adj_mask[v], chosen + [v])
    dfs10(0, (1 << 49) - 1, [])

    # Check row profiles of all 10-sets!
    row_profs = Counter()
    for s in tens:
        rc = [0] * 7
        for v in s:
            rc[v // 7] += 1
        row_profs[tuple(sorted(rc))] += 1
    # Check max size of intersection of a 10-set's complement N[S] vs another 10-set?
    # Better: check ALL 33-sets in C_7^3 vs 10-sets!
    print(f"  Total 10-sets in C_7^2: {len(tens)} | row profiles: {dict(row_profs)}")
    return len(tens)


def analyze_d4_d5_boundary_ports():
    """Measure rigid core vs mobile/port vertices in seed_d4_108.txt (108) and seed_d5_367.txt (367)."""
    def load(p):
        with open(p) as f:
            return [tuple(int(x) for x in l.split()) for l in f if l.strip()]

    for name, path, d in [
        ("d4_108", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", 4),
        ("d5_367", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", 5),
    ]:
        pts = load(path)
        S_set = set(pts)
        # For each point x in I, how many empty slots (slack / 1-shift neighbors) exist around x?
        # Specifically: for each x in I, if we remove x, how many vertices in N[x] become unblocked by I \ {x}?
        # Wait: even simpler, build covered grid S = B_d 1_I, and check for each x in I:
        #   - number of adjacent void points in x + {-1,0,1,2}^d!
        #   - can x shift by +-e_i (1-move freedom)?
        grid = np.zeros((7,) * d, dtype=np.int32)
        arr = np.array(pts, dtype=np.int32)
        grid[tuple(arr[:, k] for k in range(d))] = 1
        S = grid.copy()
        for ax in range(d):
            S = S + np.roll(S, shift=1, axis=ax)
        V = 1 - S
        # Count void points in N[x] \ (x + {0,1}^d) vs (x + {-1,0,1}^d)
        # Wait: x + {-1,0,1}^d is strictly blocked from having OTHER points of I, NOT from V!
        # What IS the shift freedom of x? Shift x -> x + delta (delta in {-1,0,1}^d \ 0):
        # Count how many 1-step shifts (|delta|_1 = 1) keep I independent!
        mobile_l1 = Counter()
        for idx_p, x in enumerate(pts):
            cnt_m = 0
            for ax in range(d):
                for sgn in (-1, 1):
                    y = list(x); y[ax] = (y[ax] + sgn) % 7
                    yt = tuple(y)
                    # Check if yt has any neighbor in I \ {x}
                    ok = True
                    for q in pts:
                        if q == x: continue
                        if all(min((yt[k]-q[k])%7, (q[k]-yt[k])%7) <= 1 for k in range(d)):
                            ok = False; break
                    if ok:
                        cnt_m += 1
            mobile_l1[cnt_m] += 1
        # Also count empty 2^d-boxes (where B_d^T S == 0 -> NO point of x+{0,1}^d is in S!)
        occ = S.copy()
        for ax in range(d):
            occ = occ + np.roll(occ, shift=-1, axis=ax)
        empty_boxes = int((occ == 0).sum())
        max_nonI = int(occ[grid == 0].max())
        min_nonI = int(occ[grid == 0].min())
        print(f"  {name}: M={len(pts)} | 1-step_mobility={dict(sorted(mobile_l1.items()))} | empty_2^d_boxes={empty_boxes} | occ_nonI=[{min_nonI}, {max_nonI}]")


def main():
    print("=== 1. EXACT MAX-M DELSARTE BOUNDS ===")
    m_c5_4 = exact_max_M_delsarte(5, 4, None, True, True, False)
    m_c7_3_void = exact_max_M_delsarte(7, 3, None, True, True, False)
    m_c7_4_void = exact_max_M_delsarte(7, 4, None, True, True, False)
    m_c7_4_all = exact_max_M_delsarte(7, 4, {1: 33, 2: 10, 3: 3}, True, True, True)
    m_c7_3_all = exact_max_M_delsarte(7, 3, {1: 10, 2: 3}, True, True, True)
    print(f"  C5^4 void+bool3 (no slabs): {m_c5_4:.6f}")
    print(f"  C7^3 void+bool3 (no slabs): {m_c7_3_void:.6f}")
    print(f"  C7^3 slabs+void+bool3+intvar: {m_c7_3_all:.6f}")
    print(f"  C7^4 void+bool3 (no slabs): {m_c7_4_void:.6f}")
    print(f"  C7^4 slabs+void+bool3+intvar: {m_c7_4_all:.6f}")

    print("\n=== 2. C7^2 10-SETS & SEED MOBILITY / VOID BOXES ===")
    analyze_c7_2_five_sets()
    analyze_d4_d5_boundary_ports()

    with open(os.path.join(OUTDIR, "c1_void_and_sa2.json"), "w") as f:
        json.dump({
            "C5^4_void_bool3": m_c5_4,
            "C7^3_void_bool3": m_c7_3_void,
            "C7^3_all": m_c7_3_all,
            "C7^4_void_bool3": m_c7_4_void,
            "C7^4_all": m_c7_4_all,
        }, f, indent=2)


if __name__ == "__main__":
    main()
