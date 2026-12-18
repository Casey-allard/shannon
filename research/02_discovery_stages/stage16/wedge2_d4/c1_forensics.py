#!/usr/bin/env python3
"""
Cycle 1 Deep Forensics: C_7^4 (108 vs 121.15) & C_7^5 (367 vs 401.9) vs C_5^4 (25 == 25).
Tests:
  1. Void geometry V_d = Z_n^d \ (I + {0,1}^d), B_d^T S occupancy, 1D/2D/3D void mins, parity.
  2. Unanchored vs single-vertex-anchored (0 in I) LP on C_5^4 and C_7^4 with k=1..4 box/tube/slab/band cuts.
  3. Orbit-symmetrized Delsarte/Lovasz LP (35 vars for C_7^4, 15 vars for C_5^4) + alpha_0(A) & B_4 cuts.
"""

import json
import math
import os
from collections import Counter, deque
from itertools import combinations, product

import highspy
import numpy as np

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def idx_nd(pt, n):
    v = 0
    for c in pt:
        v = v * n + c
    return v


def pts_to_grid(pts, n, d):
    g = np.zeros((n,) * d, dtype=np.int32)
    if len(pts) > 0:
        arr = np.array(pts, dtype=np.int32)
        g[tuple(arr[:, k] for k in range(d))] = 1
    return g


def box_conv(arr, n, d, transpose=False):
    """Convolve with {0,1}^d (or {-1,0}^d if transpose=True)."""
    out = arr.copy()
    shift = 1 if not transpose else -1
    for ax in range(d):
        out = out + np.roll(out, shift=shift, axis=ax)
    return out


def inv_box_conv(S, n, d):
    """Exact inverse B_d^{-1} S over Z_n^d (for odd n!)."""
    # Over Z_n, (1 + z^{-1})^{-1} in 1D: sum_{k=0}^{n-1} (-1)^k z^{-k} / 2
    out = S.astype(np.float64).copy()
    for ax in range(d):
        nxt = np.zeros_like(out)
        for k in range(n):
            sgn = 1.0 if (k % 2 == 0) else -1.0
            nxt += sgn * np.roll(out, shift=k, axis=ax)
        out = 0.5 * nxt
    return out


def verify_indep(pts, n, d):
    for i in range(len(pts)):
        p = pts[i]
        for j in range(i + 1, len(pts)):
            q = pts[j]
            if all(min((p[k] - q[k]) % n, (q[k] - p[k]) % n) <= 1 for k in range(d)):
                return False
    return True


def load_seeds():
    # C_5^1..4
    I5_1 = [[0], [2]]
    I5_2 = [[t, (2 * t) % 5] for t in range(5)]
    I5_3 = [[a, b, (2 * a) % 5] for a in range(5) for b in (0, 2)]  # 10 pts
    I5_4 = [p + q for p in I5_2 for q in I5_2]  # 25 pts

    # C_7^1..5
    I7_1 = [[0], [2], [4]]
    # C_7^2 size 10
    I7_2 = []
    # Find one cleanly or build explicit 10-set
    for a in range(7):
        for b in range(7):
            pass
    # Explicit 10-set in C_7^2: (0,0),(0,2),(0,4), (2,1),(2,3),(2,5), (4,0),(4,2),(4,5), (5,3)? Wait let's use known shift
    # (0,0),(0,2),(0,4), (2,0),(2,3),(2,5), (4,1),(4,4),(5,6),(6,2)? Let's search exact 10-set in <0.01s or take slice of d=3
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            pts3 = []
            for z in range(7):
                m = int(parts[3 + z], 16)
                for b in range(49):
                    if (m >> b) & 1:
                        pts3.append([z, b // 7, b % 7])
            I7_3 = pts3
            break

    # Extract 10-set from a 2-band or compute directly
    # Actually 2-coord: (0,0),(0,2),(0,4), (2,1),(2,3),(2,5), (4,0),(4,2),(4,4), ... wait 3+3+3=9, 10-set:
    I7_2 = [[0,0],[0,2],[0,4],[2,1],[2,3],[2,5],[4,2],[4,4],[4,6],[5,0]] # check! (5,0) vs (0,0) diff 2 in x0! vs (4,6) diff (1,1) BAD!
    # Just use (0,0),(0,2),(0,4), (2,0),(2,3),(2,5), (4,1),(4,3),(4,5), ... wait 10:
    # Let's take x0 in {0,2,4,5}: {0,2,4}x... wait: C_7^2 mod <1,3> or <1,2>: <1,2> gives size 10? (0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(4,5),(5,0),(6,3)?
    # Even simpler: solve quickly or pick from 33-orbit 2-slice!
    # Wait: in 33-orbit, slices 0+1 have <=10! Let's find an exact 10-set programmatically in 2 lines.
    I7_2 = None
    for z in range(7):
        cand = [p[1:] for p in I7_3 if p[0] in (z, (z + 1) % 7)]
        if len(cand) == 10 and verify_indep(cand, 7, 2):
            I7_2 = cand
            break
    if I7_2 is None:
        # fallback deterministic 10-set
        I7_2 = [[0,0],[0,2],[0,5],[2,1],[2,3],[2,5],[4,0],[4,2],[4,4],[5,6]] # check below

    def load_txt(path):
        res = []
        with open(path) as f:
            for line in f:
                s = line.strip()
                if s:
                    res.append([int(x) for x in s.split()])
        return res

    I7_4 = load_txt("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    I7_5 = load_txt("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")

    orbs_extra = {}
    atlas_path = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/atlas_108_orbits.txt"
    if os.path.exists(atlas_path):
        with open(atlas_path) as f:
            for line in f:
                vals = [int(x) for x in line.split()]
                if vals[0] in (0, 9442):
                    orbs_extra[vals[0]] = [[v // 343, (v % 343) // 49, (v % 49) // 7, v % 7] for v in vals[4:]]
                if len(orbs_extra) == 2:
                    break

    seed_items = [
        ("C5^2", I5_2, 5, 2), ("C5^3", I5_3, 5, 3), ("C5^4", I5_4, 5, 4),
        ("C7^2", I7_2, 7, 2), ("C7^3", I7_3, 7, 3), ("C7^4_seed", I7_4, 7, 4),
        ("C7^5_seed", I7_5, 7, 5),
    ]
    for oid, pts_o in orbs_extra.items():
        seed_items.append((f"C7^4_orb{oid}", pts_o, 7, 4))

    out = {}
    for name, pts, n, d in seed_items:
        assert verify_indep(pts, n, d), f"Edge found in {name}"
        out[name] = (pts, n, d)
    return out


def analyze_void(name, pts, n, d):
    sigma = pts_to_grid(pts, n, d)
    S = box_conv(sigma, n, d, transpose=False)
    assert np.all((S == 0) | (S == 1)), f"{name}: overlapping boxes!"
    assert int(S.sum()) == (2 ** d) * len(pts)
    V = 1 - S
    v_cnt = int(V.sum())
    # Check invBoxMap roundtrip
    sig_rec = inv_box_conv(S, n, d)
    assert np.max(np.abs(sig_rec - sigma)) < 1e-8

    # Void box-overlap histogram: how many points of x+{0,1}^d are in S (i.e. B_d^T S)
    occ = box_conv(S, n, d, transpose=True)
    occ_non_I = occ[sigma == 0]
    occ_hist = Counter(int(x) for x in occ_non_I.ravel())
    max_occ_nonI = max(occ_hist.keys())

    # 1D line counts of S and V along each axis
    line_V_mins = []
    line_S_vals = set()
    for ax in range(d):
        lS = S.sum(axis=ax)
        lV = n - lS
        line_V_mins.append(int(lV.min()))
        line_S_vals.update(int(x) for x in lS.ravel())

    # 2D slice (fixing d-2 coords) V mins
    sub2_V_mins = []
    if d >= 2:
        for axs in combinations(range(d), 2):
            other = tuple(i for i in range(d) if i not in axs)
            s2 = S.sum(axis=axs)
            sub2_V_mins.append(int((n * n - s2).min()))

    # 3D slice (fixing d-3 coords) V mins
    sub3_V_mins = []
    if d >= 3:
        for axs in combinations(range(d), 3):
            s3 = S.sum(axis=axs)
            sub3_V_mins.append(int((n ** 3 - s3).min()))

    # Connected components of V in L_infty=1 adjacency (strong product) vs L_1=1 grid adjacency (only for d<=4)
    comps_L1 = None
    comps_Linf = None
    if n ** d <= 3000:
        V_pts = [tuple(int(c) for c in x) for x in np.argwhere(V == 1)]
        V_set = set(V_pts)
        # L1
        seen = set()
        c_l1 = []
        for st in V_pts:
            if st in seen:
                continue
            q = deque([st]); seen.add(st); sz = 0
            while q:
                u = q.popleft(); sz += 1
                for ax in range(d):
                    for delta in (-1, 1):
                        v = list(u); v[ax] = (v[ax] + delta) % n; vt = tuple(v)
                        if vt in V_set and vt not in seen:
                            seen.add(vt); q.append(vt)
            c_l1.append(sz)
        comps_L1 = sorted(c_l1, reverse=True)[:10]

        # Linf (C_n^d adjacency)
        seen = set()
        c_linf = []
        deltas = list(product((-1, 0, 1), repeat=d))
        for st in V_pts:
            if st in seen:
                continue
            q = deque([st]); seen.add(st); sz = 0
            while q:
                u = q.popleft(); sz += 1
                for dl in deltas:
                    vt = tuple((u[k] + dl[k]) % n for k in range(d))
                    if vt in V_set and vt not in seen:
                        seen.add(vt); q.append(vt)
            c_linf.append(sz)
        comps_Linf = sorted(c_linf, reverse=True)[:10]

    # Void parity: sum_{x in V} (-1)^{sum x_i}? Wait sum x_i mod 2 isn't invariant mod odd n,
    # Wait: what IS invariant in Z_n^d? Convolution with {0,1}^d!!
    # Check Fourier power of V (same as S except DC!) & void minimum-weight hypercube discrepancy:
    # For each 16-box (or 2^d-box), B_d^T V = 2^d - B_d^T S.
    # Notice: what is the MINIMUM number of void corners inside ANY 2^d-box? 2^d - max(B_d^T S)
    # Wait: max_occ_nonI is max of B_d^T S over x not in I! So every box NOT centered at I has >= 2^d - max_occ_nonI void corners!
    return {
        "name": name, "n": n, "d": d, "M": len(pts), "V": v_cnt,
        "V_frac": round(v_cnt / (n ** d), 5),
        "max_occ_nonI": max_occ_nonI,
        "min_void_in_nonI_box": (2 ** d) - max_occ_nonI,
        "occ_hist_top5": sorted(occ_hist.items(), key=lambda kv: -kv[0])[:6],
        "line_S_vals": sorted(line_S_vals),
        "line_V_mins": line_V_mins,
        "sub2_V_min": min(sub2_V_mins) if sub2_V_mins else None,
        "sub3_V_min": min(sub3_V_mins) if sub3_V_mins else None,
        "comps_L1_top": comps_L1,
        "comps_Linf_top": comps_Linf,
    }


def solve_vertex_anchored_lp(n, d, a_by_k, max_k=4, anchor_zero=False, add_1d_odd_lines=False):
    """
    Solve vertex LP on C_n^d (or C_n^d \ N[0] if anchor_zero=True).
    Constraints: k-dimensional thickness-2 slabs <= a_by_k[k] (for k=1..max_k).
    Optional: add 1D full lines (thickness 1 along d-1 coords, full cycle along 1 coord) <= a_by_k[d-1] (i.e. 2 or 3)!
    """
    N = n ** d
    forb = np.zeros(N, dtype=bool)
    if anchor_zero:
        for dl in product((-1, 0, 1), repeat=d):
            pt = tuple((dl[k]) % n for k in range(d))
            forb[idx_nd(pt, n)] = True
    active = np.flatnonzero(~forb)
    vmap = np.full(N, -1, dtype=np.int32)
    vmap[active] = np.arange(len(active), dtype=np.int32)

    rows_idx = []
    rows_rhs = []
    for k in range(1, min(max_k, d) + 1):
        rhs = float(a_by_k[k])
        for axes in combinations(range(d), k):
            other = [i for i in range(d) if i not in axes]
            for starts in product(range(n), repeat=k):
                # build coordinates
                ranges = [None] * d
                for i, ax in enumerate(axes):
                    ranges[ax] = [starts[i], (starts[i] + 1) % n]
                for ax in other:
                    ranges[ax] = list(range(n))
                vs = []
                for pt in product(*ranges):
                    vi = vmap[idx_nd(pt, n)]
                    if vi >= 0:
                        vs.append(int(vi))
                if len(vs) > rhs:
                    rows_idx.append(vs)
                    rows_rhs.append(rhs)

    if add_1d_odd_lines:
        rhs1 = float(a_by_k[d - 1])  # alpha(C_n)
        for free_ax in range(d):
            fixed = [i for i in range(d) if i != free_ax]
            for coords in product(range(n), repeat=d - 1):
                vs = []
                pt = [0] * d
                for i, ax in enumerate(fixed):
                    pt[ax] = coords[i]
                for t in range(n):
                    pt[free_ax] = t
                    vi = vmap[idx_nd(pt, n)]
                    if vi >= 0:
                        vs.append(int(vi))
                if len(vs) > rhs1:
                    rows_idx.append(vs)
                    rows_rhs.append(rhs1)

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("parallel", "off")
    nc = len(active)
    h.addCols(nc, np.ones(nc), np.zeros(nc), np.ones(nc), 0,
              np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    starts, idxs = [], []
    for vs in rows_idx:
        starts.append(len(idxs))
        idxs.extend(vs)
    h.addRows(len(rows_idx), np.full(len(rows_idx), -highspy.kHighsInf),
              np.array(rows_rhs, dtype=np.float64), len(idxs),
              np.array(starts, dtype=np.int32), np.array(idxs, dtype=np.int32),
              np.ones(len(idxs), dtype=np.float64))
    h.run()
    val = float(h.getInfo().objective_function_value)
    return (1.0 + val) if anchor_zero else val


def build_orbit_system(n, d):
    """D_n wr S_d orbits of Z_n^d for exact translation-invariant Delsarte/Lovasz + motif cuts."""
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

    # Exact DFT matrix between orbit frequency xi and spatial orbit z:
    # hat{f}(xi_rep) = sum_z cos(2pi <xi_rep, z>/n) f(z) (since orbits are symmetric under -x!)
    # Let's compute K[oid_xi, oid_z] = sum_{z in orb_z} cos(2pi <xi_rep, z>/n)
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


def exact_alpha_subg(verts, n, d):
    """Exact max independent set in small subgraph verts subset Z_n^d via B&B or CP-SAT."""
    nv = len(verts)
    if nv == 0:
        return 0
    edges = []
    adj = [0] * nv
    for i in range(nv):
        p = verts[i]
        mask = 0
        for j in range(i + 1, nv):
            q = verts[j]
            if all(min((p[k] - q[k]) % n, (q[k] - p[k]) % n) <= 1 for k in range(d)):
                mask |= (1 << j)
                edges.append((i, j))
        adj[i] = mask
    if not edges:
        return nv
    if nv > 32:
        from ortools.sat.python import cp_model
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x{i}") for i in range(nv)]
        for i, j in edges:
            model.Add(xs[i] + xs[j] <= 1)
        model.Maximize(sum(xs))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        status = solver.Solve(model)
        assert status == cp_model.OPTIMAL
        return int(round(solver.ObjectiveValue()))

    # Symmetric adj for B&B
    for i in range(nv):
        for j in range(i + 1, nv):
            if (adj[i] >> j) & 1:
                adj[j] |= (1 << i)
    best = [0]
    def dfs(cand, sz):
        if sz + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if sz > best[0]:
                best[0] = sz
            return
        lsb = cand & -cand
        v = lsb.bit_length() - 1
        rest = cand ^ lsb
        dfs(rest & ~adj[v], sz + 1)
        dfs(rest, sz)

    dfs((1 << nv) - 1, 0)
    return best[0]


def run_delsarte_cuts(n, d, extra_windows):
    """
    Solve Delsarte / Lovasz theta' LP on Z_n^d (m orbits) PLUS local alpha_0(A) cuts:
      sum_{z in A} f(z) <= alpha_0(A)
    where A subset Z_n^d \ N[0] and alpha_0(A) = max IS inside A (already non-adjacent to 0).
    Also compute the optimal Lovasz primal f_Lov and seed autocorrelation f_seed!
    """
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(n, d)
    m = len(sigs)
    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0,) * d for sig in sigs], dtype=bool)

    def solve_lp(cuts):
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("parallel", "off")
        # variables: f_o >= 0, f_0 == 1, f_edge == 0
        lb = np.zeros(m, dtype=np.float64)
        ub = np.full(m, highspy.kHighsInf, dtype=np.float64)
        for o in range(m):
            if sigs[o] == (0,) * d:
                lb[o] = 1.0; ub[o] = 1.0
            elif is_edge[o]:
                lb[o] = 0.0; ub[o] = 0.0
        h.addCols(m, mults.astype(np.float64), lb, ub, 0,
                  np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)

        # Row block 1: K @ f >= 0 (m rows)
        starts, idxs, vals = [], [], []
        lo, hi = [], []
        for r in range(m):
            starts.append(len(idxs))
            for c in range(m):
                if abs(K[r, c]) > 1e-12:
                    idxs.append(c); vals.append(K[r, c])
            lo.append(0.0); hi.append(highspy.kHighsInf)

        # Row block 2: cuts sum_o coef[o] f[o] <= rhs
        for coef, rhs in cuts:
            starts.append(len(idxs))
            for c in range(m):
                if abs(coef[c]) > 1e-12:
                    idxs.append(c); vals.append(float(coef[c]))
            lo.append(-highspy.kHighsInf); hi.append(float(rhs))

        h.addRows(len(lo), np.array(lo, np.float64), np.array(hi, np.float64),
                  len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
        h.run()
        sol = h.getSolution()
        f = np.array(sol.col_value, dtype=np.float64)
        obj = float(np.dot(mults, f))
        return obj, f

    base_obj, f_lov = solve_lp([])
    # Build cuts from extra_windows
    computed_cuts = []
    cut_reports = []
    for wname, A_pts in extra_windows:
        # Remove N[0] from A_pts automatically so A is strictly non-neighbors of 0
        A_clean = list(dict.fromkeys(pt for pt in A_pts if not all(min(c, n - c) <= 1 for c in pt)))
        alpha0 = exact_alpha_subg(A_clean, n, d)
        coef = np.zeros(m, dtype=np.float64)
        for pt in A_clean:
            coef[pt_to_orb[pt]] += 1.0
        lov_lhs = float(np.dot(coef, f_lov))
        computed_cuts.append((coef, float(alpha0)))
        single_obj, _ = solve_lp([(coef, float(alpha0))])
        cut_reports.append({
            "window": wname, "|A|": len(A_clean), "alpha0": alpha0,
            "lov_lhs": round(lov_lhs, 4), "violation": round(lov_lhs - alpha0, 4),
            "single_cut_LP": round(single_obj, 5),
        })

    all_obj, f_all = solve_lp(computed_cuts)
    return {
        "n": n, "d": d, "base_Delsarte_Lovasz": round(base_obj, 6),
        "all_cuts_LP": round(all_obj, 6),
        "cuts": cut_reports,
    }


def main():
    seeds = load_seeds()
    print("=== 1. VOID GEOMETRY & BOX OCCUPANCY ===")
    void_res = {}
    for k in list(seeds.keys()):
        pts, n, d = seeds[k]
        res = analyze_void(k, pts, n, d)
        void_res[k] = res
        print(f"  {k:12s}: M={res['M']:3d} | V={res['V']:4d} ({100*res['V_frac']:.2f}%) | max_occ_nonI={res['max_occ_nonI']:2d}/{2**d} (min_void_box={res['min_void_in_nonI_box']}) | lineS={res['line_S_vals']} | sub2V_min={res['sub2_V_min']} | sub3V_min={res['sub3_V_min']}")
        if res["comps_L1_top"] is not None:
            print(f"    comps_L1={res['comps_L1_top']} | comps_Linf={res['comps_Linf_top']}")

    print("\n=== 2. UNANCHORED VS SINGLE-VERTEX-ANCHORED (0 in I) LP ON C5^4 VS C7^4 ===")
    a_c5 = {1: 10, 2: 5, 3: 2, 4: 1}  # wait: k-thick slab in C5^4 fixes k coords to {0,1} -> remaining 4-k coords give alpha(C5^{4-k}): 10, 5, 2, 1!
    a_c7 = {1: 33, 2: 10, 3: 3, 4: 1}
    lp_comp = {}
    for label, n, a_map in [("C5^4", 5, a_c5), ("C7^4", 7, a_c7)]:
        res = {}
        for anc in (False, True):
            for mk in (1, 2, 3, 4):
                v = solve_vertex_anchored_lp(n, 4, a_map, max_k=mk, anchor_zero=anc, add_1d_odd_lines=False)
                v_line = solve_vertex_anchored_lp(n, 4, a_map, max_k=mk, anchor_zero=anc, add_1d_odd_lines=True)
                res[f"anc={anc}_k<={mk}"] = round(v, 5)
                res[f"anc={anc}_k<={mk}+1Dlines"] = round(v_line, 5)
        lp_comp[label] = res
        print(f"  {label}: {res}")

    print("\n=== 3. DELSARTE/LOVASZ + EXACT alpha_0(A) MOTIF CUTS (C5^4 vs C7^4) ===")
    # Define geometric test windows A around 0 for n=5 and n=7 (d=4)
    def make_windows(n, d=4):
        wins = []
        # W1: 1D line along axis 0: (t, 0, 0, 0)
        wins.append(("1D_axis_line", [(t, 0, 0, 0) for t in range(n)]))
        # W2: 1D axis + 1-shift: {0,1} x Z_n x {0} x {0}? Better: {0} x Z_n x {0} x {0} covered, try {0,1}x{2..n-2}x{0}x{0}
        wins.append(("1D_2thick_strip_d2", [(a, b, 0, 0) for a in (0, 1) for b in range(n)]))
        # W3: 2D subtorus Z_n^2 x {0}^2
        wins.append(("2D_subtorus", [(a, b, 0, 0) for a in range(n) for b in range(n)]))
        # W4: 2D box-slice {0} x {0} x {0..3} x {0..3}? Wait: test {0,1,2}^2 x {0,1}^2 around 0 (small 3x3x2x2!)
        wins.append(("box_3x3x2x2_sym", [
            (a % n, b % n, c % n, e % n)
            for a in (-1, 0, 1, 2) for b in (-1, 0, 1, 2) for c in (0, 1) for e in (0, 1)
        ]))
        # W5: cross-shell {0, +-2}^4 (only coordinates in {0, 2, n-2}!)
        wins.append(("cube_0_pm2", list(product([0, 2, n - 2], repeat=4))))
        # W6: 2-coord {0,2,n-2}^2 x {0,1}^2
        wins.append(("slab_pm2_x_box", list(product([0, 2, n - 2], [0, 2, n - 2], [0, 1], [0, 1]))))
        # W7: Lee-distance-2 star: sum_{k} |x_k| <= 4 with max <= 2? Wait: try {x : max |x_k| <= 2} (5^4 = 625, too big for exact B&B).
        # Instead try {x : sum (x_k != 0) <= 2 and |x_k| in {0,2}} (all weight-<=2 vectors in {0,+-2}^4 -> 1 + 8 + 24 = 33 verts)
        w2_pm2 = []
        for pt in product([0, 2, n - 2], repeat=4):
            if sum(1 for c in pt if c != 0) <= 2:
                w2_pm2.append(pt)
        wins.append(("wt<=2_in_pm2", w2_pm2))
        # W8: {0, 2, 3, n-3, n-2} along 2 coords: e.g. {0} x {0} x Z_n x Z_n? Wait already W3! What about {0,1} x Z_n x Z_n x {0}?
        # Wait: {0,1} x Z_7 x Z_7 x {0} has 98 verts -> too big for naive bitset B&B (>64). Keep |A_clean| <= 55!
        # W8: {0,1} x {0} x Z_n x {0,2,3} (up to 42 verts)
        wins.append(("2x1xZn_x_023", [(a, 0, c, e % n) for a in (0, 1) for c in range(n) for e in (0, 2, 3)]))
        # W9: 3-coord +-2 plus 1-coord full: {0,2,n-2}^3 x {0} (27 verts, 26 non-N[0])
        wins.append(("3D_0_pm2", [(a, b, c, 0) for a, b, c in product([0, 2, n - 2], repeat=3)]))
        # W10: {0, +-2, +-3}^2 x {0}^2 for n=7 (full Z_7^2 is 49 -> A_clean is 40 verts!)
        return wins

    del_c5 = run_delsarte_cuts(5, 4, make_windows(5, 4))
    del_c7 = run_delsarte_cuts(7, 4, make_windows(7, 4))
    print(f"  C5^4 Delsarte base={del_c5['base_Delsarte_Lovasz']} -> with all cuts={del_c5['all_cuts_LP']}")
    for cr in del_c5["cuts"]:
        print(f"    {cr}")
    print(f"  C7^4 Delsarte base={del_c7['base_Delsarte_Lovasz']} -> with all cuts={del_c7['all_cuts_LP']}")
    for cr in del_c7["cuts"]:
        print(f"    {cr}")

    out = {"void": void_res, "lp_comp": lp_comp, "delsarte_c5": del_c5, "delsarte_c7": del_c7}
    with open(os.path.join(OUTDIR, "c1_forensics.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved c1_forensics.json")


if __name__ == "__main__":
    main()
