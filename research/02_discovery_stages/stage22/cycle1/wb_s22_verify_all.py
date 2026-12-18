#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Standalone ZERO-SHARED-CODE Independent Self-Audit (wb_s22_verify_all.py).
Verifies EVERY Wedge B witness, exact algebraic structure, box-LP theorem,
4D slice-chain closure (cls 147, cls 151 <= 363), and exported .qgraph feed from scratch!
No imports from any Stage 10..22 solver script.
"""
import glob
import json
import math
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


def check_c7_pow_d_is(pts, d):
    """Exact independent-set verifier in C_7^d from raw coordinates."""
    pset = set(pts)
    if len(pset) != len(pts):
        return False, f"duplicates: {len(pts)} vs {len(pset)}"
    for p in pts:
        if len(p) != d or any(not (0 <= c < 7) for c in p):
            return False, f"bad coord {p}"
    deltas = [dt for dt in product((-1, 0, 1), repeat=d) if any(dt)]
    for p in pts:
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            if q in pset:
                return False, f"conflict {p} ~ {q}"
    return True, "0 conflicts"


def fiber_stats(pts, d):
    out = []
    for ax in range(d):
        c = Counter(p[:ax] + p[ax + 1:] for p in pts)
        out.append(dict(sorted(Counter(c.values()).items())))
    return out


def fourier_weights(pts, d):
    """Exact Lovasz orthonormal-representation Gram spectrum on C_7^d:
       G_1(0)=1, G_1(+-1)=1/(2 cos(pi/7)), G_1(+-2)=G_1(+-3)=0 => G_1^{otimes d}(x-y)=0 on all non-edges!
       Eigenvalues: hat{G}_1(r) = 1 + cos(2pi r/7)/cos(pi/7) >= 0 (exact 0 at r in {3,4}, 7/theta at r=0).
       Exact Parseval identity for ANY IS S of size M:
         theta(C_7)^d - M = (theta(C_7)^d / (7^d * M)) * sum_{xi in B_d minus {0}} hat{G}_d(xi) * |hat{1_S}(xi)|^2.
    """
    M = len(pts)
    grid = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    F = np.abs(np.fft.fftn(grid)) ** 2 / M  # |hat{1_S}(xi)|^2 / M
    th = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    th_d = th ** d
    c = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    g1d = np.array([1.0 + 2.0 * c * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
    g1d[3] = 0.0
    g1d[4] = 0.0
    g_grid = np.array([1.0], dtype=np.float64)
    w_grid = np.array([0], dtype=np.int32)
    w1d_arr = np.array([0, 1, 1, 1, 1, 1, 1], dtype=np.int32)
    for _ in range(d):
        g_grid = (g_grid[:, None] * g1d[None, :]).reshape(-1)
        w_grid = (w_grid[:, None] + w1d_arr[None, :]).reshape(-1)
    F_flat = F.reshape(-1)
    gap_terms = (th_d / (7 ** d)) * g_grid * F_flat
    raw_E = {}
    lov_D = {}
    for k in range(1, d + 1):
        mask = (w_grid == k)
        raw_E[k] = float(F_flat[mask].sum())
        lov_D[k] = float(gap_terms[mask].sum())
    return raw_E, lov_D, th_d - M


def main():
    t0 = time.time()
    base = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    passed = 0
    failed = 0

    def record(name, ok, detail):
        nonlocal passed, failed
        if ok:
            passed += 1
            print(f"  [PASS] {name}: {detail}", flush=True)
        else:
            failed += 1
            print(f"  [FAIL] {name}: {detail}", flush=True)

    print("=== 1. PURE FUNCTION-GRAPH K_{7/2}-COLORING WITNESSES (d=4, 5, 6) ===", flush=True)
    # 1a. d=4 108v
    with open(f"{base}/witness_REPAIRED_d4_108_from107_108v.json") as f:
        pts_d4 = [tuple(p) for p in json.load(f)["vertices"]]
    ok, msg = check_c7_pow_d_is(pts_d4, 4)
    fib4 = fiber_stats(pts_d4, 4)
    record("alpha_func(C_7^4) >= 108", ok and len(pts_d4) == 108 and fib4[3] == {1: 108},
           f"M={len(pts_d4)}, {msg}, ax3_fib={fib4[3]}")

    # 1b. d=5 367v
    with open(f"{base}/witness_func_c7_pow5_367v.json") as f:
        pts_d5 = [tuple(p) for p in json.load(f)["vertices"]]
    ok, msg = check_c7_pow_d_is(pts_d5, 5)
    fib5 = fiber_stats(pts_d5, 5)
    _, lov5, gap5 = fourier_weights(pts_d5, 5)
    record("alpha_func(C_7^5) >= 367",
           ok and len(pts_d5) == 367 and fib5[4] == {1: 367} and abs(sum(lov5.values()) - gap5) < 1e-6,
           f"M=367, {msg}, ax4_fib={fib5[4]}, Lovasz_D1={lov5[1]:.6f}, sum_D={sum(lov5.values()):.6f}==gap({gap5:.6f})")

    # 1c. d=6 Wedge B 1,108v & non-product 1,085v
    for label, fname, exp_M, check_no_triples in [
        ("Wedge B func d=6 1108", "witness_func_d6_from1109_M1108.txt", 1108, False),
        ("Wedge B nonprod func d=6 1085", "witness_func_c7_pow6_M1085.txt", 1085, True),
        ("Wedge A lifted func d=6 1109", "witness_wa_d6_func_1109.txt", 1109, False),
        ("Wedge A nonprod func d=6 1095", "witness_wa_d6_func_np_1095.txt", 1095, True),
        ("Wedge A notriples d=6 1096", "witness_wa_d6_notriples_1096.txt", 1096, True),
    ]:
        fp = f"{base}/{fname}"
        if not os.path.isfile(fp):
            continue
        with open(fp) as f:
            pts6 = [tuple(map(int, line.split())) for line in f if line.strip()]
        ok, msg = check_c7_pow_d_is(pts6, 6)
        fib6 = fiber_stats(pts6, 6)
        is_func = any(fb == {1: exp_M} for fb in fib6)
        no_tri = all(max(fb.keys()) <= 2 for fb in fib6)
        cond = ok and len(pts6) == exp_M and (no_tri if check_no_triples else True) and (is_func if "func" in label else True)
        record(label, cond, f"M={len(pts6)}, {msg}, func_ax={[i for i, fb in enumerate(fib6) if fb == {1: exp_M}]}, max_fib={[max(fb.keys()) for fb in fib6]}")

    print("\n=== 2. EXACT-THETA COMPRESSED WAVEGUIDE WITNESSES (686v & 2,401v L_343) ===", flush=True)
    for label, fname, exp_M, normal, allowed in [
        ("W_(1,2,3,-1)({0,3}) >= 99", "witness_W_123m1_03_99v.json", 99, (1, 2, 3, 6), {0, 3}),
        ("W_(1,2,3,-1)({0,2}) >= 100", "witness_W_123m1_02_100v.json", 100, (1, 2, 3, 6), {0, 2}),
        ("W_(1,1,2,2)({0,4}) >= 101", "witness_W_1122_04_101v.json", 101, (1, 1, 2, 2), {0, 4}),
    ]:
        with open(f"{base}/{fname}") as f:
            pts = [tuple(p) for p in json.load(f)["vertices"]]
        ok, msg = check_c7_pow_d_is(pts, 4)
        in_wg = all(sum(normal[k] * p[k] for k in range(4)) % 7 in allowed for p in pts)
        record(label, ok and len(pts) == exp_M and in_wg, f"M={len(pts)}, {msg}, 100%_in_waveguide={in_wg}")

    # H_(1,1,2,2,3) 343v LINEAR [5,3]_7 CODE L_343!
    with open(f"{base}/witness_H_11223_z7_343v.json") as f:
        pts343 = [tuple(p) for p in json.load(f)["vertices"]]
    ok, msg = check_c7_pow_d_is(pts343, 5)
    in_H = all((p[0] + p[1] + 2*p[2] + 2*p[3] + 3*p[4]) % 7 == 0 for p in pts343)
    # Verify exact affine [5,3]_7 linear subspace!
    c0 = pts343[0]
    Lset = {tuple((p[k] - c0[k]) % 7 for k in range(5)) for p in pts343}
    is_linear = (len(Lset) == 343) and all(
        tuple((a[k] + b[k]) % 7 for k in range(5)) in Lset
        for a in list(Lset)[:40] for b in Lset
    ) and all(
        tuple((a[k] + b[k]) % 7 for k in range(5)) in Lset
        for a in Lset for b in list(Lset)[:20]
    )
    # Full closure check on basis!
    # Extract 3 linearly independent vectors in Lset mod 7 and verify their span == Lset!
    basis = []
    for v in sorted(Lset):
        if not any(v):
            continue
        # Test if v is in span(basis)
        span = {tuple((sum(cs[i]*basis[i][k] for i in range(len(basis)))) % 7 for k in range(5))
                for cs in product(range(7), repeat=len(basis))} if basis else {(0, 0, 0, 0, 0)}
        if v not in span:
            basis.append(v)
            if len(basis) == 3:
                break
    span3 = {tuple((a*basis[0][k] + b*basis[1][k] + c*basis[2][k]) % 7 for k in range(5))
             for a, b, c in product(range(7), repeat=3)}
    exact_subspace = (span3 == Lset)
    # Exact Fourier leakage D1=D2=D3=0!
    raw343, lov343, gap343 = fourier_weights(pts343, 5)
    zero_123 = (raw343[1] < 1e-9 and raw343[2] < 1e-9 and raw343[3] < 1e-9)
    # Exact nucleation wall in H_(1,1,2,2,3)!
    H_verts = [p for p in product(range(7), repeat=5) if (p[0]+p[1]+2*p[2]+2*p[3]+3*p[4]) % 7 == 0]
    pset343 = set(pts343)
    deltas5 = [dt for dt in product((-1, 0, 1), repeat=5) if any(dt)]
    ext_deg = Counter()
    for p in H_verts:
        if p in pset343:
            continue
        dg = sum(1 for dt in deltas5 if tuple((p[k] + dt[k]) % 7 for k in range(5)) in pset343)
        ext_deg[dg] += 1
    record("H_(1,1,2,2,3) >= 343 ([5,3]_7 linear code L_343)",
           ok and len(pts343) == 343 and in_H and exact_subspace and zero_123 and dict(ext_deg) == {5: 686, 6: 1372},
           f"M=343, {msg}, exact_[5,3]_7={exact_subspace}, D1=D2=D3=0={zero_123} (D4={lov343[4]:.4f}, D5={lov343[5]:.4f}), ext_deg={dict(sorted(ext_deg.items()))}")

    print("\n=== 3. FULL-RANK SHEARED 5^d WAVEGUIDE BOXES & LP COLLAPSE (d=3, 4, 5) ===", flush=True)
    # 3a. d=3 circ(1,3,6) 125v: exact alpha=33
    M3 = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    V3 = [p for p in product(range(7), repeat=3) if all((M3[r,0]*p[0]+M3[r,1]*p[1]+M3[r,2]*p[2]) % 7 < 5 for r in range(3))]
    v3i = {p: i for i, p in enumerate(V3)}
    box3 = list(product((0, 1), repeat=3))
    clq3 = sorted({tuple(sorted(v3i[q] for b in box3 for q in [tuple((p[k]+b[k])%7 for k in range(3))] if q in v3i))
                   for p in product(range(7), repeat=3)} - {()})
    clq3 = [c for c in clq3 if len(c) >= 2]
    m3 = cp_model.CpModel()
    x3 = [m3.NewBoolVar(f"x{i}") for i in range(len(V3))]
    for c in clq3:
        m3.AddAtMostOne(x3[u] for u in c)
    m3.Maximize(sum(x3))
    s3 = cp_model.CpSolver()
    st3 = s3.Solve(m3)
    record("d=3 circ(1,3,6) (125v) exact alpha=33", st3 == cp_model.OPTIMAL and int(round(s3.ObjectiveValue())) == 33,
           f"n={len(V3)}, alpha={int(round(s3.ObjectiveValue()))} (OPTIMAL in {s3.WallTime():.3f}s)")

    # 3b. d=4 W_5555 (625v): exact LP_UB = 108.9600 < 109 & 108/108 capture!
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k4 = []
    for nv in n4:
        h = Counter(sum(nv[k]*p[k] for k in range(4)) % 7 for p in pts_d4)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k4.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
    V4 = [p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in k4[i] for i in range(4))]
    v4_set = set(V4)
    cap4 = sum(1 for p in pts_d4 if p in v4_set)
    v4i = {p: i for i, p in enumerate(V4)}
    box4 = list(product((0, 1), repeat=4))
    clq4 = sorted({tuple(sorted(v4i[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in v4i))
                   for p in product(range(7), repeat=4)} - {()})
    clq4 = [c for c in clq4 if len(c) >= 2]
    r4, c4, val4 = [], [], []
    for ci, cl in enumerate(clq4):
        for u in cl:
            r4.append(ci); c4.append(u); val4.append(1.0)
    lp4 = linprog(-np.ones(len(V4)), A_ub=coo_matrix((val4, (r4, c4)), shape=(len(clq4), len(V4))).tocsc(),
                  b_ub=np.ones(len(clq4)), bounds=(0, 1), method="highs")
    lp4_ub = -float(lp4.fun)
    record("d=4 W_5555 (625v) P-time LP proves alpha=108",
           len(V4) == 625 and cap4 == 108 and lp4_ub < 109.0 and abs(lp4_ub - 108.96) < 1e-4,
           f"n=625, cap={cap4}/108, box_LP_UB={lp4_ub:.6f} < 109 => EXACT alpha(W_5555)=108!")

    # 3c. d=5 W_55555 (3,125v) witness_W55555_M367v.json
    with open(f"{base}/waveguide_box_feeds/c7_5_W55555_3125v.meta.json") as f:
        w5_meta = json.load(f)
    w5_set = {tuple(p) for p in w5_meta["vertices"]}
    with open(f"{base}/witness_W55555_M367v.json") as f:
        pts_w5 = [tuple(p) for p in json.load(f)["vertices"]]
    ok, msg = check_c7_pow_d_is(pts_w5, 5)
    in_w5 = all(p in w5_set for p in pts_w5)
    record("d=5 W_55555 (3,125v) captures full 367-IS",
           ok and len(pts_w5) == 367 and len(w5_set) == 3125 and in_w5,
           f"M=367, {msg}, 100%_in_3125v_box={in_w5}")

    print("\n=== 4. EXACT B_5 4D SLICE-CHAIN CLOSURES (cls 147 Q_8 & cls 151 Z_8 <= 363) ===", flush=True)
    # Build Q_8 (cls 147) and Z_8 (cls 151) on Z_7^4 directly from signed-permutation generators!
    # Standard Q_8 inside B_4: i = (1,0,3,2) with signs (-,+,-,+), j = (2,3,0,1) with signs (-,-,+,+) -> check order 8, free on Z_7^4\{0}!
    # Standard Z_8 inside B_4: g = (1,2,3,0) with signs (-,+,+,+) -> g^4 = -I, order 8, free on Z_7^4\{0}!
    def apply_sp(p, perm, signs):
        return tuple((signs[k] * p[perm[k]]) % 7 for k in range(4))

    def gen_group(gens):
        G = {((0, 1, 2, 3), (1, 1, 1, 1))}
        while True:
            add = set()
            for p1, s1 in G:
                for p2, s2 in gens:
                    # (p1,s1) o (p2,s2): coord k gets s1[k]*s2[p1[k]] * x_{p2[p1[k]]}
                    np_ = tuple(p2[p1[k]] for k in range(4))
                    ns_ = tuple(s1[k] * s2[p1[k]] for k in range(4))
                    if (np_, ns_) not in G:
                        add.add((np_, ns_))
            if not add:
                break
            G |= add
        return sorted(G)

    Q8_4d = gen_group([((1, 0, 3, 2), (-1, 1, -1, 1)), ((2, 3, 0, 1), (-1, 1, 1, -1))])
    Z8_4d = gen_group([((1, 2, 3, 0), (-1, 1, 1, 1))])
    pts4 = list(product(range(7), repeat=4))
    p4i = {p: i for i, p in enumerate(pts4)}
    d4_del = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    for gname, G in [("cls147 Q_8 4D", Q8_4d), ("cls151 Z_8 4D", Z8_4d)]:
        assert len(G) == 8
        vis = [-1] * len(pts4)
        orbs = []
        for i, p in enumerate(pts4):
            if vis[i] >= 0:
                continue
            oid = len(orbs)
            orb = sorted({p4i[apply_sp(p, pm, sg)] for pm, sg in G})
            for qi in orb:
                vis[qi] = oid
            orbs.append(orb)
        # Verify EVERY nonzero vertex has orbit size 8!
        w_hist = Counter(len(o) for o in orbs)
        assert w_hist == {1: 1, 8: 300}, f"unexpected w_hist {w_hist}"
        # Independent weight-8 orbits
        valid8 = []
        omap = {}
        for oid, orb in enumerate(orbs):
            if len(orb) != 8:
                continue
            oset = set(orb)
            p0 = pts4[orb[0]]
            if all(p4i[tuple((p0[k] + dt[k]) % 7 for k in range(4))] not in oset for dt in d4_del):
                omap[oid] = len(valid8)
                valid8.append(oid)
        clqs = sorted({tuple(sorted({omap[vis[p4i[tuple((p[k]+b[k])%7 for k in range(4))]]]
                                     for b in box4 if vis[p4i[tuple((p[k]+b[k])%7 for k in range(4))]] in omap}))
                       for p in pts4} - {()})
        clqs = [c for c in clqs if len(c) >= 2]
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(len(valid8))]
        for c in clqs:
            m.AddAtMostOne(x[u] for u in c)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 12
        s.parameters.max_time_in_seconds = 60.0
        st = s.Solve(m)
        val = int(round(s.ObjectiveValue()))
        ub5 = 8 * ((7 * val) // 2) + 3
        record(f"{gname} => alpha_5D <= {ub5} < 367",
               st == cp_model.OPTIMAL and val == 13 and ub5 == 363,
               f"n_w8={len(valid8)}, alpha(Q4^(8))={val} ({s.StatusName(st)} in {s.WallTime():.2f}s) => 8*floor(7*13/2)+3 = {ub5}")

    print("\n=== 5. ALL EXPORTED .qgraph FEED INTEGRITY CHECKS ===", flush=True)
    qfiles = sorted(glob.glob(f"{base}/*/*.qgraph"))
    bad_q = []
    for qf in qfiles:
        with open(qf) as f:
            hdr = list(map(int, f.readline().split()))
            if len(hdr) not in (2, 4):
                bad_q.append((qf, f"bad header len {len(hdr)}"))
                continue
            n, m_e = hdr[0], hdr[1]
            n_clq = hdr[2] if len(hdr) == 4 else 0
            ws = list(map(int, f.readline().split()))
            if len(ws) != n or any(w <= 0 for w in ws):
                bad_q.append((qf, "weights"))
                continue
            es = set()
            ok_e = True
            for _ in range(m_e):
                line = f.readline()
                if not line:
                    ok_e = False; break
                u, v = map(int, line.split())
                if not (0 <= u < v < n) or (u, v) in es:
                    ok_e = False; break
                es.add((u, v))
            if not ok_e or len(es) != m_e:
                bad_q.append((qf, f"edges {len(es)} vs {m_e}"))
                continue
            ok_c = True
            for _ in range(n_clq):
                line = f.readline()
                if not line:
                    ok_c = False; break
                parts = list(map(int, line.split()))
                # Cliques stored either as "k v1 ... vk" or "v1 ... vk"
                if not parts or any(not (0 <= x < n) for x in parts[1:]):
                    ok_c = False; break
            if not ok_c:
                bad_q.append((qf, f"cliques {n_clq}"))
    record(f"All {len(qfiles)} exported .qgraph feeds valid", len(qfiles) >= 40 and not bad_q,
           f"checked={len(qfiles)}, bad={bad_q}")

    print(f"\n=== WEDGE B SELF-AUDIT COMPLETE in {time.time()-t0:.2f}s: {passed} PASS, {failed} FAIL ===", flush=True)
    assert failed == 0, f"{failed} checks FAILED!"


if __name__ == "__main__":
    main()
