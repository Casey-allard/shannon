#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B:
Standalone ZERO-SHARED-CODE Independent Self-Audit (wb_c2_verify_all.py).
Verifies EVERY Cycle 2 Wedge B witness, clique cover certificate, waveguide capture,
QRHO5 orbit count, exact C_5 ⊠ W_L = 68, unique M=108 profile, and all exported .qgraph feeds from scratch!
"""
import glob
import json
import math
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def verify_is_torus(pts, d):
    pset = set(pts)
    if len(pset) != len(pts):
        return False, "duplicates"
    for p in pts:
        if len(p) != d or any(not (0 <= c < 7) for c in p):
            return False, f"bad coord {p}"
    arr = np.array(pts, dtype=np.int32)
    M = len(arr)
    for s in range(0, M, 256):
        sub = arr[s:s + 256]
        df = np.minimum((sub[:, None, :] - arr[None, :, :]) % 7, (arr[None, :, :] - sub[:, None, :]) % 7)
        li = df.max(axis=2)
        for i in range(len(sub)):
            li[i, s + i] = 9
        if int(li.min()) < 2:
            return False, "conflict!"
    return True, "0 conflicts"


def verify_clique_cover(V_coords, cover, d):
    """Independently verify that `cover` covers 100% of V_coords and every element of `cover` is a clique in C_7^d."""
    n = len(V_coords)
    covered = set()
    for cl in cover:
        if not cl:
            return False, "empty clique"
        for i in range(len(cl)):
            u = cl[i]
            if not (0 <= u < n):
                return False, f"bad vertex {u}"
            covered.add(u)
            pu = V_coords[u]
            for j in range(i + 1, len(cl)):
                pv = V_coords[cl[j]]
                if any(min((pu[k] - pv[k]) % 7, (pv[k] - pu[k]) % 7) >= 2 for k in range(d)):
                    return False, f"non-edge inside clique: {pu}, {pv}"
    if len(covered) != n:
        return False, f"covered {len(covered)}/{n}"
    return True, f"{len(cover)} valid cliques cover all {n} vertices"


def main():
    t0 = time.time()
    c1_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    passed = 0
    failed = 0
    results = []

    def record(name, ok, detail):
        nonlocal passed, failed
        if ok:
            passed += 1
            print(f"  [PASS] {name}: {detail}", flush=True)
        else:
            failed += 1
            print(f"  [FAIL] {name}: {detail}", flush=True)
        results.append({"check": name, "pass": bool(ok), "detail": detail})

    print("=== 1. PRIMAL WITNESSES & PURE K_{7/2} FUNCTION-GRAPH d=7 SEED ===", flush=True)
    # 1a. d=7 pure function-graph seed M=3,646
    with open(f"{c2_dir}/feeds/seed_d7_func_k72_M3646.txt") as f:
        pts7 = [tuple(map(int, line.split())) for line in f if line.strip()]
    ok7, msg7 = verify_is_torus(pts7, 7)
    fib7 = Counter(p[:6] for p in pts7)
    record("d=7 pure K_{7/2} func seed M=3,646",
           ok7 and len(pts7) == 3646 and len(fib7) == 3646 and max(fib7.values()) == 1,
           f"M={len(pts7)}, {msg7}, ax6_singletons={len(fib7)}/3646")

    # 1b. Cold 1,090-IS (> 33^2 = 1,089!) inside W_L ⊠ W_L!
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    W_L = [p for p in product(range(7), repeat=3) if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 < 5 for r in range(3))]
    W_L_set = set(W_L)
    with open(f"{c2_dir}/witness_WL_x_WL_cold_M1090.txt") as f:
        pts1090 = [tuple(map(int, line.split())) for line in f if line.strip()]
    ok6, msg6 = verify_is_torus(pts1090, 6)
    in_wl2 = all((p[:3] in W_L_set) and (p[3:] in W_L_set) for p in pts1090)
    record("W_L ⊠ W_L supermultiplicativity >= 1,090 > 33^2",
           ok6 and len(pts1090) == 1090 and in_wl2,
           f"M=1090, {msg6}, 100%_in_WLxWL={in_wl2}")

    print("\n=== 2. SHEARED-BOX C_5-SYNERGY COLLAPSE CERTIFICATES (bar_chi & alpha(C_5 ⊠ W_L)) ===", flush=True)
    with open(f"{c2_dir}/wb_c2_b2_barchi_covers.json") as f:
        bc = json.load(f)

    # 2a. W_L 35-clique cover => alpha(C_5 ⊠ W_L) <= 70
    ok_wl_cc, msg_wl_cc = verify_clique_cover(W_L, bc["W_L"]["cover"], 3)
    record("W_L exact 35-clique cover => alpha(C_5 ⊠ W_L) <= 70",
           ok_wl_cc and len(bc["W_L"]["cover"]) == 35, msg_wl_cc)

    # 2b. Exact alpha(C_5 ⊠ W_L) = 68 via standalone CP-SAT!
    wli = {p: i for i, p in enumerate(W_L)}
    box3 = list(product((0, 1), repeat=3))
    clq_wl = sorted({tuple(sorted(wli[q] for b in box3 for q in [tuple((p[k]+b[k])%7 for k in range(3))] if q in wli))
                     for p in product(range(7), repeat=3)} - {()})
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{c}_{i}") for c in range(5) for i in range(125)]
    for c in range(5):
        c1 = (c + 1) % 5
        for cl in clq_wl:
            if len(cl) >= 2:
                m.AddAtMostOne([x[c * 125 + u] for u in cl] + [x[c1 * 125 + u] for u in cl])
        for i in range(125):
            m.Add(x[c * 125 + i] + x[c1 * 125 + i] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = 20.0
    st = s.Solve(m)
    val_c5wl = int(round(s.ObjectiveValue()))
    record("Exact alpha(C_5 ⊠ W_L) = 68 (OPTIMAL)",
           st == cp_model.OPTIMAL and val_c5wl == 68,
           f"alpha={val_c5wl} ({s.StatusName(st)} in {s.WallTime():.2f}s, > 2*33=66, <= 2*35=70)")

    # 2c. W_5555 exact 110-clique cover => alpha(C_5 ⊠ W_5555) <= 220 << 247!
    with open(f"{c1_dir}/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k5 = []
    for nv in n4:
        h = Counter(sum(nv[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k5.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
    V4 = [p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in k5[i] for i in range(4))]
    ok_w4_cc, msg_w4_cc = verify_clique_cover(V4, bc["d4_W5555_625v"]["cover"], 4)
    record("W_5555 exact 110-clique cover => alpha(C_5 ⊠ W_5555) <= 220",
           ok_w4_cc and len(bc["d4_W5555_625v"]["cover"]) == 110, msg_w4_cc)

    print("\n=== 3. PG(5,7)/PG(6,7) WAVEGUIDE CAPTURES, QRHO5 & 686v M=108 PROFILE ===", flush=True)
    # 3a. 2-plane K_{7/2}-compatible waveguide capture on 1,107 & 1,106
    def load_txt(p):
        with open(p) as f: return [tuple(map(int, line.split())) for line in f if line.strip()]
    p1107 = load_txt(f"{c1_dir}/witness_wa_d6_1107.txt")
    p1106 = load_txt(f"{c1_dir}/witness_wa_d6_notriples_1106.txt")
    c1107 = sum(1 for p in p1107 if ((p[0]+4*p[1]+6*p[3])%7 in {0,1,2,5,6}) and ((p[0]+p[1]+4*p[3])%7 in {0,1,2,3,4}))
    c1106 = sum(1 for p in p1106 if ((p[0]+4*p[1]+6*p[3])%7 in {0,1,2,5,6}) and ((p[0]+p[1]+4*p[3])%7 in {0,1,2,3,4}))
    p3686 = load_txt("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt")
    c3686 = sum(1 for p in p3686 if (p[5] + 3*p[6]) % 7 in {1, 2, 3, 4, 5})
    record("PG(5,7) 2-plane & PG(6,7) 1-plane waveguide captures",
           c1107 == 1095 and c1106 == 1094 and c3686 == 3662,
           f"1107:{c1107}/1107 (98.9%), 1106:{c1106}/1106 (98.9%), d7_3686:{c3686}/3686 (99.35%)")

    # 3b. Exact QRHO5 loop-free orbit count
    pts5 = np.array(list(product(range(7), repeat=5)), dtype=np.int32)
    rho5 = np.roll(pts5, -1, axis=1)
    n_qrho = int(np.any(np.minimum((pts5 - rho5) % 7, (rho5 - pts5) % 7) >= 2, axis=1).sum())
    record("QRHO5 exact loop-free orbit count = 16,450", n_qrho == 16450, f"valid={n_qrho}, pruned={16807-n_qrho}")

    # 3c. W_{(1,2,3,-1)}({0,3}) exact 2-band(ax=2)=31 OPT & unique M=108 dihedral profile!
    W686 = [p for p in product(range(7), repeat=4) if (p[0]+2*p[1]+3*p[2]-p[3]) % 7 in (0, 3)]
    sub2 = [p for p in W686 if p[2] < 2]
    s2i = {p: i for i, p in enumerate(sub2)}
    box4 = list(product((0, 1), repeat=4))
    clq2 = sorted({tuple(sorted(s2i[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in s2i))
                   for p in product(range(7), repeat=4)} - {()})
    m2 = cp_model.CpModel()
    x2 = [m2.NewBoolVar(f"x{i}") for i in range(len(sub2))]
    for c in clq2:
        if len(c) >= 2: m2.AddAtMostOne(x2[u] for u in c)
    m2.Maximize(sum(x2))
    s2 = cp_model.CpSolver()
    s2.parameters.num_search_workers = 8
    st2 = s2.Solve(m2)
    b2_val = int(round(s2.ObjectiveValue()))
    # Verify M=108 unique profile under s_t + s_{t+1} <= 31:
    profs108 = set()
    for pr in product(range(15, 17), repeat=7):
        if sum(pr) == 108 and all(pr[t] + pr[(t+1)%7] <= 31 for t in range(7)):
            cands = [tuple(pr[(t+sh)%7] for t in range(7)) for sh in range(7)]
            cands += [c[::-1] for c in cands]
            profs108.add(max(cands))
    record("W_(1,2,3,-1)({0,3}) 2-band(ax=2)=31 OPT => unique M=108 profile",
           st2 == cp_model.OPTIMAL and b2_val == 31 and profs108 == {(16, 15, 16, 15, 16, 15, 15)},
           f"b2={b2_val} (OPT in {s2.WallTime():.2f}s), unique_M108_profiles={profs108}")

    print("\n=== 4. ALL EXPORTED CYCLE 2 .qgraph FEED INTEGRITY CHECKS ===", flush=True)
    qfiles = sorted(glob.glob(f"{c2_dir}/feeds/*.qgraph"))
    bad_q = []
    for qf in qfiles:
        with open(qf) as f:
            hdr = list(map(int, f.readline().split()))
            if len(hdr) != 4:
                bad_q.append((qf, f"hdr {hdr}")); continue
            n, me, nc, _ = hdr
            ws = list(map(int, f.readline().split()))
            if len(ws) != n or any(w <= 0 for w in ws):
                bad_q.append((qf, "weights")); continue
            ec = 0
            ok_e = True
            for _ in range(me):
                line = f.readline()
                if not line: ok_e = False; break
                u, v = map(int, line.split())
                if not (0 <= u < v < n): ok_e = False; break
                ec += 1
            if not ok_e or ec != me:
                bad_q.append((qf, f"edges {ec}/{me}"))
    record(f"All {len(qfiles)} exported Cycle 2 .qgraph feeds valid",
           len(qfiles) >= 9 and not bad_q, f"checked={len(qfiles)}, bad={bad_q}")

    out_p = f"{c2_dir}/wb_c2_verify_all_out.json"
    with open(out_p, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "passed": passed, "failed": failed, "checks": results}, f, indent=2)
    print(f"\n=== WEDGE B CYCLE 2 SELF-AUDIT COMPLETE in {time.time()-t0:.2f}s: {passed} PASS, {failed} FAIL ===", flush=True)
    assert failed == 0, f"{failed} checks FAILED!"


if __name__ == "__main__":
    main()
