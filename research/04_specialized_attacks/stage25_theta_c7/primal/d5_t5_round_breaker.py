#!/usr/bin/env python3
"""
d5_t5_round_breaker.py
Tests the EXACT 382/382 T_5-invariant round()-discretized Bragg crystal seed (peeled size = 352!)
under 12-worker orbit CP-SAT LNS on C_7^5 / <T_5> (3,269 orbits, 73*5+2 = 367, 73*5+3 = 368!).
If it reaches |S| >= 367 (or 368!), immediately tests 5x-multiplied T_5-invariant H_6 (h=5, 10, 15)
with exact CLARABEL SDP + concrete s2a world-record evaluation!
"""
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

from d5_t5_order5_h6_breaker import (
    D, N, POW7, COORDS, OFFS, BITS5,
    build_orbit_graph, orbit_lns_worker, check_orbit_non_baseR5, verify_indep, verify_h6_strict,
)
from split_port_venn_extractor import closed_nbrs_set, evaluate_h6_baseline, lovasz_theta_weighted, build_exact_venn_graph
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

def apply_T5(v):
    c = COORDS[v]
    nc = [(7 - int(c[3])) % 7, (7 - int(c[4])) % 7, int(c[0]), int(c[1]), int(c[2])]
    return int(nc[0]*2401 + nc[1]*343 + nc[2]*49 + nc[3]*7 + nc[4])

def make_exact_round_t5_seed(v2o5, w5, adj5, dsc, rng):
    K = np.array([[3,1,-1,-1,0],[0,3,1,-1,-1],[1,0,3,1,-1],[1,1,0,3,1],[-1,1,1,0,3]], dtype=np.int64)
    adjK = np.rint(382 * np.linalg.inv(K.astype(float))).astype(np.int64)
    pts = ((np.arange(382)[:,None] * (adjK[:,0] % 382)[None,:]) % 382) * (7.0 / 382.0)
    delta = np.array([dsc, -dsc, dsc, -dsc, dsc])
    disc = np.rint(pts + delta[None, :]).astype(np.int64) % 7
    ids = (disc * POW7[None, :]).sum(axis=1)
    cand = sorted(set(int(v2o5[v]) for v in ids if v2o5[v] != -1))
    alive = set(cand); chosen = []
    while alive:
        u = min(alive, key=lambda o: (sum(1 for nb in adj5[o] if nb in alive), -w5[o], float(rng.random())))
        chosen.append(u); alive.discard(u)
        for nb in adj5[u]: alive.discard(nb)
    return chosen

def main():
    t0 = time.time()
    n5, orbs5, w5, adj5, v2o5 = build_orbit_graph(apply_T5)
    print(f"[d5_t5_round_breaker] T_5 quotient: {n5} valid orbits! Launching 12 round()-seeded workers (35s)...", flush=True)

    jobs = []
    deltas = [0.5, 1.5, 2.0, 2.5, 3.5, 0.5, 1.5, 2.5, 3.5, 0.0, 1.0, 3.0]
    for w in range(12):
        rng = np.random.default_rng(7700 + w)
        init_o = make_exact_round_t5_seed(v2o5, w5, adj5, deltas[w], rng)
        jobs.append((w, "T5_round", n5, orbs5, w5, adj5, init_o, None, 35.0, 99001 + w * 5113))

    with mp.Pool(processes=12) as pool:
        results = pool.map(orbit_lns_worker, jobs)

    results.sort(key=lambda r: -r[2])
    print(f"\n[d5_t5_round_breaker] DONE in {time.time()-t0:.1f}s:", flush=True)
    for wid, name, bw, bS, verts, snaps in results:
        is_b5, mi, mni, m1 = check_orbit_non_baseR5(verts)
        print(f"  W{wid:02d}: |S|={bw:3d} (orbs={len(bS):2d}) | max_inv={mi:3d} | min1d={m1:2d} | is_baseR5={is_b5} | snaps={len(snaps)}", flush=True)

    # Check if we got multiple distinct high-size T_5-invariant sets (e.g., >= 366/367)!
    best_w = results[0][2]
    all_max = []
    seen = set()
    for _, _, bw, bS, verts, snaps in results:
        for sz, os_list in [(bw, bS)] + snaps:
            if sz == best_w:
                k = tuple(sorted(os_list))
                if k not in seen:
                    seen.add(k)
                    all_max.append((k, sorted(v for o in k for v in orbs5[o])))
    print(f"  Collected {len(all_max)} distinct T_5-invariant sets at max size M={best_w}!", flush=True)

    # Quick T_5-invariant H_6 check among pairs (I1, I2) and T_5-centralizer shifts/flips of I3!
    # Note: T_5 centralizer includes ALL 7 shifts along fixed line c*(1,-1,1,-1,1), S, -I, and S*T_5^k!
    best_h6 = None
    if best_w >= 362 and len(all_max) >= 2:
        # Build T_5-invariant I_3 pool: all_max shifted by c*(1,-1,1,-1,1) AND negated (-I)!
        i3_pool = []
        for _, vs in all_max:
            arr = COORDS[vs]
            for sgn in (1, -1):
                for c_sh in range(7):
                    sh = np.array([c_sh, -c_sh, c_sh, -c_sh, c_sh]) % 7
                    cc = (sgn * arr + sh[None, :]) % 7
                    i3_pool.append(sorted(int(v) for v in (cc * POW7[None, :]).sum(axis=1)))
        for i in range(min(10, len(all_max))):
            o1, I1 = all_max[i]
            s1 = set(I1)
            for j in range(i + 1, min(20, len(all_max))):
                o2, I2 = all_max[j]
                s2 = set(I2)
                H = sorted(s1 - s2); V = sorted(s2 - s1); B = sorted(s1 & s2)
                if not (5 <= len(H) <= 20): continue
                for I3 in i3_pool:
                    if len(s1 & set(I3)) > 200: continue
                    th, w6, hits = evaluate_h6_baseline(B, [(H, V)], I3, COORDS, OFFS, POW7)
                    if best_h6 is None or th > best_h6["th"]:
                        s2i = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
                        best_h6 = {"th": th, "r": th**0.2, "w6": w6, "hits": hits, "s2a": s2i["best_rate"], "wr": s2i["breaks_certified_Theta_C7_record"]}
                        print(f"  >>> T5 H6: hits={hits} w6={w6} th={th:.5f}(r={th**0.2:.6f}) s2a={s2i['best_rate']:.8f} WR={s2i['breaks_certified_Theta_C7_record']}", flush=True)

    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_t5_round_out.json", "w") as f:
        json.dump({
            "best_M": best_w, "n_max_sets": len(all_max), "best_h6": best_h6,
            "best_vertices": results[0][4],
        }, f)

if __name__ == "__main__":
    main()
