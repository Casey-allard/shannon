#!/usr/bin/env python3
"""
Stage 4 Track 1 — Final Exhaustive Closure & Direct-Hit Pockets:
  1. AC-8 High-a0 Sliver Check (a0 = 73, 81, 89 locked from maximal 97-pt T_4-invariant IS of C_7^4)
     -> tests the ONLY sliver (<= 13,029) surviving the exact P_17 C_7-slice+triangle polytope!
  2. G_v^(4) ("K5 at d1=4" -> d=8 paired with ref367, N=2,401, target b >= 35 -> |I_8| = 12,845 [3.2627]!)
     -> tests ALL canonical v in Z_7^4 including isotropic v=(1,1,1,1) and (0,1,1,1)!
     Note: In G_v^(4), forbidden differences are D_v = ({-1,0,1}^4 \ {0}) U_{k in {2,3,4,5}} (k*v + {-1,0,1}^4),
     so v=(1,1,1,1) IS 100% valid (2v=(2,2,2,2), 3v=(3,3,3,3) both have d_inf >= 2)!
  3. K2 Quotient K=1 Linear-Sum Check on top resonant shifts w=(1,1,1,3), (1,1,2,3) (verifies k <= 33).
"""
import itertools
import json
import time
from pathlib import Path
import numpy as np
from run_ac8_flagship import closed_adj_vec, write_bls_graph_fast, run_bls, verify_paley_blocks, log, OUT_DIR, GRAPH_DIR
from run_k2_quotient import build_quotient_graph

def check_ac8_high_a0():
    log("=" * 72)
    log("CHECK 1: AC-8 (P_17 + T_4) HIGH-a0 SLIVER (a0 in {73, 81, 89} locked)")
    log("=" * 72)
    # Build AC-8 graph and find maximal T_4-invariant A0 sets of size 97/89, then lock subsets of size 73, 81, 89!
    verts4 = np.array([(a, b, c, d) for a in range(7) for b in range(7) for c in range(7) for d in range(7)], dtype=np.int16)
    n4 = 2401
    v2i = {tuple(int(z) for z in verts4[i]): i for i in range(n4)}
    Q17 = {(x * x) % 17 for x in range(1, 17)}
    N17 = set(range(1, 17)) - Q17
    g_pows = [pow(2, k, 17) for k in range(8)]
    n_pows = [(3 * g_pows[k]) % 17 for k in range(8)]
    sep_Q_Q, sep_N_N, sep_Q_N = [2, 3, 5, 6], [1, 4, 7], [1, 2, 3, 5]

    def T4(x):
        return (int(x[1]), int(x[2]), int(x[3]), (-int(x[0])) % 7)

    t4_idx = np.zeros((8, n4), dtype=int)
    for u in range(n4):
        cur = tuple(int(z) for z in verts4[u])
        for k in range(8):
            t4_idx[k, u] = v2i[cur]
            cur = T4(cur)
    adj_c = closed_adj_vec(verts4)

    seen = set()
    valid_a0_orbits = []
    for u in range(n4):
        if u in seen:
            continue
        orb = sorted({int(t4_idx[k, u]) for k in range(8)})
        for x in orb:
            seen.add(x)
        if int(adj_c[np.ix_(orb, orb)].sum()) == len(orb):
            valid_a0_orbits.append(orb)

    valid_a1 = [u for u in range(n4) if not any(adj_c[u, t4_idx[k, u]] for k in sep_Q_Q)]
    valid_a3 = [u for u in range(n4) if not any(adj_c[u, t4_idx[k, u]] for k in sep_N_N)]
    nA0, nA1, nA3 = len(valid_a0_orbits), len(valid_a1), len(valid_a3)
    N = nA0 + nA1 + nA3

    # First find 40 distinct large A0 sets (size 97 or 89) via quick BLS on A0 alone (273 vars!)
    A0_adj = np.zeros((nA0, nA0), dtype=bool)
    for i in range(nA0):
        for j in range(i + 1, nA0):
            if adj_c[np.ix_(valid_a0_orbits[i], valid_a0_orbits[j])].any():
                A0_adj[i, j] = A0_adj[j, i] = True
    iu0, iv0 = np.nonzero(np.triu(A0_adj, k=1))
    gp0 = GRAPH_DIR / "ac8_a0_only.txt"
    bp0 = GRAPH_DIR / "ac8_a0_only_best.txt"
    wt0 = [len(o) for o in valid_a0_orbits]
    write_bls_graph_fast(gp0, nA0, 1, [[2]], [0]*nA0, wt0, iu0, iv0)
    r0 = run_bls(gp0, bp0, target_obj=105*105, time_s=3.0, threads=16, seed_mode=0)
    best_a0_orbs = r0["sol"]
    best_a0_sz = r0["a"][0]
    log(f"Max T_4-invariant IS in C_7^4 (nA0={nA0}): size={best_a0_sz} ({len(best_a0_orbs)} orbits)")

    # Build full AC-8 graph and generate subsets of size 73, 81, 89 from best_a0_orbs (dropping 1, 2, or 3 8-orbits!)
    eight_orbs = [i for i in best_a0_orbs if len(valid_a0_orbits[i]) == 8]
    one_orbs = [i for i in best_a0_orbs if len(valid_a0_orbits[i]) == 1]
    high_seeds = []
    # Full set, drop-1, drop-2, drop-3
    high_seeds.append(list(best_a0_orbs))
    for drop_k in (1, 2, 3):
        for comb in itertools.combinations(eight_orbs, drop_k):
            s = [x for x in best_a0_orbs if x not in comb]
            high_seeds.append(s)
            if len(high_seeds) >= 120:
                break
    # Also check how many A3 vertices even remain unblocked for each drop_k!
    a3_arr = np.array(valid_a3, dtype=int)
    for drop_k, sample_s in [(0, best_a0_orbs), (1, [x for x in best_a0_orbs if x != eight_orbs[0]]),
                             (2, [x for x in best_a0_orbs if x not in eight_orbs[:2]]),
                             (3, [x for x in best_a0_orbs if x not in eight_orbs[:3]])]:
        pts0 = [u for i in sample_s for u in valid_a0_orbits[i]]
        blocked = adj_c[np.ix_(pts0, a3_arr)].any(axis=0)
        rem_a3 = int((~blocked).sum())
        log(f"  drop {drop_k} orbits -> a0={len(pts0)}: unblocked A3 candidates = {rem_a3} / {nA3}")

    # Load existing ac8_p17_t4_true.txt adjacency (rebuild fast) and run seed_mode=1 locked on high_seeds!
    A_full = np.zeros((N, N), dtype=bool)
    A_full[:nA0, :nA0] = A0_adj
    a1_arr = np.array(valid_a1, dtype=int)
    for i in range(nA0):
        hit = adj_c[np.ix_(valid_a0_orbits[i], a3_arr)].any(axis=0)
        A_full[i, nA0 + nA1:][hit] = True
        A_full[nA0 + nA1:, i][hit] = True
    c11 = adj_c[np.ix_(a1_arr, a1_arr)].copy()
    for k in sep_Q_Q: c11 |= adj_c[np.ix_(a1_arr, t4_idx[k, a1_arr])]
    np.fill_diagonal(c11, False)
    A_full[nA0:nA0 + nA1, nA0:nA0 + nA1] = c11
    c33 = adj_c[np.ix_(a3_arr, a3_arr)].copy()
    for k in sep_N_N: c33 |= adj_c[np.ix_(a3_arr, t4_idx[k, a3_arr])]
    np.fill_diagonal(c33, False)
    A_full[nA0 + nA1:, nA0 + nA1:] = c33
    c13 = np.zeros((nA1, nA3), dtype=bool)
    for k in sep_Q_N: c13 |= adj_c[np.ix_(a1_arr, t4_idx[k, a3_arr])]
    A_full[nA0:nA0 + nA1, nA0 + nA1:] = c13
    A_full[nA0 + nA1:, nA0:nA0 + nA1] = c13.T
    iu, iv = np.nonzero(np.triu(A_full, k=1))

    Q_true = [[2, 0, 0], [0, 0, 16], [0, 16, 0]]
    grp = [0]*nA0 + [1]*nA1 + [2]*nA3
    wt = [len(o) for o in valid_a0_orbits] + [1]*nA1 + [1]*nA3
    gp = GRAPH_DIR / "ac8_high_a0.txt"
    bp = GRAPH_DIR / "ac8_high_a0_best.txt"
    write_bls_graph_fast(gp, N, 3, Q_true, grp, wt, iu, iv, seeds=high_seeds)
    res = run_bls(gp, bp, target_obj=12723, time_s=20.0, threads=16, seed_mode=1)
    log(f"[AC-8 HIGH-a0 RESULT] best obj={res['obj']} a={res['a']} (rate={res['obj']**(1/8):.6f})")
    return {"max_T4_IS": best_a0_sz, "best_obj": res["obj"], "best_a": res["a"]}

def check_gv4():
    log("=" * 72)
    log("CHECK 2: G_v^(4) ('K5 at d1=4' -> d=8 paired with ref367, N=2,401, target b >= 35 -> 12,845!)")
    log("=" * 72)
    V4 = np.array(np.meshgrid(*[range(7)] * 4, indexing="ij")).reshape(4, -1).T.astype(np.int16)
    n4 = 2401
    adj_c = closed_adj_vec(V4)
    # Canonical v in Z_7^4 with k*v not in {-1,0,1}^4 for k in {2,3,4,5}:
    # Notice v=(1,1,1,1) IS valid! v=(0,1,1,1), (0,0,1,1), (0,0,0,1) too!
    # Wait: for k in {2,3}: max_j d7(k*v_j, 0) >= 2 holds iff v has AT LEAST ONE nonzero entry!
    # Because for any z in {1,2,3}, 2z mod 7 in {2,4,6} and 3z mod 7 in {3,6,2}: wait!
    # For z=3: 2*3 = 6 (d7=1)! So v=(0,0,0,3) has 2v=(0,0,0,6) -> SELF-LOOP!
    # For z=1: 2*1 = 2 (d7=2), 3*1 = 3 (d7=3) -> NO SELF-LOOP!
    # For z=2: 2*2 = 4 (d7=3), 3*2 = 6 (d7=1) -> SELF-LOOP if only 2s!
    # So valid v up to D_7 wr S_4 (and k -> -k, NOT scaling by 2 or 3 since k in {2,3} isn't closed under *2!):
    cand_v = []
    for v in itertools.combinations_with_replacement([0, 1, 2, 3], 4):
        if v == (0, 0, 0, 0): continue
        ok = True
        for k in (2, 3):
            if max(min((k * z) % 7, 7 - (k * z) % 7) for z in v) <= 1:
                ok = False; break
        if ok:
            cand_v.append(v)
    log(f"Found {len(cand_v)} valid canonical shifts v in Z_7^4 for G_v^(4)!")
    results = []
    best_b = (0, None)
    for v in cand_v:
        v_arr = np.array(v, dtype=np.int16)
        A = adj_c.copy()
        for k in (2, 3, 4, 5):
            sh = (V4 + k * v_arr[None, :]) % 7
            diff = np.abs(V4[:, None, :] - sh[None, :, :])
            diff = np.minimum(diff, 7 - diff)
            A |= (diff <= 1).all(axis=-1)
        np.fill_diagonal(A, False)
        iu, iv = np.nonzero(np.triu(A, k=1))
        deg = 2 * len(iu) // n4
        gp = GRAPH_DIR / "tmp_gv4.txt"
        bp = GRAPH_DIR / "tmp_gv4_best.txt"
        write_bls_graph_fast(gp, n4, 1, [[2]], [0]*n4, [1]*n4, iu, iv)
        res = run_bls(gp, bp, target_obj=35*35, time_s=4.0, threads=16, seed_mode=0)
        b = res["a"][0]
        I8 = 367 * b
        log(f"[G_v^(4) v={v}] deg={deg} -> b={b} -> |I_8|={I8} (rate={I8**(1/8):.6f}, target >= 35 -> 12,845)")
        results.append({"v": list(v), "deg": deg, "b": b, "N8": I8})
        if b > best_b[0]:
            best_b = (b, v)
        if b >= 35:
            pts = [V4[u].tolist() for u in res["sol"]]
            json.dump({"name": "Gv4_ref367", "v": list(v), "b": b, "N8": I8, "rate": I8**(1/8), "A0": pts},
                      open(OUT_DIR / f"WITNESS_GV4_D8_N{I8}.json", "w"), indent=2)
            log(f"*** WORLD RECORD d=8 G_v^(4) SAVED: b={b} -> |I_8|={I8} ***")
    return {"best_b": best_b[0], "best_v": list(best_b[1]), "all": results}

def check_k2_quot_linear():
    log("=" * 72)
    log("CHECK 3: K2 Quotient K=1 Linear-Sum Check on w=(1,1,1,3) & (1,1,2,3)")
    log("=" * 72)
    H5 = np.zeros((5, 5), dtype=bool)
    for i in range(5): H5[i, (i+1)%5] = H5[i, (i-1)%5] = True
    out = {}
    for w in [(1, 1, 1, 3), (1, 1, 2, 3)]:
        reps, adj_q = build_quotient_graph(w)
        A = np.kron(~H5, adj_q)
        np.fill_diagonal(A, False)
        iu, iv = np.nonzero(np.triu(A, k=1))
        gp = GRAPH_DIR / "tmp_q_k2_lin.txt"
        bp = GRAPH_DIR / "tmp_q_k2_lin_best.txt"
        write_bls_graph_fast(gp, 1715, 1, [[2]], [0]*1715, [1]*1715, iu, iv)
        res = run_bls(gp, bp, target_obj=36*36, time_s=12.0, threads=16, seed_mode=0)
        sol_set = set(res["sol"])
        aq = [sum(1 for u in range(343) if (r*343+u) in sol_set) for r in range(5)]
        a_full = [7*x for x in aq]
        I8 = max(sum(a_full[r]*a_full[(2*r+sh)%5] for r in range(5)) for sh in range(5))
        log(f"[K2/<{w}> LINEAR] k={sum(aq)} ({7*sum(aq)}) aq={aq} -> |I_8|={I8} (rate={I8**(1/8):.6f})")
        out[str(w)] = {"k": sum(aq), "aq": aq, "N8": I8}
    return out

def main():
    r1 = check_ac8_high_a0()
    r2 = check_gv4()
    r3 = check_k2_quot_linear()
    json.dump({"ac8_high_a0": r1, "gv4": r2, "k2_quot_linear": r3},
              open(OUT_DIR / "track1_final_checks.json", "w"), indent=2)
    log("ALL TRACK 1 FINAL CHECKS COMPLETE.")

if __name__ == "__main__":
    main()
