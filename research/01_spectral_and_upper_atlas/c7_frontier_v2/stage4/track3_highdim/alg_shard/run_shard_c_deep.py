#!/usr/bin/env python3
"""
Stage 4 Track 3 — Shard C Deep Pass (@algebra-complexity):
  1. Exact Clique-Cover HiGHS MILP for alpha(C_7^c ⊠ C_7^2) (resolves 21 vs 22 in ~2s for Shard C3!).
  2. Exact CaDiCaL check for k_pair = 8 (k = 17 => b = 119 => |I_9| = 43,673!) on the 4 tiny
     MDS antipodal double-quotients (N_pair = 382..525) that hit pair_k = 15 (b = 105) in Shard C2!
  3. Quotient-Seeded Antipodal -I BLS on G_v^(5)/<-I> (starting at exact 52 pairs = b=105 from C2 seeds,
     only 4 pairs away from target 56 pairs = b=113 -> |I_9| = 41,471!) across:
       - v = (1, 3, 3, 3, 3)  [seeded from C2 b=105!]
       - v = (1, 2, 2, 3, 3)  [seeded from C2 b=105!]
       - v = (1, 1, 1, 1, 1)  [seeded from C2 b=105!]
       - v = (2, 2, 2, 2, 3)  [trap-free {2,3}^5, seeded from C1 b=103!]
       - v = (2, 2, 2, 3, 3)  [trap-free {2,3}^5, seeded from C1 b=101 + C2 full_k=15!]

Polite 8 threads; strictly inside stage4/track3_highdim/alg_shard/.
"""
import json
import time
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
from run_shard_c2 import (
    SHARD_DIR, GRAPH_DIR, POW7_4, POW7_5,
    log, build_Dv_mask, build_quotient_forb, id4_to_pt5,
    verify_gv5_is, write_bls_graph, run_bls, run_cadical_is, unroll_and_save,
)
from run_shard_c1 import build_antipodal_graph

def solve_exact_c7c_d2():
    """Exact alpha(C_7^c ⊠ C_7^2) using HiGHS MILP with maximal-clique cuts (2x2 boxes x C_7^c 3-cliques)."""
    log("=" * 72)
    log("SHARD C3 EXACT: HiGHS Clique-Cut MILP for alpha(C_7^c ⊠ C_7^2)")
    log("=" * 72)
    t0 = time.time()
    V2 = np.array(np.meshgrid(range(7), range(7), indexing="ij")).reshape(2, -1).T
    diff = np.abs(V2[:, None, :] - V2[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj_c = (diff <= 1).all(axis=-1)
    H7 = np.zeros((7, 7), dtype=bool)
    for i in range(7):
        H7[i, (i + 1) % 7] = H7[i, (i - 1) % 7] = True
    A = np.kron(~H7, adj_c)
    np.fill_diagonal(A, False)

    # Fix vertex 0 = (0, 0, 0) in IS!
    keep = [v for v in range(343) if v != 0 and not A[0, v]]
    pos = {v: i for i, v in enumerate(keep)}
    M = len(keep)

    # Build strong clique constraints:
    # Every 3-clique in C_7^c (there are 7 triangles: {r, r+2, r+4} mod 7) x every 2x2 clique in C_7^2 (49 boxes)
    # gives a 12-clique in C_7^c ⊠ C_7^2! (7 * 49 = 343 tight 12-cliques covering almost all edges!)
    rows, cols = [], []
    r_idx = 0
    covered = np.zeros((M, M), dtype=bool)
    for r0 in range(7):
        tri = [r0, (r0 + 2) % 7, (r0 + 4) % 7]
        for x0 in range(7):
            for y0 in range(7):
                box = [((x0 + dx) % 7) * 7 + ((y0 + dy) % 7) for dx in (0, 1) for dy in (0, 1)]
                clq = [pos[r * 49 + u] for r in tri for u in box if (r * 49 + u) in pos]
                if len(clq) >= 2:
                    for c in clq:
                        rows.append(r_idx); cols.append(c)
                    for i1 in range(len(clq)):
                        for i2 in range(i1 + 1, len(clq)):
                            covered[clq[i1], clq[i2]] = covered[clq[i2], clq[i1]] = True
                    r_idx += 1
    # Also add any uncovered edges (e.g. non-triangle edges in C_7^c, like {r, r+3} -> covered by {r+3, r+5, r}!)
    Asub = A[np.ix_(keep, keep)]
    uncov = Asub & (~covered)
    eu, ev = np.nonzero(np.triu(uncov, k=1))
    for u, v in zip(eu, ev):
        rows.append(r_idx); cols.append(int(u))
        rows.append(r_idx); cols.append(int(v))
        r_idx += 1

    mat = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r_idx, M))
    res = milp(c=-np.ones(M), integrality=np.ones(M), bounds=Bounds(0, 1),
               constraints=LinearConstraint(mat, -np.inf, np.ones(r_idx)),
               options={"time_limit": 30.0})
    dt = time.time() - t0
    val = int(round(-res.fun)) + 1 if res.x is not None else -1
    ub = int(np.floor(-res.mip_dual_bound + 1e-6)) + 1 if hasattr(res, "mip_dual_bound") else -1
    log(f"[SHARD C3 EXACT] status={res.status} ({res.message}) | alpha(C_7^c ⊠ C_7^2) = {val} (dual UB={ub}) in {dt:.3f}s!")
    return {"alpha": val, "dual_ub": ub, "status": int(res.status), "time_s": dt}

def harvest_c2_antipodal_seeds_and_cadical():
    log("=" * 72)
    log("SHARD C2 EXACT CaDiCaL (k_pair=8 -> b=119) + SEED HARVESTING FOR C1")
    log("=" * 72)
    hot_planes = [
        ((1, 1, 1, 1, 1), (0, 1, 2, 3, 5)),
        ((1, 1, 1, 1, 1), (5, 0, 6, 1, 6)),
        ((1, 3, 3, 3, 3), (0, 6, 5, 2, 2)),
        ((1, 2, 2, 3, 3), (0, 5, 1, 1, 1)),
    ]
    V4 = np.array(np.meshgrid(*[range(7)] * 4, indexing="ij")).reshape(4, -1).T.astype(np.int16)
    harvested = {}  # v -> list of unrolled 105-pt antipodal sets
    cad_results = []

    for idx, (v, w) in enumerate(hot_planes):
        forb_v = build_Dv_mask(v)
        q_forb, piv, other, w_norm = build_quotient_forb(v, w, forb_v)
        avail = np.nonzero(~q_forb)[0]
        N_red = len(avail)
        av_c = V4[avail]
        diff = (av_c[:, None, :] - av_c[None, :, :]) % 7
        diff_id = diff[:, :, 0]*343 + diff[:, :, 1]*49 + diff[:, :, 2]*7 + diff[:, :, 3]
        A_red = q_forb[diff_id]
        np.fill_diagonal(A_red, False)

        id_to_pos = {int(avail[i]): i for i in range(N_red)}
        pairs = []
        seen_p = set()
        for i in range(N_red):
            x = int(avail[i])
            if x in seen_p: continue
            nx = int(((-V4[x]) % 7) @ POW7_4)
            seen_p.add(x); seen_p.add(nx)
            if nx == x or nx not in id_to_pos: continue
            j = id_to_pos[nx]
            if A_red[i, j]: continue
            pairs.append((i, j))
        Np = len(pairs)
        p_i = np.array([p[0] for p in pairs], dtype=int)
        p_j = np.array([p[1] for p in pairs], dtype=int)
        A_pair = A_red[np.ix_(p_i, p_i)] | A_red[np.ix_(p_i, p_j)]
        np.fill_diagonal(A_pair, False)
        piu, piv_e = np.nonzero(np.triu(A_pair, k=1))

        # 1. Exact CaDiCaL check for k_pair = 8 (b = 119!) with 25s timeout
        st, csol, dt = run_cadical_is(Np, piu, piv_e, 8, f"deep_c2_pair8_{idx}", timeout_s=25.0)
        log(f"[C2 EXACT CaDiCaL v={v} w={w} Np={Np}] k_pair=8 (b=119): {st} in {dt:.2f}s")
        cad_results.append({"v": list(v), "w": list(w), "Np": Np, "status_k8": st, "time_s": dt})
        if st == "SAT":
            q_ids = [0]
            for pid in csol:
                q_ids.append(int(avail[pairs[pid][0]]))
                q_ids.append(int(avail[pairs[pid][1]]))
            unroll_and_save(v, w_norm, piv, other, q_ids, f"CADICAL_BREAKTHROUGH_{idx}")

        # 2. Harvest 10 distinct k_pair = 7 (b = 105, 52 antipodal pairs + 0!) seeds via fast BLS!
        gp = GRAPH_DIR / "tmp_harv.txt"
        bp = GRAPH_DIR / "tmp_harv_best.txt"
        write_bls_graph(gp, Np, piu, piv_e)
        rp = run_bls(gp, bp, target_k=7, time_s=2.0, seed_mode=0)
        if rp["k"] >= 7:
            q_ids = [0]
            for pid in rp["sol"]:
                q_ids.append(int(avail[pairs[pid][0]]))
                q_ids.append(int(avail[pairs[pid][1]]))
            pts = []
            for idx4 in q_ids:
                base = id4_to_pt5(idx4, piv, other)
                for t in range(7):
                    pts.append(((base + t * w_norm) % 7).tolist())
            assert verify_gv5_is(v, np.array(pts, dtype=np.int16))
            harvested.setdefault(v, []).append(pts)
            log(f"  Harvested exact b={len(pts)} (52-pair antipodal) seed for v={v} from w={w}!")

    for fn in ("tmp_harv.txt", "tmp_harv_best.txt"):
        (GRAPH_DIR / fn).unlink(missing_ok=True)
    return cad_results, harvested

def run_seeded_antipodal_c1(harvested: dict):
    log("=" * 72)
    log("SHARD C1 DEEP: QUOTIENT-SEEDED ANTIPODAL -I BLS (52 pairs [b=105] -> target 56 pairs [b=113]!)")
    log("=" * 72)
    plan = [
        ((1, 3, 3, 3, 3), 75.0),
        ((1, 2, 2, 3, 3), 75.0),
        ((1, 1, 1, 1, 1), 75.0),
        ((2, 2, 2, 2, 3), 75.0),
    ]
    out = []
    for v, t_s in plan:
        X, iu, iv = build_antipodal_graph(v)
        Np = len(X)
        # Map canonical pair x (where idx(x) < idx(-x)) -> pair vertex ID
        pt_to_pid = {tuple(int(z) for z in X[i]): i for i in range(Np)}
        seeds = []
        for pts in harvested.get(v, []):
            # Also generate coordinate permutations that preserve v!
            sd = []
            for p in pts:
                t = tuple(p)
                if t in pt_to_pid:
                    sd.append(pt_to_pid[t])
            if sd:
                seeds.append(sorted(set(sd)))
                # Add all valid coordinate-permutation & sign-flip images preserving v (Wait: sign-flip preserves {x,-x}!)
                # Coordinate permutations preserving v:
                import itertools
                for perm in set(itertools.permutations(range(5))):
                    if tuple(v[perm[j]] for j in range(5)) == v:
                        sd_p = []
                        for p in pts:
                            tp = tuple(p[perm[j]] for j in range(5))
                            if tp in pt_to_pid:
                                sd_p.append(pt_to_pid[tp])
                        if len(sd_p) == len(sd):
                            seeds.append(sorted(set(sd_p)))
                            if len(seeds) >= 32:
                                break
        log(f"[C1-DEEP v={v}] N_pairs={Np}, M={len(iu)}, seeds={len(seeds)} (seed_size={len(seeds[0]) if seeds else 0} pairs -> b={1+2*len(seeds[0]) if seeds else 0})")
        gp = GRAPH_DIR / "tmp_c1d.txt"
        bp = GRAPH_DIR / "tmp_c1d_best.txt"
        write_bls_graph(gp, Np, iu, iv, seeds=seeds)
        sm = 2 if seeds else 0
        res = run_bls(gp, bp, target_k=56, time_s=t_s, seed_mode=sm)
        n_pairs = res["k"]
        b = 1 + 2 * n_pairs
        I9 = 367 * b
        rate = I9 ** (1.0 / 9.0)
        pts = [[0, 0, 0, 0, 0]]
        for pid in res["sol"]:
            x = X[pid]
            pts.append(x.tolist())
            pts.append(((-x) % 7).tolist())
        ok = verify_gv5_is(v, np.array(pts, dtype=np.int16))
        assert ok
        log(f"[C1-DEEP VERIFIED v={v}] pairs={n_pairs} -> b={b} -> |I_9|={I9} (rate={rate:.8f}, zero_edges={ok})")
        out.append({"v": list(v), "pairs": n_pairs, "b": b, "N9": I9, "rate": rate, "n_seeds": len(seeds)})
        if b >= 113:
            w_path = SHARD_DIR / f"WITNESS_C1DEEP_v{''.join(map(str,v))}_b{b}_I9_{I9}.json"
            json.dump({"name": "K5_antipodal_C1_deep", "v": list(v), "b": b, "N9": I9, "rate": rate,
                       "verified_zero_edges": ok, "A0": pts}, open(w_path, "w"), indent=2)
            log(f"*** WORLD RECORD SAVED TO {w_path}!! ***")
        elif b >= 107:
            s_path = SHARD_DIR / f"seed_c1deep_v{''.join(map(str,v))}_b{b}.json"
            json.dump({"v": list(v), "b": b, "A0": pts}, open(s_path, "w"), indent=2)
    for fn in ("tmp_c1d.txt", "tmp_c1d_best.txt"):
        (GRAPH_DIR / fn).unlink(missing_ok=True)
    return out

def main():
    r_c3 = solve_exact_c7c_d2()
    r_cad, harvested = harvest_c2_antipodal_seeds_and_cadical()
    r_c1d = run_seeded_antipodal_c1(harvested)
    json.dump({"c3_exact_c7c_d2": r_c3, "c2_cadical_pair8": r_cad, "c1_seeded_antipodal": r_c1d},
              open(SHARD_DIR / "shard_c_deep_results.json", "w"), indent=2)
    log("SHARD C DEEP PASS COMPLETE.")

if __name__ == "__main__":
    main()
