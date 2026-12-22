#!/usr/bin/env python3
"""p88-w2: exhaustive 2-column replacement + fresh random-gauge structural
probes around peer w1's order-optimal n9 candidate K_OPT (RREF rank3
piv [0,2,4], D47, R_phi .4189652872167109784...)."""
from __future__ import annotations
import json, random, sys, time
from decimal import Decimal
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib88 as L
OUT = HERE.parent / "outputs"
K_OPT = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
SEED = 880301

def main():
    t0 = time.time()
    base = list(L.canon_state(L.mat_to_cols(K_OPT)))
    rb = L.eval_cols(base)
    Rb = rb["R_phi"]
    reps = L.REPS; M = L.MASKS; ALL = L.ALL; N = L.N
    dbase = L.trie_decimal(*L.D_from_rref(rb["key"]), prec=100)
    # ---- exhaustive pair replacement ----
    seen = set(); seen_keys = {rb["key"]}; recs = []
    raw_pairs = 0; feas = 0
    t1 = time.time()
    for j in range(N):
        for k in range(j + 1, N):
            o = 0
            for x in range(N):
                if x != j and x != k:
                    o |= M[base[x]]
            U = ALL & ~o
            raw_pairs += len(reps) * len(reps)
            for v in reps:
                mv = M[v]
                for w in reps:
                    if ((mv | M[w]) & U) != U:
                        continue
                    feas += 1
                    st = list(base); st[j] = v; st[k] = w; st = tuple(st)
                    if st in seen:
                        continue
                    seen.add(st)
                    key, piv = L.rref_key_from_cols(st)
                    if key is None or len(piv) < 3 or key in seen_keys:
                        continue
                    seen_keys.add(key)
                    D, wt = L.D_from_rref(key)
                    r = L.trie_stats(D, wt)
                    recs.append({"R_phi": r["R_phi"], "D": int(r["D_size"]),
                                 "R2": r["R2"], "R_J": r["R_J"],
                                 "R_full": r["R_full"], "key": key,
                                 "state": st, "pair": [j, k]})
    recs.sort(key=lambda r: r["R_phi"])
    under = [r for r in recs if r["R_phi"] < Rb - 1e-11]
    ties = [r for r in recs if abs(r["R_phi"] - Rb) <= 1e-12]
    near = [r for r in recs if r["R_phi"] <= Rb + 1e-9][:15]
    near_out = []
    for r in near:
        D, wt = L.D_from_rref(r["key"])
        dd = L.trie_decimal(D, wt, prec=100)
        near_out.append({"R_phi_float": r["R_phi"], "D": r["D"],
                         "key": [list(x) for x in r["key"]],
                         "delta_vs_baseline": str(dd["R_phi"] - dbase["R_phi"]),
                         "R_phi_decimal100": L.dec_str(dd["R_phi"], 80)})
    pair = {"seconds": round(time.time() - t1, 2),
            "raw_rep_pairs_36x171^2": raw_pairs, "raw_feasible_pairs": feas,
            "unique_states": len(seen), "unique_new_keys": len(recs),
            "unique_keys_including_baseline": len(seen_keys),
            "float_below_baseline_1e-11": len(under),
            "float_ties_within_1e-12": len(ties),
            "best_R_phi": float(recs[0]["R_phi"]) if recs else None,
            "best_D": int(recs[0]["D"]) if recs else None,
            "near_band_decimal": near_out,
            "below_candidates": [{"R_phi_float": r["R_phi"], "D": r["D"],
                                  "key": [list(x) for x in r["key"]]} for r in under[:10]],
            "new_best_found": len(under) > 0}
    print("pair around K_opt:", {k: pair[k] for k in
          ("seconds", "raw_feasible_pairs", "unique_new_keys",
           "float_below_baseline_1e-11", "float_ties_within_1e-12",
           "best_R_phi", "best_D", "new_best_found")})
    # ---- random-gauge structural local probes around K_OPT ----
    rng = random.Random(SEED)
    t2 = time.time()
    def gl_matrix():
        while True:
            G = [[rng.randrange(7) for _ in range(3)] for _ in range(3)]
            det = (G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1])
                   - G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0])
                   + G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0])) % 7
            if det:
                return G
    Kmat = np.asarray(K_OPT, dtype=np.int64)
    seen_g = set(); recsg = []; counts = {"single_entry": 0, "two_entry": 0,
                                         "row_lift": 0, "row_replace": 0}
    nprop = 30000
    for it in range(nprop):
        G = gl_matrix()
        Mx = (np.asarray(G, dtype=np.int64) @ Kmat % 7).tolist()
        typ = rng.randrange(4)
        if typ == 0:
            i = rng.randrange(3); j = rng.randrange(9)
            Mx[i][j] = (Mx[i][j] + rng.randrange(1, 7)) % 7; counts["single_entry"] += 1
        elif typ == 1:
            for _ in range(2):
                i = rng.randrange(3); j = rng.randrange(9)
                Mx[i][j] = (Mx[i][j] + rng.randrange(1, 7)) % 7
            counts["two_entry"] += 1
        elif typ == 2:
            i = rng.randrange(3); w = rng.choice((1, 1, 2, 2, 3))
            for j in rng.sample(range(9), w):
                Mx[i][j] = (Mx[i][j] + rng.randrange(1, 7)) % 7
            counts["row_lift"] += 1
        else:
            i = rng.randrange(3); w = rng.choice((1, 2, 2, 3, 4, 6, 9))
            row = [0] * 9
            for j in rng.sample(range(9), w):
                row[j] = rng.randrange(1, 7)
            if rng.random() < 0.2:
                row = [rng.randrange(7) for _ in range(9)]
            Mx[i] = row; counts["row_replace"] += 1
        cols = L.mat_to_cols(Mx)
        cc = L.canon_state(cols)
        if L.cols_hit_count(cc) != 0:
            continue
        key, piv = L.rref_key_from_cols(cc)
        if key is None or len(piv) < 3 or key in seen_g or key == rb["key"]:
            continue
        seen_g.add(key)
        D, wt = L.D_from_rref(key)
        r = L.trie_stats(D, wt)
        recsg.append({"R_phi": r["R_phi"], "D": int(r["D_size"]),
                      "R2": r["R2"], "R_J": r["R_J"], "key": key})
    recsg.sort(key=lambda r: r["R_phi"])
    underg = [r for r in recsg if r["R_phi"] < Rb - 1e-11]
    tiesg = [r for r in recsg if abs(r["R_phi"] - Rb) <= 1e-12]
    bestg = None
    if recsg:
        bg = recsg[0]
        D, wt = L.D_from_rref(bg["key"])
        dd = L.trie_decimal(D, wt, prec=100)
        bestg = {"R_phi_float": bg["R_phi"], "D": bg["D"],
                 "key": [list(x) for x in bg["key"]],
                 "delta_vs_baseline": str(dd["R_phi"] - dbase["R_phi"]),
                 "R_phi_decimal100": L.dec_str(dd["R_phi"], 80)}
    gauge = {"seconds": round(time.time() - t2, 2), "proposals": nprop,
             "seed": SEED, **counts,
             "unique_new_keys": len(recsg),
             "float_below_baseline_1e-11": len(underg),
             "float_ties_within_1e-12": len(tiesg),
             "best_nontrivial": bestg,
             "below_candidates": [{"R_phi_float": r["R_phi"], "D": r["D"],
                                   "key": [list(x) for x in r["key"]]} for r in underg[:10]],
             "new_best_found": len(underg) > 0}
    print("random_gauge around K_opt:", {k: gauge[k] for k in
          ("seconds", "proposals", "unique_new_keys",
           "float_below_baseline_1e-11", "float_ties_within_1e-12",
           "new_best_found")}, "best_nontrivial:",
          None if bestg is None else (bestg["R_phi_float"], bestg["D"]))
    out = {"label": "p88-w2 exhaustive pair + fresh random-gauge probes around w1 order-optimal K",
           "baseline": {"K_rref": K_OPT, "canonical_state": [int(x) for x in base],
                        "R_phi_float": Rb, "D": int(rb["D_size"]),
                        "R_phi_decimal100": L.dec_str(dbase["R_phi"], 80)},
           "two_column_sweep": pair, "random_gauge_probes": gauge,
           "new_best_found": bool(pair["new_best_found"] or gauge["new_best_found"]),
           "seconds": round(time.time() - t0, 2)}
    (OUT / "06_pair_gauge_around_order_optimal.json").write_text(json.dumps(out, indent=1))
    print("new_best_found:", out["new_best_found"], "seconds:", out["seconds"])

if __name__ == "__main__":
    main()
