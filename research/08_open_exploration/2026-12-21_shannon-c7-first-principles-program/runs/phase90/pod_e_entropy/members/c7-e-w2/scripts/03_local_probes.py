#!/usr/bin/env python3
"""p90-w2: exhaustive local probes around Phase90 K_ORDER n9 record (rank3, piv [0,2,4], hitting, D47).

Deterministic exhaustive probes on the exact RREF K9:
  * all 162 single-entry edits (3x9 entries x 6 nonzero replacements)
  * all 12,636 two-entry edits (C(27,2) x 6 x 6)
  * all 432 column shears C_j <- C_j + a C_k (j!=k, a=1..6) on canonical state
  * all 45 column scalings C_j <- lam C_j (lam=2..6)
plus seeded random-gauge local probes:
  * random GL(3,7) gauge G*K9 then random single-entry / sparse row-lift /
    row-replacement / crossover+re-RREF perturbations.
Every rank3 hitting result is evaluated exact (float trie + RREF-D); best
nontrivial and any float-below-baseline candidate are checked with converged
Decimal.  State always canonical sign-quotiented columns.
"""
from __future__ import annotations
import json, math, random, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
# Fresh Phase90 seed (distinct from phase89's 890301 and all prior blocks).
SEED0 = 900301

INV7 = L.INV7


def mat_from_cols(cols):
    return L.cols_to_mat(cols)


def try_matrix(M):
    cols = L.mat_to_cols(M)
    cc = tuple(int(L.CANON[c]) for c in cols)
    bad = L.cols_hit_count(cc)
    if bad != 0:
        return None, bad
    key, piv = L.rref_key_from_cols(cc)
    if key is None:
        return None, None
    return cc, None


class Acc:
    def __init__(self, rb):
        self.rb = rb
        self.cache = {}
        self.recs = []
        self.seen = set()

    def add(self, cc):
        r = L.eval_cols(cc)
        if r is None:
            return None
        if r["key"] in self.seen:
            return None
        self.seen.add(r["key"])
        self.recs.append(r)
        return r

    def summary(self):
        Rb = self.rb["R_phi"]
        under = [r for r in self.recs if r["R_phi"] < Rb - 1e-12]
        ties = [r for r in self.recs if abs(r["R_phi"] - Rb) <= 1e-12]
        nontrivial = [r for r in self.recs if r["key"] != self.rb["key"]]
        nontrivial.sort(key=lambda r: r["R_phi"])
        out = {"unique_feasible_states": len(self.recs),
               "float_below_baseline_1e-12": len(under),
               "exact_ties_within_1e-12": len(ties)}
        if nontrivial:
            b = nontrivial[0]
            out["best_nontrivial_float"] = {
                "R_phi": b["R_phi"], "D": b["D_size"], "R2": b["R2"],
                "R_J": b["R_J"], "R_full": b["R_full"],
                "key": [list(row) for row in b["key"]],
                "cols": list(b["cols"])}
            out["_bestnontrivial_r"] = b
        if under:
            out["_under"] = under
        return out


def dec_validate(r, db, prec=100):
    D, wt = L.D_from_rref(r["key"])
    d = L.trie_decimal(D, wt, prec=prec)
    return {
        "R_phi": L.dec_str(d["R_phi"], 90),
        "R2": L.dec_str(d["R2"], 90),
        "R_J": L.dec_str(d["R_J"], 90),
        "R_full": L.dec_str(d["R_full"], 90),
        "delta_R_phi": str(d["R_phi"] - db["R_phi"]),
        "strictly_below_baseline": bool(d["R_phi"] < db["R_phi"]),
    }


def main():
    t0 = time.time()
    base_raw = list(L.mat_to_cols(L.K9))  # RREF record K
    base_canon = list(L.canon_state(base_raw))
    rb = L.eval_cols(base_canon)
    Db, wtb = L.D_from_rref(rb["key"])
    db = L.trie_decimal(Db, wtb, prec=100)
    Rb = rb["R_phi"]
    res = {"baseline": {
        "R_phi_float": Rb, "D": rb["D_size"],
        "R_phi_decimal": L.dec_str(db["R_phi"], 90),
        "R2_decimal": L.dec_str(db["R2"], 90),
        "RREF": [list(row) for row in rb["key"]],
        "canonical_state": [int(x) for x in base_canon]}}

    # A. exhaustive single-entry edits of K9 (raw RREF) and canonical-state matrix
    for tag, cols0 in (("rref_K9", base_raw), ("canon_state", base_canon)):
        M0 = mat_from_cols(cols0)
        acc = Acc(rb)
        n_rank = n_hit = n_eval = 0
        for i in range(L.R):
            for j in range(L.N):
                for val in range(7):
                    if val == M0[i][j]:
                        continue
                    M = [row[:] for row in M0]
                    M[i][j] = val
                    cc, bad = try_matrix(M)
                    if cc is None:
                        if bad is None:
                            n_rank += 0  # hitting but rank<3
                        continue
                    n_hit += 1
                    r = acc.add(cc)
                    if r is not None:
                        n_eval += 1
        s = acc.summary()
        s.update({"proposals": int(L.R * L.N * 6), "hitting_rank3": n_hit,
                  "unique_new_eval": n_eval})
        if "_bestnontrivial_r" in s:
            s["best_nontrivial_decimal"] = dec_validate(s.pop("_bestnontrivial_r"), db)
        res[f"single_entry_{tag}"] = s
        print("single_entry", tag, {k: s[k] for k in s if not k.startswith("_")})

    # B. exhaustive two-entry edits of raw RREF K9
    M0 = mat_from_cols(base_raw)
    acc = Acc(rb)
    n_hit = n_eval = 0
    entries = [(i, j) for i in range(L.R) for j in range(L.N)]
    t1 = time.time()
    npairs = 0
    for a in range(len(entries)):
        i1, j1 = entries[a]; v1 = M0[i1][j1]
        for b in range(a + 1, len(entries)):
            i2, j2 = entries[b]; v2 = M0[i2][j2]
            for x in range(7):
                if x == v1:
                    continue
                for y in range(7):
                    if y == v2:
                        continue
                    M = [row[:] for row in M0]
                    M[i1][j1] = x; M[i2][j2] = y
                    cc, bad = try_matrix(M)
                    if cc is None:
                        continue
                    n_hit += 1
                    if acc.add(cc) is not None:
                        n_eval += 1
            npairs += 1
    s = acc.summary()
    s.update({"proposals": int(len(entries) * (len(entries) - 1) // 2 * 36),
              "pairs": len(entries) * (len(entries) - 1) // 2,
              "hitting_rank3": n_hit, "unique_new_eval": n_eval,
              "seconds": round(time.time() - t1, 2)})
    if "_bestnontrivial_r" in s:
        s["best_nontrivial_decimal"] = dec_validate(s.pop("_bestnontrivial_r"), db)
    res["two_entry_rref_K9"] = s
    print("two_entry", {k: s[k] for k in s if not k.startswith("_")})

    # C. exhaustive column shears on canonical state: C_j <- C_j + a C_k
    acc = Acc(rb)
    n_hit = n_eval = 0
    for j in range(L.N):
        for k in range(L.N):
            if j == k:
                continue
            for a in range(1, 7):
                cols = list(base_canon)
                v = cols[j]
                w = cols[k]
                d = (L.VECDIG[v] + a * L.VECDIG[w]) % 7
                nv = int(d[0] + 7 * d[1] + 49 * d[2])
                cols[j] = int(L.CANON[nv])
                if L.cols_hit_count(cols) != 0:
                    continue
                n_hit += 1
                if acc.add(tuple(cols)) is not None:
                    n_eval += 1
    s = acc.summary()
    s.update({"proposals": int(L.N * (L.N - 1) * 6), "hitting_rank3": n_hit,
              "unique_new_eval": n_eval})
    if "_bestnontrivial_r" in s:
        s["best_nontrivial_decimal"] = dec_validate(s.pop("_bestnontrivial_r"), db)
    res["column_shears"] = s
    print("column_shears", {k: s[k] for k in s if not k.startswith("_")})

    # D. exhaustive column scalings on canonical state: C_j <- lam C_j
    acc = Acc(rb)
    n_hit = n_eval = 0
    for j in range(L.N):
        for lam in range(2, 7):
            cols = list(base_canon)
            d = (lam * L.VECDIG[cols[j]]) % 7
            nv = int(d[0] + 7 * d[1] + 49 * d[2])
            cols[j] = int(L.CANON[nv])
            if L.cols_hit_count(cols) != 0:
                continue
            n_hit += 1
            if acc.add(tuple(cols)) is not None:
                n_eval += 1
    s = acc.summary()
    s.update({"proposals": int(L.N * 5), "hitting_rank3": n_hit,
              "unique_new_eval": n_eval})
    if "_bestnontrivial_r" in s:
        s["best_nontrivial_decimal"] = dec_validate(s.pop("_bestnontrivial_r"), db)
    res["column_scalings"] = s
    print("column_scalings", {k: s[k] for k in s if not k.startswith("_")})

    # D2. exhaustive coordinate swaps (all 36 transpositions) on canonical state
    acc = Acc(rb)
    n_hit = n_eval = 0
    for j in range(L.N):
        for k in range(j + 1, L.N):
            cols = list(base_canon)
            cols[j], cols[k] = cols[k], cols[j]
            if L.cols_hit_count(cols) != 0:
                continue
            n_hit += 1
            if acc.add(tuple(cols)) is not None:
                n_eval += 1
    s = acc.summary()
    s.update({"proposals": 36, "hitting_rank3": n_hit,
              "unique_new_eval": n_eval})
    if "_bestnontrivial_r" in s:
        s["best_nontrivial_decimal"] = dec_validate(s.pop("_bestnontrivial_r"), db)
    res["column_swaps"] = s
    print("column_swaps", {k: s[k] for k in s if not k.startswith("_")})

    # E. seeded random-gauge local probes
    rng = random.Random(SEED0)
    acc = Acc(rb)
    counts = {"gl_gauges": 0, "single_entry": 0, "row_lift": 0, "row_replace": 0,
              "two_entry": 0, "hitting_rank3": 0, "unique_new_eval": 0}
    t1 = time.time()

    def gl_matrix():
        # random invertible 3x3 over F7 via rejection
        while True:
            G = [[rng.randrange(7) for _ in range(3)] for _ in range(3)]
            # determinant mod 7
            det = (G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1])
                   - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
                   + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0])) % 7
            if det:
                return G

    K = np.asarray(mat_from_cols(base_raw), dtype=np.int64)  # 3x9 rows

    def mult(g):
        return (np.asarray(g, dtype=np.int64) @ K) % 7  # 3x9

    n_prop = 30000
    for it in range(n_prop):
        g = gl_matrix()
        counts["gl_gauges"] += 1
        M = mult(g)
        typ = rng.randrange(4)
        M2 = [row[:] for row in M.tolist()]
        if typ == 0:
            i = rng.randrange(3); j = rng.randrange(9)
            M2[i][j] = (M2[i][j] + rng.randrange(1, 7)) % 7
            counts["single_entry"] += 1
        elif typ == 1:
            i = rng.randrange(3)
            w = rng.choice((1, 1, 2, 2, 3))
            js = rng.sample(range(9), w)
            for j in js:
                M2[i][j] = (M2[i][j] + rng.randrange(1, 7)) % 7
            counts["row_lift"] += 1
        elif typ == 2:
            i = rng.randrange(3)
            w = rng.choice((1, 2, 2, 3, 4, 6, 9))
            js = rng.sample(range(9), w)
            M2[i] = [0] * 9
            for j in js:
                M2[i][j] = rng.randrange(1, 7)
            counts["row_replace"] += 1
        else:
            for _ in range(2):
                i = rng.randrange(3); j = rng.randrange(9)
                M2[i][j] = (M2[i][j] + rng.randrange(1, 7)) % 7
            counts["two_entry"] += 1
        cc, bad = try_matrix(M2)
        if cc is None:
            continue
        counts["hitting_rank3"] += 1
        if acc.add(cc) is not None:
            counts["unique_new_eval"] += 1
    s = acc.summary()
    s.update({"proposals": n_prop, "seed": SEED0, "seconds": round(time.time() - t1, 2)}
             )
    s.update(counts)
    if "_bestnontrivial_r" in s:
        s["best_nontrivial_decimal"] = dec_validate(s.pop("_bestnontrivial_r"), db)
    res["random_gauge_probes"] = s
    print("random_gauge", {k: s[k] for k in s if not k.startswith("_")})
    res["seconds"] = round(time.time() - t0, 2)
    (OUT / "03_local_probes.json").write_text(json.dumps(res, indent=1))
    print("seconds", res["seconds"])


if __name__ == "__main__":
    main()
