#!/usr/bin/env python3
"""Phase 69 c7-e-w3: independent neighborhood survey around the n15 D563 and
n18 D1689 records (rank-preserving RREF, exact hitting, exact MITM D, float trie).

Exhaustive classes: single-entry edits, single-column shears (K[:,t] += lam*K[:,s]).
Sampled classes (seeded rng): sparse row adds k=2, multi-entry k=2, row replacement.
All candidates are deduplicated by canonical RREF row-space key before exact eval.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
P = 7


class FastEval:
    """Cached own_lib machinery: trit tables built once, coeffs built once."""

    def __init__(self, r, n):
        self.r, self.n = r, n
        self.coeffs = L.coefficient_vectors(r)
        self.a = n // 2
        self.b = n - self.a
        self.left, self.lmod, self.lwt = L._trit_table(self.a)
        self.right, self.rmod, self.rwt = L._trit_table(self.b)

    def hitting_bad(self, K):
        V = (self.coeffs @ K) % P
        bad = ~np.any((V == 3) | (V == 4), axis=1)
        return int(np.count_nonzero(bad))

    def mitm(self, K, need_rows=True):
        K = np.asarray(K, dtype=np.int64) % P
        r, n = K.shape
        a = self.a
        SL = (self.lmod.astype(np.int64) @ K[:, :a].T) % P
        SR = (self.rmod.astype(np.int64) @ K[:, a:].T) % P
        pw = np.array([P ** (r - 1 - i) for i in range(r)], dtype=np.int64)
        lkey = ((-SL) % P) @ pw
        rkey = SR @ pw
        order = np.argsort(rkey, kind="stable")
        rs = rkey[order]
        lo = np.searchsorted(rs, lkey, side="left")
        hi = np.searchsorted(rs, lkey, side="right")
        counts = hi - lo
        total = int(counts.sum())
        if total == 0:
            return 0, None, None
        if not need_rows:
            # weights only
            li = np.repeat(np.arange(len(lkey), dtype=np.int64), counts)
            starts = lo[li]
            cum = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(counts) - counts, counts)
            ridx = order[starts + cum]
            wt = (self.lwt[li] + self.rwt[ridx]).astype(np.int16)
            return total, None, wt
        li = np.repeat(np.arange(len(lkey), dtype=np.int64), counts)
        starts = lo[li]
        cum = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(counts) - counts, counts)
        ridx = order[starts + cum]
        D = np.hstack([self.left[li].astype(np.int8), self.right[ridx].astype(np.int8)])
        wt = (self.lwt[li] + self.rwt[ridx]).astype(np.int16)
        return total, D, wt


def evaluate(fe, K, base_phi=None):
    R, piv = L.rref_gf7(K)
    rec = {"rank_ok": bool(len(piv) == fe.r), "rref": R.tolist(), "pivots": [int(p) for p in piv]}
    if not rec["rank_ok"]:
        return rec
    bad = fe.hitting_bad(R)
    rec["hitting_bad"] = bad
    rec["feasible"] = bool(bad == 0)
    if bad != 0:
        return rec
    size, D, wt = fe.mitm(R)
    t = L.trie_float(D)
    rec.update({"D": int(size), "R_phi": t["R_phi"], "R2": t["R2"], "R_J": t["R_J"],
                "R_full": t["R_full"], "HminusL": t["HminusL"], "Z": t["Z"],
                "Ea": t["Ea"], "target": t["target"], "C_full": t["C_full"]})
    if base_phi is not None:
        rec["below_record"] = bool(t["R_phi"] < base_phi - 1e-12)
    return rec


def gen_single_entry(K):
    r, n = K.shape
    for i in range(r):
        for j in range(n):
            for d in range(1, 7):
                K2 = K.copy()
                K2[i, j] = (K2[i, j] + d) % P
                yield {"class": "single_entry", "row": i, "col": j, "delta": d}, K2


def gen_column_shears(K):
    r, n = K.shape
    for s in range(n):
        for t in range(n):
            if t == s:
                continue
            for lam in range(1, 7):
                K2 = K.copy()
                K2[:, t] = (K2[:, t] + lam * K2[:, s]) % P
                yield {"class": "column_shear", "src_col": s, "dst_col": t, "lam": lam}, K2


def gen_sparse_row_add(K, rng, trials=300, k=2):
    r, n = K.shape
    for t in range(trials):
        i = int(rng.integers(0, r))
        cols = rng.choice(n, size=k, replace=False)
        vals = rng.integers(1, 7, size=k)
        K2 = K.copy()
        K2[i, cols] = (K2[i, cols] + vals) % P
        yield {"class": f"sparse_row_add_k{k}", "row": i, "cols": cols.tolist(),
               "vals": vals.tolist()}, K2


def gen_multi_entry(K, rng, trials=300, k=2):
    r, n = K.shape
    cells = r * n
    for t in range(trials):
        sel = rng.choice(cells, size=k, replace=False)
        deltas = rng.integers(1, 7, size=k)
        K2 = K.copy()
        for s, d in zip(sel, deltas):
            i, j = divmod(int(s), n)
            K2[i, j] = (K2[i, j] + int(d)) % P
        yield {"class": f"multi_entry_k{k}", "cells": [[int(s) // n, int(s) % n] for s in sel],
               "deltas": [int(x) for x in deltas]}, K2


def gen_row_replacement(K, rng, trials=100):
    r, n = K.shape
    for t in range(trials):
        i = int(rng.integers(0, r))
        v = rng.integers(0, 7, size=n)
        if not np.any(v):
            v[0] = 1
        K2 = K.copy()
        K2[i] = v
        yield {"class": "row_replacement", "row": i, "new_row": v.tolist()}, K2


def main():
    t_all = time.time()
    K15 = np.array([
        [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
        [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
        [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
        [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
    ], dtype=np.int64)
    KLINE = np.array([[1, 2, 3]], dtype=np.int64)
    K18 = L.block_diag_product(K15, KLINE)
    out = {"phase": 69, "member": "c7-e-w3", "note": "independent neighborhood survey around records; "
                                                     "no new record claimed unless all_below_record nonempty"}

    # sanity: FastEval reproduces own_lib on baseline
    for tag, K, fe_r, n in [("n15", K15, 5, 15), ("n18", K18, 6, 18)]:
        fe = FastEval(fe_r, n)
        Dref = L.mitm_D(K)
        size, D, wt = fe.mitm(K)
        assert size == Dref.shape[0], (tag, size, Dref.shape[0])
        assert L.set_equal_rows(Dref, D), tag
        assert fe.hitting_bad(K) == 0
        m = L.trie_float(D)
        print(tag, "FastEval sanity ok", size, m["R_phi"], flush=True)

    res_all = {}
    for tag, K, fe_r, n in [("n15", K15, 5, 15), ("n18", K18, 6, 18)]:
        fe = FastEval(fe_r, n)
        size, D, wt = fe.mitm(K)
        base = L.trie_float(D)
        base = {k: base[k] for k in ("D_size", "R_phi", "R2", "R_J", "R_full", "HminusL",
                                     "Z", "Ea", "target", "C_full")}
        rng = np.random.default_rng(6903 + (0 if tag == "n15" else 1))
        sets = [
            ("single_entry_exhaustive", gen_single_entry(K)),
            ("column_shears_exhaustive", gen_column_shears(K)),
            ("sparse_row_add_k2_sampled300", gen_sparse_row_add(K, rng, 300, 2)),
            ("multi_entry_k2_sampled300", gen_multi_entry(K, rng, 300, 2)),
            ("row_replacement_sampled100", gen_row_replacement(K, rng, 100)),
        ]
        # time each class separately by wrapping generators is complex; record overall class wall via per-class timer
        # Use run_survey but mark per-class wall by sequential runs? Keep one survey per class for timing.
        classes = {}
        cache = {}
        all_below = []
        best_overall = None
        for cname, gen in sets:
            t0 = time.time()
            s = {"proposals": 0, "distinct_rref_keys": 0, "rank_fail": 0, "hitting_fail": 0,
                 "feasible": 0, "below_record": 0, "R_phi_le_zero": 0,
                 "min_R_phi": None, "max_R_phi": None}
            vals = []
            best = None
            new_keys = 0
            for move, K2 in gen:
                s["proposals"] += 1
                R, piv = L.rref_gf7(K2)
                if len(piv) != fe.r:
                    s["rank_fail"] += 1
                    continue
                k = tuple(map(tuple, R.tolist()))
                if k in cache:
                    rec = cache[k]
                else:
                    rec = evaluate(fe, R, base_phi=base["R_phi"])
                    rec["move"] = move
                    cache[k] = rec
                    new_keys += 1
                if rec["feasible"]:
                    s["feasible"] += 1
                    v = rec["R_phi"]
                    vals.append(v)
                    s["min_R_phi"] = v if s["min_R_phi"] is None else min(s["min_R_phi"], v)
                    s["max_R_phi"] = v if s["max_R_phi"] is None else max(s["max_R_phi"], v)
                    if v < base["R_phi"] - 1e-12:
                        s["below_record"] += 1
                        all_below.append({"class": cname, "move": move, "R_phi": v, "D": rec["D"],
                                          "R2": rec["R2"], "R_J": rec["R_J"],
                                          "R_full": rec["R_full"], "rref": rec["rref"]})
                    if v <= 0:
                        s["R_phi_le_zero"] += 1
                    if best is None or v < best["R_phi"]:
                        best = {"move": move, "R_phi": v, "R2": rec["R2"], "R_J": rec["R_J"],
                                "R_full": rec["R_full"], "D": rec["D"], "rref": rec["rref"]}
                    if best_overall is None or v < best_overall["R_phi"]:
                        best_overall = dict(best, source_class=cname)
                else:
                    s["hitting_fail"] += 1
            s["distinct_rref_keys"] = new_keys
            s["median_R_phi_feasible"] = float(np.median(vals)) if vals else None
            s["wall_secs"] = time.time() - t0
            classes[cname] = {"stats": s, "best": best,
                              "best_equals_record": bool(best is not None and abs(best["R_phi"] - base["R_phi"]) < 1e-12)}
            print(tag, cname, json.dumps(s), flush=True)
        res_all[tag] = {"base": base, "classes": classes, "cache_size": len(cache),
                        "all_below_record": all_below, "best_overall": best_overall,
                        "no_neighbor_below_record": len(all_below) == 0}
        # cross-check: best neighbor >= baseline; if any below, verify via own_lib 01-style
        for b in all_below:
            print("WARNING below record found:", tag, b["class"], b["R_phi"], b["move"], flush=True)

    out["surveys"] = res_all
    out["secs_total"] = time.time() - t_all
    # assertions: baseline records are strict local minima for tested union neighborhood
    out["assertions"] = {
        "n15_no_neighbor_below_record": res_all["n15"]["no_neighbor_below_record"],
        "n18_no_neighbor_below_record": res_all["n18"]["no_neighbor_below_record"],
        "n15_best_neighbor_equals_record": abs(res_all["n15"]["best_overall"]["R_phi"] - res_all["n15"]["base"]["R_phi"]) < 1e-12,
        "n18_best_neighbor_equals_record": abs(res_all["n18"]["best_overall"]["R_phi"] - res_all["n18"]["base"]["R_phi"]) < 1e-12,
        "no_Rphi_le_zero": all(
            res_all[t]["classes"][c]["stats"]["R_phi_le_zero"] == 0
            for t in res_all for c in res_all[t]["classes"]),
    }
    out["all_checks_ok"] = all(out["assertions"].values())
    with open(os.path.join(OUT, "03_neighborhood.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({"all_checks_ok": out["all_checks_ok"],
                      "assertions": out["assertions"], "secs_total": out["secs_total"]}, indent=1))
    if not out["all_checks_ok"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
