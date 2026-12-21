#!/usr/bin/env python3
"""BFS traversal of the exact small-exchange graph of Z7^5 M=367 codes.

Each code is a sorted tuple of Z7^5 vertex ids (coord encoding sum c_k 7^k).
For a code S:
  * addable vertices: outside v with |C(v)| = 0  -> M=368 immediately;
  * r-exchange pools R (r=1,2,...,RMAX): P_R = {v outside : C(v) subset R};
    MIS(P_R) > r  -> improved code (size 367-r+MIS >= 368);
    MIS(P_R) == r -> alternative 367-code(s), added to the library.
All pools are solved exactly with bitmask branch and bound.
"""
from __future__ import annotations

import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np

from exchange import (ALL_COORDS, NVER, OFFS, POW7, PoolEngine, analyze,
                      conflict_matrix_from_vertices, encode, mis_enumerate)

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEED = CAMPAIGN / "seeds/d5_M367.txt"


def coords_from_ids(ids):
    return ALL_COORDS[np.asarray(ids, dtype=np.int64)]


def ids_sorted(ids):
    return np.asarray(sorted(int(x) for x in ids), dtype=np.int64)


def load_seed_ids():
    pts = []
    with open(SEED) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.replace(",", " ").split()]
            pts.append(int(np.dot(vals, POW7)))
    return ids_sorted(pts)


def process_code(code_ids, rmax=2, cap=64, verbose=False):
    """Analyze one 367-code.

    Returns dict:
      addable: list of addable vertex ids
      improvements: list of (R, pool, mis, sol_mask, new_ids)
      alts: list of new code ids (sorted arrays)
      stats
    """
    code_ids = ids_sorted(code_ids)
    S = coords_from_ids(code_ids)
    A = analyze(S, small_limit=rmax)
    E = PoolEngine(A["groups"])
    out = {"addable": [], "improvements": [], "alts": [], "stats": {}}
    # addable vertices
    z = np.nonzero((~A["inS"]) & (A["cnt"] == 0))[0]
    if len(z):
        out["addable"] = [int(v) for v in z]
    seen_alt = set()
    for r in range(1, rmax + 1):
        if r == 1:
            cand = E.candidates_r1()
        elif r == 2:
            cand = E.candidates_r2_n(len(code_ids))
        elif r == 3:
            cand = E.candidates_r3_n(len(code_ids))
        else:
            raise ValueError(r)
        for R in cand:
            pool = E.pool(R)
            if len(pool) < r:
                continue
            m = len(pool)
            if m > 24:
                # fallback skipped for now (not expected on sparse pools)
                continue
            mis, sols = E.mis_for_pool(pool, cap=cap)
            if mis > r:
                for mask in sols:
                    add = [pool[i] for i in range(m) if (mask >> i) & 1]
                    keep = [int(code_ids[i]) for i in range(len(code_ids)) if i not in R]
                    new_ids = ids_sorted(set(keep) | set(add))
                    out["improvements"].append({
                        "r": r, "R": list(R), "pool": list(pool), "mis": mis,
                        "size": len(new_ids), "new_ids": new_ids.tolist()})
            elif mis == r:
                for mask in sols:
                    add = [pool[i] for i in range(m) if (mask >> i) & 1]
                    keep = [int(code_ids[i]) for i in range(len(code_ids)) if i not in R]
                    new_ids = ids_sorted(set(keep) | set(add))
                    key = new_ids.tobytes()
                    if key in seen_alt:
                        continue
                    seen_alt.add(key)
                    out["alts"].append(new_ids)
    out["stats"] = {
        "n": len(code_ids),
        "singleton_keys": len(E.singles),
        "pair_keys": len(E.pairgroups),
        "triple_keys": len(E.triples),
        "outside_hist_le": [int(x) for x in A["outside_small_counts"]],
    }
    return out


def main():
    t0 = time.time()
    seed_ids = load_seed_ids()
    print("seed ids", len(seed_ids), "unique", len(set(seed_ids.tolist())), flush=True)
    # state files
    lib_path = HERE / "library.pkl"
    log_path = HERE / "traverse_log.jsonl"
    if lib_path.exists():
        with open(lib_path, "rb") as f:
            lib = pickle.load(f)
        visited = set(lib["visited"])
        codes = lib["codes"]  # list of lists
        frontier = lib["frontier"]
        print("resumed library", len(codes), "visited", len(visited), "frontier", len(frontier), flush=True)
    else:
        visited = set()
        codes = []
        frontier = []

    def add_code(ids):
        arr = ids_sorted(ids)
        key = arr.tobytes()
        if key in visited:
            return False
        visited.add(key)
        codes.append(arr.tolist())
        frontier.append(arr.tolist())
        return True

    def key_of(ids):
        return ids_sorted(ids).tobytes()

    if not codes:
        add_code(seed_ids)
        frontier = [seed_ids.tolist()]
        visited = {key_of(seed_ids)}
        codes = [seed_ids.tolist()]

    # save checkpoint helper
    def save_lib():
        with open(lib_path, "wb") as f:
            pickle.dump({"visited": visited, "codes": codes, "frontier": frontier}, f)

    rmax = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    max_codes = int(sys.argv[2]) if len(sys.argv) > 2 else 500
    time_budget = float(sys.argv[3]) if len(sys.argv) > 3 else 600.0
    processed = 0
    improvements_all = []
    code_stats = []
    while frontier and len(visited) < max_codes and time.time() - t0 < time_budget:
        ids = frontier.pop(0)
        tc = time.time()
        res = process_code(ids, rmax=rmax, cap=64, verbose=False)
        processed += 1
        # record
        new_codes = 0
        for nc in res["alts"]:
            if add_code(nc):
                new_codes += 1
        if res["addable"]:
            print("!!! ADDABLE", len(res["addable"]), "in code having", len(ids), "verts", flush=True)
            for v in res["addable"]:
                full = ids_sorted(set(ids) | {v})
                p = HERE / "IMPROVEMENT_addable.json"
                p.write_text(json.dumps({"size": len(full), "ids": full.tolist()}))
            improvements_all.append({"type": "addable", "code": ids, "addable": res["addable"]})
        for imp in res["improvements"]:
            print("!!! IMPROVEMENT r=", imp["r"], "mis=", imp["mis"], "size=", imp["size"], flush=True)
            improvements_all.append(imp)
            p = HERE / f"IMPROVEMENT_r{imp['r']}_M{imp['size']}.json"
            p.write_text(json.dumps(imp))
        rec = {"code_head": ids[:5], "n": len(ids), "alts": len(res["alts"]),
               "new_codes": new_codes, "addable": len(res["addable"]),
               "improvements": len(res["improvements"]),
               "t": round(time.time() - tc, 3), "total_time": round(time.time() - t0, 1),
               "stats": res["stats"]}
        with open(log_path, "a") as f:
            f.write(json.dumps(rec) + "\n")
        codes.setdefault  # no-op
        if processed % 5 == 0 or new_codes or res["addable"] or res["improvements"]:
            print(f"[{processed}] code n={len(ids)} alts={len(res['alts'])} new={new_codes} "
                  f"visited={len(visited)} frontier={len(frontier)} t={time.time()-tc:.2f}s "
                  f"tot={time.time()-t0:.1f}s", flush=True)
            save_lib()
        if improvements_all:
            # keep going a little? stop on first improvement for immediate handling
            save_lib()
            break
    save_lib()
    summary = {"processed": processed, "visited": len(visited), "frontier": len(frontier),
               "improvements": len(improvements_all), "time": round(time.time() - t0, 1),
               "rmax": rmax}
    (HERE / f"traverse_run_{rmax}_{int(time.time())}.json").write_text(json.dumps(summary, indent=1))
    print("SUMMARY", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
