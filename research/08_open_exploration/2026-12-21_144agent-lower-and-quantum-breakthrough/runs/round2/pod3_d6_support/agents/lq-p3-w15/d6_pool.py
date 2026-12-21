#!/usr/bin/env python3
"""Build a diverse pool of d=6 near-codes (M>=1100) by:
  (a) randomized greedies from empty (record distribution; baseline diversity);
  (b) greedy extension of random subsets of the exact M=1120 base;
  (c) translation/dihedral/permutation-normalized restarts of (b);
and save every >=1100 result to a JSONL pool.  Any strict >1120 result is
also saved as a WITNESS_FORMAT discrete_z7 JSON with exact two-method check.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_pool.py --seed 11 --out pool11 --n-subset 120 --n-empty 8
"""
import argparse
import hashlib
import json
import os
import random
import time

import numpy as np

import d6_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "..", "..", "common", "base", "witness_d6_M1120.json")


def save_witness(indices, outdir, tag, method, notes=""):
    pts = L.decode_indices(sorted(int(v) for v in indices))
    ver = L.verify_two(indices)
    obj = {
        "witness_id": f"lq-p3-w15-d6-M{len(pts)}-{tag}-v1",
        "kind": "discrete_z7", "d": 6, "claimed_M": len(pts), "points": pts,
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w15", "method": method},
        "notes": notes, "sha256": L.sha256_points(pts),
        "verification": {"box_method_ok": ver["box"]["ok"],
                         "direct_method_ok": ver["direct"]["ok"]},
    }
    path = os.path.join(outdir, f"lq-p3-w15-d6-M{len(pts)}-{tag}-v1.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1)
    return path, ver, obj["sha256"]


def greedy_from_count(cnt, npr):
    c = cnt.copy()
    C = np.flatnonzero(c == 0)
    order = C[npr.permutation(len(C))]
    added = []
    for v in order:
        vi = int(v)
        if c[vi] == 0:
            added.append(vi)
            c[L.box_of_idx(vi)] += 1
    return added


def normalize_translation(indices):
    """Translate so the lexicographically smallest point becomes 0^6."""
    pts = [L.COORD_LIST[int(v)] for v in indices]
    p0 = min(pts)
    norm = [tuple((p[j] - p0[j]) % 7 for j in range(L.D)) for p in pts]
    return sorted(int(v) for v in L.encode_points(norm))


def random_transform(indices, rng):
    """Random dihedral-per-coordinate x permutation automorphism, then translation."""
    pts = [list(L.COORD_LIST[int(v)]) for v in indices]
    signs = [1 if rng.random() < 0.5 else -1 for _ in range(L.D)]
    perm = list(range(L.D))
    rng.shuffle(perm)
    t = [rng.randrange(7) for _ in range(L.D)]
    out = []
    for p in pts:
        q = [(signs[j] * p[perm[j]] + t[j]) % 7 for j in range(L.D)]
        out.append(q)
    return [int(v) for v in L.encode_points(out)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--out", type=str, default="pool")
    ap.add_argument("--n-subset", type=int, default=120)
    ap.add_argument("--n-empty", type=int, default=8)
    ap.add_argument("--n-normalized", type=int, default=40)
    args = ap.parse_args()
    L.load_box_table()
    outdir = os.path.join(HERE, args.out)
    os.makedirs(outdir, exist_ok=True)
    _, base_idx = L.load_witness(BASE)
    base_list = [int(v) for v in base_idx]
    base_set = set(base_list)
    rng = random.Random(20261221 + args.seed)
    npr = np.random.default_rng(20261221 + args.seed)
    t0 = time.time()
    summary = {"seed": args.seed, "base_M": len(base_list), "empty_greedy_sizes": [],
               "subset_trials": 0, "subset_M_hist": {}, "pool_size_ge1100": 0,
               "max_M": len(base_list), "witnesses_gt1120": [], "normalized_trials": 0,
               "normalized_M_hist": {}}

    pool_path = os.path.join(outdir, f"pool_seed{args.seed}.jsonl")
    pf = open(pool_path, "w", encoding="utf-8")
    pf.write(json.dumps({"kind": "meta", "seed": args.seed, "base_M": len(base_list)}) + "\n")

    def add_pool(indices, source, extra=None):
        if len(indices) < 1100:
            return
        rec = {"M": len(indices), "source": source,
               "indices": sorted(int(v) for v in indices)}
        if extra:
            rec.update(extra)
        pf.write(json.dumps(rec) + "\n")
        summary["pool_size_ge1100"] += 1
        if len(indices) > summary["max_M"]:
            summary["max_M"] = len(indices)
            path, ver, sha = save_witness(
                indices, outdir, f"pool-{source}",
                f"iterated greedy pool construction ({source}) from M1120 base",
                f"seed={args.seed}; size={len(indices)}")
            summary["witnesses_gt1120"].append(
                {"path": path, "M": len(indices), "sha256": sha, "ok": ver["ok"]})

    # include the base itself (translation-normalized copy)
    add_pool(normalize_translation(base_list), "base_translation_normalized")

    # (a) randomized greedies from empty
    for it in range(args.n_empty):
        cnt = np.zeros(L.N, dtype=np.int16)
        added = greedy_from_count(cnt, npr)
        summary["empty_greedy_sizes"].append(len(added))
        add_pool(added, "empty_random_greedy")

    # (b) greedy from random subsets of M1120
    ks = [940, 960, 980, 1000, 1020, 1040, 1060, 1080, 1090, 1100, 1105, 1110, 1115]
    for it in range(args.n_subset):
        k = ks[it % len(ks)]
        keep = [base_list[i] for i in npr.choice(len(base_list), size=k, replace=False)]
        cnt = np.zeros(L.N, dtype=np.int16)
        # build counts for subset keep
        cnt = np.bincount(L._BOX_TABLE[np.array(keep, dtype=np.int64)].reshape(-1),
                          minlength=L.N).astype(np.int16)
        added = greedy_from_count(cnt, npr)
        allidx = sorted(set(keep) | set(added))
        summary["subset_trials"] += 1
        summary["subset_M_hist"][str(len(allidx))] = summary["subset_M_hist"].get(str(len(allidx)), 0) + 1
        add_pool(allidx, "subset_greedy", {"k": k})
        if (it + 1) % 20 == 0:
            print("subset", it + 1, "M", len(allidx), "max", summary["max_M"],
                  "pool", summary["pool_size_ge1100"], "t", round(time.time() - t0, 1), flush=True)

    # (c) translation/dihedral/permutation-normalized restarts
    for it in range(args.n_normalized):
        k = ks[it % len(ks)]
        trans = random_transform(base_list, rng)
        keep = [trans[i] for i in npr.choice(len(trans), size=k, replace=False)]
        cnt = np.bincount(L._BOX_TABLE[np.array(keep, dtype=np.int64)].reshape(-1),
                          minlength=L.N).astype(np.int16)
        added = greedy_from_count(cnt, npr)
        allidx = sorted(set(keep) | set(added))
        norm = normalize_translation(allidx)
        # sanity: normalized set same size and valid by box method
        ver = L.verify_box_method(norm)
        assert ver["ok"], ver
        summary["normalized_trials"] += 1
        summary["normalized_M_hist"][str(len(norm))] = summary["normalized_M_hist"].get(str(len(norm)), 0) + 1
        add_pool(norm, "normalized_subset_greedy", {"k": k})

    pf.close()
    summary["elapsed_seconds"] = round(time.time() - t0, 2)
    summary["pool_path"] = os.path.basename(pool_path)
    with open(os.path.join(outdir, f"pool_summary_seed{args.seed}.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print("SUMMARY", json.dumps({k: v for k, v in summary.items() if k != "subset_M_hist"}), flush=True)
    print("subset_M_hist", summary["subset_M_hist"], "normalized_M_hist", summary["normalized_M_hist"], flush=True)


if __name__ == "__main__":
    main()
