#!/usr/bin/env python3
"""Iterated large-neighbourhood / perturbation plateau search in Z_7^6,
starting from the exact M=1120 base witness.

Moves:
  * ball(v): remove the current codewords blocking a sampled low-coverage vertex v;
  * rand(k): remove k uniformly random codewords (k adaptive 2..80);
  * local(v,k): ball(v) plus k extra random codewords;
  * twin: remove blockers of two sampled low-coverage vertices.
After removal, refill free vertices greedily in random order (several tries,
keep best). Accept if added >= removed (plateau moves diffuse). Any strict
gain is exact-verified by two methods and written immediately.

Run (one worker):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_lns.py --seed 1 --iters 50000 --out run1
"""
import argparse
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
    ok = ver["ok"]
    obj = {
        "witness_id": f"lq-p3-w15-d6-M{len(pts)}-{tag}-v1",
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w15", "method": method},
        "notes": notes,
        "sha256": L.sha256_points(pts),
        "verification": {"box_method_ok": ver["box"]["ok"],
                         "direct_method_ok": ver["direct"]["ok"]},
    }
    path = os.path.join(outdir, f"lq-p3-w15-d6-M{len(pts)}-{tag}-v1.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1)
    return path, ver, obj["sha256"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--iters", type=int, default=50000)
    ap.add_argument("--start", type=str, default=BASE)
    ap.add_argument("--out", type=str, default="run")
    ap.add_argument("--trials", type=int, default=2)
    ap.add_argument("--kmin", type=int, default=2)
    ap.add_argument("--kmax", type=int, default=60)
    ap.add_argument("--pool-every", type=int, default=25)
    args = ap.parse_args()

    L.load_box_table()
    outdir = os.path.join(HERE, args.out)
    os.makedirs(outdir, exist_ok=True)
    _, idx = L.load_witness(args.start)
    st = L.State(idx.tolist())
    base_set = set(st.S)
    M0 = len(st.S)
    best_M = M0
    best_S = set(st.S)
    best_path = None
    rng = random.Random(1000 + args.seed)
    npr = np.random.default_rng(1000 + args.seed)
    t0 = time.time()
    accepted = 0
    plateau = 0
    gains = 0
    pool_path = os.path.join(outdir, f"pool_lns_seed{args.seed}.jsonl")
    with open(pool_path, "w", encoding="utf-8") as pf:
        pf.write(json.dumps({"kind": "meta", "seed": args.seed, "start_M": M0}) + "\n")
        for it in range(1, args.iters + 1):
            u = rng.random()
            Sarr = np.fromiter(st.S, dtype=np.int64)
            Sset = st.S
            if u < 0.48:
                # ball move around low-coverage vertex
                v = -1
                for _ in range(40):
                    vv = int(npr.integers(0, L.N))
                    if 2 <= int(st.cnt[vv]) <= 10:
                        v = vv
                        break
                if v < 0:
                    continue
                b = L.box_of_idx(v)
                R = [int(x) for x in b if int(x) in Sset]
            elif u < 0.78:
                k = rng.randint(args.kmin, args.kmax)
                k = min(k, len(Sarr))
                R = [int(x) for x in npr.choice(Sarr, size=k, replace=False)]
            elif u < 0.93:
                v = -1
                for _ in range(40):
                    vv = int(npr.integers(0, L.N))
                    if 2 <= int(st.cnt[vv]) <= 14:
                        v = vv
                        break
                if v < 0:
                    continue
                b = L.box_of_idx(v)
                R = [int(x) for x in b if int(x) in Sset]
                extra = [int(x) for x in Sarr if int(x) not in set(R)]
                if extra:
                    R += rng.sample(extra, min(rng.randint(1, 25), len(extra)))
            else:
                # twin-ball: two low-coverage vertices
                v1 = v2 = -1
                for _ in range(40):
                    vv = int(npr.integers(0, L.N))
                    if 2 <= int(st.cnt[vv]) <= 10:
                        if v1 < 0:
                            v1 = vv
                        else:
                            v2 = vv
                            break
                if v1 < 0:
                    continue
                R = [int(x) for x in L.box_of_idx(v1) if int(x) in Sset]
                if v2 >= 0:
                    R += [int(x) for x in L.box_of_idx(v2) if int(x) in Sset]
            if not R:
                continue
            R = list(dict.fromkeys(R))
            st.remove(R)
            added, final_cnt = L.greedy_fill_from_count(st.cnt, npr, trials=args.trials)
            if len(added) >= len(R):
                st.cnt = final_cnt
                st.S.update(added)
                accepted += 1
                if len(added) > len(R):
                    gains += 1
                    cur = len(st.S)
                    print(f"[seed {args.seed}] iter {it} GAIN {len(R)}->{len(added)} M={cur} t={time.time()-t0:.1f}s", flush=True)
                    if cur > best_M:
                        best_M = cur
                        best_S = set(st.S)
                        best_path, ver, sha = save_witness(
                            best_S, outdir, f"lns{args.seed}",
                            "iterated LNS/perturbation plateau search from M1120 base",
                            f"seed={args.seed} iter={it} remove={len(R)} add={len(added)}")
                        print(f"[seed {args.seed}] NEW BEST M={best_M} saved={best_path} sha={sha} ver={ver['ok']}", flush=True)
                else:
                    plateau += 1
                # pool: save accepted states >=1100 (subsample if requested)
                if len(st.S) >= 1100 and (it % args.pool_every == 0):
                    rec = {
                        "M": len(st.S),
                        "iter": it,
                        "overlap_base": len(st.S & base_set),
                        "indices": sorted(int(x) for x in st.S),
                    }
                    pf.write(json.dumps(rec) + "\n")
            else:
                # rollback removal (greedy did not touch st.cnt: it worked on copies)
                st.add(R)
            if it % 1000 == 0:
                print(f"[seed {args.seed}] it={it} M={len(st.S)} best={best_M} acc={accepted} gains={gains} t={time.time()-t0:.1f}s", flush=True)
                pf.flush()
    summary = {
        "seed": args.seed, "start_M": M0, "final_M": len(st.S), "best_M": best_M,
        "best_path": best_path, "accepted": accepted, "plateau": plateau,
        "gains": gains, "elapsed_seconds": round(time.time() - t0, 2),
    }
    with open(os.path.join(outdir, f"summary_seed{args.seed}.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print("SUMMARY", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
