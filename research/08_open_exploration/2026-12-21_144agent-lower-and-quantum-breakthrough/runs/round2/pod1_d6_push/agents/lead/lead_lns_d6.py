#!/usr/bin/env python3
"""Lead's Round-2 d6 LNS: ruin-and-recreate starting from M=1120 witness.

State: boolean occupancy over Z7^6 (big-endian flat index) and f[x] = number
of occupied points in x + {-1,0,1}^6 minus the zero offset. A new point x is legal iff
unoccupied and f[x]==0. Removal/insertion updates f on the 728 neighbours of a
point computed on the fly from coordinate vectors.
"""
import hashlib
import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
START = HERE.parents[1] / "START_d6_M1120.json"
D = 6
N = 7 ** D
POWERS = 7 ** np.arange(D - 1, -1, -1, dtype=np.int64)
OFFS = np.array([o for o in itertools.product((-1, 0, 1), repeat=D) if any(o)], dtype=np.int16)
COORDS = None


def init_arrays():
    global COORDS
    COORDS = np.indices((7,) * D).reshape(D, -1).T.astype(np.int16)
    return COORDS


def nbr(i):
    sh = (COORDS[i] + OFFS) % 7
    return (sh.astype(np.int64) * POWERS).sum(axis=1).astype(np.int32)


def encode(pts):
    a = np.asarray(pts, dtype=np.int64)
    return (a * POWERS).sum(axis=1)


def verify_two_methods(points):
    import importlib.util
    spec = importlib.util.spec_from_file_location("vexact", HERE / "verify_exact.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.check_points([tuple(int(x) for x in p) for p in points], D)


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    n_iter = int(sys.argv[2]) if len(sys.argv) > 2 else 100000
    time_budget = float(sys.argv[3]) if len(sys.argv) > 3 else 1800.0
    rng = random.Random(seed)
    nprng = np.random.default_rng(seed)
    init_arrays()
    with open(START) as f:
        w = json.load(f)
    pts = [tuple(int(x) for x in p) for p in w["points"]]
    idxs = encode(pts)
    occ = np.zeros(N, dtype=bool)
    occ[idxs] = True
    f = np.zeros(N, dtype=np.int16)
    for i in idxs:
        f[nbr(int(i))] += 1
    cur = [tuple(int(x) for x in p) for p in pts]
    best = list(cur)
    best_len = len(cur)
    assert best_len == 1120
    t0 = time.time()
    accepted = improved = 0
    log = []
    last_checkpoint = t0
    for it in range(n_iter):
        if time.time() - t0 > time_budget:
            break
        L = len(cur)
        r = rng.random()
        if r < 0.5:
            k = rng.randint(2, min(45, L - 1))
            removed = rng.sample(cur, k)
        elif r < 0.8:
            k = rng.randint(3, min(60, L - 1))
            center = cur[rng.randrange(L)]
            dists = []
            for j, p in enumerate(cur):
                dd = max(min(abs(p[t] - center[t]), 7 - abs(p[t] - center[t])) for t in range(D))
                dists.append((dd, j))
            dists.sort()
            removed = [cur[j] for _, j in dists[:k]]
        else:
            # release one or more 2D base cells (fix first two coordinates)
            a = rng.randrange(7)
            b = rng.randrange(7)
            rem = [p for p in cur if p[0] == a and p[1] == b]
            if rng.random() < 0.5:
                a2 = (a + rng.choice([-1, 0, 1])) % 7
                b2 = (b + rng.choice([-1, 0, 1])) % 7
                rem += [p for p in cur if p[0] == a2 and p[1] == b2]
            removed = list(set(rem))
            if len(removed) < 2 or len(removed) > 140:
                k = rng.randint(2, min(45, L - 1))
                removed = rng.sample(cur, k)
        removed_idx = []
        for p in removed:
            i = int(encode([p])[0])
            removed_idx.append(i)
            occ[i] = False
            f[nbr(i)] -= 1
        cand = np.flatnonzero((~occ) & (f == 0))
        best_add = []
        best_add_count = -1
        n_orders = 3 if len(cand) > 0 else 1
        for oi in range(n_orders):
            if oi == 0:
                order = nprng.permutation(cand)
            else:
                order = cand.copy()
                nprng.shuffle(order)
            added = []
            for c in order:
                c = int(c)
                if not occ[c] and f[c] == 0:
                    occ[c] = True
                    f[nbr(c)] += 1
                    added.append(c)
            if len(added) > best_add_count:
                best_add_count = len(added)
                best_add = added
            for c in added:
                occ[c] = False
                f[nbr(c)] -= 1
        for c in best_add:
            occ[c] = True
            f[nbr(c)] += 1
        newL = L - len(removed) + len(best_add)
        accept = False
        if newL >= L:
            accept = True
        elif newL == L - 1 and rng.random() < 0.25:
            accept = True
        elif newL < L - 1 and rng.random() < 0.03:
            accept = True
        if accept:
            cur = [p for p in cur if p not in set(removed)] + [tuple(int(x) for x in COORDS[c]) for c in best_add]
            accepted += 1
            if newL > best_len:
                assert len(cur) == newL
                res = verify_two_methods(cur)
                print(f"seed={seed} it={it} NEW M={newL} verify={res['pass']} t={time.time()-t0:.1f}s", flush=True)
                if not res["pass"]:
                    print("VERIFY FAILED - NOT ACCEPTING", flush=True)
                    # revert by reload impossible; stop run to avoid corrupt state
                    raise SystemExit(3)
                best_len = newL
                best = list(cur)
                improved += 1
                wj = {
                    "witness_id": f"pod1-r2-d6-M{newL}-lead-lns-seed{seed}-it{it}",
                    "kind": "discrete_z7",
                    "d": 6,
                    "claimed_M": newL,
                    "points": sorted([list(map(int, p)) for p in best]),
                    "source": {"pod": "pod1_d6_push", "agent": "lq-pod1",
                               "method": f"lead ruin-and-recreate LNS from M=1120 (seed={seed}, it={it})"},
                    "notes": f"Round-2 d6 witness M={newL} (target intermediate; baseline needs M>=1198). Exact three-method verified.",
                }
                wp = HERE / f"witness_d6_M{newL}_lead_seed{seed}_it{it}.json"
                txt = json.dumps(wj, indent=2) + "\n"
                wp.write_text(txt)
                sha = hashlib.sha256(txt.encode()).hexdigest()
                (HERE / (wp.name + ".sha256")).write_text(f"{sha}  {wp.name}\n")
                print("WITNESS SAVED", wp.name, sha, flush=True)
        else:
            for c in best_add:
                occ[c] = False
                f[nbr(c)] -= 1
            for i in removed_idx:
                occ[i] = True
                f[nbr(i)] += 1
        now = time.time()
        if it % 200 == 0 or now - last_checkpoint > 60:
            last_checkpoint = now
            log.append({"it": it, "M": len(cur), "best_M": best_len,
                        "accepted": accepted, "elapsed_s": round(now - t0, 1)})
            ck = {"seed": seed, "iteration": it, "best_M": best_len,
                  "accepted": accepted, "improved": improved,
                  "elapsed_s": round(now - t0, 1), "log_tail": log[-20:],
                  "best_points": sorted([list(map(int, p)) for p in best])}
            (HERE / f"lead_lns_d6_seed{seed}_checkpoint.json").write_text(json.dumps(ck) + "\n")
    out = {"seed": seed, "iterations": it + 1, "best_M": best_len,
           "accepted": accepted, "improved": improved,
           "elapsed_s": round(time.time() - t0, 1),
           "best_points": sorted([list(map(int, p)) for p in best])}
    (HERE / f"lead_lns_d6_seed{seed}_final.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"DONE seed={seed} best_M={best_len} iters={it+1} elapsed={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
