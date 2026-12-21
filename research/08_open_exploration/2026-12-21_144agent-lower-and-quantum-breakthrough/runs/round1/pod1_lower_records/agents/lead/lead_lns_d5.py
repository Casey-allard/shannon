#!/usr/bin/env python3
"""Lead's own d=5 LNS / ruin-and-recreate search from the M=367 seed.

State: boolean occupancy over Z7^5 and forbidden-neighbor hit count f[x]
(number of occupied points at cyclic L_inf distance <=1 from x, excluding x).
Insert x is legal iff not occupied and f[x]==0.
LNS removes k occupied points (random or spatially structured), collects the
freed candidate pool ((~occ)&(f==0)), and greedily re-inserts in randomized
order; accepts improvements and some plateau/slightly-worse moves.
Every new best >367 is exact-verified with the lead's two-method verifier and
written as a witness JSON per WITNESS_FORMAT.md.
"""
import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]  # campaign root
SEEDS = ROOT / "seeds"
D = 5
N = 7 ** D
OFFS = np.array([o for o in itertools.product((-1, 0, 1), repeat=D) if any(o)], dtype=np.int64)
POWERS = 7 ** np.arange(D - 1, -1, -1, dtype=np.int64)


def encode(pts):
    a = np.asarray(pts, dtype=np.int64)
    return (a * POWERS).sum(axis=1)


def build_nbr():
    coords = np.indices((7,) * D).reshape(D, -1).T.astype(np.int64)  # index i -> coords (base7 digits little-endian)
    nbr = np.empty((N, len(OFFS)), dtype=np.int32)
    for j, o in enumerate(OFFS):
        sh = (coords + o) % 7
        nbr[:, j] = (sh * POWERS).sum(axis=1)
    return coords, nbr


def save_witness(points, outpath, note, sha_file):
    import hashlib
    w = {
        "witness_id": "pod1-d5-M%d-lead-lns-v1" % len(points),
        "kind": "discrete_z7",
        "d": 5,
        "claimed_M": len(points),
        "points": sorted([list(map(int, p)) for p in points]),
        "source": {"pod": "pod1_lower_records", "agent": "lq-pod1",
                   "method": "LNS ruin-and-recreate from seed M=367 (lead)"},
        "notes": note,
    }
    txt = json.dumps(w, indent=2) + "\n"
    outpath.write_text(txt)
    sha = hashlib.sha256(txt.encode()).hexdigest()
    sha_file.write_text(f"{sha}  {outpath.name}\n")


def verify_two_methods(points):
    import importlib.util
    spec = importlib.util.spec_from_file_location("vexact", HERE / "verify_exact.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.check_points([tuple(p) for p in points], D)


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    n_iter = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    rng = random.Random(seed)
    nprng = np.random.default_rng(seed)
    pts = []
    for line in (SEEDS / "d5_M367.txt").read_text().splitlines():
        s = line.strip()
        if s and not s.startswith("#"):
            pts.append(tuple(int(x) for x in s.split()))
    coords, nbr = build_nbr()
    occ = np.zeros(N, dtype=bool)
    idxs = encode(pts)
    occ[idxs] = True
    f = np.zeros(N, dtype=np.int16)
    for i in idxs:
        f[nbr[i]] += 1
    cur = [tuple(int(x) for x in coords[i]) for i in idxs]
    cur_set = set(cur)
    best_len = len(cur)
    best = list(cur)
    assert len(best) == 367
    log = []
    t0 = time.time()
    accepted = 0
    improved = 0
    for it in range(n_iter):
        L = len(cur)
        # choose removal set: random (50%), spatial (30%), fiber/slice (20%)
        mode = rng.random()
        if mode < 0.5:
            k = rng.randint(2, min(26, L - 1))
            rem = rng.sample(cur, k)
        elif mode < 0.8:
            k = rng.randint(3, min(30, L - 1))
            center = cur[rng.randrange(L)]
            # cyclic L_inf distance to center
            dists = []
            for j, p in enumerate(cur):
                dd = max(min(abs(p[t] - center[t]), 7 - abs(p[t] - center[t])) for t in range(D))
                dists.append((dd, j))
            dists.sort()
            rem = [cur[j] for _, j in dists[:k]]
        else:
            # release full 2D slice(s): fix first two coords to (a,b) or adjacent pair
            a = rng.randrange(7)
            b = rng.randrange(7)
            rem = [p for p in cur if p[0] == a and p[1] == b]
            # sometimes include an adjacent base cell
            if rng.random() < 0.4:
                a2 = (a + rng.choice([-1, 0, 1])) % 7
                b2 = (b + rng.choice([-1, 0, 1])) % 7
                rem += [p for p in cur if p[0] == a2 and p[1] == b2]
            rem = list(set(rem))
            if len(rem) < 2 or len(rem) > 80:
                k = rng.randint(2, min(26, L - 1))
                rem = rng.sample(cur, k)
        removed = list(rem)
        # apply removal
        for p in removed:
            i = int(encode([p])[0])
            occ[i] = False
            f[nbr[i]] -= 1
        # candidate pool: unoccupied and f==0
        cand_mask = (~occ) & (f == 0)
        cand = np.flatnonzero(cand_mask)
        # randomized greedy insertion; try a few random orders, keep best
        best_add = None
        best_add_count = -1
        n_orders = 3 if len(cand) > 0 else 1
        for oi in range(n_orders):
            if oi == 0:
                order = nprng.permutation(cand)
            else:
                order = cand.copy()
                nprng.shuffle(order)
            added = []
            # local temporary changes
            for c in order:
                c = int(c)
                if not occ[c] and f[c] == 0:
                    occ[c] = True
                    f[nbr[c]] += 1
                    added.append(c)
            if len(added) > best_add_count:
                best_add_count = len(added)
                best_add = added
            # revert this trial
            for c in added:
                occ[c] = False
                f[nbr[c]] -= 1
        if best_add is None:
            best_add = []
        # apply best insertion
        for c in best_add:
            occ[c] = True
            f[nbr[c]] += 1
        newL = L - len(removed) + len(best_add)
        accept = False
        if newL >= L:
            accept = True
        elif newL == L - 1 and rng.random() < 0.15:
            accept = True
        elif rng.random() < 0.02:
            accept = True
        if accept:
            cur = [p for p in cur if p not in set(removed)] + [tuple(int(x) for x in coords[c]) for c in best_add]
            cur_set = set(cur)
            accepted += 1
            if newL > best_len:
                # validate uniqueness
                assert len(cur) == newL
                best_len = newL
                best = list(cur)
                improved += 1
                res = verify_two_methods(best)
                print(f"seed={seed} it={it} NEW BEST M={best_len} verify={res['pass']} elapsed={time.time()-t0:.1f}s", flush=True)
                if best_len >= 368:
                    save_witness(best, HERE / f"witness_d5_M{best_len}_lead_seed{seed}_it{it}.json",
                                 f"Found by lead LNS ruin-and-recreate from d5 M=367 seed, seed={seed}, it={it}.",
                                 HERE / f"witness_d5_M{best_len}_lead_seed{seed}_it{it}.sha256")
                    print("WITNESS SAVED", flush=True)
        else:
            # revert best_add, restore removed
            for c in best_add:
                occ[c] = False
                f[nbr[c]] -= 1
            for p in removed:
                i = int(encode([p])[0])
                occ[i] = True
                f[nbr[i]] += 1
        if it % 100 == 0:
            log.append({"it": it, "L": L, "newL": newL, "best": best_len,
                        "k": len(removed), "added": len(best_add), "elapsed": round(time.time() - t0, 1)})
            (HERE / f"lead_lns_d5_seed{seed}.json").write_text(json.dumps(
                {"seed": seed, "iterations": it, "best_M": best_len, "accepted": accepted,
                 "improved": improved, "log": log[-60:], "best_points": sorted(map(list, best))},
                indent=2) + "\n")
            if time.time() - t0 > 1500:  # 25 minute soft checkpoint, results already saved
                break
    out = {"seed": seed, "iterations": it + 1, "best_M": best_len, "accepted": accepted,
           "improved": improved, "elapsed_s": round(time.time() - t0, 1),
           "best_points": sorted(map(list, best))}
    (HERE / f"lead_lns_d5_seed{seed}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"DONE seed={seed} best_M={best_len} iterations={it+1} elapsed={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
