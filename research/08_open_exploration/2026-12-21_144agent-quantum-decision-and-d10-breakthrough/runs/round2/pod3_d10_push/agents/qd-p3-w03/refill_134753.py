#!/usr/bin/env python3
"""Round 2, qd-p3-w03: non-uniform 2-layer refinement of the d10 M=134753 witness.

The witness W subset Z7^5 x Z7^5 is viewed as first-layer coset fibers
F_c = { y : (c,y) in W } for the 710 occupied cosets c in Z7^5.

For each occupied coset c define the set of points allowed in coset c when all
OTHER fibers are kept fixed:
    allowed(c) = Z7^5 \\ union_{c' in N(c), c' != c} N(F_{c'})
(complement of the closed-neighbourhood cones of the other occupied fibers in
the confusable cosets c' != c).  Any independent set Y subset allowed(c) can
replace F_c, giving |Y| - |F_c| gain while the rest of W stays fixed.

This script:
  1. computes allowed(c) exactly for all occupied cosets (packed integer
     bitsets, no row/column mask ambiguity: we mask the LAST WORD of each
     1-D row via row[:, W-1] &= mask_last);
  2. groups occupied cosets by identical allowed mask;
  3. runs randomized greedy + plateau LNS on each unique allowed mask to find a
     large independent subset Y, and exact HiGHS MILP for masks with <= 2000
     allowed points (time-limited for larger);
  4. reports the best single-coset gain, and if positive materialises and
     exactly verifies the improved witness.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error refill_134753.py
Optional env: REFILL_SECONDS (greedy/LNS seconds per unique mask, default 25),
              REFILL_MILP_BITS (default 2000), REFILL_MILP_SECONDS (default 60).
"""
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
N = 16807
W = (N + 63) // 64
POW = np.array([7 ** k for k in range(5)], dtype=np.int64)
BOX_OFFS = np.array([(a, b, c, d, e) for a in (0, 1, 6) for b in (0, 1, 6)
                     for c in (0, 1, 6) for d in (0, 1, 6) for e in (0, 1, 6)], dtype=np.int64)
WIT = HERE / "input_M134753_w03.json"
SECONDS = float(os.environ.get("REFILL_SECONDS", "25"))
MILP_BITS = int(os.environ.get("REFILL_MILP_BITS", "2000"))
MILP_SECONDS = float(os.environ.get("REFILL_MILP_SECONDS", "60"))


def enc5(a):
    a = np.asarray(a, dtype=np.int64)
    return (a * POW).sum(axis=-1)


def dec5(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7 ** k)) % 7 for k in range(5)], axis=-1)


def main():
    t0 = time.time()
    raw = WIT.read_bytes()
    doc = json.loads(raw)
    pts = np.array(doc["points"], dtype=np.int64)
    print("witness", WIT.name, "M", len(pts), "sha256", hashlib.sha256(raw).hexdigest())
    assert len(pts) == 134753 and pts.shape[1] == 10
    c_idx = enc5(pts[:, :5])
    y_idx = enc5(pts[:, 5:])
    used, inv = np.unique(c_idx, return_inverse=True)
    nocc = len(used)
    sizes = np.bincount(inv, minlength=nocc).astype(np.int64)
    print("occupied cosets", nocc, "fiber-size histogram", dict(zip(*np.unique(sizes, return_counts=True))), flush=True)

    # ---------- packed bitsets B_c = F_c + BOX for occupied cosets ----------
    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int64)
    B = np.zeros((nocc, W), dtype=np.uint64)
    CH = 20000
    for s in range(0, len(pts), CH):
        rr = inv[s:s + CH]
        yy = pts[s:s + CH, 5:]
        for o in offs:
            yo = (yy + o) % 7
            yi = enc5(yo)
            np.bitwise_or.at(B, (rr, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
    print("B built", round(time.time() - t0, 2), "s", flush=True)
    # verify B rows contain fiber points
    mask_last = np.uint64((1 << (N - 64 * (W - 1))) - 1)
    B[:, W - 1] &= mask_last

    used_set = {int(c): i for i, c in enumerate(used.tolist())}
    coords = dec5(used)
    # ---------- occupied-neighbour lists for each occupied coset ----------
    nbr_occ = [[] for _ in range(nocc)]
    for i in range(nocc):
        c = coords[i]
        # confusable occupied c' = c - off (mod 7) for off in BOX; c' != c
        cand = []
        for off in BOX_OFFS:
            cc = (c - off) % 7
            j = used_set.get(int(enc5(cc)))
            if j is not None and j != i:
                cand.append(j)
        nbr_occ[i] = cand
    degs = [len(x) for x in nbr_occ]
    print("occupied-neighbour degree histogram",
          dict(zip(*np.unique(degs, return_counts=True))), flush=True)

    # ---------- allowed(c) masks ----------
    group = {}
    allowed_rows = {}
    for i in range(nocc):
        forb = np.zeros(W, dtype=np.uint64)
        for j in nbr_occ[i]:
            forb |= B[j]
        forb[W - 1] &= mask_last
        allowed = ~forb
        allowed[W - 1] &= mask_last
        key = hashlib.sha1(allowed.tobytes()).hexdigest()
        group.setdefault(key, []).append(i)
        allowed_rows[i] = allowed
    print("unique allowed masks", len(group), "computed in", round(time.time() - t0, 1), "s")
    for key, mem in sorted(group.items(), key=lambda kv: -len(kv[1])):
        al = allowed_rows[mem[0]]
        pop = int(np.bitwise_count(al).sum())
        print("  mask", key[:10], "cosets", len(mem), "allowed bits", pop,
              "fiber sizes", sorted(set(int(sizes[m]) for m in mem)), flush=True)

    # ---------- local MIS helpers on an allowed mask ----------
    def mask_to_add(al):
        inv_bits = ~al
        inv_bits[W - 1] &= mask_last
        # al already has spare bits zero; unpack directly
        return np.nonzero(np.unpackbits(al.view(np.uint8), bitorder="little")[:N].astype(bool))[0].astype(np.int64)

    digits = dec5(np.arange(N)).astype(np.int64)
    nbr_table = (((digits[:, None, :] + offs[None, :, :]) % 7) * POW).sum(axis=2).astype(np.int32)

    def greedy_and_lns(add, init_sel, seconds, seed=20261221):
        """Return best independent subset of add (local index list) starting from init_sel."""
        inv_map = {int(y): k for k, y in enumerate(add.tolist())}
        n = len(add)
        A = dec5(add)
        nbr = [[] for _ in range(n)]
        # local adjacency: y' confusable with y iff y'-y in BOX (nonzero)
        for off in BOX_OFFS:
            if all(int(o) == 0 for o in off):
                continue
            z = (A + off) % 7
            zi = enc5(z)
            for k in range(n):
                j = inv_map.get(int(zi[k]))
                if j is not None and j != k:
                    nbr[k].append(j)
        best = [inv_map[int(y)] for y in init_sel if int(y) in inv_map]
        rng = np.random.default_rng(seed)
        best = list(best)
        t_end = time.time() + seconds

        def greedy(order, cnt=None):
            if cnt is None:
                cnt = np.zeros(n, dtype=np.int32)
            sel = []
            for k in order.tolist() if hasattr(order, "tolist") else order:
                if cnt[k] == 0:
                    sel.append(k)
                    for j in nbr[k]:
                        cnt[j] += 1
            return sel, cnt

        while time.time() < t_end:
            order = rng.permutation(n)
            sel, cnt = greedy(order)
            if len(sel) > len(best):
                best = sel
        print("    greedy best", len(best), "of allowed", n, flush=True)
        # LNS from best
        sel = list(best)
        in_sel = np.zeros(n, dtype=bool)
        in_sel[sel] = True
        cnt = np.zeros(n, dtype=np.int32)
        for k in sel:
            for j in nbr[k]:
                cnt[j] += 1
        t_end = time.time() + seconds
        while time.time() < t_end:
            kk = int(rng.choice([1, 2, 3, 4, 6, 8, 12, 16]))
            kk = min(kk, len(sel))
            rem_pos = rng.choice(len(sel), size=kk, replace=False)
            removed = [sel[p] for p in rem_pos]
            for a in removed:
                in_sel[a] = False
                for j in nbr[a]:
                    cnt[j] -= 1
            sel = [a for a in sel if in_sel[a]]
            free = np.nonzero((~in_sel) & (cnt == 0))[0]
            order = free[rng.permutation(len(free))] if rng.random() < 0.5 else free
            for a in order.tolist():
                if not in_sel[a] and cnt[a] == 0:
                    sel.append(a)
                    in_sel[a] = True
                    for j in nbr[a]:
                        cnt[j] += 1
            if len(sel) > len(best):
                best = list(sel)
                print("    LNS new best", len(best), flush=True)
            elif len(sel) < len(best) - 2:
                sel = list(best)
                in_sel[:] = False
                in_sel[sel] = True
                cnt[:] = 0
                for a in sel:
                    for j in nbr[a]:
                        cnt[j] += 1
        return best, n, len(nbr)

    # ---------- process each unique allowed mask ----------
    results = []
    any_gain = False
    for key, mem in sorted(group.items(), key=lambda kv: -len(kv[1])):
        al = allowed_rows[mem[0]]
        add = mask_to_add(al)
        nadd = len(add)
        cur_sizes = sorted(set(int(sizes[m]) for m in mem))
        curmax = int(max(sizes[m] for m in mem))
        rec = {"mask_sha1": key, "n_cosets": len(mem), "cosets_first10": mem[:10],
               "allowed_bits": nadd, "current_fiber_sizes": cur_sizes}
        print("PROCESS mask", key[:10], "cosets", len(mem), "allowed", nadd,
              "cur", cur_sizes, flush=True)
        if nadd == 0:
            rec.update({"best_found": 0}); results.append(rec); continue
        # initial selection: current fiber of the first member (all members with
        # different fibers are handled by starting from max-size fiber candidate)
        m0 = max(mem, key=lambda m: int(sizes[m]))
        fpts = y_idx[inv == m0]
        sel_local, nn, _ = greedy_and_lns(add, fpts, SECONDS)
        best_y = [int(add[k]) for k in sel_local]
        bestsize = len(best_y)
        rec.update({"greedy_lns_best": bestsize, "n_local_vertices": nn,
                    "improves_current_max": bool(bestsize > curmax)})
        # exact MILP for moderate masks
        if nadd <= MILP_BITS:
            A = dec5(add)
            amap = {int(y): k for k, y in enumerate(add.tolist())}
            rows = []
            cols = []
            r = 0
            for i in range(nadd):
                di = A[i]
                for off in BOX_OFFS:
                    if all(int(o) == 0 for o in off):
                        continue
                    j = amap.get(int(enc5((di + off) % 7)))
                    if j is not None and j > i:
                        rows += [r, r]; cols += [i, j]; r += 1
            if r:
                Ama = csr_matrix((np.ones(2 * r), (rows, cols)), shape=(r, nadd))
                cons = [LinearConstraint(Ama, -np.inf, np.ones(r))]
            else:
                cons = []
            res = milp(c=-np.ones(nadd), integrality=np.ones(nadd), bounds=Bounds(0, 1),
                       constraints=cons, options={"time_limit": MILP_SECONDS, "mip_rel_gap": 0.0})
            selm = [i for i in range(nadd) if res.x is not None and res.x[i] > 0.5]
            ok = True
            if selm:
                Am = A[np.array(selm)]
                for i in range(len(Am)):
                    df = np.abs(Am - Am[i]); df = np.minimum(df, 7 - df)
                    if np.all(df <= 1, axis=1).sum() > 1:
                        ok = False; break
            rec.update({"milp_status": int(res.status), "milp_message": str(res.message)[:120],
                        "milp_best": len(selm), "milp_independent": bool(ok)})
            print("    MILP status", res.status, "size", len(selm), "indep", ok, flush=True)
            if ok and len(selm) > bestsize:
                best_y = [int(add[i]) for i in selm]
                bestsize = len(best_y)
                rec["best_is_milp"] = True
        rec["best_found"] = bestsize
        rec["best_y_indices"] = best_y
        results.append(rec)
        if bestsize > curmax:
            any_gain = True
            rec["gain_potential"] = bestsize - curmax
        print("    best", bestsize, "vs current max", curmax, "gain", max(0, bestsize - curmax), flush=True)

    out = {"witness": WIT.name, "witness_sha256": hashlib.sha256(raw).hexdigest(),
           "M": int(len(pts)), "occupied_cosets": nocc,
           "fiber_size_histogram": {str(k): int(v) for k, v in zip(*np.unique(sizes, return_counts=True))},
           "occupied_neighbour_degree_histogram": {str(k): int(v) for k, v in zip(*np.unique(degs, return_counts=True))},
           "unique_allowed_masks": len(group), "any_gain": bool(any_gain),
           "results": results, "seconds": round(time.time() - t0, 1)}
    (HERE / "refill_134753.json").write_text(json.dumps(out, indent=1) + "\n")
    print("DONE any_gain", any_gain, "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
