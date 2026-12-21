#!/usr/bin/env python3
"""Stronger local search on the unique 6550-point cavity F_262 of the qd-p3-w03
M=134753 d10 witness.

Any independent subset I of F_262 can be added to the witness (F_262 consists
exactly of points not conflicting with the witness), giving M=134753+|I|.
We maximise |I| over the induced conflict graph of F_262 (vertices = points,
edge iff cyclic coordinate difference in {0,1,6}^5).

Algorithm: randomized greedy restarts + plateau large-neighbourhood search
(destroy k random selected vertices, greedily refill with a random order,
accept equal-or-better).  All operations exact integer; final set checked by
direct cyclic pairwise comparisons and (if it improves) materialised as a new
witness.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error cavity_improve.py
Env optional: CAVITY_SECONDS (default 120), CAVITY_SEED (default 20261221).
"""
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 16807
W = (N + 63) // 64
POW = np.array([7 ** k for k in range(5)], dtype=np.int64)
WIT = HERE / "qd-p3-w03-discrete-d10-M134753-v1.json"
SECONDS = float(os.environ.get("CAVITY_SECONDS", "120"))
SEED = int(os.environ.get("CAVITY_SEED", "20261221"))
BOX_OFFS = np.array(list(__import__("itertools").product((0, 1, 6), repeat=5)), dtype=np.int64)


def enc5(a):
    return (a * POW).sum(axis=-1)


def main():
    t0 = time.time()
    doc = json.loads(WIT.read_text())
    pts = np.array(doc["points"], dtype=np.int64)
    assert len(pts) == 134753
    # ---- recompute F_262 exactly -------------------------------------------
    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int64)
    c_idx = enc5(pts[:, :5])
    B = np.zeros((N, W), dtype=np.uint64)
    CH = 20000
    for s in range(0, len(pts), CH):
        cc = c_idx[s:s + CH]
        yy = pts[s:s + CH, 5:]
        for o in offs:
            yo = (yy + o) % 7
            yi = enc5(yo)
            np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
    digits = np.stack([(np.arange(N) // (7 ** k)) % 7 for k in range(5)], axis=-1).astype(np.int64)
    mask_last = np.uint64((1 << (N - 64 * (W - 1))) - 1)
    forbidden = np.zeros((N, W), dtype=np.uint64)
    for o in offs:
        sd = (digits + o) % 7
        si = enc5(sd)
        forbidden |= B[si]
    forbidden[:, W - 1] &= mask_last
    c = 262
    inv = ~forbidden[c]
    inv[W - 1] &= mask_last
    add = np.nonzero(np.unpackbits(inv.view(np.uint8), bitorder="little")[:N].astype(bool))[0].astype(np.int64)
    print("F_262 rebuilt: size", len(add), "seconds", round(time.time() - t0, 1), flush=True)
    if len(add) == 0:
        print("CORRECTED COLUMN MASK: F_262 is EMPTY; the M=134753 witness is maximal "
              "under whole-coset single-point extension (all 16807 cosets F_c=0).")
        (HERE / "cavity_improve.json").write_text(json.dumps({
            "witness": WIT.name, "cavity_coset": 262, "F262_size": 0,
            "corrected_mask": "forbidden[:, W-1] &= mask_last",
            "note": "The earlier 6550-point 'cavity' and the M=135002 / M=135036 extensions were an artifact of the row/column mask bug; quarantined in INVALID_bug_mask_cavity/. Corrected F_262 is empty, so there is no cavity to search and no extended witness.",
            "M_if_added": int(len(pts)), "improves_any": False}, indent=1) + "\n")
        return
    assert len(add) == 6550

    # ---- local conflict graph on F_262 --------------------------------------
    D = digits[add]  # 6550 x 5 coordinates
    index = {int(a): i for i, a in enumerate(add.tolist())}
    n = len(add)
    nbr = [[] for _ in range(n)]
    A = D.astype(np.int64)
    for off in BOX_OFFS:
        if all(int(o) == 0 for o in off):
            continue
        y = (A - off) % 7
        yi = enc5(y)
        for i in range(n):
            j = index.get(int(yi[i]))
            if j is not None:
                nbr[i].append(j)
    deg = np.array([len(x) for x in nbr])
    print("conflict graph: n=%d edges=%d avg_deg=%.1f min=%d max=%d" %
          (n, int(deg.sum()) // 2, deg.mean(), deg.min(), deg.max()), flush=True)
    # verify no self loops / duplicate entries
    assert all(i not in nbr[i] for i in range(n))
    assert all(len(set(x)) == len(x) for x in nbr)

    rng = np.random.default_rng(SEED)

    def greedy(order=None):
        cnt = np.zeros(n, dtype=np.int32)
        sel = []
        if order is None:
            order = rng.permutation(n)
        for i in order.tolist():
            if cnt[i] == 0:
                sel.append(i)
                for j in nbr[i]:
                    cnt[j] += 1
        return sel, cnt

    best = []
    # ---- randomized greedy restarts ---------------------------------------
    t_greedy_end = time.time() + min(20.0, SECONDS * 0.25)
    passes = 0
    while time.time() < t_greedy_end:
        sel, _ = greedy()
        passes += 1
        if len(sel) > len(best):
            best = sel
            print("greedy pass", passes, "new best", len(best), round(time.time() - t0, 1), flush=True)
    print("random greedy:", passes, "passes, best", len(best), flush=True)

    # also degree-biased greedy: random order weighted toward low degree
    for _ in range(10):
        key = rng.random(n) * (1.0 + deg / deg.mean())
        sel, _ = greedy(np.argsort(key))
        if len(sel) > len(best):
            best = sel
            print("deg-biased greedy new best", len(best), flush=True)

    # ---- plateau LNS -------------------------------------------------------
    sel = list(best)
    in_sel = np.zeros(n, dtype=bool)
    in_sel[sel] = True
    cnt = np.zeros(n, dtype=np.int32)
    for i in sel:
        for j in nbr[i]:
            cnt[j] += 1
    # precompute numpy neighbor arrays for speed? pure python lists fine
    it = 0
    t_end = t0 + SECONDS
    plateau_steps = 0
    while time.time() < t_end:
        it += 1
        k = int(rng.choice([1, 1, 2, 2, 3, 3, 4, 5, 6, 8, 10, 12, 16, 20]))
        k = min(k, len(sel))
        rem_pos = rng.choice(len(sel), size=k, replace=False)
        removed = [sel[p] for p in rem_pos]
        for i in removed:
            in_sel[i] = False
            for j in nbr[i]:
                cnt[j] -= 1
        sel_set = set(sel)
        sel = [x for x in sel if in_sel[x]]
        # free candidates: not selected, cnt==0
        free = np.nonzero((~in_sel) & (cnt == 0))[0]
        # random order; bias slightly toward low residual degree (degree among free)
        if it % 2 == 0:
            order = free[rng.permutation(len(free))]
        else:
            key = rng.random(len(free)) * (1.0 + deg[free] / deg.mean())
            order = free[np.argsort(key)]
        added = 0
        for i in order.tolist():
            if not in_sel[i] and cnt[i] == 0:
                sel.append(i)
                in_sel[i] = True
                added += 1
                for j in nbr[i]:
                    cnt[j] += 1
        newsize = len(sel)
        if newsize > len(best):
            best = list(sel)
            print("LNS it", it, "new best", newsize, "destroyed", k, "added", added,
                  round(time.time() - t0, 1), flush=True)
        if newsize < len(best) - 2:
            # restart from best
            sel = list(best)
            in_sel[:] = False
            in_sel[sel] = True
            cnt[:] = 0
            for i in sel:
                for j in nbr[i]:
                    cnt[j] += 1
        else:
            plateau_steps += 1
        if it % 500 == 0:
            print("  it", it, "size", len(sel), "best", len(best), "elapsed",
                  round(time.time() - t0, 1), flush=True)
    print("LNS iterations", it, "plateau steps", plateau_steps, "BEST", len(best), flush=True)

    # ---- verify exact independence directly --------------------------------
    BD = D[np.array(best, dtype=np.int64)]
    ok = True
    for i in range(len(BD)):
        df = np.abs(BD - BD[i])
        df = np.minimum(df, 7 - df)
        if np.all(df <= 1, axis=1).sum() > 1:
            ok = False
            break
    print("best subset independent (direct cyclic check):", ok, "size", len(best))

    summary = {
        "witness": WIT.name,
        "cavity_coset": c, "F262_size": n,
        "graph": {"n": n, "edges": int(deg.sum()) // 2, "avg_degree": float(deg.mean()),
                  "min_degree": int(deg.min()), "max_degree": int(deg.max())},
        "random_greedy_passes": passes, "best_greedy_size": int(len(best)),
        "lns_iterations": it, "best_independent_size": int(len(best)),
        "independent_direct": bool(ok),
        "M_if_added": int(len(pts) + len(best)),
        "improves_249": bool(len(best) > 249),
        "beats_135002": bool(len(pts) + len(best) > 135002),
        "beats_baseline_threshold_135093": bool(len(pts) + len(best) >= 135093),
        "seconds": round(time.time() - t0, 1), "seed": SEED,
    }
    if ok and len(best) > 0:
        best_idx = [int(add[i]) for i in best]
        c5 = [(int(c) // (7 ** k)) % 7 for k in range(5)]
        newpts = []
        for y in best_idx:
            d5 = [(int(y) // (7 ** k)) % 7 for k in range(5)]
            newpts.append(c5 + d5)
        allpts = [list(map(int, p)) for p in pts.tolist()] + newpts
        Mnew = len(allpts)
        wid = "qd-p3-w03-d10-M%d-cavity-lns-v1" % Mnew
        wdoc = {
            "witness_id": wid, "kind": "discrete_z7", "d": 10, "claimed_M": Mnew,
            "points": allpts,
            "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w03",
                       "method": "plateau LNS independent subset of unique 6550-point cavity coset 262 added to M=134753 outer-code witness"},
        }
        wp = HERE / (wid + ".json")
        wp.write_text(json.dumps(wdoc, separators=(",", ":")) + "\n")
        sha = hashlib.sha256(wp.read_bytes()).hexdigest()
        summary.update({"witness_out": wp.name, "witness_sha256": sha, "Mnew": Mnew})
        (HERE / "cavity_improve_best_indices.json").write_text(json.dumps({"coset": c, "second_layer_indices": best_idx}) + "\n")
        print("saved", wp.name, "M", Mnew, "sha256", sha)
    (HERE / "cavity_improve.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
