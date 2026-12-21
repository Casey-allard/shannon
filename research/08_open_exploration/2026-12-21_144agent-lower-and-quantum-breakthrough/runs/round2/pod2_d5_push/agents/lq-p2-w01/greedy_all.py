#!/usr/bin/env python3
"""Exhaustive multi-order greedy MIS over all feasible pivot-(0,1) planes H
(84,168 of the 117,649 RREF planes satisfy H cap B = {0})."""
from __future__ import annotations
import sys, time, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import k2lib as K
OUT = HERE / "stage2"
OUT.mkdir(exist_ok=True)


def greedy_counts(Fpad, order):
    n = Fpad.shape[0]
    banned = np.zeros((n, 343), dtype=bool)
    cnt = np.zeros(n, dtype=np.int32)
    for v in order:
        rows = np.nonzero(~banned[:, v])[0]
        if len(rows) == 0:
            continue
        cnt[rows] += 1
        nb = K.ADD[v][Fpad[rows]]
        banned[rows[:, None], nb] = True
    return cnt


def main():
    feas = np.load(HERE / "stage1/feasible.npy")
    idx = np.nonzero(feas)[0].astype(np.int64)
    n = len(idx)
    rng = np.random.default_rng(20261221)
    orders = [np.arange(343, dtype=np.int16), np.arange(342, -1, -1, dtype=np.int16)]
    orders += [rng.permutation(343).astype(np.int16) for _ in range(6)]
    maxcnt = np.zeros(n, dtype=np.int32)
    best_order = np.full(n, -1, dtype=np.int8)
    t0 = time.time()
    BATCH = 2048
    for s in range(0, n, BATCH):
        sl = slice(s, s + BATCH)
        sub = idx[sl]
        codes, fe = K.codes_for_H_batch(sub)
        Fpad, counts, rows = K.Fpad_from_codes(codes, fe)
        assert len(rows) == len(sub)
        for oi, order in enumerate(orders):
            cnt = greedy_counts(Fpad, order)
            m = cnt > maxcnt[sl]
            maxcnt[sl][m] = cnt[m]
            best_order[sl][m] = oi
        if (s // BATCH) % 5 == 0:
            print("batch", s, "elapsed", round(time.time() - t0, 1),
                  "current max", int(maxcnt.max()), flush=True)
    print("done", round(time.time() - t0, 1), "overall max greedy", int(maxcnt.max()))
    np.save(OUT / "greedy_maxcnt.npy", maxcnt)
    np.save(OUT / "greedy_best_order.npy", best_order)
    np.save(OUT / "feasible_idx.npy", idx)
    vals, cnts = np.unique(maxcnt, return_counts=True)
    hist = {int(v): int(c) for v, c in zip(vals, cnts)}
    print("greedy max histogram:", hist)
    cand = [(int(idx[i]), int(maxcnt[i]), int(best_order[i]))
            for i in np.nonzero(maxcnt >= 6)[0]]
    cand.sort(key=lambda x: -x[1])
    (OUT / "greedy_candidates.json").write_text(json.dumps(cand, indent=1) + "\n")
    summary = {"scanned": int(n), "orders": len(orders), "hist": hist,
               "max_greedy": int(maxcnt.max()),
               "n_ge_7": int((maxcnt >= 7).sum()), "n_ge_8": int((maxcnt >= 8).sum()),
               "seconds": time.time() - t0}
    (OUT / "greedy_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(summary)
    print("candidates maxcnt>=7 (first 30):")
    for c in cand[:30]:
        if c[1] >= 7:
            print(c, K.RREF_from_code(c[0]), "|F|", int(np.load(HERE / 'stage1/fsize.npy', mmap_mode='r')[c[0]]))


if __name__ == "__main__":
    main()
