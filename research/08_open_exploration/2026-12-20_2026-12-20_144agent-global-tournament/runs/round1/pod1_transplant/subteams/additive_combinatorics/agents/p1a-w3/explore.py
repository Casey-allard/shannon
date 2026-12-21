#!/usr/bin/env python3
"""Exploration of integer-sum-of-squares shells in Z_7^d and their forbidden differences."""
from __future__ import annotations
import json, math, time
import numpy as np

SQ = np.array([i * i for i in range(7)], dtype=np.int16)  # 0,1,4,9,16,25,36
MAXR = 36 * 7


def sumsq_labels(d: int) -> np.ndarray:
    arr = np.zeros((7,) * d, dtype=np.int16)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        arr = arr + SQ.reshape(sh)
    return arr


def type_mult(d: int):
    out = []
    fact = [math.factorial(i) for i in range(d + 1)]
    for p in range(d + 1):
        for n in range(p + 1):
            z = d - p - n
            if z < 0 or p + n == 0:
                continue
            m = fact[d] // (fact[p] * fact[n] * fact[z])
            if p != n:
                m *= 2
            out.append((p, n, z, m))
    return out


def sphere_stats(d: int, labels: np.ndarray | None = None, box: int = 7):
    if labels is None:
        labels = sumsq_labels(d)
    maxr = 36 * d
    sizes = np.bincount(labels.ravel(), minlength=maxr + 1)
    ordered = np.zeros(maxr + 1, dtype=np.int64)
    typ_counts = {}
    for (p, n, z, mult) in type_mult(d):
        # representative b with +1 on axes 0..p-1, -1 on axes p..p+n-1
        rolled = labels
        # we only need np.roll once per axis; rolled[x] = labels[x - shift]
        for ax in range(p):
            rolled = np.roll(rolled, 1, axis=ax)
        for ax in range(p, p + n):
            rolled = np.roll(rolled, -1, axis=ax)
        if box < 7:
            m = box
            sl = [slice(0, m)] * d
            a = labels[tuple(sl)]
            # rolled restricted is labels[x - b], but we need it at x in box; rolled[tuple(sl)] = labels[x - b]
            # condition labels[x]==labels[x-b] and both in box: rolled at x-b index is labels[x-b]; use original shifted
            b = rolled[tuple(sl)]
            # x-b might not be in box automatically? rolled[tuple(sl)] is labels[x - b] where x in box.
            # check x-b in box via rolling the box indicator too.
            # simpler: use full arrays with mask
            M = np.zeros((7,) * d, dtype=bool)
            M[tuple(sl)] = True
            # rolled[x]=labels[x-b] for all x; valid x in box and x-b in box
            Mb = np.roll(M, 1, axis=0) if False else None
            # compute shifted M corresponding to same operations: rolledM[x] = M[x-b]
            rolledM = M
            for ax in range(p):
                rolledM = np.roll(rolledM, 1, axis=ax)
            for ax in range(p, p + n):
                rolledM = np.roll(rolledM, -1, axis=ax)
            mask = M & rolledM & (labels == rolled)
            cnt = np.bincount(labels[mask].ravel(), minlength=maxr + 1)
        else:
            cnt = np.bincount(labels[labels == rolled].ravel(), minlength=maxr + 1)
        ordered += mult * cnt
        typ_counts[(p, n, z)] = cnt
    return sizes, ordered, typ_counts


def main():
    t0 = time.time()
    for d in range(1, 8):
        labels = sumsq_labels(d)
        sizes, ordered, _ = sphere_stats(d, labels)
        assert np.all(ordered % 2 == 0)
        unord = ordered // 2
        nz = sizes > 0
        failing = [int(r) for r in range(len(sizes)) if unord[r] > 0]
        indep = [int(r) for r in range(len(sizes)) if sizes[r] > 0 and unord[r] == 0]
        best = int(np.argmax(sizes))
        best_ind = max((int(sizes[r]), r) for r in indep)
        max_fail = max((int(unord[r]), int(sizes[r]), r) for r in failing) if failing else None
        print(json.dumps({
            "d": d,
            "num_nonempty_shells": int(nz.sum()),
            "max_shell_size": int(sizes[best]),
            "argmax_r": best,
            "num_failing_shells": len(failing),
            "first_failing_r": failing[0] if failing else None,
            "first_failing_size": int(sizes[failing[0]]) if failing else None,
            "first_failing_pairs": int(unord[failing[0]]) if failing else None,
            "max_forbidden_pairs_shell": max_fail,
            "total_forbidden_pairs": int(unord.sum()),
            "num_independent_shells": len(indep),
            "best_independent_shell": best_ind,
            "3powd": 3 ** d,
        }))
    print("elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
