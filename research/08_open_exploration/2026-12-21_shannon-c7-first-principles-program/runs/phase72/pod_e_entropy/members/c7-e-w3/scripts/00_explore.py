#!/usr/bin/env python3
"""Phase 72 c7-e-w3 exploratory timings / critical-word survivor counts."""
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import factors as F  # noqa: E402


def scan_hitting(K, chunk=200000, collect=True):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    total = 7 ** r - 1
    bad = 0
    hist = np.zeros(n + 1, dtype=np.int64)
    hit_sum = 0
    hmin = 10 ** 9
    hmax = -1
    crit_coeff = []
    crit_val = []
    crit_col = []
    t0 = time.time()
    for start in range(1, total + 1, chunk):
        stop = min(total + 1, start + chunk)
        idx = np.arange(start, stop, dtype=np.int64)
        coeffs = np.empty((len(idx), r), dtype=np.int64)
        z = idx.copy()
        for j in range(r - 1, -1, -1):
            coeffs[:, j] = z % 7
            z //= 7
        V = (coeffs @ K) % 7
        hitmask = (V == 3) | (V == 4)
        hits = hitmask.sum(axis=1)
        bad += int(np.sum(hits == 0))
        hist += np.bincount(hits, minlength=n + 1)[:n + 1]
        hit_sum += int(hits.sum())
        hmin = min(hmin, int(hits.min()))
        hmax = max(hmax, int(hits.max()))
        if collect:
            ii = np.flatnonzero(hits == 1)
            if len(ii):
                cc = np.argmax(hitmask[ii], axis=1)
                vals = V[ii, cc]
                crit_coeff.append(coeffs[ii])
                crit_val.append(vals)
                crit_col.append(cc)
    crit_coeff = np.vstack(crit_coeff) if crit_coeff else np.zeros((0, r), dtype=np.int64)
    crit_val = np.concatenate(crit_val) if crit_val else np.zeros((0,), dtype=np.int64)
    crit_col = np.concatenate(crit_col) if crit_col else np.zeros((0,), dtype=np.int64)
    return {
        "bad": bad, "nonzero": total, "hit_hist": hist, "hit_mean": hit_sum / total,
        "hit_min": hmin, "hit_max": hmax,
        "crit_coeff": crit_coeff, "crit_val": crit_val, "crit_col": crit_col,
        "secs": time.time() - t0,
    }


def survivor_list(K, crit):
    r, n = K.shape
    by_col = {}
    for j in range(n):
        sel = crit["crit_col"] == j
        by_col[j] = (crit["crit_coeff"][sel], crit["crit_val"][sel])
    surv = []
    hit_any = 0
    for i in range(r):
        for j in range(n):
            cc, vv = by_col[j]
            ai = cc[:, i] % 7
            nz = ai != 0
            for v in range(7):
                if v == int(K[i, j]):
                    continue
                delta = (v - int(K[i, j])) % 7
                if not np.any(nz):
                    ok = True
                else:
                    nv = (vv[nz] + ai[nz] * delta) % 7
                    ok = bool(np.all((nv == 3) | (nv == 4)))
                if ok:
                    surv.append((i, j, v))
    return surv


def main():
    for tag, K, rec in [("n21", F.K21, F.RECORDED[21]), ("n24", F.K24, F.RECORDED[24])]:
        t0 = time.time()
        R, piv = L.rref_gf7(K)
        print(tag, "rank", len(piv), "piv", piv, "rref", np.array_equal(R, K), flush=True)
        t1 = time.time()
        crit = scan_hitting(K, chunk=200000)
        print(tag, "hitting bad", crit["bad"], "nonzero", crit["nonzero"],
              "single", len(crit["crit_coeff"]), "secs", crit["secs"], flush=True)
        byc = {int(j): int(np.sum(crit["crit_col"] == j)) for j in range(K.shape[1])}
        print(tag, "single_by_coord", byc, flush=True)
        t2 = time.time()
        surv = survivor_list(K, crit)
        print(tag, "n_survivors", len(surv), "of", K.shape[0] * K.shape[1] * 6,
              "secs", time.time() - t2, flush=True)
        # breakdown by row
        byrow = {}
        for i, j, v in surv:
            byrow[i] = byrow.get(i, 0) + 1
        print(tag, "survivors_by_row", byrow, flush=True)
        t3 = time.time()
        D, wt = L.mitm_D(K, return_weights=True)
        print(tag, "D", D.shape[0], "mitm secs", time.time() - t3, flush=True)
        t4 = time.time()
        tf = L.trie_float(D)
        print(tag, "float trie Rphi", tf["R_phi"], "R2", tf["R2"], "secs", time.time() - t4, flush=True)
        if tag == "n21":
            t5 = time.time()
            td = L.trie_decimal(D, prec=80)
            print(tag, "decimal80 Rphi", format(td["R_phi"], ".80g"),
                  "R2", format(td["R2"], ".80g"), "secs", time.time() - t5, flush=True)
        print(tag, "total secs", time.time() - t0, flush=True)


if __name__ == "__main__":
    main()
