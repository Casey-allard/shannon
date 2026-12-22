#!/usr/bin/env python3
"""Own chunked hitting enumeration for Phase 72 w3 (n21/n24)."""
import time
import numpy as np

P = 7


def _coeffs_from_indices(idx, r):
    c = np.empty((len(idx), r), dtype=np.int64)
    z = idx.copy()
    for j in range(r - 1, -1, -1):
        c[:, j] = z % P
        z //= P
    return c


def scan_hitting(K, chunk=200000, collect=True):
    """Enumerate every nonzero codeword in chunks.

    Returns bad count, hit histogram, min/max/mean, per-coordinate total hits,
    and (if collect) the exact single-hit words: coefficient vector a,
    unique hitting coordinate, and value c_j in {3,4}.
    """
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    total = 7 ** r - 1
    bad = 0
    hist = np.zeros(n + 1, dtype=np.int64)
    hit_sum = 0
    hmin = 10 ** 9
    hmax = -1
    hits_by_coord = np.zeros(n, dtype=np.int64)
    crit_coeff = []
    crit_val = []
    crit_col = []
    t0 = time.time()
    for start in range(1, total + 1, chunk):
        stop = min(total + 1, start + chunk)
        idx = np.arange(start, stop, dtype=np.int64)
        coeffs = _coeffs_from_indices(idx, r)
        V = (coeffs @ K) % P
        hitmask = (V == 3) | (V == 4)
        hits = hitmask.sum(axis=1)
        bad += int(np.sum(hits == 0))
        hist += np.bincount(hits, minlength=n + 1)[: n + 1]
        hit_sum += int(hits.sum())
        hmin = min(hmin, int(hits.min()))
        hmax = max(hmax, int(hits.max()))
        hits_by_coord += hitmask.sum(axis=0)
        if collect:
            ii = np.flatnonzero(hits == 1)
            if len(ii):
                cc = np.argmax(hitmask[ii], axis=1)
                crit_coeff.append(coeffs[ii])
                crit_val.append(V[ii, cc])
                crit_col.append(cc)
    if collect:
        crit_coeff = (np.vstack(crit_coeff) if crit_coeff
                      else np.zeros((0, r), dtype=np.int64))
        crit_val = (np.concatenate(crit_val) if crit_val
                    else np.zeros((0,), dtype=np.int64))
        crit_col = (np.concatenate(crit_col) if crit_col
                    else np.zeros((0,), dtype=np.int64))
    else:
        crit_coeff = crit_val = crit_col = None
    return {
        "bad": bad, "nonzero": total, "hit_hist": hist,
        "hit_mean": hit_sum / total, "hit_min": hmin, "hit_max": hmax,
        "hit_exact_sum": hit_sum, "hits_by_coord": hits_by_coord,
        "crit_coeff": crit_coeff, "crit_val": crit_val, "crit_col": crit_col,
        "secs": time.time() - t0,
    }


def survivor_list(K, crit):
    """Exact single-entry RREF-edit hitting survivors from critical words.

    K' = K with K[i,j] := v (v != K[i,j]).  Only words whose unique baseline
    hit is coordinate j can become bad; a_i = 0 leaves the word unchanged.
    """
    r, n = K.shape
    by_col = {}
    for j in range(n):
        sel = crit["crit_col"] == j
        by_col[j] = (crit["crit_coeff"][sel], crit["crit_val"][sel])
    surv = []
    for i in range(r):
        for j in range(n):
            cc, vv = by_col[j]
            ai = cc[:, i] % P
            nz = ai != 0
            for v in range(P):
                if v == int(K[i, j]):
                    continue
                delta = (v - int(K[i, j])) % P
                if not np.any(nz):
                    ok = True
                else:
                    nv = (vv[nz] + ai[nz] * delta) % P
                    ok = bool(np.all((nv == 3) | (nv == 4)))
                if ok:
                    surv.append((i, j, v))
    return surv


def scaling_bad_counts(K, chunk=200000):
    """Direct enumeration of bad-codeword counts for all single-column scalings.

    For s in {2,3,4,5} and each column c: K' = K with column c multiplied by s.
    Every nonzero baseline codeword has hits; scaling col c can only remove the
    hit at c.  Words whose hits outside c are zero are precisely single-hit
    words at c (baseline bad=0).  Returns bad[s_index, c] plus the single-hit
    count by coordinate from the same full enumeration.
    """
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    total = 7 ** r - 1
    svals = [2, 3, 4, 5]
    bad = np.zeros((len(svals), n), dtype=np.int64)
    single_by_coord = np.zeros(n, dtype=np.int64)
    zero_hits = 0
    t0 = time.time()
    for start in range(1, total + 1, chunk):
        stop = min(total + 1, start + chunk)
        idx = np.arange(start, stop, dtype=np.int64)
        coeffs = _coeffs_from_indices(idx, r)
        V = (coeffs @ K) % P
        hitmask = (V == 3) | (V == 4)
        hits = hitmask.sum(axis=1)
        zero_hits += int(np.sum(hits == 0))
        for c in range(n):
            hc = hitmask[:, c]
            m = (hits - hc.astype(np.int64)) == 0
            m &= hc  # baseline bad=0, so hits>=1; hits outside c zero => hits==1
            if not np.any(m):
                continue
            mcnt = int(np.sum(m))
            single_by_coord[c] += mcnt
            vc = V[m, c]
            for si, s in enumerate(svals):
                sc = (vc * s) % P
                bad[si, c] += int(np.sum(~((sc == 3) | (sc == 4))))
    return {
        "svals": svals, "bad": bad, "single_by_coord": single_by_coord,
        "zero_hits": zero_hits, "secs": time.time() - t0,
    }
