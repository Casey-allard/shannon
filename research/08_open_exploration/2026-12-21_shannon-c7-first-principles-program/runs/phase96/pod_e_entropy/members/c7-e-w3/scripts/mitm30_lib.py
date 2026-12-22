#!/usr/bin/env python3
"""Phase 94 c7-e-w3: memory-lean chunked MITM for D = K^perp cap {0,+-1}^n.

Written for n=30, rank 10 (split 15/15 -> 3^15 = 14,348,907 on each side),
where own_lib.mitm_D's itertools trit table would be too memory hungry.
The right side is materialised once (int8 rows + int32 base-7 syndrome
codes); the left side is streamed in chunks.  All returned rows are checked
against K.  No peer code imported.
"""
import time

import numpy as np

P = 7


def trits_signed_range(start, stop, m):
    """Rows [start,stop) of the 3^m trit cube (signed -1/0/1) in base-3 order."""
    idx = np.arange(start, stop, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int8)
    z = idx
    for j in range(m - 1, -1, -1):
        r = (z % 3).astype(np.int8)
        out[:, j] = np.where(r == 0, -1, np.where(r == 1, 0, 1)).astype(np.int8)
        z = z // 3
    return out


def _encode(S, r):
    """Encode rows of S (values 0..6) in base 7 (first coord most significant) ->
    int32 or int64 depending on 7^r; max code 7^r - 1 <= 282,475,248 (<2^31)."""
    S = S % P
    code = np.zeros(S.shape[0], dtype=np.int64)
    for j in range(r):
        code = code * P + S[:, j]
    return code


def mitm_D_chunked(K, split=None, chunk=1 << 20, progress=False):
    """All d in {0,+-1}^n with K d = 0 mod 7, by chunked MITM.

    Returns (D int8 sorted lex base-3, wt int16, info dict).
    """
    K = np.asarray(K, dtype=np.int64) % P
    r, n = K.shape
    a, b = (n // 2, n - a) if split is None else split
    assert a + b == n
    t0 = time.time()
    # ---- right side in full ----
    NR = 3 ** b
    R = np.empty((NR, b), dtype=np.int8)
    rc = np.empty(NR, dtype=np.int64)
    Kr = K[:, a:]
    for s in range(0, NR, chunk):
        e = min(NR, s + chunk)
        Rt = trits_signed_range(s, e, b)
        R[s:e] = Rt
        Rm = np.where(Rt == -1, 6, Rt).astype(np.int64)
        rc[s:e] = _encode((Rm @ Kr.T) % P, r)
    if progress:
        print("  right side built %d rows %.1fs" % (NR, time.time() - t0),
              flush=True)
    order = np.argsort(rc, kind="stable")
    rs = rc[order]
    Rsorted = R[order]
    del R, order
    rc = None
    # ---- left side streamed ----
    NL = 3 ** a
    Kl = K[:, :a]
    parts = []
    total = 0
    for s in range(0, NL, chunk):
        e = min(NL, s + chunk)
        Lt = trits_signed_range(s, e, a)
        Lm = np.where(Lt == -1, 6, Lt).astype(np.int64)
        SL = (Lm @ Kl.T) % P
        target = (-SL) % P
        lk = _encode(target, r)
        lo = np.searchsorted(rs, lk, side="left")
        hi = np.searchsorted(rs, lk, side="right")
        counts = hi - lo
        ctot = int(counts.sum())
        if ctot:
            li = np.repeat(np.arange(len(lk), dtype=np.int64), counts)
            starts = lo[li]
            cum = (np.arange(ctot, dtype=np.int64) -
                   np.repeat(np.cumsum(counts) - counts, counts))
            ridx = starts + cum
            Dc = np.hstack([Lt[li].astype(np.int8),
                            Rsorted[ridx].astype(np.int8)])
            parts.append(Dc)
            total += ctot
        if progress and ((s // chunk) % 4 == 0):
            print("  left chunk %d/%d total %d %.1fs" %
                  (e, NL, total, time.time() - t0), flush=True)
    if total == 0:
        D = np.zeros((0, n), dtype=np.int8)
    else:
        D = np.vstack(parts).astype(np.int8)
    del Rsorted, rs
    # verify kernel
    if len(D):
        chk = (D.astype(np.int64) @ K.T) % P
        assert not np.any(chk), "chunked MITM row not in kernel"
    # sort lex base 3
    code = np.zeros(len(D), dtype=np.int64)
    for j in range(n):
        code = code * 3 + (D[:, j].astype(np.int64) + 1)
    o = np.argsort(code, kind="stable")
    D = D[o]
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    info = {"seconds": round(time.time() - t0, 2), "split": [a, b],
            "left_cube": NL, "right_cube": NR, "size": int(len(D))}
    return D, wt, info
