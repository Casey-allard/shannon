#!/usr/bin/env python3
"""Vectorized determinant screening + exact r_min evaluation for structured families.

Families: circulant, reverse_circulant, negacyclic, two-point cosets.
Discovery uses float determinant screening; every stored candidate is confirmed
with exact integer Bareiss det and exact r_min (HNF enumeration).
"""
from __future__ import annotations

import itertools
import json
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

from bragg_core import (bareiss_det, adjugate, lattice_data, rmin_exact,
                        topler, circulant, reverse_circulant, negacyclic)

# Windows [lo, hi] of determinants that could possibly satisfy r_min >= 2,
# since a packing has M <= (7/2)^d.  Also keep the certified-record threshold.
THRESH = {5: 368, 6: 1198, 7: 3904}
MAXM = {5: 525, 6: 1838, 7: 6433}


def dft_matrices(d):
    j = np.arange(d)
    # circulant eigenvalues: F[j,i] = exp(2 pi i * j * i / d)
    Fc = np.exp(2j * np.pi * np.outer(j, j) / d)
    # negacyclic eigenvalues: exp(2 pi i * j * i / d) with half shift? roots of x^d=-1
    # zeta_j = exp(i*pi*(2j+1)/d)
    zeta = np.exp(1j * np.pi * (2 * j + 1) / d)
    Fn = zeta[:, None] ** j[None, :]
    return Fc, Fn


def batch_det_circ(A, Fc):
    lam = A @ Fc.T
    det = np.prod(lam, axis=1)
    return np.rint(det.real).astype(np.int64)


def batch_det_neg(A, Fn):
    lam = A @ Fn.T
    det = np.prod(lam, axis=1)
    return np.rint(det.real).astype(np.int64)


def eval_candidates(first_rows, kind, d, top_n=30, progress=False):
    """Exact evaluation of a list of first rows; returns top sorted by r_min.

    kind in {'circulant','reverse_circulant','negacyclic'}; the caller has
    already filtered determinants to the feasible window or otherwise.
    """
    best = []
    n_valid = 0
    for a in first_rows:
        a = [int(x) for x in a]
        if kind == "circulant":
            B = circulant(a)
        elif kind == "reverse_circulant":
            B = reverse_circulant(a)
        elif kind == "negacyclic":
            B = negacyclic(a)
        else:
            raise ValueError(kind)
        r = rmin_exact(B)
        if r is None:
            continue
        if r["valid"]:
            n_valid += 1
        item = {"r_min": float(r["r_min"]), "r_min_exact": str(r["r_min"]),
                "rho": r["rho"], "M": r["M"], "det": r["det"], "valid": r["valid"],
                "a": a, "B": B}
        best.append(item)
    best.sort(key=lambda x: (-(0 if x["valid"] else 1), -x["r_min"], -x["M"]))
    return best[:top_n], n_valid, len(best)


def scan_circulant_family(d, kind, ranges, batch=200000, max_cands=None,
                          out_path=None, top_n=40, seed=None, stats_every=500000):
    """Exhaustive scan over Cartesian product ranges (None = unbounded random).

    ranges: list of d (lo,hi) inclusive integer ranges.  If product is huge,
    iterate in chunks and filter determinant window [THRESH[d], MAXM[d]].
    Returns summary dict; writes incrementally to out_path.
    """
    lo_m, hi_m = THRESH[d], MAXM[d]
    Fc, Fn = dft_matrices(d)
    total = 1
    for (lo, hi) in ranges:
        total *= (hi - lo + 1)
    t0 = time.time()
    best = []
    seen_cands = 0
    n_window = 0
    n_valid = 0
    n_screened = 0
    # generate in chunks by iterating index blocks
    rng = None
    all_exhaustive = max_cands is None
    if not all_exhaustive:
        rng = np.random.default_rng(seed)
    def handle_rows(rows):
        nonlocal best, n_window, n_valid, n_screened
        A = np.asarray(rows, dtype=np.int64)
        if kind in ("circulant", "reverse_circulant"):
            dets = batch_det_circ(A, Fc)
            if kind == "reverse_circulant" and d % 4 != 0:
                pass  # sign only, window uses abs
        else:
            dets = batch_det_neg(A, Fn)
        n_screened += len(A)
        mask = (np.abs(dets) >= lo_m) & (np.abs(dets) <= hi_m)
        idx = np.nonzero(mask)[0]
        n_window += len(idx)
        if len(idx) == 0:
            return
        cand = A[idx].tolist()
        # exact evaluation (serial here; called inside workers in parallel version)
        res, nv, _ = eval_candidates(cand, kind, d, top_n=top_n)
        n_valid += nv
        best.extend(res)
        best.sort(key=lambda x: (-(0 if x["valid"] else 1), -x["r_min"], -x["M"]))
        best = best[:top_n]

    if all_exhaustive:
        # iterate in blocks of batch over the last two axes could be large; use itertools
        it = itertools.product(*[range(lo, hi + 1) for (lo, hi) in ranges])
        buf = []
        for row in it:
            buf.append(row)
            if len(buf) >= batch:
                handle_rows(buf)
                buf = []
                if progress := False:
                    pass
        if buf:
            handle_rows(buf)
    else:
        # random sampling of rows for d>=6 huge spaces
        lat = ranges
        for b in range((max_cands + batch - 1) // batch):
            n = min(batch, max_cands - b * batch)
            rows = np.empty((n, d), dtype=np.int64)
            for k, (lo, hi) in enumerate(lat):
                rows[:, k] = rng.integers(lo, hi + 1, size=n)
            handle_rows(rows.tolist())
    summ = {"family": kind, "d": d, "ranges": ranges, "total_space": total,
            "max_cands": max_cands, "screened": n_screened,
            "n_window": n_window, "n_valid": n_valid,
            "seconds": round(time.time() - t0, 2), "top": best}
    if out_path is not None:
        Path(out_path).write_text(json.dumps(summ, indent=1) + "\n")
    return summ


def rows_circulant_range(d, a0_range, other_range, sum_allowed=(1, 2, 3)):
    """Generate rows with a_0 in a0_range and others in other_range filtered by |sum|.

    Returns a list of tuples.  Used to keep candidate spaces small.
    """
    out = []
    for a0 in range(a0_range[0], a0_range[1] + 1):
        for rest in itertools.product(range(other_range[0], other_range[1] + 1),
                                      repeat=d - 1):
            s = a0 + sum(rest)
            if abs(s) in sum_allowed:
                out.append((a0,) + rest)
    return out
