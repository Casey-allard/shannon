#!/usr/bin/env python3
r"""p75_lib.py -- shared helpers for Phase75 Pod E w1.

Task: n24 = n21 D7633 (+) line(1,2,3) (block_diag), full exact verification.

Reused read-only provenance (copied into this member's scripts/):
  * tensor_lib.py  -- Phase66/70/74 tensor evaluator (TL.trie_stats_np/ref).
  * n21_lib.py     -- Phase74 w1 fast n21 evaluator (NL.buildD/hitting/stats).
  * audit_lib.py   -- Phase74 w5 independent PTC audit library (AL.*).
  * crosscheck.py  -- Phase74 w5 pure-Python recursive PTC evaluator.

This file adds only small glue: the brief-pinned rows, exact free-variable
enumeration of D, an independent int16 brute hitting check, and
Decimal/comparison helpers.
"""
from __future__ import annotations

import json
import math
import os
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import audit_lib as AL  # noqa: E402
import crosscheck as XCHECK  # noqa: E402
import n21_lib as NL  # noqa: E402
import tensor_lib as TL  # noqa: E402

# ---- PHASE75_BRIEF line 7: current n21 D7633 record (canonical RREF) --------
K21_ROWS = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 4, 0, 2, 0, 1, 5, 0, 0, 0, 3, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 3, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 5, 0, 0, 0, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 4, 3, 0, 4, 0, 0, 6, 0, 2, 0, 6, 0, 1],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 3, 0, 0],
]
# ---- PHASE75_BRIEF line 10: line L=(1,2,3) --------------------------------
LINE_ROWS = [[1, 2, 3]]

# ---- old n24 record factor definitions (PHASE72_BASELINE_CLAIMS) -----------
OLD_K18 = AL.K18_D2069
OLD_K6 = AL.K6MIN

STAT_KEYS = ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z", "HminusL"]
CORE_KEYS = ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z"]

# ---- brief-pinned float claims (PHASE75_BRIEF lines 8-10) -------------------
BRIEF_N21 = {
    "n": 21, "rank": 7, "pivots": [0, 1, 2, 3, 4, 5, 13], "D": 7633,
    "nonzero_total": 823542, "bad": 0,
    "stats": {
        "R_phi": 0.9606797317418057,
        "R2": 0.6198393001165323,
        "R_J": 0.43623425454101294,
        "R_full": -0.4941434901343822,
        "Ea": 7.539485984017253,
        "target": 4.43972136265206,
        "C_full": 0.01934003706397179,
        "Z": 7.832192218161073,
    },
    "R_phi_decimal80": ("0.960679731741804039641112140823818700"
                        "8414296847184380401800204474696411"),
    "R_phi_decimal70_w5": ("0.960679731741804039641112140823818700"
                           "841429684718438040180020447470052"),
}

BRIEF_LINE = {
    "n": 3, "rank": 1, "pivots": [0], "D": 3, "nonzero_total": 6, "bad": 0,
    "stats": {
        "R_phi": 0.1524906629536505,
        "R2": 0.08125121108865302,
        "R_J": 0.08125121108865302,
        "R_full": 0.08125121108865302,
        "HminusL": 0.2940346353704522,
        "Z": 1.341830377654359,
    },
}

# Expected additive product float predictions (brief lines 8-10; the brief's
# R_phi interval is reproduced from the two printed factor floats).
BRIEF_PRODUCT = {
    "n": 24, "rank": 8, "pivots": [0, 1, 2, 3, 4, 5, 13, 21], "D": 22899,
    "nonzero_total": 5764800, "bad": 0,
    "stats": {
        "R_phi": 0.9606797317418057 + 0.1524906629536505,
        "R2": 0.7010905112051853,
        "R_J": 0.5174854656296651,
        "R_full": -0.4128922790457292,
        "HminusL": 2.3522770829636175,
        "Ea": 8.30373394712845,
        "target": 4.88975840965778,
        "C_full": 0.01934003706397179 * 0.5878471827791362,
        "Z": 10.50947344195660,
    },
}

# Old n24 record (n18 D2069 (+) K6min), brief/PHASE70/PHASE72 pinned values.
OLD_N24 = {
    "n": 24, "rank": 8, "pivots": [0, 1, 2, 3, 5, 9, 18, 19], "D": 22759,
    "nonzero_total": 5764800, "bad": 0,
    "stats_float_brief": {
        "R_phi": 1.1169961080014525,
        "R_phi_decimal_float": 1.1169961080013862,
        "R2": 0.6929631464546269,
        "R_J": 0.5174412455217761,
        "R_full": -0.3179634361563171,
        "HminusL": 2.3522770829636181,
        "Ea": 8.1302349818002639,
        "target": 4.7875913568376651,
        "C_full": 0.0114515759524865,
        "Z": 10.5094734419566045,
    },
    "decimal70": {
        "R_phi": "1.116996108001386189917092215440440510720954257263294736839726795025941",
        "R2": "0.692963146454534953992042759910214126804420939015882541122186682819878",
        "R_J": "0.517441245521640401207222608616413869179175172938725870595268896249546",
        "R_full": "-0.317963436156398116525530176110721667281780109611305434229560551326566",
        "HminusL": "2.352277082963617528530513754971127902667771756353232859059556110235010",
        "Z": "10.50947344195660018305304136868768907535843460067737604376126445834566",
        "Ea": "8.130234981800392962332145696782028998844391649559822415054904669476732",
        "target": "4.787591356837742190506420941124331591773515611406215307036299420190044",
        "C_full": "0.01145157595248657615037154499143929385431844443729577865280608006805613",
    },
}


def save_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        json.dump(clean(obj), f, indent=1)
    os.replace(tmp, path)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, Decimal):
        return format(o, "f")
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def dec_to_str(d):
    return format(d, "f")


def dec_diff(a, b, prec=90):
    """|a-b| at given Decimal precision; a,b are strings/Decimals."""
    getcontext().prec = prec
    return abs(Decimal(str(a)) - Decimal(str(b)))


def rref_kernel_exact_signed(K, chunk=500_000):
    """Exact enumeration of D = {d in {-1,0,1}^n : K d^T = 0 mod 7}.

    RREF expresses each pivot coordinate uniquely from the free coordinates;
    enumerate all 3^(#free) box assignments to the free columns and keep those
    whose induced pivot coordinates lie in {0,1,6} mod 7.  Returns signed
    int8 rows (-1/0/1), plus RREF R and pivots.
    """
    R, piv = AL.rref_mod7([[int(v) % 7 for v in row] for row in K])
    rk = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int64)
    free = [c for c in range(n) if c not in piv]
    F = len(free)
    total = 3 ** F
    coef = A[:, free].astype(np.int64)
    rows = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        Xf = np.empty((en - st, F), dtype=np.int64)
        t = idx.copy()
        for j in range(F):
            Xf[:, j] = (t % 3) - 1
            t //= 3
        pv = (-(Xf @ coef.T)) % 7
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if not ok.any():
            continue
        X = np.zeros((int(ok.sum()), n), dtype=np.int8)
        pv_ok = pv[ok]
        for i, c in enumerate(piv):
            X[:, c] = np.where(pv_ok[:, i] == 6, -1, pv_ok[:, i]).astype(np.int8)
        X[:, free] = Xf[ok].astype(np.int8)
        rows.append(X)
    D = np.vstack(rows) if rows else np.zeros((0, n), dtype=np.int8)
    return D, R, piv


def brute_hitting_all(K, chunk=131_072):
    """Independent exact int16 brute over every coefficient vector in F_7^r.

    Returns counts including the zero word and excluding it: every nonzero
    rowspace word must have a coordinate in {3,4} mod 7.
    """
    R, piv = AL.rref_mod7([[int(v) % 7 for v in row] for row in K])
    r = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int16)
    total = 7 ** r
    bad = 0
    hit = 0
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        x = idx.copy()
        dig = np.empty((en - st, r), dtype=np.int16)
        for j in range(r - 1, -1, -1):
            dig[:, j] = (x % 7).astype(np.int16)
            x //= 7
        V = (dig @ A) % 7
        h = np.any((V == 3) | (V == 4), axis=1)
        bad += int(np.sum(~h))
        hit += int(np.sum(h))
    return {
        "rank": int(r), "n": int(n), "pivots": [int(p) for p in piv],
        "total_words": int(total), "nonzero_words": int(total - 1),
        "bad_including_zero": int(bad), "bad_nonzero": int(bad - 1),
        "hit": int(hit), "all_nonzero_hit": bool(bad == 1),
    }


def hist_to_str(h):
    return {str(int(k)): int(v) for k, v in sorted(h.items())}


def weight_hist(D):
    wt = (np.asarray(D, dtype=np.int8) != 0).sum(axis=1)
    keys, cnts = np.unique(wt, return_counts=True)
    return {int(k): int(c) for k, c in zip(keys, cnts)}


def convolve_hist(h1, h2):
    out = {}
    for w1, c1 in h1.items():
        for w2, c2 in h2.items():
            out[int(w1) + int(w2)] = out.get(int(w1) + int(w2), 0) + int(c1) * int(c2)
    return out


def stats_from_TL(st):
    """Normalise tensor_lib.trie_stats_np/ref output to STAT_KEYS."""
    return {
        "R_phi": float(st["R_phi"]),
        "R2": float(st["R2"]),
        "R_J": float(st["R_J"]),
        "R_full": float(st["R_full"]),
        "Ea": float(st["Ea"]),
        "target": float(st["target"]),
        "C_full": float(st["C_full"]),
        "Z": float(st["Z"]),
        "HminusL": float(math.log(st["Z"])),
    }


def stats_from_AL(st):
    return {
        "R_phi": float(st["R_phi"]),
        "R2": float(st["R2"]),
        "R_J": float(st["R_J"]),
        "R_full": float(st["R_full"]),
        "Ea": float(st["Ea"]),
        "target": float(st["target"]),
        "C_full": float(st["C_full"]),
        "Z": float(st["Z"]),
        "HminusL": float(st["HminusL"]),
    }


def stats_from_NL(st):
    return {
        "R_phi": float(st["R_phi"]),
        "R2": float(st["R2"]),
        "R_J": float(st["R_J"]),
        "R_full": float(st["R_full"]),
        "Ea": float(st["E_a"]),
        "target": float(st["target"]),
        "C_full": float(st["C_full"]),
        "Z": float(st["Z"]),
        "HminusL": float(math.log(st["Z"])),
    }


def stats_from_XCHECK(st):
    return {
        "R_phi": float(st["R_phi"]),
        "R2": float(st["R2"]),
        "R_J": float(st["R_J"]),
        "R_full": float(st["R_full"]),
        "Ea": None,
        "target": None,
        "C_full": None,
        "Z": None,
        "HminusL": float(st["HminusL"]),
    }


def max_abs_diff_stats(named, keys=None):
    """named: {path_name: stats dict}; returns (maxdiff, diffs, matrix)."""
    keys = keys or STAT_KEYS
    names = list(named.keys())
    maxd = 0.0
    matrix = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            row = {}
            for k in keys:
                a = named[names[i]].get(k)
                b = named[names[j]].get(k)
                if a is None or b is None:
                    continue
                d = abs(float(a) - float(b))
                row[k] = d
                maxd = max(maxd, d)
            matrix[names[i] + " vs " + names[j]] = row
    return maxd, matrix


def compare_to_expected(stats, expected, tol):
    """Return per-key diffs and pass flags against expected float dict."""
    out = {}
    ok = True
    for k, ev in expected.items():
        if k not in stats or stats[k] is None:
            continue
        d = abs(float(stats[k]) - float(ev))
        p = bool(d <= tol.get(k, 1e-12))
        ok = ok and p
        out[k] = {"value": float(stats[k]), "expected": float(ev), "abs_diff": d, "pass": p}
    return ok, out
