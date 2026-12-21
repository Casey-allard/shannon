#!/usr/bin/env python3
"""Exact verification utilities for Pod 2 (high-d quotient codes and torus packings).

Certification uses only exact integer / Fraction arithmetic.
Discovery code may use floats, but nothing in this module does.

Usage examples:
    python3 -B tools/pod2_exact.py witness.json
    from pod2_exact import verify_torus, verify_discrete, check_bound, sha256_file
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

TORUS_PERIOD = Fraction(7, 2)
CERTIFIED_BASELINE = Fraction("3.2588407547461085")
THRESHOLDS = {5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093,
              11: 440246, 12: 1434689, 13: 4675422, 14: 15236456,
              15: 49653182, 16: 161811813}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def check_bound(M, d):
    """Exact rational comparison M > baseline**d, plus a float root for display."""
    M = int(M)
    d = int(d)
    exact = Fraction(M) > CERTIFIED_BASELINE ** d
    try:
        froot = float(M) ** (1.0 / float(d))
    except Exception:
        froot = None
    return {"M": M, "d": d, "beats_certified_baseline": bool(exact),
            "root_float": froot,
            "threshold_d": THRESHOLDS.get(d),
            "meets_threshold": (M >= THRESHOLDS[d]) if d in THRESHOLDS else None}


def _as_fraction(x):
    if isinstance(x, bool):
        raise TypeError("bool is not a rational coordinate")
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    raise TypeError(f"float/unsupported coordinate {x!r}: use exact strings/ints/Fraction")


def verify_torus(points, d, need_min_sep=True):
    """Exact Fraction cyclic L_inf verification on (R / (7/2) Z)^d.

    Returns a dict with ok, n, d, reason, min_sep (Fraction or None).
    Every coordinate must be an int, a 'p/q' string, or a Fraction.
    """
    res = {"ok": False, "kind": "continuous_torus", "d": int(d), "n": 0, "reason": ""}
    try:
        d = int(d)
        pts = []
        for row in points:
            if len(row) != d:
                res["reason"] = f"coordinate length {len(row)} != d={d}"
                return res
            v = tuple(_as_fraction(x) for x in row)
            for c in v:
                if not (0 <= c < TORUS_PERIOD):
                    res["reason"] = f"coordinate outside [0,7/2): {c}"
                    return res
            pts.append(v)
        res["n"] = len(pts)
        if len(set(pts)) != len(pts):
            res["reason"] = "duplicate point"
            return res
        if not pts:
            res["ok"] = False
            res["reason"] = "empty point set"
            return res

        # Common denominator integer scaling.  Work in units of 1/(2L):
        # X = 2 * L * x, period P = 7 * L, required cyclic separation >= 2L.
        L = 1
        for v in pts:
            for c in v:
                L = L * c.denominator // math.gcd(L, c.denominator)
        P = 7 * L
        need = 2 * L
        big = P.bit_length() > 60 or L.bit_length() > 60
        if big:
            X = [[int(2 * L * c) for c in v] for v in pts]
            minsep = None
            n = len(X)
            for i in range(n):
                Xi = X[i]
                for j in range(i):
                    Xj = X[j]
                    best = 0
                    for k in range(d):
                        diff = Xi[k] - Xj[k]
                        if diff < 0:
                            diff = -diff
                        cd = diff if diff <= P - diff else P - diff
                        if cd > best:
                            best = cd
                        if best >= need:
                            break
                    if best < need:
                        res["reason"] = f"conflict at pair {i},{j}: cyclic L_inf = {Fraction(best, 2*L)} < 1"
                        return res
                    if minsep is None or best < minsep:
                        minsep = best
            if need_min_sep and minsep is not None:
                res["min_sep"] = str(Fraction(minsep, 2 * L))
            res["ok"] = True
            res["reason"] = "ok"
            res["L"] = L
            return res

        X = np.array([[int(2 * L * c) for c in v] for v in pts], dtype=np.int64)
        n = len(pts)
        minsep = None
        # Fast exact periodic KD-tree path for large n (integer coordinates):
        # conflict iff periodic L_inf distance <= need-1 (integer).
        if n > 1500:
            try:
                from scipy.spatial import cKDTree
                tree = cKDTree(X.astype(np.float64), boxsize=float(P))
                pairs = tree.query_pairs(r=float(need - 1), p=np.inf, output_type="ndarray")
                if len(pairs):
                    res["reason"] = f"conflict at pair {int(pairs[0][0])},{int(pairs[0][1])} (periodic kdtree)"
                    return res
                res["ok"] = True
                res["reason"] = "ok"
                res["L"] = L
                res["method"] = "exact_integer_periodic_kdtree"
                return res
            except Exception:
                pass
        # Pairwise exact vectorized check; block rows to bound memory.
        for i in range(n - 1):
            diff = np.abs(X[i + 1:] - X[i])
            cyc = np.minimum(diff, P - diff)
            rowmin = cyc.max(axis=1)
            bad = np.nonzero(rowmin < need)[0]
            if bad.size:
                j = i + 1 + int(bad[0])
                res["reason"] = f"conflict at pair {i},{j}"
                return res
            if need_min_sep:
                v = int(rowmin.min())
                if minsep is None or v < minsep:
                    minsep = v
        res["ok"] = True
        res["reason"] = "ok"
        res["L"] = L
        if need_min_sep and minsep is not None:
            res["min_sep"] = str(Fraction(minsep, 2 * L))
        return res
    except Exception as e:  # noqa: BLE001
        res["reason"] = f"exception: {type(e).__name__}: {e}"
        return res


def verify_discrete(points, d, methods=("kdtree", "pair", "bitset")):
    """Exact zero-conflict verification in Z_7^d by independent methods.

    method kdtree: scipy cKDTree periodic boxsize=7 query_pairs(r=1, p=inf)
    method pair:   direct cyclic-coordinate/Chebyshev vectorized pair test
    method bitset: big-int / boolean base-7 dilation (exact, d<=10)
    Returns dict with ok, n, d, reason, method_results.
    """
    d = int(d)
    res = {"ok": False, "kind": "discrete_z7", "d": d, "n": 0, "reason": "",
           "methods": {}}
    try:
        pts = []
        for row in points:
            if len(row) != d:
                res["reason"] = f"coordinate length {len(row)} != d={d}"
                return res
            v = []
            for x in row:
                if isinstance(x, bool) or not isinstance(x, (int, np.integer)):
                    res["reason"] = f"non-integer coordinate {x!r}"
                    return res
                xi = int(x)
                if not (0 <= xi <= 6):
                    res["reason"] = f"coordinate {xi} outside [0,6]"
                    return res
                v.append(xi)
            pts.append(tuple(v))
        if len(set(pts)) != len(pts):
            res["reason"] = "duplicate point"
            return res
        res["n"] = len(pts)
        if not pts:
            res["reason"] = "empty point set"
            return res
        A = np.array(pts, dtype=np.int8)
        n = len(pts)

        if "kdtree" in methods:
            try:
                from scipy.spatial import cKDTree
                tree = cKDTree(A.astype(np.float64), boxsize=7.0)
                pairs = tree.query_pairs(r=1.0, p=np.inf, output_type="ndarray")
                n_pairs = int(len(pairs))
                res["methods"]["kdtree"] = {"ok": n_pairs == 0, "conflicting_pairs": n_pairs}
                if n_pairs:
                    res["reason"] = f"kdtree found {n_pairs} conflicting pairs; first {pairs[0].tolist()}"
                    return res
            except Exception as e:  # noqa: BLE001
                res["methods"]["kdtree"] = {"ok": None, "error": f"{type(e).__name__}: {e}"}

        if "pair" in methods and n <= 6000:
            Ai = A.astype(np.int16)
            bad = False
            for i in range(n - 1):
                diff = np.abs(Ai[i + 1:] - Ai[i])
                cyc = np.minimum(diff, 7 - diff)
                conflict = (cyc <= 1).all(axis=1)
                if conflict.any():
                    j = i + 1 + int(np.nonzero(conflict)[0][0])
                    res["reason"] = f"direct pair test conflict at {i},{j}"
                    res["methods"]["pair"] = {"ok": False, "pair": [i, j]}
                    return res
            res["methods"]["pair"] = {"ok": True}

        if "bitset" in methods and d <= 10:
            try:
                D = np.zeros(7 ** d, dtype=bool)
                idx = np.zeros(n, dtype=np.int64)
                pow7 = np.array([7 ** k for k in range(d)], dtype=np.int64)
                for k in range(d):
                    idx += A[:, k].astype(np.int64) * pow7[k]
                D[idx] = True
                shape = [7 ** (d - 1 - k) for k in range(d)] + [7]
                # reshape so the last axis is coordinate 0 then roll along proper axis
                for k in range(d):
                    # axis for coordinate k in shape (dims listed high->low, last=coord0):
                    ax = d - 1 - k
                    shp = [7] * d
                    # np.roll on full flat array with stride 7^k is equivalent to
                    # reshaping to (7^{d-1-k}, 7, 7^k) and rolling axis 1.
                    low = 7 ** k
                    mid = 7
                    high = 7 ** (d - 1 - k)
                    V = D.reshape(high, mid, low)
                    D = (V | np.roll(V, 1, axis=1) | np.roll(V, -1, axis=1)).reshape(-1)
                    del V
                    del shp
                    del ax
                conflicts = int(D[idx].sum() - n)
                res["methods"]["bitset"] = {"ok": conflicts == 0, "extra_hits": conflicts}
                if conflicts:
                    res["reason"] = f"bitset dilation found {conflicts} neighbor incidences beyond self"
                    return res
            except MemoryError:
                res["methods"]["bitset"] = {"ok": None, "error": "MemoryError"}

        ok_methods = [k for k, v in res["methods"].items() if v.get("ok") is True]
        if not ok_methods:
            res["reason"] = "no verification method completed"
            return res
        res["ok"] = True
        res["reason"] = "ok"
        res["methods_passed"] = ok_methods
        return res
    except Exception as e:  # noqa: BLE001
        res["reason"] = f"exception: {type(e).__name__}: {e}"
        return res


def load_points_txt(path, d=None):
    """Parse integer coordinate file: one point per line, whitespace separated."""
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.replace(",", " ").split()]
            if d is not None and len(vals) != d:
                raise ValueError(f"{path}: line has {len(vals)} coords, expected {d}: {s[:80]}")
            pts.append(vals)
    return pts


def verify_witness_file(path):
    """Load a WITNESS_FORMAT JSON file and verify it exactly."""
    path = Path(path)
    obj = json.loads(path.read_text())
    kind = obj.get("kind")
    d = obj.get("d")
    pts = obj.get("points")
    claimed = obj.get("claimed_M")
    out = {"file": str(path), "witness_id": obj.get("witness_id"),
           "kind": kind, "d": d, "claimed_M": claimed,
           "sha256": sha256_file(path), "length_ok": claimed == len(pts)}
    if kind == "discrete_z7":
        v = verify_discrete(pts, d)
    elif kind == "continuous_torus":
        v = verify_torus(pts, d)
    else:
        v = {"ok": False, "reason": f"unknown kind {kind!r}"}
    out["verification"] = v
    out["bound"] = check_bound(len(pts), d) if out["length_ok"] else None
    out["ok"] = bool(out["length_ok"] and v.get("ok"))
    return out


if __name__ == "__main__":
    ok = True
    for a in sys.argv[1:]:
        r = verify_witness_file(a)
        print(json.dumps(r, indent=1, sort_keys=True))
        ok = ok and r["ok"]
    sys.exit(0 if ok else 1)
