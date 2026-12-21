#!/usr/bin/env python3
"""snap.py -- exact rational snapping / separation-pattern LP / integer MILP toolkit.

Setting: packings of M points in the cyclic torus (R / (7/2) Z)^d with
pairwise cyclic L_inf distance >= 1.  A verified rational packing of M points
in dimension d certifies Theta(C7) >= M^(1/d) (standard rational torus-cube
blow-up theorem).

Everything in the certification path is exact (int / Fraction).  Float data
are treated as the exact dyadic rationals they represent (IEEE-754 float64);
no numerical heuristic is ever reported as certified.

Main entry points
-----------------
exact_margin(points, ...)               exact Fraction cyclic L_inf margin
certified_float_margin(points, ...)     float64 margin + rigorous error bound
snap_round_to_exact(points, Q0=2, ...)  round to even-denominator grid until
                                        exact check passes (doubling Q)
separation_pattern(points, ...)         pick active coordinate / orientation /
                                        wrap lift per pair
solve_separation_lp(points, ...)        HiGHS max-margin LP on a fixed pattern
recover_rational_from_lp(...)           continued-fraction rationalization of
                                        an LP solution + exact verification
milp_pack(d, M, Q, ...)                 direct integer MILP on denominator Q
verify_grid(Y, Q, ...)                  exact integer-grid verification
grid_witness(Y, Q, ...)                 WITNESS_FORMAT JSON builder

Scaling notes (direct MILP)
---------------------------
The direct integer MILP uses 4 * d * M(M-1)/2 binary variables (z^+/z^- for the
two orientations and w^+/w^- for the wrap lift) plus M*d integer coordinates,
and about 6*d*M(M-1)/2 + M(M-1)/2 linear rows.  Binary count is quadratic in M:

    M=10, d=5  ->  900 binaries
    M=20, d=5  -> 3,800 binaries
    M=40, d=5  -> 15,600 binaries
    M=367,d=5  -> 1,343,220 binaries   (not tractable directly)

Use the direct MILP for M <= ~40 (low d) or for local patches; for large M use
shifted-lattice/relaxation construction followed by snap_round_to_exact or the
separation-pattern LP (which has only M*d + 1 continuous variables and
M(M-1) linear inequalities and behaves as a sparse difference-constraint LP).
"""
from __future__ import annotations

import math
from fractions import Fraction

PERIOD = Fraction(7, 2)
CERTIFIED_BASELINE = Fraction("3.2588407547461085")
THRESHOLDS = {5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093,
              11: 440246, 12: 1434689, 13: 4675422, 14: 15236456,
              15: 49653182, 16: 161811813}

# ---------------------------------------------------------------------------
# Exact scalar helpers
# ---------------------------------------------------------------------------


def _as_fraction(x):
    """Convert int/str/Fraction/np scalar/float to an exact Fraction.

    A float is converted via Fraction.from_float, i.e. to the exact dyadic
    rational it represents (never via its decimal repr).
    """
    if isinstance(x, bool):
        raise TypeError("bool is not a rational coordinate")
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    if isinstance(x, float):
        if not math.isfinite(x):
            raise ValueError(f"non-finite float coordinate {x!r}")
        return Fraction.from_float(x)
    # numpy scalars without importing numpy at module load
    try:
        import numpy as np
        if isinstance(x, np.floating):
            xv = float(x)
            if not math.isfinite(xv):
                raise ValueError(f"non-finite coordinate {x!r}")
            return Fraction.from_float(xv)
        if isinstance(x, np.integer):
            return Fraction(int(x))
    except ImportError:  # pragma: no cover
        pass
    raise TypeError(f"unsupported coordinate type {type(x).__name__}: {x!r}")


def _to_exact_points(points, d=None, period=PERIOD):
    """Validate shape and convert all coordinates to Fractions in [0, period)."""
    period = _as_fraction(period)
    pts = []
    for row in points:
        v = tuple(_as_fraction(x) for x in row)
        if d is not None and len(v) != int(d):
            raise ValueError(f"coordinate length {len(v)} != d={d}")
        for c in v:
            if not (0 <= c < period):
                raise ValueError(f"coordinate {c} outside [0,{period})")
        pts.append(v)
    if pts and len({len(v) for v in pts}) != 1:
        raise ValueError("ragged point set")
    return pts


def _integer_grid(pts, period=PERIOD):
    """Common-denominator integer representation.

    Returns (X, L, P) with P = period * L integer and X[i][k] = L*x_{i,k}.
    Coordinates live in [0, P); the exact cyclic distance threshold for
    separation >= 1 is L integer units.
    """
    period = _as_fraction(period)
    L = period.denominator
    for v in pts:
        for c in v:
            L = L // math.gcd(L, c.denominator) * c.denominator
    P = period.numerator * (L // period.denominator)
    X = [[c.numerator * (L // c.denominator) for c in v] for v in pts]
    return X, L, P


def _wrap_frac(x, period):
    return x - period * (x // period)


def _ceil_int(x):
    """ceil of a Fraction/int."""
    if isinstance(x, Fraction):
        return -((-x.numerator) // x.denominator)
    return math.ceil(x)


def _even_ceil(n):
    n = int(n)
    if n <= 2:
        return 2
    return n if n % 2 == 0 else n + 1


# ---------------------------------------------------------------------------
# Exact and float-certified margins
# ---------------------------------------------------------------------------


def exact_margin(points, d=None, period=PERIOD, need_min_sep=True):
    """Exact cyclic L_inf margin of float/Fraction/int points.

    Treats every float entry as its exact dyadic rational value, so the result
    is a proof about those exact coordinates.  Uses numpy int64 when the common
    denominator grid fits, otherwise arbitrary-precision Python integers.

    Returns dict:
      ok, n, d, min_sep (Fraction), min_margin (Fraction), pair [i,j],
      L (grid denominator), exact=True.
    """
    pts = _to_exact_points(points, d=d, period=period)
    M = len(pts)
    if M == 0:
        raise ValueError("empty point set")
    dim = len(pts[0])
    res = {"ok": False, "n": M, "d": dim, "exact": True, "pair": None}
    if M == 1:
        res.update({"ok": True, "min_sep": None, "min_margin": None,
                    "reason": "single point"})
        return res
    X, L, P = _integer_grid(pts, period)
    res["L"] = L
    minsep = None
    best_pair = None
    if P.bit_length() < 62:
        import numpy as np
        Xi = np.array(X, dtype=np.int64)
        for i in range(M - 1):
            diff = np.abs(Xi[i + 1:] - Xi[i])
            cyc = np.minimum(diff, P - diff)
            rowmax = cyc.max(axis=1)
            v = int(rowmax.min())
            if minsep is None or v < minsep:
                minsep = v
                j = int(rowmax.argmin())
                best_pair = [i, i + 1 + j]
    else:
        for i in range(M - 1):
            Xi_ = X[i]
            for j in range(i + 1, M):
                Xj_ = X[j]
                best = 0
                for k in range(dim):
                    diff = Xi_[k] - Xj_[k]
                    if diff < 0:
                        diff = -diff
                    cd = diff if diff <= P - diff else P - diff
                    if cd > best:
                        best = cd
                        if best * 2 >= P:
                            break
                if minsep is None or best < minsep:
                    minsep = best
                    best_pair = [i, j]
    ms = Fraction(minsep, L)
    res["min_sep"] = ms
    res["min_margin"] = ms - 1
    res["min_sep_int"] = minsep
    res["pair"] = best_pair
    res["ok"] = bool(ms >= 1)
    res["reason"] = "ok" if res["ok"] else "below 1"
    return res


def certified_float_margin(points, d=None, period=PERIOD):
    """Float64 min cyclic distance plus a rigorous rounding-error bound.

    The floats are interpreted as exact real numbers x.  The float64 evaluation
    of min(max_k min(|dx|, T-|dx|)) is compared against a conservative bound
    (every sub/abs/min/max step in binary64 carries relative error <= 2^-53):

        |float_value - true_value| <= 16 * 2^-53 * T.

    Hence true min separation >= float_min_sep - err_bound.  This is weaker
    than, and cross-checked against, exact_margin() on the exact dyadics.
    """
    import numpy as np
    pts = _to_exact_points(points, d=d, period=period)
    M = len(pts)
    dim = len(pts[0])
    T = float(period)
    if M < 2:
        return {"n": M, "d": dim, "min_sep_float": None,
                "eps_certified_lower": None, "err_bound": 0.0}
    Xf = np.array([[float(c) for c in v] for v in pts], dtype=np.float64)
    mhat = None
    pair = None
    for i in range(M - 1):
        diff = np.abs(Xf[i + 1:] - Xf[i])
        cyc = np.minimum(diff, T - diff)
        rowmax = cyc.max(axis=1)
        v = float(rowmax.min())
        if mhat is None or v < mhat:
            mhat = v
            pair = [i, i + 1 + int(rowmax.argmin())]
    u = 2.0 ** -53
    err = 16.0 * u * T
    out = {"n": M, "d": dim, "min_sep_float": mhat, "pair": pair,
           "err_bound": err, "eps_certified_lower": mhat - err - 1.0}
    try:
        ex = exact_margin(pts, d=dim, period=period)
        out["exact_min_sep"] = ex["min_sep"]
        out["float_vs_exact_gap"] = abs(float(ex["min_sep"]) - mhat)
    except Exception as e:  # noqa: BLE001
        out["exact_error"] = f"{type(e).__name__}: {e}"
    return out


# ---------------------------------------------------------------------------
# Rounding to a common even denominator and exact verification
# ---------------------------------------------------------------------------


def _validate_Q(Q, period):
    Q = int(Q)
    if Q <= 0:
        raise ValueError("Q must be positive")
    if (period * Q).denominator != 1:
        raise ValueError(f"Q={Q} does not make period*Q={period * Q} integral")
    return Q, int(period * Q)


def round_points_to_grid(points, Q, d=None, period=PERIOD):
    """Exact nearest-grid rounding.

    Q must make P = period*Q = 7Q/2 an integer (any even Q works).  Each
    coordinate x (an exact dyadic float or Fraction) is mapped to

        Y = floor(Q*x + 1/2)  mod P     so that |Y/Q - x| <= 1/(2Q).

    Rounding is done with exact integer arithmetic (no float product error).
    Returns integer array (numpy int64 when P < 2^62, else nested Python ints).
    """
    Q, P = _validate_Q(Q, period)
    pts = _to_exact_points(points, d=d, period=period)
    Y = []
    for v in pts:
        row = []
        for c in v:
            a, b = c.numerator, c.denominator
            y = (2 * a * Q + b) // (2 * b)  # floor(Q*x + 1/2)
            row.append(y % P)
        Y.append(row)
    if P.bit_length() < 62:
        import numpy as np
        return np.array(Y, dtype=np.int64)
    return Y


def verify_grid(Y, Q, d=None, period=PERIOD, need_min_sep=True):
    """Exact verification of integer grid coordinates Y/Q on the torus."""
    Q, P = _validate_Q(Q, period)
    rows = [list(map(int, row)) for row in Y]
    if not rows:
        return {"ok": False, "reason": "empty", "n": 0, "d": 0, "Q": Q}
    M = len(rows)
    dim = len(rows[0]) if d is None else int(d)
    if any(len(r) != dim for r in rows):
        return {"ok": False, "reason": "ragged", "n": M, "d": dim, "Q": Q}
    for r in rows:
        for c in r:
            if not (0 <= c < P):
                return {"ok": False, "reason": f"coordinate {c} outside [0,{P})",
                        "n": M, "d": dim, "Q": Q}
    res = {"ok": False, "n": M, "d": dim, "Q": Q, "P": P}
    if M == 1:
        res.update({"ok": True, "reason": "single point", "min_sep": None,
                    "min_margin": None})
        return res
    minsep = None
    pair = None
    if P.bit_length() < 62:
        import numpy as np
        X = np.array(rows, dtype=np.int64)
        for i in range(M - 1):
            diff = np.abs(X[i + 1:] - X[i])
            cyc = np.minimum(diff, P - diff)
            rowmax = cyc.max(axis=1)
            v = int(rowmax.min())
            if minsep is None or v < minsep:
                minsep = v
                pair = [i, i + 1 + int(rowmax.argmin())]
    else:
        for i in range(M - 1):
            Xi_ = rows[i]
            for j in range(i + 1, M):
                Xj_ = rows[j]
                best = 0
                for k in range(dim):
                    diff = Xi_[k] - Xj_[k]
                    if diff < 0:
                        diff = -diff
                    cd = diff if diff <= P - diff else P - diff
                    if cd > best:
                        best = cd
                        if best * 2 >= P:
                            break
                if minsep is None or best < minsep:
                    minsep = best
                    pair = [i, j]
    res["min_sep_int"] = minsep
    res["min_sep"] = Fraction(minsep, Q)
    res["min_margin"] = Fraction(minsep - Q, Q)
    res["pair"] = pair
    res["ok"] = bool(minsep >= Q)
    res["reason"] = "ok" if res["ok"] else f"conflict at pair {pair}: {Fraction(minsep, Q)} < 1"
    return res


def snap_round_to_exact(points, Q0=2, max_iters=64, d=None, period=PERIOD,
                        auto_start=False):
    """Round points to a common even denominator grid until exact check passes.

    Guarantee: if the input points (as exact dyadics) have min cyclic L_inf
    distance >= 1 + eps with eps > 0, then every Q >= 1/eps satisfies

        cyc(y_i - y_j) >= cyc(x_i - x_j) - 1/Q >= 1 + eps - 1/Q >= 1,

    because nearest-grid rounding moves every coordinate by at most 1/(2Q).
    The smallest even Q satisfying Q >= 1/eps is returned as guaranteed_Q.

    Starting from Q0 (or, with auto_start=True, from the largest power of two
    <= guaranteed_Q), Q is doubled until verify_grid passes.  Each attempt is
    recorded.  Exact verification is the only acceptance criterion.
    """
    ex = exact_margin(points, d=d, period=period)
    eps = ex["min_margin"]  # Fraction or None for M=1
    guaranteed_Q = None
    if eps is not None and eps > 0:
        guaranteed_Q = _even_ceil(_ceil_int(Fraction(1, 1) / eps))
    Q = _even_ceil(int(Q0))
    if Q < 2:
        Q = 2
    if auto_start and guaranteed_Q is not None:
        q = 2
        while q * 2 <= guaranteed_Q:
            q *= 2
        Q = max(2, q)
    attempts = []
    for _ in range(int(max_iters)):
        Y = round_points_to_grid(points, Q, d=d, period=period)
        v = verify_grid(Y, Q, d=d, period=period)
        attempts.append({"Q": Q, "ok": bool(v["ok"]),
                         "min_sep": v.get("min_sep"),
                         "pair": v.get("pair")})
        if v["ok"]:
            return {"ok": True, "Q": Q, "P": int(period * Q), "Y": Y,
                    "verify": v, "attempts": attempts,
                    "exact_input_margin": ex["min_margin"],
                    "exact_input_min_sep": ex["min_sep"],
                    "guaranteed_Q": guaranteed_Q,
                    "iterations": len(attempts)}
        Q *= 2
    return {"ok": False, "attempts": attempts,
            "exact_input_margin": ex["min_margin"],
            "guaranteed_Q": guaranteed_Q,
            "reason": f"no exact pass within {max_iters} doublings"}


def grid_witness(Y, Q, d, witness_id, method, notes="", period=PERIOD,
                 source=None):
    """Build a WITNESS_FORMAT continuous_torus dict from grid coordinates Y/Q."""
    Q, P = _validate_Q(Q, period)
    rows = [list(map(int, row)) for row in Y]
    points = [[str(Fraction(y, Q)) for y in row] for row in rows]
    if source is None:
        source = {"pod": "pod2_torus_highd", "agent": "lq-p2-w13",
                  "method": method}
    else:
        source = dict(source)
        source.setdefault("method", method)
    return {"witness_id": witness_id, "kind": "continuous_torus",
            "d": int(d), "claimed_M": len(rows), "points": points,
            "source": source, "notes": notes}


def witness_from_fractions(points, d, witness_id, method, notes="", source=None):
    """Build a WITNESS_FORMAT continuous_torus dict from exact Fractions."""
    pts = _to_exact_points(points, d=d)
    if source is None:
        source = {"pod": "pod2_torus_highd", "agent": "lq-p2-w13",
                  "method": method}
    else:
        source = dict(source)
        source.setdefault("method", method)
    return {"witness_id": witness_id, "kind": "continuous_torus",
            "d": int(d), "claimed_M": len(pts),
            "points": [[str(c) for c in v] for v in pts],
            "source": source, "notes": notes}


# ---------------------------------------------------------------------------
# Separation-pattern LP
# ---------------------------------------------------------------------------


def separation_pattern(points, d=None, period=PERIOD):
    """Choose an active coordinate, orientation and wrap lift for every pair.

    Returns a list of constraints (u, v, k, shift) meaning

        y_{u,k} - y_{v,k} + shift * period  >=  margin

    with the convention that the chosen lift lies in [0, period/2] at the input
    configuration.  shift is in {-1, 0, 1}.
    """
    pts = _to_exact_points(points, d=d, period=period)
    X, L, P = _integer_grid(pts, period)
    M = len(pts)
    dim = len(pts[0])
    pattern = []
    min_abs = None
    for i in range(M - 1):
        Xi = X[i]
        for j in range(i + 1, M):
            Xj = X[j]
            best_abs = -1
            best = None
            for k in range(dim):
                raw = Xi[k] - Xj[k]
                if 2 * raw > P:
                    r = raw - P
                elif 2 * raw < -P:
                    r = raw + P
                else:
                    r = raw
                ar = abs(r)
                if ar > best_abs:
                    best_abs = ar
                    best = (raw, r, k)
            raw, r, k = best
            t = (raw - r) // P
            if r >= 0:
                u, v, shift = i, j, -t
            else:
                u, v, shift = j, i, t
            pattern.append((u, v, k, int(shift)))
            if min_abs is None or best_abs < min_abs:
                min_abs = best_abs
    return {"pattern": pattern, "M": M, "d": dim, "L": L, "P": P,
            "input_min_sep": Fraction(min_abs, L) if min_abs is not None else None}


def pattern_exact_margin(y, pattern, period=PERIOD):
    """Exact minimum lifted margin over a fixed separation pattern."""
    T = _as_fraction(period)
    vals = []
    for u, v, k, shift in pattern:
        vals.append(y[u][k] - y[v][k] + shift * T)
    return min(vals), max(vals)


def solve_separation_lp(points, pattern=None, d=None, period=PERIOD,
                        time_limit=None):
    """Max-margin LP for a fixed separation pattern (continuous relaxation).

    Variables y_{i,k} in [0,T], m in [0,T/2].  For every pattern constraint:

        m <= y_{u,k} - y_{v,k} + shift*T <= T - m

    Maximize m with scipy.optimize.linprog (HiGHS).  The LP solution is a float
    vector; rational recovery is a separate explicit step
    (recover_rational_from_lp / lp_and_recover).
    """
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    pts = _to_exact_points(points, d=d, period=period)
    M = len(pts)
    dim = len(pts[0])
    if pattern is None:
        pattern = separation_pattern(pts, d=dim, period=period)["pattern"]
    T = _as_fraction(period)
    Tf = float(T)
    n = M * dim + 1
    mcol = M * dim
    ncon = len(pattern)
    rows = []
    cols = []
    data = []
    b_ub = []
    r = 0
    for u, v, k, shift in pattern:
        iu = u * dim + k
        iv = v * dim + k
        # -y_u + y_v + m <= shift*T
        rows += [r, r, r]
        cols += [iu, iv, mcol]
        data += [-1.0, 1.0, 1.0]
        b_ub.append(float(shift) * Tf)
        r += 1
        # y_u - y_v + m <= T - shift*T
        rows += [r, r, r]
        cols += [iu, iv, mcol]
        data += [1.0, -1.0, 1.0]
        b_ub.append(Tf - float(shift) * Tf)
        r += 1
    A = coo_matrix((data, (rows, cols)), shape=(r, n)).tocsr()
    c = np.zeros(n)
    c[mcol] = -1.0
    bounds = [(0.0, Tf)] * (M * dim) + [(0.0, Tf / 2.0)]
    opts = {"presolve": True}
    if time_limit is not None:
        opts["time_limit"] = float(time_limit)
    res = linprog(c, A_ub=A, b_ub=np.array(b_ub), bounds=bounds,
                  method="highs", options=opts)
    out = {"ok": bool(res.success), "status": int(res.status),
           "message": str(res.message), "n_constraints": ncon,
           "n_variables": n, "nnz": int(A.nnz),
           "max_margin_float": None, "y_float": None}
    if res.x is not None:
        out["max_margin_float"] = float(res.x[mcol])
        out["y_float"] = [float(v) for v in res.x[:M * dim]]
    out["M"] = M
    out["d"] = dim
    return out


def recover_rational_from_lp(y_float, M, dim, period=PERIOD,
                             denom_bounds=(4, 16, 64, 256, 1024, 4096, 16384,
                                           65536, 262144, 1048576, 4194304,
                                           16777216, 67108864),
                             full_verify=True):
    """Rationalize a float LP solution by Fraction.limit_denominator and
    verify exactly (first exact pass wins).

    Returns dict with ok, denom_bound, y (list of Fractions), exact_margin.
    """
    T = _as_fraction(period)
    y_float = list(map(float, y_float))
    for D in denom_bounds:
        y = []
        for i in range(M):
            row = []
            for k in range(dim):
                f = Fraction(y_float[i * dim + k]).limit_denominator(int(D))
                row.append(_wrap_frac(f, T))
            y.append(row)
        if full_verify:
            ex = exact_margin(y, d=dim, period=period)
            ok = ex["ok"]
            em = ex["min_sep"]
        else:
            em = None
            ok = False
        if ok:
            return {"ok": True, "denom_bound": int(D), "y": y,
                    "exact_margin": em,
                    "max_denominator_used": max(
                        c.denominator for row in y for c in row)}
    return {"ok": False, "tried_denom_bounds": list(denom_bounds)}


def lp_and_recover(points, d=None, period=PERIOD, time_limit=None,
                   pattern=None):
    """Convenience: separation pattern -> max-margin LP -> exact recovery.

    Order of exact recovery attempts:
      1. continued-fraction rationalization of the HiGHS float solution for
         increasing denominator bound, checking the FULL cyclic L_inf cond;
      2. if the float solution itself has an exactly certified margin > 1
         (as dyadics), snap_round_to_exact with guaranteed denominator.
    """
    pts = _to_exact_points(points, d=d, period=period)
    M = len(pts)
    dim = len(pts[0])
    pat = separation_pattern(pts, d=dim, period=period)
    lp = solve_separation_lp(pts, pattern=pat["pattern"], d=dim, period=period,
                             time_limit=time_limit)
    out = {"M": M, "d": dim, "pattern_input_min_sep": pat["input_min_sep"],
           "lp": {k: v for k, v in lp.items() if k != "y_float"}}
    if not lp["ok"] or lp["y_float"] is None:
        out["recovered"] = {"ok": False, "reason": "LP not optimal"}
        return out
    rec = recover_rational_from_lp(lp["y_float"], M, dim, period=period)
    out["recovered"] = {"ok": rec["ok"], "method": None}
    if rec["ok"]:
        out["recovered"] = {"ok": True, "method": "limit_denominator",
                            "denom_bound": rec["denom_bound"],
                            "exact_margin": rec["exact_margin"],
                            "max_denominator_used":
                                rec["max_denominator_used"],
                            "y": rec["y"]}
        return out
    # fallback: snap the float LP vertex if it is itself > 1 separated
    yf = [[lp["y_float"][i * dim + k] for k in range(dim)] for i in range(M)]
    ex = exact_margin(yf, d=dim, period=period)
    out["lp_float_exact_margin"] = ex["min_margin"]
    if ex["ok"] and ex["min_margin"] is not None and ex["min_margin"] > 0:
        sn = snap_round_to_exact(yf, d=dim, period=period, auto_start=True)
        if sn["ok"]:
            y = [[Fraction(int(sn["Y"][i][k]), sn["Q"]) for k in range(dim)]
                 for i in range(M)]
            em = exact_margin(y, d=dim, period=period)
            out["recovered"] = {"ok": True, "method": "snap_lp_vertex",
                                "Q": sn["Q"], "exact_margin": em["min_sep"],
                                "y": y}
            return out
    out["recovered"] = {"ok": False, "reason": "rationalization and snap failed"}
    return out


# ---------------------------------------------------------------------------
# Direct integer MILP on a common denominator Q
# ---------------------------------------------------------------------------


def milp_pack(d, M, Q, target_sep=None, time_limit=None,
              maximize_margin=False, period=PERIOD, verbose=False,
              fix_origin=True):
    """Direct integer MILP on the grid (1/Q) * Z_P, P = period*Q.

    Variables
      Y_{i,k} in {0,...,P-1} integer coordinates (i=0..M-1, k=0..d-1);
      per pair i<j, per coordinate k:
        z^+_{ij,k}, z^-_{ij,k} binary orientation selectors,
        w^+_{ij,k}, w^-_{ij,k} binary wrap lifts;
      optional slack s in [0, P//2] integer to maximize grid margin.

    For z^+ = 1 (i is ahead of j along coordinate k) we enforce

        target <= Y_{i,k} - Y_{j,k} + P * w^+ <= P - target,

    and symmetrically for z^- (with Y_j - Y_i).  Exactly the two arcs of
    length P - 2*target on the circle are accepted, so the single inequality
    Y_i - Y_j + P w >= target is NOT sufficient by itself.  The disjunction is
    encoded with big-M = P + target (3P/2 when maximizing margin s <= P//2):

        D + P w^+ - M z^+ >= target - M
        D + P w^+ + M z^+ <= P - target + M
        -D + P w^- - M z^- >= target - M
        -D + P w^- + M z^- <= P - target + M
        w^+ <= z^+,  w^- <= z^-,  z^+ + z^- <= 1,
        sum_k (z^+_{ij,k} + z^-_{ij,k}) >= 1.

    target_sep is in integer grid units (default Q, i.e. margin >= 1).
    The optimization is a feasibility problem (zero objective) unless
    maximize_margin=True.  A returned Y is verified exactly with verify_grid;
    an infeasibility claim is only made when HiGHS reports status 2.

    With fix_origin=True (default) the first point is pinned to the origin
    (Y_{0,k}=0).  This is without loss of generality by translation invariance
    of the torus and cuts the search space by a factor P^d.
    """
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    Q, P = _validate_Q(Q, period)
    d = int(d)
    M = int(M)
    if M < 1 or d < 1:
        raise ValueError("M and d must be positive")
    if target_sep is None:
        target_sep = Q
    target_sep = int(target_sep)
    if not maximize_margin:
        if target_sep < 0 or target_sep > P // 2:
            return {"ok": False, "status": "bad_target",
                    "reason": f"target_sep={target_sep} outside [0,{P//2}]",
                    "Q": Q, "P": P}
    else:
        target_sep = P // 2  # only used for big-M sizing
    nY = M * d
    npairs = M * (M - 1) // 2
    base = nY
    nbin = npairs * d * 4
    s_col = None
    nvar = base + nbin
    if maximize_margin:
        s_col = nvar
        nvar += 1
    Mb = P + target_sep
    rows_l = []
    cols_l = []
    data_l = []
    lb_rows = []
    ub_rows = []
    r = 0

    def add_row(entries, lb, ub):
        nonlocal r
        for c_, v_ in entries:
            rows_l.append(r)
            cols_l.append(c_)
            data_l.append(float(v_))
        lb_rows.append(lb)
        ub_rows.append(ub)
        r += 1

    INF = np.inf
    p = 0
    for i in range(M - 1):
        for j in range(i + 1, M):
            pair_sum_entries = []
            for k in range(d):
                off = base + (p * d + k) * 4
                zp, zm, wp, wm = off, off + 1, off + 2, off + 3
                yi = i * d + k
                yj = j * d + k
                pair_sum_entries += [(zp, 1.0), (zm, 1.0)]
                if maximize_margin:
                    # D + P w - M z - s >= -M
                    add_row([(yi, 1), (yj, -1), (wp, P), (zp, -Mb), (s_col, -1)],
                            -Mb, INF)
                    # D + P w + M z + s <= P + M
                    add_row([(yi, 1), (yj, -1), (wp, P), (zp, Mb), (s_col, 1)],
                            -INF, P + Mb)
                    # -D + P w - M z - s >= -M
                    add_row([(yi, -1), (yj, 1), (wm, P), (zm, -Mb), (s_col, -1)],
                            -Mb, INF)
                    # -D + P w + M z + s <= P + M
                    add_row([(yi, -1), (yj, 1), (wm, P), (zm, Mb), (s_col, 1)],
                            -INF, P + Mb)
                else:
                    add_row([(yi, 1), (yj, -1), (wp, P), (zp, -Mb)],
                            target_sep - Mb, INF)
                    add_row([(yi, 1), (yj, -1), (wp, P), (zp, Mb)],
                            -INF, P - target_sep + Mb)
                    add_row([(yi, -1), (yj, 1), (wm, P), (zm, -Mb)],
                            target_sep - Mb, INF)
                    add_row([(yi, -1), (yj, 1), (wm, P), (zm, Mb)],
                            -INF, P - target_sep + Mb)
                add_row([(wp, 1), (zp, -1)], -INF, 0)
                add_row([(wm, 1), (zm, -1)], -INF, 0)
                add_row([(zp, 1), (zm, 1)], -INF, 1)
            add_row(pair_sum_entries, 1, INF)
            p += 1
    A = coo_matrix((data_l, (rows_l, cols_l)), shape=(r, nvar)).tocsr()
    c = np.zeros(nvar)
    if maximize_margin:
        c[s_col] = -1.0
    integrality = np.ones(nvar)
    lb = np.zeros(nvar)
    ub = np.ones(nvar)
    for idx in range(nY):
        lb[idx] = 0
        ub[idx] = P - 1
    if fix_origin:
        for k in range(d):
            lb[k] = 0
            ub[k] = 0
    if maximize_margin:
        lb[s_col] = 0
        ub[s_col] = P // 2
    bounds = Bounds(lb, ub)
    constraints = LinearConstraint(A, np.array(lb_rows, dtype=float),
                                   np.array(ub_rows, dtype=float))
    opts = {"presolve": True, "mip_rel_gap": 0.0, "disp": bool(verbose)}
    if time_limit is not None:
        opts["time_limit"] = float(time_limit)
    res = milp(c=c, integrality=integrality, bounds=bounds,
               constraints=constraints, options=opts)
    out = {"Q": Q, "P": P, "d": d, "M": M, "target_sep": target_sep,
           "maximize_margin": bool(maximize_margin),
           "n_variables": nvar, "n_binary": nbin, "n_rows": int(r),
           "status": int(res.status), "message": str(res.message),
           "success": bool(res.success)}
    if res.x is not None:
        xv = np.asarray(res.x, dtype=float)
        Y = np.rint(xv[:nY]).astype(np.int64).reshape(M, d)
        max_int_dev = float(np.max(np.abs(xv[:nY] - np.rint(xv[:nY]))))
        bin_idx = np.arange(base, base + nbin) if nbin else np.array([], dtype=int)
        bin_dev = 0.0
        if nbin:
            bin_dev = float(np.max(np.abs(xv[bin_idx] - np.rint(xv[bin_idx]))))
        out["integrality_residual"] = max(max_int_dev, bin_dev)
        v = verify_grid(Y, Q, d=d, period=period)
        out["verify"] = {k: v[k] for k in ("ok", "min_sep", "min_margin", "pair", "reason") if k in v}
        out["Y"] = Y.tolist()
        if v["ok"] and out["integrality_residual"] < 1e-6:
            out["ok"] = True
            out["certified"] = True
            if maximize_margin:
                out["grid_margin_int"] = int(np.rint(xv[s_col]))
                out["grid_margin"] = Fraction(out["grid_margin_int"], Q)
        else:
            out["ok"] = False
    else:
        out["ok"] = False
    out["infeasible_certified"] = bool(int(res.status) == 2)
    return out


# ---------------------------------------------------------------------------
# JSON / bound helpers
# ---------------------------------------------------------------------------


def to_jsonable(obj):
    """Recursively convert Fraction/numpy values into JSON-safe values."""
    if isinstance(obj, Fraction):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    try:
        import numpy as np
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
    except ImportError:  # pragma: no cover
        pass
    return obj


def check_bound(M, d):
    """Exact rational comparison M > CERTIFIED_BASELINE**d, plus root float."""
    M = int(M)
    d = int(d)
    exact = Fraction(M) > CERTIFIED_BASELINE ** d
    try:
        froot = float(M) ** (1.0 / float(d))
    except Exception:  # pragma: no cover
        froot = None
    return {"M": M, "d": d, "beats_certified_baseline": bool(exact),
            "root_float": froot,
            "threshold_d": THRESHOLDS.get(d),
            "meets_threshold": (M >= THRESHOLDS[d]) if d in THRESHOLDS else None}
