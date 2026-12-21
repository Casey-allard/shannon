#!/usr/bin/env python3
"""Lead method: iterative separation-pattern LP for unit-cube packings on the
continuous torus (R/(7/2)Z)^d.

For a fixed pattern (for every pair: a coordinate k and orientation sigma) the
constraints
    1 + s <= sigma*(x_i,k - x_j,k) <= L - 1 - s
are linear, and cyclic L_inf >= 1 is implied.  Maximizing s over the pattern
via scipy HiGHS LP and re-selecting the pattern from the current positions gives
a monotone local-improvement / repair iteration.  If s>0, rationalizing the LP
vertex gives an exact Fraction witness (verified with tools/pod2_exact.py).
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
POD = HERE.parent.parent
sys.path.insert(0, str(POD / "tools"))
from pod2_exact import verify_torus, check_bound  # noqa: E402

L = 3.5


def cyc_diffs(X):
    """X (M,d) positions; return pair index and cyclic distances (P,d) and signed."""
    M, d = X.shape
    iu = np.triu_indices(M, 1)
    dx = X[iu[0]] - X[iu[1]]
    ad = np.abs(dx)
    cd = np.minimum(ad, L - ad)
    return iu, dx, cd


def choose_pattern(X, rng=None):
    iu, dx, cd = cyc_diffs(X)
    P = len(iu[0])
    k = np.argmax(cd, axis=1)
    sign = np.sign(dx[np.arange(P), k])
    sign[sign == 0] = 1.0
    if rng is not None:
        # randomize ties a little to escape cycles
        mx = cd[np.arange(P), k]
        tie = (cd >= mx[:, None] - 1e-9)
        # count ties >1
        multi = np.nonzero(tie.sum(axis=1) > 1)[0]
        for p in multi:
            choices = np.nonzero(tie[p])[0]
            k[p] = choices[int(rng.integers(len(choices)))]
            sign[p] = rng.choice([-1.0, 1.0]) if abs(dx[p, k[p]]) < 1e-9 else np.sign(dx[p, k[p]])
    return iu, k, sign, cd, dx


def solve_pattern_lp(X, iu, k, sign, maxiter=20000):
    """Solve max-slack LP for fixed pattern; return (s, Xnew, status)."""
    M, d = X.shape
    P = len(iu[0])
    nvar = M * d + 1  # x variables + s
    # fix x[0, :] = 0 via bounds
    lb = np.full(nvar, -1e3)
    ub = np.full(nvar, 1e3)
    lb[:d] = 0.0
    ub[:d] = 0.0
    lb[-1] = -2.0
    ub[-1] = 0.75
    rows = []
    cols = []
    vals = []
    b = np.zeros(2 * P)
    r = 0
    for p in range(P):
        i = int(iu[0][p]); j = int(iu[1][p])
        kk = int(k[p])
        sg = 1.0 if sign[p] >= 0 else -1.0
        # variables: x_{i,kk} - x_{j,kk}
        a_i = i * d + kk
        a_j = j * d + kk
        # constraint 1: -sg*(x_i - x_j) + s <= -1
        rows += [r, r, r]
        cols += [a_i, a_j, nvar - 1]
        vals += [-sg, sg, 1.0]
        b[r] = -1.0
        r += 1
        # constraint 2: sg*(x_i - x_j) + s <= L-1
        rows += [r, r, r]
        cols += [a_i, a_j, nvar - 1]
        vals += [sg, -sg, 1.0]
        b[r] = L - 1.0
        r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(2 * P, nvar)).tocsr()
    c = np.zeros(nvar)
    c[-1] = -1.0  # minimize -s
    res = linprog(c, A_ub=A, b_ub=b, bounds=list(zip(lb, ub)), method="highs",
                  options={"presolve": True, "time_limit": 120})
    if res.x is None:
        return None, None, res.message
    s = float(res.x[-1])
    Xnew = res.x[:M * d].reshape(M, d)
    return s, Xnew, res.message


def exact_rationalize(Xnew, tol=1e-6):
    """Rationalize coordinates mod L and verify exact torus packing."""
    Xmod = np.mod(Xnew, L)
    for maxden in (2000, 20000, 200000, 2000000, 20000000):
        pts = []
        for row in Xmod:
            rr = []
            ok = True
            for v in row:
                fr = Fraction(float(v)).limit_denominator(maxden)
                # map into [0,L)
                fr = fr % Fraction(7, 2)
                if abs(float(fr) - float(v)) > 1e-5:
                    ok = False
                    break
                rr.append(fr)
            if not ok:
                break
            pts.append(rr)
        if len(pts) != len(Xmod):
            continue
        v = verify_torus(pts, Xmod.shape[1], need_min_sep=False)
        if v["ok"]:
            return pts, v, maxden
    return None, None, None


def run(M, d, X0, iters=60, seed=0, verbose=True, save_prefix="lead_pattern"):
    rng = np.random.default_rng(seed)
    X = np.asarray(X0, dtype=float) % L
    best_s = -9.0
    best_X = None
    seen = set()
    for it in range(iters):
        iu, k, sign, cd, dx = choose_pattern(X, rng if it > 0 else None)
        s, Xnew, msg = solve_pattern_lp(X, iu, k, sign)
        if Xnew is None:
            if verbose:
                print(f"  iter {it}: LP failed {msg}", flush=True)
            break
        Xnew = Xnew % L
        iu2, dx2, cd2 = cyc_diffs(Xnew)
        minsep = float(cd2.max(axis=1).min())
        if verbose and (it < 5 or it % 5 == 0 or s > best_s + 1e-9):
            print(f"  M={M} d={d} it={it} LP s={s:.9f} minsep={minsep:.9f} best_s={best_s:.6f}", flush=True)
        if s > best_s + 1e-12 or minsep > (best_s if best_X is None else -1):
            if minsep >= (best_s if best_X is not None else -1) - 1e-12:
                best_s = min(s, minsep - 1.0) if False else s
                best_X = Xnew.copy()
        if s > 1e-7 or minsep > 1.0 + 1e-7:
            best_s = s
            best_X = Xnew.copy()
            break
        # pattern signature to detect cycles
        sig = (k.tobytes(), np.sign(sign).astype(np.int8).tobytes())
        if sig in seen:
            # perturb positions slightly to break degeneracy
            X = Xnew + rng.normal(0, 2e-3, size=Xnew.shape)
        else:
            seen.add(sig)
            X = Xnew
    if best_X is None:
        best_X = X
        best_s = -9
    # final improvement: try a few random tie-break restarts from best_X
    return best_X, best_s


def save_witness(pts, d, M, tag):
    from fractions import Fraction
    spts = []
    for row in pts:
        rr = []
        for fr in row:
            fr = Fraction(fr) % Fraction(7, 2)
            rr.append(str(fr))
        spts.append(rr)
    out = {
        "witness_id": f"pod2-torus-d{d}-M{M}-{tag}-v1",
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": M,
        "points": spts,
        "source": {"pod": "pod2_torus_highd", "agent": "lq-pod2",
                   "method": "iterative separation-pattern LP (HiGHS) + exact Fraction rationalization"},
        "notes": "verified exact Fraction cyclic L_inf >= 1; cyclic torus (R/(7/2)Z)^d",
    }
    p = HERE / f"witness_torus_d{d}_M{M}_{tag}.json"
    p.write_text(json.dumps(out))
    return p
