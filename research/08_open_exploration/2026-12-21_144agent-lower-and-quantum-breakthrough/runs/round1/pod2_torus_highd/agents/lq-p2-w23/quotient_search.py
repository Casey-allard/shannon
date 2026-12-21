#!/usr/bin/env python3
"""Structured B-avoiding subspace families and quotient-graph searches.

Reads blocks.json (from find_blocks.py).  Builds product subspaces,
random cube-injective subspaces, computes F = pi(B)\\{0}, exact |F|,
numerical Hoffman bounds and randomized independent-set lower bounds.
All decisions about H cap B = {0}, about F and about independence of a coset
index set are exact (integer arithmetic mod 7).
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import coset_toolkit as ct  # noqa: E402
from find_blocks import is_cube_injective  # noqa: E402

THETA = 3.3176672073940954
TARGET = {8: 12721, 9: 41455, 10: 135093, 11: 440246, 12: 1434689,
          13: 4675422, 14: 15236456, 15: 49653182, 16: 161811813}


def load_blocks():
    b = json.loads((HERE / "blocks.json").read_text())["blocks"]
    atomic = {1: np.array(b["m1_d2"]["A"], dtype=np.int64),
              2: np.array(b["m2_d5"]["A"], dtype=np.int64),
              3: np.array(b["m3_d7"]["A"], dtype=np.int64),
              4: np.array(b["m4_d10"]["A"], dtype=np.int64)}
    dmax = {1: 2, 2: 5, 3: 7, 4: 10}
    return atomic, dmax


ATOMIC, DMAX = load_blocks()
ATOMIC_ORDER = [1, 2, 3, 4]


def _partitions_m(m):
    """All multisets (nondecreasing tuples) of atomic block sizes summing to m."""
    out = []

    def rec(rem, lo, cur):
        if rem == 0:
            out.append(tuple(cur))
            return
        for p in ATOMIC_ORDER:
            if p >= lo and p <= rem:
                rec(rem - p, p, cur + [p])

    rec(m, 1, [])
    return out


def _assign_d(parts, d, cap=None):
    """Find d_i <= dmax(m_i), d_i >= m_i, sum d_i = d.  Returns list or None."""
    res = [None]
    r = len(parts)

    def rec(i, rem, cur):
        if res[0] is not None:
            return
        if i == r:
            if rem == 0:
                res[0] = list(cur)
            return
        m = parts[i]
        hi = min(DMAX[m], rem - sum(parts[j] for j in range(i + 1, r)))
        for di in range(hi, m - 1, -1):
            rec(i + 1, rem - di, cur + [di])
            if res[0] is not None:
                return

    rec(0, d, [])
    return res[0]


def find_product(d, m):
    """Block-diagonal product A (m x d) with cube-injective blocks, or None."""
    for parts in _partitions_m(m):
        ds = _assign_d(parts, d)
        if ds is None:
            continue
        A = np.zeros((m, d), dtype=np.int64)
        ro = 0
        co = 0
        for mi, di in zip(parts, ds):
            A[ro:ro + mi, co:co + di] = ATOMIC[mi][:, :di]
            ro += mi
            co += di
        if is_cube_injective(A):
            return A, {"parts_m": list(parts), "parts_d": list(ds)}
    return None, None


def random_cube_injective(m, d, rng, max_trials=20000):
    """Random m x d matrix injective on the cube (if probability reasonable)."""
    # quick expected-cost guard
    for _ in range(max_trials):
        A = rng.integers(0, 7, size=(m, d), dtype=np.int64)
        # fast test via subset sums
        S = np.zeros((1, m), dtype=np.int64)
        ok = True
        for i in range(d):
            T = (S + A[:, i][None, :]) % 7
            S = np.concatenate([S, T], axis=0)
        w = 7 ** np.arange(m, dtype=np.int64)
        codes = S @ w
        if len(np.unique(codes)) == 2 ** d:
            return A
    return None


# --------------------------------------------------------------------------- #
# numerical diagnostics
# --------------------------------------------------------------------------- #


def hoffman_bound(F_codes, m):
    """Numerical Lovasz/Hoffman-type spectral bound for Cay(F_7^m, F).

    EIGENVALUE BOUND ONLY: lambda_min from an FFT over (Z/7)^m (float).
    Returns alpha <= N*(-lmin)/(|F|-lmin) (Hoffman) and lambda_min.
    Numerical diagnostic, never a certificate.
    """
    N = 7 ** m
    arr = np.zeros(N, dtype=np.float64)
    arr[np.asarray(F_codes, dtype=np.int64)] = 1.0
    spec = np.fft.fftn(arr.reshape((7,) * m))
    # trivial eigenvalue = |F| ; all eigenvalues are real because F symmetric
    ev = spec.real.reshape(-1)
    lmin = float(ev.min())
    deg = float(len(F_codes))
    if lmin < 0:
        hof = N * (-lmin) / (deg - lmin)
    else:
        hof = float(N)
    return {"lambda_min_float": lmin, "degree": int(len(F_codes)),
            "hoffman_alpha_float": hof}


def saturating_ratio(vals, d, k):
    p = 7 ** k
    return {"s_min_for_threshold": math.ceil(TARGET[d] / p),
            "s_max_theta": math.floor(THETA ** d / p + 1e-9),
            "N": 7 ** (d - k), "D_size": 2 ** d,
            "packing_bound_floor_N_over_D": (7 ** (d - k)) // (2 ** d)}


# --------------------------------------------------------------------------- #
# randomized independent set (clique in complement) solver on the quotient
# --------------------------------------------------------------------------- #


def greedy_independent_set(F_bool, m, target, restarts=200, time_limit=10.0,
                           seed=0, start_pool=200):
    """Randomized greedy for S subset of F_7^m with pairwise diffs not in F.

    F_bool: boolean array of length 7^m, F_bool[code] True iff code in F.
    Returns best S (list of codes) found and count of restarts.
    """
    N = 7 ** m
    rng = np.random.default_rng(seed)
    m_ = m
    weights = 7 ** np.arange(m_, dtype=np.int64)
    # decoded vectors of all vertices
    V = ct.decode_codes(np.arange(N, dtype=np.int64), m_)  # (N, m) int64
    best = []
    t0 = time.time()
    it = 0
    pool = min(N, start_pool)
    while time.time() - t0 < time_limit:
        it += 1
        if it > restarts:
            break
        # start vertex: sampled (or cycle for small N)
        st = int(rng.integers(N)) if N > pool else int(rng.integers(N))
        S = [st]
        cand = np.arange(N, dtype=np.int64)
        cand = cand[cand != st]
        # filter relative to S
        sv = V[st]
        D = (V[cand] - sv) % 7
        dc = D @ weights
        cand = cand[~F_bool[dc]]
        while cand.size:
            # choose a random candidate
            j = int(rng.integers(cand.size))
            v = int(cand[j])
            S.append(v)
            cand = np.delete(cand, j)
            if cand.size == 0:
                break
            D = (V[cand] - V[v]) % 7
            dc = D @ weights
            cand = cand[~F_bool[dc]]
        if len(S) > len(best):
            best = S
            if len(best) >= target:
                break
    return best, it


def verify_independent_codes(S, F_codes, m):
    ok, info = _verify_codes(S, F_codes, m)
    return ok, info


def _verify_codes(S, F_codes, m):
    Fset = set(int(x) for x in F_codes)
    V = ct.decode_codes(np.asarray(S, dtype=np.int64), m).astype(np.int64)
    n = len(V)
    bad = 0
    for i in range(n):
        for j in range(i + 1, n):
            c = int((((V[i] - V[j]) % 7) * (7 ** np.arange(m))).sum())
            if c == 0 or c in Fset:
                bad += 1
    return bad == 0, {"n": n, "conflicts": bad}


# --------------------------------------------------------------------------- #
# main analysis routines
# --------------------------------------------------------------------------- #


def analyze_A(A, d, do_fft=True, do_greedy=False, greedy_time=5.0,
              target_s=None, seed=0, label=""):
    """Given cube-injective A (m x d), build H=ker(A), compute |F| etc."""
    A = np.asarray(A, dtype=np.int64) % 7
    m, dd = A.shape
    assert dd == d
    if not is_cube_injective(A):
        raise ValueError("A not cube-injective")
    H = ct.kernel_basis_f7(A.tolist(), d)
    assert len(H) == d - m
    av = ct.find_B_in_H_mitm(H, d)
    assert not av["found"], av
    qp = ct.quotient_projection(H, d)
    k = qp["k"]
    t0 = time.time()
    F, m2 = ct.build_connection_set(qp["P"], d)
    assert m2 == m
    N = 7 ** m
    out = {"label": label, "d": int(d), "k": int(k), "m": int(m), "N": N,
           "F_size": int(len(F)), "F_density": len(F) / N,
           "H_size": 7 ** k,
           "rate_H_only": float(7 ** (k / d)),
           "threshold_T": TARGET.get(d),
           "rate_if_alpha_reaches_theta_bound": float(
               (THETA ** d) ** (1.0 / d)),
           "residual_s": saturating_ratio(F, d, k),
           "time_build_F_s": time.time() - t0}
    # exact packing bound using |D| = 2^d is also in residual_s
    if do_fft and m <= 7:
        try:
            out["hoffman"] = hoffman_bound(F, m)
            h = out["hoffman"]["hoffman_alpha_float"]
            out["M_hoffman_float"] = (7 ** k) * h
            out["rate_hoffman_float"] = (out["M_hoffman_float"]) ** (1.0 / d)
        except Exception as e:  # noqa: BLE001
            out["hoffman_error"] = f"{type(e).__name__}: {e}"
    if do_greedy:
        F_bool = np.zeros(N, dtype=bool)
        F_bool[F] = True
        if target_s is None:
            target_s = out["residual_s"]["s_min_for_threshold"]
        t1 = time.time()
        best, it = greedy_independent_set(F_bool, m, target_s,
                                          restarts=10 ** 9,
                                          time_limit=greedy_time, seed=seed)
        ok, info = _verify_codes(best, F, m)
        out["greedy"] = {"best_s": len(best), "target_s": int(target_s),
                         "restarts": it, "time": time.time() - t1,
                         "verified_independent": bool(ok),
                         "conflicts": info["conflicts"],
                         "M_best": 7 ** k * len(best),
                         "rate_best": float((7 ** k * len(best)) ** (1.0 / d)),
                         "beats_threshold": bool(7 ** k * len(best) >= TARGET.get(d, 10 ** 18)),
                         "best_codes": [int(x) for x in best] if len(best) <= 300 else None,
                         "best_size_only": len(best)}
    return out, H, F


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "table"
    rng = np.random.default_rng(20261221)
    res = {}

    if mode == "products":
        # product table for d=9..16 at maximal product k
        table = []
        for d in range(9, 17):
            best = None
            for m in range(1, 9):
                A, info = find_product(d, m)
                if A is not None:
                    best = (m, A, info)
                    break
            if best is None:
                continue
            m, A, info = best
            k = d - m
            row = {"d": d, "m": m, "k": k, "blocks": info,
                   "rate_H_only": 7 ** (k / d),
                   "T": TARGET[d], "H_beats_threshold": 7 ** k >= TARGET[d],
                   "H_size": 7 ** k,
                   "theta_kmax": math.floor(d * math.log(THETA, 7) + 1e-12),
                   "count_kmax": d - math.ceil(d * math.log(2, 7))}
            # exact F work only up to d=14
            if d <= 14:
                out, H, F = analyze_A(A, d, do_fft=True, do_greedy=False,
                                      label=f"product-d{d}-k{k}")
                row.update({kk: out[kk] for kk in
                            ["F_size", "F_density", "hoffman", "M_hoffman_float",
                             "rate_hoffman_float", "residual_s", "time_build_F_s"]})
                row["H_basis"] = H
                row["A"] = A.tolist()
            table.append(row)
            print(json.dumps(row, indent=1, default=str)[:2000], flush=True)
        (HERE / "product_table.json").write_text(json.dumps(table, indent=1, default=str))

    elif mode == "random":
        # For each d in 9..14, for feasible k, search random cube-injective A
        # and report best |F| and greedy independent set sizes.
        results = []
        cases = []
        for d in range(9, 15):
            for k in range(1, d):
                m = d - k
                smin = math.ceil(TARGET[d] / 7 ** k)
                smax = math.floor(THETA ** d / 7 ** k + 1e-9)
                if smin <= smax and m >= 4 and m <= 7:
                    cases.append((d, k, m, smin, smax))
        print("cases:", cases, flush=True)
        for (d, k, m, smin, smax) in cases:
            # how many random matrices can we sample/test within budget?
            mean_rel = (3 ** d - 1) / (2.0 * 7 ** m)
            if mean_rel > 12:
                print(f"skip random d={d} k={k} m={m} mean_rel={mean_rel:.1f}")
                continue
            t0 = time.time()
            ntrial = 0
            found = []
            max_try = 4000 if d <= 11 else 400
            while ntrial < max_try and time.time() - t0 < 25:
                ntrial += 1
                A = random_cube_injective(m, d, rng, max_trials=1)
                if A is None:
                    continue
                H = ct.kernel_basis_f7(A.tolist(), d)
                found.append(A)
                if len(found) >= 3:
                    break
            row = {"d": d, "k": k, "m": m, "smin": smin, "smax": smax,
                   "n_found": len(found), "trials": ntrial,
                   "time": time.time() - t0}
            bestF = None
            for A in found:
                out, H, F = analyze_A(A, d, do_fft=(m <= 6),
                                      do_greedy=False, label=f"rand-d{d}-k{k}")
                if bestF is None or out["F_size"] < bestF[0]["F_size"]:
                    bestF = (out, H, F, A)
            if bestF:
                out, H, F, A = bestF
                row.update({kk: out[kk] for kk in
                            ["F_size", "F_density", "hoffman", "residual_s"]})
                # greedy independent set search time boxed
                gt = 6.0
                out2, _, _ = analyze_A(A, d, do_fft=False, do_greedy=True,
                                       greedy_time=gt, target_s=smin,
                                       seed=123, label=f"rand-d{d}-k{k}")
                row["greedy"] = out2.get("greedy")
                row["rate_best"] = out2.get("greedy", {}).get("rate_best")
                row["beats"] = out2.get("greedy", {}).get("beats_threshold")
                row["H_basis"] = H
                row["A"] = A.tolist()
            results.append(row)
            print(json.dumps({kk: vv for kk, vv in row.items()
                              if kk not in ("H_basis", "A", "greedy")}, default=str),
                  "greedy:", (row.get("greedy") or {}).get("best_s"),
                  flush=True)
        (HERE / "random_quotient_results.json").write_text(
            json.dumps(results, indent=1, default=str))

    else:
        print("usage: quotient_search.py [products|random]")


if __name__ == "__main__":
    main()
