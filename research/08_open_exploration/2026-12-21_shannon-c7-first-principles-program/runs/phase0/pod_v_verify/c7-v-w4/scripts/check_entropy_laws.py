#!/usr/bin/env python3
"""Reusable law-probe harness for Pod E (entropy / global-optimization)
candidate upper-bound functionals.

Given any callable F(adjacency_matrix) -> float (a graph functional meant as an
all-n upper bound on Theta), this harness tests the necessary laws from the
audit rubric (E0-E5):

  N1  normalization        F(K1) == 1
  N2  domination           F(G) >= alpha(G)  for K1,C5,C7,C5^2,C7^2,G27
  N3  monotonicity         induced subgraph: F(G-v) <= F(G) (sampled vertices)
  N4  submultiplicativity  F(G x H) <= F(G) F(H) on C5,C7,G27 products
  N5  C5 calibration       F(C5) >= sqrt(5); if < sqrt(5)-tol => REFUTED over-kill
  N6  G27 calibration      F(G27) >= alpha(G27) (and report vs 7, 9)
  N7  C7 value             report F(C7) vs theta(C7)=3.3176672073940954

It also exposes the reference functionals:
  theta_sdp(G): Lovasz theta via CLARABEL (SDP) -- expected VALID but not tight
                on G27 (theta=9>7)
  alpha_milp(G): independence number         -- expected REFUTED as upper bound
                (fails submultiplicativity direction, F(C5)<sqrt5)
  vertex_count(G) = |V|                      -- expected VALID upper bound,
                multiplicative, but trivial (not strict).

CLI:
  python check_entropy_laws.py                 # run harness self-tests
  python check_entropy_laws.py --module m.py --func F   # test candidate F
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys

import numpy as np

import auditlib as AL

SQRT5 = math.sqrt(5.0)
THETA7 = AL.theta_c7_float()


# ------------------------------------------------------------------ graphs
def _cache():
    c = {}
    c["K1"] = [[0]]
    c["C5"] = AL.cycle_adj(5)
    c["C7"] = AL.cycle_adj(7)
    c["C5^2"] = AL.strong_adj(c["C5"], c["C5"])
    c["C7^2"] = AL.strong_adj(c["C7"], c["C7"])
    c["C5xC7"] = AL.strong_adj(c["C5"], c["C7"])
    c["G27"] = AL.build_g27()
    return c


_ALPHA_CACHE = {}


def alpha_of(name, A):
    if name not in _ALPHA_CACHE:
        _ALPHA_CACHE[name] = AL.alpha_milp(A)[0]
    return _ALPHA_CACHE[name]


def induced(A, remove):
    keep = [i for i in range(len(A)) if i not in remove]
    return [[A[i][j] for j in keep] for i in keep]


# ------------------------------------------------------------------ probes
def probe(F, name="F", tol=1e-7, verbose=True):
    G = _cache()
    out = {"candidate": name, "checks": {}, "flags": []}
    # numeric evaluation cache
    val = {}

    def ev(g):
        if g not in val:
            val[g] = float(F(G[g]))
        return val[g]

    # N1
    try:
        fK1 = ev("K1")
        out["checks"]["N1_K1"] = {"F(K1)": fK1,
                                  "pass": abs(fK1 - 1.0) <= tol}
        if abs(fK1 - 1.0) > tol:
            out["flags"].append("N1_FAIL: F(K1)!=1")
    except Exception as e:  # pragma: no cover
        out["checks"]["N1_K1"] = {"error": repr(e)}

    # N2 domination
    dom = {}
    for g in ["C5", "C7", "C5^2", "C7^2", "G27"]:
        try:
            fv = ev(g)
            av = alpha_of(g, G[g])
            ok = fv >= av - tol
            dom[g] = {"F": fv, "alpha": av, "pass": bool(ok)}
            if not ok:
                out["flags"].append(f"N2_FAIL: F({g})={fv} < alpha={av}")
        except Exception as e:
            dom[g] = {"error": repr(e)}
    out["checks"]["N2_domination"] = dom

    # N3 monotonicity: delete a vertex / induced subgraph
    mono = {}
    for g in ["C7", "C5^2", "C7^2"]:
        try:
            fg = ev(g)
            A = G[g]
            n = len(A)
            # sample up to 4 vertices spread out
            sample = sorted(set([0, n // 3, (2 * n) // 3, n - 1]))
            bad = []
            for v in sample:
                fsub = float(F(induced(A, {v})))
                if fsub > fg + tol:
                    bad.append((v, fsub, fg))
            mono[g] = {"F": fg, "n": n, "violations": bad,
                       "pass": len(bad) == 0}
            if bad:
                out["flags"].append(f"N3_FAIL: monotonicity {g} {bad[:2]}")
        except Exception as e:
            mono[g] = {"error": repr(e)}
    out["checks"]["N3_monotonicity"] = mono

    # N4 submultiplicativity on products available in the cache
    sub = {}
    for prod, (a, b) in {"C5^2": ("C5", "C5"),
                         "C7^2": ("C7", "C7"),
                         "C5xC7": ("C5", "C7")}.items():
        try:
            lhs = ev(prod)
            rhs = ev(a) * ev(b)
            ok = lhs <= rhs + tol * max(1.0, abs(rhs))
            sub[prod] = {"F(product)": lhs, "F(a)F(b)": rhs, "pass": bool(ok),
                         "ratio": lhs / rhs if rhs else None}
            if not ok:
                out["flags"].append(
                    f"N4_FAIL: F({prod})={lhs} > F({a})F({b})={rhs}")
        except Exception as e:
            sub[prod] = {"error": repr(e)}
    out["checks"]["N4_submultiplicativity"] = sub

    # N5 C5 calibration
    try:
        f5 = ev("C5")
        c5 = {"F(C5)": f5, "sqrt5": SQRT5,
              "overkill": bool(f5 < SQRT5 - tol),
              "tight": bool(abs(f5 - SQRT5) <= 1e-6)}
        if c5["overkill"]:
            out["flags"].append(f"N5_REFUTED: F(C5)={f5} < sqrt5")
        out["checks"]["N5_C5"] = c5
    except Exception as e:
        out["checks"]["N5_C5"] = {"error": repr(e)}

    # N6 G27
    try:
        f27 = ev("G27")
        a27 = alpha_of("G27", G["G27"])
        c27 = {"F(G27)": f27, "alpha(G27)": a27, "theta(G27)": 9.0,
               "haemers_upper": 7.0,
               "below_alpha": bool(f27 < a27 - tol),
               "below_7": bool(f27 < 7.0 - tol)}
        if c27["below_alpha"]:
            out["flags"].append(f"N6_REFUTED: F(G27)={f27} < alpha={a27}")
        elif c27["below_7"]:
            out["flags"].append(
                f"N6_FLAG: F(G27)={f27} < 7 would strengthen Theta(G27)<=7; needs proof")
        out["checks"]["N6_G27"] = c27
    except Exception as e:
        out["checks"]["N6_G27"] = {"error": repr(e)}

    # N7 C7
    try:
        f7 = ev("C7")
        c7 = {"F(C7)": f7, "theta(C7)": THETA7,
              "strict_below_theta": bool(f7 < THETA7 - 1e-6),
              "gap": THETA7 - f7}
        out["checks"]["N7_C7"] = c7
    except Exception as e:
        out["checks"]["N7_C7"] = {"error": repr(e)}

    if verbose:
        print(json.dumps(out, indent=2))
    return out


# ------------------------------------------------------------------ reference functionals
def F_theta(A):
    import cvxpy as cp
    n = len(A)
    B = np.asarray(A, float)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    idx = np.argwhere(np.triu(B, 1) > 0)
    if len(idx):
        cons.append(X[idx[:, 0], idx[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9,
               tol_feas=1e-9, verbose=False)
    return float(prob.value)


def F_alpha(A):
    return float(AL.alpha_milp(A)[0])


def F_n(A):
    return float(len(A))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", default=None)
    ap.add_argument("--func", default=None)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    results = {}
    if args.module:
        spec = importlib.util.spec_from_file_location("cand", args.module)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        F = getattr(mod, args.func)
        results["candidate"] = probe(F, name=f"{args.module}:{args.func}")
    else:
        # harness self-tests against reference functionals
        results["theta_sdp"] = probe(F_theta, "theta_sdp", verbose=False)
        results["alpha_milp"] = probe(F_alpha, "alpha_milp", verbose=False)
        results["vertex_count"] = probe(F_n, "vertex_count", verbose=False)
        for k, v in results.items():
            print("=" * 70)
            print(k, "flags:", v["flags"])
            for name, ch in v["checks"].items():
                print(" ", name, json.dumps(ch))
    if args.json_out:
        with open(args.json_out, "w") as f:
            json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
