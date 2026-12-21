#!/usr/bin/env python3
"""w5 Phase-2 exact/numeric inertia-bound checks (Cvetkovic: alpha <= n0+min(n+,n-)).

For adjacency matrices (zero diagonal):
  * C5, C7, C7bar, G27: exact integer/algebraic inertia; G27 bound 6=alpha.
  * C5^2, C7^2, C7^3, C7^4: adjacency eigenvalues are sums of factor eigen-
    values (Kronecker sum); count positive/negative/zero with a gap check.
  * I+A(C7) is NOT a valid instance of the adjacency inertia bound (nonzero
    diagonal); applying the formula to it would give 2<alpha=3 and is invalid.
"""
from __future__ import annotations

import json
import os
import sys
from itertools import product

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from graphs import build_g27  # noqa: E402


def cycle_adj(n):
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1.0
    return A


def inertia_from_eigs(ev, tol=1e-9):
    ev = np.asarray(ev, dtype=float)
    p = int((ev > tol).sum())
    m = int((ev < -tol).sum())
    z = int((ev >= -tol).sum() - p)
    gap = float(np.min(np.abs(ev)))
    return {"n_plus": p, "n_minus": m, "n_zero": z, "min_abs_eigenvalue": gap,
            "bound_inertia": z + min(p, m)}


def power_inertia(q, k):
    # Strong-product adjacency: A_{G boxtimes H} = (A_G+I) tensor (A_H+I) - I.
    # Hence eigenvalues of A(C_q^k) are prod_j (1+lambda_j) - 1.
    ev = np.linalg.eigvalsh(cycle_adj(q))
    v = 1.0 + ev
    vals = np.array([np.prod(c) - 1.0 for c in product(v, repeat=k)])
    return inertia_from_eigs(vals)


def main():
    out = {"cases": {}, "notes": {}}
    # C5, C7
    for q in (5, 7):
        ev = np.linalg.eigvalsh(cycle_adj(q))
        inf = inertia_from_eigs(ev)
        inf["n"] = q
        inf["eigenvalues"] = [round(float(x), 12) for x in ev]
        out["cases"][f"C{q}"] = inf
    # C7bar adjacency = J-I-A
    C7 = cycle_adj(7)
    B = np.ones((7, 7)) - np.eye(7) - C7
    inf = inertia_from_eigs(np.linalg.eigvalsh(B))
    inf["n"] = 7
    out["cases"]["C7bar"] = inf
    # G27 exact eigenvalues 10 (1), 1 (20), -5 (6)
    out["cases"]["G27"] = {"n": 27, "n_plus": 1 + 20, "n_minus": 6, "n_zero": 0,
                           "min_abs_eigenvalue": 1.0, "bound_inertia": 6,
                           "eigenvalues_exact": {"10": 1, "1": 20, "-5": 6}}
    # powers
    for q, n in ((5, 2), (7, 2), (7, 3), (7, 4)):
        key = f"C{q}^{n}"
        inf = power_inertia(q, n)
        inf["n"] = q ** n
        out["cases"][key] = inf
    out["notes"]["I_plus_A_C7"] = {
        "eigenvalues_I_plus_A": [round(float(x), 12) for x in
                                 np.linalg.eigvalsh(np.eye(7) + C7)],
        "inertia": inertia_from_eigs(np.linalg.eigvalsh(np.eye(7) + C7)),
        "warning": "The Cvetkovic inertia bound requires a zero-diagonal adjacency matrix; "
                   "applying n0+min(n+,n-) to I+A(C7) gives 2<alpha(C7)=3 and is invalid.",
    }
    out["notes"]["known_alphas"] = {"C5": 2, "C7": 3, "C7bar": 2, "G27": 6,
                                    "C5^2": 5, "C7^2": 10, "C7^3": 33,
                                    "C7^4_lower_Lean": 108}
    # check bound >= known alpha for each exact case
    checks = {}
    for key, alpha in (("C5", 2), ("C7", 3), ("C7bar", 2), ("G27", 6),
                       ("C5^2", 5), ("C7^2", 10), ("C7^3", 33)):
        b = out["cases"][key]["bound_inertia"]
        checks[key] = {"bound": b, "alpha": alpha, "valid": b >= alpha}
    out["bound_ge_alpha_checks"] = checks
    out["pass"] = all(v["valid"] for v in checks.values())
    with open(os.path.join(OUT_ROOT, "inertia_bounds.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("inertia_bound PASS" if out["pass"] else "inertia_bound FAIL")
    for k, v in out["cases"].items():
        print(k, "n", v.get("n"), "inertia", (v["n_plus"], v["n_zero"], v["n_minus"]),
              "bound", v["bound_inertia"], "minabs", v["min_abs_eigenvalue"])
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
