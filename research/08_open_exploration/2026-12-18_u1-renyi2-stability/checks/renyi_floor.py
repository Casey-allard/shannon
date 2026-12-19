#!/usr/bin/env python3
"""Numerical search for max ||p||_2^2 over the u1 endpoint face F_n.

F_n = {p in Delta(Z7^n): Fourier coefficients vanish on {0,+-1,+-2}^n minus {0}}.
The face is the simplex slice of the Fourier subspace V_n=ker A_n.  The convex
quadratic ||p||^2 attains its maximum at a vertex; we sample vertices by random
linear objectives and then do a local ascent (linearize q -> max p.q).

This is numerical exploration, NOT a proof of optimality.  Requires scipy.
Output: renyi_floor_results.json in this directory.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE / "renyi_floor_results.json"

NSTATE = 7
THETA = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
U1 = 1 / (2 * np.cos(np.pi / 7))


def setup(n):
    """Real Fourier constraints for F_n: A p = b (sum=1 and zero Fourier on H^n-0)."""
    xs = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
    H = [-2, -1, 0, 1, 2]
    reps, seen = [], set()
    for f in itertools.product(H, repeat=n):
        if not any(f):
            continue
        if f in seen:
            continue
        reps.append(f)
        seen.add(f)
        seen.add(tuple(-x for x in f))
    trig = np.exp(2j * np.pi * (xs @ np.array(reps).T) / 7)
    A = np.vstack([trig.real.T, trig.imag.T, np.ones((1, len(xs)))])
    b = np.zeros(A.shape[0])
    b[-1] = 1.0
    return A, b, xs, reps


def H(p):
    q = p[p > 1e-15]
    return float(-np.sum(q * np.log(q)))


def solve_vertex(A, b, c):
    r = linprog(-c, A_eq=A, b_eq=b, bounds=[(0, None)] * len(c), method="highs")
    return r.x if r.success else None


def main():
    out = {"theta": float(THETA), "u1": float(U1), "theta_inv": float(1 / THETA), "results": {}}
    for n, trials, seed in [(1, 1000, 42), (2, 5000, 42), (3, 2000, 42)]:
        A, b, xs, reps = setup(n)
        rng = np.random.default_rng(seed)
        best = 0.0
        bestp = None
        besth = None
        hp = None
        for _ in range(trials):
            p = solve_vertex(A, b, rng.normal(size=len(xs)))
            if p is None:
                continue
            v = float(p @ p)
            if v > best + 1e-14:
                best, bestp = v, p
            h = H(p)
            if besth is None or h < besth:
                besth, hp = h, p
        if bestp is None:
            raise RuntimeError("no LP vertex found")
        # local convex-quadratic ascent: maximize <p,q> over vertices, repeat
        p = bestp.copy()
        steps = 0
        while steps < 50:
            qv = solve_vertex(A, b, p)
            if qv is None or float(qv @ qv) <= float(p @ p) + 1e-13:
                break
            p = qv
            steps += 1
        norm2 = float(p @ p)
        res = float(np.max(np.abs(A @ p - b)))
        out["results"][str(n)] = {
            "trials": trials,
            "seed": seed,
            "face_dim_arnold": int(7 ** n - 5 ** n + 1),
            "best_norm2": norm2,
            "root": float(norm2 ** (1 / n)),
            "support": int(np.sum(p > 1e-9)),
            "max_atom_found": float(p.max()),
            "entropy_of_best_norm_point": H(p),
            "delta_of_best_norm_point": float(H(p) / n - np.log(THETA)),
            "feasibility_max_residual": res,
            "local_ascent_steps": steps,
            "best_entropy_found": besth,
            "entropy_of_best_entropy_vertex": besth / n - np.log(THETA) if besth else None,
            "min_atom": float(p.min()),
        }
        # save best norm vector as sparse support+values (all positive entries)
        supp = np.where(p > 1e-14)[0]
        out["results"][str(n)]["witness"] = {
            "support_lex": [[int(z) for z in xs[i]] for i in supp],
            "values": [float(p[i]) for i in supp],
        }
        print("n", n, "best norm2", norm2, "root", norm2 ** (1 / n),
              "support", len(supp), "H", H(p), flush=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
