#!/usr/bin/env python3
"""Finite-n exploratory probe of the rate-level stability function

    Phi(eta) = liminf_n min { (H(p)+log p^T W_u1^{x n} p)/n :
                             (1/n) log(theta^n p^T W_u1^{x n} p) <= eta }.

This script computes finite-n minima for n=1,2 by SLSQP with analytic gradients,
starting from the endpoint witness in renyi_floor_results.json plus random seeds.
It is exploratory numerics, not a certificate and not the limit.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE / "phi_probe_results.json"
RES = HERE / "renyi_floor_results.json"

NSTATE = 7
THETA = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
U1 = 1 / (2 * np.cos(np.pi / 7))
A = np.zeros((7, 7))
for i in range(7):
    A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 1
W = np.eye(7) + U1 * A


def kronpow(M, n):
    K = np.array([[1.0]])
    for _ in range(n):
        K = np.kron(K, M)
    return K


def load_witness(n):
    d = json.loads(RES.read_text())["results"][str(n)]
    xs = [tuple(z) for z in d["witness"]["support_lex"]]
    vals = d["witness"]["values"]
    p = np.zeros(7 ** n)
    for x, v in zip(xs, vals):
        # lex order index in itertools.product(range(7), repeat=n)
        idx = 0
        for z in x:
            idx = idx * 7 + z
        p[idx] = v
    return p / p.sum()


def entropy(p):
    q = p[p > 1e-15]
    return float(-np.sum(q * np.log(q)))


def make(n):
    Wn = kronpow(W, n)
    N = 7 ** n

    def f(p):
        E = float(p @ Wn @ p)
        v = (entropy(p) + np.log(E)) / n
        g = (-(np.log(np.maximum(p, 1e-300)) + 1) + 2 * (Wn @ p) / E) / n
        return v, g

    def eta(p):
        return float(np.log(THETA ** n * (p @ Wn @ p)) / n)

    def eta_grad(p):
        E = float(p @ Wn @ p)
        return 2 * (Wn @ p) / (n * E)

    return Wn, N, f, eta, eta_grad


def main():
    out = {"theta": float(THETA), "u1": float(U1), "results": {}}
    rng = np.random.default_rng(12345)
    grids = {1: [0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.08, 0.1],
             2: [0.0, 0.0001, 0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.047, 0.048]}
    for n in (1, 2):
        Wn, N, f, eta_f, eta_g = make(n)
        p0 = load_witness(n)
        res = {}
        for e in grids[n]:
            cons_eq = {"type": "eq", "fun": lambda p: np.sum(p) - 1,
                       "jac": lambda p: np.ones(N)}
            cons_in = {"type": "ineq",
                       "fun": lambda p, e=e: e - eta_f(p),
                       "jac": lambda p: -eta_g(p)}
            best = 1e9
            bestp = None
            seeds = [p0]
            for t in range(6):
                seeds.append((1 - t / 6) * p0 + (t / 6) * rng.dirichlet(np.ones(N) * 0.3))
            for p_s in seeds:
                r = minimize(lambda p: f(p)[0], p_s,
                             method="SLSQP", bounds=[(0, 1)] * N,
                             constraints=[cons_eq, cons_in],
                             options={"ftol": 1e-11, "maxiter": 400})
                if np.isfinite(r.fun) and eta_f(r.x) <= e + 1e-7 and r.fun < best:
                    best = float(r.fun)
                    bestp = r.x
            if bestp is None:
                continue
            d = {"value": best, "feasible_eta": eta_f(bestp),
                 "H": entropy(bestp), "support": int(np.sum(bestp > 1e-9)),
                 "constr_violation": float(max(0.0, eta_f(bestp) - e))}
            if d["constr_violation"] > 1e-6:
                d["note"] = "SLSQP constraint violated; discard"
            res[str(e)] = d
            print(n, e, d, flush=True)
        out["results"][str(n)] = res
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
