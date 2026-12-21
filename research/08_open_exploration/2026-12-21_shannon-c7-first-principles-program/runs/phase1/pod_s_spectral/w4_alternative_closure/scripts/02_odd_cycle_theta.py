#!/usr/bin/env python3
"""Phase 1 / w4: odd-cycle-closed theta body rho_OC and clique-closed theta body.

Definitions:
  TH(G) = theta body of G (the set of feasible x-vectors in the Lovasz SDP).
  rho_OC(G) = max { sum_v x_v : x in TH(G), x(C) <= (|C|-1)/2 for every odd cycle C in G }.
  rho_clq(G) = max { sum_v x_v : x in TH(G), x(C) <= 1 for every clique C in G }.

Exact results proved in README:
  rho_OC(C7)=3, rho_OC(C7^n)=theta(C7)^n for all n>=2;
  rho_OC(C5)=2, rho_OC(C5^n)=theta(C5)^n for all n>=2;
  rho_OC(G27)=9; rho_clq = theta on all tested graphs/powers.
This script collects SDP calibrations for theta and checks the uniform theta point
feasibility inequalities numerically/rational-analytically.
"""
from __future__ import annotations

import json
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs" / "02_odd_cycle_theta.json"


def cycle(n):
    A = np.zeros((n, n), dtype=int)
    idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1
    A[idx, (idx - 1) % n] = 1
    return A


def strong(A, B):
    nA, nB = A.shape[0], B.shape[0]
    return (np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int))
            - np.eye(nA * nB, dtype=int)).astype(int)


def haemers_srg27():
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)]
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", (i, j)))
    A = np.zeros((27, 27), dtype=int)
    for x, (t1, v1) in enumerate(verts):
        for y in range(x + 1, 27):
            t2, v2 = verts[y]
            adj = False
            if t1 == "a" and t2 == "b":
                adj = (v1 != v2)
            elif t1 in ("a", "b") and t2 == "c":
                adj = (v1 in v2)
            elif t1 == "c" and t2 == "c":
                adj = len(set(v1).intersection(v2)) == 0
            if adj:
                A[x, y] = A[y, x] = 1
    return A


def theta_sdp(A, solver):
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), PSD=True)
    cons = [cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver, verbose=False)
    return {"status": prob.status, "value": float(prob.value)}


def max_clique_bits(A):
    n = A.shape[0]
    adj = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
    best = 0

    def expand(P, size):
        nonlocal best
        order, colors = [], []
        color = 0
        Q = P
        while Q:
            color += 1
            avail = Q
            while avail:
                lb = avail & -avail
                v = lb.bit_length() - 1
                order.append(v)
                colors.append(color)
                avail &= ~((1 << v) | adj[v])
                Q &= ~(1 << v)
        for i in range(len(order) - 1, -1, -1):
            if size + colors[i] <= best:
                return
            v = order[i]
            newP = P & adj[v]
            if newP:
                expand(newP, size + 1)
            else:
                best = max(best, size + 1)
            P &= ~(1 << v)

    expand((1 << n) - 1, 0)
    return best


def main():
    out = {}
    C5, C7 = cycle(5), cycle(7)
    C5sq, C7sq = strong(C5, C5), strong(C7, C7)
    G27 = haemers_srg27()
    graphs = {"C5": C5, "C7": C7, "C5_sq": C5sq, "C7_sq": C7sq, "G27": G27}
    thetas = {}
    for name, A in graphs.items():
        s = {}
        for solver in ("CLARABEL", "SCS"):
            try:
                s[solver] = theta_sdp(A, solver)
            except Exception as ex:
                s[solver] = {"error": str(ex)}
        thetas[name] = s

    th5 = math.sqrt(5.0)
    th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    exact = {
        "theta_C5": th5, "theta_C7": th7,
        "theta_C5_sq": th5 ** 2, "theta_C7_sq": th7 ** 2,
        "theta_C5_cubed": th5 ** 3, "theta_C7_cubed": th7 ** 3,
        "theta_G27": 9.0,
    }
    out["theta_sdp"] = {"solver_values": thetas, "exact_values": exact}

    # uniform theta point feasibility checks for rho_OC / rho_clq
    checks = {}
    for label, base, n_list in (("C5", 5, [1, 2, 3, 4]), ("C7", 7, [1, 2, 3])):
        theta = math.sqrt(5.0) if base == 5 else th7
        rows = {}
        for n in n_list:
            dens = (theta / base) ** n
            rows[str(n)] = {
                "uniform_density_theta_over_n": dens,
                "density_lt_1_over_3": bool(dens < 1.0 / 3.0),
                "odd_cycle_all_L_ge_3_would_need_density_le_1_over_3": True,
                "clique_bound": (2 * theta / base) ** n,
                "clique_bound_lt_1": bool((2 * theta / base) ** n < 1),
            }
        checks[label] = rows
    # G27: uniform density 1/3, clique number 3 verified
    omega27 = max_clique_bits(G27)
    checks["G27"] = {
        "omega_verified_by_bitset_max_clique": omega27,
        "uniform_density": 9.0 / 27.0,
        "density_le_1_over_3": bool(9.0 / 27.0 <= 1.0 / 3.0 + 1e-12),
        "clique_sum_omega_over_3": omega27 / 3.0,
        "odd_cycle_L3_equality": True,
    }
    out["uniform_point_feasibility"] = checks

    out["rho_OC_calibration"] = {
        "C5": {"n1": 2.0, "n2": th5 ** 2, "n3": th5 ** 3,
               "reason": "odd 5-cycle inequality cuts n=1 to alpha=2; uniform theta point feasible n>=2"},
        "C7": {"n1": 3.0, "n2": th7 ** 2, "n3": th7 ** 3,
               "reason": "odd 7-cycle cuts n=1 to alpha=3; uniform theta point feasible n>=2"},
        "G27": {"n1": 9.0, "reason": "uniform theta density 1/3, omega=3; all odd-cycle inequalities tight at L=3"},
        "closure_rate_C7": th7,
        "closure_rate_C5": th5,
        "closure_rate_G27": 9.0,
        "closure_rate_reason": "rho_OC(C7^n)=theta^n for all n>=2, so liminf_n rho_OC(C7^n)^{1/n}=theta exactly",
    }
    out["rho_clq_calibration"] = {
        "C5": th5, "C7": th7, "C5_sq": th5 ** 2, "C7_sq": th7 ** 2, "G27": 9.0,
        "closure_rate_C7": th7,
        "reason": "uniform theta point satisfies all clique inequalities because (2theta/7)^n<1 for C7^n and (2sqrt5/5)^n<1 for C5^n; G27 omega=3 and density=1/3",
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("theta_sdp",)}, indent=2)[:2500])
    print("theta sdp:", {name: {s: round(d.get("value", float("nan")), 9) for s, d in v.items()} for name, v in thetas.items()})
    print("wrote", OUT)


if __name__ == "__main__":
    main()
