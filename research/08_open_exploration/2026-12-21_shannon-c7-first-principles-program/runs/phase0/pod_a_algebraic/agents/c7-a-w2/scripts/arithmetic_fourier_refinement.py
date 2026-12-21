#!/usr/bin/env python3
r"""Arithmetic Fourier-support refinement of the Delsarte LP.

Lemma (proved in README, verified here): for any independent I subset Z7^n and any
nontrivial character y,  hat(1_I)(y) = sum_{x in I} zeta^{<x,y>} = sum_{j=0}^6 n_j zeta^j.
Since Phi_7(zeta)=1+zeta+...+zeta^6 is the minimal polynomial of zeta=zeta_7,
hat(1_I)(y)=0 iff n_0=...=n_6, which forces 7 | |I|.  Hence:
       7 does not divide |I|   ==>   hat(1_I)(y) != 0 for every nontrivial y
                             ==>   a_hat(y) = |hat(1_I)(y)|^2/|I| > 0 for every y != 0.
This is extra information not present in the Delsarte LP (which only knows a_hat(y)>=0).

Finite-level relaxation computed here (type-reduced / Aut(C7^n)-averaged):
For integer M let T_n(M) = max t  s.t.  a is in the Delsarte primal polytope with
sum a = M and a_hat(f) >= t for all frequency types f.
If T_n(M) <= 0, M is not divisible by 7, then M is excluded as an independent-set
size at dimension n.  Lambda_n = max{ M <= floor(theta^n) : 7|M or T_n(M) > 0 }.
Soundness: alpha(C7^n) <= Lambda_n (no claim that Lambda_n is a Theta bound).

Also verifies the lemma on all independent subsets of Z7 (n=1) and on structured
codes in Z7^2 (the 8 order-7 subgroups and product codes).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
import itertools
import json
import math
import sys

import numpy as np
from scipy.optimize import linprog

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def compositions4(n):
    out = []
    for a in range(n + 1):
        for b in range(n + 1 - a):
            for c in range(n + 1 - a - b):
                out.append((a, b, c, n - a - b - c))
    return out


def type_count(t):
    n = sum(t)
    mult = math.factorial(n)
    for x in t:
        mult //= math.factorial(x)
    return mult * (2 ** (t[1] + t[2] + t[3]))


def kernel_table(n):
    types = compositions4(n)
    W = [[0.0] * 4 for _ in range(4)]
    for r in range(4):
        for c in range(4):
            W[r][c] = 1.0 if c == 0 else 2.0 * math.cos(2.0 * math.pi * r * c / 7.0)
    K = np.zeros((len(types), len(types)), dtype=float)
    for fi, f in enumerate(types):
        poly = {(0, 0, 0, 0): 1.0}
        for r in range(4):
            for _ in range(f[r]):
                newpoly = {}
                for key, val in poly.items():
                    for c in range(4):
                        nk = list(key)
                        nk[c] += 1
                        nk = tuple(nk)
                        newpoly[nk] = newpoly.get(nk, 0.0) + val * W[r][c]
                poly = newpoly
        for ti, t in enumerate(types):
            K[fi][ti] = poly.get(t, 0.0)
    return types, K


def maximum_fullsupport_margin(n, M):
    """max t s.t. a in Delsarte type polytope with sum a=M, a_hat(f)>=t all f."""
    types, K = kernel_table(n)
    zero = (n, 0, 0, 0)
    zidx = types.index(zero)
    free = []
    for i, t in enumerate(types):
        if i == zidx:
            continue
        if t[2] == 0 and t[3] == 0:
            continue
        free.append(i)
    nv = len(free)
    Nt = np.array([type_count(t) for t in types], dtype=float)
    Kfree = K[:, free]  # (nf, nfree)
    # variables z = [a_free (nv), t (1)]
    c = np.zeros(nv + 1)
    c[-1] = -1.0  # maximize t
    # inequalities: -Kfree a + t <= 1  (since K(f,zero)=1)
    A_ub = np.zeros((len(types), nv + 1))
    A_ub[:, :nv] = -Kfree
    A_ub[:, -1] = 1.0
    b_ub = np.ones(len(types))
    # equality: sum N_t a_t = M - 1
    A_eq = np.zeros((1, nv + 1))
    A_eq[0, :nv] = Nt[free]
    b_eq = np.array([float(M) - 1.0])
    bounds = [(0.0, None)] * nv + [(-1.0, None)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if res.status != 0:
        return None, res.status
    return float(res.x[-1]), 0


def lemma_checks():
    """Exhaustive n=1 check and structured n=2 checks of 'hat(1_I)(y)=0 => 7 | |I|'."""
    # n=1: all independent subsets of Z7
    bad = []
    checked = 0
    zero_seen = 0
    for mask in range(1 << 7):
        I = [x for x in range(7) if (mask >> x) & 1]
        if any(((x - y) % 7) in (1, 6) for x in I for y in I if x != y):
            continue
        checked += 1
        M = len(I)
        for y in range(1, 7):
            val = sum(np.exp(2j * math.pi * x * y / 7.0) for x in I)
            if abs(val) < 1e-9:
                zero_seen += 1
                if M % 7 != 0:
                    bad.append((I, y, M))
        # also verify the criterion 'zero iff all 7 residue counts equal'
        counts = [sum(1 for x in I if (x * y) % 7 == j) for j in range(7)]
        iszero = abs(sum(np.exp(2j * math.pi * x * y / 7.0) for x in I)) < 1e-9
        if iszero != (min(counts) == max(counts)):
            bad.append(("criterion", I, y, counts))
    # n=2: order-7 subgroups and product codes
    n2_checks = []
    # all lines through 0 in Z7^2: {(t*a, t*b)} with (a,b) projective reps
    proj = []
    for a in range(7):
        for b in range(7):
            if (a, b) == (0, 0):
                continue
            # canonical: first nonzero coordinate is 1
            if a != 0:
                inv = pow(a, -1, 7)
                key = (1, (b * inv) % 7)
            else:
                key = (0, 1)
            if key not in proj:
                proj.append(key)
    for key in proj:
        H = sorted({((t * key[0]) % 7, (t * key[1]) % 7) for t in range(7)})
        indep = all(
            not all(((x[i] - y[i]) % 7) in (0, 1, 6) for i in range(2))
            for x in H for y in H if x != y
        )
        supp = 0
        zero_count = 0
        for y in itertools.product(range(7), repeat=2):
            if y == (0, 0):
                supp += 1
                continue
            val = sum(np.exp(2j * math.pi * (x[0] * y[0] + x[1] * y[1]) / 7.0) for x in H)
            if abs(val) > 1e-9:
                supp += 1
            else:
                zero_count += 1
        n2_checks.append(
            {
                "line_rep": key,
                "size": len(H),
                "independent": indep,
                "fourier_support": supp,
                "zero_fourier_modes": zero_count,
                "M_mod7": len(H) % 7,
            }
        )
    # product codes I1 x I2, I1,I2 maximal independent 3-sets in C7
    I1 = [0, 2, 4]
    prod = [(u, v) for u in I1 for v in I1]
    indep = all(
        not all(((x[i] - y[i]) % 7) in (0, 1, 6) for i in range(2))
        for x in prod for y in prod if x != y
    )
    supp = 0
    for y in itertools.product(range(7), repeat=2):
        val = sum(np.exp(2j * math.pi * (x[0] * y[0] + x[1] * y[1]) / 7.0) for x in prod)
        if abs(val) > 1e-9:
            supp += 1
    return {
        "n1_independent_sets_checked": checked,
        "n1_violations": bad,
        "n1_zero_modes_seen": zero_seen,
        "n2_lines": n2_checks,
        "n2_product_9": {"independent": bool(indep), "M": 9, "M_mod7": 9 % 7, "fourier_support": supp},
    }


def main():
    out = {"theta_C7": THETA7, "lemma_checks": lemma_checks()}
    rows = {}
    for n in range(1, 7):
        theta_n = THETA7 ** n
        floor_n = int(math.floor(theta_n + 1e-9))
        # test margins for M from floor downward until we find the max admissible
        tested = {}
        lam = None
        for M in range(floor_n, max(1, floor_n - 8), -1):
            if M % 7 == 0:
                tested[str(M)] = {"divisible_by_7": True, "admissible": True}
                if lam is None:
                    lam = M
                continue
            tmax, status = maximum_fullsupport_margin(n, M)
            adm = (tmax is not None) and (tmax > 1e-7)
            tested[str(M)] = {
                "divisible_by_7": False,
                "margin_tmax": tmax,
                "status": int(status) if status is not None else None,
                "admissible": bool(adm),
            }
            if adm and lam is None:
                lam = M
        rows[str(n)] = {
            "theta_pow": theta_n,
            "floor_theta_pow": floor_n,
            "Lambda_n": lam,
            "tests": tested,
        }
        print(f"n={n}: floor(theta^n)={floor_n}, Lambda_n={lam}, tests={ {m:v.get('margin_tmax') for m,v in tested.items()} }", file=sys.stderr)
    out["refined_integer_bounds"] = rows
    out["known_alpha"] = {"1": 3, "2": 10, "3": 33, "4": 108, "5": 367}
    out["soundness_check_alpha_le_Lambda"] = {
        k: (out["known_alpha"][k] <= rows[k]["Lambda_n"]) for k in out["known_alpha"]
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
