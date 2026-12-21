#!/usr/bin/env python3
r"""Phase 8 / w4: collision/Renyi-2 reformulation and LP relaxations.

P_n={p>=0,sum p=1, hat p(xi)=0 for xi in B^n\\{0}}, B={0,+-1,+-2}.
Collision ||p||_2^2 = (1/7^n) sum_xi |hat p(xi)|^2.
Renyi-2 H_2=-log||p||^2 <= H. Target collision bound ||p||^2<=7^{-2n/3}
would imply H>=H_2>=(2/3)n log7. Equality at p_H n=3 (1/49).
Relaxations:
 (i) max atom LP: max p_0 over P_n = theta^{-n} > 7^{-2n/3};
 (ii) autocorrelation LP: r>=0 even, sum r=1, Fourier support subset Z,
      hat r>=0; max r_0 = theta^{-n} > target. Thus these linear relaxations
      do not prove the collision bound; factorizability p*p is essential.
"""
from __future__ import annotations
import itertools, json, math, pathlib
import numpy as np
from scipy.optimize import linprog

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "02_collision_relaxations.json"
P = 7
U1 = 1 / (2 * math.cos(math.pi / 7))
THETA = 7 / (1 + 2 * U1)


def face_lp(n):
    X = list(itertools.product(range(P), repeat=n))
    Xi = list(itertools.product([0, 1, 2, 5, 6], repeat=n))
    A = []; b = []
    for xi in Xi:
        dots = np.array([sum(xi[i] * x[i] for i in range(n)) % P for x in X])
        ang = 2 * math.pi * dots / P
        A.append(np.cos(ang)); b.append(1.0 if all(t == 0 for t in xi) else 0.0)
        A.append(np.sin(ang)); b.append(0.0)
    return X, np.array(A), np.array(b)


def autocorr_lp(n):
    X = list(itertools.product(range(P), repeat=n))
    idx = {x: i for i, x in enumerate(X)}
    N = len(X)
    rows = []; rhs = []
    for x in X:
        nx = tuple((-a) % P for a in x); i = idx[x]; j = idx[nx]
        if i < j:
            row = np.zeros(N); row[i] = 1; row[j] = -1; rows.append(row); rhs.append(0)
    rows.append(np.ones(N)); rhs.append(1)
    Zset = set(xi for xi in itertools.product(range(P), repeat=n) if any(a in (3, 4) for a in xi)) | {tuple([0] * n)}
    ub = []; ubr = []
    for xi in itertools.product(range(P), repeat=n):
        dots = np.array([sum(xi[i] * x[i] for i in range(n)) % P for x in X])
        ang = 2 * math.pi * dots / P
        c = np.cos(ang); s = np.sin(ang)
        if xi not in Zset:
            rows.append(c); rhs.append(0); rows.append(s); rhs.append(0)
        else:
            rows.append(s); rhs.append(0)
            if xi != tuple([0] * n):
                ub.append(-c); ubr.append(0)  # hat r>=0
    cobj = np.zeros(N); cobj[0] = -1
    res = linprog(cobj, A_ub=np.array(ub) if ub else None, b_ub=np.array(ubr) if ub else None,
                  A_eq=np.array(rows), b_eq=np.array(rhs), bounds=(0, None), method="highs")
    return (None if res.fun is None else -float(res.fun)), int(res.status)


def main():
    out = {"u1": U1, "theta": THETA, "logtheta": math.log(THETA),
           "target_per_n": (2 / 3) * math.log(7), "rows": []}
    for n in (1, 2, 3):
        X, A, b = face_lp(n)
        N = len(X)
        c = np.zeros(N); c[0] = -1
        res = linprog(c, A_eq=A, b_eq=b, bounds=(0, None), method="highs")
        max_atom = -float(res.fun)
        max_r0, st = autocorr_lp(n)
        out["rows"].append({
            "n": n, "N": N,
            "max_atom_LP": max_atom, "theta_minus_n": THETA ** (-n),
            "autocorr_relaxation_max_r0": max_r0,
            "collision_target_7_minus_2n_over3": 7 ** (-2 * n / 3),
            "gap_autocorr_minus_target": (max_r0 - 7 ** (-2 * n / 3)) if max_r0 is not None else None,
            "autocorr_equals_theta_minus_n": bool(max_r0 is not None and abs(max_r0 - THETA ** (-n)) < 1e-8),
        })
        print("n", n, out["rows"][-1], flush=True)
    out["equivalences"] = {
        "H2_floor": "||p||^2 <= 7^{-2n/3} <=> H_2 >= (2/3)n log7",
        "entropy": "H >= H_2 >= (2/3)n log7 (Renyi monotonicity)",
        "u1_face_H": "for p in ker R_n cap Delta, H_2=log(m/||p||^2)=...; at u1 m=theta^{-n}",
        "equality": "p_H n=3: ||p||^2=1/49=7^{-2}, H=H_2=2log7",
    }
    out["why_linear_relaxations_fail"] = "Both max-atom and autocorrelation LPs give theta^{-n} > 7^{-2n/3}; they use only positivity/Fourier support, not that r=p*p or that p is a probability distribution with entropy constraint. Collision bound must use quadratic factorizability/nonlinear structure."
    out["marginal_and_product_facts"] = {
        "marginals": "For any subset S, marginal p_S satisfies the same Fourier zero conditions on B^|S|, so p_S in P_|S|.",
        "products": "If p_i in P_1 then tensor product p_1⊗...⊗p_n in P_n; H additive; min H on P_1 is 1.5276377848 > (2/3)log7=1.2972734, so products satisfy floor with margin.",
        "extreme_points": "Extreme points of P_n have support<=5^n; entropy minimum attained at a vertex. Nonuniform extreme points exist (e.g. n=2 p2 support21, H=2.846534).",
        "linear_codes": "Phase7 polynomial method: linear K<=F7^n with all nonzero words hitting {3,4} has dim K<=n/3; uniform p on K^perp attains H=H2=(2/3)nlog7 for direct sums. Nonlinear extreme points not covered.",
    }
    out["missing_lemma"] = "Prove or refute ||p||_2^2 <= 7^{-2n/3} for all p in P_n (equivalently H_2 floor); then H floor and TRMI(1/16 on u1 face, ratio >=0.0817). No proof/counterexample obtained; n=1,2,3 samples and exact checks satisfy it."
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
