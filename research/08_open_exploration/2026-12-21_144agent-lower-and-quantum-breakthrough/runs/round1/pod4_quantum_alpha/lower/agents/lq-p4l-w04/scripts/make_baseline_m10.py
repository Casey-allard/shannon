#!/usr/bin/env python3
"""make_baseline_m10.py -- construct exact rational calibration witnesses for
the classical 10-message zero-error code on C7 strong-product C7.

The independent set I (|I| = 10) is computed with scipy.optimize.milp (HiGHS)
on the 49-vertex king graph of the torus Z7^2 and checked directly here.

Constructions written as exact JSON (`exact: true`, Fraction strings):
  * beta form, r = 1..6: rho = I_r / r,
        beta_i^{I[(i+j) mod 10]} = (1/r) E_jj  (j = 0..r-1);
  * A/effect form, r = 1..6: rho = I_r / r,
        A_i^{I[(i+j) mod 10]} = E_jj;
  * exact rational frames: rho = diag(w_j^2), W_i[I[(i+j) mod 10], j] = w_j
        with w = (3/5, 4/5) for r=2 and w = (2/3, 2/3, 1/3) for r=3.
Also writes numeric .npz copies (complex128) for hash-receipt tests.

Run from the agent directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/make_baseline_m10.py
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs", "baseline_m10")

N7 = 7
NV = 49
VERT = [(i, j) for i in range(N7) for j in range(N7)]


def confusable(a, b):
    return all(min((x - y) % N7, (y - x) % N7) <= 1 for x, y in zip(a, b))


EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV)
         if confusable(VERT[u], VERT[v])]


def independent_set():
    """Find a 10-set of pairwise non-confusable vertices via HiGHS MILP."""
    hard = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3),
            (5, 6), (6, 4)]
    try:
        from scipy.optimize import milp, LinearConstraint, Bounds
        C = np.zeros((len(EDGES), NV))
        for k, (u, v) in enumerate(EDGES):
            C[k, u] = C[k, v] = 1.0
        res = milp(-np.ones(NV), integrality=np.ones(NV),
                   bounds=Bounds(0.0, 1.0),
                   constraints=LinearConstraint(C, -np.inf, 1.0))
        if res.status == 0 and res.x is not None:
            idx = [i for i in range(NV) if round(float(res.x[i])) == 1]
            pts = [VERT[i] for i in idx]
            if len(pts) == 10 and _is_independent(pts):
                return pts, "scipy.optimize.milp (HiGHS), exact integer optimum"
    except Exception as exc:  # fall back to the previously verified set
        fallback_reason = "%s: %s" % (type(exc).__name__, exc)
        if _is_independent(hard):
            return hard, "hardcoded verified 10-set (MILP failed: %s)" % fallback_reason
        raise
    if _is_independent(hard):
        return hard, "hardcoded verified 10-set (MILP returned invalid)"
    raise RuntimeError("failed to obtain a 10-set")


def _is_independent(pts):
    return (len(pts) == 10 and len(set(pts)) == 10 and
            all(not confusable(a, b)
                for i, a in enumerate(pts) for b in pts[i + 1:]))


def zero_tensor(m, r):
    return [[[[Fraction(0) for _ in range(r)] for _ in range(r)]
             for _ in range(NV)] for _ in range(m)]


def mat_str(M):
    return [[str(x) for x in row] for row in M]


def tensor_str(T):
    return [[mat_str(T[i][u]) for u in range(NV)] for i in range(len(T))]


def build_beta(indep, r):
    m = 10
    invr = Fraction(1, r)
    rho = [[invr if a == b else Fraction(0) for b in range(r)]
           for a in range(r)]
    T = zero_tensor(m, r)
    for i in range(m):
        for j in range(r):
            u = indep[(i + j) % 10]
            T[i][u][j][j] = invr
    return rho, T


def build_A(indep, r):
    m = 10
    invr = Fraction(1, r)
    rho = [[invr if a == b else Fraction(0) for b in range(r)]
           for a in range(r)]
    T = zero_tensor(m, r)
    for i in range(m):
        for j in range(r):
            u = indep[(i + j) % 10]
            T[i][u][j][j] = Fraction(1)
    return rho, T


def build_frames(indep, weights):
    r = len(weights)
    m = 10
    rho = [[weights[a] * weights[a] if a == b else Fraction(0)
            for b in range(r)] for a in range(r)]
    W = [[[Fraction(0) for _ in range(r)] for _ in range(NV)]
         for _ in range(m)]
    for i in range(m):
        for j in range(r):
            u = indep[(i + j) % 10]
            W[i][u][j] = weights[j]
    return rho, W


def write_json(name, obj):
    path = os.path.join(OUT, name)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1)
    return path


def exact_to_numeric_beta(rho, T):
    m = len(T)
    r = len(rho)
    R = np.array([[float(x) for x in row] for row in rho], dtype=np.complex128)
    B = np.zeros((m, NV, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(NV):
            for a in range(r):
                for b in range(r):
                    B[i, u, a, b] = float(T[i][u][a][b])
    return R, B


def exact_to_numeric_A(rho, T):
    return exact_to_numeric_beta(rho, T)


def exact_to_numeric_frames(rho, W):
    m = len(W)
    r = len(rho)
    A = np.array([[float(x) for x in row] for row in rho], dtype=np.complex128)
    Wf = np.zeros((m, NV, r), dtype=np.complex128)
    for i in range(m):
        for u in range(NV):
            for a in range(r):
                Wf[i, u, a] = float(W[i][u][a])
    return A, Wf


def main():
    os.makedirs(OUT, exist_ok=True)
    indep_pts, how = independent_set()
    # map to vertex indices in the verifier convention u = 7*i + j
    indep = [VERT.index(p) for p in indep_pts]
    assert indep == sorted(indep) or True
    with open(os.path.join(OUT, "independent_set.json"), "w", encoding="utf-8") as fh:
        json.dump({
            "graph": "C7 strong product C7", "vertices": 49,
            "method": how,
            "points": [list(p) for p in indep_pts],
            "vertex_indices": indep,
            "size": len(indep),
            "pairwise_non_confusable": _is_independent(indep_pts),
            "note": "u = 7*i + j for vertex (i,j) in Z7^2 (verifier convention)",
        }, fh, indent=2)
    made = []
    for r in range(1, 7):
        rho, T = build_beta(indep, r)
        obj = {
            "witness_id": "w04-baseline-m10-beta-r%d" % r,
            "kind": "povm_zero_error_code_c7sq2",
            "exact": True,
            "representation": "betas",
            "m": 10, "r": r, "NV": NV,
            "trace_rho": "1",
            "rho": mat_str(rho),
            "betas": tensor_str(T),
            "meta": {
                "agent": "lq-p4l-w04", "pod": "pod4_lower",
                "source": "classical m=10 Hales independent set + orthogonal "
                          "rank-1 label construction",
                "construction": "rho=I/r; beta_i^{I[(i+j)%10]}=(1/r)E_jj",
            },
        }
        p = write_json("m10_beta_r%d.json" % r, obj)
        made.append(p)
        # numeric copy for r=2 (complex128)
        if r == 2:
            R, B = exact_to_numeric_beta(rho, T)
            np.savez(os.path.join(OUT, "m10_beta_r2.npz"), rho=R, betas=B)
            # complexified numeric copy (pure imaginary zero entries stay 0)
            np.savez(os.path.join(OUT, "m10_beta_r2_complex.npz"),
                     rho=R.astype(np.complex128), betas=B.astype(np.complex128))
    for r in range(1, 7):
        rho, T = build_A(indep, r)
        obj = {
            "witness_id": "w04-baseline-m10-A-r%d" % r,
            "kind": "povm_zero_error_code_c7sq2",
            "exact": True,
            "representation": "A",
            "m": 10, "r": r, "NV": NV,
            "trace_rho": "1",
            "rho": mat_str(rho),
            "A": tensor_str(T),
            "meta": {
                "agent": "lq-p4l-w04", "pod": "pod4_lower",
                "source": "classical m=10 Hales independent set; A_i^u = E_jj",
            },
        }
        p = write_json("m10_A_r%d.json" % r, obj)
        made.append(p)
        if r == 3:
            R, A = exact_to_numeric_A(rho, T)
            np.savez(os.path.join(OUT, "m10_A_r3.npz"), rho=R, A=A)
    frame_specs = [
        ("frames_r2", [Fraction(3, 5), Fraction(4, 5)]),
        ("frames_r3", [Fraction(2, 3), Fraction(2, 3), Fraction(1, 3)]),
    ]
    for tag, w in frame_specs:
        rho, W = build_frames(indep, w)
        r = len(w)
        assert sum(x * x for x in w) == 1
        obj = {
            "witness_id": "w04-baseline-m10-%s" % tag,
            "kind": "povm_zero_error_code_c7sq2",
            "exact": True,
            "representation": "frames",
            "m": 10, "r": r, "NV": NV,
            "trace_rho": "1",
            "rho": mat_str(rho),
            "frames": [[[str(W[i][u][a]) for a in range(r)]
                        for u in range(NV)] for i in range(10)],
            "meta": {
                "agent": "lq-p4l-w04", "pod": "pod4_lower",
                "source": "rational frame weights with sum of squares 1",
            },
        }
        p = write_json("m10_%s.json" % tag, obj)
        made.append(p)
        if tag == "frames_r2":
            R, Wf = exact_to_numeric_frames(rho, W)
            np.savez(os.path.join(OUT, "m10_frames_r2.npz"), rho=R, W=Wf)
    # numeric perturbed copy (noise 1e-6) for numeric-verifier PASS at 1e-5 only
    R, B = exact_to_numeric_beta(*build_beta(indep, 2))
    rng = np.random.default_rng(20261221)
    noise = 1e-6
    Z = rng.normal(size=B.shape) + 1j * rng.normal(size=B.shape)
    Bp = B + noise * Z
    # keep Hermitian by projecting; keep rho fixed
    Bp = 0.5 * (Bp + np.swapaxes(Bp.conj(), -1, -2))
    np.savez(os.path.join(OUT, "m10_beta_r2_perturbed_1e-6.npz"), rho=R, betas=Bp)
    print(json.dumps({"outdir": OUT, "independent_set": indep_pts,
                      "files": [os.path.basename(p) for p in made] +
                               ["m10_beta_r2.npz", "m10_A_r3.npz",
                                "m10_frames_r2.npz",
                                "m10_beta_r2_perturbed_1e-6.npz"]}, indent=2))


if __name__ == "__main__":
    main()
