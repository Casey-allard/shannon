#!/usr/bin/env python3
"""Adversarial law-audit harness for candidate tensor spectral points phi.

Given a callable phi(T: dict[index_tuple, Fraction|int|float]) -> float/Fraction,
this module tests the axioms that a *tensor spectral point* must satisfy
(Strassen; Arroyo et al. "Arithmetic tensor geometry" s3.1):

  (S0) phi(0)=0, phi(nonzero)>0;
  (S1) normalization: phi(D(d))=d for the diagonal tensor D(d)=sum_i e_i^{x3}
       (in particular phi(D(1))=1 and phi(nonzero simple tensor)=1);
  (S2) restriction monotonicity: T' = (A1(x)A2(x)A3) T => phi(T') <= phi(T);
  (S3) direct-sum additivity: phi(T (+) S) = phi(T) + phi(S);
  (S4) tensor multiplicativity: phi(T (x) S) = phi(T) phi(S).

It also accepts the weaker *submultiplicative upper-bound* profile:
  (S2), phi(D(d))=d, phi(T^(xn)) <= phi(T)^n (checked on explicit squares),
which is already enough for alpha(C7^n) <= phi(T^(xn)) <= phi(T)^n -> Theta <= phi(T).

A candidate that passes (S0)-(S4) on the finite test suite is NOT thereby proved
to be a spectral point: the suite is a falsifier, not a proof.  A candidate that
fails any test is definitively refuted as a spectral point (with the explicit
counterexample tensor/maps recorded in the report).

Includes negative controls (max-of-flattening-ranks, spectral norm) to show the
suite has teeth.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from auditlib_w3 import (  # noqa: E402
    diagonal_tensor, flattening_matrix, matrix_rank_exact, simple_tensor,
    tensor_direct_sum, tensor_product, tensor_scale, restrict_tensor,
)


def _r(x):
    try:
        return float(x)
    except Exception:
        return x


def build_test_suite(seed=12345):
    rng = random.Random(seed)
    suite = {}
    # shapes: leg dims n in {1,2,3}; all tensors represented on their own shapes
    suite["D1"] = (diagonal_tensor(1), (1, 1, 1))
    suite["D2"] = (diagonal_tensor(2), (2, 2, 2))
    suite["D3"] = (diagonal_tensor(3), (3, 3, 3))
    suite["simple_2x2x2"] = (simple_tensor([F(1), F(2)], [F(1), F(-1)], [F(3), F(1)]), (2, 2, 2))
    suite["simple_2x3x2"] = (simple_tensor([F(1), F(-2)], [F(1), F(0), F(2)], [F(1), F(1)]), (2, 3, 2))
    # a generic 2x2x2 tensor
    T222 = {}
    for i, j, k in itertools.product(range(2), repeat=3):
        v = F(rng.randint(-2, 2))
        if v != 0:
            T222[(i, j, k)] = v
    T222[(0, 0, 0)] = F(2)
    T222[(1, 1, 1)] = F(1)
    suite["generic_2x2x2"] = (T222, (2, 2, 2))
    # a 3x3x3 tensor with all diagonal nonzero
    T333 = {}
    for i, j, k in itertools.product(range(3), repeat=3):
        v = F(rng.randint(-2, 2))
        if v != 0:
            T333[(i, j, k)] = v
    for i in range(3):
        T333[(i, i, i)] = F(i + 1)
    T333[(1, 1, 1)] = F(1)
    suite["generic_3x3x3"] = (T333, (3, 3, 3))
    # rectangular generics: pair-flattening ranks (3,2,2) and (2,3,2) so that
    # max-of-flattenings fails additivity on their direct sum (ranks (5,5,4)).
    def rect(d1, d2, d3, tag):
        T = {}
        for i, j, k in itertools.product(range(d1), range(d2), range(d3)):
            v = F(rng.randint(-3, 3))
            if v == 0:
                v = F(1)
            T[(i, j, k)] = v
        return T, (d1, d2, d3)
    suite["rect_322"] = rect(3, 2, 2, "a")
    suite["rect_232"] = rect(2, 3, 2, "b")
    # a sparse "edge-supported" C5-like tensor on 5 vertices? (kept separately)
    return suite


def _diagonalize(T, dims):
    # placeholder no-op
    return T


def run_law_audit(phi, name="candidate", suite=None, seed=12345, tol=1e-7,
                  record_limit=6):
    """Run the spectral-point law suite on callable phi(dict)->number."""
    if suite is None:
        suite = build_test_suite(seed)
    rng = random.Random(seed + 7)
    rep = {"name": name, "tests": {}, "tolerances": tol}

    def call(T):
        return phi(T)

    # ---- (S0) zero and positivity / simple-tensor normalization ----
    zero = {}
    t = {"phi(0)": _r(call(zero))}
    t["phi(0)==0"] = abs(t["phi(0)"]) <= tol
    for key in ["D1", "D2", "D3"]:
        T, dims = suite[key]
        v = _r(call(T))
        t[f"phi({key})"] = v
        t[f"phi({key})==d"] = abs(v - dims[0]) <= tol
    rep["tests"]["S0_S1_normalization"] = t

    simple_ok = {}
    for key in ["simple_2x2x2", "simple_2x3x2"]:
        T, dims = suite[key]
        v = _r(call(T))
        simple_ok[key] = {"value": v, "expect_1": abs(v - 1.0) <= tol}
    rep["tests"]["S1_simple_tensor_equals_1"] = simple_ok

    # ---- (S2) restriction monotonicity on random integer maps ----
    mono = {"trials": 0, "violations": []}
    names = ["D2", "D3", "simple_2x2x2", "generic_2x2x2", "generic_3x3x3"]
    for nm in names:
        T, dims = suite[nm]
        vT = _r(call(T))
        for trial in range(24):
            # random maps: possibly rectangular and possibly singular
            maps = []
            for l in range(3):
                outdim = rng.choice([dims[l], dims[l], max(1, dims[l] - 1)])
                M = [[F(rng.randint(-2, 2)) for _ in range(dims[l])] for _ in range(outdim)]
                maps.append(M)
            Tp = restrict_tensor(T, maps)
            vP = _r(call(Tp))
            mono["trials"] += 1
            if vP > vT + tol * (1 + abs(vT)):
                mono["violations"].append({
                    "source": nm, "phi_source": vT, "phi_restricted": vP,
                    "maps": [[[str(x) for x in row] for row in M] for M in maps],
                })
                break
        if mono["violations"]:
            break
    mono["monotone"] = len(mono["violations"]) == 0
    if len(mono["violations"]) > record_limit:
        mono["violations"] = mono["violations"][:record_limit]
    rep["tests"]["S2_restriction_monotone"] = mono

    # scaling check: T' = 2T should have phi(2T)=2 phi(T) if spectral point
    scale_ok = {}
    for nm in ["D2", "generic_2x2x2", "generic_3x3x3"]:
        T, dims = suite[nm]
        v1 = _r(call(T))
        v2 = _r(call(tensor_scale(T, F(2))))
        scale_ok[nm] = {"phi(T)": v1, "phi(2T)": v2, "homogeneous_2": abs(v2 - 2 * v1) <= tol * (1 + abs(2 * v1))}
    rep["tests"]["S_add_positive_scaling"] = scale_ok

    # ---- (S3) direct-sum additivity ----
    add = {"trials": 0, "violations": []}
    pairs = [("D1", "D1"), ("D2", "D2"), ("D1", "D2"), ("D2", "generic_2x2x2"),
             ("generic_2x2x2", "generic_2x2x2"), ("generic_2x2x2", "simple_2x2x2"),
             ("rect_322", "rect_232")]
    for a, b in pairs:
        A, da = suite[a]
        B, db = suite[b]
        if da != db:
            # pad B to same leg dims? direct sum allows different dims; use block
            B = {tuple(x[l] + da[l] for l in range(3)): v for x, v in B.items()}
            D = dict(A)
            D.update(B)
            vsum = _r(call(D))
            vA, vB = _r(call(A)), _r(call(B))
        else:
            D = tensor_direct_sum(A, B, da[0])
            vsum = _r(call(D))
            vA, vB = _r(call(A)), _r(call(B))
        add["trials"] += 1
        if abs(vsum - (vA + vB)) > tol * (1 + abs(vA) + abs(vB)):
            add["violations"].append({"A": a, "B": b, "phi_sum_tensor": vsum,
                                      "phiA": vA, "phiB": vB, "expect": vA + vB})
    add["additive"] = len(add["violations"]) == 0
    rep["tests"]["S3_direct_sum_additive"] = add

    # ---- (S4) tensor multiplicativity ----
    mul = {"trials": 0, "violations": []}
    mpairs = [("D1", "D2"), ("D2", "D2"), ("simple_2x2x2", "D2"),
              ("generic_2x2x2", "generic_2x2x2"), ("D2", "simple_2x2x2"),
              ("generic_2x2x2", "generic_3x3x3")]
    for a, b in mpairs:
        A, da = suite[a]
        B, db = suite[b]
        P = tensor_product(A, B, dimsB=db)
        vP = _r(call(P))
        vA, vB = _r(call(A)), _r(call(B))
        mul["trials"] += 1
        if abs(vP - vA * vB) > tol * (1 + abs(vA * vB)):
            mul["violations"].append({"A": a, "B": b, "phi_product": vP,
                                      "phiA": vA, "phiB": vB, "expect": vA * vB})
    mul["multiplicative"] = len(mul["violations"]) == 0
    rep["tests"]["S4_tensor_multiplicative"] = mul

    # ---- weak profile: submultiplicativity of powers ----
    sub = {"trials": 0, "violations": []}
    for nm in ["generic_2x2x2", "simple_2x2x2"]:
        T, dims = suite[nm]
        T2 = tensor_product(T, T, dimsB=dims)
        vT = _r(call(T))
        vT2 = _r(call(T2))
        sub["trials"] += 1
        if vT2 > vT * vT + tol * (1 + abs(vT * vT)):
            sub["violations"].append({"tensor": nm, "phi(T^2)": vT2, "phi(T)^2": vT * vT})
    sub["submultiplicative_square"] = len(sub["violations"]) == 0
    rep["tests"]["S4weak_submultiplicative_square"] = sub

    # ---- verdict summary ----
    ok_norm = all(t[f"phi({k})==d"] for k in ["D1", "D2", "D3"]) and t["phi(0)==0"]
    ok_simple = all(v["expect_1"] for v in simple_ok.values())
    ok_mono = mono["monotone"]
    ok_add = add["additive"]
    ok_mul = mul["multiplicative"]
    rep["summary"] = {
        "spectral_point_on_test_suite": bool(ok_norm and ok_simple and ok_mono and ok_add and ok_mul and sub["submultiplicative_square"]),
        "normalization_ok": ok_norm,
        "simple_normalization_ok": ok_simple,
        "monotone_ok": ok_mono,
        "additive_ok": ok_add,
        "multiplicative_ok": ok_mul,
        "submultiplicative_square_ok": sub["submultiplicative_square"],
        "basis": "finite test suite: sufficient to REFUTE, never sufficient to PROVE a law",
    }
    return rep


# ---------------------------------------------------------------------------
# Reference valid spectral points and negative controls (self-test of the suite)
# ---------------------------------------------------------------------------

def phi_flatten_cut12(T):
    """Flattening rank across the cut {leg 1} | {leg 2,3}: a genuine spectral point."""
    dims = tuple(max(idx[l] for idx in T) + 1 for l in range(3)) if T else (1, 1, 1)
    M = flattening_matrix(T, dims, (0,))
    return F(matrix_rank_exact(M))


def phi_flatten_cut123(T):
    """Flattening rank across cut {legs 1,2} | {leg 3}: a genuine spectral point."""
    dims = tuple(max(idx[l] for idx in T) + 1 for l in range(3)) if T else (1, 1, 1)
    M = flattening_matrix(T, dims, (0, 1))
    return F(matrix_rank_exact(M))


def phi_max_flattening(T):
    """Negative control: max of the three pair-flattening ranks.  Not additive."""
    if not T:
        return F(0)
    dims = tuple(max(idx[l] for idx in T) + 1 for l in range(3))
    return F(max(matrix_rank_exact(flattening_matrix(T, dims, cut))
                 for cut in [(0,), (0, 1), (0, 2)]))


def phi_spectral_norm_approx(T):
    """Negative control: Frobenius-like norm (fails normalization & monotonicity)."""
    if not T:
        return 0.0
    return float(sum(abs(v) ** 2 for v in T.values())) ** 0.5


if __name__ == "__main__":
    out = {}
    for nm, phi in [("flatten_cut1_23", phi_flatten_cut12),
                    ("flatten_cut12_3", phi_flatten_cut123),
                    ("NEGATIVE_max_flattening", phi_max_flattening),
                    ("NEGATIVE_frobenius_norm", phi_spectral_norm_approx)]:
        rep = run_law_audit(phi, name=nm)
        out[nm] = rep
        print(f"== {nm} ==")
        print(json.dumps(rep["summary"], indent=1))
        # print first violation if any
        for k, v in rep["tests"].items():
            if isinstance(v, dict) and v.get("violations"):
                print("   first violation in", k, ":", json.dumps(v["violations"][0])[:300])
    if len(sys.argv) > 1 and sys.argv[1] == "--out":
        with open(sys.argv[2], "w") as f:
            json.dump(out, f, indent=1)
