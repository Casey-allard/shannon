#!/usr/bin/env python3
"""Step 3: complete classification of fibre-translation twists
    (x, y) -> (x, y + phi(x))  and its dual  (x, y) -> (x + psi(y), y)
for the w07 Gao d=10 set (M=134705).

Uses the exact allowed-difference analysis of 02_common.py on the primal and
dual fibre decompositions.  Also tests concrete linear/quadratic/random phi
and computes the affine span rank of the support (over F7).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_fibre_twists.py
"""
import json
import random
import time
from pathlib import Path

import numpy as np

import gao_data
import gtlib as G
import importlib
common = importlib.import_module("02_common")

HERE = Path(__file__).resolve().parent


def rank_mod7(vectors):
    """Rank over F7 of a list of 5-tuples."""
    rows = [list(v) for v in vectors]
    rank = 0
    for col in range(5):
        piv = None
        for r in range(rank, len(rows)):
            if rows[r][col] % 7:
                piv = r
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], -1, 7)
        rows[rank] = [(v * inv) % 7 for v in rows[rank]]
        for r in range(len(rows)):
            if r != rank and rows[r][col]:
                f = rows[r][col]
                rows[r] = [(rows[r][c] - f * rows[rank][c]) % 7 for c in range(5)]
        rank += 1
        if rank == 5:
            break
    return rank


def phi_from_matrix(A, x):
    return tuple(sum(A[i][j] * x[j] for j in range(5)) % 7 for i in range(5))


def main():
    t0 = time.time()
    pts = gao_data.materialize()
    assert len(pts) == 134705 and len(set(pts)) == 134705
    out = {"M": len(pts)}
    # ---------- primal: fibres over x ----------
    fib_x = gao_data.fibres_over(pts, outer=0)
    res_x = common.analyse(fib_x, verbose=True)
    # components: all support points in one component?
    in_zero = set(res_x["adj"].keys())
    comp_x = [len(c) for c in res_x["components"]]
    out["primal"] = {
        "support_size": len(fib_x),
        "classes": {n: {"outer_size": len(res_x["cls_keys"][n]),
                        "fibre_size": len(res_x["cls_fib"][n])}
                    for n in res_x["names"]},
        "edge_counts": {f"{a}-{b}": len(p) for (a, b), p in res_x["edge_pairs"].items()},
        "allowed_counts": {f"{a}-{b}": int(al.sum())
                           for (a, b), al in res_x["allowed"].items()},
        "zero_only_pairs": [list(p) for p in res_x["zero_pairs"]],
        "zero_forced_nodes": len(in_zero),
        "zero_forced_components": comp_x,
        "support_all_zero_forced": (len(in_zero) == len(fib_x) and len(comp_x) == 1),
    }
    # affine span rank of primal support
    bx = sorted(fib_x.keys())
    base = bx[0]
    diffs = [tuple((p[i] - base[i]) % 7 for i in range(5)) for p in bx[1:]]
    rk_x = rank_mod7(diffs)
    out["primal"]["affine_span_rank_over_F7"] = rk_x
    print("primal support affine span rank:", rk_x)

    # ---------- dual: fibres over y ----------
    fib_y = gao_data.fibres_over(pts, outer=1)
    res_y = common.analyse(fib_y, verbose=True)
    in_zero_y = set(res_y["adj"].keys())
    comp_y = [len(c) for c in res_y["components"]]
    out["dual"] = {
        "support_size": len(fib_y),
        "classes": {n: {"outer_size": len(res_y["cls_keys"][n]),
                        "fibre_size": len(res_y["cls_fib"][n])}
                    for n in res_y["names"]},
        "edge_counts": {f"{a}-{b}": len(p) for (a, b), p in res_y["edge_pairs"].items()},
        "allowed_counts": {f"{a}-{b}": int(al.sum())
                           for (a, b), al in res_y["allowed"].items()},
        "zero_only_pairs": [list(p) for p in res_y["zero_pairs"]],
        "zero_forced_nodes": len(in_zero_y),
        "zero_forced_components": comp_y,
        "support_all_zero_forced": (len(in_zero_y) == len(fib_y) and len(comp_y) == 1),
    }
    by = sorted(fib_y.keys())
    base = by[0]
    diffs = [tuple((p[i] - base[i]) % 7 for i in range(5)) for p in by[1:]]
    rk_y = rank_mod7(diffs)
    out["dual"]["affine_span_rank_over_F7"] = rk_y
    print("dual support affine span rank:", rk_y)

    # ---------- concrete phi tests (primal) ----------
    # every constant phi passes; any nonconstant phi must fail on an edge.
    rng = random.Random(20261221)
    tests = []
    # linear phi(x) = A x for random / elementary / scalar matrices
    mats = []
    mats.append(("zero", [[0] * 5 for _ in range(5)]))
    mats.append(("identity", [[1 if i == j else 0 for j in range(5)] for i in range(5)]))
    for i in range(5):
        for j in range(5):
            A = [[0] * 5 for _ in range(5)]
            A[i][j] = 1
            mats.append((f"E{i}{j}", A))
    for u in range(1, 7):
        A = [[u if i == j else 0 for j in range(5)] for i in range(5)]
        mats.append((f"scalar{u}", A))
    for _ in range(200):
        A = [[rng.randrange(7) for _ in range(5)] for _ in range(5)]
        mats.append(("random", A))
    lin_results = {"zero": 0, "nonzero": 0, "pass_examples": [], "fail_example_matrices": []}
    for name, A in mats:
        phi = {x: phi_from_matrix(A, x) for x in fib_x}
        ok, viol = common.check_phi(res_x, phi)
        if ok:
            if name == "zero":
                lin_results["zero"] += 1
            else:
                lin_results["nonzero"] += 1
                if len(lin_results["pass_examples"]) < 5:
                    lin_results["pass_examples"].append({"name": name, "A": A})
        else:
            if len(lin_results["fail_example_matrices"]) < 3:
                lin_results["fail_example_matrices"].append({
                    "name": name, "A": A,
                    "violation": {"class_a": viol[0], "class_b": viol[1],
                                  "u": list(viol[2]), "v": list(viol[3]),
                                  "required_shift": list(viol[4])}})
    out["linear_phi_tests"] = {"count": len(mats), **lin_results}
    print("linear phi tests: total", len(mats), "nonzero passing:", lin_results["nonzero"])

    # nonlinear example: quadratic phi, random phi, layer-permutation-like phi
    nonlin = {}
    # quadratic phi_i(x) = (sum_j c_ij x_j^2) mod 7
    qA = [[rng.randrange(7) for _ in range(5)] for _ in range(5)]
    phi_q = {x: tuple(sum(qA[i][j] * x[j] * x[j] for j in range(5)) % 7 for i in range(5))
             for x in fib_x}
    ok, viol = common.check_phi(res_x, phi_q)
    nonlin["quadratic"] = {"ok": ok, "violation": None if ok else [viol[0], viol[1], list(viol[2]), list(viol[3]), list(viol[4])]}
    # random phi
    phi_r = {x: tuple(rng.randrange(7) for _ in range(5)) for x in fib_x}
    ok, viol = common.check_phi(res_x, phi_r)
    nonlin["random"] = {"ok": ok, "violation": None if ok else [viol[0], viol[1], list(viol[2]), list(viol[3]), list(viol[4])]}
    # nonlinear coordinate permutation depending on x: e.g. rotate y by (x_0 mod 5)
    # (that is not a fibre translation; tested separately in 04)
    # linear phi on DUAL direction: psi(y) = B y
    dual_tests = []
    for _ in range(30):
        B = [[rng.randrange(7) for _ in range(5)] for _ in range(5)]
        psi = {y: phi_from_matrix(B, y) for y in fib_y}
        ok, viol = common.check_phi(res_y, psi)
        dual_tests.append(ok)
    out["dual_psi_random_one_ninety_nine"] = {"tests": len(dual_tests), "passing": sum(dual_tests)}
    out["nonlinear_phi_examples"] = nonlin
    print("nonlinear phi examples:", nonlin)
    print("dual random psi passing:", sum(dual_tests), "/", len(dual_tests))
    out["seconds"] = round(time.time() - t0, 2)
    with open(HERE / "03_fibre_twists.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 03_fibre_twists.json in", out["seconds"], "s")


if __name__ == "__main__":
    main()
