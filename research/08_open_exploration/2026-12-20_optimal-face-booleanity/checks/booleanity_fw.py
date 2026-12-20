#!/usr/bin/env python3
r"""Frank-Wolfe / LP-oracle lower bounds for the optimal-face Booleanity Phi_d.

Polytope (the Fourier description of the Lovasz-tight polytope K_d(theta^d)):

    P_d(theta) = { x in [0,1]^(Z_7^d) :
                   sum_v x_v = theta^d,
                   Re hat x(k) = Im hat x(k) = 0 for k in B0 \ {0},
                   sum_{e in {0,1}^d} x_{v+e} <= 1 for every v in Z_7^d },

where B0 = {0, +-1, +-2}^d and theta = vartheta(C_7).

Objective (optimal-face Booleanity):

    Phi_d(x) = ||x||_2^2 / theta^d = sum_v x_v^2 / theta^d
             = 1 - sum_v x_v(1-x_v) / theta^d        (on sum_v x_v = theta^d).

This program only produces FEASIBLE-POINT LOWER BOUNDS on max_{x in P_d} Phi_d(x).
It never claims an upper bound.

Algorithm:
  * build the sparse clique inequalities and the real Fourier equalities;
  * get a feasible vertex by an LP ("LP projection") with a seed objective;
  * iterate the Frank-Wolfe linear oracle  y = argmax_{z in P_d} <x, z>
    (the gradient of the convex quadratic ||x||^2 is 2x), accepting y whenever
    its norm strictly increases; stop when the oracle returns no improvement;
  * multi-start from random Gaussian objectives and structured seeds;
  * for every recorded point report sum/Fourier/clique/bound residuals and a
    numerically certified feasible floor obtained by orthogonal projection on
    the equality subspace and, if needed, a tiny convex blend with the strictly
    feasible uniform point.

Run (CPU only, no bytecode, warnings as errors):

  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 python3 -B -W error \
      research/08_open_exploration/2026-12-20_optimal-face-booleanity/checks/booleanity_fw.py

See notes/booleanity_fw.md for the operational definitions of the structured
seeds (the prompt supplied names, not formulas).
"""

from __future__ import annotations

# CPU-only hygiene: set before importing numpy/scipy.
for _k, _v in {
    "CUDA_VISIBLE_DEVICES": "",
    "PYTHONDONTWRITEBYTECODE": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}.items():
    __import__("os").environ.setdefault(_k, _v)

import argparse
import itertools
import json
import math
import multiprocessing as mp
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sp
from scipy.optimize import linprog

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DEFAULT_OUT = HERE.parent / "results" / "booleanity_fw.json"
SEED_D4 = ROOT / "research" / "02_discovery_stages" / "stage12" / "plan_a1_cont_md" / "seeds" / "seed_d4_108.txt"

SUPPLIED_BASELINES = {"d1": 0.491760, "d2": 0.429810, "d3": 0.357178, "d4_reference": 0.357178}


def _jsonable(obj):
    """Recursively convert numpy scalars/arrays to plain Python objects."""
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [_jsonable(v) for v in obj.tolist()]
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


# ---------------------------------------------------------------------------
# Polytope construction and evaluation
# ---------------------------------------------------------------------------


def canonical_freqs(d):
    """One representative from each {k, -k} pair in B0 \\ {0}."""
    out = []
    for k in itertools.product((0, 1, 2, 5, 6), repeat=d):
        if all(v == 0 for v in k):
            continue
        nz = next(v for v in k if v != 0)
        if nz in (1, 2):
            out.append(k)
    return out


def build_polytope(d):
    t0 = time.perf_counter()
    n = 7 ** d
    M = THETA ** d
    V = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    K = np.array(canonical_freqs(d), dtype=np.int64)
    npairs = K.shape[0]
    assert npairs == (5 ** d - 1) // 2, (d, npairs)
    phase = 2.0 * math.pi * (V @ K.T) / 7.0
    Fou = np.vstack([np.cos(phase).T, np.sin(phase).T]).astype(np.float64)
    Aeq = np.vstack([np.ones((1, n), dtype=np.float64), Fou])
    beq = np.zeros(Aeq.shape[0], dtype=np.float64)
    beq[0] = M
    row_norm2 = np.sum(Aeq * Aeq, axis=1)
    row_norm2[0] = float(n)
    if Aeq.shape[0] > 1:
        row_norm2[1:] = float(n) / 2.0
    pow7 = (7 ** np.arange(d, dtype=np.int64)).astype(np.int64)
    E = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int64)
    idx = np.zeros((n, 2 ** d), dtype=np.int64)
    for j in range(d):
        idx += ((V[:, j][:, None] - E[None, :, j]) % 7) * pow7[j]
    rows = np.repeat(np.arange(n, dtype=np.int64), 2 ** d)
    Acl = sp.csr_matrix(
        (np.ones(n * (2 ** d), dtype=np.float64), (rows, idx.ravel())),
        shape=(n, n),
    )
    Acl.sum_duplicates()
    grid = np.indices((7,) * d)
    in_b0 = np.ones((7,) * d, dtype=bool)
    for j in range(d):
        in_b0 &= (grid[j] <= 2) | (grid[j] >= 5)
    high_fft_mask = ~in_b0
    pol = {
        "d": d,
        "n": n,
        "M": float(M),
        "theta": float(THETA),
        "V": V,
        "K": K,
        "npairs": int(npairs),
        "n_fourier_real": int(2 * npairs),
        "n_eq": int(Aeq.shape[0]),
        "n_cliques": int(n),
        "Aeq": Aeq,
        "beq": beq,
        "row_norm2": row_norm2,
        "Acl": Acl,
        "high_fft_mask": high_fft_mask,
        "build_seconds": time.perf_counter() - t0,
    }
    return pol


def evaluate(x, D):
    """Evaluate all P_d residuals and Phi_d for a point x."""
    d = D["d"]
    n = D["n"]
    M = D["M"]
    x = np.asarray(x, dtype=np.float64)
    total = float(np.sum(x))
    sum_res = abs(total - M)
    fourier_rows = D["Aeq"][1:] @ x
    fourier_res = float(np.max(np.abs(fourier_rows))) if fourier_rows.size else 0.0
    cl = D["Acl"] @ x
    clmax = float(np.max(cl))
    # Independent-scale FFT check at the canonical B0 frequencies.
    hat = np.fft.fftn(x.reshape((7,) * d))
    if D["K"].shape[0]:
        ks = tuple(D["K"].T)
        fft_res = float(np.max(np.abs(hat[ks])))
    else:
        fft_res = 0.0
    phi = float((x @ x) / M)
    defect_mass = float(np.sum(x * (1.0 - x)) / M)
    return {
        "phi": phi,
        "booleanity_defect_mass": defect_mass,
        "sum": total,
        "sum_residual": float(sum_res),
        "fourier_residual_linf": float(fourier_res),
        "fourier_residual_fft_linf": float(fft_res),
        "clique_max": clmax,
        "clique_violation": float(max(0.0, clmax - 1.0)),
        "x_min": float(np.min(x)),
        "x_max": float(np.max(x)),
        "bound_violation": float(max(0.0, -np.min(x), np.max(x) - 1.0)),
        "num_support_gt_1e-8": int(np.sum(x > 1e-8)),
        "num_gt_half": int(np.sum(x > 0.5)),
        "num_near_one": int(np.sum(x > 1.0 - 1e-8)),
    }


def quick_feasible_ok(x, D):
    if x is None or not np.all(np.isfinite(x)):
        return False
    ev = evaluate(x, D)
    return (
        ev["sum_residual"] <= 1e-5 * max(1.0, D["M"])
        and ev["fourier_residual_linf"] <= 1e-5
        and ev["clique_max"] <= 1.0 + 1e-5
        and ev["x_min"] >= -1e-7
        and ev["x_max"] <= 1.0 + 1e-7
    )


def solve_lp(D, c, primary_method=None, primary_presolve=None):
    """Maximize c.x over P_d. Returns (x, info)."""
    n = D["n"]
    c = np.asarray(c, dtype=np.float64)
    if primary_method is None:
        if D["d"] == 4:
            primary_method = "highs-ipm"
            primary_presolve = False
        else:
            primary_method = "highs"
            primary_presolve = True
    if primary_presolve is None:
        primary_presolve = True
    attempts = [(primary_method, primary_presolve)]
    if D["d"] == 4:
        attempts += [("highs", False), ("highs", True)]
    else:
        attempts += [("highs", False)]
    last_msg = None
    fallbacks = 0
    for k, (method, presolve) in enumerate(attempts):
        t0 = time.perf_counter()
        r = linprog(
            -c,
            A_ub=D["Acl"],
            b_ub=np.ones(n, dtype=np.float64),
            A_eq=D["Aeq"],
            b_eq=D["beq"],
            bounds=(0.0, 1.0),
            method=method,
            options={"presolve": bool(presolve)},
        )
        dt = time.perf_counter() - t0
        if r.success and r.x is not None and quick_feasible_ok(r.x, D):
            info = {
                "method": method,
                "presolve": bool(presolve),
                "seconds": float(dt),
                "fallbacks": int(fallbacks),
                "nit": int(getattr(r, "nit", 0) or 0),
                "message": str(r.message),
            }
            return np.asarray(r.x, dtype=np.float64), info
        last_msg = getattr(r, "message", "solve failed")
        fallbacks += 1
    raise RuntimeError(f"LP solve failed for d={D['d']}: {last_msg}")


def affine_project(x, D):
    """Orthogonal projection onto {sum x=M, Fourier B0\\{0} zeros}.

    The rows of Aeq are mutually orthogonal on the full Z_7^d grid.
    """
    xp = np.array(x, dtype=np.float64, copy=True)
    for _ in range(2):
        res = D["Aeq"] @ xp - D["beq"]
        xp -= D["Aeq"].T @ (res / D["row_norm2"])
    return xp


def certify_feasible(x, D, safety=1e-12, max_rounds=6):
    """Project to the affine subspace and blend minimally with the feasible uniform point.

    Returns a point that satisfies the equalities to ~1e-15 and the inequalities
    at floating point accuracy; the reported blend t is the convex weight on the
    uniform feasible point u_v = M/n.
    """
    n = D["n"]
    M = D["M"]
    u = np.full(n, M / n, dtype=np.float64)
    clu = float((2 ** D["d"]) * M / n)
    xp = affine_project(x, D)
    last_t = 0.0
    rounds = 0
    for rounds in range(1, max_rounds + 1):
        cl = float((D["Acl"] @ xp).max())
        mn = float(xp.min())
        mx = float(xp.max())
        t = 0.0
        if cl > 1.0:
            t = max(t, (cl - 1.0) / (cl - clu))
        if mn < 0.0:
            t = max(t, (-mn) / (u[0] - mn))
        if mx > 1.0:
            t = max(t, (mx - 1.0) / (mx - u[0]))
        if t <= 0.0:
            break
        t = min(1.0, t * (1.0 + 1e-6) + safety)
        last_t = t
        xp = (1.0 - t) * xp + t * u
        xp = affine_project(xp, D)
    ev = evaluate(xp, D)
    return {
        "x": xp,
        "blend_t": float(last_t),
        "blend_rounds": int(rounds),
        "phi": float((xp @ xp) / M),
        "eval": ev,
    }


def high_mode_fraction(c, D):
    """Fraction of ||c||^2 carried by Fourier modes outside B0 (i.e. the free face)."""
    c = np.asarray(c, dtype=np.float64)
    tot = float(c @ c)
    if tot == 0.0:
        return 0.0
    d = D["d"]
    h = np.fft.fftn(c.reshape((7,) * d))
    high = float(np.sum(np.abs(h[D["high_fft_mask"]]) ** 2) / D["n"])
    return float(math.sqrt(max(0.0, high) / tot))


# ---------------------------------------------------------------------------
# Seeds
# ---------------------------------------------------------------------------


def load_code_seed(D):
    """Load the verified C7^4 size-108 independent set and return its indicator."""
    d = D["d"]
    assert d == 4
    pts = []
    with open(SEED_D4, "r", encoding="utf-8") as fh:
        for line in fh:
            toks = line.split()
            if not toks:
                continue
            vals = [int(q) % 7 for q in toks]
            assert len(vals) == d, line
            pts.append(tuple(vals))
    pts = sorted(set(pts))
    n = D["n"]
    ind = np.zeros(n, dtype=np.float64)
    vlist = list(itertools.product(range(7), repeat=d))
    vid = {v: i for i, v in enumerate(vlist)}
    for p in pts:
        ind[vid[p]] = 1.0

    def adjacent(p, q):
        return all(((p[i] - q[i]) % 7) in (0, 1, 6) for i in range(d))

    bad = 0
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if adjacent(pts[i], pts[j]):
                bad += 1
    ev = evaluate(ind, D)
    meta = {
        "path": str(SEED_D4),
        "size": len(pts),
        "unique": len(pts),
        "adjacent_pairs": int(bad),
        "independent": bool(bad == 0),
        "indicator_clique_max": float(ev["clique_max"]),
        "indicator_sum": float(ev["sum"]),
        "indicator_phi_if_sum_were_theta_d": float(ev["phi"]),
        "sum_ratio_to_theta_d": float(len(pts) / D["M"]),
    }
    return ind, meta


def admissible_normals(D):
    """Canonical normals a (first nonzero entry 1) with every nonzero multiple
    containing a +-3 coordinate.  Then 1_{a.v=0} has Fourier support outside
    B0\\{0} and its scaled version satisfies all equalities of P_d."""
    d = D["d"]
    out = []
    V = D["V"]
    M = D["M"]
    Acl = D["Acl"]
    for a in itertools.product(range(7), repeat=d):
        if all(v == 0 for v in a):
            continue
        if next(v for v in a if v != 0) != 1:
            continue
        if not all(any(((t * q) % 7) in (3, 4) for q in a) for t in range(1, 7)):
            continue
        ind = (((V @ np.array(a, dtype=np.int64)) % 7) == 0).astype(np.float64)
        size = int(ind.sum())
        raw_cl = float((Acl @ ind).max())
        scaled = ind * (M / size)
        ev = evaluate(scaled, D)
        out.append(
            {
                "a": [int(q) for q in a],
                "hyperplane_size": int(size),
                "raw_clique_max": raw_cl,
                "scaled_clique_max": float(ev["clique_max"]),
                "scaled_sum_residual": float(ev["sum_residual"]),
                "scaled_fourier_residual_linf": float(ev["fourier_residual_linf"]),
                "scaled_phi": float(ev["phi"]),
                "scaled_indicator_feasible": bool(
                    ev["clique_max"] <= 1.0 + 1e-10
                    and ev["sum_residual"] <= 1e-8
                    and ev["fourier_residual_linf"] <= 1e-8
                    and ev["x_min"] >= -1e-12
                    and ev["x_max"] <= 1.0 + 1e-12
                ),
            }
        )
    return out


HYPER_NORMALS_D4 = [
    (1, 2, 3, 1),
    (1, 1, 2, 3),
    (1, 2, 2, 3),
    (1, 2, 3, 4),
    (1, 2, 3, 5),
    (0, 1, 2, 3),
    (1, 5, 0, 3),
    (1, 2, 1, 3),
]


def make_objective_seed(D, label, kind, c, extra=None):
    c = np.asarray(c, dtype=np.float64).copy()
    assert c.shape == (D["n"],)
    frac = high_mode_fraction(c, D)
    meta = {
        "kind": kind,
        "high_mode_fraction": frac,
        "objective_flat_on_P": bool(frac <= 1e-11),
        "objective_norm2": float(c @ c),
        "objective_min": float(c.min()),
        "objective_max": float(c.max()),
    }
    if extra:
        meta.update(extra)
    return {"label": label, "kind": kind, "objective": c, "meta": meta}


def build_d4_seeds(D, rng, n_random, n_subset, d1_best_x, d2_best_x, d3_best_x):
    V = D["V"]
    d = D["d"]
    seeds = []
    # 1. actual C7^4 size-108 independent set
    code_ind, code_meta = load_code_seed(D)
    seeds.append(make_objective_seed(D, "code_d4_108", "code", code_ind, {"code_seed": code_meta}))
    # 2. b=1 and b=2 cosine waves (lead's operational definition)
    for b in (1, 2):
        cprod = np.prod(1.0 + np.cos(2.0 * math.pi * b * V / 7.0), axis=1)
        seeds.append(
            make_objective_seed(
                D,
                f"cosine_prod_b{b}",
                "cosine_b1_b2",
                cprod,
                {"definition": "prod_j (1 + cos(2*pi*b*v_j/7))", "b": b},
            )
        )
        cplane = np.cos(2.0 * math.pi * b * V.sum(axis=1) / 7.0)
        seeds.append(
            make_objective_seed(
                D,
                f"cosine_plane_b{b}",
                "cosine_b1_b2",
                cplane,
                {"definition": "cos(2*pi*b*sum_j v_j/7)", "b": b},
            )
        )
    # Extra face waves: frequency +-3 is in the free (non-B0) part of the face.
    cprod3 = np.prod(1.0 + np.cos(2.0 * math.pi * 3.0 * V / 7.0), axis=1)
    seeds.append(
        make_objective_seed(
            D,
            "face_cosine_prod_b3",
            "face_cosine_extra",
            cprod3,
            {"definition": "prod_j (1 + cos(2*pi*3*v_j/7))", "b": 3},
        )
    )
    cplane3 = np.cos(2.0 * math.pi * 3.0 * V.sum(axis=1) / 7.0)
    seeds.append(
        make_objective_seed(
            D,
            "face_cosine_plane_b3",
            "face_cosine_extra",
            cplane3,
            {"definition": "cos(2*pi*3*sum_j v_j/7)", "b": 3},
        )
    )
    ccoord3 = np.cos(2.0 * math.pi * 3.0 * V[:, 0] / 7.0)
    seeds.append(
        make_objective_seed(
            D,
            "face_cosine_coord_b3",
            "face_cosine_extra",
            ccoord3,
            {"definition": "cos(2*pi*3*v_0/7)", "b": 3},
        )
    )
    # 3. dual-subspace / affine-hyperplane seeds
    normal_stats = admissible_normals(D)
    by_normal = {tuple(r["a"]): r for r in normal_stats}
    for a in HYPER_NORMALS_D4:
        assert a in by_normal, a
        ind = (((D["V"] @ np.array(a, dtype=np.int64)) % 7) == 0).astype(np.float64)
        seeds.append(
            make_objective_seed(
                D,
                "hyperplane_" + "".join(str(q) for q in a),
                "dual_subspace",
                ind,
                {
                    "normal": list(a),
                    "definition": "indicator of H={v: a.v=0 mod 7}; LP objective",
                    "scaled_indicator_feasible": by_normal[a]["scaled_indicator_feasible"],
                    "scaled_clique_max": by_normal[a]["scaled_clique_max"],
                },
            )
        )
    # 4. tensor-product / lifted feasible seed directions
    u1 = np.asarray(d1_best_x, dtype=np.float64)

    def tensor(a, dd):
        out = np.asarray(a, dtype=np.float64).copy()
        for _ in range(dd - 1):
            out = np.multiply.outer(out, np.asarray(a, dtype=np.float64)).ravel()
        return out

    seeds.append(
        make_objective_seed(
            D,
            "tensor_u1_pow4",
            "tensor_lift",
            tensor(u1, d),
            {"definition": "u1 kron u1 kron u1 kron u1 (feasible product point)"},
        )
    )
    if d2_best_x is not None:
        seeds.append(
            make_objective_seed(
                D,
                "tensor_x2best_pow2",
                "tensor_lift",
                tensor(d2_best_x, d // 2),
                {"definition": "x2_best kron x2_best (feasible product point)"},
            )
        )
    if d3_best_x is not None:
        x3 = np.asarray(d3_best_x, dtype=np.float64).reshape((7,) * 3)
        seeds.append(
            make_objective_seed(
                D,
                "tensor_x3best_x_u1",
                "tensor_lift",
                np.multiply.outer(x3, u1).ravel(),
                {"definition": "x3_best kron u1 (feasible product point)"},
            )
        )
    # 5. random sparse 0/1 subset objectives
    n = D["n"]
    subset_sizes = [108, 150, 220, 320][:n_subset]
    for i, sz in enumerate(subset_sizes):
        c = np.zeros(n, dtype=np.float64)
        c[rng.choice(n, size=min(sz, n), replace=False)] = 1.0
        seeds.append(
            make_objective_seed(
                D, f"random_subset_{sz}_{i}", "random_subset", c, {"subset_size": int(sz)}
            )
        )
    # 6. random Gaussian objectives
    for i in range(n_random):
        c = rng.normal(size=n)
        seeds.append(make_objective_seed(D, f"random_gauss_{i:02d}", "random_gaussian", c))
    return seeds, {
        "hyperplane_scan": {
            "n_admissible_normal_classes": len(normal_stats),
            "n_scaled_indicators_feasible": int(sum(r["scaled_indicator_feasible"] for r in normal_stats)),
            "scaled_clique_max_min": float(min(r["scaled_clique_max"] for r in normal_stats)),
            "scaled_clique_max_max": float(max(r["scaled_clique_max"] for r in normal_stats)),
            "raw_clique_max_values": sorted(set(int(r["raw_clique_max"]) for r in normal_stats)),
            "scaled_phi_all": float(normal_stats[0]["scaled_phi"]),
            "classes": normal_stats,
        }
    }


# ---------------------------------------------------------------------------
# Frank-Wolfe chain
# ---------------------------------------------------------------------------


def fw_chain(D, label, kind, objective=None, start_x=None, max_iter=10, tol=1e-9, meta=None):
    t0 = time.perf_counter()
    M = D["M"]
    n = D["n"]
    lp_seconds = 0.0
    lp_calls = 0
    fallbacks = 0
    nit_sum = 0
    solve_iters = []
    if start_x is None:
        assert objective is not None
        x, info = solve_lp(D, objective)
        lp_calls = 1
        lp_seconds += info["seconds"]
        fallbacks += info["fallbacks"]
        nit_sum += info["nit"]
        solve_iters.append(info)
    else:
        x = np.asarray(start_x, dtype=np.float64).copy()
    e0 = evaluate(x, D)
    history = [float(e0["phi"])]
    converged = False
    for _ in range(int(max_iter)):
        y, info = solve_lp(D, x)
        lp_calls += 1
        lp_seconds += info["seconds"]
        fallbacks += info["fallbacks"]
        nit_sum += info["nit"]
        solve_iters.append(info)
        py = float((y @ y) / M)
        if py > history[-1] + tol:
            x = y
            history.append(py)
        else:
            converged = True
            break
    raw = evaluate(x, D)
    cert = certify_feasible(x, D)
    runtime = time.perf_counter() - t0
    rec = {
        "label": label,
        "kind": kind,
        "meta": meta or {},
        "initial_phi": float(e0["phi"]),
        "final_phi_raw": float(raw["phi"]),
        "final_phi_certified": float(cert["phi"]),
        "iters_accepted": int(len(history) - 1),
        "lp_calls": int(lp_calls),
        "max_iter": int(max_iter),
        "converged": bool(converged),
        "tol": float(tol),
        "history_phi": [float(v) for v in history],
        "runtime_s": float(runtime),
        "lp_seconds": float(lp_seconds),
        "solver_nit_sum": int(nit_sum),
        "lp_fallbacks": int(fallbacks),
        "cert_blend_t": float(cert["blend_t"]),
        "eval_raw": raw,
        "eval_certified": cert["eval"],
        "x": [float(v) for v in x],
        "_cert_x": [float(v) for v in cert["x"]],
    }
    return rec


# ---------------------------------------------------------------------------
# Multiprocessing worker
# ---------------------------------------------------------------------------

_POLYS = None


def _worker_init():
    global _POLYS
    _POLYS = {d: build_polytope(d) for d in (1, 2, 3, 4)}


def _worker_run(task):
    D = _POLYS[task["d"]]
    objective = task.get("objective")
    start_x = task.get("start_x")
    rec = fw_chain(
        D,
        task["label"],
        task["kind"],
        objective=None if objective is None else np.asarray(objective, dtype=np.float64),
        start_x=None if start_x is None else np.asarray(start_x, dtype=np.float64),
        max_iter=task.get("max_iter", 10),
        tol=task.get("tol", 1e-9),
        meta=task.get("meta", {}),
    )
    return rec


def _run_tasks(tasks, workers, progress_prefix=""):
    """Run fw_chain tasks over a persistent pool (spawn)."""
    if not tasks:
        return []
    if workers <= 1:
        _worker_init()
        out = []
        for t in tasks:
            rec = _worker_run(t)
            print(
                f"[{progress_prefix}] {rec['label']}: phi={rec['final_phi_raw']:.9f} "
                f"iters={rec['iters_accepted']} conv={rec['converged']} "
                f"t={rec['runtime_s']:.1f}s",
                flush=True,
            )
            out.append(rec)
        return out
    ctx = mp.get_context("spawn")
    out = []
    with ctx.Pool(processes=workers, initializer=_worker_init) as pool:
        for rec in pool.imap_unordered(_worker_run, tasks, chunksize=1):
            print(
                f"[{progress_prefix}] {rec['label']}: phi={rec['final_phi_raw']:.9f} "
                f"iters={rec['iters_accepted']} conv={rec['converged']} "
                f"t={rec['runtime_s']:.1f}s lp_calls={rec['lp_calls']}",
                flush=True,
            )
            out.append(rec)
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def _write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(_jsonable(data), fh, indent=1, sort_keys=True, allow_nan=False)
        fh.write("\n")
    os.replace(tmp, path)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", default=str(DEFAULT_OUT))
    p.add_argument("--workers", type=int, default=7)
    p.add_argument("--d1-starts", type=int, default=16)
    p.add_argument("--d2-starts", type=int, default=128)
    p.add_argument("--d2-max-iters", type=int, default=80)
    p.add_argument("--d3-starts", type=int, default=160)
    p.add_argument("--d3-max-iters", type=int, default=80)
    p.add_argument("--d4-random-starts", type=int, default=32)
    p.add_argument("--d4-subset-starts", type=int, default=4)
    p.add_argument("--d4-phase1-iters", type=int, default=10)
    p.add_argument("--d4-continue-top", type=int, default=10)
    p.add_argument("--d4-continue-iters", type=int, default=30)
    p.add_argument("--no-d4-continue", action="store_true")
    p.add_argument("--pilot", action="store_true", help="small end-to-end smoke test")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.pilot:
        # Only overrides counts when the caller left the defaults; explicit flags still win.
        if args.d4_random_starts == 32:
            args.d4_random_starts = 4
        if args.d4_subset_starts == 4:
            args.d4_subset_starts = 2
        if args.d4_phase1_iters == 10:
            args.d4_phase1_iters = 3
        if args.d4_continue_top == 10:
            args.d4_continue_top = 2
        if args.d4_continue_iters == 30:
            args.d4_continue_iters = 3
        if args.d3_starts == 160:
            args.d3_starts = 12
        if args.d2_starts == 128:
            args.d2_starts = 12
        if args.d1_starts == 16:
            args.d1_starts = 4

    wall0 = time.perf_counter()
    out = {
        "campaign": "2026-12-20_optimal-face-booleanity",
        "task": "task-16",
        "owner": "booleanity-fw",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "platform": platform.platform(),
        "python": sys.version,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "theta": float(THETA),
        "theta_formula": "7*cos(pi/7)/(1+cos(pi/7))",
        "objective": "Phi_d(x) = ||x||_2^2 / theta^d = sum x_v^2 / theta^d",
        "claim_scope": "numerical feasible-point lower bounds only; no upper bounds",
        "supplied_baselines": SUPPLIED_BASELINES,
        "config": vars(args),
        "environment": {
            k: os.environ.get(k, "")
            for k in (
                "CUDA_VISIBLE_DEVICES",
                "PYTHONDONTWRITEBYTECODE",
                "OPENBLAS_NUM_THREADS",
                "OMP_NUM_THREADS",
            )
        },
        "status": "running",
    }
    _write_json(args.out, out)

    print(f"theta={THETA!r}", flush=True)

    # --- build polytopes in the parent for reporting/consistency checks ---------
    Ds = {d: build_polytope(d) for d in (1, 2, 3, 4)}
    counts = {}
    for d, D in Ds.items():
        u = np.full(D["n"], D["M"] / D["n"])
        evu = evaluate(u, D)
        counts[f"d{d}"] = {
            "n": D["n"],
            "theta_d": D["M"],
            "n_eq": D["n_eq"],
            "n_real_fourier_constraints": D["n_fourier_real"],
            "n_frequency_pairs": D["npairs"],
            "n_cliques": D["n_cliques"],
            "clique_size": 2 ** d,
            "uniform_point_feasible": bool(
                evu["sum_residual"] < 1e-9
                and evu["fourier_residual_linf"] < 1e-9
                and evu["clique_max"] < 1.0
                and evu["x_min"] > 0
            ),
            "uniform_clique_max": evu["clique_max"],
            "uniform_phi": evu["phi"],
            "build_seconds": D["build_seconds"],
        }
    out["polytope_counts"] = counts
    print("polytope counts:", json.dumps(counts, sort_keys=True), flush=True)

    # --- d=1,2,3 baselines / local lower bounds --------------------------------
    rng_d = {1: np.random.default_rng(101), 2: np.random.default_rng(202), 3: np.random.default_rng(303)}
    d123 = {}
    for d in (1, 2, 3):
        n = Ds[d]["n"]
        tasks = []
        for i in range(args.d1_starts if d == 1 else (args.d2_starts if d == 2 else args.d3_starts)):
            c = rng_d[d].normal(size=n)
            tasks.append(
                {
                    "d": d,
                    "label": f"d{d}_random_gauss_{i:03d}",
                    "kind": "random_gaussian",
                    "objective": c.tolist(),
                    "max_iter": args.d2_max_iters if d == 2 else args.d3_max_iters,
                    "tol": 1e-9,
                    "meta": {},
                }
            )
        # A few structured seeds at d=2,3 for context (cheap).
        Vd = Ds[d]["V"]
        if d == 1:
            # symmetric-face cosine objective (frequency +-3 is the free mode)
            c = np.cos(2.0 * math.pi * 3.0 * Vd[:, 0] / 7.0)
            tasks.append(
                {
                    "d": d,
                    "label": "d1_face_cosine_b3",
                    "kind": "face_cosine_extra",
                    "objective": c.tolist(),
                    "max_iter": args.d3_max_iters,
                    "tol": 1e-9,
                    "meta": {},
                }
            )
        else:
            for b in (1, 2):
                cp = np.prod(1.0 + np.cos(2.0 * math.pi * b * Vd / 7.0), axis=1)
                tasks.append(
                    {
                        "d": d,
                        "label": f"d{d}_cosine_prod_b{b}",
                        "kind": "cosine_b1_b2",
                        "objective": cp.tolist(),
                        "max_iter": args.d2_max_iters if d == 2 else args.d3_max_iters,
                        "tol": 1e-9,
                        "meta": {},
                    }
                )
            if d == 3:
                # all 8 admissible hyperplane classes for d=3, indicators as objectives
                stats3 = admissible_normals(Ds[3])
                for r in stats3[:4]:
                    a3 = r["a"]
                    ind = (((Vd @ np.array(a3, dtype=np.int64)) % 7) == 0).astype(np.float64)
                    tasks.append(
                        {
                            "d": 3,
                            "label": "d3_hyperplane_" + "".join(str(q) for q in a3),
                            "kind": "dual_subspace",
                            "objective": ind.tolist(),
                            "max_iter": args.d3_max_iters,
                            "tol": 1e-9,
                            "meta": {},
                        }
                    )
        t0 = time.perf_counter()
        recs = _run_tasks(tasks, args.workers, progress_prefix=f"d{d}")
        recs_sorted = sorted(recs, key=lambda r: -r["final_phi_certified"])
        best = recs_sorted[0]
        base = SUPPLIED_BASELINES[f"d{d}"]
        summ = {
            "n": Ds[d]["n"],
            "theta_d": Ds[d]["M"],
            "n_starts": len(recs),
            "best_label": best["label"],
            "best_phi_raw": best["final_phi_raw"],
            "best_phi_certified": best["final_phi_certified"],
            "best_eval_certified": best["eval_certified"],
            "best_eval_raw": best["eval_raw"],
            "best_history_phi": best["history_phi"],
            "best_iters_accepted": best["iters_accepted"],
            "best_converged": best["converged"],
            "best_runtime_s": best["runtime_s"],
            "supplied_baseline": base,
            "delta_vs_supplied": float(best["final_phi_certified"] - base),
            "beats_supplied_baseline": bool(best["final_phi_certified"] > base),
            "phi_distribution": {
                "min": float(min(r["final_phi_certified"] for r in recs)),
                "median": float(np.median([r["final_phi_certified"] for r in recs])),
                "max": float(max(r["final_phi_certified"] for r in recs)),
            },
            "top5": [
                {
                    "label": r["label"],
                    "phi": r["final_phi_certified"],
                    "iters": r["iters_accepted"],
                    "converged": r["converged"],
                    "lp_calls": r["lp_calls"],
                }
                for r in recs_sorted[:5]
            ],
            "seeds": recs_sorted,
            "batch_wall_seconds": float(time.perf_counter() - t0),
        }
        d123[f"d{d}"] = summ
        out[f"d{d}"] = summ
        print(
            f"=== d={d}: best={best['final_phi_certified']:.10f} ({best['label']}), "
            f"supplied={base}, delta={summ['delta_vs_supplied']:+.6f}, "
            f"raw={best['final_phi_raw']:.10f}, "
            f"sumres={best['eval_raw']['sum_residual']:.2e}, "
            f"fourier={best['eval_raw']['fourier_residual_fft_linf']:.2e}, "
            f"clmax={best['eval_raw']['clique_max']:.12f}",
            flush=True,
        )
        _write_json(args.out, out)

    d1_best_x = np.asarray(d123["d1"]["seeds"][0]["x"], dtype=np.float64)
    d2_best_x = np.asarray(d123["d2"]["seeds"][0]["x"], dtype=np.float64)
    d3_best_x = np.asarray(d123["d3"]["seeds"][0]["x"], dtype=np.float64)

    # --- d=4 seeds -------------------------------------------------------------
    rng4 = np.random.default_rng(20261220)
    seeds4, seed_info = build_d4_seeds(
        Ds[4],
        rng4,
        n_random=args.d4_random_starts,
        n_subset=args.d4_subset_starts,
        d1_best_x=d1_best_x,
        d2_best_x=d2_best_x,
        d3_best_x=d3_best_x,
    )
    out["d4"] = {
        "seed_info": seed_info,
        "supplied_reference_phi": SUPPLIED_BASELINES["d4_reference"],
        "n_seeds": len(seeds4),
    }
    print(
        f"d4 seeds: {len(seeds4)} total; "
        f"hyperplane classes={seed_info['hyperplane_scan']['n_admissible_normal_classes']}, "
        f"feasible scaled indicators={seed_info['hyperplane_scan']['n_scaled_indicators_feasible']}, "
        f"scaled clique max range=[{seed_info['hyperplane_scan']['scaled_clique_max_min']:.6f},"
        f"{seed_info['hyperplane_scan']['scaled_clique_max_max']:.6f}]",
        flush=True,
    )
    flat = [s for s in seeds4 if s["meta"]["objective_flat_on_P"]]
    print(
        "d4 flat objectives on P (b=1,2 cosines are constant on the affine hull): "
        + ", ".join(s["label"] for s in flat),
        flush=True,
    )
    for s in seeds4:
        if s["kind"] == "code":
            print("d4 code seed validation:", json.dumps(s["meta"]["code_seed"], sort_keys=True), flush=True)

    # --- d=4 phase 1 -----------------------------------------------------------
    tasks = []
    for s in seeds4:
        tasks.append(
            {
                "d": 4,
                "label": s["label"],
                "kind": s["kind"],
                "objective": s["objective"].tolist(),
                "max_iter": args.d4_phase1_iters,
                "tol": 1e-9,
                "meta": s["meta"],
            }
        )
    t0 = time.perf_counter()
    phase1 = _run_tasks(tasks, args.workers, progress_prefix="d4-phase1")
    phase1_sorted = sorted(phase1, key=lambda r: -r["final_phi_certified"])
    out["d4"]["phase1"] = {
        "max_iter": args.d4_phase1_iters,
        "wall_seconds": float(time.perf_counter() - t0),
        "n_seeds": len(phase1),
        "best_label": phase1_sorted[0]["label"],
        "best_phi_certified": phase1_sorted[0]["final_phi_certified"],
        "best_eval_raw": phase1_sorted[0]["eval_raw"],
        "top10": [
            {
                "label": r["label"],
                "kind": r["kind"],
                "phi": r["final_phi_certified"],
                "raw": r["final_phi_raw"],
                "iters": r["iters_accepted"],
                "lp_calls": r["lp_calls"],
                "converged": r["converged"],
                "runtime_s": r["runtime_s"],
            }
            for r in phase1_sorted[:10]
        ],
        "seeds": phase1_sorted,
    }
    print(
        f"=== d4 phase1 best={phase1_sorted[0]['final_phi_certified']:.10f} "
        f"({phase1_sorted[0]['label']}), wall={out['d4']['phase1']['wall_seconds']:.1f}s",
        flush=True,
    )
    _write_json(args.out, out)

    # --- d=4 continuation from the best phase-1 chains --------------------------
    all_final = {r["label"]: r for r in phase1}
    if not args.no_d4_continue and args.d4_continue_top > 0 and args.d4_continue_iters > 0:
        # Skip already-converged points (continuing them only confirms one more LP).
        candidates = [r for r in phase1_sorted if not r["converged"]]
        if len(candidates) < args.d4_continue_top:
            candidates += [r for r in phase1_sorted if r["converged"]]
        candidates = candidates[: args.d4_continue_top]
        ctasks = []
        for r in candidates:
            ctasks.append(
                {
                    "d": 4,
                    "label": r["label"] + "_cont",
                    "kind": r["kind"] + "_continued",
                    "start_x": r["x"],
                    "max_iter": args.d4_continue_iters,
                    "tol": 1e-9,
                    "meta": {
                        "continued_from": r["label"],
                        "phase1_phi": r["final_phi_certified"],
                        "phase1_iters": r["iters_accepted"],
                        "_original_meta_marker": True,
                    },
                }
            )
        t0 = time.perf_counter()
        cont = _run_tasks(ctasks, args.workers, progress_prefix="d4-cont")
        cont_sorted = sorted(cont, key=lambda r: -r["final_phi_certified"])
        out["d4"]["continuation"] = {
            "wall_seconds": float(time.perf_counter() - t0),
            "max_iter": args.d4_continue_iters,
            "n_continued": len(cont),
            "top10": [
                {
                    "label": r["label"],
                    "phi": r["final_phi_certified"],
                    "raw": r["final_phi_raw"],
                    "iters": r["iters_accepted"],
                    "lp_calls": r["lp_calls"],
                    "converged": r["converged"],
                }
                for r in cont_sorted[:10]
            ],
            "seeds": cont_sorted,
        }
        all_records = phase1 + cont
        print(
            f"=== d4 continuation best={cont_sorted[0]['final_phi_certified']:.10f} "
            f"({cont_sorted[0]['label']}), wall={out['d4']['continuation']['wall_seconds']:.1f}s",
            flush=True,
        )
    else:
        cont = []
        all_records = phase1
        out["d4"]["continuation"] = None

    # --- global d4 summary ------------------------------------------------------
    all_sorted = sorted(all_records, key=lambda r: -r["final_phi_certified"])
    best = all_sorted[0]
    ref = SUPPLIED_BASELINES["d4_reference"]
    best_raw = best["eval_raw"]
    best_cert = best["eval_certified"]
    out["d4"]["best"] = {
        "label": best["label"],
        "kind": best["kind"],
        "phi_raw": best["final_phi_raw"],
        "phi_certified": best["final_phi_certified"],
        "eval_raw": best_raw,
        "eval_certified": best_cert,
        "x_raw": best["x"],
        "x_certified": best["_cert_x"],
        "history_phi": best["history_phi"],
        "iters_accepted": best["iters_accepted"],
        "lp_calls": best["lp_calls"],
        "converged": best["converged"],
        "runtime_s": best["runtime_s"],
    }
    out["d4"]["comparison"] = {
        "reference_phi": ref,
        "best_phi_certified": best["final_phi_certified"],
        "delta_vs_reference": float(best["final_phi_certified"] - ref),
        "shrinks_below_reference": bool(best["final_phi_certified"] < ref),
        "best_phi_vs_d3_best": float(best["final_phi_certified"] - d123["d3"]["best_phi_certified"]),
        "all_record_count": len(all_records),
        "n_records_above_reference": int(sum(r["final_phi_certified"] > ref for r in all_records)),
        "top10": [
            {
                "label": r["label"],
                "kind": r["kind"],
                "phi_certified": r["final_phi_certified"],
                "phi_raw": r["final_phi_raw"],
                "iters_accepted": r["iters_accepted"],
                "lp_calls": r["lp_calls"],
                "converged": r["converged"],
                "clique_max_raw": r["eval_raw"]["clique_max"],
                "fourier_res_raw": r["eval_raw"]["fourier_residual_linf"],
                "sum_res_raw": r["eval_raw"]["sum_residual"],
                "support_gt_1e-8": r["eval_raw"]["num_support_gt_1e-8"],
            }
            for r in all_sorted[:10]
        ],
        "top_solutions": [
            {
                "label": r["label"],
                "kind": r["kind"],
                "phi_certified": r["final_phi_certified"],
                "x_certified": r["_cert_x"],
            }
            for r in all_sorted[:3]
        ],
    }
    # total LP accounting
    all_lp_calls = sum(r["lp_calls"] for r in all_records)
    out["d4"]["totals"] = {
        "lp_calls": int(sum(r["lp_calls"] for r in all_records)),
        "lp_solve_seconds_sum": float(sum(r["lp_seconds"] for r in all_records)),
        "worker_runtime_seconds_sum": float(sum(r["runtime_s"] for r in all_records)),
        "n_records": len(all_records),
        "d4_wall_seconds": float(
            out["d4"]["phase1"]["wall_seconds"]
            + (out["d4"]["continuation"]["wall_seconds"] if out["d4"]["continuation"] else 0.0)
        ),
    }
    out["total_wall_seconds"] = float(time.perf_counter() - wall0)
    out["status"] = "complete"
    _write_json(args.out, out)
    print(
        f"DONE: d4 best={best['final_phi_certified']:.10f} ({best['label']}), "
        f"raw={best['final_phi_raw']:.10f}, "
        f"sumres={best_raw['sum_residual']:.2e}, "
        f"fourier={best_raw['fourier_residual_fft_linf']:.2e}, "
        f"clmax={best_raw['clique_max']:.12f}, "
        f"total_wall={out['total_wall_seconds']:.1f}s",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
