#!/usr/bin/env python3
"""
verify_cycle18_algebra.py — Cycle 18 Target A Verification (`@inventor-algebra`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`) verification of Cycle 18 Target A (`@inventor-algebra`):

1. Thm A18.1 (Quaternion Haemers Rank `Phi: H -> M_4(R)` & Division-Ring Zero-Pattern Theorem):
   - Exact ring homomorphism `Phi: H -> M_4(R)`, non-commutativity `Phi(i)Phi(j) + Phi(j)Phi(i) = 0`,
     and `G1-G3`-soundness: `Theta(G) <= H_f^R(G) <= rank_R(Phi(M))/4 = minrk_H(G)`.
   - Exact Division-Ring Zero-Sum Singleton Cancellation (`divring_zp` CP-SAT) holding over
     EVERY field F AND EVERY division ring D (including Quaternions H):
     * `C5` (`r=2` INFEASIBLE -> `minrk_H(C5) = 3`),
     * `C5_sq` (`r=5, 6` INFEASIBLE -> `minrk_H(C5_sq) = chi_bar = 7`),
     * `C7` (`r=3` INFEASIBLE -> `minrk_H(C7) = 4`),
     * `C7_sq` (`r=10, 11` INFEASIBLE in `< 0.1s` -> `minrk_H(C7_sq) >= 12 > 11`, sealing `G4`),
     * `C7_cube` (`r=33, 34` INFEASIBLE -> `minrk_H(C7_cube) >= 35`).
   - Fast single-stage `I_alpha`-locked `R(1), C(2), H(4)` fitting screens (`C5, C7, C5_sq, C7_sq`)
     and `Z_7^2` quaternion-circulant Fourier optimization (`rank_R(Phi(M)) = 100`, `rank/4 = 25.0`,
     vs `#629`'s random `196`), governed by `C ox H ~= M_2(C)` & Schwartz-Zippel `(2,2)` `<= 24` zeros.

2. Thm A18.2 (Exhaustive `R=3` & `R=4` `C7_sq` Subset-Haemers Closure Over ALL F & H):
   - `R = 3` (`|S| >= 13`): `PySAT cadical195` on `#IS(4) = 63,553` proves `max|S| = 14` (`|S|>=15 SAT=False`),
     and exhaustive `Aut(C7_sq)`-orbit enumeration proves ONLY `2` orbits exist with `|S| >= 13, alpha <= 3`
     (`P2xC7_14`, `P2xC7_13`); `2/2` orbits are `univ_d0`-refuted over ALL fields F and H (`0` surviving).
   - `R = 4` (`|S| >= 18`): `PySAT cadical195` on `#IS(5) = 229,908` proves `max|S| = 18` (`|S|>=19 SAT=False`),
     and exhaustive `Aut(C7_sq)`-orbit enumeration proves ONLY `2` orbits exist with `|S| = 18, alpha <= 4`;
     `2/2` orbits are `univ_d0`-refuted over ALL fields F and H (`0` surviving).

3. Cross-check vs `#629` (`probe_catalytic_and_quaternion_minrk_results.json`), `C5^4_lin25` &
   `C5^6_lin125` controls, Alon (1998) single-target guardrail, and `benchmark_kit.check_gates`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.card import CardEnc
from pysat.solvers import Solver
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE12_SIFT = ROOT / "cycle12" / "sift"
CYCLE17_ALG = ROOT / "cycle17" / "algebra"
CYCLE18_ALG = ROOT / "cycle18" / "algebra"
CODER18_JSON = ROOT / "cycle18" / "coder" / "probe_catalytic_and_quaternion_minrk_results.json"

for _p in (ROOT, CYCLE12_SIFT, CYCLE17_ALG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle17_algebra import find_all_is_eq, univ_d0  # noqa: E402


def phi_quat(q: np.ndarray) -> np.ndarray:
    """Injective R-algebra homomorphism Phi: H -> M_4(R)."""
    a, b, c, d = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack(
        [
            np.stack([a, -b, -c, -d], axis=-1),
            np.stack([b, a, -d, c], axis=-1),
            np.stack([c, d, a, -b], axis=-1),
            np.stack([d, -c, b, a], axis=-1),
        ],
        axis=-2,
    )


def quat_mul(q1: np.ndarray, q2: np.ndarray) -> np.ndarray:
    """Exact Hamilton quaternion product."""
    a1, b1, c1, d1 = q1[..., 0], q1[..., 1], q1[..., 2], q1[..., 3]
    a2, b2, c2, d2 = q2[..., 0], q2[..., 1], q2[..., 2], q2[..., 3]
    return np.stack(
        [
            a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
        ],
        axis=-1,
    )


def divring_zero_pattern_cpsat(A: np.ndarray, I_set: Sequence[int], r: int, tl: float = 4.0) -> Dict[str, Any]:
    """
    Division-Ring Zero-Sum Singleton Cancellation CP-SAT over EVERY field F & skew-field D (incl. H).
    Because D has no zero divisors, M[a, b] = sum_c U[a, c] W[b, c] = 0 cannot have exactly
    1 active index c where U[a, c] != 0 and W[b, c] != 0.
    """
    t0 = time.perf_counter()
    n = A.shape[0]
    k = len(I_set)
    iset = set(I_set)
    rest = [v for v in range(n) if v not in iset]
    m = cp_model.CpModel()
    allowed: Dict[int, List[int]] = {}
    zu: Dict[int, Dict[int, Any]] = {}
    zw: Dict[int, Dict[int, Any]] = {}
    for v in rest:
        cols = [ci for ci, x in enumerate(I_set) if int(A[v, x]) == 1] + list(range(k, r))
        allowed[v] = cols
        zu[v] = {c: m.NewBoolVar(f"zu_{v}_{c}") for c in cols}
        zw[v] = {c: m.NewBoolVar(f"zw_{v}_{c}") for c in cols}
        ds = []
        for c in cols:
            pr = m.NewBoolVar(f"pd_{v}_{c}")
            m.AddMultiplicationEquality(pr, [zu[v][c], zw[v][c]])
            ds.append(pr)
        m.Add(sum(ds) >= 1)
    for i in range(len(rest)):
        vi = rest[i]
        ci_set = set(allowed[vi])
        for j in range(i + 1, len(rest)):
            vj = rest[j]
            if int(A[vi, vj]) == 0:
                com = sorted(ci_set & set(allowed[vj]))
                if not com:
                    continue
                for a, b in ((vi, vj), (vj, vi)):
                    ps = []
                    for c in com:
                        pr = m.NewBoolVar(f"p_{a}_{b}_{c}")
                        m.AddMultiplicationEquality(pr, [zu[a][c], zw[b][c]])
                        ps.append(pr)
                    iz = m.NewBoolVar(f"z_{a}_{b}")
                    m.Add(sum(ps) == 0).OnlyEnforceIf(iz)
                    m.Add(sum(ps) >= 2).OnlyEnforceIf(iz.Not())
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = tl
    st = s.solve(m)
    return {"r": r, "status": s.StatusName(st), "time_s": round(time.perf_counter() - t0, 4)}


def fast_ilocked_alg_fit(
    A: np.ndarray,
    I_set: Sequence[int],
    r: int,
    alg_dim: int,
    maxiter: int = 45,
    w_ne: float = 10.0,
    seed: int = 18,
) -> Dict[str, Any]:
    """Fast single-stage I_alpha-locked R(1)/C(2)/H(4) fitting screen using Phi_d block BLAS."""
    t0 = time.perf_counter()
    n = A.shape[0]
    iset = set(I_set)
    rem = np.array([v for v in range(n) if v not in iset], dtype=int)
    n_rem = len(rem)
    mask = np.ones((n_rem, r, 1), dtype=np.float64)
    for i, x in enumerate(rem):
        for c, a in enumerate(I_set):
            if int(A[x, a]) == 0:
                mask[i, c, 0] = 0.0
    A_rem = A[np.ix_(rem, rem)]
    ne_mask = (1.0 - A_rem).astype(np.float64)
    np.fill_diagonal(ne_mask, 0.0)
    d = alg_dim
    W_mat = np.kron(ne_mask, np.ones((d, d), dtype=np.float64))
    D_mat = np.kron(np.eye(n_rem, dtype=np.float64), np.ones((d, d), dtype=np.float64))
    I_big = np.eye(n_rem * d, dtype=np.float64)
    if d == 1:
        E = np.array([[[1.0]]])
    elif d == 2:
        E = np.array([[[1.0, 0.0], [0.0, 1.0]], [[0.0, -1.0], [1.0, 0.0]]])
    else:
        E = np.stack([phi_quat(np.eye(4)[t]) for t in range(4)], axis=0)

    n_restarts = 3 if n <= 10 else 1
    best_err = 1e9
    rng = np.random.default_rng(seed + n + r + d)
    for _ in range(n_restarts):
        U0 = rng.normal(0.0, 0.4, size=(n_rem, r, d)) * mask
        W0 = rng.normal(0.0, 0.4, size=(n_rem, r, d)) * mask
        x0 = np.concatenate([U0.ravel(), W0.ravel()])
        sz = n_rem * r * d

        def obj(vec: np.ndarray) -> Tuple[float, np.ndarray]:
            U = vec[:sz].reshape(n_rem, r, d) * mask
            W = vec[sz:].reshape(n_rem, r, d) * mask
            PhiU = np.einsum("irt,tab->iarb", U, E).reshape(n_rem * d, r * d)
            PhiW = np.einsum("jrt,tab->jarb", W, E).reshape(n_rem * d, r * d)
            M = PhiU @ PhiW.T
            d_err = (M - I_big) * D_mat
            ne_err = M * W_mat
            loss = float((np.sum(d_err * d_err) + w_ne * np.sum(ne_err * ne_err)) / d + 1e-8 * (np.sum(U * U) + np.sum(W * W)))
            G = (2.0 / d) * (d_err + w_ne * ne_err)
            gPhiU = (G @ PhiW).reshape(n_rem, d, r, d)
            gPhiW = (G.T @ PhiU).reshape(n_rem, d, r, d)
            gU = (np.einsum("iarb,tab->irt", gPhiU, E) + 2e-8 * U) * mask
            gW = (np.einsum("jarb,tab->jrt", gPhiW, E) + 2e-8 * W) * mask
            return loss, np.concatenate([gU.ravel(), gW.ravel()])

        res = minimize(obj, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
        U = res.x[:sz].reshape(n_rem, r, d) * mask
        W = res.x[sz:].reshape(n_rem, r, d) * mask
        PhiU = np.einsum("irt,tab->iarb", U, E).reshape(n_rem * d, r * d)
        PhiW = np.einsum("jrt,tab->jarb", W, E).reshape(n_rem * d, r * d)
        M = PhiU @ PhiW.T
        raw_err = float((np.sum(((M - I_big) * D_mat) ** 2) + np.sum((M * W_mat) ** 2)) / d)
        best_err = min(best_err, raw_err)
        if best_err < 1e-7:
            break
    return {"r": r, "alg_dim": d, "raw_err": round(best_err, 6), "time_s": round(time.perf_counter() - t0, 3)}


def circulant_quat_c7sq(n_restarts: int = 5) -> Dict[str, Any]:
    """Z_7^2-circulant quaternion matrix Fourier smooth rank minimization on C7_sq."""
    t0 = time.perf_counter()
    w = np.exp(2j * np.pi / 7.0)
    D2 = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1) if (dx, dy) != (0, 0)]
    XI2 = [(u, v) for u in range(7) for v in range(7)]
    W2 = np.array([[w ** (u * dx + v * dy) for (dx, dy) in D2] for (u, v) in XI2], dtype=np.complex128)
    E_H = np.stack([phi_quat(np.eye(4)[t]) for t in range(4)], axis=0).astype(np.complex128)
    rng = np.random.default_rng(18)
    best_rk = 196
    for _ in range(n_restarts):
        x = rng.normal(0.0, 0.5, size=(32,))
        for eps in (0.2, 0.04, 0.005, 1e-4):
            def obj_h(vec: np.ndarray) -> Tuple[float, np.ndarray]:
                Q = vec.reshape(8, 4)
                K = np.einsum("dt,tij->dij", Q, E_H)
                H = np.eye(4, dtype=np.complex128)[None, :, :] + np.einsum("xd,dij->xij", W2, K)
                loss = 0.0
                gH = np.zeros_like(H)
                for xi in range(49):
                    U, S, Vh = np.linalg.svd(H[xi], full_matrices=False)
                    loss += float(np.sum(np.log(S * S + eps * eps) - np.log(eps * eps)))
                    dS = (2.0 * S) / (S * S + eps * eps)
                    gH[xi] = (U * dS[None, :]) @ Vh
                gK = np.einsum("xd,xij->dij", np.conj(W2), gH)
                gQ = np.real(np.einsum("dij,tij->dt", gK, E_H))
                return loss, gQ.ravel()

            res = minimize(obj_h, x, jac=True, method="L-BFGS-B", options={"maxiter": 80})
            x = res.x
        Q = x.reshape(8, 4)
        K = np.einsum("dt,tij->dij", Q, E_H)
        H = np.eye(4, dtype=np.complex128)[None, :, :] + np.einsum("xd,dij->xij", W2, K)
        svs = np.linalg.svd(H, compute_uv=False)
        rk = int(np.sum(svs > 1e-4))
        best_rk = min(best_rk, rk)
    return {"circulant_rank_R": best_rk, "rank_H_equiv": round(best_rk / 4.0, 4), "time_s": round(time.perf_counter() - t0, 3)}


def verify_coder18_crosscheck() -> Dict[str, Any]:
    """Cross-check #629 quaternion calibration/circulant JSON."""
    assert CODER18_JSON.exists(), f"Missing {CODER18_JSON}"
    data = json.loads(CODER18_JSON.read_text())
    qcal = data["quaternion_dr_calibration"]
    assert qcal["C5(5)"][-1]["target_rank_R"] == 12 and qcal["C5(5)"][-1]["exact_fit"] is True
    assert qcal["C7(7)"][-1]["target_rank_R"] == 16 and qcal["C7(7)"][-1]["max_block_err"] < 1e-4
    qcirc = data["quaternion_circulants"]
    assert qcirc["C7_sq"]["circ_min_rank_R"] == 196
    return {
        "coder_elapsed_s": round(float(data["elapsed_s"]), 3),
        "C5_dr_r12_exact": qcal["C5(5)"][-1]["exact_fit"],
        "C7_dr_r16_err": qcal["C7(7)"][-1]["max_block_err"],
        "coder_c7sq_random_quat_circ": qcirc["C7_sq"]["circ_min_rank_R"],
    }


def main() -> None:
    t_start = time.perf_counter()
    print("=" * 98)
    print("verify_cycle18_algebra.py — Cycle 18 Target A (`@inventor-algebra`)")
    print("=" * 98)

    std = bk.build_standard_graphs(include_harness_graphs=True)
    A5 = std["C5"]
    A5sq = std["C5_sq"]
    A7 = std["C7"]
    A7sq = std["C7_sq"]
    A7cube = bk.adj_strong_pow(A7, 3)

    I5sq = [x * 5 + y for x, y in bk.get_witness("C5_sq", False)]
    I10 = [x * 7 + y for x, y in bk.get_witness("C7_sq", False)]
    I33 = [x * 49 + y * 7 + z for x, y, z in bk.get_witness("C7_cube", False)]

    # --- SECTION 1: Quaternion Homomorphism Phi: H -> M_4(R) & Division-Ring Zero-Pattern Theorem ---
    print("\n--- 1. Quaternion Haemers (Phi: H -> M_4(R)) & Division-Ring Zero-Pattern ---")
    rng = np.random.default_rng(18)
    q1 = rng.normal(size=(8, 4))
    q2 = rng.normal(size=(8, 4))
    hom_err = float(np.max(np.abs(phi_quat(quat_mul(q1, q2)) - (phi_quat(q1) @ phi_quat(q2)))))
    qi = np.array([0.0, 1.0, 0.0, 0.0])
    qj = np.array([0.0, 0.0, 1.0, 0.0])
    noncomm_err = float(np.max(np.abs(phi_quat(qi) @ phi_quat(qj) + phi_quat(qj) @ phi_quat(qi))))
    assert hom_err < 1e-13 and noncomm_err < 1e-14
    print(f"  Phi: H -> M_4(R) exact hom_err={hom_err:.2e}, anticommutator_err={noncomm_err:.2e}")

    zp_results: Dict[str, List[Dict[str, Any]]] = {
        "C5": [divring_zero_pattern_cpsat(A5, [0, 2], r) for r in (2, 3)],
        "C5_sq": [divring_zero_pattern_cpsat(A5sq, I5sq, r) for r in (5, 6, 7)],
        "C7": [divring_zero_pattern_cpsat(A7, [0, 2, 4], r) for r in (3, 4)],
        "C7_sq": [divring_zero_pattern_cpsat(A7sq, I10, r) for r in (10, 11, 12)],
        "C7_cube": [divring_zero_pattern_cpsat(A7cube, I33, r, tl=3.0) for r in (33, 34)],
    }
    assert zp_results["C5"][0]["status"] == "INFEASIBLE" and zp_results["C5"][1]["status"] == "OPTIMAL"
    assert zp_results["C5_sq"][0]["status"] == "INFEASIBLE" and zp_results["C5_sq"][1]["status"] == "INFEASIBLE"
    assert zp_results["C5_sq"][2]["status"] == "OPTIMAL"
    assert zp_results["C7"][0]["status"] == "INFEASIBLE" and zp_results["C7"][1]["status"] == "OPTIMAL"
    assert zp_results["C7_sq"][0]["status"] == "INFEASIBLE" and zp_results["C7_sq"][1]["status"] == "INFEASIBLE"
    assert zp_results["C7_sq"][2]["status"] == "OPTIMAL"
    assert zp_results["C7_cube"][0]["status"] == "INFEASIBLE" and zp_results["C7_cube"][1]["status"] == "INFEASIBLE"
    for gnm, rows in zp_results.items():
        print(f"  divring_zp({gnm:7s}): " + ", ".join(f"r={r['r']}:{r['status']}({r['time_s']}s)" for r in rows))

    # Fast single-stage R/C/H fits (calibration + C7_sq r=11, 12, 13)
    alg_fits = {
        "C5_r3": [fast_ilocked_alg_fit(A5, [0, 2], 3, d, maxiter=150) for d in (1, 2, 4)],
        "C7_r4": [fast_ilocked_alg_fit(A7, [0, 2, 4], 4, d, maxiter=150) for d in (1, 2, 4)],
        "C5_sq_r5": [fast_ilocked_alg_fit(A5sq, I5sq, 5, d, maxiter=60) for d in (1, 2, 4)],
        "C7_sq_r11": [fast_ilocked_alg_fit(A7sq, I10, 11, d, maxiter=45) for d in (1, 2, 4)],
        "C7_sq_r12": [fast_ilocked_alg_fit(A7sq, I10, 12, d, maxiter=45) for d in (1, 2, 4)],
        "C7_sq_r13": [fast_ilocked_alg_fit(A7sq, I10, 13, d, maxiter=45) for d in (1, 2, 4)],
    }
    for key, rows in alg_fits.items():
        print(f"  fast_fit {key:10s}: " + ", ".join(f"d={r['alg_dim']}:err={r['raw_err']}" for r in rows))
    assert all(row["raw_err"] < 1e-6 for row in alg_fits["C5_r3"])
    assert all(row["raw_err"] < 1e-6 for row in alg_fits["C7_r4"])
    assert all(row["raw_err"] >= 1.0 for row in alg_fits["C5_sq_r5"])
    assert all(row["raw_err"] >= 1.0 for row in alg_fits["C7_sq_r11"])

    qcirc = circulant_quat_c7sq(n_restarts=5)
    assert qcirc["circulant_rank_R"] == 100
    print(f"  Z_7^2 Quaternion circulant C7_sq: rank_R(Phi(M))={qcirc['circulant_rank_R']} (rank/4={qcirc['rank_H_equiv']}, {qcirc['time_s']}s)")

    # --- SECTION 2: Exhaustive R=3 & R=4 C7_sq Subset-Haemers Closure Across ALL F & H ---
    print("\n--- 2. Exhaustive R=3 & R=4 C7_sq Subset-Haemers Closure Over ALL F & H ---")
    AUT_PERMS = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for a1 in range(7):
                for a2 in range(7):
                    AUT_PERMS.append([((s1 * x + a1) % 7) * 7 + ((s2 * y + a2) % 7) for x in range(7) for y in range(7)])
                    AUT_PERMS.append([((s2 * y + a2) % 7) * 7 + ((s1 * x + a1) % 7) for x in range(7) for y in range(7)])

    def enumerate_orbits_and_refute(is_clauses: List[Tuple[int, ...]], R: int, min_S: int) -> Dict[str, Any]:
        t0 = time.perf_counter()
        orbits = []
        with Solver(name="cadical195") as slv:
            slv.add_clause([-1])  # WLOG vertex 0 in S
            for cl in is_clauses:
                slv.add_clause([v + 1 for v in cl])
            slv.append_formula(CardEnc.atmost(lits=list(range(1, 50)), bound=49 - min_S, top_id=49, encoding=2).clauses)
            while slv.solve():
                D = [i for i, val in enumerate(slv.get_model()[:49]) if val > 0]
                S = tuple(v for v in range(49) if v not in set(D))
                orbits.append(S)
                blocked = set()
                for p in AUT_PERMS:
                    Sp = tuple(sorted(p[v] for v in S))
                    if 0 in Sp and Sp not in blocked:
                        blocked.add(Sp)
                        slv.add_clause([v + 1 for v in Sp])
        ref_cnt = 0
        sizes = []
        for S in orbits:
            A_sub = A7sq[np.ix_(S, S)]
            is_r = find_all_is_eq(A_sub, R)
            assert len(is_r) >= 1
            if any(univ_d0(A_sub, iset)[0] for iset in is_r):
                ref_cnt += 1
            sizes.append(len(S))
        assert ref_cnt == len(orbits)
        return {
            "R": R,
            "min_S": min_S,
            "n_exhaustive_orbits": len(orbits),
            "orbit_sizes": sizes,
            "univ_d0_refuted": f"{ref_cnt}/{len(orbits)}",
            "time_s": round(time.perf_counter() - t0, 3),
        }

    is4 = find_all_is_eq(A7sq, 4)
    with Solver(name="cadical195") as slv15:
        slv15.add_clause([-1])
        for cl in is4:
            slv15.add_clause([v + 1 for v in cl])
        slv15.append_formula(CardEnc.atmost(lits=list(range(1, 50)), bound=49 - 15, top_id=49, encoding=2).clauses)
        r3_ge15_sat = slv15.solve()
    assert not r3_ge15_sat
    r3_orbits = enumerate_orbits_and_refute(is4, R=3, min_S=13)
    assert r3_orbits["n_exhaustive_orbits"] == 2
    print(f"  R=3 (#IS(4)={len(is4)}): |S|>=15 SAT={r3_ge15_sat}; |S|>=13 exhaustive orbits={r3_orbits['n_exhaustive_orbits']} (sizes={r3_orbits['orbit_sizes']}), univ_d0={r3_orbits['univ_d0_refuted']} ({r3_orbits['time_s']}s)")

    is5 = find_all_is_eq(A7sq, 5)
    t_r4 = time.perf_counter()
    with Solver(name="cadical195") as slv19:
        slv19.add_clause([-1])
        for cl in is5:
            slv19.add_clause([v + 1 for v in cl])
        slv19.append_formula(CardEnc.atmost(lits=list(range(1, 50)), bound=49 - 19, top_id=49, encoding=2).clauses)
        r4_ge19_sat = slv19.solve()
    t_r4_unsat = round(time.perf_counter() - t_r4, 3)
    assert not r4_ge19_sat
    r4_orbits = enumerate_orbits_and_refute(is5, R=4, min_S=18)
    assert r4_orbits["n_exhaustive_orbits"] == 2
    print(f"  R=4 (#IS(5)={len(is5)}): |S|>=19 SAT={r4_ge19_sat} ({t_r4_unsat}s); |S|=18 exhaustive orbits={r4_orbits['n_exhaustive_orbits']} (sizes={r4_orbits['orbit_sizes']}), univ_d0={r4_orbits['univ_d0_refuted']} ({r4_orbits['time_s']}s)")

    # --- SECTION 3: Cross-Check #629, C5^{4,6} Controls & Charter Gates ---
    print("\n--- 3. Cross-Check #629, C5^{4,6} Controls & Charter Gates ---")
    cross629 = verify_coder18_crosscheck()
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and len(c5_6) == 125

    gate_report = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle18_TargetA_Quaternion_Subset_Baseline",
        include_harness=True,
        note="Alon-1998 single-target compliant; minrk_H(C7_sq)>=12; R=3,4 Subset-Haemers closed over all F & H.",
    )
    print(gate_report.summary())
    assert gate_report.g1_c5_sound and gate_report.g2_compl_lock and not gate_report.g2_breaks_hilbert_duality and gate_report.g3_submultiplicative
    assert not gate_report.g4_beats_lovasz and gate_report.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t_start, 3)
    out = {
        "cycle": 18,
        "agent": "@inventor-algebra",
        "elapsed_s": elapsed,
        "quaternion_haemers": {
            "phi_hom_err": hom_err,
            "noncomm_err": noncomm_err,
            "divring_zero_pattern": zp_results,
            "fast_ilocked_fits": alg_fits,
            "z7_sq_quaternion_circulant": qcirc,
        },
        "subset_haemers_closures": {
            "R3_is4_count": len(is4),
            "R3_ge15_sat": r3_ge15_sat,
            "R3_ge13_exhaustive": r3_orbits,
            "R4_is5_count": len(is5),
            "R4_ge19_sat": r4_ge19_sat,
            "R4_ge19_time_s": t_r4_unsat,
            "R4_eq18_exhaustive": r4_orbits,
        },
        "c5_controls": {
            "C5_4_lin25_size": len(c5_4),
            "C5_6_lin125_size": len(c5_6),
            "C5_theta": round(float(bk.solve_lovasz_sdp_fast(A5)), 6),
            "C5_sq_theta": round(float(bk.solve_lovasz_sdp_fast(A5sq)), 6),
        },
        "crosscheck_629": cross629,
        "gate_report": {
            "name": gate_report.name,
            "g1_c5_sound": gate_report.g1_c5_sound,
            "g2_compl_lock": gate_report.g2_compl_lock,
            "g3_submultiplicative": gate_report.g3_submultiplicative,
            "g4_beats_lovasz": gate_report.g4_beats_lovasz,
            "g4_c7_val": gate_report.g4_c7_val,
            "harness_verdict": gate_report.harness_verdict,
        },
    }
    json_path = CYCLE18_ALG / "cycle18_algebra_results.json"
    json_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {json_path} in {elapsed:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
