#!/usr/bin/env python3
"""Probe of the clique-defect Gap Lemma for alpha*(C_n^2).

Campaign: research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close
Task: task-14 (proof-reconstructor / gap)

Baseline reduction (from the previous campaign's notes/proof_reconstruction.md):
For a finite-dimensional protocol in ensemble form
    rho_i^u >= 0,  sum_u rho_i^u = H (Tr H = 1),
    rho_i^u rho_j^v = 0  for i != j and u ~= v,
on C_n^2 with 2x2 cliques Q, put
    A_i(Q) = sum_{u in Q} rho_i^u,
    V_Q    = sum_i A_i(Q),
    R_Q    = H - V_Q,
    d(Q)   = Tr R_Q = 1 - Tr V_Q.
Then d(Q) >= 0 and sum_Q d(Q) = n^2 - 4m.  The claimed theorem is exactly
the Gap Lemma  sum_Q d(Q) >= 9  for odd n >= 7.

This script performs only CPU-side numerical examinations of:
  (A) the arithmetic / theta-floor / Hales picture,
  (B) uniform-H local operator facts,
  (C) nonuniform-H local clique configurations in d = 2,3,4, including the
      explicit indefinite remainder example,
  (D) candidate local functionals (Tr R_+, Tr R_-, ||R||_1, d, Powers-Stormer
      root distance psi = ||H^{1/2}-V_Q^{1/2}||_2^2, and simple overlaps).

Important scope statement: a local clique configuration satisfies the protocol
constraints restricted to a single 2x2 clique (0 <= A_i <= H, A_i A_j = 0).
It need NOT extend to a global protocol on C_n^2.  Therefore a local
counterexample to a candidate inequality is a valid failure witness for that
local inequality, while a local pass is only supporting evidence, never a
proof of the global Gap Lemma.

Run (CPU-only):
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/gap_probe.py
"""

from __future__ import annotations

import json
import math
import platform
import sys
from pathlib import Path

import numpy as np


SEED = 20261220
TOL = 1e-8
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "gap_probe.json"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def crand(rng: np.random.Generator, shape: tuple[int, ...]) -> np.ndarray:
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / math.sqrt(2.0)


def herm(A: np.ndarray) -> np.ndarray:
    return (A + A.conj().T) / 2.0


def psd_sqrt(A: np.ndarray) -> np.ndarray:
    w, V = np.linalg.eigh(herm(A))
    w = np.clip(w.real, 0.0, None)
    return (V * np.sqrt(w)[None, :]) @ V.conj().T


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return [clean(v) for v in x.tolist()]
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        v = float(x)
        if math.isnan(v) or math.isinf(v):
            return str(v)
        return float(f"{v:.15g}")
    if isinstance(x, (np.integer, int)):
        return int(x)
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    return x


def mat_to_json(A: np.ndarray) -> dict:
    return {
        "real": clean(np.real(A)),
        "imag": clean(np.imag(A)),
    }


def rand_unitary(rng: np.random.Generator, d: int) -> np.ndarray:
    Z = crand(rng, (d, d))
    Q, R = np.linalg.qr(Z)
    diag = np.diag(R)
    ph = np.ones(d, dtype=complex)
    nz = np.abs(diag) > 0
    ph[nz] = diag[nz] / np.abs(diag[nz])
    return Q * ph.conj()[None, :]


def clip_contraction(rng: np.random.Generator, d: int) -> np.ndarray:
    U = rand_unitary(rng, d)
    ev = rng.random(d)
    return (U * ev[None, :]) @ U.conj().T


# ---------------------------------------------------------------------------
# A. arithmetic, theta floor, Hales defect
# ---------------------------------------------------------------------------


def theta_cycle(n: int) -> float:
    c = math.cos(math.pi / n)
    return n * c / (1.0 + c)


def arithmetic_audit() -> dict:
    rows = {}
    checks = []

    for n in [5, 7, 9, 11, 13]:
        theta = theta_cycle(n)
        theta2 = theta * theta
        floor_theta2 = int(math.floor(theta2 + 1e-12))
        floor_claim = (n * n - 5) // 4
        claimed = (n * n - 9) // 4
        hales = (n * (n - 1)) // 4
        D_floor = n * n - 4 * floor_theta2
        D_hales = n * n - 4 * hales
        rows[str(n)] = {
            "theta_Cn": theta,
            "theta_Cn_sq": theta2,
            "floor_theta_sq": floor_theta2,
            "floor_formula_(n^2-5)/4": floor_claim,
            "claimed_bound_(n^2-9)/4": claimed,
            "theta_floor_is_claimed_plus_1": floor_theta2 == claimed + 1,
            "Hales_alpha_Cn_sq": hales,
            "D_theta_floor=n^2-4floor(theta^2)": D_floor,
            "D_Hales=n^2-4alpha": D_hales,
            "theta_floor_identity_holds": floor_theta2 == floor_claim,
            "D_floor_equals_5": D_floor == 5,
            "claimed_bound_attains_floor_minus_1": floor_theta2 - 1 == claimed,
        }
        checks.append(
            floor_theta2 == floor_claim
            and floor_theta2 == claimed + 1
            and D_floor == 5
            and (D_hales == 5 if n == 5 else D_hales >= 9)
        )

    return {
        "description": (
            "theta(C_n)=n*cos(pi/n)/(1+cos(pi/n)).  For odd n>=5, "
            "floor(theta(C_n)^2)=(n^2-5)/4, so the standard theta bound gives "
            "D:=sum_Q d(Q)=n^2-4m >= n^2-4 floor(theta^2) = 5.  The claimed "
            "bound is D>=9, i.e. exactly one below the theta floor; D=5 is "
            "attained by the Hales independent set at n=5 and is ruled out for "
            "n>=7 by the claim."
        ),
        "rows": rows,
        "all_identities_hold": bool(all(checks)),
    }


HALES_SETS = {
    5: [(0, 2), (1, 0), (2, 3), (3, 1), (4, 4)],
    7: [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)],
    9: [
        (0, 0), (0, 4), (1, 2), (1, 6), (2, 4), (2, 8), (3, 1), (3, 6),
        (4, 3), (4, 8), (5, 1), (5, 5), (6, 3), (6, 7), (7, 0), (7, 5),
        (8, 2), (8, 7),
    ],
    11: [
        (0, 4), (0, 9), (1, 0), (1, 6), (2, 2), (2, 4), (2, 9), (3, 0),
        (3, 6), (4, 2), (4, 4), (4, 8), (5, 6), (5, 10), (6, 1), (6, 3),
        (6, 8), (7, 5), (7, 10), (8, 1), (8, 3), (8, 7), (9, 5), (9, 9),
        (10, 0), (10, 2), (10, 7),
    ],
}


def confusable(n: int, u: tuple[int, int], v: tuple[int, int]) -> bool:
    return (
        min((u[0] - v[0]) % n, (v[0] - u[0]) % n) <= 1
        and min((u[1] - v[1]) % n, (v[1] - u[1]) % n) <= 1
    )


def squares(n: int):
    for a in range(n):
        for b in range(n):
            yield [(a, b), ((a + 1) % n, b), (a, (b + 1) % n), ((a + 1) % n, (b + 1) % n)]


def hales_defect_audit() -> dict:
    out = {}
    for n, S in HALES_SETS.items():
        indep = True
        for i in range(len(S)):
            for j in range(i):
                if confusable(n, S[i], S[j]):
                    indep = False
        occupied = 0
        empty = 0
        for Q in squares(n):
            cnt = sum(1 for v in S if v in Q)
            if cnt == 0:
                empty += 1
            else:
                occupied += 1
        # For the classical protocol H=|0><0|, rho_i^{x_i}=H and V_Q=H
        # exactly on occupied squares, so d(Q)=0/1.
        D = empty
        out[str(n)] = {
            "independent_set_size": len(S),
            "is_independent": indep,
            "Hales_alpha": (n * (n - 1)) // 4,
            "size_equals_Hales": len(S) == (n * (n - 1)) // 4,
            "occupied_squares": occupied,
            "empty_squares": empty,
            "sum_Q_d(Q)_for_classical_protocol": D,
            "n^2-4m": n * n - 4 * len(S),
            "matches": D == n * n - 4 * len(S),
        }
    return {
        "description": (
            "Explicit Hales independent sets (verified independent on the "
            "toroidal king graph).  With H=|0><0|, the message-i ensemble puts "
            "rho_i^{x_i}=H on the chosen independent vertices, so V_Q=H on "
            "squares containing a chosen vertex (d=0) and V_Q=0 on empty "
            "squares (d=1).  Thus D is the number of empty squares: 5 at n=5, "
            "9 at n=7,9, 13 at n=11.  The claimed constant 9 coincides with "
            "the Hales defect exactly at n=7,9; n=5 has defect 5<9 and is "
            "therefore excluded from the theorem."
        ),
        "rows": out,
    }


# ---------------------------------------------------------------------------
# B. uniform H: local checks and the scalar/fractional relaxation
# ---------------------------------------------------------------------------


def maximally_entangled_dictionary_check(rng: np.random.Generator) -> dict:
    """Verify the correct maximally-entangled dictionary identities.

    For |Phi> = d^{-1/2} sum_k |k>|k> and any operator X on A,
        Tr_A[(X (x) I)|Phi><Phi|(X^dag (x) I)] = X^dag X / d.
    Thus a direct effect E gives E^2/d, while the square-root instrument
    F=sqrt(E) gives E/d.  An ensemble rho_i^u (sum=H=I/d) is realized by the
    POVM effects E_i^u=d rho_i^u and the square-root instrument F_i^u=sqrt(E_i^u).
    The earlier check compared the direct effect E with E^T/d and failed.
    """
    d = 4
    Phi = np.zeros((d, d), complex)
    for k in range(d):
        Phi[k, k] = 1.0 / math.sqrt(d)
    psi = Phi.reshape(-1)
    E = clip_contraction(rng, d)  # Hermitian PSD contraction
    F = psd_sqrt(E)

    def reduced(X):
        vec = np.kron(X, np.eye(d)) @ psi
        M = vec.reshape(d, d)
        return np.einsum("ab,ac->bc", M.conj(), M)  # X^dag X / d

    rho_direct = reduced(E)
    rho_sqrt = reduced(F)
    err_direct = float(np.linalg.norm(rho_direct - (E @ E) / d))
    err_sqrt = float(np.linalg.norm(rho_sqrt - E / d))
    return {
        "dimension": d,
        "identity_direct": "Tr_A[(E (x) I)|Phi><Phi|(E (x) I)] = E^2/d",
        "identity_square_root": "Tr_A[(sqrt(E) (x) I)|Phi><Phi|(sqrt(E) (x) I)] = E/d",
        "residual_direct": err_direct,
        "residual_square_root": err_sqrt,
        "residual": max(err_direct, err_sqrt),
        "passed": bool(err_direct < 1e-10 and err_sqrt < 1e-10),
        "note": "Corrected from the earlier wrong comparison (direct E versus E^T/d).",
    }


def uniform_h_local_audit(rng: np.random.Generator, samples: int = 4000) -> dict:
    """H=I/d, A_i=d rho_i^u are orthogonal contractions on disjoint blocks.

    Under H=I/d, A_i A_j=0 implies sum_i A_i <= I and R=I/d-sum_i A_i >=0.
    We sample pairwise orthogonal contractions by orthogonal block projections
    P_i and 0<=C_i<=I on each block, E_i=P_i C_i P_i, A_i=E_i/d.
    """
    stats = {
        "samples": 0,
        "min_d": 1e9,
        "max_d": 0.0,
        "max_p": 0.0,
        "max_abs_d_minus_psi": 0.0,
        "min_gap_d_minus_psi": 1e9,
        "neg_R_count": 0,
        "psi_gt_d_count": 0,
        "p_gt_1_count": 0,
        "viol_d_negative": 0,
    }
    stats["min_d"] = 1e9
    for _ in range(samples):
        d = int(rng.integers(2, 6))
        Q = rand_unitary(rng, d)
        perm = rng.permutation(d)
        nblocks = int(rng.integers(1, d + 1))
        cuts = sorted(rng.choice(range(1, d), size=nblocks - 1, replace=False)) if nblocks > 1 else []
        groups = np.split(perm, cuts)
        B = np.zeros((d, d), complex)
        for g in groups:
            V = Q[:, g]
            C = clip_contraction(rng, len(g))
            E_i = V @ C @ V.conj().T
            B += E_i / d
        H = np.eye(d, dtype=complex) / d
        R = H - B
        ev = np.linalg.eigvalsh(herm(R))
        if ev.min() < -1e-9:
            stats["neg_R_count"] += 1
        dt = float(np.trace(R).real)
        psi = float(np.linalg.norm(psd_sqrt(H) - psd_sqrt(B), "fro") ** 2)
        w = np.linalg.eigvalsh(herm(R))
        p = float(np.sum(np.clip(w, 0, None)))
        stats["samples"] += 1
        stats["min_d"] = min(stats["min_d"], dt)
        stats["max_d"] = max(stats["max_d"], dt)
        stats["max_p"] = max(stats["max_p"], p)
        stats["max_abs_d_minus_psi"] = max(stats["max_abs_d_minus_psi"], abs(dt - psi))
        stats["min_gap_d_minus_psi"] = min(stats["min_gap_d_minus_psi"], dt - psi)
        if dt < -TOL:
            stats["viol_d_negative"] += 1
        if psi > dt + 1e-7:
            stats["psi_gt_d_count"] += 1
        if p > 1.0 + 1e-7:
            stats["p_gt_1_count"] += 1
    stats["note"] = (
        "In the uniform case R>=0 and psi<=d; for measurements projective on "
        "the d-dimensional support, E_i are projections and psi=d exactly. "
        "All sampled blocks are legitimate single-clique configurations; they "
        "need not extend to a global protocol."
    )
    return stats


def uniform_fractional_relaxation() -> dict:
    """Scalar relaxation: p_i are probability distributions on V with
    t_Q=sum_i p_i(Q) <= 1 for every 2x2 square Q.  Uniform p_i reaches the
    fractional clique-cover value n^2/4 with t_Q=1.
    """
    out = {}
    for n in [5, 7, 9]:
        uniform_p_i_Q = 4.0 / (n * n)
        # m messages all with p_i(u)=1/n^2 => p_i(Q)=4/n^2
        max_fractional_m = n * n / 4.0
        # an integer m with t_Q<=1 requires m*4/n^2<=1.
        max_integer_m_scalar = n * n // 4
        D_uniform_fractional = n * n - 4 * max_integer_m_scalar
        out[str(n)] = {
            "uniform_p_i_on_vertices": f"1/{n*n}",
            "p_i(Q)_for_2x2_square": uniform_p_i_Q,
            "max_fractional_m": max_fractional_m,
            "max_integer_m_allowed_by_scalar_relaxation": max_integer_m_scalar,
            "D_for_that_integer_m": D_uniform_fractional,
            "D_required_by_Gap_if_n>=7": 9,
        }
    return {
        "description": (
            "The scalar trace constraints alone (0<=p_i, sum_u p_i(u)=1, "
            "sum_i p_i(Q)<=1 for every Q, equivalently d(Q)>=0 with only the "
            "linear/fractional data) allow m up to n^2/4.  At n=7 they allow "
            "m=12 with D=1<9.  Hence the Gap Lemma is genuinely an "
            "operator/noncommutativity statement; scalar clique constraints "
            "cannot prove it."
        ),
        "rows": out,
    }


# ---------------------------------------------------------------------------
# C. nonuniform H: explicit example and random local clique probe
# ---------------------------------------------------------------------------


def functionals(H: np.ndarray, As: list[np.ndarray]) -> dict:
    B = sum(As) if As else np.zeros_like(H)
    R = herm(H - B)
    evR = np.linalg.eigvalsh(R)
    p = float(np.sum(evR[evR > 0]))
    neg = float(np.sum(-evR[evR < 0]))
    d = float(np.trace(R).real)
    psi = float(np.linalg.norm(psd_sqrt(H) - psd_sqrt(B), "fro") ** 2)
    Fps = float(np.trace(psd_sqrt(H) @ psd_sqrt(B)).real)
    t = float(np.trace(B).real)
    return {
        "d=TrR": d,
        "TrR_plus": p,
        "TrR_minus": neg,
        "trace_norm_R": p + neg,
        "psi=PS_root_distance_sq": psi,
        "F_PS=Tr(sqrtH sqrtB)": Fps,
        "TrB": t,
        "h=1-TrR_plus": 1.0 - p,
        "d_minus_psi": d - psi,
        "trace_norm_over_d": (p + neg) / d if d > 1e-13 else None,
        "overlap_Tr(HB)": float(np.trace(H @ B).real),
        "overlap_Tr(B^2)": float(np.trace(B @ B).real),
    }


def explicit_indefinite_example() -> dict:
    H = np.array([[0.5, 0.3], [0.3, 0.5]], dtype=complex)
    A1 = (8.0 / 25.0) * np.array([[1, 0], [0, 0]], dtype=complex)
    A2 = (8.0 / 25.0) * np.array([[0, 0], [0, 1]], dtype=complex)
    As = [A1, A2]
    checks = {
        "H_PSD": bool(np.linalg.eigvalsh(H).min() >= -1e-12),
        "A1_PSD": bool(np.linalg.eigvalsh(A1).min() >= -1e-12),
        "A2_PSD": bool(np.linalg.eigvalsh(A2).min() >= -1e-12),
        "H_minus_A1_PSD": bool(np.linalg.eigvalsh(H - A1).min() >= -1e-12),
        "H_minus_A2_PSD": bool(np.linalg.eigvalsh(H - A2).min() >= -1e-12),
        "A1A2_zero": float(np.linalg.norm(A1 @ A2)) < 1e-12,
        "eig_H_minus_A1": clean(np.linalg.eigvalsh(H - A1)),
        "eig_H_minus_A2": clean(np.linalg.eigvalsh(H - A2)),
    }
    R = H - A1 - A2
    return {
        "H": mat_to_json(H),
        "A1": mat_to_json(A1),
        "A2": mat_to_json(A2),
        "checks": checks,
        "eig_R": clean(np.linalg.eigvalsh(R)),
        "R": mat_to_json(R),
        "functionals": functionals(H, As),
        "comment": (
            "0<=A_i<=H and A1A2=0, but H-A1-A2 has eigenvalues 12/25 and "
            "-3/25.  Thus the clique remainder is genuinely indefinite for "
            "nonuniform H even though TrR=9/25>0."
        ),
    }


def sample_rank1(rng: np.random.Generator, d: int) -> tuple[np.ndarray, list[np.ndarray]]:
    X = crand(rng, (d, d))
    H = X @ X.conj().T
    H /= np.trace(H).real
    Q = rand_unitary(rng, d)
    Hi = np.linalg.inv(H)
    ks = int(rng.integers(1, d + 1))
    As = []
    for i in range(ks):
        u = Q[:, i]
        cmax = 1.0 / float(np.real(u.conj() @ Hi @ u))
        c = cmax if rng.random() < 0.75 else rng.random() * cmax
        As.append(c * np.outer(u, u.conj()))
    return H, As


def sample_block_schur(rng: np.random.Generator, d: int) -> tuple[np.ndarray, list[np.ndarray]]:
    """General pairwise-orthogonal sub-H effects: A_i lives in block P_i and
    is bounded by the Schur complement S_i of H with respect to P_i.
    """
    X = crand(rng, (d, d))
    H = X @ X.conj().T
    H /= np.trace(H).real
    Q = rand_unitary(rng, d)
    perm = rng.permutation(d)
    nblocks = int(rng.integers(1, d + 1))
    cuts = sorted(rng.choice(range(1, d), size=nblocks - 1, replace=False)) if nblocks > 1 else []
    groups = np.split(perm, cuts)
    As = []
    for g0 in groups:
        g = list(map(int, g0))
        gc = [j for j in range(d) if j not in g]
        V = Q[:, g]
        Vp = Q[:, gc] if gc else np.zeros((d, 0), complex)
        Hpp = V.conj().T @ H @ V
        if gc:
            Hcc = Vp.conj().T @ H @ Vp
            Hcp = Vp.conj().T @ H @ V
            Hpc = V.conj().T @ H @ Vp
            S = Hpp - Hpc @ np.linalg.pinv(Hcc, rcond=1e-12) @ Hcp
        else:
            S = Hpp
        S = herm(S)
        sqS = psd_sqrt(S)
        E = clip_contraction(rng, len(g))
        A = V @ sqS @ E @ sqS @ V.conj().T
        As.append(herm(A))
    return H, As


def validate_local(H: np.ndarray, As: list[np.ndarray]) -> dict:
    eigH = np.linalg.eigvalsh(H)
    min_H = float(eigH.min())
    max_sub = 0.0
    orth = 0.0
    sub_ok = True
    for A in As:
        w = np.linalg.eigvalsh(herm(H - A)).min()
        max_sub = max(max_sub, -float(w))
        if w < -1e-6:
            sub_ok = False
    for i in range(len(As)):
        for j in range(i):
            orth = max(orth, float(np.linalg.norm(As[i] @ As[j])))
    return {
        "H_min_eig": min_H,
        "max_negative_H_minus_A_eig": max_sub,
        "sub_H_ok": sub_ok,
        "max_AiAj_norm": orth,
    }


def nonuniform_probe(rng: np.random.Generator, samples_per_d: int = 2500) -> dict:
    """Random local-clique probe for d=2,3,4 in two families."""
    rows = {}
    all_stats = {}
    for family_name, sampler in [("rank1", sample_rank1), ("block_schur", sample_block_schur)]:
        fam = {}
        for d in [2, 3, 4]:
            S = {
                "samples": 0,
                "invalid_sub_H": 0,
                "invalid_orth": 0,
                "invalid_d_negative": 0,
                "psi_gt_d": 0,
                "psi_gt_trace_norm": 0,
                "trace_norm_gt_2d": 0,
                "p_gt_1": 0,
                "max_psi_minus_d": -1e9,
                "min_d": 1e9,
                "max_d": 0.0,
                "max_p": 0.0,
                "min_p_over_neg": 1e9,
                "max_trace_norm_over_d": 0.0,
                "max_psi_over_d": 0.0,
                "max_d_minus_psi": 0.0,
                "min_d_minus_psi": 1e9,
                "min_h": 1e9,
                "max_h": 0.0,
                "mean_overlap_TrHB": 0.0,
                "max_abs_overlap_TrHB": 0.0,
                "worst_norm_ratio_sample": None,
                "worst_psi_ratio_sample": None,
                "worst_d_minus_psi_sample": None,
            }
            sum_ov = 0.0
            for _ in range(samples_per_d):
                H, As = sampler(rng, d)
                val = validate_local(H, As)
                if not val["sub_H_ok"]:
                    S["invalid_sub_H"] += 1
                if val["max_AiAj_norm"] > 1e-6:
                    S["invalid_orth"] += 1
                f = functionals(H, As)
                dval = f["d=TrR"]
                p = f["TrR_plus"]
                neg = f["TrR_minus"]
                tn = f["trace_norm_R"]
                psi = f["psi=PS_root_distance_sq"]
                S["samples"] += 1
                S["min_d"] = min(S["min_d"], dval)
                S["max_d"] = max(S["max_d"], dval)
                S["max_p"] = max(S["max_p"], p)
                S["max_psi_minus_d"] = max(S["max_psi_minus_d"], psi - dval)
                S["max_d_minus_psi"] = max(S["max_d_minus_psi"], dval - psi)
                S["min_d_minus_psi"] = min(S["min_d_minus_psi"], dval - psi)
                S["min_h"] = min(S["min_h"], f["h=1-TrR_plus"])
                S["max_h"] = max(S["max_h"], f["h=1-TrR_plus"])
                sum_ov += f["overlap_Tr(HB)"]
                S["max_abs_overlap_TrHB"] = max(S["max_abs_overlap_TrHB"], abs(f["overlap_Tr(HB)"]))
                if dval < -TOL:
                    S["invalid_d_negative"] += 1
                if psi > dval + 1e-7:
                    S["psi_gt_d"] += 1
                if psi > tn + 1e-7:
                    S["psi_gt_trace_norm"] += 1
                if tn > 2 * dval + 1e-7:
                    S["trace_norm_gt_2d"] += 1
                if p > 1.0 + 1e-7:
                    S["p_gt_1"] += 1
                if neg > 1e-10:
                    S["min_p_over_neg"] = min(S["min_p_over_neg"], p / neg)
                ratio = tn / dval if dval > 1e-12 else None
                if ratio is not None:
                    if ratio > S["max_trace_norm_over_d"]:
                        S["max_trace_norm_over_d"] = ratio
                        S["worst_norm_ratio_sample"] = {
                            "d": dval,
                            "p": p,
                            "neg": neg,
                            "trace_norm": tn,
                            "ratio": ratio,
                            "H": mat_to_json(H),
                            "As": [mat_to_json(A) for A in As],
                        }
                psi_ratio = psi / dval if dval > 1e-12 else None
                if psi_ratio is not None and psi_ratio > S["max_psi_over_d"]:
                    S["max_psi_over_d"] = psi_ratio
                if dval - psi > S["max_d_minus_psi"] - 1e-15:
                    pass
                if dval - psi > S.get("_best_gap", -1):
                    S["_best_gap"] = dval - psi
                    S["worst_d_minus_psi_sample"] = {
                        "d": dval,
                        "psi": psi,
                        "gap": dval - psi,
                        "H": mat_to_json(H),
                        "As": [mat_to_json(A) for A in As],
                    }
            S["mean_overlap_TrHB"] = sum_ov / max(1, S["samples"])
            S.pop("_best_gap", None)
            fam[str(d)] = S
        all_stats[family_name] = fam
    return {
        "description": (
            "Random local-clique configurations for d=2,3,4.  Family 'rank1': "
            "H random Wishart normalized, A_i=c_i u_i u_i^* on an orthonormal "
            "frame with 0<=c_i<=1/(u_i^T H^{-1} u_i) (so A_i<=H), pairwise "
            "orthogonal.  Family 'block_schur': orthogonal block projections "
            "P_i and A_i=P_i S_i^{1/2} E_i S_i^{1/2} P_i with S_i the Schur "
            "complement of H and 0<=E_i<=I, giving general pairwise-orthogonal "
            "A_i<=H."
        ),
        "rows": all_stats,
    }


# ---------------------------------------------------------------------------
# D. weakest-inequality ledger
# ---------------------------------------------------------------------------


def weakest_inequality_ledger(arithmetic: dict, hales: dict, uniform_local: dict,
                              nonuniform: dict, explicit: dict) -> dict:
    return {
        "proved_local_lemmas": [
            {
                "id": "L0",
                "statement": "d(Q)=Tr(H-V_Q)>=0 for any 2x2 clique Q and any finite-dimensional protocol.",
                "proof": (
                    "A_i(Q)>=0, A_i(Q)<=H, A_i(Q)A_j(Q)=0 (i!=j). Let P_i be the "
                    "orthogonal projection onto ran A_i(Q); the P_i are pairwise "
                    "orthogonal and A_i=P_i A_i P_i <= P_i H P_i. Therefore "
                    "sum_i Tr A_i <= sum_i Tr(P_i H P_i) = Tr((sum_i P_i)H) <= Tr H =1."
                ),
                "source": "proof_reconstruction.md §3.3 (F3); verified again here.",
            },
            {
                "id": "L1",
                "statement": "psi(Q):=||H^{1/2}-V_Q^{1/2}||_2^2 <= d(Q) for any 2x2 clique Q.",
                "proof": (
                    "V_Q=sum_i A_i with orthogonal supports, so V_Q^{1/2}=sum_i A_i^{1/2}. "
                    "Since 0<=A_i<=H and x->x^{1/2} is operator monotone, A_i^{1/2}<=H^{1/2}; "
                    "hence Tr(H^{1/2} A_i^{1/2}) >= Tr(A_i) because Tr((H^{1/2}-A_i^{1/2})A_i^{1/2})>=0. "
                    "Summing: Tr(H^{1/2}V_Q^{1/2}) >= Tr V_Q. Therefore "
                    "psi=TrH+TrV_Q-2Tr(H^{1/2}V_Q^{1/2}) <= TrH-TrV_Q=d(Q)."
                ),
                "status": "proved here; numerically consistent in all sampled local cases",
                "numeric_checks": {
                    "nonuniform_psi_gt_d_total": sum(
                        s["psi_gt_d"] for fam in nonuniform["rows"].values() for s in fam.values()
                    ),
                    "nonuniform_samples_total": sum(
                        s["samples"] for fam in nonuniform["rows"].values() for s in fam.values()
                    ),
                    "uniform_local_psi_gt_d": uniform_local["psi_gt_d_count"],
                    "explicit_psi": explicit["functionals"]["psi=PS_root_distance_sq"],
                    "explicit_d": explicit["functionals"]["d=TrR"],
                },
            },
            {
                "id": "L2",
                "statement": "Tr(R_+)<=TrH=1, Tr(R_-)<=TrB=1-d, hence ||R||_1<=2-d.",
                "proof": (
                    "R=H-B<=H implies Tr(R_+)=max_{0<=P<=I}Tr(PR) <= TrH. "
                    "R>= -B gives Tr(R_-)=max_{0<=P<=I}Tr(P(-R)) <= Tr B."
                ),
                "status": "proved; the bound ||R||_1<=2d is FALSE in general (see failure witness).",
            },
        ],
        "rejected_candidate": {
            "statement": "||R_Q||_1 <= 2 d(Q) (equivalently TrR_+ <= 3 TrR_-).",
            "status": "false in general for local configurations",
            "witness": nonuniform["rows"]["rank1"]["2"].get("worst_norm_ratio_sample"),
        },
        "missing_global_statement": {
            "id": "L3-GAP",
            "statement": "For odd n>=7 and every global protocol: sum_Q d(Q) >= 9.",
            "equivalent": [
                "m <= (n^2-9)/4 for all m-message protocols",
                "P:=sum_Q Tr(R_Q)_+ satisfies P-N >= 9 with N:=sum_Q Tr(R_Q)_-",
                "the theta floor floor(theta(C_n)^2)=(n^2-5)/4 is never attained (D=5 is impossible) for n>=7",
            ],
            "status": "open/unproved here; no failure witness found in the local probe; global counterexample search not attempted",
        },
        "candidate_sufficient_statement": {
            "id": "L4-SUMPSI",
            "statement": "sum_Q psi(Q) >= 9 for odd n>=7, for global protocols.",
            "why_sufficient": "L1 gives sum_Q psi <= sum_Q d = D, so L4 implies L3.",
            "status": (
                "not proved and not disproved here.  It is strictly stronger than "
                "L3.  Checked only on the classical Hales protocol where equality "
                "holds: sum_Q psi = number of empty squares =9 at n=7,9 and 5 at n=5."
            ),
        },
        "why_theta_stops": {
            "statement": (
                "The standard Beigi/Lovasz bound gives only D=n^2-4m >= n^2-4theta^2.  "
                "Since floor(theta^2)=(n^2-5)/4, this is D>=5 for every odd n>=5, "
                "and D=5 is actually attained at n=5.  The claimed theorem is the "
                "jump from D>=5 to D>=9 for n>=7.  No consequence of theta "
                "feasibility alone can make that jump because the theta-optimal "
                "primal matrix exists (with ratio theta>floor(theta))."
            )
        },
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------


def main() -> int:
    rng = np.random.default_rng(SEED)
    arithmetic = arithmetic_audit()
    hales = hales_defect_audit()
    med = maximally_entangled_dictionary_check(rng)
    uniform_local = uniform_h_local_audit(rng, samples=4000)
    scalar = uniform_fractional_relaxation()
    explicit = explicit_indefinite_example()
    nonuniform = nonuniform_probe(rng, samples_per_d=2500)
    ledger = weakest_inequality_ledger(arithmetic, hales, uniform_local, nonuniform, explicit)

    result = {
        "schema": "shannon-c7-alpha-star-gap-probe-v1",
        "campaign": "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close",
        "task": "task-14 (proof-reconstructor, tree tree-2741210b4d3f76c9)",
        "script": "checks/gap_probe.py",
        "run_command": (
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            "python3 -B -W error checks/gap_probe.py"
        ),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "cuda": "suppressed by caller (CUDA_VISIBLE_DEVICES='')",
        },
        "seed": SEED,
        "tolerance": TOL,
        "arithmetic": arithmetic,
        "hales_defect": hales,
        "maximally_entangled_dictionary": med,
        "uniform_h_local": uniform_local,
        "uniform_fractional_relaxation": scalar,
        "explicit_indefinite_example": explicit,
        "nonuniform_probe": nonuniform,
        "ledger": ledger,
        "summary": {
            "arithmetic_all_hold": arithmetic["all_identities_hold"],
            "maximally_entangled_dictionary_ok": med["passed"],
            "uniform_local_ok": (
                uniform_local["neg_R_count"] == 0
                and uniform_local["psi_gt_d_count"] == 0
                and uniform_local["p_gt_1_count"] == 0
            ),
            "explicit_example_indefinite": explicit["functionals"]["TrR_minus"] > 0,
            "explicit_example_d_nonnegative": explicit["functionals"]["d=TrR"] >= 0,
            "nonuniform_total_samples": sum(
                s["samples"] for fam in nonuniform["rows"].values() for s in fam.values()
            ),
            "nonuniform_invalid_sub_H": sum(
                s["invalid_sub_H"] for fam in nonuniform["rows"].values() for s in fam.values()
            ),
            "nonuniform_invalid_orth": sum(
                s["invalid_orth"] for fam in nonuniform["rows"].values() for s in fam.values()
            ),
            "nonuniform_psi_gt_d_total": sum(
                s["psi_gt_d"] for fam in nonuniform["rows"].values() for s in fam.values()
            ),
            "nonuniform_trace_norm_gt_2d_total": sum(
                s["trace_norm_gt_2d"] for fam in nonuniform["rows"].values() for s in fam.values()
            ),
            "bottom_line": (
                "Proved locally: d(Q)>=0 and PS root distance psi(Q)<=d(Q) for every "
                "clique remainder, including indefinite nonuniform ones.  Rejected "
                "candidate: ||R_Q||_1<=2d(Q) (failure witness stored).  The global "
                "Gap Lemma sum_Q d(Q)>=9 is equivalent to the claimed theorem, "
                "remains unproved, and is not reachable from the scalar clique "
                "relaxation (which permits m=12, D=1 at n=7).  Uniform H is the "
                "natural next test ground: theta gives D>=5, Hales attains D=9 at "
                "n=7,9, and n=5 attains the theta floor D=5, explaining the n>=7 "
                "threshold; no clean operator proof for general POVMs was found."
            ),
        },
    }

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(clean(result), indent=1, sort_keys=False) + "\n", encoding="utf-8")

    # stdout summary only
    print("gap_probe: wrote", OUT)
    print("arithmetic_all_hold", arithmetic["all_identities_hold"])
    print("maximally_entangled_dictionary", {"passed": med["passed"], "residual": med["residual"]})
    print("hales defects", {n: v["sum_Q_d(Q)_for_classical_protocol"] for n, v in hales["rows"].items()})
    print("uniform_local", {
        k: uniform_local[k]
        for k in ["samples", "neg_R_count", "psi_gt_d_count", "p_gt_1_count", "max_abs_d_minus_psi"]
    })
    print("explicit example functionals", explicit["functionals"])
    print("nonuniform total samples", result["summary"]["nonuniform_total_samples"])
    print("nonuniform psi_gt_d_total", result["summary"]["nonuniform_psi_gt_d_total"])
    print("nonuniform trace_norm_gt_2d_total", result["summary"]["nonuniform_trace_norm_gt_2d_total"])
    print("nonuniform invalid_sub_H", result["summary"]["nonuniform_invalid_sub_H"])
    print("nonuniform invalid_orth", result["summary"]["nonuniform_invalid_orth"])
    print("bottom_line:", result["summary"]["bottom_line"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
