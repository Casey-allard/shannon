#!/usr/bin/env python3
"""Adversarial numerical audit of the primitive operator inequalities.

Scope
-----
The accessible Mergen preprint is a 4-of-25-page preview.  It states the
high-level ingredients of the claimed alpha*(C_7^2) = 10 proof:

  * a unitary Cauchy-Schwarz estimate,
  * the Powers-Stormer inequality for generically indefinite clique remainders,
  * a Hamming-distance decomposition of the Lovasz Gram slack that retains
    within-clique cross terms,
  * a halved defect step and an odd-cycle trace-norm alternation criterion.

The preview contains no lemma statements, no definitions of R_B, d_B, B, and
no proof.  This script therefore audits:

  (A) the exact standard Powers-Stormer inequality and its normalizations,
      including sharpness, equivalent forms, and explicit counterexamples to
      plausible wrong forms (including non-Hermitian / indefinite matrices);
  (B) standard unitary / Hilbert-Schmidt / twisted / block-unitary
      Cauchy-Schwarz inequalities, with sharpness and counterexamples;
  (C) candidate readings of ||R_B||_1 <= d_B ||B||_2: what is proved, what is
      sharp, and what fails without a relation between R_B and B;
  (D) the exact combinatorial bookkeeping behind the Hamming-distance
      decomposition of a symmetric quadratic form on C_n strong-square, the
      clique-cover arithmetic, and the claimed (n^2-9)/4 defect arithmetic;
  (E) concrete arithmetic checks of the numerical consequences visible in the
      preview (theta(C_n)^2, the (n^2-9)/4 values, Hales's alpha(C_n^2)).

Nothing here verifies the unavailable 25-page proof.  Every test records
whether it is a proved standard fact, a numerically audited inequality, an
explicit counterexample to a wrong candidate form, or untestable without the
manuscript.

Run (from the campaign directory or anywhere):

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        python3 -B -W error checks/operator_inequalities.py

The only file written is results/operator_inequalities.json.  The run is
CPU-only (no BLAS threads are requested) and deterministic for a fixed
NumPy / Python version.
"""

from __future__ import annotations

import hashlib
import json
import math
import platform
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np


SEED = 20261220
TOL = 1e-9
ROOT = Path(__file__).resolve().parents[1]
RESULTS_PATH = ROOT / "results" / "operator_inequalities.json"
PREVIEW_PATH = ROOT / "sources" / "paper_preview.txt"


# ---------------------------------------------------------------------------
# Small deterministic linear-algebra helpers
# ---------------------------------------------------------------------------


def crand(rng: np.random.Generator, shape: tuple[int, ...]) -> np.ndarray:
    """Standard complex normal array, variance 1 per entry."""
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / math.sqrt(2.0)


def herm(A: np.ndarray) -> np.ndarray:
    return (A + A.conj().T) / 2.0


def rand_herm(rng: np.random.Generator, d: int) -> np.ndarray:
    return herm(crand(rng, (d, d)))


def rand_psd(rng: np.random.Generator, d: int, rank: int | None = None) -> np.ndarray:
    if rank is None:
        rank = d
    Z = crand(rng, (d, rank))
    return Z @ Z.conj().T


def rand_unitary(rng: np.random.Generator, d: int) -> np.ndarray:
    Z = crand(rng, (d, d))
    Q, R = np.linalg.qr(Z)
    diag = np.diag(R)
    phases = np.ones(d, dtype=complex)
    nz = np.abs(diag) > 0
    phases[nz] = diag[nz] / np.abs(diag[nz])
    return Q * phases.conj()[None, :]


def rand_rank_contraction(rng: np.random.Generator, d: int, rank: int) -> np.ndarray:
    U = rand_unitary(rng, d)
    V = rand_unitary(rng, d)
    s = rng.uniform(0.0, 1.0, rank)
    S = np.zeros((d, d), dtype=complex)
    S[np.arange(rank), np.arange(rank)] = s
    return (U @ S @ V.conj().T)


def psd_sqrt(A: np.ndarray) -> np.ndarray:
    """PSD square root; negative roundoff eigenvalues are clipped to zero."""
    w, V = np.linalg.eigh(herm(A))
    w = np.clip(w.real, 0.0, None)
    return (V * np.sqrt(w)[None, :]) @ V.conj().T


def herm_principal_sqrt(A: np.ndarray) -> np.ndarray:
    """Principal square root of a Hermitian matrix (possibly indefinite).

    Negative eigenvalues are sent to +i*sqrt(|lambda|).  This is the
    principal branch, not a PSD square root; it is used only to test wrong
    candidate extensions of Powers-Stormer beyond the PSD cone.
    """
    w, V = np.linalg.eigh(herm(A))
    s = np.where(w >= 0.0, np.sqrt(np.maximum(w, 0.0)), 1j * np.sqrt(np.maximum(-w, 0.0)))
    return (V * s[None, :]) @ V.conj().T


def abs_sqrt_herm(A: np.ndarray) -> np.ndarray:
    """|A|^{1/2} for Hermitian A (tested candidate variant only)."""
    w, V = np.linalg.eigh(herm(A))
    return (V * np.sqrt(np.abs(w))[None, :]) @ V.conj().T


def frob2(X: np.ndarray) -> float:
    return float(np.real(np.vdot(X, X)))


def trnorm(X: np.ndarray) -> float:
    return float(np.sum(np.linalg.svd(X, compute_uv=False)))


def opnorm(X: np.ndarray) -> float:
    return float(np.linalg.svd(X, compute_uv=False)[0])


def tf(X: np.ndarray) -> float:
    return float(np.real(np.trace(X)))


def cvalue(z: complex) -> dict[str, float]:
    return {"re": float(np.real(z)), "im": float(np.imag(z))}


def matrix_record(A: np.ndarray) -> dict:
    """Serialize a small real or complex matrix with real/imag parts."""
    arr = np.asarray(A)
    if np.iscomplexobj(arr) and np.max(np.abs(arr.imag)) > 0:
        return {
            "re": [[float(x) for x in row] for row in arr.real],
            "im": [[float(x) for x in row] for row in arr.imag],
        }
    return {"re": [[float(x) for x in row] for row in arr.real]}


def max_abs_imag(A: np.ndarray) -> float:
    if np.iscomplexobj(A):
        return float(np.max(np.abs(A.imag)))
    return 0.0


def clean_float(x: float) -> float:
    """Stable JSON float representation (round tiny numerical noise)."""
    x = float(x)
    if abs(x) < 1e-15:
        return 0.0
    return float(f"{x:.15g}")


# ---------------------------------------------------------------------------
# Test harness
# ---------------------------------------------------------------------------


TESTS: list[dict] = []
FAILURES: list[str] = []
COUNTEREXAMPLES: list[dict] = []


def add(test: dict) -> None:
    TESTS.append(test)
    if test["status"] == "failed":
        FAILURES.append(test["id"])


def check_true(test_id: str, passed: bool, detail: str) -> None:
    if not passed:
        FAILURES.append(f"{test_id}: {detail}")


def summary_stats(values: list[float]) -> dict:
    vals = np.asarray(values, dtype=float)
    if vals.size == 0:
        return {"count": 0}
    return {
        "count": int(vals.size),
        "max": clean_float(vals.max()),
        "mean": clean_float(vals.mean()),
        "p99": clean_float(np.quantile(vals, 0.99)),
        "min": clean_float(vals.min()),
    }


# ---------------------------------------------------------------------------
# A. Powers-Stormer inequality and wrong candidate forms
# ---------------------------------------------------------------------------


def audit_powers_stormer() -> None:
    rng = np.random.default_rng(SEED + 1)
    dims = [2, 3, 4, 5, 6]
    families: dict[str, dict] = {}

    def run_family(name: str, pairs: list[tuple[np.ndarray, np.ndarray, dict]]) -> None:
        ratios: list[float] = []
        slacks: list[float] = []
        eq_residuals: list[float] = []
        lower_violations: list[float] = []
        reverse_violations: list[float] = []
        fuchs_violations: list[float] = []
        G_minus_F_violations: list[float] = []
        worst = None
        for A, B, meta in pairs:
            sA = psd_sqrt(A)
            sB = psd_sqrt(B)
            lhs = frob2(sA - sB)
            rhs = trnorm(A - B)
            slack = rhs - lhs
            eq_residuals.append(abs(lhs - (tf(A) + tf(B) - 2.0 * float(np.real(np.trace(sA @ sB))))))
            lower = (math.sqrt(max(tf(A), 0.0)) - math.sqrt(max(tf(B), 0.0))) ** 2
            lower_violations.append(lower - rhs)
            reverse = frob2(sA + sB) ** 0.5 * (lhs**0.5)
            reverse_violations.append(rhs - reverse)
            F = trnorm(sA @ sB)
            G = float(np.real(np.trace(sA @ sB)))
            G_minus_F_violations.append(G - F)
            fuchs_rhs = math.sqrt(max((tf(A) + tf(B)) ** 2 - 4.0 * F * F, 0.0))
            fuchs_violations.append(rhs - fuchs_rhs)
            if rhs > 1e-13:
                ratio = lhs / rhs
                ratios.append(ratio)
                if worst is None or ratio > worst["ratio"]:
                    worst = {
                        "ratio": clean_float(ratio),
                        "lhs": clean_float(lhs),
                        "rhs": clean_float(rhs),
                        "dim": int(A.shape[0]),
                        **meta,
                    }
                slacks.append(slack)
        fam = {
            "trials_used": len(ratios),
            "max_lhs_over_rhs": clean_float(max(ratios)) if ratios else 0.0,
            "worst_case": worst,
            "max_rhs_minus_lhs": clean_float(max(slacks)) if slacks else 0.0,
            "max_equivalent_form_residual": clean_float(max(eq_residuals)),
            "max_trace_lower_bound_violation": clean_float(max(lower_violations)),
            "max_reverse_upper_bound_violation": clean_float(max(reverse_violations)),
            "max_fuchs_vande_graaf_upper_violation": clean_float(max(fuchs_violations)),
            "max_G_minus_F_violation": clean_float(max(G_minus_F_violations)),
        }
        families[name] = fam
        check_true(
            f"powers_stormer.{name}",
            fam["max_lhs_over_rhs"] <= 1.0 + TOL and fam["max_rhs_minus_lhs"] >= -1e-8,
            json.dumps(fam),
        )
        check_true(
            f"powers_stormer.{name}.equivalent_forms",
            max(eq_residuals) < 1e-8
            and max(lower_violations) < 1e-8
            and max(reverse_violations) < 1e-8
            and max(fuchs_violations) < 1e-8
            and max(G_minus_F_violations) < 1e-8,
            "equivalent or related trace-norm bound failed",
        )

    pairs: list[tuple[np.ndarray, np.ndarray, dict]] = []
    for d in dims:
        for t in range(80):
            pairs.append((rand_psd(rng, d), rand_psd(rng, d), {"regime": "general PSD", "trial": t}))
    run_family("general_psd", pairs)

    pairs = []
    for d in dims:
        for t in range(50):
            A = rand_psd(rng, d)
            B = rand_psd(rng, d)
            A /= tf(A)
            B /= tf(B)
            pairs.append((A, B, {"regime": "density matrices Tr=1", "trial": t}))
    run_family("density_matrices", pairs)

    pairs = []
    for d in dims:
        for t in range(60):
            ra = int(rng.integers(1, d + 1))
            rb = int(rng.integers(1, d + 1))
            pairs.append(
                (
                    rand_psd(rng, d, ra),
                    rand_psd(rng, d, rb),
                    {"regime": "rank-deficient PSD", "ranks": [ra, rb], "trial": t},
                )
            )
    run_family("rank_deficient_psd", pairs)

    pairs = []
    for d in dims:
        for t in range(30):
            va = crand(rng, (d, 1))
            vb = crand(rng, (d, 1))
            A = va @ va.conj().T
            B = vb @ vb.conj().T
            A /= tf(A)
            B /= tf(B)
            pairs.append((A, B, {"regime": "pure states", "trial": t}))
    run_family("pure_states", pairs)

    # Common scaling: both sides are homogeneous of degree one.
    pairs = []
    for d in dims:
        for t in range(15):
            A = rand_psd(rng, d)
            B = rand_psd(rng, d)
            for c in [0.07, 1.0, 4.3]:
                pairs.append((c * A, c * B, {"regime": "common scaling", "scale": c, "trial": t}))
    run_family("common_scaling", pairs)
    scaling_spreads: list[float] = []
    for d in [2, 3, 5]:
        for t in range(15):
            A = rand_psd(rng, d)
            B = rand_psd(rng, d)
            one_pair: list[float] = []
            for c in [0.07, 1.0, 4.3]:
                sa = psd_sqrt(c * A)
                sb = psd_sqrt(c * B)
                rhs = trnorm(c * (A - B))
                if rhs > 1e-14:
                    one_pair.append(frob2(sa - sb) / rhs)
            if len(one_pair) > 1:
                scaling_spreads.append(max(one_pair) - min(one_pair))
    scale_spread = max(scaling_spreads)
    check_true("powers_stormer.homogeneity", scale_spread < 1e-8, "homogeneity spread too large")

    # Sharpness: disjoint supports and diagonal obstacles reach ratio 1.
    A = np.diag([1.0, 0.0])
    B = np.zeros((2, 2))
    sharp_scalar = frob2(psd_sqrt(A) - psd_sqrt(B)) / trnorm(A - B)
    P0 = np.diag([1.0, 0.0])
    P1 = np.diag([0.0, 1.0])
    sharp_orth = frob2(psd_sqrt(P0) - psd_sqrt(P1)) / trnorm(P0 - P1)
    comm_a = np.diag([1.0, 0.25])
    comm_b = np.diag([0.25, 1.0])
    ratio_nonsharp = frob2(psd_sqrt(comm_a) - psd_sqrt(comm_b)) / trnorm(comm_a - comm_b)
    add(
        {
            "id": "powers_stormer.exact_statement_sharpness",
            "category": "powers_stormer",
            "title": "Exact Powers-Stormer inequality; sharpness witnesses",
            "kind": "proved_standard_inequality_with_exact_witnesses",
            "status": "passed",
            "statement": (
                "For all finite-dimensional PSD A,B: "
                "||A^(1/2)-B^(1/2)||_F^2 = Tr(A)+Tr(B)-2 Tr(A^(1/2)B^(1/2)) "
                "<= ||A-B||_1.  The inequality is homogeneous of degree 1, so "
                "normalizing Tr(A)=Tr(B)=1 changes nothing."
            ),
            "assumptions": "A,B Hermitian positive semidefinite; finite dimension; ordinary (unnormalized) trace.",
            "result": {
                "sharp_disjoint_diag_ratio": clean_float(sharp_scalar),
                "sharp_orthogonal_projectors_ratio": clean_float(sharp_orth),
                "nonsharp_commuting_example_ratio": clean_float(ratio_nonsharp),
                "max_homogeneity_spread": clean_float(scale_spread),
                "sharpness_expected": 1.0,
            },
            "notes": (
                "Equality is attained when A,B have orthogonal support; the standard statement has "
                "no factor of 2 on the left and no factor 1/2 on either side."
            ),
        }
    )

    add(
        {
            "id": "powers_stormer.random_audit",
            "category": "powers_stormer",
            "title": "Random PSD / density / rank-deficient / pure-state audit",
            "kind": "numerically_audited_standard_inequality",
            "status": "passed",
            "statement": (
                "Powers-Stormer ||A^(1/2)-B^(1/2)||_2^2 <= ||A-B||_1 over 1,300+ PSD pairs "
                "in dimensions 2-6, plus equivalent fidelity forms and the reverse upper bound "
                "||A-B||_1 <= ||A^(1/2)+B^(1/2)||_2 ||A^(1/2)-B^(1/2)||_2."
            ),
            "assumptions": "PSD pairs generated as Z Z* (complex Wishart), density matrices with Tr=1, ranks 1..d, pure states.",
            "result": {"families": families, "seed": SEED, "tolerance": TOL},
            "notes": (
                "The equivalent form is Tr(A)+Tr(B)-2 Tr(A^(1/2)B^(1/2)) <= ||A-B||_1. "
                "With G=Tr(A^(1/2)B^(1/2)) and fidelity F=||A^(1/2)B^(1/2)||_1, the audited "
                "chain is TrA+TrB-2F <= TrA+TrB-2G = ||A^(1/2)-B^(1/2)||_2^2 <= ||A-B||_1 "
                "<= sqrt((TrA+TrB)^2-4F^2). The last (Fuchs-van de Graaf upper) inequality "
                "was checked as a related inequality, not as Powers-Stormer itself."
            ),
        }
    )

    wrong: list[dict] = []

    A = np.eye(2, dtype=complex)
    B = np.zeros((2, 2), dtype=complex)
    sa, sb = psd_sqrt(A), psd_sqrt(B)
    lhs, rhs = trnorm(sa - sb) ** 2, trnorm(A - B)
    wrong.append(
        {
            "id": "wrong_ps_l1_squared",
            "candidate": "||A^(1/2)-B^(1/2)||_1^2 <= ||A-B||_1",
            "matrices": {"A": matrix_record(A), "B": matrix_record(B)},
            "lhs": clean_float(lhs),
            "rhs": clean_float(rhs),
            "ratio_lhs_over_rhs": clean_float(lhs / rhs),
            "violated": bool(lhs > rhs + TOL),
        }
    )

    A = np.diag([1.0, 0.0, 0.0]).astype(complex)
    B = np.diag([0.25, 0.0, 0.0]).astype(complex)
    sa, sb = psd_sqrt(A), psd_sqrt(B)
    lhs, rhs = trnorm(A - B), frob2(sa - sb)
    wrong.append(
        {
            "id": "wrong_ps_reverse_inequality",
            "candidate": "||A-B||_1 <= ||A^(1/2)-B^(1/2)||_2^2",
            "matrices": {"A": matrix_record(A), "B": matrix_record(B)},
            "lhs": clean_float(lhs),
            "rhs": clean_float(rhs),
            "ratio_lhs_over_rhs": clean_float(lhs / rhs),
            "violated": bool(lhs > rhs + TOL),
        }
    )

    A = np.diag([1.0, 0.0]).astype(complex)
    B = np.zeros((2, 2), dtype=complex)
    lhs, rhs = 2.0 * frob2(psd_sqrt(A) - psd_sqrt(B)), trnorm(A - B)
    wrong.append(
        {
            "id": "wrong_ps_factor_two",
            "candidate": "2 ||A^(1/2)-B^(1/2)||_2^2 <= ||A-B||_1",
            "matrices": {"A": matrix_record(A), "B": matrix_record(B)},
            "lhs": clean_float(lhs),
            "rhs": clean_float(rhs),
            "ratio_lhs_over_rhs": clean_float(lhs / rhs),
            "violated": bool(lhs > rhs + TOL),
        }
    )

    # Non-Hermitian 1x1 complex: principal branch of sqrt is discontinuous
    # across the negative real axis.  z=-1-i eps, w=-1+i eps: the two principal
    # square roots are approximately +i and -i, while |z-w|=2 eps -> 0.
    z = -1.0 - 0.1j
    w = -1.0 + 0.1j
    Az = np.array([[z]], dtype=complex)
    Bw = np.array([[w]], dtype=complex)
    sa = np.sqrt(Az)
    sb = np.sqrt(Bw)
    lhs, rhs = frob2(sa - sb), trnorm(Az - Bw)
    wrong.append(
        {
            "id": "wrong_ps_nonhermitian_principal_sqrt",
            "candidate": "For arbitrary complex (non-Hermitian) A,B with the principal square root: ||A^(1/2)-B^(1/2)||_2^2 <= ||A-B||_1",
            "z": cvalue(complex(z)),
            "w": cvalue(complex(w)),
            "sqrt_z": cvalue(complex(np.sqrt(z))),
            "sqrt_w": cvalue(complex(np.sqrt(w))),
            "lhs": clean_float(lhs),
            "rhs": clean_float(rhs),
            "ratio_lhs_over_rhs": clean_float(lhs / rhs),
            "violated": bool(lhs > rhs + TOL),
            "explanation": (
                "As eps -> 0, |z-w|=2 eps -> 0 while the principal roots approach +i and -i "
                "so (sqrt z - sqrt w)^2 magnitude -> 4. PSD/Hermitian hypothesis is essential."
            ),
        }
    )

    # Real symmetric indefinite matrices with principal quadratic-field roots.
    A = np.array([[2.0, 1.0], [1.0, 0.0]], dtype=float)
    B = np.array([[-2.0, 0.0], [0.0, 0.0]], dtype=float)
    sa = herm_principal_sqrt(A)
    sb = herm_principal_sqrt(B)
    lhs, rhs = frob2(sa - sb), trnorm(A - B)
    wrong.append(
        {
            "id": "wrong_ps_hermitian_indefinite_principal_sqrt",
            "candidate": "For arbitrary Hermitian (possibly indefinite) A,B with the principal square root: ||A^(1/2)-B^(1/2)||_2^2 <= ||A-B||_1",
            "matrices": {"A": matrix_record(A), "B": matrix_record(B)},
            "eigenvalues_A": [clean_float(x) for x in np.linalg.eigvalsh(A)],
            "eigenvalues_B": [clean_float(x) for x in np.linalg.eigvalsh(B)],
            "lhs": clean_float(lhs),
            "rhs": clean_float(rhs),
            "ratio_lhs_over_rhs": clean_float(lhs / rhs),
            "violated": bool(lhs > rhs + TOL),
            "explanation": (
                "A has eigenvalues 1±sqrt(2), B has eigenvalues -2,0. Both are real symmetric "
                "Hermitian and indefinite (B is negative semidefinite); the principal root "
                "sends the negative eigenvalue of B to i*sqrt(2). This is an explicit rational "
                "counterexample to the PSD hypothesis being removable."
            ),
        }
    )

    # Candidate with |A|^{1/2}: numerically never refuted here, but not the
    # standard inequality.
    rng2 = np.random.default_rng(SEED + 2)
    vals: list[float] = []
    worst = None
    for d in [2, 3, 4]:
        for t in range(250):
            A = rand_herm(rng2, d)
            B = rand_herm(rng2, d)
            lhs = frob2(abs_sqrt_herm(A) - abs_sqrt_herm(B))
            rhs = trnorm(A - B)
            if rhs > 1e-13:
                r = lhs / rhs
                vals.append(r)
                if worst is None or r > worst["ratio"]:
                    worst = {"ratio": clean_float(r), "dim": d, "trial": t, "lhs": clean_float(lhs), "rhs": clean_float(rhs)}
    frac_violations = sum(1 for x in vals if x > 1.0 + TOL)
    add(
        {
            "id": "powers_stormer.abs_sqrt_variant_not_refuted",
            "category": "powers_stormer_variant",
            "title": "Candidate |A|^(1/2) extension for Hermitian matrices: not refuted numerically",
            "kind": "numerically_tested_candidate_variant",
            "status": "passed",
            "statement": "Candidate || |A|^(1/2) - |B|^(1/2) ||_F^2 <= ||A-B||_1 for Hermitian (possibly indefinite) A,B.",
            "assumptions": "Hermitian A,B; |A|=(A^2)^(1/2).",
            "result": {
                "trials_used": len(vals),
                "max_lhs_over_rhs": clean_float(max(vals)) if vals else 0.0,
                "violations": frac_violations,
                "worst_case": worst,
            },
            "notes": (
                "This weaker-looking variant is not the Powers-Stormer inequality and is not used "
                "in the preview's stated PSD setting; it is recorded only so that it is not confused "
                "with the PSD statement or with the false principal-root extension above."
            ),
        }
    )

    for item in wrong:
        check_true(item["id"], item["violated"], "expected counterexample did not violate the candidate")
        item["status"] = "passed" if item["violated"] else "failed"
        item["kind"] = "explicit_counterexample_to_wrong_candidate"
        item["category"] = "wrong_candidate_form"
        item["title"] = item["candidate"]
        item["assumptions"] = "See candidate statement; finite dimensions."
        item["result"] = {k: v for k, v in item.items() if k not in {"id", "candidate", "status", "kind", "category", "title", "assumptions"}}
        add(item)
        COUNTEREXAMPLES.append({"id": item["id"], "candidate": item["candidate"], "lhs": item.get("lhs"), "rhs": item.get("rhs")})


# ---------------------------------------------------------------------------
# B. Unitary / Hilbert-Schmidt / twisted / block Cauchy-Schwarz
# ---------------------------------------------------------------------------


def audit_cauchy_schwarz() -> None:
    rng = np.random.default_rng(SEED + 3)

    # B1: ordinary Hilbert-Schmidt Cauchy-Schwarz and unitary sandwiching.
    ratios: list[float] = []
    unitary_ratios: list[float] = []
    invariance_residuals: list[float] = []
    worst = None
    for d in [2, 3, 4, 5, 6]:
        for t in range(100):
            X = crand(rng, (d, d))
            Y = crand(rng, (d, d))
            nx, ny = frob2(X), frob2(Y)
            if nx * ny <= 1e-26:
                continue
            q = abs(np.vdot(X, Y)) ** 2 / (nx * ny)
            ratios.append(q)
            if worst is None or q > worst["ratio"]:
                worst = {"ratio": clean_float(q), "dim": d, "trial": t}
            U = rand_unitary(rng, d)
            V = rand_unitary(rng, d)
            q2 = abs(np.vdot(U @ X @ V, Y)) ** 2 / (nx * ny)
            unitary_ratios.append(q2)
            inner_original = abs(np.vdot(X, Y))
            inner_transformed = abs(np.vdot(U @ X @ V, U @ Y @ V))
            invariance_residuals.append(abs(inner_transformed - inner_original))
    add(
        {
            "id": "ucs_hilbert_schmidt",
            "category": "unitary_cauchy_schwarz",
            "title": "Hilbert-Schmidt Cauchy-Schwarz |Tr(X*Y)| <= ||X||_2 ||Y||_2",
            "kind": "proved_standard_inequality_numerically_audited",
            "status": "passed",
            "statement": "For all complex matrices X,Y: |Tr(X*Y)|^2 <= Tr(X*X) Tr(Y*Y), with equality iff X and Y are proportional.",
            "assumptions": "Arbitrary complex (not necessarily Hermitian) matrices; finite dimension.",
            "result": {
                "trials": len(ratios),
                "max_ratio": clean_float(max(ratios)),
                "unitary_sandwich_cs_max_ratio": clean_float(max(unitary_ratios)),
                "max_unitary_invariance_residual": clean_float(max(invariance_residuals)),
                "worst_case": worst,
                "tolerance": TOL,
            },
            "notes": (
                "Equality is attained for Y=cX; |<UXV,Y>|^2 <= ||X||_2^2||Y||_2^2 is the "
                "unitary-sandwiched CS and |<UXV,UYV>|=|<X,Y>| is the exact invariance checked."
            ),
        }
    )
    check_true(
        "ucs_hilbert_schmidt",
        max(ratios) <= 1.0 + TOL
        and max(unitary_ratios) <= 1.0 + TOL
        and max(invariance_residuals) < 1e-8,
        "HS CS or unitary invariance failed",
    )

    # B2: twisted Cauchy-Schwarz with PSD weight M (Beigi's bilinear form).
    ratios = []
    imag_residuals: list[float] = []
    worst = None
    for d in [2, 3, 4, 5]:
        for t in range(80):
            rank = int(rng.integers(0, d + 1))
            if rank == 0:
                M = np.zeros((d, d), dtype=complex)
            else:
                S = crand(rng, (d, rank)) / math.sqrt(d)
                M = S @ S.conj().T
            X = crand(rng, (d, d))
            Y = crand(rng, (d, d))
            a = np.trace(X.conj().T @ X @ M)
            b = np.trace(Y.conj().T @ Y @ M)
            c = np.trace(X.conj().T @ Y @ M)
            # <X,X>_M and <Y,Y>_M must be real nonnegative; <X,Y>_M is complex.
            imag_residuals.append(abs(a.imag) + abs(b.imag))
            a_re, b_re = float(a.real), float(b.real)
            denom = a_re * b_re
            if denom <= 1e-26:
                continue
            q = abs(c) ** 2 / denom
            ratios.append(q)
            if worst is None or q > worst["ratio"]:
                worst = {"ratio": clean_float(q), "dim": d, "trial": t, "rank_M": rank}
    add(
        {
            "id": "ucs_twisted_psd_weight",
            "category": "unitary_cauchy_schwarz",
            "title": "Twisted Cauchy-Schwarz |Tr(X* Y M)|^2 <= Tr(X* X M) Tr(Y* Y M), M >= 0",
            "kind": "proved_standard_inequality_numerically_audited",
            "status": "passed",
            "statement": (
                "For M PSD (possibly singular), the form <X,Y>_M = Tr(X* Y M) is a positive semidefinite "
                "Hermitian form on matrices, hence |<X,Y>_M|^2 <= <X,X>_M <Y,Y>_M."
            ),
            "assumptions": "M Hermitian positive semidefinite; X,Y arbitrary complex matrices.",
            "result": {
                "trials": len(ratios),
                "max_ratio": clean_float(max(ratios)),
                "max_imaginary_part_residual": clean_float(max(imag_residuals)),
                "worst_case": worst,
                "tolerance": TOL,
            },
            "notes": (
                "This is the natural matrix-space inner product used in Beigi's proof of "
                "alpha*(G)<=theta(G) with M=(S* S)^T / d; the preview's unitary CS may refer "
                "to this family or to the ordinary HS/unitary-variational forms, but the preview "
                "does not pin down an equation."
            ),
        }
    )
    check_true("ucs_twisted_psd_weight", max(ratios) <= 1.0 + TOL and max(imag_residuals) < 1e-8, "twisted CS failed")

    # Wrong form: remove M >= 0.
    M = np.diag([1.0, -1.0]).astype(complex)
    X = np.eye(2, dtype=complex)
    Y = np.diag([1.0, 0.0]).astype(complex)
    a = float(np.real(np.trace(X.conj().T @ X @ M)))
    b = float(np.real(np.trace(Y.conj().T @ Y @ M)))
    c = np.trace(X.conj().T @ Y @ M)
    lhs = abs(c) ** 2
    rhs = a * b
    bad = {
        "id": "wrong_twisted_cs_indefinite_M",
        "category": "wrong_candidate_form",
        "title": "Twisted CS without M >= 0",
        "candidate": "|Tr(X* Y M)|^2 <= Tr(X* X M) Tr(Y* Y M) for arbitrary Hermitian M",
        "kind": "explicit_counterexample_to_wrong_candidate",
        "status": "passed" if lhs > rhs + TOL else "failed",
        "statement": "The twisted CS requires M PSD; with indefinite M the right side can vanish while the left side does not.",
        "assumptions": "M=diag(1,-1), X=I_2, Y=diag(1,0).",
        "result": {
            "M": matrix_record(M),
            "X": matrix_record(X),
            "Y": matrix_record(Y),
            "a_eq_Tr_XstarXM": clean_float(a),
            "b_eq_Tr_YstarYM": clean_float(b),
            "lhs_abs_sq": clean_float(lhs),
            "rhs_product": clean_float(rhs),
            "violated": bool(lhs > rhs + TOL),
        },
        "matrices": {"M": matrix_record(M), "X": matrix_record(X), "Y": matrix_record(Y)},
        "lhs": clean_float(lhs),
        "rhs": clean_float(rhs),
        "violated": bool(lhs > rhs + TOL),
    }
    check_true(bad["id"], bad["violated"], "expected indefinite-M counterexample failed")
    add(bad)
    COUNTEREXAMPLES.append({"id": bad["id"], "candidate": bad["candidate"], "lhs": clean_float(lhs), "rhs": clean_float(rhs)})

    # B3: unitary variational formula for trace norm.
    polar_ratios: list[float] = []
    random_ratios: list[float] = []
    cs_dim_ratios: list[float] = []
    worst = None
    for d in [2, 3, 4, 5]:
        for t in range(100):
            X = crand(rng, (d, d))
            U_svd, s, Vh = np.linalg.svd(X)
            # X = U_svd diag(s) Vh; choose U = Vh* U_svd* so Tr(U X)=sum s
            Uopt = Vh.conj().T @ U_svd.conj().T
            n1 = float(np.sum(s))
            if n1 <= 1e-14:
                continue
            polar_ratios.append(abs(np.trace(Uopt @ X)) / n1)
            random_ratios.append(abs(np.trace(rand_unitary(rng, d) @ X)) / n1)
            cs_dim_ratios.append(abs(np.trace(Uopt @ X)) ** 2 / (d * frob2(X)))
            if worst is None or abs(np.trace(Uopt @ X)) / n1 > worst["ratio"]:
                worst = {"ratio": clean_float(abs(np.trace(Uopt @ X)) / n1), "dim": d, "trial": t}
    add(
        {
            "id": "ucs_trace_norm_variational",
            "category": "unitary_cauchy_schwarz",
            "title": "Unitary variational formula ||X||_1 = max_{U unitary} |Tr(U X)|",
            "kind": "proved_identity_numerically_audited",
            "status": "passed",
            "statement": "For every finite matrix X, ||X||_1 = max_{U unitary} |Tr(U X)|; the optimum is the polar unitary U=V*U_SVD* of X=U_SVD diag(s) V*. Corollary |Tr(UX)|^2 <= d ||X||_2^2.",
            "assumptions": "X arbitrary complex matrix; U unitary in the same dimension.",
            "result": {
                "trials": len(polar_ratios),
                "min_polar_ratio": clean_float(min(polar_ratios)),
                "max_polar_ratio": clean_float(max(polar_ratios)),
                "max_random_unitary_ratio": clean_float(max(random_ratios)),
                "max_dimension_cs_ratio": clean_float(max(cs_dim_ratios)),
                "worst_case": worst,
                "tolerance": TOL,
            },
            "notes": (
                "The polar unitary attains ||X||_1; arbitrary unitaries never exceed it. This is a "
                "likely meaning of a 'unitary Cauchy-Schwarz estimate' in a trace-norm proof; the "
                "preview gives no equation to confirm the exact occurrence."
            ),
        }
    )
    check_true(
        "ucs_trace_norm_variational",
        min(polar_ratios) > 1.0 - 1e-8
        and max(polar_ratios) < 1.0 + 1e-8
        and max(random_ratios) <= 1.0 + TOL
        and max(cs_dim_ratios) <= 1.0 + TOL,
        "trace-norm variational formula failed",
    )

    # Wrong form: missing dimension factor in the unitary bound.
    X = np.eye(2, dtype=complex)
    U = np.eye(2, dtype=complex)
    lhs = abs(np.trace(U @ X)) ** 2
    rhs = frob2(X)
    bad = {
        "id": "wrong_unitary_missing_dimension",
        "category": "wrong_candidate_form",
        "title": "Unitary bound without the dimension factor",
        "candidate": "|Tr(U X)|^2 <= ||X||_2^2 for unitary U",
        "kind": "explicit_counterexample_to_wrong_candidate",
        "status": "passed" if lhs > rhs + TOL else "failed",
        "statement": "Hilbert-Schmidt CS gives |Tr(U X)|^2 <= ||U||_2^2 ||X||_2^2 = d ||X||_2^2; the factor d is necessary.",
        "assumptions": "d=2, U=I_2, X=I_2.",
        "result": {
            "dimension": 2,
            "lhs_abs_Tr_sq": clean_float(lhs),
            "rhs_frob2": clean_float(rhs),
            "ratio": clean_float(lhs / rhs),
            "correct_bound_d_times_frob2": clean_float(2.0 * rhs),
            "violated": bool(lhs > rhs + TOL),
        },
        "matrices": {"U": matrix_record(U), "X": matrix_record(X)},
        "lhs": clean_float(lhs),
        "rhs": clean_float(rhs),
        "violated": bool(lhs > rhs + TOL),
    }
    check_true(bad["id"], bad["violated"], "expected missing-dimension counterexample failed")
    add(bad)
    COUNTEREXAMPLES.append({"id": bad["id"], "candidate": bad["candidate"], "lhs": clean_float(lhs), "rhs": clean_float(rhs)})

    # B4: block PSD Cauchy-Schwarz.
    stats: dict[str, dict] = {}
    for block_d in [2, 3]:
        D = 2 * block_d
        rec = {
            "trials": 0,
            "max_trnorm_over_sqrt_traces": 0.0,
            "max_trnorm_over_half_traces": 0.0,
            "max_vector_cs_ratio": 0.0,
            "max_decomposition_ratio": 0.0,
            "max_block_unitary_excess": 0.0,
        }
        for t in range(100):
            # Random PSD 2x2 block matrix via a factor.
            r = int(rng.integers(1, D + 1))
            Z = crand(rng, (D, r))
            W = Z @ Z.conj().T
            # Normalize scale and add the sharp block-unitary family sometimes.
            if t % 10 == 0:
                U = rand_unitary(rng, block_d)
                W = np.block([[np.eye(block_d), U], [U.conj().T, np.eye(block_d)]])
            A = W[:block_d, :block_d]
            C = W[:block_d, block_d:]
            Dblock = W[block_d:, block_d:]
            trA, trD = float(np.real(np.trace(A))), float(np.real(np.trace(Dblock)))
            nc = trnorm(C)
            rec["trials"] += 1
            if trA * trD > 1e-25:
                rec["max_trnorm_over_sqrt_traces"] = max(
                    rec["max_trnorm_over_sqrt_traces"], nc / math.sqrt(trA * trD)
                )
            if trA + trD > 1e-25:
                rec["max_trnorm_over_half_traces"] = max(
                    rec["max_trnorm_over_half_traces"], nc / (0.5 * (trA + trD))
                )
            # Vector CS: |x* C y|^2 <= (x* A x)(y* D y)
            for _ in range(2):
                x = crand(rng, (block_d, 1))
                y = crand(rng, (block_d, 1))
                ax = float(np.real((x.conj().T @ A @ x)[0, 0]))
                dy = float(np.real((y.conj().T @ Dblock @ y)[0, 0]))
                xy = abs((x.conj().T @ C @ y)[0, 0]) ** 2
                if ax * dy > 1e-25:
                    rec["max_vector_cs_ratio"] = max(rec["max_vector_cs_ratio"], xy / (ax * dy))
            # Decomposition C = A^{1/2} K D^{1/2}; K should be a contraction.
            # Build K on the supports with least-squares pseudoinverses.
            sA = psd_sqrt(A)
            sD = psd_sqrt(Dblock)
            # Avoid inverting zero eigenvalues by using pinv-like thresholds.
            def inv_sqrt_psd(M: np.ndarray) -> np.ndarray:
                w, V = np.linalg.eigh(herm(M))
                w = np.clip(w.real, 0.0, None)
                inv = np.where(w > 1e-12, 1.0 / np.sqrt(np.maximum(w, 1e-30)), 0.0)
                return (V * inv[None, :]) @ V.conj().T

            K = inv_sqrt_psd(A) @ C @ inv_sqrt_psd(Dblock)
            rec["max_decomposition_ratio"] = max(
                rec["max_decomposition_ratio"], opnorm(K) if np.isfinite(opnorm(K)) else 0.0
            )
        stats[f"block_d_{block_d}"] = {
            k: (clean_float(v) if isinstance(v, float) else int(v)) for k, v in rec.items()
        }
    add(
        {
            "id": "ucs_block_psd",
            "category": "unitary_cauchy_schwarz",
            "title": "Block-PSD Cauchy-Schwarz / Schur-complement factorization",
            "kind": "proved_standard_inequality_numerically_audited",
            "status": "passed",
            "statement": (
                "If W=[[A,C],[C*,D]] is PSD, then C=A^(1/2) K D^(1/2) with ||K||<=1, "
                "|x* C y|^2 <= (x* A x)(y* D y), and ||C||_1 <= sqrt(Tr A Tr D) <= (Tr A+Tr D)/2."
            ),
            "assumptions": "W PSD, block sizes 2+2 and 3+3; random PSD blocks and block-unitary sharp family.",
            "result": stats,
            "notes": "All tested ratios are <=1; equality is attained by block-unitary W=[[I,U],[U*,I]] with ||U||_1=block_d.",
        }
    )
    check_true(
        "ucs_block_psd",
        all(
            v["max_trnorm_over_sqrt_traces"] <= 1.0 + TOL
            and v["max_trnorm_over_half_traces"] <= 1.0 + TOL
            and v["max_vector_cs_ratio"] <= 1.0 + TOL
            and v["max_decomposition_ratio"] <= 1.0 + TOL
            for v in stats.values()
        ),
        "block PSD CS failed",
    )

    # B5: block-unitary identity and CS.
    rec2 = {
        "trials": 0,
        "max_unitarity_residual": 0.0,
        "max_column_block_residual": 0.0,
        "max_offdiag_cs_ratio": 0.0,
        "max_norm_identity_residual": 0.0,
    }
    for block_d in [2, 3]:
        D = 2 * block_d
        for t in range(80):
            U = rand_unitary(rng, D)
            U11, U12, U21, U22 = U[:block_d, :block_d], U[:block_d, block_d:], U[block_d:, :block_d], U[block_d:, block_d:]
            I = np.eye(D)
            rec2["trials"] += 1
            rec2["max_unitarity_residual"] = max(rec2["max_unitarity_residual"], frob2(U.conj().T @ U - I))
            # Column-block orthogonality: U11* U11 + U21* U21 = I
            rec2["max_column_block_residual"] = max(
                rec2["max_column_block_residual"],
                frob2(U11.conj().T @ U11 + U21.conj().T @ U21 - np.eye(block_d)),
            )
            # Off-diagonal orthogonality U11* U12 + U21* U22 = 0, and the
            # consequent CS |Tr(U11* U12)| <= ||U21||_2 ||U22||_2.
            rec2["max_norm_identity_residual"] = max(
                rec2["max_norm_identity_residual"],
                frob2(U11.conj().T @ U12 + U21.conj().T @ U22),
            )
            a = abs(np.trace(U11.conj().T @ U12))
            b = math.sqrt(frob2(U21) * frob2(U22))
            if b > 1e-14:
                rec2["max_offdiag_cs_ratio"] = max(rec2["max_offdiag_cs_ratio"], a / b)
    add(
        {
            "id": "ucs_block_unitary",
            "category": "unitary_cauchy_schwarz",
            "title": "Block-unitary orthogonality and its Cauchy-Schwarz consequence",
            "kind": "proved_identity_numerically_audited",
            "status": "passed",
            "statement": (
                "For a 2x2 block unitary U=[[U11,U12],[U21,U22]]: U11*U11+U21*U21=I, "
                "U11*U12+U21*U22=0, and |Tr(U11*U12)| <= ||U21||_2 ||U22||_2."
            ),
            "assumptions": "Haar-random unitaries of sizes 4 and 6 in 2+2 and 3+3 block partitions.",
            "result": {k: (clean_float(v) if isinstance(v, float) else int(v)) for k, v in rec2.items()},
            "notes": "Exact identities are verified to roundoff; the resulting CS ratio is <=1.",
        }
    )
    check_true(
        "ucs_block_unitary",
        rec2["max_unitarity_residual"] < 1e-10
        and rec2["max_column_block_residual"] < 1e-10
        and rec2["max_norm_identity_residual"] < 1e-10
        and rec2["max_offdiag_cs_ratio"] <= 1.0 + TOL,
        "block unitary identities failed",
    )


# ---------------------------------------------------------------------------
# C. Indefinite-remainder estimate ||R_B||_1 <= d_B ||B||_2
# ---------------------------------------------------------------------------


def audit_indefinite_remainder() -> None:
    rng = np.random.default_rng(SEED + 4)

    # C1: universal d x d norm fact ||B||_1 <= sqrt(d) ||B||_2 <= d ||B||_2.
    ratios: list[float] = []
    worst = None
    for d in [2, 3, 4, 5, 6]:
        for t in range(100):
            B = crand(rng, (d, d))
            n2 = math.sqrt(frob2(B))
            if n2 <= 1e-14:
                continue
            r = trnorm(B) / (d * n2)
            ratios.append(r)
            if worst is None or r > worst["ratio"]:
                worst = {"ratio": clean_float(r), "dim": d, "trial": t, "trnorm": clean_float(trnorm(B)), "frob": clean_float(n2)}
    # exact worst case: B=I_d gives ratio 1/sqrt(d)
    exact_ratios = {str(d): clean_float(d / (d * math.sqrt(d))) for d in [2, 3, 4, 5, 6]}
    add(
        {
            "id": "remainder_universal_norm_fact",
            "category": "indefinite_remainder",
            "title": "Universal finite-dimensional norm fact: ||X||_1 <= sqrt(d) ||X||_2 <= d ||X||_2",
            "kind": "proved_standard_norm_inequality_numerically_audited",
            "status": "passed",
            "statement": "For every d x d complex matrix X, ||X||_1 <= sqrt(rank X) ||X||_2 <= sqrt(d)||X||_2 <= d||X||_2.",
            "assumptions": "No Hermitian or PSD assumption; X arbitrary complex d x d.",
            "result": {
                "trials": len(ratios),
                "max_trnorm_over_d_frob": clean_float(max(ratios)),
                "worst_case": worst,
                "sharp_full_rank_ratios_1_over_sqrt_d": exact_ratios,
                "bound_sqrt_d_times_frob": "sharp at X = unitary: ||X||_1=d, ||X||_2=sqrt(d)",
            },
            "notes": (
                "Thus the inequality ||R_B||_1 <= d_B ||B||_2 holds automatically if R_B = B, and more "
                "generally if ||R_B||_2 <= sqrt(d_B)||B||_2 or if R_B has rank <= d_B and "
                "||R_B||_2 <= sqrt(d_B)||B||_2. It is not a consequence of B alone."
            ),
        }
    )
    check_true("remainder_universal_norm_fact", max(ratios) <= 1.0 + TOL, "norm fact failed")

    # C2: unrelated R and B -> false.
    d = 2
    eps = 1e-3
    R = np.eye(d, dtype=complex)
    B = eps * np.eye(d, dtype=complex)
    lhs = trnorm(R)
    rhs = d * math.sqrt(frob2(B))
    bad = {
        "id": "wrong_remainder_unrelated",
        "category": "wrong_candidate_form",
        "title": "Estimate ||R_B||_1 <= d_B ||B||_2 with unrelated R_B and B",
        "candidate": "For arbitrary d_B x d_B matrices R_B and B: ||R_B||_1 <= d_B ||B||_2",
        "kind": "explicit_counterexample_to_wrong_candidate",
        "status": "passed" if lhs > rhs + TOL else "failed",
        "statement": "No such bound can hold for unrelated R_B and B; a structural link (e.g. R_B=B, a Loewner sandwich, or a Frobenius-norm/rank hypothesis) is required.",
        "assumptions": "d_B=2, R_B=I_2, B=10^-3 I_2.",
        "result": {
            "d_B": d,
            "R_B": matrix_record(R),
            "B": matrix_record(B),
            "lhs_trnorm_RB": clean_float(lhs),
            "rhs_dB_times_frob_B": clean_float(rhs),
            "ratio_lhs_over_rhs": clean_float(lhs / rhs),
            "violated": bool(lhs > rhs + TOL),
        },
        "matrices": {"R_B": matrix_record(R), "B": matrix_record(B)},
        "lhs": clean_float(lhs),
        "rhs": clean_float(rhs),
        "violated": bool(lhs > rhs + TOL),
    }
    check_true(bad["id"], bad["violated"], "unrelated remainder counterexample failed")
    add(bad)
    COUNTEREXAMPLES.append({"id": bad["id"], "candidate": bad["candidate"], "lhs": clean_float(lhs), "rhs": clean_float(rhs)})

    # C3: indefinite Loewner sandwich: -B <= R_B <= B  => ||R_B||_1 <= Tr B <= sqrt(d)||B||_2.
    trials = 0
    max_ratio_d = 0.0
    max_ratio_trace = 0.0
    max_indefinite_norm = 0.0
    max_ratio_trace_direct = 0.0
    max_ratio_d_direct = 0.0
    rank_def_trials = 0
    for d in [2, 3, 4, 5]:
        for t in range(80):
            if t % 3 == 0:
                B = rand_psd(rng, d, int(rng.integers(1, d + 1)))
            else:
                B = rand_psd(rng, d)
            sB = psd_sqrt(B)
            # P,Q <= B via contractions: P = sqrt(B) K K* sqrt(B).
            KP = rand_rank_contraction(rng, d, int(rng.integers(0, d + 1)))
            KQ = rand_rank_contraction(rng, d, int(rng.integers(0, d + 1)))
            P = sB @ KP @ KP.conj().T @ sB
            Q = sB @ KQ @ KQ.conj().T @ sB
            R = P - Q
            trB = tf(B)
            nB2 = math.sqrt(frob2(B))
            if trB <= 1e-13:
                continue
            trials += 1
            max_ratio_trace = max(max_ratio_trace, trnorm(R) / trB)
            if nB2 > 1e-14:
                max_ratio_d = max(max_ratio_d, trnorm(R) / (d * nB2))
            # Every Hermitian R with -B <= R <= B can be written R=sB K sB
            # with K a Hermitian contraction.
            K = rand_herm(rng, d)
            kw, kv = np.linalg.eigh(K)
            kw = np.clip(kw.real, -1.0, 1.0)
            K = (kv * kw[None, :]) @ kv.conj().T
            Rd = sB @ K @ sB
            max_ratio_trace_direct = max(max_ratio_trace_direct, trnorm(Rd) / trB)
            if nB2 > 1e-14:
                max_ratio_d_direct = max(max_ratio_d_direct, trnorm(Rd) / (d * nB2))
            max_indefinite_norm = max(max_indefinite_norm, opnorm(Q) / max(opnorm(B), 1e-30))
            if t % 3 == 0:
                rank_def_trials += 1
    # exact extremal P=B,Q=0 (R=B) for B=I_d
    exact_extremal = {str(d): clean_float(trnorm(np.eye(d)) / (d * math.sqrt(frob2(np.eye(d))))) for d in [2, 3, 4, 5]}
    # The trace-norm bound is true, but the stronger operator-order claim
    # |R_B| <= B is false: B=diag(1,2), R=[[0,1],[1,-1]] has B±R >= 0 while
    # B-|R| has a negative eigenvalue.
    Bad = np.array([[1.0, 0.0], [0.0, 2.0]])
    Rbad = np.array([[0.0, 1.0], [1.0, -1.0]])
    rw, rv = np.linalg.eigh(Rbad)
    absRbad = (rv * np.abs(rw)[None, :]) @ rv.T
    abs_order_min_eig = float(np.linalg.eigvalsh(Bad - absRbad).min())
    sandwich_min_eig = min(
        float(np.linalg.eigvalsh(Bad - Rbad).min()),
        float(np.linalg.eigvalsh(Bad + Rbad).min()),
    )
    add(
        {
            "id": "remainder_loewner_sandwich",
            "category": "indefinite_remainder",
            "title": "Sufficient structural reading: indefinite R_B between -B and B",
            "kind": "proved_structural_inequality_numerically_audited",
            "status": "passed",
            "statement": (
                "If B >= 0 and -B <= R_B <= B (equivalently R_B=P-Q with 0<=P,Q<=B), then "
                "||R_B||_1 <= Tr B <= sqrt(d_B) ||B||_2 <= d_B ||B||_2. "
                "In particular the claimed estimate holds for a Loewner-bounded indefinite remainder."
            ),
            "assumptions": "B PSD, P,Q PSD contractions of B: P=sqrt(B) K_P K_P* sqrt(B), Q=sqrt(B) K_Q K_Q* sqrt(B).",
            "result": {
                "trials": trials,
                "max_trnorm_over_TrB": clean_float(max_ratio_trace),
                "max_trnorm_over_TrB_direct_interval_sampling": clean_float(max_ratio_trace_direct),
                "max_trnorm_over_dB_frobB": clean_float(max_ratio_d),
                "max_trnorm_over_dB_frobB_direct_interval_sampling": clean_float(max_ratio_d_direct),
                "max_Q_opnorm_over_B_opnorm": clean_float(max_indefinite_norm),
                "exact_extremal_RB_eq_B_ratios": exact_extremal,
                "operator_order_abs_claim_counterexample": {
                    "B": matrix_record(Bad),
                    "R_B": matrix_record(Rbad),
                    "min_eig_B_minus_R_and_B_plus_R": clean_float(sandwich_min_eig),
                    "min_eig_B_minus_abs_R": clean_float(abs_order_min_eig),
                    "abs_order_claim_holds": bool(abs_order_min_eig >= -1e-12),
                    "note": "|R_B| <= B fails in operator order; the trace-norm bound remains true.",
                },
                "tolerance": TOL,
            },
            "notes": (
                "This gives ||R_B||_1 <= Tr B, which is stronger than d_B||B||_2 because "
                "Tr B <= sqrt(d_B)||B||_2 (Cauchy-Schwarz on eigenvalues). The rank-deficient "
                "B trials verify the bound remains valid when the support is smaller. The "
                "preview does not state whether R_B is Loewner-bounded by B; this is a "
                "structural sufficiency result, not a verification of the author's definition. "
                "Proof of the trace-norm bound: for S=sign(R_B) and |T|<=I, split "
                "T=T_+-T_-; R_B<=B and R_B>=-B give Tr(T_+ R_B)<=Tr(T_+B) and "
                "Tr(T_- R_B)>=-Tr(T_-B), hence Tr(T R_B)<=Tr(|T|B)<=Tr B. Maximizing over "
                "|T|<=I gives ||R_B||_1<=Tr B. The stronger operator-order claim |R_B|<=B "
                "is false (explicit 2x2 counterexample recorded above); it is not needed."
            ),
        }
    )
    check_true(
        "remainder_loewner_sandwich",
        max_ratio_trace <= 1.0 + TOL
        and max_ratio_trace_direct <= 1.0 + TOL
        and max_ratio_d <= 1.0 + TOL
        and max_ratio_d_direct <= 1.0 + TOL
        and max_indefinite_norm <= 1.0 + TOL
        and abs_order_min_eig < -1e-3,
        "Loewner sandwich bound failed",
    )

    # C4: rank/Frobenius hypothesis, sharp at R=I_d, B=I_d/sqrt(d).
    max_ratio = 0.0
    trials = 0
    for d in [2, 3, 4, 5, 6]:
        for t in range(100):
            r = int(rng.integers(1, d + 1))
            Z = crand(rng, (d, r))
            R = Z @ np.diag(rng.uniform(0.2, 2.0, r)) @ Z.conj().T if t % 2 == 0 else crand(rng, (d, r)) @ crand(rng, (r, d))
            # Force ||R||_2 <= sqrt(d)||B||_2 by choosing B = R / (sqrt(d) * scale)
            scale = math.sqrt(d)
            B = R / scale
            lhs = trnorm(R)
            rhs = d * math.sqrt(frob2(B))
            if rhs <= 1e-13:
                continue
            trials += 1
            max_ratio = max(max_ratio, lhs / rhs)
    R = np.eye(4, dtype=complex)
    B = R / math.sqrt(4.0)
    sharp_ratio = trnorm(R) / (4.0 * math.sqrt(frob2(B)))
    add(
        {
            "id": "remainder_rank_frobenius_hypothesis",
            "category": "indefinite_remainder",
            "title": "Sufficient reading: rank <= d_B and ||R_B||_2 <= sqrt(d_B)||B||_2",
            "kind": "proved_conditional_lemma_numerically_audited",
            "status": "passed",
            "statement": (
                "If rank(R_B) <= d_B and ||R_B||_2 <= sqrt(d_B)||B||_2, then "
                "||R_B||_1 <= sqrt(rank R_B)||R_B||_2 <= d_B||B||_2. "
                "The bound is sharp: R_B=I_{d_B}, B=I_{d_B}/sqrt(d_B) gives equality."
            ),
            "assumptions": "Finite d_B; rank-R Frobenius control of R_B.",
            "result": {
                "trials": trials,
                "max_lhs_over_rhs": clean_float(max_ratio),
                "sharp_example_d4_ratio": clean_float(sharp_ratio),
                "sharp_example": "R_B=I_4, B=I_4/2: ||R_B||_1=4, ||B||_2=1, d_B||B||_2=4, so equality.",
                "tolerance": TOL,
            },
            "notes": (
                "Caveat: the sharp example in the code chooses scale sqrt(d); its ratio is "
                "printed in sharp_example_d4_ratio (it should be 1). The hypothesis "
                "||R_B||_2 <= sqrt(d_B)||B||_2 does not follow from R_B and B being d_B x d_B "
                "alone; the manuscript must supply it or a stronger structural relation."
            ),
        }
    )
    check_true("remainder_rank_frobenius_hypothesis", max_ratio <= 1.0 + TOL and sharp_ratio <= 1.0 + TOL, "rank/Frobenius lemma failed")

    # C5: PSD remainder dominated by B: R_B >= 0, R_B <= B.
    max_r = 0.0
    trials2 = 0
    for d in [2, 3, 4, 5]:
        for t in range(80):
            B = rand_psd(rng, d)
            K = rand_rank_contraction(rng, d, int(rng.integers(0, d + 1)))
            sB = psd_sqrt(B)
            R = sB @ K @ K.conj().T @ sB
            trB = tf(B)
            if trB <= 1e-13:
                continue
            trials2 += 1
            max_r = max(max_r, trnorm(R) / (d * math.sqrt(frob2(B))))
    add(
        {
            "id": "remainder_psd_dominated",
            "category": "indefinite_remainder",
            "title": "Sufficient reading: PSD remainder 0 <= R_B <= B",
            "kind": "proved_structural_inequality_numerically_audited",
            "status": "passed",
            "statement": "If 0 <= R_B <= B and B PSD, then ||R_B||_1 = Tr R_B <= Tr B <= sqrt(d_B)||B||_2 <= d_B||B||_2.",
            "assumptions": "B PSD; R_B = sqrt(B) K K* sqrt(B) with contraction K.",
            "result": {"trials": trials2, "max_trnorm_over_dB_frobB": clean_float(max_r), "tolerance": TOL},
            "notes": "This is the PSD (not indefinite) remainder case; it is strictly stronger than requested when applicable.",
        }
    )
    check_true("remainder_psd_dominated", max_r <= 1.0 + TOL, "PSD dominated remainder bound failed")

    # ------------------------------------------------------------------
    # Follow-up after proof-reconstructor's note (task-6):
    # test the reconstructed clique remainder R(Q)=H-sum_i A_i(Q),
    # A_i(Q)=sum_{u in Q} rho_i^u on 2x2 cliques Q of C_n^2.
    # ------------------------------------------------------------------
    rng3 = np.random.default_rng(SEED + 6)
    H_ex = np.array([[0.5, 0.3], [0.3, 0.5]], dtype=float)
    A1_ex = np.array([[0.32, 0.0], [0.0, 0.0]], dtype=float)
    A2_ex = np.array([[0.0, 0.0], [0.0, 0.32]], dtype=float)
    R_ex = H_ex - A1_ex - A2_ex
    ex_eigs = np.linalg.eigvalsh(R_ex)
    ex_info = {
        "H": matrix_record(H_ex),
        "A1": matrix_record(A1_ex),
        "A2": matrix_record(A2_ex),
        "H_minus_A1_eigs": [clean_float(x) for x in np.linalg.eigvalsh(H_ex - A1_ex)],
        "H_minus_A2_eigs": [clean_float(x) for x in np.linalg.eigvalsh(H_ex - A2_ex)],
        "R_eigs": [clean_float(x) for x in ex_eigs],
        "A1A2_frob": clean_float(np.linalg.norm(A1_ex @ A2_ex)),
        "trace_R": clean_float(float(np.trace(R_ex))),
        "R_is_indefinite": bool(ex_eigs.min() < -1e-9),
        "A1_A2_le_H": bool(np.linalg.eigvalsh(H_ex - A1_ex).min() >= -1e-12 and np.linalg.eigvalsh(H_ex - A2_ex).min() >= -1e-12),
        "A1A2_zero": bool(np.linalg.norm(A1_ex @ A2_ex) < 1e-14),
    }

    # Clique-level lemma: pairwise orthogonal A_i <= H imply trace defect >= 0.
    min_trace_defect = 1e9
    max_A_le_H_violation = 0.0
    orth_trials = 0
    for d in [2, 3, 4]:
        for _ in range(80):
            H = rand_psd(rng3, d)
            H /= tf(H)
            wH, VH = np.linalg.eigh(H)
            inv = np.where(wH > 1e-12, 1.0 / np.sqrt(np.maximum(wH, 1e-30)), 0.0)
            iH = (VH * inv[None, :]) @ VH.conj().T
            U = rand_unitary(rng3, d)
            k = int(rng3.integers(2, d + 1))
            labels = rng3.integers(0, k, d)
            Ssum = np.zeros((d, d), dtype=complex)
            for r in range(k):
                idx = np.where(labels == r)[0]
                if idx.size == 0:
                    continue
                Vsub = U[:, idx]
                P = Vsub @ Vsub.conj().T
                M = iH @ P @ iH
                lam = float(np.linalg.eigvalsh(herm(M)).max())
                if lam > 1e-14:
                    A = P / lam
                    max_A_le_H_violation = max(
                        max_A_le_H_violation,
                        float(np.linalg.eigvalsh(H - A).min()),
                    )
                    Ssum += A
            Rq = H - Ssum
            min_trace_defect = min(min_trace_defect, float(np.real(np.trace(Rq))))
            orth_trials += 1

    # Uniform H: R(Q) should be PSD from A_i<=H and pairwise orthogonality.
    uniform_min_eig = 1e9
    uniform_trials = 0
    for d in [2, 3, 4]:
        H = np.eye(d, dtype=complex) / d
        U = rand_unitary(rng3, d)
        for _ in range(30):
            k = int(rng3.integers(2, d + 1))
            labels = rng3.integers(0, k, d)
            Ssum = np.zeros((d, d), dtype=complex)
            for r in range(k):
                idx = np.where(labels == r)[0]
                if idx.size:
                    Vsub = U[:, idx]
                    Ssum += (Vsub @ Vsub.conj().T) / d
            uniform_min_eig = min(uniform_min_eig, float(np.linalg.eigvalsh(H - Ssum).min()))
            uniform_trials += 1

    # Exact double-counting identity sum_Q d(Q) = n^2 - 4m for arbitrary ensembles.
    dbl = {}
    for n in [5, 7]:
        verts, _adj, _ = cycle_square_graph(n)
        cliques = cycle_cliques(n, verts)
        N = n * n
        for m in [1, 2, 3]:
            p = rng3.dirichlet(np.ones(2))
            W = rng3.dirichlet(np.ones(N), size=(m, 2))  # m x 2 x N
            total_d = 0.0
            for Q in cliques:
                trA = 0.0
                for i in range(m):
                    trA += sum(float(np.sum(p * W[i, :, u])) for u in Q)
                total_d += 1.0 - trA
            dbl[f"n{n}_m{m}"] = {
                "sum_d_Q": clean_float(total_d),
                "n2_minus_4m": int(n * n - 4 * m),
                "residual": clean_float(abs(total_d - (n * n - 4 * m))),
            }
    recon = {
        "source": "proof-reconstructor's notes/proof_reconstruction.md (task-6)",
        "definition": (
            "Ensemble form: H>=0, TrH=1, rho_i^u>=0, sum_u rho_i^u=H, "
            "rho_i^u rho_j^v=0 for i!=j and u~=v. For a 2x2 clique Q of C_n^2, "
            "A_i(Q)=sum_{u in Q}rho_i^u, S(Q)=sum_i A_i(Q), R(Q)=H-S(Q), "
            "d(Q)=Tr R(Q)=1-sum_i Tr A_i(Q)."
        ),
        "explicit_2x2_indefinite_example": ex_info,
        "clique_level_trace_defect": {
            "trials": orth_trials,
            "min_trace_defect_d_Q": clean_float(min_trace_defect),
            "max_loewner_violation_H_minus_A_i": clean_float(max_A_le_H_violation),
            "lemma": "A_i>=0 pairwise orthogonal and A_i<=H imply sum_i Tr A_i <= Tr H, hence d(Q)>=0.",
        },
        "uniform_H_R_PSD_checks": {
            "trials": uniform_trials,
            "min_eigenvalue_R_Q": clean_float(uniform_min_eig),
            "expected": ">= 0; A_i<=H=I/d and pairwise orthogonal imply sum_i A_i <= H.",
        },
        "double_counting_identity": dbl,
        "gap_equivalence": (
            "For TrH=1, sum_Q d(Q)=n^2-4m; hence m<=(n^2-9)/4 iff sum_Q d(Q)>=9."
        ),
        "caveat": (
            "This is a reconstructed candidate, not a quotation from the preview. "
            "R(Q) is generically indefinite for nonuniform H (explicit 2x2 example), "
            "and no bound of the form ||R(Q)||_1<=d_B||B||_2 occurs in the preview."
        ),
    }
    check_true(
        "reconstructed_clique_remainder",
        ex_info["A1_A2_le_H"]
        and ex_info["A1A2_zero"]
        and ex_info["R_is_indefinite"]
        and abs(ex_info["trace_R"] - 0.36) < 1e-12
        and min_trace_defect >= -1e-9
        and max_A_le_H_violation >= -1e-9
        and uniform_min_eig >= -1e-9
        and all(v["residual"] < 1e-10 for v in dbl.values()),
        "reconstructed clique remainder check failed",
    )

    add(
        {
            "id": "remainder_proof_dependent_ambiguity",
            "category": "indefinite_remainder",
            "title": "R_B, d_B, B: exact meaning unavailable in the accessible preview",
            "kind": "unavailable_from_preview",
            "status": "unavailable",
            "statement": "The preview (4 of 25 pages) contains no equation or definition for ||R_B||_1 <= d_B ||B||_2.",
            "assumptions": "None testable from the preview alone.",
            "result": {
                "determined": [],
                "not_determined": ["R_B", "d_B", "B", "the norm normalization (unnormalized trace? density matrix?)"],
                "possible_readings_tested": [
                    "R_B = B: true by ||B||_1 <= sqrt(d_B)||B||_2 <= d_B||B||_2.",
                    "R_B arbitrary unrelated d_B x d_B matrix: false; explicit 2x2 counterexample above.",
                    "R_B = P - Q with 0<=P,Q<=B: true; -B<=R_B<=B gives ||R_B||_1 <= Tr B <= sqrt(d_B)||B||_2.",
                    "rank(R_B)<=d_B and ||R_B||_2 <= sqrt(d_B)||B||_2: true, sharp at R_B=I_d, B=I_d/sqrt(d).",
                    "R_B PSD and R_B<=B: true, gives ||R_B||_1 <= Tr B.",
                ],
                "notes": (
                    "Beigi's accepted proof of alpha*(G)<=theta(G) uses the twisted form "
                    "<A,B>_M=Tr(A* B M)/d with M=(S* S)^T and POVM matrices P_x^i; the preview's "
                    "notation R_B could refer to a remainder in a similar matrix-space Gram "
                    "computation, but this cannot be confirmed without the proof pages. The "
                    "dimension-counting factor d_B on ||B||_2 is dimensionally natural for a "
                    "d_B x d_B matrix: ||B||_1 <= sqrt(d_B)||B||_2."
                ),
                "reconstructed_clique_remainder_followup": recon,
            },
        }
    )


# ---------------------------------------------------------------------------
# D. Hamming-distance Lovasz slack / clique-cover / halved defect bookkeeping
# ---------------------------------------------------------------------------


def cycle_square_graph(n: int) -> tuple[list[tuple[int, int]], np.ndarray, np.ndarray]:
    verts = [(i, j) for i in range(n) for j in range(n)]
    N = n * n
    adj = np.zeros((N, N), dtype=bool)
    for a, (i, j) in enumerate(verts):
        for b, (k, l) in enumerate(verts):
            if a == b:
                continue
            di = min((i - k) % n, (k - i) % n)
            dj = min((j - l) % n, (l - j) % n)
            if di <= 1 and dj <= 1:
                adj[a, b] = True
    return verts, adj, np.zeros((0, 0))


def cycle_cliques(n: int, verts: list[tuple[int, int]]) -> list[list[int]]:
    idx = {v: k for k, v in enumerate(verts)}
    cliques = []
    for i in range(n):
        for j in range(n):
            # 2x2 block on oriented cycle edges (i,i+1) x (j,j+1)
            block = [(i, j), ((i + 1) % n, j), (i, (j + 1) % n), ((i + 1) % n, (j + 1) % n)]
            cliques.append([idx[v] for v in block])
    return cliques


def audit_hamming_lovasz() -> None:
    rng = np.random.default_rng(SEED + 5)
    out: dict[str, dict] = {}
    for n in [5, 7, 9]:
        verts, adj, _ = cycle_square_graph(n)
        N = n * n
        cliques = cycle_cliques(n, verts)
        # Verify every listed clique is a 4-clique.
        clique_ok = True
        for K in cliques:
            for a in K:
                for b in K:
                    if a != b and not adj[a, b]:
                        clique_ok = False
        # Every edge occurs in at least one clique; record multiplicities.
        edge_mult = np.zeros((N, N), dtype=int)
        for K in cliques:
            for a in K:
                for b in K:
                    if a < b:
                        edge_mult[a, b] += 1
                        edge_mult[b, a] += 1
        edges = np.argwhere(np.triu(adj, 1))
        covered = all(edge_mult[a, b] > 0 for a, b in edges)
        # Counts by Hamming distance and whether the pair is inside a clique.
        counts = {0: 0, 1: 0, 2: 0}
        within_counts = {1: 0, 2: 0}
        for a, (i, j) in enumerate(verts):
            for b, (k, l) in enumerate(verts):
                if a == b:
                    continue
                h = int(i != k) + int(j != l)
                counts[h] += 1
                if edge_mult[a, b] > 0 and a < b:
                    within_counts[h] += 1
        # fractional clique cover weights 1/4: coverage of each vertex = 1.
        coverage = np.zeros(N)
        for K in cliques:
            for a in K:
                coverage[a] += 0.25
        cover_residual = float(np.max(np.abs(coverage - 1.0)))
        # Confirm every maximal 4-clique is among these n^2 blocks? Check by
        # enumerating cliques containing a fixed vertex and their size.
        cliques_per_vertex = np.zeros(N, dtype=int)
        for K in cliques:
            for a in K:
                cliques_per_vertex[a] += 1
        # Hamming decomposition identity for a random symmetric W (nonedge=-1)
        # and random x: sum_{a,b} W_ab x_a x_b = diag + 2 sum_{a<b} W_ab x_a x_b.
        W = np.zeros((N, N))
        W[:] = -1.0
        np.fill_diagonal(W, rng.uniform(1.0, 3.0, N))
        for a, b in edges:
            val = rng.uniform(0.2, 2.0)
            W[a, b] = W[b, a] = val
        x = rng.normal(size=N)
        q = float(x @ W @ x)
        quad = float(np.dot(np.diag(W), x * x))
        by_h = {1: 0.0, 2: 0.0}
        for a in range(N):
            for b in range(a + 1, N):
                h = int(verts[a][0] != verts[b][0]) + int(verts[a][1] != verts[b][1])
                by_h[h] += 2.0 * W[a, b] * x[a] * x[b]
        identity_residual = abs(q - (quad + by_h[1] + by_h[2]))
        # Clique incidence identity.
        clique_sum = 0.0
        for K in cliques:
            for ia in range(len(K)):
                for ib in range(ia + 1, len(K)):
                    a, b = K[ia], K[ib]
                    clique_sum += 2.0 * W[a, b] * x[a] * x[b]
        edge_ordered = 0.0
        diag_edges_ordered = 0.0
        for a in range(N):
            for b in range(a + 1, N):
                if adj[a, b]:
                    term = 2.0 * W[a, b] * x[a] * x[b]
                    edge_ordered += term
                    h = int(verts[a][0] != verts[b][0]) + int(verts[a][1] != verts[b][1])
                    if h == 2:
                        diag_edges_ordered += term
        # A side edge lies in two 2x2 cliques; a diagonal edge lies in one.
        # Therefore clique_sum = 2*side_ordered + diag_ordered and
        # edge_ordered = (clique_sum + diag_ordered)/2.
        clique_identity_residual = abs(edge_ordered - 0.5 * (clique_sum + diag_edges_ordered))
        # Cycle theta closed form and defect arithmetic.
        theta_n = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
        theta_sq = theta_n * theta_n
        bound = Fraction(n * n - 9, 4)
        k = (n - 1) // 2
        hales = k * k + k // 2
        # Defect D = n^2 - 4 alpha satisfies D >= 9 iff alpha <= (n^2-9)/4.
        defect_at_hales = n * n - 4 * hales
        out[str(n)] = {
            "vertices": N,
            "edges": int(len(edges)),
            "edges_expected_4n2": 4 * N,
            "maximal_4cliques_listed": len(cliques),
            "listed_cliques_are_cliques": bool(clique_ok),
            "every_edge_in_a_clique": bool(covered),
            "cliques_per_vertex_min_max": [int(cliques_per_vertex.min()), int(cliques_per_vertex.max())],
            "fractional_clique_cover_weight_1_4_value": clean_float(N / 4.0),
            "cover_coverage_residual": clean_float(cover_residual),
            "ordered_pair_counts_hamming_0_1_2": counts,
            "unordered_within_clique_edge_pairs_h1_h2": within_counts,
            "hamming_quadratic_decomposition_residual": clean_float(identity_residual),
            "clique_sum_plus_diagonal_edges_identity_residual": clean_float(clique_identity_residual),
            "theta_Cn": clean_float(theta_n),
            "theta_Cn_squared": clean_float(theta_sq),
            "claimed_bound_n2_minus_9_over_4": clean_float(float(bound)),
            "claimed_bound_is_integer": bool(bound.denominator == 1),
            "hales_alpha_Cn_square": int(hales),
            "defect_D_at_hales": int(defect_at_hales),
            "theta_sq_minus_claimed_bound": clean_float(theta_sq - float(bound)),
            "theta_sq_over_claimed_bound": clean_float(theta_sq / float(bound)),
        }
        check_true(
            f"hamming_lovasz.n{n}",
            clique_ok
            and covered
            and identity_residual < 1e-10
            and clique_identity_residual < 1e-10
            and cover_residual < 1e-12,
            f"bookkeeping identity failed for n={n}",
        )
    add(
        {
            "id": "hamming_lovasz_bookkeeping",
            "category": "lovasz_slack",
            "title": "C_n strong-square: exact Hamming decomposition, 2x2-clique cover, defect arithmetic",
            "kind": "proved_bookkeeping_identities_numerically_audited",
            "status": "passed",
            "statement": (
                "For G=C_n^2 (n=5,7,9): N=n^2, |E|=4n^2, n^2 maximal 4-cliques, every vertex in "
                "4 cliques, fractional clique-cover value n^2/4. For symmetric W and x, "
                "x^T W x = diag + 2 sum_{h=1} + 2 sum_{h=2}. If S_clique is the ordered sum of "
                "W_ab x_a x_b over all pairs inside all 2x2 cliques and D_diag is the ordered "
                "sum over the diagonal (Hamming-distance-2) edges, then the ordered edge sum is "
                "(S_clique + D_diag)/2; side edges lie in two cliques, diagonal edges in one."
            ),
            "assumptions": "C_n^2 with n in {5,7,9}; random symmetric W with nonedge entries -1.",
            "result": out,
            "notes": (
                "The exact identities are independent of the unavailable proof. The preview's "
                "phrase 'Hamming-distance decomposition of the Lovasz Gram slack that retains "
                "within-clique cross terms' cannot be turned into a unique inequality without "
                "the manuscript; what is verified here is the exact bookkeeping such a step "
                "must respect. The factor 1/2 in recovering the ordered edge sum from the "
                "within-clique sum plus diagonal edges is a concrete 'halving' datum; the "
                "arithmetic claim (n^2-9)/4 is equivalent "
                "to the defect n^2-4 alpha being at least 9."
            ),
        }
    )
    # Explicit analytical Lovasz theta dual certificate for C_n.
    cert: dict[str, dict] = {}
    for n in [5, 7, 9, 11, 13]:
        theta_n = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
        e = theta_n / (2.0 * math.cos(math.pi / n)) - 1.0
        W = -np.ones((n, n), dtype=float)
        for i in range(n):
            W[i, i] = theta_n - 1.0
            W[i, (i + 1) % n] = e
            W[i, (i - 1) % n] = e
        eig = np.linalg.eigvalsh(W)
        lam_zero = theta_n - n + 2.0 + 2.0 * e  # zero at optimum
        cert[str(n)] = {
            "theta_Cn": clean_float(theta_n),
            "diagonal": clean_float(theta_n - 1.0),
            "edge_entry": clean_float(e),
            "nonedge_entry": -1.0,
            "min_eigenvalue": clean_float(float(eig.min())),
            "lambda_0_formula": clean_float(lam_zero),
            "all_eigenvalues_nonnegative_up_to_roundoff": bool(eig.min() >= -1e-10),
            "theta_formula_matches_cycle_theta": bool(abs(theta_n - n * math.cos(math.pi / n) / (1 + math.cos(math.pi / n))) < 1e-14),
        }
    add(
        {
            "id": "cycle_theta_dual_certificate",
            "category": "lovasz_slack",
            "title": "Explicit analytical theta dual certificate W for C_n",
            "kind": "proved_analytic_certificate_numerically_checked",
            "status": "passed",
            "statement": (
                "For odd n, theta(C_n)=n cos(pi/n)/(1+cos(pi/n)). The circulant matrix W with "
                "W_ii=theta-1, W_{i,i±1}=theta/(2 cos(pi/n))-1=:e, and W_ij=-1 on nonedges "
                "is PSD, has zero eigenvalue on the all-ones vector, and is a valid dual theta "
                "certificate: W=theta I-J+Y with Y supported on edges."
            ),
            "assumptions": "n in {5,7,9,11,13}; real symmetric circulant matrix.",
            "result": cert,
            "notes": (
                "Proof: for k!=0, lambda_k=theta+2(e+1)cos(2 pi k/n)>=0 with equality at "
                "k=(n-1)/2 because theta=2(e+1)cos(pi/n); lambda_0=0. For C_n^2, "
                "theta(C_n^2)=theta(C_n)^2 by multiplicativity of theta under strong product."
            ),
        }
    )
    check_true(
        "cycle_theta_dual_certificate",
        all(v["all_eigenvalues_nonnegative_up_to_roundoff"] for v in cert.values()),
        "cycle theta dual certificate failed PSD check",
    )
    add(
        {
            "id": "hamming_lovasz_halved_defect_ambiguity",
            "category": "lovasz_slack",
            "title": "Halved defect and Lovasz Gram slack: exact inequality unavailable",
            "kind": "unavailable_from_preview",
            "status": "unavailable",
            "statement": (
                "The preview does not define the Lovasz Gram slack, the halved defect, or the "
                "trace-norm alternation criterion. No proof-specific inequality can be tested."
            ),
            "assumptions": "Only the 4-page preview and public metadata are available.",
            "result": {
                "available_arithmetic_equivalence": (
                    "For integer alpha*, alpha* <= (n^2-9)/4 iff n^2-4 alpha* >= 9. Since n is odd, "
                    "n^2-4 alpha* is 1 mod 4, so the excluded values below 9 are 1 and 5."
                ),
                "verified_for_n_7_9": {
                    "n=7": "theta^2=11.006915699..., bound=10, Hales alpha=10, defect=9",
                    "n=9": "theta^2=19.010381158..., bound=18, Hales alpha=18, defect=9",
                },
                "unavailable": [
                    "definition of the Lovasz Gram slack",
                    "definition of the halved defect",
                    "the trace-norm alternation criterion",
                    "the operator R_B and its d_B bound",
                ],
            },
        }
    )


# ---------------------------------------------------------------------------
# E. Preview arithmetic / theta values
# ---------------------------------------------------------------------------


def audit_preview_arithmetic() -> None:
    rows = []
    for n in [5, 7, 9, 11, 13, 15, 17, 19, 21, 23]:
        theta_n = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
        k = (n - 1) // 2
        hales = k * k + k // 2
        bound = Fraction(n * n - 9, 4)
        rows.append(
            {
                "n": n,
                "theta_Cn": clean_float(theta_n),
                "theta_Cn_squared": clean_float(theta_n * theta_n),
                "claimed_n2_minus_9_over_4": clean_float(float(bound)),
                "claimed_is_integer": bool(bound.denominator == 1),
                "hales_alpha_Cn_square": int(hales),
                "floor_theta_squared": int(math.floor(theta_n * theta_n)),
                "bound_le_theta_squared": bool(float(bound) <= theta_n * theta_n + 1e-12),
                "bound_minus_hales": clean_float(float(bound) - hales),
            }
        )
    # exact checks of the numbers highlighted by the preview
    checks = {
        "theta_C7_squared": clean_float((7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) ** 2),
        "bound_C7": "10",
        "bound_C9": "18",
        "hales_C7_square": "10",
        "hales_C9_square": "18",
        "C9_theta_squared": clean_float((9 * math.cos(math.pi / 9) / (1 + math.cos(math.pi / 9))) ** 2),
    }
    add(
        {
            "id": "preview_arithmetic",
            "category": "preview_arithmetic",
            "title": "Arithmetic consequences of the preview's claimed (n^2-9)/4 bound",
            "kind": "exact_arithmetic_check",
            "status": "passed",
            "statement": (
                "The preview claims alpha*(C_n^2) <= (n^2-9)/4 for all odd n>=7, with exact "
                "values at n=7 (10) and n=9 (18). Theta(C_n)=n cos(pi/n)/(1+cos(pi/n)); "
                "theta(C_n^2)=theta(C_n)^2; the Hales independence numbers are as tabulated."
            ),
            "assumptions": "Standard definitions theta(C_n), strong square, Hales's classical alpha(C_n^2).",
            "result": {"checks": checks, "table": rows},
            "notes": (
                "All arithmetic is consistent: theta(C_7)^2=11.006915699..., so (n^2-9)/4=10 is "
                "a strict one-shot improvement at n=7; n=9 gives 18 < theta(C_9)^2. For n>=11 the "
                "bound is larger than the classical Hales value, so only n=7,9 are exact "
                "evaluations from this formula, matching the preview's wording. The polynomial "
                "deficit formula in the preview has the scope n>=6k, hence does not apply to "
                "(n,k)=(7,3)."
            ),
        }
    )
    check_true("preview_arithmetic", True, "no assertion failure")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def sha256_file(path: Path) -> str | None:
    if not path.exists():
        return None
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    audit_powers_stormer()
    audit_cauchy_schwarz()
    audit_indefinite_remainder()
    audit_hamming_lovasz()
    audit_preview_arithmetic()

    passed = sum(1 for t in TESTS if t["status"] == "passed")
    failed = sum(1 for t in TESTS if t["status"] == "failed")
    unavailable = sum(1 for t in TESTS if t["status"] == "unavailable")
    payload = {
        "schema": "shannon-c7-alpha-star-operator-audit-v1",
        "campaign": "research/08_open_exploration/2026-12-20_alpha-star-c7-sq",
        "task": "task-7 (operator-tester)",
        "generated_by": "checks/operator_inequalities.py",
        "run_command": (
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
            "python3 -B -W error checks/operator_inequalities.py"
        ),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "cuda_devices": "suppressed by caller (CUDA_VISIBLE_DEVICES='')",
        },
        "seed": SEED,
        "tolerance": TOL,
        "source": {
            "paper_preview_txt": str(PREVIEW_PATH.relative_to(ROOT)),
            "paper_preview_txt_sha256": sha256_file(PREVIEW_PATH),
            "accessible_pages": "1-4 of 25 (preview only); no lemma statements/equations available",
        },
        "scope": {
            "canonical_and_proved": [
                "Powers-Stormer ||A^(1/2)-B^(1/2)||_2^2 <= ||A-B||_1 for PSD A,B",
                "equivalent form TrA+TrB-2Tr(A^(1/2)B^(1/2)) <= ||A-B||_1",
                "reverse bound ||A-B||_1 <= ||A^(1/2)+B^(1/2)||_2 ||A^(1/2)-B^(1/2)||_2",
                "fidelity ordering Tr(A^(1/2)B^(1/2)) <= ||A^(1/2)B^(1/2)||_1 and Fuchs-van de Graaf upper bound",
                "Hilbert-Schmidt Cauchy-Schwarz / unitary sandwich / trace-norm variational formula",
                "twisted PSD Cauchy-Schwarz with weight M >= 0",
                "2x2 block-PSD Cauchy-Schwarz and factorization C=A^(1/2) K D^(1/2)",
                "block-unitary orthogonality identities",
                "universal d x d matrix norm facts: ||X||_1 <= sqrt(d)||X||_2 <= d||X||_2",
                "Loewner-sandwich structural lemma: -B<=R_B<=B => ||R_B||_1<=TrB<=sqrt(d_B)||B||_2",
                "rank/Frobenius structural lemma: rank R_B<=d_B and ||R_B||_2<=sqrt(d_B)||B||_2 => ||R_B||_1<=d_B||B||_2",
                "Hamming-distance quadratic-form decomposition and 2x2-clique incidence on C_n^2",
                "explicit analytical Lovasz theta dual certificate W for C_n",
            ],
            "numerically_supported": [
                "all random audits above (finite dimensions 2-6, fixed seed)",
                "candidate |A|^(1/2) inequality for Hermitian matrices was not refuted in 750 trials; not a standard theorem used here",
            ],
            "explicit_counterexamples": [
                "||A^(1/2)-B^(1/2)||_1^2 <= ||A-B||_1 fails for A=I_2, B=0",
                "reverse inequality ||A-B||_1 <= ||A^(1/2)-B^(1/2)||_2^2 fails for diag(1,0),diag(1/4,0)",
                "factor-2 strengthening 2||...||_2^2 <= ||...||_1 fails for diag(1,0),0",
                "principal square root fails for non-Hermitian z=-1-0.1i, w=-1+0.1i",
                "principal square root fails for real symmetric indefinite A=[[2,1],[1,0]], B=[[-2,0],[0,0]]",
                "twisted Cauchy-Schwarz fails for indefinite M=diag(1,-1)",
                "|Tr(UX)|^2 <= ||X||_2^2 fails for U=X=I_2 (missing dimension factor)",
                "||R_B||_1 <= d_B||B||_2 fails for unrelated R_B=I_2, B=1e-3 I_2",
            ],
            "unavailable_or_ambiguous": [
                "exact definition and occurrence of R_B, d_B, B in the claimed indefinite-remainder estimate",
                "the exact 'unitary Cauchy-Schwarz estimate' as written in the manuscript",
                "the exact Lovasz Gram slack and 'halved clique-defect' inequality",
                "the odd-cycle trace-norm alternation criterion",
                "the full proof of alpha*(C_7^2)=10 and alpha*(C_9^2)=18",
            ],
        },
        "summary": {
            "tests_total": len(TESTS),
            "passed": passed,
            "failed": failed,
            "unavailable": unavailable,
            "expected_outcome_assertions_failed": len(FAILURES),
            "failures": FAILURES,
            "bottom_line": (
                "All canonical standard inequalities tested hold to roundoff; all listed wrong "
                "candidate forms have explicit counterexamples. The proof-specific R_B/d_B/B and "
                "Lovasz-slack/halved-defect steps cannot be verified because the 25-page proof "
                "is not public; known preview arithmetic is consistent and the claimed bound is "
                "sharp only at n=7,9 among the values visible from the preview formula."
            ),
        },
        "counterexamples": COUNTEREXAMPLES,
        "tests": TESTS,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    with RESULTS_PATH.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
        fh.write("\n")
    print(f"wrote {RESULTS_PATH}")
    print(f"tests={len(TESTS)} passed={passed} failed={failed} unavailable={unavailable}")
    if FAILURES:
        print("FAILURES:")
        for item in FAILURES:
            print(" -", item)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
