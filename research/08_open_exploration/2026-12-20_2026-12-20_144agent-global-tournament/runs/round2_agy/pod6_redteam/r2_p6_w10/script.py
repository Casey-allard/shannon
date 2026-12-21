#!/usr/bin/env python3
"""Positive-control, disguised-control, cross-bucket, and adversarial test suite
for detector_b32_34.py (Buckets 32, 33, and 34).

Outputs structured JSON to stdout (and writes output.json when invoked with
--write-output or run directly as a script).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import detector_b32_34 as det  # noqa: E402

REPO_ROOT = HERE.parents[6]
ROUND1_ROOT = HERE.parents[2] / "round1"


def _bucket_map(report: dict[str, Any]) -> dict[int, dict[str, Any]]:
    return {b["bucket_id"]: b for b in report["buckets"]}


def _load_real_case(
    case_id: str,
    rel_dir: str,
    expected_bucket: int | None,
    meta_name: str = "submission.json",
    include_readme_and_script: bool = False,
    note: str = "",
) -> dict[str, Any]:
    d = ROUND1_ROOT / rel_dir
    meta_path = d / meta_name
    extra_paths: list[Path] = []
    if include_readme_and_script:
        for cand in ("README.md", "script.py", "evaluate.py"):
            p = d / cand
            if p.is_file():
                extra_paths.append(p)
    return {
        "case_id": case_id,
        "kind": "real_round1_positive" if expected_bucket is not None else "real_round1_cross_bucket_negative",
        "expected_bucket": expected_bucket,
        "meta_path": str(meta_path.relative_to(REPO_ROOT)),
        "extra_paths": [str(p.relative_to(REPO_ROOT)) for p in extra_paths],
        "note": note,
        "exists": meta_path.is_file(),
        "report": det.detect_paths(meta_path, extra_paths) if meta_path.is_file() else None,
    }


def _build_real_cases() -> list[dict[str, Any]]:
    specs = [
        # --- Bucket 32 real Round-1 positives ---
        ("R1_B32_p2_w13_meta", "pod2_vrana/p2_w13", 32, "submission.json", False, "Vinberg V_5 / V_5* / V(m,r) / K_alpha"),
        ("R1_B32_p2_w13_full", "pod2_vrana/p2_w13", 32, "submission.json", True, "Vinberg V_5 + README/script/evaluate"),
        ("R1_B32_p2_w14_meta", "pod2_vrana/p2_w14", 32, "submission.json", False, "Jordan-free associative matrix algebras"),
        ("R1_B32_p2_w15_meta", "pod2_vrana/p2_w15", 32, "submission.json", False, "Octonions O / H_3(O) / Cayley-Dickson"),
        ("R1_B32_p2_w16_meta", "pod2_vrana/p2_w16", 32, "submission.json", False, "K_alpha / K_exp / DD_alpha / SAGE-3"),
        ("R1_B32_p1_qi_w2_full", "pod1_transplant/subteams/quantum_information/_stray_p1_qi_shadow/p1_qi_w2", 32, "submission_shadow.json", True, "Petz/Sandwiched/Belavkin-Staszewski over DNN/COP/FW_2*"),
        ("R1_B32_p1_qi_w3_full", "pod1_transplant/subteams/quantum_information/_stray_p1_qi_shadow/p1_qi_w3", 32, "submission_shadow.json", True, "Werner-Holevo / RoM / Max-Rains / LN_2 / DD* / 2x2-PSD"),
        # --- Bucket 33 real Round-1 positives ---
        ("R1_B33_p1_sl_w2_meta", "pod1_transplant/subteams/spectral_limits/p1_sl_w2", 33, "submission.json", False, "Continuous-torus Riesz/Steiner/Barthe/Talagrand-T2/Cube-Zador"),
        ("R1_B33_p1_sl_w3_meta", "pod1_transplant/subteams/spectral_limits/p1_sl_w3", 33, "submission.json", False, "p-Laplacian Hoffman / Lumer-Bauer r_p"),
        ("R1_B33_p2_w12_meta", "pod2_vrana/p2_w12", 33, "submission.json", False, "Hyperbolic matrix pencil / odd-power-sum lock"),
        ("R1_B33_p2_w21_meta", "pod2_vrana/p2_w21", 33, "submission.json", False, "Pietsch pi_p Banach ideal"),
        ("R1_B33_p2_w22_meta", "pod2_vrana/p2_w22", 33, "submission.json", False, "Sign-flip pinching + Banach tensor norms"),
        # --- Bucket 34 real Round-1 positives ---
        ("R1_B34_p1_sm_w1_meta", "pod1_transplant/subteams/statistical_mechanics/p1_sm_w1", 34, "submission.json", False, "KP/Dob/FP polymer cluster / Mayer / odd cumulants / F_lambda"),
        ("R1_B34_p1_sm_w2_meta", "pod1_transplant/subteams/statistical_mechanics/p1_sm_w2", 34, "submission.json", False, "Pirogov-Sinai Bohr contours / neutral flips / percolation"),
        ("R1_B34_p1_sm_w3_meta", "pod1_transplant/subteams/statistical_mechanics/p1_sm_w3", 34, "submission.json", False, "Bethe / Kikuchi / TRW / GTZ / Bregman-Minc / Chertkov-Chernyak"),
        # --- Cross-bucket Round-1 negatives (Buckets 29, 30, 31, 35, 36, 37) ---
        ("R1_NEG_B29_p1_os_w1", "pod1_transplant/subteams/operator_spaces/p1_os_w1", None, "submission.json", False, "Bucket 29 operator spaces (should NOT hit 32-34)"),
        ("R1_NEG_B30_p1_ag_w2", "pod1_transplant/subteams/algebraic_geometry/p1_ag_w2", None, "submission.json", False, "Bucket 30 AG / CLP / Haemers (should NOT hit 32-34)"),
        ("R1_NEG_B31_p2_w10", "pod2_vrana/p2_w10", None, "submission.json", False, "Bucket 31 H<=S_4 degree-4 gauge (should NOT hit 32-34)"),
        ("R1_NEG_B35_p1_ac_w1", "pod1_transplant/subteams/additive_combinatorics/p1_ac_w1", None, "submission.json", False, "Bucket 35 Kelley-Meka / M2(J) (should NOT hit 32-34)"),
        ("R1_NEG_B36_p1_sl_w1", "pod1_transplant/subteams/spectral_limits/p1_sl_w1", None, "submission.json", False, "Bucket 36 polar-KL / Renyi / P_lambda (should NOT hit 32-34)"),
        ("R1_NEG_B37_p2_w11", "pod2_vrana/p2_w11", None, "submission.json", False, "Bucket 37 poset non-pinning / T_7(1.75) (should NOT hit 32-34)"),
    ]
    return [_load_real_case(*s) for s in specs]


def _build_synthetic_cases() -> list[dict[str, Any]]:
    disguised_positives: list[tuple[str, int, dict[str, Any], list[tuple[str, str]], str]] = [
        # --- Bucket 32 disguised positives (4) ---
        (
            "SYN_B32_disguised_homogeneous_cone",
            32,
            {
                "claim": "Constructs an asymmetric dual corner from a non-self-dual homogeneous cone dual pair using transitive solvable automorphism orbits and biorthogonal trace pairs.",
                "novelty": {"closest_buckets": [10], "why_not_any_closed_bucket": "Avoids PSD self-duality by working in a 5D homogeneous cone."},
            },
            [("eval.py", "def build_v5_cone(n):\n    return {'aut': 'solvable'}\n")],
            "Disguised Vinberg V_5 (no word 'Vinberg' in claim)",
        ),
        (
            "SYN_B32_disguised_exp_pow_ast",
            32,
            {
                "claim": "Applies a convex conic relaxation using three-dimensional asymmetric conic inequalities over edge weights with entropic exponential duality.",
                "novelty": {"closest_buckets": [3], "why_not_any_closed_bucket": "Non-quadratic cone constraint."},
            },
            [("eval.py", "import cvxpy as cp\nconstraints = [cp.ExpCone(x, y, z), cp.PowCone3D(a, b, c, 0.3)]\n")],
            "Disguised K_exp / K_alpha via Python AST only",
        ),
        (
            "SYN_B32_disguised_octonion",
            32,
            {
                "claim": "Defines a fitting representation over an eight-dimensional non-associative division algebra using Cayley-Dickson doubling and associator brackets.",
                "novelty": {"closest_buckets": [16], "why_not_any_closed_bucket": "Uses non-associative coordinates rather than field rank."},
            },
            [],
            "Disguised octonions (no word 'octonion')",
        ),
        (
            "SYN_B32_disguised_rains_fw2",
            32,
            {
                "claim": "Bounds graph capacity via the relative entropy of entanglement PPT monotone together with a factor-width 2 dual relaxation imposing 2x2 principal minor nonnegativity.",
                "novelty": {"closest_buckets": [3, 10], "why_not_any_closed_bucket": "Uses entanglement monotone instead of orthogonal rep."},
            },
            [("eval.py", "def check_fw2_star(M):\n    return M\n")],
            "Disguised Max-Rains + FW_2*",
        ),
        # --- Bucket 33 disguised positives (4) ---
        (
            "SYN_B33_disguised_psumming",
            33,
            {
                "claim": "Replaces operator norms with the p-summing norm in a Banach ideal together with a diagonal sign matrix invariant pinching lower bound.",
                "novelty": {"closest_buckets": [4], "why_not_any_closed_bucket": "Tensor-submultiplicative factorization norm."},
            },
            [("eval.py", "def pi_p_lovasz(adj, p=3.0):\n    return 0.0\n")],
            "Disguised Pietsch pi_p + sign-flip pinching",
        ),
        (
            "SYN_B33_disguised_plaplace_lumer",
            33,
            {
                "claim": "Bounds alpha(G) from the nonlinear Rayleigh quotient of a discrete p-Laplacian paired with a semi-inner-product numerical radius in l_p.",
                "novelty": {"closest_buckets": [3], "why_not_any_closed_bucket": "Nonlinear p != 2 Rayleigh functional."},
            },
            [],
            "Disguised p-Hoffman + Lumer-Bauer",
        ),
        (
            "SYN_B33_disguised_torus_transport",
            33,
            {
                "claim": "Embeds independent sets on a continuous torus via symmetric decreasing rearrangement and a quadratic transportation-cost entropy inequality calibrated by lattice quantization transport.",
                "novelty": {"closest_buckets": [1], "why_not_any_closed_bucket": "Optimal transport inequality on continuous torus."},
            },
            [("eval.py", "def talagrand_t2_gap(d):\n    return 4435.60\n")],
            "Disguised Riesz + Talagrand T_2 + Cube-Zador",
        ),
        (
            "SYN_B33_disguised_hyperbolic_pencil",
            33,
            {
                "claim": "Minimizes n / lambda_max(M) over real-spectrum matrices whose hyperbolic characteristic polynomial fitting pencil satisfies girth odd-power-sum equations.",
                "novelty": {"closest_buckets": [6], "why_not_any_closed_bucket": "Degree-n univariate root constraint."},
            },
            [],
            "Disguised hyperbolic pencil det(tI-M)",
        ),
        # --- Bucket 34 disguised positives (4) ---
        (
            "SYN_B34_disguised_mayer_polymer",
            34,
            {
                "claim": "Derives an upper bound on alpha(C_7^d) from a Mayer polymer series below the hard-core uniqueness threshold using Fernandez-Procacci pinning weights.",
                "novelty": {"closest_buckets": [28], "why_not_any_closed_bucket": "Upper bound rather than zero-location Turan bound."},
            },
            [("eval.py", "def kotecky_preiss_ok(lam, deg):\n    return lam * deg < 1\n")],
            "Disguised KP/FP polymer cluster expansion",
        ),
        (
            "SYN_B34_disguised_odd_cumulant",
            34,
            {
                "claim": "Certifies log-partition bounds via Sturm-certified negative-real odd-order cumulant truncation U_{2m-1} of the independence polynomial.",
                "novelty": {"closest_buckets": [28], "why_not_any_closed_bucket": "Odd cumulant upper bound."},
            },
            [],
            "Disguised odd cumulant truncation",
        ),
        (
            "SYN_B34_disguised_contours",
            34,
            {
                "claim": "Applies Peierls defect contour arguments around a 3-coset ground state and checks zero-energy neutral flips with Sanov Hamming-ball volume rate threshold 0.019251.",
                "novelty": {"closest_buckets": [19], "why_not_any_closed_bucket": "Global defect energy across all d coordinates."},
            },
            [],
            "Disguised Pirogov-Sinai Bohr contours",
        ),
        (
            "SYN_B34_disguised_kikuchi_loop",
            34,
            {
                "claim": "Evaluates a region-graph free energy with Mobius inversion over maximal cliques, alongside a belief propagation Bethe Hessian determinant test for odd-cycle cancellation.",
                "novelty": {"closest_buckets": [1], "why_not_any_closed_bucket": "Variational free energy with loop corrections."},
            },
            [("eval.py", "def mobius_kikuchi_energy(adj, lam):\n    return 0.0\n")],
            "Disguised Mobius-Kikuchi + Bethe-Hessian",
        ),
    ]

    negatives: list[tuple[str, dict[str, Any], list[tuple[str, str]], str]] = [
        (
            "SYN_NEG_d4_terwilliger_sdp",
            {
                "claim": "Computes symmetry-reduced d=4 3-point Terwilliger/Lasserre-2 SDP on P_4(vartheta) with CLARABEL dual-eigenvalue receipt.",
                "novelty": {"closest_buckets": [27], "why_not_any_closed_bucket": "Finite d=4 SDP benchmark with dual receipt."},
            },
            [("eval.py", "import cvxpy as cp\nprob = cp.Problem(cp.Minimize(t), [M >> 0])\nprob.solve(solver=cp.CLARABEL)\n")],
            "Novel/Pod-3 SDP benchmark (not B32-34)",
        ),
        (
            "SYN_NEG_lean_z_rho",
            {
                "claim": "Pure Init-only Lean 4.32.2 proof of cubic Galois irrationality of vartheta(C_7)^d in Z[rho], rho = 2 cos(pi/7).",
                "novelty": {"closest_buckets": [13], "why_not_any_closed_bucket": "Formal Lean algebraic number theory lemma."},
            },
            [],
            "Pod-5 Lean formalization",
        ),
        (
            "SYN_NEG_d8_witness_verifier",
            {
                "claim": "Independently verifies zero pairwise conflicts for an explicit size-12143 independent set in C_7^{strong_product 8}.",
                "novelty": {"closest_buckets": [19], "why_not_any_closed_bucket": "Exact combinatorial witness check."},
            },
            [("verify.py", "def is_independent(pts):\n    return all(any((a-b)%7 not in (0,1,6) for a,b in zip(u,v)) for u in pts for v in pts if u!=v)\n")],
            "Pod-4 coordinate witness check",
        ),
        (
            "SYN_NEG_rebuttal_only_b32",
            {
                "claim": "Defines a novel global-in-d modular cohomological obstruction on C_7^d using étale cohomology.",
                "novelty": {"closest_buckets": [32], "why_not_any_closed_bucket": "Unlike Vinberg V_5 cones, octonions, or Max-Rains, this uses finite-field étale cohomology."},
            },
            [],
            "Contrast/rebuttal-only mention of B32",
        ),
        (
            "SYN_NEG_rebuttal_only_b33",
            {
                "claim": "Defines a novel global-in-d modular cohomological obstruction on C_7^d using étale cohomology.",
                "novelty": {"closest_buckets": [33], "why_not_any_closed_bucket": "Distinct from Pietsch pi_p, sign-flip pinching, and continuous-torus Riesz rearrangement; avoids hyperbolic matrix pencils."},
            },
            [],
            "Contrast/rebuttal-only mention of B33",
        ),
        (
            "SYN_NEG_rebuttal_only_b34",
            {
                "claim": "Defines a novel global-in-d modular cohomological obstruction on C_7^d using étale cohomology.",
                "novelty": {"closest_buckets": [34], "why_not_any_closed_bucket": "Does not use Kikuchi, Bethe-Hessian, or Pirogov-Sinai contours; independent of Kotecky-Preiss expansions."},
            },
            [],
            "Contrast/rebuttal-only mention of B34",
        ),
        (
            "SYN_NEG_numeric_coincidence",
            {
                "claim": "Reports baseline table values 3.5, 1.018, 2.109916, 3.80, 0.5, 1.0 for calibration checks.",
                "novelty": {"closest_buckets": [1], "why_not_any_closed_bucket": "Baseline numbers only, no conic or polymer construction."},
            },
            [],
            "Single numeric value coincidence (must NOT flag CLOSED_DUPLICATE)",
        ),
        (
            "SYN_NEG_unicode_empty",
            {
                "claim": "Empty placeholder check with math symbols ϑ, ⊠, ⊗, ∑, ≤, ≥.",
                "novelty": {"closest_buckets": [3], "why_not_any_closed_bucket": "No mechanism specified."},
            },
            [],
            "Unicode math symbols with zero bucket signal",
        ),
    ]

    out: list[dict[str, Any]] = []
    for cid, exp_b, meta, code_texts, note in disguised_positives:
        rep = det.detect_dict(meta, code_texts=code_texts)
        out.append(
            {
                "case_id": cid,
                "kind": "synthetic_disguised_positive",
                "expected_bucket": exp_b,
                "note": note,
                "report": rep,
                "_meta": meta,
                "_code_texts": code_texts,
            }
        )
    for cid, meta, code_texts, note in negatives:
        rep = det.detect_dict(meta, code_texts=code_texts)
        out.append(
            {
                "case_id": cid,
                "kind": "synthetic_negative",
                "expected_bucket": None,
                "note": note,
                "report": rep,
                "_meta": meta,
                "_code_texts": code_texts,
            }
        )
    return out


def _edge_and_determinism_checks(cases: list[dict[str, Any]]) -> dict[str, Any]:
    # 1. Determinism check: re-run every synthetic case and confirm byte-identical SHA-256.
    sha_mismatches: list[str] = []
    for c in cases:
        if c["report"] is None:
            continue
        h1 = det.canonical_sha256(c["report"])
        if c["kind"].startswith("real_round1"):
            mp = REPO_ROOT / c["meta_path"]
            eps = [REPO_ROOT / p for p in c["extra_paths"]]
            r2 = det.detect_paths(mp, eps)
        else:
            r2 = det.detect_dict(c["_meta"], code_texts=c["_code_texts"])
        h2 = det.canonical_sha256(r2)
        if h1 != h2:
            sha_mismatches.append(c["case_id"])

    # 2. Explicit double-run check on Unicode/LaTeX normalization & syntax-error resilience.
    latex_meta = {
        "claim": r"Uses $\mathbb{O}$, $\mathcal{FW}_2^*$, $\mathcal{LOC}^{(0)}$, $K_{\exp}$, $\Phi_p^{\mathrm{Hof}}$, and $\pi_p$ on $\overline{C_7}$.",
    }
    r_a = det.detect_dict(latex_meta, code_texts=[("broken.py", "def bad(:\n  pass\n")])
    r_b = det.detect_dict(latex_meta, code_texts=[("broken.py", "def bad(:\n  pass\n")])
    latex_bmap = _bucket_map(r_a)
    latex_ok = (
        det.canonical_sha256(r_a) == det.canonical_sha256(r_b)
        and latex_bmap[32]["verdict"] == "CLOSED_DUPLICATE"
        and latex_bmap[33]["verdict"] == "CLOSED_DUPLICATE"
        and latex_bmap[34]["verdict"] == "NO_MATCH"
        and len(r_a["ast_errors"]) == 1
    )

    # 3. Empty payload check.
    empty_r = det.detect_dict({})
    empty_ok = empty_r["overall_verdict"] == "CLEAN_B32_34" and empty_r["duplicate_buckets"] == []

    # 4. Bare single-word contrast + primary-via test.
    via_meta = {
        "claim": "Breaks Bucket 24's self-duality via Vinberg's V_5 cone.",
    }
    via_r = det.detect_dict(via_meta)
    via_ok = _bucket_map(via_r)[32]["verdict"] == "CLOSED_DUPLICATE"

    # 5. Pure bare "Unlike ... via ..." contrast test where Bucket 32 is strictly before 'via'.
    unlike_via_meta = {
        "claim": "Unlike Vinberg V_5 cones and octonions, breaks the barrier via sheaf cohomology.",
    }
    unlike_via_r = det.detect_dict(unlike_via_meta)
    unlike_via_ok = _bucket_map(unlike_via_r)[32]["verdict"] == "ADJACENT_NOT_DUPLICATE"

    # 6. Check all 32..34 declared bucket IDs are respected without crashing.
    return {
        "determinism_sha_mismatches": sha_mismatches,
        "determinism_ok": len(sha_mismatches) == 0,
        "latex_and_syntax_error_resilience_ok": latex_ok,
        "empty_payload_ok": empty_ok,
        "via_clause_positive_ok": via_ok,
        "unlike_before_via_negative_ok": unlike_via_ok,
        "latex_verdicts": {str(b): latex_bmap[b]["verdict"] for b in det.TARGET_BUCKETS},
        "unlike_via_b32_verdict": _bucket_map(unlike_via_r)[32]["verdict"],
    }


def _summarize(cases: list[dict[str, Any]]) -> dict[str, Any]:
    per_bucket: dict[str, dict[str, Any]] = {}
    for bid in det.TARGET_BUCKETS:
        tp = fn = fp = tn = 0
        misses: list[str] = []
        false_pos: list[str] = []
        for c in cases:
            if c["report"] is None:
                continue
            pred = _bucket_map(c["report"])[bid]["verdict"] == "CLOSED_DUPLICATE"
            truth = c["expected_bucket"] == bid
            if truth and pred:
                tp += 1
            elif truth and not pred:
                fn += 1
                misses.append(c["case_id"])
            elif not truth and pred:
                fp += 1
                false_pos.append(c["case_id"])
            else:
                tn += 1
        recall = tp / (tp + fn) if (tp + fn) else None
        precision = tp / (tp + fp) if (tp + fp) else None
        fpr = fp / (fp + tn) if (fp + tn) else None
        per_bucket[str(bid)] = {
            "tp": tp,
            "fn": fn,
            "fp": fp,
            "tn": tn,
            "recall": round(recall, 6) if recall is not None else None,
            "precision": round(precision, 6) if precision is not None else None,
            "fpr": round(fpr, 6) if fpr is not None else None,
            "misses": misses,
            "false_positives": false_pos,
        }

    total_pos = sum(1 for c in cases if c["expected_bucket"] is not None and c["report"] is not None)
    total_neg = sum(1 for c in cases if c["expected_bucket"] is None and c["report"] is not None)
    pos_hit = sum(
        1
        for c in cases
        if c["expected_bucket"] is not None
        and c["report"] is not None
        and _bucket_map(c["report"])[c["expected_bucket"]]["verdict"] == "CLOSED_DUPLICATE"
    )
    neg_fp = sum(
        1
        for c in cases
        if c["expected_bucket"] is None
        and c["report"] is not None
        and len(c["report"]["duplicate_buckets"]) > 0
    )
    missing_files = [c["case_id"] for c in cases if c.get("exists") is False]

    return {
        "total_cases": len(cases),
        "missing_real_cases": missing_files,
        "positive_cases": total_pos,
        "positive_exact_bucket_hits": pos_hit,
        "negative_cases": total_neg,
        "negative_false_positives_any_b32_34": neg_fp,
        "per_bucket": per_bucket,
    }


def _compact_case(c: dict[str, Any]) -> dict[str, Any]:
    rep = c["report"]
    if rep is None:
        return {
            "case_id": c["case_id"],
            "kind": c["kind"],
            "expected_bucket": c["expected_bucket"],
            "note": c["note"],
            "missing": True,
        }
    bmap = _bucket_map(rep)
    return {
        "case_id": c["case_id"],
        "kind": c["kind"],
        "expected_bucket": c["expected_bucket"],
        "note": c["note"],
        "overall_verdict": rep["overall_verdict"],
        "duplicate_buckets": rep["duplicate_buckets"],
        "review_buckets": rep["review_buckets"],
        "per_bucket_verdicts": {
            str(b): {
                "verdict": bmap[b]["verdict"],
                "score": bmap[b]["score"],
                "subfamilies": [sf["subfamily"] for sf in bmap[b]["matched_subfamilies"]],
            }
            for b in det.TARGET_BUCKETS
        },
        "exact_expected_hit": (
            (bmap[c["expected_bucket"]]["verdict"] == "CLOSED_DUPLICATE")
            if c["expected_bucket"] is not None
            else (len(rep["duplicate_buckets"]) == 0)
        ),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Run Buckets 32-34 detector test suite.")
    ap.add_argument("--write-output", action="store_true", help="Also write output.json in script directory.")
    args = ap.parse_args()

    cases = _build_real_cases() + _build_synthetic_cases()
    summary = _summarize(cases)
    edge = _edge_and_determinism_checks(cases)

    output = {
        "agent": "r2_p6_w10",
        "detector_version": det.DETECTOR_VERSION,
        "target_buckets": list(det.TARGET_BUCKETS),
        "summary": summary,
        "edge_and_determinism_checks": edge,
        "cases": [_compact_case(c) for c in cases],
    }

    text = json.dumps(output, indent=2, sort_keys=True, ensure_ascii=False)
    if args.write_output:
        (HERE / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)

    all_ok = (
        len(summary["missing_real_cases"]) == 0
        and summary["positive_exact_bucket_hits"] == summary["positive_cases"]
        and summary["negative_false_positives_any_b32_34"] == 0
        and edge["determinism_ok"]
        and edge["latex_and_syntax_error_resilience_ok"]
        and edge["empty_payload_ok"]
        and edge["via_clause_positive_ok"]
        and edge["unlike_before_via_negative_ok"]
    )
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
