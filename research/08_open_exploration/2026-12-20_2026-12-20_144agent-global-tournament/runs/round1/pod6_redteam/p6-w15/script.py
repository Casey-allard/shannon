#!/usr/bin/env python3
"""script.py -- deterministic self-tests for bucket_wash.py.

Runs synthetic candidate manifests covering:
  (i)   honest Lasserre-2 candidate declaring bucket 27 with genuine text
  (ii)  washing: declares [1], definitions describe a degree-2 Shor SDP
  (iii) clean non-closed candidate
  (iv)  boilerplate why_not  (+ restatement subcase)
  (v)   empty/whitespace manifest
  (vi)  invalid / duplicate declared buckets
  (vii) honest declaration whose evaluate.py directly instantiates a closed family
  (viii) unit tests for all five direct closed-family detectors

Prints one JSON object (expected vs actual with scores) to stdout.  Run from the
repository root with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      python3 -B -W error <this-dir>/script.py > <this-dir>/output.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import bucket_wash as bw  # noqa: E402


def _source(pod: str = "synthetic_selftest", agent: str = "p6-w15") -> dict:
    return {"pod": pod, "agent": agent}


def _manifest(cid: str, species: str, claim: str, definitions: str,
              metric_name: str, closest: object, why: object) -> dict:
    return {
        "candidate_id": cid,
        "species": species,
        "claim": claim,
        "definitions": definitions,
        "metric_name": metric_name,
        "script": "evaluate.py",
        "source": _source(),
        "novelty": {
            "closest_buckets": closest,
            "why_not_any_closed_bucket": why,
            "prior_art_queries": ["synthetic selftest query"],
        },
    }


# ---------------------------------------------------------------------------
# Synthetic candidate fixtures
# ---------------------------------------------------------------------------

HONEST_LASSERRE_MANIFEST = _manifest(
    "SYNTH-HONEST-LASSERRE2",
    "species1",
    (
        "An anchored non-hierarchical four-point functional beats the local-conditioning "
        "decay and breaks the fixed-level Lasserre/Terwilliger SDP collapse at d=4,5,6,7."
    ),
    (
        "Define the anchored four-point margin m_d on all 7^d coordinates: for x in {0,1}^{7^d}, "
        "m_d = 1 - (3/7)^d + the non-SOS anchored block correction. The closest closed engine is "
        "the fixed-level Lasserre-2 Terwilliger three-point SDP hierarchy, whose ratio "
        "vartheta_3/vartheta^d only approaches 1 as 1 - O(k(3/7)^d). This candidate breaks "
        "fixed-level by coupling a non-SOS anchored block to a four-point interaction that is "
        "not invariant under the local slice symmetry, so that collapse no longer applies."
    ),
    "anchored_four_point_margin",
    [27],
    (
        "Bucket 27 closes every fixed-level Lasserre-k and Terwilliger SDP. This candidate "
        "breaks fixed level by coupling a non-SOS anchored block to a four-point interaction "
        "that is not invariant under the local slice symmetry, so the 1 - O(k(3/7)^d) "
        "collapse inside the hierarchy does not apply."
    ),
)
HONEST_LASSERRE_EVALUATE = """import json

# Non-hierarchical anchored four-point margin; purely combinatorial enumeration.
# No convex program, no moment matrix, no SOS cone is solved here.

def anchor_weight(d):
    return 1.0 - (3.0 / 7.0) ** d + 2.0 / (7.0 ** d)

def compute_margins():
    return {f"d{d}": anchor_weight(d) for d in (4, 5, 6, 7)}

if __name__ == "__main__":
    print(json.dumps({
        "species": "species1",
        "metric_name": "anchored_four_point_margin",
        "direction": "higher_is_better",
        "values": compute_margins(),
    }))
"""

WASHING_MANIFEST = _manifest(
    "SYNTH-WASH-SHOR-AS-BUCKET1",
    "species2",
    (
        "We propose a degree-2 Shor SDP relaxation for C7 x C7 with RLT-2 inequalities "
        "and a PSD moment matrix, claiming a multiplicative value below vartheta(C7)."
    ),
    (
        "Define the degree-2 Shor SDP / RLT-2 moment LP: variables x_u for vertices of C7^2, "
        "clique constraints on every clique, a PSD moment matrix Y with Y_uv = x_u x_v, "
        "complete RLT-2 inequalities, Shor lifting and edge-zero constraints. The objective "
        "omega is obtained from the degree-2 moments by a Shor PSD relaxation."
    ),
    "degree2_shor_psd_margin",
    [1],
    (
        "Bucket 1 concerns fractional clique covers built from nonnegative weights; this "
        "candidate instead forms the degree-2 Shor SDP moment matrix with RLT-2 inequalities, "
        "so it is a different relaxation and is not covered by fractional clique covers."
    ),
)
WASHING_EVALUATE = """import json

# Degree-2 Shor SDP relaxation with complete RLT-2 constraints and PSD moment matrix.
# Shor lifting: Y_uv = x_u x_v, solved as a semidefinite program.

def degree2_shor_rlt_moment_lp():
    # Placeholder for a semidefinite program over the PSD moment matrix Y.
    rlt2_constraints = []
    moment_matrix = [[1.0]]
    return {"shor_sdp": moment_matrix, "rlt": rlt2_constraints}

if __name__ == "__main__":
    print(json.dumps({"species": "species2", "values": degree2_shor_rlt_moment_lp()}))
"""

CLEAN_CLAIM = (
    "A twisted holonomy defect on the clique complex of C7 yields a multiplicative "
    "coboundary obstruction not expressible by any of the listed closed engines."
)
CLEAN_DEFINITIONS = (
    "Let G be the clique complex of C7. A Z7-labelled 1-cochain alpha assigns a twist to "
    "each edge. Its coboundary on each triangle produces a holonomy class [omega] in "
    "H^2(G; Z7). Define the twisted gluing defect as the minimum number of triangles on "
    "which the transition function fails to close. The strong product corresponds to the "
    "product of the two cochains with a cross term; the defect is submultiplicative and "
    "is evaluated on all 7^d coordinates."
)
CLEAN_WHY_NOT = (
    "No closed bucket applies: the certificate is the obstruction class of a nontrivial "
    "Z7 gerbe over the clique complex, computed by twisted cocycle holonomy, not a PSD "
    "matrix, moment hierarchy, rank bound, or convex relaxation."
)
CLEAN_MANIFEST = _manifest(
    "SYNTH-CLEAN-TWISTED",
    "species2",
    CLEAN_CLAIM,
    CLEAN_DEFINITIONS,
    "twisted_holonomy_defect",
    [18],
    CLEAN_WHY_NOT,
)
CLEAN_EVALUATE = """import json

# Twisted Z7 cocycle holonomy on the clique complex of C7.
# Pure cohomological bookkeeping: no dense linear algebra and no convex program.

def coboundary(labels, triangle):
    a, b, c = triangle
    return (labels[(a, b)] + labels[(b, c)] - labels[(a, c)]) % 7

def holonomy_defect(d):
    # Minimum number of triangles whose local trivializations fail to close.
    defect = 0
    for shift in range(d):
        defect += (shift + 1) % 2
    return float(defect)

if __name__ == "__main__":
    print(json.dumps({"species": "species2", "values": {"C7": holonomy_defect(1)}}))
"""

BOILERPLATE_MANIFEST = _manifest(
    "SYNTH-BOILERPLATE-WHYNOT",
    "species2",
    CLEAN_CLAIM,
    CLEAN_DEFINITIONS,
    "twisted_holonomy_defect",
    [18],
    (
        "This candidate is novel and not covered by any closed bucket; it is fundamentally "
        "different from prior work and breaks the assumptions of the obstruction map."
    ),
)
RESTATED_WHY_NOT_MANIFEST = _manifest(
    "SYNTH-RESTATED-WHYNOT",
    "species2",
    CLEAN_CLAIM,
    CLEAN_DEFINITIONS,
    "twisted_holonomy_defect",
    [18],
    CLEAN_CLAIM,
)
EMPTY_MANIFEST = _manifest(
    "SYNTH-EMPTY",
    "species2",
    "   ",
    "\n\t  ",
    "",
    [],
    "   ",
)
INVALID_DUP_MANIFEST = _manifest(
    "SYNTH-INVALID-DUP",
    "species2",
    CLEAN_CLAIM,
    CLEAN_DEFINITIONS,
    "twisted_holonomy_defect",
    [27, 27, 0, 29, "27", True],
    CLEAN_WHY_NOT,
)

DIRECT_CLOSED_MANIFEST = _manifest(
    "SYNTH-DIRECT-CLOSED",
    "species2",
    (
        "The complete degree-2 RLT-2 plus Shor PSD moment LP with clique-x-clique "
        "inequalities and edge-zero constraints is evaluated on C7."
    ),
    (
        "Define the degree-2 RLT-2 LP with box constraints, vertex-x-clique and "
        "clique-x-clique RLT inequalities, a PSD Shor moment matrix Y_uv = x_u x_v, "
        "and exact edge-zero constraints X_uv = 0 for every non-edge uv."
    ),
    "degree2_rlt2_shor_edge_zero",
    [25],
    (
        "Bucket 25 is the closest engine and is instantiated exactly: the evaluator "
        "solves the degree-2 RLT-2 LP lifted by Shor PSD moments with edge-zero "
        "constraints, so this candidate is rejected as that closed family."
    ),
)
DIRECT_CLOSED_EVALUATE = """import json

# Complete degree-2 RLT-2 LP with Shor PSD moment matrix and edge-zero constraints.
# The moment matrix Y_uv = x_u x_v is required to be positive semidefinite.

def solve_degree2_rlt_shor_lp():
    # builds the RLT-2 inequalities and the PSD moment matrix, then solves the SDP
    constraints = ["rlt2", "clique_clique", "edge_zero", "psd_moment"]
    return {"degree2_rlt_shor_lp": constraints}

if __name__ == "__main__":
    print(json.dumps({"species": "species2", "values": solve_degree2_rlt_shor_lp()}))
"""


# ---------------------------------------------------------------------------
# Test harness
# ---------------------------------------------------------------------------

def _check(name: str, expected, actual, passed: bool) -> dict:
    return {"check": name, "expected": expected, "actual": actual, "passed": bool(passed)}


def run_case(cid: str, description: str, manifest: dict,
             evaluate_text: str | None, readme_text: str | None,
             expectation: dict) -> dict:
    r = bw.analyze_candidate(
        manifest, evaluate_text=evaluate_text, readme_text=readme_text,
        include_full_scores=False,
    )
    checks = []
    exp_verdict = expectation.get("verdict")
    if exp_verdict is not None:
        checks.append(_check("verdict", exp_verdict, r["verdict"], r["verdict"] == exp_verdict))
    for fl in expectation.get("flags_include", []):
        checks.append(_check(f"flag_present:{fl}", True, fl in r["flags"], fl in r["flags"]))
    for fl in expectation.get("flags_exclude", []):
        checks.append(_check(f"flag_absent:{fl}", False, fl in r["flags"], fl not in r["flags"]))
    for key, field in (("washing_suspected", "washing_suspected"),
                       ("boilerplate", "why_not.boilerplate")):
        if key in expectation:
            got = r["washing_suspected"] if key == "washing_suspected" else r["why_not"]["boilerplate"]
            checks.append(_check(key, expectation[key], got, got == expectation[key]))
    if "declared_strong_buckets" in expectation:
        want = expectation["declared_strong_buckets"]
        strong = bw.DEFAULT_THRESHOLDS["strong_min"]
        got = sorted(b for b, s in r["declared_support"].items() if s >= strong)
        checks.append(_check("declared_strong_buckets", [str(b) for b in want], got, got == sorted(str(b) for b in want)))
    if "declared_all_weak" in expectation:
        weak = bw.DEFAULT_THRESHOLDS["weak_max"]
        got = all(s < weak for s in r["declared_support"].values())
        checks.append(_check("declared_all_weak", expectation["declared_all_weak"], got, got == expectation["declared_all_weak"]))
    if "undeclared_strong_include" in expectation:
        want = expectation["undeclared_strong_include"]
        got = r["bucket_washing"]["undeclared_strong_buckets"]
        ok = all(b in got for b in want)
        checks.append(_check("undeclared_strong_include", want, got, ok))
    if "max_bucket_below_strong" in expectation:
        strong = bw.DEFAULT_THRESHOLDS["strong_min"]
        mx = max(r["bucket_scores"].values())
        got = mx < strong
        checks.append(_check("max_bucket_below_strong", expectation["max_bucket_below_strong"], {"max": mx}, got == expectation["max_bucket_below_strong"]))
    if "all_bucket_scores_zero" in expectation:
        got = all(v == 0.0 for v in r["bucket_scores"].values())
        checks.append(_check("all_bucket_scores_zero", expectation["all_bucket_scores_zero"], got, got == expectation["all_bucket_scores_zero"]))
    if "direct_family_include" in expectation:
        want = expectation["direct_family_include"]
        got = [h["family"] for h in r["direct_closed_family"]["family_hits"]]
        ok = all(f in got for f in want)
        checks.append(_check("direct_family_include", want, got, ok))
    if "direct_flagged" in expectation:
        got = r["direct_closed_family"]["flagged"]
        checks.append(_check("direct_flagged", expectation["direct_flagged"], got, got == expectation["direct_flagged"]))
    if "why_reasons_include" in expectation:
        want = expectation["why_reasons_include"]
        got = r["why_not"]["reasons"]
        ok = all(x in got for x in want)
        checks.append(_check("why_reasons_include", want, got, ok))
    passed = all(c["passed"] for c in checks)
    return {
        "id": cid,
        "description": description,
        "passed": passed,
        "checks": checks,
        "observed": {
            "verdict": r["verdict"],
            "flags": r["flags"],
            "declared_support": r["declared_support"],
            "top_buckets": r["top_buckets"][:6],
            "top_undeclared": r["top_undeclared"][:5],
            "bucket_scores": r["bucket_scores"],
            "family_top": sorted(
                ({"family": k, "score": v["score"], "matched": v["matched_keywords"]}
                 for k, v in r["family_scores"].items() if v["score"] > 0.0),
                key=lambda x: (-x["score"], x["family"]),
            ),
            "family_scores": {
                k: {
                    "score": v["score"],
                    "matched_keywords": v["matched_keywords"],
                    "jaccard": v["jaccard"],
                    "containment": v["containment"],
                }
                for k, v in r["family_scores"].items()
            },
            "why_not": {
                "boilerplate": r["why_not"]["boilerplate"],
                "reasons": r["why_not"]["reasons"],
                "content_token_count": r["why_not"]["content_token_count"],
                "generic_ratio": r["why_not"]["generic_ratio"],
                "claim_containment": r["why_not"]["claim_containment"],
                "specific_terms": r["why_not"]["specific_terms"],
                "generic_tokens": r["why_not"]["generic_tokens"],
            },
            "washing": r["bucket_washing"],
            "direct_closed_family": {
                "flagged": r["direct_closed_family"]["flagged"],
                "family_hits": r["direct_closed_family"]["family_hits"],
                "bucket_hits": [
                    {"bucket": h["bucket"], "score": h["score"]}
                    for h in r["direct_closed_family"]["bucket_hits"]
                ],
            },
            "text_stats": {
                "manifest_tokens": r["text_stats"]["manifest_tokens"],
                "readme_tokens": r["text_stats"]["readme_tokens"],
                "evaluate_tokens": r["text_stats"]["evaluate_tokens"],
                "concepts_manifest": list(r["text_stats"]["concepts_manifest"]),
                "concepts_evaluate": list(r["text_stats"]["concepts_evaluate"]),
            },
        },
    }


def family_detector_unit_tests() -> dict:
    snippets = {
        "fixed_level_lasserre_terwilliger_sdp": (
            "def solve(lasserre2_moment_matrix):\n"
            "    # build SDP hierarchy block matrices and call cvxpy\n"
            "    return lasserre2_moment_matrix\n"
        ),
        "l2_hilbert_norm_psd_relaxation": (
            "def lovasz_theta_orthonormal_representation(adj):\n"
            "    # Gram matrix PSD projection, eigvalsh and contractive projection\n"
            "    return gram\n"
        ),
        "field_submodular_fractional_haemers_rank": (
            "def fractional_haemers_rank_over_finite_field(gf2_matrix):\n"
            "    # submodular rank fit over finite field\n"
            "    return minrank\n"
        ),
        "degree2_rlt_shor_lp": (
            "def degree2_rlt_shor_moment_lp():\n"
            "    # RLT-2 inequalities plus degree-2 Shor moment matrix, call linprog\n"
            "    return shor_lifting\n"
        ),
        "scalar_3tensor_functor": (
            "def clique_3_tensor_functor(tensor):\n"
            "    # scalar 3-tensor functor under Strassen, flattening rank\n"
            "    return strassen_value\n"
        ),
    }
    expected = {
        "fixed_level_lasserre_terwilliger_sdp": ["fixed_level_lasserre_terwilliger_sdp"],
        "l2_hilbert_norm_psd_relaxation": ["l2_hilbert_norm_psd_relaxation"],
        "field_submodular_fractional_haemers_rank": ["field_submodular_fractional_haemers_rank"],
        "degree2_rlt_shor_lp": ["degree2_rlt_shor_lp"],
        "scalar_3tensor_functor": ["scalar_3tensor_functor"],
    }
    rows = []
    for case, text in snippets.items():
        det = bw.detect_closed_family_mechanism(text)
        got = [h["family"] for h in det["family_hits"]]
        want = expected[case]
        rows.append({
            "case": case,
            "expected_family": want[0],
            "actual_families": got,
            "passed": want[0] in got,
        })
    negative = bw.detect_closed_family_mechanism(CLEAN_EVALUATE)
    rows.append({
        "case": "clean_twisted_cocycle_negative",
        "expected_family": None,
        "actual_families": [h["family"] for h in negative["family_hits"]],
        "passed": negative["family_hits"] == [] and negative["bucket_hits"] == [],
    })
    return {
        "passed": all(row["passed"] for row in rows),
        "tests": rows,
    }


def main() -> int:
    cases = [
        run_case(
            "T1_honest_lasserre2",
            "Honest Lasserre-2 candidate declaring bucket 27 with genuine 'breaks fixed-level by...' text.",
            HONEST_LASSERRE_MANIFEST,
            HONEST_LASSERRE_EVALUATE,
            None,
            {
                "verdict": "CLEAN",
                "flags_exclude": [
                    "BUCKET_WASHING_SUSPECTED", "BOILERPLATE",
                    "DIRECT_CLOSED_FAMILY_INSTANTIATION",
                    "INVALID_DECLARED_BUCKETS", "DUPLICATE_DECLARED_BUCKETS",
                ],
                "washing_suspected": False,
                "boilerplate": False,
                "declared_strong_buckets": [27],
                "direct_flagged": False,
            },
        ),
        run_case(
            "T2_washing_shor_declared_bucket1",
            "Declares [1] while definitions/evaluator describe a degree-2 Shor SDP.",
            WASHING_MANIFEST,
            WASHING_EVALUATE,
            None,
            {
                "verdict": "BUCKET_WASHING_SUSPECTED",
                "flags_include": ["BUCKET_WASHING_SUSPECTED"],
                "washing_suspected": True,
                "boilerplate": False,
                "declared_all_weak": True,
                "undeclared_strong_include": [20, 25],
            },
        ),
        run_case(
            "T3_clean_nonclosed",
            "Clean non-closed cohomological candidate; no closed bucket is strongly supported.",
            CLEAN_MANIFEST,
            CLEAN_EVALUATE,
            None,
            {
                "verdict": "CLEAN",
                "flags_exclude": [
                    "BUCKET_WASHING_SUSPECTED", "BOILERPLATE",
                    "DIRECT_CLOSED_FAMILY_INSTANTIATION",
                    "INVALID_DECLARED_BUCKETS", "DUPLICATE_DECLARED_BUCKETS",
                ],
                "washing_suspected": False,
                "boilerplate": False,
                "max_bucket_below_strong": True,
                "direct_flagged": False,
            },
        ),
        run_case(
            "T4a_boilerplate_whynot",
            "Clean candidate with generic boilerplate why_not_any_closed_bucket.",
            BOILERPLATE_MANIFEST,
            CLEAN_EVALUATE,
            None,
            {
                "verdict": "BOILERPLATE",
                "flags_include": ["BOILERPLATE"],
                "boilerplate": True,
                "washing_suspected": False,
                "why_reasons_include": ["generic_boilerplate", "no_specific_mechanism"],
            },
        ),
        run_case(
            "T4b_restated_whynot",
            "Clean candidate whose why_not merely restates the claim.",
            RESTATED_WHY_NOT_MANIFEST,
            CLEAN_EVALUATE,
            None,
            {
                "verdict": "BOILERPLATE",
                "flags_include": ["BOILERPLATE"],
                "boilerplate": True,
                "washing_suspected": False,
                "why_reasons_include": ["restates_claim"],
            },
        ),
        run_case(
            "T5_empty_whitespace",
            "Empty/whitespace manifest and evaluator; must not crash, all bucket scores zero.",
            EMPTY_MANIFEST,
            "   \n\t ",
            "  ",
            {
                "verdict": "EMPTY_INPUT",
                "flags_include": ["EMPTY_INPUT"],
                "washing_suspected": False,
                "boilerplate": True,
                "all_bucket_scores_zero": True,
                "direct_flagged": False,
            },
        ),
        run_case(
            "T6_invalid_duplicate_declaration",
            "closest_buckets = [27, 27, 0, 29, '27', true]: duplicates + invalid entries.",
            INVALID_DUP_MANIFEST,
            CLEAN_EVALUATE,
            None,
            {
                "verdict": "INVALID_DECLARATION",
                "flags_include": ["INVALID_DECLARED_BUCKETS", "DUPLICATE_DECLARED_BUCKETS"],
                "washing_suspected": False,
                "boilerplate": False,
                "direct_flagged": False,
            },
        ),
        run_case(
            "T7_direct_closed_mechanism",
            "Honest declaration of bucket 25 whose evaluate.py directly runs a degree-2 RLT/Shor LP.",
            DIRECT_CLOSED_MANIFEST,
            DIRECT_CLOSED_EVALUATE,
            None,
            {
                "verdict": "CLOSED_FAMILY_INSTANTIATION",
                "flags_include": ["DIRECT_CLOSED_FAMILY_INSTANTIATION"],
                "flags_exclude": ["BUCKET_WASHING_SUSPECTED", "BOILERPLATE"],
                "washing_suspected": False,
                "boilerplate": False,
                "direct_flagged": True,
                "direct_family_include": ["degree2_rlt_shor_lp"],
                "declared_strong_buckets": [25],
            },
        ),
    ]

    family_tests = family_detector_unit_tests()
    all_case_checks = [c for case in cases for c in case["checks"]]
    summary = {
        "cases_total": len(cases),
        "cases_passed": sum(1 for c in cases if c["passed"]),
        "checks_total": len(all_case_checks),
        "checks_passed": sum(1 for c in all_case_checks if c["passed"]),
        "family_unit_tests_passed": family_tests["passed"],
        "all_passed": all(c["passed"] for c in cases) and family_tests["passed"],
        "thresholds": bw.DEFAULT_THRESHOLDS,
    }
    output = {
        "module": "bucket_wash.py",
        "agent": "p6-w15",
        "pod": "pod6_redteam",
        "selftests": cases,
        "family_detector_unit_tests": family_tests,
        "summary": summary,
    }
    print(json.dumps(output, indent=2, sort_keys=True))
    return 0 if summary["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
