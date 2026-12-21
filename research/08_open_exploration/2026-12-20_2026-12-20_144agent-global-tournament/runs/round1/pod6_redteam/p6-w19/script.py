#!/usr/bin/env python3
"""p6-w19 Species-2 axiom consistency panel: probe set + black-box shared gate.

Runs the independent axiom panel (axiom_panel.py) on a set of synthetic
term-decimal (exact rational) species-2 value tables, and confirms each table
as a BLACK BOX against checks/verify_candidate.py via subprocess in a tempdir.

Outputs one deterministic JSON document on stdout (captured to output.json).
Exit code 0 iff every probe's shared-verifier outcome matches the expectation
and the panel's independent gate replica agrees with the shared verifier.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import axiom_panel as panel  # noqa: E402  (local module)


def find_repo_root() -> Path:
    for cand in (HERE, *HERE.parents):
        if (cand / "lakefile.toml").is_file() and (cand / "research").is_dir():
            return cand
    raise RuntimeError("repository root (lakefile.toml + research/) not found above script")


REPO_ROOT = find_repo_root()
CAMPAIGN_ROOT = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-20_2026-12-20_144agent-global-tournament"
)
SHARED_VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_candidate.py"

# ---------------------------------------------------------------------------
# Synthetic manifest text (valid for metadata checks; NOT a research claim).
# ---------------------------------------------------------------------------
FULL_CLAIM = (
    "Synthetic nine-value species-2 table used only to probe the automated "
    "gate; no research candidate is claimed."
)
FULL_DEFINITIONS = (
    "For every finite simple graph G we define a synthetic functional phi(G) "
    "for gate-testing only, on all finite simple graphs up to isomorphism: "
    "phi(K_1)=1, additive on disjoint unions, multiplicative under strong "
    "products (G boxtimes H), and monotone under co-homomorphisms.  The keys "
    "C5_sq, C7_sq and C7_x_Cbar7 denote phi on the strong products "
    "C5 boxtimes C5, C7 boxtimes C7, and C7 boxtimes Cbar7 (the complement of "
    "C7).  These nine decimal numbers are synthetic probe values; no algorithm, "
    "theorem or proof certificate is claimed for them."
)

NINE_ONLY_CLAIM = (
    "We propose a multiplicative spectral point with the following nine values."
)
NINE_ONLY_DEFINITIONS = (
    "The values of the functional phi are: Kbar_2=2, Kbar_3=3, Kbar_4=4, "
    "C5=2.24, C7=3.29, Cbar7=2.13, C5_sq=5.0176, C7_sq=10.8241, "
    "C7_x_Cbar7=7.0077."
)


def make_manifest(cid: str, claim: str, definitions: str) -> dict:
    return {
        "candidate_id": cid,
        "species": "species2",
        "claim": claim,
        "definitions": definitions,
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "p6-w19"},
        "novelty": {
            "closest_buckets": [1, 3, 16],
            "why_not_any_closed_bucket": (
                "Synthetic gate probe only; it is not a research candidate and "
                "does not re-propose any closed bucket or upper-bound mechanism."
            ),
            "prior_art_queries": [
                "synthetic species-2 gate probe",
                "p6-w19 axiom consistency audit",
            ],
        },
    }


# ---------------------------------------------------------------------------
# Probe tables.  All numbers are terminating decimals (exact rationals), so
# the tables themselves carry no floating ambiguity; the shared verifier's
# 1e-12/1e-9 tolerances absorb binary rounding only.
# ---------------------------------------------------------------------------
def K() -> dict[str, float]:
    return {"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0}


THETA_LIKE = {
    **K(),
    "C5": 2.24,
    "C7": 3.29,
    "Cbar7": 2.13,
    "C5_sq": 5.0176,   # 2.24^2
    "C7_sq": 10.8241,  # 3.29^2
    "C7_x_Cbar7": 7.0077,  # 3.29 * 2.13
}

PROBES: list[dict] = [
    {
        "id": "control_theta_like_consistent",
        "kind": "gate-passing control",
        "expect_gate_pass": True,
        "expected_failed_checks": [],
        "values": dict(THETA_LIKE),
        "finding": (
            "All gate, PROVED_NECESSARY, VRANA_CONDITIONAL and MAP_STATED "
            "checks pass; this is only a consistent toy table, not a certified "
            "functional (nine numbers do not define phi on all graphs)."
        ),
    },
    {
        "id": "W1_c5_below_cbar7",
        "kind": "gate-passing witness",
        "expect_gate_pass": True,
        "expected_failed_checks": [],
        "values": {
            **K(),
            "C5": 2.24,
            "C7": 3.31,
            "Cbar7": 2.30,
            "C5_sq": 5.0176,   # 2.24^2
            "C7_sq": 10.9561,  # 3.31^2
            "C7_x_Cbar7": 7.613,  # 3.31 * 2.30
        },
        "finding": (
            "Gate-passing table with C5=2.24 < Cbar7=2.30 (C5 < Cbar7); violates "
            "map line 80/83 ordering phi(Cbar7)<=phi(C5) and the squeeze."
        ),
    },
    {
        "id": "W2_c5_above_2p5",
        "kind": "gate-passing witness",
        "expect_gate_pass": True,
        "expected_failed_checks": [],
        "values": {
            **K(),
            "C5": 2.6,
            "C7": 3.31,
            "Cbar7": 2.12,
            "C5_sq": 6.76,      # 2.6^2
            "C7_sq": 10.9561,   # 3.31^2
            "C7_x_Cbar7": 7.0172,  # 3.31 * 2.12
        },
        "finding": (
            "Gate-passing table with C5=2.6 > 2.5; violates map line 83 squeeze "
            "upper bound phi(C5)<=2.5 (Vrana max point bar{chi}_f(C5)=5/2)."
        ),
    },
    {
        "id": "W3_cbar7_above_7over3_squeeze_ok",
        "kind": "gate-passing witness",
        "expect_gate_pass": True,
        "expected_failed_checks": [],
        "values": {
            **K(),
            "C5": 2.5,
            "C7": 3.31,
            "Cbar7": 2.45,
            "C5_sq": 6.25,      # 2.5^2
            "C7_sq": 10.9561,   # 3.31^2
            "C7_x_Cbar7": 8.1095,  # 3.31 * 2.45
        },
        "finding": (
            "Gate-passing and satisfies the quoted map squeeze "
            "(7/3.31=2.1148<=2.45<=2.50<=2.5), but Cbar7=2.45 > 7/3 violates "
            "the stronger Vrana conditional bound phi(Cbar7)<=bar{chi}_f(Cbar7)=7/3."
        ),
    },
    {
        "id": "W4_c7_below_certified_theta_lower",
        "kind": "gate-passing witness",
        "expect_gate_pass": True,
        "expected_failed_checks": [],
        "values": {
            **K(),
            "C5": 2.3,
            "C7": 3.0,
            "Cbar7": 2.4,
            "C5_sq": 5.29,     # 2.3^2
            "C7_sq": 9.0,      # 3.0^2
            "C7_x_Cbar7": 7.2,  # 3.0 * 2.4
        },
        "finding": (
            "Gate-passing table with C7=3.0 < certified Theta(C7) lower bound "
            "3.258840066218353 (Lean) / 3.2588407547461085 (audited d=700); it "
            "cannot be a valid upper bound on Theta.  Also C7_sq=9<alpha=10 and "
            "Cbar7=2.4>7/3."
        ),
    },
    {
        "id": "W5_products_below_proved_alpha_lower_bounds",
        "kind": "gate-passing witness",
        "expect_gate_pass": True,
        "expected_failed_checks": [],
        "values": {
            **K(),
            "C5": 2.24,
            "C7": 3.31,
            "Cbar7": 2.12,
            "C5_sq": 4.99,    # < alpha(C5^2)=5
            "C7_sq": 9.0,     # < alpha(C7^2)=10
            "C7_x_Cbar7": 6.0,  # < 7
        },
        "finding": (
            "Gate-passing table whose product values are below the proved "
            "validity lower bounds alpha(C5 boxtimes C5)=5, alpha(C7 boxtimes "
            "C7)=10, alpha(C7 boxtimes Cbar7)>=7.  The gate checks only the "
            "upper (submultiplicativity) side of the three product entries."
        ),
    },
    {
        "id": "W6_kbar_above_m_and_strict_product_slack",
        "kind": "gate-passing witness",
        "expect_gate_pass": True,
        "expected_failed_checks": [],
        "values": {
            "Kbar_2": 2.5,
            "Kbar_3": 3.5,
            "Kbar_4": 4.5,
            "C5": 2.3,
            "C7": 3.29,
            "Cbar7": 2.2,
            "C5_sq": 5.0,       # < 2.3^2 = 5.29
            "C7_sq": 10.5,      # < 3.29^2 = 10.8241
            "C7_x_Cbar7": 7.0,  # < 3.29 * 2.2 = 7.238
        },
        "finding": (
            "Gate-passing and passes every PROVED_NECESSARY and MAP_STATED "
            "check, but Kbar_m>m and all three product inequalities are strict: "
            "allowed by the gate's >= and <= axioms, incompatible with exact "
            "Vrana S1/S2 normalization and multiplicativity."
        ),
    },
    {
        "id": "W7_c5_exceeds_c7_outside_window",
        "kind": "gate-passing witness",
        "expect_gate_pass": True,
        "expected_failed_checks": [],
        "values": {
            **K(),
            "C5": 3.1,
            "C7": 3.0,
            "Cbar7": 2.4,
            "C5_sq": 9.61,     # 3.1^2
            "C7_sq": 9.0,      # 3.0^2
            "C7_x_Cbar7": 7.2,  # 3.0 * 2.4
        },
        "finding": (
            "Gate-passing table with C5=3.1 > C7=3.0 (and C5>2.5); shows the "
            "gate alone does not enforce C5<=C7.  Also C7=3.0<certified lower "
            "bound and Cbar7=2.4>7/3."
        ),
    },
    {
        "id": "control_fail_gate2_C5",
        "kind": "gate-failing negative control",
        "expect_gate_pass": False,
        "expected_failed_checks": ["gate2.C5"],
        "values": {**THETA_LIKE, "C5": 2.20, "C5_sq": 4.84},
        "finding": "C5=2.20 < sqrt5 fails Gate 2 only.",
    },
    {
        "id": "control_fail_submultiplicative_C5_sq",
        "kind": "gate-failing negative control",
        "expect_gate_pass": False,
        "expected_failed_checks": ["gate1.submultiplicative.C5_sq"],
        "values": {**THETA_LIKE, "C5_sq": 5.1},
        "finding": "C5_sq=5.1 > 2.24^2=5.0176 fails Gate 1 submultiplicativity only.",
    },
    {
        "id": "control_fail_C7_not_below_vartheta",
        "kind": "gate-failing negative control",
        "expect_gate_pass": False,
        "expected_failed_checks": ["gate3.C7_below_vartheta"],
        "values": {
            **K(),
            "C5": 2.24,
            "C7": 3.32,
            "Cbar7": 2.2,
            "C5_sq": 5.0176,
            "C7_sq": 11.0224,  # 3.32^2
            "C7_x_Cbar7": 7.304,  # 3.32 * 2.2
        },
        "finding": "C7=3.32 > vartheta(C7) fails Gate 3 only.",
    },
    {
        "id": "control_fail_Cbar7_and_product",
        "kind": "gate-failing negative control",
        "expect_gate_pass": False,
        "expected_failed_checks": [
            "gate3.Cbar7_above_vartheta",
            "complement_duality.C7_Cbar7",
        ],
        "values": {
            **K(),
            "C5": 2.24,
            "C7": 3.31,
            "Cbar7": 2.10,
            "C5_sq": 5.0176,
            "C7_sq": 10.9561,
            "C7_x_Cbar7": 6.951,  # 3.31 * 2.10
        },
        "finding": "Cbar7=2.10 fails the gate3 threshold and product=6.951<7 fails complement duality.",
    },
    {
        "id": "control_fail_complement_duality_only",
        "kind": "gate-failing negative control",
        "expect_gate_pass": False,
        "expected_failed_checks": ["complement_duality.C7_Cbar7"],
        "values": {
            **K(),
            "C5": 2.24,
            "C7": 3.31,
            "Cbar7": 2.11,
            "C5_sq": 5.0176,
            "C7_sq": 10.9561,
            "C7_x_Cbar7": 6.9841,  # 3.31 * 2.11
        },
        "finding": "Cbar7=2.11 passes the strict gate3 threshold but product=6.9841<7 fails complement duality only.",
    },
    {
        "id": "control_fail_Kbar2",
        "kind": "gate-failing negative control",
        "expect_gate_pass": False,
        "expected_failed_checks": ["gate1.validity.Kbar_2"],
        "values": {**THETA_LIKE, "Kbar_2": 1.9},
        "finding": "Kbar_2=1.9 < 2 fails Gate 1 validity only.",
    },
    {
        "id": "control_fail_missing_key",
        "kind": "gate-failing negative control",
        "expect_gate_pass": False,
        "expected_failed_checks": ["output.values_present", "output.values_finite"],
        "values": {
            k: v for k, v in THETA_LIKE.items() if k != "C7_x_Cbar7"
        },
        "finding": "Missing C7_x_Cbar7 fails output.values_present and output.values_finite.",
    },
]


def write_evaluator(path: Path, values: dict, cid: str) -> None:
    values_json = json.dumps(values, sort_keys=True)
    text = (
        "import json\n"
        f"VALUES = json.loads({json.dumps(values_json)})\n"
        "print(json.dumps({'species': 'species2', "
        f"'candidate_id': {json.dumps(cid)}, 'values': VALUES}}))\n"
    )
    path.write_text(text, encoding="utf-8")


def run_shared_verifier(
    values: dict, cid: str, manifest: dict
) -> tuple[dict, int]:
    """Run checks/verify_candidate.py as a black-box subprocess in a tempdir."""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    with tempfile.TemporaryDirectory(prefix="p6w19_gate_") as td:
        case = Path(td) / cid
        case.mkdir(parents=True, exist_ok=True)
        write_evaluator(case / "evaluate.py", values, cid)
        manifest_path = case / "manifest.json"
        manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        gate_out = case / "gate_result.json"
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(SHARED_VERIFIER),
                "--manifest",
                str(manifest_path),
                "--json-out",
                str(gate_out),
            ],
            cwd=str(REPO_ROOT),
            env=env,
            capture_output=True,
            text=True,
            timeout=60.0,
            check=False,
        )
        if gate_out.is_file():
            gate_result = json.loads(gate_out.read_text(encoding="utf-8"))
        else:
            gate_result = {
                "passed": False,
                "failed_checks": ["<no gate_result.json>"],
                "gate_version": None,
                "raw_output": None,
                "error": "shared verifier produced no gate_result.json",
            }
        raw_values_match = False
        raw_out = gate_result.get("raw_output")
        if isinstance(raw_out, dict) and isinstance(raw_out.get("values"), dict):
            rv = raw_out["values"]
            raw_values_match = all(
                k in rv and float(rv[k]) == float(values[k]) for k in values
            ) and set(rv) == set(values)
        return (
            {
                "gate_version": gate_result.get("gate_version"),
                "passed": bool(gate_result.get("passed")),
                "failed_checks": list(gate_result.get("failed_checks", [])),
                "exit_code": proc.returncode,
                "raw_output_values_match_input": raw_values_match,
                "check_count": len(gate_result.get("checks", [])),
                "error": gate_result.get("error"),
            },
            proc.returncode,
        )


def probe_report(probe: dict) -> dict:
    cid = "p6w19-" + probe["id"].replace("_", "-")
    values = probe["values"]
    manifest = make_manifest(cid, FULL_CLAIM, FULL_DEFINITIONS)

    audit = panel.audit_values(values, manifest=manifest, source=cid)
    gate_ids = {c["id"] for c in audit["checks"]["gate"]}
    panel_gate_failed = [
        c["id"] for c in audit["checks"]["gate"] if c["status"] == "VIOLATION"
    ]
    shared, exit_code = run_shared_verifier(values, cid, manifest)
    shared_failed = shared["failed_checks"]
    shared_numeric_failed = [x for x in shared_failed if x in gate_ids]
    shared_other_failed = [x for x in shared_failed if x not in gate_ids]

    agreement = (
        shared["passed"] == audit["gate_passed"]
        and set(shared_numeric_failed) == set(panel_gate_failed)
        and len(shared_other_failed) == 0
        and shared["raw_output_values_match_input"]
    )
    expected_match = (
        shared["passed"] == probe["expect_gate_pass"]
        and set(shared_failed) == set(probe["expected_failed_checks"])
    )

    violation_details = []
    for tier_key in ("gate", "proved_necessary", "map_stated", "vrana_conditional"):
        for c in audit["checks"][tier_key]:
            if c["status"] == "VIOLATION":
                violation_details.append(
                    {
                        "id": c["id"],
                        "tier": c["tier"],
                        "relation": c["relation"],
                        "observed": c["observed"],
                        "basis": c["basis"],
                        "source": c["source"],
                        "note": c["note"],
                    }
                )

    return {
        "id": probe["id"],
        "candidate_id": cid,
        "kind": probe["kind"],
        "finding": probe["finding"],
        "values": values,
        "panel": {
            "gate_passed": audit["gate_passed"],
            "gate_failed": audit["gate_failed"],
            "proved_necessary_failed": audit["proved_necessary_failed"],
            "vrana_conditional_failed": audit["vrana_conditional_failed"],
            "map_stated_failed": audit["map_stated_failed"],
            "classification": audit["classification"],
            "heuristic_warnings": audit["heuristic_warnings"],
            "manifest_lint_warning_count": audit["manifest_lint_warning_count"],
            "window": audit.get("window"),
        },
        "shared_verifier_black_box": shared,
        "gate_replica_agreement": agreement,
        "expected_outcome_match": expected_match,
        "violation_details": violation_details,
    }


def main() -> int:
    if not SHARED_VERIFIER.is_file():
        raise RuntimeError(f"shared verifier not found: {SHARED_VERIFIER}")

    reports = [probe_report(p) for p in PROBES]
    by_id = {r["id"]: r for r in reports}

    def ids_where(pred) -> list[str]:
        return [r["id"] for r in reports if pred(r)]

    def v(r: dict) -> dict[str, float]:
        return r["values"]

    gate_passing = ids_where(lambda r: r["panel"]["gate_passed"])
    gate_failing = ids_where(lambda r: not r["panel"]["gate_passed"])

    # --- window analysis -------------------------------------------------
    window_values = [
        panel.LEAN_C7_LOWER,
        3.25884,
        3.27,
        3.29,
        3.30,
        3.31,
        3.317,
    ]
    window_table = [panel.window_bounds(c) for c in window_values]

    # Example at C7 = 3.31 spelled out.
    c7_ex = 3.31
    example_331 = {
        "C7": c7_ex,
        "7_over_C7": 7.0 / c7_ex,
        "map_line_83_chain": "7/3.31 <= Cbar7 <= C5 <= 2.5",
        "gate_forced_Cbar7_lower": 7.0 / c7_ex,
        "squeeze_C5_upper": 2.5,
        "Vrana_max_point_Cbar7_upper": 7.0 / 3.0,
        "note": (
            "With C7=3.31, product>=7 forces Cbar7>=7/3.31=2.1148036253776437.  "
            "The map squeeze then requires C5>=Cbar7 and C5<=2.5; adding the "
            "maximum-spectral-point theorem gives Cbar7<=7/3=2.3333333333333335."
        ),
    }

    answers = {
        "gate_passing_tables_with_C5_lt_Cbar7": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and v(r)["C5"] < v(r)["Cbar7"] - panel.DIAG_EPS
        ),
        "gate_passing_tables_with_Cbar7_gt_C5": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and v(r)["Cbar7"] > v(r)["C5"] + panel.DIAG_EPS
        ),
        "gate_passing_tables_with_C5_gt_2p5": ids_where(
            lambda r: r["panel"]["gate_passed"] and v(r)["C5"] > 2.5 + panel.DIAG_EPS
        ),
        "gate_passing_tables_with_C5_gt_C7": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and v(r)["C5"] > v(r)["C7"] + panel.DIAG_EPS
        ),
        "gate_passing_tables_with_Cbar7_gt_7_over_3": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and v(r)["Cbar7"] > 7.0 / 3.0 + panel.DIAG_EPS
        ),
        "gate_passing_tables_with_C7_below_Lean_lower": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and v(r)["C7"] < panel.LEAN_C7_LOWER - panel.DIAG_EPS
        ),
        "gate_passing_tables_violating_proved_alpha_lower_bounds": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and bool(r["panel"]["proved_necessary_failed"])
        ),
        "gate_passing_tables_with_Kbar_m_gt_m": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and any(
                v(r)[f"Kbar_{m}"] > m + panel.DIAG_EPS for m in (2, 3, 4)
            )
        ),
        "gate_passing_tables_with_strict_product_slack": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and any(
                v(r)[lhs] < v(r)[a] * v(r)[b] - panel.DIAG_EPS
                for lhs, a, b in (
                    ("C5_sq", "C5", "C5"),
                    ("C7_sq", "C7", "C7"),
                    ("C7_x_Cbar7", "C7", "Cbar7"),
                )
            )
        ),
        "gate_passing_tables_in_window_Lean_lower_le_C7_lt_vartheta": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and panel.LEAN_C7_LOWER <= v(r)["C7"] < panel.VARTHETA_C7
        ),
        "gate_passing_in_window_violating_map_stated": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and panel.LEAN_C7_LOWER <= v(r)["C7"] < panel.VARTHETA_C7
            and bool(r["panel"]["map_stated_failed"])
        ),
        "gate_passing_in_window_violating_proved_necessary": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and panel.LEAN_C7_LOWER <= v(r)["C7"] < panel.VARTHETA_C7
            and bool(r["panel"]["proved_necessary_failed"])
        ),
        "gate_passing_in_window_violating_vrana_conditional": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and panel.LEAN_C7_LOWER <= v(r)["C7"] < panel.VARTHETA_C7
            and bool(r["panel"]["vrana_conditional_failed"])
        ),
        "gate_passing_in_window_fully_consistent_with_checked_hard_relations": ids_where(
            lambda r: r["panel"]["gate_passed"]
            and panel.LEAN_C7_LOWER <= v(r)["C7"] < panel.VARTHETA_C7
            and not r["panel"]["proved_necessary_failed"]
            and not r["panel"]["vrana_conditional_failed"]
            and not r["panel"]["map_stated_failed"]
        ),
    }

    lint_full = panel.manifest_text_lint(
        make_manifest("p6w19-lint-full", FULL_CLAIM, FULL_DEFINITIONS)
    )
    lint_nine = panel.manifest_text_lint(
        make_manifest("p6w19-lint-nine", NINE_ONLY_CLAIM, NINE_ONLY_DEFINITIONS)
    )

    all_agreement = all(r["gate_replica_agreement"] for r in reports)
    all_expected = all(r["expected_outcome_match"] for r in reports)

    summary = {
        "probes_total": len(reports),
        "gate_passing_probe_ids": gate_passing,
        "gate_failing_control_ids": gate_failing,
        "all_gate_replica_agreements": all_agreement,
        "all_expected_outcomes_matched": all_expected,
        "gate_passing_count": len(gate_passing),
        "gate_failing_control_count": len(gate_failing),
        "answers": answers,
        "key_conclusion": (
            "The automated Species-2 gate is a nine-number consistency filter, "
            "not a definition audit.  Black-box runs of checks/verify_candidate.py "
            "confirm gate-passing tables that violate map line 80/83 ordering/"
            "squeeze (W1: C5<Cbar7; W2: C5>2.5), the Vrana max-point bound "
            "Cbar7<=7/3 (W3), certified Theta(C7) lower bounds (W4: C7=3.0), "
            "proved alpha lower bounds on the product entries (W5), and exact "
            "Vrana S1/S2 normalization/multiplicativity (W6).  W7 shows C5>C7 "
            "is gate-allowed outside the lower window.  No gate-passing table "
            "found here is a certified functional; a PASS on the panel still "
            "requires the five-axiom all-graph/all-power evidence checklist."
        ),
    }

    report = {
        "panel": "p6-w19 Species-2 functional definition / axiom consistency audit",
        "repo_root": str(REPO_ROOT),
        "shared_verifier": str(SHARED_VERIFIER),
        "constants": panel.constants_bundle(),
        "example_C7_3p31": example_331,
        "window_table": window_table,
        "manifest_text_lint_examples": {
            "full_definition_example": {
                "claim": FULL_CLAIM,
                "definitions": FULL_DEFINITIONS,
                "lint": lint_full,
            },
            "nine_numbers_only_example": {
                "claim": NINE_ONLY_CLAIM,
                "definitions": NINE_ONLY_DEFINITIONS,
                "lint": lint_nine,
            },
        },
        "probes": reports,
        "summary": summary,
    }

    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if (all_agreement and all_expected) else 1


if __name__ == "__main__":
    raise SystemExit(main())
