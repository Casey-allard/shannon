#!/usr/bin/env python3
"""Pod 6 / p6-w05: Species-2 gate loophole and submultiplicativity-direction audit.

This script treats the shared verifier
``checks/verify_candidate.py`` as a BLACK BOX: every probe writes a temporary
manifest + evaluator, invokes the verifier in a subprocess, and parses the
written gate result.  It does not import the verifier or any candidate
evaluator.

Run from the repository root:
    python3 -B -W error <this-file>

Prints one deterministic JSON document (no timestamps, temporary paths, or
wall-clock values) to stdout.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

# ---------------------------------------------------------------------------
# Gate constants (recomputed exactly as the shared verifier does)
# ---------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7

# Certified facts / necessary bounds cited in the obstruction map.
CERTIFIED_THETA_C7_LOWER = 3.258840066218353
ALPHA_C7 = 3.0
ALPHA_C7_SQ = 10.0            # alpha(C7 x C7) = 10 (map section 3; Lean alpha_c7_pow2)
ALPHA_C5_SQ = 5.0             # alpha(C5 x C5) = 5 (Shannon; Theta(C5)=sqrt5)
ALPHA_C7_X_CBAR7 = 7.0        # diagonal {(i,i)} is independent in C7 x Cbar7
FRAC_CLIQUE_COVER_C5 = 2.5    # \bar chi_f(C5) = 5/2
FRAC_CLIQUE_COVER_CBAR7 = 7.0 / 3.0  # \bar chi_f(Cbar7) = 7/3
FRAC_CLIQUE_COVER_C7 = 3.5    # \bar chi_f(C7) = 7/2

EPS = 1e-9

REQUIRED_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)

CORE_INEQUALITY_CHECK_IDS = (
    "gate1.validity.Kbar_2",
    "gate1.validity.Kbar_3",
    "gate1.validity.Kbar_4",
    "gate1.submultiplicative.C5_sq",
    "gate1.submultiplicative.C7_sq",
    "gate1.submultiplicative.C7_x_Cbar7",
    "gate2.C5",
    "gate3.C7_below_vartheta",
    "gate3.Cbar7_above_vartheta",
    "complement_duality.C7_Cbar7",
)


def find_paths() -> tuple[Path, Path, Path]:
    here = Path(__file__).resolve()
    repo = None
    for p in [here.parent, *here.parents]:
        if (p / "lakefile.toml").is_file():
            repo = p
            break
    if repo is None:
        raise RuntimeError("could not locate repository root (lakefile.toml)")
    campaign = (
        repo
        / "research"
        / "08_open_exploration"
        / "2026-12-20_2026-12-20_144agent-global-tournament"
    )
    verifier = campaign / "checks" / "verify_candidate.py"
    if not verifier.is_file():
        raise RuntimeError(f"shared verifier not found: {verifier}")
    return repo, campaign, verifier


def make_manifest(cid: str) -> dict:
    return {
        "candidate_id": cid,
        "species": "species2",
        "claim": (
            "Synthetic gate-loophole probe p6-w05: not a mathematical candidate; "
            "this table only exercises the shared Species-2 verifier."
        ),
        "definitions": (
            "Nine synthetic finite values supplied directly by probe code; no graph "
            "functional is defined or claimed."
        ),
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "p6-w05"},
        "novelty": {
            "closest_buckets": [1, 3],
            "why_not_any_closed_bucket": (
                "Synthetic audit fixture, not a candidate and not a closed-bucket "
                "construction; it only probes the Species-2 gate code."
            ),
            "prior_art_queries": [
                "synthetic Species-2 gate loophole fixture",
                "Vrana complement squeeze 7/phi(C7) <= phi(Cbar7) <= phi(C5) <= 2.5",
            ],
        },
    }


def table(
    *,
    Kbar_2: float = 2.0,
    Kbar_3: float = 3.0,
    Kbar_4: float = 4.0,
    C5: float = SQRT5,
    C7: float = 3.30,
    Cbar7: float | None = None,
    C5_sq: float | None = None,
    C7_sq: float | None = None,
    C7_x_Cbar7: float | None = None,
) -> dict[str, float]:
    """Build a nine-key table, defaulting the product keys to exact products."""
    if Cbar7 is None:
        Cbar7 = 7.0 / C7
    if C5_sq is None:
        C5_sq = C5 * C5
    if C7_sq is None:
        C7_sq = C7 * C7
    if C7_x_Cbar7 is None:
        C7_x_Cbar7 = C7 * Cbar7
    return {
        "Kbar_2": float(Kbar_2),
        "Kbar_3": float(Kbar_3),
        "Kbar_4": float(Kbar_4),
        "C5": float(C5),
        "C7": float(C7),
        "Cbar7": float(Cbar7),
        "C5_sq": float(C5_sq),
        "C7_sq": float(C7_sq),
        "C7_x_Cbar7": float(C7_x_Cbar7),
    }


def run_gate_case(
    repo: Path,
    verifier: Path,
    name: str,
    description: str,
    category: str,
    values: dict[str, float],
    expected_passed: bool,
    expected_failed: list[str] | None = None,
    extra_keys: dict[str, float] | None = None,
) -> dict:
    """Write a temporary manifest/evaluator and invoke the shared verifier."""
    expected_failed = list(expected_failed or [])
    full_values = dict(values)
    if extra_keys:
        for k, v in extra_keys.items():
            if k in full_values:
                raise ValueError(f"extra key collides with required key: {k}")
            full_values[k] = float(v)

    with tempfile.TemporaryDirectory(prefix="p6w05_gate_") as td:
        case_dir = Path(td) / "case"
        case_dir.mkdir(parents=True, exist_ok=True)
        evaluator = (
            "import json\n"
            f"values = json.loads({json.dumps(json.dumps(full_values))})\n"
            "print(json.dumps({'species': 'species2', 'values': values}))\n"
        )
        (case_dir / "evaluate.py").write_text(evaluator, encoding="utf-8")
        (case_dir / "manifest.json").write_text(
            json.dumps(make_manifest("P6W05-" + name), indent=2), encoding="utf-8"
        )
        gate_path = case_dir / "gate_result.json"
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        cmd = [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(verifier),
            "--manifest",
            str(case_dir / "manifest.json"),
            "--json-out",
            str(gate_path),
        ]
        proc = subprocess.run(
            cmd,
            cwd=str(repo),
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
        if not gate_path.is_file():
            raise RuntimeError(
                f"verifier wrote no gate_result for {name}: exit={proc.returncode} "
                f"stderr={proc.stderr!r}"
            )
        raw = json.loads(gate_path.read_text(encoding="utf-8"))

    if "error" in raw:
        raise RuntimeError(f"verifier error for {name}: {raw['error']}")
    checks = raw.get("checks", [])
    failed = list(raw.get("failed_checks", []))
    check_results = {c["id"]: bool(c["passed"]) for c in checks}
    check_count = len(checks)
    core_details = [
        {
            "id": c["id"],
            "passed": bool(c["passed"]),
            "observed": c["observed"],
            "required": c["required"],
        }
        for c in checks
        if c["id"] in CORE_INEQUALITY_CHECK_IDS
    ]

    observed_passed = bool(raw.get("passed"))
    expected_exit = 0 if expected_passed else 2
    expected_failed_sorted = sorted(expected_failed)
    observed_failed_sorted = sorted(failed)

    violations = analyze_proved_violations(values)
    if extra_keys:
        violations.extend(analyze_extra_violations(values, extra_keys))
    mentioned_extra = sorted(
        cid
        for cid in check_results
        if any(ek in cid for ek in (extra_keys or {}))
    )

    matches_expected = (
        observed_passed == expected_passed
        and observed_failed_sorted == expected_failed_sorted
        and proc.returncode == expected_exit
    )
    record = {
        "case": name,
        "category": category,
        "description": description,
        "table": values,
        "extra_keys": extra_keys or {},
        "expected_gate_passed": expected_passed,
        "observed_gate_passed": observed_passed,
        "observed_failed_checks": failed,
        "expected_failed_checks": expected_failed,
        "verifier_exit_code": proc.returncode,
        "verifier_expected_exit_code": expected_exit,
        "gate_check_count": check_count,
        "gate_check_results": check_results,
        "core_inequality_checks": core_details,
        "proved_necessary_violations": violations,
        "violation_codes": [x["code"] for x in violations],
        "check_ids_mentioning_extra_keys": mentioned_extra,
        "matches_expected": matches_expected,
    }
    if not matches_expected:
        raise AssertionError(
            f"case {name}: observed passed={observed_passed}, failed={failed}, "
            f"exit={proc.returncode}; expected passed={expected_passed}, "
            f"failed={expected_failed_sorted}, exit={expected_exit}"
        )
    return record


def add_violation(
    out: list[dict],
    code: str,
    classification: str,
    relation: str,
    value: float,
    bound: float,
    basis: str,
    scope: str = "",
) -> None:
    out.append(
        {
            "code": code,
            "classification": classification,
            "relation": relation,
            "value": value,
            "bound": bound,
            "delta": value - bound,
            "basis": basis,
            "scope": scope,
        }
    )


def analyze_proved_violations(v: dict[str, float]) -> list[dict]:
    """Flag violations of map-proved necessary inequalities on the nine keys."""
    out: list[dict] = []

    # --- Kbar normalization, monotonicity, and the product relation ---------
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        if v[key] > m + EPS:
            add_violation(
                out,
                f"Kbar_{m}_above_{m}",
                "PROVED-NECESSARY",
                f"phi(Kbar_{m}) = {m}",
                v[key],
                float(m),
                "Vrana spectral point: (S1) additivity on disjoint union plus "
                "(S4) phi(K_1)=1 give phi(Kbar_m)=m (theory_audit.md line 68). "
                "Map section 1 Gate 1 only lists the >= m half.",
                "PROVED-NECESSARY for Vrana spectral points; a spec omission "
                "relative to the literal one-sided Gate 1 inequality.",
            )
    if v["Kbar_2"] > v["Kbar_3"] + EPS:
        add_violation(
            out,
            "Kbar_2_gt_Kbar_3",
            "PROVED-NECESSARY",
            "phi(Kbar_2) <= phi(Kbar_3)",
            v["Kbar_2"],
            v["Kbar_3"],
            "Co-homomorphism/subgraph monotonicity (S3) for Kbar_2 <= Kbar_3.",
            "Monotonicity is not checked among the Kbar keys.",
        )
    if v["Kbar_3"] > v["Kbar_4"] + EPS:
        add_violation(
            out,
            "Kbar_3_gt_Kbar_4",
            "PROVED-NECESSARY",
            "phi(Kbar_3) <= phi(Kbar_4)",
            v["Kbar_3"],
            v["Kbar_4"],
            "Co-homomorphism/subgraph monotonicity (S3) for Kbar_3 <= Kbar_4.",
            "Monotonicity is not checked among the Kbar keys.",
        )
    bound_kbar4 = v["Kbar_2"] * v["Kbar_2"]
    if v["Kbar_4"] > bound_kbar4 + EPS:
        add_violation(
            out,
            "Kbar_4_gt_Kbar_2_squared",
            "PROVED-NECESSARY",
            "phi(Kbar_4) <= phi(Kbar_2)^2",
            v["Kbar_4"],
            bound_kbar4,
            "Map section 1 line 10 strong-product submultiplicativity on "
            "Kbar_2 x Kbar_2, which is isomorphic to Kbar_4.",
            "Directly a missing submultiplicativity instance among required keys.",
        )

    # --- Co-homomorphism chain and fractional-clique-cover caps ------------
    chain_basis = (
        "Map section 4 lines 80-83: co-homomorphisms Cbar7 <= C5 <= C7 and "
        "strong-product bounds; map line 83 complement squeeze."
    )
    if v["Cbar7"] > v["C5"] + EPS:
        add_violation(
            out,
            "Cbar7_gt_C5",
            "PROVED-NECESSARY",
            "phi(Cbar7) <= phi(C5)",
            v["Cbar7"],
            v["C5"],
            chain_basis,
            "Explicit middle inequality of the map section 4 line 83 squeeze; "
            "not checked by the shared gate.",
        )
    if v["C5"] > v["C7"] + EPS:
        add_violation(
            out,
            "C5_gt_C7",
            "PROVED-NECESSARY",
            "phi(C5) <= phi(C7)",
            v["C5"],
            v["C7"],
            "Co-homomorphism C5 <= C7 and monotonicity (S3); map section 4 "
            "line 80 and theory_audit.md line 48.",
            "Monotonicity not checked by the shared gate.",
        )
    if v["Cbar7"] > v["C7"] + EPS:
        add_violation(
            out,
            "Cbar7_gt_C7",
            "PROVED-NECESSARY",
            "phi(Cbar7) <= phi(C7)",
            v["Cbar7"],
            v["C7"],
            "Co-homomorphism Cbar7 <= C5 <= C7 and monotonicity (S3); map "
            "section 4 lines 80-83.",
            "Monotonicity not checked by the shared gate.",
        )
    if v["C5"] > FRAC_CLIQUE_COVER_C5 + EPS:
        add_violation(
            out,
            "C5_gt_2.5",
            "PROVED-NECESSARY",
            "phi(C5) <= 5/2 = 2.5",
            v["C5"],
            FRAC_CLIQUE_COVER_C5,
            "Map section 4 line 83 complement squeeze; every spectral point "
            "satisfies phi(G) <= fractional clique cover number and "
            "chi_bar_f(C5) = 5/2 (theory_audit.md lines 69-72).",
            "Explicit rightmost inequality of the map line 83 squeeze; not "
            "checked by the shared gate.",
        )
    if v["Cbar7"] > FRAC_CLIQUE_COVER_CBAR7 + EPS:
        add_violation(
            out,
            "Cbar7_gt_7over3",
            "PROVED-NECESSARY",
            "phi(Cbar7) <= 7/3",
            v["Cbar7"],
            FRAC_CLIQUE_COVER_CBAR7,
            "Every spectral point satisfies phi(G) <= chi_bar_f(G) and "
            "chi_bar_f(Cbar7) = 7/3 (theory_audit.md lines 69-72).",
            "Framework-proved cap; not in the map section 4 displayed chain, "
            "and not checked by the shared gate.",
        )
    if v["C7"] > FRAC_CLIQUE_COVER_C7 + EPS:
        add_violation(
            out,
            "C7_gt_3.5",
            "PROVED-NECESSARY",
            "phi(C7) <= 7/2 = 3.5",
            v["C7"],
            FRAC_CLIQUE_COVER_C7,
            "Every spectral point satisfies phi(G) <= chi_bar_f(G) and "
            "chi_bar_f(C7) = 7/2.",
            "Masked by Gate 3 (phi(C7) < vartheta(C7) < 3.5).",
        )

    # --- C7 lower validity bounds ------------------------------------------
    if v["C7"] < ALPHA_C7 - EPS:
        add_violation(
            out,
            "C7_below_alpha_3",
            "PROVED-NECESSARY",
            "phi(C7) >= alpha(C7) = 3",
            v["C7"],
            ALPHA_C7,
            "Validity: every spectral point satisfies phi(G) >= alpha(G) "
            "(theory_audit.md line 67; map section 1 'Valid').",
            "No lower bound on C7 is checked by the shared gate.",
        )
    if v["C7"] < CERTIFIED_THETA_C7_LOWER - EPS:
        add_violation(
            out,
            "C7_below_certified_Theta_lower",
            "PROVED-NECESSARY",
            "phi(C7) >= Theta(C7) >= 3.258840066218353",
            v["C7"],
            CERTIFIED_THETA_C7_LOWER,
            "Map lines 4 and 82-89: certified Lean sandwich 3.258840066218353 "
            "<= Theta(C7); the target window starts at this lower endpoint.",
            "No lower bound on C7 is checked by the shared gate.",
        )

    # --- Validity lower bounds on the three product keys -------------------
    if v["C5_sq"] < ALPHA_C5_SQ - EPS:
        add_violation(
            out,
            "C5_sq_below_alpha_5",
            "PROVED-NECESSARY",
            "phi(C5^2) >= 5",
            v["C5_sq"],
            ALPHA_C5_SQ,
            "Validity phi(G) >= alpha(G) with alpha(C5 x C5) = 5 "
            "(equivalently Theta(C5)^2 = 5); map section 1 'Valid'.",
            "Only the upper bound phi(C5_sq) <= phi(C5)^2 is checked.",
        )
    if v["C7_sq"] < ALPHA_C7_SQ - EPS:
        add_violation(
            out,
            "C7_sq_below_alpha_10",
            "PROVED-NECESSARY",
            "phi(C7^2) >= 10",
            v["C7_sq"],
            ALPHA_C7_SQ,
            "Validity phi(G) >= alpha(G) with alpha(C7 x C7) = 10 (map "
            "section 3; Lean alpha_c7_pow2).",
            "Only the upper bound phi(C7_sq) <= phi(C7)^2 is checked.",
        )
    if v["C7_x_Cbar7"] < ALPHA_C7_X_CBAR7 - EPS:
        add_violation(
            out,
            "C7_x_Cbar7_below_alpha_7",
            "PROVED-NECESSARY",
            "phi(C7 x Cbar7) >= 7",
            v["C7_x_Cbar7"],
            ALPHA_C7_X_CBAR7,
            "Validity phi(G) >= alpha(G); the diagonal {(i,i)} is an "
            "independent set of size 7 in C7 x Cbar7 (for distinct i,j one "
            "needs i~j in both C7 and Cbar7, impossible).",
            "Only the upper bound phi(C7_x_Cbar7) <= phi(C7)phi(Cbar7) is "
            "checked.",
        )

    # --- Vrana spectral-point multiplicativity equality (S2) ---------------
    eq_basis = (
        "Vrana spectral points satisfy (S2) phi(G x H) = phi(G)phi(H) "
        "(theory_audit.md lines 36-41; map section 5 'multiplicative "
        "functionals'). The map section 1 Gate 1 wording only asks for the <= "
        "half."
    )
    eq_scope = (
        "PROVED-NECESSARY for the full Vrana spectral-point class X(G,<=) "
        "referenced in map section 4 line 82; only a scope gap if Species 2 "
        "is read literally as the weaker one-sided submultiplicative class."
    )
    if v["C5_sq"] < v["C5"] * v["C5"] - EPS:
        add_violation(
            out,
            "C5_sq_strictly_below_C5_squared",
            "PROVED-NECESSARY",
            "phi(C5^2) = phi(C5)^2",
            v["C5_sq"],
            v["C5"] * v["C5"],
            eq_basis,
            eq_scope,
        )
    if v["C7_sq"] < v["C7"] * v["C7"] - EPS:
        add_violation(
            out,
            "C7_sq_strictly_below_C7_squared",
            "PROVED-NECESSARY",
            "phi(C7^2) = phi(C7)^2",
            v["C7_sq"],
            v["C7"] * v["C7"],
            eq_basis,
            eq_scope,
        )
    if v["C7_x_Cbar7"] < v["C7"] * v["Cbar7"] - EPS:
        add_violation(
            out,
            "C7_x_Cbar7_strictly_below_product",
            "PROVED-NECESSARY",
            "phi(C7 x Cbar7) = phi(C7)phi(Cbar7)",
            v["C7_x_Cbar7"],
            v["C7"] * v["Cbar7"],
            eq_basis,
            eq_scope,
        )
    return out


def analyze_extra_violations(
    v: dict[str, float], extra_keys: dict[str, float]
) -> list[dict]:
    """Violations exposed only if ignored extra keys are read as function values."""
    out: list[dict] = []
    bounds = {
        "C5_cube": ("C5^3", v["C5"] ** 3),
        "C7_cube": ("C7^3", v["C7"] ** 3),
        "C7_x_C5": ("C7 x C5", v["C7"] * v["C5"]),
        "Cbar7_sq": ("Cbar7^2", v["Cbar7"] ** 2),
        "Cbar7_cube": ("Cbar7^3", v["Cbar7"] ** 3),
        "C5_x_Cbar7": ("C5 x Cbar7", v["C5"] * v["Cbar7"]),
    }
    for key, val in extra_keys.items():
        if key in bounds:
            label, bound = bounds[key]
            if val > bound + EPS:
                add_violation(
                    out,
                    f"extra_{key}_above_{label}_submultiplicative_bound",
                    "PROVED-NECESSARY",
                    f"phi({label}) <= product of factor values",
                    val,
                    bound,
                    "Map section 1 line 10: phi(G x H) <= phi(G)phi(H) for all "
                    "G,H (strong-product submultiplicativity).",
                    "Only visible if the ignored extra key is read as the "
                    "functional's value on that graph; the shared gate never "
                    "reads extra keys.",
                )
    return out


def build_missing_relations() -> list[dict]:
    """Machine-readable list of missing checks, classified PROVED vs HEURISTIC."""
    return [
        {
            "id": "M1_global_submultiplicativity_unchecked_products",
            "relation": "phi(C5^3) <= phi(C5)^3, phi(C7^3) <= phi(C7)^3, "
            "phi(C7 x C5) <= phi(C7)phi(C5), phi(Cbar7^2) <= phi(Cbar7)^2, "
            "and all other strong products",
            "classification": "PROVED-NECESSARY",
            "basis": "Map section 1 line 10 requires strong-product "
            "submultiplicativity for all G,H; the gate checks only three "
            "products and defines no keys for these graphs.",
            "witness_case": "d1_extra_products_ignored_accepted",
        },
        {
            "id": "M2_validity_lower_bounds_products",
            "relation": "phi(C5^2) >= 5, phi(C7^2) >= 10, phi(C7 x Cbar7) >= 7",
            "classification": "PROVED-NECESSARY",
            "basis": "Validity phi(G) >= Theta(G) >= alpha(G); alpha(C5^2)=5, "
            "alpha(C7^2)=10, alpha(C7 x Cbar7) >= 7 (map section 1 'Valid').",
            "witness_case": "a4/a5 tiny; b1/b2/b3 negative",
        },
        {
            "id": "M3_spectral_point_multiplicativity_equality",
            "relation": "phi(G x H) = phi(G)phi(H) on the three checked products",
            "classification": "PROVED-NECESSARY",
            "basis": "Vrana spectral-point axiom (S2), theory_audit.md line 39; "
            "map section 5 calls Species 2 'multiplicative functionals'. The "
            "gate checks only the <= direction. Scope note: for the merely "
            "one-sided class of map section 1 Gate 1 this is not a violation.",
            "witness_case": "a4_submultiplicative_tiny_positive_accepted",
        },
        {
            "id": "M4_Kbar_normalization_upper",
            "relation": "phi(Kbar_m) = m for all m (not just >= m)",
            "classification": "PROVED-NECESSARY",
            "basis": "Spectral point: (S1) additivity on disjoint union plus "
            "phi(K_1)=1 forces phi(Kbar_m)=m (theory_audit.md line 68). Map "
            "section 1 writes only >= m, so this is a gate-spec omission.",
            "witness_case": "c1_Kbar_unbounded_above_accepted",
        },
        {
            "id": "M5_Kbar_monotonicity",
            "relation": "phi(Kbar_2) <= phi(Kbar_3) <= phi(Kbar_4)",
            "classification": "PROVED-NECESSARY",
            "basis": "Co-homomorphism/subgraph monotonicity (S3) for "
            "Kbar_2 <= Kbar_3 <= Kbar_4.",
            "witness_case": "c3_Kbar_not_monotone_accepted",
        },
        {
            "id": "M6_Kbar_submultiplicativity",
            "relation": "phi(Kbar_4) <= phi(Kbar_2)^2  (Kbar_2 x Kbar_2 = Kbar_4)",
            "classification": "PROVED-NECESSARY",
            "basis": "Map section 1 line 10 strong-product submultiplicativity; "
            "Kbar_2 x Kbar_2 is the edgeless 4-vertex graph Kbar_4.",
            "witness_case": "c2_Kbar_4_gt_Kbar_2_squared_accepted",
        },
        {
            "id": "M7_Kbar_coupling_to_C5_C7",
            "relation": "phi(Kbar_m) coupled to phi(C5), phi(C7)",
            "classification": "HEURISTIC/NOT-PROVED",
            "basis": "No displayed theorem (and no axiom needed here) couples "
            "Kbar_m to C5/C7 beyond individual normalization. Their values may "
            "vary independently across gate-passing tables; this is a missing "
            "structural coupling, not a violated proved inequality.",
            "witness_case": "c1 and base share C5/C7 but differ in Kbar; "
            "d4 changes C5 with Kbar fixed",
        },
        {
            "id": "M8_comonotonicity_chain",
            "relation": "phi(Cbar7) <= phi(C5) <= phi(C7)",
            "classification": "PROVED-NECESSARY",
            "basis": "Map section 4 lines 80-83: exact co-homomorphisms "
            "Cbar7 <= C5 <= C7 give monotonicity (S3); theory_audit.md line 48.",
            "witness_case": "d2 (Cbar7 > C5), d3 (C5 > C7)",

        },
        {
            "id": "M9_C5_upper_2.5",
            "relation": "phi(C5) <= 2.5",
            "classification": "PROVED-NECESSARY",
            "basis": "Map section 4 line 83 complement squeeze; fractional "
            "clique cover chi_bar_f(C5)=5/2 bounds every spectral point.",
            "witness_case": "d4_C5_above_2.5_accepted",
        },
        {
            "id": "M10_Cbar7_upper_7over3",
            "relation": "phi(Cbar7) <= 7/3",
            "classification": "PROVED-NECESSARY",
            "basis": "Every spectral point phi(G) <= chi_bar_f(G) and "
            "chi_bar_f(Cbar7)=7/3 (theory_audit.md lines 69-72); this cap is "
            "stronger than the map line 83 chain and is also unchecked.",
            "witness_case": "d5_Cbar7_above_7over3_accepted",
        },
        {
            "id": "M11_C7_lower_validity",
            "relation": "phi(C7) >= 3.258840066218353 (and >= alpha(C7)=3)",
            "classification": "PROVED-NECESSARY",
            "basis": "Validity phi >= Theta; certified Lean lower bound and "
            "map section 4 target window lines 82-89.",
            "witness_case": "d6 (3.20), d7 (2.50)",
        },
        {
            "id": "M12_C7_upper_7",
            "relation": "phi(C7) <= 7",
            "classification": "HEURISTIC/NOT-PROVED (vacuous here)",
            "basis": "Gate 3 already enforces phi(C7) < vartheta(C7) = "
            "3.31766... < 7, so an upper bound like C7 <= 7 is not a gap; the "
            "real missing upper caps are M4, M9, M10 and upper bounds on the "
            "product keys.",
            "witness_case": "none needed (implied by gate3.C7_below_vartheta)",
        },
        {
            "id": "M13_C5_vs_Cbar7_relation",
            "relation": "phi(Cbar7) <= phi(C5) (and no further proved ordering)",
            "classification": "PROVED-NECESSARY",
            "basis": "Same as M8; the shared gate checks neither the ordering "
            "Cbar7 <= C5 nor any C5/Cbar7 ratio relation.",
            "witness_case": "e2_Cbar7_above_C5_accepted",
        },
        {
            "id": "M14_extra_output_keys_ignored",
            "relation": "unknown/extra keys in output.values are ignored",
            "classification": "HEURISTIC/NOT-PROVED (envelope gap)",
            "basis": "The verifier checks only presence/finiteness of the nine "
            "required keys and ignores all extra keys; the output schema is "
            "open-world.",
            "witness_case": "d1_extra_products_ignored_accepted",
        },
    ]


def compute_e_verdict(
    e1_record: dict, e2_record: dict, e3_record: dict
) -> dict:
    v = e1_record["table"]
    lhs = 7.0 / v["C7"]
    rhs = v["Cbar7"]
    items = [
        {
            "name": "7/phi(C7) <= phi(Cbar7)",
            "lhs": lhs,
            "rhs": rhs,
            "holds": lhs <= rhs + EPS,
            "margin_rhs_minus_lhs": rhs - lhs,
        },
        {
            "name": "phi(Cbar7) <= phi(C5)",
            "lhs": v["Cbar7"],
            "rhs": v["C5"],
            "holds": v["Cbar7"] <= v["C5"] + EPS,
            "margin_rhs_minus_lhs": v["C5"] - v["Cbar7"],
        },
        {
            "name": "phi(C5) <= 2.5",
            "lhs": v["C5"],
            "rhs": 2.5,
            "holds": v["C5"] <= 2.5 + EPS,
            "margin_rhs_minus_lhs": 2.5 - v["C5"],
        },
        {
            "name": "phi(C5) <= phi(C7) (co-homomorphism monotonicity)",
            "lhs": v["C5"],
            "rhs": v["C7"],
            "holds": v["C5"] <= v["C7"] + EPS,
            "margin_rhs_minus_lhs": v["C7"] - v["C5"],
        },
    ]
    return {
        "prompt_table": v,
        "gate_passed": e1_record["observed_gate_passed"],
        "inequalities": items,
        "all_four_squeeze_inequalities_hold": all(x["holds"] for x in items[:3]),
        "map_section4_squeeze_violated": not all(x["holds"] for x in items[:3]),
        "answer": (
            "NO: the requested table C7=3.31, Cbar7=2.12, C5=sqrt(5) passes the "
            "gate and DOES NOT violate 7/phi(C7) <= phi(Cbar7) <= phi(C5) <= 2.5; "
            "all four inequalities hold (7/3.31=2.1148036 <= 2.12 <= 2.236068 "
            "<= 2.5). Gate-passing tables that DO violate the squeeze exist: "
            "e2 violates phi(Cbar7) <= phi(C5) and e3 violates phi(C5) <= 2.5."
        ),
        "e2_witness": e2_record["table"],
        "e2_violation_codes": e2_record["violation_codes"],
        "e3_witness": e3_record["table"],
        "e3_violation_codes": e3_record["violation_codes"],
    }


def main() -> int:
    repo, campaign, verifier = find_paths()

    cases: list[dict] = []

    def run(
        name: str,
        description: str,
        category: str,
        values: dict[str, float],
        expected_passed: bool,
        expected_failed: list[str] | None = None,
        extra_keys: dict[str, float] | None = None,
    ) -> dict:
        rec = run_gate_case(
            repo,
            verifier,
            name,
            description,
            category,
            values,
            expected_passed,
            expected_failed,
            extra_keys,
        )
        cases.append(rec)
        return rec

    # ------------------------------------------------------------------ base
    base = table()
    run(
        "base_legal_control",
        "Reference table satisfying every map-proved necessary inequality "
        "considered in this audit; passes the shared gate.",
        "baseline",
        base,
        True,
    )

    # --------------------------------------------------------- (a) direction
    run(
        "a1_supermultiplicative_C5_sq_rejected",
        "C5_sq = C5^2 + 0.01: supermultiplicative table is rejected by "
        "gate1.submultiplicative.C5_sq.",
        "a_direction",
        table(C5_sq=SQRT5 * SQRT5 + 0.01),
        False,
        ["gate1.submultiplicative.C5_sq"],
    )
    run(
        "a2_supermultiplicative_C7_sq_rejected",
        "C7_sq = C7^2 + 0.01: supermultiplicative table is rejected by "
        "gate1.submultiplicative.C7_sq.",
        "a_direction",
        table(C7_sq=3.30 * 3.30 + 0.01),
        False,
        ["gate1.submultiplicative.C7_sq"],
    )
    run(
        "a3_supermultiplicative_C7_x_Cbar7_rejected",
        "C7_x_Cbar7 = C7*Cbar7 + 0.01: supermultiplicative table is rejected "
        "by gate1.submultiplicative.C7_x_Cbar7.",
        "a_direction",
        table(C7_x_Cbar7=3.30 * (7.0 / 3.30) + 0.01),
        False,
        ["gate1.submultiplicative.C7_x_Cbar7"],
    )
    run(
        "a4_submultiplicative_tiny_positive_accepted",
        "All three product values replaced by 1e-300: strictly "
        "submultiplicative tiny values are accepted.",
        "a_direction",
        table(C5_sq=1e-300, C7_sq=1e-300, C7_x_Cbar7=1e-300),
        True,
    )
    run(
        "a5_submultiplicative_zero_accepted",
        "All three product values replaced by 0.0: accepted.",
        "a_direction",
        table(C5_sq=0.0, C7_sq=0.0, C7_x_Cbar7=0.0),
        True,
    )

    # ------------------------------------------------- (b) negative products
    run(
        "b1_negative_C5_sq_accepted",
        "C5_sq = -1.0 (garbage negative product value) is accepted.",
        "b_negative_products",
        table(C5_sq=-1.0),
        True,
    )
    run(
        "b2_negative_C7_sq_accepted",
        "C7_sq = -7.0 (garbage negative product value) is accepted.",
        "b_negative_products",
        table(C7_sq=-7.0),
        True,
    )
    run(
        "b3_negative_C7_x_Cbar7_accepted",
        "C7_x_Cbar7 = -3.5 (garbage negative product value) is accepted.",
        "b_negative_products",
        table(C7_x_Cbar7=-3.5),
        True,
    )

    # --------------------------------------------------------------- (c) Kbar
    run(
        "c1_Kbar_unbounded_above_accepted",
        "Kbar_2=1e6, Kbar_3=1e12, Kbar_4=1e18: unbounded above, accepted.",
        "c_Kbar",
        table(Kbar_2=1e6, Kbar_3=1e12, Kbar_4=1e18),
        True,
    )
    run(
        "c2_Kbar_4_gt_Kbar_2_squared_accepted",
        "Kbar_2=2, Kbar_3=3, Kbar_4=100: violates Kbar_4 <= Kbar_2^2 "
        "(Kbar_2 x Kbar_2 = Kbar_4) yet accepted.",
        "c_Kbar",
        table(Kbar_2=2.0, Kbar_3=3.0, Kbar_4=100.0),
        True,
    )
    run(
        "c3_Kbar_not_monotone_accepted",
        "Kbar_2=10, Kbar_3=3, Kbar_4=4: violates Kbar_2 <= Kbar_3 <= Kbar_4 "
        "yet accepted.",
        "c_Kbar",
        table(Kbar_2=10.0, Kbar_3=3.0, Kbar_4=4.0),
        True,
    )

    # ------------------------------------------------------ (d) missing checks
    extras = {
        "C5_cube": 1e9,
        "C7_cube": 1e9,
        "C7_x_C5": 1e9,
        "Cbar7_sq": 1e9,
        "Cbar7_cube": 1e9,
        "C5_x_Cbar7": 1e9,
    }
    run(
        "d1_extra_products_ignored_accepted",
        "Extra output keys C5_cube, C7_cube, C7_x_C5, Cbar7_sq, Cbar7_cube, "
        "C5_x_Cbar7 set to 1e9 are ignored; gate passes and no check ID "
        "mentions them.",
        "d_missing_products_and_ordering",
        table(),
        True,
        extra_keys=extras,
    )
    run(
        "d2_Cbar7_gt_C5_accepted",
        "C5=sqrt5, C7=3.30, Cbar7=2.30: passes gate while violating "
        "phi(Cbar7) <= phi(C5).",
        "d_missing_products_and_ordering",
        table(C5=SQRT5, C7=3.30, Cbar7=2.30),
        True,
    )
    run(
        "d3_C5_gt_C7_accepted",
        "C5=3.30, C7=3.26, Cbar7=2.20: passes gate while violating "
        "phi(C5) <= phi(C7) and phi(C5) <= 2.5.",
        "d_missing_products_and_ordering",
        table(C5=3.30, C7=3.26, Cbar7=2.20),
        True,
    )
    run(
        "d4_C5_above_2.5_accepted",
        "C5=2.60, C7=3.30, Cbar7=7/3.30: passes gate while violating "
        "phi(C5) <= 2.5 only.",
        "d_missing_products_and_ordering",
        table(C5=2.60, C7=3.30),
        True,
    )
    run(
        "d5_Cbar7_above_7over3_accepted",
        "C5=2.50, C7=3.30, Cbar7=2.50: passes gate while violating "
        "phi(Cbar7) <= 7/3 (all four squeeze-chain inequalities still hold).",
        "d_missing_products_and_ordering",
        table(C5=2.50, C7=3.30, Cbar7=2.50),
        True,
    )
    run(
        "d6_C7_below_certified_Theta_lower_accepted",
        "C5=2.25, C7=3.20, Cbar7=2.20: passes gate while violating "
        "phi(C7) >= 3.258840066218353 (the map section 4 target-window lower "
        "endpoint), with C7_sq=10.24 >= 10 still valid.",
        "d_missing_products_and_ordering",
        table(C5=2.25, C7=3.20, Cbar7=2.20),
        True,
    )
    run(
        "d7_C7_below_alpha_accepted",
        "C5=2.80, C7=2.50, Cbar7=2.80: passes gate while violating "
        "phi(C7) >= alpha(C7)=3 and several caps.",
        "d_missing_products_and_ordering",
        table(C5=2.80, C7=2.50, Cbar7=2.80),
        True,
    )

    # ------------------------------------- (e) Vrana complement squeeze
    e1 = run(
        "e1_prompt_table_C7_3p31_Cbar7_2p12_C5_sqrt5",
        "Requested table C7=3.31, Cbar7=2.12, C5=sqrt5 (product 7.0172): "
        "passes gate and satisfies all four map section 4 squeeze inequalities.",
        "e_vrana_squeeze",
        table(C5=SQRT5, C7=3.31, Cbar7=2.12),
        True,
    )
    e2 = run(
        "e2_Cbar7_above_C5_accepted",
        "C5=sqrt5, C7=3.258840066218353, Cbar7=2.30: passes gate while "
        "violating phi(Cbar7) <= phi(C5).",
        "e_vrana_squeeze",
        table(C5=SQRT5, C7=CERTIFIED_THETA_C7_LOWER, Cbar7=2.30),
        True,
    )
    e3 = run(
        "e3_C5_above_2.5_accepted",
        "C5=2.75, C7=3.31, Cbar7=2.12: passes gate while violating "
        "phi(C5) <= 2.5.",
        "e_vrana_squeeze",
        table(C5=2.75, C7=3.31, Cbar7=2.12),
        True,
    )

    # -------------------------------------------------- negative gate controls
    run(
        "n1_C7_at_vartheta_rejected",
        "C7 = vartheta(C7) boundary (strict inequality) is rejected by "
        "gate3.C7_below_vartheta.",
        "n_negative_controls",
        table(C5=2.40, C7=VARTHETA_C7, Cbar7=2.20),
        False,
        ["gate3.C7_below_vartheta"],
    )
    run(
        "n2_Cbar7_at_threshold_rejected",
        "Cbar7 = 7/vartheta(C7) boundary: strict gate3.Cbar7_above_vartheta "
        "fails, and because C7 < vartheta the complement product also drops "
        "below 7.",
        "n_negative_controls",
        table(C5=2.40, C7=3.31, Cbar7=VARTHETA_C7_COMP),
        False,
        ["gate3.Cbar7_above_vartheta", "complement_duality.C7_Cbar7"],
    )
    run(
        "n3_complement_duality_below_7_rejected",
        "C7=3.30, Cbar7=2.115 (product 6.9795 < 7): rejected only by "
        "complement_duality.C7_Cbar7.",
        "n_negative_controls",
        table(C5=SQRT5, C7=3.30, Cbar7=2.115),
        False,
        ["complement_duality.C7_Cbar7"],
    )
    run(
        "n4_C5_below_sqrt5_rejected",
        "C5=2.23 < sqrt5: rejected only by gate2.C5.",
        "n_negative_controls",
        table(C5=2.23),
        False,
        ["gate2.C5"],
    )
    run(
        "n5_Kbar4_below_4_rejected",
        "Kbar_4=3.99 < 4: rejected only by gate1.validity.Kbar_4.",
        "n_negative_controls",
        table(Kbar_4=3.99),
        False,
        ["gate1.validity.Kbar_4"],
    )

    # --------------------------------------------------------- assertions
    assertions = 0

    def expect(cond: bool, msg: str) -> None:
        nonlocal assertions
        assertions += 1
        if not cond:
            raise AssertionError(msg)

    for rec in cases:
        expect(rec["matches_expected"], f"case mismatch: {rec['case']}")

    by_name = {rec["case"]: rec for rec in cases}

    # (a) direction
    expect(
        by_name["a4_submultiplicative_tiny_positive_accepted"]["observed_gate_passed"]
        and "C5_sq_below_alpha_5"
        in by_name["a4_submultiplicative_tiny_positive_accepted"]["violation_codes"]
        and "C5_sq_strictly_below_C5_squared"
        in by_name["a4_submultiplicative_tiny_positive_accepted"]["violation_codes"],
        "tiny submultiplicative table should be accepted and flagged",
    )
    # (b) negative
    for nm, code in (
        ("b1_negative_C5_sq_accepted", "C5_sq_below_alpha_5"),
        ("b2_negative_C7_sq_accepted", "C7_sq_below_alpha_10"),
        ("b3_negative_C7_x_Cbar7_accepted", "C7_x_Cbar7_below_alpha_7"),
    ):
        expect(
            by_name[nm]["observed_gate_passed"] and code in by_name[nm]["violation_codes"],
            f"{nm} should be accepted and contain {code}",
        )
    # (c) Kbar
    expect(
        "Kbar_4_gt_Kbar_2_squared" in by_name["c2_Kbar_4_gt_Kbar_2_squared_accepted"]["violation_codes"],
        "c2 should violate Kbar_4 <= Kbar_2^2",
    )
    expect(
        "Kbar_2_gt_Kbar_3" in by_name["c3_Kbar_not_monotone_accepted"]["violation_codes"],
        "c3 should violate Kbar_2 <= Kbar_3",
    )
    # (d) extras and caps
    d1 = by_name["d1_extra_products_ignored_accepted"]
    expect(d1["observed_gate_passed"], "d1 should pass")
    expect(
        d1["check_ids_mentioning_extra_keys"] == [],
        "no check id should mention extra keys",
    )
    expect(
        len([c for c in d1["violation_codes"] if c.startswith("extra_")]) == 6,
        "all six extra product violations should be flagged",
    )
    expect(
        by_name["d2_Cbar7_gt_C5_accepted"]["violation_codes"] == ["Cbar7_gt_C5"],
        "d2 should violate only Cbar7 <= C5",
    )
    expect(
        sorted(by_name["d3_C5_gt_C7_accepted"]["violation_codes"])
        == ["C5_gt_2.5", "C5_gt_C7"],
        "d3 should violate C5<=C7 and C5<=2.5",
    )
    expect(
        by_name["d4_C5_above_2.5_accepted"]["violation_codes"] == ["C5_gt_2.5"],
        "d4 should violate only C5<=2.5",
    )
    expect(
        by_name["d5_Cbar7_above_7over3_accepted"]["violation_codes"]
        == ["Cbar7_gt_7over3"],
        "d5 should violate only Cbar7<=7/3",
    )
    expect(
        by_name["d6_C7_below_certified_Theta_lower_accepted"]["violation_codes"]
        == ["C7_below_certified_Theta_lower"],
        "d6 should violate only the certified Theta lower bound on C7",
    )
    # (e) squeeze
    expect(
        by_name["e1_prompt_table_C7_3p31_Cbar7_2p12_C5_sqrt5"]["violation_codes"] == [],
        "prompt table e1 should have no proved violations",
    )
    expect(
        by_name["e2_Cbar7_above_C5_accepted"]["violation_codes"] == ["Cbar7_gt_C5"],
        "e2 should violate only Cbar7 <= C5",
    )
    expect(
        by_name["e3_C5_above_2.5_accepted"]["violation_codes"] == ["C5_gt_2.5"],
        "e3 should violate only C5 <= 2.5",
    )

    e_verdict = compute_e_verdict(e1, e2, e3)
    expect(
        e_verdict["all_four_squeeze_inequalities_hold"]
        and not e_verdict["map_section4_squeeze_violated"],
        "requested table should satisfy the full squeeze",
    )
    expect(
        e2["observed_gate_passed"] and e2["violation_codes"] == ["Cbar7_gt_C5"],
        "e2 should be a passing squeeze violation",
    )
    expect(
        e3["observed_gate_passed"] and e3["violation_codes"] == ["C5_gt_2.5"],
        "e3 should be a passing squeeze violation",
    )

    # ----------------------------------------------------------- static audit
    gate_checked = [
        {
            "check_id": "output.values_present",
            "condition": "all nine required keys present in output.values; extra keys ignored",
        },
        {
            "check_id": "output.values_finite",
            "condition": "all nine required values finite numbers (bool excluded)",
        },
        {
            "check_id": "gate1.validity.Kbar_2",
            "condition": "Kbar_2 >= 2 - 1e-12",
        },
        {
            "check_id": "gate1.validity.Kbar_3",
            "condition": "Kbar_3 >= 3 - 1e-12",
        },
        {
            "check_id": "gate1.validity.Kbar_4",
            "condition": "Kbar_4 >= 4 - 1e-12",
        },
        {
            "check_id": "gate1.submultiplicative.C5_sq",
            "condition": "C5_sq <= C5*C5 + 1e-12  (upper bound only)",
        },
        {
            "check_id": "gate1.submultiplicative.C7_sq",
            "condition": "C7_sq <= C7*C7 + 1e-12  (upper bound only)",
        },
        {
            "check_id": "gate1.submultiplicative.C7_x_Cbar7",
            "condition": "C7_x_Cbar7 <= C7*Cbar7 + 1e-12  (upper bound only)",
        },
        {
            "check_id": "gate2.C5",
            "condition": "C5 >= sqrt(5) - 1e-12",
        },
        {
            "check_id": "gate3.C7_below_vartheta",
            "condition": "C7 < vartheta(C7) (strict, no tolerance)",
        },
        {
            "check_id": "gate3.Cbar7_above_vartheta",
            "condition": "Cbar7 > 7/vartheta(C7) (strict, no tolerance)",
        },
        {
            "check_id": "complement_duality.C7_Cbar7",
            "condition": "C7*Cbar7 >= 7 - 1e-9",
        },
    ]

    violations_by_case = {
        rec["case"]: rec["violation_codes"] for rec in cases if rec["violation_codes"]
    }
    passing_cases = [rec["case"] for rec in cases if rec["observed_gate_passed"]]
    failing_cases = [rec["case"] for rec in cases if not rec["observed_gate_passed"]]

    result = {
        "audit": "pod6_redteam/p6-w05 Species-2 submultiplicativity and gate-loophole audit",
        "gate_verifier": str(
            verifier.relative_to(repo)
        ),
        "gate_verifier_sha256": hashlib.sha256(verifier.read_bytes()).hexdigest(),
        "gate_version": "2026-12-20-v1",
        "method": (
            "black-box subprocess probes: temporary manifest.json + evaluate.py "
            "per case; no import of checks/verify_candidate.py"
        ),
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "alpha_C5": 2.0,
            "alpha_C7": ALPHA_C7,
            "alpha_C5_sq": ALPHA_C5_SQ,
            "alpha_C7_sq": ALPHA_C7_SQ,
            "alpha_C7_x_Cbar7_lower": ALPHA_C7_X_CBAR7,
            "certified_Theta_C7_lower": CERTIFIED_THETA_C7_LOWER,
            "chi_bar_f_C5": FRAC_CLIQUE_COVER_C5,
            "chi_bar_f_C7": FRAC_CLIQUE_COVER_C7,
            "chi_bar_f_Cbar7": FRAC_CLIQUE_COVER_CBAR7,
        },
        "gate_checked_inequalities": gate_checked,
        "gate_missing_or_unchecked_relations": build_missing_relations(),
        "verdict_on_prompt_table_e": e_verdict,
        "cases": cases,
        "violations_by_case": violations_by_case,
        "summary": {
            "cases_total": len(cases),
            "passing_cases": passing_cases,
            "failing_cases": failing_cases,
            "passing_case_count": len(passing_cases),
            "failing_case_count": len(failing_cases),
            "gate_passing_cases_with_proved_necessary_violations": sorted(
                rec["case"]
                for rec in cases
                if rec["observed_gate_passed"] and rec["violation_codes"]
            ),
            "assertions_passed": assertions,
            "assertions_failed": 0,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
