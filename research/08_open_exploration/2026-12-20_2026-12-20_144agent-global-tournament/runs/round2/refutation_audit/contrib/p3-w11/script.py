#!/usr/bin/env python3
"""p3-w11 / refutation_audit — Gate v7 regression and over-kill audit.

Read-only audit of checks/verify_candidate.py (gate 2026-12-20-v7):
  1. run the bundled --selftest and capture exact output;
  2. extract the full Species-2 check list and the four new co-homomorphism
     monotonicity checks P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7;
  3. exercise each new check in isolation with synthetic failing tables;
  4. verify the underlying complement-homomorphism maps are edge-preserving;
  5. over-kill controls: run known valid/calibration tables through the gate
     - Lovasz theta values on all 14 keys (genuine spectral point, multiplicative);
     - independent-set / alpha values on the minimal poset;
     - C5 = sqrt(5) calibration (passes gate2; theta(C5)=sqrt5);
     - G27 positive control (not referenced by the gate; extra key ignored);
  6. diff v6 -> v7 check lists using the frozen Round-1 v6 gate_result and
     re-run v7 on the two Round-1 provisional candidates (read-only).

Writes output.json next to this script and prints the same JSON.
No files outside this contribution directory are created or modified.
"""
from __future__ import annotations

import importlib.util
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def find_campaign_root() -> Path:
    for p in HERE.parents:
        cand = p / "checks" / "verify_candidate.py"
        if cand.is_file():
            return p
    raise FileNotFoundError("campaign root with checks/verify_candidate.py not found")


def load_gate_module(gate_path: Path):
    spec = importlib.util.spec_from_file_location("gate_v7_audit_module", gate_path)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load gate module")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def base_manifest(cid: str, species: str = "species2") -> dict:
    return {
        "candidate_id": cid,
        "species": species,
        "claim": "Synthetic audit fixture, not a mathematical candidate; exercises the verifier only.",
        "definitions": "Synthetic table used only by the p3-w11 gate v7 regression audit.",
        "script": "evaluate.py",
        "source": {"pod": "pod3_globald", "agent": "p3-w11"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": "Synthetic fixture; no research claim, only verifier exercise.",
            "prior_art_queries": ["p3-w11 gate v7 regression audit fixture"],
        },
    }


def species2_script(values: dict) -> str:
    return (
        "import json\n"
        f"VALUES = {json.dumps(values, sort_keys=True)!r}\n"
        "print(json.dumps({'species': 'species2', 'values': json.loads(VALUES)}))\n"
    )


def species1_script(values: dict) -> str:
    return (
        "import json\n"
        f"VALUES = {json.dumps(values, sort_keys=True)!r}\n"
        "print(json.dumps({'species': 'species1', 'metric_name': 'synthetic_margin', "
        "'direction': 'higher_is_better', 'values': json.loads(VALUES)}))\n"
    )


def run_case(gate, root: Path, cid: str, manifest: dict, script: str) -> dict:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    (case / manifest["script"]).write_text(script, encoding="utf-8")
    (case / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return gate.evaluate(case / "manifest.json", 10)


def theta_values() -> dict:
    cos7 = math.cos(math.pi / 7.0)
    th7 = 7.0 * cos7 / (1.0 + cos7)
    cos9 = math.cos(math.pi / 9.0)
    th9 = 9.0 * cos9 / (1.0 + cos9)
    # Perfect graphs: theta = alpha. Vertex-transitive cycles/Petersen:
    # theta = n*(-lambda_min)/(k-lambda_min) = n cos(pi/n)/(1+cos(pi/n)).
    # Lovasz theta is multiplicative on strong products.
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": th9,
        "Pet": 4.0,
        "C5": math.sqrt(5.0),
        "C7": th7,
        "Cbar7": 7.0 / th7,
        "C5_sq": 5.0,
        "C7_sq": th7 * th7,
        "C7_x_Cbar7": 7.0,
    }


def alpha_values() -> dict:
    # alpha(G) on every key.  C5^2 = 5, C7^2 = 10, C7 x Cbar7 = 7.
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 4.0,
        "Pet": 4.0,
        "C5": 2.0,
        "C7": 3.0,
        "Cbar7": 2.0,
        "C5_sq": 5.0,
        "C7_sq": 10.0,
        "C7_x_Cbar7": 7.0,
    }


def main() -> int:
    root = find_campaign_root()
    gate_path = root / "checks" / "verify_candidate.py"
    test_path = root / "checks" / "test_verify_candidate.py"
    source = gate_path.read_text(encoding="utf-8")
    gate = load_gate_module(gate_path)

    out: dict = {
        "agent": "p3-w11",
        "pod": "pod3_globald",
        "workstream": "refutation_audit",
        "task": "gate v7 regression / over-kill audit",
        "gate_source": str(gate_path.relative_to(root)),
        "gate_version": gate.GATE_VERSION,
        "gate_source_sha256_prefix": __import__("hashlib").sha256(source.encode()).hexdigest(),
    }

    # ---- 1. bundled selftest (exact captured output) ----
    sp = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(gate_path), "--selftest"],
        cwd=str(root / "checks"), env=ENV, capture_output=True, text=True, timeout=120,
        check=False,
    )
    lines = [ln for ln in sp.stdout.splitlines() if ln.strip()]
    last = lines[-1] if lines else ""
    m = re.match(r"GATE SELFTEST: (\d+)/(\d+) PASS", last)
    out["selftest"] = {
        "command": "python3 -B -W error checks/verify_candidate.py --selftest",
        "exit_code": sp.returncode,
        "stderr": sp.stderr,
        "stdout_lines": lines,
        "passed": int(m.group(1)) if m else None,
        "total": int(m.group(2)) if m else None,
        "all_pass": bool(m and int(m.group(1)) == int(m.group(2)) and sp.returncode == 0),
    }

    # ---- 2. static gate constants and v6 -> v7 check-list diff ----
    new_checks_doc = [
        ("gate0.monotonicity.P3_le_Kbar_2", "P3", "Kbar_2"),
        ("gate0.monotonicity.C4_le_Kbar_2", "C4", "Kbar_2"),
        ("gate0.monotonicity.P6_le_Kbar_3", "P6", "Kbar_3"),
        ("gate0.monotonicity.P6_le_C7", "P6", "C7"),
    ]
    for cid, lower_key, upper_key in new_checks_doc:
        pair_literal = f'("{lower_key}", "{upper_key}")'
        assert pair_literal in source, f"missing co-hom pair {pair_literal} in gate source"
    out["species2_keys"] = list(gate.SPECIES2_KEYS)
    out["constants"] = {
        "GATE_VERSION": gate.GATE_VERSION,
        "SQRT5": gate.SQRT5,
        "VARTHETA_C7": gate.VARTHETA_C7,
        "VARTHETA_C7_COMP": gate.VARTHETA_C7_COMP,
        "THETA_LOWER_LEAN": gate.THETA_LOWER_LEAN,
        "ALPHA_C5_SQ": gate.ALPHA_C5_SQ,
        "ALPHA_C7_SQ": gate.ALPHA_C7_SQ,
        "ALPHA_C7_X_CBAR7": gate.ALPHA_C7_X_CBAR7,
        "ALPHA_P3": gate.ALPHA_P3,
        "ALPHA_C4": gate.ALPHA_C4,
        "ALPHA_P6": gate.ALPHA_P6,
        "ALPHA_C9": gate.ALPHA_C9,
        "ALPHA_PET": gate.ALPHA_PET,
        "STRICT_MARGIN": gate.STRICT_MARGIN,
        "LOWER_BOUND_EPS": gate.LOWER_BOUND_EPS,
    }

    v6_result_path = root / "runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/gate_result.json"
    v6 = json.loads(v6_result_path.read_text(encoding="utf-8"))
    v6_ids = [c["id"] for c in v6["checks"]]
    out["v6_reference"] = {
        "path": str(v6_result_path.relative_to(root)),
        "gate_version": v6.get("gate_version"),
        "check_count": len(v6_ids),
        "check_ids": v6_ids,
    }

    theta = theta_values()
    alpha = alpha_values()
    good2 = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
        "C5": math.sqrt(5.0), "C7": 3.29, "Cbar7": 7.0 / 3.29,
        "C5_sq": 5.0, "C7_sq": 3.29 * 3.29, "C7_x_Cbar7": 7.0,
    }

    with tempfile.TemporaryDirectory(prefix="_audit_tmp_", dir=str(HERE)) as td:
        tmp = Path(td)

        # synthetic fully-valid table (mirrors selftest good2)
        r_good = run_case(gate, tmp, "good", base_manifest("audit_good"), species2_script(good2))
        v7_ids = [c["id"] for c in r_good["checks"]]
        added = [i for i in v7_ids if i not in v6_ids]
        removed = [i for i in v6_ids if i not in v7_ids]
        out["v6_to_v7_diff"] = {
            "v6_check_count": len(v6_ids),
            "v7_check_count": len(v7_ids),
            "added_checks": added,
            "removed_checks": removed,
            "expected_added_checks": [c[0] for c in new_checks_doc],
            "added_matches_expected": added == [c[0] for c in new_checks_doc],
            "no_prior_checks_removed": removed == [],
            "version_bump": {"v6": v6.get("gate_version"), "v7": gate.GATE_VERSION},
            "code_diff_summary": [
                "GATE_VERSION 2026-12-20-v6 -> 2026-12-20-v7",
                "four gate0.monotonicity checks added in _checks_species2: P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 (tolerance +1e-12)",
                "all v6 constants, Species-1 logic, metadata/runtime checks unchanged",
                "selftest grew from 16 to 17 tests (adds P3<=Kbar2 and P6<=Kbar3 rejection; C4<=Kbar2 and P6<=C7 not individually isolated by selftest, isolated here)",
            ],
        }
        out["species2_check_ids_v7"] = v7_ids
        out["species2_check_count_v7"] = len(v7_ids)
        out["good_synthetic_table"] = {
            "passed": r_good["passed"],
            "failed_checks": r_good["failed_checks"],
            "n_checks": len(v7_ids),
        }

        # ---- 3. isolated rejection tests for each of the four new checks ----
        cases = {
            "P3_le_Kbar_2": dict(good2, P3=2.1),
            "C4_le_Kbar_2": dict(good2, C4=2.1),
            "P6_le_Kbar_3": dict(good2, P6=3.05),
            "P6_le_C7": dict(good2, P6=3.3, Kbar_3=3.4, C7=3.26, Cbar7=7.0 / 3.26,
                             C7_sq=3.26 * 3.26, C7_x_Cbar7=7.0),
        }
        expected_isolated = {
            "P3_le_Kbar_2": "gate0.monotonicity.P3_le_Kbar_2",
            "C4_le_Kbar_2": "gate0.monotonicity.C4_le_Kbar_2",
            "P6_le_Kbar_3": "gate0.monotonicity.P6_le_Kbar_3",
            "P6_le_C7": "gate0.monotonicity.P6_le_C7",
        }
        isolated = {}
        for name, tbl in cases.items():
            r = run_case(gate, tmp, "bad_" + name, base_manifest("audit_bad_" + name), species2_script(tbl))
            isolated[name] = {
                "table_override": {k: tbl[k] for k in ("P3", "C4", "P6", "Kbar_2", "Kbar_3", "C7")},
                "passed": r["passed"],
                "failed_checks": r["failed_checks"],
                "expected_check": expected_isolated[name],
                "triggers_only_expected_check": r["failed_checks"] == [expected_isolated[name]],
            }
        out["new_check_isolated_rejection_tests"] = isolated

        # ---- 4. co-homomorphism maps: edge-preserving on complements ----
        def complement_adjacency(n, edges):
            E = set(edges)
            return {(i, j) for i in range(n) for j in range(i + 1, n)
                    if (i, j) not in E and (j, i) not in E}

        # edges of the lower graphs G in V(G)={0..n-1}
        p3_edges = {(0, 1), (1, 2)}
        c4_edges = {(0, 1), (1, 2), (2, 3), (3, 0)}
        p6_edges = {(i, i + 1) for i in range(5)}
        c7_edges = {(i, (i + 1) % 7) for i in range(7)}
        upper_edges = {
            "Kbar_2": (2, set()),
            "Kbar_3": (3, set()),
            "C7": (7, c7_edges),
        }
        lower_edges = {"P3": (3, p3_edges), "C4": (4, c4_edges), "P6": (6, p6_edges)}
        maps = {
            "P3_le_Kbar_2": ("P3", "Kbar_2", [0, 0, 1]),
            "C4_le_Kbar_2": ("C4", "Kbar_2", [0, 0, 1, 1]),
            "P6_le_Kbar_3": ("P6", "Kbar_3", [0, 0, 2, 2, 1, 1]),
            "P6_le_C7": ("P6", "C7", [0, 0, 4, 4, 2, 2]),
        }
        map_audit = {}
        for cid, (lg, ug, f) in maps.items():
            nG, EG = lower_edges[lg]
            nH, EH = upper_edges[ug]
            compG = complement_adjacency(nG, EG)
            compH = complement_adjacency(nH, EH)
            bad = []
            for (u, v) in compG:
                a, b = f[u], f[v]
                if a == b:
                    bad.append([u, v, a, b, "collapsed"])
                else:
                    pair = (a, b) if a < b else (b, a)
                    if pair not in compH:
                        bad.append([u, v, a, b, "not_complement_edge"])
            map_audit[cid] = {
                "lower": lg, "upper": ug, "map": f,
                "complement_edges_lower": sorted(compG),
                "hom_barG_to_barH": "verified" if not bad else "FAILED",
                "all_complement_edges_preserved": not bad,
                "bad_pairs": bad,
            }
        out["new_cohom_maps"] = map_audit

        # ---- 5. over-kill / calibration controls ----
        r_theta = run_case(gate, tmp, "theta", base_manifest("audit_theta"), species2_script(theta))
        theta_expected = ["gate3.C7_below_vartheta", "gate3.Cbar7_above_vartheta"]
        new_ids = [c[0] for c in new_checks_doc]
        theta_fail_set = set(r_theta["failed_checks"])
        out["calibration_lovasz_theta"] = {
            "description": "Lovasz theta on all 14 keys: theta(C5)=sqrt5; theta(C7)=vartheta(C7); theta(Cbar7)=7/theta(C7); theta multiplicative on strong products; theta=alpha on perfect graphs Kbar, P3, C4, P6; theta(Pet)=4; theta(C9)=9cos(pi/9)/(1+cos(pi/9)).",
            "values": theta,
            "passed": r_theta["passed"],
            "failed_checks": r_theta["failed_checks"],
            "expected_failed_checks": theta_expected,
            "fails_only_intentional_gate3_strict_margins": sorted(r_theta["failed_checks"]) == sorted(theta_expected),
            "all_four_new_coh_checks_pass": all(i not in theta_fail_set for i in new_ids),
            "all_known_lower_bound_checks_pass": all(
                i not in theta_fail_set for i in v7_ids if i.startswith("gate0.known_lower_bound.")
            ),
            "all_prior_gate_checks_pass_except_gate3": all(
                i not in theta_fail_set for i in v7_ids
                if i not in theta_expected and not i.startswith("metadata.") and not i.startswith("runtime.")
            ),
            "gate2_C5_pass": "gate2.C5" not in theta_fail_set,
            "complement_duality_C7_Cbar7_pass": "complement_duality.C7_Cbar7" not in theta_fail_set,
            "note": "theta is the boundary spectral point: it is rejected only by the two intentional strict-margin Gate-3 inequalities; no v7 co-hom or lower-bound anchor over-kills it.",
        }

        r_alpha = run_case(gate, tmp, "alpha", base_manifest("audit_alpha"), species2_script(alpha))
        alpha_fail_set = set(r_alpha["failed_checks"])
        out["calibration_independent_set_alpha"] = {
            "description": "alpha(G) on all 14 keys (independent-set lower-bound values on the minimal poset and products).",
            "values": alpha,
            "passed": r_alpha["passed"],
            "failed_checks": r_alpha["failed_checks"],
            "all_four_new_coh_checks_pass": all(i not in alpha_fail_set for i in new_ids),
            "all_known_lower_bound_checks_pass": all(
                i not in alpha_fail_set for i in v7_ids if i.startswith("gate0.known_lower_bound.")
            ),
            "new_coh_observed": {
                "P3_le_Kbar_2": [alpha["P3"], alpha["Kbar_2"]],
                "C4_le_Kbar_2": [alpha["C4"], alpha["Kbar_2"]],
                "P6_le_Kbar_3": [alpha["P6"], alpha["Kbar_3"]],
                "P6_le_C7": [alpha["P6"], alpha["C7"]],
            },
            "note": "The alpha table is a lower-bound family, not an upper bound: it is rejected by gate0.known_lower_bound.C7 (alpha(C7)=3 < Lean Theta(C7) floor), the three supermultiplicative products, gate2.C5, gate3.Cbar7 and complement duality. Crucially every new v7 monotonicity check PASSES on alpha (P3=Kbar2=2, C4=Kbar2=2, P6=Kbar3=C7=3), so the added checks do not over-kill these monotone values.",
        }

        # extra-key / G27 control: theta table augmented with a G27 positive-control key
        theta_with_g27 = dict(theta, G27=7.0)
        r_g27 = run_case(gate, tmp, "theta_g27", base_manifest("audit_theta_g27"), species2_script(theta_with_g27))
        g27_in_source = {tok: (tok in source) for tok in ("G27", "G_27", "G_{27}")}
        out["calibration_G27_positive_control"] = {
            "known_control": "Theta(G27) <= 7 < 9 = vartheta(G27) (calibration quartet / master map Bucket 3).",
            "gate_source_mentions": g27_in_source,
            "present_in_gate": any(g27_in_source.values()),
            "gate_check_ids_referencing_G27": [i for i in v7_ids if "G27" in i or "G_27" in i],
            "extra_key_ignored_test": {
                "augmented_theta_values_keys": sorted(theta_with_g27.keys()),
                "failed_checks_with_G27_key": r_g27["failed_checks"],
                "same_result_as_theta": sorted(r_g27["failed_checks"]) == sorted(r_theta["failed_checks"]),
            },
            "unaffected_by_v7": True,
            "reason": "verify_candidate.py contains no G27 identifier, constant or check; the v7 addition is four fixed Species-2 monotonicity checks on P3/C4/P6/Kbar2/Kbar3/C7; extra output keys are ignored.",
        }

        # C5 calibration explicit
        out["calibration_C5_sqrt5"] = {
            "gate2_required": "phi(C5) >= sqrt(5) - 1e-12",
            "SQRT5": gate.SQRT5,
            "theta_C5": theta["C5"],
            "theta_abs_diff_from_sqrt5": abs(theta["C5"] - math.sqrt(5.0)),
            "selftest_good_table_C5": "sqrt(5) accepted (selftest line 'species2 fully valid synthetic table passes')",
            "theta_table_gate2_C5_pass": "gate2.C5" not in theta_fail_set,
            "affected_by_v7": False,
            "reason": "gate2.C5 threshold/tolerance unchanged; new checks only add monotonicity inequalities P3/C4<=Kbar2<=3.29 etc. which theta and alpha satisfy.",
        }

        # ---- 6. v7 re-run on the two frozen Round-1 provisional candidates (read-only) ----
        old = {}
        for name, rel in (
            ("P2-W04-CLOSEDWALK-FCC", "runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/manifest.json"),
            ("P2-W22-MS-QUAD-47", "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json"),
        ):
            mp = root / rel
            res = gate.evaluate(mp, 60)
            old[name] = {
                "manifest": rel,
                "passed": res["passed"],
                "failed_checks": res["failed_checks"],
                "evaluator_exit_code": res.get("run", {}).get("exit_code"),
                "evaluator_seconds": res.get("run", {}).get("runtime_seconds"),
                "n_checks": len(res.get("checks", [])),
            }
        out["v7_rerun_round1_provisional"] = old

        # ---- Species-1 path untouched regression ----
        good1 = {"d4": (3 / 7) ** 4 + 0.01, "d5": 0.1, "d6": 0.1, "d7": 0.1}
        bad1 = dict(good1, d7=(3 / 7) ** 7)
        r_s1g = run_case(gate, tmp, "s1_good", base_manifest("audit_s1_good", "species1"), species1_script(good1))
        r_s1b = run_case(gate, tmp, "s1_bad", base_manifest("audit_s1_bad", "species1"), species1_script(bad1))
        out["species1_regression"] = {
            "good_table_passed": r_s1g["passed"],
            "good_failed_checks": r_s1g["failed_checks"],
            "bad_d7_equality_failed_checks": r_s1b["failed_checks"],
            "d7_equality_rejected": "species1.beats_local_decay.d7" in r_s1b["failed_checks"],
            "note": "Species-1 logic unchanged from v6; v7 only bumps GATE_VERSION and adds four Species-2 checks.",
        }

    # ---- theoretical monotonicity implication statement ----
    out["monotonicity_implication"] = {
        "statement": "For any Vrana spectral point (anti-blocking corner family satisfying validity, tensor closure and co-homomorphism contravariance), the scalar functional phi is monotone: if there is a graph homomorphism bar(G) -> bar(H), equivalently a co-homomorphism G <= H, then phi(G) <= phi(H). Hence P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3 and P6<=C7 are necessary conditions satisfied by every genuine spectral point; they are not candidate-specific or artificial thresholds.",
        "maps_verified": {k: v["hom_barG_to_barH"] for k, v in out["new_cohom_maps"].items()},
        "lower_alpha_consistent": {
            "P3<=Kbar2": "alpha(P3)=2 <= alpha(Kbar2)=2",
            "C4<=Kbar2": "alpha(C4)=2 <= alpha(Kbar2)=2",
            "P6<=Kbar3": "alpha(P6)=3 <= alpha(Kbar3)=3",
            "P6<=C7": "alpha(P6)=3 <= alpha(C7)=3",
        },
        "residual_risk": "The four new checks use absolute tolerance +1e-12 on candidate-reported floats; a genuine point whose numerical evaluator noise exceeds 1e-12 could in principle be rejected, but the exact inequality is a valid necessary condition and exact theta/alpha tables pass with equality.",
    }

    out["conclusion"] = {
        "selftest_pass": out["selftest"]["all_pass"],
        "four_new_checks_present_and_isolated": all(
            v["triggers_only_expected_check"] for v in out["new_check_isolated_rejection_tests"].values()
        ),
        "all_prior_checks_retained": out["v6_to_v7_diff"]["no_prior_checks_removed"],
        "no_overkill_theta": out["calibration_lovasz_theta"]["fails_only_intentional_gate3_strict_margins"],
        "no_overkill_alpha_new_checks": out["calibration_independent_set_alpha"]["all_four_new_coh_checks_pass"],
        "c5_calibration_unaffected": out["calibration_C5_sqrt5"]["theta_table_gate2_C5_pass"],
        "g27_control_unaffected": out["calibration_G27_positive_control"]["unaffected_by_v7"],
        "v7_rejects_both_round1_provisional": all(not v["passed"] for v in out["v7_rerun_round1_provisional"].values()),
    }

    text = json.dumps(out, indent=2, sort_keys=False)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
