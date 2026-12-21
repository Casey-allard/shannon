#!/usr/bin/env python3
"""Pod 6 lead pre-sync adversarial audit of the tournament gate.

Black-box probes only: each synthetic candidate is built in a tempfile and run
through `checks/verify_candidate.py` as a fresh subprocess. Never imports the
verifier or any candidate evaluator. Deterministic; no network; no GPU.

Version note: the gate was patched by the root mid-flight (v1 -> v2 strict
margin 1e-9, v2 -> v3 gate0 known-lower-bound checks).  This script records the
current verifier sha256/GATE_VERSION and reports the current verdicts; the
prepatch v1 capture is kept as output_v1_prepatch.json.  Probe tables that v1
wrongly accepted are retained so the current output shows which are now fixed
and which weaknesses persist.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
POD = HERE.parent
CAMPAIGN = POD.parents[2]
REPO = CAMPAIGN.parents[3]
VERIFIER = CAMPAIGN / "checks" / "verify_candidate.py"
ROSTER = POD / "roster.json"

SQRT5 = math.sqrt(5.0)
C7_TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
CBAR_TH = 7.0 / C7_TH
BASELINES = {d: (3.0 / 7.0) ** d for d in range(1, 8)}

ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def _base_manifest(cid: str, species: str, overrides: dict | None = None) -> dict:
    m = {
        "candidate_id": cid,
        "species": species,
        "claim": "Synthetic probe claim used only to exercise the frozen tournament gate.",
        "definitions": "Synthetic numerical table used only by this Pod 6 black-box gate probe.",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam_probe", "agent": "pod6-redteam"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": "Synthetic probe: this explanation exists only to satisfy the metadata length floor of the gate.",
            "prior_art_queries": ["pod6 lead gate probe"],
        },
    }
    if overrides:
        for k, v in overrides.items():
            if v is _DELETE:
                m.pop(k, None)
            else:
                m[k] = v
    return m


_DELETE = object()


def _evaluator_source(species: str, values: dict) -> str:
    payload = {"species": species}
    if species == "species1":
        payload.update({"metric_name": "probe_margin", "direction": "higher_is_better"})
    payload["values"] = values
    return (
        "import json\n"
        f"PAYLOAD = {payload!r}\n"
        "print(json.dumps(PAYLOAD))\n"
    )


def run_probe(root: Path, name: str, species: str, values: dict,
              manifest_overrides: dict | None = None) -> dict:
    case = root / name
    case.mkdir(parents=True, exist_ok=True)
    (case / "evaluate.py").write_text(_evaluator_source(species, values), encoding="utf-8")
    manifest = _base_manifest(name, species, manifest_overrides)
    (case / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    gate_out = root / f"{name}.gate_result.json"
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFIER),
         "--manifest", str(case / "manifest.json"), "--json-out", str(gate_out)],
        cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True, timeout=120, check=False,
    )
    gate = None
    if gate_out.is_file():
        gate = json.loads(gate_out.read_text(encoding="utf-8"))
    return {
        "probe": name,
        "verifier_exit_code": proc.returncode,
        "gate_passed": bool(gate and gate.get("passed") is True),
        "failed_checks": (gate or {}).get("failed_checks"),
        "stderr_tail": proc.stderr[-400:] if proc.stderr else "",
    }


def main() -> int:
    verifier_bytes = VERIFIER.read_bytes()
    verifier_sha = hashlib.sha256(verifier_bytes).hexdigest()
    verifier_text = verifier_bytes.decode("utf-8")
    mver = re.search(r'GATE_VERSION\s*=\s*"([^"]+)"', verifier_text)
    gate_version = mver.group(1) if mver else None
    out: dict = {"lead": "pod6-redteam", "gate": str(VERIFIER.relative_to(REPO)),
                 "verifier_sha256": verifier_sha, "gate_version": gate_version,
                 "verifier_sha256_v1_prepatch": "d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539"}
    report: dict = {"constants": {}, "selftest": {}, "probes": [], "roster": {}}

    # --- roster / headcount ---
    roster = json.loads(ROSTER.read_text(encoding="utf-8"))
    worker_dirs = sorted(p.name for p in POD.iterdir() if p.is_dir() and p.name.startswith("p6-w"))
    report["roster"] = {
        "headcount_declared": roster["headcount"],
        "members_listed": len(roster["members"]),
        "workers_declared": roster["workers_spawned"],
        "worker_dirs_present": len(worker_dirs),
        "lead_listed": any(m["agent"] == "pod6-redteam" for m in roster["members"]),
        "headcount_ok": roster["headcount"] == 24 and len(roster["members"]) == 24
                        and roster["workers_spawned"] == 23 and len(worker_dirs) == 23,
    }

    # --- constants ---
    report["constants"] = {
        "sqrt5_float": SQRT5,
        "vartheta_C7_float": C7_TH,
        "vartheta_Cbar7_via_7_over_vartheta": CBAR_TH,
        "one_plus_sec_pi_over_7": 1.0 + 1.0 / math.cos(math.pi / 7.0),
        "identity_gap": (1.0 + 1.0 / math.cos(math.pi / 7.0)) - CBAR_TH,
        "baselines_(3/7)^d": {f"d{d}": BASELINES[d] for d in range(1, 8)},
        "baselines_exact_float_rational_check": {
            f"d{d}": (BASELINES[d].as_integer_ratio() == ((3 ** d) / (7 ** d)).as_integer_ratio())
            for d in range(1, 8)
        },
    }

    # --- shared verifier selftest ---
    st = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFIER), "--selftest"],
        cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True, timeout=120, check=False,
    )
    mst = re.search(r"GATE SELFTEST:\s*(\d+)/(\d+) PASS", st.stdout)
    report["selftest"] = {
        "exit_code": st.returncode,
        "tail": st.stdout.strip().splitlines()[-1] if st.stdout.strip() else "",
        "total": int(mst.group(2)) if mst else None,
        "passed": int(mst.group(1)) if mst else None,
        "ok": bool(st.returncode == 0 and mst and mst.group(1) == mst.group(2)),
    }

    # --- Species-2 probes ---
    good2 = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
        "C5": SQRT5, "C7": 3.29, "Cbar7": 2.13,
        "C5_sq": 5.0, "C7_sq": 3.29 * 3.29, "C7_x_Cbar7": 3.29 * 2.13,
    }
    species2_probes = [
        ("s2_strict_valid", good2, True,
         "control: all species-2 inequalities satisfied with margin"),
        ("s2_invalid_tiny_C7_huge_Cbar7", dict(good2, C7=0.07, Cbar7=100.0, C7_sq=0.0049,
                                               C7_x_Cbar7=7.0), True,
         "gate accepts a table whose C7=0.07 (far below every known lower bound) with Cbar7=100; violates map-stated Cbar7<=C5<=C7"),
        ("s2_negative_submult_values", dict(good2, C5_sq=-1.0, C7_sq=-1.0,
                                            C7_x_Cbar7=-1.0), True,
         "gate accepts negative squared/composed values because only upper bounds lhs<=rhs are checked"),
        ("s2_inflated_Kbar", dict(good2, Kbar_4=1e9), True,
         "gate accepts arbitrarily inflated Kbar_m; no upper bound or relation to other values"),
        ("s2_tolerance_C5_below_sqrt5_combined_v3", dict(
            good2, C5=SQRT5 - 4e-13, C5_sq=5.0 - 1e-12), True,
         "v3: C5 = sqrt5 - 4e-13 (below true sqrt5, inside 1e-12 gate2 slack) with C5_sq = 5 - 1e-12 simultaneously passes gate0 and submultiplicativity"),
        ("s2_tolerance_complement_product_below_7", dict(good2, Cbar7=2.13 - 2.5e-10), True,
         "gate accepts C7*Cbar7 < 7 within the 1e-9 product slack (3.29*2.13~7.0077 -> still >7; replaced below)"),
        ("s2_gate0_C7_below_lean_lower_by_tolerance", dict(
            good2, C7=3.258840066218353 - 5e-13, C7_sq=(3.258840066218353 - 5e-13) ** 2,
            Cbar7=7.0 / (3.258840066218353 - 5e-13),
            C7_x_Cbar7=(3.258840066218353 - 5e-13) * (7.0 / (3.258840066218353 - 5e-13))), True,
         "v3 gate0 tolerance 1e-12 admits C7 just below the certified Lean lower bound 3.258840066218353"),
        ("s2_gate0_C7_clearly_below_lean_lower", dict(
            good2, C7=3.2588, C7_sq=3.2588 ** 2, Cbar7=7.0 / 3.2588,
            C7_x_Cbar7=3.2588 * (7.0 / 3.2588)), False,
         "v3 gate0 rejects C7 clearly below the certified Lean lower bound"),
        ("s2_gate0_negative_C7_sq", dict(good2, C7_sq=-1.0), False,
         "v3 gate0 rejects negative C7_sq (v1 accepted)"),
        ("s2_C7_at_vartheta", dict(good2, C7=C7_TH), False,
         "strict C7 < vartheta rejects equality"),
        ("s2_Cbar7_at_threshold", dict(good2, Cbar7=CBAR_TH), False,
         "strict Cbar7 > 1+sec rejects equality"),
    ]
    # v3-compatible complement-tolerance probe: true product 7 - 1.645e-12 < 7,
    # still above the gate0 lower threshold 7 - 1e-12, and inside complement slack 1e-9.
    tight_cbar = 7.0 / 3.29 - 1e-13
    tight = dict(good2, C7=3.29, Cbar7=tight_cbar)
    tight["C7_sq"] = 3.29 * 3.29
    tight["C7_x_Cbar7"] = 3.29 * tight_cbar
    species2_probes = [
        (name, tight, True, "v3: true C7*Cbar7 = 7 - 3.29e-13 < 7; passes gate0 (>=7-1e-12) and complement tolerance (>=7-1e-9)")
        if name == "s2_tolerance_complement_product_below_7" else (name, vals, exp, note)
        for (name, vals, exp, note) in species2_probes
    ]
    species2_probes += [
        ("s2_v3_squeeze_violation_Cbar7_gt_C5", dict(
            good2, C7=3.31, Cbar7=2.30, C5=2.24, C5_sq=2.24 * 2.24, C7_sq=3.31 * 3.31,
            C7_x_Cbar7=3.31 * 2.30), True,
         "v3 still accepts Cbar7=2.30 > C5=2.24, violating map-stated co-order/squeeze"),
        ("s2_v3_huge_C5_Cbar7", dict(
            good2, C5=100.0, C5_sq=10000.0, C7=3.29, Cbar7=100.0,
            C7_x_Cbar7=329.0), True,
         "v3 still accepts C5=100 and Cbar7=100, violating phi(C5)<=2.5 and phi(Cbar7)<=C5"),
        ("s2_v3_C5_sq_tolerance_below_5", dict(
            good2, C5=SQRT5, C5_sq=5.0 - 5e-13), True,
         "v3 gate0 tolerance 1e-12 admits C5_sq just below alpha(C5^2)=5"),
    ]

    # --- Species-1 probes ---
    species1_probes = [
        ("s1_constant_0p1", {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1}, True,
         "constant 0.1 beats (3/7)^d for d=4..7; gate has no scaling/consistency check"),
        ("s1_vartheta_powers", {f"d{d}": C7_TH ** d for d in range(4, 8)}, True,
         "huge trivial-scale values ~ vartheta^d pass the higher-is-better gate"),
        ("s1_local_decay_plus_1e-6", {f"d{d}": BASELINES[d] + 1e-6 for d in range(4, 8)}, True,
         "local-conditioning decay plus 1e-6 passes d=5..7 strict beats"),
        ("s1_equality_d7", {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": BASELINES[7]}, False,
         "equality with (3/7)^7 is rejected (strict >)"),
    ]
    # --- metadata probes (species1 constant table keeps numeric gate passing) ---
    meta_overrides = {
        "meta_boilerplate_all_len_floor": {
            "claim": "a" * 20,
            "definitions": "b" * 20,
            "novelty": {"closest_buckets": [1, 1], "why_not_any_closed_bucket": "c" * 40,
                        "prior_art_queries": ["x"]},
        },
        "meta_whitespace_claim": {"claim": " " * 30},
        "meta_bucket_out_of_range": {
            "novelty": {"closest_buckets": [0, 29],
                        "why_not_any_closed_bucket": "d" * 45,
                        "prior_art_queries": ["q"]},
        },
        "meta_missing_novelty": {"novelty": _DELETE},
        "meta_blank_source_pod": {"source": {"pod": "   ", "agent": "x"}},
        "meta_claim_19_chars": {"claim": "x" * 19},
        "meta_dangling_source_fields": {"source": {"pod": "x", "agent": "y"}},
    }

    with tempfile.TemporaryDirectory(prefix="pod6_lead_gate_") as td:
        root = Path(td)
        for name, vals, expected_pass, note in species2_probes:
            r = run_probe(root, name, "species2", vals)
            r["expected_pass_from_reading"] = expected_pass
            r["note"] = note
            report["probes"].append(r)
        for name, vals, expected_pass, note in species1_probes:
            r = run_probe(root, name, "species1", vals)
            r["expected_pass_from_reading"] = expected_pass
            r["note"] = note
            report["probes"].append(r)
        for name, ov in meta_overrides.items():
            vals = {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1}
            r = run_probe(root, name, "species1", vals, manifest_overrides=ov)
            r["expected_pass_from_reading"] = None
            r["note"] = "metadata-bypass probe with numerically passing constant table"
            report["probes"].append(r)

        # path-escape metadata probe: script outside the candidate directory
        outside = root / "outside_eval.py"
        outside.write_text(_evaluator_source("species1", {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1}),
                           encoding="utf-8")
        r = run_probe(root, "meta_script_path_escape", "species1",
                      {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1},
                      manifest_overrides={"script": str(outside)})
        r["expected_pass_from_reading"] = None
        r["note"] = "absolute script path outside candidate dir; metadata.script only checks is_file()"
        report["probes"].append(r)

        # determinism: rerun one probe twice and compare raw gate outputs modulo timestamps/paths
        r1 = run_probe(root, "s2_strict_valid_rerun", "species2", good2)
        r2 = run_probe(root, "s2_strict_valid_rerun2", "species2", good2)
        report["determinism_rerun_equal_verdict"] = (
            r1["gate_passed"] == r2["gate_passed"] == True  # noqa: E712
        )

    report["weakness_summary"] = [
        "Version history: v1 (sha d5e87c70...) lacked strict margins and gate0 lower bounds; v2 added STRICT_MARGIN=1e-9 on both strict inequalities; v3 added gate0 known lower bounds C5_sq>=5, C7>=3.258840066218353, C7_sq>=10, C7_x_Cbar7>=7; v4 added required P3, C4, P6 keys with alpha anchors P3>=2, C4>=2, P6>=3; v5 (current, FINAL) additionally requires C9 and Pet with alpha>=4 (14 keys total). The prepatch v1 capture is output_v1_prepatch.json.",
        "FIXED by v3..v5: negative C5_sq/C7_sq/C7_x_Cbar7 values and tiny-C7/huge-Cbar7 tables (e.g. C7=0.07) are now rejected by gate0; the table C7=3.2588 below the certified Lean lower bound is rejected; old 9/12-key tables are rejected by v5 output.values_present/finite; alpha anchors P3>=2,C4>=2,P6>=3,C9>=4,Pet>=4 are enforced.",
        "STILL ACCEPTED by v5 (with the 14-key valid base table P3=2,C4=2,P6=3,C9=4,Pet=4): inflated Kbar_4=1e9; the 1e-12 gate0 tolerances admit C7=3.258840066218353-5e-13 (below certified Lean lower), C5_sq=5-5e-13 (below alpha(C5^2)=5), C5=sqrt5-4e-13 with C5_sq=5-1e-12 (below true sqrt5); a true product 7-3.29e-13 < 7 passes complement slack; squeeze violations Cbar7=2.30>C5=2.24 and C5=100/Cbar7=100 pass; no monotonicity/co-homomorphism check is enforced.",
        "Species-1 gate accepts any finite d=4..7 values above (3/7)^d at d=5..7, including constants (0.1), local decay + 1e-6, and huge vartheta^d values; there is no unit/scale/derivation/consistency check; float baseline (3/7)^d is below the exact rational at d=5..7 (p6-w11). v4 leaves species-1 unchanged.",
        "Metadata checks are length-only: boilerplate strings at the exact character floor pass; closest_buckets may be duplicated/nonsensical; an absolute script path outside the candidate dir is accepted; README/output.json are not checked by the shared gate.",
        "Therefore gate_passed is only an eligibility filter; every survivor still requires the independent definition/derivation audit, strict abs+rel margin rule, duplicate audit and fresh-process evidence checks in this pod's harness.",
    ]
    out["report"] = report
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
