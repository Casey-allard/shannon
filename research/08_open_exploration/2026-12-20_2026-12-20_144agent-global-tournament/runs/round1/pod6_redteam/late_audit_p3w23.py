#!/usr/bin/env python3
"""Late targeted audit: unrostered Pod-3 backup candidate P3-W23-EDGE-SHELL-GIBBS-KL.

Independently: fresh gate v7 run; deterministic evaluator reruns vs shipped output; independent
Species-1 gate check; roster-exclusion audit; non-integer vartheta^d check; C5@sqrt(5) control
reproduction; flat-minimizer diagnostics. Output: late_audit_p3w23_results.json.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

POD = Path(__file__).resolve().parent
ROUND1 = POD.parent
CAMPAIGN = POD.parents[2]
VERIFIER = CAMPAIGN / "checks" / "verify_candidate.py"
P3 = ROUND1 / "pod3_globald"
CAND = P3 / "p3_w23"
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load_indep_check():
    spec = importlib.util.spec_from_file_location("sync_audit_v7", POD / "sync_audit_v7.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    out = {}
    asserts = {}
    manifest_path = CAND / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    out["candidate"] = {
        "candidate_id": manifest.get("candidate_id"),
        "species": manifest.get("species"),
        "directory": str(CAND.relative_to(CAMPAIGN)),
        "manifest_sha256": sha(manifest_path),
        "evaluate_sha256": sha(CAND / "evaluate.py"),
        "output_sha256": sha(CAND / "output.json"),
    }

    # ---- shipped gate record
    sg = json.loads((CAND / "gate_result.json").read_text(encoding="utf-8"))
    out["shipped_gate_result"] = {
        "gate_version": sg.get("gate_version"), "passed": sg.get("passed"),
        "failed_checks": sg.get("failed_checks"), "n_checks": len(sg.get("checks") or []),
    }

    # ---- fresh v7 gate run
    t0 = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="p6_late_") as td:
        gout = Path(td) / "gate_result.json"
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(VERIFIER),
             "--manifest", str(manifest_path), "--json-out", str(gout)],
            cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True, timeout=120, check=False)
        wall = time.monotonic() - t0
        gate = json.loads(gout.read_text(encoding="utf-8"))
    out["fresh_gate_v7"] = {
        "exit_code": proc.returncode, "wall_seconds": round(wall, 6),
        "gate_version": gate.get("gate_version"), "passed": gate.get("passed"),
        "failed_checks": gate.get("failed_checks"), "n_checks": len(gate.get("checks") or []),
        "run_runtime_seconds": (gate.get("run") or {}).get("runtime_seconds"),
        "stderr_empty": proc.stderr == "",
        "raw_output": gate.get("raw_output"),
    }
    asserts["fresh_gate_v7_passed_exit0_no_failed_checks"] = bool(
        proc.returncode == 0 and gate.get("passed") is True and gate.get("failed_checks") == []
        and gate.get("gate_version") == "2026-12-20-v7")

    # ---- evaluator reruns / determinism / shipped output equality
    runs = []
    for _ in range(2):
        p = subprocess.run([sys.executable, "-B", "-W", "error", str(CAND / "evaluate.py")],
                           cwd=str(CAND), env=ENV, capture_output=True, text=True, timeout=120, check=False)
        runs.append({"exit": p.returncode, "stderr": p.stderr[-300:],
                     "out": json.loads(p.stdout) if p.returncode == 0 else None})
    shipped_out = json.loads((CAND / "output.json").read_text(encoding="utf-8"))
    out["evaluator_reruns"] = {
        "exits": [r["exit"] for r in runs],
        "deterministic": runs[0]["out"] == runs[1]["out"],
        "matches_shipped_output": runs[0]["out"] == shipped_out,
        "matches_gate_raw_output": runs[0]["out"] == gate.get("raw_output"),
        "values": (runs[0]["out"] or {}).get("values"),
    }
    asserts["evaluator_deterministic_and_matches_shipped_and_gate"] = bool(
        out["evaluator_reruns"]["exits"] == [0, 0]
        and out["evaluator_reruns"]["deterministic"]
        and out["evaluator_reruns"]["matches_shipped_output"]
        and out["evaluator_reruns"]["matches_gate_raw_output"])

    # ---- independent v7 gate check (reuse Pod-6 independent check)
    indep_mod = load_indep_check()
    indep = indep_mod.independent_check(manifest, runs[0]["out"], manifest_path)
    out["independent_gate_check"] = indep
    asserts["independent_v7_check_agrees_pass"] = bool(indep["passed"])

    vals = runs[0]["out"]["values"]
    base = {d: Fraction(3, 7) ** d for d in (4, 5, 6, 7)}
    out["values_vs_baseline"] = {}
    for d in (4, 5, 6, 7):
        v = vals[f"d{d}"]
        vf = Fraction(str(v))
        out["values_vs_baseline"][f"d{d}"] = {
            "value": v, "baseline_exact": str(base[d]), "baseline_float": float(base[d]),
            "ratio": v / float(base[d]),
            "strict_exact_headroom_pass": bool(vf > base[d] * (1 + Fraction(1, 10 ** 9))),
        }
    asserts["all_d4_d7_strict_exact_headroom_pass"] = all(
        x["strict_exact_headroom_pass"] for x in out["values_vs_baseline"].values())

    # ---- roster / official exclusion audit
    roster = json.loads((P3 / "ROSTER.json").read_text(encoding="utf-8"))
    member_names = [m.get("name") for m in roster.get("members", [])]
    member_dirs = [m.get("dir") for m in roster.get("members", [])]
    official_cands = []
    for m in sorted((P3 / "candidates_lead").glob("*/manifest.json")):
        try:
            official_cands.append(json.loads(m.read_text(encoding="utf-8")).get("candidate_id"))
        except Exception:  # noqa: BLE001
            pass
    out["roster_exclusion"] = {
        "roster_headcount": roster.get("headcount"),
        "roster_member_count": len(member_names),
        "p3_w23_in_roster_members": ("p3_w23" in member_names),
        "official_p3-w23_member_present": ("p3-w23" in member_names),
        "candidate_id_in_official_candidates_lead": (manifest.get("candidate_id") in official_cands),
        "official_candidates_lead_count": len(official_cands),
        "p3_w23_dir_under_workers_lead": (P3 / "workers_lead" / "p3_w23").exists(),
        "official_p3-w23_dir_exists": (P3 / "workers_lead" / "p3-w23").is_dir(),
        "p3_w23_dir_at_pod_top_level": CAND.is_dir(),
        "p3_w23_in_quarantine_backup": (P3 / "quarantine_backup" / "p3_w23").exists(),
        "p3_lead_classification": "UNROSTERED:P3-W23-EDGE-SHELL-GIBBS-KL",
        "p3_lead_readme_line": "Unrostered `p3_w23` ... excludes from official 24-member roster",
    }
    asserts["candidate_is_unrostered_not_in_official_roster_or_candidates"] = bool(
        roster.get("headcount") == 24 and len(member_names) == 24
        and "p3_w23" not in member_names
        and manifest.get("candidate_id") not in official_cands
        and not (P3 / "workers_lead" / "p3_w23").exists()
        and CAND.is_dir())

    # ---- irrational / non-integer M = vartheta(C7)^d for d=4..7 (60-digit constant)
    getcontext().prec = 80
    vart_dec = Decimal("3.317667207394095392733208298072381371461931021996677379180551")
    nonint = {}
    for d in (4, 5, 6, 7):
        x = vart_dec ** d
        fl = int(x)
        frac = x - Decimal(fl)
        nonint[f"d{d}"] = {
            "vartheta_pow_d_60digits": str(x)[:70], "floor": fl,
            "fractional_part": str(frac)[:30], "is_integer": bool(frac == 0),
        }
    out["vartheta_pow_d_noninteger"] = nonint
    asserts["vartheta_pow_d_noninteger_all_d4_to_d7"] = all(
        not x["is_integer"] for x in nonint.values())

    # ---- C5 @ sqrt(5) control reproduction using candidate's dual solver in a subprocess
    code = (
        "import importlib.util, json, math\n"
        f"spec=importlib.util.spec_from_file_location('ev', {str(CAND / 'evaluate.py')!r})\n"
        "ev=importlib.util.module_from_spec(spec); spec.loader.exec_module(ev)\n"
        "out={}\n"
        "for d in (4,5,6,7):\n"
        "    r=ev.solve_edge_shell_gibbs_kl(5,d,math.sqrt(5.0))\n"
        "    out[f'd{d}']=r['dkl_dual_certified_nats']\n"
        "print(json.dumps(out))\n"
    )
    cp = subprocess.run([sys.executable, "-B", "-W", "error", "-c", code], cwd=str(CAND),
                        env=ENV, capture_output=True, text=True, timeout=180, check=False)
    c5 = json.loads(cp.stdout) if cp.returncode == 0 else {}
    analysis = json.loads((CAND / "analysis_output.json").read_text(encoding="utf-8"))
    c5_ref = {f"d{d}": analysis["certified_c5_at_sqrt5_b1"][f"d{d}"]["dkl_dual_certified_nats"] for d in (4, 5, 6, 7)}
    out["c5_at_sqrt5_control"] = {
        "reproduced_subprocess_exit": cp.returncode,
        "values": c5, "shipped_analysis_values": c5_ref,
        "all_positive": bool(c5 and all(v > 0 for v in c5.values())),
        "matches_shipped_analysis": bool(c5 == c5_ref),
        "shipped_output_diagnostics_c5": {
            f"d{d}": runs[0]["out"]["diagnostics"]["c5_at_sqrt5_calibration"][f"d{d}"]["dkl_dual_certified_nats"]
            for d in (4, 5, 6, 7)
        } if runs[0]["out"] and "diagnostics" in runs[0]["out"] else None,
    }
    asserts["c5_at_sqrt5_control_positive_reproduced"] = bool(
        c5 and all(v > 0 for v in c5.values()) and c5 == c5_ref)

    # ---- flat minimizer diagnostics + certification scope from candidate's own output
    diags = {f"d{d}": runs[0]["out"]["diagnostics"]["c7_at_vartheta"][f"d{d}"] for d in (4, 5, 6, 7)}
    out["flat_minimizer_and_scope"] = {
        "max_q_over_fourier_cap": {k: v.get("max_q_over_fourier_cap") for k, v in diags.items()},
        "primal_dual_gap": {k: v.get("primal_dual_gap") for k, v in diags.items()},
        "certification_scope": runs[0]["out"].get("certification_scope"),
    }
    flat = out["flat_minimizer_and_scope"]["max_q_over_fourier_cap"]
    asserts["flat_minimizer_wide_margin_and_no_theta_claim"] = bool(
        all(0 < flat[f"d{d}"] < 0.05 for d in (4, 5, 6, 7))
        and runs[0]["out"]["certification_scope"].get("proves_theta_c7_below_vartheta") is False)

    out["assertions"] = asserts
    out["assertions_total"] = len(asserts)
    out["assertions_passed"] = sum(1 for v in asserts.values() if v)
    out["all_passed"] = all(asserts.values())
    out["verifier_sha256"] = sha(VERIFIER)
    (POD / "late_audit_p3w23_results.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "all_passed": out["all_passed"], "assertions_passed": out["assertions_passed"],
        "assertions_total": out["assertions_total"], "assertions": asserts,
        "values": vals, "baseline_ratios": {k: round(v["ratio"], 4) for k, v in out["values_vs_baseline"].items()},
        "irrational": {k: v["is_integer"] for k, v in nonint.items()},
        "c5_positive": c5, "flat_max_q_over_cap": flat,
        "roster_exclusion": out["roster_exclusion"],
    }, indent=2))
    return 0 if out["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
