#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent Pod 3 Round-2 AGY lead audit (r2_p3_lead).

Read-only across r2_p3_w01..r2_p3_w27. Verifies:
  1. All 27 worker submission.json schemas, valid statuses, file existence,
     bucket attestations, and gate-honesty flags.
  2. Every CLARABEL receipt record across worker JSONs against Gate v8
     thresholds (solver='CLARABEL', status='optimal'/'solved',
     min_dual_eig >= -1e-9, max_eq_residual <= 1e-8, duality_gap <= 1e-7),
     plus detailed extraction of all d=4 3-point Terwilliger receipts
     (Phi_4(vartheta), Phi_4(3.30), theta_3(C_7^4)).
  3. All 5 saved dual NPZ certificates (78 PSD dual blocks) in r2_p3_w12.
  4. Agreement of fresh Gate v8 reruns in gate_reruns/ with worker
     gate_result.json files (w19, w20, w21, w27).
  5. Exact algebraic/numerical cross-checks and workspace hygiene.
"""
from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys
from typing import Any

import numpy as np

LEAD_DIR = pathlib.Path(__file__).resolve().parent
POD_DIR = LEAD_DIR.parent
GATE_RERUN_DIR = LEAD_DIR / "gate_reruns"
PY315 = "/opt/homebrew/opt/python@3.15/bin/python3"

VALID_STATUSES = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}
REQUIRED_SUB_KEYS = (
    "agent",
    "pod",
    "subteam",
    "claim",
    "status",
    "is_candidate",
    "gate_passed",
    "scripts",
    "outputs",
    "files",
    "falsifier",
)
DUAL_EIG_MIN = -1e-9
EQ_RES_MAX = 1e-8
GAP_MAX = 1e-7


def _load_json(path: pathlib.Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _get_num(d: dict[str, Any], keys: tuple[str, ...]) -> tuple[float | None, str | None]:
    for k in keys:
        v = d.get(k)
        if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v)):
            return float(v), k
    return None, None


def _walk_receipts(obj: Any, path: str = "") -> list[tuple[str, dict[str, Any]]]:
    out: list[tuple[str, dict[str, Any]]] = []
    if isinstance(obj, dict):
        keys = set(obj.keys())
        has_sig = (
            "min_dual_eig" in keys
            or "min_deig" in keys
            or "proj_deig" in keys
            or "raw_deig" in keys
            or "raw_min_dual_eig" in keys
            or ("solver" in keys and isinstance(obj.get("solver"), str))
        )
        if has_sig and "solver_receipt" not in keys:
            out.append((path, obj))
        for k, v in obj.items():
            out.extend(_walk_receipts(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out.extend(_walk_receipts(v, f"{path}[{i}]"))
    return out


def audit_workers() -> dict[str, Any]:
    rows = []
    issues = []
    status_counts: dict[str, int] = {}
    for i in range(1, 28):
        wn = f"r2_p3_w{i:02d}"
        wdir = POD_DIR / wn
        sub = _load_json(wdir / "submission.json")
        st = sub.get("status")
        status_counts[str(st)] = status_counts.get(str(st), 0) + 1

        w_issues: list[str] = []
        miss = [k for k in REQUIRED_SUB_KEYS if k not in sub]
        if miss:
            w_issues.append(f"missing_keys:{miss}")
        if sub.get("agent") != wn:
            w_issues.append(f"agent_mismatch:{sub.get('agent')}")
        if sub.get("pod") != "pod3_globald":
            w_issues.append(f"pod_mismatch:{sub.get('pod')}")
        if st not in VALID_STATUSES:
            w_issues.append(f"invalid_status:{st}")
        for fk in ("scripts", "outputs", "files"):
            for fp in sub.get(fk) or []:
                if not (wdir / fp).exists():
                    w_issues.append(f"missing_{fk}:{fp}")
        cbc = sub.get("closed_bucket_check")
        cb = sub.get("closest_buckets")
        if not ((isinstance(cbc, dict) and bool(cbc.get("closest_buckets"))) or (isinstance(cb, list) and bool(cb))):
            w_issues.append("missing_bucket_attestation")
        for core in ("README.md", "script.py", "output.json"):
            if not (wdir / core).is_file():
                w_issues.append(f"missing_core:{core}")
        gr_path = wdir / "gate_result.json"
        if gr_path.is_file():
            gr = _load_json(gr_path)
            if sub.get("gate_passed") != gr.get("passed"):
                w_issues.append("gate_passed_mismatch")
        elif sub.get("gate_passed") is True:
            w_issues.append("gate_passed_without_result")

        if w_issues:
            issues.append({"worker": wn, "issues": w_issues})
        rows.append(
            {
                "worker": wn,
                "subteam": sub.get("subteam"),
                "status": st,
                "is_candidate": bool(sub.get("is_candidate")),
                "gate_passed": bool(sub.get("gate_passed")),
                "has_manifest": (wdir / "manifest.json").is_file(),
                "has_gate_result": gr_path.is_file(),
                "issues": w_issues,
            }
        )
    return {
        "n_workers": len(rows),
        "n_schema_issues": len(issues),
        "issues": issues,
        "status_counts": status_counts,
        "n_is_candidate_true": sum(1 for r in rows if r["is_candidate"]),
        "n_gate_passed_true": sum(1 for r in rows if r["gate_passed"]),
        "n_manifests": sum(1 for r in rows if r["has_manifest"]),
        "workers": rows,
    }


def audit_clarabel_receipts() -> dict[str, Any]:
    total = 0
    strict_pass = 0
    non_optimal = 0
    eig_fail = 0
    eq_fail = 0
    gap_fail = 0
    missing_fields = 0
    eig_fail_items: list[dict[str, Any]] = []
    per_worker: dict[str, dict[str, int]] = {}

    for i in range(1, 28):
        wn = f"r2_p3_w{i:02d}"
        wdir = POD_DIR / wn
        wt = 0
        wp = 0
        for jp in sorted(wdir.rglob("*.json")):
            if jp.name in ("submission.json", "manifest.json", "gate_result.json"):
                continue
            if jp.stat().st_size > 2_000_000:
                continue
            data = _load_json(jp)
            for path, rec in _walk_receipts(data):
                sv = str(rec.get("solver", "")).upper()
                is_cl = ("CLARABEL" in sv) or (sv == "" and "clarabel" in (jp.name + path).lower())
                if not is_cl:
                    continue
                if not any(
                    x in rec
                    for x in ("status", "min_dual_eig", "min_deig", "duality_gap", "max_eq_residual", "eq_res", "eq_residual_primal_max")
                ):
                    continue
                total += 1
                wt += 1
                st = str(rec.get("status", "")).lower()
                deig, _ = _get_num(rec, ("min_dual_eig", "min_deig", "raw_min_dual_eig"))
                eqr, ek = _get_num(rec, ("max_eq_residual", "eq_res", "max_eq_res", "eq_residual_primal_max", "eq_residual_dual_max_scaled", "rel_eq", "raw_eq"))
                gap, _ = _get_num(rec, ("duality_gap", "rel_duality_gap", "gap"))
                ok = True
                if st not in ("optimal", "solved"):
                    non_optimal += 1
                    ok = False
                if deig is None:
                    missing_fields += 1
                    ok = False
                elif deig < DUAL_EIG_MIN:
                    eig_fail += 1
                    eig_fail_items.append({"loc": f"{wn}/{jp.name}{path}", "status": st, "min_dual_eig": deig, "eq_res": eqr, "gap": gap})
                    ok = False
                if eqr is None:
                    if deig is not None:
                        missing_fields += 1
                    ok = False
                elif eqr > EQ_RES_MAX or eqr < 0.0:
                    eq_fail += 1
                    ok = False
                if gap is None:
                    if deig is not None and eqr is not None:
                        missing_fields += 1
                    ok = False
                elif gap > GAP_MAX or gap < 0.0:
                    gap_fail += 1
                    ok = False
                if ok:
                    strict_pass += 1
                    wp += 1
        if wt > 0:
            per_worker[wn] = {"total": wt, "strict_pass": wp, "flagged": wt - wp}

    return {
        "total_clarabel_records": total,
        "strict_gate_v8_pass": strict_pass,
        "non_optimal_count": non_optimal,
        "min_dual_eig_below_neg_1e9": eig_fail,
        "min_dual_eig_fail_items": eig_fail_items,
        "eq_residual_above_1e8": eq_fail,
        "duality_gap_above_1e7": gap_fail,
        "missing_required_fields": missing_fields,
        "per_worker": per_worker,
    }


def audit_gate_v8_reruns() -> dict[str, Any]:
    out: dict[str, Any] = {}
    for wn in ("r2_p3_w19", "r2_p3_w20", "r2_p3_w21", "r2_p3_w27"):
        rp = GATE_RERUN_DIR / f"{wn}_gate_result.json"
        wp = POD_DIR / wn / "gate_result.json"
        rerun = _load_json(rp)
        worker = _load_json(wp)
        sr_checks = [c for c in rerun.get("checks", []) if "solver" in c.get("id", "")]
        out[wn] = {
            "gate_version": rerun.get("gate_version"),
            "passed": rerun.get("passed"),
            "n_checks": len(rerun.get("checks", [])),
            "n_passed": sum(1 for c in rerun.get("checks", []) if c.get("passed")),
            "failed_checks": rerun.get("failed_checks", []),
            "matches_worker_gate_result": (
                rerun.get("passed") == worker.get("passed")
                and rerun.get("failed_checks") == worker.get("failed_checks")
            ),
            "solver_receipt_checks": sr_checks,
        }
    return out


def audit_w12_dual_certificates() -> dict[str, Any]:
    dv_script = POD_DIR / "r2_p3_w12" / "dual_verifier.py"
    cert_dir = POD_DIR / "r2_p3_w12" / "certificates"
    full_bundles = [
        "c5_d4_fractional_phi4.npz",
        "c5_d4_vartheta3_size.npz",
        "c5_d4_boolean_phi4.npz",
        "c7_d2_theta3.npz",
    ]
    results: dict[str, Any] = {}
    total_blocks = 0
    all_chol_positive = True
    for name in full_bundles:
        path = cert_dir / name
        proc = subprocess.run(
            [PY315, "-B", "-W", "error", str(dv_script), "--cert", str(path)],
            capture_output=True,
            text=True,
            check=False,
        )
        parsed = json.loads(proc.stdout)
        with np.load(path, allow_pickle=False) as d:
            z_keys = sorted(k for k in d.files if k.startswith("Z_"))
            total_blocks += len(z_keys)
        if parsed.get("worst_dual_eig", -1.0) <= 0.0:
            all_chol_positive = False
        results[name] = {
            "n_blocks": len(z_keys),
            "exit_code": proc.returncode,
            "verified_w12_1e8": parsed.get("verified"),
            "primal_obj": parsed.get("primal_obj"),
            "dual_obj": parsed.get("dual_obj"),
            "primal_dual_gap": parsed.get("primal_dual_gap"),
            "worst_dual_eig": parsed.get("worst_dual_eig"),
            "dual_stationarity_linf": parsed.get("dual_stationarity_linf"),
            "failure_reasons": parsed.get("failure_reasons"),
            "passes_gate_v8_gap_1e7": (
                parsed.get("worst_dual_eig", -1.0) >= DUAL_EIG_MIN
                and parsed.get("dual_stationarity_linf", 1.0) <= EQ_RES_MAX
                and parsed.get("primal_dual_gap", 1.0) <= GAP_MAX
            ),
        }

    # Dual-only bundle (no F_i primal matrices stored)
    d3_path = cert_dir / "c7_d3_theta3_duals.npz"
    with np.load(d3_path, allow_pickle=False) as d:
        z_keys = sorted(k for k in d.files if k.startswith("Z_"))
        mins = []
        chol_ok = True
        for k in z_keys:
            M = 0.5 * (d[k] + d[k].T)
            ev = np.linalg.eigvalsh(M)
            mins.append(float(ev.min()))
            try:
                np.linalg.cholesky(M)
            except np.linalg.LinAlgError:
                chol_ok = False
        total_blocks += len(z_keys)
        min_ev = min(mins)
        if min_ev <= 0.0 or not chol_ok:
            all_chol_positive = False
        results["c7_d3_theta3_duals.npz"] = {
            "n_blocks": len(z_keys),
            "dual_only_bundle": True,
            "all_strict_cholesky_ok": chol_ok,
            "worst_dual_eig": min_ev,
        }
    return {
        "total_psd_blocks_checked": total_blocks,
        "all_78_blocks_strictly_positive_definite": all_chol_positive,
        "bundles": results,
    }


def extract_d4_headline_numbers() -> dict[str, Any]:
    vt = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt4 = vt ** 4
    b27_floor = (1.0 - (3.0 / 7.0) ** 4) * vt4

    w18_d4 = _load_json(POD_DIR / "r2_p3_w18/output.json")["c7_d4"]
    w07_d4 = _load_json(POD_DIR / "r2_p3_w07/certified_dual_d4.json")["c7_d4_full19"]
    w09_d4 = _load_json(POD_DIR / "r2_p3_w09/d4_clq3_active.json")
    w10_d4 = _load_json(POD_DIR / "r2_p3_w10/output.json")["c7_d4"]
    w14_base = _load_json(POD_DIR / "r2_p3_w14/d4_base_verified.json")
    w17_d4 = _load_json(POD_DIR / "r2_p3_w17/output.json")["c7_4_full"]
    w08_v = _load_json(POD_DIR / "r2_p3_w08/output.json")["verdict"]
    w19_d4 = _load_json(POD_DIR / "r2_p3_w19/output.json")["terwilliger_3pt_plain_C7_d4"]

    w09_map = {}
    for row in w09_d4:
        r0 = row["rounds"][0]
        fin = row["final"]
        w09_map[str(row["rho"])] = {
            "no_clq3_pobj": r0["pobj"],
            "active_clq3_pobj": fin["pobj"],
            "active_clq3_dobj": fin["dobj"],
            "solver": fin["solver"],
            "status": fin["status"],
            "min_dual_eig": fin["min_dual_eig"],
            "max_dual_residual": fin["max_dual_residual"],
            "max_clq3_viol_present": fin["max_clq3_viol_present"],
        }

    phi4_vt_cl_true = w18_d4["C7_d4_vartheta_clTrue_max_Phi"]["Phi"]
    phi4_vt_cl_false = w18_d4["C7_d4_vartheta_clFalse_max_Phi"]["Phi"]
    e_vt_cl_true = w18_d4["C7_d4_vartheta_clTrue_min_E_edge"]["E_edge"]
    psi4_vt_cl_true = w18_d4["C7_d4_vartheta_clTrue_max_Psi"]["Psi"]

    return {
        "constants": {
            "vartheta_C7": vt,
            "vartheta_C7_pow4": vt4,
            "rho_330_pow4": 3.30 ** 4,
            "bucket27_floor_d4_raw": b27_floor,
            "bucket27_floor_d4_plus1": b27_floor + 1.0,
        },
        "P4_vartheta_relaxation_ladder": {
            "w18_clarabel_optimal_clFalse_M0_M1": {
                "max_Phi_4": phi4_vt_cl_false,
                "min_E_edge": w18_d4["C7_d4_vartheta_clFalse_min_E_edge"]["E_edge"],
                "receipt": w18_d4["C7_d4_vartheta_clFalse_max_Phi"]["solver_receipt"],
                "min_E_edge_receipt": w18_d4["C7_d4_vartheta_clFalse_min_E_edge"]["solver_receipt"],
            },
            "w07_scs_projected_dual_M0_M1": {
                "certified_ub_Phi_4": w07_d4["M0_M1_phi"]["certified_upper_bound"],
                "unpenalized_primal": w07_d4["M0_M1_phi"]["primal_obj_raw"],
                "residual_penalty": w07_d4["M0_M1_phi"]["penalty_total"],
                "brackets_w18_exact": phi4_vt_cl_false <= w07_d4["M0_M1_phi"]["certified_upper_bound"],
            },
            "w18_clarabel_optimal_clTrue_M0_M1_MQ": {
                "max_Phi_4": phi4_vt_cl_true,
                "min_E_edge": e_vt_cl_true,
                "max_Psi_4": psi4_vt_cl_true,
                "max_Phi_receipt": w18_d4["C7_d4_vartheta_clTrue_max_Phi"]["solver_receipt"],
                "min_E_edge_receipt": w18_d4["C7_d4_vartheta_clTrue_min_E_edge"]["solver_receipt"],
                "max_Psi_receipt": w18_d4["C7_d4_vartheta_clTrue_max_Psi"]["solver_receipt"],
            },
            "w07_scs_projected_dual_M0_M1_MQ": {
                "certified_ub_Phi_4": w07_d4["M0_M1_MQ_phi"]["certified_upper_bound"],
                "certified_lb_E_edge": w07_d4["M0_M1_MQ_edge"]["certified_lower_bound"],
                "brackets_w18_phi4": phi4_vt_cl_true <= w07_d4["M0_M1_MQ_phi"]["certified_upper_bound"],
                "brackets_w18_e_edge": w07_d4["M0_M1_MQ_edge"]["certified_lower_bound"] <= e_vt_cl_true,
            },
            "w09_scs_full_T3_t_nonneg_Ma_active_clq3": w09_map.get(str(vt)) or w09_map.get("3.317667207394096"),
        },
        "P4_330_results": {
            "w18_clarabel_clTrue_min_E_edge": {
                "E_edge": w18_d4["C7_d4_3p30_clTrue_min_E_edge"]["E_edge"],
                "Phi_at_min_E": w18_d4["C7_d4_3p30_clTrue_min_E_edge"]["Phi"],
                "receipt": w18_d4["C7_d4_3p30_clTrue_min_E_edge"]["solver_receipt"],
            },
            "w18_clarabel_clTrue_max_Phi": {
                "Phi_4": w18_d4["C7_d4_3p30_clTrue_max_Phi"]["Phi"],
                "receipt": w18_d4["C7_d4_3p30_clTrue_max_Phi"]["solver_receipt"],
            },
            "w09_scs_active_clq3_330": w09_map.get("3.3"),
            "w09_scs_sweep_all_rho": w09_map,
        },
        "theta3_C7_4_consensus": {
            "w08_nt_ipm_blas3_38blk": {
                "primal": w08_v["theta3_C7_4_primal"],
                "dual_raw": w08_v["theta3_C7_4_dual_raw"],
                "dual_ub_conservative": w08_v["theta3_C7_4_dual_ub_conservative"],
                "root": w08_v["theta3_C7_4_per_dim"],
            },
            "w17_clarabel_almostsolved_38blk_checked": {
                "primal": w17_d4["primal_obj"],
                "dual": w17_d4["dual_obj"],
                "dual_ub_l1_padded": w17_d4["dual_ub_plus_l1_residual"],
                "root": w17_d4["primal_obj"] ** 0.25,
                "ratio": w17_d4["primal_obj"] / vt4,
                "min_dual_eig": w17_d4["min_dual_eig"],
                "eq_primal_max": w17_d4["eq_residual_primal_max"],
                "eq_dual_max_scaled": w17_d4["eq_residual_dual_max_scaled"],
                "duality_gap": w17_d4["duality_gap"],
                "duality_gap_scaled": w17_d4["duality_gap_scaled"],
                "status": w17_d4["status"],
            },
            "w14_clarabel_solved_19blk": {
                "primal": w14_base["obj_val"],
                "dual": w14_base["obj_val_dual"],
                "root": w14_base["M_per_dim"],
                "ratio": w14_base["obj_val"] / vt4,
                "receipt": w14_base["solver_receipt"],
            },
            "w10_clarabel_optimal_19blk": {
                "primal": w10_d4["full_recorded"]["primal_obj"],
                "root": w10_d4["full_recorded"]["per_dim_root"],
                "ratio": w10_d4["full_recorded"]["ratio_to_theta_d"],
                "min_dual_eig": w10_d4["full_recorded"]["min_dual_eig"],
                "max_eq_residual_raw": w10_d4["full_recorded"]["max_eq_residual_raw"],
                "rel_eq_residual_div_384": w10_d4["full_recorded"]["rel_eq_residual_div_384"],
                "duality_gap": w10_d4["full_recorded"]["duality_gap"],
                "status": w10_d4["full_recorded"]["status"],
            },
            "w19_clarabel_almostsolved_plain": {
                "primal": w19_d4["primal_value"],
                "root": w19_d4["per_dim"],
                "ratio": w19_d4["ratio_to_vartheta_d"],
                "status": w19_d4["solver_status_raw"],
                "clarabel_pres": w19_d4["clarabel_pres"],
                "clarabel_dres": w19_d4["clarabel_dres"],
                "clarabel_gap": w19_d4["clarabel_gap"],
            },
        },
    }


def main() -> int:
    stray = sorted(
        str(p.relative_to(POD_DIR))
        for p in POD_DIR.rglob("*")
        if p.name == "__pycache__" or p.suffix in {".pyc", ".pyo", ".so", ".dylib", ".o"}
    )
    report = {
        "agent": "r2_p3_lead",
        "pod": "pod3_globald",
        "python_executable": sys.executable,
        "worker_audit": audit_workers(),
        "clarabel_receipt_audit": audit_clarabel_receipts(),
        "gate_v8_reruns": audit_gate_v8_reruns(),
        "w12_dual_cert_reverification": audit_w12_dual_certificates(),
        "d4_headline": extract_d4_headline_numbers(),
        "stray_pycache_or_binaries": stray,
    }
    out_path = LEAD_DIR / "output.json"
    out_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print(f"Workers: {report['worker_audit']['n_workers']}, schema_issues={report['worker_audit']['n_schema_issues']}")
    print(f"CLARABEL records: {report['clarabel_receipt_audit']['total_clarabel_records']}, strict_pass={report['clarabel_receipt_audit']['strict_gate_v8_pass']}, eig_fail={report['clarabel_receipt_audit']['min_dual_eig_below_neg_1e9']}")
    print(f"w12 dual cert blocks: {report['w12_dual_cert_reverification']['total_psd_blocks_checked']}, all_pd={report['w12_dual_cert_reverification']['all_78_blocks_strictly_positive_definite']}")
    print(f"Gate v8 reruns match workers: {all(v['matches_worker_gate_result'] for v in report['gate_v8_reruns'].values())}")
    print(f"Stray pycache/binaries: {len(stray)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
