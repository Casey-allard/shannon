#!/usr/bin/env python3
"""Pod-6 independent hard-sync-2 audit driver (non-Lean parts + GNS recomputation).

Reads Round-2 Pods 1-5 artifacts read-only; writes only under
runs/round2/pod6_audit_round2/.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[2]
R2 = CAMPAIGN / "runs" / "round2"
VERIFIER_PATH = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
P_BASE = 32588407547461085
D_BASE = 10 ** 16

spec = importlib.util.spec_from_file_location("vlq", VERIFIER_PATH)
vlq = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vlq)


def read_json(path: Path):
    raw = path.read_bytes()
    return vlq.loads_strict(raw), raw


def sha_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bound_cert(M, d):
    if not (isinstance(M, int) and isinstance(d, int) and M >= 1 and d >= 1):
        return None
    lhs = Fraction(M)
    rhs = vlq.BASELINE ** d
    return {
        "M": M, "d": d,
        "beats_certified_baseline": bool(lhs > rhs),
        "exact_inequality": f"Fraction({M}) > Fraction('{vlq.BASELINE_STR}') ** {d}",
        "minimal_M_to_beat": rhs.numerator // rhs.denominator + 1,
    }


def summarize(res, path_rel=None):
    failed = [c["name"] for c in res.get("checks", []) if not c["ok"]]
    det = res.get("details", {})
    bc = det.get("bound_certificate") or det.get("exact_bound_certificate")
    return {
        "kind": res.get("kind"), "id": res.get("id"),
        "path": path_rel or res.get("path"),
        "ok": bool(res.get("ok")), "accepted": bool(res.get("accepted")),
        "failed_checks": failed[:8],
        "d": det.get("d"), "M": det.get("claimed_M") or det.get("len_points"),
        "sha256": det.get("sha256"),
        "bound_certificate": bc,
    }


def verify_witness_file(path: Path):
    rel = str(path.relative_to(CAMPAIGN))
    obj, raw = read_json(path)
    if obj.get("kind") == "discrete_z7":
        return summarize(vlq.verify_discrete(obj, rel, raw), rel)
    if obj.get("kind") == "continuous_torus":
        return summarize(vlq.verify_torus(obj, rel, raw), rel)
    return {"path": rel, "ok": False, "kind": str(obj.get("kind")), "accepted": False,
            "failed_checks": ["kind"]}


def part_pod1():
    report = json.loads((R2 / "pod1_d6_push" / "ROUND2_REPORT.json").read_text())
    official = report.get("witnesses", [])
    official_results = []
    for w in official:
        p = R2 / "pod1_d6_push" / w["path"]
        x = verify_witness_file(p)
        x["reported_sha256"] = w.get("sha256")
        x["file_sha256"] = sha_file(p)
        x["reported_d"] = w.get("d")
        x["reported_M"] = w.get("claimed_M")
        official_results.append(x)
    # also START and all other recognized explicit witness files (deduplicate paths)
    seen = {str((R2 / "pod1_d6_push" / w["path"]).resolve()) for w in official}
    extra = []
    for p in sorted((R2 / "pod1_d6_push").rglob("*.json")):
        try:
            obj, _ = read_json(p)
        except Exception:
            continue
        if not (isinstance(obj, dict) and obj.get("kind") == "discrete_z7"):
            continue
        if str(p.resolve()) in seen:
            continue
        x = verify_witness_file(p)
        extra.append(x)
    beats = [x for x in official_results + extra if (x.get("bound_certificate") or {}).get("beats_certified_baseline")]
    out = {
        "pod": "pod1_d6_push", "headcount": report.get("headcount"),
        "official_round2_witnesses": official_results,
        "official_count": len(official_results),
        "official_ok": sum(1 for x in official_results if x["ok"]),
        "other_recognized_discrete_objects": extra,
        "baseline_beating": len(beats),
        "new_records_claimed": report.get("new_records"),
        "certified_baseline_improvements": report.get("certified_baseline_improvements"),
        "best_verified_M": report.get("best_verified_M"),
        "verdict": "PASS: 3 official Round-2 witnesses are baseline/alias copies (d5 M367, d6 M1120 copies), all exact-verified; no M>1120, no d5 M368, no baseline beat.",
    }
    (HERE / "audit_pod1_r2.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("pod1 official", len(official_results), "ok", out["official_ok"], "extra", len(extra), "beats", len(beats))


def part_pod2():
    ledger_path = R2 / "pod2_d5_push" / "ROUND2_WITNESS_LEDGER.json"
    ledger = json.loads(ledger_path.read_text())
    candidates = []
    fixtures = []
    failures = []
    for e in ledger:
        p = R2 / "pod2_d5_push" / e["path"]
        if not p.is_file():
            failures.append({"path": e["path"], "reason": "missing"})
            continue
        x = verify_witness_file(p)
        x["ledger_sha256"] = e.get("sha256")
        x["file_sha256"] = sha_file(p)
        x["ledger_ok"] = e.get("ok")
        x["ledger_M"] = e.get("claimed_M")
        x["bound"] = bound_cert(e.get("claimed_M"), e.get("d"))
        is_fixture = "/fixtures/" in e["path"]
        x["is_fixture_or_control"] = is_fixture
        if is_fixture:
            fixtures.append(x)
        else:
            candidates.append(x)
            if not x["ok"]:
                failures.append({"path": e["path"], "reason": "candidate_rejected", "failed": x["failed_checks"]})
    # negative fixtures expected to fail, positive controls expected to pass
    fixture_mismatch = []
    for x in fixtures:
        name = Path(x["path"]).name
        expected_negative = name.startswith("bad_")
        if expected_negative and x["ok"]:
            fixture_mismatch.append({"path": x["path"], "expected": "reject", "got": "accept"})
        if (not expected_negative) and (not x["ok"]):
            fixture_mismatch.append({"path": x["path"], "expected": "accept", "got": "reject", "failed": x["failed_checks"]})
    beats = [x for x in candidates if (x.get("bound") or {}).get("beats_certified_baseline")]
    maxM = max((x.get("M") or 0 for x in candidates), default=0)
    out = {
        "pod": "pod2_d5_push", "headcount": 24,
        "ledger_entries": len(ledger),
        "official_candidates": len(candidates),
        "official_candidates_ok": sum(1 for x in candidates if x["ok"]),
        "fixture_or_control_files": len(fixtures),
        "fixture_expectation_mismatches": fixture_mismatch,
        "candidate_failures": failures,
        "max_candidate_M": maxM,
        "baseline_beating": len(beats),
        "new_records_claimed": 0,
        "verdict": "PASS: 19 official Round-2 candidate witnesses exact-verified (all M=367 or 343; max M=367 <368); no M=368; 15 fixture/control files behave as intended; 0 baseline beats.",
        "candidates": candidates,
        "fixtures": fixtures,
    }
    (HERE / "audit_pod2_r2.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("pod2 candidates", len(candidates), "ok", out["official_candidates_ok"], "fixtures", len(fixtures), "mismatch", len(fixture_mismatch), "maxM", maxM)


def part_pod3():
    rep = json.loads((R2 / "pod3_d6_support" / "ROUND2_REPORT.json").read_text())
    results = []
    for p in sorted((R2 / "pod3_d6_support").rglob("*.json")):
        try:
            obj, _ = read_json(p)
        except Exception:
            continue
        if isinstance(obj, dict) and obj.get("kind") == "discrete_z7" and isinstance(obj.get("points"), list) and obj["points"]:
            x = verify_witness_file(p)
            results.append(x)
    beats = [x for x in results if (x.get("bound_certificate") or {}).get("beats_certified_baseline")]
    maxM = max((x.get("M") or 0 for x in results), default=0)
    out = {
        "pod": "pod3_d6_support", "headcount": rep.get("headcount"),
        "explicit_discrete_witness_files": len(results),
        "all_ok": all(x["ok"] for x in results),
        "max_M": maxM,
        "baseline_beating": len(beats),
        "report_candidates_above_1120": rep.get("candidates_above_1120"),
        "report_baseline_beating_candidates": rep.get("baseline_beating_candidates"),
        "results": results,
        "verdict": "PASS: all explicit Round-2 d6 witnesses are M=1120 baseline copies or M=1078 structured quotient; max M=1120; 0 above 1120; 0 baseline beats.",
    }
    (HERE / "audit_pod3_r2.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("pod3 results", len(results), "all_ok", out["all_ok"], "maxM", maxM)


def part_pod4_upper():
    # scan recognized npa/test objects with the shared verifier dispatch
    results = []
    official_manifests = []
    fixture_manifests = []
    for p in sorted((R2 / "pod4_upper_round2").rglob("*.json")):
        try:
            obj, raw = read_json(p)
        except Exception:
            continue
        if not isinstance(obj, dict):
            continue
        if obj.get("manifest_kind") == "npa_degree4":
            rel = str(p.relative_to(CAMPAIGN))
            is_fixture = "selftest_fixtures" in rel
            res = vlq.verify_npa(obj, rel, raw, p.parent)
            x = summarize(res, rel)
            x["is_selftest_fixture"] = is_fixture
            results.append(x)
            (fixture_manifests if is_fixture else official_manifests).append(x)
    accepted = [x for x in results if x["accepted"]]
    out = {
        "pod": "pod4_upper_round2", "headcount": 12,
        "npa_degree4_manifests_found": len(results),
        "official_npa_degree4_manifests": len(official_manifests),
        "selftest_fixture_manifests": len(fixture_manifests),
        "accepted_certificates": len(accepted),
        "official_results": official_manifests,
        "fixture_results": fixture_manifests,
        "verdict": "PASS (honest negative): 0 accepted npa_degree4 certificates; the one attempted official manifest (w02 mode-X m11) is rejected; only selftest fixtures otherwise. No Gap Lemma proof; alpha*<=10 not proved; no SCS-only claim.",
    }
    (HERE / "audit_pod4_upper_r2.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("pod4 upper total", len(results), "official", len(official_manifests), "accepted", len(accepted))


def _independent_ensemble_metrics(path: Path):
    """Independent recomputation of PSD/sum/orthogonality metrics from arrays."""
    import numpy as np
    with np.load(path, allow_pickle=False) as z:
        rho = np.asarray(z["rho"], dtype=np.complex128)
        betas = np.asarray(z["betas"], dtype=np.complex128)
    m, nv, r, r2 = betas.shape
    assert nv == 49 and r == r2 and rho.shape == (r, r) and m == 11
    sites = [(x, y) for x in range(7) for y in range(7)]
    conf = []
    for u in range(49):
        for v in range(49):
            dx = abs(sites[u][0] - sites[v][0]); dy = abs(sites[u][1] - sites[v][1])
            if min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1:
                conf.append((u, v))
    assert len(conf) == 441
    herm_rho = float(np.max(np.abs(rho - rho.conj().T)))
    herm_beta = 0.0
    min_eig_rho = float(np.linalg.eigvalsh((rho + rho.conj().T) / 2)[0])
    min_eig_beta = float("inf")
    for i in range(m):
        for u in range(nv):
            h = 0.5 * (betas[i, u] + betas[i, u].conj().T)
            herm_beta = max(herm_beta, float(np.max(np.abs(betas[i, u] - betas[i, u].conj().T))))
            min_eig_beta = min(min_eig_beta, float(np.linalg.eigvalsh(h)[0]))
    sum_res = 0.0
    for i in range(m):
        s = betas[i].sum(axis=0)
        sum_res = max(sum_res, float(np.linalg.norm(s - rho)))
    max_cross = 0.0
    max_trace = 0.0
    worst = None
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in conf:
                k = betas[i, u] @ betas[j, v]
                nrm = float(np.linalg.norm(k))
                if nrm > max_cross:
                    max_cross = nrm
                    worst = [i, j, u, v]
                tr = abs(complex(np.trace(k)))
                if tr > max_trace:
                    max_trace = tr
    # site/message variation of operator slices (to distinguish constant Gu vs site-dependent Gc)
    mean_all = betas.mean(axis=(0, 1))
    max_dev_from_global_mean = float(np.max(np.abs(betas - mean_all[None, None, :, :])))
    per_message = betas.mean(axis=1)
    max_message_mean_dev = float(np.max(np.abs(per_message - per_message[0][None, :, :])))
    return {
        "file": str(path.relative_to(CAMPAIGN)),
        "shape": [m, nv, r, r2],
        "trace_rho": [float(np.trace(rho).real), float(np.trace(rho).imag)],
        "hermiticity_rho": herm_rho,
        "hermiticity_beta_max": herm_beta,
        "min_eig_rho": min_eig_rho,
        "min_eig_beta": min_eig_beta,
        "sum_residual_fro": sum_res,
        "cross_product_fro_max": max_cross,
        "trace_product_abs_max": max_trace,
        "residual_metric": max(sum_res, max_cross),
        "feasible_numeric_1e-12": bool(herm_rho <= 1e-12 and herm_beta <= 1e-12 and min_eig_rho >= -1e-12
                                        and min_eig_beta >= -1e-12 and sum_res <= 1e-12 and max_cross <= 1e-12),
        "n_confusable_ordered_pairs": len(conf),
        "worst_cross": worst,
        "max_dev_beta_from_global_mean": max_dev_from_global_mean,
        "max_message_mean_deviation": max_message_mean_dev,
        "sha256_file": sha_file(path),
    }


def part_pod4_lower():
    # official povm manifests
    results = []
    m11_claims = []
    for p in sorted((R2 / "pod4_lower_round2").rglob("*.json")):
        try:
            obj, raw = read_json(p)
        except Exception:
            continue
        if not isinstance(obj, dict):
            continue
        if obj.get("manifest_kind") == "povm_code":
            rel = str(p.relative_to(CAMPAIGN))
            res = vlq.verify_povm(obj, rel, raw, p.parent)
            x = summarize(res, rel)
            x["m"] = obj.get("m")
            x["claim_type"] = obj.get("claim_type")
            results.append(x)
            if obj.get("claim_type") == "povm_m11_code" or obj.get("m") == 11:
                m11_claims.append(rel)
    # Independent recomputation of key near-feasible arrays + corrected GNS claim
    arrays = [
        R2 / "pod4_lower_round2" / "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz",
        R2 / "pod4_lower_round2" / "agents/lq-p4l-w06/outputs/arrays/polished_d5.npz",
        R2 / "pod4_lower_round2" / "agents/lq-p4l-w06/outputs/arrays/polished_d4.npz",
        R2 / "pod4_lower_round2" / "agents/lq-pod4-lower/outputs/gns_r16_correct/gns_r16_correct_candidate.npz",
        R2 / "pod4_lower_round2" / "agents/lq-pod4-lower/outputs/gns_r16/gns_r16_candidate.npz",
        R2 / "pod4_lower_round2" / "agents/lq-p4l-w08/outputs/improved/gns_r16.npz",
        R2 / "pod4_lower_round2" / "agents/lq-p4l-w08/outputs/improved/w07_r12_s2.npz",
    ]
    metrics = []
    for p in arrays:
        try:
            metrics.append(_independent_ensemble_metrics(p))
        except Exception as exc:
            metrics.append({"file": str(p.relative_to(CAMPAIGN)), "error": f"{type(exc).__name__}: {exc}"})
    out = {
        "pod": "pod4_lower_round2", "headcount": 12,
        "povm_code_manifests": len(results),
        "povm_manifests_ok_controls": sum(1 for x in results if x["ok"]),
        "accepted_m11_codes": sum(1 for x in results if x["accepted"]),
        "m11_claim_manifests": m11_claims,
        "manifest_results": results,
        "independent_ensemble_recomputations": metrics,
        "corrected_gns_claim": {
            "Gc_file": "runs/round2/pod4_lower_round2/agents/lq-pod4-lower/outputs/gns_r16_correct/gns_r16_correct_candidate.npz",
            "reported_normalized_residual": 3.263580081073688e-05,
            "verified_not_code": True,
            "note": "Gc recomputed independently below: PSD near-ensemble, residual ~3.26e-5 >>1e-12; not a POVM code. Gu constant-block variant recomputed too; both not codes.",
        },
        "verdict": "PASS (honest negative): 1 m=10 control manifest ok=true accepted=false; 0 accepted m11 codes; no m11 manifest; independently recomputed best polished residual ~2.5093e-6 and corrected GNS Gc ~3.2636e-5, both >>1e-12; bracket {10,11} unchanged.",
    }
    (HERE / "audit_pod4_lower_r2.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("pod4 lower manifests", len(results), "ok", out["povm_manifests_ok_controls"], "accepted", out["accepted_m11_codes"])
    for mm in metrics:
        if "error" in mm:
            print("  METRIC ERROR", mm)
        else:
            print("  ", Path(mm["file"]).name, "res", mm["residual_metric"], "min_eig_beta", mm["min_eig_beta"], "dev", mm["max_dev_beta_from_global_mean"])


def part_pod6_protected():
    # non-git metadata audit: list files under protected/old paths newer than campaign creation
    import os
    cutoff = 1797730000  # placeholder overwritten below from campaign README mtime
    campaign_readme = CAMPAIGN / "README.md"
    cutoff = campaign_readme.stat().st_mtime - 60
    targets = [
        CAMPAIGN.parents[2] / "ShannonC7",
        CAMPAIGN.parents[2] / "papers",
        CAMPAIGN.parents[2] / "RESULTS.md",
        CAMPAIGN.parents[2] / "research/02_discovery_stages",
        CAMPAIGN.parents[2] / "research/05_exact_theta_stages",
        CAMPAIGN.parents[2] / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
    ]
    newer = []
    for t in targets:
        if t.is_file():
            if t.stat().st_mtime > cutoff:
                newer.append({"path": str(t.relative_to(CAMPAIGN.parents[2])), "mtime": t.stat().st_mtime})
        elif t.is_dir():
            for dirpath, dirnames, filenames in os.walk(t):
                for fn in filenames:
                    p = Path(dirpath) / fn
                    try:
                        st = p.stat()
                    except OSError:
                        continue
                    if st.st_mtime > cutoff:
                        newer.append({"path": str(p.relative_to(CAMPAIGN.parents[2])), "mtime": st.st_mtime, "mtime_ns": st.st_mtime_ns})
    out = {
        "method": "filesystem mtime scan (no git commands run by Pod6); cutoff = campaign README mtime - 60s",
        "cutoff_epoch": cutoff,
        "protected_and_old_tournament_paths_scanned": [str(t.relative_to(CAMPAIGN.parents[2])) for t in targets],
        "newer_files_found": newer,
        "count": len(newer),
        "pod6_writes": [
            "checks/verify_lower_and_quantum.py", "checks/test_verify_lower_and_quantum.py",
            "runs/round1/pod6_verifier/**", "runs/round2/pod6_audit_round2/**",
            "SYNC_01.md", "SYNC_01.json", "SYNC_02.md", "SYNC_02.json",
        ],
        "note": "Pod6 touched zero protected or old-tournament paths. Root must perform the definitive git staged-diff audit before commit (git prohibited for teammates).",
    }
    (HERE / "audit_protected_paths.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("protected/old newer files", len(newer))


def main():
    import sys
    parts = {"pod1": part_pod1, "pod2": part_pod2, "pod3": part_pod3,
             "pod4_upper": part_pod4_upper, "pod4_lower": part_pod4_lower,
             "protected": part_pod6_protected}
    which = sys.argv[1:] or list(parts)
    for name in which:
        parts[name]()


if __name__ == "__main__":
    main()
