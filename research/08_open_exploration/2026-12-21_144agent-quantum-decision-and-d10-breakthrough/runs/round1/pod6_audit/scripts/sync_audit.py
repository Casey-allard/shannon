#!/usr/bin/env python3
"""Pod-6 SYNC audit driver: fresh verification of all Pod 1-5 outputs.

Run ONLY after the root's explicit SYNC signal (Round-1 isolation).
Reads campaign pod output directories read-only; writes only under the Pod-6
audit output directory. Uses the pinned verifier and the Pod-6 rational Farkas
verifier as fresh subprocesses.

Usage:
  python3 -B -W error runs/round1/pod6_audit/scripts/sync_audit.py --round 1
  python3 -B -W error runs/round1/pod6_audit/scripts/sync_audit.py --round 2
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
BASELINE = Fraction("3.2588407547461085")
SEED_BEST = {5: 367, 6: 1120, 7: 0, 8: 12143, 9: 39636, 10: 134705, 11: 0, 12: 0}
KNOWN_KINDS = {"discrete_z7", "continuous_torus"}
KNOWN_MANIFEST_KINDS = {"npa_degree4", "povm_code", "lean_module", "rational_farkas"}
FIXTURE_MARKERS = ("/fixtures/", "/fixture/", "/selftest", "/negative", "/controls/",
                   "/bad_", "/fixture_", "_fixture", "/probe/", "/probes/")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def minimal_M(d: int) -> int:
    q = BASELINE ** d
    return q.numerator // q.denominator + 1


def run_cmd(cmd, cwd=None):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    p = subprocess.run(cmd, cwd=str(cwd) if cwd else None, env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return p.returncode, p.stdout, p.stderr


def is_fixture_path(path: str) -> bool:
    low = path.replace("\\", "/").lower()
    return any(m in low for m in FIXTURE_MARKERS)


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def classify_json_walk(pod_dir: Path):
    """Independent discovery of kind-tagged objects (plain json parse)."""
    found = {"discrete_z7": [], "continuous_torus": [],
             "manifest:npa_degree4": [], "manifest:povm_code": [],
             "manifest:lean_module": [], "manifest:rational_farkas": [],
             "unparseable_candidate_like": []}
    for p in sorted(pod_dir.rglob("*.json")):
        try:
            raw = p.read_bytes()
        except OSError:
            continue
        try:
            obj = json.loads(raw.decode("utf-8"))
        except Exception:
            if (b'"manifest_kind"' in raw or b'"kind"' in raw) and len(raw) < 50_000_000:
                found["unparseable_candidate_like"].append(str(p))
            continue
        if not isinstance(obj, dict):
            continue
        k = obj.get("kind")
        if isinstance(k, str) and k in KNOWN_KINDS:
            found[k].append(str(p))
        mk = obj.get("manifest_kind")
        if isinstance(mk, str) and mk in KNOWN_MANIFEST_KINDS:
            found["manifest:" + mk].append(str(p))
    return found


def summarize_lower_quantum(report: dict):
    out = {"checked": 0, "passed": 0, "failed": 0, "accepted": 0,
           "accepted_non_fixture": [], "failed_non_fixture": [],
           "fixture_results": [], "by_kind": {}}
    for r in report.get("results", []):
        out["checked"] += 1
        ok = bool(r.get("ok"))
        acc = bool(r.get("accepted"))
        if ok:
            out["passed"] += 1
        else:
            out["failed"] += 1
        if acc:
            out["accepted"] += 1
        path = str(r.get("path", ""))
        kind = r.get("kind")
        det = r.get("details", {}) or {}
        bc = det.get("bound_certificate") if isinstance(det, dict) else None
        entry = {
            "path": path,
            "kind": kind,
            "id": r.get("id"),
            "ok": ok,
            "accepted": acc,
            "failed_checks": [c.get("name") for c in r.get("checks", []) if not c.get("ok")],
            "sha256": det.get("sha256") if isinstance(det, dict) else None,
            "claims": r.get("claims") if isinstance(r.get("claims"), dict) else None,
        }
        if bc:
            entry["bound_certificate"] = {k: bc.get(k) for k in (
                "d", "M", "beats_certified_baseline", "minimal_integer_M_to_beat_baseline",
                "root_M", "exact_inequality")}
        bk = out["by_kind"].setdefault(str(kind), {"checked": 0, "ok": 0,
                                                     "accepted": 0, "failed": 0})
        bk["checked"] += 1
        bk["ok"] += int(ok)
        bk["accepted"] += int(acc)
        bk["failed"] += int(not ok)
        if is_fixture_path(path):
            out["fixture_results"].append(entry)
        else:
            if acc:
                out["accepted_non_fixture"].append(entry)
            if not ok:
                out["failed_non_fixture"].append(entry)
    return out


def summarize_rational(report: dict):
    out = {"checked": 0, "passed": 0, "failed": 0, "accepted": 0,
           "accepted_entries": [], "failed_entries": [], "by_claim": {}}
    for r in report.get("results", []):
        out["checked"] += 1
        ok = bool(r.get("ok"))
        acc = bool(r.get("accepted"))
        out["passed"] += int(ok)
        out["failed"] += int(not ok)
        out["accepted"] += int(acc)
        path = str(r.get("path", ""))
        entry = {
            "path": path, "claim_id": r.get("claim_id"),
            "claim_type": r.get("claim_type"), "kind": r.get("certificate_kind"),
            "ok": ok, "accepted": acc,
            "failed_checks": r.get("failed_checks", []),
            "summary": r.get("summary", {}),
            "system_hashes": r.get("system_hashes", {}),
        }
        ct = str(r.get("claim_type"))
        b = out["by_claim"].setdefault(ct, {"checked": 0, "ok": 0, "accepted": 0})
        b["checked"] += 1
        b["ok"] += int(ok)
        b["accepted"] += int(acc)
        if acc:
            out["accepted_entries"].append(entry)
        if not ok:
            out["failed_entries"].append(entry)
    return out


def collect_meta(pod_dir: Path):
    """Roster/report/per-agent artifact presence for one pod."""
    meta = {"pod_dir": str(pod_dir), "file_count": 0, "has_ROSTER": False,
            "roster_headcount": None, "has_POD_REPORT_md": False,
            "has_POD_REPORT_json": False, "agent_dirs": 0,
            "agents_with_submission": 0, "agents_with_README": 0,
            "agents_missing_submission": [], "agents_missing_README": [],
            "report_mentions": {}}
    files = [p for p in pod_dir.rglob("*") if p.is_file()]
    meta["file_count"] = len(files)
    rp = pod_dir / "ROSTER.json"
    if rp.is_file():
        meta["has_ROSTER"] = True
        try:
            ro = load_json(rp)
            if isinstance(ro, dict):
                for key in ("headcount", "count", "total_agents", "size"):
                    if isinstance(ro.get(key), int):
                        meta["roster_headcount"] = ro[key]
                        break
                if meta["roster_headcount"] is None:
                    for key in ("members", "agents", "workers", "roster"):
                        if isinstance(ro.get(key), list):
                            meta["roster_headcount"] = len(ro[key])
                            break
        except Exception as exc:
            meta["roster_error"] = str(exc)
    meta["has_POD_REPORT_md"] = (pod_dir / "POD_REPORT.md").is_file()
    meta["has_POD_REPORT_json"] = (pod_dir / "POD_REPORT.json").is_file()
    agents = pod_dir / "agents"
    if agents.is_dir():
        dirs = sorted([d for d in agents.iterdir() if d.is_dir()])
        meta["agent_dirs"] = len(dirs)
        for d in dirs:
            if (d / "submission.json").is_file():
                meta["agents_with_submission"] += 1
            else:
                meta["agents_missing_submission"].append(d.name)
            if (d / "README.md").is_file():
                meta["agents_with_README"] += 1
            else:
                meta["agents_missing_README"].append(d.name)
    return meta


def independent_povm_check(manifest_path: str):
    """Strict independent POVM gate (compensates v1.1.0 missing-data bypass).

    Requires a real data dict, hash match, npz load, and independently
    recomputes Hermiticity/PSD/trace/rank/completeness/orthogonality metrics.
    """
    import numpy as np
    out = {"manifest": manifest_path, "ok": False, "strict_ok": False,
           "failed": []}
    try:
        obj = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    except Exception as exc:
        out["failed"].append(f"manifest_load:{type(exc).__name__}: {exc}")
        return out
    if not isinstance(obj, dict):
        out["failed"].append("manifest_not_object")
        return out
    data = obj.get("data")
    if not isinstance(data, dict):
        out["failed"].append("data_not_object")
        return out
    path_field = data.get("path")
    declared_sha = data.get("sha256")
    if not isinstance(path_field, str) or not path_field:
        out["failed"].append("data.path_missing")
        return out
    target = Path(path_field)
    if not target.is_absolute():
        target = Path(manifest_path).parent / target
    if not target.is_file():
        out["failed"].append("data.file_missing")
        return out
    actual_sha = sha256_file(target)
    out["data_path"] = str(target)
    out["data_file_sha256"] = actual_sha
    if declared_sha != actual_sha:
        out["failed"].append("data.sha256_mismatch")
        return out
    try:
        with np.load(target, allow_pickle=False) as z:
            arrays = {k: np.asarray(z[k]) for k in z.files}
    except Exception as exc:
        out["failed"].append(f"data.npz_load:{type(exc).__name__}: {exc}")
        return out
    m = obj.get("m")
    rank = obj.get("rank")
    data.get("rho_key", "rho")
    rho = arrays.get(data.get("rho_key", "rho"))
    eff_key = data.get("effects_key", "effects")
    effects = arrays.get(eff_key)
    vectors = arrays.get(data.get("vectors_key", "vectors"))
    if rho is None:
        out["failed"].append("rho_missing")
        return out
    if effects is None and vectors is not None:
        vv = np.asarray(vectors)
        if vv.ndim == 3:
            effects = vv[..., :, None] * vv[..., None, :].conj()
    if effects is None:
        out["failed"].append("effects_missing")
        return out
    rho = np.asarray(rho)
    effects = np.asarray(effects)
    try:
        r = rho.shape[0]
        if rho.ndim != 2 or rho.shape != (r, r) or not np.issubdtype(rho.dtype, np.number):
            out["failed"].append("rho_shape_dtype")
            return out
        if effects.shape != (int(m), 49, int(rank), int(rank)):
            out["failed"].append("effects_shape")
            return out
        rc = rho.astype(np.complex128, copy=False)
        ec = effects.astype(np.complex128, copy=False)
        if not (np.isfinite(rc).all() and np.isfinite(ec).all()):
            out["failed"].append("non_finite")
            return out
        herm_rho = float(np.max(np.abs(rc - rc.conj().T)))
        eig_rho = np.linalg.eigvalsh((rc + rc.conj().T) / 2)
        herm_eff = float(np.max(np.abs(ec - ec.conj().transpose(0, 1, 3, 2))))
        min_eff = float("inf")
        for i in range(int(m)):
            for u in range(49):
                mat = (ec[i, u] + ec[i, u].conj().T) / 2
                min_eff = min(min_eff, float(np.linalg.eigvalsh(mat)[0]))
        tr = complex(np.trace(rc))
        sums = ec.sum(axis=1)
        comp = max(float(np.linalg.norm(sums[i] - rc)) for i in range(int(m)))
        sites = obj.get("sites")
        coords = [(int(a), int(b)) for a, b in sites]
        conf = []
        for u in range(49):
            for v in range(49):
                dx = abs(coords[u][0] - coords[v][0])
                dy = abs(coords[u][1] - coords[v][1])
                if min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1:
                    conf.append((u, v))
        max_fro = 0.0
        max_abs = 0.0
        for i in range(int(m)):
            for j in range(i + 1, int(m)):
                for (u, v) in conf:
                    prod = ec[i, u] @ ec[j, v]
                    max_fro = max(max_fro, float(np.linalg.norm(prod)))
                    max_abs = max(max_abs, float(np.max(np.abs(prod))) if prod.size else 0.0)
        gram_dev = None
        if vectors is not None and np.asarray(vectors).ndim == 3:
            vv = np.asarray(vectors).astype(np.complex128, copy=False)
            if vv.shape == (int(m), 49, int(rank)):
                outer = vv[..., :, None] * vv[..., None, :].conj()
                gram_dev = float(np.max(np.abs(ec - outer)))
        out["metrics"] = {
            "m": m, "rank": rank, "rho_dim": r,
            "hermiticity_rho": herm_rho, "min_eig_rho": float(eig_rho[0]),
            "trace_rho_real": float(tr.real), "trace_rho_imag": float(tr.imag),
            "hermiticity_effects": herm_eff, "min_eig_effects": min_eff,
            "completeness_fro": comp, "orthogonality_fro": max_fro,
            "orthogonality_max_abs": max_abs, "gram_dev": gram_dev,
            "confusable_ordered_pairs": len(conf),
        }
        ok1 = (herm_rho <= 1e-9 and eig_rho[0] >= -1e-9 and abs(tr - 1) <= 1e-9
               and herm_eff <= 1e-9 and min_eff >= -1e-9 and comp <= 1e-9
               and max_fro < 1e-12)
        # stricter 1e-12 feasible survivor flag (campaign standard)
        strict = (herm_rho <= 1e-12 and eig_rho[0] >= -1e-12
                  and abs(tr - 1) <= 1e-12 and herm_eff <= 1e-12
                  and min_eff >= -1e-12 and comp <= 1e-12 and max_fro < 1e-12
                  and (gram_dev is None or gram_dev <= 1e-12))
        out["ok"] = bool(ok1)
        out["strict_ok"] = bool(strict)
        if not ok1:
            out["failed"].append("independent_povm_thresholds")
    except Exception as exc:
        out["failed"].append(f"independent_povm_exception:{type(exc).__name__}: {exc}")
    return out


def independent_npa_receipt(manifest_path: str):
    """Inspect whether an accepted npa_degree4 manifest carries real matrix files."""
    out = {"manifest": manifest_path, "has_matrix_files": False,
           "receipt_matrices": 0, "failed": []}
    try:
        obj = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
        rec = obj.get("dual_receipt")
        if not isinstance(rec, dict):
            out["failed"].append("dual_receipt_missing")
            return out
        mats = rec.get("matrices")
        if isinstance(mats, list) and mats:
            out["has_matrix_files"] = True
            out["receipt_matrices"] = len(mats)
            out["receipt_eigenvalues_only"] = False
        else:
            out["receipt_eigenvalues_only"] = True
            out["failed"].append("no_matrix_files_eigenvalue_list_only")
    except Exception as exc:
        out["failed"].append(f"{type(exc).__name__}: {exc}")
    return out


def protected_checks(campaign: Path, outdir: Path):
    root = campaign.parents[2]
    pod6 = campaign / "runs/round1/pod6_audit"
    res = {"mtime": None, "content": None}
    w13 = pod6 / "agents/qd-p6-w13/protected_path_audit.py"
    w14 = pod6 / "agents/qd-p6-w14/hash_audit.py"
    base13 = pod6 / "agents/qd-p6-w13/protected_paths_baseline.json"
    base14 = pod6 / "agents/qd-p6-w14/baseline.json"
    if w13.is_file() and base13.is_file():
        rep = outdir / "protected_mtime_check.json"
        rc, so, se = run_cmd([PYTHON, "-B", "-W", "error", str(w13), "--check",
                              "--root", str(root), "--baseline", str(base13),
                              "--json-report", str(rep)])
        ent = {"returncode": rc, "report_path": str(rep),
               "stdout_tail": so.decode("utf-8", "replace")[-4000:],
               "stderr_tail": se.decode("utf-8", "replace")[-1000:]}
        try:
            rj = load_json(rep)
            # keep compact: per-category counts and paths are in report file
            ent["report_keys"] = sorted(rj.keys())
            for k in ("status", "equal", "counts", "summary", "per_target"):
                if k in rj:
                    ent[k] = rj[k]
        except Exception as exc:
            ent["parse_error"] = str(exc)
        res["mtime"] = ent
    if w14.is_file() and base14.is_file():
        rep = outdir / "protected_content_compare.json"
        rc, so, se = run_cmd([PYTHON, "-B", "-W", "error", str(w14), "compare",
                              "--baseline", str(base14), "--root", str(root),
                              "--json-out", str(rep)])
        ent = {"returncode": rc, "report_path": str(rep),
               "stdout_tail": so.decode("utf-8", "replace")[-4000:],
               "stderr_tail": se.decode("utf-8", "replace")[-1000:]}
        try:
            rj = load_json(rep)
            ent["report_keys"] = sorted(rj.keys())
            for k in ("clean", "summary", "counts", "per_target", "diffs"):
                if k in rj and k != "diffs":
                    ent[k] = rj[k]
        except Exception as exc:
            ent["parse_error"] = str(exc)
        res["content"] = ent
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--round", type=int, required=True, choices=(1, 2))
    ap.add_argument("--skip-protected", action="store_true")
    args = ap.parse_args(argv)
    here = Path(__file__).resolve()
    campaign = here.parents[4]
    rnd = f"round{args.round}"
    runs_dir = campaign / "runs" / rnd
    pod6_out = runs_dir / "pod6_audit" / "out"
    pod6_out.mkdir(parents=True, exist_ok=True)
    verifier_lq = campaign / "checks/verify_lower_and_quantum.py"
    verifier_rf = campaign / "checks/verify_rational_farkas.py"

    pod_dirs = []
    if runs_dir.is_dir():
        for d in sorted(runs_dir.iterdir()):
            if not d.is_dir():
                continue
            if d.name.startswith("pod6"):
                continue
            pod_dirs.append(d)

    audit = {
        "tool": "sync_audit.py", "round": args.round,
        "campaign": str(campaign), "pods": {}, "protected": None,
        "verifier_lq_sha256": sha256_file(verifier_lq) if verifier_lq.is_file() else None,
        "verifier_rf_sha256": sha256_file(verifier_rf) if verifier_rf.is_file() else None,
    }

    # fresh selftests first
    selftests = {}
    for label, vp in (("verify_lower_and_quantum", verifier_lq),
                      ("verify_rational_farkas", verifier_rf)):
        rc, so, se = run_cmd([PYTHON, "-B", "-W", "error", str(vp), "--selftest"])
        try:
            j = json.loads(so.decode("utf-8"))
            selftests[label] = {"returncode": rc, "ok": j.get("ok"),
                                "version": j.get("version"),
                                "stderr": se.decode("utf-8", "replace")[:500]}
        except Exception as exc:
            selftests[label] = {"returncode": rc, "ok": False, "parse_error": str(exc),
                                "stderr": se.decode("utf-8", "replace")[:500]}
    audit["selftests"] = selftests

    for pod_dir in pod_dirs:
        pod = pod_dir.name
        pout = pod6_out / pod
        pout.mkdir(parents=True, exist_ok=True)
        entry = {"pod_dir": str(pod_dir), "meta": collect_meta(pod_dir)}

        # --- fresh lower/quantum verifier with --rerun-lean -----------------
        lq_out = pout / "verify_lower_quantum.json"
        rc, so, se = run_cmd([PYTHON, "-B", "-W", "error", str(verifier_lq),
                              "--scan-dir", str(pod_dir), "--authorize-pod-scan",
                              "--rerun-lean", "--json-out", str(lq_out)])
        lq = {"returncode": rc, "stderr_tail": se.decode("utf-8", "replace")[-1500:]}
        try:
            rep = load_json(lq_out)
            lq["report_ok"] = rep.get("ok")
            lq["summary"] = rep.get("summary")
            lq["discovery"] = rep.get("discovery")
            lq["parsed"] = summarize_lower_quantum(rep)
        except Exception as exc:
            lq["parse_error"] = str(exc)
        entry["verify_lower_quantum"] = lq

        # --- fresh rational Farkas verifier ---------------------------------
        rf_out = pout / "verify_rational_farkas.json"
        rc, so, se = run_cmd([PYTHON, "-B", "-W", "error", str(verifier_rf),
                              "--scan-dir", str(pod_dir),
                              "--json-out", str(rf_out)])
        rf = {"returncode": rc, "stderr_tail": se.decode("utf-8", "replace")[-1500:]}
        try:
            rep = load_json(rf_out)
            rf["report_ok"] = rep.get("ok")
            rf["summary"] = rep.get("summary")
            rf["discovery"] = rep.get("discovery")
            rf["parsed"] = summarize_rational(rep)
        except Exception as exc:
            rf["parse_error"] = str(exc)
        entry["verify_rational_farkas"] = rf

        # --- independent JSON classification walk ---------------------------
        try:
            entry["classify_walk"] = classify_json_walk(pod_dir)
        except Exception as exc:
            entry["classify_walk_error"] = str(exc)

        audit["pods"][pod] = entry

    if not args.skip_protected:
        try:
            audit["protected"] = protected_checks(campaign, pod6_out)
        except Exception as exc:
            audit["protected"] = {"error": f"{type(exc).__name__}: {exc}"}

    # ---- independent strict gates for manifest paths --------------------
    gates = {"povm_v1_1_accepted": [], "npa_v1_1_accepted": []}
    for pod in audit["pods"]:
        rep_path = pod6_out / pod / "verify_lower_quantum.json"
        if not rep_path.is_file():
            continue
        try:
            rep = load_json(rep_path)
        except Exception:
            continue
        for r in rep.get("results", []):
            if not (r.get("accepted") and not is_fixture_path(str(r.get("path", "")))):
                continue
            kind = r.get("kind")
            path = str(r.get("path", ""))
            if kind == "povm_code":
                checks = {c.get("name"): bool(c.get("ok")) for c in r.get("checks", [])}
                required = ["data.sha256", "rho.psd", "effects.shape_m_49_r_r",
                            "orthogonality.confusable_pairs_zero",
                            "completeness.equal_sum_to_rho"]
                missing = [k for k in required if k not in checks or not checks[k]]
                ind = independent_povm_check(path)
                gates["povm_v1_1_accepted"].append({
                    "pod": pod, "path": path, "id": r.get("id"),
                    "verifier_accepted": True,
                    "required_data_checks_missing": missing,
                    "independent": ind,
                    "counts_as_verified_m11_code": bool(not missing and ind.get("ok")),
                })
            elif kind == "npa_degree4":
                gates["npa_v1_1_accepted"].append({
                    "pod": pod, "path": path, "id": r.get("id"),
                    "verifier_accepted": True,
                    "independent": independent_npa_receipt(path),
                    "note": "npa_degree4 is float/numerical evidence; exact exclusion needs rational Farkas certificate",
                })
    audit["independent_gates"] = gates

    # ---- aggregate verified survivors + baseline beats -------------------
    agg = {
        "lower_witnesses_accepted_non_fixture": [],
        "baseline_beats": [],
        "npa_accepted": [],
        "povm_accepted": [],
        "lean_accepted": [],
        "rational_accepted": [],
        "failed_non_fixture": [],
    }
    for pod, entry in audit["pods"].items():
        lq = (entry.get("verify_lower_quantum") or {}).get("parsed") or {}
        for x in lq.get("accepted_non_fixture", []):
            if x.get("kind") in ("discrete_z7", "continuous_torus"):
                x = dict(x)
                x["pod"] = pod
                agg["lower_witnesses_accepted_non_fixture"].append(x)
                bc = x.get("bound_certificate") or {}
                if bc.get("beats_certified_baseline"):
                    agg["baseline_beats"].append(x)
        for x in lq.get("failed_non_fixture", []):
            x = dict(x)
            x["pod"] = pod
            agg["failed_non_fixture"].append(x)
        rf = (entry.get("verify_rational_farkas") or {}).get("parsed") or {}
        for x in rf.get("accepted_entries", []):
            x = dict(x)
            x["pod"] = pod
            agg["rational_accepted"].append(x)
    # classify manifests from the raw reports in pout files
    for pod in audit["pods"]:
        rep_path = pod6_out / pod / "verify_lower_quantum.json"
        if not rep_path.is_file():
            continue
        try:
            rep = load_json(rep_path)
        except Exception:
            continue
        for r in rep.get("results", []):
            if not r.get("accepted"):
                continue
            p = str(r.get("path", ""))
            if is_fixture_path(p):
                continue
            mk = r.get("manifest_kind") or r.get("kind")
            item = {"pod": pod, "path": p, "id": r.get("id"),
                    "manifest_kind": r.get("manifest_kind"),
                    "kind": r.get("kind")}
            if r.get("manifest_kind") == "npa_degree4" or r.get("kind") == "npa_degree4":
                agg["npa_accepted"].append(item)
            elif r.get("manifest_kind") == "povm_code" or r.get("kind") == "povm_code":
                agg["povm_accepted"].append(item)
            elif r.get("manifest_kind") == "lean_module" or r.get("kind") == "lean_module":
                agg["lean_accepted"].append(item)
            elif r.get("kind") in ("discrete_z7", "continuous_torus"):
                pass
            else:
                agg.setdefault("other_accepted", []).append(item)
    # de-duplicate lower witnesses by sha256 (or path+id)
    seen = set()
    dedup = []
    for x in agg["lower_witnesses_accepted_non_fixture"]:
        key = x.get("sha256") or x.get("path")
        if key in seen:
            continue
        seen.add(key)
        dedup.append(x)
    agg["lower_witnesses_accepted_non_fixture"] = dedup
    seen_b = set()
    beats = []
    for x in agg["baseline_beats"]:
        key = x.get("sha256") or x.get("path")
        if key in seen_b:
            continue
        seen_b.add(key)
        beats.append(x)
    agg["baseline_beats"] = beats
    agg["counts"] = {
        "lower_witnesses_unique_accepted_non_fixture": len(dedup),
        "baseline_beats_unique": len(beats),
        "npa_accepted": len(agg["npa_accepted"]),
        "povm_accepted": len(agg["povm_accepted"]),
        "lean_accepted": len(agg["lean_accepted"]),
        "rational_accepted": len(agg["rational_accepted"]),
        "failed_non_fixture_results": len(agg["failed_non_fixture"]),
    }
    audit["aggregate"] = agg

    out = pod6_out / f"audit_round{args.round}.json"
    out.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"audit_out": str(out), "pods": sorted(audit["pods"].keys()),
                      "counts": agg["counts"], "selftests": selftests},
                     indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
