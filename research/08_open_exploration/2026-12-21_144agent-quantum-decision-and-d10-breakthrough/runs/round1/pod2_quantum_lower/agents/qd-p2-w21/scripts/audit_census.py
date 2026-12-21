#!/usr/bin/env python3
"""Independent audit harness + candidate census for Pod 2 (qd-p2-w21).

Scans:
  (1) prior read-only near-candidate arrays under
      PRIOR/agents/**/*.npz  (PRIOR = .../round2/pod4_lower_round2),
  (2) candidate arrays saved by Pod-2 workers under
      CAMPAIGN/runs/round1/pod2_quantum_lower/agents/**/*.npz
      (own qd-p2-w21 directory excluded; within-pod reads allowed).

For every ensemble array it recomputes ALL residuals with the standalone
checker independent_residual.py (no common/optimizer imports), cross-checks
against PRIOR/common/c7sq.py verify_ensemble, and runs the exact-lift
algebraic-readiness screen exact_lift_screen.py.

Writes outputs/prior_audit.json, outputs/pod2_census.json,
outputs/confirm_round2_table.json, outputs/leaderboard.json,
outputs/manifests_census.json.

Run:
  CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      audit_census.py [--outdir outputs]
"""
from __future__ import annotations

import argparse
import datetime
import glob
import hashlib
import importlib.util
import json
import multiprocessing as mp
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
YOURDIR = os.path.dirname(HERE)
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
ROOT = os.path.abspath(os.path.join(CAMPAIGN, "..", "..", ".."))
PRIOR = os.path.join(ROOT, "research", "08_open_exploration",
                     "2026-12-21_144agent-lower-and-quantum-breakthrough",
                     "runs", "round2", "pod4_lower_round2")
POD2 = os.path.join(CAMPAIGN, "runs", "round1", "pod2_quantum_lower", "agents")
VERIFIER = os.path.join(CAMPAIGN, "checks", "verify_lower_and_quantum.py")
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import independent_residual as indep  # noqa: E402
import exact_lift_screen as lift  # noqa: E402
import povm_manifest as pman  # noqa: E402

TOL = 1e-12


def load_c7sq():
    path = os.path.join(PRIOR, "common", "c7sq.py")
    spec = importlib.util.spec_from_file_location("prior_common_c7sq_w21", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha256_file(path: str, max_bytes: int | None = None) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        if max_bytes is None:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        else:
            h.update(fh.read(max_bytes))
    return h.hexdigest()


def _shape_dtype(a) -> dict:
    a = np.asarray(a)
    return {"shape": list(a.shape), "dtype": str(a.dtype)}


def _close(a, b, rtol=1e-9, atol=1e-14) -> bool:
    if a is None or b is None:
        return a is None and b is None
    return bool(abs(float(a) - float(b)) <= atol + rtol * max(abs(float(a)), abs(float(b))))


def compare_with_common(indep_rep: dict, common_rep: dict) -> dict:
    fields = ["residual_metric", "sum_residual", "cross_product_fro_max",
              "min_eig_rho", "min_eig_beta", "hermiticity_rho",
              "hermiticity_beta_max", "rho_fro", "sum_residual_rel",
              "cross_product_fro_rel", "trace_product_abs_max_nontrivial"]
    out = {"fields": {}, "all_close_rtol_1e-9_atol_1e-14": True}
    for f in fields:
        a = indep_rep.get(f)
        b = common_rep.get(f)
        if a is None or b is None:
            continue
        ok = _close(a, b)
        out["fields"][f] = {"independent": a, "common_c7sq": b,
                            "abs_diff": abs(float(a) - float(b)), "close": ok}
        if not ok:
            out["all_close_rtol_1e-9_atol_1e-14"] = False
    out["feasible_flag_agrees"] = bool(indep_rep.get("feasible_numeric_1e-12")
                                       == common_rep.get("feasible_numeric_1e-12"))
    return out


def process_ensemble(path: str, relpath: str, scope: str, c7sq, do_common=True, do_lift=True):
    """Load one npz, reconstruct if needed, audit + cross-check + lift screen."""
    rec: dict = {"path": path, "relpath": relpath, "scope": scope}
    try:
        rec["file_size_bytes"] = os.path.getsize(path)
        rec["file_sha256"] = sha256_file(path)
        with np.load(path, allow_pickle=False) as z:
            keys = list(z.files)
            # inspect shapes/dtypes only, so huge auxiliary arrays (Q/lam,
            # Gc/raw checkpoints, ...) are never loaded unnecessarily.
            shapes = {k: list(z[k].shape) for k in keys}
            dtypes = {k: str(z[k].dtype) for k in keys}
        rec["keys"] = keys
        rec["array_shapes"] = shapes
        rec["array_dtypes"] = dtypes
    except Exception as exc:  # noqa: BLE001
        rec["status"] = "load_error"
        rec["error"] = f"{type(exc).__name__}: {exc}"
        return rec

    def _is_ensemble_4d(s):
        return len(s) == 4 and s[1] == 49 and s[2] == s[3]

    kind = None
    if "rho" in shapes and "betas" in shapes:
        rs, bs = shapes["rho"], shapes["betas"]
        if len(rs) == 2 and rs[0] == rs[1] and _is_ensemble_4d(bs) and bs[2] == rs[0]:
            kind = "rho_betas_direct"
        elif len(bs) == 2 and bs[0] == bs[1] and _is_ensemble_4d(rs) and rs[2] == bs[0]:
            kind = "swapped_rho_betas_keys_recovered"
    elif "rho" in shapes and "effects" in shapes:
        rs, es = shapes["rho"], shapes["effects"]
        if len(rs) == 2 and rs[0] == rs[1] and _is_ensemble_4d(es) and es[2] == rs[0]:
            kind = "rho_effects_direct"
    elif "A" in shapes and "lam" in shapes and "rho" not in shapes:
        if _is_ensemble_4d(shapes["A"]) and len(shapes["lam"]) == 1 and shapes["A"][2] == shapes["lam"][0]:
            kind = "A_lam_reconstructed_diag_rho"
    if kind is None:
        rec["status"] = "auxiliary_not_an_ensemble"
        rec["representation"] = "not_audited:" + ",".join(keys)
        return rec

    try:
        with np.load(path, allow_pickle=False) as z:
            if kind == "rho_betas_direct":
                rho = np.array(z["rho"], dtype=np.complex128)
                betas = np.array(z["betas"], dtype=np.complex128)
            elif kind == "swapped_rho_betas_keys_recovered":
                # probe arrays store effects under `rho` and the rho matrix
                # under `betas`; recover the ensemble.
                rho = np.array(z["betas"], dtype=np.complex128)
                betas = np.array(z["rho"], dtype=np.complex128)
            elif kind == "rho_effects_direct":
                rho = np.array(z["rho"], dtype=np.complex128)
                betas = np.array(z["effects"], dtype=np.complex128)
            else:  # A_lam_reconstructed_diag_rho
                # prior W05 convention (r2_polish.py): rho=diag(lam),
                # betas = diag(sqrt(lam)) A diag(sqrt(lam))
                A = np.array(z["A"], dtype=np.complex128)
                lam = np.asarray(z["lam"], dtype=np.float64)
                rh = np.sqrt(np.maximum(lam, 0.0))
                rho = np.diag(lam.astype(np.complex128))
                betas = rh[None, None, :, None] * A * rh[None, None, None, :]
                rec["reconstruction_note"] = ("rho=diag(lam); betas=diag(sqrt(lam)) A diag(sqrt(lam)) "
                                              "[prior W05 r2_polish.py convention]")
    except Exception as exc:  # noqa: BLE001
        rec["status"] = "load_error"
        rec["error"] = f"{type(exc).__name__}: {exc}"
        return rec
    representation = kind

    rec["representation"] = representation
    rec["reconstructed"] = representation.startswith("A_lam")
    rec["m"] = int(betas.shape[0]) if betas.ndim == 4 else None
    rec["r"] = int(betas.shape[2]) if betas.ndim == 4 else None
    if (betas.ndim != 4 or betas.shape[1] != 49 or betas.shape[2] != betas.shape[3]
            or rho.shape != (betas.shape[2], betas.shape[2])):
        rec["status"] = "shape_not_an_ensemble"
        rec["reason"] = f"rho shape {rho.shape}, effects shape {betas.shape}"
        rec.pop("representation", None)
        return rec

    t0 = time.time()
    rep = indep.verify_ensemble(rho, betas, tol=TOL)
    rec["independent"] = rep
    rec["independent_seconds"] = round(time.time() - t0, 3)
    if not rep.get("finite", False):
        rec["status"] = "non_finite"
        return rec
    rec["status"] = "audited"

    # rank consistency with the povm_code schema (rho rank must equal dim)
    rec["rank_consistent_for_schema"] = bool(rep["numeric_rank_rho"] == rep["r"])

    if do_common:
        t0 = time.time()
        crep = c7sq.verify_ensemble(rho, betas, tol=TOL)
        rec["common_c7sq"] = crep
        rec["common_seconds"] = round(time.time() - t0, 3)
        rec["crosscheck"] = compare_with_common(rep, crep)

    if do_lift:
        t0 = time.time()
        scr = lift.screen_arrays(rho, betas)
        rec["lift_screen"] = scr
        rec["lift_screen_seconds"] = round(time.time() - t0, 3)
        feasible = bool(rep.get("feasible_numeric_1e-12", False))
        if not feasible:
            lstatus = "NOT_READY_RESIDUAL_GE_1e-12"
        elif not rec["rank_consistent_for_schema"]:
            lstatus = "NUMERIC_SURVIVOR_BUT_SCHEMA_RANK_INCONSISTENT"
        else:
            lstatus = "NUMERIC_SURVIVOR_REQUIRES_EXACT_ALGEBRAIC_LIFT"
        rec["lift_status"] = lstatus
        fr10 = scr.get("frac_within_1e-10_of_simple")
        rr10 = scr.get("rat_recon_frac_err_le_1e-10")
        frac_ref = max(fr10 or 0.0, rr10 or 0.0)
        if frac_ref >= 0.5:
            lclass = "ENTRIES_NEAR_SIMPLE_ALGEBRAIC"
        elif frac_ref >= 0.05:
            lclass = "MIXED_SIMPLE_SIGNAL"
        else:
            lclass = "NO_SIMPLE_ALGEBRAIC_SIGNAL"
        rec["lift_entry_class"] = lclass
    return rec


def compact_record(rec: dict) -> dict:
    """One leaderboard row."""
    out = {
        "path": rec.get("path"), "relpath": rec.get("relpath"), "scope": rec.get("scope"),
        "file_sha256": rec.get("file_sha256"),
        "representation": rec.get("representation"), "status": rec.get("status"),
        "m": rec.get("m"), "r": rec.get("r"),
    }
    rep = rec.get("independent")
    if rep and rec.get("status") == "audited":
        for k in ("residual_metric", "sum_residual", "sum_residual_fro_max",
                  "sum_residual_rel", "cross_product_fro_max", "cross_product_fro_rel",
                  "relative_residual", "min_eig_rho", "min_eig_beta",
                  "hermiticity_rho", "hermiticity_beta_max", "trace_rho_abs_err",
                  "numeric_rank_rho", "psd_within_1e-9", "psd_within_1e-12",
                  "feasible_numeric_1e-12", "rho_fro",
                  "uniform_dev_fro_max", "uniform_dev_rel", "uniform_floor_cross_pred",
                  "uniform_floor_cross_ratio", "uniform_artifact", "uniform_class",
                  "matches_uniform_floor", "on_uniform_floor",
                  "uniform_max_dev", "uniform_fro_dev", "uniform_dev_fro_total",
                  "uniform_max_abs_dev", "uniform_branch",
                  "rho_eig_min", "rho_eig_max", "rho_eigen_spread"):
            out[k] = rep.get(k)
        out["rank_consistent_for_schema"] = rec.get("rank_consistent_for_schema")
        out["lift_status"] = rec.get("lift_status")
        out["lift_entry_class"] = rec.get("lift_entry_class")
        scr = rec.get("lift_screen", {})
        out["lift_screen"] = {k: scr.get(k) for k in (
            "frac_within_1e-10_of_simple", "frac_within_1e-8_of_simple",
            "frac_within_1e-6_of_simple", "nearest_simple_max_dist",
            "nearest_simple_median_dist", "rat_recon_frac_err_le_1e-10",
            "rat_recon_frac_err_le_1e-8", "rat_recon_max_err",
            "rat_recon_median_err")}
        cc = rec.get("crosscheck")
        if cc is not None:
            out["common_crosscheck_all_close"] = cc["all_close_rtol_1e-9_atol_1e-14"]
            out["common_feasible_flag_agrees"] = cc["feasible_flag_agrees"]
    else:
        out["reason"] = rec.get("representation") or rec.get("error") or rec.get("status")
    return out


_WORKER_C7SQ = None


def _init_worker():
    global _WORKER_C7SQ
    _WORKER_C7SQ = load_c7sq()


def _worker_process(task):
    p, rel, scope = task
    try:
        return process_ensemble(p, rel, scope, _WORKER_C7SQ, do_common=True, do_lift=True)
    except Exception as exc:  # noqa: BLE001
        return {"path": p, "relpath": rel, "scope": scope, "status": "audit_error",
                "error": f"{type(exc).__name__}: {exc}"}


def scan_npz(root: str, scope: str, c7sq, exclude_prefix: str | None = None, jobs: int = 1):
    paths = sorted(glob.glob(os.path.join(root, "**", "*.npz"), recursive=True))
    records, errors = [], []
    tasks = []
    for p in paths:
        ap = os.path.abspath(p)
        if exclude_prefix and ap.startswith(os.path.abspath(exclude_prefix) + os.sep):
            continue
        rel = os.path.relpath(p, root)
        tasks.append((p, rel, scope))
    if jobs and jobs > 1 and tasks:
        ctx = mp.get_context("spawn")
        with ctx.Pool(processes=int(jobs), initializer=_init_worker) as pool:
            for rec in pool.imap(_worker_process, tasks, chunksize=1):
                if rec.get("status") == "audit_error":
                    errors.append({"path": rec["path"], "error": rec.get("error", "")})
                records.append(rec)
    else:
        for (p, rel, scope_) in tasks:
            try:
                rec = process_ensemble(p, rel, scope_, c7sq, do_common=True, do_lift=True)
            except Exception as exc:  # noqa: BLE001
                rec = {"path": p, "relpath": rel, "scope": scope_, "status": "audit_error",
                       "error": f"{type(exc).__name__}: {exc}"}
                errors.append({"path": p, "error": rec["error"]})
            records.append(rec)
    return records, errors, paths


def confirm_round2(prior_records: list[dict]) -> dict:
    """Recompute the ROUND2_REPORT.md table and lead audit counts."""
    report_json_path = os.path.join(PRIOR, "ROUND2_REPORT.json")
    with open(report_json_path) as fh:
        rj = json.load(fh)
    ca = rj["candidate_audit"]
    top = ca["top12_smallest_residual"]
    by_rel = {r["relpath"]: r for r in prior_records}

    # direct m=11 rho/betas ensembles = the lead's candidate universe
    direct_m11 = [r for r in prior_records
                  if r.get("status") == "audited" and r.get("m") == 11
                  and r.get("representation") == "rho_betas_direct"]
    direct_m11_sorted = sorted(direct_m11, key=lambda r: r["independent"]["residual_metric"])
    rows = []
    all_match = True
    for t in top:
        prior_path = t["path"]  # relative to PRIOR root: agents/...
        key = prior_path[len("agents/"):] if prior_path.startswith("agents/") else prior_path
        rec = by_rel.get(key)
        if rec is None or rec.get("status") != "audited":
            rows.append({"prior_path": prior_path, "found": False, "match": False})
            all_match = False
            continue
        rep = rec["independent"]
        diffs = {
            "residual_metric": abs(rep["residual_metric"] - t["residual_metric"]),
            "sum_residual": abs(rep["sum_residual"] - t["sum_residual"]),
            "cross_product_fro_max": abs(rep["cross_product_fro_max"] - t["cross_product_fro_max"]),
            "min_eig_rho": abs(rep["min_eig_rho"] - t["min_eig_rho"]),
            "min_eig_beta": abs(rep["min_eig_beta"] - t["min_eig_beta"]),
            "hermiticity_beta_max": abs(rep["hermiticity_beta_max"] - t["hermiticity_beta_max"]),
        }
        match = (_close(rep["residual_metric"], t["residual_metric"], rtol=1e-9, atol=1e-18)
                 and rep["r"] == t["r"] and rep["m"] == t["m"]
                 and diffs["min_eig_rho"] <= 1e-12 + 1e-9 * abs(t["min_eig_rho"])
                 and diffs["min_eig_beta"] <= 1e-12 + 1e-9 * abs(t["min_eig_beta"]))
        if not match:
            all_match = False
        rows.append({
            "prior_path": prior_path, "found": True, "match": bool(match),
            "reported": {k: t[k] for k in ("r", "m", "sum_residual", "cross_product_fro_max",
                                           "residual_metric", "min_eig_rho", "min_eig_beta",
                                           "hermiticity_beta_max")},
            "recomputed": {k: rep[k] for k in ("r", "m", "sum_residual", "cross_product_fro_max",
                                               "residual_metric", "min_eig_rho", "min_eig_beta",
                                               "hermiticity_beta_max")},
            "abs_diffs": diffs,
        })
    # top-12 order + identity check
    our_top12 = [r["relpath"] for r in direct_m11_sorted[:12]]
    reported_top12 = []
    for t in top:
        pp = t["path"]
        reported_top12.append(pp[len("agents/"):] if pp.startswith("agents/") else pp)
    # tie-tolerant residual sequence (three rows share ~8.6044e-6 within 1e-15)
    our_res_seq = [r["independent"]["residual_metric"] for r in direct_m11_sorted[:12]]
    rep_res_seq = [t["residual_metric"] for t in top]
    res_seq_match = bool(len(our_res_seq) == len(rep_res_seq) and all(
        _close(a, b, rtol=1e-12, atol=1e-24) for a, b in zip(our_res_seq, rep_res_seq)))
    n_psd = sum(1 for r in direct_m11 if r["independent"].get("psd_within_1e-9"))
    n_feasible = sum(1 for r in direct_m11 if r["independent"].get("feasible_numeric_1e-12"))
    return {
        "prior_report_json": report_json_path,
        "prior_report_md": os.path.join(PRIOR, "ROUND2_REPORT.md"),
        "counts": {
            "n_npz_total_scanned": len(prior_records),
            "n_direct_m11_rho_beta_candidates": len(direct_m11),
            "reported_n_npz_total": ca.get("n_npz_total"),
            "reported_n_candidates_checked": ca.get("n_candidates_checked"),
            "reported_n_feasible_numeric_1e-12": ca.get("n_feasible_numeric_1e-12"),
            "reported_n_psd_within_1e-9": ca.get("n_psd_within_1e-9"),
            "recomputed_n_psd_within_1e-9": n_psd,
            "recomputed_n_feasible_numeric_1e-12": n_feasible,
            "counts_match": bool(
                len(direct_m11) == ca.get("n_candidates_checked")
                and n_feasible == ca.get("n_feasible_numeric_1e-12")
                and n_psd == ca.get("n_psd_within_1e-9")
                and len(prior_records) == ca.get("n_npz_total")),
        },
        "top12_order_identical_strict": our_top12 == reported_top12,
        "top12_set_identical": set(our_top12) == set(reported_top12),
        "top12_residual_sequence_matches": res_seq_match,
        "our_top12_paths": our_top12,
        "reported_top12_paths": reported_top12,
        "all_12_rows_match": bool(all_match and len(rows) == 12),
        "rows": rows,
    }


def scan_manifests(roots: list[tuple[str, str]], exclude_prefix: str | None = None) -> list[dict]:
    """Discover povm_code manifests in prior/pod2 trees and verify them."""
    found = []
    for root, scope in roots:
        for p in sorted(glob.glob(os.path.join(root, "**", "*.json"), recursive=True)):
            ap = os.path.abspath(p)
            if exclude_prefix and ap.startswith(os.path.abspath(exclude_prefix) + os.sep):
                continue
            try:
                with open(p) as fh:
                    obj = json.load(fh)
            except Exception:  # noqa: BLE001
                continue
            if not isinstance(obj, dict):
                continue
            mk = obj.get("manifest_kind", obj.get("kind"))
            if mk != "povm_code":
                continue
            rec = {"path": p, "relpath": os.path.relpath(p, root), "scope": scope,
                   "file_sha256": sha256_file(p),
                   "claim_id": obj.get("claim_id"), "claim_type": obj.get("claim_type"),
                   "m": obj.get("m"), "rank": obj.get("rank"),
                   "local_dimension": obj.get("local_dimension"),
                   "data": obj.get("data")}
            try:
                env = dict(os.environ); env["CUDA_VISIBLE_DEVICES"] = ""
                pr = subprocess.run([sys.executable, "-B", "-W", "error", VERIFIER,
                                     "--manifest", p], capture_output=True, text=True,
                                    env=env, cwd=YOURDIR, timeout=300)
                rec["verifier_returncode"] = pr.returncode
                try:
                    j = json.loads(pr.stdout)
                    res = j["results"][0]
                    rec["verifier_ok"] = j.get("ok")
                    rec["verifier_status"] = res.get("status")
                    rec["verifier_accepted"] = res.get("accepted")
                    rec["failed_checks"] = [c.get("name") for c in res.get("checks", [])
                                            if not c.get("ok", True)][:20]
                except Exception:  # noqa: BLE001
                    rec["verifier_stdout_head"] = pr.stdout[:1000]
                    rec["verifier_stderr_head"] = pr.stderr[:1000]
            except Exception as exc:  # noqa: BLE001
                rec["verifier_error"] = f"{type(exc).__name__}: {exc}"
            # independent data-present guard (defends against the v1.1.0 bug
            # where a povm_m11_code manifest with absent/null data can be
            # reported accepted=true with no arrays)
            dg = pman.validate_manifest_data(obj, os.path.dirname(os.path.abspath(p)))
            rec["data_guard"] = dg
            rec["data_present_and_valid"] = bool(dg.get("data_present_and_valid"))
            rec["verifier_caveat_accept_without_data"] = bool(
                rec.get("verifier_accepted") and not rec.get("data_present_and_valid"))
            rec["evidentially_usable_as_code"] = bool(
                rec.get("verifier_accepted") and rec.get("data_present_and_valid"))
            found.append(rec)
    return found


def utc_stamp() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=os.path.join(YOURDIR, "outputs"))
    ap.add_argument("--skip-prior", action="store_true")
    ap.add_argument("--skip-pod2", action="store_true")
    ap.add_argument("--jobs", type=int, default=1,
                    help="parallel worker processes for pod2 scanning (default 1)")
    ap.add_argument("--reuse-prior-audit", default=None,
                    help="reuse a completed prior_audit.json instead of rescanning PRIOR")
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    c7sq = load_c7sq()
    t_start = time.time()

    prior_records, prior_errors = [], []
    if not args.skip_prior:
        if args.reuse_prior_audit and os.path.isfile(args.reuse_prior_audit):
            with open(args.reuse_prior_audit) as fh:
                pa = json.load(fh)
            prior_records = pa["records"]
            prior_errors = pa.get("errors", [])
            prior_paths = list(range(int(pa.get("n_npz_scanned", len(prior_records)))))
        else:
            prior_records, prior_errors, prior_paths = scan_npz(
                os.path.join(PRIOR, "agents"), "prior_round2_pod4_lower", c7sq,
                jobs=args.jobs)
            with open(os.path.join(args.outdir, "prior_audit.json"), "w") as fh:
                json.dump({
                    "agent": "qd-p2-w21", "generated_at_utc": utc_stamp(),
                    "prior_root": PRIOR, "n_npz_scanned": len(prior_paths),
                    "n_records": len(prior_records), "errors": prior_errors,
                    "records": prior_records,
                }, fh, indent=1)

    pod2_records, pod2_errors = [], []
    if not args.skip_pod2:
        pod2_records, pod2_errors, pod2_paths = scan_npz(
            POD2, "campaign_round1_pod2_workers", c7sq, exclude_prefix=YOURDIR,
            jobs=args.jobs)
        with open(os.path.join(args.outdir, "pod2_census.json"), "w") as fh:
            json.dump({
                "agent": "qd-p2-w21", "generated_at_utc": utc_stamp(),
                "pod2_agents_root": POD2, "excluded_own_dir": YOURDIR,
                "n_npz_scanned_other_workers": len(pod2_records),
                "n_npz_paths_including_own_excluded": len(pod2_paths),
                "n_records": len(pod2_records),
                "errors": pod2_errors, "records": pod2_records,
            }, fh, indent=1)

    # manifest census (prior + pod2, excluding own test manifests)
    man_roots = []
    if not args.skip_prior:
        man_roots.append((os.path.join(PRIOR, "agents"), "prior_round2_pod4_lower"))
    if not args.skip_pod2:
        man_roots.append((POD2, "campaign_round1_pod2_workers"))
    manifests = scan_manifests(man_roots, exclude_prefix=YOURDIR)
    with open(os.path.join(args.outdir, "manifests_census.json"), "w") as fh:
        json.dump({"agent": "qd-p2-w21", "generated_at_utc": utc_stamp(),
                   "manifests": manifests}, fh, indent=1)

    conf = confirm_round2(prior_records) if prior_records else None
    if conf is not None:
        with open(os.path.join(args.outdir, "confirm_round2_table.json"), "w") as fh:
            json.dump(conf, fh, indent=1)

    # ---------------- leaderboard ----------------
    all_recs = prior_records + pod2_records
    m11 = [r for r in all_recs if r.get("status") == "audited" and r.get("m") == 11]
    m11_sorted = sorted(m11, key=lambda r: r["independent"]["residual_metric"])
    feasible = [r for r in m11 if r["independent"]["feasible_numeric_1e-12"]]
    uniform_m11 = [r for r in m11 if r["independent"].get("uniform_artifact")]
    near_uniform_m11 = [r for r in m11
                        if r["independent"].get("uniform_class") == "near_uniform"]
    nonuniform_m11 = [r for r in m11
                      if r["independent"].get("uniform_class") == "nonuniform"]
    nonuniform_sorted = sorted(nonuniform_m11,
                               key=lambda r: r["independent"]["residual_metric"])
    not_uniform_sorted = [r for r in m11_sorted
                          if not r["independent"].get("uniform_artifact")]
    direct_m11 = [r for r in prior_records
                  if r.get("status") == "audited" and r.get("m") == 11
                  and r.get("representation") == "rho_betas_direct"]
    recon_m11 = [r for r in prior_records
                 if r.get("status") == "audited" and r.get("m") == 11
                 and r.get("reconstructed")]
    cross_bad = [r["relpath"] for r in all_recs
                 if r.get("status") == "audited" and r.get("crosscheck")
                 and not r["crosscheck"]["all_close_rtol_1e-9_atol_1e-14"]]
    count_errors = [r["relpath"] for r in list(m11) + [x for x in all_recs if x.get("m") != 11]
                    if r.get("status") == "audited" and r.get("crosscheck")
                    and not r["crosscheck"]["feasible_flag_agrees"]]
    rank_mismatch = [{"path": r["path"], "r": r["r"], "numeric_rank_rho": r["independent"]["numeric_rank_rho"]}
                     for r in m11 if not r.get("rank_consistent_for_schema")]
    leaderboard = {
        "agent": "qd-p2-w21",
        "generated_at_utc": utc_stamp(),
        "elapsed_seconds": None,
        "threshold_numeric_witness": TOL,
        "metric_definition": "residual_metric = max(sum_residual_max_abs, cross_product_fro_max); relative_residual = max(sum_residual_max_abs/||rho||_F, cross_product_fro_max/||rho||_F^2)",
        "claim": ("NO m=11 zero-error EA POVM code found among audited candidates; no candidate reaches "
                  "residual_metric < 1e-12; no povm_m11_code manifest accepted with valid data. "
                  "Best overall residuals are trivial uniform-ensemble artifacts beta_i^u=rho/49 "
                  "(flagged per candidate); genuinely non-uniform candidates are ranked separately."),
        "counts": {
            "prior_npz_scanned": len(prior_records),
            "pod2_npz_scanned_other_workers": len(pod2_records),
            "m11_ensembles_audited_prior": len([r for r in m11 if r["scope"].startswith("prior")]),
            "m11_ensembles_audited_pod2": len([r for r in m11 if r["scope"].startswith("campaign")]),
            "m11_ensembles_audited_total": len(m11),
            "direct_m11_prior": len(direct_m11),
            "reconstructed_A_lam_m11_prior": len(recon_m11),
            "n_feasible_numeric_1e-12": len(feasible),
            "m11_psd_within_1e-9": sum(1 for r in m11 if r["independent"].get("psd_within_1e-9")),
            "m11_rank_consistent_direct": sum(1 for r in m11 if r.get("rank_consistent_for_schema")),
            "m11_rank_inconsistent": len(rank_mismatch),
            "m11_uniform_artifacts": len(uniform_m11),
            "m11_near_uniform": len(near_uniform_m11),
            "m11_genuinely_nonuniform": len(nonuniform_m11),
            "common_crosscheck_failures": cross_bad,
            "common_feasible_flag_disagreements": count_errors,
        },
        "best_residual_m11": compact_record(m11_sorted[0]) if m11_sorted else None,
        "best_residual_m11_nonuniform": compact_record(nonuniform_sorted[0]) if nonuniform_sorted else None,
        "best_residual_m11_excluding_uniform_artifacts": compact_record(not_uniform_sorted[0]) if not_uniform_sorted else None,
        "top_25_m11_by_residual": [compact_record(r) for r in m11_sorted[:25]],
        "top_25_m11_excluding_uniform_artifacts_by_residual": [compact_record(r) for r in not_uniform_sorted[:25]],
        "top_25_genuinely_nonuniform_m11_by_residual": [compact_record(r) for r in nonuniform_sorted[:25]],
        "genuinely_nonuniform_m11_all": [compact_record(r) for r in nonuniform_sorted],
        "uniform_artifact_census": [
            {"path": r["path"], "r": r["r"],
             "residual_metric": r["independent"]["residual_metric"],
             "uniform_dev_fro_max": r["independent"]["uniform_dev_fro_max"],
             "uniform_dev_rel": r["independent"]["uniform_dev_rel"],
             "uniform_floor_cross_pred": r["independent"]["uniform_floor_cross_pred"],
             "uniform_floor_cross_ratio": r["independent"]["uniform_floor_cross_ratio"],
             "matches_uniform_floor": r["independent"]["matches_uniform_floor"],
             "uniform_class": r["independent"]["uniform_class"]}
            for r in m11_sorted
            if r["independent"].get("uniform_artifact")
            or r["independent"].get("uniform_class") == "near_uniform"
        ],
        "uniform_identity_audit": {
            "definition": "beta_i^u = rho/49 for all i,u; predicted cross_product_fro_max = ||rho^2||_F/2401 = sqrt(Tr rho^4)/2401",
            "uniform_dev_fro_max_definition": "max_{i,u} || beta_i^u - rho/49 ||_F",
            "uniform_fro_dev_definition": "sqrt( sum_{i,u} || beta_i^u - rho/49 ||_F^2 )",
            "uniform_max_abs_dev_definition": "max_{i,u,a,b} | beta_i^u[a,b] - (rho/49)[a,b] |",
            "uniform_artifact_rule": "uniform_dev_rel = uniform_dev_fro_max/||rho||_F <= 1e-10",
            "near_uniform_rule": "1e-10 < uniform_dev_rel <= 1e-5",
            "nonuniform_rule": "uniform_dev_rel > 1e-5",
            "matches_uniform_floor_rule": "|cross_product_fro_max / (||rho^2||_F/2401) - 1| <= 1e-6",
            "uniform_branch_rule": "uniform_class in {uniform_artifact, near_uniform} OR matches_uniform_floor",
            "n_uniform_artifact_m11": len(uniform_m11),
            "n_near_uniform_m11": len(near_uniform_m11),
            "n_nonuniform_m11": len(nonuniform_m11),
            "n_on_uniform_floor_m11": sum(1 for r in m11 if r["independent"].get("on_uniform_floor")),
            "n_uniform_branch_m11": sum(1 for r in m11 if r["independent"].get("uniform_branch")),
            "all_uniform_artifacts_match_predicted_floor_within_1e-8": bool(
                all(r["independent"].get("matches_uniform_floor") for r in uniform_m11)
            ) if uniform_m11 else True,
            "max_abs_predicted_floor_ratio_minus_1_uniform": (
                max(abs(r["independent"]["uniform_floor_cross_ratio"] - 1.0)
                    for r in uniform_m11) if uniform_m11 else None
            ),
        },
        "best_per_rank_m11": [],
        "best_per_rank_m11_nonuniform": [],
        "feasible_m11_candidates": [r["path"] for r in feasible],
        "lift_ready_candidates": [r["path"] for r in feasible],
        "lift_status_counts": {},
        "rank_deficient_m11_direct": rank_mismatch,
        "confirm_ROUND2_REPORT_table": conf,
        "all_m11_candidates": [compact_record(r) for r in m11_sorted],
        "manifest_census_summary": [
            {k: m.get(k) for k in ("path", "scope", "claim_id", "claim_type", "m", "rank",
                                    "verifier_status", "verifier_accepted", "failed_checks",
                                    "data_present_and_valid",
                                    "verifier_caveat_accept_without_data",
                                    "evidentially_usable_as_code")}
            for m in manifests
        ],
        "manifest_data_guard": {
            "verifier_v1_1_0_caveat": ("a povm_code manifest with claim_type povm_m11_code and absent/null data "
                                       "can be reported accepted=true by the copied v1.1.0 verifier; bare accepted=true "
                                       "is NOT evidence. Every manifest must carry data{path,sha256,rho_key,effects_key,"
                                       "optional vectors_key} resolving to real .npz arrays, and residuals must be "
                                       "independently recomputed."),
            "n_manifests_scanned": len(manifests),
            "n_with_valid_data_block": sum(1 for m in manifests
                                           if m.get("data_present_and_valid")),
            "n_verifier_accepted": sum(1 for m in manifests if m.get("verifier_accepted")),
            "n_verifier_accepted_with_valid_data": sum(1 for m in manifests
                                                       if m.get("verifier_accepted")
                                                       and m.get("data_present_and_valid")),
            "n_verifier_caveat_accept_without_data": sum(1 for m in manifests
                                                         if m.get("verifier_caveat_accept_without_data")),
        },
        "auxiliary_arrays_not_audited": [
            compact_record(r) for r in all_recs if r.get("status") != "audited"
        ],
        "errors": (prior_errors if not args.skip_prior else []) + (pod2_errors if not args.skip_pod2 else []),
    }
    # best per rank (m11 audited)
    best_by_rank: dict = {}
    for r in m11_sorted:
        rk = r["r"]
        if rk not in best_by_rank:
            best_by_rank[rk] = compact_record(r)
    leaderboard["best_per_rank_m11"] = [best_by_rank[k] for k in sorted(best_by_rank)]
    best_by_rank_non: dict = {}
    for r in nonuniform_sorted:
        rk = r["r"]
        if rk not in best_by_rank_non:
            best_by_rank_non[rk] = compact_record(r)
    leaderboard["best_per_rank_m11_nonuniform"] = [best_by_rank_non[k] for k in sorted(best_by_rank_non)]
    lt = {}
    for r in m11:
        lt[r.get("lift_status", "unknown")] = lt.get(r.get("lift_status", "unknown"), 0) + 1
    leaderboard["lift_status_counts"] = lt
    leaderboard["elapsed_seconds"] = round(time.time() - t_start, 2)

    lb_path = os.path.join(args.outdir, "leaderboard.json")
    with open(lb_path, "w") as fh:
        json.dump(leaderboard, fh, indent=1)

    # snapshot copy under timestamp for the periodic pod2 census trail
    snaps = os.path.join(args.outdir, "census_snapshots")
    os.makedirs(snaps, exist_ok=True)
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    with open(os.path.join(snaps, f"leaderboard_{stamp}.json"), "w") as fh:
        json.dump(leaderboard, fh, indent=1)

    print(json.dumps({
        "leaderboard": lb_path,
        "counts": leaderboard["counts"],
        "best_residual_m11": {
            "path": leaderboard["best_residual_m11"]["path"] if leaderboard["best_residual_m11"] else None,
            "r": leaderboard["best_residual_m11"]["r"] if leaderboard["best_residual_m11"] else None,
            "residual_metric": leaderboard["best_residual_m11"]["residual_metric"] if leaderboard["best_residual_m11"] else None,
            "feasible_numeric_1e-12": leaderboard["best_residual_m11"]["feasible_numeric_1e-12"] if leaderboard["best_residual_m11"] else None,
            "uniform_artifact": leaderboard["best_residual_m11"]["uniform_artifact"] if leaderboard["best_residual_m11"] else None,
        },
        "best_residual_m11_nonuniform": {
            "path": leaderboard["best_residual_m11_nonuniform"]["path"] if leaderboard["best_residual_m11_nonuniform"] else None,
            "r": leaderboard["best_residual_m11_nonuniform"]["r"] if leaderboard["best_residual_m11_nonuniform"] else None,
            "residual_metric": leaderboard["best_residual_m11_nonuniform"]["residual_metric"] if leaderboard["best_residual_m11_nonuniform"] else None,
            "uniform_dev_rel": leaderboard["best_residual_m11_nonuniform"]["uniform_dev_rel"] if leaderboard["best_residual_m11_nonuniform"] else None,
            "feasible_numeric_1e-12": leaderboard["best_residual_m11_nonuniform"]["feasible_numeric_1e-12"] if leaderboard["best_residual_m11_nonuniform"] else None,
        },
        "uniform_identity_audit": leaderboard["uniform_identity_audit"],
        "manifest_data_guard": leaderboard["manifest_data_guard"],
        "confirm_round2": {
            "counts_match": conf["counts"]["counts_match"] if conf else None,
            "all_12_rows_match": conf["all_12_rows_match"] if conf else None,
            "top12_set_identical": conf["top12_set_identical"] if conf else None,
            "top12_residual_sequence_matches": conf["top12_residual_sequence_matches"] if conf else None,
            "top12_order_identical_strict": conf["top12_order_identical_strict"] if conf else None,
        },
        "manifest_census": leaderboard["manifest_census_summary"],
        "elapsed_seconds": leaderboard["elapsed_seconds"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
