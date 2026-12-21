#!/usr/bin/env python3
"""Round-2 Pod-2 independent census / cross-check seat (qd-p2-w21).

Scans runs/round2/pod2_vq_model_cert/agents (excluding own dir) and:
  * inventories submissions, JSON claims, NPZ arrays;
  * independently recomputes m=11 candidate residuals (standalone checker);
  * recomputes K_V/K_0 spectra and corrected-model slack/equality violations
    on worker-supplied SCS points and the lead corrected SCS point;
  * cross-checks w07/w19 reported numbers against recomputation;
  * flags any loose accepted=true / certified claims and verifies manifests.

Writes outputs/census.json, outputs/leaderboard.json, outputs/discrepancies.json.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import re
import sys
import time

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
Y2 = os.path.dirname(HERE)
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
ROOT = os.path.abspath(os.path.join(CAMPAIGN, "..", "..", ".."))
A2 = os.path.join(CAMPAIGN, "runs", "round2", "pod2_vq_model_cert", "agents")
OWN = Y2
R2P1 = os.path.join(CAMPAIGN, "runs", "round2", "pod1_quantum_upper_vq")
MODEL = os.path.join(R2P1, "model")
R1P1 = os.path.join(CAMPAIGN, "runs", "round1", "pod1_quantum_upper", "agents", "qd-pod1")
PRIOR = os.path.join(ROOT, "research", "08_open_exploration",
                     "2026-12-21_144agent-lower-and-quantum-breakthrough",
                     "runs", "round2", "pod4_lower_round2")
OUT = os.path.join(Y2, "outputs")
os.makedirs(OUT, exist_ok=True)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import independent_residual as indep  # noqa: E402

TOL = 1e-12


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def svec_to_sym(v, d):
    v = np.asarray(v, dtype=np.float64)
    M = np.zeros((d, d), dtype=np.float64)
    r = 0
    inv = 1.0 / np.sqrt(2.0)
    for i in range(d):
        for j in range(i, d):
            val = v[r] * inv if i != j else v[r]
            M[i, j] = M[j, i] = val
            r += 1
    return M


def load_c7sq():
    path = os.path.join(PRIOR, "common", "c7sq.py")
    spec = importlib.util.spec_from_file_location("prior_common_c7sq_r2w21", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class ModelEval:
    def __init__(self):
        self.A = sp.load_npz(os.path.join(MODEL, "VQ_full_Apsd_rowmajor.npz"))
        self.Aeq749 = sp.load_npz(os.path.join(MODEL, "VQ_full_Aeq749.npz"))
        self.Aeq793 = sp.load_npz(os.path.join(MODEL, "VQ_full_Aeq793_all.npz"))
        self.Aineq = sp.load_npz(os.path.join(MODEL, "VQ_full_Aineq44.npz"))
        self.bpsd = np.load(os.path.join(MODEL, "VQ_full_bpsd.npy"), allow_pickle=False)
        self.bineq = np.load(os.path.join(MODEL, "VQ_full_bineq.npy"), allow_pickle=False)
        self.dims = [int(z) for z in np.load(os.path.join(MODEL, "VQ_psd_dims.npy"), allow_pickle=False)]
        with open(os.path.join(MODEL, "VQ_psd_labels.json")) as fh:
            self.labels = json.load(fh)["labels"]
        self.roff = [0]
        for d in self.dims:
            self.roff.append(self.roff[-1] + d * (d + 1) // 2)

    def evaluate(self, x):
        x = np.asarray(x, dtype=np.float64).ravel()
        out = {"x_len": int(x.size), "p": float(x[0]),
               "block_min_eigs": {}, "block_max_eigs": {}}
        mine = 1e300
        for k, lab in enumerate(self.labels):
            lo, hi = self.roff[k], self.roff[k + 1]
            d = self.dims[k]
            s = self.bpsd[lo:hi] - (self.A[lo:hi] @ x)
            M = svec_to_sym(s, d)
            ev = np.linalg.eigvalsh(M)
            out["block_min_eigs"][lab] = float(ev[0])
            out["block_max_eigs"][lab] = float(ev[-1])
            mine = min(mine, float(ev[0]))
        out["min_psd_eig"] = mine
        out["old_min_eig"] = min(out["block_min_eigs"][l] for l in self.labels[:22])
        out["clique_K_min_eig"] = min(out["block_min_eigs"][l] for l in self.labels[12:22])
        out["vq_min_eig"] = min(out["block_min_eigs"][l] for l in self.labels[22:])
        out["eq749_max_abs"] = float(np.max(np.abs(self.Aeq749 @ x))) if self.Aeq749.nnz else 0.0
        out["eq793_max_abs"] = float(np.max(np.abs(self.Aeq793 @ x))) if self.Aeq793.nnz else 0.0
        ax_ineq = self.Aineq @ x
        out["ineq_viol_max"] = float(np.max(np.maximum(ax_ineq - self.bineq, 0.0)))
        out["ineq_margin_min"] = float(np.min(self.bineq - ax_ineq))
        return out


def rel_close(a, b, rtol=1e-9, atol=1e-14):
    if a is None or b is None:
        return None
    return bool(abs(float(a) - float(b)) <= atol + rtol * max(abs(float(a)), abs(float(b))))


def inventory_and_submissions():
    inv = {"n_files": 0, "by_agent": {}, "submissions": []}
    for dirpath, dirnames, filenames in os.walk(A2):
        if os.path.abspath(dirpath).startswith(OWN + os.sep) or os.path.abspath(dirpath) == OWN:
            dirnames[:] = []
            continue
        for fn in filenames:
            p = os.path.join(dirpath, fn)
            rel = os.path.relpath(p, A2)
            ag = rel.split(os.sep)[0]
            d = inv["by_agent"].setdefault(ag, {"n_files": 0, "bytes": 0})
            d["n_files"] += 1; d["bytes"] += os.path.getsize(p)
            inv["n_files"] += 1
    for ag in sorted(os.listdir(A2)):
        if ag == os.path.basename(OWN):
            continue
        sp_ = os.path.join(A2, ag, "submission.json")
        if os.path.isfile(sp_):
            try:
                with open(sp_) as fh:
                    j = json.load(fh)
                inv["submissions"].append({
                    "agent": ag, "sha256": sha256_file(sp_),
                    "submission_agent": j.get("agent"), "pod": j.get("pod"),
                    "status": j.get("status"), "best_residual": j.get("best_residual"),
                    "claim": str(j.get("claim"))[:500]})
            except Exception as exc:  # noqa: BLE001
                inv["submissions"].append({"agent": ag, "error": str(exc)})
    return inv


def candidate_residual_audit(c7sq):
    res = {"m11_candidates": [], "other_controls": [], "auxiliary_npz": 0,
           "n_m11": 0, "n_feasible_1e-12": 0}
    for dirpath, dirnames, filenames in os.walk(A2):
        if os.path.abspath(dirpath).startswith(OWN + os.sep) or os.path.abspath(dirpath) == OWN:
            dirnames[:] = []
            continue
        for fn in sorted(filenames):
            if not fn.endswith(".npz"):
                continue
            p = os.path.join(dirpath, fn)
            rel = os.path.relpath(p, A2)
            try:
                with np.load(p, allow_pickle=False) as z:
                    keys = z.files
                    shapes = {k: list(z[k].shape) for k in keys}
            except Exception:  # noqa: BLE001
                continue
            rho = betas = None; kind = None
            if "rho" in shapes and "betas" in shapes and len(shapes["betas"]) == 4 and shapes["betas"][1] == 49:
                with np.load(p, allow_pickle=False) as z:
                    rho = np.array(z["rho"], dtype=np.complex128); betas = np.array(z["betas"], dtype=np.complex128)
                kind = "rho_betas"
            elif "H" in shapes and "A" in shapes and len(shapes["A"]) == 4 and shapes["A"][1] == 49:
                with np.load(p, allow_pickle=False) as z:
                    rho = np.array(z["H"], dtype=np.complex128); betas = np.array(z["A"], dtype=np.complex128)
                kind = "H_A"
            elif "rho" in shapes and "effects" in shapes and len(shapes["effects"]) == 4 and shapes["effects"][1] == 49:
                with np.load(p, allow_pickle=False) as z:
                    rho = np.array(z["rho"], dtype=np.complex128); betas = np.array(z["effects"], dtype=np.complex128)
                kind = "rho_effects"
            if rho is None:
                res["auxiliary_npz"] += 1
                continue
            rep = indep.verify_ensemble(rho, betas, tol=TOL)
            rec = {"path": rel, "file_sha256": sha256_file(p), "kind": kind,
                   "m": rep.get("m"), "r": rep.get("r"),
                   "residual_metric": rep.get("residual_metric"),
                   "cross_product_fro_max": rep.get("cross_product_fro_max"),
                   "sum_residual": rep.get("sum_residual"),
                   "min_eig_rho": rep.get("min_eig_rho"), "min_eig_beta": rep.get("min_eig_beta"),
                   "uniform_dev_rel": rep.get("uniform_dev_rel"),
                   "uniform_class": rep.get("uniform_class"),
                   "rho_eigen_spread": rep.get("rho_eigen_spread"),
                   "numeric_rank_rho": rep.get("numeric_rank_rho"),
                   "feasible_numeric_1e-12": rep.get("feasible_numeric_1e-12")}
            # common crosscheck (only if it is a fully valid 4-D ensemble shape)
            try:
                crep = c7sq.verify_ensemble(rho, betas, tol=TOL)
                rec["common_residual_metric"] = crep["residual_metric"]
                rec["common_delta_residual"] = abs(crep["residual_metric"] - rep["residual_metric"])
            except Exception as exc:  # noqa: BLE001
                rec["common_error"] = str(exc)
            if rep.get("m") == 11:
                res["m11_candidates"].append(rec); res["n_m11"] += 1
                if rep.get("feasible_numeric_1e-12"):
                    res["n_feasible_1e-12"] += 1
            else:
                res["other_controls"].append(rec)
    res["m11_candidates"].sort(key=lambda r: r["residual_metric"])
    res["best_m11"] = res["m11_candidates"][0] if res["m11_candidates"] else None
    return res


def resolve_candidate_path(relpath):
    cands = [os.path.join(A2, relpath),
             os.path.join(CAMPAIGN, "runs", "round1", "pod2_quantum_lower", "agents", relpath),
             os.path.join(CAMPAIGN, "runs", "round1", "pod2_quantum_lower", "agents", relpath.split("/", 1)[-1]),
             os.path.join(ROOT, relpath)]
    for c in cands:
        if os.path.isfile(c):
            return c
    return None


def w07_claim_crosscheck():
    out = {"claims": [], "n_claims": 0, "n_recomputed": 0, "n_match": 0, "mismatches": []}
    d7 = os.path.join(A2, "qd-p2-w07", "outputs")
    if not os.path.isdir(d7):
        return out
    for fn in sorted(os.listdir(d7)):
        if not (fn.startswith("candidate_") and fn.endswith(".json")):
            continue
        with open(os.path.join(d7, fn)) as fh:
            j = json.load(fh)
        out["n_claims"] += 1
        rec = {"json": fn, "name": j.get("name"), "claimed_path": j.get("path"),
               "residual_metric": j.get("residual_metric"),
               "cross_product_fro_max": j.get("cross_product_fro_max"),
               "sum_residual": j.get("sum_residual"),
               "min_eig_rho": j.get("min_eig_rho"), "min_eig_beta": j.get("min_eig_beta"),
               "uniform_dev": j.get("uniform_dev")}
        p = resolve_candidate_path(j.get("path", "")) if j.get("path") else None
        rec["resolved_path"] = p
        if p is not None:
            with np.load(p, allow_pickle=False) as z:
                rho = np.array(z["rho"], dtype=np.complex128)
                betas = np.array(z["betas"], dtype=np.complex128)
            rep = indep.verify_ensemble(rho, betas)
            out["n_recomputed"] += 1
            rec["recomputed"] = {k: rep.get(k) for k in (
                "residual_metric", "cross_product_fro_max", "sum_residual",
                "min_eig_rho", "min_eig_beta", "uniform_dev_fro_max",
                "r", "numeric_rank_rho")}
            checks = {
                "residual_metric": rel_close(rep["residual_metric"], j.get("residual_metric")),
                "cross_product_fro_max": rel_close(rep["cross_product_fro_max"], j.get("cross_product_fro_max")),
                "sum_residual": rel_close(rep["sum_residual"], j.get("sum_residual"), atol=1e-16),
                "min_eig_rho": rel_close(rep["min_eig_rho"], j.get("min_eig_rho"), atol=1e-12),
                "min_eig_beta": rel_close(rep["min_eig_beta"], j.get("min_eig_beta"), atol=1e-12),
                "uniform_dev": rel_close(rep["uniform_dev_fro_max"], j.get("uniform_dev"), atol=1e-15),
            }
            rec["checks"] = checks
            rec["file_sha256_matches_claim"] = bool(
                j.get("sha256_file") == sha256_file(p))
            rec["all_match"] = bool(all(v for v in checks.values() if v is not None)
                                    and rec["file_sha256_matches_claim"])
            if rec["all_match"]:
                out["n_match"] += 1
            else:
                out["mismatches"].append({"json": fn, "checks": checks,
                                          "sha_match": rec["file_sha256_matches_claim"]})
        out["claims"].append(rec)
    return out


def w19_residual_crosscheck(m11_audited):
    out = {"matches": [], "n_checked": 0, "n_match": 0, "mismatches": []}
    jp = os.path.join(A2, "qd-p2-w19", "outputs", "vq_eval_gns.json")
    if not os.path.isfile(jp):
        return out
    with open(jp) as fh:
        j = json.load(fh)
    gns = j.get("gns_extraction", {})
    by_base = {os.path.basename(c["path"]): c for c in m11_audited}
    for point, per_r in gns.items():
        if not isinstance(per_r, dict):
            continue
        for rtxt, recj in per_r.items():
            if not isinstance(recj, dict):
                continue
            base = f"gns_{point}_r{rtxt}.npz"
            cand = by_base.get(base)
            if cand is None:
                continue
            off = recj.get("official", {})
            checks = {
                "residual_metric": rel_close(cand["residual_metric"], off.get("residual_metric")),
                "cross_product_fro_max": rel_close(cand["cross_product_fro_max"], off.get("cross_product_fro_max")),
                "sum_residual": rel_close(cand["sum_residual"], off.get("sum_residual"), atol=1e-15),
                "min_eig_rho": rel_close(cand["min_eig_rho"], off.get("min_eig_rho"), atol=1e-10),
                "min_eig_beta": rel_close(cand["min_eig_beta"], off.get("min_eig_beta"), atol=1e-10),
            }
            out["n_checked"] += 1
            row = {"point": point, "r": rtxt, "path": cand["path"], "checks": checks,
                   "reported_residual_metric": off.get("residual_metric"),
                   "recomputed_residual_metric": cand["residual_metric"]}
            ok = bool(all(v for v in checks.values() if v is not None))
            row["match"] = ok
            if ok:
                out["n_match"] += 1
            else:
                out["mismatches"].append(row)
            out["matches"].append(row)
    return out


def model_claim_recomputations(c7sq):
    """Recompute K_V/K_0 spectra and corrected-model diagnostics on supplied points."""
    res: dict = {}
    me = ModelEval()
    # reference from our own audit
    with open(os.path.join(OUT, "kv_model_audit.json")) as fh:
        ref = json.load(fh)
    res["reference_kv_audit"] = {
        "full_KV_min_eig": ref["full_kv_at_r1_scs"]["KV_full_min_eig"],
        "full_K0_min_eig": ref["full_kv_at_r1_scs"]["K0_full_min_eig"],
        "exported_union_min_eig_float32_blocks": ref["exported_blocks_at_r1_scs"]["union_min_eig"],
        "corrected_model_sign_ok": ref["sign_and_slack"]["sign_convention_ok"],
    }
    # --- w02 full_K_V.npz / full_K_0.npz ---
    w02 = {}
    for key, name in (("KV", "full_K_V.npz"), ("K0", "full_K_0.npz")):
        p = os.path.join(A2, "qd-p2-w02", "outputs", name)
        if os.path.isfile(p):
            with np.load(p, allow_pickle=False) as z:
                K = np.array(z["K"]); ev = np.array(z["eigvals"])
                minev = np.array(z["min_eigvec"])
            ev_actual = np.linalg.eigvalsh(0.5 * (K + K.conj().T))
            w02[key] = {"file": name, "shape": list(K.shape),
                        "herm_err": float(np.max(np.abs(K - K.conj().T))),
                        "min_eig_recomputed": float(ev_actual[0]),
                        "max_eig_recomputed": float(ev_actual[-1]),
                        "min_eig_stored": float(ev[0]),
                        "delta_vs_stored_eigvals": float(np.max(np.abs(ev_actual - ev))),
                        "min_eigvec_residual": float(np.linalg.norm(K @ minev - ev[0] * minev))}
    res["w02_full_K_recompute"] = w02
    rp = os.path.join(A2, "qd-p2-w02", "outputs", "full_K_receipt.json")
    if os.path.isfile(rp) and w02:
        with open(rp) as fh:
            rj = json.load(fh)
        comp = rj.get("comparison", {})
        res["w02_claim_comparison"] = {
            "claimed_KV_min_eig": comp.get("K_V_full_min_eig"),
            "recomputed_KV_min_eig": w02.get("KV", {}).get("min_eig_recomputed"),
            "delta_KV_min_eig": (w02["KV"]["min_eig_recomputed"] - comp["K_V_full_min_eig"])
            if "KV" in w02 and comp.get("K_V_full_min_eig") is not None else None,
            "delta_vs_our_reference": (w02["KV"]["min_eig_recomputed"] - res["reference_kv_audit"]["full_KV_min_eig"])
            if "KV" in w02 else None,
            "claimed_K0_min_eig": comp.get("K_0_full_min_eig"),
            "recomputed_K0_min_eig": w02.get("K0", {}).get("min_eig_recomputed"),
        }
    # --- w06 full_spectra ---
    w06 = {}
    for name in ("full_spectra_scs_probe_x.npz", "full_spectra_scs_vq_x.npz"):
        p = os.path.join(A2, "qd-p2-w06", "outputs", name)
        if not os.path.isfile(p):
            continue
        with np.load(p, allow_pickle=False) as z:
            KV = np.array(z["KV"]); K0 = np.array(z["K0"])
            evKV = np.array(z["eigvals_KV"]); evK0 = np.array(z["eigvals_K0"])
            x = np.array(z["x_full"])
        evKV_a = np.linalg.eigvalsh(0.5 * (KV + KV.conj().T))
        evK0_a = np.linalg.eigvalsh(0.5 * (K0 + K0.conj().T))
        w06[name] = {
            "x_len": int(x.size), "p": float(x[0]),
            "KV_min_eig_recomputed": float(evKV_a[0]), "KV_max_eig_recomputed": float(evKV_a[-1]),
            "K0_min_eig_recomputed": float(evK0_a[0]),
            "delta_vs_stored_KV": float(np.max(np.abs(evKV_a - evKV))),
            "delta_vs_stored_K0": float(np.max(np.abs(evK0_a - evK0))),
            "model_eval_at_x": {k: me.evaluate(x)[k] for k in
                                ("p", "min_psd_eig", "vq_min_eig", "old_min_eig", "eq749_max_abs")}}
    res["w06_full_spectra_recompute"] = w06
    rp = os.path.join(A2, "qd-p2-w06", "outputs", "results.json")
    if os.path.isfile(rp):
        with open(rp) as fh:
            rj = json.load(fh)
        summ = rj.get("summary", {})
        res["w06_claim_comparison"] = {
            "scs_probe_x_claimed_KV_min": summ.get("scs_probe_x", {}).get("full_KV_min_eig"),
            "scs_probe_x_recomputed_KV_min": w06.get("full_spectra_scs_probe_x.npz", {}).get("KV_min_eig_recomputed"),
            "scs_probe_x_claimed_K0_min": summ.get("scs_probe_x", {}).get("full_K0_min_eig"),
            "scs_probe_x_recomputed_K0_min": w06.get("full_spectra_scs_probe_x.npz", {}).get("K0_min_eig_recomputed"),
            "scs_vq_x_claimed_KV_min": summ.get("scs_vq_x", {}).get("full_KV_min_eig"),
            "scs_vq_x_recomputed_KV_min": w06.get("full_spectra_scs_vq_x.npz", {}).get("KV_min_eig_recomputed"),
            "note": "scs_vq_x is the Round-1 invalid-sign probe point; its K_V violation is expected and diagnostic only.",
        }
    # --- w14 arrays ---
    pKV = os.path.join(A2, "qd-p2-w14", "outputs", "arrays", "KV_full.npy")
    if os.path.isfile(pKV):
        KV = np.load(pKV, allow_pickle=False)
        K0 = np.load(os.path.join(A2, "qd-p2-w14", "outputs", "arrays", "K0_full.npy"), allow_pickle=False)
        evKV = np.linalg.eigvalsh(0.5 * (KV + KV.conj().T)); evK0 = np.linalg.eigvalsh(0.5 * (K0 + K0.conj().T))
        w14 = {"KV_min_eig_recomputed": float(evKV[0]), "KV_max_eig_recomputed": float(evKV[-1]),
               "K0_min_eig_recomputed": float(evK0[0]), "KV_shape": list(KV.shape)}
        with open(os.path.join(A2, "qd-p2-w14", "outputs", "spectrum_summary.json")) as fh:
            sj = json.load(fh)
        w14["claimed_KV_min_eig"] = sj.get("KV_min_eig")
        w14["delta_vs_claimed"] = float(evKV[0] - sj.get("KV_min_eig"))
        w14["delta_vs_our_reference"] = float(evKV[0] - res["reference_kv_audit"]["full_KV_min_eig"])
        res["w14_full_spectrum_recompute"] = w14
    # --- w15 reported point ---
    p15 = os.path.join(A2, "qd-p2-w15", "outputs", "reduced_full_spectrum_check.json")
    if os.path.isfile(p15):
        with open(p15) as fh:
            j15 = json.load(fh)
        pts = j15.get("points", [])
        sel = [pt for pt in pts if pt.get("name") == "scs_probe_round1"]
        res["w15_reported_vs_ours"] = {
            "n_points": len(pts),
            "scs_probe_round1_full_min_eig": sel[0].get("full_min_eig") if sel else None,
            "delta_vs_our_full_KV_min": (sel[0]["full_min_eig"] - res["reference_kv_audit"]["full_KV_min_eig"]) if sel else None,
            "aggregate_worst_spectrum_err": j15.get("aggregate", {}).get("worst_spectrum_max_abs_err_over_all"),
        }
    # --- w11 validate at round1 scs_vq_x and w11 solution x ---
    w11 = {}
    pv = os.path.join(A2, "qd-p2-w11", "outputs", "validate_corrected_full.json")
    if os.path.isfile(pv):
        with np.load(os.path.join(R1P1, "outputs", "scs_vq_x.npz"), allow_pickle=False) as z:
            x_vq = np.array(z["x"])
        ev = me.evaluate(x_vq)
        with open(pv) as fh:
            vj = json.load(fh)
        w11["validate_corrected_full_at_round1_scs_vq_x"] = {
            "inputs": "R1 scs_vq_x (from withdrawn +R SCS solve); diagnostic only",
            "recomputed_p": ev["p"], "recomputed_min_psd_eig": ev["min_psd_eig"],
            "recomputed_vq_min_eig": ev["vq_min_eig"],
            "claimed_psd_slack_min_eig_all": vj.get("psd_slack_min_eig_all"),
            "claimed_VQ_min_eig": vj.get("VQ_min_eig"),
            "delta_min_all": ev["min_psd_eig"] - vj.get("psd_slack_min_eig_all", np.nan),
            "delta_VQ": ev["vq_min_eig"] - vj.get("VQ_min_eig", np.nan),
            "recomputed_eq749_max": ev["eq749_max_abs"],
            "claimed_eq_residual_max": vj.get("eq_residual_max"),
            "recomputed_ineq_viol": ev["ineq_viol_max"],
            "claimed_ineq_violation_max": vj.get("ineq_violation_max"),
            "discrepancy_note": ("w11 validate_corrected_full VQ_min_eig = -max(K_V) for the old "
                                 "sign-inverted slack; current corrected model at same x gives vq_min_eig "
                                 f"{ev['vq_min_eig']:.6e} vs claimed {vj.get('VQ_min_eig')!r}")
        }
        w11["validate_corrected_full_claims"] = {
            k: vj.get(k) for k in ("psd_slack_min_eig_all", "VQ_min_eig", "eq_residual_max",
                                   "ineq_violation_max", "psd_slack_max_abs")}
    for solname, jsname in (("clarabel_feas_p1_full_solution.npz", "clarabel_feas_p1_full.json"),
                            ("clarabel_feas_p1_full_direct_solution.npz", "clarabel_feas_p1_full_direct.json")):
        ps = os.path.join(A2, "qd-p2-w11", "outputs", solname)
        if os.path.isfile(ps):
            with np.load(ps, allow_pickle=False) as z:
                x = np.array(z["x"])
            ev = me.evaluate(x)
            ent = {"x_len": int(x.size), "recomputed_p": ev["p"],
                   "recomputed_min_psd_eig": ev["min_psd_eig"],
                   "recomputed_vq_min_eig": ev["vq_min_eig"],
                   "recomputed_eq749_max": ev["eq749_max_abs"],
                   "recomputed_eq793_max": ev["eq793_max_abs"],
                   "recomputed_ineq_viol_max": ev["ineq_viol_max"]}
            pj = os.path.join(A2, "qd-p2-w11", "outputs", jsname)
            if os.path.isfile(pj):
                with open(pj) as fh:
                    sj = json.load(fh)
                ent["claimed_status"] = sj.get("status")
                ent["claimed_p_primal_x0"] = sj.get("p_primal_x0")
                ent["claimed_min_eig_primal_psd"] = sj.get("min_eig_primal_psd")
                ent["claimed_dual_bound"] = sj.get("p_dual_bound")
            w11[solname] = ent
    res["w11_recomputations"] = w11
    # --- lead corrected SCS receipt ---
    pj = os.path.join(A2, "qd-pod2", "outputs", "lead_scs_corrected.json")
    px = os.path.join(A2, "qd-pod2", "outputs", "lead_scs_corrected_x.npz")
    if os.path.isfile(pj) and os.path.isfile(px):
        with open(pj) as fh:
            lj = json.load(fh)
        with np.load(px, allow_pickle=False) as z:
            x = np.array(z["x"])
        ev = me.evaluate(x)
        block_claims = lj.get("block_min_eigs", {})
        diffs = {}
        for lab, val in block_claims.items():
            if lab in ev["block_min_eigs"]:
                diffs[lab] = abs(ev["block_min_eigs"][lab] - float(val))
        res["lead_corrected_scs"] = {
            "receipt": pj, "x_npz": px, "x_len": int(x.size),
            "claimed": {k: lj.get(k) for k in ("solver", "version", "diagnostic_only", "status",
                                               "iters", "p", "pobj", "dobj", "pres", "dres",
                                               "eq_max", "ineq_viol", "min_psd_eig")},
            "recomputed": {"p": ev["p"], "min_psd_eig": ev["min_psd_eig"],
                           "old_min_eig": ev["old_min_eig"], "clique_K_min_eig": ev["clique_K_min_eig"],
                           "vq_min_eig": ev["vq_min_eig"],
                           "eq749_max_abs": ev["eq749_max_abs"],
                           "eq793_max_abs": ev["eq793_max_abs"],
                           "ineq_viol_max": ev["ineq_viol_max"]},
            "delta_claimed_vs_recomputed": {
                "p": ev["p"] - lj.get("p", np.nan),
                "min_psd_eig": ev["min_psd_eig"] - lj.get("min_psd_eig", np.nan),
                "eq_max": ev["eq749_max_abs"] - lj.get("eq_max", np.nan),
                "ineq_viol": ev["ineq_viol_max"] - lj.get("ineq_viol", np.nan),
            },
            "block_min_eigs_max_abs_diff": max(diffs.values()) if diffs else None,
            "all_block_min_eigs_match_1e-12": bool(diffs and max(diffs.values()) <= 1e-12),
            "note": ("Corrected 11:22 export; lead SCS report is diagnostic-only (status solved inaccurate / "
                     "time_limit), p~1/49 near-feasible, not a certificate. Negative min PSD eigs violate model."),
        }
    return res


def claims_scan():
    out = {"json_files_scanned": 0, "accepted_true_hits": [], "suspicious_status_hits": [],
           "povm_code_manifests": [], "text_accepted_true_hits": []}
    bool_keys = {"accepted", "accepted_as_certificate", "verified_m11_code", "certified",
                 "is_certificate", "certificate_found", "proven"}
    suspicious = ("certified", "proven", "verified_m11_code", "infeasible_certified")
    for dirpath, dirnames, filenames in os.walk(A2):
        if os.path.abspath(dirpath).startswith(OWN + os.sep) or os.path.abspath(dirpath) == OWN:
            dirnames[:] = []
            continue
        for fn in sorted(filenames):
            p = os.path.join(dirpath, fn)
            rel = os.path.relpath(p, A2)
            if fn.endswith(".json"):
                out["json_files_scanned"] += 1
                try:
                    with open(p) as fh:
                        j = json.load(fh)
                except Exception:  # noqa: BLE001
                    continue
                def walk(obj, path):
                    if isinstance(obj, dict):
                        mk = obj.get("manifest_kind", obj.get("kind"))
                        if mk == "povm_code":
                            out["povm_code_manifests"].append({
                                "path": rel + ":" + path, "claim_type": obj.get("claim_type"),
                                "m": obj.get("m"), "rank": obj.get("rank"),
                                "data": obj.get("data")})
                        for k, v in obj.items():
                            kk = str(k).lower()
                            if kk in bool_keys and v is True:
                                out["accepted_true_hits"].append({
                                    "file": rel, "json_path": path + "." + str(k),
                                    "key": k, "value": True,
                                    "claim_type": obj.get("claim_type"),
                                    "status": obj.get("status")})
                            if kk == "status" and isinstance(v, str) and any(s in v.lower() for s in suspicious):
                                out["suspicious_status_hits"].append({
                                    "file": rel, "json_path": path + ".status", "value": v})
                            walk(v, path + "." + str(k))
                    elif isinstance(obj, list):
                        for i, v in enumerate(obj):
                            walk(v, path + f"[{i}]")
                walk(j, "$")
            elif fn.endswith((".log", ".txt", ".stdout", ".stderr", ".md")):
                try:
                    with open(p, errors="ignore") as fh:
                        txt = fh.read()
                    for m in re.finditer(r'"accepted"\s*:\s*true|accepted[=:]\s*true', txt):
                        out["text_accepted_true_hits"].append({
                            "file": rel, "match": txt[max(0, m.start() - 80):m.end() + 80].replace("\n", " ")[:220]})
                except Exception:  # noqa: BLE001
                    pass
    out["n_accepted_true_json_hits"] = len(out["accepted_true_hits"])
    out["n_suspicious_status_hits"] = len(out["suspicious_status_hits"])
    return out


def main():
    t0 = time.time()
    c7sq = load_c7sq()
    out = {"agent": "qd-p2-w21", "pod": "pod2_vq_model_cert",
           "scope": "Round-2 Pod-2 independent census and cross-check",
           "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    out["inventory"] = inventory_and_submissions()
    cand = candidate_residual_audit(c7sq)
    out["m11_residuals"] = {k: cand[k] for k in ("n_m11", "n_feasible_1e-12", "best_m11", "m11_candidates", "other_controls")}
    out["w07_claim_crosscheck"] = w07_claim_crosscheck()
    out["w19_residual_crosscheck"] = w19_residual_crosscheck(cand["m11_candidates"])
    out["model_recomputations"] = model_claim_recomputations(c7sq)
    out["claims_scan"] = claims_scan()
    out["elapsed_s"] = round(time.time() - t0, 2)
    # leaderboard
    best = cand["best_m11"]
    lb = {"agent": "qd-p2-w21", "pod": "pod2_vq_model_cert",
          "generated_at_utc": out["timestamp_utc"],
          "n_m11_candidates_audited": cand["n_m11"],
          "n_feasible_numeric_1e-12": cand["n_feasible_1e-12"],
          "best_m11_candidate": best,
          "m11_candidates_sorted": cand["m11_candidates"],
          "other_controls": cand["other_controls"],
          "kv_reference": out["model_recomputations"]["reference_kv_audit"],
          "lead_corrected_scs": out["model_recomputations"].get("lead_corrected_scs"),
          "w02_full_K_recompute": out["model_recomputations"].get("w02_full_K_recompute"),
          "w06_full_spectra_recompute": out["model_recomputations"].get("w06_full_spectra_recompute"),
          "w14_full_spectrum_recompute": out["model_recomputations"].get("w14_full_spectrum_recompute"),
          "w07_claim_crosscheck_summary": {k: out["w07_claim_crosscheck"][k] for k in
                                           ("n_claims", "n_recomputed", "n_match", "mismatches")},
          "w19_residual_crosscheck_summary": {k: out["w19_residual_crosscheck"][k] for k in
                                              ("n_checked", "n_match", "mismatches")},
          "claims_scan": out["claims_scan"],
          "submissions": out["inventory"]["submissions"]}
    with open(os.path.join(OUT, "census.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    with open(os.path.join(OUT, "leaderboard.json"), "w") as fh:
        json.dump(lb, fh, indent=1)
    # discrepancies report (prompt to lead if non-empty)
    disc = []
    if not out["model_recomputations"]["reference_kv_audit"]["corrected_model_sign_ok"]:
        disc.append({"kind": "MODEL_SIGN", "detail": "corrected model sign check failed"})
    for m in out["w07_claim_crosscheck"].get("mismatches", []):
        disc.append({"kind": "w07_claim_mismatch", "detail": m})
    for m in out["w19_residual_crosscheck"].get("mismatches", []):
        disc.append({"kind": "w19_residual_mismatch", "detail": m})
    for h in out["claims_scan"].get("accepted_true_hits", []):
        disc.append({"kind": "loose_accepted_true", "detail": h})
    if out["claims_scan"].get("povm_code_manifests"):
        disc.append({"kind": "povm_code_manifests_present", "detail": out["claims_scan"]["povm_code_manifests"]})
    # w11 validate discrepancy is informational but record explicitly
    w11v = out["model_recomputations"].get("w11_recomputations", {}).get("validate_corrected_full_at_round1_scs_vq_x")
    if w11v and abs(w11v.get("delta_VQ", 0.0)) > 1e-8:
        disc.append({"kind": "w11_validate_corrected_full_VQ_mismatch", "detail": w11v})
    with open(os.path.join(OUT, "discrepancies.json"), "w") as fh:
        json.dump({"timestamp_utc": out["timestamp_utc"], "discrepancies": disc}, fh, indent=1)
    print(json.dumps({
        "timestamp_utc": out["timestamp_utc"],
        "n_files": out["inventory"]["n_files"],
        "n_submissions": len(out["inventory"]["submissions"]),
        "n_m11_candidates": cand["n_m11"],
        "n_feasible_1e-12": cand["n_feasible_1e-12"],
        "best_m11_residual": best["residual_metric"] if best else None,
        "best_m11_r": best["r"] if best else None,
        "best_m11_path": best["path"] if best else None,
        "w07_claims": {k: out["w07_claim_crosscheck"][k] for k in ("n_claims", "n_recomputed", "n_match")},
        "w19_crosscheck": {k: out["w19_residual_crosscheck"][k] for k in ("n_checked", "n_match")},
        "accepted_true_json_hits": out["claims_scan"]["n_accepted_true_json_hits"],
        "povm_code_manifests": len(out["claims_scan"]["povm_code_manifests"]),
        "discrepancies": len(disc),
        "elapsed_s": out["elapsed_s"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
