#!/usr/bin/env python3
"""Standalone audit of the saved Gc artifacts.

  * reload canonical (rho, betas) and raw Gc .npz files from disk
  * verify array and file sha256 against the stored manifests / report
  * recompute residuals with a fresh standalone implementation (no c7sq
    residual helper) and compare with common/c7sq.verify_ensemble
  * check raw Gc -> normalized rho/beta consistency
  * run the pinned campaign verifier checks/verify_lower_and_quantum.py on
    explicitly-labelled povm_control manifests (expected status: rejected /
    NOT a certificate, since residual >> 1e-12).

Writes outputs/audit_saved.json and outputs/controls/*.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
CANON = OUT / "canonical"
RAW = OUT / "raw"
CTRL = OUT / "controls"
CTRL.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2"
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
sys.path.insert(0, str((PRIOR / "common").resolve()))
import c7sq  # noqa: E402

VERT = c7sq.VERT
NV = 49
M_MSG = 11
# fresh confusability mask (closed neighborhood in C7 strong C7)
M_fresh = np.zeros((NV, NV), dtype=np.float64)
for u in range(NV):
    for v in range(NV):
        if all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(VERT[u], VERT[v])):
            M_fresh[u, v] = 1.0
assert (M_fresh == c7sq.M).all()
CU, CV = np.where(M_fresh > 0)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def array_hash(a):
    c = np.ascontiguousarray(a)
    return hashlib.sha256(c.tobytes()).hexdigest()


def own_residuals(rho, betas):
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, r2 = betas.shape
    assert r == r2 and nv == NV and m == M_MSG
    herr_rho = float(np.max(np.abs(rho - rho.conj().T)))
    herr_beta = float(max(np.max(np.abs(betas[i, u] - betas[i, u].conj().T))
                          for i in range(m) for u in range(nv)))
    min_eig_rho = float(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))))
    min_eig_beta = float(min(np.min(np.linalg.eigvalsh(0.5 * (betas[i, u] + betas[i, u].conj().T)))
                             for i in range(m) for u in range(nv)))
    sum_res = 0.0
    for i in range(m):
        s = betas[i].sum(axis=0)
        sum_res = max(sum_res, float(np.max(np.abs(s - rho))))
    worst = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            P = betas[i][CU] @ betas[j][CV]
            worst = max(worst, float(np.max(np.linalg.norm(P, axis=(1, 2)))))
    return {
        "m": int(m), "r": int(r), "dim": int(NV),
        "rho_fro": float(np.linalg.norm(rho)),
        "hermiticity_rho": herr_rho,
        "hermiticity_beta_max": herr_beta,
        "min_eig_rho": min_eig_rho,
        "min_eig_beta": min_eig_beta,
        "sum_residual": sum_res,
        "cross_product_fro_max": float(worst),
        "residual_metric": float(max(sum_res, worst)),
        "feasible_numeric_1e-12": bool(
            herr_rho <= 1e-12 and herr_beta <= 1e-12 and min_eig_rho >= -1e-12
            and min_eig_beta >= -1e-12 and sum_res <= 1e-12 and worst <= 1e-12),
    }


def main():
    with open(OUT / "gns_gc_reconstruction.json", "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    report = {"agent": "qd-p2-w01", "audit": {}, "verifier_controls": {}}
    for d in (4, 5, 6):
        r = d * d
        ds = str(d)
        canon = CANON / f"gns_gc_d{d}_r{r}.npz"
        manp = CANON / f"gns_gc_d{d}_r{r}.manifest.json"
        rawp = RAW / f"Gc_d{d}_r{r}_raw.npz"
        with open(manp, "r", encoding="utf-8") as fh:
            man = json.load(fh)
        with np.load(canon) as z:
            rho = np.asarray(z["rho"], dtype=np.complex128)
            betas = np.asarray(z["betas"], dtype=np.complex128)
        with np.load(rawp) as z:
            Gc = np.asarray(z["Gc"], dtype=np.complex128)
            H0 = np.asarray(z["H0"], dtype=np.complex128)
            TrH0 = float(z["TrH0"])
            lam = np.asarray(z["lam"], dtype=np.float64)
        fresh = own_residuals(rho, betas)
        common_v = c7sq.verify_ensemble(rho, betas)
        stored = rec["d"][ds]["normalized"]["verify_ensemble"]
        # consistency of raw Gc with canonical rho/betas
        raw_checks = {
            "H0_minus_sum_Gc_max_abs": float(np.max(np.abs(H0 - Gc.sum(axis=1)[0]))),
            "rho_minus_H0_over_Tr_max_abs": float(np.max(np.abs(rho - H0 / TrH0))),
            "betas_minus_Gc_over_Tr_max_abs": float(np.max(np.abs(betas - Gc / TrH0))),
            "trace_rho_minus_1": float(abs(np.trace(rho).real - 1.0)),
            "lambda_len": int(lam.size),
        }
        hashes = {
            "rho_array_sha256_match_manifest": bool(array_hash(rho) == man["rho"]["sha256"]),
            "betas_array_sha256_match_manifest": bool(array_hash(betas) == man["betas"]["sha256"]),
            "rho_array_sha256_match_report": bool(array_hash(rho) == rec["d"][ds]["files"]["rho_hash"]["sha256"]),
            "betas_array_sha256_match_report": bool(array_hash(betas) == rec["d"][ds]["files"]["betas_hash"]["sha256"]),
            "canonical_file_sha256_match_report": bool(sha256_file(canon) == rec["d"][ds]["files"]["canonical_npz_sha256"]),
            "raw_file_sha256_match_report": bool(sha256_file(rawp) == rec["d"][ds]["files"]["raw_npz_sha256"]),
        }
        compare = {k: float(abs(fresh[k] - common_v[k])) for k in
                   ("min_eig_rho", "min_eig_beta", "sum_residual", "cross_product_fro_max", "residual_metric")}
        compare_stored = {k: float(abs(fresh[k] - stored[k])) for k in
                          ("min_eig_rho", "min_eig_beta", "sum_residual", "cross_product_fro_max", "residual_metric")}
        report["audit"][ds] = {
            "fresh_residuals": fresh,
            "common_verify_ensemble": {k: common_v[k] for k in
                ("rho_fro", "hermiticity_rho", "hermiticity_beta_max", "min_eig_rho",
                 "min_eig_beta", "sum_residual", "cross_product_fro_max", "residual_metric",
                 "feasible_numeric_1e-12")},
            "max_abs_diff_fresh_vs_common": compare,
            "max_abs_diff_fresh_vs_report": compare_stored,
            "raw_checks": raw_checks,
            "hashes": hashes,
            "all_hashes_ok": bool(all(hashes.values())),
            "all_diffs_zero": bool(all(v == 0.0 for v in compare.values())),
        }

        # pinned-verifier control manifest (honest: povm_control, NOT a code)
        sites = [[int(a), int(b)] for a, b in VERT]
        manifest = {
            "manifest_kind": "povm_code",
            "claim_id": f"qd-p2-w01-gc-d{d}-near-candidate-control",
            "claim": (
                "NEGATIVE CONTROL ONLY: reconstructed corrected GNS Gc near-ensemble "
                f"d={d} r={r} from SCS p=0.0005 pseudo-moment; residual >> 1e-12; "
                "NOT an m=11 code and NOT a certificate."
            ),
            "claim_type": "povm_control",
            "graph": "C7⊠²",
            "m": 11,
            "rank": r,
            "local_dimension": r,
            "sites": sites,
            "data": {
                "path": f"../canonical/{canon.name}",
                "sha256": sha256_file(canon),
                "rho_key": "rho",
                "effects_key": "betas",
            },
        }
        mpath = CTRL / f"povm_control_d{d}_r{r}.json"
        with open(mpath, "w", encoding="utf-8") as fh:
            json.dump(manifest, fh, indent=2)
        rpath = CTRL / f"verifier_report_d{d}_r{r}.json"
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(VERIFIER),
             "--manifest", str(mpath), "--json-out", str(rpath)],
            capture_output=True, text=True, env=env, timeout=300)
        with open(rpath, "r", encoding="utf-8") as fh:
            vrep = json.load(fh)
        res = vrep["results"][0]
        checks = {c["name"]: c for c in res.get("checks", [])}
        report["verifier_controls"][ds] = {
            "manifest": str(mpath),
            "verifier_report": str(rpath),
            "returncode": int(proc.returncode),
            "status": res.get("status"),
            "ok": bool(res.get("ok")),
            "accepted": bool(res.get("accepted")),
            "orthogonality_check": checks.get("orthogonality.confusable_pairs_zero"),
            "completeness_check": checks.get("completeness.equal_sum_to_rho"),
            "rho_psd_check": checks.get("rho.psd"),
            "effects_psd_check": checks.get("effects.psd"),
        }
        print("d=%d fresh cross=%.15e sum=%.3e common diff max=%.2e hashes_ok=%s verifier status=%s accepted=%s"
              % (d, fresh["cross_product_fro_max"], fresh["sum_residual"],
                 max(compare.values()), report["audit"][ds]["all_hashes_ok"],
                 res.get("status"), res.get("accepted")), flush=True)
    out = OUT / "audit_saved.json"
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, allow_nan=False)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main()
