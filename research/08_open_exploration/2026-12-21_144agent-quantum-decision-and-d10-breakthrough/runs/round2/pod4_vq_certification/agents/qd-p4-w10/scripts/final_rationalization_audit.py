#!/usr/bin/env python3
"""Round-2 qd-p4-w10 final audit: corrected-sign V_Q model, near-dual status,
rationalization attempt (superseded pre-fix candidate only), and schema test.

Fast finalization script: no large solve is launched.  All heavy numerical
facts quoted from same-pod w07 logs are read from their files read-only and
re-checked where cheap.
"""
from __future__ import annotations
import hashlib
import json
import subprocess
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
ROOT = Path(__file__).resolve().parents[6]
CAMPAIGN = ROOT
MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
W07 = CAMPAIGN / "runs/round2/pod4_vq_certification/agents/qd-p4-w07/outputs"
VERIFIER = CAMPAIGN / "checks/verify_rational_farkas.py"


def svec_to_sym(v, n):
    M = np.zeros((n, n), dtype=np.float64)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def herm_projection(Y):
    nc = Y.shape[0] // 2
    P = Y[:nc, :nc]
    Q = Y[:nc, nc:]
    R = Y[nc:, nc:]
    A = 0.5 * (P + R)
    A = 0.5 * (A + A.T)
    Bsk = 0.5 * (Q.T - Q)
    return A + 1j * Bsk


def block_stats(y_psd, dims, labels, kinds):
    recs = []
    off = 0
    for d, lab, kind in zip(dims, labels, kinds):
        cnt = d * (d + 1) // 2
        Y = svec_to_sym(y_psd[off:off + cnt], d)
        off += cnt
        if kind.endswith(":complex"):
            H = herm_projection(Y)
            ev = np.linalg.eigvalsh(H)
        else:
            ev = np.linalg.eigvalsh(0.5 * (Y + Y.T))
        recs.append({"label": lab, "kind": kind, "nreal": d, "n": (d // 2 if kind.endswith(":complex") else d),
                     "min_eig": float(ev[0]), "max_eig": float(ev[-1])})
    return recs


def exact_negative_witness(y_psd_rounded, dims, labels, kinds, D, target_label=None):
    """Exact rational quadratic-form witness for one rounded complex/real block."""
    off = 0
    chosen = None
    for d, lab, kind in zip(dims, labels, kinds):
        cnt = d * (d + 1) // 2
        if lab == target_label:
            chosen = (off, cnt, d, kind)
            break
        off += cnt
    if chosen is None:
        return None
    off, cnt, d, kind = chosen
    v = y_psd_rounded[off:off + cnt]
    Y = svec_to_sym(v, d)
    if kind.endswith(":complex"):
        H = herm_projection(Y)
        ev, U = np.linalg.eigh(H)
        z = U[:, 0]
        # exact complex quadratic form with H entries = rational y / D
        n = H.shape[0]
        sc = 1 << 20
        vr = np.rint(z.real * sc).astype(np.int64)
        vi = np.rint(z.imag * sc).astype(np.int64)
        # reconstruct exact rational H from integer svec entries y_int = round(y*D)
        # Y entries rational: diagonal v_i/D; offdiag v_r/(D*sqrt2) -- irrational sqrt2!
        # For complex-realified svec the coefficient basis already includes sqrt2; use
        # the full real symmetric embedding S = [[ReH,-ImH],[ImH,ReH]] which is built
        # from Y rational entries directly and is congruent to H.  Avoid sqrt2 by
        # scaling: symmetric matrix entries of S equal Y entries (rational).
        # Check PSD of S (equivalent to H PSD) with real vector [vr; vi].
        w = np.concatenate([vr, vi])
        S = Y  # real symmetric 2nc x 2nc with rational entries v/D (offdiag v/sqrt2!)
        # Y itself contains sqrt2 denominators for off-diagonal; instead use integer
        # scaled svec directly: build integer symmetric matrix from v_int with diag=v,
        # offdiag=v/sqrt2 -> sqrt2 remains.  Use the equivalent fact: Y_S (Hermitian
        # projection) rational only if Q/R/P entries rational; they are v/sqrt2.
        # To keep arithmetic exact in Q(sqrt2), scale quadratic form: let u = w*sqrt2
        # ... simpler: use exact Fractions with sqrt2 symbol?  Use rational vector on
        # the unprojected full real matrix in svec metric: PSD of H <=> PSD of
        # Re/Im realification with integers v; skip exact witness if sqrt2 appears.
        return {"target": lab, "note": "complex svec has sqrt2 scaling; exact witness not built in fast finalize"}
    else:
        n = d
        sc = 1 << 20
        ev, U = np.linalg.eigh(0.5 * (Y + Y.T))
        z = U[:, 0]
        w = np.rint(z * sc).astype(np.int64).tolist()
        # integer svec entries v_int = round(v * D); Y_int(i,j)=v_int (diag) or v_int (offdiag) /sqrt2?
        # Real blocks use sqrt2 scaling too; so exact rational Y entries need /sqrt2.
        return {"target": lab, "note": "real svec also sqrt2-scaled; exact witness requires Q(sqrt2)"}


def main():
    t0 = time.time()
    model = {}
    sha_meta = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    q = np.load(MODEL / "VQ_full_q.npy")
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy").astype(int).tolist()
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    prior = ROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
    old_meta = json.loads((prior / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/block_metadata.json").read_text())
    kinds = [p["kind"] + (":real" if p["kind"] == "old_real" else ":complex") for p in old_meta["psd_meta"]]
    kinds += ["vq:complex"] * 10

    # 1. hashes vs VQ_MODEL_SHA256
    hash_checks = {}
    for name in ["VQ_full_Apsd_rowmajor.npz", "VQ_full_Aeq749.npz", "VQ_full_Aineq44.npz",
                 "VQ_full_bpsd.npy", "VQ_full_bineq.npy", "VQ_full_q.npy", "VQ_psd_dims.npy",
                 "VQ_psd_labels.json", "VQ_blocks_rowmajor.npz"]:
        p = MODEL / name
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        declared = (sha_meta.get("files", {}).get(name, {}) or {}).get("sha256") or \
                   (sha_meta.get("extra_files", {}).get(name, {}) or {}).get("sha256")
        hash_checks[name] = {"actual": h, "declared": declared, "match": (declared == h or declared is None)}

    # 2. corrected sign verification: VQ rows of Apsd == -Rstack
    V = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    Rstack = sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    A_vq = Apsd[19496:33048]
    # max difference of summed sparse matrices
    Dmat = (A_vq + Rstack).tocsr()
    max_abs_corr = float(np.max(np.abs(Dmat.data))) if Dmat.nnz else 0.0
    Dprev = (A_vq - Rstack).tocsr()
    max_abs_prefix = float(np.max(np.abs(Dprev.data))) if Dprev.nnz else 0.0
    sign_check = {
        "VQ_rows": [19496, 33048],
        "max_abs_ApsdVQ_plus_Rstack": max_abs_corr,
        "max_abs_ApsdVQ_minus_Rstack": max_abs_prefix,
        "conclusion": ("CORRECTED export: Apsd rows 19496:33048 = -Rstack (matches conic slack b-Ax=+K_V(x)>=0)"
                       if max_abs_corr < 1e-6 else "not matched / inspect"),
        "pre_fix_note": "First Pod1 export (~11:11 ET) had +Rstack (wrong direction K_V<=0); superseded 11:23 UTC.",
    }

    # 3. legacy candidate audit on pre-fix vs corrected model
    legacy = W07 / "dual_candidate_legacy_wrong_sign.npz"
    cand_file = legacy if legacy.exists() else (W07 / "dual_candidate_y.npz")
    z = np.load(cand_file)
    y_leg = z["y"].astype(np.float64)
    A_pre = sp.vstack([Aeq, Aineq, sp.vstack([Apsd[:19496], -Apsd[19496:]]).tocsr()]).tocsr()
    A_corr = sp.vstack([Aeq, Aineq, Apsd]).tocsr()
    r_pre = np.asarray(A_pre.T @ y_leg).ravel() + q
    r_corr = np.asarray(A_corr.T @ y_leg).ravel() + q
    leg_stats = block_stats(y_leg[749 + 44:], dims, labels, kinds)
    legacy_rec = {
        "source": str(cand_file),
        "candidate_kind": "pre-fix +R (invalid K_V<=0) model near-dual" if legacy.exists() else "saved w07 candidate (possibly corrected-probe best)",
        "pre_fix_model_stationarity_linf": float(np.max(np.abs(r_pre))),
        "corrected_model_stationarity_linf": float(np.max(np.abs(r_corr))),
        "y_ineq_min": float(y_leg[749:793].min()),
        "dual_block_min_eig_corrected": float(min(b["min_eig"] for b in leg_stats)),
        "dual_block_min_eigs": leg_stats,
        "bTy_float": float(bineq @ y_leg[749:793] + bpsd @ y_leg[793:]),
        "verdict": "invalid for corrected V_Q model (sign bug); not usable as a certificate",
    }

    # 4. quote w07 corrected-sign solver/probe diagnostics (read-only)
    def last_line_tail(path, n=6):
        p = Path(path)
        if not p.exists():
            return None
        return "\\n".join(p.read_text(errors="replace").splitlines()[-n:])
    w07_corr_probe = None
    p = W07 / "dual_repair_corrected_probe.log"
    if p.exists():
        lines = p.read_text().splitlines()
        w07_corr_probe = {
            "resume_probe_first_iter_residual": next((l for l in lines if "ITER 0" in l), None),
            "resume_probe_summary": next((l for l in lines if l.startswith("SUMMARY")), None),
            "note": "alternating projection on corrected model from legacy candidate stalled at stationarity_linf ~413.5",
        }
    w07_scs = None
    p = W07 / "scs_corrected.log"
    if p.exists():
        txt = p.read_text(errors="replace")
        idx = txt.find("SCS corrected done")
        if idx >= 0:
            w07_scs = txt[idx: idx + 900]
        else:
            w07_scs = "\\n".join(txt.splitlines()[-8:])

    # 5. rationalization attempt on the legacy pre-fix candidate (methodological only)
    rng = OUT / "rationalization_attempt.json"
    rat = {"label": "SUPERSEDED pre-fix +R model candidate - NOT a valid V_Q certificate",
           "candidate_source": str(cand_file), "roundings": []}
    yp = y_leg[793:]
    yl = y_leg[749:793]
    yq = y_leg[:749]
    assert bpsd.nonzero()[0].tolist() == [3444]
    assert bineq.nonzero()[0].tolist() == [1]
    for B in (20, 40, 60):
        D = 1 << B
        yi = np.rint(y_leg * D).astype(object)
        y_int = yi.astype(np.float64) / D
        rQ = np.asarray(A_pre.T @ y_int).ravel() + q
        stQ = block_stats(y_int[793:], dims, labels, kinds)
        mins = [s["min_eig"] for s in stQ]
        bTy_exact = F(int(np.rint(yl[1] * D)), D) + F(int(np.rint(yp[3444] * D)), D)
        rat["roundings"].append({
            "bits": B,
            "stationarity_linf_float_against_prefix_model": float(np.max(np.abs(rQ))),
            "dual_block_min_eig": float(min(mins)),
            "n_blocks_negative_min_eig": int(sum(1 for m in mins if m < -1e-15)),
            "bTy_exact_dyadic": str(bTy_exact),
            "bTy_float": float(bTy_exact),
            "worst_blocks": sorted(
                [{"label": s["label"], "min_eig": s["min_eig"]} for s in stQ],
                key=lambda r: r["min_eig"])[:5],
        })
    rat["conclusion"] = (
        "Rounding the only available near-dual (pre-fix +R model, stationarity 9.79e-11, "
        "bTy=8.491e-5) to dyadic rationals leaves a positive stationarity residual and makes "
        "boundary PSD blocks indefinite; no exact PSD/stationarity repair was achieved.  More "
        "importantly this candidate belongs to the superseded wrong-sign model and is NOT a "
        "valid V_Q certificate.  For the corrected-sign model, the same candidate has "
        "stationarity residual 877.29 and alternating-projection repair stalls at ~413.5 "
        "(w07 probe), so no corrected-sign near-dual exists yet."
    )

    # 6. schema roundtrip fixture for verify_rational_farkas.py (NOT a VQ certificate)
    sys.path.insert(0, str(CAMPAIGN / "checks"))
    import verify_rational_farkas as vrf
    # one 50x50 PSD block (same dimension as old:M2_triv) with L=1 equation Tr(X)=50
    n = 50
    rhs = ["50"]
    identity_coeff = {"sparse": [[i, i, "1"] for i in range(n)]}
    system = {"psd_blocks": [{"name": "old:M2_triv_shape_fixture", "size": n,
                              "constraint_coeffs": [identity_coeff]}],
              "rhs": rhs, "free_variables": []}
    cert_blocks = {"old:M2_triv_shape_fixture": identity_coeff}
    cert = {"kind": "feasibility_primal", "blocks": cert_blocks, "free_values": []}
    hs = vrf.system_hashes(system)
    manifest = {
        "manifest_kind": "rational_farkas",
        "claim_id": "QD-P4-W10-SCHEMA-ROUNDTRIP-NOT-A-VQ-CERTIFICATE",
        "claim_type": "diagnostic",
        "system": system,
        "certificate": cert,
        "reconstruction": {"map": [["1"]], "reduced_y": ["1"],
                           "system_sha256": hs["system_sha256"],
                           "blocks_sha256": hs["blocks_sha256"],
                           "equations_sha256": hs["equations_sha256"]},
        "note": "schema-only fixture (50x50 identity block); NOT a V_Q/C7 certificate",
    }
    mpath = OUT / "schema_roundtrip_diagnostic_manifest.json"
    mpath.write_text(json.dumps(manifest, indent=1))
    try:
        import importlib
        importlib.reload(vrf)
        res = vrf.verify_manifest_file(mpath)
        schema_report = {"ok": bool(res.get("ok")), "accepted": bool(res.get("accepted")),
                         "failed_checks": [c for c in res.get("checks", []) if not c.get("ok")],
                         "n_checks": len(res.get("checks", []))}
    except Exception as exc:
        schema_report = {"error": repr(exc)}
    (OUT / "schema_roundtrip_verify.json").write_text(json.dumps(schema_report, indent=1))

    out = {
        "generated_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "model_export_utc": sha_meta.get("exported_utc"),
        "hash_checks": hash_checks,
        "sign_check": sign_check,
        "legacy_candidate_on_corrected_model": legacy_rec,
        "w07_corrected_repair_probe": w07_corr_probe,
        "w07_corrected_scs_excerpt": w07_scs,
        "rationalization_attempt_pre_fix_only": rat,
        "schema_roundtrip_fixture": schema_report,
        "honest_status": (
            "NO valid rational dual / interval certificate for the corrected-sign V_Q-strengthened "
            "model exists at this seat.  The only near-dual available (w07, stationarity 9.79e-11, "
            "bTy=8.491e-5<1, cone-feasible up to 1e-16) was built for the superseded +R sign export "
            "(wrong direction K_V<=0) and fails on the corrected model (stationarity 877.29). "
            "Corrected-sign SCS (w07, 196 iters, inaccurate) gives p~0.02040, dual bound ~0.02067 "
            "with dual residual 0.067 -- still near 1/49, no exclusion dual.  Exact rational "
            "coefficient export VQ_exact_rational_* was not present at finalization."
        ),
        "elapsed_s": time.time() - t0,
    }
    (OUT / "final_rationalization_audit.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("sign_check", "exact_status" if False else "honest_status")}, indent=1))
    print("legacy on corrected:", legacy_rec["corrected_model_stationarity_linf"],
          "prefix:", legacy_rec["pre_fix_model_stationarity_linf"])
    print("schema", schema_report)
    print("saved", OUT / "final_rationalization_audit.json")


if __name__ == "__main__":
    main()
