#!/usr/bin/env python3
"""Finalize qd-p2-w06: leaderboard, independent re-verification, best arrays.

Reads outputs/runs/records_*.jsonl and outputs/runs/arrays/*.npz, dedups,
ranks, independently re-verifies the top candidates with a fresh direct
residual implementation (no shared objective code) plus PRIOR/common/c7sq.py
verify_ensemble, and writes:
  outputs/leaderboard.json
  outputs/best/<label>.npz + .manifest.json (rho/betas via c7sq.save_candidate)
  outputs/best/<label>_Qlam.npz (Q, lam, W)
  outputs/best_arrays_summary.json
"""
from __future__ import annotations

import os
import sys
import json
import glob
import time
import hashlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import frame_engine as fe
import c7sq

OUT = os.path.join(AGENT, "outputs")
RUNDIR = os.path.join(OUT, "runs")
ARRDIR = os.path.join(RUNDIR, "arrays")
BESTDIR = os.path.join(OUT, "best")

N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]
M = np.array([[1.0 if all(min((a - b) % 7, (b - a) % 7) <= 1
                          for a, b in zip(VERT[u], VERT[v])) else 0.0
               for v in range(NV)] for u in range(NV)])
assert np.array_equal(M, c7sq.M)
CONF = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def independent_audit(Q, lam, tol=1e-12):
    """Fresh direct residual computation from Q, lam (no shared residual code).

    W_i[u,:] = lam * Q_i[u,:]; beta_i^u = w_i^u (w_i^u)^H.
    """
    Q = np.asarray(Q, dtype=np.complex128)
    lam = np.asarray(lam, dtype=np.float64)
    m, nv, r = Q.shape
    assert nv == NV and m == 11
    W = Q * lam[None, None, :]
    betas = np.empty((m, nv, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(nv):
            w = W[i, u]
            betas[i, u] = np.outer(w, w.conj())
    rho0 = betas[0].sum(axis=0)
    # frame equality error across messages
    frame_eq = 0.0
    for i in range(m):
        rhoi = betas[i].sum(axis=0)
        frame_eq = max(frame_eq, float(np.max(np.abs(rhoi - rho0))))
        # Q_i^H Q_i = I check
    iso_err = float(np.max(np.abs(
        np.einsum("iuk,iul->ikl", Q.conj(), Q) - np.eye(r)[None])))
    # sum residual and eigenvalues
    rho = 0.5 * (rho0 + rho0.conj().T)
    min_eig_rho = float(np.min(np.linalg.eigvalsh(rho)))
    min_eig_beta = 1e9
    max_herm_err = 0.0
    for i in range(m):
        for u in range(nv):
            b = betas[i, u]
            max_herm_err = max(max_herm_err, float(np.max(np.abs(b - b.conj().T))))
            min_eig_beta = min(min_eig_beta,
                               float(np.min(np.linalg.eigvalsh(0.5 * (b + b.conj().T)))))
    # cross products directly: ||beta_i^u beta_j^v||_F
    worst_cross = 0.0
    worst_pair = None
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in CONF:
                P = betas[i, u] @ betas[j, v]
                nrm = float(np.linalg.norm(P))
                if nrm > worst_cross:
                    worst_cross = nrm
                    worst_pair = [i, j, u, v]
    # trace closure of rho
    sum_res = frame_eq
    out = {
        "residual_metric_independent": max(sum_res, worst_cross),
        "sum_residual_independent": sum_res,
        "cross_product_fro_max_independent": worst_cross,
        "worst_pair": worst_pair,
        "min_eig_rho_independent": min_eig_rho,
        "min_eig_beta_independent": min_eig_beta,
        "hermiticity_beta_max_independent": max_herm_err,
        "frame_equality_err": frame_eq,
        "Q_isometry_err": iso_err,
        "trace_rho": float(np.trace(rho).real),
        "feasible_numeric_1e-12_independent": bool(
            sum_res <= tol and worst_cross <= tol and min_eig_rho >= -tol
            and min_eig_beta >= -tol and max_herm_err <= tol),
    }
    return out, rho0, betas


def load_records():
    recs = {}
    with open(os.path.join(RUNDIR, "records_core7c.jsonl")) as f:
        for l in f:
            r = json.loads(l)
            if "error" in r:
                continue
            recs[(r["name"], r["r"], r["real"])] = r
    for tag in ["core7r", "cal56quick", "cal56", "realfix"]:
        p = os.path.join(RUNDIR, "records_%s.jsonl" % tag)
        if not os.path.exists(p):
            continue
        with open(p) as f:
            for l in f:
                r = json.loads(l)
                if "error" in r:
                    continue
                recs[(r["name"], r["r"], r["real"])] = r
    # drop smoke duplicates
    out = []
    with open(os.path.join(RUNDIR, "records_smoke.jsonl")) as f:
        for l in f:
            r = json.loads(l)
            if "error" in r:
                continue
            key = (r["name"], r["r"], r["real"])
            if key not in recs:
                recs[key] = r
    for key, r in recs.items():
        out.append(r)
    return out


def summarize(r):
    v = r["verify"]
    return {
        "name": r["name"],
        "group": r.get("group"),
        "r": int(r["r"]),
        "real": bool(r["real"]),
        "seed_type": r.get("seed_spec", {}).get("type"),
        "seed_spec": r.get("seed_spec"),
        "Fo": float(r["Fo_fn"]),
        "Fo0": float(r.get("Fo0", r["Fo_fn"])),
        "residual_metric": float(v["residual_metric"]),
        "cross_product_fro_max": float(v["cross_product_fro_max"]),
        "sum_residual": float(v["sum_residual"]),
        "min_eig_rho": float(v["min_eig_rho"]),
        "min_eig_beta": float(v["min_eig_beta"]),
        "nit": int(r["nit"]),
        "status": int(r["status"]),
        "grad_norm_inf": float(r.get("grad_norm_inf", float("nan"))),
        "lam": [float(x) for x in r["lam"]],
        "feasible_numeric_1e-12": bool(v["feasible_numeric_1e-12"]),
    }


def main():
    os.makedirs(BESTDIR, exist_ok=True)
    recs = load_records()
    print("loaded", len(recs), "unique records")
    groups = sorted(set(r.get("group") for r in recs if r.get("group")))
    leader = {
        "agent": "qd-p2-w06",
        "pod": "pod2_quantum_lower",
        "assignment": "d=7 unrestricted rank-one projective frame search",
        "generated_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "ansatz": "rank-one-per-site projective frame: beta_i^u = w_i^u (w_i^u)^H, W_i = Q_i diag(lam), Q_i^H Q_i = I_r, sum lam^2 = 1, rho = diag(lam^2); Fo = 2 sum_{i<j} ||M o (W_i W_j^H)||_F^2",
        "restriction_note": "rank-one-per-site is a strict restriction of unrestricted PSD beta ensembles; general beta_i^u may have rank > 1. No exact feasibility / <1e-12 survivor.",
        "threshold": "only all residuals < 1e-12 could be a numerical witness; exact lift to Q(zeta7) required separately",
        "n_unique_runs": len(recs),
        "groups": {},
    }
    # ---- per-group leaderboards ----
    for g in groups:
        sub = [r for r in recs if r.get("group") == g]
        S = [summarize(r) for r in sub]
        by_Fo = sorted(S, key=lambda x: x["Fo"])
        by_res = sorted(S, key=lambda x: (x["residual_metric"], x["Fo"]))
        fams = {}
        for x in S:
            fams.setdefault(str(x["seed_type"]), []).append(x)
        fam_sum = {}
        for fam, xs in sorted(fams.items()):
            bf = min(xs, key=lambda x: x["Fo"])
            br = min(xs, key=lambda x: (x["residual_metric"], x["Fo"]))
            fam_sum[fam] = {
                "n": len(xs),
                "best_Fo": bf["Fo"], "best_Fo_name": bf["name"],
                "best_residual": br["residual_metric"],
                "best_residual_name": br["name"],
                "best_residual_Fo": br["Fo"],
            }
        leader["groups"][g] = {
            "r": int(sub[0]["r"]),
            "real": bool(sub[0]["real"]),
            "n_runs": len(S),
            "best_by_Fo": by_Fo[:5],
            "best_by_residual": by_res[:5],
            "by_seed_family": fam_sum,
            "n_feasible_numeric_1e-12": sum(1 for x in S if x["feasible_numeric_1e-12"]),
        }
        print("\n== %s (r=%d real=%s n=%d)" % (g, sub[0]["r"], sub[0]["real"], len(S)))
        print("  best Fo:", ["%s %.9g resid %.3e" % (x["name"], x["Fo"], x["residual_metric"]) for x in by_Fo[:3]])
        print("  best res:", ["%s %.4e Fo %.5g" % (x["name"], x["residual_metric"], x["Fo"]) for x in by_res[:3]])

    # ---- independent re-verification of top candidates per group ----
    audit_dir = os.path.join(OUT, "audit")
    os.makedirs(audit_dir, exist_ok=True)
    audit_records = []
    best_arrays = []
    for g in groups:
        sub = [r for r in recs if r.get("group") == g]
        S = [summarize(r) for r in sub]
        by_Fo = sorted(S, key=lambda x: x["Fo"])
        by_res = sorted(S, key=lambda x: (x["residual_metric"], x["Fo"]))
        picks = {}
        for tag, x in [("best_Fo", by_Fo[0]), ("best_residual", by_res[0]),
                       ("second_Fo", by_Fo[1] if len(by_Fo) > 1 else None),
                       ("second_residual", by_res[1] if len(by_res) > 1 else None)]:
            if x is None:
                continue
            picks[tag] = x
        for tag, x in picks.items():
            name = x["name"]
            arrp = os.path.join(ARRDIR, name + ".npz")
            z = np.load(arrp)
            Q = z["Q"]
            lam = np.asarray(z["lam"], dtype=np.float64)
            ind, rho, betas = independent_audit(Q, lam)
            W = Q * lam[None, None, :]
            ver = c7sq.verify_ensemble(rho, betas, tol=1e-12)
            Fo_check = c7sq.rank_one_objective(W)
            rec = {
                "group": g, "pick": tag, "name": name,
                "source_array": arrp,
                "array_sha256": sha256_file(arrp),
                "recorded": x,
                "independent": ind,
                "c7sq_verify_ensemble": ver,
                "Fo_c7sq_rank_one_objective": float(Fo_check),
                "Fo_recorded": x["Fo"],
                "agreement_Fo_vs_recorded": abs(Fo_check - x["Fo"]),
                "agreement_residual_vs_recorded": abs(
                    ind["residual_metric_independent"] - x["residual_metric"]),
            }
            audit_records.append(rec)
            print("  AUDIT %-8s %-10s %-32s resid=%.4e cross=%.4e sum=%.2e mineig=%.2e Fo=%.9g agree=%.1e/%.1e"
                  % (g, tag, name, ind["residual_metric_independent"],
                     ind["cross_product_fro_max_independent"],
                     ind["sum_residual_independent"], ind["min_eig_beta_independent"],
                     Fo_check, rec["agreement_Fo_vs_recorded"],
                     rec["agreement_residual_vs_recorded"]))
            # save best arrays for best_Fo and best_residual
            if tag in ("best_Fo", "best_residual"):
                label = "%s_%s" % (tag, g)
                meta = {
                    "agent": "qd-p2-w06", "group": g, "pick": tag,
                    "source_run": name, "r": int(x["r"]), "real": bool(x["real"]),
                    "Fo": float(Fo_check),
                    "residual_metric": float(ver["residual_metric"]),
                    "cross_product_fro_max": float(ver["cross_product_fro_max"]),
                    "sum_residual": float(ver["sum_residual"]),
                    "min_eig_rho": float(ver["min_eig_rho"]),
                    "min_eig_beta": float(ver["min_eig_beta"]),
                    "feasible_numeric_1e-12": bool(ver["feasible_numeric_1e-12"]),
                    "restriction": "rank-one-per-site projective frame (not an exact witness)",
                }
                man = c7sq.save_candidate(BESTDIR, rho, betas, meta=meta,
                                          prefix=label)
                qlam_path = os.path.join(BESTDIR, label + "_Qlam.npz")
                np.savez_compressed(qlam_path, Q=Q, lam=lam, W=W)
                entry = {
                    "label": label, "group": g, "pick": tag, "source_run": name,
                    "rho_betas_npz": os.path.join(BESTDIR, label + ".npz"),
                    "rho_betas_manifest": os.path.join(BESTDIR, label + ".manifest.json"),
                    "Qlam_npz": qlam_path,
                    "rho_betas_sha256": sha256_file(os.path.join(BESTDIR, label + ".npz")),
                    "Qlam_sha256": sha256_file(qlam_path),
                    "Fo": float(Fo_check),
                    "residual_metric": float(ver["residual_metric"]),
                    "cross_product_fro_max": float(ver["cross_product_fro_max"]),
                    "sum_residual": float(ver["sum_residual"]),
                    "min_eig_rho": float(ver["min_eig_rho"]),
                    "min_eig_beta": float(ver["min_eig_beta"]),
                    "feasible_numeric_1e-12": bool(ver["feasible_numeric_1e-12"]),
                    "manifest": man,
                }
                best_arrays.append(entry)

    # re-verify saved arrays from disk (round trip)
    for e in best_arrays:
        z = np.load(e["rho_betas_npz"])
        ver = c7sq.verify_ensemble(z["rho"], z["betas"], tol=1e-12)
        e["roundtrip_verify"] = {
            "residual_metric": float(ver["residual_metric"]),
            "cross_product_fro_max": float(ver["cross_product_fro_max"]),
            "sum_residual": float(ver["sum_residual"]),
            "min_eig_rho": float(ver["min_eig_rho"]),
            "min_eig_beta": float(ver["min_eig_beta"]),
            "feasible_numeric_1e-12": bool(ver["feasible_numeric_1e-12"]),
        }
        e["roundtrip_matches_audit"] = bool(
            abs(e["roundtrip_verify"]["residual_metric"] - e["residual_metric"]) <= 1e-15)

    # ---- structural notes on d=7 complex best-Fo candidate ----
    struct = {}
    try:
        name = leader["groups"]["d7_complex"]["best_by_Fo"][0]["name"]
        z = np.load(os.path.join(ARRDIR, name + ".npz"))
        Q = z["Q"]; lam = np.asarray(z["lam"], dtype=np.float64)
        W = Q * lam[None, None, :]
        p = np.sum(np.abs(W) ** 2, axis=2)
        active = p > 1e-8
        active_vertices = [int(u) for u in range(NV) if p[:, u].sum() > 1e-8]
        conf_pairs = []
        for a in range(len(active_vertices)):
            for b in range(a + 1, len(active_vertices)):
                u, v = active_vertices[a], active_vertices[b]
                if M[u, v] > 0:
                    conf_pairs.append([VERT[u], VERT[v]])
        # diag vs off-diagonal Fo contributions
        diag_part = 0.0
        off_part = 0.0
        for i in range(11):
            for j in range(i + 1, 11):
                K = M * (W[i] @ W[j].conj().T)
                diag_part += 2.0 * float(np.sum(np.abs(np.diag(K)) ** 2))
                off_part += 2.0 * float(
                    np.sum(np.abs(K) ** 2) - np.sum(np.abs(np.diag(K)) ** 2))
        struct = {
            "candidate": name,
            "Fo": float(c7sq.rank_one_objective(W)),
            "Fo_vs_8_over_49": float(c7sq.rank_one_objective(W) - 8.0 / 49.0),
            "lam_max_dev_from_1_over_sqrt7": float(np.max(np.abs(lam - 1 / np.sqrt(7)))),
            "row_weight_min_nonzero": float(p[p > 1e-8].min()),
            "row_weight_max": float(p.max()),
            "n_active_message_vertex_pairs": int(active.sum()),
            "support_size_per_message": [int(x) for x in active.sum(axis=1)],
            "n_active_vertices": len(active_vertices),
            "active_vertices": [list(VERT[u]) for u in active_vertices],
            "active_messages_per_vertex": {
                str(list(VERT[u])): [int(i) for i in np.where(p[:, u] > 1e-8)[0]]
                for u in active_vertices
            },
            "n_confusable_pairs_among_active_vertices": len(conf_pairs),
            "confusable_active_vertex_pairs": conf_pairs,
            "Fo_same_vertex_part": float(diag_part),
            "Fo_off_vertex_part": float(off_part),
            "note": "Fo minimum equals 8/49 = 0.163265306122... at uniform lam=1/sqrt(7); support is sparse (77 active message-vertex pairs, each message on 7 vertices, 3 vertices with 7 active messages + 7 vertices with 8 active messages + small leakage on 4 vertices).",
        }
        print("\nSTRUCT:", json.dumps({k: struct[k] for k in ["Fo", "Fo_vs_8_over_49",
              "n_active_message_vertex_pairs", "support_size_per_message",
              "n_active_vertices", "n_confusable_pairs_among_active_vertices",
              "Fo_same_vertex_part", "Fo_off_vertex_part"]}, indent=1))
    except Exception as e:
        struct = {"error": repr(e)}

    leader["independent_audit"] = audit_records
    leader["best_arrays"] = best_arrays
    leader["structural_notes_best_Fo_d7_complex"] = struct
    leader["verification_method"] = (
        "Fresh process loads saved Q,lam npz; W=Q*diag(lam); independent direct "
        "loop over all 441 confusable ordered pairs (u,v) and all 55 message pairs "
        "computes sum residual, max ||beta_i^u beta_j^v||_F, min eigenvalues; "
        "cross-checked against PRIOR/common/c7sq.verify_ensemble and "
        "c7sq.rank_one_objective. Saved best arrays round-trip reloaded and re-verified.")

    with open(os.path.join(OUT, "leaderboard.json"), "w") as f:
        json.dump(leader, f, indent=2)
    with open(os.path.join(OUT, "best_arrays_summary.json"), "w") as f:
        json.dump({"best_arrays": best_arrays, "structural_notes": struct}, f, indent=2)
    with open(os.path.join(audit_dir, "independent_audit.json"), "w") as f:
        json.dump(audit_records, f, indent=2)
    print("\nwrote outputs/leaderboard.json, outputs/audit/independent_audit.json,")
    print("      outputs/best_arrays_summary.json,", len(best_arrays), "best array pairs")


if __name__ == "__main__":
    main()
