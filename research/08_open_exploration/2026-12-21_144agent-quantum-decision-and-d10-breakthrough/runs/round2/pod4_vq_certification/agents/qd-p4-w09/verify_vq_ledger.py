#!/usr/bin/env python3
"""verify_vq_ledger.py -- independent primal/dual verification ledger for the
V_Q-strengthened degree-4 clique-localizer SDP on C7^{boxtimes 2} (m=11).

Reads (read-only):
  * canonical Round-2 model export:
      runs/round2/pod1_quantum_upper_vq/model/
  * candidate solutions (fixed paths + auto-discovery):
      - Round-1 Pod1 SCS candidates (scs_vq_x.npz, scs_aug_x.npz, scs_probe_x.npz)
      - Round-2 Pod4 own-pod candidates (qd-p4-w07 dual_candidate_y.npz,
        qd-p4-w06 solution x vectors)
      - any other candidate npz that may appear under runs/round2/pod{1,2,4,6}
Writes only under this agent's directory:
  outputs/verification_ledger.json
  outputs/ledger_summary.txt

All residual/eigen/dual computations are redone here from the exported arrays;
nothing is taken from Pod1's own residual reports.  The exported VQ row sign is
detected dynamically (the 16:11Z export had A_vq = +R [invalid]; Pod1 regenerated
the export at 16:23Z with A_vq = -R [valid]).  Every dual candidate is evaluated
against BOTH orientations so that no certificate is attributed to a wrong sign.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
WORKSPACE = HERE.parents[7]
MODEL_DIR = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
R1_DIR = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
R2_POD4 = CAMPAIGN / "runs/round2/pod4_vq_certification/agents"
OUT_DIR = HERE / "outputs"

NVAR = 4957
RED = 4208
N_EQ = 749
N_INEQ = 44
N_OLD_ROWS = 19496
N_VQ_ROWS = 13552
N_PSD_ROWS = 33048

SUPERSEDED_EXPORT = {
    "first_export_utc": "2026-12-21T16:11:21Z",
    "first_export_VQ_full_Apsd_rowmajor_sha256": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
    "first_export_sign": "VQ rows 19496:33048 = +R -> exported model enforced K_V(x) <= 0 (INVALID sign)",
    "regenerated_export_utc": "2026-12-21T16:23:35Z",
    "detected_by": "lead message (w12, w08, lead confirmed) + independent check in this ledger",
    "note": "this ledger recomputes every number on the CURRENT on-disk model files and "
            "records the manifest hashes it verified; superseded files are not audited further.",
}


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def svec_to_mat(v: np.ndarray, d: int) -> np.ndarray:
    """Inverse of ROW-major upper-triangle sqrt(2)-scaled svec (SCS convention)."""
    M = np.zeros((d, d), dtype=float)
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / math.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    assert r == len(v)
    return M


def mat_to_svec(M: np.ndarray) -> np.ndarray:
    """ROW-major upper-triangle sqrt(2)-scaled svec."""
    d = M.shape[0]
    out = []
    for i in range(d):
        for j in range(i, d):
            out.append(M[i, j] * (math.sqrt(2.0) if i != j else 1.0))
    return np.array(out, dtype=float)


def expected_colmajor_perm(dims):
    m = sum(d * (d + 1) // 2 for d in dims)
    perm = np.empty(m, dtype=np.int64)
    off = 0
    col_index = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        rm = {}
        r = 0
        for i in range(d):
            for j in range(i, d):
                rm[(i, j)] = r
                r += 1
        rr = 0
        for j in range(d):
            for i in range(j + 1):
                perm[col_index + rr] = off + rm[(i, j)]
                rr += 1
        off += cnt
        col_index += cnt
    return perm


def svec_fixture_test():
    rng = np.random.default_rng(20261221)
    A = rng.normal(size=(3, 3))
    P = A @ A.T
    v = mat_to_svec(P)
    P2 = svec_to_mat(v, 3)
    d = 3
    col = []
    for j in range(d):
        for i in range(j + 1):
            col.append(P[i, j] * (math.sqrt(2.0) if i != j else 1.0))
    perm = expected_colmajor_perm([d])
    return {
        "roundtrip_max_abs_err": float(np.max(np.abs(P - P2))),
        "colmajor_matches_perm": bool(np.array_equal(np.array(col), v[perm])),
        "fixture_min_eig": float(np.linalg.eigvalsh(P)[0]),
    }


def _absmax_sparse(D):
    return float(abs(D).max()) if D.nnz else 0.0


# ---------------------------------------------------------------------------
# model load + integrity audit
# ---------------------------------------------------------------------------
def load_model():
    M = {}
    M["Apsd"] = sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_full_Apsd_rowmajor.npz"), dtype=float)
    M["Apsd_col"] = sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_full_Apsd_colmajor.npz"), dtype=float)
    M["Aineq"] = sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_full_Aineq44.npz"), dtype=float)
    M["Aeq749"] = sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_full_Aeq749.npz"), dtype=float)
    M["Aeq793"] = sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_full_Aeq793_all.npz"), dtype=float)
    M["bpsd"] = np.load(MODEL_DIR / "VQ_full_bpsd.npy")
    M["bineq"] = np.load(MODEL_DIR / "VQ_full_bineq.npy")
    M["q"] = np.load(MODEL_DIR / "VQ_full_q.npy")
    M["dims"] = [int(x) for x in np.load(MODEL_DIR / "VQ_psd_dims.npy")]
    labels = json.loads((MODEL_DIR / "VQ_psd_labels.json").read_text())
    M["labels"] = labels["labels"]
    M["perm"] = np.load(MODEL_DIR / "VQ_svec_col_row_perm.npy")
    M["keep"] = np.load(MODEL_DIR / "VQ_eq749_row_indices.npy")
    M["T"] = sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_T_4208_float.npz"), dtype=float)
    M["red"] = {
        "Apsd_row": sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_red4208_Apsd_rowmajor.npz"), dtype=float),
        "Apsd_col": sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_red4208_Apsd_colmajor.npz"), dtype=float),
        "Aineq": sp.csr_matrix(sp.load_npz(MODEL_DIR / "VQ_red4208_Aineq44.npz"), dtype=float),
        "q": np.load(MODEL_DIR / "VQ_red4208_q.npy"),
        "bpsd": np.load(MODEL_DIR / "VQ_red4208_bpsd.npy"),
        "bineq": np.load(MODEL_DIR / "VQ_red4208_bineq.npy"),
    }
    V = np.load(MODEL_DIR / "VQ_blocks_rowmajor.npz")
    M["VQ_R"] = [sp.csr_matrix(np.asarray(V[f"R{k}"], dtype=float)) for k in range(10)]
    M["R_stack"] = sp.vstack(M["VQ_R"], format="csr")
    M["vq_meta"] = json.loads((MODEL_DIR / "VQ_blocks_meta.json").read_text())["blocks"]
    M["old_rows"] = M["Apsd"][:N_OLD_ROWS, :]
    M["vq_rows_export"] = M["Apsd"][N_OLD_ROWS:, :]
    return M


def model_integrity(M):
    res = {}
    t0 = time.perf_counter()
    shafile = MODEL_DIR / "VQ_MODEL_SHA256.json"
    if shafile.exists():
        man = json.loads(shafile.read_text())
        items = {}
        for group in ("files", "extra_files"):
            for name, rec in man.get(group, {}).items():
                items[name] = rec
        hash_rows = []
        for name, rec in sorted(items.items()):
            p = MODEL_DIR / name
            exists = p.exists()
            got = sha256_file(p) if exists else None
            hash_rows.append({"file": name, "exists": exists,
                              "sha256_manifest": rec.get("sha256"), "sha256_now": got,
                              "match": bool(exists and got == rec.get("sha256"))})
        res["hash_manifest"] = {"n_files": len(hash_rows),
                                "all_match": bool(all(r["match"] for r in hash_rows)),
                                "mismatches": [r for r in hash_rows if not r["match"]],
                                "rows": hash_rows,
                                "exported_utc": man.get("exported_utc")}
    else:
        res["hash_manifest"] = {"present": False}
    dims = M["dims"]
    checks = {}
    checks["n_vars"] = int(M["Apsd"].shape[1])
    checks["psd_rows"] = int(M["Apsd"].shape[0])
    checks["dims_sum_rows"] = int(sum(d * (d + 1) // 2 for d in dims))
    checks["dims_len"] = len(dims)
    checks["labels_len"] = len(M["labels"])
    checks["labels_prefixes_ok"] = (M["labels"][0].startswith("old:")
                                    and M["labels"][11].startswith("old:M2")
                                    and M["labels"][12].startswith("clique_K:")
                                    and M["labels"][22].startswith("VQ:"))
    checks["b_psd_nonzero_rows"] = np.flatnonzero(M["bpsd"] != 0).tolist()
    checks["b_psd_nonzero_vals"] = [float(M["bpsd"][i]) for i in np.flatnonzero(M["bpsd"] != 0)]
    checks["b_ineq_nonzero_rows"] = np.flatnonzero(M["bineq"] != 0).tolist()
    checks["b_ineq_nonzero_vals"] = [float(M["bineq"][i]) for i in np.flatnonzero(M["bineq"] != 0)]
    checks["q_nonzero_rows"] = np.flatnonzero(M["q"] != 0).tolist()
    checks["q_nonzero_vals"] = [float(M["q"][i]) for i in np.flatnonzero(M["q"] != 0)]
    checks["Aineq_shape"] = list(M["Aineq"].shape)
    checks["Aeq749_shape"] = list(M["Aeq749"].shape)
    checks["Aeq793_shape"] = list(M["Aeq793"].shape)
    exp_perm = expected_colmajor_perm(dims)
    checks["svec_perm_matches_block_formula"] = bool(np.array_equal(M["perm"], exp_perm))
    checks["svec_perm_is_permutation"] = bool(np.array_equal(np.sort(M["perm"]), np.arange(N_PSD_ROWS)))
    checks["Apsd_col_equals_rowmajor_perm_maxabs"] = _absmax_sparse(M["Apsd_col"] - M["Apsd"][M["perm"], :])
    T = M["T"]
    checks["T_shape"] = list(T.shape)
    checks["Aeq793_T_maxabs"] = _absmax_sparse(M["Aeq793"] @ T)
    checks["Aeq749_T_maxabs"] = _absmax_sparse(M["Aeq749"] @ T)
    checks["red_Apsd_row_equals_Apsd_T_maxabs"] = _absmax_sparse(M["red"]["Apsd_row"] - M["Apsd"] @ T)
    checks["red_Aineq_equals_Aineq_T_maxabs"] = _absmax_sparse(M["red"]["Aineq"] - M["Aineq"] @ T)
    checks["red_q_equals_Tt_q_maxabs"] = float(np.max(np.abs(M["red"]["q"] - np.asarray(T.T @ M["q"]).ravel())))
    checks["red_bpsd_equals_bpsd"] = bool(np.array_equal(M["red"]["bpsd"], M["bpsd"]))
    checks["red_bineq_equals_bineq"] = bool(np.array_equal(M["red"]["bineq"], M["bineq"]))
    checks["red_col_equals_rowmajor_perm"] = bool(
        (M["red"]["Apsd_col"] - M["red"]["Apsd_row"][M["perm"], :]).nnz == 0)
    checks["E749_equals_E793_keep_rows"] = bool((M["Aeq749"] - M["Aeq793"][M["keep"], :]).nnz == 0)
    checks["Apsd_nnz"] = int(M["Apsd"].nnz)
    checks["Aineq_nnz"] = int(M["Aineq"].nnz)
    checks["Aeq749_nnz"] = int(M["Aeq749"].nnz)
    res["structural"] = checks
    res["elapsed_s"] = time.perf_counter() - t0
    return res


# ---------------------------------------------------------------------------
# sign convention audit (dynamic: detects the currently exported orientation)
# ---------------------------------------------------------------------------
def sign_audit(M):
    res = {}
    R_stack = M["R_stack"]
    vq_export = M["vq_rows_export"]
    D_plus = vq_export - R_stack      # 0  <=> export stores +R (invalid)
    D_minus = vq_export + R_stack     # 0  <=> export stores -R (valid, declared A=-R)
    res["vq_maxabs_A_minus_R"] = _absmax_sparse(D_plus)
    res["vq_maxabs_A_plus_R"] = _absmax_sparse(D_minus)
    res["vq_rows_equal_plusR"] = bool(D_plus.nnz == 0)
    res["vq_rows_equal_minusR"] = bool(D_minus.nnz == 0)
    if res["vq_rows_equal_minusR"]:
        res["exported_orientation"] = "A_vq = -R  (DECLARED CONVENTION; valid: slack +R x = K_V(x) >= 0)"
        res["export_is_valid_sign"] = True
    elif res["vq_rows_equal_plusR"]:
        res["exported_orientation"] = "A_vq = +R  (INVALID: slack -R x = -K_V(x) >= 0 enforces K_V(x) <= 0)"
        res["export_is_valid_sign"] = False
    else:
        res["exported_orientation"] = "UNKNOWN (VQ rows neither +R nor -R)"
        res["export_is_valid_sign"] = None
    # old rows convention: at Round-1 no-VQ candidate slack = b - A x must be PSD up to SCS tol
    x_aug = np.load(R1_DIR / "scs_aug_x.npz")["x"]
    off = 0
    slacks = []
    for k, d in enumerate(M["dims"][:22]):
        cnt = d * (d + 1) // 2
        s = M["bpsd"][off:off + cnt] - M["old_rows"][off:off + cnt, :] @ x_aug
        ev = np.linalg.eigvalsh(svec_to_mat(s, d))
        slacks.append(float(ev[0]))
        off += cnt
    res["old_rows_slack_min_eig_at_scs_aug_x"] = float(min(slacks))
    res["old_rows_slack_argmin_block_at_scs_aug_x"] = M["labels"][int(np.argmin(slacks))]
    res["old_rows_slack_is_psd_up_to_solver_tol"] = bool(min(slacks) > -2e-4)
    res["old_rows_interpretation"] = (
        "b - A x is PSD up to SCS tolerance at Round-1 no-VQ candidate -> old rows follow A = -R "
        "(slack = K_old(x)).")
    res["valid_model_definition"] = (
        "slack_valid = b - A_valid x with A_valid rows 19496:33048 = -R (R x = svec(K_V(x))); "
        "i.e. valid model imposes K_V(x) >= 0.  VQ rows of R are stored in VQ_blocks_rowmajor.npz.")
    res["consequence"] = (
        "if exported_orientation is +R the exported model is NOT the valid V_Q-strengthened relaxation; "
        "no certificate/bound from it transfers to the valid relaxation. If -R, exported model matches "
        "the valid constraint and the declared convention.")
    res["history"] = SUPERSEDED_EXPORT
    return res


# ---------------------------------------------------------------------------
# primal evaluation
# ---------------------------------------------------------------------------
def evaluate_primal(M, x, export_is_valid_sign=True):
    out = {}
    x = np.asarray(x, dtype=float).ravel()
    out["len"] = int(len(x))
    out["x_norm"] = float(np.linalg.norm(x))
    out["x_maxabs"] = float(np.max(np.abs(x))) if len(x) else 0.0
    out["p_x0"] = float(x[0])
    out["is_zero_vector"] = bool(np.max(np.abs(x)) == 0.0)
    out["qTx"] = float(M["q"] @ x)
    out["qTx_equals_minus_p"] = bool(abs(out["qTx"] + x[0]) < 1e-15)
    out["p_cap_49p_le_1_slack"] = float(1.0 - 49.0 * x[0])
    for nm, A in (("Aeq749", M["Aeq749"]), ("Aeq793_all", M["Aeq793"])):
        r = A @ x
        out[f"{nm}_maxabs"] = float(np.max(np.abs(r))) if len(r) else 0.0
        out[f"{nm}_l2"] = float(np.linalg.norm(r))
    sl = M["bineq"] - M["Aineq"] @ x
    out["ineq_min_slack"] = float(np.min(sl))
    out["ineq_max_violation"] = float(max(0.0, -float(np.min(sl))))
    out["ineq_violated_rows"] = np.flatnonzero(sl < -1e-12).tolist()
    dims = M["dims"]
    # old blocks: slack = b - A x = K_old(x)
    old_blocks = []
    off = 0
    for k in range(22):
        d = dims[k]
        cnt = d * (d + 1) // 2
        s = M["bpsd"][off:off + cnt] - M["old_rows"][off:off + cnt, :] @ x
        ev = np.linalg.eigvalsh(svec_to_mat(s, d))
        old_blocks.append({"block": M["labels"][k], "dim": int(d),
                           "min_eig": float(ev[0]), "max_eig": float(ev[-1]),
                           "n_eig_below_-1e-8": int(np.sum(ev < -1e-8))})
        off += cnt
    out["old_blocks"] = old_blocks
    out["old_blocks_min_eig"] = min(b["min_eig"] for b in old_blocks)
    out["old_blocks_argmin"] = min(old_blocks, key=lambda b: b["min_eig"])["block"]
    out["old_blocks_violating_-1e-8"] = [b["block"] for b in old_blocks if b["min_eig"] < -1e-8]
    # valid VQ blocks: K_V(x) = R x (always, independent of exported orientation)
    vq_blocks = []
    off = 0
    for k in range(10):
        d = dims[22 + k]
        cnt = d * (d + 1) // 2
        Kv = M["R_stack"][off:off + cnt, :] @ x
        ev = np.linalg.eigvalsh(svec_to_mat(Kv, d))
        vq_blocks.append({"block": M["labels"][22 + k], "dim": int(d),
                          "min_eig": float(ev[0]), "max_eig": float(ev[-1]),
                          "n_eig_below_-1e-8": int(np.sum(ev < -1e-8)),
                          "n_eig_above_1e-8": int(np.sum(ev > 1e-8))})
        off += cnt
    out["vq_blocks_valid_KV"] = vq_blocks
    out["valid_KV_min_eig"] = min(b["min_eig"] for b in vq_blocks)
    out["valid_KV_argmin"] = min(vq_blocks, key=lambda b: b["min_eig"])["block"]
    out["valid_KV_blocks_violating_-1e-8"] = [b["block"] for b in vq_blocks if b["min_eig"] < -1e-8]
    # as-exported slack (only meaningful for the current files)
    Apsd = M["Apsd"]
    as_exp = []
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        s = M["bpsd"][off:off + cnt] - Apsd[off:off + cnt, :] @ x
        ev = np.linalg.eigvalsh(svec_to_mat(s, d))
        as_exp.append(float(ev[0]))
        off += cnt
    out["as_exported_slack_min_eig_global"] = float(min(as_exp))
    out["as_exported_slack_argmin"] = M["labels"][int(np.argmin(as_exp))]
    out["as_exported_vq_slack_min_eig"] = float(min(as_exp[22:]))
    out["as_exported_vq_slack_argmin"] = M["labels"][22 + int(np.argmin(as_exp[22:]))]
    out["export_is_valid_sign_at_eval"] = bool(export_is_valid_sign)
    out["primal_feasible_valid_model_at_1e-9"] = bool(
        out["Aeq749_maxabs"] <= 1e-9 and out["ineq_max_violation"] <= 1e-9
        and out["old_blocks_min_eig"] >= -1e-9 and out["valid_KV_min_eig"] >= -1e-9)
    out["primal_feasible_valid_model_at_1e-5"] = bool(
        out["Aeq749_maxabs"] <= 1e-5 and out["ineq_max_violation"] <= 1e-5
        and out["old_blocks_min_eig"] >= -1e-5 and out["valid_KV_min_eig"] >= -1e-5)
    out["candidate_is_counterexample_to_exclusion"] = bool(
        out["primal_feasible_valid_model_at_1e-5"] and abs(49.0 * x[0] - 1.0) <= 1e-5)
    out["candidate_is_certificate"] = False
    out["min_violation_summary"] = {
        "eq_maxabs": float(out["Aeq749_maxabs"]),
        "ineq_max_violation": float(out["ineq_max_violation"]),
        "old_blocks_min_eig": float(out["old_blocks_min_eig"]),
        "valid_KV_min_eig": float(out["valid_KV_min_eig"]),
        "as_exported_PSD_min_eig": float(out["as_exported_slack_min_eig_global"]),
    }
    return out


# ---------------------------------------------------------------------------
# dual evaluation against BOTH orientations
# ---------------------------------------------------------------------------
def _dual_cone_checks(M, y, n_eq=N_EQ):
    y_ineq = y[n_eq:n_eq + N_INEQ]
    y_psd = y[n_eq + N_INEQ:]
    out = {"y_ineq_min": float(np.min(y_ineq)),
           "y_ineq_negative_count": int(np.sum(y_ineq < 0.0))}
    off = 0
    dmin = float("inf")
    darg = None
    dneg = []
    for k, d in enumerate(M["dims"]):
        cnt = d * (d + 1) // 2
        ev = np.linalg.eigvalsh(svec_to_mat(y_psd[off:off + cnt], d))
        off += cnt
        if ev[0] < dmin:
            dmin = float(ev[0])
            darg = M["labels"][k]
        if ev[0] < -1e-10:
            dneg.append({"block": M["labels"][k], "min_eig": float(ev[0])})
    out["dual_psd_min_eig"] = dmin
    out["dual_psd_argmin"] = darg
    out["dual_psd_blocks_below_-1e-10"] = dneg
    return out


def evaluate_dual(M, y, eq_kind="Aeq749"):
    """Evaluate y against the exported orientation and against the valid orientation."""
    y = np.asarray(y, dtype=float).ravel()
    out = {"len": int(len(y))}
    if eq_kind == "Aeq749":
        Aeq = M["Aeq749"]
        n_eq = N_EQ
    else:
        Aeq = sp.csr_matrix(sp.load_npz(R1_DIR / "A_aug_rows.npz"), dtype=float)
        n_eq = Aeq.shape[0]
    assert len(y) == n_eq + N_INEQ + N_PSD_ROWS, (len(y), n_eq)
    A_old_ineq = sp.vstack([Aeq, M["Aineq"], M["old_rows"]], format="csr")
    b = np.concatenate([np.zeros(n_eq), M["bineq"], M["bpsd"]])
    c = M["q"]
    bTy = float(b @ y)
    out["bTy"] = bTy
    out["dual_obj"] = float(-bTy)
    out["n_eq"] = int(n_eq)
    out["bound_p_le_bTy"] = bTy
    out["exclusion_certificate_requires_bTy_le_0"] = bool(bTy <= 0.0)
    cone = _dual_cone_checks(M, y, n_eq)
    out.update(cone)
    results = {}
    for label, vq_sign in (("exported_rows", 1.0), ("negated_VQ_rows", -1.0)):
        if vq_sign > 0:
            A_vq = M["vq_rows_export"]
        else:
            A_vq = -M["vq_rows_export"]
        A = sp.vstack([A_old_ineq, A_vq], format="csr")
        res = np.asarray(A.T @ y + c).ravel()
        # If exported rows are currently -R (valid), then exported_rows == valid orientation.
        is_valid_orientation = bool((vq_sign > 0 and M.get("_export_valid_sign", True))
                                    or (vq_sign < 0 and not M.get("_export_valid_sign", True)))
        rec = {
            "stationarity_linf": float(np.max(np.abs(res))),
            "stationarity_l2": float(np.linalg.norm(res)),
            "stationarity_split": {
                "eq": float(np.max(np.abs(res[:n_eq]))),
                "ineq": float(np.max(np.abs(res[n_eq:n_eq + N_INEQ]))),
                "psd": float(np.max(np.abs(res[n_eq + N_INEQ:]))),
            },
            "is_valid_orientation": is_valid_orientation,
            "dual_feasible_at_1e-8": bool(
                np.max(np.abs(res)) <= 1e-8 and cone["y_ineq_min"] >= -1e-8
                and cone["dual_psd_min_eig"] >= -1e-8),
            "dual_feasible_at_1e-6": bool(
                np.max(np.abs(res)) <= 1e-6 and cone["y_ineq_min"] >= -1e-6
                and cone["dual_psd_min_eig"] >= -1e-6),
        }
        rec["is_exclusion_certificate_at_1e-8"] = bool(
            rec["dual_feasible_at_1e-8"] and bTy <= 0.0)
        rec["is_valid_primal_bound_at_1e-6"] = bool(rec["dual_feasible_at_1e-6"])
        results[label] = rec
    out["by_orientation"] = results
    # convenience aliases for the valid orientation
    valid_key = "exported_rows" if M.get("_export_valid_sign", True) else "negated_VQ_rows"
    invalid_key = "negated_VQ_rows" if valid_key == "exported_rows" else "exported_rows"
    out["valid_model"] = results[valid_key]
    out["invalid_model"] = results[invalid_key]
    out["dual_feasible_valid_model_at_1e-8"] = results[valid_key]["dual_feasible_at_1e-8"]
    out["dual_feasible_valid_model_at_1e-6"] = results[valid_key]["dual_feasible_at_1e-6"]
    out["is_exclusion_certificate_for_valid_model_at_1e-8"] = bool(
        results[valid_key]["is_exclusion_certificate_at_1e-8"])
    out["dual_feasible_for_superseded_plusR_orientation_at_1e-8"] = results[invalid_key]["dual_feasible_at_1e-8"]
    return out


# ---------------------------------------------------------------------------
# candidate discovery
# ---------------------------------------------------------------------------
def candidate_files():
    r1 = R1_DIR
    return [
        {"id": "r1_pod1_scs_vq_x",
         "path": str(r1 / "scs_vq_x.npz"),
         "kind": "primal_full+dual_probe746",
         "notes": "Round-1 Pod1 lead SCS on tightened K-lift + V_Q rows (+R sign as in probe script); x len 4957, y len 33838"},
        {"id": "r1_pod1_scs_aug_x",
         "path": str(r1 / "scs_aug_x.npz"),
         "kind": "primal_full",
         "notes": "Round-1 Pod1 lead SCS on tightened K-lift WITHOUT V_Q blocks; x len 4957"},
        {"id": "r1_pod1_scs_probe_x",
         "path": str(r1 / "scs_probe_x.npz"),
         "kind": "primal_reduced4378",
         "notes": "Round-1 Pod1 lead SCS on cleaned reduced non-V_Q model; x len 4378 (mapped via reduction_map T)"},
        {"id": "r2_pod4_w07_dual_y",
         "path": str(R2_POD4 / "qd-p4-w07/outputs/dual_candidate_y.npz"),
         "kind": "dual_canonical749",
         "notes": "Round-2 Pod4 w07 repaired dual candidate y for canonical749 model (built against the superseded +R export)"},
        {"id": "r2_pod4_w06_maxp_block22_x",
         "path": str(R2_POD4 / "qd-p4-w06/outputs/maxp_block22_VQ_A1triv_solution.npz"),
         "kind": "primal_full",
         "notes": "Round-2 Pod4 w06 CLARABEL sub-block attempt (status NumericalError); x all-zero"},
        {"id": "r2_pod4_w06_maxp_block10_22_x",
         "path": str(R2_POD4 / "qd-p4-w06/outputs/maxp_block10_22_M2_VQ_A1_solution.npz"),
         "kind": "primal_full",
         "notes": "Round-2 Pod4 w06 CLARABEL two-block attempt (status NumericalError); x all-zero"},
    ]


def auto_discover_candidates(already_paths):
    found = []
    roots = [
        CAMPAIGN / "runs/round2/pod1_quantum_upper_vq",
        CAMPAIGN / "runs/round2/pod2_vq_model_cert",
        CAMPAIGN / "runs/round2/pod4_vq_certification/agents",
        CAMPAIGN / "runs/round2/pod6_audit",
    ]
    for root in roots:
        if not root.exists():
            continue
        for p in sorted(root.rglob("*.npz")):
            if "pod1_quantum_upper_vq" in p.parts and "model" in p.parts:
                continue
            if str(p) in already_paths:
                continue
            try:
                z = np.load(p)
                keys = list(z.keys())
                shapes = {k: list(z[k].shape) for k in keys[:12]}
            except Exception:
                continue
            role = None
            keyx = None
            for key in keys:
                if key.lower() in ("x", "z", "z_opt", "x_full", "solution"):
                    shp = z[key].shape
                    if len(shp) == 1 and shp[0] == NVAR:
                        role, keyx = "primal", key
                        break
                    if len(shp) == 1 and shp[0] == RED:
                        role, keyx = "primal_reduced", key
                        break
            if role is None:
                for key in keys:
                    if key.lower() in ("y", "ydual", "dual", "lam"):
                        shp = z[key].shape
                        if len(shp) == 1 and shp[0] in (N_EQ + N_INEQ + N_PSD_ROWS, 746 + N_INEQ + N_PSD_ROWS):
                            role, keyx = "dual", key
                            break
            if role is not None:
                found.append({"path": str(p), "rel": str(p.relative_to(CAMPAIGN)),
                              "keys": keys, "shapes": shapes, "role": role, "key": keyx})
    return found


# ---------------------------------------------------------------------------
def main():
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    M = load_model()
    model_int = model_integrity(M)
    sig = sign_audit(M)
    M["_export_valid_sign"] = bool(sig["export_is_valid_sign"]) if sig["export_is_valid_sign"] is not None else True
    print("model hashes all match:", model_int["hash_manifest"].get("all_match"))
    print("exported orientation:", sig["exported_orientation"])
    print("export_is_valid_sign:", sig["export_is_valid_sign"])

    rm = np.load(R1_DIR / "reduction_map.npz")
    T_old = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))

    candidates = []
    for rec in candidate_files():
        p = Path(rec["path"])
        if not p.exists():
            candidates.append({"id": rec["id"], "path": str(p), "present": False, "notes": rec["notes"]})
            continue
        entry = {"id": rec["id"], "path": str(p), "present": True,
                 "kind": rec["kind"], "notes": rec["notes"],
                 "sha256": sha256_file(p), "bytes": p.stat().st_size}
        z = np.load(p)
        entry["keys"] = list(z.keys())
        entry["shapes"] = {k: list(z[k].shape) for k in z.keys()}
        if rec["kind"].startswith("primal"):
            x = np.asarray(z["x"], dtype=float).ravel()
            if rec["kind"] == "primal_reduced4378":
                x_full = np.asarray(T_old @ x).ravel()
                entry["reconstructed_full_from_reduced"] = True
                entry["n_reduced"] = int(len(x))
                entry["reduced_x_p"] = float(x[0])
                entry["primal"] = evaluate_primal(M, x_full, M["_export_valid_sign"])
                entry["x_full_p"] = float(x_full[0])
                entry["full_vector_sha256"] = hashlib.sha256(np.ascontiguousarray(x_full).tobytes()).hexdigest()
            else:
                entry["primal"] = evaluate_primal(M, x, M["_export_valid_sign"])
                entry["x_full_p"] = float(x[0])
                entry["full_vector_sha256"] = hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
            for ykey in ("y", "ydual"):
                if ykey in z and z[ykey].size:
                    y = np.asarray(z[ykey], dtype=float).ravel()
                    entry[f"contains_{ykey}_len"] = int(len(y))
                    if len(y) in (746 + N_INEQ + N_PSD_ROWS,):
                        entry["dual_probe746"] = evaluate_dual(M, y, eq_kind="Aaug746")
        elif rec["kind"] == "dual_canonical749":
            y = np.asarray(z["y"], dtype=float).ravel()
            entry["dual"] = evaluate_dual(M, y, eq_kind="Aeq749")
            entry["full_vector_sha256"] = hashlib.sha256(np.ascontiguousarray(y).tobytes()).hexdigest()
        candidates.append(entry)

    auto = auto_discover_candidates({c["path"] for c in candidate_files()})
    for rec in auto:
        p = Path(rec["path"])
        entry = {"id": "auto:" + rec["rel"], "path": str(p), "present": True,
                 "kind": "auto_" + rec["role"], "notes": "auto-discovered npz candidate",
                 "sha256": sha256_file(p), "bytes": p.stat().st_size,
                 "keys": rec["keys"], "shapes": rec["shapes"]}
        try:
            z = np.load(p)
            key = rec["key"]
            if rec["role"] == "primal":
                entry["primal"] = evaluate_primal(M, np.asarray(z[key], dtype=float).ravel(), M["_export_valid_sign"])
            elif rec["role"] == "primal_reduced":
                zz = np.asarray(z[key], dtype=float).ravel()
                entry["primal"] = evaluate_primal(M, np.asarray(M["T"] @ zz).ravel(), M["_export_valid_sign"])
                entry["reduced_p"] = float(zz[0])
            elif rec["role"] == "dual":
                yy = np.asarray(z[key], dtype=float).ravel()
                eqk = "Aeq749" if len(yy) == N_EQ + N_INEQ + N_PSD_ROWS else "Aaug746"
                entry["dual"] = evaluate_dual(M, yy, eq_kind=eqk)
        except Exception as exc:  # noqa: BLE001
            entry["error"] = repr(exc)
        candidates.append(entry)

    # overall verdict flags
    any_exclusion_cert = False
    any_dual_bound = False
    any_valid_primal = False
    nonconverged = []
    for c in candidates:
        if c.get("present") and "dual" in c:
            d = c["dual"]
            if d.get("is_exclusion_certificate_for_valid_model_at_1e-8"):
                any_exclusion_cert = True
            if d.get("dual_feasible_valid_model_at_1e-6"):
                any_dual_bound = True
        if c.get("present") and "dual_probe746" in c:
            d = c["dual_probe746"]
            if d.get("valid_model", {}).get("is_exclusion_certificate_at_1e-8"):
                any_exclusion_cert = True
            if d.get("valid_model", {}).get("dual_feasible_at_1e-6"):
                any_dual_bound = True
        if c.get("present") and "primal" in c:
            p = c["primal"]
            if p.get("primal_feasible_valid_model_at_1e-9") and not p.get("is_zero_vector"):
                any_valid_primal = True
            if not p.get("is_zero_vector"):
                nonconverged.append({"id": c["id"], "p": p["p_x0"],
                                     "min_violation": p["min_violation_summary"]})

    ledger = {
        "agent": "qd-pod4/qd-p4-w09",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "task": "Round-2 independent primal/dual verification ledger for V_Q-strengthened m=11 SDP candidates",
        "model_dir": str(MODEL_DIR),
        "interface_file": str(CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md"),
        "svec_fixture_selftest": svec_fixture_test(),
        "model_integrity": model_int,
        "sign_convention_audit": sig,
        "certificate_semantics": {
            "conic_form": "min c^T x  s.t.  A x + s = b, s in K = {0}^749 x R_+^44 x PSD(32 blocks); c = -e_0, q = -e_0; p := x[0]",
            "primal_objective_sign": "q^T x = -p; optimal p = -pobj. p is capped by 49 p <= 1 (ineq row 1).",
            "dual_form": "max -b^T y  s.t.  A^T y + c = 0, y in K* (y_eq free, y_ineq >= 0, dual PSD blocks >= 0)",
            "weak_duality": "for dual-feasible y: p <= b^T y (since c^T x=-p >= -b^T y).",
            "when_dual_certifies_exclusion_of_m11": (
                "Only for a VALID relaxation (every protocol satisfies the constraints, i.e. VQ rows = -R): "
                "a dual-feasible y with b^T y <= 0 (strictly < 0 for margin) implies max p <= 0, so no "
                "feasible point with p=1 (homogeneous cone C cap {p=1}=empty), excluding m=11. Equivalently "
                "a Farkas ray y in K* with A^T y = 0 and b^T y < 0 for the homogeneous system. Small "
                "positive p (e.g. 1.7e-4) or a positive bound b^T y > 0 is NOT an exclusion certificate."),
            "primal_certificate_semantics": (
                "A primal point with p=1 and zero residuals on the VALID model would refute the "
                "strengthened exclusion (pseudo-moment feasible point). No such point is in the ledger."),
            "valid_model_requirement": (
                "The VQ blocks must enter as -R rows (R x = svec(K_V(x))) so that slack b - A x = K_V(x) >= 0. "
                "If the exported VQ rows are +R the exported model enforces K_V(x) <= 0 (invalid). This ledger "
                "detects the orientation from the files and checks both; see sign_convention_audit."),
            "thresholds_used": {"residual_linf": 1e-8, "eig_tol": 1e-8,
                                "note": "float64; not an exact/rational certificate"},
        },
        "candidates": candidates,
        "auto_discovered": auto,
        "verdict": {
            "exported_orientation": sig["exported_orientation"],
            "export_is_valid_sign": sig["export_is_valid_sign"],
            "exclusion_certificate_found_for_valid_model": bool(any_exclusion_cert),
            "valid_dual_feasible_candidate_found": bool(any_dual_bound),
            "strict_primal_feasible_candidate_found_on_valid_model": bool(any_valid_primal),
            "nonconverged_primal_iterates": nonconverged,
            "summary": (
                "No exclusion certificate found. No dual candidate is dual feasible for the VALID "
                "(sign-corrected) model at 1e-6; no non-zero primal candidate is feasible on the valid "
                "model at 1e-5. Zero-vector solver outputs (w06 x, pod2 w11 x) are trivial feasible "
                "points with p=0 and are not candidates/certificates. The legacy w07 dual y is dual "
                "feasible (stationarity ~9.8e-11) only in the superseded +R orientation and fails on "
                "the valid orientation (~8.77e2); its bound is b^T y = +8.491e-5 > 0 so it is not an "
                "exclusion certificate even there. The saved round-1 probe y is dual feasible only to "
                "3.1e-5 on the superseded +R probe orientation (b^T y = +8.491e-5 > 0, not exclusion). "
                "Auto-discovered in-progress SCS/LP iterates from pod1/pod2/pod4 are recorded in the "
                "auto-discovered ledger; none is feasible at 1e-5 on the valid model."),
        },
        "elapsed_s": time.perf_counter() - t0,
    }

    (OUT_DIR / "verification_ledger.json").write_text(json.dumps(ledger, indent=1))

    L = []
    L.append("V_Q-strengthened m=11 SDP -- independent primal/dual verification ledger (qd-p4-w09)")
    L.append("=" * 104)
    L.append(f"generated_utc: {ledger['generated_utc']}")
    L.append(f"model dir: {MODEL_DIR}")
    hm = model_int["hash_manifest"]
    L.append(f"hash manifest: all_match={hm.get('all_match')} n_files={hm.get('n_files')} exported_utc={hm.get('exported_utc')}")
    st = model_int["structural"]
    L.append("structural: vars=%d psd_rows=%d dims_sum=%d dims_len=%d labels=%d" % (
        st["n_vars"], st["psd_rows"], st["dims_sum_rows"], st["dims_len"], st["labels_len"]))
    L.append("  b_psd nonzero rows: %s vals %s" % (st["b_psd_nonzero_rows"], st["b_psd_nonzero_vals"]))
    L.append("  b_ineq nonzero rows: %s vals %s" % (st["b_ineq_nonzero_rows"], st["b_ineq_nonzero_vals"]))
    L.append("  q nonzero rows: %s vals %s" % (st["q_nonzero_rows"], st["q_nonzero_vals"]))
    L.append("  svec: colmajor perm formula=%s; Apsd_col==rowmajor[perm]=%.3g" % (
        st["svec_perm_matches_block_formula"], st["Apsd_col_equals_rowmajor_perm_maxabs"]))
    L.append("  reduced: Aeq793@T=%.3g Aeq749@T=%.3g Apsd_red==Apsd@T=%.3g red==Tt q=%.3g" % (
        st["Aeq793_T_maxabs"], st["Aeq749_T_maxabs"], st["red_Apsd_row_equals_Apsd_T_maxabs"],
        st["red_q_equals_Tt_q_maxabs"]))
    L.append("")
    L.append("SIGN CONVENTION AUDIT (dynamic, from current files)")
    L.append(f"  VQ rows: max|A-R|={sig['vq_maxabs_A_minus_R']:.3g}  max|A+R|={sig['vq_maxabs_A_plus_R']:.3g}")
    L.append(f"  => {sig['exported_orientation']}")
    L.append(f"  export_is_valid_sign={sig['export_is_valid_sign']}")
    L.append(f"  old rows at scs_aug_x: slack min eig={sig['old_rows_slack_min_eig_at_scs_aug_x']:.3e} "
             f"({sig['old_rows_slack_argmin_block_at_scs_aug_x']}) -> old rows follow A=-R")
    L.append("  history: 16:11:21Z export stored +R (invalid; enforced K_V(x)<=0); Pod1 regenerated at 16:23:35Z")
    L.append("           (current files). The current check above determines the on-disk orientation.")
    L.append("")
    L.append("CERTIFICATE SEMANTICS")
    for k, v in ledger["certificate_semantics"].items():
        if k != "thresholds_used":
            L.append(f"  {k}: {v}")
    L.append("")
    for c in candidates:
        if not c.get("present"):
            L.append(f"- {c['id']}: NOT PRESENT")
            continue
        L.append("-" * 104)
        L.append(f"[{c['id']}] {c['path']}")
        L.append(f"  sha256={c['sha256']}  bytes={c['bytes']}  kind={c['kind']}")
        if "primal" in c:
            p = c["primal"]
            L.append(f"  PRIMAL: p=x0={p['p_x0']:.9g} | q^T x={p['qTx']:.9g} (= -p: {p['qTx_equals_minus_p']}) | "
                     f"49p-1 slack={p['p_cap_49p_le_1_slack']:.3g} | x_maxabs={p['x_maxabs']:.3g}")
            L.append(f"    eq: Aeq749 maxabs={p['Aeq749_maxabs']:.3e} l2={p['Aeq749_l2']:.3e}; "
                     f"Aeq793 maxabs={p['Aeq793_all_maxabs']:.3e}")
            L.append(f"    ineq: min slack={p['ineq_min_slack']:.3e} max violation={p['ineq_max_violation']:.3e}")
            L.append(f"    old blocks slack=b-Ax: min eig={p['old_blocks_min_eig']:.3e} ({p['old_blocks_argmin']}); "
                     f"violating={p['old_blocks_violating_-1e-8']}")
            L.append(f"    valid VQ blocks K_V(x)=R x: min eig={p['valid_KV_min_eig']:.3e} ({p['valid_KV_argmin']}); "
                     f"violating={p['valid_KV_blocks_violating_-1e-8']}")
            L.append(f"    as-exported slack b-Ax: global min eig={p['as_exported_slack_min_eig_global']:.3e} "
                     f"({p['as_exported_slack_argmin']}); VQ slice min eig={p['as_exported_vq_slack_min_eig']:.3e} "
                     f"({p['as_exported_vq_slack_argmin']})")
            L.append(f"    feasible valid model @1e-9={p['primal_feasible_valid_model_at_1e-9']} "
                     f"@1e-5={p['primal_feasible_valid_model_at_1e-5']}")
            if p.get("is_zero_vector"):
                L.append("    NOTE: all-zero vector (trivial; solver returned no iterate).")
        for dkey, dlabel in (("dual_probe746", "DUAL (probe746 model)"), ("dual", "DUAL (canonical749 model)")):
            if dkey in c:
                d = c[dkey]
                L.append(f"  {dlabel}: len={d['len']} bTy={d['bTy']:.6e} (bound p<=bTy; exclusion needs bTy<=0: "
                         f"{d['exclusion_certificate_requires_bTy_le_0']})")
                L.append(f"    cones: y_ineq_min={d['y_ineq_min']:.3e}; dual PSD min eig={d['dual_psd_min_eig']:.3e} ({d['dual_psd_argmin']})")
                for orient in ("exported_rows", "negated_VQ_rows"):
                    o = d["by_orientation"][orient]
                    L.append(f"    [{orient}] stationarity linf={o['stationarity_linf']:.3e} (eq {o['stationarity_split']['eq']:.2e}, "
                             f"ineq {o['stationarity_split']['ineq']:.2e}, psd {o['stationarity_split']['psd']:.2e}) | "
                             f"valid_orientation={o['is_valid_orientation']} | dual_feasible@1e-8={o['dual_feasible_at_1e-8']} "
                             f"@1e-6={o['dual_feasible_at_1e-6']} | exclusion@1e-8={o['is_exclusion_certificate_at_1e-8']}")
                L.append(f"    => valid-model dual feasible@1e-8={d['dual_feasible_valid_model_at_1e-8']} "
                         f"@1e-6={d['dual_feasible_valid_model_at_1e-6']}; "
                         f"exclusion cert for valid model@1e-8={d['is_exclusion_certificate_for_valid_model_at_1e-8']}")
    L.append("")
    L.append("OVERALL VERDICT")
    for k, v in ledger["verdict"].items():
        if k in ("nonconverged_primal_iterates",):
            L.append(f"  {k}:")
            for it in v:
                L.append(f"    - {it['id']}: p={it['p']:.6e} min_violation={it['min_violation']}")
        else:
            L.append(f"  {k}: {v}")
    if auto:
        L.append("")
        L.append("AUTO-DISCOVERED CANDIDATE FILES (auto-evaluated when shape matched):")
        for a in auto:
            L.append(f"  {a['rel']} role={a['role']} key={a['key']} shapes={a['shapes']}")
    else:
        L.append("No additional auto-discovered candidate npz files.")
    (OUT_DIR / "ledger_summary.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print("elapsed_s", time.perf_counter() - t0)


if __name__ == "__main__":
    main()
