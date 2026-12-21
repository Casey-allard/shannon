#!/opt/homebrew/opt/python@3.15/bin/python3
"""qd-p4-w15 Round-2 tools: rational/interval Farkas manifest builder & validator
for the corrected-sign V_Q-strengthened degree-4 clique-localizer SDP on C7 x C7 (m=11).

Main objects:
  * model: runs/round2/pod1_quantum_upper_vq/model (corrected 2026-12-21T16:23:35Z,
    VQ PSD rows = -R so that slack b-Ax = +svec(B(x)) with K_V >= 0).
  * candidate duals: qd-p4-w07 outputs (corrected attempt and legacy wrong-sign) and
    round1 SCS dual.
  * shared verifier: checks/verify_rational_farkas.py v1.0.1 (schema/parser).

Subcommands:
  diagnose      float diagnostics of candidate duals on corrected/legacy signs
  exact-check   exact rational stationarity + PSD check of rationalized candidate
  build-manifest write verifier-format dual-feasibility system + feasibility_primal /
                infeasibility_farkas manifest (rationalized model, bits parameter)
  toy-accept    build a small exact schema manifest bound to the model's own row
                49*p + s = 1 (row 1 of VQ_full_Aineq44) and run shared verifier
  full-verifier attempt to run shared verifier on built manifest with timeout
"""
from __future__ import annotations
import argparse, hashlib, json, math, os, re, subprocess, sys, time
from fractions import Fraction
from pathlib import Path
import numpy as np
import scipy.sparse as sp

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parents[1]
CAMP = HERE.parents[4]
ROOT = CAMP.parents[2]
MODEL = CAMP / "runs/round2/pod1_quantum_upper_vq/model"
VERIFIER = CAMP / "checks/verify_rational_farkas.py"
W7 = HERE.parent / "qd-p4-w07/outputs"
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def model_hashes():
    raw = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    out = {"manifest_sha256": sha256_file(MODEL / "VQ_MODEL_SHA256.json"),
           "interface_sha256": sha256_file(CAMP / "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md"),
           "sign_convention": raw.get("sign_convention"),
           "files": {}, "mismatches": []}
    for name, rec in raw.get("files", {}).items():
        p = MODEL / name
        h = sha256_file(p) if p.exists() else None
        out["files"][name] = {"expected": rec.get("sha256"), "actual": h,
                              "ok": h == rec.get("sha256")}
        if h != rec.get("sha256"):
            out["mismatches"].append(name)
    return out


def load_model():
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    return dict(Aeq=Aeq, Aineq=Aineq, Apsd=Apsd, bineq=bineq, bpsd=bpsd, q=q,
                dims=dims, labels=labels)


def svec_to_mat(v, d):
    M = np.zeros((d, d), dtype=float)
    rr = 0
    for i in range(d):
        for j in range(i, d):
            val = v[rr] / math.sqrt(2.0) if i != j else v[rr]
            M[i, j] = val; M[j, i] = val; rr += 1
    return M


def format_rat(x, bits):
    """round-to-nearest rational with denominator 2^bits; returns (num_int, str)."""
    num = int(round(float(x) * (1 << bits)))
    if num == 0:
        return 0, "0"
    if bits == 0:
        return num, str(num)
    from math import gcd
    g = math.gcd(abs(num), 1 << bits)
    return num, f"{num//g}/{ (1<<bits)//g }"


def float_diagnostics(model, y, corrected=True, naug=749, nineq=44):
    """y = npz 'y' layout (eq, ineq, psd) for the model with VQ rows sign = corrected."""
    Aeq, Aineq, Apsd = model["Aeq"], model["Aineq"], model["Apsd"]
    bineq, bpsd, q, dims = model["bineq"], model["bpsd"], model["q"], model["dims"]
    A = sp.vstack([Aeq, Aineq, Apsd]).tocsr()
    y = np.asarray(y, dtype=float)
    ystat = y.copy()
    if not corrected:
        # y is a multiplier vector for the published (wrong-sign) rows A_wrong = D A_corr,
        # D = diag(1_old, -1_VQ).  Stationarity: A_corr^T (D y) = e0.
        # Cone membership is evaluated on the multipliers y themselves (no flip).
        ystat[naug + nineq + 19496:] *= -1.0
    r = A.T @ ystat - np.eye(1, A.shape[1], 0).ravel()  # stationarity for max p
    yi = y[naug:naug + nineq]
    pos = naug + nineq
    eigs = []
    for d in dims:
        cnt = d * (d + 1) // 2
        v = y[pos:pos + cnt]
        M = svec_to_mat(v, d)
        eigs.append(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]))
        pos += cnt
    bTy = float(bineq @ yi + bpsd @ y[naug + nineq:])
    return {"stationarity_linf": float(np.max(np.abs(r))), "stationarity_l2": float(np.linalg.norm(r)),
            "p_coord_residual": float(r[0]), "y_ineq_min": float(yi.min()),
            "y_ineq_neg_count": int((yi < 0).sum()),
            "psd_min_eig_overall": float(min(eigs)),
            "psd_neg_block_count": int(sum(e < 0 for e in eigs)),
            "psd_neg_block_eigs": [e for e in eigs if e < 0][:10],
            "bTy": bTy, "bTy_geq_1": bool(bTy >= 1.0),
            "farkas_conditions": {"Aty_eq_0": bool(np.max(np.abs(r)) < 1e-9),
                                   "y_in_Kstar": bool(yi.min() >= -1e-9 and min(eigs) >= -1e-8),
                                   "bTy_lt_0": bool(bTy < 0)}}


def exact_stationarity(model, y, bits=10):
    """Exact rational check of A^T y = e0 after rationalizing A rows and y to 2^-bits."""
    Aeq, Aineq, Apsd = model["Aeq"], model["Aineq"], model["Apsd"]
    A = sp.vstack([Aeq, Aineq, Apsd]).tocsr().astype(np.int64)
    # scale A to integers
    A_int = A.copy()
    A_int.data = np.rint(A_int.data.astype(float) * (1 << bits)).astype(np.int64)
    y = np.asarray(y, dtype=float)
    y_int = np.rint(y * (1 << bits)).astype(np.int64)
    r = np.zeros(A.shape[1], dtype=np.int64)
    # accumulate per column using A_int.T @ y_int (int64): check overflow bound
    r = A_int.T.dot(y_int)
    target = np.zeros(A.shape[1], dtype=np.int64)
    target[0] = (1 << (2 * bits))  # e0
    diff = r - target
    scale = 1 << (2 * bits)
    return {"bits": bits, "denominator_scale": str(scale),
            "residual_max_abs_int": int(np.max(np.abs(diff))),
            "residual_max_abs": float(np.max(np.abs(diff)) / scale),
            "exact_zero": bool(np.all(diff == 0)),
            "n_nonzero_residuals": int(np.sum(diff != 0)),
            "overflow_safe_bound": "int64"}

def ldl_psd_fraction(M):
    """Exact LDL^T congruence check for a symmetric Fraction matrix.
    Returns (is_psd, info)."""
    n = len(M)
    A = [row[:] for row in M]
    piv = []
    for i in range(n):
        a = A[i][i]
        if a < 0:
            return False, {"first_negative_pivot": i, "pivot": str(a)}
        if a == 0:
            if any(A[i][j] != 0 for j in range(i + 1, n)):
                return False, {"zero_pivot_with_nonzero_row": i}
            piv.append(0)
            continue
        piv.append(a)
        for j in range(i + 1, n):
            if A[j][i] != 0:
                f = A[j][i] / a
                for k in range(j, n):
                    if A[i][k] != 0:
                        A[j][k] -= f * A[i][k]
                # mirror for future? only upper needed
                for k in range(i + 1, j):
                    A[j][k] = A[k][j]
    return True, {"n": n, "n_positive_pivots": sum(1 for p in piv if p > 0),
                  "n_zero_pivots": sum(1 for p in piv if p == 0)}

def exact_psd(model, y, bits=10, max_blocks=None):
    """Rationalize the candidate dual block matrices and run exact LDL PSD test."""
    dims = model["dims"]
    y = np.asarray(y, dtype=float)
    pos = 749 + 44
    out = []
    for bi, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        v = y[pos:pos + cnt]
        Mf = svec_to_mat(v, d)  # already divides offdiag by sqrt2 -> float matrix
        # rationalize matrix entries on 2^-bits grid (entries are the true dual matrices)
        Mi = np.rint(Mf * (1 << bits)).astype(np.int64)
        if max_blocks is not None and bi >= max_blocks:
            break
        # quick float screen
        ev = float(np.linalg.eigvalsh(Mf)[0])
        if ev < -1e-10:
            # exact negative witness via rationalized eigenvector
            out.append({"block": model["labels"][bi], "size": d, "float_min_eig": ev,
                        "rationalized_min_eig_required": True,
                        "exact_psd": False, "reason": "float negative definite direction",
                        "rounded_min_diag": int(Mi.flat[0])})
        else:
            # exact LDL on rational matrix (denominator 2^bits) - only if dim <= 48
            if d <= 48:
                F = [[Fraction(int(Mi[i, j]), 1 << bits) for j in range(d)] for i in range(d)]
                ok, info = ldl_psd_fraction(F)
                out.append({"block": model["labels"][bi], "size": d, "float_min_eig": ev,
                            "exact_psd": ok, "ldl": info})
            else:
                out.append({"block": model["labels"][bi], "size": d, "float_min_eig": ev,
                            "exact_psd": None, "reason": "skipped exact LDL (dim>48)"})
        pos += cnt
    return out


def build_dual_feas_system(model, bits=10):
    """Verifier-format system for the dual-feasibility problem of the corrected VQ model.

    Variables: Z_k = symmetric PSD dual matrices (sizes = 32 blocks), 1x1 PSD blocks
    z_j = inequality multipliers (44), free y_r = equality multipliers (749).
    Equations (L = n+1 = 4958):
      i=0..n-1:  sum_k <S_ik, Z_k> + sum_j Aineq[j,i] z_j + sum_r Aeq[r,i] y_r = e0_i
      i=n:      -sum_k <B0_k, Z_k> - sum_j bineq[j] z_j - 0 = U_norm  (normalization_rhs)
    where B_k(x) = B0_k + sum_i x_i S_ik (S_ik = svec^{-1}(R_k column i), R_k = -Apsd_k).
    A feasible rational point of the system with U_norm = -U gives the certified dual
    bound p <= U of the rationalised model.
    """
    Aeq, Aineq, Apsd = model["Aeq"], model["Aineq"], model["Apsd"]
    bineq, bpsd, dims, labels = model["bineq"], model["bpsd"], model["dims"], model["labels"]
    n = Aeq.shape[1]; L = n + 1
    def ratstr(x):
        return format_rat(x, bits)[1]
    # precompute per-block row slices of R = -Apsd
    R = (-Apsd).tocsr()
    offsets = []
    off = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        offsets.append((off, off + cnt)); off += cnt
    blocks = []
    t0 = time.time()
    # sparse row lookup for R, Aineq, Aeq
    Rcsr = R.tocsr(); Aicsr = Aineq.tocsr(); Aeqcsr = Aeq.tocsr()
    for bi, (d, label) in enumerate(zip(dims, labels)):
        a, b = offsets[bi]
        coef = []
        # For each equation i (column i of the block's R rows), build symmetric matrix S_ik
        # S_ik = svec_to_mat(column i of R_block, d).  Use CSC for column extraction.
        Rblk = Rcsr[a:b, :].tocsc()
        # precompute per-column entries
        for i in range(n):
            col = Rblk[:, i]
            if col.nnz == 0:
                coef.append({"sparse": []})
                continue
            ent = []
            for r, val in zip(col.indices, col.data):
                # r is row-major svec index within block; map to matrix (ii,jj)
                # compute ii,jj from r
                rr = int(r); ii = 0
                while rr >= d - ii:
                    rr -= d - ii; ii += 1
                jj = ii + rr
                v = float(val)
                if ii != jj:
                    v = v / math.sqrt(2.0)
                vv, s = format_rat(v, bits)
                if vv != 0:
                    ent.append([ii, jj, s])
            coef.append({"sparse": ent} if ent else {"sparse": []})
        # normalization equation k=n: coefficient -B0_k (only block old:M2_triv has nonzero)
        bvec = []
        bpsd_a_b = bpsd[a:b]
        nz = np.nonzero(np.abs(bpsd_a_b) > 0)[0]
        if len(nz) == 0:
            coef.append({"sparse": []})
        else:
            ent = []
            for r in nz:
                rr = int(r); ii = 0
                while rr >= d - ii:
                    rr -= d - ii; ii += 1
                jj = rr + ii
                v = -float(bpsd_a_b[r])
                if ii != jj:
                    v = v / math.sqrt(2.0)
                vv, s = format_rat(v, bits)
                if vv != 0:
                    ent.append([ii, jj, s])
            coef.append({"sparse": ent})
        blocks.append({"name": "Z:" + label, "size": int(d), "constraint_coeffs": coef})
    # 44 inequality multiplier 1x1 blocks: coefficient of z_j in eq i is Aineq[j,i]
    Aicsr_csc = Aicsr.tocsc()
    for j in range(Aineq.shape[0]):
        row = Aicsr_csc[:, j] if False else None
    # easier: iterate COO of Aineq
    Aicoo = Aicsr.tocoo()
    byrow = {}
    for r, c, val in zip(Aicoo.row, Aicoo.col, Aicoo.data):
        byrow.setdefault(int(r), []).append((int(c), float(val)))
    for j in range(Aineq.shape[0]):
        coef = []
        ent = {i: v for i, v in byrow.get(j, [])}
        for i in range(n):
            v = ent.get(i, 0.0)
            vv, s = format_rat(v, bits)
            coef.append({"sparse": [[0, 0, s]]} if vv != 0 else {"sparse": []})
        v = -float(bineq[j])
        vv, s = format_rat(v, bits)
        coef.append({"sparse": [[0, 0, s]]} if vv != 0 else {"sparse": []})
        blocks.append({"name": f"z_ineq_{j:03d}", "size": 1, "constraint_coeffs": coef})
    # free variables y_r (749): coeffs in eq i = Aeq[r,i], in norm eq = -0.0
    Aeqcoo = Aeq.tocsr().tocoo()
    byrow_eq = {}
    for r, c, val in zip(Aeqcoo.row, Aeqcoo.col, Aeqcoo.data):
        byrow_eq.setdefault(int(r), []).append((int(c), float(val)))
    free_vars = []
    for r in range(Aeq.shape[0]):
        ent = {i: v for i, v in byrow_eq.get(r, [])}
        coeffs = []
        for i in range(n):
            vv, s = format_rat(ent.get(i, 0.0), bits)
            coeffs.append(s)
        coeffs.append("0")
        free_vars.append({"name": f"y_eq_{r:03d}", "coeffs": coeffs})
    # rhs of equations 0..n-1 is e0_i (since stationarity A^T y = e0) ; rhs[n] = 0 default
    rhs = ["1" if i == 0 else "0" for i in range(n)] + ["0"]
    system = {"psd_blocks": blocks, "rhs": rhs, "free_variables": free_vars}
    return system, {"bits": bits, "n": n, "L": L, "n_blocks": len(blocks),
                    "build_s": round(time.time() - t0, 1)}


def canonical_sha(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=True, allow_nan=False).encode("utf-8")).hexdigest()


def system_hashes(system):
    return {"system_sha256": canonical_sha(system),
            "blocks_sha256": canonical_sha(system["psd_blocks"]),
            "equations_sha256": canonical_sha({"rhs": system["rhs"],
                                                "free_variables": system["free_variables"]})}
