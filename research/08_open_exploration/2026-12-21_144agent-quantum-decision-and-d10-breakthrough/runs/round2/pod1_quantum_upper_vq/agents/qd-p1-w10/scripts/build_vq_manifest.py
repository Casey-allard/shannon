#!/usr/bin/env python3
"""build_vq_manifest.py -- Pod-1 Round-2 (qd-p1-w10) packaging for the corrected
V_Q-strengthened m=11 model into a Pod-6 `rational_farkas` manifest.

What it does
------------
1. ``--exact-model DIR`` : load the exact rational VQ model exported by
   qd-p1-w03 (``VQ_exact_rational_*``) -- 32 complex Hermitian blocks in the
   Gaussian-integer isotypic basis, 749 equality rows, 44 inequality rows,
   constant S0 (old:M2_triv top-left = 1).  The model is converted to plain real
   symmetric rational block coefficients (realification [[Re,-Im],[Im,Re]]),
   which Pod-6's rational verifier needs.
2. Build the Pod-6 exact rational system for the DUAL-FEASIBILITY encoding:
      PSD blocks  : 32 dual slacks Y_k (size d_k = realified dim), 44 1x1 blocks lambda_j
      free vars   : 749 equality multipliers y_eq (sparse coeff encoding)
      equations L : n + 1 = 4958
        i = 0..n-1 : -sum_k <S_ik, Y_k>_F + sum_j Aineq[j,i] lambda_j
                     + sum_r Aeq[r,i] y_r = 0                   (stationarity)
        i = n      : -sum_k <S0_k, Y_k>_F - sum_j bineq_j lambda_j
                     - sum_r b_eq_r y_r = -D = rhs_norm > 0     (Farkas normalisation)
   A feasible point of this system is EXACTLY a dual-feasible Farkas witness
   (y, lambda >= 0, Y_k >= 0) with stationarity A^T y = 0 and D < 0, proving the
   primal VQ model (Aeq x = 0, Aineq x <= bineq, S_k(x) >= 0) infeasible.
   Pod-6 v1.1.0 accepts this as claim_type feasibility_certificate
   (certificate.kind feasibility_primal).
3. ``--certificate CERT`` : rational dual certificate
   (y_eq in Q^749, lambda in Q^44_{>=0}, Y_k symmetric rational PSD).
   The builder re-checks EVERYTHING exactly in Fraction arithmetic (dimensions,
   lambda>=0, exact PSD of each Y_k by symmetric Gaussian elimination, exact
   stationarity residual == 0, exact D < 0) independently of Pod-6, then writes
   the manifest (claim_type feasibility_certificate only if all exact checks
   pass) and runs checks/verify_rational_farkas.py --manifest, recording the
   raw report.  Without a certificate it writes a diagnostic template only.
4. Native ``infeasibility_farkas`` encoding for small/toy models
   (``--encoding native``) to exercise the exclusion_certificate path.

Conventions (see VQ_BINDING.md)
-------------------------------
* primal model: max c^T x (c = -q, q_full = -e_0; for pure feasibility c = 0)
  s.t. Aeq x = b_eq (=0), Aineq x <= bineq, S_k(x) = S0_k + sum_i x_i S_ik >= 0
* blocks S_ik are plain symmetric rational matrices (realified from Gaussian
  integer complex Hermitian blocks); <.,.>_F is the full Frobenius inner product.
* dual: Aeq^T y + Aineq^T lambda - sum_k <Y_k, S_ik>_F = c (here 0),
  D = y^T b_eq + lambda^T bineq + sum_k <Y_k, S0_k>_F ; c^T x <= D.
  Farkas: c=0 and D<0 => infeasible.
* VQ_MODEL_INTERFACE.md erratum: lead export stores PSD rows -R, slack = +svec(B_k(x)).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np

TOOL = "build_vq_manifest.py"
VERSION = "1.0.0"
RAT_RE = re.compile(r"^[+-]?[0-9]+(/[0-9]+)?$")
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")

# 32 blocks in VQ_psd_labels.json order
VQ_LABELS = [
    "old:A1_triv", "old:A1_std", "old:A2_triv", "old:A2_std", "old:B1_triv", "old:B1_std",
    "old:B2_triv", "old:B2_std", "old:E_triv", "old:E_std", "old:M2_triv", "old:M2_std",
    "clique_K:A1_triv", "clique_K:A1_std", "clique_K:A2_triv", "clique_K:A2_std",
    "clique_K:B1_triv", "clique_K:B1_std", "clique_K:B2_triv", "clique_K:B2_std",
    "clique_K:E_triv", "clique_K:E_std",
    "VQ:A1_triv", "VQ:A1_std", "VQ:A2_triv", "VQ:A2_std", "VQ:B1_triv", "VQ:B1_std",
    "VQ:B2_triv", "VQ:B2_std", "VQ:E_triv", "VQ:E_std",
]
VQ_REAL_DIMS = [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49,
                84, 40, 24, 12, 48, 24, 48, 24, 96, 48,
                84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
# complex dims of the Gaussian-integer basis (w03 export): M2 blocks are real (50,49)
VQ_COMPLEX_DIMS = [21, 10, 6, 3, 12, 6, 12, 6, 24, 12, 50, 49,
                   42, 20, 12, 6, 24, 12, 24, 12, 48, 24,
                   42, 20, 12, 6, 24, 12, 24, 12, 48, 24]
M2_BLOCKS = (10, 11)


# ---------------------------------------------------------------------------
# strict JSON / rationals / hashing
# ---------------------------------------------------------------------------
class InputError(ValueError):
    pass


def _reject_dup(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise InputError(f"duplicate JSON key {k!r}")
        out[k] = v
    return out


def _reject_const(tok):
    raise InputError(f"non-finite JSON constant {tok!r}")


def _finite_float(tok):
    v = float(tok)
    if not math.isfinite(v):
        raise InputError(f"non-finite JSON number {tok!r}")
    return v


def loads_strict(raw: bytes):
    return json.loads(raw.decode("utf-8"), object_pairs_hook=_reject_dup,
                      parse_constant=_reject_const, parse_float=_finite_float)


def load_json(path: Path):
    raw = path.read_bytes()
    return loads_strict(raw), raw


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def canonical_sha256(obj) -> str:
    return sha256_bytes(canonical_json(obj).encode("utf-8"))


def parse_rat(v, where="rational") -> Fraction:
    if type(v) is int:
        return Fraction(v, 1)
    if type(v) is str:
        if not RAT_RE.fullmatch(v):
            raise InputError(f"{where}: invalid rational string {v!r}")
        if "/" in v:
            a, b = v.split("/", 1)
            bi = int(b)
            if bi <= 0:
                raise InputError(f"{where}: denominator must be positive: {v!r}")
            return Fraction(int(a), bi)
        return Fraction(int(v), 1)
    raise InputError(f"{where}: expected JSON int or rational string, got {type(v).__name__}")


def rat_str(v: Fraction) -> str:
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def parse_vec(v, where="vector", length=None):
    if not isinstance(v, list):
        raise InputError(f"{where}: expected list")
    if length is not None and len(v) != length:
        raise InputError(f"{where}: expected length {length}, got {len(v)}")
    return [parse_rat(x, f"{where}[{i}]") for i, x in enumerate(v)]


def parse_sym_sparse(value, d: int, where="matrix"):
    """Dense dxd symmetric rational matrix or {'sparse': [[i,j,rat],...]} (i<=j)."""
    rows = [[Fraction(0)] * d for _ in range(d)]
    if isinstance(value, dict) and "sparse" in value:
        seen = set()
        for t, ent in enumerate(value["sparse"]):
            if not isinstance(ent, list) or len(ent) != 3:
                raise InputError(f"{where}.sparse[{t}]: expected [i,j,rational]")
            i, j, val = ent
            if type(i) is not int or type(j) is not int or not (0 <= i <= j < d):
                raise InputError(f"{where}.sparse[{t}]: bad indices")
            if (i, j) in seen:
                raise InputError(f"{where}.sparse: duplicate ({i},{j})")
            seen.add((i, j))
            f = parse_rat(val, f"{where}.sparse[{t}][2]")
            rows[i][j] = f
            rows[j][i] = f
        return rows
    if isinstance(value, dict) and "diag" in value:
        diag = parse_vec(value["diag"], f"{where}.diag", length=d)
        for i in range(d):
            rows[i][i] = diag[i]
        return rows
    if not isinstance(value, list) or len(value) != d:
        raise InputError(f"{where}: expected {d}x{d} matrix")
    for i, row in enumerate(value):
        if not isinstance(row, list) or len(row) != d:
            raise InputError(f"{where}: row {i} wrong length")
        for j, x in enumerate(row):
            rows[i][j] = parse_rat(x, f"{where}[{i}][{j}]")
    for i in range(d):
        for j in range(i + 1, d):
            if rows[i][j] != rows[j][i]:
                raise InputError(f"{where}: not symmetric at ({i},{j})")
    return rows


# ---------------------------------------------------------------------------
# exact rational PSD (symmetric Gaussian elimination / Schur complement)
# ---------------------------------------------------------------------------
def symmetric_psd_evidence(matrix):
    n = len(matrix)
    A = [row[:] for row in matrix]
    pos = 0
    zero = 0
    for i in range(n):
        diag = A[i][i]
        if diag < 0:
            return False, {"failure": "negative_diagonal", "index": i, "value": rat_str(diag)}
        if diag == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False, {"failure": "zero_diagonal_nonzero_offdiag", "index": i,
                                   "other_index": j, "value": rat_str(A[i][j])}
            zero += 1
            continue
        pos += 1
        inv = Fraction(1, 1) / diag
        row_i = A[i]
        for r in range(i + 1, n):
            a = A[r][i]
            if a == 0:
                continue
            fac = a * inv
            row_r = A[r]
            for c in range(i + 1, n):
                v = row_i[c]
                if v != 0:
                    row_r[c] -= fac * v
            row_r[i] = Fraction(0)
            row_i[r] = Fraction(0)
    return True, {"pivots_positive": pos, "zero_pivots": zero, "size": n}


# ---------------------------------------------------------------------------
# exact rational model loading
# ---------------------------------------------------------------------------
def load_exact_model_from_w03(model_dir: Path, verbose=True):
    """Load qd-p1-w03 VQ_exact_rational_* export into plain real symmetric blocks.

    Returns dict: n, A_eq (dict (r,c)->int), b_eq list[Fraction], A_ineq dict,
    b_ineq list[Fraction], blocks [ {name,dim,S0:dict[(a,b)],S:dict[var,dict[(a,b)]]} ],
    provenance dict.
    """
    model_dir = Path(model_dir)
    files = {}
    for key, names in {
        "blocks_full": ["VQ_exact_rational_blocks_full4957.npz"],
        "E749": ["VQ_exact_rational_E749.npz", "VQ_exact_rational_E749_all.npz"],
        "E793": ["VQ_exact_rational_E793.npz", "VQ_exact_rational_E793_all.npz"],
        "Aineq44": ["VQ_exact_rational_Aineq44.npz"],
        "ineq_rhs_obj": ["VQ_exact_rational_ineq_rhs_obj.npz"],
        "row_idx": ["VQ_exact_rational_row_indices749.npy", "row_indices749.npy"],
    }.items():
        for nm in names:
            p = model_dir / nm
            if p.is_file():
                files[key] = p
                break
    if "blocks_full" not in files or "Aineq44" not in files:
        raise InputError(f"exact rational VQ model files missing in {model_dir}: found {sorted(p.name for p in model_dir.glob('VQ_exact_rational*'))}")
    prov = {"model_dir": str(model_dir), "files": {}}
    for k, p in files.items():
        prov["files"][p.name] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}

    # ---- blocks ----
    B = np.load(files["blocks_full"], allow_pickle=False)
    for k in ("blk", "param", "row", "col", "re", "im"):
        if k not in B.files:
            raise InputError(f"blocks_full missing key {k}")
    blk = B["blk"].astype(np.int64)
    param = B["param"].astype(np.int64)
    row = B["row"].astype(np.int64)
    col = B["col"].astype(np.int64)
    re = B["re"].astype(object)
    im = B["im"].astype(object)
    for nm, a in (("blk", blk), ("param", param), ("row", row), ("col", col)):
        if a.size and (a.min() < 0):
            raise InputError(f"blocks_full.{nm} has negative entries")
    n_vars = 4957
    if param.size and int(param.max()) >= n_vars:
        n_vars = int(param.max()) + 1
    if verbose:
        print(f"[model] blocks_full entries={blk.size} nnz unique...", flush=True)

    blocks = [{"name": VQ_LABELS[k], "dim": VQ_REAL_DIMS[k], "S0": {}, "S": {}} for k in range(32)]
    # S0 constant: only old:M2_triv (block 10) top-left = 1 in the w03 integer basis
    blocks[10]["S0"][(0, 0)] = Fraction(1)

    # group by (blk,param) using sort
    order = np.lexsort((param, blk))
    blk_s = blk[order]; par_s = param[order]; row_s = row[order]; col_s = col[order]
    re_s = re[order]; im_s = im[order]
    # detect whether export stores full complex matrices or upper triangle only
    starts = np.flatnonzero(np.r_[True, (blk_s[1:] != blk_s[:-1]) | (par_s[1:] != par_s[:-1])])
    ends = np.r_[starts[1:], blk_s.size]
    # quick statistics for verbose
    if verbose:
        print(f"[model] groups (blk,param) with data: {len(starts)}", flush=True)
    for gi in range(len(starts)):
        a, b = int(starts[gi]), int(ends[gi])
        k = int(blk_s[a]); p = int(par_s[a])
        nc = VQ_COMPLEX_DIMS[k]
        d_real = VQ_REAL_DIMS[k]
        ri = row_s[a:b]; ci = col_s[a:b]; rr = re_s[a:b]; ii = im_s[a:b]
        if k in M2_BLOCKS:
            # real block: entries are real symmetric; accept full or upper forms
            acc = {}
            for t in range(b - a):
                i = int(ri[t]); j = int(ci[t]); v = rr[t]; iv = ii[t]
                if iv != 0:
                    raise InputError(f"block {VQ_LABELS[k]} param {p}: imaginary entry in real block")
                f = Fraction(int(v))
                key = (i, j) if i <= j else (j, i)
                if f != 0:
                    if key in acc and acc[key] != f:
                        raise InputError(f"block {k} param {p}: inconsistent symmetric entry {key}")
                    acc[key] = f
            if acc:
                blocks[k]["S"][p] = acc
        else:
            # complex Hermitian block -> realification [[Re,-Im],[Im,Re]]
            # build dense complex matrix (nc<=50) only for entries given
            full = {}
            for t in range(b - a):
                i = int(ri[t]); j = int(ci[t])
                full[(i, j)] = (int(rr[t]), int(ii[t]))
            # determine hermitian closure
            hermitian_full = True
            for (i, j), (vr, vi) in full.items():
                if i == j:
                    continue
                if (j, i) not in full:
                    hermitian_full = False
                    break
                vr2, vi2 = full[(j, i)]
                if vr2 != vr or vi2 != -vi:
                    raise InputError(f"block {k} param {p}: non-Hermitian entries at ({i},{j})")
            if not hermitian_full:
                for (i, j) in list(full.keys()):
                    if i != j and (j, i) not in full:
                        vr, vi = full[(i, j)]
                        full[(j, i)] = (vr, -vi)
            acc = {}
            for (i, j), (vr, vi) in full.items():
                if i == j and vi != 0:
                    raise InputError(f"block {k} param {p}: nonzero imaginary diagonal")
                # realification positions
                cand = [(i, j, vr), (i + nc, j + nc, vr), (i, j + nc, -vi), (i + nc, j, vi)]
                for (x, y, val) in cand:
                    if val == 0:
                        continue
                    key = (x, y) if x <= y else (y, x)
                    f = Fraction(val)
                    if key in acc and acc[key] != f:
                        raise InputError(f"block {k} param {p}: inconsistent realified entry {key}: {acc[key]} vs {f}")
                    acc[key] = f
            if acc:
                blocks[k]["S"][p] = acc
    # sanity: dims
    for k, b in enumerate(blocks):
        if k in M2_BLOCKS:
            if b["dim"] != VQ_REAL_DIMS[k]:
                raise InputError("bad M2 dim")
    if verbose:
        tot = sum(sum(len(e) for e in b["S"].values()) for b in blocks)
        print(f"[model] realified plain-symmetric block entries: {tot}", flush=True)

    # ---- equalities ----
    import scipy.sparse as sp

    def _load_mat_file(path):
        z = np.load(path, allow_pickle=False)
        if isinstance(z, np.lib.npyio.NpzFile):
            if all(k in z.files for k in ("indptr", "indices", "data", "shape")):
                return sp.load_npz(path).tocsr()
            return z[z.files[0]]
        return z

    if "E749" in files:
        Ecsr = sp.csr_matrix(_load_mat_file(files["E749"]))
    elif "E793" in files and "row_idx" in files:
        E793 = sp.csr_matrix(_load_mat_file(files["E793"])).tocsr()
        idx = np.load(files["row_idx"], allow_pickle=False)
        Ecsr = E793[idx, :].tocsr()
    else:
        raise InputError("no E749/E793 exact equality file found")
    r_eq = Ecsr.shape[0]
    A_eq = {(int(r), int(c)): Fraction(int(v)) for r, c, v in zip(*Ecsr.nonzero(), Ecsr.data) if int(v) != 0}
    A_eq = {k2: v for k2, v in A_eq.items()}
    b_eq = [Fraction(0)] * r_eq

    # ---- inequalities ----
    Aic = sp.csr_matrix(_load_mat_file(files["Aineq44"])).tocsr()
    r_ineq = Aic.shape[0]
    A_ineq = {(int(j), int(c)): Fraction(int(v)) for j, c, v in zip(*Aic.nonzero(), Aic.data) if int(v) != 0}
    A_ineq = {k2: v for k2, v in A_ineq.items()}
    b_ineq = None
    if "ineq_rhs_obj" in files:
        Z = np.load(files["ineq_rhs_obj"], allow_pickle=False)
        for key in ("bineq", "b_ineq", "b"):
            if key in Z.files:
                b_ineq = [Fraction(int(v)) for v in Z[key].tolist()]
                break
    if b_ineq is None:
        raise InputError("ineq_rhs_obj file missing bineq")
    if len(b_ineq) != r_ineq:
        raise InputError("bineq length mismatch")
    # sign convention check against known lead export: row 1 must be 49 p <= 1
    row1 = {c: v for (j, c), v in A_ineq.items() if j == 1}
    if not (row1.get(0) == Fraction(49) and b_ineq[1] == Fraction(1)):
        raise InputError(f"Aineq sign/convention mismatch: row1 col0={row1.get(0)}, b1={b_ineq[1]} (expected 49, 1 for 49p<=1)")
    model = {
        "n": n_vars, "r_eq": r_eq, "r_ineq": r_ineq,
        "A_eq": A_eq, "b_eq": b_eq, "A_ineq": A_ineq, "b_ineq": b_ineq,
        "blocks": blocks, "c": [Fraction(0)] * n_vars, "q": [Fraction(0)] * n_vars,
        "q[0]": Fraction(-1),
        "provenance": prov,
        "source": "qd-p1-w03 VQ_exact_rational_* (Gaussian-integer isotypic basis, realified)",
    }
    return model


def load_toy_model(spec: dict):
    """Small synthetic VQ-like model from an inline JSON spec (tests only)."""
    n = int(spec["n_variables"])
    A_eq = {}
    for (r, c, v) in spec.get("equalities_sparse", []):
        f = parse_rat(v, "A_eq")
        if f != 0:
            A_eq[(int(r), int(c))] = f
    b_eq = [parse_rat(v, "b_eq") for v in spec.get("b_eq", [])]
    r_eq = len(b_eq)
    A_ineq = {}
    for (j, c, v) in spec.get("inequalities_sparse", []):
        f = parse_rat(v, "A_ineq")
        if f != 0:
            A_ineq[(int(j), int(c))] = f
    b_ineq = [parse_rat(v, "b_ineq") for v in spec.get("b_ineq", [])]
    r_ineq = len(b_ineq)
    blocks = []
    for blk in spec["blocks"]:
        d = int(blk["size"])
        S0 = {}
        for e in blk.get("S0_sparse", []):
            f = parse_rat(e[2], "S0")
            if f != 0:
                S0[(int(e[0]), int(e[1]))] = f
        S = {}
        for e in blk.get("S_sparse", []):
            p, a, b, val = int(e[0]), int(e[1]), int(e[2]), parse_rat(e[3], "S")
            if a > b:
                a, b = b, a
            if val != 0:
                S.setdefault(p, {})[(a, b)] = val
        blocks.append({"name": blk["name"], "dim": d, "S0": S0, "S": S})
    return {"n": n, "r_eq": r_eq, "r_ineq": r_ineq, "A_eq": A_eq, "b_eq": b_eq,
            "A_ineq": A_ineq, "b_ineq": b_ineq, "blocks": blocks,
            "c": [Fraction(0)] * n, "q": [Fraction(0)] * n,
            "provenance": {"source": "toy inline spec"},
            "source": "synthetic toy model (format tests only)"}


# ---------------------------------------------------------------------------
# exact certificate parsing / checking
# ---------------------------------------------------------------------------
def load_certificate(cert_path: Path, model):
    """Certificate JSON:
    { "schema": "vq-dual-certificate/1", "claim_id": ...,
      "y_eq": [rat ... length r_eq] (or {"sparse":[[i,rat],...]}),
      "lambda": [rat ... length r_ineq],
      "Y_blocks": [ {"name":..., "matrix": dense | {"sparse":[[i,j,rat],...]}} ... ] (32, in order)
      "claimed_D": optional rational, "notes": optional }
    Also supports a compact form: "Y_sparse": [[blk,row,col,rat], ...].
    """
    obj, raw = load_json(cert_path)
    if not isinstance(obj, dict):
        raise InputError("certificate: expected object")
    n = model["n"]
    y_raw = obj.get("y_eq", obj.get("y"))
    if isinstance(y_raw, dict) and "sparse" in y_raw:
        y = [Fraction(0)] * model["r_eq"]
        for e in y_raw["sparse"]:
            idx, val = int(e[0]), parse_rat(e[1], "y_eq.sparse")
            if not (0 <= idx < model["r_eq"]):
                raise InputError("y_eq sparse index out of range")
            y[idx] = val
    else:
        y = parse_vec(y_raw, "y_eq", length=model["r_eq"])
    lam_raw = obj.get("lambda", obj.get("lam", obj.get("z")))
    if isinstance(lam_raw, dict) and "sparse" in lam_raw:
        lam = [Fraction(0)] * model["r_ineq"]
        for e in lam_raw["sparse"]:
            idx, val = int(e[0]), parse_rat(e[1], "lambda.sparse")
            if not (0 <= idx < model["r_ineq"]):
                raise InputError("lambda sparse index out of range")
            lam[idx] = val
    else:
        lam = parse_vec(lam_raw if lam_raw is not None else [0] * model["r_ineq"], "lambda", length=model["r_ineq"])
    # blocks
    Y = []
    if "Y_sparse" in obj:
        acc = [None] * len(model["blocks"])
        for e in obj["Y_sparse"]:
            k, i, j, val = int(e[0]), int(e[1]), int(e[2]), parse_rat(e[3], "Y_sparse")
            acc.setdefault(k, {})
            if acc[k] is None:
                acc[k] = {}
            acc[k][(i, j)] = val
        for k, blk in enumerate(model["blocks"]):
            ent = acc[k] or {}
            d = blk["dim"]
            rows = [[Fraction(0)] * d for _ in range(d)]
            for (i, j), v in ent.items():
                rows[i][j] = v
                rows[j][i] = v
            Y.append(rows)
    else:
        yb = obj.get("Y_blocks", obj.get("blocks"))
        if not isinstance(yb, list) or len(yb) != len(model["blocks"]):
            raise InputError(f"Y_blocks must be a list of {len(model['blocks'])} entries")
        for k, blk in enumerate(model["blocks"]):
            zr = yb[k]
            d = blk["dim"]
            if isinstance(zr, dict) and "name" in zr and "matrix" in zr:
                if zr["name"] not in (blk["name"], f"Y_{blk['name']}", f"Y_{blk['name']}"):
                    # allow index-form names
                    if zr["name"] not in (f"Y_k{k:02d}", f"block_{k}"):
                        raise InputError(f"Y_blocks[{k}] name mismatch: {zr['name']} vs {blk['name']}")
                Y.append(parse_sym_sparse(zr["matrix"], d, f"Y_blocks[{k}]"))
            elif isinstance(zr, dict) and ("matrix" in zr or "sparse" in zr):
                Y.append(parse_sym_sparse(zr.get("matrix", zr), d, f"Y_blocks[{k}]"))
            else:
                Y.append(parse_sym_sparse(zr, d, f"Y_blocks[{k}]"))
    claimed_D = parse_rat(obj["claimed_D"], "claimed_D") if obj.get("claimed_D") is not None else None
    return {"y": y, "lambda": lam, "Y": Y, "claimed_D": claimed_D,
            "claim_id": obj.get("claim_id"), "raw": raw, "notes": obj.get("notes", "")}


def _frob(S: dict, Y):
    """<S, Y>_F for symmetric S (upper dict) and dense Y."""
    tot = Fraction(0)
    for (i, j), v in S.items():
        tot += v * Y[i][j] if i == j else 2 * v * Y[i][j]
    return tot


def exact_check(model, cert):
    """Independent exact Fraction verification of the dual Farkas witness."""
    n = model["n"]
    checks = []

    def add(name, ok, detail=None):
        checks.append({"name": name, "ok": bool(ok), "detail": detail})

    y, lam, Y = cert["y"], cert["lambda"], cert["Y"]
    add("dims.y", len(y) == model["r_eq"], {"got": len(y), "want": model["r_eq"]})
    add("dims.lambda", len(lam) == model["r_ineq"], {"got": len(lam), "want": model["r_ineq"]})
    add("dims.Y_blocks", len(Y) == len(model["blocks"]))
    add("lambda.nonnegative", all(v >= 0 for v in lam),
        f"{sum(1 for v in lam if v < 0)} negative entries")
    psd_all = True
    psd_info = []
    for k, blk in enumerate(model["blocks"]):
        M = Y[k] if k < len(Y) else None
        if M is None or len(M) != blk["dim"]:
            add(f"psd.block:{blk['name']}", False, "missing/wrong size")
            psd_all = False
            continue
        # enforce symmetry
        sym = all(M[i][j] == M[j][i] for i in range(blk["dim"]) for j in range(i + 1, blk["dim"]))
        if not sym:
            add(f"psd.block:{blk['name']}", False, "not symmetric")
            psd_all = False
            continue
        ok, ev = symmetric_psd_evidence(M)
        add(f"psd.block:{blk['name']}", ok, ev if not ok else
            f"exact PSD: {ev['pivots_positive']} positive, {ev['zero_pivots']} zero pivots")
        psd_all = psd_all and ok
        psd_info.append({"name": blk["name"], "size": blk["dim"], "psd": ok})
    # stationarity residual vector
    res = [Fraction(0)] * n
    # - sum_k <S_ik, Y_k>
    for k, blk in enumerate(model["blocks"]):
        if k >= len(Y):
            continue
        Yk = Y[k]
        for vi, ent in blk["S"].items():
            res[vi] -= _frob(ent, Yk)
    for (j, i), v in model["A_ineq"].items():
        res[i] += v * lam[j]
    for (r, i), v in model["A_eq"].items():
        res[i] += v * y[r]
    nz = sum(1 for v in res if v != 0)
    max_abs = max((abs(v) for v in res), default=Fraction(0))
    add("stationarity.zero", nz == 0, {"nonzero_components": nz, "max_abs": rat_str(max_abs)})
    # dual objective D
    D = Fraction(0)
    for k, blk in enumerate(model["blocks"]):
        if k < len(Y):
            D += _frob(blk["S0"], Y[k])
    for j in range(model["r_ineq"]):
        D += lam[j] * model["b_ineq"][j]
    for r in range(model["r_eq"]):
        D += y[r] * model["b_eq"][r]
    add("D.negative", D < 0, {"D": rat_str(D), "margin": rat_str(-D)})
    if cert.get("claimed_D") is not None:
        add("D.claimed_matches", cert["claimed_D"] == D,
            {"claimed": rat_str(cert["claimed_D"]), "computed": rat_str(D)})
    return {"ok": all(c["ok"] for c in checks), "checks": checks,
            "D": D, "margin": -D, "stationarity_nz": nz,
            "stationarity_max_abs": rat_str(max_abs), "psd_blocks": psd_info}


# ---------------------------------------------------------------------------
# Pod-6 system builders
# ---------------------------------------------------------------------------
def system_hashes(system):
    return {
        "system_sha256": canonical_sha256(system),
        "blocks_sha256": canonical_sha256(system["psd_blocks"]),
        "equations_sha256": canonical_sha256({"rhs": system["rhs"],
                                              "free_variables": system["free_variables"]}),
    }


def build_dual_feasibility_system(model, norm_rhs: Fraction, verbose=True):
    """Pod-6 system: PSD blocks Y_k + 1x1 lambda_j; free vars y_eq (sparse coeffs);
    L = n + 1."""
    n = model["n"]
    L = n + 1
    blocks = []
    for k, blk in enumerate(model["blocks"]):
        d = blk["dim"]
        # invert index: variable -> sparse entries for block k
        by_var = {}
        for vi, ent in blk["S"].items():
            by_var.setdefault(vi, []).extend(ent.items())
        coeffs = []
        for i in range(n):
            ent = by_var.get(i)
            if ent:
                arr = []
                for (a, b), v in ent:
                    nv = -v
                    if nv != 0:
                        arr.append([a, b, rat_str(nv)])
                arr.sort()
                coeffs.append({"sparse": arr} if arr else {"sparse": []})
            else:
                coeffs.append({"sparse": []})
        s0 = []
        for (a, b), v in sorted(blk["S0"].items()):
            if v != 0:
                s0.append([a, b, rat_str(-v)])
        coeffs.append({"sparse": s0})
        blocks.append({"name": "Y_" + blk["name"], "size": d, "constraint_coeffs": coeffs})
    # inequality multipliers as 1x1 PSD blocks
    by_j = {}
    for (j, i), v in model["A_ineq"].items():
        by_j.setdefault(j, []).append((i, v))
    for j in range(model["r_ineq"]):
        coeffs = []
        ent = dict(by_j.get(j, []))
        for i in range(n):
            v = ent.get(i)
            coeffs.append({"sparse": [[0, 0, rat_str(v)]]} if v else {"sparse": []})
        bj = model["b_ineq"][j]
        coeffs.append({"sparse": [[0, 0, rat_str(-bj)]]} if bj != 0 else {"sparse": []})
        blocks.append({"name": f"lambda_{j:03d}", "size": 1, "constraint_coeffs": coeffs})
    # free variables y_eq (sparse coeffs)
    free_vars = []
    for r in range(model["r_eq"]):
        ent = []
        for (rr, i), v in model["A_eq"].items():
            if rr == r and v != 0:
                ent.append((i, v))
        ent.sort()
        sparse = [[i, rat_str(v)] for i, v in ent]
        if model["b_eq"][r] != 0:
            sparse.append([n, rat_str(-model["b_eq"][r])])
        free_vars.append({"name": f"y_eq_{r:03d}", "sparse": sparse})
    rhs = ["0"] * n + [rat_str(norm_rhs)]
    return {"psd_blocks": blocks, "rhs": rhs, "free_variables": free_vars}


def build_native_infeasibility_system(model, verbose=True):
    """Native Pod-6 exclusion encoding (small/toy models only): blocks X_k = S_k(x)
    + 1x1 inequality slacks; free variables x_i; per-entry linking equations."""
    n = model["n"]
    r_eq, r_ineq = model["r_eq"], model["r_ineq"]
    entry_lists = []
    for blk in model["blocks"]:
        d = blk["dim"]
        entry_lists.append([(a, b) for a in range(d) for b in range(a, d)])
    L = r_eq + r_ineq + sum(len(e) for e in entry_lists)
    psd_rows = []
    pos = r_eq + r_ineq
    for k, blk in enumerate(model["blocks"]):
        for (a, b) in entry_lists[k]:
            psd_rows.append((k, a, b, pos))
            pos += 1
    assert pos == L
    # row lookup per block
    row_lookup = [dict() for _ in model["blocks"]]
    for (k, a, b, row) in psd_rows:
        row_lookup[k][(a, b)] = row
    blocks = []
    for k, blk in enumerate(model["blocks"]):
        d = blk["dim"]
        coeffs = [{"sparse": []} for _ in range(L)]
        for (a, b) in entry_lists[k]:
            row = row_lookup[k][(a, b)]
            coeffs[row] = {"sparse": [[a, a, "1"]] if a == b else [[a, b, "1/2"]]}
        blocks.append({"name": "X_" + blk["name"], "size": d, "constraint_coeffs": coeffs})
    for j in range(r_ineq):
        coeffs = [{"sparse": []} for _ in range(L)]
        coeffs[r_eq + j] = {"sparse": [[0, 0, "1"]]}
        blocks.append({"name": f"s_ineq_{j:03d}", "size": 1, "constraint_coeffs": coeffs})
    free_vars = []
    for i in range(n):
        # sparse coeffs: equality/ineq coefficients + PSD entries
        sparse = []
        for r in range(r_eq):
            v = model["A_eq"].get((r, i))
            if v:
                sparse.append([r, rat_str(v)])
        for j in range(r_ineq):
            v = model["A_ineq"].get((j, i))
            if v:
                sparse.append([r_eq + j, rat_str(v)])
        for k, blk in enumerate(model["blocks"]):
            ent = blk["S"].get(i)
            if ent:
                for (a, b), v in ent.items():
                    key = (a, b) if a <= b else (b, a)
                    if v != 0:
                        sparse.append([row_lookup[k][key], rat_str(-v)])
        sparse.sort()
        free_vars.append({"name": f"x_{i:03d}", "sparse": sparse})
    rhs = [Fraction(0)] * L
    for r in range(r_eq):
        rhs[r] = model["b_eq"][r]
    for j in range(r_ineq):
        rhs[r_eq + j] = model["b_ineq"][j]
    for (k, a, b, row) in psd_rows:
        rhs[row] = model["blocks"][k]["S0"].get((a, b), Fraction(0))
    system = {"psd_blocks": blocks, "rhs": [rat_str(v) for v in rhs],
              "free_variables": free_vars}
    return system, psd_rows


def native_farkas_vector(model, cert, psd_rows):
    y, lam, Y = cert["y"], cert["lambda"], cert["Y"]
    L = model["r_eq"] + model["r_ineq"] + len(psd_rows)
    yv = [Fraction(0)] * L
    for r in range(model["r_eq"]):
        yv[r] = y[r]
    for j in range(model["r_ineq"]):
        yv[model["r_eq"] + j] = lam[j]
    for (k, a, b, row) in psd_rows:
        yv[row] = Y[k][a][a] if a == b else 2 * Y[k][a][b]
    return yv


# ---------------------------------------------------------------------------
# verifier discovery / subprocess
# ---------------------------------------------------------------------------
def find_campaign_root(start: Path):
    for p in [start] + list(start.parents):
        if (p / "checks" / "verify_rational_farkas.py").is_file():
            return p
    return None


def run_tool(cmd, timeout=3600):
    env = dict(os.environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "OPENBLAS_NUM_THREADS": "1",
                "OMP_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=timeout)
    try:
        rep = json.loads(p.stdout)
    except Exception:
        rep = None
    return {"returncode": p.returncode, "report": rep, "stderr_tail": p.stderr[-2000:],
            "stdout_head": p.stdout[:500] if rep is None else None}


def first_result(rep):
    if isinstance(rep, dict):
        res = rep.get("results")
        if isinstance(res, list) and res:
            return res[0]
        if "checks" in rep and "ok" in rep:
            return rep
    return {}


# ---------------------------------------------------------------------------
# build
# ---------------------------------------------------------------------------
def build(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if args.toy:
        spec, _ = load_json(Path(args.toy))
        model = load_toy_model(spec)
    else:
        model = load_exact_model_from_w03(Path(args.exact_model), verbose=not args.quiet)
    n = model["n"]
    L_dual = n + 1

    cert = None
    exact = None
    if args.certificate:
        cert = load_certificate(Path(args.certificate), model)
        if not args.quiet:
            print("[cert] loaded; running exact Fraction checks...", flush=True)
        exact = exact_check(model, cert)
        if not args.quiet:
            print(f"[cert] exact_ok={exact['ok']} D={rat_str(exact['D'])}", flush=True)
            for c in exact["checks"]:
                if not c["ok"]:
                    print("  FAIL", c["name"], c["detail"], flush=True)

    campaign_root = find_campaign_root(Path(__file__).resolve())
    if args.verifier:
        verifier = Path(args.verifier)
    else:
        verifier = campaign_root / "checks" / "verify_rational_farkas.py" if campaign_root else None
    encoding = args.encoding
    if encoding == "dual-feasibility":
        use_native = False
    elif encoding == "native":
        use_native = True
    else:
        use_native = False

    # ---- build system ----
    if use_native:
        system, psd_rows = build_native_infeasibility_system(model)
        L = len(system["rhs"])
        if not args.quiet:
            print(f"[sys] native infeasibility system L={L}", flush=True)
    else:
        norm_rhs = (-exact["D"]) if (exact is not None and exact["ok"] and exact["D"] < 0) else Fraction(1)
        if exact is not None and exact["ok"] and exact["D"] < 0:
            # normalise D to -1 for a clean rhs=1? keep natural D (rhs=-D>0) and record
            pass
        system = build_dual_feasibility_system(model, norm_rhs, verbose=not args.quiet)
        L = len(system["rhs"])
        psd_rows = None
        if not args.quiet:
            print(f"[sys] dual-feasibility system L={L} blocks={len(system['psd_blocks'])}", flush=True)
    sh = system_hashes(system)
    sys_path = out / "vq_system.json"
    sys_path.write_text(json.dumps(system, sort_keys=True, separators=(",", ":"),
                                   ensure_ascii=True, allow_nan=False), encoding="utf-8")
    sys_raw_sha = sha256_file(sys_path)
    if not args.quiet:
        print(f"[sys] wrote {sys_path} sha256={sys_raw_sha[:16]}... system_canonical={sh['system_sha256'][:16]}...", flush=True)

    # ---- CLI --hash-system capture ----
    hash_cli = None
    if verifier is not None and verifier.is_file():
        hash_cli = run_tool([sys.executable, "-B", "-W", "error", str(verifier),
                             "--hash-system", str(sys_path)])
    (out / "system_hashes.json").write_text(json.dumps({
        "schema": "vq-system-hashes/1",
        "system_file": "vq_system.json",
        "system_file_sha256": sys_raw_sha,
        "canonical": sh,
        "hash_system_cli": hash_cli,
        "n_variables": n,
        "r_eq": model["r_eq"], "r_ineq": model["r_ineq"],
        "n_blocks": len(model["blocks"]),
        "dimensions": [b["dim"] for b in model["blocks"]],
        "labels": [b["name"] for b in model["blocks"]],
        "L_equations": L,
        "encoding": "native_infeasibility" if use_native else "dual_feasibility_feasibility_primal",
    }, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    # ---- binding metadata ----
    binding = {
        "schema": "vq-rational-binding/1",
        "model": ("V_Q-strengthened degree-4 clique-localizer SDP, m=11, C7⊠², corrected sign "
                  "(PSD rows -R, slack=+svec(B_k(x)))"),
        "reference": "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md (sha256 6b2f83ff...); "
                     "corrected model hashes: rowmajor 51caee1a..., colmajor cd68fa43...",
        "primal_model": {
            "variables": "x in Q^%d (full ordering old 0..391, X 392..411, E 412..1874, T 1875..4956)" % n,
            "equalities": "A_eq x = b_eq; A_eq = 749 independent rows of 793 augmented valid rows (int); b_eq = 0",
            "inequalities": "A_ineq x <= b_ineq (int, 44 rows; b_ineq[1]=1 for 49p<=1, rest 0)",
            "psd_blocks": "32 plain real symmetric blocks S_k(x) = S0_k + sum_i x_i S_ik >= 0, "
                          "realified from Gaussian-integer Hermitian blocks: R(H)=[[Re,-Im],[Im,Re]]; "
                          "S0 constant only block 10 old:M2_triv (0,0)=1",
            "objective": "c = 0 for pure feasibility (q_full = -e_0 for max p; not used for Farkas)",
        },
        "block_order_labels": VQ_LABELS,
        "block_real_dims": VQ_REAL_DIMS,
        "block_complex_dims_gaussian_basis": VQ_COMPLEX_DIMS,
        "svec_convention": "lead export row-major/col-major svec upper triangle sqrt(2)-scaled realified; "
                           "THIS exact rational system uses plain symmetric matrices (no sqrt(2)); "
                           "basis congruence (w03) maps the Gaussian-integer blocks to the w06 realified blocks",
        "basis_congruence": "w03 VQ_exact_rational_congruence_maps: R_rat = C_k^T R_float C_k (blockdiag(C,C)); "
                            "rational isotypic basis is integer Gaussian (unnormalised), PSD preserved by congruence",
        "certificate_mapping": {
            "y": "free variable y_eq_r = equality multiplier for row r (749)",
            "lambda_j": "1x1 PSD block lambda_j = multiplier for inequality j (>=0)",
            "Y_k": "PSD block Y_k = dual slack matrix for block k (same size/order as S_k(x))",
            "stationarity": "A_eq^T y + A_ineq^T lambda - sum_k <Y_k, S_ik>_F = c (= 0)",
            "dual_objective": "D = y^T b_eq + lambda^T b_ineq + sum_k <Y_k, S0_k>_F",
            "exclusion": "c = 0 and D < 0 => primal infeasible => no m=11 protocol => alpha*(C7⊠2) <= 10",
            "normalisation_rhs": "-D = positive rational rhs of the last system equation",
        },
        "model_source": model.get("provenance", {}),
        "system_file_sha256": sys_raw_sha,
        "canonical_hashes": sh,
        "encoding": "native_infeasibility_farkas" if use_native else "dual_feasibility_feasibility_primal",
        "verifier": {"tool": "checks/verify_rational_farkas.py", "version_at_build": "1.1.0",
                     "sha256_at_build": sha256_file(verifier) if (verifier and verifier.is_file()) else None},
    }
    (out / "binding.json").write_text(json.dumps(binding, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    # ---- manifest ----
    if cert is not None and exact is not None and exact["ok"]:
        if use_native:
            claim_type = "exclusion_certificate"
            yv = native_farkas_vector(model, cert, psd_rows)
            cert_dict = {"kind": "infeasibility_farkas",
                         "claimed_dual_objective": rat_str(exact["D"]),
                         "claimed_margin": rat_str(exact["margin"])}
            # reconstruction map: L x 1 column = y vector ; reduced_y = ["1"]
            rec_map = [[rat_str(v)] for v in yv]
            rec_red = ["1"]
        else:
            claim_type = "feasibility_certificate"
            cert_blocks = {}
            for k, blk in enumerate(model["blocks"]):
                Yk = cert["Y"][k]
                ent = []
                for i in range(blk["dim"]):
                    for j in range(i, blk["dim"]):
                        v = Yk[i][j]
                        if v != 0:
                            ent.append([i, j, rat_str(v)])
                cert_blocks["Y_" + blk["name"]] = {"sparse": ent}
            for j in range(model["r_ineq"]):
                cert_blocks[f"lambda_{j:03d}"] = [[rat_str(cert["lambda"][j])]]
            cert_dict = {"kind": "feasibility_primal", "blocks": cert_blocks,
                         "free_values": [rat_str(v) for v in cert["y"]]}
            rec_map = [[] for _ in range(L)]
            rec_red = []
        manifest = {
            "manifest_kind": "rational_farkas",
            "claim_id": (args.claim_id or cert.get("claim_id") or "pod1-vq-m11-rational-farkas"),
            "claim_type": claim_type,
            "system": {"path": "vq_system.json", "sha256": sys_raw_sha},
            "certificate": cert_dict,
            "reconstruction": {"map": rec_map, "reduced_y": rec_red, **sh},
            "target": {
                "claim": "alpha*(C7⊠²) <= 10 via exact rational Farkas infeasibility of the V_Q-strengthened m=11 degree-4 clique-localizer SDP",
                "graph": "C7⊠²", "m": 11, "threshold": 11.0, "claimed_bound": 10.0,
                "exclusion_rule": "farkas_infeasible (dual feasibility system)",
                "primal_model": "VQ_MODEL_INTERFACE.md corrected export; exact rational w03 Gaussian-integer basis",
            },
            "source": {"agent": "qd-p1-w10", "builder": TOOL, "version": VERSION,
                       "binding": "binding.json", "certificate_input": str(args.certificate)},
            "binding": {
                "doc": "binding.json",
                "system_file_sha256": sys_raw_sha,
                "canonical_hashes": sh,
                "D": rat_str(exact["D"]), "margin": rat_str(exact["margin"]),
                "encoding": "dual_feasibility_feasibility_primal" if not use_native else "native_infeasibility_farkas",
                "semantics": ("This is a feasibility_primal certificate for the DUAL-feasibility system. "
                              "A feasible point (Y_k>=0, lambda>=0, y) is exactly a Farkas witness: "
                              "stationarity A_eq^T y + A_ineq^T lambda - sum_k <Y_k,S_ik>_F = 0 and D<0 "
                              "prove A_eq x=0, A_ineq x<=b_ineq, S_k(x)>=0 has no solution."),
            },
        }
    else:
        # diagnostic template only (no valid certificate)
        if use_native:
            cert_dict = {"kind": "infeasibility_farkas"}
            rec_map = [[0] for _ in range(L)]
            rec_red = ["0"]
        else:
            cert_dict = {"kind": "feasibility_primal", "blocks": {}, "free_values": []}
            rec_map = [[] for _ in range(L)]
            rec_red = []
        manifest = {
            "manifest_kind": "rational_farkas",
            "claim_id": (args.claim_id or "pod1-vq-m11-diagnostic-template"),
            "claim_type": "diagnostic",
            "system": {"path": "vq_system.json", "sha256": sys_raw_sha},
            "certificate": cert_dict,
            "reconstruction": {"map": rec_map, "reduced_y": rec_red, **sh},
            "target": {"claim": "DIAGNOSTIC TEMPLATE ONLY - no rational dual certificate supplied/valid",
                       "graph": "C7⊠²", "m": 11},
            "source": {"agent": "qd-p1-w10", "builder": TOOL, "version": VERSION},
            "binding": {"doc": "binding.json", "system_file_sha256": sys_raw_sha,
                        "canonical_hashes": sh,
                        "semantics": "diagnostic template; not a certificate"},
        }
    man_path = out / "rational_farkas_manifest.json"
    man_path.write_text(json.dumps(manifest, indent=1, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")
    report = {
        "schema": "vq-build-report/1",
        "tool": TOOL, "version": VERSION,
        "mode": "toy" if args.toy else "exact_vq_model",
        "claim_id": manifest["claim_id"],
        "claim_type": manifest["claim_type"],
        "certificate_supplied": cert is not None,
        "exact_check_ok": bool(exact["ok"]) if exact is not None else None,
        "exact_checks": exact["checks"] if exact is not None else None,
        "D": rat_str(exact["D"]) if exact is not None else None,
        "margin": rat_str(exact["margin"]) if exact is not None else None,
        "system_file_sha256": sys_raw_sha,
        "manifest_sha256": sha256_file(man_path),
        "canonical_hashes": sh,
        "L_equations": L,
        "verifier": str(verifier) if verifier else None,
        "verifier_version": "1.1.0",
    }
    # ---- run Pod-6 verifier ----
    ver_report = None
    if verifier is not None and verifier.is_file() and (args.run_verifier or not args.skip_verifier):
        if cert is not None or args.verify_template:
            ver_report = run_tool([sys.executable, "-B", "-W", "error", str(verifier),
                                   "--manifest", str(man_path)])
            r0 = first_result(ver_report.get("report"))
            report["pod6_ok"] = r0.get("ok")
            report["pod6_accepted"] = r0.get("accepted")
            report["pod6_failed_checks"] = [c["name"] for c in r0.get("checks", []) if not c["ok"]]
    (out / "pod6_verifier_report.json").write_text(json.dumps(ver_report, indent=1, sort_keys=True) + "\n",
                                                   encoding="utf-8")
    (out / "build_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    sums = {}
    for f in sorted(out.rglob("*")):
        if f.is_file() and f.name != "SHA256SUMS.json":
            sums[str(f.relative_to(out))] = sha256_file(f)
    (out / "SHA256SUMS.json").write_text(json.dumps({"schema": "pod1-sha256sums/1", "files": sums},
                                                    indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({k: report.get(k) for k in ("mode", "claim_type", "exact_check_ok", "D", "margin",
                                                 "system_file_sha256", "manifest_sha256", "canonical_hashes",
                                                 "L_equations", "pod6_ok", "pod6_accepted", "pod6_failed_checks")},
                     indent=1, sort_keys=True))
    if args.require_certificate and not (cert is not None and exact is not None and exact["ok"]):
        return 2
    return 0


# ---------------------------------------------------------------------------
# synthetic VQ-like toy + selftest
# ---------------------------------------------------------------------------
TOY_SPEC = {
    "n_variables": 4,
    "b_eq": ["0"],
    "equalities_sparse": [[0, 0, "1"], [0, 1, "-1"]],      # x0 - x1 = 0
    "b_ineq": ["-1", "0", "1"],
    "inequalities_sparse": [
        [0, 0, "-1"], [0, 1, "1"],     # -x0 + x1 <= -1  (forces x0-x1>=1, contradicts eq x0=x1)
        [1, 2, "1"],                   # x2 <= 0
        [2, 3, "-1"],                  # -x3 <= 1
    ],
    "blocks": [
        {"name": "old:A1_triv", "size": 2, "S0_sparse": [[0, 0, "1"]],
         "S_sparse": [[0, 0, 0, "1"], [1, 1, 1, "1"], [2, 0, 1, "1"], [2, 1, 0, "1"]]},
        {"name": "VQ:A1_triv", "size": 1, "S0_sparse": [[0, 0, "0"]],
         "S_sparse": [[3, 0, 0, "1"]]},
    ],
}
# certificate: equality multiplier y = -1 ; lambda = [1,0,0] ; Y0 = [[0,0],[0,0]] ; Y1 = [[1]]
# stationarity: Aeq^T y = (-1)*(1,-1,0,0) = (-1,1,0,0); Aineq^T lam = (-1,1,0,0); -<S_i,Y>:
#   block0 S0=S1 etc: Y0=0 -> none; block1 Y1=[[1]]: S_3=[[1]] -> -<S_3,Y1> = -1 at x3 -> hmm
# let's set Y1=0 and use lambda contributing x3 too: need Aineq^T lam + Aeq^T y = 0.
# choose y=-1 -> (-1,1,0,0). choose lambda=(1,0,?): row2 (-1 at x3) * lam2 -> x3: -lam2 =0 -> lam2=0.
# stationarity holds with lambda=(1,0,0), Y0=Y1=0 (PSD, zero allowed).
# D = y^T b_eq + lambda^T b_ineq + sum<Y,S0> = 0 + 1*(-1) + 0 = -1 < 0.  infeasible model indeed.
TOY_CERT = {
    "schema": "vq-dual-certificate/1", "claim_id": "SYNTHETIC-VQ-like-toy-format-fixture",
    "y_eq": ["-1"], "lambda": ["1", "0", "0"],
    "Y_blocks": [{"name": "old:A1_triv", "matrix": [["0", "0"], ["0", "0"]]},
                 {"name": "VQ:A1_triv", "matrix": [["1/4"]]}],
    "claimed_D": "-1",  # recomputed below? let's compute: Y1=[[1/4]], S_3=[[1]] -> -<S_3,Y1>=-1/4 at x3; need stationarity x3: -1/4 ≠ 0 -> invalid!
    "notes": "placeholder",
}
# fix certificate below (computed properly in toy_certificate())


def toy_certificate():
    """Valid exact rational dual certificate for TOY_SPEC (with nonzero PSD Y1)."""
    # Try: y = -1 -> Aeq^T y = (-1, 1, 0, 0). lambda = [1, 0, 0] -> Aineq^T lam = (-1,1,0,0).
    # sum = (-2,2,0,0). Need -sum_k <S_ik,Y_k> to cancel: <S_0,Y0> = Y0_00 -? S_0 = [[1,0],[0,0]] -> Y0[0,0].
    # <S_1,Y0> = Y0[1,1]. We need at x0: -Y0_00 = +2 -> Y0_00=-2 not PSD. Change y sign: y=+1 -> (1,-1,0,0);
    # choose lambda=[0,?,?]: Aineq^T lam: row0 (-x0+x1): (-lam0, lam0,0,0); row2: x3 coeff -lam2.
    # With y=1: eq contribution (1,-1,0,0). lambda0=1 -> (-1,1,0,0) cancels! lambda2=0. sum=0.
    # D = y*b_eq + lambda*bineq + sum<Y,S0> = 0 + 1*(-1) + <Y0,S0> = -1 + Y0_00.
    # Need PSD Y0 with Y0_00 < 1 and stationarity: -<S_0,Y0> = 0 -> Y0_00=0 ; -<S_1,Y0> = 0 -> Y0_11=0 -> Y0=0.
    # Then D=-1. Add block1 Y1 with S_3=[[1]]: stationarity x3: -Y1_00 = 0 -> Y1=0.
    # To exercise nonzero PSD blocks: add variables/columns so Y can be nonzero; simpler: Y1 block S has x3 coeff 1 and
    # inequality row2 -> x3 coefficient -lam2; set lam2=1/2 and Y1=[[1/2]] -> x3: -1/2 + (-1/2)= -1? Aineq row2: -x3<=1 -> coeff -1; *lam2=1/2 -> -1/2; -<S,Y>=-1/2 -> total -1 ≠0.
    # Make Aineq row2 coeff +1 (x3<=1): lam2=1/2 -> +1/2; -Y1= -1/2 -> 0. D gets lambda2*b2 = 1/2*1=+1/2.
    # D = -1 + 1/2 + sum<Y,S0>: Y1 S0=0 -> -1/2 <0.  Valid.
    return {
        "schema": "vq-dual-certificate/1",
        "claim_id": "SYNTHETIC-VQ-like-toy-format-fixture",
        "y_eq": ["1"],
        "lambda": ["1", "0", "1/2"],
        "Y_blocks": [
            {"name": "old:A1_triv", "matrix": [["0", "0"], ["0", "0"]]},
            {"name": "VQ:A1_triv", "matrix": [["1/2"]]},
        ],
        "claimed_D": "-1/2",
        "notes": "SYNTHETIC FORMAT FIXTURE ONLY - not a claim about C7.",
    }


def toy_spec():
    s = json.loads(json.dumps(TOY_SPEC))
    s["b_ineq"] = ["-1", "0", "1"]
    s["inequalities_sparse"] = [
        [0, 0, "-1"], [0, 1, "1"],     # -x0 + x1 <= -1
        [1, 2, "1"],                   # x2 <= 0
        [2, 3, "1"],                   # x3 <= 1
    ]
    return s


def run_selftest():
    """Build toy package in tempdir (native + dual-feasibility), run verifier."""
    tests = []

    def rec(name, ok, detail=None):
        tests.append({"name": name, "ok": bool(ok), "detail": detail})

    root = find_campaign_root(Path(__file__).resolve())
    verifier = root / "checks" / "verify_rational_farkas.py" if root else None
    with tempfile.TemporaryDirectory(prefix="qd_p1_w10_vq_selftest_") as td:
        td = Path(td)
        spec_path = td / "toy_spec.json"
        spec_path.write_text(json.dumps(toy_spec(), indent=1) + "\n")
        cert_path = td / "toy_cert.json"
        cert_path.write_text(json.dumps(toy_certificate(), indent=1) + "\n")
        for enc in ("native", "dual-feasibility"):
            out = td / f"pkg_{enc}"
            cmd = [sys.executable, "-B", "-W", "error", str(Path(__file__).resolve()),
                   "--toy", str(spec_path), "--certificate", str(cert_path),
                   "--out", str(out), "--encoding", enc, "--mode-auto"]
            p = subprocess.run(cmd, capture_output=True, text=True)
            ok = p.returncode == 0
            rep = None
            if (out / "build_report.json").is_file():
                rep = json.loads((out / "build_report.json").read_text())
            rec(f"toy.{enc}.build", ok, {"rc": p.returncode, "stderr": p.stderr[-400:]})
            rec(f"toy.{enc}.exact_check", bool(rep and rep.get("exact_check_ok")),
                rep and {"D": rep.get("D"), "margin": rep.get("margin")})
            if enc == "native":
                rec("toy.native.claim_type_exclusion",
                    bool(rep and rep.get("claim_type") == "exclusion_certificate"),
                    rep and rep.get("claim_type"))
                rec("toy.native.pod6_accepted", bool(rep and rep.get("pod6_accepted")),
                    rep and {"accepted": rep.get("pod6_accepted"), "failed": rep.get("pod6_failed_checks")})
            else:
                rec("toy.dual.claim_type_feasibility",
                    bool(rep and rep.get("claim_type") == "feasibility_certificate"),
                    rep and rep.get("claim_type"))
                rec("toy.dual.pod6_accepted", bool(rep and rep.get("pod6_accepted")),
                    rep and {"accepted": rep.get("pod6_accepted"), "failed": rep.get("pod6_failed_checks")})
            # verify --hash-system agrees with canonical hashes
            hc = rep.get("canonical_hashes") if rep else None
            if (out / "system_hashes.json").is_file():
                shj = json.loads((out / "system_hashes.json").read_text())
                cli = shj.get("hash_system_cli") or {}
                cli_rep = cli.get("report") if isinstance(cli, dict) else None
                def gv(d, k):
                    if not isinstance(d, dict):
                        return None
                    if k in d:
                        return d[k]
                    for sk in ("hashes", "canonical", "system_hashes"):
                        if isinstance(d.get(sk), dict) and k in d[sk]:
                            return d[sk][k]
                    return None
                agree = bool(cli_rep and hc and all(gv(cli_rep, k) == hc.get(k) for k in
                                                    ("system_sha256", "blocks_sha256", "equations_sha256")))
                rec(f"toy.{enc}.hash_system_cli_agrees", agree,
                    {"cli": {k: cli_rep.get(k) for k in ("system_sha256", "blocks_sha256", "equations_sha256")} if cli_rep else cli_rep,
                     "canonical": hc})
        # negative: corrupt y -> builder must refuse upper/certificate
        bad = toy_certificate(); bad["y_eq"] = ["2"]
        bad_path = td / "bad_cert.json"
        bad_path.write_text(json.dumps(bad, indent=1) + "\n")
        outb = td / "pkg_bad"
        pb = subprocess.run([sys.executable, "-B", "-W", "error", str(Path(__file__).resolve()),
                             "--toy", str(spec_path), "--certificate", str(bad_path),
                             "--out", str(outb), "--encoding", "dual-feasibility",
                             "--require-certificate"], capture_output=True, text=True)
        rb = json.loads((outb / "build_report.json").read_text()) if (outb / "build_report.json").is_file() else None
        rec("toy.bad_certificate.refused", pb.returncode == 2, {"rc": pb.returncode})
        rec("toy.bad_certificate.diagnostic_only", bool(rb and rb.get("claim_type") == "diagnostic"),
            rb and rb.get("claim_type"))
    out = {"tool": TOOL, "version": VERSION, "selftest_ok": all(t["ok"] for t in tests),
           "passed": sum(1 for t in tests if t["ok"]), "total": len(tests), "tests": tests}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="VQ rational_farkas packaging (Pod-1 Round 2)")
    ap.add_argument("--exact-model", default=None, help="dir with VQ_exact_rational_* files")
    ap.add_argument("--toy", default=None, help="toy model spec JSON (synthetic format test)")
    ap.add_argument("--certificate", default=None, help="rational dual certificate JSON")
    ap.add_argument("--out", default=None, help="output package dir")
    ap.add_argument("--encoding", choices=["dual-feasibility", "native"], default="dual-feasibility")
    ap.add_argument("--claim-id", default=None)
    ap.add_argument("--verifier", default=None)
    ap.add_argument("--require-certificate", action="store_true")
    ap.add_argument("--skip-verifier", action="store_true")
    ap.add_argument("--run-verifier", action="store_true")
    ap.add_argument("--verify-template", action="store_true")
    ap.add_argument("--mode-auto", action="store_true", help="accepted for compatibility (default)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        res = run_selftest()
        print(json.dumps(res, indent=1, sort_keys=True))
        return 0 if res["selftest_ok"] else 1
    try:
        if not args.out:
            ap.error("--out DIR required")
        if args.toy is None and args.exact_model is None:
            ap.error("--exact-model DIR or --toy SPEC required")
        return build(args)
    except InputError as exc:
        print(json.dumps({"ok": False, "error": str(exc)}), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
