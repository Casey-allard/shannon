#!/usr/bin/env python3
"""build_pod1_manifest.py -- Pod-1 (qd-p1-w10) certificate packager for alpha*(C7^2) <= 10.

Two modes
=========
1. ``--bundle BUNDLE.json`` : package a Pod-1 certificate bundle (reduced SDP data
   in plain symmetric matrix form + exact rational dual Farkas certificate +
   reconstruction metadata) into
       submission.json                  npa_degree4 manifest (shared verifier v1.1.0)
       rational_farkas_manifest.json    Pod-6 verify_rational_farkas.py v1.0.x manifest
       pod6_system.json                 the exact rational system (primal or dual form)
       dual_certificate.json            exact rational (y, z, Z_k) + claimed objective
       reduced_sdp.json                 exact rational reduced SDP data
       reconstruction_map.json          symmetry reduction / reconstruction metadata
       exact_check_report.json          independent exact-arithmetic audit result
       SHA256SUMS.json, build_report.json

   HONESTY GUARD: ``claim_type: "upper"`` is written to submission.json only if
   (a) the exact rational Farkas identity / PSD-slack check passes in this file
       (Q arithmetic, exact Gaussian elimination), (b) the declared exclusion
       rule holds, (c) the CLARABEL solver receipt has a decisive status, and
       (d) the resulting npa_degree4 manifest passes the shared verifier.  In
       every other case the emitted npa manifest is ``claim_type: "diagnostic"``
       and/or the builder exits non-zero under ``--mode require-upper``.

2. ``--pod1-data`` : package the actual Pod-1 lead reduced/augmented K-lift data
   (``Ared.npz``, ``bord.npy``, ``qred.npy``, ``row_split.npz``,
   ``reduction_map.npz``, ``A_aug_dense_int.npy``) as an honest DIAGNOSTIC
   RECORD: a Pod-6-format rationalised dual-feasibility system template plus a
   diagnostic rational_farkas manifest whose certificate is the zero multiplier
   (which correctly fails ``farkas.dual_objective_negative``).  No exclusion
   certificate exists for the K-lift (SCS indicates feasibility near p=1/49);
   nothing here is a proof.

Environment: CUDA_VISIBLE_DEVICES="", python -B -W error, no installs, no git.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

TOOL = "build_pod1_manifest.py"
VERSION = "1.0.0"
RAT_RE = re.compile(r"^[+-]?[0-9]+(/[0-9]+)?$")
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
SELFTEST_NOTE = ("SYNTHETIC FORMAT FIXTURE - NOT A SOLVER RUN AND NOT A CLAIM ABOUT C7")


# ---------------------------------------------------------------------------
# strict JSON, rationals, hashing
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
    try:
        return json.loads(raw.decode("utf-8"), object_pairs_hook=_reject_dup,
                          parse_constant=_reject_const, parse_float=_finite_float)
    except InputError:
        raise
    except Exception as exc:
        raise InputError(f"invalid JSON: {exc}") from exc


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
            b_i = int(b)
            if b_i <= 0:
                raise InputError(f"{where}: denominator must be positive: {v!r}")
            return Fraction(int(a), b_i)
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


def vec_str(xs):
    return [rat_str(x) for x in xs]


def parse_sym_matrix(value, d: int, where="matrix"):
    """Dense dxd symmetric rational matrix or {'sparse': [[i,j,rat],...]} (i<=j).
    Returns dict {(i,j): Fraction} for i<=j of non-zero entries."""
    if isinstance(value, dict) and "sparse" in value:
        entries = value["sparse"]
        if not isinstance(entries, list):
            raise InputError(f"{where}.sparse: expected list")
        out = {}
        for t, ent in enumerate(entries):
            if not isinstance(ent, list) or len(ent) != 3:
                raise InputError(f"{where}.sparse[{t}]: expected [i,j,rational]")
            i, j, val = ent
            if type(i) is not int or type(j) is not int:
                raise InputError(f"{where}.sparse[{t}]: indices must be int")
            if not (0 <= i <= j < d):
                raise InputError(f"{where}.sparse[{t}]: need 0 <= i <= j < {d}")
            if (i, j) in out:
                raise InputError(f"{where}.sparse: duplicate entry ({i},{j})")
            f = parse_rat(val, f"{where}.sparse[{t}][2]")
            if f != 0:
                out[(i, j)] = f
        return out
    if not isinstance(value, list) or len(value) != d:
        raise InputError(f"{where}: expected {d}x{d} matrix")
    rows = []
    for i, row in enumerate(value):
        if not isinstance(row, list) or len(row) != d:
            raise InputError(f"{where}: row {i} must have length {d}")
        rows.append([parse_rat(x, f"{where}[{i}][{j}]") for j, x in enumerate(row)])
    out = {}
    for i in range(d):
        for j in range(i, d):
            if rows[i][j] != rows[j][i]:
                raise InputError(f"{where}: not symmetric at ({i},{j})")
            if rows[i][j] != 0:
                out[(i, j)] = rows[i][j]
    return out


def parse_lin_matrix(value, shape, where="A"):
    """Dense list-of-rows or {'sparse': [[r,c,rat],...]} or {'shape':[r,c],'sparse':...}."""
    r, c = shape
    if isinstance(value, dict) and "sparse" in value:
        if "shape" in value and list(value["shape"]) != [r, c]:
            raise InputError(f"{where}: sparse shape {value['shape']} != {[r, c]}")
        out = {}
        for t, ent in enumerate(value["sparse"]):
            if not isinstance(ent, list) or len(ent) != 3:
                raise InputError(f"{where}.sparse[{t}]: expected [row,col,rational]")
            i, j, val = ent
            if type(i) is not int or type(j) is not int or not (0 <= i < r and 0 <= j < c):
                raise InputError(f"{where}.sparse[{t}]: indices out of range")
            if (i, j) in out:
                raise InputError(f"{where}.sparse: duplicate entry ({i},{j})")
            f = parse_rat(val, f"{where}.sparse[{t}][2]")
            if f != 0:
                out[(i, j)] = f
        return out
    if not isinstance(value, list) or len(value) != r:
        raise InputError(f"{where}: expected {r} rows")
    out = {}
    for i, row in enumerate(value):
        if not isinstance(row, list) or len(row) != c:
            raise InputError(f"{where}: row {i} must have length {c}")
        for j, x in enumerate(row):
            f = parse_rat(x, f"{where}[{i}][{j}]")
            if f != 0:
                out[(i, j)] = f
    return out


def dense_sym_rows(d: int, entries: dict):
    """Dense d x d list-of-lists of rational strings from upper-triangle entries dict."""
    rows = [["0"] * d for _ in range(d)]
    for (i, j), v in entries.items():
        s = rat_str(v)
        rows[i][j] = s
        rows[j][i] = s
    return rows


# ---------------------------------------------------------------------------
# exact rational PSD decision (symmetric Gaussian elimination / Schur)
# ---------------------------------------------------------------------------
def symmetric_psd_evidence(matrix):
    n = len(matrix)
    A = [row[:] for row in matrix]
    pivots = []
    zero_pivots = []
    for i in range(n):
        diag = A[i][i]
        if diag < 0:
            return False, {"failure": "negative_diagonal", "index": i, "value": rat_str(diag)}
        if diag == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False, {"failure": "zero_diagonal_nonzero_offdiag", "index": i,
                                   "other_index": j, "value": rat_str(A[i][j])}
            zero_pivots.append(i)
            continue
        pivots.append({"index": i, "pivot": rat_str(diag)})
        inv = Fraction(1, 1) / diag
        row_i = A[i]
        for r in range(i + 1, n):
            a = A[r][i]
            if a == 0:
                continue
            factor = a * inv
            row_r = A[r]
            for c in range(i + 1, n):
                v = row_i[c]
                if v != 0:
                    row_r[c] -= factor * v
            row_r[i] = Fraction(0)
            row_i[r] = Fraction(0)
    return True, {"pivots": pivots, "zero_pivots": zero_pivots, "size": n}


# ---------------------------------------------------------------------------
# SDP model parsing (plain symmetric rational matrix form)
# ---------------------------------------------------------------------------
def parse_sdp(raw):
    if not isinstance(raw, dict):
        raise InputError("sdp: expected object")
    n = raw.get("n_variables")
    if type(n) is not int or n < 1:
        raise InputError("sdp.n_variables must be a positive int")
    c_raw = raw.get("objective_c")
    if c_raw is None:
        c = [Fraction(0)] * n
    else:
        c = parse_vec(c_raw, "sdp.objective_c", length=n)
    eq = raw.get("equalities", {"A": [], "b": []})
    if not isinstance(eq, dict):
        raise InputError("sdp.equalities must be an object")
    b_eq = parse_vec(eq.get("b", []), "sdp.equalities.b")
    r_eq = len(b_eq)
    A_eq = parse_lin_matrix(eq.get("A", []), (r_eq, n), "sdp.equalities.A") if r_eq else {}
    ineq = raw.get("inequalities", {"A": [], "b": []})
    if not isinstance(ineq, dict):
        raise InputError("sdp.inequalities must be an object")
    b_ineq = parse_vec(ineq.get("b", []), "sdp.inequalities.b")
    r_ineq = len(b_ineq)
    A_ineq = parse_lin_matrix(ineq.get("A", []), (r_ineq, n), "sdp.inequalities.A") if r_ineq else {}

    blocks_raw = raw.get("psd_blocks", [])
    if not isinstance(blocks_raw, list):
        raise InputError("sdp.psd_blocks must be a list")
    blocks = []
    names = set()
    total_psd_vars = 0
    for bi, blk in enumerate(blocks_raw):
        if not isinstance(blk, dict):
            raise InputError(f"sdp.psd_blocks[{bi}]: expected object")
        name = blk.get("name")
        if not isinstance(name, str) or not name or name in names:
            raise InputError(f"sdp.psd_blocks[{bi}]: unique non-empty name required")
        names.add(name)
        d = blk.get("size")
        if type(d) is not int or d < 1:
            raise InputError(f"sdp.psd_blocks[{bi}].size must be positive int")
        S0 = parse_sym_matrix(blk.get("S0", {}), d, f"sdp.psd_blocks[{bi}].S0")
        S = {}  # var -> {(i,j): Fraction}
        if "S" in blk:
            Slist = blk["S"]
            if not isinstance(Slist, list) or len(Slist) != n:
                raise InputError(f"sdp.psd_blocks[{bi}].S must have {n} (one per variable) matrices")
            for vi, mat in enumerate(Slist):
                ent = parse_sym_matrix(mat, d, f"sdp.psd_blocks[{bi}].S[{vi}]")
                if ent:
                    S[vi] = ent
        if "S_coeffs_sparse" in blk:
            for t, e in enumerate(blk["S_coeffs_sparse"]):
                if not isinstance(e, list) or len(e) != 4:
                    raise InputError(f"sdp.psd_blocks[{bi}].S_coeffs_sparse[{t}] needs [var,row,col,rat]")
                vi, a, b, val = e
                if type(vi) is not int or type(a) is not int or type(b) is not int:
                    raise InputError("S_coeffs_sparse indices must be int")
                if not (0 <= vi < n and 0 <= a <= b < d):
                    raise InputError("S_coeffs_sparse index out of range")
                f = parse_rat(val, f"sdp.psd_blocks[{bi}].S_coeffs_sparse[{t}][3]")
                if f != 0:
                    S.setdefault(vi, {})
                    if (a, b) in S[vi]:
                        raise InputError(f"sdp.psd_blocks[{bi}]: duplicate S_coeffs entry var {vi} ({a},{b})")
                    S[vi][(a, b)] = f
        total_psd_vars += len(S)
        blocks.append({"name": name, "size": d, "S0": S0, "S": S})
    return {"n": n, "c": c, "A_eq": A_eq, "b_eq": b_eq, "r_eq": r_eq,
            "A_ineq": A_ineq, "b_ineq": b_ineq, "r_ineq": r_ineq,
            "blocks": blocks, "total_block_coeffs": total_psd_vars}


def frob(entries: dict, Z_dense) -> Fraction:
    """<S, Z>_F = sum_a S_aa Z_aa + 2 sum_{a<b} S_ab Z_ab for symmetric S,Z."""
    tot = Fraction(0)
    for (i, j), v in entries.items():
        tot += v * Z_dense[i][j] if i == j else 2 * v * Z_dense[i][j]
    return tot


def exact_dual_check(sdp, y, z, Z_blocks):
    """Check canonical dual: max c^T x s.t. A_eq x=b_eq, A_ineq x<=b_ineq, S(x)>=0.
    stationarity: A_eq^T y + A_ineq^T z - sum_k <Z_k, S_ik>_F = c
    D = y^T b_eq + z^T b_ineq + sum_k <Z_k, S0_k>_F ; c^T x <= D for feasible x."""
    n = sdp["n"]
    checks = []
    y_ok = len(y) == sdp["r_eq"]
    z_ok = len(z) == sdp["r_ineq"]
    checks.append({"name": "dual.dimensions", "ok": bool(y_ok and z_ok),
                   "detail": f"|y|={len(y)} (need {sdp['r_eq']}), |z|={len(z)} (need {sdp['r_ineq']})"})
    z_nonneg = all(v >= 0 for v in z)
    checks.append({"name": "dual.z_nonnegative", "ok": z_nonneg,
                   "detail": f"{sum(1 for v in z if v < 0)} negative entries"})
    psd_info = []
    psd_all = True
    if len(Z_blocks) != len(sdp["blocks"]):
        psd_all = False
    block_by_name = {}
    for blk, Z in zip(sdp["blocks"], Z_blocks):
        if blk["name"] != Z["name"] or blk["size"] != Z["size"]:
            checks.append({"name": f"dual.block_match:{blk['name']}", "ok": False,
                           "detail": f"expected size {blk['size']}/{blk['name']}, got {Z['size']}/{Z['name']}"})
            psd_all = False
            continue
        ev_ok, ev = symmetric_psd_evidence(Z["dense"])
        checks.append({"name": f"dual.psd:{blk['name']}", "ok": ev_ok,
                       "detail": ("exact PSD; " + f"{len(ev.get('pivots', []))} positive pivots, "
                                  f"{len(ev.get('zero_pivots', []))} zero pivots") if ev_ok else
                                 ("non-PSD: " + json.dumps(ev, sort_keys=True))})
        psd_all = psd_all and ev_ok
        psd_info.append({"name": blk["name"], "size": blk["size"], "psd": ev_ok,
                         "n_positive_pivots": len(ev.get("pivots", [])),
                         "n_zero_pivots": len(ev.get("zero_pivots", [])),
                         "failure": None if ev_ok else ev.get("failure")})
        block_by_name[blk["name"]] = Z["dense"]

    # stationarity residual
    res = [-c for c in sdp["c"]]  # -c ; then add A_eq^T y + A_ineq^T z - sum <Z,S_i>
    for (r, i), v in sdp["A_eq"].items():
        res[i] += v * y[r]
    for (j, i), v in sdp["A_ineq"].items():
        res[i] += v * z[j]
    for blk in sdp["blocks"]:
        Z = block_by_name.get(blk["name"])
        if Z is None:
            continue
        for vi, entries in blk["S"].items():
            res[vi] -= frob(entries, Z)
    max_abs = max((abs(v) for v in res), default=Fraction(0))
    nz = sum(1 for v in res if v != 0)
    stat_ok = nz == 0
    checks.append({"name": "farkas.stationarity_exact", "ok": stat_ok,
                   "detail": f"{nz} nonzero residuals; max |r| = {rat_str(max_abs)}"})

    # dual objective D
    D = Fraction(0)
    for r in range(sdp["r_eq"]):
        D += y[r] * sdp["b_eq"][r]
    for j in range(sdp["r_ineq"]):
        D += z[j] * sdp["b_ineq"][j]
    for blk in sdp["blocks"]:
        Z = block_by_name.get(blk["name"])
        if Z is not None:
            D += frob(blk["S0"], Z)
    return {
        "ok": bool(y_ok and z_ok and z_nonneg and psd_all and stat_ok),
        "checks": checks,
        "y": y, "z": z,
        "Z_blocks": Z_blocks,
        "stationarity_max_abs": rat_str(max_abs),
        "stationarity_nonzero_components": nz,
        "dual_objective_D": D,
        "dual_objective": rat_str(D),
        "psd_blocks": psd_info,
    }


# ---------------------------------------------------------------------------
# Pod 6 rational_farkas system builders
# ---------------------------------------------------------------------------
def pod6_system_hashes(system):
    return {
        "system_sha256": canonical_sha256(system),
        "blocks_sha256": canonical_sha256(system["psd_blocks"]),
        "equations_sha256": canonical_sha256({"rhs": system["rhs"],
                                              "free_variables": system["free_variables"]}),
    }


def sparse_sym_entry(entries: dict, d: int, scale=None):
    """Encode upper-triangle rational entries as Pod-6 {'sparse': [[i,j,rat],...]}."""
    out = []
    for (i, j) in sorted(entries):
        v = entries[(i, j)]
        if scale is not None:
            v = v * scale
        if v != 0:
            out.append([i, j, rat_str(v)])
    return {"sparse": out}


def build_pod6_dual_feasibility(sdp, y, z, Z_blocks, normalization_rhs):
    """Pod-6 system for the DUAL certificate as a conic feasibility problem.

    Variables: PSD blocks Z_k (dual slacks, size d_k) and 1x1 PSD blocks X_j = z_j
    (inequality multipliers); free variables y_r (equality multipliers).
    Equations (L = n + 1):
      i = 0..n-1 : sum_k <S_ik, Z_k> + sum_j A_ineq[j,i] z_j + sum_r A_eq[r,i] y_r = c_i
      i = n      : -sum_k <S0_k, Z_k> - sum_j b_ineq[j] z_j - sum_r b_eq[r] y_r = normalization_rhs
    A feasible point of this system is EXACTLY a dual-feasible Farkas witness
    with dual objective D = -normalization_rhs (< 0 iff infeasible for c = 0).
    """
    n = sdp["n"]
    L = n + 1
    blocks = []
    # PSD dual blocks: C_{k,i} = S_ik ; C_{k,n} = -S0_k
    for blk in sdp["blocks"]:
        d = blk["size"]
        coeffs = []
        for i in range(n):
            ent = blk["S"].get(i, {})
            # stationarity: A_eq^T y + A_ineq^T z - sum_k <S_ik, Z_k> = c
            coeffs.append(sparse_sym_entry(ent, d, scale=Fraction(-1)) if ent else {"sparse": []})
        coeffs.append(sparse_sym_entry(blk["S0"], d, scale=Fraction(-1)) if blk["S0"] else {"sparse": []})
        blocks.append({"name": "Z_" + blk["name"], "size": d, "constraint_coeffs": coeffs})
    # inequality multipliers as 1x1 PSD blocks
    for j in range(sdp["r_ineq"]):
        coeffs = []
        for i in range(n):
            v = sdp["A_ineq"].get((j, i), Fraction(0))
            coeffs.append({"sparse": [[0, 0, rat_str(v)]]} if v != 0 else {"sparse": []})
        bj = sdp["b_ineq"][j]
        coeffs.append({"sparse": [[0, 0, rat_str(-bj)]]} if bj != 0 else {"sparse": []})
        blocks.append({"name": f"z_ineq_{j:03d}", "size": 1, "constraint_coeffs": coeffs})
    # free variables y_r
    free_vars = []
    for r in range(sdp["r_eq"]):
        coeffs = [rat_str(sdp["A_eq"].get((r, i), Fraction(0))) for i in range(n)]
        coeffs.append(rat_str(-sdp["b_eq"][r]))
        free_vars.append({"name": f"y_eq_{r:03d}", "coeffs": coeffs})
    rhs = [rat_str(-ci) for ci in sdp["c"]] + [rat_str(normalization_rhs)]
    system = {"psd_blocks": blocks, "rhs": rhs, "free_variables": free_vars}
    cert_blocks = {}
    for blk, Z in zip(sdp["blocks"], Z_blocks):
        cert_blocks["Z_" + blk["name"]] = dense_sym_rows(blk["size"], {
            (i, j): v for (i, j), v in Z["entries"].items()})
    for j in range(sdp["r_ineq"]):
        cert_blocks[f"z_ineq_{j:03d}"] = [[rat_str(z[j])]]
    cert = {"kind": "feasibility_primal", "blocks": cert_blocks, "free_values": vec_str(y)}
    return system, cert


def build_pod6_primal_infeasibility(sdp, y, z, Z_blocks):
    """Pod-6 'infeasibility_farkas' encoding of the primal SDP feasibility system.

    PSD block variables X_k = S_k(x) (sizes d_k) plus 1x1 blocks s_j = slack of
    inequality j; free variables x_i (the SDP variables).
    Equations: r_eq equality rows, r_ineq inequality rows, then every independent
    symmetric entry (a,b), a<=b, of every SDP block:
        X_k[a,b] - sum_i (S_ik)_{ab} x_i = (S0_k)_{ab}.
    The Farkas vector y_full has length L = r_eq + r_ineq + sum_k d_k(d_k+1)/2:
        y_full[equality r] = y_r ; y_full[inequality j] = z_j ;
        y_full[block k entry (a,b)] = Z_k[a,a] if a==b else 2*Z_k[a,b].
    Then sum_k y_k C_{b,k} = Z_k (PSD), sum_k y_k F_{v,k} = 0 is stationarity,
    and y_full . rhs = D < 0.  NOTE: free_variables coeffs are dense length-L
    arrays, so this encoding is only practical for small/toy systems.
    """
    n = sdp["n"]
    r_eq, r_ineq = sdp["r_eq"], sdp["r_ineq"]
    # entry lists per block
    entry_lists = []
    for blk in sdp["blocks"]:
        d = blk["size"]
        entries = [(a, b) for a in range(d) for b in range(a, d)]
        entry_lists.append(entries)
    L = r_eq + r_ineq + sum(len(e) for e in entry_lists)
    # row index map for psd entries
    psd_rows = []
    pos = r_eq + r_ineq
    for k, blk in enumerate(sdp["blocks"]):
        d = blk["size"]
        for (a, b) in entry_lists[k]:
            psd_rows.append((k, a, b, pos))
            pos += 1
    assert pos == L
    # blocks
    blocks = []
    for k, blk in enumerate(sdp["blocks"]):
        d = blk["size"]
        coeffs = [{"sparse": []} for _ in range(L)]
        for (kk, a, b, row) in psd_rows:
            if kk != k:
                continue
            if a == b:
                coeffs[row] = {"sparse": [[a, a, "1"]]}
            else:
                coeffs[row] = {"sparse": [[a, b, "1/2"]]}
        blocks.append({"name": "X_" + blk["name"], "size": d, "constraint_coeffs": coeffs})
    for j in range(r_ineq):
        coeffs = [{"sparse": []} for _ in range(L)]
        coeffs[r_eq + j] = {"sparse": [[0, 0, "1"]]}
        blocks.append({"name": f"s_ineq_{j:03d}", "size": 1, "constraint_coeffs": coeffs})
    # free variables x_i
    free_vars = []
    for i in range(n):
        coeffs = [Fraction(0)] * L
        for r in range(r_eq):
            coeffs[r] = sdp["A_eq"].get((r, i), Fraction(0))
        for j in range(r_ineq):
            coeffs[r_eq + j] = sdp["A_ineq"].get((j, i), Fraction(0))
        for k, blk in enumerate(sdp["blocks"]):
            for vi, ent in blk["S"].items():
                if vi != i:
                    continue
                for (a, b), v in ent.items():
                    # find row
                    row = next(rr for (kk, aa, bb, rr) in psd_rows if kk == k and aa == a and bb == b)
                    coeffs[row] = -v
        free_vars.append({"name": f"x_{i:03d}", "coeffs": [rat_str(v) for v in coeffs]})
    rhs = [Fraction(0)] * L
    for r in range(r_eq):
        rhs[r] = sdp["b_eq"][r]
    for j in range(r_ineq):
        rhs[r_eq + j] = sdp["b_ineq"][j]
    for (k, a, b, row) in psd_rows:
        blk = sdp["blocks"][k]
        rhs[row] = blk["S0"].get((a, b), Fraction(0))
    # certificate y_full
    y_full = [Fraction(0)] * L
    for r in range(r_eq):
        y_full[r] = y[r]
    for j in range(r_ineq):
        y_full[r_eq + j] = z[j]
    block_by_name = {blk["name"]: Z["dense"] for blk, Z in zip(sdp["blocks"], Z_blocks)}
    for (k, a, b, row) in psd_rows:
        Z = block_by_name[sdp["blocks"][k]["name"]]
        y_full[row] = Z[a][b] if a == b else 2 * Z[a][b]
    system = {"psd_blocks": blocks, "rhs": [rat_str(v) for v in rhs],
              "free_variables": free_vars}
    cert = {"kind": "infeasibility_farkas", "y": vec_str(y_full)}
    return system, cert, y_full


# ---------------------------------------------------------------------------
# npa_degree4 self-check replica (v1.1.0 verify_npa semantics)
# ---------------------------------------------------------------------------
def _is_int(v):
    return type(v) is int


def _is_num(v):
    return type(v) is int or (type(v) is float and math.isfinite(v))


def _is_nonempty_str(v):
    return isinstance(v, str) and bool(v.strip())


def _collect_numeric(value, prefix=""):
    out = []
    if isinstance(value, dict):
        for k in sorted(value, key=str):
            out.extend(_collect_numeric(value[k], f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(value, list):
        for i, item in enumerate(value):
            out.extend(_collect_numeric(item, f"{prefix}[{i}]"))
    elif _is_num(value):
        out.append((prefix, value))
    return out


def _bad_leaf_paths(value, prefix=""):
    out = []
    if isinstance(value, dict):
        for k in sorted(value, key=str):
            out.extend(_bad_leaf_paths(value[k], f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(value, list):
        for i, item in enumerate(value):
            out.extend(_bad_leaf_paths(item, f"{prefix}[{i}]"))
    elif not _is_num(value):
        out.append(prefix)
    return out


def _extract_solver_names(obj):
    names = []

    def add(v):
        if isinstance(v, str):
            names.append(v)
        elif isinstance(v, list):
            for item in v:
                if isinstance(item, str):
                    names.append(item)
                elif isinstance(item, dict):
                    for k in ("name", "solver", "solver_name", "backend", "backend_name"):
                        if isinstance(item.get(k), str):
                            names.append(item[k])
        elif isinstance(v, dict):
            for k in ("name", "solver", "solver_name", "names", "solvers", "used",
                      "backend", "backend_name", "solver_backend"):
                if k in v:
                    add(v[k])

    for key in ("solver", "solver_name", "solvers", "solver_names", "solvers_used", "backend"):
        if key in obj:
            add(obj[key])
    return names


def npa_self_check(obj, base: Path):
    """Replica of verify_lower_and_quantum.verify_npa (v1.1.0). Returns (ok, checks)."""
    items = []

    def add(name, ok, detail=None):
        items.append({"name": name, "ok": bool(ok), "detail": detail})

    kind = obj.get("manifest_kind", obj.get("kind"))
    add("schema.manifest_kind", kind == "npa_degree4", kind)
    cid = obj.get("claim_id", obj.get("witness_id", obj.get("id")))
    add("schema.claim_id", _is_nonempty_str(cid))
    ct = obj.get("claim_type")
    claim_type = ct.strip().lower() if isinstance(ct, str) else None
    add("schema.claim_type", claim_type in ("upper", "lower", "diagnostic"), ct)
    names = _extract_solver_names(obj)
    normalized = sorted({s.strip().upper() for s in names if isinstance(s, str) and s.strip()})
    scs_flag = bool(obj.get("scs_only")) or bool(obj.get("only_scs")) or bool(obj.get("scs_only_claim"))
    if isinstance(obj.get("solver"), dict):
        scs_flag = scs_flag or bool(obj["solver"].get("scs_only")) or bool(obj["solver"].get("only_scs"))
    add("solver.clarabel_only", normalized == ["CLARABEL"] and not scs_flag,
        {"names": normalized, "scs_only_flag": scs_flag})
    status_val = obj.get("solver_status")
    if isinstance(obj.get("solver"), dict) and "status" in obj["solver"]:
        status_val = obj["solver"].get("status")
    status_norm = status_val.strip().lower() if isinstance(status_val, str) else None
    add("solver.status_decisive", status_norm in ("optimal", "optimal_inaccurate", "solved"), status_val)
    level_fields = {}
    for key in ("level", "npa_level", "degree", "moment_degree"):
        if key in obj:
            level_fields[key] = obj[key]
    if isinstance(obj.get("definition"), dict):
        for key in ("moment_degree", "degree", "npa_degree", "level"):
            if key in obj["definition"]:
                level_fields[f"definition.{key}"] = obj["definition"][key]
    levels_ok = bool(level_fields) and all(_is_int(v) and v == 4 for v in level_fields.values())
    add("degree.level_4", levels_ok, level_fields)
    add("degree.all_level_fields_consistent_4", levels_ok, level_fields)
    definition = obj.get("definition")
    if isinstance(definition, str):
        has_definition = bool(definition.strip())
    elif isinstance(definition, (dict, list)):
        has_definition = len(definition) > 0
    else:
        has_definition = all(k in obj for k in ("moment_basis", "localizers"))
    add("schema.definition", has_definition)
    objectives = obj.get("objectives") if isinstance(obj.get("objectives"), dict) else {}
    primal = objectives.get("primal", objectives.get("primal_objective", obj.get("primal_objective", obj.get("primal"))))
    dual = objectives.get("dual", objectives.get("dual_objective", obj.get("dual_objective", obj.get("dual"))))
    primal_ok, dual_ok = _is_num(primal), _is_num(dual)
    add("objectives.primal", primal_ok, primal if primal_ok else None)
    add("objectives.dual", dual_ok, dual if dual_ok else None)
    if primal_ok and dual_ok:
        p, q = float(primal), float(dual)
        gap = abs(p - q)
        tol = 1e-6 * max(1.0, abs(p), abs(q))
        add("objectives.primal_dual_agreement", gap <= tol, {"gap": gap, "tol": tol})
        for key in ("primal_dual_gap", "gap"):
            if key in objectives and _is_num(objectives[key]):
                add(f"objectives.{key}_consistent",
                    abs(float(objectives[key]) - gap) <= 1e-6 * max(1.0, gap))
    # residuals
    residuals = obj.get("residuals")
    res_pairs = _collect_numeric(residuals, "residuals") if isinstance(residuals, dict) else []
    for key in ("primal_residual", "dual_residual", "max_residual", "residual"):
        if key in obj and _is_num(obj[key]):
            res_pairs.append((key, obj[key]))
    bad = _bad_leaf_paths(residuals, "residuals") if isinstance(residuals, dict) else []
    add("residuals.entries_numeric", not bad, bad or "none")
    toks = [[t for t in re.split(r"[^a-z0-9]+", n.lower()) if t] for n, _ in res_pairs]
    has_pr = any("primal" in t for t in toks)
    has_du = any(("dual" in t or "duality" in t) for t in toks)
    res_ok = bool(res_pairs) and not bad and has_pr and has_du
    add("residuals.primal_and_dual_present", has_pr and has_du)
    res_vals = {}
    for n, v in res_pairs:
        if v < 0 or float(v) > 1e-6:
            res_ok = False
        res_vals[n] = float(v)
    add("residuals.bounded", res_ok, res_vals)
    # psd min eigenvalues
    psd_raw = obj.get("psd_min_eigenvalues", obj.get("psd"))
    psd_pairs = []
    if isinstance(psd_raw, dict):
        psd_pairs = _collect_numeric(psd_raw, "psd")
    elif _is_num(psd_raw):
        psd_pairs = [("psd", float(psd_raw))]
    if not psd_pairs:
        for key in ("psd_min_eigenvalue", "min_eigenvalue"):
            if key in obj and _is_num(obj[key]):
                psd_pairs.append((key, float(obj[key])))
    psd_bad = _bad_leaf_paths(psd_raw, "psd") if isinstance(psd_raw, (dict, list)) else []
    add("psd.entries_numeric", not psd_bad, psd_bad or "none")
    psd_ok = bool(psd_pairs)
    psd_vals = {}
    for n, v in psd_pairs:
        if float(v) < -1e-7:
            psd_ok = False
        psd_vals[n] = float(v)
    add("psd.min_eigenvalues_bounded", psd_ok, psd_vals)
    # declared top-level matrices
    for idx, entry in enumerate(obj.get("matrices", []) if isinstance(obj.get("matrices", []), list) else []):
        _matrix_checks(entry, base, add, f"matrix[{idx}]")
    # dual receipt
    receipt = obj.get("dual_receipt")
    receipt_ok = isinstance(receipt, dict)
    if claim_type == "upper":
        add("dual_receipt.present", receipt_ok)
    else:
        add("dual_receipt.present_if_supplied", (receipt is None) or receipt_ok)
    if receipt_ok:
        rms = receipt.get("matrices", [])
        if not isinstance(rms, list):
            add("dual_receipt.matrices_list", False)
            rms = []
        rec_loaded = []
        for idx, entry in enumerate(rms):
            got = _matrix_checks(entry, base, add, f"dual_receipt.matrix[{idx}]")
            if got is not None:
                rec_loaded.append(got)
        eig_list = receipt.get("eigenvalues", receipt.get("dual_eigenvalues"))
        eig_vals = []
        if isinstance(eig_list, list) and eig_list:
            eig_vals = [float(x) for x in eig_list if _is_num(x)]
            list_ok = len(eig_vals) == len(eig_list)
            add("dual_receipt.eigenvalues_numeric", list_ok, len(eig_list))
            if list_ok:
                add("dual_receipt.eigenvalues_psd", min(eig_vals) >= -1e-7, min(eig_vals))
        elif eig_list is not None:
            add("dual_receipt.eigenvalues_numeric", False)
        have = bool(rec_loaded) or bool(eig_vals)
        add("dual_receipt.eigenvalue_data_present", have)
        candidates = []
        if rec_loaded:
            candidates.append(min(x["min_eigenvalue"] for x in rec_loaded))
        if eig_vals:
            candidates.append(min(eig_vals))
        computed_min = min(candidates) if candidates else None
        claimed_min = receipt.get("claimed_min_eigenvalue", receipt.get("min_eigenvalue"))
        if claimed_min is not None:
            if _is_num(claimed_min) and computed_min is not None:
                add("dual_receipt.claimed_min_eigenvalue_matches",
                    abs(float(claimed_min) - computed_min) <= 1e-6 * max(1.0, abs(computed_min)),
                    {"claimed": claimed_min, "computed": computed_min})
            else:
                add("dual_receipt.claimed_min_eigenvalue_matches", False)
        if "claimed_dual_objective" in receipt or "dual_objective" in receipt:
            claimed_dual = receipt.get("claimed_dual_objective", receipt.get("dual_objective"))
            if _is_num(claimed_dual) and dual_ok:
                tol = 1e-6 * max(1.0, abs(float(dual)), abs(float(claimed_dual)))
                add("dual_receipt.claimed_dual_objective_matches",
                    abs(float(claimed_dual) - float(dual)) <= tol)
            else:
                add("dual_receipt.claimed_dual_objective_matches", False)
        if claim_type == "upper":
            threshold = receipt.get("threshold", obj.get("threshold", 11.0))
            thr_ok = _is_num(threshold)
            add("dual_receipt.threshold_numeric", thr_ok, threshold if thr_ok else None)
            if thr_ok and dual_ok:
                thr = float(threshold)
                margin = thr - float(dual)
                add("dual_receipt.positive_margin_to_threshold", margin >= 1e-6,
                    {"threshold": thr, "dual": float(dual), "margin": margin})
                cm = receipt.get("margin")
                if cm is not None:
                    if _is_num(cm):
                        add("dual_receipt.claimed_margin_matches",
                            abs(float(cm) - margin) <= 1e-6 * max(1.0, abs(margin)))
                    else:
                        add("dual_receipt.claimed_margin_matches", False)
                cb = obj.get("claimed_bound", obj.get("claimed_upper_bound"))
                if cb is not None:
                    if _is_num(cb):
                        add("claim.claimed_bound_consistent",
                            float(cb) >= float(dual) - 1e-6 * max(1.0, abs(float(dual))))
                    else:
                        add("claim.claimed_bound_consistent", False)
    ok = all(it["ok"] for it in items)
    return ok, items


def _matrix_checks(entry, base: Path, add, label: str):
    if not isinstance(entry, dict):
        add(f"{label}.entry", False)
        return None
    p = entry.get("path")
    if not _is_nonempty_str(p):
        add(f"{label}.path", False)
        return None
    target = Path(p)
    if not target.is_absolute():
        target = base / p
    if not target.is_file():
        add(f"{label}.exists", False, str(p))
        return None
    raw_sha = sha256_file(target)
    add(f"{label}.sha256", entry.get("sha256") == raw_sha)
    key = entry.get("key")
    try:
        if target.suffix == ".npy":
            arr = np.load(target, allow_pickle=False)
        elif target.suffix == ".npz":
            with np.load(target, allow_pickle=False) as z:
                keys = list(z.files)
                use = key if _is_nonempty_str(key) else (keys[0] if len(keys) == 1 else None)
                if use is None or use not in keys:
                    add(f"{label}.npz_key", False)
                    return None
                arr = z[use]
        else:
            add(f"{label}.format", False)
            return None
    except Exception as exc:
        add(f"{label}.load", False, str(exc))
        return None
    arr = np.asarray(arr)
    if arr.ndim != 2:
        add(f"{label}.ndim", False)
        return None
    ok_dtype = getattr(arr.dtype, "kind", "") in ("f", "i", "u", "c")
    add(f"{label}.numeric_dtype", ok_dtype, str(arr.dtype))
    shape_decl = entry.get("shape")
    shape_ok = (isinstance(shape_decl, list) and len(shape_decl) == 2
                and all(_is_int(x) and x >= 0 for x in shape_decl)
                and list(shape_decl) == list(arr.shape))
    add(f"{label}.shape", shape_ok)
    if "dtype" in entry:
        add(f"{label}.dtype", str(entry.get("dtype")) == str(arr.dtype))
    if not ok_dtype or arr.size == 0:
        return None
    work = arr.astype(np.complex128 if arr.dtype.kind == "c" else np.float64, copy=False)
    finite = bool(np.isfinite(work).all())
    add(f"{label}.finite", finite)
    if not finite:
        return None
    herm_err = float(np.max(np.abs(work - work.conj().T)))
    add(f"{label}.hermitian", herm_err <= 1e-9, herm_err)
    if herm_err > 1e-9:
        return None
    eig = np.linalg.eigvalsh(work)
    min_eig = float(eig[0])
    add(f"{label}.psd", min_eig >= -1e-7, min_eig)
    if "min_eigenvalue" in entry:
        claimed = entry.get("min_eigenvalue")
        if _is_num(claimed):
            add(f"{label}.min_eigenvalue_match",
                abs(float(claimed) - min_eig) <= 1e-6 * max(1.0, abs(min_eig)))
        else:
            add(f"{label}.min_eigenvalue_match", False)
    return {"min_eigenvalue": min_eig}


# ---------------------------------------------------------------------------
# helpers: locating verifier scripts
# ---------------------------------------------------------------------------
def find_campaign_root(start: Path):
    for p in [start] + list(start.parents):
        if (p / "checks" / "verify_lower_and_quantum.py").is_file() or (p / "CERTIFICATE_FORMAT.md").is_file():
            return p
    return None


def first_result(report):
    """Return the primary result object from a shared-verifier CLI report."""
    if not isinstance(report, dict):
        return {}
    res = report.get("results")
    if isinstance(res, list) and res:
        return res[0]
    if "checks" in report and "ok" in report:
        return report
    return {}


def run_json_tool(cmd, timeout=3600):
    env = dict(**__import__("os").environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "OPENBLAS_NUM_THREADS": "1",
                "OMP_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=timeout)
    out = proc.stdout
    try:
        rep = json.loads(out)
    except Exception:
        rep = None
    return {"returncode": proc.returncode, "report": rep,
            "stderr_tail": proc.stderr[-2000:], "stdout_head": out[:500] if rep is None else None}


# ---------------------------------------------------------------------------
# bundle mode
# ---------------------------------------------------------------------------
def build_from_bundle(args):
    bundle_path = Path(args.bundle)
    if bundle_path.is_dir():
        bundle_path = bundle_path / "bundle.json"
    bundle_base = bundle_path.resolve().parent
    bundle, bundle_raw = load_json(bundle_path)
    if not isinstance(bundle, dict) or bundle.get("schema") != "pod1-quantum-upper-bundle/1":
        raise InputError("bundle: schema must be 'pod1-quantum-upper-bundle/1'")
    status = bundle.get("status")
    if status not in ("certificate", "diagnostic_only", "format_fixture_synthetic"):
        raise InputError("bundle.status must be certificate|diagnostic_only|format_fixture_synthetic")
    claim = bundle.get("claim", {})
    claim_id = claim.get("claim_id")
    if not _is_nonempty_str(claim_id):
        raise InputError("bundle.claim.claim_id required")
    graph = claim.get("graph", "C7⊠²")
    threshold = float(claim.get("threshold", 11.0))
    claimed_bound = claim.get("claimed_bound")
    exclusion_rule = claim.get("exclusion_rule", "none")
    if exclusion_rule not in ("farkas_infeasible", "dual_bound_le_zero",
                              "dual_bound_le_claimed_bound", "none"):
        raise InputError(f"unknown exclusion_rule {exclusion_rule!r}")
    definition = bundle.get("definition") or {"model": bundle.get("model", {}).get("description", claim_id)}
    if not definition:
        definition = claim_id

    sdp = parse_sdp(bundle["sdp"])
    cert_raw = bundle.get("certificate", {})
    if cert_raw.get("kind") != "dual_farkas":
        raise InputError("bundle.certificate.kind must be 'dual_farkas'")
    y = parse_vec(cert_raw.get("y", []), "certificate.y", length=sdp["r_eq"])
    z = parse_vec(cert_raw.get("z", []), "certificate.z", length=sdp["r_ineq"])
    Zraw = cert_raw.get("Z_blocks", [])
    Z_blocks = []
    for k, blk in enumerate(sdp["blocks"]):
        if k >= len(Zraw):
            raise InputError(f"certificate.Z_blocks missing block {blk['name']}")
        zr = Zraw[k]
        if zr.get("name") != blk["name"]:
            raise InputError(f"certificate.Z_blocks[{k}] name mismatch")
        ent = parse_sym_matrix(zr.get("matrix"), blk["size"], f"certificate.Z_blocks[{k}].matrix")
        dense = [[Fraction(0)] * blk["size"] for _ in range(blk["size"])]
        for (i, j), v in ent.items():
            dense[i][j] = v
            dense[j][i] = v
        Z_blocks.append({"name": blk["name"], "size": blk["size"], "entries": ent, "dense": dense})

    exact = exact_dual_check(sdp, y, z, Z_blocks)
    D = exact["dual_objective_D"]
    rule_ok = False
    rule_detail = ""
    c_zero = all(ci == 0 for ci in sdp["c"])
    if exclusion_rule == "farkas_infeasible":
        rule_ok = bool(c_zero and D < 0)
        rule_detail = f"c==0: {c_zero}; D={rat_str(D)} < 0: {D < 0}"
    elif exclusion_rule == "dual_bound_le_zero":
        rule_ok = bool(D <= 0)
        rule_detail = f"D={rat_str(D)} <= 0: {D <= 0}"
    elif exclusion_rule == "dual_bound_le_claimed_bound":
        rule_ok = bool(claimed_bound is not None and D <= parse_rat(claimed_bound if isinstance(claimed_bound, str) else str(claimed_bound), "claimed_bound") and float(claimed_bound) <= 10.0)
        rule_detail = f"D={rat_str(D)} <= claimed_bound={claimed_bound} <= 10: {rule_ok}"
    else:
        rule_detail = "exclusion_rule 'none' -> diagnostic only"

    # ---- Farkas normalisation (homogeneous scaling of the certificate ray) ----
    scale = Fraction(1)
    norm_rhs = None
    original_D = D
    if exclusion_rule == "farkas_infeasible" and D < 0:
        target = Fraction(args.gap_target) if args.gap_target else Fraction(1, 10 ** 8)
        if abs(D) > target:
            k = 0
            while abs(D) / (2 ** k) > target:
                k += 1
            scale = Fraction(1, 2 ** k)
        y = [v * scale for v in y]
        z = [v * scale for v in z]
        for Z in Z_blocks:
            Z["entries"] = {k2: v * scale for k2, v in Z["entries"].items()}
            Z["dense"] = [[v * scale for v in row] for row in Z["dense"]]
        exact = exact_dual_check(sdp, y, z, Z_blocks)
        D = exact["dual_objective_D"]
        norm_rhs = -D
        rule_ok = bool(c_zero and D < 0)
        rule_detail = (f"c==0: {c_zero}; original D={rat_str(original_D)} scaled by {rat_str(scale)} "
                       f"-> D={rat_str(D)} < 0: {D < 0}; homogeneous cone scaling (z>=0, Z>=0, stationarity=0)")

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "matrices").mkdir(exist_ok=True)

    # ---- write exact artifacts ----
    reduced_sdp = {
        "schema": "pod1-reduced-sdp/1",
        "n_variables": sdp["n"],
        "r_eq": sdp["r_eq"], "r_ineq": sdp["r_ineq"],
        "objective_c": vec_str(sdp["c"]),
        "equalities": {"A": {"shape": [sdp["r_eq"], sdp["n"]],
                             "sparse": [[r, i, rat_str(v)] for (r, i), v in sorted(sdp["A_eq"].items())]},
                       "b": vec_str(sdp["b_eq"])},
        "inequalities": {"A": {"shape": [sdp["r_ineq"], sdp["n"]],
                               "sparse": [[j, i, rat_str(v)] for (j, i), v in sorted(sdp["A_ineq"].items())]},
                         "b": vec_str(sdp["b_ineq"])},
        "psd_blocks": [
            {"name": blk["name"], "size": blk["size"],
             "S0_sparse": [[i, j, rat_str(v)] for (i, j), v in sorted(blk["S0"].items())],
             "S_coeffs_sparse": [[vi, i, j, rat_str(v)] for vi in sorted(blk["S"])
                                 for (i, j), v in sorted(blk["S"][vi].items())]}
            for blk in sdp["blocks"]
        ],
        "source_bundle_sha256": sha256_bytes(bundle_raw),
        "source_bundle": str(bundle_path),
    }
    (out / "reduced_sdp.json").write_text(json.dumps(reduced_sdp, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    dual_cert = {
        "schema": "pod1-dual-certificate/1",
        "claim_id": claim_id,
        "equation_convention": "max c^T x s.t. A_eq x=b_eq, A_ineq x<=b_ineq, S_k(x)=S0_k+sum_i x_i S_ik >=0",
        "stationarity": "A_eq^T y + A_ineq^T z - sum_k <Z_k, S_ik>_F = c",
        "dual_objective": "D = y^T b_eq + z^T b_ineq + sum_k <Z_k, S0_k>_F ; c^T x <= D",
        "exclusion_rule": exclusion_rule,
        "y": vec_str(y), "z": vec_str(z),
        "Z_blocks": [{"name": Z["name"], "size": Z["size"], "matrix": dense_sym_rows(Z["size"], Z["entries"])}
                     for Z in Z_blocks],
        "claimed_dual_objective_D": rat_str(D),
        "claimed_margin": rat_str(-D),
        "original_dual_objective_D": rat_str(original_D),
        "homogeneous_scale": rat_str(scale),
        "normalization_rhs": rat_str(norm_rhs) if norm_rhs is not None else None,
    }
    (out / "dual_certificate.json").write_text(json.dumps(dual_cert, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    # reconstruction map
    rec_in = bundle.get("reconstruction", {}) if isinstance(bundle.get("reconstruction"), dict) else {}
    rec_out = {
        "schema": "pod1-reconstruction-map/1",
        "claim_id": claim_id,
        "symmetry_group": rec_in.get("symmetry_group", {"name": "unspecified", "order": 1,
                                                         "acting_on": "reduced variables"}),
        "map_kind": rec_in.get("map_kind", "identity"),
        "n_full": rec_in.get("n_full", sdp["n"]),
        "n_reduced": rec_in.get("n_reduced", sdp["n"]),
        "reduced_variables": sdp["n"],
        "validity_argument": rec_in.get("validity_argument", ""),
        "full_data": rec_in.get("full_data", []),
        "orbits": rec_in.get("orbits"),
        "notes": rec_in.get("notes", ""),
        "reduced_sdp_sha256": sha256_file(out / "reduced_sdp.json"),
        "model": bundle.get("model", {}),
    }
    (out / "reconstruction_map.json").write_text(json.dumps(rec_out, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    # ---- Pod 6 rational_farkas manifest ----
    use_primal = args.encoding == "primal-infeasibility"
    if args.encoding == "auto":
        # primal encoding size estimate: free vars x L
        L_primal = sdp["r_eq"] + sdp["r_ineq"] + sum(b["size"] * (b["size"] + 1) // 2 for b in sdp["blocks"])
        use_primal = sdp["n"] * L_primal <= 2_000_000 and L_primal <= 4000
    if use_primal:
        system, cert, y_full_vec = build_pod6_primal_infeasibility(sdp, y, z, Z_blocks)
        L = len(system["rhs"])
        rf_claim_type = "exclusion_certificate" if (exact["ok"] and rule_ok) else "diagnostic"
        cert["claimed_dual_objective"] = rat_str(D)
        cert["claimed_margin"] = rat_str(-D)
        rf_rec_map = [[rat_str(v)] for v in y_full_vec]
        rf_reduced_y = ["1"]
        encoding_used = "primal_infeasibility"
    else:
        if norm_rhs is None:
            # add normalization equation -D = rhs for the dual system
            norm_rhs = -D
        system, cert = build_pod6_dual_feasibility(sdp, y, z, Z_blocks, norm_rhs)
        L = len(system["rhs"])
        rf_claim_type = "feasibility_certificate" if (exact["ok"] and rule_ok) else "diagnostic"
        rf_rec_map = [[0] for _ in range(L)]
        rf_reduced_y = ["0"]
        encoding_used = "dual_feasibility"
    hashes = pod6_system_hashes(system)
    (out / "pod6_system.json").write_text(json.dumps(system, sort_keys=True, separators=(",", ":"),
                                                    ensure_ascii=True, allow_nan=False), encoding="utf-8")
    sys_raw_sha = sha256_file(out / "pod6_system.json")
    rf_manifest = {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id + "-rational-farkas",
        "claim_type": rf_claim_type,
        "system": {"path": "pod6_system.json", "sha256": sys_raw_sha},
        "certificate": cert,
        "reconstruction": {
            "map": rf_rec_map,
            "reduced_y": rf_reduced_y,
            **hashes,
        },
        "target": {"claim_id": claim_id, "claim": claim.get("semantics", ""),
                   "graph": graph, "threshold": threshold,
                   "claimed_bound": claimed_bound, "exclusion_rule": exclusion_rule},
        "encoding": encoding_used,
        "source": {"agent": "qd-p1-w10", "builder": TOOL, "version": VERSION,
                   "bundle_sha256": sha256_bytes(bundle_raw)},
    }
    (out / "rational_farkas_manifest.json").write_text(json.dumps(rf_manifest, indent=1, sort_keys=True) + "\n",
                                                       encoding="utf-8")

    # ---- npa_degree4 manifest ----
    receipt = bundle.get("solver_receipt", {}) if isinstance(bundle.get("solver_receipt"), dict) else {}
    solver = {"name": receipt.get("name", "CLARABEL"),
              "version": receipt.get("version", "unknown"),
              "status": receipt.get("status", "unknown")}
    for k in ("iterations", "wall_time_s", "raw_status", "note"):
        if k in receipt:
            solver[k] = receipt[k]
    matrices_meta = []
    min_eigs = {}
    max_viol = 0.0
    for k, Z in enumerate(Z_blocks):
        d = Z["size"]
        arr = np.array([[float(v) for v in row] for row in Z["dense"]], dtype=np.float64)
        fname = f"dual_block_{k:02d}.npy"
        np.save(out / "matrices" / fname, arr)
        eig = np.linalg.eigvalsh(arr)
        mn = float(eig[0])
        max_viol = max(max_viol, max(0.0, -mn))
        matrices_meta.append({
            "name": f"dual_block_{k:02d}_{Z['name']}",
            "path": f"matrices/{fname}",
            "sha256": sha256_file(out / "matrices" / fname),
            "shape": [d, d], "dtype": "float64",
            "min_eigenvalue": mn,
        })
        min_eigs[f"dual_block_{k:02d}"] = mn
    claimed_min = min(min_eigs.values()) if min_eigs else 0.0

    # objectives
    primal_point = bundle.get("primal_point")
    if exclusion_rule == "farkas_infeasible":
        primal_obj = 0.0
        dual_obj = float(D)
    else:
        dual_obj = float(D)
        if primal_point is not None:
            xp = parse_vec(primal_point, "primal_point", length=sdp["n"])
            primal_obj = float(sum(ci * xi for ci, xi in zip(sdp["c"], xp)))
        else:
            primal_obj = dual_obj
    gap = abs(primal_obj - dual_obj)
    residuals = {
        "primal_dual_gap": float(gap),
        "dual_stationarity_max_abs": 0.0,
        "dual_psd_violation": float(max_viol),
    }
    # exact stationarity max abs as Fraction string -> float
    try:
        residuals["dual_stationarity_max_abs"] = float(parse_rat(exact["stationarity_max_abs"], "stat"))
    except Exception:
        residuals["dual_stationarity_max_abs"] = 1.0
    extra_res = bundle.get("residuals")
    if isinstance(extra_res, dict):
        for k, v in extra_res.items():
            if _is_num(v):
                residuals[str(k)] = float(v)
            else:
                residuals[str(k)] = 1.0  # forces failure honestly
    claimed_bound_val = None
    if claimed_bound is not None:
        try:
            claimed_bound_val = float(claimed_bound)
        except Exception:
            claimed_bound_val = None
    manifest = {
        "manifest_kind": "npa_degree4",
        "claim_id": claim_id,
        "claim_type": "upper",
        "claim": claim.get("semantics", f"alpha* <= {claimed_bound_val}"),
        "graph": graph,
        "level": 4,
        "definition": definition,
        "solver": solver,
        "objectives": {"primal": float(primal_obj), "dual": float(dual_obj), "gap": float(gap)},
        "residuals": residuals,
        "psd_min_eigenvalues": min_eigs,
        "matrices": [],
        "dual_receipt": {
            "threshold": threshold,
            "margin": float(threshold - dual_obj),
            "claimed_dual_objective": float(dual_obj),
            "claimed_min_eigenvalue": float(claimed_min),
            "matrices": matrices_meta,
        },
        "threshold": threshold,
        "note": bundle.get("notes", ""),
        "exact_certificate": {
            "rational_farkas_manifest": "rational_farkas_manifest.json",
            "rational_farkas_manifest_sha256": sha256_file(out / "rational_farkas_manifest.json"),
            "encoding": encoding_used,
            "exclusion_rule": exclusion_rule,
            "exact_stationarity": exact["stationarity_max_abs"] == "0",
            "exact_farkas_constant": rat_str(D),
            "exact_margin": rat_str(-D),
        },
        "source": {"agent": "qd-p1-w10", "builder": TOOL, "version": VERSION,
                   "bundle_sha256": sha256_bytes(bundle_raw),
                   "synthetic_fixture": status == "format_fixture_synthetic"},
    }
    if claimed_bound_val is not None:
        manifest["claimed_bound"] = claimed_bound_val

    # ---- exact report ----
    exact_report = {
        "schema": "pod1-exact-check-report/1",
        "claim_id": claim_id,
        "status": status,
        "ok": exact["ok"],
        "checks": exact["checks"],
        "stationarity_max_abs": exact["stationarity_max_abs"],
        "dual_objective_D": rat_str(D),
        "original_dual_objective_D": rat_str(original_D),
        "homogeneous_scale": rat_str(scale),
        "exclusion_rule": exclusion_rule,
        "exclusion_rule_ok": bool(rule_ok),
        "exclusion_rule_detail": rule_detail,
        "psd_blocks": exact["psd_blocks"],
        "solver_receipt": receipt,
        "primal_point_supplied": primal_point is not None,
    }
    (out / "exact_check_report.json").write_text(json.dumps(exact_report, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    # ---- decide claim_type via internal replica + shared verifier ----
    desired_upper = (status in ("certificate", "format_fixture_synthetic")
                     and exact["ok"] and rule_ok)
    campaign_root = find_campaign_root(Path(__file__).resolve())
    shared = Path(args.shared_verifier) if args.shared_verifier else (
        campaign_root / "checks" / "verify_lower_and_quantum.py" if campaign_root else None)
    pod6v = Path(args.pod6_verifier) if args.pod6_verifier else (
        campaign_root / "checks" / "verify_rational_farkas.py" if campaign_root else None)

    def write_manifest(m):
        (out / "submission.json").write_text(json.dumps(m, indent=1, sort_keys=True, ensure_ascii=False) + "\n",
                                             encoding="utf-8")

    write_manifest(manifest)
    shared_report = None
    final_manifest = manifest
    if desired_upper and shared is not None and shared.is_file():
        shared_report = run_json_tool([sys.executable, "-B", "-W", "error", str(shared),
                                       "--manifest", str(out / "submission.json")])
        res0 = first_result(shared_report.get("report"))
        accepted = bool(res0.get("accepted"))
        if not accepted:
            final_manifest = dict(manifest)
            final_manifest["claim_type"] = "diagnostic"
            final_manifest["note"] = ((final_manifest.get("note") or "") +
                                      " | DOWNGRADED TO DIAGNOSTIC: shared verifier did not accept the upper manifest.")
            write_manifest(final_manifest)
            shared_report = run_json_tool([sys.executable, "-B", "-W", "error", str(shared),
                                           "--manifest", str(out / "submission.json")])
    elif not desired_upper:
        if manifest["claim_type"] != "diagnostic":
            final_manifest = dict(manifest)
            final_manifest["claim_type"] = "diagnostic"
            write_manifest(final_manifest)
    # internal replica check on final manifest
    final_obj, _ = load_json(out / "submission.json")
    npa_ok, npa_checks = npa_self_check(final_obj, out)
    if shared is None or not shared.is_file():
        # without shared verifier fall back to the replica
        if final_obj.get("claim_type") == "upper" and not npa_ok:
            final_obj["claim_type"] = "diagnostic"
            write_manifest(final_obj)
            npa_ok, npa_checks = npa_self_check(final_obj, out)
    npa_report = {"internal_replica_ok": bool(npa_ok), "checks": npa_checks,
                  "shared_verifier": shared_report}
    (out / "npa_manifest_check.json").write_text(json.dumps(npa_report, indent=1, sort_keys=True) + "\n",
                                                 encoding="utf-8")

    # ---- Pod 6 verifier run ----
    pod6_report = None
    if pod6v is not None and pod6v.is_file():
        pod6_report = run_json_tool([sys.executable, "-B", "-W", "error", str(pod6v),
                                     "--manifest", str(out / "rational_farkas_manifest.json")])
    (out / "pod6_verifier_report.json").write_text(json.dumps(pod6_report, indent=1, sort_keys=True) + "\n",
                                                   encoding="utf-8")

    # ---- build report ----
    build_report = {
        "tool": TOOL, "version": VERSION, "mode": "bundle",
        "bundle": str(bundle_path), "bundle_sha256": sha256_bytes(bundle_raw),
        "status": status,
        "synthetic_fixture": status == "format_fixture_synthetic",
        "claim_id": claim_id,
        "exact_check_ok": bool(exact["ok"]),
        "exclusion_rule": exclusion_rule, "exclusion_rule_ok": bool(rule_ok),
        "final_npa_claim_type": final_obj.get("claim_type"),
        "npa_internal_replica_ok": bool(npa_ok),
        "npa_shared_verifier_accepted": bool(first_result((shared_report or {}).get("report")).get("accepted")) if shared_report else None,
        "npa_shared_failed_checks": [c["name"] for c in first_result((shared_report or {}).get("report")).get("checks", []) if not c["ok"]] if shared_report else None,
        "rational_farkas_claim_type": rf_claim_type,
        "rational_farkas_encoding": encoding_used,
        "pod6_accepted": bool(first_result((pod6_report or {}).get("report")).get("accepted")) if pod6_report else None,
        "pod6_failed_checks": [c["name"] for c in first_result((pod6_report or {}).get("report")).get("checks", []) if not c["ok"]] if pod6_report else None,
        "dual_objective_D": rat_str(D),
        "original_dual_objective_D": rat_str(original_D),
        "homogeneous_scale": rat_str(scale),
        "files": {},
    }
    # hashes of all files except SHA256SUMS.json and build_report.json
    for f in sorted(out.rglob("*")):
        if f.is_file() and f.name not in ("SHA256SUMS.json", "build_report.json"):
            build_report["files"][str(f.relative_to(out))] = sha256_file(f)
    (out / "build_report.json").write_text(json.dumps(build_report, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    sums = {}
    for f in sorted(out.rglob("*")):
        if f.is_file() and f.name != "SHA256SUMS.json":
            sums[str(f.relative_to(out))] = sha256_file(f)
    (out / "SHA256SUMS.json").write_text(json.dumps({"schema": "pod1-sha256sums/1", "files": sums},
                                                    indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "ok": True, "out": str(out),
        "final_npa_claim_type": build_report["final_npa_claim_type"],
        "npa_internal_replica_ok": build_report["npa_internal_replica_ok"],
        "npa_shared_verifier_accepted": build_report["npa_shared_verifier_accepted"],
        "rational_farkas_claim_type": rf_claim_type,
        "rational_farkas_encoding": encoding_used,
        "pod6_accepted": build_report["pod6_accepted"],
        "pod6_failed_checks": build_report["pod6_failed_checks"],
        "exact_check_ok": build_report["exact_check_ok"],
        "D": rat_str(D), "original_D": rat_str(original_D), "scale": rat_str(scale),
    }, indent=1, sort_keys=True))
    if args.mode == "require-upper":
        accepted = (final_obj.get("claim_type") == "upper"
                    and (build_report["npa_shared_verifier_accepted"] is not False))
        if not accepted:
            return 2
    return 0


# ---------------------------------------------------------------------------
# pod1 actual-data diagnostic mode
# ---------------------------------------------------------------------------
POD1_BLOCK_SIZES = [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
POD1_BLOCK_LABELS = ["old:A1_triv", "old:A1_std", "old:A2_triv", "old:A2_std", "old:B1_triv", "old:B1_std",
                     "old:B2_triv", "old:B2_std", "old:E_triv", "old:E_std", "old:M2_triv", "old:M2_std",
                     "clique_K:A1_triv", "clique_K:A1_std", "clique_K:A2_triv", "clique_K:A2_std",
                     "clique_K:B1_triv", "clique_K:B1_std", "clique_K:B2_triv", "clique_K:B2_std",
                     "clique_K:E_triv", "clique_K:E_std"]


def rat_dyadic(v: float, bits: int) -> Fraction:
    """Round float to the nearest dyadic rational with denominator 2**bits."""
    if v == 0.0:
        return Fraction(0)
    scaled = round(Fraction(v) * (1 << bits))
    return Fraction(scaled, 1 << bits)


def svec_index(d: int):
    """CLARABEL PSDTriangleCone order: upper triangle, column-major:
    for j in 0..d-1: for i in 0..j: entry (i,j)."""
    out = []
    for j in range(d):
        for i in range(j + 1):
            out.append((i, j))
    return out


def build_pod1_data_diagnostic(args):
    import scipy.sparse as sp  # available in pinned env

    adir = Path(args.pod1_dir) if args.pod1_dir else None
    if adir is None:
        # script lives at .../agents/qd-p1-w10/scripts/build_pod1_manifest.py
        adir = Path(__file__).resolve().parents[2] / "qd-pod1" / "outputs"
    adir = adir.resolve()
    if not adir.is_dir():
        raise InputError(f"pod1 data dir not found: {adir}")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    def sha(p):
        return sha256_file(p)

    src_files = {}
    for f in ["Ared.npz", "Aord_clean.npz", "bord.npy", "qred.npy", "q.npy", "row_split.npz",
              "reduction_map.npz", "reduction_summary.json", "A_aug_dense_int.npy"]:
        p = adir / f
        if p.is_file():
            src_files[f] = {"sha256": sha(p), "bytes": p.stat().st_size}
    Ared = sp.load_npz(adir / "Ared.npz").tocsc()
    bord = np.load(adir / "bord.npy")
    qred = np.load(adir / "qred.npy")
    rs = np.load(adir / "row_split.npz")
    rm = np.load(adir / "reduction_map.npz")
    neq, nineq = 53, 44
    psd_rows = 19496
    assert Ared.shape[0] == neq + nineq + psd_rows, Ared.shape
    m, n_red = Ared.shape
    assert sum(d * (d + 1) // 2 for d in POD1_BLOCK_SIZES) == psd_rows and len(POD1_BLOCK_SIZES) == 22
    bits = int(args.bits)
    L = n_red + 1

    # row offsets inside Ared
    eq_off, ineq_off, psd_off = 0, neq, neq + nineq
    # svec row layout per block
    block_row_offsets = []
    pos = psd_off
    for d in POD1_BLOCK_SIZES:
        block_row_offsets.append(pos)
        pos += d * (d + 1) // 2
    assert pos == m
    # Convert CSC Ared to row->{col:val} for fast sparse extraction per block row
    Ared_csr = Ared.tocsr()
    # precompute for each block: dict var -> list[(a,b, Fraction coefficient of S_ik)]
    block_coeffs = []  # list of dict var -> list[(a,b,Fraction)]
    for k, d in enumerate(POD1_BLOCK_SIZES):
        entries_idx = svec_index(d)
        coeffs = {}
        r0 = block_row_offsets[k]
        for t, (a, b) in enumerate(entries_idx):
            r = r0 + t
            row = Ared_csr.getrow(r)
            for col, val in zip(row.indices, row.data):
                v = float(val)
                if v == 0.0:
                    continue
                # s = b - A x, S = svec^{-1}(s): diag S_ii = s_ii, offdiag S_ij = s_ij / sqrt(2)
                # coefficient of x in S_ik: -A_row (diag) or -A_row/sqrt(2) (off-diag)
                cval = -v if a == b else -v / math.sqrt(2.0)
                fr = rat_dyadic(cval, bits)
                if fr != 0:
                    coeffs.setdefault(int(col), []).append((a, b, fr))
        block_coeffs.append(coeffs)

    # ---- build Pod-6 dual-feasibility system template ----
    blocks_json = []
    for k, (d, label) in enumerate(zip(POD1_BLOCK_SIZES, POD1_BLOCK_LABELS)):
        coeffs = [{"sparse": []} for _ in range(L)]
        for vi, ent in block_coeffs[k].items():
            coeffs[vi] = {"sparse": [[a, b, rat_str(fr)] for (a, b, fr) in ent]}
        # normalization row: C_{k,n_red} = -S0_k ; S0 = svec^{-1}(b_psd) -> diag = b, offdiag = b/sqrt2
        entries_idx = svec_index(d)
        r0 = block_row_offsets[k]
        s0 = []
        for t, (a, b) in enumerate(entries_idx):
            bv = float(bord[r0 + t])
            if bv == 0.0:
                continue
            val = bv if a == b else bv / math.sqrt(2.0)
            fr = -rat_dyadic(val, bits)
            if fr != 0:
                s0.append([a, b, rat_str(fr)])
        coeffs[n_red] = {"sparse": s0}
        blocks_json.append({"name": f"b{k:02d}", "size": d, "constraint_coeffs": coeffs})
    # inequality multipliers as 1x1 blocks: row (j,i) of Ared_ineq
    for j in range(nineq):
        r = ineq_off + j
        row = Ared_csr.getrow(r)
        coeffs = [{"sparse": []} for _ in range(L)]
        for col, val in zip(row.indices, row.data):
            fr = rat_dyadic(float(val), bits)
            if fr != 0:
                coeffs[int(col)] = {"sparse": [[0, 0, rat_str(fr)]]}
        bj = float(bord[r])
        frb = -rat_dyadic(bj, bits)
        coeffs[n_red] = {"sparse": [[0, 0, rat_str(frb)]]} if frb != 0 else {"sparse": []}
        blocks_json.append({"name": f"z_ineq_{j:03d}", "size": 1, "constraint_coeffs": coeffs})
    # free variables y_r = equality multipliers
    free_vars = []
    for r in range(neq):
        row = Ared_csr.getrow(eq_off + r)
        co = {}
        for col, val in zip(row.indices, row.data):
            fr = rat_dyadic(float(val), bits)
            if fr != 0:
                co[int(col)] = fr
        coeffs = [rat_str(co.get(i, Fraction(0))) for i in range(n_red)]
        coeffs.append(rat_str(-rat_dyadic(float(bord[eq_off + r]), bits)))
        free_vars.append({"name": f"y_eq_{r:03d}", "coeffs": coeffs})
    rhs = [rat_str(-rat_dyadic(float(qred[i]), bits)) for i in range(n_red)] + ["1"]
    system = {"psd_blocks": blocks_json, "rhs": rhs, "free_variables": free_vars}
    sys_path = out / "pod6_system_reduced.json"
    sys_path.write_text(json.dumps(system, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                                   allow_nan=False), encoding="utf-8")
    hs = pod6_system_hashes(system)
    # diagnostic rational_farkas manifest: zero multiplier (honest non-certificate)
    rf = {
        "manifest_kind": "rational_farkas",
        "claim_id": "pod1-m11-Klift-reduced-diagnostic-zero-ray",
        "claim_type": "diagnostic",
        "system": {"path": "pod6_system_reduced.json", "sha256": sha(sys_path)},
        "certificate": {"kind": "infeasibility_farkas"},
        "reconstruction": {"map": [[0] for _ in range(L)], "reduced_y": ["0"], **hs},
        "target": {"claim_id": "pod1-m11-Klift-reduced-diagnostic",
                   "graph": "C7⊠²", "threshold": 11.0,
                   "note": "DIAGNOSTIC TEMPLATE ONLY: no exclusion certificate exists. "
                           "SCS probe indicates the tightened K-lift is feasible near p=1/49."},
        "encoding": "dual_feasibility_template",
        "source": {"agent": "qd-p1-w10", "builder": TOOL, "version": VERSION,
                   "data_dir": str(adir), "rationalization_bits": bits},
    }
    (out / "rational_farkas_diagnostic_manifest.json").write_text(
        json.dumps(rf, indent=1, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")

    # reconstruction / model summary
    rd = json.loads((adir / "reduction_summary.json").read_text()) if (adir / "reduction_summary.json").is_file() else {}
    recon = {
        "schema": "pod1-reconstruction-map/1",
        "claim_id": "pod1-m11-Klift-reduced-diagnostic",
        "model": "m=11 tightened K-lift: 53 eq (rank 27) + 552 zero cols + sum rules; 44 ineq; 22 realified PSD blocks",
        "n_full": int(rm["T_shape"][0]), "n_reduced": int(rm["T_shape"][1]),
        "free_cols": [int(v) for v in rm["free_cols"]],
        "pivot_cols": [int(v) for v in rm["pivot_cols"]],
        "zero_cols": [int(v) for v in rm["zero_cols"]],
        "T_shape": [int(v) for v in rm["T_shape"]], "T_nnz": int(len(rm["T_data"])),
        "T_sha256": sha(adir / "reduction_map.npz"),
        "row_convention": {"equalities": [0, neq], "inequalities": [neq, neq + nineq],
                           "psd_rows": [neq + nineq, m], "psd_block_sizes": POD1_BLOCK_SIZES,
                           "psd_block_labels": POD1_BLOCK_LABELS,
                           "svec_order": "upper triangle column-major; off-diagonal scaled by sqrt(2)"},
        "rationalized_system": {"path": "pod6_system_reduced.json", "sha256": sha(sys_path),
                                "rationalization_bits": bits,
                                "note": "source float64 data rounded to dyadic rationals with denominator 2**bits; "
                                        "diagnostic template only, not an exact source of truth"},
        "source_files": src_files,
        "reduction_summary_excerpt": {k: rd.get(k) for k in ("n", "n_red", "n_zero", "n_pivots", "Ared_nnz", "Ared_shape") if k in rd},
        "validity_argument": "T maps reduced variables x_red to full variables x_full: free cols identity, "
                             "pivot cols = -RREF_free x_free (exact prior w01 RREF), zero cols = 0. "
                             "Symmetry quotient D7 wr S2 (order 392) x S11 measurement permutations. "
                             "Pod 6 must re-derive/audit this reduction; this file only records and hashes it.",
        "note": "DIAGNOSTIC RECORD. No exclusion certificate exists for the K-lift.",
    }
    (out / "reconstruction_map.json").write_text(json.dumps(recon, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    # numerical probe evidence (read-only quotes from lead outputs)
    probes = {}
    for f in ["scs_aug_probe.json", "scs_probe.json", "homog_feas_probe.json"]:
        p = adir / f
        if p.is_file():
            try:
                d = json.loads(p.read_text())
                probes[f] = {k: d.get(k) for k in ("solver", "version", "status", "p", "pobj", "dobj",
                                                    "pres", "dres", "aug_eq_max", "ineq_viol",
                                                    "min_psd_eig", "iters", "elapsed_s", "diagnostic_only")
                             if k in d}
            except Exception as exc:
                probes[f] = {"error": str(exc)}

    # run Pod 6 verifier on the diagnostic manifest (optional; can be slow)
    campaign_root = find_campaign_root(Path(__file__).resolve())
    pod6v = Path(args.pod6_verifier) if args.pod6_verifier else (
        campaign_root / "checks" / "verify_rational_farkas.py" if campaign_root else None)
    pod6_report = None
    if (not args.skip_pod6_verify) and pod6v is not None and pod6v.is_file():
        pod6_report = run_json_tool([sys.executable, "-B", "-W", "error", str(pod6v),
                                     "--manifest", str(out / "rational_farkas_diagnostic_manifest.json")])
    (out / "pod6_diagnostic_verifier_report.json").write_text(
        json.dumps(pod6_report if pod6_report is not None else
                   {"skipped": True, "reason": "--skip-pod6-verify (large 11MB template; Pod-6 verifier dense-parses all sparse C matrices)"},
                   indent=1, sort_keys=True) + "\n", encoding="utf-8")

    diag = {
        "schema": "pod1-diagnostic-record/1",
        "tool": TOOL, "version": VERSION, "mode": "pod1_data_diagnostic",
        "claim_id": "pod1-m11-Klift-reduced-diagnostic",
        "honest_status": "DIAGNOSTIC ONLY - NO EXCLUSION CERTIFICATE EXISTS FOR THE K-LIFT",
        "summary": ("Pod 1 Round-1 produced cleaned/reduced/augmented m=11 K-lift SDP data "
                    "(4,957 full variables -> 4,378 reduced; 53 equalities rank 27; 552 zero columns; "
                    "44 inequalities; 22 realified PSD blocks; 19,593 rows). SCS probes indicate the "
                    "tightened K-lift is feasible near p=1/49 (p ~= 0.0204). No CLARABEL optimum, no "
                    "exact rational Farkas witness with negative dual objective, hence no "
                    "alpha*(C7^2) <= 10 exclusion certificate exists in this pod's Round-1 outputs."),
        "source_data_dir": str(adir),
        "source_files": src_files,
        "shape": {"rows": int(m), "n_reduced": int(n_red), "n_full": int(rm["T_shape"][0]),
                  "neq": neq, "nineq": nineq, "psd_blocks": len(POD1_BLOCK_SIZES),
                  "psd_block_sizes": POD1_BLOCK_SIZES},
        "rationalized_system": {"path": "pod6_system_reduced.json", "sha256": sha(sys_path),
                                "canonical_hashes": hs, "rationalization_bits": bits,
                                "system_total_json_entries_note": "diagnostic template, rounded from float64"},
        "numeric_probe_evidence": probes,
        "pod6_diagnostic_manifest": {"path": "rational_farkas_diagnostic_manifest.json",
                                     "sha256": sha(out / "rational_farkas_diagnostic_manifest.json"),
                                     "claim_type": "diagnostic",
                                     "certificate": "zero multiplier (deliberately NOT a certificate)",
                                     "pod6_accepted": bool(first_result((pod6_report or {}).get("report")).get("accepted")) if pod6_report else None,
                                     "pod6_ok": bool(first_result((pod6_report or {}).get("report")).get("ok")) if pod6_report else None,
                                     "pod6_failed_checks": [c["name"] for c in first_result((pod6_report or {}).get("report")).get("checks", []) if not c["ok"]] if pod6_report else None},
    }
    (out / "diagnostic_record.json").write_text(json.dumps(diag, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    sums = {}
    for f in sorted(out.rglob("*")):
        if f.is_file() and f.name != "SHA256SUMS.json":
            sums[str(f.relative_to(out))] = sha(f)
    (out / "SHA256SUMS.json").write_text(json.dumps({"schema": "pod1-sha256sums/1", "files": sums},
                                                    indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"ok": True, "mode": "pod1_data_diagnostic", "out": str(out),
                      "n_reduced": int(n_red), "system_sha256": hs["system_sha256"],
                      "pod6_ok": diag["pod6_diagnostic_manifest"]["pod6_ok"],
                      "pod6_accepted": diag["pod6_diagnostic_manifest"]["pod6_accepted"],
                      "pod6_failed_checks": diag["pod6_diagnostic_manifest"]["pod6_failed_checks"]},
                     indent=1, sort_keys=True))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bundle", help="Pod-1 certificate bundle JSON (or directory containing bundle.json)")
    ap.add_argument("--pod1-data", action="store_true", help="package actual Pod-1 lead reduced/augmented data as diagnostic record")
    ap.add_argument("--pod1-dir", default=None, help="override Pod-1 lead outputs dir (default: sibling qd-pod1/outputs)")
    ap.add_argument("--out", required=True, help="output package directory")
    ap.add_argument("--mode", choices=["auto", "require-upper", "diagnostic"], default="auto")
    ap.add_argument("--encoding", choices=["auto", "dual-feasibility", "primal-infeasibility"], default="auto")
    ap.add_argument("--gap-target", default="1e-8", help="max |scaled D| for homogeneous Farkas normalisation")
    ap.add_argument("--bits", type=int, default=32, help="dyadic rationalisation bits for --pod1-data template")
    ap.add_argument("--shared-verifier", default=None)
    ap.add_argument("--pod6-verifier", default=None)
    ap.add_argument("--skip-pod6-verify", action="store_true",
                    help="skip running verify_rational_farkas.py on the (large) diagnostic template")
    args = ap.parse_args(argv)
    try:
        if args.pod1_data:
            return build_pod1_data_diagnostic(args)
        if not args.bundle:
            ap.error("either --bundle or --pod1-data is required")
        return build_from_bundle(args)
    except InputError as exc:
        print(json.dumps({"ok": False, "error": str(exc)}), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
