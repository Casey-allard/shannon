#!/usr/bin/env python3
"""vq_pod6_farkas.py -- exact Farkas formulation + Pod-6 rational_farkas encoding
for the V_Q-strengthened degree-4 model (Round-2 task-41, agent qd-p1-w06).

What this module does
---------------------
1. Represents the VQ-strengthened *exact rational* model in the conventions of
   VQ_MODEL_INTERFACE.md (corrected -R sign, 32 PSD blocks, 44 inequalities,
   749 independent equalities or the equality-eliminated reduced model):

       E x = f
       slack_l(x,t) = b_ineq[l] * t - (A_ineq x)_l >= 0
       B_k(x,t) = t B_{k,0} + sum_j x_j B_{k,j} >= 0
       c^T x = 1   (normalization, c = e_p for p = tau(A_i^u) = x_0)

   All entries must be exact rationals (int / Fraction / rational string); floats
   are rejected.

2. Produces the two equivalent Pod-6 `rational_farkas` encodings of the direct
   m=11 exclusion problem (homogenized cone C_VQ ∩ {p=1} = empty):

   (A) orientation="primal":
       * system = homogenized primal feasibility with PSD slack variables S_k
         for the 32 PSD blocks + 44 1x1 inequality slacks + free variables
         (x_0..x_{n-1}, tau).  Row order (w13 §5.2):
             [PSD block entry rows] [equality rows] [inequality rows]
             [normalization row]
         L = sum_k d_k(d_k+1)/2 + m_e + m_i + 1
           = 33048 + 749 + 44 + 1 = 33842 for the full VQ model.
       * certificate = kind "infeasibility_farkas", claim_type
         "exclusion_certificate".  Given (Y_k, lambda, y_eq, y_N=-1):
             y_{k,ii} = (Y_k)_{ii},  y_{k,ij} = 2 (Y_k)_{ij} for i<j
             y_{eq,r} = y_eq_r, y_{ineq,l} = lambda_l, y_{norm} = y_N < 0.
         (The factor 2 compensates Pod-6's symmetric off-diagonal Frobenius
         convention: for X=symmetric entry coordinate, C_ij=1/2 for i<j gives
         S_b=sum y C = Y_k.)
   (B) orientation="dual" (stationarity/dual-feasibility form):
       * system = dual feasibility in variables Y_k PSD blocks (32) + lambda_l
         1x1 PSD blocks (44) + free y_eq_r (m_e).  Equations (L = n+1):
             for j=0..n-1:
               sum_k <-B_{k,j}, Y_k> + sum_l A_ineq[l,j] lambda_l
                 + sum_r E[r,j] y_eq_r = c_j
             tau row n:
               sum_k <-B_{k,0}, Y_k> - sum_l b_ineq[l] lambda_l
                 - sum_r f_r y_eq_r = 0
         (y_N=-1 is substituted into the stationarity equations; the strict
         normalization sign is fixed by c on the RHS.)
       * certificate = kind "feasibility_primal", claim_type
         "feasibility_certificate": blocks Y_k, lambda_l and free_values y_eq.
         This is the "dual-feasibility form" made practical by Pod-6 verifier
         v1.1.0 sparse support (32+44 blocks, 4958 equations for the full model;
         R=0 reconstruction map accepted for feasibility-primal-only manifests).
   Both orientations are algebraically equivalent to the same Farkas
   certificate; both are accepted by checks/verify_rational_farkas.py when the
   certificate is exact.  The dual form is the practical orientation for the
   full 4957/4958-variable VQ model; the primal form is the literal Pod-6
   exclusion_certificate semantics.

3. Canonical hashes (same as Pod-6 verifier):
     system_sha256    = sha256(canonical_json(system))
     blocks_sha256    = sha256(canonical_json(system["psd_blocks"]))
     equations_sha256 = sha256(canonical_json({"rhs": system["rhs"],
                                               "free_variables": system["free_variables"]}))
   canonical_json = json.dumps(obj, sort_keys=True, separators=(",", ":"),
                               ensure_ascii=True, allow_nan=False).encode()

Input model JSON schema (for exact rational hand-off; see README/spec):
  {
    "n": int,
    "variable_names": [str, ...] (optional),
    "E": [row, ...] where row is dense list of rationals OR {"sparse": [[col, rat], ...]},
    "f": [rat, ...],
    "A_ineq": [row, ...], "b_ineq": [rat, ...],
    "c": [rat, ...],
    "ineq_labels": [str, ...] (optional),
    "blocks": [
       {"name": str, "size": d,
        "B0": {"sparse": [[i,j,rat], ...]} OR dense d x d symmetric,
        "coeffs": {"var_index": {"sparse": [[i,j,rat], ...]} OR dense d x d}
       }, ...
    ]
  }
All sparse matrices use upper-triangle indices 0<=i<=j<d and set M[i][j]=M[j][i].
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[5]  # .../2026-12-21_...breakthrough
VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_rational_farkas.py"


# ===========================================================================
# Rational / canonical-JSON helpers
# ===========================================================================
def as_frac(v: Any) -> Fraction:
    if isinstance(v, Fraction):
        return v
    if isinstance(v, bool):
        raise ValueError("bool is not a rational")
    if isinstance(v, (int, np.integer)):
        return Fraction(int(v))
    if isinstance(v, str):
        s = v.strip()
        if "/" in s:
            num, den = s.split("/", 1)
            d = int(den)
            if d <= 0:
                raise ValueError(f"non-positive denominator: {v!r}")
            return Fraction(int(num), d)
        return Fraction(int(s))
    raise ValueError(f"expected exact rational (int/Fraction/str), got {type(v).__name__}: {v!r}")


def rat_json(v: Any) -> int | str:
    x = as_frac(v)
    if x.denominator == 1:
        return int(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False).encode("utf-8")


def canonical_sha256(obj: Any) -> str:
    return hashlib.sha256(canonical_json_bytes(obj)).hexdigest()


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def system_hashes(system: dict) -> dict:
    return {
        "system_sha256": canonical_sha256(system),
        "blocks_sha256": canonical_sha256(system["psd_blocks"]),
        "equations_sha256": canonical_sha256({"rhs": system["rhs"],
                                              "free_variables": system["free_variables"]}),
    }


# ===========================================================================
# Sparse symmetric rational matrices (upper triangle, i<=j)
# ===========================================================================
def _upper_entries_from_dense(M: Any, d: int | None = None) -> list[tuple[int, int, Fraction]]:
    if isinstance(M, dict):
        return sparse_obj_to_upper(M)
    rows = list(M) if not isinstance(M, np.ndarray) else M.tolist()
    if d is None:
        d = len(rows)
    if len(rows) != d:
        raise ValueError(f"dense matrix row count {len(rows)} != {d}")
    out = []
    for i in range(d):
        r = list(rows[i])
        if len(r) != d:
            raise ValueError(f"dense matrix row {i} length {len(r)} != {d}")
        for j in range(i, d):
            v = as_frac(r[j])
            w = as_frac(rows[j][i])
            if v != w:
                raise ValueError(f"dense matrix not symmetric at ({i},{j})")
            if v != 0:
                out.append((i, j, v))
    return out


def sparse_obj_to_upper(obj: Any) -> list[tuple[int, int, Fraction]]:
    """Convert a Pod-6 style sparse object or list of [i,j,rat] to upper entries."""
    if isinstance(obj, dict) and "sparse" in obj:
        obj = obj["sparse"]
    if not isinstance(obj, list):
        raise ValueError("expected sparse upper-entry list or {'sparse': [...]}")
    seen = set()
    out = []
    for t, ent in enumerate(obj):
        if not isinstance(ent, (list, tuple)) or len(ent) != 3:
            raise ValueError(f"sparse entry {t} must be [i,j,rat]")
        i, j = int(ent[0]), int(ent[1])
        if not (0 <= i <= j):
            raise ValueError(f"sparse entry {t} needs 0<=i<=j, got {i},{j}")
        if (i, j) in seen:
            raise ValueError(f"duplicate sparse entry ({i},{j})")
        seen.add((i, j))
        v = as_frac(ent[2])
        if v != 0:
            out.append((i, j, v))
    out.sort(key=lambda z: (z[0], z[1]))
    return out


def upper_to_sparse_json(entries: Sequence[tuple[int, int, Any]]) -> dict:
    """Canonical Pod-6 sparse coefficient dict {"sparse": [[i,j,rat], ...]}."""
    acc: dict[tuple[int, int], Fraction] = {}
    for i, j, v in entries:
        fv = as_frac(v)
        if i > j:
            i, j = j, i
        if fv != 0:
            acc[(i, j)] = acc.get((i, j), Fraction(0)) + fv
    arr = [[i, j, rat_json(acc[(i, j)])] for (i, j) in sorted(acc) if acc[(i, j)] != 0]
    return {"sparse": arr}


EMPTY_SPARSE = {"sparse": []}


def dense_from_upper(entries: Sequence[tuple[int, int, Any]], d: int) -> list[list[Fraction]]:
    M = [[Fraction(0) for _ in range(d)] for _ in range(d)]
    for i, j, v in entries:
        fv = as_frac(v)
        M[i][j] = fv
        M[j][i] = fv
    return M


# ===========================================================================
# Exact rational model
# ===========================================================================
@dataclass
class ExactBlock:
    name: str
    d: int
    B0: list[tuple[int, int, Fraction]]
    # variable index -> list of upper entries (i, j, Fraction), nonzero only
    coeffs: dict[int, list[tuple[int, int, Fraction]]]
    # cached dense/symmetric? no, sparse is canonical

    @staticmethod
    def from_dense(name: str, B0: Any, B_list: Sequence[Any]) -> "ExactBlock":
        d = len(B0) if not isinstance(B0, np.ndarray) else B0.shape[0]
        B0e = _upper_entries_from_dense(B0, d)
        coeffs: dict[int, list[tuple[int, int, Fraction]]] = {}
        for j, M in enumerate(B_list):
            ent = _upper_entries_from_dense(M, d)
            if ent:
                coeffs[j] = ent
        return ExactBlock(name=name, d=int(d), B0=B0e, coeffs=coeffs)

    def entry(self, j: int, i: int, k: int) -> Fraction:
        """Return B_{k,j}[i,k] (upper coordinate i<=k)."""
        if i > k:
            i, k = k, i
        for a, b, v in self.coeffs.get(j, []):
            if a == i and b == k:
                return v
        return Fraction(0)

    def B0_entry(self, i: int, k: int) -> Fraction:
        if i > k:
            i, k = k, i
        for a, b, v in self.B0:
            if a == i and b == k:
                return v
        return Fraction(0)


@dataclass
class ExactModel:
    n: int
    blocks: list[ExactBlock]
    E: list[dict[int, Fraction]] = field(default_factory=list)
    f: list[Fraction] = field(default_factory=list)
    A_ineq: list[dict[int, Fraction]] = field(default_factory=list)
    b_ineq: list[Fraction] = field(default_factory=list)
    c: list[Fraction] = field(default_factory=list)
    variable_names: list[str] = field(default_factory=list)
    ineq_labels: list[str] = field(default_factory=list)
    meta: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if len(self.c) == 0:
            self.c = [Fraction(0) for _ in range(self.n)]
        if not self.variable_names:
            self.variable_names = [f"x{j}" for j in range(self.n)]
        if not self.ineq_labels:
            self.ineq_labels = [f"ineq{l}" for l in range(len(self.b_ineq))]
        if len(self.c) != self.n:
            raise ValueError("c length != n")
        if len(self.variable_names) != self.n:
            raise ValueError("variable_names length != n")
        if len(self.E) != len(self.f):
            raise ValueError("E rows != len(f)")
        if len(self.A_ineq) != len(self.b_ineq):
            raise ValueError("A_ineq rows != len(b_ineq)")
        if len(self.ineq_labels) != len(self.b_ineq):
            raise ValueError("ineq_labels length mismatch")

    @staticmethod
    def from_dense(n: int, E: Any, f: Any, A_ineq: Any, b_ineq: Any,
                   blocks: Sequence[ExactBlock], c: Any,
                   variable_names: Sequence[str] | None = None,
                   ineq_labels: Sequence[str] | None = None,
                   meta: dict[str, Any] | None = None) -> "ExactModel":
        def rows_sparse(rows: Any, ncols: int) -> list[dict[int, Fraction]]:
            out = []
            if isinstance(rows, np.ndarray):
                rows = rows.tolist()
            for row in rows:
                if isinstance(row, dict) and "sparse" in row:
                    d = {}
                    for col, v in row["sparse"]:
                        fv = as_frac(v)
                        if fv != 0:
                            d[int(col)] = d.get(int(col), Fraction(0)) + fv
                    out.append({k: v for k, v in d.items() if v != 0})
                elif isinstance(row, dict):
                    d = {}
                    for col, v in row.items():
                        fv = as_frac(v)
                        if fv != 0:
                            d[int(col)] = d.get(int(col), Fraction(0)) + fv
                    out.append({k: v for k, v in d.items() if v != 0})
                else:
                    d = {}
                    for j, v in enumerate(row):
                        fv = as_frac(v)
                        if fv != 0:
                            d[j] = fv
                    out.append(d)
            return out

        E_sp = rows_sparse(E, n)
        A_sp = rows_sparse(A_ineq, n)
        return ExactModel(
            n=n, blocks=list(blocks), E=E_sp, f=[as_frac(v) for v in f],
            A_ineq=A_sp, b_ineq=[as_frac(v) for v in b_ineq],
            c=[as_frac(v) for v in c],
            variable_names=list(variable_names) if variable_names else [],
            ineq_labels=list(ineq_labels) if ineq_labels else [],
            meta=dict(meta or {}),
        )

    # -- JSON (de)serialization ------------------------------------------
    def to_json_dict(self) -> dict:
        def row_json(d: dict[int, Fraction]) -> dict:
            return {"sparse": [[int(j), rat_json(v)] for j, v in sorted(d.items()) if v != 0]}

        blocks = []
        for blk in self.blocks:
            blocks.append({
                "name": blk.name,
                "size": int(blk.d),
                "B0": upper_to_sparse_json(blk.B0),
                "coeffs": {str(j): upper_to_sparse_json(ent)
                           for j, ent in sorted(blk.coeffs.items()) if ent},
            })
        return {
            "n": int(self.n),
            "variable_names": list(self.variable_names),
            "E": [row_json(r) for r in self.E],
            "f": [rat_json(v) for v in self.f],
            "A_ineq": [row_json(r) for r in self.A_ineq],
            "b_ineq": [rat_json(v) for v in self.b_ineq],
            "c": [rat_json(v) for v in self.c],
            "ineq_labels": list(self.ineq_labels),
            "blocks": blocks,
            "meta": self.meta,
        }

    @staticmethod
    def from_json_dict(obj: dict) -> "ExactModel":
        n = int(obj["n"])

        def parse_row(row: Any) -> dict[int, Fraction]:
            if isinstance(row, dict) and "sparse" in row:
                d = {}
                for ent in row["sparse"]:
                    col, v = int(ent[0]), as_frac(ent[1])
                    if v != 0:
                        d[col] = d.get(col, Fraction(0)) + v
                return {k: v for k, v in d.items() if v != 0}
            d = {}
            for j, v in enumerate(row):
                fv = as_frac(v)
                if fv != 0:
                    d[j] = fv
            return d

        blocks = []
        for b in obj["blocks"]:
            d = int(b["size"])
            B0 = sparse_obj_to_upper(b.get("B0", {"sparse": []}))
            coeffs = {}
            for jstr, mat in b.get("coeffs", {}).items():
                ent = sparse_obj_to_upper(mat)
                if ent:
                    coeffs[int(jstr)] = ent
            blocks.append(ExactBlock(name=str(b["name"]), d=d, B0=B0, coeffs=coeffs))
        return ExactModel.from_dense(
            n=n,
            E=[parse_row(r) for r in obj.get("E", [])],
            f=obj.get("f", []),
            A_ineq=[parse_row(r) for r in obj.get("A_ineq", [])],
            b_ineq=obj.get("b_ineq", []),
            blocks=blocks,
            c=obj.get("c", [0] * n),
            variable_names=obj.get("variable_names"),
            ineq_labels=obj.get("ineq_labels"),
            meta=obj.get("meta", {}),
        )

    def summary(self) -> dict:
        return {
            "n": self.n,
            "n_equalities": len(self.f),
            "n_inequalities": len(self.b_ineq),
            "n_blocks": len(self.blocks),
            "block_names": [b.name for b in self.blocks],
            "block_sizes": [b.d for b in self.blocks],
            "psd_svec_rows": sum(b.d * (b.d + 1) // 2 for b in self.blocks),
            "block_coeff_nnz_upper": sum(len(e) for b in self.blocks for e in b.coeffs.values()),
            "A_eq_nnz": sum(len(r) for r in self.E),
            "A_ineq_nnz": sum(len(r) for r in self.A_ineq),
            "b_ineq_nonzero": [[l, rat_json(v)] for l, v in enumerate(self.b_ineq) if v != 0],
            "c": [rat_json(v) for v in self.c],
        }


# ===========================================================================
# Pod-6 system builders
# ===========================================================================
def build_dual_feasibility_system(model: ExactModel) -> tuple[dict, dict]:
    """Dual-feasibility/stationarity system (orientation 'dual').

    L = n + 1 equations:
      rows 0..n-1: x_j stationarity
      row n:       tau stationarity
    Blocks: Y_<block> (PSD dual blocks), lambda_000.. (1x1).
    Free variables: y_eq_000...
    y_N = -1 is substituted into the stationarity equations (rhs c).
    """
    n = model.n
    L = n + 1
    psd_blocks = []
    for blk in model.blocks:
        coeff_list = [EMPTY_SPARSE] * L
        # x_j rows: -B_{k,j}
        for j, ent in blk.coeffs.items():
            if 0 <= j < n and ent:
                coeff_list[j] = upper_to_sparse_json([(i, k, -v) for i, k, v in ent])
        if blk.B0:
            coeff_list[n] = upper_to_sparse_json([(i, k, -v) for i, k, v in blk.B0])
        psd_blocks.append({"name": f"Y_{blk.name}", "size": int(blk.d),
                           "constraint_coeffs": coeff_list})
    for l in range(len(model.b_ineq)):
        coeff_list = [EMPTY_SPARSE] * L
        row = model.A_ineq[l]
        for j, v in row.items():
            if v != 0:
                coeff_list[j] = {"sparse": [[0, 0, rat_json(v)]]}
        if model.b_ineq[l] != 0:
            coeff_list[n] = {"sparse": [[0, 0, rat_json(-model.b_ineq[l])]]}
        label = model.ineq_labels[l]
        psd_blocks.append({"name": f"lambda_{l:03d}", "size": 1,
                           "constraint_coeffs": coeff_list})
    free_vars = []
    for r in range(len(model.f)):
        sparse_row: dict[int, Fraction] = {}
        for j, v in model.E[r].items():
            if v != 0 and 0 <= j < n:
                sparse_row[j] = sparse_row.get(j, Fraction(0)) + v
        if model.f[r] != 0:
            sparse_row[n] = sparse_row.get(n, Fraction(0)) - model.f[r]
        entries = [[k, rat_json(sparse_row[k])] for k in sorted(sparse_row) if sparse_row[k] != 0]
        free_vars.append({"name": f"y_eq_{r:03d}", "sparse": entries})
    rhs = [rat_json(v) for v in model.c] + [0]
    system = {"psd_blocks": psd_blocks, "rhs": rhs, "free_variables": free_vars}
    meta = {
        "orientation": "dual_feasibility",
        "L": L,
        "row_order": {"x_stationarity": [0, n - 1], "tau_stationarity": n},
        "block_names": [b["name"] for b in psd_blocks],
        "n_blocks": len(psd_blocks),
        "n_free_variables": len(free_vars),
    }
    return system, meta


def build_primal_feasibility_system(model: ExactModel) -> tuple[dict, dict]:
    """Homogenized primal feasibility system (orientation 'primal').

    Row order (w13 §5.2):
      [PSD block-entry rows, row-major upper per block]
      [equality rows]
      [inequality rows]
      [normalization row]
    L = S + m_e + m_i + 1, S = sum_k d_k(d_k+1)/2.
    Blocks: S:<block> (PSD slack X_k), ineq_slack:<label> (1x1).
    Free variables: x_0..x_{n-1}, tau.
    """
    n = model.n
    psd_index: dict[tuple[int, int, int], int] = {}
    psd_rows_meta = []
    row = 0
    for k, blk in enumerate(model.blocks):
        for i in range(blk.d):
            for j in range(i, blk.d):
                psd_index[(k, i, j)] = row
                psd_rows_meta.append({"row": row, "block": k, "label": blk.name, "i": i, "j": j})
                row += 1
    S = row
    me = len(model.f)
    mi = len(model.b_ineq)
    eq_base = S
    ineq_base = S + me
    norm_row = S + me + mi
    L = norm_row + 1

    psd_blocks = []
    # PSD slack blocks S_k
    for k, blk in enumerate(model.blocks):
        coeff_list = [EMPTY_SPARSE] * L
        for i in range(blk.d):
            for j in range(i, blk.d):
                r = psd_index[(k, i, j)]
                if i == j:
                    coeff_list[r] = {"sparse": [[i, i, 1]]}
                else:
                    coeff_list[r] = {"sparse": [[i, j, "1/2"]]}
        psd_blocks.append({"name": f"S:{blk.name}", "size": int(blk.d),
                           "constraint_coeffs": coeff_list})
    # 1x1 inequality slack blocks
    for l in range(mi):
        coeff_list = [EMPTY_SPARSE] * L
        coeff_list[ineq_base + l] = {"sparse": [[0, 0, 1]]}
        psd_blocks.append({"name": f"ineq_slack:{model.ineq_labels[l]}", "size": 1,
                           "constraint_coeffs": coeff_list})

    # Free variables x_0..x_{n-1}
    free_vars = []
    # precompute per-variable sparse dicts
    for j in range(n):
        srow: dict[int, Fraction] = {}
        # PSD rows: -B_{k,j}[i,j_entry]
        for k, blk in enumerate(model.blocks):
            for i, kk, v in blk.coeffs.get(j, []):
                r = psd_index[(k, i, kk)]
                srow[r] = srow.get(r, Fraction(0)) - v
        # equality rows
        for r in range(me):
            v = model.E[r].get(j)
            if v:
                srow[eq_base + r] = srow.get(eq_base + r, Fraction(0)) + v
        # inequality rows
        for l in range(mi):
            v = model.A_ineq[l].get(j)
            if v:
                srow[ineq_base + l] = srow.get(ineq_base + l, Fraction(0)) + v
        # normalization row
        if model.c[j] != 0:
            srow[norm_row] = srow.get(norm_row, Fraction(0)) + model.c[j]
        entries = [[r, rat_json(srow[r])] for r in sorted(srow) if srow[r] != 0]
        free_vars.append({"name": f"x:{model.variable_names[j]}", "sparse": entries})
    # tau variable
    srow = {}
    for k, blk in enumerate(model.blocks):
        for i, kk, v in blk.B0:
            r = psd_index[(k, i, kk)]
            srow[r] = srow.get(r, Fraction(0)) - v
    for r in range(me):
        if model.f[r] != 0:
            srow[eq_base + r] = srow.get(eq_base + r, Fraction(0)) - model.f[r]
    for l in range(mi):
        if model.b_ineq[l] != 0:
            srow[ineq_base + l] = srow.get(ineq_base + l, Fraction(0)) - model.b_ineq[l]
    entries = [[r, rat_json(srow[r])] for r in sorted(srow) if srow[r] != 0]
    free_vars.append({"name": "tau", "sparse": entries})

    rhs = [0] * L
    rhs[norm_row] = 1
    system = {"psd_blocks": psd_blocks, "rhs": rhs, "free_variables": free_vars}
    meta = {
        "orientation": "primal_feasibility",
        "L": L,
        "psd_entry_rows": S,
        "equality_rows": [eq_base, eq_base + me - 1] if me else None,
        "inequality_rows": [ineq_base, ineq_base + mi - 1] if mi else None,
        "normalization_row": norm_row,
        "row_order": "PSD entries row-major upper; equalities; inequalities; normalization",
        "psd_row_map": psd_index,
        "psd_rows_meta": psd_rows_meta,
        "n_blocks": len(psd_blocks),
        "n_free_variables": len(free_vars),
    }
    return system, meta


# ===========================================================================
# Certificate handling (Y blocks, lambda, y_eq) -> Pod-6 certificate/manifest
# ===========================================================================
def _normalize_Y(model: ExactModel, Y: Any) -> list[list[tuple[int, int, Fraction]]]:
    """Return list of upper-entry lists for the model's PSD blocks."""
    if isinstance(Y, dict):
        # keyed by block name or by Y_<name>
        blocks = []
        for blk in model.blocks:
            if blk.name in Y:
                Mat = Y[blk.name]
            elif f"Y_{blk.name}" in Y:
                Mat = Y[f"Y_{blk.name}"]
            else:
                raise ValueError(f"missing Y block {blk.name}")
            blocks.append(_upper_entries_from_dense(Mat, blk.d) if not isinstance(Mat, dict)
                          else sparse_obj_to_upper(Mat))
        return blocks
    if not isinstance(Y, (list, tuple)) or len(Y) != len(model.blocks):
        raise ValueError(f"Y must be a list of {len(model.blocks)} matrices (or dict by block name)")
    out = []
    for blk, Mat in zip(model.blocks, Y):
        ent = sparse_obj_to_upper(Mat) if isinstance(Mat, dict) else _upper_entries_from_dense(Mat, blk.d)
        # validate indices < d
        for i, j, v in ent:
            if not (0 <= i <= j < blk.d):
                raise ValueError(f"Y block {blk.name}: index ({i},{j}) out of range")
        out.append(ent)
    return out


def _normalize_vec(v: Any, length: int, what: str) -> list[Fraction]:
    if not isinstance(v, (list, tuple)) or len(v) != length:
        raise ValueError(f"{what}: expected list length {length}, got {len(v) if isinstance(v,(list,tuple)) else type(v).__name__}")
    return [as_frac(x) for x in v]


def make_manifest_for_farkas(
    model: ExactModel,
    system: dict,
    sys_meta: dict,
    Y: Any,
    lam: Any,
    y_eq: Any,
    claim_id: str,
    orientation: str = "dual",
    y_N: Any = -1,
    target: dict | None = None,
    source: dict | None = None,
) -> dict:
    """Build a Pod-6 rational_farkas manifest (without the 'system' field yet)."""
    Y_ent = _normalize_Y(model, Y)
    lam_v = _normalize_vec(lam, len(model.b_ineq), "lambda")
    yeq_v = _normalize_vec(y_eq, len(model.f), "y_eq")
    y_N_f = as_frac(y_N)
    if y_N_f >= 0:
        raise ValueError("strict Farkas requires y_N < 0")
    hashes = system_hashes(system)
    L = len(system["rhs"])
    if orientation == "dual":
        # feasibility_primal certificate for the dual-feasibility system
        cert_blocks = {}
        for blk, ent in zip(model.blocks, Y_ent):
            cert_blocks[f"Y_{blk.name}"] = upper_to_sparse_json(ent)
        for l, v in enumerate(lam_v):
            cert_blocks[f"lambda_{l:03d}"] = [[rat_json(v)]]
        certificate = {
            "kind": "feasibility_primal",
            "blocks": cert_blocks,
            "free_values": [rat_json(v) for v in yeq_v],
        }
        claim_type = "feasibility_certificate"
        # v1.1.0 accepts R=0 for feasibility-primal-only manifests
        reconstruction = {
            "map": [[] for _ in range(L)],
            "reduced_y": [],
            **hashes,
        }
    elif orientation == "primal":
        # infeasibility_farkas certificate for the homogenized primal system
        y_full = [Fraction(0) for _ in range(L)]
        for k, (blk, ent) in enumerate(zip(model.blocks, Y_ent)):
            for i, j, v in ent:
                r = sys_meta["psd_row_map"][(k, i, j)]
                yv = v if i == j else 2 * v
                y_full[r] = y_full[r] + yv
        me = len(model.f)
        mi = len(model.b_ineq)
        if me:
            eq_base = sys_meta["equality_rows"][0]
            for r in range(me):
                y_full[eq_base + r] = y_full[eq_base + r] + yeq_v[r]
        if mi:
            ineq_base = sys_meta["inequality_rows"][0]
            for l in range(mi):
                y_full[ineq_base + l] = y_full[ineq_base + l] + lam_v[l]
        norm_row = sys_meta["normalization_row"]
        y_full[norm_row] = y_full[norm_row] + y_N_f
        # R=1 map: each row [y_k], reduced_y [1]
        certificate = {
            "kind": "infeasibility_farkas",
            "claimed_dual_objective": rat_json(y_N_f),
            "claimed_margin": rat_json(-y_N_f),
        }
        claim_type = "exclusion_certificate"
        reconstruction = {
            "map": [[rat_json(v)] for v in y_full],
            "reduced_y": [1],
            **hashes,
        }
    else:
        raise ValueError("orientation must be 'dual' or 'primal'")
    manifest = {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
        "claim_type": claim_type,
        "certificate": certificate,
        "reconstruction": reconstruction,
    }
    if target is not None:
        manifest["target"] = target
    if source is not None:
        manifest["source"] = source
    return manifest


def bundle_with_system(system: dict, manifest: dict, out_prefix: str | Path,
                       system_filename: str | None = None,
                       write_reports: bool = True) -> dict:
    """Write <prefix>.system.json and <prefix>.manifest.json (reference form)."""
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if system_filename is None:
        system_filename = prefix.name + ".system.json"
    sys_path = prefix.parent / system_filename
    raw = canonical_json_bytes(system)
    with open(sys_path, "wb") as fh:
        fh.write(raw)
    manifest = dict(manifest)
    # replace any inline system with the required reference object
    manifest["system"] = {"path": system_filename, "sha256": hashlib.sha256(raw).hexdigest()}
    # sanity: our canonical hashes must match what verifier computes on parsed object
    rec = manifest["reconstruction"]
    hs = system_hashes(json.loads(raw.decode("utf-8")))
    for k in ("system_sha256", "blocks_sha256", "equations_sha256"):
        if rec.get(k) != hs[k]:
            raise RuntimeError(f"hash mismatch {k}: {rec.get(k)} vs {hs[k]}")
    man_path = Path(str(prefix) + ".manifest.json")
    man_bytes = json.dumps(manifest, sort_keys=True, indent=2, ensure_ascii=True,
                           allow_nan=False).encode("utf-8")
    with open(man_path, "wb") as fh:
        fh.write(man_bytes)
    out = {
        "system_path": str(sys_path),
        "manifest_path": str(man_path),
        "system_raw_sha256": hashlib.sha256(raw).hexdigest(),
        "system_sha256": hs["system_sha256"],
        "blocks_sha256": hs["blocks_sha256"],
        "equations_sha256": hs["equations_sha256"],
        "L": len(system["rhs"]),
        "n_blocks": len(system["psd_blocks"]),
        "n_free_variables": len(system["free_variables"]),
    }
    if write_reports:
        out_path = Path(str(prefix) + ".bundle.json")
        with open(out_path, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=2, sort_keys=True)
    return out


def run_verifier(manifest_path: str | Path, hash_system_path: str | Path | None = None,
                 env_python: str = "/opt/homebrew/opt/python@3.15/bin/python3") -> dict:
    """Run the pinned Pod-6 verifier CLI in a fresh subprocess and parse its JSON."""
    import subprocess
    env = dict(os.environ)
    env.update({
        "CUDA_VISIBLE_DEVICES": "",
        "PYTHONDONTWRITEBYTECODE": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
    })
    cmd = [env_python, "-B", "-W", "error", str(VERIFIER)]
    if hash_system_path is not None:
        cmd += ["--hash-system", str(hash_system_path)]
    else:
        cmd += ["--manifest", str(manifest_path)]
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    try:
        report = json.loads(proc.stdout)
    except Exception:
        report = {"raw_stdout": proc.stdout, "raw_stderr": proc.stderr}
    report["_returncode"] = proc.returncode
    if proc.stderr.strip():
        report["_stderr"] = proc.stderr
    return report


# ===========================================================================
# CLI: build Pod-6 bundle from exact model JSON + Farkas certificate JSON
# ===========================================================================
def _load_cert(cert_path: Path, model: ExactModel) -> dict:
    with open(cert_path, "r", encoding="utf-8") as fh:
        c = json.load(fh)
    # accept Y as list or dict by block name; also 'Y_blocks' alias
    Y = c.get("Y", c.get("Y_blocks"))
    lam = c.get("lambda", c.get("lam"))
    y_eq = c.get("y_eq", c.get("yE", c.get("y_E")))
    if Y is None or lam is None or y_eq is None:
        raise ValueError("certificate JSON needs Y (or Y_blocks), lambda (or lam), y_eq (or yE/y_E)")
    # normalize sparse-friendly matrices: leave dict/list as is for _normalize_Y
    Yn = []
    if isinstance(Y, dict):
        for blk in model.blocks:
            Mat = Y.get(blk.name, Y.get(f"Y_{blk.name}"))
            if Mat is None:
                raise ValueError(f"certificate missing Y block {blk.name}")
            Yn.append(Mat)
        Y = Yn
    return {"Y": Y, "lambda": lam, "y_eq": y_eq, "y_N": c.get("y_N", -1),
            "claim_id": c.get("claim_id")}


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Exact VQ Farkas -> Pod-6 rational_farkas bundle")
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--model", required=True, help="exact rational model JSON")
    b.add_argument("--certificate", required=True, help="Farkas certificate JSON (Y, lambda, y_eq, optional y_N)")
    b.add_argument("--orientation", choices=["dual", "primal"], default="dual")
    b.add_argument("--out-prefix", required=True)
    b.add_argument("--claim-id", default=None)
    b.add_argument("--verify", action="store_true")
    b.add_argument("--target-json", default=None)
    h = sub.add_parser("hash-system", help="print canonical hashes of a system JSON")
    h.add_argument("system")
    s = sub.add_parser("model-summary", help="summary of exact rational model JSON")
    s.add_argument("model")
    args = ap.parse_args(argv)

    if args.cmd == "hash-system":
        with open(args.system, "r", encoding="utf-8") as fh:
            system = json.load(fh)
        print(json.dumps({"hashes": system_hashes(system)}, indent=2, sort_keys=True))
        return 0
    if args.cmd == "model-summary":
        with open(args.model, "r", encoding="utf-8") as fh:
            model = ExactModel.from_json_dict(json.load(fh))
        print(json.dumps(model.summary(), indent=2, sort_keys=True))
        return 0
    # build
    with open(args.model, "r", encoding="utf-8") as fh:
        model = ExactModel.from_json_dict(json.load(fh))
    cert = _load_cert(Path(args.certificate), model)
    if args.orientation == "dual":
        system, meta = build_dual_feasibility_system(model)
    else:
        system, meta = build_primal_feasibility_system(model)
    target = None
    if args.target_json:
        with open(args.target_json, "r", encoding="utf-8") as fh:
            target = json.load(fh)
    claim_id = args.claim_id or cert.get("claim_id") or "vq-exact-farkas"
    manifest = make_manifest_for_farkas(model, system, meta, cert["Y"], cert["lambda"],
                                        cert["y_eq"], claim_id=claim_id,
                                        orientation=args.orientation, y_N=cert.get("y_N", -1),
                                        target=target)
    info = bundle_with_system(system, manifest, args.out_prefix)
    out = {"bundle": info, "model_summary": model.summary(), "system_meta": {k: v for k, v in meta.items() if k not in ("psd_row_map", "psd_rows_meta")}}
    if args.verify:
        rep = run_verifier(info["manifest_path"])
        out["verifier_report"] = rep
        out["accepted"] = bool(rep.get("results", [{}])[0].get("accepted", False)) if "results" in rep else False
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
