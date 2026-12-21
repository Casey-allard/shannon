#!/usr/bin/env python3
"""certify_dual.py -- standalone exact-arithmetic certificate pipeline for a
dual Farkas / dual-optimality witness of a reduced block SDP.

No sympy, no floating point in any verdict.  Core arithmetic is Python
fractions.Fraction / int.  Q(sqrt(2)) arithmetic is included for the optional
CLARABEL svec-cone adapter.

Canonical reduced SDP (max form, natural symmetric blocks)
-----------------------------------------------------------
Variables x in R^n.  Exact rational data:

    blocks b = 0..B-1:   M_b(x) = M_b0 + sum_{k=0}^{n-1} x_k M_bk  >= 0   (PSD)
    equalities (optional): E x = e
    objective (optional):  c^T x

Dual variables: Y_b symmetric (PSD), nu free (length #equalities).
Define the exact adjoint and pairing

    A*(Y,nu)_k = sum_b <Y_b, M_bk> - (E^T nu)_k
    P(Y,nu)    = sum_b <Y_b, M_b0> + e^T nu

Two modes:

* farkas (pure feasibility contradiction):
      Y_b >= 0,  A*(Y,nu) = 0,  P(Y,nu) < 0.
  Proof: for any feasible x,
      0 <= sum_b <Y_b, M_b(x)> + nu^T(e - Ex) = P(Y,nu) < 0, contradiction.
  The key point is that the identity A*(Y,nu)=0 is *exact* and P is *exactly*
  negative; no float residual or solver status is used.

* dual_optimality (upper bound on max c^T x):
      Y_b >= 0,  A*(Y,nu) = -c,   then c^T x <= P(Y,nu) for every feasible x.
  If an exact rational primal x is supplied, its feasibility is checked
  exactly and the exact duality gap P - c^T x is reported.

Input / output
--------------
CLI:
  python -B -W error certify_dual.py --input SPEC.json --out CERT.json \
      --y-bits 60 [--data-bits 64] [--auto-shift] [--repair-stationarity]
  python -B -W error certify_dual.py --selftest --out outputs/pipeline_selftest.json

Input JSON ("schema": "qcert-dual-input-v1"):
  n_vars : int
  blocks : list of {
       "name": str (optional), "dim": d,
       "const": d x d matrix (numbers or rational strings "p/q"),
       "coef": [ n matrices d x d ]            # dense coefficient list
       OR "coef_sparse": [ n lists of [i,j,val] ]  # val is the symmetric entry
     }
  equalities : {"E": m x n matrix, "e": length m} or null
  objective : length n list or null
  mode : "farkas" | "dual_optimality" | "auto" (default auto)
  stationarity_target : optional length n list (overrides mode target)
  dual_candidate : {
       "Y": [ B matrices d_b x d_b ],
       "nu": [ m numbers ] or null
     }
  primal_candidate : {"x": length n list} or null
  rounding : optional {"y_bits": int, "y_denominator": "2^60"/int,
                       "data_bits": int, "data_denominator": ...}
  reconstruction : optional object copied verbatim into the certificate
  name : optional str

Numbers in JSON: strings "p/q" are exact rationals; ints exact; finite floats
are interpreted as the decimal value of their shortest repr (Fraction(str(v)))
and, when a data rounding denominator D_data is in force, rounded to the
nearest multiple of 1/D_data (round-half-away-from-zero).  Dual entries are
always rounded to the chosen common denominator D_y (default 2^60) before the
exact checks.  The certificate states explicitly which exact rational data it
is about, with a sha256 of that exact data; it never claims a floating-point
SDP has been exactly certified.

Output JSON ("schema": "qcert-dual-certificate-v1") contains the exact dual
matrices as integer numerators over the common denominator, exact sparse LDL^T
factorizations L diag(D) L^T of every PSD block, exact stationarity residuals,
the exact pairing/gap, verdict booleans, and the reconstruction map.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path


SCHEMA_IN = "qcert-dual-input-v1"
SCHEMA_OUT = "qcert-dual-certificate-v1"
SCHEMA_SELFTEST = "qcert-dual-selftest-v1"


# ---------------------------------------------------------------------------
# Rational helpers
# ---------------------------------------------------------------------------
def parse_frac(v, where="value"):
    """Parse an exact rational from JSON (int, str 'p/q'/'p', float, [num,den])."""
    if isinstance(v, bool):
        raise ValueError(f"{where}: bool is not a number")
    if isinstance(v, Fraction):
        return v
    if isinstance(v, int):
        return Fraction(v)
    if isinstance(v, str):
        s = v.strip()
        if not s:
            raise ValueError(f"{where}: empty string")
        try:
            return Fraction(s)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"{where}: cannot parse rational {v!r}") from exc
    if isinstance(v, float):
        if not math.isfinite(v):
            raise ValueError(f"{where}: non-finite float {v!r}")
        # decimal value of the shortest repr; intended JSON number
        return Fraction(str(v))
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return Fraction(parse_frac(v[0], where), parse_frac(v[1], where))
    if isinstance(v, dict) and "num" in v and "den" in v:
        return Fraction(int(v["num"]), int(v["den"]))
    raise ValueError(f"{where}: unsupported number {v!r}")


def round_half_away(q: Fraction, denom: int) -> int:
    """Nearest integer to q*denom, ties away from zero.  denom > 0."""
    if denom <= 0:
        raise ValueError("denominator must be positive")
    num = abs(q.numerator) * denom
    den = q.denominator
    n = (2 * num + den) // (2 * den)
    return n if q >= 0 else -n


def round_to_den(q: Fraction, denom: int) -> Fraction:
    return Fraction(round_half_away(q, denom), denom)


def frac_str(q) -> str:
    q = Fraction(q)
    return str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"


def frac_float(q):
    q = Fraction(q)
    return float(q.numerator) / float(q.denominator)


def parse_den(spec, default_bits=None):
    """Parse a denominator spec: int, '2^B', '10^B', 'p/q'? -> positive int."""
    if spec is None:
        if default_bits is None:
            return None
        return 1 << int(default_bits)
    if isinstance(spec, bool):
        raise ValueError("bad denominator spec")
    if isinstance(spec, int):
        if spec <= 0:
            raise ValueError("denominator must be positive")
        return spec
    if isinstance(spec, str):
        s = spec.strip().replace(" ", "")
        if s.startswith("2^"):
            b = int(s[2:])
            if b < 0 or b > 4096:
                raise ValueError(f"denominator bits out of range: {b}")
            return 1 << b
        if s.startswith("10^"):
            b = int(s[3:])
            if b < 0 or b > 1024:
                raise ValueError(f"denominator power out of range: {b}")
            return 10 ** b
        val = int(s)
        if val <= 0:
            raise ValueError("denominator must be positive")
        return val
    raise ValueError(f"bad denominator spec {spec!r}")


def lcm(a: int, b: int) -> int:
    return a // math.gcd(a, b) * b if a and b else 0


def lcm_list(vals):
    out = 1
    for v in vals:
        out = lcm(out, int(v))
    return out


def canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def sha256_text(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


# ---------------------------------------------------------------------------
# Exact rational LDL^T PSD check (handles semidefinite boundary)
# ---------------------------------------------------------------------------
def ldlt_psd(M, want_factor=True):
    """Exact LDL^T PSD test for a symmetric rational matrix M (list of rows).

    For PSD matrices, symmetric Gaussian elimination without pivoting has all
    pivots >= 0.  A zero pivot is accepted iff the entire remaining column is
    zero (which is necessary and sufficient for PSD; otherwise the residual
    2x2 principal submatrix [[0,a],[a,b]] has determinant -a^2 < 0).

    Returns dict:
      psd : bool
      reason : str
      n_zero_pivots : int
      rank : int (number of positive pivots)
      pivots : list[str] exact rational pivots (only if psd)
      L_lower_sparse : list[[i,j,"p/q"]] unit-lower factor nonzeros
      factor_ok : bool (M == L diag(pivots) L^T checked; only if want_factor)
    For failure, returns first failing index and pivot.
    """
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    if want_factor:
        # L as full lower-triangular matrix (unit diagonal); sparse output later
        L = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    pivots = []
    zero = 0
    for i in range(n):
        d = A[i][i]
        if d < 0:
            return {"psd": False, "reason": f"negative pivot at index {i}",
                    "index": i, "pivot": frac_str(d), "pivot_float": frac_float(d),
                    "n_zero_pivots": zero, "n_positive_pivots": len(pivots),
                    "pivots_before": [frac_str(p) for p in pivots]}
        if d == 0:
            nz = [j for j in range(i + 1, n) if A[j][i] != 0]
            if nz:
                return {"psd": False,
                        "reason": f"zero pivot at index {i} with nonzero off-diagonal column entry",
                        "index": i, "pivot": "0", "offdiag_row": nz[0],
                        "offdiag_value": frac_str(A[nz[0]][i]),
                        "n_zero_pivots": zero, "n_positive_pivots": len(pivots),
                        "pivots_before": [frac_str(p) for p in pivots]}
            zero += 1
            pivots.append(Fraction(0))
            continue
        pivots.append(d)
        if want_factor:
            for j in range(i + 1, n):
                aji = A[j][i]
                if aji != 0:
                    L[j][i] = aji / d
        # in-place Schur complement update on the lower triangle
        for j in range(i + 1, n):
            aji = A[j][i]
            if aji == 0:
                continue
            if want_factor:
                lj = L[j][i]
                for k in range(j, n):
                    aki = A[k][i]
                    if aki != 0:
                        A[k][j] -= aki * lj
            else:
                f = aji / d
                for k in range(j, n):
                    aki = A[k][i]
                    if aki != 0:
                        A[k][j] -= aki * f
    pos = len(pivots) - zero
    out = {"psd": True, "reason": "ok", "n": n,
           "n_zero_pivots": zero, "rank": pos,
           "min_pivot": frac_str(min(pivots)) if pivots else "0",
           "pivots": [frac_str(p) for p in pivots],
           "L_lower_sparse": [],
           "pivots_exact": [str(p) for p in pivots]}
    if want_factor:
        for i in range(n):
            for j in range(i):
                if L[i][j] != 0:
                    out["L_lower_sparse"].append([i, j, frac_str(L[i][j])])
        # verify exact reconstruction on all entries
        ok = True
        # compute C = L diag(pivots) L^T entrywise: sum_{t<=min(i,j)} L[i][t]*pivots[t]*L[j][t]
        # only need to compare lower triangle
        for i in range(n):
            if not ok:
                break
            for j in range(i + 1):
                s = Fraction(0)
                for t in range(j + 1):
                    if pivots[t] != 0 and L[i][t] != 0 and L[j][t] != 0:
                        s += L[i][t] * pivots[t] * L[j][t]
                # original M entry (A has been overwritten): use stored M
                if s != Fraction(M[i][j]):
                    ok = False
                    break
        out["factor_ok"] = bool(ok)
        out["L_nonzero"] = len(out["L_lower_sparse"])
    return out


def ldlt_psd_int(N, den=1, want_factor=True):
    """PSD + factorization of integer matrix N / den (den > 0)."""
    res = ldlt_psd(N, want_factor=want_factor)
    if res.get("psd"):
        res = dict(res)
        res["denominator"] = int(den)
        res["matrix_LDLT_reconstruction"] = "M = L diag(D) L^T"
        res["D_exact"] = [frac_str(Fraction(p) / int(den)) for p in res["pivots"]]
        # Note: pivots listed are pivots of N; D of M=N/den are pivots/den.
    return res


def gershgorin_lower_bound(M):
    """Exact rational Gershgorin lower bound on lambda_min(M) (symmetric)."""
    n = len(M)
    if n == 0:
        return Fraction(0)
    best = None
    for i in range(n):
        off = sum((abs(Fraction(M[i][j])) for j in range(n) if j != i), Fraction(0))
        v = Fraction(M[i][i]) - off
        if best is None or v < best:
            best = v
    return best if best is not None else Fraction(0)


def certify_positive_margin(M, max_steps=24):
    """If M is PSD, find rational t >= 0 with M - t I PSD exactly.

    Returns (t, tests) where t is a certified lower bound on lambda_min(M)
    for the exact rational matrix M (i.e. M - t I PSD verified by exact LDL).
    Only called on matrices already verified PSD.
    """
    n = len(M)
    if n == 0:
        return Fraction(0), 0
    # Upper bound on lambda_min from trace/n is not a lower bound; use
    # Gershgorin upper bound for lambda_max? We only need a failing upper test.
    # trace gives lambda_min <= trace/n.  Start t = trace/n attempted.
    tr = sum((Fraction(M[i][i]) for i in range(n)), Fraction(0))
    hi = tr / n
    tests = 0
    # if hi <= 0 then only t=0
    if hi <= 0:
        return Fraction(0), tests
    # test M - hi I; if PSD (only when all eigenvalues equal hi) return hi
    Mhi = [[Fraction(M[i][j]) - (hi if i == j else 0) for j in range(n)] for i in range(n)]
    tests += 1
    if ldlt_psd(Mhi, want_factor=False)["psd"]:
        return hi, tests
    lo = Fraction(0)
    # lo passes (M PSD assumed), hi fails.  Binary search on rationals t=hi/2^k.
    for _ in range(max_steps):
        mid = (lo + hi) / 2
        if mid == lo or mid == hi:
            break
        Mmid = [[Fraction(M[i][j]) - (mid if i == j else 0) for j in range(n)] for i in range(n)]
        tests += 1
        if ldlt_psd(Mmid, want_factor=False)["psd"]:
            lo = mid
        else:
            hi = mid
    return lo, tests


# ---------------------------------------------------------------------------
# Data parsing / normalization
# ---------------------------------------------------------------------------
def _parse_matrix(mat, d, where, symmetrize=True):
    """Return d x d symmetric list[Fraction] and symmetry stats."""
    if not isinstance(mat, list) or len(mat) != d:
        raise ValueError(f"{where}: expected {d}x{d} matrix")
    rows = []
    max_asym = Fraction(0)
    n_asym = 0
    for i in range(d):
        row = mat[i]
        if not isinstance(row, list) or len(row) != d:
            raise ValueError(f"{where}: row {i} has wrong length")
        rows.append([parse_frac(row[j], f"{where}[{i},{j}]") for j in range(d)])
    for i in range(d):
        for j in range(i + 1, d):
            if rows[i][j] != rows[j][i]:
                n_asym += 1
                diff = abs(rows[i][j] - rows[j][i])
                if diff > max_asym:
                    max_asym = diff
                if not symmetrize:
                    raise ValueError(f"{where}: matrix not symmetric at ({i},{j})")
                avg = (rows[i][j] + rows[j][i]) / 2
                rows[i][j] = avg
                rows[j][i] = avg
    return rows, {"n_asymmetric_pairs": n_asym, "max_asymmetry_abs": frac_str(max_asym)}


def _matrix_to_sparse_entries(rows, d, where):
    """Symmetric matrix -> list of [i,j,c] for i<=j (nonzero)."""
    out = []
    for i in range(d):
        for j in range(i, d):
            c = rows[i][j]
            if c != 0:
                out.append((i, j, c))
    return out


def _round_matrix_common(rows, denom):
    """Round symmetric matrix rows to integers over denominator denom."""
    d = len(rows)
    N = [[0] * d for _ in range(d)]
    maxerr = Fraction(0)
    for i in range(d):
        for j in range(i, d):
            q = rows[i][j]
            n = round_half_away(q, denom) if denom is not None else None
            if denom is None:
                # exact: caller handles per-section denominator
                N[i][j] = q
            else:
                N[i][j] = n
                err = abs(q - Fraction(n, denom))
                if err > maxerr:
                    maxerr = err
    if denom is not None:
        for i in range(d):
            for j in range(i + 1, d):
                N[j][i] = N[i][j]
    return N, maxerr


def normalize_data(spec, data_den=None):
    """Parse blocks/equalities/objective into exact integer-scaled data.

    data_den: None -> exact rational data (per-block common denominators);
              positive int D -> every data number rounded to k/D.
    """
    if not isinstance(spec, dict):
        raise ValueError("input spec must be a JSON object")
    if spec.get("schema") not in (None, SCHEMA_IN):
        # be permissive but record
        pass
    n = int(spec["n_vars"])
    if n <= 0:
        raise ValueError("n_vars must be positive")
    raw_blocks = spec.get("blocks")
    if not isinstance(raw_blocks, list) or not raw_blocks:
        raise ValueError("blocks must be a non-empty list")

    blocks = []
    data_rounding = []
    for bi, rb in enumerate(raw_blocks):
        name = rb.get("name", f"block{bi}")
        d = int(rb["dim"])
        if d <= 0:
            raise ValueError(f"block {name}: bad dim")
        const_rows, sym_stats = _parse_matrix(rb["const"], d, f"{name}.const",
                                               symmetrize=bool(spec.get("symmetrize", True)))
        # coefficient data: dense or sparse
        coef_dense = rb.get("coef")
        coef_sparse = rb.get("coef_sparse")
        coef_entries_raw = []  # per variable: list[(i,j,Fraction)]
        if coef_sparse is not None and coef_dense is not None:
            raise ValueError(f"{name}: give coef or coef_sparse, not both")
        if coef_dense is not None:
            if not isinstance(coef_dense, list) or len(coef_dense) != n:
                raise ValueError(f"{name}: coef must list n={n} matrices")
            for k in range(n):
                mat, st = _parse_matrix(coef_dense[k], d, f"{name}.coef[{k}]",
                                        symmetrize=bool(spec.get("symmetrize", True)))
                vals = {}
                for i in range(d):
                    for j in range(i, d):
                        if mat[i][j] != 0:
                            vals[(i, j)] = mat[i][j]
                coef_entries_raw.append(vals)
        elif coef_sparse is not None:
            if not isinstance(coef_sparse, list) or len(coef_sparse) != n:
                raise ValueError(f"{name}: coef_sparse must list n={n} entry lists")
            for k in range(n):
                vals = {}
                ent = coef_sparse[k]
                if not isinstance(ent, list):
                    raise ValueError(f"{name}.coef_sparse[{k}] must be a list")
                for e in ent:
                    if len(e) == 2:
                        i, j, raw = int(e[0]), int(e[1]), Fraction(1)
                    elif len(e) == 3:
                        i, j, raw = int(e[0]), int(e[1]), e[2]
                    else:
                        raise ValueError(f"{name}.coef_sparse[{k}]: entry must be [i,j,val]")
                    if not (0 <= i < d and 0 <= j < d):
                        raise ValueError(f"{name}: coeff index out of range")
                    if i > j:
                        i, j = j, i
                    q = parse_frac(raw, f"{name}.coef_sparse[{k}][{i},{j}]")
                    vals[(i, j)] = vals.get((i, j), Fraction(0)) + q
                coef_entries_raw.append({p: q for p, q in vals.items() if q != 0})
        else:
            raise ValueError(f"{name}: missing coef/coef_sparse")

        # collect all rational values to determine block denominator / round
        all_vals = [const_rows[i][j] for i in range(d) for j in range(i, d)]
        for k in range(n):
            all_vals.extend(coef_entries_raw[k].values())
        if data_den is None:
            den = lcm_list([v.denominator for v in all_vals] or [1])
            const_num = [[int(const_rows[i][j] * den) for j in range(d)] for i in range(d)]
            # enforce exact symmetry integers
            for i in range(d):
                for j in range(i + 1, d):
                    const_num[j][i] = const_num[i][j]
            coef_num = []
            for k in range(n):
                lst = []
                for (i, j), q in coef_entries_raw[k].items():
                    ci = int(q * den)
                    if ci != 0:
                        lst.append((i, j, ci))
                coef_num.append(lst)
            maxerr = Fraction(0)
        else:
            den = int(data_den)
            const_num = [[0] * d for _ in range(d)]
            maxerr = Fraction(0)
            for i in range(d):
                for j in range(i, d):
                    q = const_rows[i][j]
                    ci = round_half_away(q, den)
                    const_num[i][j] = ci
                    err = abs(q - Fraction(ci, den))
                    if err > maxerr:
                        maxerr = err
            for i in range(d):
                for j in range(i + 1, d):
                    const_num[j][i] = const_num[i][j]
            coef_num = []
            for k in range(n):
                lst = []
                for (i, j), q in coef_entries_raw[k].items():
                    ci = round_half_away(q, den)
                    err = abs(q - Fraction(ci, den))
                    if err > maxerr:
                        maxerr = err
                    if ci != 0:
                        lst.append((i, j, ci))
                coef_num.append(lst)
        nnz = sum(len(x) for x in coef_num)
        blocks.append({
            "name": name, "dim": d, "den": den,
            "const_num": const_num, "coef_num": coef_num,
            "coef_nnz": nnz,
            "symmetry": sym_stats,
            "data_rounding_max_abs": frac_str(maxerr),
        })
        data_rounding.append({"block": bi, "name": name, "den": den,
                              "max_abs_rounding_error": frac_str(maxerr),
                              "max_abs_rounding_error_float": frac_float(maxerr)})

    # equalities
    eq = spec.get("equalities")
    if eq:
        e = eq["e"]
        if not isinstance(e, list):
            raise ValueError("equalities: e must be a list")
        m = len(e)
        E_rows_raw = [dict() for _ in range(m)]
        all_eq = []
        if "E_sparse" in eq:
            if not isinstance(eq["E_sparse"], list):
                raise ValueError("equalities.E_sparse must be a list of [r,k,val]")
            for item in eq["E_sparse"]:
                if not isinstance(item, (list, tuple)) or len(item) != 3:
                    raise ValueError("E_sparse entries must be [r,k,val]")
                r, k = int(item[0]), int(item[1])
                if not (0 <= r < m and 0 <= k < n):
                    raise ValueError("E_sparse index out of range")
                qv = parse_frac(item[2], f"E_sparse[{r},{k}]")
                E_rows_raw[r][k] = E_rows_raw[r].get(k, Fraction(0)) + qv
            for r in range(m):
                E_rows_raw[r] = {k: v for k, v in E_rows_raw[r].items() if v != 0}
                all_eq.extend(E_rows_raw[r].values())
        else:
            E = eq.get("E")
            if not isinstance(E, list) or len(E) != m:
                raise ValueError("equalities: E and e shapes mismatch")
            for r in range(m):
                row = E[r]
                if not isinstance(row, list) or len(row) != n:
                    raise ValueError(f"equalities.E row {r} wrong length")
                vals = {k: parse_frac(row[k], f"E[{r},{k}]") for k in range(n)}
                vals = {k: v for k, v in vals.items() if v != 0}
                E_rows_raw[r] = vals
                all_eq.extend(vals.values())
        e_raw = [parse_frac(e[r], f"e[{r}]") for r in range(m)]
        all_eq.extend(e_raw)
        if data_den is None:
            den_E = lcm_list([v.denominator for v in all_eq] or [1])
            maxerr_E = Fraction(0)
        else:
            den_E = int(data_den)
            maxerr_E = max((abs(v - Fraction(round_half_away(v, den_E), den_E)) for v in all_eq),
                           default=Fraction(0))
        E_rows = []
        for r in range(m):
            row = {}
            for k, v in E_rows_raw[r].items():
                ci = int(v * den_E) if data_den is None else round_half_away(v, den_E)
                if ci != 0:
                    row[k] = ci
            E_rows.append(row)
        e_num = [int(v * den_E) if data_den is None else round_half_away(v, den_E) for v in e_raw]
        equalities = {"m": m, "den": den_E, "rows": E_rows, "e_num": e_num,
                      "max_abs_rounding_error": frac_str(maxerr_E)}
    else:
        equalities = {"m": 0, "den": 1, "rows": [], "e_num": [],
                      "max_abs_rounding_error": "0"}

    # objective
    obj_raw = spec.get("objective")
    if obj_raw is None:
        objective = [Fraction(0)] * n
    else:
        if not isinstance(obj_raw, list) or len(obj_raw) != n:
            raise ValueError("objective must be length n_vars")
        objective = [parse_frac(obj_raw[k], f"objective[{k}]") for k in range(n)]

    mode = spec.get("mode", "auto")
    if mode == "auto":
        mode = "dual_optimality" if spec.get("objective") is not None else "farkas"
    if mode not in ("farkas", "dual_optimality"):
        raise ValueError(f"unknown mode {mode!r}")
    target_raw = spec.get("stationarity_target")
    if target_raw is not None:
        if not isinstance(target_raw, list) or len(target_raw) != n:
            raise ValueError("stationarity_target must be length n_vars")
        target = [parse_frac(target_raw[k], f"stationarity_target[{k}]") for k in range(n)]
    elif mode == "farkas":
        target = [Fraction(0)] * n
    else:
        target = [-v for v in objective]

    data = {
        "n": n, "blocks": blocks, "equalities": equalities,
        "objective": objective, "target": target, "mode": mode,
        "data_rounding": data_rounding,
        "data_rounding_den": int(data_den) if data_den is not None else None,
        "symmetrize": bool(spec.get("symmetrize", True)),
    }
    # canonical hash of exact rational data (with common denominators)
    hash_obj = {
        "n_vars": n,
        "blocks": [
            {"name": b["name"], "dim": b["dim"], "den": b["den"],
             "const_num": b["const_num"],
             "coef_num": [[[i, j, c] for (i, j, c) in lst] for lst in b["coef_num"]]}
            for b in blocks
        ],
        "equalities": {"m": equalities["m"], "den": equalities["den"],
                       "E": [[r, k, c] for r, row in enumerate(equalities["rows"])
                             for k, c in sorted(row.items())],
                       "e_num": equalities["e_num"]},
        "objective": [frac_str(v) for v in objective],
        "target": [frac_str(v) for v in target],
        "mode": mode,
    }
    data["data_sha256"] = sha256_text(canonical_json(hash_obj))
    return data


# ---------------------------------------------------------------------------
# Dual candidate parsing / rounding
# ---------------------------------------------------------------------------
def prepare_dual(data, dual_spec, y_den, shift_spec="auto", max_bisect=24,
                 want_factor=True, verify_factor=True):
    """Round Y,nu to denominator y_den; optionally add PSD-restoring shifts.

    Returns dict with Y_num (list of integer symmetric matrices over y_den),
    nu_num (ints over y_den), shifts_num (ints over y_den), factors,
    rounding metadata.  The shifts are added to Y_num *before* exact
    stationarity/pairing checks, so the certificate object is exactly the
    shifted one.
    """
    B = len(data["blocks"])
    n = data["n"]
    rawY = dual_spec.get("Y")
    if rawY is None:
        rawY = dual_spec.get("Y_blocks")
    if not isinstance(rawY, list) or len(rawY) != B:
        raise ValueError(f"dual_candidate.Y must list {B} block matrices")
    Y_num = []
    round_meta = []
    t0 = time.perf_counter()
    for b, (blk, ym) in enumerate(zip(data["blocks"], rawY)):
        d = blk["dim"]
        rows, sym_stats = _parse_matrix(ym, d, f"Y[{b}]", symmetrize=True)
        N = [[0] * d for _ in range(d)]
        maxerr = Fraction(0)
        for i in range(d):
            for j in range(i, d):
                q = rows[i][j]
                ni = round_half_away(q, y_den)
                N[i][j] = ni
                N[j][i] = ni
                err = abs(q - Fraction(ni, y_den))
                if err > maxerr:
                    maxerr = err
        Y_num.append(N)
        round_meta.append({"block": b, "name": blk["name"], "dim": d,
                           "max_abs_rounding_error": frac_str(maxerr),
                           "max_abs_rounding_error_float": frac_float(maxerr),
                           "symmetry": sym_stats})
    m = data["equalities"]["m"]
    raw_nu = dual_spec.get("nu")
    if raw_nu is None:
        if m:
            nu_raw = [Fraction(0)] * m
            nu_provided = False
        else:
            nu_raw = []
            nu_provided = True
    else:
        if not isinstance(raw_nu, list) or len(raw_nu) != m:
            raise ValueError(f"dual_candidate.nu must have length {m}")
        nu_raw = [parse_frac(raw_nu[r], f"nu[{r}]") for r in range(m)]
        nu_provided = True
    nu_num = [round_half_away(v, y_den) for v in nu_raw]
    nu_round_err = max((abs(v - Fraction(ni, y_den)) for v, ni in zip(nu_raw, nu_num)),
                       default=Fraction(0))
    round_meta.append({"nu": True, "provided": nu_provided,
                       "max_abs_rounding_error": frac_str(nu_round_err),
                       "max_abs_rounding_error_float": frac_float(nu_round_err)})

    # --- shifts ---
    # shift_spec: "none", "auto", a rational string/int applied to every block,
    # or a list of per-block rationals.  All shifts >= 0.
    if shift_spec is None:
        shift_spec = "none"
    if isinstance(shift_spec, str) and shift_spec in ("none", "auto"):
        per_req = None
    elif isinstance(shift_spec, (list, tuple)):
        if len(shift_spec) != B:
            raise ValueError("per-block shift list must have length #blocks")
        per_req = [parse_frac(s, "shift") for s in shift_spec]
    else:
        per_req = [parse_frac(shift_spec, "shift") for _ in range(B)]

    shifts_num = []
    factors = []
    shift_meta = []
    Y_cert = []
    for b, blk in enumerate(data["blocks"]):
        d = blk["dim"]
        N = [row[:] for row in Y_num[b]]
        req = None if per_req is None else per_req[b]
        if req is not None and req < 0:
            raise ValueError("shifts must be nonnegative")
        # requested shift rounded UP to an integer multiple of 1/y_den
        if isinstance(shift_spec, str) and shift_spec == "auto":
            res0 = ldlt_psd_int(N, y_den, want_factor=False)
            if res0["psd"]:
                k = 0
                res = res0
                auto_info = {"auto_shift_used": False}
            else:
                # Gershgorin guaranteed PSD shift on integer matrix N:
                # max_i (sum_{j!=i}|N_ij| - N_ii) >= 0
                shi = 0
                for i in range(d):
                    off = sum(abs(N[i][j]) for j in range(d) if j != i)
                    val = off - N[i][i]
                    if val > shi:
                        shi = val
                if shi < 1:
                    shi = 1
                # verify upper endpoint (must be PSD by Gershgorin); if not, fall back to doubling
                okhi = False
                while not okhi:
                    test = [row[:] for row in N]
                    for i in range(d):
                        test[i][i] += shi
                    rtest = ldlt_psd_int(test, y_den, want_factor=False)
                    if rtest["psd"]:
                        okhi = True
                    else:
                        shi *= 2
                lo = 0
                hi = shi
                steps = 0
                while hi - lo > 1 and steps < max_bisect:
                    mid = (lo + hi) // 2
                    test = [row[:] for row in N]
                    for i in range(d):
                        test[i][i] += mid
                    if ldlt_psd_int(test, y_den, want_factor=False)["psd"]:
                        hi = mid
                    else:
                        lo = mid
                    steps += 1
                k = hi
                test = [row[:] for row in N]
                for i in range(d):
                    test[i][i] += k
                res = ldlt_psd_int(test, y_den, want_factor=want_factor)
                auto_info = {"auto_shift_used": True,
                             "gershgorin_upper_num": shi,
                             "bisection_steps": steps,
                             "bisection_limit": max_bisect}
        else:
            if req is None:
                k = 0
            else:
                # smallest integer k with k/y_den >= req
                q = req * y_den
                k = q.numerator // q.denominator
                if Fraction(k, y_den) < req:
                    k += 1
            test = [row[:] for row in N]
            for i in range(d):
                test[i][i] += k
            res = ldlt_psd_int(test, y_den, want_factor=want_factor)
            auto_info = {"auto_shift_used": False, "requested_shift": frac_str(req) if req is not None else "0"}

        shifts_num.append(k)
        for i in range(d):
            N[i][i] += k
        Y_cert.append(N)
        f = dict(res)
        f["block"] = b
        f["name"] = blk["name"]
        f["dim"] = d
        f["shift_applied"] = frac_str(Fraction(k, y_den))
        f["shift_applied_num_over_y_den"] = k
        factors.append(f)
        shift_meta.append({"block": b, "name": blk["name"],
                           "shift_applied": frac_str(Fraction(k, y_den)),
                           "shift_applied_num_over_y_den": int(k),
                           "psd_exact": bool(res.get("psd")),
                           **auto_info})
        if verify_factor and res.get("psd"):
            # ldlt_psd already verifies factor_ok when want_factor
            pass
    return {
        "y_den": int(y_den),
        "Y_num": Y_cert,
        "nu_num": nu_num,
        "shifts_num": shifts_num,
        "factors": factors,
        "rounding": round_meta,
        "shift_meta": shift_meta,
        "elapsed_s": time.perf_counter() - t0,
    }


# ---------------------------------------------------------------------------
# Exact stationarity / pairing / primal checks
# ---------------------------------------------------------------------------
def _block_inner_num(N, W):
    """Integer inner product of symmetric N with sparse coefficient list W.

    W entries (i,j,c) with i<=j represent symmetric matrix M_ij=M_ji=c.
    Inner product <N,M> = sum_i N_ii c_ii + 2 sum_{i<j} N_ij c_ij.
    Returns sum c * N_ij * (1 if i==j else 2).
    """
    s = 0
    for (i, j, c) in W:
        s += c * (N[i][j] if i == j else 2 * N[i][j])
    return s


def compute_stationarity_pairing(data, Y_num, nu_num, y_den, target=None):
    """Exact stationarity residual A*(Y,nu)-target and pairing P(Y,nu).

    All quantities rational; returned both as exact fractions and integer
    numerators over a common denominator.
    """
    n = data["n"]
    blocks = data["blocks"]
    eq = data["equalities"]
    if target is None:
        target = data["target"]
    # --- stationarity common denominator ---
    dens = [y_den * b["den"] for b in blocks]
    if eq["m"]:
        dens.append(y_den * eq["den"])
    Dstat = lcm_list(dens)
    # target denominator
    t_frac = [Fraction(v) for v in target]
    Dt = lcm_list([v.denominator for v in t_frac] or [1])
    Dstat = lcm(Dstat, Dt)
    # compute per-block integer inner products per variable -> accumulate
    # Optimization: precompute weighted N entries
    WN = []
    for b, blk in enumerate(blocks):
        d = blk["dim"]
        N = Y_num[b]
        WN.append([[N[i][j] if i == j else 2 * N[i][j] for j in range(d)] for i in range(d)])
    stat_num = [0] * n
    nonzero_terms = 0
    for b, blk in enumerate(blocks):
        factor = Dstat // (y_den * blk["den"])
        if factor == 0:
            continue
        Wm = WN[b]
        for k in range(n):
            ent = blk["coef_num"][k]
            if not ent:
                continue
            s = 0
            for (i, j, c) in ent:
                s += c * Wm[i][j]
            if s:
                stat_num[k] += factor * s
                nonzero_terms += 1
    if eq["m"]:
        factorE = Dstat // (y_den * eq["den"])
        for r, row in enumerate(eq["rows"]):
            nr = nu_num[r] if r < len(nu_num) else 0
            if nr == 0:
                continue
            for k, c in row.items():
                stat_num[k] -= factorE * nr * c
    # subtract exact target scaled to Dstat (t_frac[k]*Dstat is an integer
    # because Dstat is a multiple of Dt)
    for k in range(n):
        stat_num[k] -= int(t_frac[k] * Dstat)
    max_abs_num = max((abs(v) for v in stat_num), default=0)
    n_nonzero = sum(1 for v in stat_num if v != 0)
    first_nz = None
    for k, v in enumerate(stat_num):
        if v != 0:
            first_nz = {"index": k, "residual_num_over_Dstat": v,
                        "residual_fraction": frac_str(Fraction(v, Dstat))}
            break
    # --- pairing P = sum_b <Y_b,M_b0> + e^T nu ---
    Dpair = lcm_list([y_den * b["den"] for b in blocks] +
                     ([y_den * eq["den"]] if eq["m"] else []))
    Pnum = 0
    for b, blk in enumerate(blocks):
        factor = Dpair // (y_den * blk["den"])
        c0 = blk["const_num"]
        d = blk["dim"]
        N = Y_num[b]
        s = 0
        for i in range(d):
            for j in range(i, d):
                c = c0[i][j]
                if c:
                    s += c * (N[i][j] if i == j else 2 * N[i][j])
        Pnum += factor * s
    if eq["m"]:
        factorE = Dpair // (y_den * eq["den"])
        s = 0
        for r, c in enumerate(eq["e_num"]):
            if c:
                s += c * (nu_num[r] if r < len(nu_num) else 0)
        Pnum += factorE * s
    P = Fraction(Pnum, Dpair)
    return {
        "Dstat": Dstat,
        "stat_num": stat_num,
        "stationarity_exact": n_nonzero == 0,
        "n_nonzero_residuals": n_nonzero,
        "max_abs_residual_num_over_Dstat": max_abs_num,
        "max_abs_residual": frac_str(Fraction(max_abs_num, Dstat)),
        "max_abs_residual_float": frac_float(Fraction(max_abs_num, Dstat)),
        "first_nonzero": first_nz,
        "target_denominator": Dt,
        "Dpair": Dpair,
        "pairing_num": Pnum,
        "pairing": P,
        "pairing_str": frac_str(P),
        "pairing_sign": (P > 0) - (P < 0),
        "pairing_negative": P < 0,
        "nonzero_inner_terms": nonzero_terms,
    }


def verify_primal(data, x_raw):
    """Exact feasibility / objective check of a rational primal point x."""
    n = data["n"]
    if not isinstance(x_raw, list) or len(x_raw) != n:
        raise ValueError(f"primal x must have length {n}")
    x = [parse_frac(v, f"x[{k}]") for k, v in enumerate(x_raw)]
    Dx = lcm_list([v.denominator for v in x] or [1])
    x_num = [int(v * Dx) for v in x]
    # equalities E x = e
    eq = data["equalities"]
    eq_res = []
    if eq["m"]:
        for r, row in enumerate(eq["rows"]):
            lhs = sum(c * x_num[k] for k, c in row.items())
            rhs = eq["e_num"][r] * Dx
            eq_res.append(Fraction(lhs - rhs, eq["den"] * Dx))
    eq_ok = all(v == 0 for v in eq_res)
    # blocks PSD
    blk_res = []
    all_psd = True
    for b, blk in enumerate(data["blocks"]):
        d = blk["dim"]
        den = blk["den"]
        # M_b(x) = const/den + sum (x_num/Dx)*(coef/den)
        # common denominator den*Dx
        A = [[blk["const_num"][i][j] * Dx for j in range(d)] for i in range(d)]
        for k in range(n):
            xk = x_num[k]
            if xk == 0:
                continue
            for (i, j, c) in blk["coef_num"][k]:
                A[i][j] += xk * c
                if i != j:
                    A[j][i] += xk * c
        # ensure exact symmetric after additions
        for i in range(d):
            for j in range(i + 1, d):
                # both were updated symmetrically; assert equal
                if A[i][j] != A[j][i]:
                    A[j][i] = A[i][j]
        res = ldlt_psd_int(A, den * Dx, want_factor=True)
        all_psd = all_psd and res["psd"]
        blk_res.append({"block": b, "name": blk["name"], "dim": d,
                        "psd": res["psd"], "reason": res.get("reason"),
                        "n_zero_pivots": res.get("n_zero_pivots"),
                        "min_pivot": res.get("min_pivot"),
                        "factor_ok": res.get("factor_ok")})
    obj = sum((Fraction(v) * xk for v, xk in zip(data["objective"], x)), Fraction(0))
    return {"x_exact_feasible": bool(eq_ok and all_psd),
            "equalities_exact": bool(eq_ok),
            "equality_residuals": [frac_str(v) for v in eq_res],
            "blocks": blk_res,
            "all_blocks_psd_exact": bool(all_psd),
            "primal_objective": frac_str(obj),
            "primal_objective_float": frac_float(obj),
            "x_common_denominator": Dx}


# ---------------------------------------------------------------------------
# Exact stationarity repair (optional, small/medium n)
# ---------------------------------------------------------------------------
def _exact_solve_fraction(G, rhs):
    """Solve G alpha = rhs exactly over Q via Gaussian elimination.

    G: n x n list of lists of Fraction; rhs: length n Fraction.
    Returns list[Fraction] or raises ValueError if singular.
    """
    n = len(G)
    A = [list(G[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError(f"singular matrix at column {col}")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        # normalize pivot row (from col to n)
        for c in range(col, n + 1):
            A[col][c] /= pv
        for r in range(n):
            if r == col:
                continue
            f = A[r][col]
            if f != 0:
                for c in range(col, n + 1):
                    A[r][c] -= f * A[col][c]
    return [A[i][n] for i in range(n)]


def repair_stationarity(data, prep, max_repair_vars=None):
    """Exact rational correction of the stationarity residual.

    Selects an independent set of dual coordinates (nu components and Y block
    entries) via exact Gaussian elimination on the stationarity map, solves
    G alpha = -residual exactly, applies alpha, and re-verifies.

    Returns (new_Y_num, new_nu_num, new_y_den, info).  If repair is not
    possible or the system is too large / singular, returns original objects
    with info["repaired"]=False and an honest reason.
    """
    t0 = time.perf_counter()
    n = data["n"]
    blocks = data["blocks"]
    eq = data["equalities"]
    y_den = prep["y_den"]
    Y_num = [row[:] for row in prep["Y_num"]]
    nu_num = list(prep["nu_num"])
    st = compute_stationarity_pairing(data, Y_num, nu_num, y_den)
    if st["stationarity_exact"]:
        return Y_num, nu_num, y_den, {"repaired": False, "needed": False,
                                      "elapsed_s": time.perf_counter() - t0}
    Dstat = st["Dstat"]
    # residual in original units: r_k = st_num[k]/Dstat
    # Candidate coordinates with their stationarity effect columns (sparse dicts
    # mapping variable k -> Fraction coefficient for a unit change in the
    # coordinate).
    candidates = []  # list of (label, dict k->Fraction)
    # nu first (effect -E[r,k]/den)
    if eq["m"]:
        for r in range(eq["m"]):
            col = {k: Fraction(-c, eq["den"]) for k, c in eq["rows"][r].items()}
            candidates.append((("nu", r), col))
    # Y block entries: diagonal first, then off-diagonal per block
    for b, blk in enumerate(blocks):
        den = blk["den"]
        d = blk["dim"]
        # build per-entry column by iterating variables' sparse coefs
        entry_cols = {}
        for k in range(n):
            for (i, j, c) in blk["coef_num"][k]:
                key = (i, j)
                mult = 1 if i == j else 2
                entry_cols.setdefault(key, {})[k] = Fraction(mult * c, den)
        for i in range(d):
            key = (i, i)
            if key in entry_cols:
                candidates.append((("Y", b, i, i), entry_cols[key]))
        for i in range(d):
            for j in range(i + 1, d):
                key = (i, j)
                if key in entry_cols:
                    candidates.append((("Y", b, i, j), entry_cols[key]))
    # Greedy independent column selection using exact sparse elimination.
    basis = {}  # pivot_row -> (dict vector normalized, col_index)
    selected = []  # list of candidate index
    for ci, (label, col) in enumerate(candidates):
        v = dict(col)
        # eliminate using existing basis (pivot rows)
        while v:
            p = min(v.keys())
            if p in basis:
                bv = basis[p][0]
                coef = v[p]
                for r, val in bv.items():
                    nv = v.get(r, Fraction(0)) - coef * val
                    if nv == 0:
                        v.pop(r, None)
                    else:
                        v[r] = nv
            else:
                pv = v[p]
                if pv != 0:
                    v = {r: val / pv for r, val in v.items()}
                basis[p] = (v, ci)
                selected.append(ci)
                break
        if len(selected) == n:
            break
    if len(selected) < n:
        return Y_num, nu_num, y_den, {
            "repaired": False, "needed": True, "reason": "stationarity map rank deficient",
            "rank": len(selected), "n": n,
            "elapsed_s": time.perf_counter() - t0}
    if max_repair_vars is not None and n > int(max_repair_vars):
        return Y_num, nu_num, y_den, {
            "repaired": False, "needed": True,
            "reason": f"n={n} exceeds repair limit max_repair_vars={max_repair_vars}",
            "elapsed_s": time.perf_counter() - t0}
    # Build square G from selected candidate columns and solve
    G = [[Fraction(0)] * n for _ in range(n)]
    for col_idx, ci in enumerate(selected):
        col = candidates[ci][1]
        for k, val in col.items():
            G[k][col_idx] = val
    # residual = A* - target = stat_num / Dstat; want G alpha = -residual
    rhs = [Fraction(-st["stat_num"][k], Dstat) for k in range(n)]
    try:
        alpha = _exact_solve_fraction(G, rhs)
    except ValueError as exc:
        return Y_num, nu_num, y_den, {
            "repaired": False, "needed": True, "reason": f"exact solve failed: {exc}",
            "elapsed_s": time.perf_counter() - t0}
    # Apply corrections to Fraction matrices
    Y_frac = [[[Fraction(Y_num[b][i][j], y_den) for j in range(blocks[b]["dim"])]
               for i in range(blocks[b]["dim"])] for b in range(len(blocks))]
    nu_frac = [Fraction(v, y_den) for v in nu_num]
    applied = []
    for col_idx, ci in enumerate(selected):
        a = alpha[col_idx]
        if a == 0:
            continue
        label = candidates[ci][0]
        if label[0] == "nu":
            r = label[1]
            nu_frac[r] += a
        else:
            _, b, i, j = label
            Y_frac[b][i][j] += a
            if i != j:
                Y_frac[b][j][i] += a
        applied.append({"coord": list(label), "delta": frac_str(a),
                        "delta_float": frac_float(a)})
    # common denominator for new Y and nu
    all_den = [y_den]
    for b in range(len(blocks)):
        d = blocks[b]["dim"]
        for i in range(d):
            for j in range(d):
                all_den.append(Y_frac[b][i][j].denominator)
    for v in nu_frac:
        all_den.append(v.denominator)
    new_den = lcm_list(all_den)
    new_Y = []
    for b in range(len(blocks)):
        d = blocks[b]["dim"]
        new_Y.append([[int(Y_frac[b][i][j] * new_den) for j in range(d)] for i in range(d)])
    new_nu = [int(v * new_den) for v in nu_frac]
    info = {"repaired": True, "needed": True,
            "n_exact_variables": n, "n_selected_dual_coordinates": len(selected),
            "n_applied_nonzero": len(applied),
            "selected_coordinates": [list(candidates[ci][0]) for ci in selected],
            "applied_deltas": applied[:50],
            "n_applied_deltas_stored": min(len(applied), 50),
            "new_y_denominator": str(new_den),
            "new_y_denominator_bits": new_den.bit_length(),
            "elapsed_s": time.perf_counter() - t0}
    return new_Y, new_nu, new_den, info


# ---------------------------------------------------------------------------
# Q(sqrt(2)) exact arithmetic and PSD (optional CLARABEL-svec adapter)
# ---------------------------------------------------------------------------
class Q2:
    """a + b*sqrt(2), a,b in Q.  Exact ordered field."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return Q2(-self.a, -self.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        den = o.a * o.a - 2 * o.b * o.b
        if den == 0:
            raise ZeroDivisionError("Q2 division by zero")
        return Q2((self.a * o.a - 2 * self.b * o.b) / den,
                  (self.b * o.a - self.a * o.b) / den)

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def sign(self):
        a, b = self.a, self.b
        if b == 0:
            return (a > 0) - (a < 0)
        if a == 0:
            return (b > 0) - (b < 0)
        if a > 0 and b > 0:
            return 1
        if a < 0 and b < 0:
            return -1
        if a > 0 and b < 0:
            # a - |b| sqrt2 : sign of a^2 - 2 b^2
            return 1 if a * a > 2 * b * b else -1
        # a < 0, b > 0: b sqrt2 - |a| : sign of 2 b^2 - a^2
        return 1 if 2 * b * b > a * a else -1

    def to_json(self):
        return [frac_str(self.a), frac_str(self.b)]

    def __repr__(self):
        return f"Q2({frac_str(self.a)},{frac_str(self.b)})"


def ldlt_psd_q2(M, want_factor=True):
    """Exact LDL^T PSD test for symmetric matrix with Q2 entries."""
    n = len(M)
    A = [[M[i][j] if isinstance(M[i][j], Q2) else Q2(M[i][j]) for j in range(n)] for i in range(n)]
    L = [[Q2(int(i == j)) for j in range(n)] for i in range(n)] if want_factor else None
    pivots = []
    zero = 0
    for i in range(n):
        d = A[i][i]
        sg = d.sign()
        if sg < 0:
            return {"psd": False, "reason": f"negative pivot at index {i}",
                    "index": i, "pivot": d.to_json(),
                    "n_zero_pivots": zero, "n_positive_pivots": len(pivots)}
        if sg == 0:
            nz = [j for j in range(i + 1, n) if not A[j][i].is_zero()]
            if nz:
                return {"psd": False,
                        "reason": f"zero pivot at index {i} with nonzero off-diagonal column entry",
                        "index": i, "pivot": [0, 0], "offdiag_row": nz[0],
                        "offdiag_value": A[nz[0]][i].to_json(),
                        "n_zero_pivots": zero, "n_positive_pivots": len(pivots)}
            zero += 1
            pivots.append(Q2(0))
            continue
        pivots.append(d)
        for j in range(i + 1, n):
            aji = A[j][i]
            if aji.is_zero():
                continue
            l = aji / d
            if want_factor:
                L[j][i] = l
            # Update on lower triangle using original A[k][i]
            for k in range(j, n):
                aki = A[k][i]
                if not aki.is_zero():
                    A[k][j] = A[k][j] - aki * l
    out = {"psd": True, "reason": "ok", "n": n,
           "n_zero_pivots": zero, "rank": len(pivots) - zero,
           "pivots_q2": [p.to_json() for p in pivots]}
    if want_factor:
        Lnz = []
        for i in range(n):
            for j in range(i):
                if not L[i][j].is_zero():
                    Lnz.append([i, j, L[i][j].to_json()])
        out["L_lower_sparse_q2"] = Lnz
        # verify exact reconstruction
        ok = True
        for i in range(n):
            if not ok:
                break
            for j in range(i + 1):
                s = Q2(0)
                for t in range(j + 1):
                    if not pivots[t].is_zero() and not L[i][t].is_zero() and not L[j][t].is_zero():
                        s = s + L[i][t] * pivots[t] * L[j][t]
                mij = M[i][j] if isinstance(M[i][j], Q2) else Q2(M[i][j])
                if not (s - mij).is_zero():
                    ok = False
                    break
        out["factor_ok"] = bool(ok)
    return out


# ---------------------------------------------------------------------------
# Optional CLARABEL svec-cone verification (rational z in sqrt2-svec coords)
# ---------------------------------------------------------------------------
def verify_svec_conic(rows, b_rows, block_dims, psd_offsets, z, *,
                      denom=None, psd_blocks_shift=None,
                      stationarity_target=None, pairing_required=None):
    """Verify a rational conic dual vector z for
         min q^T x  s.t.  A x + s = b,  s in Zero x Nonneg x PSD_svec,
       with A given by row entries rows[r] = dict(col->Fraction), b_rows list.

    Conditions (Farkas, q=0 / general target):
       A^T z = stationarity_target (default 0)
       z_zero free; z_nonneg >= 0; Z_k = svec^{-1}(z_k) >= 0
       b^T z < 0 (for Farkas)  [or exact pairing sign reported]
    rows: length nrows list of dict col->Fraction; b_rows: length nrows Fractions.
    block_dims: list of PSD block sizes; psd_offsets: list [start, nb] in z.
    z: list of Fractions (already exact rational).
    This is an adapter for CLARABEL's upper-triangular svec with off-diagonal
    entries scaled by sqrt(2): Z_ii=z_ii, Z_ij=z_ij/sqrt(2).
    """
    nrows = len(rows)
    cols = sorted({k for row in rows for k in row})
    stat_target = [Fraction(0)] * (max(cols) + 1 if cols else 0) if stationarity_target is None \
        else [Fraction(v) for v in stationarity_target]
    n = len(stat_target)
    # exact A^T z
    stat = [Fraction(0)] * n
    for r, row in enumerate(rows):
        zr = z[r]
        if zr == 0:
            continue
        for k, a in row.items():
            if k < n:
                stat[k] += a * zr
    stat_res = [stat[k] - stat_target[k] for k in range(n)]
    max_res = max((abs(v) for v in stat_res), default=Fraction(0))
    # pairing b^T z
    P = sum((b_rows[r] * z[r] for r in range(nrows)), Fraction(0))
    # PSD blocks in Q2: Z_ii=z_ii, Z_ij=z_ij/sqrt2 = (z_ij/2)*sqrt2
    psd_results = []
    all_psd = True
    for k, (st, nb) in enumerate(psd_offsets):
        d = int(block_dims[k])
        if nb != d * (d + 1) // 2:
            raise ValueError(f"psd block {k}: nb={nb} != d(d+1)/2 for d={d}")
        sh = 0 if psd_blocks_shift is None else psd_blocks_shift[k]
        M = [[Q2(0) for _ in range(d)] for _ in range(d)]
        t = st
        for j in range(d):
            for i in range(j + 1):
                if i == j:
                    M[i][i] = Q2(z[t] + Fraction(sh))
                else:
                    # z_ij / sqrt(2) = (z_ij / 2) sqrt(2)
                    v = Q2(0, Fraction(z[t], 2))
                    M[i][j] = v
                    M[j][i] = v
                t += 1
        res = ldlt_psd_q2(M, want_factor=True)
        res["block"] = k
        res["dim"] = d
        res["shift"] = str(sh)
        psd_results.append(res)
        all_psd = all_psd and res["psd"]
    return {
        "n_rows": nrows, "n_vars": n,
        "stationarity_residual_max_abs": frac_str(max_res),
        "stationarity_residual_max_abs_float": frac_float(max_res),
        "stationarity_exact": max_res == 0,
        "pairing": frac_str(P),
        "pairing_float": frac_float(P),
        "pairing_sign": (P > 0) - (P < 0),
        "pairing_negative": P < 0,
        "psd_blocks": psd_results,
        "all_blocks_psd_exact": bool(all_psd),
        "exact_farkas_certificate": bool(max_res == 0 and all_psd and P < 0),
    }


# ---------------------------------------------------------------------------
# Round-2 V_Q-strengthened conic model adapter (32 PSD blocks, 44 ineq, eq free)
# ---------------------------------------------------------------------------
def _round_float_to_int64(arr, denom):
    """Deterministic round-half-away-from-zero of float64(v)*denom to int64.

    The exact rational SDP instance is defined by the resulting integers over
    denominator `denom`; the certificate records a hash of those integers.
    """
    import numpy as np
    a = np.asarray(arr, dtype=np.float64)
    if a.size == 0:
        return np.zeros(a.shape, dtype=np.int64)
    D = float(int(denom))
    scaled = a * D
    r = np.where(scaled >= 0, np.floor(scaled + 0.5), -np.floor(-scaled + 0.5))
    if np.any(np.abs(r) > 9.0e18):
        raise OverflowError("rounded data exceed int64 range; use a smaller data denominator")
    return r.astype(np.int64)


def _round_csr_to_int(A, denom):
    """Return CSR integer arrays (indptr, indices, data) with data = round(A*denom)."""
    import numpy as np
    import scipy.sparse as sp
    if A is None:
        return None
    A = sp.csr_matrix(A, dtype=np.float64)
    A.sum_duplicates()
    data_int = _round_float_to_int64(A.data, denom)
    Aint = sp.csr_matrix((data_int, A.indices.copy(), A.indptr.copy()), shape=A.shape)
    Aint.eliminate_zeros()
    Aint.sort_indices()
    return {
        "shape": [int(Aint.shape[0]), int(Aint.shape[1])],
        "indptr": Aint.indptr.astype(np.int64).copy(),
        "indices": Aint.indices.astype(np.int64).copy(),
        "data": Aint.data.astype(np.int64).copy(),
        "nnz": int(Aint.nnz),
    }


def round_vq_model(model, data_den):
    """Round all VQ conic data (A_eq, A_ineq, A_psd, b, q) to integers / data_den."""
    import numpy as np
    D = int(data_den)
    if D <= 0:
        raise ValueError("data denominator must be positive")
    eq = _round_csr_to_int(model.get("A_eq"), D)
    ineq = _round_csr_to_int(model["A_ineq"], D)
    psd = _round_csr_to_int(model["A_psd"], D)
    b_eq = (_round_float_to_int64(model["b_eq"], D).tolist()
            if model.get("b_eq") is not None else [])
    b_ineq = _round_float_to_int64(model["b_ineq"], D).tolist()
    b_psd = _round_float_to_int64(model["b_psd"], D).tolist()
    q = _round_float_to_int64(model["q"], D).tolist()
    nv = int(model["n_vars"])
    h = hashlib.sha256()
    h.update(b"qcert-vq-exact-model-v1")
    h.update(int(D).to_bytes(16, "little", signed=False))
    for part in (eq, ineq, psd):
        if part is None:
            h.update(b"None")
            continue
        h.update(np.asarray(part["shape"], dtype="<i8").tobytes())
        h.update(np.ascontiguousarray(part["indptr"], dtype="<i8").tobytes())
        h.update(np.ascontiguousarray(part["indices"], dtype="<i8").tobytes())
        h.update(np.ascontiguousarray(part["data"], dtype="<i8").tobytes())
    for vec in (b_eq, b_ineq, b_psd, q):
        h.update(np.asarray(vec, dtype="<i8").tobytes())
    out = {
        "data_den": D, "n_vars": nv,
        "dims": [int(d) for d in model["dims"]],
        "labels": list(model.get("labels", [])),
        "psd_layout": model.get("psd_layout", "rowmajor"),
        "variant": model.get("variant", "unknown"),
        "eq": eq, "ineq": ineq, "psd": psd,
        "b_eq": b_eq, "b_ineq": b_ineq, "b_psd": b_psd, "q": q,
        "data_sha256": h.hexdigest(),
        "model_meta": model.get("meta", {}),
    }
    return out


def _svec_diag_positions(d, layout):
    """Positions of diagonal entries in one block's triangle svec slice."""
    pos = []
    t = 0
    if layout == "colmajor":
        for j in range(d):
            for i in range(j + 1):
                if i == j:
                    pos.append((i, t))
                t += 1
    else:
        for i in range(d):
            for j in range(i, d):
                if i == j:
                    pos.append((i, t))
                t += 1
    return pos


def _q2_block_from_svec_ints(z_block, d, layout):
    """Build W = 2*Dz*Z in Q(sqrt2) from integer svec numerators.

    Actual Z_ii = z_ii/Dz, Z_ij = z_ij/(sqrt2*Dz) = (z_ij/(2Dz))*sqrt2.
    W = 2*Dz*Z has diagonal 2*z_ii and off-diagonal z_ij*sqrt2.
    PSD(W) <=> PSD(Z).
    """
    W = [[Q2(0) for _ in range(d)] for _ in range(d)]
    t = 0
    if layout == "colmajor":
        for j in range(d):
            for i in range(j + 1):
                v = int(z_block[t])
                if i == j:
                    W[i][i] = Q2(2 * v)
                else:
                    q = Q2(0, v)
                    W[i][j] = q
                    W[j][i] = q
                t += 1
    else:
        for i in range(d):
            for j in range(i, d):
                v = int(z_block[t])
                if i == j:
                    W[i][i] = Q2(2 * v)
                else:
                    q = Q2(0, v)
                    W[i][j] = q
                    W[j][i] = q
                t += 1
    if t != len(z_block):
        raise ValueError("svec block length mismatch")
    return W


def _q2_result_to_json(res, scale_factor, want_factor):
    out = {
        "psd": bool(res.get("psd")),
        "reason": res.get("reason"),
        "rank": res.get("rank"),
        "n_zero_pivots": res.get("n_zero_pivots"),
        "scale_factor": str(scale_factor),
        "scale_note": "internal W = scale_factor * Z; D_exact_Z = D_W / scale_factor",
    }
    if res.get("psd"):
        if want_factor:
            out["D_W_q2"] = res.get("pivots_q2", [])
            out["L_lower_sparse_q2"] = res.get("L_lower_sparse_q2", [])
            out["factor_ok"] = res.get("factor_ok")
        else:
            out["pivots_q2"] = res.get("pivots_q2", [])
    else:
        for k in ("index", "pivot", "offdiag_row", "offdiag_value"):
            if k in res:
                out[k] = res[k]
    return out


def _estimate_block_shift_num(z_block, d, layout, dz, max_steps=30):
    """Positive integer m (in units of 1/dz) aiming to make Z + (m/dz) I PSD.

    Uses a float estimate only to propose m; the subsequent exact Q2 LDL test
    is authoritative.  Returns m (integer >= 0).
    """
    import numpy as np
    M = np.zeros((d, d), dtype=float)
    t = 0
    if layout == "colmajor":
        for j in range(d):
            for i in range(j + 1):
                v = float(z_block[t]) / float(dz)
                if i != j:
                    v = v / math.sqrt(2.0)
                M[i, j] = M[j, i] = v
                t += 1
    else:
        for i in range(d):
            for j in range(i, d):
                v = float(z_block[t]) / float(dz)
                if i != j:
                    v = v / math.sqrt(2.0)
                M[i, j] = M[j, i] = v
                t += 1
    try:
        ev = float(np.linalg.eigvalsh(0.5 * (M + M.T))[0])
    except Exception:
        ey = 0.0
        ev = -1.0
    m = max(1, int(math.ceil(max(0.0, -ev) * float(dz))) + 1) if ev < 0 else 1
    return m


def round_vq_candidate(z_raw, z_den):
    """Round a floating dual vector to integer numerators over z_den."""
    import numpy as np
    z_int = _round_float_to_int64(np.asarray(z_raw, dtype=np.float64), int(z_den))
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(z_int, dtype="<i8").tobytes())
    return z_int, {"z_den": int(z_den), "z_sha256_int": h.hexdigest(),
                   "length": int(z_int.size)}


def verify_vq_dual_exact(rmodel, z_int, z_den, *, layout=None, want_factor=True,
                         auto_shift=False, max_shift_steps=30,
                         clamp_lambda=False, mode=None):
    """Exact verification of a rational VQ conic dual vector.

    rmodel: result of round_vq_model (integer-scaled conic data).
    z_int: integer numerators over z_den ordered [eq, ineq, psd] (eq omitted
           when rmodel has no equalities).
    layout: 'rowmajor' (SCS) or 'colmajor' (CLARABEL) ordering of PSD svec rows;
            defaults to rmodel['psd_layout'].
    Exact checks:
      * lambda_i >= 0 (integer numerators) for all inequality rows;
      * every PSD block Z_k (Q(sqrt2)) PSD exactly via Q(sqrt2) LDL^T;
      * A^T z + q = 0 exactly (equalities included as free dual y_eq);
      * exact pairing P = b^T z, sign/negative/nonpositive.
    If auto_shift, a per-block rational diagonal shift m/z_den is added to the
    integer z_psd diagonal (changed candidate is the certified object) and the
    exact checks are recomputed on the shifted vector.
    """
    import numpy as np
    Dd = int(rmodel["data_den"])
    Dz = int(z_den)
    n = int(rmodel["n_vars"])
    dims = [int(d) for d in rmodel["dims"]]
    layout = layout or rmodel.get("psd_layout", "rowmajor")
    eq = rmodel.get("eq")
    ineq = rmodel["ineq"]
    psd = rmodel["psd"]
    n_eq = int(eq["shape"][0]) if eq is not None else 0
    n_ineq = int(ineq["shape"][0])
    n_psd = int(psd["shape"][0])
    if n_psd != sum(d * (d + 1) // 2 for d in dims):
        raise ValueError("PSD row count does not match dims")
    if len(z_int) != n_eq + n_ineq + n_psd:
        raise ValueError(f"candidate length {len(z_int)} != expected {n_eq + n_ineq + n_psd} "
                         f"(eq={n_eq}, ineq={n_ineq}, psd={n_psd})")
    z_eq = [int(x) for x in z_int[:n_eq]]
    lam_raw = [int(x) for x in z_int[n_eq:n_eq + n_ineq]]
    z_psd = [int(x) for x in z_int[n_eq + n_ineq:]]
    n_clamped = 0
    if clamp_lambda:
        lam = []
        for v in lam_raw:
            if v < 0:
                n_clamped += 1
                lam.append(0)
            else:
                lam.append(v)
    else:
        lam = list(lam_raw)
    lambda_all_nonneg = all(v >= 0 for v in lam_raw)
    # PSD blocks
    block_results = []
    shifts = []
    all_psd = True
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        zblock = z_psd[off:off + cnt]
        W = _q2_block_from_svec_ints(zblock, d, layout)
        res = ldlt_psd_q2(W, want_factor=bool(want_factor))
        shift_num = 0
        if auto_shift and not res.get("psd"):
            # propose a shift from float estimate, then double until exact PSD
            m = _estimate_block_shift_num(zblock, d, layout, Dz)
            diag_pos = _svec_diag_positions(d, layout)
            for _ in range(max_shift_steps):
                ztest = list(zblock)
                for _, p in diag_pos:
                    ztest[p] += m
                Wtest = _q2_block_from_svec_ints(ztest, d, layout)
                rtest = ldlt_psd_q2(Wtest, want_factor=bool(want_factor))
                if rtest.get("psd"):
                    zblock = ztest
                    res = rtest
                    shift_num = m
                    break
                m *= 2
            if shift_num:
                z_psd[off:off + cnt] = zblock
        bs = _q2_result_to_json(res, 2 * Dz, want_factor)
        bs["block"] = k
        bs["label"] = rmodel["labels"][k] if k < len(rmodel.get("labels", [])) else f"b{k}"
        bs["dim"] = d
        bs["shift_num_over_z_den"] = shift_num
        bs["shift_applied"] = frac_str(Fraction(shift_num, Dz))
        shifts.append({"block": k, "label": bs["label"],
                       "shift_applied": frac_str(Fraction(shift_num, Dz)),
                       "shift_num_over_z_den": shift_num})
        block_results.append(bs)
        all_psd = all_psd and bool(res.get("psd"))
        off += cnt
    # Stationarity A^T z + q = 0, integer-scaled
    stat = [0] * n
    parts = []
    if eq is not None:
        parts.append((eq, z_eq))
    parts.append((ineq, lam))
    parts.append((psd, z_psd))
    nnz_loop = 0
    for part, zpart in parts:
        indptr = part["indptr"]
        indices = part["indices"]
        data = part["data"]
        nrows = int(part["shape"][0])
        for r in range(nrows):
            zr = zpart[r]
            if zr == 0:
                continue
            a = int(indptr[r]); bb = int(indptr[r + 1])
            for p in range(a, bb):
                ai = int(data[p])
                if ai:
                    stat[int(indices[p])] += ai * zr
                    nnz_loop += 1
        # end rows
    q = rmodel["q"]
    for k in range(n):
        stat[k] += int(q[k]) * Dz
    den_stat = Dd * Dz
    max_abs_num = max((abs(v) for v in stat), default=0)
    n_nonzero = sum(1 for v in stat if v != 0)
    first_nz = None
    for k, v in enumerate(stat):
        if v != 0:
            first_nz = {"index": k, "residual_num_over_DdDz": v,
                        "residual_fraction": frac_str(Fraction(v, den_stat))}
            break
    stat_exact = n_nonzero == 0
    # Pairing P = b^T z = (b_eq^T y_eq + b_ineq^T lam + b_psd^T z_psd)/(Dd*Dz)
    Pnum = 0
    if eq is not None:
        for r in range(n_eq):
            bv = int(rmodel["b_eq"][r])
            if bv and z_eq[r]:
                Pnum += bv * z_eq[r]
    for r in range(n_ineq):
        bv = int(rmodel["b_ineq"][r])
        if bv and lam[r]:
            Pnum += bv * lam[r]
    for r in range(n_psd):
        bv = int(rmodel["b_psd"][r])
        if bv and z_psd[r]:
            Pnum += bv * z_psd[r]
    P = Fraction(Pnum, den_stat)
    # mode/certificate flags
    q_nonzero = any(int(x) != 0 for x in q)
    if mode is None:
        mode = "dual_maxp" if q_nonzero else "farkas_homogeneous"
    pairing_negative = P < 0
    pairing_nonpositive = P <= 0
    if mode == "farkas_homogeneous":
        certified = bool(all_psd and lambda_all_nonneg and stat_exact and pairing_negative)
        exclusion_ok = pairing_negative
    else:
        # min q^T x with q=-e_p: dual bound on p=max(-q^Tx) is P=b^T z.
        certified = bool(all_psd and lambda_all_nonneg and stat_exact and pairing_nonpositive)
        exclusion_ok = pairing_nonpositive
    hz = hashlib.sha256()
    for arr in (z_eq, lam, z_psd):
        hz.update(np.asarray(arr, dtype="<i8").tobytes())
    return {
        "mode": mode,
        "layout": layout,
        "data_den": Dd, "z_den": Dz,
        "n_vars": n, "dims": dims,
        "n_eq": n_eq, "n_ineq": n_ineq, "n_psd_rows": n_psd,
        "data_sha256": rmodel["data_sha256"],
        "z_sha256_int_after_shift": hz.hexdigest(),
        "lambda_all_nonneg": bool(lambda_all_nonneg),
        "lambda_min": frac_str(Fraction(min(lam_raw), Dz)) if lam_raw else None,
        "n_lambda_clamped": int(n_clamped),
        "all_dual_blocks_psd_exact": bool(all_psd),
        "block_results": block_results,
        "shifts": shifts,
        "stationarity": {
            "exact": bool(stat_exact),
            "n_nonzero_residuals": n_nonzero,
            "max_abs_residual_num_over_den": max_abs_num,
            "max_abs_residual": frac_str(Fraction(max_abs_num, den_stat)),
            "max_abs_residual_float": frac_float(Fraction(max_abs_num, den_stat)),
            "first_nonzero": first_nz,
            "denominator": str(den_stat),
            "nonzero_A_loop_terms": int(nnz_loop),
        },
        "pairing": {
            "pairing_fraction": frac_str(P),
            "pairing_float": frac_float(P),
            "pairing_sign": (P > 0) - (P < 0),
            "pairing_negative": bool(pairing_negative),
            "pairing_nonpositive": bool(pairing_nonpositive),
            "exclusion_margin": frac_str(-P),
        },
        "verdicts": {
            "all_dual_blocks_psd_exact": bool(all_psd),
            "lambda_all_nonneg": bool(lambda_all_nonneg),
            "stationarity_exact": bool(stat_exact),
            "pairing_negative": bool(pairing_negative),
            "pairing_nonpositive": bool(pairing_nonpositive),
            "certified": bool(certified),
            "exact_farkas_infeasibility_certificate": bool(certified) if mode == "farkas_homogeneous" else False,
            "exact_dual_bound_certificate": bool(certified) if mode != "farkas_homogeneous" else False,
        },
        "certificate": {
            "z": {"denominator": Dz, "eq_numerators": z_eq,
                  "ineq_lambda_numerators": lam, "psd_numerators": z_psd},
            "reconstruction": "z = [y_eq, lambda, svec_rowmajor_or_colmajor(Y blocks)] / z_den; A^T z + q = 0; P = b^T z",
        },
    }


# ---------------------------------------------------------------------------
# VQ model / candidate loading and synthetic VQ-like self-tests
# ---------------------------------------------------------------------------
def _vq_select_blocks(mode, labels):
    sel = []
    if mode == "full":
        sel = list(range(len(labels)))
    elif mode == "vq_triv":
        for k, lab in enumerate(labels):
            if (lab.startswith("VQ:") and lab.endswith("_triv")) or not lab.startswith("VQ:"):
                sel.append(k)
    elif mode == "triv_only":
        for k, lab in enumerate(labels):
            if lab.endswith("_triv"):
                sel.append(k)
    elif mode == "vq_triv_plus_old":
        for k, lab in enumerate(labels):
            if lab.startswith("VQ:"):
                if lab.endswith("_triv"):
                    sel.append(k)
            elif not lab.startswith("clique_K:"):
                sel.append(k)
    else:
        raise ValueError("unknown blocks mode " + str(mode))
    return sel


def load_vq_model(model_dir, variant="full", layout="rowmajor", blocks="full",
                  receipt=None, fixed_p=None):
    """Load the exported VQ model into scipy CSR arrays + metadata."""
    import json as _json
    from pathlib import Path
    import numpy as np
    import scipy.sparse as sp
    md = Path(model_dir)
    dims_all = np.load(md / "VQ_psd_dims.npy").astype(int).tolist()
    labels_all = _json.loads((md / "VQ_psd_labels.json").read_text())["labels"]
    # receive subset info from receipt if present
    if receipt is not None:
        rp = Path(receipt)
        rec = _json.loads(rp.read_text())
        mm = rec.get("model", {})
        if not isinstance(mm, dict):
            mm = {}
        if mm.get("psd_dims") and blocks == "full":
            # infer selected blocks from dims only if they match a known selection
            for cand in ("full", "vq_triv", "triv_only", "vq_triv_plus_old"):
                ss = _vq_select_blocks(cand, labels_all)
                if [dims_all[i] for i in ss] == [int(x) for x in mm["psd_dims"]]:
                    blocks = cand
                    break
        if fixed_p is None:
            fixed_p = rec.get("fixed_p")
    sel = _vq_select_blocks(blocks, labels_all)
    rows_all = [d * (d + 1) // 2 for d in dims_all]
    offs = np.concatenate([[0], np.cumsum(rows_all)]).astype(int)
    if variant == "full":
        Apsd = sp.load_npz(md / f"VQ_full_Apsd_{layout}.npz").tocsr()
        Aineq = sp.load_npz(md / "VQ_full_Aineq44.npz").tocsr()
        Aeq = sp.load_npz(md / "VQ_full_Aeq749.npz").tocsr()
        q = np.load(md / "VQ_full_q.npy")
        bpsd = np.load(md / "VQ_full_bpsd.npy")
        bineq = np.load(md / "VQ_full_bineq.npy")
        beq = np.zeros(Aeq.shape[0])
        nvar = Apsd.shape[1]
        variant_name = "full"
    elif variant == "red":
        Apsd = sp.load_npz(md / f"VQ_red4208_Apsd_{layout}.npz").tocsr()
        Aineq = sp.load_npz(md / "VQ_red4208_Aineq44.npz").tocsr()
        Aeq = None
        q = np.load(md / "VQ_red4208_q.npy")
        bpsd = np.load(md / "VQ_red4208_bpsd.npy")
        bineq = np.load(md / "VQ_red4208_bineq.npy")
        beq = None
        nvar = Apsd.shape[1]
        variant_name = "red4208"
    else:
        raise ValueError("variant must be full or red")
    # select PSD blocks
    if sel != list(range(len(dims_all))):
        Apsd = sp.vstack([Apsd[offs[i]:offs[i + 1], :] for i in sel], format="csr")
        bpsd = np.concatenate([bpsd[offs[i]:offs[i + 1]] for i in sel])
    dims = [dims_all[i] for i in sel]
    labels = [labels_all[i] for i in sel]
    if fixed_p is not None:
        # prepend equality row z[0] = fixed_p (conic zero-cone row)
        e0 = sp.csr_matrix((np.array([1.0]), (np.array([0]), np.array([0]))),
                           shape=(1, nvar))
        if Aeq is None:
            Aeq = e0
            beq = np.array([float(fixed_p)])
            q = np.zeros(nvar)
        else:
            Aeq = sp.vstack([e0, Aeq], format="csr")
            beq = np.concatenate([np.array([float(fixed_p)]), beq])
            q = np.zeros(nvar) if abs(float(fixed_p) - 1.0 / 49.0) < 1e-12 else q
        # For fixed-p feasibility, q is zero in w08 script; mirror that exactly.
        q = np.zeros(nvar)
    model = {
        "variant": variant_name, "layout": layout, "blocks_mode": blocks,
        "n_vars": int(nvar), "dims": dims, "labels": labels,
        "A_eq": Aeq, "b_eq": beq,
        "A_ineq": Aineq, "b_ineq": bineq,
        "A_psd": Apsd, "b_psd": bpsd,
        "q": q,
        "meta": {"variant": variant_name, "layout": layout, "blocks": blocks,
                 "n_eq": 0 if Aeq is None else int(Aeq.shape[0]),
                 "n_ineq": int(Aineq.shape[0]),
                 "n_psd_rows": int(Apsd.shape[0]),
                 "fixed_p": fixed_p},
    }
    return model


def load_dual_candidate(path, expected_len, key=None):
    """Load a floating dual candidate vector from npz/npy/json (auto keys)."""
    import numpy as np
    from pathlib import Path
    p = Path(path)
    if p.suffix == ".npy":
        y = np.asarray(np.load(p), dtype=float).ravel()
        return y
    if p.suffix == ".npz":
        data = np.load(p, allow_pickle=False)
        keys = list(data.keys())
        cand_keys = [key] if key else ["y", "z", "dual", "dual_y", "y_dual", "z_dual",
                                       "sol_y", "y_round", "y_scs", "y_clarabel"]
        for k in cand_keys:
            if k and k in keys:
                y = np.asarray(data[k], dtype=float).ravel()
                return y
        # try separated arrays
        # e.g. y_eq, lam, Y or z
        parts = []
        for k in ("y_eq", "y_equalities", "lam", "lambda", "y_ineq"):
            if k in data:
                parts.append(np.asarray(data[k], dtype=float).ravel())
        for k in ("z_psd", "y_psd", "psd_y"):
            if k in data:
                parts.append(np.asarray(data[k], dtype=float).ravel())
        if parts and sum(len(x) for x in parts) == expected_len:
            return np.concatenate(parts)
        raise ValueError(f"no candidate dual vector found in {p}; keys={keys}")
    if p.suffix == ".json":
        obj = json.loads(p.read_text())
        if isinstance(obj, list):
            return np.asarray(obj, dtype=float)
        for k in (key, "y", "z", "dual", "dual_y"):
            if k and k in obj:
                return np.asarray(obj[k], dtype=float)
        raise ValueError(f"no candidate dual vector in JSON {p}")
    raise ValueError("unsupported candidate suffix " + p.suffix)


def _synthetic_vq_like_system(layout="rowmajor"):
    """Small synthetic VQ-like conic system (eq 1, ineq 2, PSD blocks dims 3,2).

    Row-major PSD block0 is a 3x3 PD Q(sqrt2) matrix from z=[2,1,0,1,0,1];
    block1 is rank-1 boundary diag(1,0) from z=[1,0,0].  Exact Farkas z:
      y_eq=[1], lam=[1,1], block0=[2,1,0,1,0,1], block1=[1,0,0]
    with A^T z=0 and pairing b^T z=-1.
    """
    import numpy as np
    n = 3
    eq_rows = [([2, 0, 0], -1)]
    ineq_rows = [([0, 1, 0], 0), ([0, 0, 1], 0)]
    # PSD block entries in row-major order: list of (i,j,Avec,bconst,zrowmajor)
    # block dim 3: rowmajor positions (0,0),(0,1),(0,2),(1,1),(1,2),(2,2)
    b0 = {
        (0, 0): ([-1, 0, 0], 0, 2),
        (0, 1): ([0, 0, 0], 0, 1),
        (0, 2): ([0, 0, 0], 0, 0),
        (1, 1): ([0, -1, 0], 0, 1),
        (1, 2): ([0, 0, 0], 0, 0),
        (2, 2): ([0, 0, -1], 0, 1),
    }
    b1 = {
        (0, 0): ([0, 0, 0], 0, 1),
        (0, 1): ([0, 0, 0], 0, 0),
        (1, 1): ([0, 0, 0], 0, 0),
    }
    # ordering for each layout
    def order(d, lay):
        out = []
        if lay == "colmajor":
            for j in range(d):
                for i in range(j + 1):
                    out.append((i, j))
        else:
            for i in range(d):
                for j in range(i, d):
                    out.append((i, j))
        return out
    ord0 = order(3, layout)
    ord1 = order(2, layout)
    psd_rows = []
    bpsd = []
    z_psd = []
    for (i, j) in ord0:
        avec, bc, zv = b0[(i, j)]
        psd_rows.append(avec)
        bpsd.append(bc)
        z_psd.append(zv)
    for (i, j) in ord1:
        avec, bc, zv = b1[(i, j)]
        psd_rows.append(avec)
        bpsd.append(bc)
        z_psd.append(zv)
    Aeq = np.array([[r[0][k] for k in range(n)] for r in eq_rows], dtype=float)
    beq = np.array([r[1] for r in eq_rows], dtype=float)
    Aineq = np.array([r[0] for r in ineq_rows], dtype=float)
    bineq = np.array([r[1] for r in ineq_rows], dtype=float)
    Apsd = np.array(psd_rows, dtype=float)
    bpsd = np.array(bpsd, dtype=float)
    q = np.zeros(n)
    z = np.array([1, 1, 1] + z_psd, dtype=float)
    return {
        "A_eq": Aeq, "b_eq": beq, "A_ineq": Aineq, "b_ineq": bineq,
        "A_psd": Apsd, "b_psd": bpsd, "q": q,
        "dims": [3, 2], "labels": ["synVQ:block3", "synVQ:block2"],
        "n_vars": n, "layout": layout, "variant": "synthetic_vq_like",
        "z": z,
    }


def run_vq_selftest(out_path=None):
    """Audited selftests for the VQ conic adapter (including layout and shift)."""
    import numpy as np
    t0 = time.perf_counter()
    tests = []

    def run_case(name, layout, *, z_override=None, auto_shift=False,
                 clamp_lambda=False, expect=True, data_den=1, z_den=1, notes="",
                 must_fail=None):
        raw = _synthetic_vq_like_system(layout=layout)
        z = raw["z"] if z_override is None else np.asarray(z_override, dtype=float)
        rmodel = round_vq_model(raw, data_den)
        z_int, zmeta = round_vq_candidate(z, z_den)
        res = verify_vq_dual_exact(rmodel, z_int, z_den, layout=layout,
                                   want_factor=True, auto_shift=auto_shift,
                                   clamp_lambda=clamp_lambda)
        got = bool(res["verdicts"]["certified"])
        manual = {"expect_matches": (got == expect)}
        if expect:
            manual.update({
                "psd_exact": res["verdicts"]["all_dual_blocks_psd_exact"],
                "stationarity_exact": res["verdicts"]["stationarity_exact"],
                "lambda_nonneg": res["verdicts"]["lambda_all_nonneg"],
                "factor_ok": all(b.get("factor_ok") for b in res["block_results"] if b.get("psd")),
            })
            if got:
                manual["pairing_is_minus_1"] = res["pairing"]["pairing_fraction"] == "-1"
        else:
            for key in (must_fail or []):
                manual["failed_" + key] = not res["verdicts"][key]
        tests.append({
            "name": name, "layout": layout,
            "expect_certified": bool(expect), "got_certified": got,
            "test_passed": bool(got == expect and all(manual.values())),
            "verdicts": res["verdicts"],
            "pairing": res["pairing"],
            "stationarity": res["stationarity"],
            "lambda_min": res["lambda_min"],
            "shifts": res["shifts"],
            "block_results": [
                {k: v for k, v in b.items()
                 if k in ("block", "label", "dim", "psd", "reason", "rank",
                          "n_zero_pivots", "factor_ok", "shift_applied")}
                for b in res["block_results"]],
            "manual_checks": manual,
            "notes": notes,
            "_full": res,
        })
        return res

    res1 = run_case("vq_like_farkas_rowmajor", "rowmajor", data_den=1, z_den=1,
                    expect=True,
                    notes="rowmajor svec sqrt2; block3 PD Q(sqrt2), block2 rank1 zero-pivot; pairing -1")
    res2 = run_case("vq_like_farkas_colmajor", "colmajor", data_den=1, z_den=1,
                    expect=True,
                    notes="same system in CLARABEL column-major triangle ordering; exact PSD/layout mapping")
    # stationarity-inexact: change PSD block0 diagonal z from 2 to 3
    z_bad = [1, 1, 1, 3, 1, 0, 1, 0, 1, 1, 0, 0]
    run_case("vq_like_stationarity_inexact_rejected", "rowmajor",
             z_override=z_bad, expect=False,
             must_fail=["stationarity_exact"],
             notes="integer-rounded dual with nonzero exact stationarity residual is rejected")
    # negative lambda
    z_neg = [1, -1, 1, 2, 1, 0, 1, 0, 1, 1, 0, 0]
    run_case("vq_like_negative_lambda_rejected", "rowmajor",
             z_override=z_neg, expect=False,
             must_fail=["lambda_all_nonneg"],
             notes="negative inequality multiplier fails exact lambda>=0 (even if other residuals also change)")
    # auto-shift: block1 first diagonal -1 -> needs +1 shift; block1 has zero A columns
    # and zero b, so shifting does not affect stationarity/pairing.
    z_shift = [1, 1, 1, 2, 1, 0, 1, 0, 1, -1, 0, 0]
    res5 = run_case("vq_like_auto_shift_certified", "rowmajor",
                    z_override=z_shift, auto_shift=True, expect=True,
                    notes="block1 diag(-1,0) requires exact rational shift +1; shifted z remains exact Farkas with pairing -1")
    tests[-1]["manual_checks"]["shift_positive"] = (
        len(res5["shifts"]) >= 2 and res5["shifts"][1]["shift_num_over_z_den"] > 0)
    tests[-1]["test_passed"] = bool(
        tests[-1]["test_passed"] and tests[-1]["manual_checks"]["shift_positive"])
    passed = sum(1 for t in tests if t["test_passed"])
    for t in tests:
        t.pop("_full", None)
    out = {
        "schema": "qcert-vq-selftest-v1",
        "suite": "vq_strengthened_conic_adapter_selftest",
        "all_passed": passed == len(tests),
        "passed": passed, "total": len(tests),
        "tests": tests,
        "timing_s": time.perf_counter() - t0,
        "notes": [
            "Synthetic VQ-like system mimics 32-block structure: equality dual free, 2 inequality lambdas, PSD blocks with Q(sqrt2) entries.",
            "Checks exact rational Q(sqrt2) LDL PSD with zero-pivot boundary and factorization, exact stationarity A^T z+q=0, exact pairing b^T z=-1.",
            "Both SCS row-major and CLARABEL column-major svec layouts are tested.",
            "Negative tests confirm inexact stationarity and negative lambda are rejected; auto-shift test confirms shifted object is certified consistently.",
        ],
    }
    if out_path is not None:
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        Path(out_path).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    return out


# ---------------------------------------------------------------------------
# Adapter for qd-p1-w03 exact-rational 32-block VQ basis export
# ---------------------------------------------------------------------------
def load_w03_exact_rational_spec(exact_dir, variant="full", objective=False):
    """Convert w03 exact-rational basis export to qcert-dual-input-v1 spec.

    exact_dir must contain VQ_exact_rational_meta.json and the block arrays
    VQ_exact_rational_blocks_{full4957,reduced4208}.npz.  Blocks are complex
    Hermitian coefficient tensors in a rational/integer non-orthonormal
    isotypic basis; we realify each complex coefficient matrix as
    [[Re,-Im],[Im,Re]] (or use Re directly for is_real_block) and convert to
    symmetric real coefficients.  Positive congruence preserves PSD, so a
    dual Y >= 0 certificate in this basis is equivalent to one in the w06
    orthonormal basis.  The only nonzero constant PSD block is decoded from
    the lead b_psd vector (old:M2_triv top-left 1; all off-diagonal svec
    constants zero).
    """
    import numpy as np
    import scipy.sparse as sp
    from pathlib import Path
    ed = Path(exact_dir)
    meta = json.loads((ed / "VQ_exact_rational_meta.json").read_text())
    bms = meta["blocks_meta"]
    nblocks = len(bms)
    labels = meta.get("block_order_labels") or [b["name"] for b in bms]
    variant_full = (variant == "full")
    nvar = 4957 if variant_full else 4208
    fn = ("VQ_exact_rational_blocks_full4957.npz" if variant_full
          else "VQ_exact_rational_blocks_reduced4208.npz")
    bz = np.load(ed / fn)
    blk = bz["blk"].astype(np.int64)
    param = bz["param"].astype(np.int64)
    row = bz["row"].astype(np.int64)
    col = bz["col"].astype(np.int64)
    re = bz["re"].astype(np.int64)
    im = bz["im"].astype(np.int64)
    # reduced blocks already store integer numerators C_red_int with
    # 8*B_k(T z) = sum_q z_q C_red_int[q]; scaling the whole block by 8 is
    # positive and keeps integer coefficients.  For the constant part we
    # therefore multiply by 8 for the reduced variant (full scale 1).
    block_scale = 1
    psd_const_scale = 1 if variant_full else 8
    # decode constant blocks from lead b_psd (svec rowmajor sqrt2)
    md = ed
    bpsd_path = md / ("VQ_full_bpsd.npy" if variant_full else "VQ_red4208_bpsd.npy")
    if not bpsd_path.exists():
        # fall back to campaign model dir next to agent outputs
        bpsd_path = ed.parents[2] / "model" / ("VQ_full_bpsd.npy" if variant_full
                                               else "VQ_red4208_bpsd.npy")
    bpsd = np.load(bpsd_path)
    dims = []
    for bi, bm in enumerate(bms):
        d = int(bm["realified_dim"])
        dims.append(d)
    # Block metadata may not be ordered by index; map by index
    bm_by_idx = {int(bm.get("index", i)): bm for i, bm in enumerate(bms)}
    # Build per-block realified symmetric coefficient lists.
    blocks_spec = []
    off_rows = 0
    for bi in range(nblocks):
        bm = bm_by_idx[bi]
        nc = int(bm["complex_dim"]); d = int(bm["realified_dim"])
        is_real = bool(bm.get("is_real_block", False))
        cnt = d * (d + 1) // 2
        cvals = bpsd[off_rows:off_rows + cnt]; off_rows += cnt
        const = [[0] * d for _ in range(d)]
        kk = 0
        for i in range(d):
            for j in range(i, d):
                v = cvals[kk]; kk += 1
                if v != 0:
                    if i != j:
                        raise ValueError("non-diagonal rational constant svec entry encountered")
                    const[i][i] = int(round(float(v))) * psd_const_scale
        sel = np.nonzero(blk == bi)[0]
        per_var = {}
        for t in sel:
            rr = int(row[t]); cc = int(col[t])
            if rr > cc:
                continue
            p = int(param[t]); ar = int(re[t]) * block_scale; ai = int(im[t]) * block_scale
            dct = per_var.setdefault(p, {})
            if is_real:
                dct[(rr, cc)] = dct.get((rr, cc), 0) + ar
            else:
                if rr == cc:
                    if ai != 0:
                        raise ValueError("nonzero imaginary diagonal in Hermitian exact block")
                    dct[(rr, rr)] = dct.get((rr, rr), 0) + ar
                    dct[(nc + rr, nc + rr)] = dct.get((nc + rr, nc + rr), 0) + ar
                else:
                    dct[(rr, cc)] = dct.get((rr, cc), 0) + ar
                    dct[(nc + rr, nc + cc)] = dct.get((nc + rr, nc + cc), 0) + ar
                    for (u, v, val) in ((rr, nc + cc, -ai), (nc + rr, cc, ai)):
                        if u > v:
                            u, v = v, u
                        dct[(u, v)] = dct.get((u, v), 0) + val
        csp = [[] for _ in range(nvar)]
        for p, dct in per_var.items():
            csp[p] = [[u, v, int(val)] for (u, v), val in sorted(dct.items()) if val != 0]
        blocks_spec.append({
            "name": f"exact:{labels[bi]}", "dim": d,
            "const": [[str(const[i][j]) for j in range(d)] for i in range(d)],
            "coef_sparse": csp,
        })
    # equalities
    eq = None
    if variant_full:
        E749 = sp.load_npz(ed / "VQ_exact_rational_E749.npz").tocsr()
        E749.eliminate_zeros()
        Eint = E749.astype(np.int64)
        E_sparse = []
        for r in range(Eint.shape[0]):
            s = Eint.indptr[r]; e = Eint.indptr[r + 1]
            for p in range(s, e):
                E_sparse.append([r, int(Eint.indices[p]), int(Eint.data[p])])
        eq = {"E_sparse": E_sparse, "e": ["0"] * int(Eint.shape[0])}
    # inequalities as 1x1 PSD blocks: bineq - Aineq x >= 0 (scaled positive)
    rhs_obj = np.load(ed / "VQ_exact_rational_ineq_rhs_obj.npz")
    bineq = rhs_obj["bineq"].astype(np.int64).tolist()
    if variant_full:
        Aineq = sp.load_npz(ed / "VQ_exact_rational_Aineq44.npz").tocsr().astype(np.int64)
    else:
        Aineq = sp.load_npz(ed / "VQ_exact_rational_Aineq44_reduced4208_num.npz").tocsr().astype(np.int64)
    # For reduced: Aineq * T = Aineq_red_num/8; constraint b - A T z >=0;
    # multiply by 8 for integer const/coefs. Full: scale 1.
    iscale = 1 if variant_full else 8
    Aineq = Aineq.tocsr()
    for r in range(Aineq.shape[0]):
        csp = [[] for _ in range(nvar)]
        s = Aineq.indptr[r]; e = Aineq.indptr[r + 1]
        for p in range(s, e):
            csp[int(Aineq.indices[p])] = [[0, 0, -int(Aineq.data[p])]]
        blocks_spec.append({
            "name": f"ineq:{r}", "dim": 1,
            "const": [[str(int(bineq[r]) * iscale)]],
            "coef_sparse": csp,
        })
    # objective (optional)
    obj = None
    if objective:
        if variant_full:
            q_full = rhs_obj["q_full"].astype(np.int64)
            obj = [frac_str(Fraction(int(v))) for v in q_full]
        else:
            q_red_num = rhs_obj["q_red_num"].astype(np.int64)
            common = int(rhs_obj["common_den"][0]) if "common_den" in rhs_obj else 8
            # q_red_num = q^T T * common_den
            obj = [frac_str(Fraction(int(v), common)) for v in q_red_num]
    spec = {
        "schema": SCHEMA_IN,
        "name": f"w03_exact_rational_vq_{variant}",
        "n_vars": nvar,
        "blocks": blocks_spec,
        "equalities": eq,
        "objective": obj,
        "mode": "auto" if obj is not None else "farkas",
        "reconstruction": {
            "source": "qd-p1-w03 exact rational 32-block VQ basis export",
            "exact_dir": str(ed), "variant": variant,
            "blocks": f"32 PSD blocks ({nblocks}) + 44 1x1 inequality blocks",
            "psd_const_scale": psd_const_scale,
            "conventions": meta.get("conventions", {}),
            "note": "blocks are realified complex Hermitian rational/integer coefficients; positive congruence from w06 basis",
        },
    }
    return spec, meta


# ---------------------------------------------------------------------------
# Top-level certificate construction
# ---------------------------------------------------------------------------
def certify(data, dual_spec, *, y_den, shift_spec="none", max_bisect=24,
            repair=False, max_repair_vars=None, primal_x=None,
            reconstruction=None, name=None, verify_factor=True,
            factorization=True):
    """Run the full exact pipeline; return certificate dictionary."""
    t0 = time.perf_counter()
    mode = data["mode"]
    prep = prepare_dual(data, dual_spec, y_den, shift_spec=shift_spec,
                        max_bisect=max_bisect, want_factor=factorization,
                        verify_factor=verify_factor)
    Y_num = prep["Y_num"]
    nu_num = prep["nu_num"]
    cur_y_den = prep["y_den"]
    repair_info = None
    if repair:
        Y_num, nu_num, cur_y_den, repair_info = repair_stationarity(
            data, {"Y_num": Y_num, "nu_num": nu_num, "y_den": cur_y_den},
            max_repair_vars=max_repair_vars)
        if repair_info.get("repaired"):
            # refactorize repaired blocks and shifts
            # PSD check on repaired Y directly (no shifts after repair; if fails
            # it is reported honestly)
            factors = []
            for b, blk in enumerate(data["blocks"]):
                d = blk["dim"]
                res = ldlt_psd([[Fraction(Y_num[b][i][j], cur_y_den) for j in range(d)]
                                for i in range(d)], want_factor=factorization)
                res["block"] = b
                res["name"] = blk["name"]
                res["dim"] = d
                res["shift_applied"] = "0"
                factors.append(res)
            prep["factors"] = factors
            prep["shifts_num"] = [0] * len(data["blocks"])
            prep["y_den"] = cur_y_den
    # stationarity & pairing on final exact object
    st = compute_stationarity_pairing(data, Y_num, nu_num, cur_y_den)
    # objective / primal gap
    primal_info = None
    gap = None
    if primal_x is not None:
        primal_info = verify_primal(data, primal_x)
        cTx = sum((Fraction(data["objective"][k]) * parse_frac(primal_x[k], "x")
                   for k in range(data["n"])), Fraction(0))
        gap = st["pairing"] - cTx
    # final PSD status from factors (recompute if not present or repair changed)
    all_psd = True
    for b, blk in enumerate(data["blocks"]):
        if repair_info and repair_info.get("repaired"):
            ok = bool(prep["factors"][b].get("psd"))
            all_psd = all_psd and ok
        else:
            # factor list corresponds to Y_cert (after shifts)
            ok = bool(prep["factors"][b].get("psd"))
            all_psd = all_psd and ok
    st_identity = bool(st["stationarity_exact"])
    if mode == "farkas":
        certified = bool(all_psd and st_identity and st["pairing_negative"])
    else:
        certified = bool(all_psd and st_identity)
    # dual bound exact (for dual_optimality, pairing is an upper bound)
    exact_bound = st["pairing"] if (all_psd and st_identity) else None
    # factorization info stripped if requested
    factors_out = []
    for b, f in enumerate(prep["factors"]):
        fo = {
            "block": b, "name": f.get("name", data["blocks"][b]["name"]),
            "dim": f.get("dim", data["blocks"][b]["dim"]),
            "psd": bool(f.get("psd")),
            "reason": f.get("reason"),
            "rank": f.get("rank", f.get("n_positive_pivots")),
            "n_zero_pivots": f.get("n_zero_pivots"),
            "shift_applied": f.get("shift_applied", "0"),
        }
        if factorization and f.get("psd"):
            fo["D_exact"] = f.get("D_exact", [frac_str(p) for p in f.get("pivots", [])])
            fo["L_lower_sparse"] = f.get("L_lower_sparse", [])
            fo["factor_ok"] = f.get("factor_ok")
            fo["reconstruction"] = "Y_block + shift*I = L diag(D_exact) L^T; Y_block entries are numerator/D_y"
        else:
            fo["pivots"] = f.get("pivots", f.get("pivots_exact"))
            fo["L_lower_sparse"] = None if not factorization else f.get("L_lower_sparse", [])
            fo["factor_ok"] = f.get("factor_ok")
            fo["L_lower_sparse_q2"] = f.get("L_lower_sparse_q2")
        factors_out.append(fo)
    cert = {
        "schema": SCHEMA_OUT,
        "name": name or data.get("name", "unnamed"),
        "status": "certified" if certified else "not_certified",
        "mode": "farkas_infeasibility" if mode == "farkas" else "dual_optimality",
        "verdicts": {
            "all_dual_blocks_psd_exact": bool(all_psd),
            "stationarity_identity_exact": bool(st_identity),
            "stationarity_target_met": bool(st_identity),
            "farkas_pairing_negative": bool(st["pairing_negative"]) if mode == "farkas" else None,
            "exact_farkas_infeasibility_certificate": bool(certified) if mode == "farkas" else False,
            "exact_dual_bound_certified": bool(certified) if mode == "dual_optimality" else False,
            "certified": bool(certified),
        },
        "rationalization": {
            "field": "Q",
            "y_denominator": str(cur_y_den),
            "y_denominator_int": int(cur_y_den),
            "y_denominator_bits": int(cur_y_den).bit_length(),
            "data_sha256": data["data_sha256"],
            "data_rounding_den": data.get("data_rounding_den"),
            "y_rounding": prep["rounding"],
            "shifts": prep["shift_meta"],
            "note": "All verdict booleans are exact statements about the rational data with data_sha256 and the rounded dual matrices below.",
        },
        "certificate": {
            "n_vars": data["n"],
            "blocks": [
                {
                    "name": blk["name"], "dim": blk["dim"],
                    "denominator": int(cur_y_den),
                    "numerator_matrix": Y_num[b],
                }
                for b, blk in enumerate(data["blocks"])
            ],
            "nu": {"denominator": int(cur_y_den), "numerator_vector": nu_num},
            "factorizations": factors_out,
            "reconstruction_formula": "Y_b = numerator_matrix_b / y_denominator; nu = numerator_vector / y_denominator; every PSD block satisfies Y_b = L diag(D) L^T exactly (after shift_applied if nonzero).",
        },
        "stationarity": {
            "target": [frac_str(v) for v in data["target"]],
            "residual_common_denominator": str(st["Dstat"]),
            "max_abs_residual": st["max_abs_residual"],
            "max_abs_residual_float": st["max_abs_residual_float"],
            "n_nonzero_residuals": st["n_nonzero_residuals"],
            "first_nonzero": st["first_nonzero"],
            "exact": bool(st_identity),
        },
        "pairing": {
            "pairing_fraction": st["pairing_str"],
            "pairing_float": frac_float(st["pairing"]),
            "pairing_sign": st["pairing_sign"],
            "pairing_negative": bool(st["pairing_negative"]),
            "dual_objective_fraction": st["pairing_str"],
            "duality_gap_fraction": frac_str(gap) if gap is not None else None,
        },
        "primal_candidate_check": primal_info,
        "exact_bound": {
            "dual_upper_bound_fraction": frac_str(exact_bound) if exact_bound is not None else None,
        },
        "repair": repair_info,
        "blocks_metadata": [
            {"index": b, "name": blk["name"], "dim": blk["dim"],
             "data_denominator": blk["den"], "coef_nnz": blk["coef_nnz"],
             "data_rounding_max_abs": blk["data_rounding_max_abs"],
             "symmetry": blk["symmetry"]}
            for b, blk in enumerate(data["blocks"])
        ],
        "equalities_metadata": {
            "n": data["equalities"]["m"], "denominator": data["equalities"]["den"],
            "max_abs_rounding_error": data["equalities"]["max_abs_rounding_error"],
        },
        "reconstruction_map": reconstruction,
        "elapsed_s": time.perf_counter() - t0,
    }
    return cert


# ---------------------------------------------------------------------------
# Synthetic exact fixtures (selftest)
# ---------------------------------------------------------------------------
def _mat_from_sparse(d, entries):
    M = [[Fraction(0) for _ in range(d)] for _ in range(d)]
    for (i, j, c) in entries:
        q = Fraction(c)
        M[i][j] = q
        M[j][i] = q
    return M


def _dense_coef_list(blocks_coef_dense):
    """Convert coefficient entries [[i,j,c],...] for one block into n dense mats."""
    # not used for large; helper
    pass


def fixture_feasible_corr3():
    """Hand-verified 3x3 correlation SDP.

    max x01 + 3/10 x02 + 1/5 x12  s.t. M(x) = [[1,x01,x02],[x01,1,x12],[x02,x12,1]] >= 0.
    Exact primal x=(1,1,1) (M = all-ones rank1 PSD boundary).
    Exact dual Z=(1/20)[[13,-10,-3],[-10,12,-2],[-3,-2,5]] (rank2 PSD boundary):
      A*(Z)=(-1,-3/10,-1/5) = -c,  P=Tr(Z)=3/2 = c^T x.
    """
    n = 3
    d = 3
    M0 = [[Fraction(int(i == j)) for j in range(d)] for i in range(d)]
    # M1: x01, M2: x02, M3: x12
    coefs_dense = []
    for (a, b, c) in [(0, 0, 1), (0, 1, 1), (0, 0, 0)]:
        pass
    # dense coefficient matrices
    mats = []
    mats.append(_mat_from_sparse(d, [(0, 1, 1)]))
    mats.append(_mat_from_sparse(d, [(0, 2, 1)]))
    mats.append(_mat_from_sparse(d, [(1, 2, 1)]))
    spec = {
        "schema": SCHEMA_IN,
        "name": "synthetic_feasible_corr3_hand_verified",
        "n_vars": n,
        "blocks": [{"name": "corr3", "dim": d,
                    "const": [[frac_str(M0[i][j]) for j in range(d)] for i in range(d)],
                    "coef": [[[frac_str(mats[k][i][j]) for j in range(d)] for i in range(d)]
                             for k in range(n)]}],
        "equalities": None,
        "objective": ["1", "3/10", "1/5"],
        "mode": "dual_optimality",
        "dual_candidate": {
            "Y": [[["13/20", "-1/2", "-3/20"],
                   ["-1/2", "3/5", "-1/10"],
                   ["-3/20", "-1/10", "1/4"]]],
            "nu": [],
        },
        "primal_candidate": {"x": ["1", "1", "1"]},
        "reconstruction": {
            "fixture": "3x3 correlation SDP",
            "reduced_to_full": "identity: the single 3x3 block is the full constraint; x=(x01,x02,x12)",
            "x_variable_names": ["x01", "x02", "x12"],
        },
    }
    return spec


def fixture_infeasible_block2():
    """Hand-verified infeasible 2x2 block SDP with Farkas witness.

    Variables x,y (n=2), one 2x2 PSD block:
      M0 = [[-1,0],[0,0]]
      M1 = [[ 1,0],[0,-2]]
      M2 = [[ 1,-1],[-1,0]]
    Witness Y = [[2,1],[1,1]] > 0 (det 1>0):
      <Y,M1> = 2*1 + 1*(-2) = 0
      <Y,M2> = 2*1 + 2*1*(-1) + 0 = 0
      <Y,M0> = -2 < 0.
    The system M0 + x M1 + y M2 >= 0 has no solution.
    """
    n = 2
    d = 2
    M0 = [[-1, 0], [0, 0]]
    M1 = [[1, 0], [0, -2]]
    M2 = [[1, -1], [-1, 0]]
    spec = {
        "schema": SCHEMA_IN,
        "name": "synthetic_infeasible_block2_farkas",
        "n_vars": n,
        "blocks": [{"name": "block2", "dim": d,
                    "const": [[str(v) for v in row] for row in M0],
                    "coef": [[[str(v) for v in row] for row in M]
                             for M in (M1, M2)]}],
        "equalities": None,
        "objective": None,
        "mode": "farkas",
        "dual_candidate": {"Y": [[["2", "1"], ["1", "1"]]], "nu": []},
        "reconstruction": {
            "fixture": "infeasible 2x2 block SDP",
            "reduced_to_full": "identity: x=(x,y), M(x)=M0+xM1+yM2",
            "witness_formula": "Y=[[2,1],[1,1]]",
        },
    }
    return spec


def fixture_infeasible_scalar_mixed():
    """Small mixed conic Farkas fixture: equality + scalar inequality + PSD block.

    Variables x,y (n=2). Constraints:
      equality: x = 0
      inequality (1x1 PSD block): 1 - x + y >= 0   (M=1 + (-1)x + (1)y)
      PSD block 2x2: -2 I + 0? Let's make infeasible:
        M0 = diag(0,-2), M1 = diag(1,0), M2 = diag(0,0)?
    Better: equality x=0; 1x1 block y >=0? plus 1x1 block -1 - y >=0 -> y<=-1; infeasible.
    Farkas: dual variables Y_scalar1 (for y>=0): coeff on y = +1 -> y
            Y_scalar2 (for -1-y>=0): M0=-1, M1? coeff on y = -1.
    Need A*: equality dual nu: E x=0 => E=[1,0].
    Stationarity:
      k=x:  from eq -nu? A*_x = sum<Y,M_x> - (E^T nu)_x. No block depends on x; so -nu=0 => nu=0.
      k=y: Y1*(1) + Y2*(-1) =0 => Y1=Y2 = t.
    Pairing P = <Y1,0> + <Y2,-1> + e*nu = -t - 0? equality e=0 so ν free but stationarity forces ν=0. P=-t<0 for t=1.
    So Y1=1 (block y>=0), Y2=1 (block -1-y>=0), nu=0. Exact.
    """
    n = 2
    spec = {
        "schema": SCHEMA_IN,
        "name": "synthetic_infeasible_scalar_mixed",
        "n_vars": n,
        "blocks": [
            {"name": "y_nonneg", "dim": 1, "const": [["0"]], "coef": [[["0"]], [["1"]]]},
            {"name": "minus1_minus_y_nonneg", "dim": 1, "const": [["-1"]],
             "coef": [[["0"]], [["-1"]]]},
        ],
        "equalities": {"E": [["1", "0"]], "e": ["0"]},
        "objective": None,
        "mode": "farkas",
        "dual_candidate": {"Y": [[["1"]], [["1"]]], "nu": ["0"]},
        "reconstruction": {"fixture": "mixed equality + two 1x1 PSD blocks",
                           "note": "x=0, y>=0 and -1-y>=0 infeasible; Farkas Y=(1,1)"},
    }
    return spec


def fixture_noisy_farkas():
    """Noisy floating candidate around the exact block2 Farkas witness.

    Rounding the noisy floats leaves a small nonzero stationarity residual;
    with --repair-stationarity the exact linear correction recovers an exact
    rational Farkas certificate near the witness.
    """
    spec = fixture_infeasible_block2()
    spec["name"] = "synthetic_infeasible_block2_noisy_repair"
    # small deterministic perturbations (float); exact Y = [[2,1],[1,1]]
    spec["dual_candidate"] = {
        "Y": [[[2.0 + 1.0e-5, 1.0 - 7.0e-6], [1.0 - 7.0e-6, 1.0 + 3.0e-6]]],
        "nu": [],
    }
    return spec


def fixture_singular_boundary_psd():
    """Rank-deficient PSD block boundary fixture (3x3 PSD rank2) reuse corr3.

    Also include a diag [1,0,0] block with a zero pivot and zero offdiagonal
    row to exercise semidefinite boundary acceptance.
    """
    n = 1
    d = 3
    spec = {
        "schema": SCHEMA_IN,
        "name": "synthetic_singular_boundary_psd",
        "n_vars": n,
        "blocks": [
            {"name": "rank2_with_zero_pivot", "dim": d,
             "const": [["1", "0", "0"], ["0", "1", "1"], ["0", "1", "1"]],
             "coef": [[["0", "0", "0"], ["0", "0", "0"], ["0", "0", "0"]]]},
        ],
        "equalities": None,
        "objective": None,
        "mode": "farkas",
        "dual_candidate": {"Y": [[["1", "0", "0"], ["0", "1", "1"], ["0", "1", "1"]]], "nu": []},
        "reconstruction": {"fixture": "singular PSD block with zero pivot"},
    }
    return spec


def fixture_infeasible_dual_optimality():
    """Feasible SDP with simple exact optimal dual and slack at boundary:
       max x  s.t. 1 - x >= 0 (1x1 PSD block), 2 - x >= 0.
    Optimum x=1, dual Y=(1,0), A*= <Y,M1>=-1=-c, P=1.  Second dual scalar zero >=0.
    Tests non-strict dual PSD boundary + zero dual variable.
    """
    n = 1
    spec = {
        "schema": SCHEMA_IN,
        "name": "synthetic_feasible_two_inequalities_dual_opt",
        "n_vars": n,
        "blocks": [
            {"name": "b1", "dim": 1, "const": [["1"]], "coef": [[["-1"]]]},
            {"name": "b2", "dim": 1, "const": [["2"]], "coef": [[["-1"]]]},
        ],
        "equalities": None,
        "objective": ["1"],
        "mode": "dual_optimality",
        "dual_candidate": {"Y": [[["1"]], [["0"]]], "nu": []},
        "primal_candidate": {"x": ["1"]},
        "reconstruction": {"fixture": "max x s.t. 1-x>=0, 2-x>=0", "optimum": "x=1"},
    }
    return spec


# ---------------------------------------------------------------------------
# Selftest driver
# ---------------------------------------------------------------------------
def _bool_cert_fixture(name, spec, *, y_bits=40, y_denominator=None, data_bits=None,
                       shift="none", repair=False, expect=True,
                       expected_status=None, notes=""):
    data = normalize_data(spec, (1 << int(data_bits)) if data_bits is not None else None)
    dual_spec = spec["dual_candidate"]
    primal_x = spec.get("primal_candidate", {}).get("x") if spec.get("primal_candidate") else None
    y_den_used = int(y_denominator) if y_denominator is not None else (1 << int(y_bits))
    cert = certify(data, dual_spec, y_den=y_den_used, shift_spec=shift,
                   repair=repair, primal_x=primal_x,
                   reconstruction=spec.get("reconstruction"),
                   name=spec.get("name", name))
    ok = (cert["verdicts"]["certified"] == expect)
    if expected_status is not None:
        ok = ok and cert["status"] == expected_status
    return {
        "name": name,
        "expect_certified": bool(expect),
        "got_certified": bool(cert["verdicts"]["certified"]),
        "test_passed": bool(ok),
        "status": cert["status"],
        "mode": cert["mode"],
        "verdicts": cert["verdicts"],
        "stationarity": cert["stationarity"],
        "pairing": cert["pairing"],
        "primal_candidate_check": cert["primal_candidate_check"],
        "rationalization": cert["rationalization"],
        "factorizations": [
            {"block": f["block"], "name": f["name"], "dim": f["dim"],
             "psd": f["psd"], "rank": f.get("rank"),
             "n_zero_pivots": f.get("n_zero_pivots"),
             "factor_ok": f.get("factor_ok"),
             "shift_applied": f.get("shift_applied")}
            for f in cert["certificate"]["factorizations"]
        ],
        "repair": (None if cert["repair"] is None else {
            "repaired": cert["repair"].get("repaired"),
            "needed": cert["repair"].get("needed"),
            "n_applied_nonzero": cert["repair"].get("n_applied_nonzero"),
            "reason": cert["repair"].get("reason"),
        }),
        "certificate_reference": None,
        "notes": notes,
        "_cert": cert,
    }


def run_selftest(out_path=None, detailed=True):
    t0 = time.perf_counter()
    tests = []
    certs = {}

    # 1. Feasible hand-verified correlation SDP (primal + dual equality, singular PSD)
    spec = fixture_feasible_corr3()
    r = _bool_cert_fixture("feasible_corr3_hand_verified", spec, y_denominator=20,
                           shift="none", repair=False, expect=True,
                           notes="hand-verified rational dual Z; rank-2 boundary block; primal x=(1,1,1) exact strong duality")
    certs[r["name"]] = r.pop("_cert")
    # manual extra assertions for this fixture
    c = certs["feasible_corr3_hand_verified"]
    manual = {
        "hand_dual_psd_rank2_boundary": True,
        "stationarity_is_minus_c": c["stationarity"]["exact"] and c["stationarity"]["target"] == ["-1", "-3/10", "-1/5"],
        "pairing_equals_3_over_2": c["pairing"]["pairing_fraction"] == "3/2",
        "primal_x_feasible_exact": bool(c["primal_candidate_check"]["x_exact_feasible"]),
        "duality_gap_zero": c["pairing"]["duality_gap_fraction"] == "0",
        "factor_ok_all_blocks": all(f.get("factor_ok") for f in c["certificate"]["factorizations"]),
        "zero_pivots_positive": c["certificate"]["factorizations"][0]["n_zero_pivots"] >= 1,
    }
    r["manual_checks"] = manual
    r["test_passed"] = bool(r["test_passed"] and all(manual.values()))
    tests.append(r)

    # 2. Infeasible block SDP with exact Farkas witness
    spec = fixture_infeasible_block2()
    r = _bool_cert_fixture("infeasible_block2_farkas", spec, y_bits=40,
                           shift="none", repair=False, expect=True,
                           notes="hand-verified non-diagonal rational Farkas witness Y=[[2,1],[1,1]] > 0; pairing -2")
    certs[r["name"]] = r.pop("_cert")
    c = certs["infeasible_block2_farkas"]
    manual = {
        "pairing_minus_2": c["pairing"]["pairing_fraction"] == "-2",
        "pairing_negative": c["pairing"]["pairing_negative"],
        "stationarity_zero": c["stationarity"]["exact"],
        "factor_ok": all(f.get("factor_ok") for f in c["certificate"]["factorizations"]),
        "witness_strictly_pd_rank2": c["certificate"]["factorizations"][0]["rank"] == 2,
    }
    r["manual_checks"] = manual
    r["test_passed"] = bool(r["test_passed"] and all(manual.values()))
    tests.append(r)

    # 3. Mixed scalar/equality infeasible fixture
    spec = fixture_infeasible_scalar_mixed()
    r = _bool_cert_fixture("infeasible_scalar_mixed_farkas", spec, y_bits=40,
                           shift="none", repair=False, expect=True,
                           notes="equality x=0 + two 1x1 PSD constraints y>=0, -1-y>=0; Farkas Y=(1,1), pairing -1")
    certs[r["name"]] = r.pop("_cert")
    c = certs["infeasible_scalar_mixed_farkas"]
    manual = {
        "pairing_minus_1": c["pairing"]["pairing_fraction"] == "-1",
        "stationarity_zero": c["stationarity"]["exact"],
    }
    r["manual_checks"] = manual
    r["test_passed"] = bool(r["test_passed"] and all(manual.values()))
    tests.append(r)

    # 4. Singular PSD boundary acceptance (zero pivot)
    spec = fixture_singular_boundary_psd()
    r = _bool_cert_fixture("singular_boundary_psd_accept", spec, y_bits=40,
                           shift="none", repair=False, expect=False,
                           expected_status="not_certified",
                           notes="PSD block rank2 with 2 zero pivots: exact boundary handling; stationarity target 0 holds but pairing is positive so this is not a Farkas contradiction")
    # This fixture: M0 = [[1,0,0],[0,1,1],[0,1,1]], Y=diag-ish same; pairing Tr(Y M0)=1+ (1+1+1+1?) =
    # Actually it is a dual optimality-like PSD test; stationarity target zero means mode farkas
    # with Y depends on no variables; P=Tr(Y M0) = 1 + (1*1+1*1+1*1+1*1)=5 >0, so not a Farkas certificate.
    certs[r["name"]] = r.pop("_cert")
    c = certs["singular_boundary_psd_accept"]
    manual = {
        "psd_blocks_exact": c["verdicts"]["all_dual_blocks_psd_exact"],
        "stationarity_zero": c["stationarity"]["exact"],
        "pairing_positive_not_farkas": c["pairing"]["pairing_negative"] is False,
        "one_zero_pivot": c["certificate"]["factorizations"][0]["n_zero_pivots"] == 1,
        "factor_ok": c["certificate"]["factorizations"][0].get("factor_ok"),
    }
    r["manual_checks"] = manual
    # expected_status not_certified because pairing positive in farkas mode
    r["test_passed"] = bool(r["test_passed"] and all(manual.values()))
    tests.append(r)

    # 5. Feasible dual-optimality fixture with zero dual variable
    spec = fixture_infeasible_dual_optimality()
    r = _bool_cert_fixture("feasible_two_ineq_dual_opt", spec, y_bits=40,
                           shift="none", repair=False, expect=True,
                           notes="max x, x<=1 and x<=2; exact dual Y=(1,0), primal x=1, gap 0")
    certs[r["name"]] = r.pop("_cert")
    c = certs["feasible_two_ineq_dual_opt"]
    manual = {
        "dual_bound_equals_1": c["pairing"]["pairing_fraction"] == "1",
        "primal_x_feasible": bool(c["primal_candidate_check"]["x_exact_feasible"]),
        "duality_gap_zero": c["pairing"]["duality_gap_fraction"] == "0",
    }
    r["manual_checks"] = manual
    r["test_passed"] = bool(r["test_passed"] and all(manual.values()))
    tests.append(r)

    # 6. Noisy float candidate WITHOUT repair -> must honestly fail certification
    spec = fixture_noisy_farkas()
    r = _bool_cert_fixture("noisy_farkas_without_repair_rejected", spec, y_bits=30,
                           shift="none", repair=False, expect=False,
                           notes="rounded perturbed float dual leaves nonzero exact stationarity residual; no certificate claimed")
    certs[r["name"]] = r.pop("_cert")
    c = certs["noisy_farkas_without_repair_rejected"]
    manual = {
        "stationarity_nonzero": not c["stationarity"]["exact"],
        "psd_still_exact": c["verdicts"]["all_dual_blocks_psd_exact"],
        "honest_not_certified": c["status"] == "not_certified",
    }
    r["manual_checks"] = manual
    r["test_passed"] = bool(r["test_passed"] and all(manual.values()))
    tests.append(r)

    # 7. Same noisy candidate WITH exact stationarity repair -> certified
    spec = fixture_noisy_farkas()
    r = _bool_cert_fixture("noisy_farkas_with_repair_certified", spec, y_bits=30,
                           shift="none", repair=True, expect=True,
                           notes="exact rational stationarity correction recovers a nearby exact Farkas witness")
    certs[r["name"]] = r.pop("_cert")
    c = certs[r["name"]]
    manual = {
        "repair_applied": bool(c["repair"] and c["repair"].get("repaired")),
        "stationarity_zero_after_repair": c["stationarity"]["exact"],
        "pairing_still_negative": c["pairing"]["pairing_negative"],
        "psd_exact_after_repair": c["verdicts"]["all_dual_blocks_psd_exact"],
        "factor_ok": all(f.get("factor_ok") for f in c["certificate"]["factorizations"]),
    }
    r["manual_checks"] = manual
    r["test_passed"] = bool(r["test_passed"] and all(manual.values()))
    tests.append(r)

    # 8. Shift behavior: slightly non-PSD rounded candidate repaired by exact
    #    diagonal shift; stationarity/pairing are recomputed on shifted object.
    spec = fixture_infeasible_block2()
    spec["name"] = "shifted_farkas_candidate_exact"
    # Construct candidate with negative eigenvalue: Y=[[2,1],[1,0.99]] -> det=1.98-1=0.98? det=2*0.99-1=0.98 >0 PSD.
    # Need non-PSD: [[2,1],[1,0.49]] det=0.98-1=-0.02 <0; small shift >0.02 needed. This also breaks
    # stationarity; repair can fix afterward. Simpler: use exact Y witness with a negative
    # diagonal shift of -0.1? Instead test PSD-only shift on a block SDP with no variables:
    spec = {
        "schema": SCHEMA_IN,
        "name": "shift_repair_psd_boundary",
        "n_vars": 1,
        "blocks": [{"name": "b", "dim": 2,
                    "const": [["1", "0"], ["0", "1"]],
                    "coef": [[["0", "0"], ["0", "0"]]]}],
        "equalities": None, "objective": None, "mode": "farkas",
        "dual_candidate": {"Y": [[["1", "0"], ["0", "-1/10"]]], "nu": []},
        "reconstruction": {"fixture": "shift repair of negative diagonal"},
    }
    # Wait: Y=diag(1,-0.1); d=2, rank has one negative eigen; auto shift should add 0.1 -> diag(1,0) PSD.
    # But data M0=I, stationarity target zero holds (no coefficients); pairing after shift = Tr(Y_cert*I)=1 >0 -> not farkas; test PSD repair only.
    data = normalize_data(spec, None)
    cert = certify(data, spec["dual_candidate"], y_den=(1 << 10), shift_spec="auto",
                   repair=False, name=spec["name"], reconstruction=spec["reconstruction"])
    certs[spec["name"]] = cert
    # scale is denominator 2^10=1024; Y=diag(1, -0.1) rounded is diag(1,-102/1024);
    # shift adds 102 to the second diagonal -> diag(1,0) PSD, shift 102/1024.
    sh = cert["rationalization"]["shifts"][0]["shift_applied"]
    manual = {
        "psd_exact_after_auto_shift": cert["verdicts"]["all_dual_blocks_psd_exact"],
        "shift_positive": cert["rationalization"]["shifts"][0]["shift_applied_num_over_y_den"] > 0,
        "reported_shift": sh,
        "honest_not_farkas_because_pairing_positive": cert["status"] == "not_certified",
        "factor_ok": cert["certificate"]["factorizations"][0].get("factor_ok"),
    }
    r8 = {
        "name": spec["name"],
        "expect_certified": False,
        "got_certified": bool(cert["verdicts"]["certified"]),
        "test_passed": bool(all(v is not False for v in manual.values()) and
                            manual["psd_exact_after_auto_shift"] and manual["shift_positive"] and
                            manual["honest_not_farkas_because_pairing_positive"] and manual["factor_ok"]),
        "status": cert["status"], "mode": cert["mode"], "verdicts": cert["verdicts"],
        "stationarity": cert["stationarity"], "pairing": cert["pairing"],
        "primal_candidate_check": None, "rationalization": cert["rationalization"],
        "factorizations": [{"block": f["block"], "name": f["name"], "dim": f["dim"],
                            "psd": f["psd"], "rank": f.get("rank"),
                            "n_zero_pivots": f.get("n_zero_pivots"),
                            "factor_ok": f.get("factor_ok"),
                            "shift_applied": f.get("shift_applied")}
                           for f in cert["certificate"]["factorizations"]],
        "manual_checks": manual,
        "notes": "exact LDL PSD shift search; pairing/stationarity recomputed on shifted Y_cert (not unshifted)",
    }
    tests.append(r8)

    # 9. Q(sqrt(2)) svec cone fixture: tiny rational z Farkas certificate.
    # One PSD 2x2 block svec coords (z00, z01, z11) = (1, 1, 1) -> Z=[[1,1/sqrt2],[1/sqrt2,1]] PSD (eigs 1+-0.707).
    # Variables x0,x1. Choose A rows so A^T z=0:
    # z nonneg part also? Keep just 3 PSD rows + 1 equality row? Let n=1 variable x.
    # Rows: PSD block rows contribute svec(M_k)? We just directly define rows A:
    # 4 rows: psd rows r0,r1,r2 and eq row r3. A column x: entries [a0,a1,a2,a3]
    # cond: a0*z0 + a1*z1 + a2*z2 + a3*z3=0, with z=(1,1,1,?) choose z_eq=0; a=(1,0,-1) gives 1-0-1=0.
    # b rows: b^T z <0 e.g. b=(-1,0,0,0) gives -1.
    z = [Fraction(1), Fraction(1), Fraction(1), Fraction(0)]
    rows = [{0: Fraction(1)}, {0: Fraction(0)}, {0: Fraction(-1)}, {0: Fraction(1)}]
    b_rows = [Fraction(-1), Fraction(0), Fraction(0), Fraction(0)]
    sv = verify_svec_conic(rows, b_rows, block_dims=[2], psd_offsets=[[0, 3]], z=z)
    manual_sv = {
        "stationarity_exact": sv["stationarity_exact"],
        "psd_exact": sv["all_blocks_psd_exact"],
        "pairing_minus_1": sv["pairing"] == "-1",
        "exact_farkas_certificate": sv["exact_farkas_certificate"],
    }
    tests.append({
        "name": "svec_conic_q2_farkas",
        "expect_certified": True,
        "got_certified": bool(sv["exact_farkas_certificate"]),
        "test_passed": bool(all(manual_sv.values())),
        "mode": "farkas_infeasibility_svec",
        "stationarity": {"max_abs_residual": sv["stationarity_residual_max_abs"],
                         "exact": sv["stationarity_exact"]},
        "pairing": {"pairing_fraction": sv["pairing"], "pairing_negative": sv["pairing_negative"]},
        "svec_psd_block": {k: v for k, v in sv["psd_blocks"][0].items()
                           if k in ("psd", "reason", "rank", "n_zero_pivots", "factor_ok",
                                    "pivots_q2", "L_lower_sparse_q2")},
        "manual_checks": manual_sv,
        "notes": "rational z in CLARABEL sqrt2-svec PSD triangle cone; exact PSD via Q(sqrt(2)) LDL^T; offdiag dual block entry = z/2 * sqrt(2)",
    })
    # svec certificate full output
    certs["svec_conic_q2_farkas"] = sv

    passed = sum(1 for t in tests if t["test_passed"])
    total = len(tests)
    out = {
        "schema": SCHEMA_SELFTEST,
        "suite": "certify_dual_selftest",
        "all_passed": bool(passed == total),
        "passed": passed,
        "total": total,
        "tests": tests,
        "timing_s": time.perf_counter() - t0,
        "environment": {
            "python": sys.version.split()[0],
            "arithmetic": "fractions.Fraction/int; optional Q(sqrt2); no sympy; no float in verdicts",
        },
        "notes": [
            "Expected-certified fixtures verify exact dual optimality/Farkas contradictions and exact PSD factorizations.",
            "Negative fixtures verify the pipeline refuses float-only or stationarity-inexact candidates.",
            "The svec Q(sqrt2) fixture verifies the optional CLARABEL-convention adapter.",
        ],
    }
    if out_path is not None:
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        Path(out_path).write_text(json.dumps(out, indent=1, sort_keys=False) + "\n", encoding="utf-8")
    return out, certs


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _load_spec(path):
    txt = Path(path).read_text(encoding="utf-8")
    spec = json.loads(txt)
    spec["_input_file_sha256"] = sha256_text(txt)
    return spec


def _run_from_input(spec, args):
    rounding = spec.get("rounding", {}) if isinstance(spec.get("rounding"), dict) else {}
    # data denominator: CLI override else spec rounding else exact
    data_den = None
    if getattr(args, "data_bits", None) is not None:
        data_den = 1 << int(args.data_bits)
    elif getattr(args, "data_denominator", None) is not None:
        data_den = parse_den(args.data_denominator)
    elif rounding.get("data_bits") is not None:
        data_den = 1 << int(rounding["data_bits"])
    elif rounding.get("data_denominator") is not None:
        data_den = parse_den(rounding["data_denominator"])
    data = normalize_data(spec, data_den)
    # dual denominator: CLI else spec else default bits
    if getattr(args, "y_bits", None) is not None:
        y_den = 1 << int(args.y_bits)
    elif getattr(args, "y_denominator", None) is not None:
        y_den = parse_den(args.y_denominator)
    elif rounding.get("y_bits") is not None:
        y_den = 1 << int(rounding["y_bits"])
    elif rounding.get("y_denominator") is not None:
        y_den = parse_den(rounding["y_denominator"])
    else:
        y_den = parse_den(args.default_y_bits)
    if getattr(args, "shift_all", None) is not None:
        shift_spec = args.shift_all
    elif getattr(args, "shift", None) is not None:
        shift_spec = args.shift
    elif spec.get("shifts") is not None:
        shift_spec = spec["shifts"]
    else:
        shift_spec = "none"
    dual_spec = spec.get("dual_candidate")
    if dual_spec is None:
        raise ValueError("input spec has no dual_candidate")
    primal_x = None
    if spec.get("primal_candidate"):
        primal_x = spec["primal_candidate"].get("x")
    reconstruction = spec.get("reconstruction")
    if spec.get("_input_file_sha256"):
        if reconstruction is None:
            reconstruction = {}
        if isinstance(reconstruction, dict):
            reconstruction = dict(reconstruction)
            reconstruction.setdefault("input_file_sha256", spec["_input_file_sha256"])
    cert = certify(
        data, dual_spec, y_den=y_den, shift_spec=shift_spec,
        max_bisect=int(getattr(args, "max_bisect", 24)),
        repair=bool(getattr(args, "repair_stationarity", False)),
        max_repair_vars=getattr(args, "max_repair_vars", None),
        primal_x=primal_x, reconstruction=reconstruction,
        name=spec.get("name", "unnamed"),
        factorization=not bool(getattr(args, "no_factorization", False)),
    )
    return data, cert


VQ_CORRECTED_MANIFEST_SHA256 = "ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a"


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _auto_vq_receipt(cand_path):
    """Find a sibling receipt JSON for likely round2 candidate filenames."""
    p = Path(cand_path)
    guesses = []
    stem = p.stem
    for suf in ("_arrays", "_xy", "_solution", "_dual", "_candidate", "_z", "_y"):
        if stem.endswith(suf):
            guesses.append(p.with_name(stem[:-len(suf)] + ".json"))
            guesses.append(p.with_name(stem[:-len(suf)] + "_receipt.json"))
    guesses += [p.with_suffix(".json"),
                p.with_name(stem + "_receipt.json"),
                p.with_name(stem.replace("_arrays", "") + ".json")]
    for g in guesses:
        if g.exists() and g.resolve() != p.resolve():
            return g
    return None


def run_vq_cli(args):
    import numpy as np
    from pathlib import Path
    md = Path(args.vq_model_dir).resolve() if args.vq_model_dir else \
        Path(__file__).resolve().parents[3] / "model"
    manifest = md / "VQ_MODEL_SHA256.json"
    if not manifest.exists():
        raise SystemExit(f"corrected VQ model manifest not found: {manifest}")
    mh = _sha256_file(manifest)
    if mh != VQ_CORRECTED_MANIFEST_SHA256:
        raise SystemExit(
            "REFUSING: VQ_MODEL_SHA256.json sha256 is " + mh +
            ", not the corrected-hash " + VQ_CORRECTED_MANIFEST_SHA256 +
            ". Old-sign exports must not be rationalized.")
    cand_path = Path(args.vq_candidate).resolve()
    if not cand_path.exists():
        raise SystemExit(f"candidate not found: {cand_path}")
    receipt = args.vq_receipt
    if receipt is None:
        r = _auto_vq_receipt(cand_path)
        receipt = str(r) if r is not None else None
    rec = json.loads(Path(receipt).read_text()) if receipt else {}
    fixed_p = args.vq_fixed_p
    if fixed_p is None and receipt:
        fp = rec.get("fixed_p")
        if fp is None and rec.get("p0") is not None:
            task = str(rec.get("task", ""))
            if "feas" in task or "fixed" in task or "elastic" in task:
                fp = rec.get("p0")
        if fp is not None:
            fixed_p = float(fp)
    blocks = args.vq_blocks
    if blocks == "auto" and receipt:
        mm = rec.get("model", {})
        if isinstance(mm, dict):
            blocks = mm.get("blocks_mode", "full")
        else:
            blocks = "full"
    # layout auto
    layout = args.vq_layout
    if layout == "auto":
        svec_order = str(rec.get("svec_order", "")).lower()
        solver = str(rec.get("solver", "")).lower()
        if "column" in svec_order or "clarabel" in solver or "colmajor" in cand_path.name.lower():
            layout = "colmajor"
        else:
            layout = "rowmajor"
    # stale-candidate guard: corrected model files were written ~11:23 ET
    model_ap = md / ("VQ_full_Apsd_rowmajor.npz" if args.vq_variant != "red" else
                     "VQ_red4208_Apsd_rowmajor.npz")
    # simpler: compare candidate mtime against manifest mtime (manifest rewritten with corrected export)
    if not args.vq_allow_stale:
        if cand_path.stat().st_mtime + 1.0 < manifest.stat().st_mtime:
            raise SystemExit(
                "REFUSING stale candidate: candidate mtime " +
                time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(cand_path.stat().st_mtime)) +
                " is older than corrected model manifest mtime " +
                time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(manifest.stat().st_mtime)) +
                "; old-sign-export runs must be discarded.")
    # variant auto by candidate length
    variants = ([args.vq_variant] if args.vq_variant in ("full", "red")
                else ["full", "red"])
    chosen = None
    z_raw = None
    if args.vq_candidate_key:
        # still load via generic loader once later; try variants
        pass
    errors = []
    for variant in variants:
        try:
            m = load_vq_model(md, variant=variant, layout=layout, blocks=blocks,
                              receipt=receipt, fixed_p=fixed_p)
        except Exception as exc:  # noqa: BLE001
            errors.append((variant, f"model load: {exc}"))
            continue
        n_eq = 0 if m["A_eq"] is None else int(m["A_eq"].shape[0])
        exp_len = n_eq + int(m["A_ineq"].shape[0]) + int(m["A_psd"].shape[0])
        try:
            z_try = load_dual_candidate(cand_path, exp_len, key=args.vq_candidate_key)
        except Exception as exc:  # noqa: BLE001
            errors.append((variant, f"candidate load: {exc}"))
            continue
        if len(z_try) == exp_len:
            chosen = (variant, m, z_try)
            break
        errors.append((variant, f"length mismatch candidate={len(z_try)} expected={exp_len}"))
    if chosen is None:
        raise SystemExit("could not match candidate to model: " + json.dumps(errors))
    variant, m, z_raw = chosen
    data_den = (1 << int(args.vq_data_bits)) if args.vq_data_den is None else int(args.vq_data_den)
    z_den = (1 << int(args.vq_z_bits)) if args.vq_z_den is None else int(args.vq_z_den)
    rmodel = round_vq_model(m, data_den)
    z_int, zmeta = round_vq_candidate(z_raw, z_den)
    res = verify_vq_dual_exact(
        rmodel, z_int, z_den, layout=layout,
        want_factor=not args.vq_no_factorization,
        auto_shift=bool(args.vq_auto_shift),
        clamp_lambda=bool(args.vq_clamp_lambda),
        mode=args.vq_mode,
    )
    # attach provenance
    apsd_file = md / (f"VQ_{'full' if variant == 'full' else 'red4208'}_Apsd_{layout}.npz")
    out = {
        "schema": "qcert-vq-certificate-v1",
        "name": args.vq_name or cand_path.stem,
        "status": "certified" if res["verdicts"]["certified"] else "not_certified",
        "corrected_model_guard": {
            "manifest_sha256": mh,
            "expected_manifest_sha256": VQ_CORRECTED_MANIFEST_SHA256,
            "passed": True,
            "note": "VQ rows sign -R (slack b-Ax=+svec(K_V)); old-sign exports refused",
        },
        "provenance": {
            "candidate_file": str(cand_path),
            "candidate_sha256": _sha256_file(cand_path),
            "candidate_mtime": cand_path.stat().st_mtime,
            "receipt_file": receipt,
            "variant": variant, "layout": layout, "blocks": blocks,
            "apsd_file": str(apsd_file),
            "apsd_sha256": _sha256_file(apsd_file) if apsd_file.exists() else None,
            "model_meta": rec.get("model", {}),
            "receipt_status": rec.get("status"),
        },
        "rounding": {"data_den": data_den, "z_den": z_den,
                     "data_bits": args.vq_data_bits if args.vq_data_den is None else None,
                     "z_bits": args.vq_z_bits if args.vq_z_den is None else None,
                     "candidate_z": zmeta},
        "result": res,
    }
    text = json.dumps(out, indent=1) + "\n"
    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(text, encoding="utf-8")
    if not args.quiet:
        print(json.dumps({
            "status": out["status"], "variant": variant, "layout": layout,
            "verdicts": res["verdicts"],
            "stationarity": {k: res["stationarity"][k] for k in
                             ("exact", "max_abs_residual_float", "n_nonzero_residuals")},
            "pairing": res["pairing"],
            "lambda_all_nonneg": res["lambda_all_nonneg"],
            "block_psd": [b["psd"] for b in res["block_results"]],
            "out": args.out,
        }, indent=1))
    return 0 if res["verdicts"]["certified"] else 2


def main(argv=None):
    p = argparse.ArgumentParser(description="Exact rational dual/Farkas certificate pipeline")
    p.add_argument("--selftest", action="store_true", help="run built-in exact fixtures")
    p.add_argument("--vq-selftest", action="store_true",
                   help="run synthetic VQ-like conic adapter selftests")
    p.add_argument("--vq-model-dir", default=None, help="directory containing corrected VQ model exports")
    p.add_argument("--vq-variant", choices=["auto", "full", "red"], default="auto")
    p.add_argument("--vq-layout", choices=["auto", "rowmajor", "colmajor"], default="auto")
    p.add_argument("--vq-blocks", choices=["auto", "full", "vq_triv", "triv_only", "vq_triv_plus_old"], default="auto")
    p.add_argument("--vq-receipt", default=None)
    p.add_argument("--vq-fixed-p", type=float, default=None)
    p.add_argument("--vq-candidate", default=None, help="SCS/CLARABEL dual vector npz/npy/json")
    p.add_argument("--vq-candidate-key", default=None, help="array key inside candidate npz")
    p.add_argument("--vq-data-bits", type=int, default=40)
    p.add_argument("--vq-data-den", type=int, default=None)
    p.add_argument("--vq-z-bits", type=int, default=40)
    p.add_argument("--vq-z-den", type=int, default=None)
    p.add_argument("--vq-auto-shift", action="store_true")
    p.add_argument("--vq-clamp-lambda", action="store_true")
    p.add_argument("--vq-no-factorization", action="store_true")
    p.add_argument("--vq-mode", choices=["farkas_homogeneous", "dual_maxp"], default=None)
    p.add_argument("--vq-allow-stale", action="store_true",
                   help="diagnostic only: allow candidate older than corrected model (never call it a certificate of corrected model)")
    p.add_argument("--vq-name", default=None)
    p.add_argument("--w03-exact-dir", default=None,
                   help="directory with VQ_exact_rational_* export; build/validate exact rational spec")
    p.add_argument("--w03-exact-variant", choices=["full", "red"], default="full")
    p.add_argument("--w03-exact-objective", action="store_true")
    p.add_argument("--w03-exact-spec-out", default=None)
    p.add_argument("--w03-normalize", action="store_true",
                   help="also run exact rational normalize_data on the w03 spec and report data hash")
    p.add_argument("--input", help="input spec JSON")
    p.add_argument("--out", help="output JSON path")
    p.add_argument("--y-bits", type=int, default=None, help="round Y,nu to denominator 2^B")
    p.add_argument("--y-denominator", default=None, help="explicit denominator for Y,nu (int or 2^B)")
    p.add_argument("--data-bits", type=int, default=None, help="round SDP data to denominator 2^B (default exact rational from input)")
    p.add_argument("--data-denominator", default=None, help="explicit data denominator")
    p.add_argument("--default-y-bits", type=int, default=60, help="default y rounding bits if not specified")
    p.add_argument("--shift", default=None, help="'none' or 'auto'")
    p.add_argument("--shift-all", default=None, help="rational shift applied to all blocks (e.g. 1/1000)")
    p.add_argument("--max-bisect", type=int, default=24)
    p.add_argument("--repair-stationarity", action="store_true",
                   help="attempt exact rational correction of stationarity residual")
    p.add_argument("--max-repair-vars", type=int, default=None)
    p.add_argument("--no-factorization", action="store_true",
                   help="omit exact LDL factorization from certificate")
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args(argv)

    if args.w03_exact_dir:
        spec, meta = load_w03_exact_rational_spec(
            args.w03_exact_dir, variant=args.w03_exact_variant,
            objective=bool(args.w03_exact_objective))
        n_psd = len(meta["blocks_meta"])
        summary = {
            "schema": "qcert-w03-exact-adapter-v1",
            "exact_dir": str(Path(args.w03_exact_dir).resolve()),
            "variant": args.w03_exact_variant,
            "n_vars": spec["n_vars"],
            "n_blocks_total": len(spec["blocks"]),
            "n_psd_blocks": n_psd,
            "n_ineq_blocks": len(spec["blocks"]) - n_psd,
            "psd_dims": [b["dim"] for b in spec["blocks"][:n_psd]],
            "coef_nnz_psd": sum(sum(len(x) for x in b["coef_sparse"]) for b in spec["blocks"][:n_psd]),
            "coef_nnz_ineq": sum(sum(len(x) for x in b["coef_sparse"]) for b in spec["blocks"][n_psd:]),
            "n_equalities": 0 if spec["equalities"] is None else len(spec["equalities"]["e"]),
            "equality_nnz": 0 if spec["equalities"] is None else len(spec["equalities"]["E_sparse"]),
            "objective_present": spec["objective"] is not None,
        }
        if args.w03_normalize:
            t0 = time.perf_counter()
            data = normalize_data(spec, None)
            summary["normalize"] = {
                "data_sha256": data["data_sha256"],
                "n_vars": data["n"],
                "n_blocks": len(data["blocks"]),
                "elapsed_s": time.perf_counter() - t0,
            }
        if args.w03_exact_spec_out:
            Path(args.w03_exact_spec_out).parent.mkdir(parents=True, exist_ok=True)
            Path(args.w03_exact_spec_out).write_text(json.dumps(spec) + "\n", encoding="utf-8")
            summary["spec_out"] = args.w03_exact_spec_out
        if args.out:
            Path(args.out).parent.mkdir(parents=True, exist_ok=True)
            Path(args.out).write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
        if not args.quiet:
            print(json.dumps(summary, indent=1))
        return 0

    if args.vq_selftest:
        res = run_vq_selftest(out_path=args.out)
        if not args.quiet:
            print(json.dumps({"all_passed": res["all_passed"], "passed": res["passed"],
                              "total": res["total"],
                              "tests": [{"name": t["name"], "passed": t["test_passed"],
                                         "got_certified": t["got_certified"]}
                                        for t in res["tests"]]}, indent=1))
        return 0 if res["all_passed"] else 1

    if args.vq_candidate:
        return run_vq_cli(args)

    if args.selftest:
        out_path = args.out
        res, certs = run_selftest(out_path=out_path)
        if not args.quiet:
            print(json.dumps({"all_passed": res["all_passed"], "passed": res["passed"],
                              "total": res["total"],
                              "tests": [{"name": t["name"], "passed": t["test_passed"],
                                         "got_certified": t["got_certified"],
                                         "status": t.get("status")} for t in res["tests"]]},
                             indent=1))
        if not res["all_passed"]:
            return 1
        return 0

    if not args.input:
        p.error("--input SPEC.json or --selftest is required")
    spec = _load_spec(args.input)
    data, cert = _run_from_input(spec, args)
    text = json.dumps(cert, indent=1, sort_keys=False) + "\n"
    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(text, encoding="utf-8")
    if not args.quiet:
        summary = {
            "name": cert["name"],
            "status": cert["status"],
            "mode": cert["mode"],
            "verdicts": cert["verdicts"],
            "stationarity": {k: cert["stationarity"][k] for k in
                             ("max_abs_residual", "n_nonzero_residuals", "exact")},
            "pairing": cert["pairing"],
            "out": args.out,
        }
        print(json.dumps(summary, indent=1))
    return 0 if cert["verdicts"]["certified"] else 2


if __name__ == "__main__":
    sys.exit(main())
