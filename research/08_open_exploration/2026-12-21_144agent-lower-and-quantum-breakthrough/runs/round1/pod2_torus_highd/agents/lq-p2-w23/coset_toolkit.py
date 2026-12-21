#!/usr/bin/env python3
"""Exact quotient-code (coset) toolkit over F_7.

Theory
------
Let B = {0, +-1}^d \\ {0} be the set of non-zero "confusable" differences of
C_7^{\\boxtimes d} (vertices Z_7^d, x ~ y iff x-y in B).

Let H <= F_7^d be a linear subspace of dimension k = log_7 |H| and let
pi : F_7^d -> G := F_7^d / H ~= F_7^{d-k} be a linear quotient map with
kernel H.  For a union of H-cosets  X = pi^{-1}(S)  (S subset of G):

  X is independent in Cay(Z_7^d, B)
      <=>  (i)  H cap B = {0}                 (every single coset is independent)
      and  (ii) S is independent in Cay(G, F),
                F := pi(B) \\ {0} = pi({0,+-1}^d) \\ {0} .

Reason: for x,y in X, x-y in B implies pi(x)-pi(y) in F.  For x,y in two
*non-zero* coset classes c1 != c2, pi(x)-pi(y) = c1-c2 != 0, so conflict iff
c1-c2 in F.  For x,y in the same coset, x-y in H, so conflict iff
H cap B != {0}.

Exactness: everything here is integer arithmetic mod 7 (numpy int64 is used
only for exact small integers).  No floating point enters any decision.

Key exact criterion used for H cap B = {0}:
  Write A: F_7^d -> F_7^{d-k} for the matrix of pi.  Then
     H cap B = {0}  <=>  A is injective on the Boolean cube {0,1}^d
                    <=>  all 2^d subset sums of the columns of A are distinct
                    <=>  no nonzero c in {0,+-1}^d has A c = 0.
  (A collision Ax=Ay, x!=y gives c=x-y in {0,+-1}^d\\{0} in ker A; conversely
  a {0,+-1} relation splits into two disjoint subset sums that collide.)

  This in particular forces 2^d <= 7^{d-k}, i.e. k <= d - ceil(d log_7 2).

No floating point is used below except in display strings.
"""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

FIELD = 7

# --------------------------------------------------------------------------- #
# (a)  RREF over F_7 and the canonical quotient projection
# --------------------------------------------------------------------------- #


def _as_f7_row(row: Sequence[int]) -> list[int]:
    return [int(x) % FIELD for x in row]


def rref_f7(H_basis: Sequence[Sequence[int]], d: int | None = None
            ) -> dict:
    """Reduced row echelon form of the row space H <= F_7^d.

    Returns dict with rows (list of tuples), pivots (sorted column indices),
    rank, d.  Raises ValueError on shape mismatch.
    """
    rows = [_as_f7_row(r) for r in H_basis]
    if rows:
        d0 = len(rows[0])
        if d is None:
            d = d0
        if d0 != d:
            raise ValueError(f"row length {d0} != d={d}")
        if any(len(r) != d for r in rows):
            raise ValueError("ragged H_basis")
    else:
        if d is None:
            raise ValueError("d must be given when H_basis is empty")
    M = [r[:] for r in rows]
    nrows = len(M)
    pivots: list[int] = []
    r = 0
    for c in range(d):
        piv = None
        for i in range(r, nrows):
            if M[i][c] % FIELD:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c] % FIELD, FIELD - 2, FIELD)
        M[r] = [(x * inv) % FIELD for x in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] % FIELD:
                f = M[i][c] % FIELD
                M[i] = [(a - f * b) % FIELD for a, b in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
        if r == nrows:
            break
    R = [tuple(x) for x in M[:r]]
    return {"rows": R, "pivots": pivots, "rank": len(R), "d": int(d)}


def quotient_projection(H_basis: Sequence[Sequence[int]], d: int) -> dict:
    """Canonical quotient map pi : F_7^d -> F_7^{d-k} with kernel exactly H.

    Uses the RREF of H.  Let piv = pivots(H), free = complement.  The
    canonical representative of a coset is the unique vector with zeros in the
    pivot columns.  For x in F_7^d,

        pi(x)[free_idx] = x[free_idx] - sum_i x[piv_i] * RREF[i][free_idx] (mod 7)

    Returns dict with rref rows, pivots, free_cols, P (m x d list of lists of
    ints mod 7, m = d-k), and dim (k).
    """
    rr = rref_f7(H_basis, d)
    pivots = list(rr["pivots"])
    k = len(pivots)
    free = [c for c in range(d) if c not in set(pivots)]
    m = len(free)
    P = [[0] * d for _ in range(m)]
    for fi, f in enumerate(free):
        P[fi][f] = 1
        for i, p in enumerate(pivots):
            P[fi][p] = (-rr["rows"][i][f]) % FIELD
    # sanity: P * (row of H)^T == 0 mod 7
    for row in rr["rows"]:
        for fi in range(m):
            s = sum(P[fi][c] * row[c] for c in range(d)) % FIELD
            if s:
                raise AssertionError("projection does not annihilate H")
    return {"d": int(d), "k": k, "m": m, "pivots": pivots, "free_cols": free,
            "rref_rows": [list(r) for r in rr["rows"]], "P": P}


def matrix_from_H(H_basis: Sequence[Sequence[int]], d: int) -> list[list[int]]:
    """Return the m x d quotient projection matrix P for H (list of lists)."""
    return quotient_projection(H_basis, d)["P"]


def kernel_basis_f7(A: Sequence[Sequence[int]], d: int | None = None) -> list[list[int]]:
    """Basis of ker(A) <= F_7^d for A a matrix (m x d) over F_7.

    Returns a list of d-m independent integer row vectors (the k = d-m basis
    vectors of H).  Uses the RREF of A.
    """
    rows = [list(r) for r in A]
    if rows:
        d0 = len(rows[0])
        if d is None:
            d = d0
        if d0 != d:
            raise ValueError("A row length != d")
    else:
        if d is None:
            raise ValueError("d needed")
    rr = rref_f7(rows, d)
    pivots = rr["pivots"]
    rank = rr["rank"]
    free = [c for c in range(d) if c not in set(pivots)]
    basis = []
    for f in free:
        x = [0] * d
        x[f] = 1
        for i, p in enumerate(pivots):
            x[p] = (-rr["rows"][i][f]) % FIELD
        basis.append(x)
    # verify A x = 0
    for x in basis:
        for r in rows:
            if sum(int(a) * int(b) for a, b in zip(r, x)) % FIELD:
                raise AssertionError("kernel basis check failed")
    if len(basis) != d - rank:
        raise AssertionError("dimension formula failed")
    return basis


# --------------------------------------------------------------------------- #
# small helpers: base-7 encoding of quotient vectors
# --------------------------------------------------------------------------- #


def pow7(m: int) -> np.ndarray:
    return np.array([FIELD ** j for j in range(m)], dtype=np.int64)


def encode_vec(vec: Sequence[int]) -> int:
    """Encode a quotient vector in F_7^m as an int in [0, 7^m)."""
    v = 0
    for j, x in enumerate(vec):
        v += (int(x) % FIELD) * (FIELD ** j)
    return v


def decode_code(code: int, m: int) -> tuple[int, ...]:
    out = []
    c = int(code)
    for _ in range(m):
        out.append(c % FIELD)
        c //= FIELD
    if c:
        raise ValueError(f"code {code} out of range for m={m}")
    return tuple(out)


def encode_matrix(V: np.ndarray) -> np.ndarray:
    """V: (n, m) entries 0..6 -> base-7 codes (n,) int64."""
    m = V.shape[1]
    return V.astype(np.int64) @ pow7(m)


def decode_codes(codes: Sequence[int], m: int) -> np.ndarray:
    codes = np.asarray(codes, dtype=np.int64)
    V = np.empty((len(codes), m), dtype=np.int64)
    c = codes.copy()
    for j in range(m):
        V[:, j] = c % FIELD
        c //= FIELD
    return V


def project_vectors(P: Sequence[Sequence[int]], vectors: Sequence[Sequence[int]]
                    ) -> list[tuple[int, ...]]:
    """Apply pi (matrix P) to integer vectors, exact mod 7."""
    Pn = np.asarray(P, dtype=np.int64)
    V = np.asarray(vectors, dtype=np.int64) % FIELD
    if V.ndim == 1:
        V = V[None, :]
    S = (V @ Pn.T) % FIELD
    return [tuple(int(x) for x in row) for row in S]


# --------------------------------------------------------------------------- #
# (b)  Exact test H cap B = {0}
# --------------------------------------------------------------------------- #


def cube_items(d: int, chunk: int = 1 << 20):
    """Yield chunks (rows, d) int8 of all vectors in {-1,0,1}^d.

    Deterministic order: base-3 counter, digit 0->-1, 1->0, 2->+1, coordinate 0
    least significant.  Includes the zero vector.
    """
    n = 3 ** d
    for start in range(0, n, chunk):
        stop = min(n, start + chunk)
        idx = np.arange(start, stop, dtype=np.int64)
        C = np.empty((stop - start, d), dtype=np.int8)
        for j in range(d):
            C[:, j] = (idx % 3).astype(np.int8) - 1
            idx //= 3
        yield C


def find_B_in_H_mitm(H_basis: Sequence[Sequence[int]], d: int) -> dict:
    """Exact meet-in-the-middle decision: does H cap B contain a nonzero vector?

    B = {0,+-1}^d \\ {0}.  Uses the quotient matrix P.  Splits the d columns of
    P into a left half and a right half, enumerates the 3^h coefficient sums
    on each side (h <= 8 for d <= 16 -> <= 6561 entries), and looks for a
    collision.  Returns a witness b (in {-1,0,1}^d) whenever one exists.

    Cost O(3^{ceil(d/2)}) time and memory; exact.
    """
    qp = quotient_projection(H_basis, d)
    P = qp["P"]
    k = qp["k"]
    m = qp["m"]
    h1 = d // 2
    h2 = d - h1
    cols = [tuple(P[j][i] for j in range(m)) for i in range(d)]

    def add(a, b, sign=1):
        return tuple((a[j] + sign * b[j]) % FIELD for j in range(m))

    # left half
    left = {}
    for coeff in itertools.product((-1, 0, 1), repeat=h1):
        s = tuple([0] * m)
        for i, c in enumerate(coeff):
            if c:
                s = add(s, cols[i], c)
        if s not in left:  # keep one representative
            left[s] = coeff
    # right half
    for coeff in itertools.product((-1, 0, 1), repeat=h2):
        s = tuple([0] * m)
        for i, c in enumerate(coeff):
            if c:
                s = add(s, cols[h1 + i], c)
        target = tuple((-x) % FIELD for x in s)
        if target in left:
            lc = left[target]
            if any(lc) or any(coeff):
                b = list(lc) + list(coeff)
                # verify explicitly
                bb = np.array(b, dtype=np.int64)
                Pn = np.asarray(P, dtype=np.int64)
                if int(np.max(np.abs(bb))) <= 1 and np.any(bb != 0):
                    if not np.any((Pn @ bb) % FIELD):
                        return {"found": True, "witness_b": b}
    return {"found": False, "witness_b": None}


def enumerate_H(H_basis: Sequence[Sequence[int]], d: int,
                limit: int | None = None) -> np.ndarray:
    """Enumerate all 7^k vectors of H as an (7^k, d) int8 array (exact RREF basis).

    If limit is not None and 7^k > limit, raises ValueError.
    """
    rr = rref_f7(H_basis, d)
    k = rr["rank"]
    n = FIELD ** k
    if limit is not None and n > limit:
        raise ValueError(f"|H|={n} exceeds limit={limit}")
    basis = np.asarray(rr["rows"], dtype=np.int64).reshape(k, d)
    # iterate digits base 7
    idx = np.arange(n, dtype=np.int64)
    H = np.zeros((n, d), dtype=np.int64)
    for i in range(k):
        digit = (idx // (FIELD ** i)) % FIELD
        H += digit[:, None] * basis[i][None, :]
    return (H % FIELD).astype(np.int8)


def intersects_B_by_enumeration(H_basis: Sequence[Sequence[int]], d: int,
                               limit: int = 2_000_000) -> dict:
    """Brute-force H cap B by enumerating H (only when 7^k <= limit)."""
    rr = rref_f7(H_basis, d)
    k = rr["rank"]
    n = FIELD ** k
    if n > limit:
        return {"ok": None, "reason": f"|H|={n} > limit={limit}"}
    H = enumerate_H(H_basis, d).astype(np.int64)
    inB = np.all((H == 0) | (H == 1) | (H == 6), axis=1)
    nz = np.any(H != 0, axis=1)
    hits = np.nonzero(inB & nz)[0]
    return {"ok": len(hits) == 0, "n_tested": int(n), "n_nonzero_in_B": int(len(hits)),
            "witness": (H[int(hits[0])].astype(int).tolist() if len(hits) else None)}


def test_H_avoids_B(H_basis: Sequence[Sequence[int]], d: int,
                    cross_check_limit: int = 2_000_000) -> dict:
    """Exact combined test H cap B = {0}: MITM (all d) + enumeration cross-check."""
    mitm = find_B_in_H_mitm(H_basis, d)
    out = {"d": int(d), "avoids_B": not mitm["found"], "mitm": mitm,
           "method": "mitm"}
    rr = rref_f7(H_basis, d)
    out["k"] = rr["rank"]
    if FIELD ** rr["rank"] <= cross_check_limit:
        enum = intersects_B_by_enumeration(H_basis, d, limit=cross_check_limit)
        out["enumeration_cross_check"] = enum
        if enum.get("ok") is not None and enum["ok"] != out["avoids_B"]:
            raise AssertionError("MITM / enumeration disagree on H cap B")
    return out


# --------------------------------------------------------------------------- #
# (c)  F = pi(B) \\ {0}  (the connection set of the quotient Cayley graph)
# --------------------------------------------------------------------------- #


def build_connection_set(P: Sequence[Sequence[int]], d: int,
                         chunk: int = 1 << 20, verbose: bool = False
                         ) -> tuple[np.ndarray, int]:
    """Exact sorted unique codes of F = pi({0,+-1}^d) \\ {0}.

    Returns (F_codes sorted int64 array, m).  Uses exact int mod 7 arithmetic.
    Memory: one chunk of (chunk, m) plus the output codes.
    """
    Pn = np.asarray(P, dtype=np.int64)
    m = Pn.shape[0]
    w = pow7(m)
    parts = []
    n_total = 3 ** d
    for C in cube_items(d, chunk=chunk):
        C64 = C.astype(np.int64)
        S = (C64 @ Pn.T) % FIELD
        codes = S @ w
        codes = codes[codes != 0]
        if codes.size:
            parts.append(codes)
        if verbose:
            print(f"  cube chunk done ({len(parts)} parts)", flush=True)
    if not parts:
        return np.zeros(0, dtype=np.int64), m
    allc = np.unique(np.concatenate(parts))
    if verbose:
        print(f"  |F| = {len(allc)} (out of 7^{m}-1 = {7**m-1})", flush=True)
    return allc, m


def connection_set_from_H(H_basis: Sequence[Sequence[int]], d: int,
                          verbose: bool = False) -> dict:
    qp = quotient_projection(H_basis, d)
    F, m = build_connection_set(qp["P"], d, verbose=verbose)
    return {"d": int(d), "k": qp["k"], "m": m, "P": qp["P"],
            "pivots": qp["pivots"], "free_cols": qp["free_cols"],
            "F_codes": F, "F_size": int(len(F)),
            "G_size": FIELD ** m}


# --------------------------------------------------------------------------- #
# (d)  Exact independence check of a coset index set in Cay(G, F)
# --------------------------------------------------------------------------- #


def _F_membership_structures(F_codes: np.ndarray, m: int):
    """Return (kind, obj) for exact membership tests in F.

    If 7^m <= 40M use a boolean lookup table; otherwise a sorted array with
    np.searchsorted.
    """
    N = FIELD ** m
    if N <= 40_000_000:
        tab = np.zeros(N, dtype=bool)
        tab[F_codes] = True
        return "bool_table", tab
    return "sorted", np.asarray(F_codes, dtype=np.int64)


def _in_F(codes: np.ndarray, mem) -> np.ndarray:
    kind, obj = mem
    if kind == "bool_table":
        return obj[codes]
    idx = np.searchsorted(obj, codes)
    idx = np.clip(idx, 0, len(obj) - 1)
    return (obj[idx] == codes) & (idx < len(obj))


def verify_coset_independent(I_vectors_or_codes, F_codes: np.ndarray, m: int,
                             check_duplicates: bool = True,
                             cross_check: bool = True) -> dict:
    """Exact independence test of S subset of F_7^m in Cay(F_7^m, F).

    Methods:
      A. pairwise base-7 vectorised difference hash (exact), O(|S|^2 m) bit ops.
      B. for small |S|*|F|, translate-intersection scan (independent exact
         algorithm): for each f in F and each s in S, check s+f in S.

    Returns dict ok, n, max_conflicts etc.
    """
    F_codes = np.asarray(F_codes, dtype=np.int64)
    if isinstance(I_vectors_or_codes, np.ndarray) and \
            I_vectors_or_codes.ndim == 2:
        Iv = I_vectors_or_codes.astype(np.int64) % FIELD
        Ic = encode_matrix(Iv)
    else:
        items = list(I_vectors_or_codes)
        if not items:
            return {"ok": True, "n": 0, "method": "empty"}
        if isinstance(items[0], (tuple, list)):
            Iv = np.asarray(items, dtype=np.int64) % FIELD
            if Iv.shape[1] != m:
                raise ValueError("I vector length != m")
            Ic = encode_matrix(Iv)
        else:
            Ic = np.asarray(items, dtype=np.int64)
            Iv = decode_codes(Ic, m)
    if np.any((Iv < 0) | (Iv > 6)):
        return {"ok": False, "reason": "I entries outside F_7"}
    n = len(Ic)
    if n > FIELD ** m:
        return {"ok": False, "reason": "|I| > |G|"}
    uniq = np.unique(Ic)
    if check_duplicates and len(uniq) != n:
        return {"ok": False, "reason": "duplicate coset index", "n": n}
    if n <= 1:
        return {"ok": True, "n": n, "method": "trivial"}
    mem = _F_membership_structures(F_codes, m)
    # ---- Method A: pairwise difference hash ------------------------------
    conflicts = 0
    first = None
    for i in range(n - 1):
        D = (Iv[i + 1:] - Iv[i]) % FIELD
        dc = encode_matrix(D)
        bad = np.nonzero(_in_F(dc, mem))[0]
        if bad.size:
            conflicts += int(bad.size)
            if first is None:
                first = [i, i + 1 + int(bad[0])]
    out = {"ok": conflicts == 0, "n": n, "conflicts": conflicts,
           "method": "pairwise_base7_hash"}
    if first is not None:
        out["first_conflict"] = first
    # ---- Method B: translate-intersection scan (second exact algorithm) ---
    if cross_check and n * len(F_codes) <= 60_000_000:
        Fv = decode_codes(F_codes, m)
        Iset = set(int(x) for x in Ic)
        badB = 0
        for fv in Fv:
            # s + f mod 7 via codes using decoded vectors is slow; do digitwise
            pass
        # vectorised: chunk over F, compute (Iv + f) % 7 -> codes; test membership
        chunk = max(1, 2_000_000 // n)
        for st in range(0, len(F_codes), chunk):
            Fchunk = Fv[st:st + chunk]
            # (chunk, n, m) too large? chunk*n*m ints; bound ~2M*m
            for fv in Fchunk:
                Sc = encode_matrix((Iv + fv[None, :]) % FIELD)
                hits = np.isin(Sc, Ic).sum()
                if hits:
                    badB += int(hits)
        out["translate_scan_conflicts"] = badB
        out["translate_scan_ok"] = (badB == 0)
        if (badB == 0) != (conflicts == 0):
            raise AssertionError("two exact independence algorithms disagree")
    return out


def sample_connection_set(P, d, rng: np.random.Generator, n_samples: int
                          ) -> dict:
    """Heuristic estimate of |F| / densities by sampling cube vectors.

    NOT used for any certified claim; diagnostic only.
    """
    Pn = np.asarray(P, dtype=np.int64)
    m = Pn.shape[0]
    w = pow7(m)
    C = rng.integers(-1, 2, size=(n_samples, d), dtype=np.int64)
    S = (C @ Pn.T) % FIELD
    codes = S @ w
    nz = codes[codes != 0]
    return {"samples": int(n_samples), "nonzero_samples": int(len(nz)),
            "approx_miss_prob": (1.0 - len(np.unique(nz)) / max(1, 7 ** m))}


# --------------------------------------------------------------------------- #
# (e)  Expansion to explicit Z_7^d points
# --------------------------------------------------------------------------- #


def expand_cosets(H_basis: Sequence[Sequence[int]], d: int,
                  I_codes: Sequence[int], m: int | None = None) -> np.ndarray:
    """Expand coset index codes to explicit integer points in Z_7^d.

    The canonical representative of coset code c is the vector x with
    x[pivots] = 0 and x[free_cols] = c (in the free-column order of the RREF).
    The coset is x + H.  Returns (|I|*7^k, d) int8 array of all points.
    """
    qp = quotient_projection(H_basis, d)
    k = qp["k"]
    mm = qp["m"]
    if m is None:
        m = mm
    if m != mm:
        raise ValueError("m mismatch")
    pivots = qp["pivots"]
    free = qp["free_cols"]
    H = enumerate_H(H_basis, d)  # (7^k, d) int8
    Ic = np.asarray(I_codes, dtype=np.int64)
    if Ic.size == 0:
        return np.zeros((0, d), dtype=np.int8)
    Cv = decode_codes(Ic, mm)
    R = np.zeros((len(Ic), d), dtype=np.int64)
    for fi, f in enumerate(free):
        R[:, f] = Cv[:, fi]
    pts = (R[:, None, :] + H[None, :, :].astype(np.int64)) % FIELD
    return pts.reshape(-1, d).astype(np.int8)


def expand_cosets_from_vectors(H_basis: Sequence[Sequence[int]], d: int,
                              I_vectors: Sequence[Sequence[int]]
                              ) -> np.ndarray:
    qp = quotient_projection(H_basis, d)
    codes = [encode_vec(v) for v in I_vectors]
    return expand_cosets(H_basis, d, codes, qp["m"])


# --------------------------------------------------------------------------- #
# (f)  Compressed quotient certificate emission / verification
# --------------------------------------------------------------------------- #


def _sha256_json(obj) -> str:
    b = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(b).hexdigest()


def short_hash(x: np.ndarray) -> str:
    x = np.asarray(x)
    return hashlib.sha256(x.tobytes()).hexdigest()


def emit_quotient_certificate(
    H_basis: Sequence[Sequence[int]],
    d: int,
    coset_reps: Sequence[Sequence[int]],
    *,
    F_codes: np.ndarray | None = None,
    witness_id: str | None = None,
    source: dict | None = None,
    notes: str = "",
    out_path: str | Path | None = None,
) -> dict:
    """Build (and optionally write) a compressed quotient witness JSON.

    Fields: kind="discrete_z7_quotient_certificate", d, k, m, H_basis,
    rref, pivots, free_cols, coset_reps, M, F_size, F_sha256, ...
    """
    qp = quotient_projection(H_basis, d)
    d = int(d)
    k, m = qp["k"], qp["m"]
    avoid = test_H_avoids_B(H_basis, d)
    if not avoid["avoids_B"]:
        raise ValueError(f"H cap B != 0: witness {avoid['mitm']['witness_b']}")
    if F_codes is None:
        F_codes, _ = build_connection_set(qp["P"], d)
    reps = [[int(x) % FIELD for x in row] for row in coset_reps]
    for row in reps:
        if len(row) != m:
            raise ValueError("coset_reps entry length != m")
    indep = verify_coset_independent(reps, F_codes, m)
    if not indep["ok"]:
        raise ValueError(f"coset index set not independent: {indep}")
    M = len(reps) * (FIELD ** k)
    cert = {
        "kind": "discrete_z7_quotient_certificate",
        "witness_id": witness_id or f"pod2-w23-d{d}-k{k}-M{M}",
        "d": d,
        "k": k,
        "m": m,
        "H_basis": [[int(x) % FIELD for x in row] for row in H_basis],
        "rref_rows": qp["rref_rows"],
        "pivots": qp["pivots"],
        "free_cols": qp["free_cols"],
        "quotient_projection": qp["P"],
        "coset_reps": reps,
        "n_cosets": len(reps),
        "M": M,
        "claimed_M": M,
        "F_size": int(len(F_codes)),
        "F_sha256": short_hash(np.asarray(F_codes, dtype=np.int64)),
        "H_avoids_B": True,
        "coset_independent": True,
        "expansion": "python3 -B expand_certificate.py <this-file> [--out full.json]",
        "source": source or {"pod": "pod2_torus_highd", "agent": "lq-p2-w23",
                             "method": "exact H-coset quotient construction"},
        "notes": notes or "X = union over coset_reps c of (canonical rep(c) + H).",
    }
    cert["sha256_canonical"] = _sha256_json(
        {k2: v for k2, v in cert.items() if k2 != "sha256_canonical"})
    if out_path is not None:
        Path(out_path).write_text(json.dumps(cert, indent=1, sort_keys=True))
    return cert


def verify_quotient_certificate(cert: dict, do_independent_check: bool = True
                                ) -> dict:
    """Re-verify a compressed quotient certificate from its data alone."""
    out = {"ok": False, "kind": cert.get("kind")}
    if cert.get("kind") != "discrete_z7_quotient_certificate":
        out["reason"] = "wrong kind"
        return out
    d = int(cert["d"])
    H_basis = cert["H_basis"]
    qp = quotient_projection(H_basis, d)
    k, m = qp["k"], qp["m"]
    if k != cert.get("k") or m != cert.get("m"):
        out["reason"] = "k/m mismatch"
        return out
    av = find_B_in_H_mitm(H_basis, d)
    out["H_avoids_B"] = not av["found"]
    if av["found"]:
        out["reason"] = "H cap B nonzero"
        out["b_in_H_and_B"] = av["witness_b"]
        return out
    F_codes, _ = build_connection_set(qp["P"], d)
    out["F_size"] = int(len(F_codes))
    out["F_size_matches"] = (int(cert.get("F_size", -1)) == len(F_codes))
    out["F_sha256"] = short_hash(F_codes)
    out["F_sha256_matches"] = (cert.get("F_sha256") == out["F_sha256"])
    reps = cert["coset_reps"]
    indep = verify_coset_independent(reps, F_codes, m)
    out["coset_independent"] = indep["ok"]
    out["n_cosets"] = len(reps)
    M = len(reps) * (FIELD ** k)
    out["M"] = M
    out["M_matches"] = (M == int(cert.get("M", -1)))
    out["ok"] = bool(out["H_avoids_B"] and out["F_size_matches"]
                     and out["F_sha256_matches"] and out["coset_independent"]
                     and out["M_matches"])
    if do_independent_check:
        pts = expand_cosets(H_basis, d, [encode_vec(v) for v in reps], m)
        out["n_points_expanded"] = int(len(pts))
        # independent exact pair test on short differences is expensive for large
        # M; do it only when M is modest.
        if len(pts) <= 4000:
            import sys
            tools = str(Path(__file__).resolve().parents[2] / "tools")
            if tools not in sys.path:
                sys.path.insert(0, tools)
            from pod2_exact import verify_discrete  # type: ignore
            vd = verify_discrete([p.tolist() for p in pts], d)
            out["pod2_exact_verify"] = vd
            out["ok"] = out["ok"] and bool(vd.get("ok"))
    return out


# --------------------------------------------------------------------------- #
# small demo / self-test
# --------------------------------------------------------------------------- #


def _selftest() -> None:
    # d=2, H = span{(1,2)} ; should avoid B and F = pi(B)\{0}
    H = [[1, 2]]
    d = 2
    qp = quotient_projection(H, d)
    assert qp["k"] == 1 and qp["m"] == 1
    av = test_H_avoids_B(H, d)
    assert av["avoids_B"], av
    cs = connection_set_from_H(H, d)
    # pi: F_7^2 -> F_7 (1 dim). pi(e1), pi(e2). B has 8 nonzero vectors.
    print("d=2 H=span{(1,2)}: k", qp["k"], "m", qp["m"],
          "|F|", cs["F_size"], "F", cs["F_codes"].tolist())
    # H itself is independent: I = {0}
    cert = emit_quotient_certificate(H, d, [[0]], witness_id="selftest-d2")
    assert cert["M"] == 7
    vc = verify_quotient_certificate(cert)
    assert vc["ok"], vc
    # a bad H: span{(1,0)} has (1,0) in B
    bad = test_H_avoids_B([[1, 0]], d)
    assert not bad["avoids_B"]
    print("selftest OK; d=2 M=7 witness verified; bad subspace rejected")


if __name__ == "__main__":
    _selftest()
