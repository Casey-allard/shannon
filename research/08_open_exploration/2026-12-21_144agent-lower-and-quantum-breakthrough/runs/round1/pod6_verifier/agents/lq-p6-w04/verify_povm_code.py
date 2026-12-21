#!/usr/bin/env python3
"""verify_povm_code.py -- independent verifier for explicit finite-dimensional
zero-error POVM / Gram witnesses for entanglement-assisted codes on C7^2.

Target problem
--------------
C7^strong2 = C7 boxtimes C7: 49 vertices (x, y) in Z7 x Z7, vertex index
u = 7*x + y.  Two vertices are *confusable* iff they are equal or adjacent:
    u = (x, y) ~ v = (x', y')  <=>  d7(x, x') <= 1 and d7(y, y') <= 1,
where d7(a, b) = min((a-b) mod 7, (b-a) mod 7).
Each vertex has a closed confusable neighbourhood of size 9; there are 441
ordered confusable pairs and 196 undirected edges.

Exact CLMW condition (Cubitt-Leung-Matthews-Winter 2010; Li-Zuiddam 2018)
------------------------------------------------------------------------
A size-m entanglement-assisted zero-error code exists iff there are d >= 1,
a PSD operator rho on C^d with Tr(rho) = 1, and PSD operators beta_i^u
(i = 1..m, u in V) on C^d such that
    sum_u beta_i^u = rho                       for every message i,
    beta_i^u beta_j^v = 0                      for all i != j and all
                                               confusable (u, v).
Since the beta's are PSD, beta_i^u beta_j^v = 0 is equivalent to
Tr(beta_i^u beta_j^v) = 0.  (See CLMW_C7SQ_DERIVATION.md for the derivation
of all equivalent forms and the precise rank-deficient POVM subtlety.)

The verifier accepts three explicit representations (manifest schema
"w04-povm-witness-v1", see povm_manifest.schema.json):
  * frame_rank1   -- rank-one beta_i^u = w_i^u (w_i^u)^*; common frame rho.
  * psd_operators -- the beta_i^u themselves as D x D PSD matrices.
  * povm_effects  -- a state rho and POVMs {A_i^u}_u on C^D, with
                     beta_i^u = rho^{1/2} (A_i^u)^T rho^{1/2}.
Arrays live in .npz / .npy files and are pinned by per-file and per-array
sha256 plus declared shape/dtype.  Exact real-rational arithmetic is
supported ("arithmetic": "exact_rational"): numeric arrays are stored as
two int64 arrays *_num and *_den with positive denominators.  In exact mode
every equality, PSD check and rank check is performed over fractions.Fraction
and exact zero means zero (no floating tolerance enters).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      verify_povm_code.py --manifest <manifest.json> [--json report.json]
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      verify_povm_code.py --selftest

Exit code: 0 if the manifest verifies (PASS), 1 otherwise.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

VERIFIER_NAME = "w04-povm-verifier"
VERIFIER_VERSION = "1.0.0"
MANIFEST_VERSION = "w04-povm-witness-v1"
REPORT_VERSION = "w04-povm-report-v1"
HARD_TOL = 1e-12
RANK_RTOL = 1e-9
ZERO_NORM_FLOAT = 1e-14
ARITHMETICS = ("complex128", "float64", "exact_rational")
REPRESENTATIONS = ("frame_rank1", "psd_operators", "povm_effects")
LAYOUTS = ("dense", "sparse")
TOL_KEYS = ("psd_min_eig", "hermitian_max", "completeness_max",
            "trace_error_max", "gram_residual_max")
GRAPHS = ("C7", "C7_box_C7")


# ---------------------------------------------------------------------------
# errors
# ---------------------------------------------------------------------------

class ManifestError(Exception):
    """Malformed manifest or failed integrity condition."""


class VerificationError(ManifestError):
    """Content-level structural error (shape/semantics) that stops checks."""


# ---------------------------------------------------------------------------
# graph definitions (constructed here, never trusted from the manifest)
# ---------------------------------------------------------------------------

def _cyclic_dist(a: int, b: int, n: int = 7) -> int:
    d = (int(a) - int(b)) % n
    return d if d <= n - d else n - d


def build_graph(name: str):
    """Return (vertices, mask) with mask[u, v] True iff u,v are confusable."""
    if name == "C7":
        vertices = [(i,) for i in range(7)]
        mask = np.array([[(_cyclic_dist(u[0], v[0]) <= 1) for v in vertices]
                         for u in vertices], dtype=bool)
    elif name == "C7_box_C7":
        vertices = [(x, y) for x in range(7) for y in range(7)]
        mask = np.array([[(_cyclic_dist(u[0], v[0]) <= 1 and
                           _cyclic_dist(u[1], v[1]) <= 1) for v in vertices]
                         for u in vertices], dtype=bool)
    else:
        raise ManifestError("unknown graph name %r" % (name,))
    return vertices, mask


def mask_sha256(mask) -> str:
    """Canonical hash of the ordered confusable-pair list."""
    h = hashlib.sha256()
    h.update(b"w04-confusability-mask-v1\n")
    v = int(mask.shape[0])
    h.update(("V=%d\n" % v).encode("ascii"))
    for u in range(v):
        for w in range(v):
            if bool(mask[u, w]):
                h.update(("%d,%d\n" % (u, w)).encode("ascii"))
    return h.hexdigest()


def graph_summary(name: str) -> dict:
    vertices, mask = build_graph(name)
    v = len(vertices)
    row_sums = [int(mask[u].sum()) for u in range(v)]
    ordered = int(mask.sum())
    edges = (ordered - v) // 2
    return {
        "name": name,
        "num_vertices": v,
        "ordered_confusable_pairs": ordered,
        "undirected_edges": edges,
        "closed_neighborhood_size": row_sums[0] if len(set(row_sums)) == 1 else row_sums,
        "confusable_mask_sha256": mask_sha256(mask),
    }


# ---------------------------------------------------------------------------
# hashing helpers
# ---------------------------------------------------------------------------

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def sha256_array(arr) -> str:
    """sha256 of C-contiguous raw array bytes (dtype endianness as stored)."""
    a = np.ascontiguousarray(np.asarray(arr))
    return hashlib.sha256(a.tobytes(order="C")).hexdigest()


# ---------------------------------------------------------------------------
# JSON sanitising
# ---------------------------------------------------------------------------

def _jsonable(value):
    if isinstance(value, (np.floating, np.integer)):
        return _jsonable(value.item())
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, Fraction):
        return _fraction_to_json(value)
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        return value
    return value


def _fraction_to_json(x: Fraction):
    if x.denominator == 1:
        return int(x.numerator)
    return "%d/%d" % (x.numerator, x.denominator)


def _fraction_to_float(x: Fraction) -> float:
    try:
        return float(x)
    except OverflowError:
        return float("inf") if x > 0 else float("-inf")


# ---------------------------------------------------------------------------
# check collector
# ---------------------------------------------------------------------------

class CheckCollector:
    def __init__(self):
        self.checks = []
        self.metrics = {}
        self.tol = {}
        self.V = None
        self.mask = None
        self.graph_name = None
        self.graph_summary = None

    def add(self, name: str, passed: bool, detail: str = "") -> None:
        self.checks.append({"name": name, "pass": bool(passed), "detail": str(detail)})

    def metric(self, key: str, value) -> None:
        self.metrics[key] = _jsonable(value)

    @property
    def failed(self):
        return [c["name"] for c in self.checks if not c["pass"]]


# ---------------------------------------------------------------------------
# manifest / array loading
# ---------------------------------------------------------------------------

def _safe_relpath(base: Path, rel) -> Path:
    if not isinstance(rel, str) or rel == "" or Path(rel).is_absolute():
        raise ManifestError("invalid relative path %r" % (rel,))
    base_r = base.resolve()
    p = (base / rel).resolve()
    if p != base_r and base_r not in p.parents:
        raise ManifestError("path escapes manifest directory: %r" % (rel,))
    return p


def load_and_verify_arrays(manifest: dict, base: Path):
    """Load arrays after verifying file hashes, shape, dtype, array hashes.

    Returns (arrays, issues) where issues maps category -> list of messages.
    """
    issues = {k: [] for k in ("arrays_files", "arrays_load", "arrays_shape",
                              "arrays_dtype", "arrays_sha256")}
    arrays = {}
    files = manifest.get("files")
    specs = manifest.get("arrays")
    if not isinstance(files, dict) or not isinstance(specs, dict):
        issues["arrays_files"].append("manifest 'files' and 'arrays' must be JSON objects")
        return arrays, issues

    verified_paths = {}
    file_fmt = {}
    for rel, finfo in files.items():
        try:
            path = _safe_relpath(base, rel)
        except ManifestError as exc:
            issues["arrays_files"].append(str(exc))
            continue
        if not isinstance(finfo, dict):
            issues["arrays_files"].append("%s: file entry is not an object" % rel)
            continue
        fmt = finfo.get("format")
        suffix = path.suffix.lower()
        if fmt == "npz":
            if suffix != ".npz":
                issues["arrays_files"].append("%s: format npz but suffix %r" % (rel, suffix))
        elif fmt == "npy":
            if suffix != ".npy":
                issues["arrays_files"].append("%s: format npy but suffix %r" % (rel, suffix))
        else:
            issues["arrays_files"].append("%s: unsupported format %r" % (rel, fmt))
            continue
        if not path.is_file():
            issues["arrays_files"].append("%s: missing file" % rel)
            continue
        actual = sha256_file(path)
        if actual != finfo.get("sha256"):
            issues["arrays_files"].append("%s: file sha256 mismatch (actual %s)" % (rel, actual))
        if "nbytes" in finfo:
            try:
                if int(finfo["nbytes"]) != path.stat().st_size:
                    issues["arrays_files"].append("%s: nbytes mismatch" % rel)
            except (TypeError, ValueError):
                issues["arrays_files"].append("%s: invalid nbytes" % rel)
        verified_paths[rel] = path
        file_fmt[rel] = fmt

    for role, spec in specs.items():
        if not isinstance(spec, dict):
            issues["arrays_load"].append("%s: array spec is not an object" % role)
            continue
        rel = spec.get("file")
        key = spec.get("key")
        if rel not in verified_paths:
            issues["arrays_load"].append("%s: file %r is not declared/verified in 'files'" % (role, rel))
            continue
        path = verified_paths[rel]
        fmt = file_fmt[rel]
        try:
            if fmt == "npz":
                if not isinstance(key, str):
                    issues["arrays_load"].append("%s: npz array requires string key" % role)
                    continue
                with np.load(path, allow_pickle=False) as z:
                    if key not in z.files:
                        issues["arrays_load"].append("%s: key %r not present in %s" % (role, key, rel))
                        continue
                    arr = np.array(z[key], copy=True)
            else:
                if key is not None:
                    issues["arrays_load"].append("%s: npy array must not declare an npz key" % role)
                    continue
                arr = np.load(path, allow_pickle=False)
                if not isinstance(arr, np.ndarray):
                    issues["arrays_load"].append("%s: npy file did not yield an ndarray" % role)
                    continue
                arr = np.array(arr, copy=True)
        except Exception as exc:  # corrupt archive, pickled object, ...
            issues["arrays_load"].append("%s: cannot load (%s: %s)" % (role, type(exc).__name__, exc))
            continue

        declared_shape = spec.get("shape")
        try:
            declared_shape_t = tuple(int(x) for x in declared_shape)
        except Exception:
            issues["arrays_shape"].append("%s: invalid declared shape %r" % (role, declared_shape))
            declared_shape_t = None
        if declared_shape_t is not None and tuple(arr.shape) != declared_shape_t:
            issues["arrays_shape"].append(
                "%s: declared shape %s != stored shape %s" % (role, declared_shape_t, tuple(arr.shape)))
        if str(arr.dtype) != spec.get("dtype"):
            issues["arrays_dtype"].append(
                "%s: declared dtype %r != stored dtype %r" % (role, spec.get("dtype"), str(arr.dtype)))
        actual_sha = sha256_array(arr)
        if actual_sha != spec.get("sha256"):
            issues["arrays_sha256"].append("%s: array sha256 mismatch (actual %s)" % (role, actual_sha))
        arrays[role] = arr
    return arrays, issues


# ---------------------------------------------------------------------------
# manifest header validation
# ---------------------------------------------------------------------------

def _validate_header(manifest: dict, col: CheckCollector) -> bool:
    problems = []
    if manifest.get("manifest_version") != MANIFEST_VERSION:
        problems.append("manifest_version must be %r (got %r)"
                        % (MANIFEST_VERSION, manifest.get("manifest_version")))
    required = ("manifest_version", "witness_id", "graph", "representation", "m",
                "rank", "local_dimension", "layout", "arithmetic", "files", "arrays")
    for key in required:
        if key not in manifest:
            problems.append("missing required field %r" % key)
    if problems:
        col.add("manifest_structure", False, "; ".join(problems))
        return False
    col.add("manifest_structure", True, "required fields present; manifest_version ok")

    bad = []
    if not isinstance(manifest.get("witness_id"), str) or not manifest["witness_id"]:
        bad.append("witness_id must be a nonempty string")
    if manifest.get("representation") not in REPRESENTATIONS:
        bad.append("representation must be one of %r" % (REPRESENTATIONS,))
    if manifest.get("layout") not in LAYOUTS:
        bad.append("layout must be one of %r" % (LAYOUTS,))
    if manifest.get("arithmetic") not in ARITHMETICS:
        bad.append("arithmetic must be one of %r" % (ARITHMETICS,))
    for key in ("m", "rank", "local_dimension"):
        val = manifest.get(key)
        if not (isinstance(val, int) and not isinstance(val, bool) and val >= 1):
            bad.append("%s must be a positive integer (got %r)" % (key, val))
    m = manifest.get("m")
    rank = manifest.get("rank")
    d = manifest.get("local_dimension")
    if isinstance(m, int) and isinstance(rank, int) and isinstance(d, int):
        if rank > d:
            bad.append("rank %d exceeds local_dimension %d" % (rank, d))
    er = manifest.get("effects_rank")
    if er is not None and er not in ("one", "general"):
        bad.append("effects_rank must be 'one' or 'general' (got %r)" % (er,))
    if manifest.get("representation") == "frame_rank1" and er not in (None, "one"):
        bad.append("frame_rank1 vectors are rank-one by construction; effects_rank must be absent or 'one'")
    if bad:
        col.add("manifest_structure", False, "; ".join(bad))
        return False

    g = manifest.get("graph")
    if not isinstance(g, dict) or g.get("name") not in GRAPHS:
        col.add("graph_spec", False, "graph must be an object with name in %r" % (GRAPHS,))
        return False
    name = g["name"]
    _, mask = build_graph(name)
    gs = graph_summary(name)
    gp = []
    if g.get("num_vertices") != gs["num_vertices"]:
        gp.append("declared num_vertices %r != canonical %d" % (g.get("num_vertices"), gs["num_vertices"]))
    if g.get("confusable_mask_sha256") is not None:
        if g.get("confusable_mask_sha256") != gs["confusable_mask_sha256"]:
            gp.append("confusable_mask_sha256 mismatch")
    col.add("graph_spec", not gp, "; ".join(gp) if gp else
            "canonical %s mask: V=%d ordered=%d edges=%d" %
            (name, gs["num_vertices"], gs["ordered_confusable_pairs"], gs["undirected_edges"]))
    col.V = gs["num_vertices"]
    col.mask = mask
    col.graph_name = name
    col.graph_summary = gs
    col.metric("graph_invariants", gs)
    if gp:
        return False

    # tolerances: the verifier never accepts a tolerance looser than HARD_TOL
    declared = manifest.get("tolerances", {})
    tp = []
    if declared is None:
        declared = {}
    if not isinstance(declared, dict):
        tp.append("tolerances must be an object")
        declared = {}
    eff = {}
    for key in TOL_KEYS:
        val = HARD_TOL
        if key in declared:
            v = declared[key]
            if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v)) and float(v) > 0:
                val = float(v)
            else:
                tp.append("%s: invalid tolerance %r" % (key, v))
        eff[key] = min(val, HARD_TOL)
    col.add("tolerances", not tp, "; ".join(tp) if tp else
            "effective tolerance = min(declared, hard cap %g)" % HARD_TOL)
    col.tol = eff
    col.metric("tolerances_declared", declared)
    col.metric("tolerances_effective", eff)
    col.metric("tolerance_hard_cap", HARD_TOL)
    if tp:
        return False
    return True


# ---------------------------------------------------------------------------
# exact rational linear algebra (fractions.Fraction, nested lists)
# ---------------------------------------------------------------------------

def _F(x) -> Fraction:
    return x if isinstance(x, Fraction) else Fraction(int(x))


def _ez(n: int, m: int):
    z = Fraction(0)
    return [[z for _ in range(m)] for _ in range(n)]


def _eid(n: int):
    a = _ez(n, n)
    for i in range(n):
        a[i][i] = Fraction(1)
    return a


def _eadd(a, b):
    return [[a[i][j] + b[i][j] for j in range(len(a[0]))] for i in range(len(a))]


def _esub(a, b):
    return [[a[i][j] - b[i][j] for j in range(len(a[0]))] for i in range(len(a))]


def _emul(a, b):
    n = len(a)
    k = len(b)
    m = len(b[0]) if k else 0
    out = _ez(n, m)
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for t in range(k):
            ait = ai[t]
            if ait == 0:
                continue
            bt = b[t]
            for j in range(m):
                if bt[j] != 0:
                    oi[j] += ait * bt[j]
    return out


def _etr(a) -> Fraction:
    s = Fraction(0)
    for i in range(len(a)):
        s += a[i][i]
    return s


def _etranspose(a):
    n = len(a)
    m = len(a[0]) if n else 0
    return [[a[i][j] for i in range(n)] for j in range(m)]


def _esym_residual(a) -> Fraction:
    n = len(a)
    worst = Fraction(0)
    for i in range(n):
        for j in range(i + 1, n):
            d = abs(a[i][j] - a[j][i])
            if d > worst:
                worst = d
    return worst


def _emax_abs(a) -> Fraction:
    worst = Fraction(0)
    for row in a:
        for x in row:
            ax = abs(x)
            if ax > worst:
                worst = ax
    return worst


def _erank(a) -> int:
    """Exact rank over Q by Gaussian elimination."""
    if not a:
        return 0
    rows = len(a)
    cols = len(a[0])
    m = [row[:] for row in a]
    rank = 0
    for c in range(cols):
        piv = None
        for r in range(rank, rows):
            if m[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        pv = m[rank][c]
        for r in range(rank + 1, rows):
            if m[r][c] != 0:
                fac = m[r][c] / pv
                mr = m[r]
                mp = m[rank]
                for j in range(c, cols):
                    mr[j] -= fac * mp[j]
        rank += 1
        if rank == rows:
            break
    return rank


def _epsd_rank(a):
    """Exact PSD test and rank for a symmetric rational matrix.

    Symmetric congruence elimination: a pivot < 0 proves indefiniteness; a
    zero diagonal with a nonzero remaining row proves indefiniteness; a zero
    diagonal with zero remaining row contributes nothing to the rank.
    """
    n = len(a)
    m = [row[:] for row in a]
    rank = 0
    for k in range(n):
        p = m[k][k]
        if p < 0:
            return False, rank
        if p == 0:
            if any(m[k][j] != 0 for j in range(k + 1, n)):
                return False, rank
            continue
        rank += 1
        invp = Fraction(1, 1) / p
        rowk = m[k]
        for i in range(k + 1, n):
            mik = m[i][k]
            if mik == 0:
                continue
            factor = mik * invp
            mi = m[i]
            for j in range(k + 1, n):
                if rowk[j] != 0:
                    mi[j] -= factor * rowk[j]
        for i in range(k + 1, n):
            m[i][k] = Fraction(0)
            m[k][i] = Fraction(0)
    return True, rank


def _einverse(a):
    n = len(a)
    aug = [a[i][:] + [Fraction(1) if i == j else Fraction(0) for j in range(n)]
           for i in range(n)]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if aug[r][c] != 0:
                piv = r
                break
        if piv is None:
            raise VerificationError("singular rational matrix inside exact support computation")
        aug[c], aug[piv] = aug[piv], aug[c]
        pv = aug[c][c]
        aug[c] = [x / pv for x in aug[c]]
        for r in range(n):
            if r != c and aug[r][c] != 0:
                fac = aug[r][c]
                rowr = aug[r]
                rowc = aug[c]
                rowr[:] = [x - fac * y for x, y in zip(rowr, rowc)]
    return [row[n:] for row in aug]


def _esupport_projector(rho):
    """Exact orthogonal projector P onto range(rho) for symmetric rational rho.

    Uses independent columns B of rho: P = B (B^T B)^{-1} B^T.
    """
    n = len(rho)
    m = [row[:] for row in rho]
    pivcols = []
    row = 0
    for c in range(n):
        piv = None
        for r in range(row, n):
            if m[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        m[row], m[piv] = m[piv], m[row]
        pv = m[row][c]
        for r in range(row + 1, n):
            if m[r][c] != 0:
                fac = m[r][c] / pv
                mr = m[r]
                mp = m[row]
                for j in range(c, n):
                    mr[j] -= fac * mp[j]
        pivcols.append(c)
        row += 1
        if row == n:
            break
    r = len(pivcols)
    if r == 0:
        return [], _ez(n, n)
    b = [[rho[i][c] for c in pivcols] for i in range(n)]        # n x r
    bt = _etranspose(b)                                           # r x n
    g = _emul(bt, b)                                              # r x r
    ginv = _einverse(g)
    p = _emul(_emul(b, ginv), bt)                                 # n x n
    return pivcols, p


def _frac_from_num_den(num, den):
    if tuple(num.shape) != tuple(den.shape):
        raise VerificationError("numerator shape %s != denominator shape %s"
                                % (tuple(num.shape), tuple(den.shape)))
    if not (np.issubdtype(num.dtype, np.integer) and np.issubdtype(den.dtype, np.integer)):
        raise VerificationError("exact num/den arrays must have integer dtypes")

    def rec(n, d):
        if isinstance(n, list):
            return [rec(a, b) for a, b in zip(n, d)]
        if int(d) <= 0:
            raise VerificationError("exact rational denominator must be positive (got %d)" % int(d))
        return Fraction(int(n), int(d))

    return rec(num.tolist(), den.tolist())


def _num_den_arrays(arrays, base_role, expected_shape, what="array"):
    roles = (base_role + "_num", base_role + "_den")
    for role in roles:
        if role not in arrays:
            raise VerificationError("missing exact-rational array role %r" % role)
        if tuple(arrays[role].shape) != tuple(expected_shape):
            raise VerificationError("%s %s has shape %s, expected %s"
                                    % (role, what, tuple(arrays[role].shape), tuple(expected_shape)))
    return _frac_from_num_den(arrays[roles[0]], arrays[roles[1]])


# ---------------------------------------------------------------------------
# float linear algebra helpers
# ---------------------------------------------------------------------------

def _fmax_abs(a) -> float:
    if a is None or (hasattr(a, "size") and a.size == 0):
        return 0.0
    return float(np.max(np.abs(a)))


def _fherm_residual(a) -> float:
    return _fmax_abs(a - a.conj().T)


def _fpsd_info(a):
    """Return (min_eig, eigvals) for the Hermitian part of a."""
    h = (a + a.conj().T) / 2.0
    w = np.linalg.eigvalsh(h)
    return float(w[0]) if w.size else 0.0, w


def _frank(a, rtol: float = RANK_RTOL) -> int:
    if a.size == 0:
        return 0
    s = np.linalg.svd(a, compute_uv=False)
    if s.size == 0 or s[0] <= 0:
        return 0
    return int(np.sum(s > rtol * s[0]))


def _frank_from_eigs(w, rtol: float = RANK_RTOL) -> int:
    if w.size == 0:
        return 0
    mx = float(np.max(np.abs(w)))
    if mx <= 0:
        return 0
    return int(np.sum(np.abs(w) > rtol * mx))


# ---------------------------------------------------------------------------
# sparse site index validation
# ---------------------------------------------------------------------------

def _index_arrays(arrays, col: CheckCollector, m: int, k_expected=None):
    msgs = arrays.get("messages")
    verts = arrays.get("vertices")
    if msgs is None or verts is None:
        raise VerificationError("sparse layout requires arrays 'messages' and 'vertices'")
    if msgs.ndim != 1 or verts.ndim != 1 or msgs.shape != verts.shape:
        raise VerificationError("sparse index arrays must be 1-D with equal length (got %s, %s)"
                                % (tuple(msgs.shape), tuple(verts.shape)))
    if not (np.issubdtype(msgs.dtype, np.integer) and np.issubdtype(verts.dtype, np.integer)):
        raise VerificationError("sparse index arrays must have integer dtypes")
    k = int(msgs.size)
    if k_expected is not None and k != k_expected:
        raise VerificationError("sparse site count %d != expected %d" % (k, k_expected))
    if k > m * col.V:
        raise VerificationError("sparse site count %d exceeds m*V=%d" % (k, m * col.V))
    ml = [int(x) for x in msgs.tolist()]
    vl = [int(x) for x in verts.tolist()]
    seen = set()
    for i, u in zip(ml, vl):
        if i < 0 or i >= m or u < 0 or u >= col.V:
            raise VerificationError("sparse site index out of range: (message=%d, vertex=%d)" % (i, u))
        if (i, u) in seen:
            raise VerificationError("duplicate sparse site (message=%d, vertex=%d)" % (i, u))
        seen.add((i, u))
    return ml, vl


# ===========================================================================
# representation 1: frame_rank1  (rank-one beta_i^u = w w^*)
# ===========================================================================

def _verify_frame(manifest: dict, arrays: dict, col: CheckCollector) -> None:
    m = manifest["m"]
    rank = manifest["rank"]
    d = manifest["local_dimension"]
    layout = manifest["layout"]
    arith = manifest["arithmetic"]
    v = col.V
    tol = col.tol
    col.metric("representation", "frame_rank1")
    col.metric("m", m)
    col.metric("declared_rank", rank)
    col.metric("local_dimension", d)
    col.metric("arithmetic", arith)
    col.metric("layout", layout)

    if d != rank:
        col.add("structure", False,
                "frame_rank1 vectors live in C^rank; canonical support form requires "
                "local_dimension == rank (got D=%d, rank=%d)" % (d, rank))
        return
    if layout == "dense":
        expected_shape = (m, v, rank)
        vec_roles = ["vectors"]
    else:
        expected_shape = None
        vec_roles = ["vectors"]

    exact = arith == "exact_rational"
    if exact:
        num_role, den_role = "vectors_num", "vectors_den"
        for role in (num_role, den_role):
            if role not in arrays:
                raise VerificationError("missing exact-rational array role %r" % role)
        if layout == "dense":
            shp = tuple(arrays[num_role].shape)
            if shp != expected_shape or tuple(arrays[den_role].shape) != expected_shape:
                raise VerificationError("dense vectors exact arrays have shapes %s/%s, expected %s"
                                        % (shp, tuple(arrays[den_role].shape), expected_shape))
            w = _frac_from_num_den(arrays[num_role], arrays[den_role])
            nz = []
            for i in range(m):
                s = set()
                for u in range(v):
                    if any(x != 0 for x in w[i][u]):
                        s.add(u)
                nz.append(s)
        else:
            if "messages" not in arrays or "vertices" not in arrays:
                raise VerificationError("sparse layout requires arrays 'messages' and 'vertices'")
            ml, vl = _index_arrays(arrays, col, m)
            k = len(ml)
            shp = (k, rank)
            if tuple(arrays[num_role].shape) != shp or tuple(arrays[den_role].shape) != shp:
                raise VerificationError("sparse exact vectors have shapes %s/%s, expected %s"
                                        % (tuple(arrays[num_role].shape), tuple(arrays[den_role].shape), shp))
            rows = _frac_from_num_den(arrays[num_role], arrays[den_role])
            zero = [Fraction(0)] * rank
            w = [[zero[:] for _ in range(v)] for _ in range(m)]
            nz = [set() for _ in range(m)]
            for t in range(k):
                i = ml[t]
                u = vl[t]
                w[i][u] = rows[t]
                if any(x != 0 for x in rows[t]):
                    nz[i].add(u)
    else:
        role = "vectors"
        if role not in arrays:
            raise VerificationError("missing array role %r" % role)
        want_dtype = np.complex128 if arith == "complex128" else np.float64
        if layout == "dense":
            if tuple(arrays[role].shape) != expected_shape:
                raise VerificationError("dense vectors have shape %s, expected %s"
                                        % (tuple(arrays[role].shape), expected_shape))
            if arrays[role].dtype != want_dtype:
                raise VerificationError("vectors dtype %s does not match arithmetic %r"
                                        % (arrays[role].dtype, arith))
            w = np.asarray(arrays[role], dtype=want_dtype)
        else:
            if "messages" not in arrays or "vertices" not in arrays:
                raise VerificationError("sparse layout requires arrays 'messages' and 'vertices'")
            ml, vl = _index_arrays(arrays, col, m)
            k = len(ml)
            if tuple(arrays[role].shape) != (k, rank):
                raise VerificationError("sparse vectors have shape %s, expected %s"
                                        % (tuple(arrays[role].shape), (k, rank)))
            if arrays[role].dtype != want_dtype:
                raise VerificationError("vectors dtype %s does not match arithmetic %r"
                                        % (arrays[role].dtype, arith))
            rows = np.asarray(arrays[role], dtype=want_dtype)
            w = np.zeros((m, v, rank), dtype=want_dtype)
            for t in range(k):
                w[ml[t], vl[t], :] = rows[t]
        nz = []
        for i in range(m):
            s = set()
            for u in range(v):
                if np.any(w[i, u] != 0):
                    s.add(u)
            nz.append(s)
    nz_count = [len(s) for s in nz]

    col.metric("vectors_nonzero_per_message_min", min(nz_count) if nz_count else 0)
    col.metric("vectors_nonzero_per_message_max", max(nz_count) if nz_count else 0)
    mask = col.mask
    expected_gram_entries = (m * (m - 1) // 2) * int(mask.sum())
    col.metric("gram_entries_constrained_expected", expected_gram_entries)

    if exact:
        _verify_frame_exact(manifest, col, w, nz, nz_count, rank, m, v, mask)
    else:
        _verify_frame_float(manifest, col, w, nz, nz_count, rank, m, v, mask, arith)


def _verify_frame_exact(manifest, col, w, nz, nz_count, rank, m, v, mask):
    expected_gram_entries = (m * (m - 1) // 2) * int(mask.sum())
    rho_list = []
    for i in range(m):
        rho = _ez(rank, rank)
        for u in range(v):
            vec = w[i][u]
            if not any(x != 0 for x in vec):
                continue
            for a in range(rank):
                va = vec[a]
                if va == 0:
                    continue
                for b in range(rank):
                    vb = vec[b]
                    if vb != 0:
                        rho[a][b] += va * vb
        rho_list.append(rho)
    rho0 = rho_list[0]

    sym_worst = max((_esym_residual(r) for r in rho_list), default=Fraction(0))
    col.add("hermitian", sym_worst == 0,
            "frame sums are real symmetric (max asymmetry %s)" % _fraction_to_json(sym_worst))

    psd_ok = True
    psd_detail = []
    for r in rho_list:
        ok, rk = _epsd_rank(r)
        if not ok:
            psd_ok = False
            psd_detail.append("non-PSD frame sum")
    col.add("psd", psd_ok, "all frame sums exactly PSD" if psd_ok else "; ".join(psd_detail))

    eq_ok = all(rho_list[i] == rho0 for i in range(1, m))
    max_eq = Fraction(0)
    for i in range(1, m):
        for a in range(rank):
            for b in range(rank):
                d = abs(rho_list[i][a][b] - rho0[a][b])
                if d > max_eq:
                    max_eq = d
    col.add("completeness", eq_ok,
            "all message frame sums equal rho exactly" if eq_ok else
            "message frame sums differ exactly (max entry diff %s)" % _fraction_to_json(max_eq))
    col.metric("completeness_residual_max_abs", 0.0 if eq_ok else _fraction_to_float(max_eq))
    col.metric("completeness_exact_equal", bool(eq_ok))

    tr = _etr(rho0)
    col.add("trace_normalization", tr == 1, "Tr(rho) = %s (exact)" % _fraction_to_json(tr))
    col.metric("trace_error", 0.0 if tr == 1 else abs(_fraction_to_float(tr - 1)))
    col.metric("trace_exact", _fraction_to_json(tr))

    actual_rank = _erank(rho0)
    col.add("rank_declared", actual_rank == rank,
            "exact rank(rho0)=%d, declared rank=%d" % (actual_rank, rank))
    col.metric("computed_rank", actual_rank)

    min_nz = min(nz_count) if nz_count else 0
    col.add("rank_attainment", min_nz >= rank,
            "min nonzero frame vectors per message=%d, declared rank=%d" % (min_nz, rank))
    col.add("rank_one_consistency", True,
            "frame_rank1: every beta_i^u = w w^* is exactly PSD of rank <= 1 by construction")
    col.metric("effect_rank_max", 1)

    worst = Fraction(0)
    sumsq = Fraction(0)
    product_nonzero = 0
    checked_nonzero = 0
    worst_site = None
    for i in range(m):
        for j in range(i + 1, m):
            for u in nz[i]:
                for wv in nz[j]:
                    if not bool(mask[u, wv]):
                        continue
                    checked_nonzero += 1
                    inner = Fraction(0)
                    wi = w[i][u]
                    wj = w[j][wv]
                    for a in range(rank):
                        if wi[a] != 0 and wj[a] != 0:
                            inner += wi[a] * wj[a]
                    if inner != 0:
                        product_nonzero += 1
                        ainv = abs(inner)
                        if ainv > worst:
                            worst = ainv
                            worst_site = (i, u, j, wv)
                        sumsq += inner * inner
    col.metric("gram_max_abs", 0.0 if worst == 0 else _fraction_to_float(worst))
    col.metric("gram_exact_zero", bool(worst == 0))
    col.metric("gram_nonzero_entries", product_nonzero)
    col.metric("gram_entries_with_nonzero_frames_checked", checked_nonzero)
    col.metric("gram_squared_sum", 0.0 if sumsq == 0 else _fraction_to_float(sumsq))
    col.metric("gram_frobenius", 0.0 if sumsq == 0 else math.sqrt(_fraction_to_float(sumsq)))
    col.metric("gram_Fo_prior_definition", 0.0 if sumsq == 0 else 2.0 * _fraction_to_float(sumsq))
    col.metric("gram_residual_definition",
               "max_{i<j, confusable (u,v)} |(w_i^u)^* w_j^v| (frame-vector Gram entries)")
    detail = ("all %d constrained Gram entries are exactly zero" % expected_gram_entries
              if worst == 0 else
              "nonzero confusable Gram entry at (i,u,j,v)=%s with value %s"
              % (worst_site, _fraction_to_json(worst)))
    col.add("gram_orthogonality", worst == 0, detail)


def _verify_frame_float(manifest, col, w, nz, nz_count, rank, m, v, mask, arith):
    tol = col.tol
    rho_list = [np.einsum("ua,ub->ab", w[i], w[i].conj()) for i in range(m)]
    rho0 = rho_list[0]

    herm_worst = max((_fherm_residual(r) for r in rho_list), default=0.0)
    col.add("hermitian", herm_worst <= tol["hermitian_max"],
            "max Hermitian residual of message frame sums = %.6g (tol %.3g)"
            % (herm_worst, tol["hermitian_max"]))
    col.metric("hermitian_max_residual", herm_worst)

    min_eig = float("inf")
    for r in rho_list:
        e, _w = _fpsd_info(r)
        min_eig = min(min_eig, e)
    if not np.isfinite(min_eig):
        min_eig = 0.0
    col.add("psd", min_eig >= -tol["psd_min_eig"],
            "minimum eigenvalue over message frame sums = %.6g (tol %.3g)"
            % (min_eig, tol["psd_min_eig"]))
    col.metric("psd_min_eig", min_eig)

    diff = [rho_list[i] - rho0 for i in range(1, m)]
    max_eq = max((_fmax_abs(d) for d in diff), default=0.0)
    fro_eq = max((float(np.linalg.norm(d)) for d in diff), default=0.0)
    col.add("completeness", max_eq <= tol["completeness_max"],
            "max entry |sum_u beta_i^u - sum_u beta_0^u| = %.6g, max Frobenius = %.6g (tol %.3g)"
            % (max_eq, fro_eq, tol["completeness_max"]))
    col.metric("completeness_residual_max_abs", max_eq)
    col.metric("completeness_residual_frobenius", fro_eq)
    col.metric("completeness_exact_equal", bool(max_eq == 0.0))

    tr0 = complex(np.trace(rho0))
    trace_err = abs(tr0 - 1.0)
    trace_errs = [abs(complex(np.trace(r)) - 1.0) for r in rho_list]
    col.add("trace_normalization", trace_err <= tol["trace_error_max"],
            "|Tr(rho0) - 1| = %.6g; max over messages = %.6g (tol %.3g)"
            % (trace_err, max(trace_errs), tol["trace_error_max"]))
    col.metric("trace_error", trace_err)
    col.metric("trace_error_max_over_messages", max(trace_errs))

    h0 = (rho0 + rho0.conj().T) / 2.0
    w0 = np.linalg.eigvalsh(h0)
    actual_rank = _frank_from_eigs(w0)
    col.add("rank_declared", actual_rank == rank,
            "numeric rank(rho0)=%d (rtol %.1e), declared rank=%d" % (actual_rank, RANK_RTOL, rank))
    col.metric("computed_rank", actual_rank)

    nz_norm = 0
    min_count = None
    for i in range(m):
        cnt = 0
        for u in range(v):
            if float(np.linalg.norm(w[i, u])) > ZERO_NORM_FLOAT:
                cnt += 1
        if min_count is None or cnt < min_count:
            min_count = cnt
    min_count = int(min_count or 0)
    col.add("rank_attainment", min_count >= rank,
            "min nonzero frame vectors per message (norm>%.0e)=%d, declared rank=%d"
            % (ZERO_NORM_FLOAT, min_count, rank))
    col.add("rank_one_consistency", True,
            "frame_rank1: every beta_i^u = w w^* is PSD of numerical rank <= 1 by construction")
    col.metric("effect_rank_max", 1)

    max_abs = 0.0
    sumsq = 0.0
    checked = 0
    worst_site = None
    zero = np.zeros((v, v), dtype=w.dtype)
    for i in range(m):
        for j in range(i + 1, m):
            c = w[i].conj() @ w[j].T          # c[u,v] = (w_i^u)^* w_j^v
            cm = np.where(mask, c, zero)
            if cm.size == 0:
                continue
            mabs = float(np.max(np.abs(cm))) if cm.size else 0.0
            if mabs > max_abs:
                max_abs = mabs
                idx = np.unravel_index(int(np.argmax(np.abs(cm))), cm.shape)
                worst_site = (i, int(idx[0]), j, int(idx[1]))
            sumsq += float(np.sum(np.abs(cm) ** 2))
            checked += int(mask.sum())
    fro = math.sqrt(sumsq)
    col.add("gram_orthogonality", max_abs < tol["gram_residual_max"],
            "max constrained |(w_i^u)^* w_j^v| = %.6g, Frobenius = %.6g, squared sum = %.6g "
            "(required < %.3g)" % (max_abs, fro, sumsq, tol["gram_residual_max"]))
    col.metric("gram_max_abs", max_abs)
    col.metric("gram_frobenius", fro)
    col.metric("gram_squared_sum", sumsq)
    col.metric("gram_Fo_prior_definition", 2.0 * sumsq)
    col.metric("gram_entries_checked", checked)
    col.metric("gram_entries_constrained_expected", (m * (m - 1) // 2) * int(mask.sum()))
    col.metric("gram_residual_definition",
               "max_{i<j, confusable (u,v)} |(w_i^u)^* w_j^v| (frame-vector Gram entries)")
    if worst_site is not None:
        col.metric("gram_worst_site", list(worst_site))


# ===========================================================================
# representation 2: psd_operators  (beta_i^u as explicit PSD matrices)
# ===========================================================================

def _verify_operators(manifest: dict, arrays: dict, col: CheckCollector) -> None:
    m = manifest["m"]
    rank = manifest["rank"]
    d = manifest["local_dimension"]
    layout = manifest["layout"]
    arith = manifest["arithmetic"]
    effects_rank = manifest.get("effects_rank", "general")
    v = col.V
    tol = col.tol
    col.metric("representation", "psd_operators")
    col.metric("m", m)
    col.metric("declared_rank", rank)
    col.metric("local_dimension", d)
    col.metric("arithmetic", arith)
    col.metric("layout", layout)
    col.metric("effects_rank", effects_rank)

    exact = arith == "exact_rational"
    if layout == "dense":
        expected_shape = (m, v, d, d)
        if exact:
            ops = _num_den_arrays(arrays, "operators", expected_shape, "operators")
        else:
            role = "operators"
            if role not in arrays:
                raise VerificationError("missing array role %r" % role)
            want = np.complex128 if arith == "complex128" else np.float64
            if tuple(arrays[role].shape) != expected_shape:
                raise VerificationError("dense operators have shape %s, expected %s"
                                        % (tuple(arrays[role].shape), expected_shape))
            if arrays[role].dtype != want:
                raise VerificationError("operators dtype %s does not match arithmetic %r"
                                        % (arrays[role].dtype, arith))
            ops = np.asarray(arrays[role], dtype=want)
    else:
        if "messages" not in arrays or "vertices" not in arrays:
            raise VerificationError("sparse layout requires arrays 'messages' and 'vertices'")
        ml, vl = _index_arrays(arrays, col, m)
        k = len(ml)
        if exact:
            rows = _num_den_arrays(arrays, "operators", (k, d, d), "operators")
            zero = _ez(d, d)
            ops = [[zero[:] for _ in range(v)] for _ in range(m)]
            for t in range(k):
                ops[ml[t]][vl[t]] = rows[t]
        else:
            role = "operators"
            if role not in arrays:
                raise VerificationError("missing array role %r" % role)
            want = np.complex128 if arith == "complex128" else np.float64
            if tuple(arrays[role].shape) != (k, d, d):
                raise VerificationError("sparse operators have shape %s, expected %s"
                                        % (tuple(arrays[role].shape), (k, d, d)))
            if arrays[role].dtype != want:
                raise VerificationError("operators dtype %s does not match arithmetic %r"
                                        % (arrays[role].dtype, arith))
            rows = np.asarray(arrays[role], dtype=want)
            ops = np.zeros((m, v, d, d), dtype=want)
            for t in range(k):
                ops[ml[t], vl[t], :, :] = rows[t]

    if exact:
        _verify_operators_exact(manifest, col, ops, rank, d, m, v, col.mask, effects_rank)
    else:
        _verify_operators_float(manifest, col, ops, rank, d, m, v, col.mask, effects_rank)


def _verify_operators_exact(manifest, col, ops, rank, d, m, v, mask, effects_rank):
    zero = _ez(d, d)
    sym_worst = Fraction(0)
    psd_ok = True
    psd_bad = 0
    ranks = {}
    nz_ops = []
    for i in range(m):
        for u in range(v):
            op = ops[i][u]
            if all(x == 0 for row in op for x in row):
                continue
            s = _esym_residual(op)
            if s > sym_worst:
                sym_worst = s
            ok, rk = _epsd_rank(op)
            if not ok:
                psd_ok = False
                psd_bad += 1
            ranks[(i, u)] = _erank(op)
            nz_ops.append((i, u))
    # recompute clean nonzero lists per message
    nz = []
    for i in range(m):
        s = []
        for u in range(v):
            op = ops[i][u]
            if not all(x == 0 for row in op for x in row):
                s.append(u)
        nz.append(s)
    col.add("hermitian", sym_worst == 0,
            "all beta_i^u are real symmetric (max asymmetry %s)" % _fraction_to_json(sym_worst))
    col.metric("hermitian_max_residual", 0.0 if sym_worst == 0 else _fraction_to_float(sym_worst))
    col.add("psd", psd_ok, "all beta_i^u are exactly PSD" if psd_ok else
            "%d beta_i^u are not PSD" % psd_bad)

    sums = []
    for i in range(m):
        s = _ez(d, d)
        for u in range(v):
            s = _eadd(s, ops[i][u])
        sums.append(s)
    rho0 = sums[0]
    max_eq = Fraction(0)
    for i in range(1, m):
        for a in range(d):
            for b in range(d):
                diff = abs(sums[i][a][b] - rho0[a][b])
                if diff > max_eq:
                    max_eq = diff
    eq_ok = max_eq == 0
    col.add("completeness", eq_ok,
            "all message sums sum_u beta_i^u equal rho exactly" if eq_ok else
            "message sums differ (max entry diff %s)" % _fraction_to_json(max_eq))
    col.metric("completeness_residual_max_abs", 0.0 if eq_ok else _fraction_to_float(max_eq))
    col.metric("completeness_exact_equal", bool(eq_ok))

    tr = _etr(rho0)
    col.add("trace_normalization", tr == 1, "Tr(rho) = %s (exact)" % _fraction_to_json(tr))
    col.metric("trace_error", 0.0 if tr == 1 else abs(_fraction_to_float(tr - 1)))
    col.metric("trace_exact", _fraction_to_json(tr))

    actual_rank = _erank(rho0)
    col.add("rank_declared", actual_rank == rank,
            "exact rank(rho)=%d, declared rank=%d" % (actual_rank, rank))
    col.metric("computed_rank", actual_rank)

    max_op_rank = 0
    bad_rank_one = 0
    bad_general_rank = 0
    for (i, u) in nz_ops:
        rk = ranks[(i, u)]
        max_op_rank = max(max_op_rank, rk)
        if effects_rank == "one":
            if rk > 1:
                bad_rank_one += 1
        else:
            if rk > actual_rank:
                bad_general_rank += 1
    if effects_rank == "one":
        col.add("rank_one_consistency", bad_rank_one == 0,
                "max rank(beta_i^u)=%d; declared effects_rank='one'" % max_op_rank)
    else:
        col.add("rank_one_consistency", bad_general_rank == 0,
                "effects_rank='general'; max rank(beta_i^u)=%d, rank(rho)=%d; all rank(beta)<=rank(rho)"
                % (max_op_rank, actual_rank))
    col.metric("effect_rank_max", max_op_rank)
    if effects_rank == "one":
        min_nz = min((len(s) for s in nz), default=0)
        col.add("rank_attainment", min_nz >= rank,
                "min nonzero beta_i^u per message=%d, declared rank=%d" % (min_nz, rank))
    else:
        col.add("rank_attainment", True, "effects_rank='general': rank-attainment count not applicable")

    worst_trace = Fraction(0)
    worst_entry = Fraction(0)
    sumsq = Fraction(0)
    product_nonzero = 0
    checked = 0
    worst_site = None
    for i in range(m):
        for j in range(i + 1, m):
            for u in nz[i]:
                for wv in nz[j]:
                    if not bool(mask[u, wv]):
                        continue
                    checked += 1
                    x = _emul(ops[i][u], ops[j][wv])
                    if any(val != 0 for row in x for val in row):
                        product_nonzero += 1
                        tr = abs(_etr(x))
                        me = _emax_abs(x)
                        if tr > worst_trace:
                            worst_trace = tr
                            worst_site = (i, u, j, wv)
                        if me > worst_entry:
                            worst_entry = me
                        sumsq += tr * tr
    gram_ok = worst_trace == 0 and product_nonzero == 0
    col.add("gram_orthogonality", gram_ok,
            "all constrained products beta_i^u beta_j^v are exactly zero" if gram_ok else
            "nonzero product at (i,u,j,v)=%s; max |Tr|=%s, max |entry|=%s"
            % (worst_site, _fraction_to_json(worst_trace), _fraction_to_json(worst_entry)))
    col.metric("gram_max_abs", 0.0 if worst_trace == 0 else _fraction_to_float(worst_trace))
    col.metric("gram_exact_zero", bool(gram_ok))
    col.metric("gram_nonzero_entries", product_nonzero)
    col.metric("gram_product_max_abs_entry", 0.0 if worst_entry == 0 else _fraction_to_float(worst_entry))
    col.metric("gram_entries_with_nonzero_ops_checked", checked)
    col.metric("gram_squared_sum", 0.0 if sumsq == 0 else _fraction_to_float(sumsq))
    col.metric("gram_frobenius", 0.0 if sumsq == 0 else math.sqrt(_fraction_to_float(sumsq)))
    col.metric("gram_Fo_prior_definition", 0.0 if sumsq == 0 else 2.0 * _fraction_to_float(sumsq))
    col.metric("gram_residual_definition",
               "max_{i<j, confusable (u,v)} |Tr(beta_i^u beta_j^v)| and product beta_i^u beta_j^v = 0 (exact mode: both exactly zero)")
    col.metric("gram_entries_constrained_expected", (m * (m - 1) // 2) * int(mask.sum()))


def _verify_operators_float(manifest, col, ops, rank, d, m, v, mask, effects_rank):
    tol = col.tol
    herm_worst = 0.0
    min_eig = float("inf")
    ranks = {}
    nz = []
    for i in range(m):
        s = []
        for u in range(v):
            op = ops[i, u]
            if not np.any(op != 0):
                continue
            s.append(u)
            h = _fherm_residual(op)
            if h > herm_worst:
                herm_worst = h
            e, _w = _fpsd_info(op)
            if e < min_eig:
                min_eig = e
            ranks[(i, u)] = _frank(op)
        nz.append(s)
    if not np.isfinite(min_eig):
        min_eig = 0.0
    col.add("hermitian", herm_worst <= tol["hermitian_max"],
            "max Hermitian residual over beta_i^u = %.6g (tol %.3g)" % (herm_worst, tol["hermitian_max"]))
    col.metric("hermitian_max_residual", herm_worst)
    col.add("psd", min_eig >= -tol["psd_min_eig"],
            "minimum eigenvalue over beta_i^u = %.6g (tol %.3g)" % (min_eig, tol["psd_min_eig"]))
    col.metric("psd_min_eig", min_eig)

    sums = np.zeros((m, d, d), dtype=ops.dtype)
    for i in range(m):
        for u in range(v):
            sums[i] += ops[i, u]
    rho0 = sums[0]
    diff = sums[1:] - rho0[None, :, :] if m > 1 else np.zeros((0, d, d))
    max_eq = _fmax_abs(diff) if m > 1 else 0.0
    fro_eq = float(np.max(np.linalg.norm(diff, axis=(1, 2)))) if m > 1 else 0.0
    col.add("completeness", max_eq <= tol["completeness_max"],
            "max entry |sum_u beta_i^u - sum_u beta_0^u| = %.6g, max Frobenius = %.6g (tol %.3g)"
            % (max_eq, fro_eq, tol["completeness_max"]))
    col.metric("completeness_residual_max_abs", max_eq)
    col.metric("completeness_residual_frobenius", fro_eq)
    col.metric("completeness_exact_equal", bool(max_eq == 0.0))

    trace_err = abs(complex(np.trace(rho0)) - 1.0)
    col.add("trace_normalization", trace_err <= tol["trace_error_max"],
            "|Tr(rho) - 1| = %.6g (tol %.3g)" % (trace_err, tol["trace_error_max"]))
    col.metric("trace_error", trace_err)

    h0 = (rho0 + rho0.conj().T) / 2.0
    w0 = np.linalg.eigvalsh(h0)
    actual_rank = _frank_from_eigs(w0)
    col.add("rank_declared", actual_rank == rank,
            "numeric rank(rho)=%d (rtol %.1e), declared rank=%d" % (actual_rank, RANK_RTOL, rank))
    col.metric("computed_rank", actual_rank)

    max_op_rank = 0
    bad_one = 0
    bad_gen = 0
    for (i, u), rk in ranks.items():
        max_op_rank = max(max_op_rank, rk)
        if effects_rank == "one":
            if rk > 1:
                bad_one += 1
        else:
            if rk > actual_rank:
                bad_gen += 1
    if effects_rank == "one":
        col.add("rank_one_consistency", bad_one == 0,
                "max numeric rank(beta_i^u)=%d; declared effects_rank='one'" % max_op_rank)
    else:
        col.add("rank_one_consistency", bad_gen == 0,
                "effects_rank='general'; max rank(beta)=%d, rank(rho)=%d" % (max_op_rank, actual_rank))
    col.metric("effect_rank_max", max_op_rank)
    if effects_rank == "one":
        counts = []
        for i in range(m):
            cnt = 0
            for u in range(v):
                if float(np.linalg.norm(ops[i, u])) > ZERO_NORM_FLOAT:
                    cnt += 1
            counts.append(cnt)
        min_nz = min(counts) if counts else 0
        col.add("rank_attainment", min_nz >= rank,
                "min nonzero beta_i^u per message (norm>%.0e)=%d, declared rank=%d"
                % (ZERO_NORM_FLOAT, min_nz, rank))
    else:
        col.add("rank_attainment", True, "effects_rank='general': rank-attainment count not applicable")

    max_tr = 0.0
    max_fro_prod = 0.0
    sumsq = 0.0
    checked = 0
    worst_site = None
    for i in range(m):
        for j in range(i + 1, m):
            for u in nz[i]:
                for wv in nz[j]:
                    if not bool(mask[u, wv]):
                        continue
                    checked += 1
                    x = ops[i, u] @ ops[j, wv]
                    tr = abs(complex(np.trace(x)))
                    if tr > max_tr:
                        max_tr = tr
                        worst_site = (i, u, j, wv)
                    fro = float(np.linalg.norm(x))
                    if fro > max_fro_prod:
                        max_fro_prod = fro
                    sumsq += tr * tr
    col.add("gram_orthogonality", max_tr < tol["gram_residual_max"],
            "max constrained |Tr(beta_i^u beta_j^v)| = %.6g, product Frobenius max = %.6g, "
            "squared sum = %.6g (required < %.3g)"
            % (max_tr, max_fro_prod, sumsq, tol["gram_residual_max"]))
    col.metric("gram_max_abs", max_tr)
    col.metric("gram_frobenius", math.sqrt(sumsq))
    col.metric("gram_squared_sum", sumsq)
    col.metric("gram_Fo_prior_definition", 2.0 * sumsq)
    col.metric("gram_product_frobenius_max", max_fro_prod)
    col.metric("gram_entries_with_nonzero_ops_checked", checked)
    col.metric("gram_entries_constrained_expected", (m * (m - 1) // 2) * int(mask.sum()))
    col.metric("gram_residual_definition",
               "max_{i<j, confusable (u,v)} |Tr(beta_i^u beta_j^v)| (HS Gram of PSD operators)")
    if worst_site is not None:
        col.metric("gram_worst_site", list(worst_site))


# ===========================================================================
# representation 3: povm_effects  (rho and POVMs A_i^u)
# ===========================================================================

def _verify_povm(manifest: dict, arrays: dict, col: CheckCollector) -> None:
    m = manifest["m"]
    rank = manifest["rank"]
    d = manifest["local_dimension"]
    layout = manifest["layout"]
    arith = manifest["arithmetic"]
    effects_rank = manifest.get("effects_rank", "general")
    v = col.V
    tol = col.tol
    col.metric("representation", "povm_effects")
    col.metric("m", m)
    col.metric("declared_rank", rank)
    col.metric("local_dimension", d)
    col.metric("arithmetic", arith)
    col.metric("layout", layout)
    col.metric("effects_rank", effects_rank)

    exact = arith == "exact_rational"
    # ---- rho ----
    if exact:
        if "rho_num" not in arrays or "rho_den" not in arrays:
            raise VerificationError("missing exact-rational rho arrays 'rho_num'/'rho_den'")
        rho_shape = tuple(arrays["rho_num"].shape)
        if len(rho_shape) != 2 or rho_shape[0] != rho_shape[1]:
            raise VerificationError("rho_num must be a square matrix, got shape %s" % (rho_shape,))
        if tuple(arrays["rho_den"].shape) != rho_shape:
            raise VerificationError("rho_den shape %s != rho_num shape %s"
                                    % (tuple(arrays["rho_den"].shape), rho_shape))
        rho_d = rho_shape[0]
        if rho_d != d:
            raise VerificationError("local_dimension %d != rho matrix dimension %d" % (d, rho_d))
        rho = _frac_from_num_den(arrays["rho_num"], arrays["rho_den"])
    else:
        role = "rho"
        if role not in arrays:
            raise VerificationError("missing array role %r" % role)
        want = np.complex128 if arith == "complex128" else np.float64
        rho_arr = np.asarray(arrays[role], dtype=want)
        if rho_arr.ndim != 2 or rho_arr.shape[0] != rho_arr.shape[1]:
            raise VerificationError("rho must be a square matrix, got shape %s" % (tuple(rho_arr.shape),))
        if arrays[role].dtype != want:
            raise VerificationError("rho dtype %s does not match arithmetic %r" % (arrays[role].dtype, arith))
        if rho_arr.shape[0] != d:
            raise VerificationError("local_dimension %d != rho matrix dimension %d" % (d, rho_arr.shape[0]))
        rho = rho_arr
    rho_d = d

    # ---- effects (parse to common structure) ----
    if exact:
        if layout == "dense":
            eff = _num_den_arrays(arrays, "effects", (m, v, rho_d, rho_d), "effects")
            nz = []
            for i in range(m):
                s = []
                for u in range(v):
                    a = eff[i][u]
                    if any(x != 0 for row in a for x in row):
                        s.append(u)
                nz.append(s)
        else:
            if "messages" not in arrays or "vertices" not in arrays:
                raise VerificationError("sparse layout requires arrays 'messages' and 'vertices'")
            ml, vl = _index_arrays(arrays, col, m)
            k = len(ml)
            rows = _num_den_arrays(arrays, "effects", (k, rho_d, rho_d), "effects")
            zero = _ez(rho_d, rho_d)
            eff = [[zero[:] for _ in range(v)] for _ in range(m)]
            for t in range(k):
                eff[ml[t]][vl[t]] = rows[t]
            nz = []
            for i in range(m):
                s = []
                for u in range(v):
                    a = eff[i][u]
                    if any(x != 0 for row in a for x in row):
                        s.append(u)
                nz.append(s)
        _verify_povm_exact(manifest, col, rho, eff, nz, rank, d, m, v, col.mask, effects_rank)
    else:
        want = np.complex128 if arith == "complex128" else np.float64
        if layout == "dense":
            role = "effects"
            if role not in arrays:
                raise VerificationError("missing array role %r" % role)
            if tuple(arrays[role].shape) != (m, v, d, d):
                raise VerificationError("dense effects have shape %s, expected %s"
                                        % (tuple(arrays[role].shape), (m, v, d, d)))
            if arrays[role].dtype != want:
                raise VerificationError("effects dtype %s does not match arithmetic %r"
                                        % (arrays[role].dtype, arith))
            eff = np.asarray(arrays[role], dtype=want)
        else:
            if "messages" not in arrays or "vertices" not in arrays:
                raise VerificationError("sparse layout requires arrays 'messages' and 'vertices'")
            ml, vl = _index_arrays(arrays, col, m)
            k = len(ml)
            role = "effects"
            if role not in arrays:
                raise VerificationError("missing array role %r" % role)
            if tuple(arrays[role].shape) != (k, d, d):
                raise VerificationError("sparse effects have shape %s, expected %s"
                                        % (tuple(arrays[role].shape), (k, d, d)))
            if arrays[role].dtype != want:
                raise VerificationError("effects dtype %s does not match arithmetic %r"
                                        % (arrays[role].dtype, arith))
            rows = np.asarray(arrays[role], dtype=want)
            eff = np.zeros((m, v, d, d), dtype=want)
            for t in range(k):
                eff[ml[t], vl[t], :, :] = rows[t]
        nz = []
        for i in range(m):
            s = []
            for u in range(v):
                if np.any(eff[i, u] != 0):
                    s.append(u)
            nz.append(s)
        _verify_povm_float(manifest, col, rho, eff, nz, rank, d, m, v, col.mask, effects_rank, arith)


def _verify_povm_exact(manifest, col, rho, eff, nz, rank, d, m, v, mask, effects_rank):
    sym_worst = _esym_residual(rho)
    psd_ok, _rrho = _epsd_rank(rho)
    psd_bad_rho = 0 if psd_ok else 1
    bad_effects_psd = 0
    for i in range(m):
        for u in nz[i]:
            s = _esym_residual(eff[i][u])
            if s > sym_worst:
                sym_worst = s
            ok, _r = _epsd_rank(eff[i][u])
            if not ok:
                psd_ok = False
                bad_effects_psd += 1
    col.add("hermitian", sym_worst == 0,
            "rho and all effects are real symmetric (max asymmetry %s)" % _fraction_to_json(sym_worst))
    col.metric("hermitian_max_residual", 0.0 if sym_worst == 0 else _fraction_to_float(sym_worst))
    col.add("psd", psd_ok, "rho and all effects are exactly PSD" if psd_ok else
            "non-PSD objects: rho_bad=%d, effects_bad=%d" % (psd_bad_rho, bad_effects_psd))

    tr = _etr(rho)
    col.add("trace_normalization", tr == 1, "Tr(rho) = %s (exact)" % _fraction_to_json(tr))
    col.metric("trace_error", 0.0 if tr == 1 else abs(_fraction_to_float(tr - 1)))
    col.metric("trace_exact", _fraction_to_json(tr))

    actual_rank = _erank(rho)
    col.add("rank_declared", actual_rank == rank,
            "exact rank(rho)=%d, declared rank=%d" % (actual_rank, rank))
    col.metric("computed_rank", actual_rank)

    # completeness: sum_u A_i^u = I_D for every message i (exact)
    ident = _eid(d)
    worst_comp = Fraction(0)
    comp_ok = True
    for i in range(m):
        s = _ez(d, d)
        for u in nz[i]:
            s = _eadd(s, eff[i][u])
        diff = _esub(s, ident)
        me = _emax_abs(diff)
        if me != 0:
            comp_ok = False
            if me > worst_comp:
                worst_comp = me
    col.add("completeness", comp_ok,
            "sum_u A_i^u = I exactly for every message" if comp_ok else
            "max entry |sum_u A_i^u - I| = %s (exact)" % _fraction_to_json(worst_comp))
    col.metric("completeness_residual_max_abs", 0.0 if comp_ok else _fraction_to_float(worst_comp))
    col.metric("completeness_exact_equal", bool(comp_ok))

    # support projector P and compressed effects C_i^u = P A_i^u P
    pivcols, p = _esupport_projector(rho)
    rho_rank = len(pivcols)
    c_eff = [[None for _ in range(v)] for _ in range(m)]
    nz_c = [[] for _ in range(m)]
    max_c_rank = 0
    bad_one = 0
    bad_gen = 0
    for i in range(m):
        for u in nz[i]:
            a = eff[i][u]
            c = _emul(_emul(p, a), p)
            if any(x != 0 for row in c for x in row):
                c_eff[i][u] = c
                nz_c[i].append(u)
                rk = _erank(c)
                max_c_rank = max(max_c_rank, rk)
                if effects_rank == "one":
                    if rk > 1:
                        bad_one += 1
                else:
                    if rk > rho_rank:
                        bad_gen += 1
    if effects_rank == "one":
        col.add("rank_one_consistency", bad_one == 0,
                "max rank(P A_i^u P)=%d (P=supp(rho) projector); effects_rank='one'" % max_c_rank)
    else:
        col.add("rank_one_consistency", bad_gen == 0,
                "effects_rank='general'; max rank(P A_i^u P)=%d, rank(rho)=%d"
                % (max_c_rank, rho_rank))
    col.metric("effect_rank_max", max_c_rank)
    if effects_rank == "one":
        min_nz = min((len(s) for s in nz_c), default=0)
        col.add("rank_attainment", min_nz >= rank,
                "min nonzero compressed effects per message=%d, declared rank=%d" % (min_nz, rank))
    else:
        col.add("rank_attainment", True, "effects_rank='general': rank-attainment count not applicable")

    # zero-error: C_i^u rho C_j^v = 0 for i<j and confusable (u,v)
    worst_tr = Fraction(0)
    worst_entry = Fraction(0)
    sumsq = Fraction(0)
    product_nonzero = 0
    checked = 0
    worst_site = None
    for i in range(m):
        for j in range(i + 1, m):
            for u in nz_c[i]:
                for wv in nz_c[j]:
                    if not bool(mask[u, wv]):
                        continue
                    checked += 1
                    x = _emul(_emul(c_eff[i][u], rho), c_eff[j][wv])
                    if any(val != 0 for row in x for val in row):
                        product_nonzero += 1
                        # HS Gram entry Tr(beta_i^u beta_j^v) = Tr(rho C_i rho C_j)
                        # = Tr(C_i rho C_j rho), matching the float definition.
                        tr = abs(_etr(_emul(x, rho)))
                        me = _emax_abs(x)
                        if tr > worst_tr:
                            worst_tr = tr
                            worst_site = (i, u, j, wv)
                        if me > worst_entry:
                            worst_entry = me
                        sumsq += tr * tr
    gram_ok = product_nonzero == 0 and worst_tr == 0
    col.add("gram_orthogonality", gram_ok,
            "all constrained products A_i^u rho A_j^v on supp(rho) are exactly zero" if gram_ok else
            "nonzero on-support product at (i,u,j,v)=%s; max |Tr(rho C_i rho C_j)|=%s, max |entry(C_i rho C_j)|=%s"
            % (worst_site, _fraction_to_json(worst_tr), _fraction_to_json(worst_entry)))
    col.metric("gram_max_abs", 0.0 if worst_tr == 0 else _fraction_to_float(worst_tr))
    col.metric("gram_exact_zero", bool(gram_ok))
    col.metric("gram_nonzero_entries", product_nonzero)
    col.metric("gram_product_max_abs_entry", 0.0 if worst_entry == 0 else _fraction_to_float(worst_entry))
    col.metric("gram_entries_with_nonzero_effects_checked", checked)
    col.metric("gram_squared_sum", 0.0 if sumsq == 0 else _fraction_to_float(sumsq))
    col.metric("gram_frobenius", 0.0 if sumsq == 0 else math.sqrt(_fraction_to_float(sumsq)))
    col.metric("gram_Fo_prior_definition", 0.0 if sumsq == 0 else 2.0 * _fraction_to_float(sumsq))
    col.metric("gram_residual_definition",
               "max_{i<j, confusable (u,v)} |Tr(beta_i^u beta_j^v)|=Tr(rho C_i^u rho C_j^v), beta_i^u=rho^{1/2}(A_i^u)^T rho^{1/2}; "
               "equivalently P A_i^u rho A_j^v P = 0 (exact mode: exactly zero)")
    col.metric("gram_entries_constrained_expected", (m * (m - 1) // 2) * int(mask.sum()))


def _verify_povm_float(manifest, col, rho, eff, nz, rank, d, m, v, mask, effects_rank, arith):
    tol = col.tol
    herm_worst = _fherm_residual(rho)
    min_eig, w_rho = _fpsd_info(rho)
    bad_psd_effects = 0
    for i in range(m):
        for u in nz[i]:
            a = eff[i, u]
            h = _fherm_residual(a)
            if h > herm_worst:
                herm_worst = h
            e, _w = _fpsd_info(a)
            if e < min_eig:
                min_eig = e
            if e < -tol["psd_min_eig"]:
                bad_psd_effects += 1
    rho_eig_min = float(np.min(w_rho)) if w_rho.size else 0.0
    col.add("hermitian", herm_worst <= tol["hermitian_max"],
            "max Hermitian residual over rho/effects = %.6g (tol %.3g)"
            % (herm_worst, tol["hermitian_max"]))
    col.metric("hermitian_max_residual", herm_worst)
    col.add("psd", min_eig >= -tol["psd_min_eig"],
            "min eigenvalue over rho and effects = %.6g (tol %.3g); rho min eig = %.6g; bad effects=%d"
            % (min_eig, tol["psd_min_eig"], rho_eig_min, bad_psd_effects))
    col.metric("psd_min_eig", min_eig)
    col.metric("psd_rho_min_eig", rho_eig_min)

    trace_err = abs(complex(np.trace(rho)) - 1.0)
    col.add("trace_normalization", trace_err <= tol["trace_error_max"],
            "|Tr(rho) - 1| = %.6g (tol %.3g)" % (trace_err, tol["trace_error_max"]))
    col.metric("trace_error", trace_err)

    actual_rank = _frank_from_eigs(w_rho)
    col.add("rank_declared", actual_rank == rank,
            "numeric rank(rho)=%d (rtol %.1e), declared rank=%d" % (actual_rank, RANK_RTOL, rank))
    col.metric("computed_rank", actual_rank)

    # support projector / rho^{1/2} from Hermitian eigendecomposition
    h_rho = (rho + rho.conj().T) / 2.0
    rho_w, rho_u = np.linalg.eigh(h_rho)
    mx = float(np.max(np.abs(rho_w))) if rho_w.size else 0.0
    keep = np.abs(rho_w) > (RANK_RTOL * mx) if mx > 0 else np.zeros_like(rho_w, dtype=bool)
    kept_w = np.where(rho_w[keep] > 0, rho_w[keep], 0.0)
    r_sqrt = (rho_u[:, keep] * np.sqrt(kept_w)[None, :]) @ rho_u[:, keep].conj().T
    p_supp = rho_u[:, keep] @ rho_u[:, keep].conj().T

    # completeness: sum_u A_i^u = I_D
    ident = np.eye(d, dtype=eff.dtype)
    max_comp = 0.0
    for i in range(m):
        s = np.zeros((d, d), dtype=eff.dtype)
        for u in nz[i]:
            s += eff[i, u]
        e = _fmax_abs(s - ident)
        if e > max_comp:
            max_comp = e
    col.add("completeness", max_comp <= tol["completeness_max"],
            "max entry |sum_u A_i^u - I_D| = %.6g (tol %.3g)"
            % (max_comp, tol["completeness_max"]))
    col.metric("completeness_residual_max_abs", max_comp)
    col.metric("completeness_exact_equal", bool(max_comp == 0.0))

    # compressed effects C = P A P; beta = R C^T R
    c_eff = {}
    beta = {}
    nz_c = [[] for _ in range(m)]
    max_c_rank = 0
    bad_one = 0
    bad_gen = 0
    rho_rank = int(np.sum(keep))
    for i in range(m):
        for u in nz[i]:
            a = eff[i, u]
            c = p_supp @ a @ p_supp
            if float(np.linalg.norm(c)) <= ZERO_NORM_FLOAT:
                continue
            c_eff[(i, u)] = c
            nz_c[i].append(u)
            rk = _frank(c)
            max_c_rank = max(max_c_rank, rk)
            if effects_rank == "one":
                if rk > 1:
                    bad_one += 1
            else:
                if rk > rho_rank:
                    bad_gen += 1
            b = r_sqrt @ c.T @ r_sqrt
            beta[(i, u)] = b
    if effects_rank == "one":
        col.add("rank_one_consistency", bad_one == 0,
                "max numeric rank(P A_i^u P)=%d; effects_rank='one'" % max_c_rank)
    else:
        col.add("rank_one_consistency", bad_gen == 0,
                "effects_rank='general'; max rank(P A_i^u P)=%d, rank(rho)=%d"
                % (max_c_rank, rho_rank))
    col.metric("effect_rank_max", max_c_rank)
    if effects_rank == "one":
        counts = [len(s) for s in nz_c]
        min_nz = min(counts) if counts else 0
        col.add("rank_attainment", min_nz >= rank,
                "min nonzero compressed effects per message=%d, declared rank=%d" % (min_nz, rank))
    else:
        col.add("rank_attainment", True, "effects_rank='general': rank-attainment count not applicable")

    max_g = 0.0
    max_prod_fro = 0.0
    sumsq = 0.0
    checked = 0
    worst_site = None
    for i in range(m):
        for j in range(i + 1, m):
            for u in nz_c[i]:
                for wv in nz_c[j]:
                    if not bool(mask[u, wv]):
                        continue
                    checked += 1
                    x = beta[(i, u)] @ beta[(j, wv)]
                    tr = abs(complex(np.trace(x)))
                    if tr > max_g:
                        max_g = tr
                        worst_site = (i, u, j, wv)
                    fro = float(np.linalg.norm(x))
                    if fro > max_prod_fro:
                        max_prod_fro = fro
                    sumsq += tr * tr
    col.add("gram_orthogonality", max_g < tol["gram_residual_max"],
            "max constrained |Tr(beta_i^u beta_j^v)| = %.6g, product Frobenius max = %.6g, "
            "squared sum = %.6g (required < %.3g)"
            % (max_g, max_prod_fro, sumsq, tol["gram_residual_max"]))
    col.metric("gram_max_abs", max_g)
    col.metric("gram_frobenius", math.sqrt(sumsq))
    col.metric("gram_squared_sum", sumsq)
    col.metric("gram_Fo_prior_definition", 2.0 * sumsq)
    col.metric("gram_product_frobenius_max", max_prod_fro)
    col.metric("gram_entries_with_nonzero_effects_checked", checked)
    col.metric("gram_entries_constrained_expected", (m * (m - 1) // 2) * int(mask.sum()))
    col.metric("gram_residual_definition",
               "max_{i<j, confusable (u,v)} |Tr(beta_i^u beta_j^v)|, beta_i^u=rho^{1/2}(A_i^u)^T rho^{1/2}")
    if worst_site is not None:
        col.metric("gram_worst_site", list(worst_site))


# ---------------------------------------------------------------------------
# final report
# ---------------------------------------------------------------------------

def _finalize_report(manifest_path, manifest_sha, manifest, col: CheckCollector,
                     aborted: bool = False) -> dict:
    failed = col.failed
    verdict = "PASS" if (not failed and not aborted) else "FAIL"
    graph = None
    if isinstance(manifest, dict):
        g = manifest.get("graph")
        if isinstance(g, dict) and g.get("name") in GRAPHS:
            try:
                graph = graph_summary(g["name"])
            except Exception:
                graph = None
    claim = {}
    if isinstance(manifest, dict):
        for key in ("witness_id", "representation", "layout", "arithmetic",
                    "m", "rank", "local_dimension", "effects_rank"):
            if key in manifest and isinstance(manifest[key], (str, int, type(None))):
                claim[key] = manifest[key]
    m = manifest.get("m") if isinstance(manifest, dict) else None
    report = {
        "report_version": REPORT_VERSION,
        "verifier": {
            "name": VERIFIER_NAME,
            "version": VERIFIER_VERSION,
            "hard_tolerance": HARD_TOL,
            "rank_rtol": RANK_RTOL,
        },
        "manifest_path": str(manifest_path),
        "manifest_sha256": manifest_sha,
        "witness_id": manifest.get("witness_id") if isinstance(manifest, dict) else None,
        "verdict": verdict,
        "aborted": bool(aborted),
        "claim": claim,
        "graph": graph,
        "checks_passed": [c["name"] for c in col.checks if c["pass"]],
        "checks_failed": failed,
        "checks": col.checks,
        "metrics": col.metrics,
        "alpha_star_lower_bound_certified_by_manifest": m if (verdict == "PASS" and isinstance(m, int)) else None,
        "is_m11_witness_on_C7_box_C7": bool(verdict == "PASS" and m == 11 and
                                             graph is not None and graph["name"] == "C7_box_C7"),
    }
    return _jsonable(report)


def verify_manifest(manifest_path) -> dict:
    """Verify one manifest; always returns a JSON-serialisable report dict."""
    p = Path(manifest_path)
    col = CheckCollector()
    manifest = None
    manifest_sha = None
    aborted = False
    try:
        raw = p.read_bytes()
    except OSError as exc:
        col.add("manifest_read", False, "cannot read manifest: %s" % exc)
        return _finalize_report(p, None, None, col, aborted=True)
    manifest_sha = hashlib.sha256(raw).hexdigest()
    try:
        manifest = json.loads(raw.decode("utf-8"))
    except Exception as exc:
        col.add("manifest_json", False, "invalid JSON: %s: %s" % (type(exc).__name__, exc))
        return _finalize_report(p, manifest_sha, None, col, aborted=True)
    if not isinstance(manifest, dict):
        col.add("manifest_json", False, "top-level manifest JSON is not an object")
        return _finalize_report(p, manifest_sha, None, col, aborted=True)

    try:
        if not _validate_header(manifest, col):
            return _finalize_report(p, manifest_sha, manifest, col, aborted=True)
        arrays, issues = load_and_verify_arrays(manifest, p.parent)
        any_issue = False
        for cat in ("arrays_files", "arrays_load", "arrays_shape", "arrays_dtype", "arrays_sha256"):
            probs = issues.get(cat, [])
            if probs:
                any_issue = True
                detail = "; ".join(probs[:5])
                if len(probs) > 5:
                    detail += " (+%d more)" % (len(probs) - 5)
                col.add(cat, False, detail)
            else:
                col.add(cat, True, "ok")
        if any_issue:
            return _finalize_report(p, manifest_sha, manifest, col, aborted=True)

        rep = manifest["representation"]
        if rep == "frame_rank1":
            _verify_frame(manifest, arrays, col)
        elif rep == "psd_operators":
            _verify_operators(manifest, arrays, col)
        elif rep == "povm_effects":
            _verify_povm(manifest, arrays, col)
        else:
            col.add("structure", False, "unsupported representation %r" % rep)
    except (ManifestError, VerificationError) as exc:
        col.add("structure", False, str(exc))
    except Exception as exc:  # keep the verifier total on malformed input
        col.add("internal_error", False, "%s: %s" % (type(exc).__name__, exc))
    return _finalize_report(p, manifest_sha, manifest, col, aborted=aborted)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _format_summary(report: dict) -> str:
    lines = []
    lines.append("witness_id: %s" % report.get("witness_id"))
    lines.append("verdict: %s%s" % (report["verdict"], " (aborted)" if report.get("aborted") else ""))
    if report.get("checks_failed"):
        lines.append("failed_checks: %s" % ", ".join(report["checks_failed"]))
    m = report.get("metrics", {})
    for key in ("m", "declared_rank", "computed_rank", "effect_rank_max",
                "psd_min_eig", "hermitian_max_residual", "completeness_residual_max_abs",
                "trace_error", "gram_max_abs", "gram_frobenius", "gram_Fo_prior_definition"):
        if key in m and m[key] is not None:
            lines.append("  %s = %s" % (key, m[key]))
    lines.append("alpha_star_lower_bound_certified_by_manifest: %s"
                 % report.get("alpha_star_lower_bound_certified_by_manifest"))
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Independent verifier for explicit zero-error POVM/Gram witnesses on C7^2.")
    ap.add_argument("--manifest", help="path to witness manifest.json")
    ap.add_argument("--json", help="write the full machine-readable report to this path")
    ap.add_argument("--quiet", action="store_true", help="suppress stdout summary")
    ap.add_argument("--selftest", action="store_true",
                    help="run the bundled fixture/unit self-tests (selftest.py)")
    args = ap.parse_args(argv)
    if args.selftest:
        here = str(Path(__file__).resolve().parent)
        if here not in sys.path:
            sys.path.insert(0, here)
        import selftest  # noqa: E402  (local module next to this file)
        return int(selftest.main())
    if not args.manifest:
        ap.error("--manifest is required unless --selftest is given")
    report = verify_manifest(args.manifest)
    if args.json:
        outp = Path(args.json)
        outp.parent.mkdir(parents=True, exist_ok=True)
        with open(outp, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2, sort_keys=True, allow_nan=False)
            fh.write("\n")
    if not args.quiet:
        print(_format_summary(report))
    return 0 if report["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
