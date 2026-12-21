#!/usr/bin/env python3
"""make_fixtures.py -- deterministic synthetic fixture generator for the w04
POVM/Gram verifier prototype.

Writes, inside this directory only:
  fixtures/<fixture-name>/manifest.json
  fixtures/<fixture-name>/arrays/*.npz|*.npy
  fixtures/index.json

The suite contains:
  * passing toy fixtures on C7 (m=2 non-uniform rank-2 code in all three
    representations; m=3 rank-1 dense frame stored as .npy), and
  * passing baseline fixtures on the target graph C7^strong2 (m=10 from the
    classical maximum independent set, rank 4, exact rational and float64 /
    complex128 in all three representations), and
  * intentional bad fixtures (non-PSD effect/rho, unequal sums, confusable
    overlap, wrong shape, wrong dtype/dimension/rank, unnormalized trace,
    bad hash, missing array key, non-Hermitian effect, near-conflict).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_fixtures.py
"""

from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
MANIFEST_VERSION = "w04-povm-witness-v1"

# A maximum independent set of C7^strong2 (size 10); from the prior campaign's
# exact HiGHS MILP (research/08_open_exploration/2026-12-20_alpha-star-c7-sq/
# results/povm_search.json), re-checked below in this script.
INDEP10_PAIRS = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
                 (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
INDEP10 = [7 * x + y for x, y in INDEP10_PAIRS]

FIXTURES = []


# ---------------------------------------------------------------------------
# independent copies of the canonical graph / hash routines
# ---------------------------------------------------------------------------

def _cdist(a, b, n=7):
    d = (int(a) - int(b)) % n
    return d if d <= n - d else n - d


def build_mask(name):
    if name == "C7":
        verts = [(i,) for i in range(7)]
        return np.array([[_cdist(u[0], v[0]) <= 1 for v in verts] for u in verts], dtype=bool)
    if name == "C7_box_C7":
        verts = [(x, y) for x in range(7) for y in range(7)]
        return np.array([[_cdist(u[0], v[0]) <= 1 and _cdist(u[1], v[1]) <= 1
                          for v in verts] for u in verts], dtype=bool)
    raise ValueError(name)


def mask_sha256(mask):
    h = hashlib.sha256()
    h.update(b"w04-confusability-mask-v1\n")
    v = int(mask.shape[0])
    h.update(("V=%d\n" % v).encode("ascii"))
    for u in range(v):
        for w in range(v):
            if bool(mask[u, w]):
                h.update(("%d,%d\n" % (u, w)).encode("ascii"))
    return h.hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def sha256_array(arr):
    a = np.ascontiguousarray(np.asarray(arr))
    return hashlib.sha256(a.tobytes(order="C")).hexdigest()


def graph_dict(name, with_hash=True):
    mask = build_mask(name)
    d = {"name": name, "num_vertices": int(mask.shape[0])}
    if with_hash:
        d["confusable_mask_sha256"] = mask_sha256(mask)
    return d, mask


# ---------------------------------------------------------------------------
# fixture writer
# ---------------------------------------------------------------------------

def add_fixture(name, *, graph, representation, m, rank, local_dimension, layout,
                arithmetic, arrays, effects_rank=None, description="",
                tolerances=None, overrides=None, omit_keys=(), file_format="npz",
                expected_verdict="PASS", expected_failed_checks=()):
    fdir = FIX / name
    adir = fdir / "arrays"
    if fdir.exists():
        shutil.rmtree(fdir)
    adir.mkdir(parents=True, exist_ok=True)
    overrides = overrides or {}
    tolerances = tolerances or {
        "psd_min_eig": 1e-12,
        "hermitian_max": 1e-12,
        "completeness_max": 1e-12,
        "trace_error_max": 1e-12,
        "gram_residual_max": 1e-12,
    }
    gd, _mask = graph_dict(graph)
    manifest_files = {}
    manifest_arrays = {}
    if file_format == "npz":
        rel = "arrays/data.npz"
        path = fdir / rel
        save = {k: v for k, v in arrays.items() if k not in omit_keys}
        np.savez(path, **save)
        manifest_files[rel] = {"format": "npz", "sha256": sha256_file(path),
                               "nbytes": int(path.stat().st_size)}
        for role, arr in arrays.items():
            spec = {"file": rel, "key": role,
                    "shape": [int(x) for x in arr.shape],
                    "dtype": str(arr.dtype),
                    "sha256": sha256_array(arr)}
            if role in overrides:
                spec.update(overrides[role])
            manifest_arrays[role] = spec
    elif file_format == "npy":
        for role, arr in arrays.items():
            rel = "arrays/%s.npy" % role
            path = fdir / rel
            np.save(path, arr)
            manifest_files[rel] = {"format": "npy", "sha256": sha256_file(path),
                                   "nbytes": int(path.stat().st_size)}
            spec = {"file": rel, "key": None,
                    "shape": [int(x) for x in arr.shape],
                    "dtype": str(arr.dtype),
                    "sha256": sha256_array(arr)}
            if role in overrides:
                spec.update(overrides[role])
            manifest_arrays[role] = spec
    else:
        raise ValueError(file_format)

    manifest = {
        "manifest_version": MANIFEST_VERSION,
        "witness_id": "w04-" + name,
        "kind": "entanglement_assisted_zero_error_code_witness",
        "description": description,
        "graph": gd,
        "representation": representation,
        "m": int(m),
        "rank": int(rank),
        "local_dimension": int(local_dimension),
        "layout": layout,
        "arithmetic": arithmetic,
        "tolerances": tolerances,
        "files": manifest_files,
        "arrays": manifest_arrays,
    }
    if effects_rank is not None:
        manifest["effects_rank"] = effects_rank
    manifest["provenance"] = {
        "generator": "make_fixtures.py",
        "campaign": "2026-12-21_144agent-lower-and-quantum-breakthrough",
        "agent": "lq-p6-w04",
        "note": "synthetic verifier fixture; not a new alpha* claim (passing fixtures are m<=10 baselines)",
    }
    with open(fdir / "manifest.json", "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, sort_keys=True)
        fh.write("\n")
    FIXTURES.append({
        "name": name,
        "manifest": "fixtures/%s/manifest.json" % name,
        "expected_verdict": expected_verdict,
        "expected_failed_checks": list(expected_failed_checks),
        "description": description,
    })


# ---------------------------------------------------------------------------
# exact-rational array helpers (int64 numerator / positive int64 denominator)
# ---------------------------------------------------------------------------

def exact_pair_num_den(arr_float_free):
    """arr already a pair (num, den) of int64 ndarrays."""
    num, den = arr_float_free
    num = np.asarray(num, dtype=np.int64)
    den = np.asarray(den, dtype=np.int64)
    assert num.shape == den.shape
    assert np.all(den > 0)
    return num, den


# ---------------------------------------------------------------------------
# passing fixtures: toy C7 non-uniform rank-2 code (all three representations)
# ---------------------------------------------------------------------------

def toy_c7_m2_r2_frame_arrays():
    msgs = np.array([0, 0, 1, 1], dtype=np.int64)
    verts = np.array([0, 2, 0, 2], dtype=np.int64)
    num = np.array([[3, 0], [0, 4], [0, 4], [3, 0]], dtype=np.int64)  # shape (4,2)
    den = np.full((4, 2), 5, dtype=np.int64)
    return {"messages": msgs, "vertices": verts,
            "vectors_num": num, "vectors_den": den}


def toy_c7_m2_r2_povm_arrays():
    msgs = np.array([0, 0, 1, 1], dtype=np.int64)
    verts = np.array([0, 2, 0, 2], dtype=np.int64)
    eff = np.zeros((4, 2, 2), dtype=np.int64)
    e00 = np.array([[1, 0], [0, 0]], dtype=np.int64)
    e11 = np.array([[0, 0], [0, 1]], dtype=np.int64)
    eff[0] = e00   # msg0, vertex 0
    eff[1] = e11   # msg0, vertex 2
    eff[2] = e11   # msg1, vertex 0
    eff[3] = e00   # msg1, vertex 2
    eff_den = np.ones((4, 2, 2), dtype=np.int64)
    rho_num = np.array([[9, 0], [0, 16]], dtype=np.int64)
    rho_den = np.full((2, 2), 25, dtype=np.int64)
    return {"messages": msgs, "vertices": verts,
            "effects_num": eff, "effects_den": eff_den,
            "rho_num": rho_num, "rho_den": rho_den}


def toy_c7_m2_r2_operators_arrays():
    msgs = np.array([0, 0, 1, 1], dtype=np.int64)
    verts = np.array([0, 2, 0, 2], dtype=np.int64)
    ops = np.zeros((4, 2, 2), dtype=np.int64)
    ops[0] = np.array([[9, 0], [0, 0]], dtype=np.int64)    # msg0 v0
    ops[1] = np.array([[0, 0], [0, 16]], dtype=np.int64)   # msg0 v2
    ops[2] = np.array([[0, 0], [0, 16]], dtype=np.int64)   # msg1 v0
    ops[3] = np.array([[9, 0], [0, 0]], dtype=np.int64)    # msg1 v2
    ops_den = np.full((4, 2, 2), 25, dtype=np.int64)
    return {"messages": msgs, "vertices": verts,
            "operators_num": ops, "operators_den": ops_den}


def toy_c7_m3_r1_dense_exact_frame_arrays(weight=1):
    num = np.zeros((3, 7, 1), dtype=np.int64)
    den = np.ones((3, 7, 1), dtype=np.int64)
    for i, u in enumerate([0, 2, 4]):
        num[i, u, 0] = int(weight)
        den[i, u, 0] = 1
    return {"vectors_num": num, "vectors_den": den}


# ---------------------------------------------------------------------------
# passing fixtures: C7^strong2, m=10, rank 4 (classical max independent set)
# ---------------------------------------------------------------------------

def c7sq_exact_frame_m10_arrays(permute_message0=False):
    m, v, r = 10, 49, 4
    num = np.zeros((m, v, r), dtype=np.int64)
    den = np.ones((m, v, r), dtype=np.int64)
    for i in range(m):
        for j in range(r):
            u = INDEP10[(i + j) % 10]
            num[i, u, j] = 1
            den[i, u, j] = 2
    if permute_message0:
        for j_old in range(r):
            u = INDEP10[(0 + j_old) % 10]
            num[0, u, :] = 0
            den[0, u, :] = 1
            j_new = (j_old + 1) % r
            num[0, u, j_new] = 1
            den[0, u, j_new] = 2
    return {"vectors_num": num, "vectors_den": den}


def c7sq_exact_povm_m10_arrays(permute_message0=False):
    m, v, d = 10, 49, 4
    eff = np.zeros((m, v, d, d), dtype=np.int64)
    eff_den = np.ones((m, v, d, d), dtype=np.int64)
    for i in range(m):
        for j in range(d):
            u = INDEP10[(i + j) % 10]
            eff[i, u, j, j] = 1
    if permute_message0:
        for j_old in range(d):
            u = INDEP10[(0 + j_old) % 10]
            eff[0, u, :, :] = 0
            j_new = (j_old + 1) % d
            eff[0, u, j_new, j_new] = 1
    rho_num = np.eye(d, dtype=np.int64)
    rho_den = np.full((d, d), 4, dtype=np.int64)
    return {"effects_num": eff, "effects_den": eff_den,
            "rho_num": rho_num, "rho_den": rho_den}


def c7sq_exact_operators_m10_arrays():
    m, v, d = 10, 49, 4
    ops = np.zeros((m, v, d, d), dtype=np.int64)
    ops_den = np.ones((m, v, d, d), dtype=np.int64)
    for i in range(m):
        for j in range(d):
            u = INDEP10[(i + j) % 10]
            ops[i, u, j, j] = 1
            ops_den[i, u, j, j] = 4
    return {"operators_num": ops, "operators_den": ops_den}


def c7sq_float_frame_m10_arrays():
    m, v, r = 10, 49, 4
    w = np.zeros((m, v, r), dtype=np.float64)
    for i in range(m):
        for j in range(r):
            w[i, INDEP10[(i + j) % 10], j] = 0.5
    return {"vectors": w}


def c7sq_complex_frame_m10_arrays():
    m, v, r = 10, 49, 4
    w = np.zeros((m, v, r), dtype=np.complex128)
    for i in range(m):
        for j in range(r):
            u = INDEP10[(i + j) % 10]
            phase = np.exp(1j * np.pi * ((13 * i + 5 * u + 3 * j + 1) % 17) / 8.0)
            w[i, u, j] = 0.5 * phase
    return {"vectors": w}


def _dft4():
    n = 4
    u = np.zeros((n, n), dtype=np.complex128)
    for a in range(n):
        for j in range(n):
            u[a, j] = np.exp(2j * np.pi * a * j / n) / np.sqrt(n)
    return u


def c7sq_float_povm_m10_arrays(complex_case=False):
    m, v, d = 10, 49, 4
    if complex_case:
        dt = np.complex128
        u = _dft4()
        eye = np.eye(d, dtype=dt)
    else:
        dt = np.float64
        u = np.eye(d, dtype=dt)
        eye = np.eye(d, dtype=dt)
    eff = np.zeros((m, v, d, d), dtype=dt)
    for i in range(m):
        for j in range(d):
            vert = INDEP10[(i + j) % 10]
            vec = u[:, j]
            eff[i, vert, :, :] = np.outer(vec, vec.conj())
    rho = 0.25 * eye
    return {"effects": eff, "rho": rho}


def c7sq_float_operators_m10_arrays(complex_case=False):
    m, v, d = 10, 49, 4
    if complex_case:
        dt = np.complex128
        u = _dft4()
    else:
        dt = np.float64
        u = np.eye(d, dtype=dt)
    ops = np.zeros((m, v, d, d), dtype=dt)
    for i in range(m):
        for j in range(d):
            vert = INDEP10[(i + j) % 10]
            vec = u[:, j]
            ops[i, vert, :, :] = 0.25 * np.outer(vec, vec.conj())
    return {"operators": ops}


def c7sq_float_frame_near_conflict():
    arr = c7sq_float_frame_m10_arrays()
    w = arr["vectors"].copy()
    # Original: message 0 at INDEP10[0] is 0.5*e_0.  Message 9 uses the same
    # vertex with label e_1 (since (9+1)%10 == 0).  Add 5e-10 * e_1:
    # overlap inner product with message 9 becomes 0.5*5e-10 = 2.5e-10.
    w[0, INDEP10[0], 1] += 5e-10
    return {"vectors": w}


# ---------------------------------------------------------------------------
# bad-fixture array builders
# ---------------------------------------------------------------------------

def bad_nonpsd_effect_arrays():
    m, v, d = 1, 7, 2
    eff = np.zeros((m, v, d, d), dtype=np.int64)
    den = np.ones((m, v, d, d), dtype=np.int64)
    eff[0, 0] = np.array([[-1, 0], [0, 101]], dtype=np.int64)
    den[0, 0] = 100
    eff[0, 1] = np.array([[101, 0], [0, -1]], dtype=np.int64)
    den[0, 1] = 100
    rho_num = np.eye(d, dtype=np.int64)
    rho_den = np.full((d, d), 2, dtype=np.int64)
    return {"effects_num": eff, "effects_den": den,
            "rho_num": rho_num, "rho_den": rho_den}


def bad_nonpsd_rho_arrays():
    m, v, d = 1, 7, 2
    eff = np.zeros((m, v, d, d), dtype=np.int64)
    den = np.ones((m, v, d, d), dtype=np.int64)
    eff[0, 0] = np.array([[1, 0], [0, 0]], dtype=np.int64)
    eff[0, 1] = np.array([[0, 0], [0, 1]], dtype=np.int64)
    rho_num = np.array([[-1, 0], [0, 5]], dtype=np.int64)
    rho_den = np.full((d, d), 4, dtype=np.int64)
    return {"effects_num": eff, "effects_den": den,
            "rho_num": rho_num, "rho_den": rho_den}


def bad_unequal_sums_frame_arrays():
    m, v, r = 2, 7, 2
    num = np.zeros((m, v, r), dtype=np.int64)
    den = np.ones((m, v, r), dtype=np.int64)
    # msg0: v0 (3/5,0), v2 (0,4/5)
    num[0, 0] = [3, 0]; den[0, 0] = 5
    num[0, 2] = [0, 4]; den[0, 2] = 5
    # msg1: v0 (0,3/5), v2 (3/5,0)  -> frame sum diag(9/25,9/25) != rho0
    num[1, 0] = [0, 3]; den[1, 0] = 5
    num[1, 2] = [3, 0]; den[1, 2] = 5
    return {"vectors_num": num, "vectors_den": den}


def bad_unequal_sums_povm_arrays():
    msgs = np.array([0, 0, 1, 1], dtype=np.int64)
    verts = np.array([0, 2, 0, 2], dtype=np.int64)
    eff = np.zeros((4, 2, 2), dtype=np.int64)
    den = np.full((4, 2, 2), 2, dtype=np.int64)
    eff[0] = np.array([[2, 0], [0, 0]], dtype=np.int64)   # msg0 v0 E00
    eff[1] = np.array([[0, 0], [0, 2]], dtype=np.int64)   # msg0 v2 E11
    eff[2] = np.array([[0, 0], [0, 2]], dtype=np.int64)   # msg1 v0 E11
    eff[3] = np.array([[1, 0], [0, 0]], dtype=np.int64)   # msg1 v2 (1/2)E00 -> sum diag(1/2,1)
    rho_num = np.array([[9, 0], [0, 16]], dtype=np.int64)
    rho_den = np.full((2, 2), 25, dtype=np.int64)
    return {"messages": msgs, "vertices": verts,
            "effects_num": eff, "effects_den": den,
            "rho_num": rho_num, "rho_den": rho_den}


def bad_nonhermitian_effect_arrays():
    m, v, d = 1, 7, 2
    eff = np.zeros((m, v, d, d), dtype=np.float64)
    eff[0, 0] = np.array([[1.0, 0.01], [0.0, 0.0]])
    eff[0, 1] = np.array([[0.0, -0.01], [0.0, 1.0]])
    rho = 0.5 * np.eye(d, dtype=np.float64)
    return {"effects": eff, "rho": rho}


def bad_rank_declaration_arrays():
    m, v, d = 1, 7, 2
    eff = np.zeros((m, v, d, d), dtype=np.int64)
    den = np.ones((m, v, d, d), dtype=np.int64)
    eff[0, 0] = np.array([[1, 0], [0, 1]], dtype=np.int64)
    rho_num = np.array([[1, 0], [0, 0]], dtype=np.int64)
    rho_den = np.ones((d, d), dtype=np.int64)
    return {"effects_num": eff, "effects_den": den,
            "rho_num": rho_num, "rho_den": rho_den}


def bad_rank_one_violation_arrays():
    m, v, d = 1, 7, 2
    eff = np.zeros((m, v, d, d), dtype=np.int64)
    den = np.full((m, v, d, d), 2, dtype=np.int64)
    eff[0, 0] = np.array([[2, 0], [0, 2]], dtype=np.int64)  # I_2, rank 2
    rho_num = np.eye(d, dtype=np.int64)
    rho_den = np.full((d, d), 2, dtype=np.int64)
    return {"effects_num": eff, "effects_den": den,
            "rho_num": rho_num, "rho_den": rho_den}


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main():
    # sanity: the hardcoded independent set is independent in C7^strong2
    _gd, mask = graph_dict("C7_box_C7")
    for a in range(len(INDEP10)):
        for b in range(a + 1, len(INDEP10)):
            assert not bool(mask[INDEP10[a], INDEP10[b]]), (INDEP10[a], INDEP10[b])
    assert len(set(INDEP10)) == 10
    assert int(mask.sum()) == 441 and int((mask.sum(axis=1) == 9).all())

    if FIX.exists():
        shutil.rmtree(FIX)
    FIX.mkdir(parents=True, exist_ok=True)

    TOY_TOL = {"psd_min_eig": 1e-12, "hermitian_max": 1e-12,
               "completeness_max": 1e-12, "trace_error_max": 1e-12,
               "gram_residual_max": 1e-12}

    # ------------------------- passing fixtures -------------------------
    toy = "Toy C7 non-uniform rank-2 rational frame: rho=diag(9/25,16/25), messages use orthogonal vectors on non-confusable vertices 0 and 2."
    add_fixture("pass_toy_c7_m2_r2_exact_frame", graph="C7",
                representation="frame_rank1", m=2, rank=2, local_dimension=2,
                layout="sparse", arithmetic="exact_rational",
                arrays=toy_c7_m2_r2_frame_arrays(), description=toy)
    add_fixture("pass_toy_c7_m2_r2_exact_povm", graph="C7",
                representation="povm_effects", m=2, rank=2, local_dimension=2,
                layout="sparse", arithmetic="exact_rational",
                effects_rank="one",
                arrays=toy_c7_m2_r2_povm_arrays(),
                description="Toy C7 non-uniform POVM: A_0^0=E00, A_0^2=E11; A_1^0=E11, A_1^2=E00; rho=diag(9/25,16/25).")
    add_fixture("pass_toy_c7_m2_r2_exact_operators", graph="C7",
                representation="psd_operators", m=2, rank=2, local_dimension=2,
                layout="sparse", arithmetic="exact_rational",
                effects_rank="one",
                arrays=toy_c7_m2_r2_operators_arrays(),
                description="Toy C7 non-uniform CLMW operators beta_i^u = w_i^u (w_i^u)^T.")
    add_fixture("pass_toy_c7_m3_r1_exact_frame_npy", graph="C7",
                representation="frame_rank1", m=3, rank=1, local_dimension=1,
                layout="dense", arithmetic="exact_rational",
                arrays=toy_c7_m3_r1_dense_exact_frame_arrays(),
                file_format="npy",
                description="Toy C7 classical m=3 rank-1 frame on independent set {0,2,4}; arrays stored as .npy.")

    desc_m10 = ("Baseline m=10 code on C7^strong2 from a maximum independent set "
                "(rank 4; message i puts basis label j on independent-set vertex "
                "(i+j) mod 10). Passing m=10 fixture is a consistency baseline, not an m=11 claim.")
    add_fixture("pass_c7sq_m10_r4_exact_frame", graph="C7_box_C7",
                representation="frame_rank1", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="exact_rational",
                arrays=c7sq_exact_frame_m10_arrays(), description=desc_m10)
    add_fixture("pass_c7sq_m10_r4_exact_povm", graph="C7_box_C7",
                representation="povm_effects", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="exact_rational", effects_rank="one",
                arrays=c7sq_exact_povm_m10_arrays(), description=desc_m10)
    add_fixture("pass_c7sq_m10_r4_exact_operators", graph="C7_box_C7",
                representation="psd_operators", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="exact_rational", effects_rank="one",
                arrays=c7sq_exact_operators_m10_arrays(), description=desc_m10)
    add_fixture("pass_c7sq_m10_r4_float64_frame", graph="C7_box_C7",
                representation="frame_rank1", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="float64",
                arrays=c7sq_float_frame_m10_arrays(), description=desc_m10 + " float64 real.")
    add_fixture("pass_c7sq_m10_r4_complex128_frame", graph="C7_box_C7",
                representation="frame_rank1", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="complex128",
                arrays=c7sq_complex_frame_m10_arrays(),
                description=desc_m10 + " complex128 with per-site unit phases.")
    add_fixture("pass_c7sq_m10_r4_float64_povm", graph="C7_box_C7",
                representation="povm_effects", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="float64", effects_rank="one",
                arrays=c7sq_float_povm_m10_arrays(complex_case=False),
                description=desc_m10 + " POVM effects E_jj, rho=I/4, float64.")
    add_fixture("pass_c7sq_m10_r4_complex128_povm", graph="C7_box_C7",
                representation="povm_effects", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="complex128", effects_rank="one",
                arrays=c7sq_float_povm_m10_arrays(complex_case=True),
                description=desc_m10 + " POVM effects conjugated by the 4x4 DFT unitary, complex128.")
    add_fixture("pass_c7sq_m10_r4_float64_operators", graph="C7_box_C7",
                representation="psd_operators", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="float64", effects_rank="one",
                arrays=c7sq_float_operators_m10_arrays(complex_case=False),
                description=desc_m10 + " CLMW operators beta_i^u=(1/4)E_jj, float64.")
    add_fixture("pass_c7sq_m10_r4_complex128_operators", graph="C7_box_C7",
                representation="psd_operators", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="complex128", effects_rank="one",
                arrays=c7sq_float_operators_m10_arrays(complex_case=True),
                description=desc_m10 + " CLMW operators beta_i^u=(1/4) v_j v_j^*, v_j=DFT4 columns, complex128.")

    # ------------------------- bad fixtures -------------------------
    add_fixture("bad_nonpsd_effect", graph="C7",
                representation="povm_effects", m=1, rank=2, local_dimension=2,
                layout="dense", arithmetic="exact_rational", effects_rank="general",
                arrays=bad_nonpsd_effect_arrays(),
                expected_verdict="FAIL", expected_failed_checks=["psd"],
                description="m=1, rho=I/2, sum of effects I exactly, but A_0^0=diag(-1/100,101/100), A_0^1=diag(101/100,-1/100) are not PSD.")
    add_fixture("bad_nonpsd_rho", graph="C7",
                representation="povm_effects", m=1, rank=2, local_dimension=2,
                layout="dense", arithmetic="exact_rational", effects_rank="general",
                arrays=bad_nonpsd_rho_arrays(),
                expected_verdict="FAIL", expected_failed_checks=["psd"],
                description="m=1, effects E00,E11 sum to I, but rho=diag(-1/4,5/4) is not PSD (trace 1, rank 2).")
    add_fixture("bad_unequal_sums_frame", graph="C7",
                representation="frame_rank1", m=2, rank=2, local_dimension=2,
                layout="dense", arithmetic="exact_rational",
                arrays=bad_unequal_sums_frame_arrays(),
                expected_verdict="FAIL", expected_failed_checks=["completeness"],
                description="Message 0 frame sum diag(9/25,16/25); message 1 frame sum diag(9/25,9/25).")
    add_fixture("bad_unequal_sums_povm", graph="C7",
                representation="povm_effects", m=2, rank=2, local_dimension=2,
                layout="sparse", arithmetic="exact_rational", effects_rank="one",
                arrays=bad_unequal_sums_povm_arrays(),
                expected_verdict="FAIL", expected_failed_checks=["completeness"],
                description="Message 1 effects sum to diag(1/2,1), not I_2.")
    add_fixture("bad_confusable_overlap_frame", graph="C7_box_C7",
                representation="frame_rank1", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="exact_rational",
                arrays=c7sq_exact_frame_m10_arrays(permute_message0=True),
                expected_verdict="FAIL", expected_failed_checks=["gram_orthogonality"],
                description="Message 0 basis labels cyclically permuted: frame sums equal but overlaps occur at shared confusable vertices (e.g. messages 0 and 9 at INDEP10[0], inner product 1/4).")
    add_fixture("bad_confusable_overlap_povm", graph="C7_box_C7",
                representation="povm_effects", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="exact_rational", effects_rank="one",
                arrays=c7sq_exact_povm_m10_arrays(permute_message0=True),
                expected_verdict="FAIL", expected_failed_checks=["gram_orthogonality"],
                description="POVM variant: message 0 effects permuted; completeness holds, but beta_0 INDEP10[0] and beta_9 INDEP10[0] overlap (Gram Tr = 1/16).")
    add_fixture("bad_wrong_shape", graph="C7",
                representation="frame_rank1", m=2, rank=2, local_dimension=2,
                layout="sparse", arithmetic="exact_rational",
                arrays=toy_c7_m2_r2_frame_arrays(),
                overrides={"vectors_num": {"shape": [4, 3]}},
                expected_verdict="FAIL", expected_failed_checks=["arrays_shape"],
                description="Manifest declares vectors_num shape [4,3] but the stored array is [4,2].")
    add_fixture("bad_dimension_mismatch", graph="C7",
                representation="povm_effects", m=2, rank=2, local_dimension=3,
                layout="sparse", arithmetic="exact_rational", effects_rank="one",
                arrays=toy_c7_m2_r2_povm_arrays(),
                expected_verdict="FAIL", expected_failed_checks=["structure"],
                description="Manifest local_dimension=3 but rho/effects are 2x2.")
    add_fixture("bad_trace_unnormalized", graph="C7",
                representation="frame_rank1", m=3, rank=1, local_dimension=1,
                layout="dense", arithmetic="exact_rational",
                arrays=toy_c7_m3_r1_dense_exact_frame_arrays(weight=2),
                expected_verdict="FAIL", expected_failed_checks=["trace_normalization"],
                description="Classical rank-1 frame with weight 2: rho=[4], trace 4 instead of 1.")
    add_fixture("bad_hash_mismatch", graph="C7",
                representation="frame_rank1", m=3, rank=1, local_dimension=1,
                layout="dense", arithmetic="exact_rational",
                arrays=toy_c7_m3_r1_dense_exact_frame_arrays(),
                file_format="npy",
                overrides={"vectors_num": {"sha256": "0" * 64}},
                expected_verdict="FAIL", expected_failed_checks=["arrays_sha256"],
                description="Manifest array sha256 for vectors_num replaced by 64 zeros.")
    add_fixture("bad_rank_declaration", graph="C7",
                representation="povm_effects", m=1, rank=2, local_dimension=2,
                layout="dense", arithmetic="exact_rational", effects_rank="general",
                arrays=bad_rank_declaration_arrays(),
                expected_verdict="FAIL", expected_failed_checks=["rank_declared"],
                description="rho=diag(1,0) has rank 1 but manifest declares rank 2.")
    add_fixture("bad_rank_one_violation", graph="C7",
                representation="povm_effects", m=1, rank=2, local_dimension=2,
                layout="dense", arithmetic="exact_rational", effects_rank="one",
                arrays=bad_rank_one_violation_arrays(),
                expected_verdict="FAIL", expected_failed_checks=["rank_one_consistency"],
                description="effects_rank='one' but A_0^0=I_2 has rank 2.")
    add_fixture("bad_nonhermitian_effect", graph="C7",
                representation="povm_effects", m=1, rank=2, local_dimension=2,
                layout="dense", arithmetic="float64", effects_rank="general",
                arrays=bad_nonhermitian_effect_arrays(),
                expected_verdict="FAIL", expected_failed_checks=["hermitian"],
                description="float64 effects A_0=[[1,0.01],[0,0]], A_1=[[0,-0.01],[0,1]] sum to I but are not Hermitian.")
    add_fixture("bad_near_conflict_1e-9_frame", graph="C7_box_C7",
                representation="frame_rank1", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="float64",
                arrays=c7sq_float_frame_near_conflict(),
                expected_verdict="FAIL", expected_failed_checks=["gram_orthogonality"],
                description="float64 frame with a 5e-10 * e_1 perturbation at message 0 / INDEP10[0]: Gram residual ~2.5e-10 > 1e-12 (and completeness also perturbed at ~2.5e-10).")
    add_fixture("bad_missing_array_key", graph="C7",
                representation="frame_rank1", m=2, rank=2, local_dimension=2,
                layout="sparse", arithmetic="exact_rational",
                arrays=toy_c7_m2_r2_frame_arrays(), omit_keys=("vectors_den",),
                expected_verdict="FAIL", expected_failed_checks=["arrays_load"],
                description="Manifest references vectors_den but the npz archive omits it.")
    add_fixture("bad_dtype_mismatch", graph="C7_box_C7",
                representation="frame_rank1", m=10, rank=4, local_dimension=4,
                layout="dense", arithmetic="float64",
                arrays=c7sq_float_frame_m10_arrays(),
                overrides={"vectors": {"dtype": "complex128"}},
                expected_verdict="FAIL", expected_failed_checks=["arrays_dtype"],
                description="Manifest declares vectors dtype complex128 but the stored array is float64.")

    # index
    with open(FIX / "index.json", "w", encoding="utf-8") as fh:
        json.dump({
            "suite": "w04-povm-verifier-fixtures-v1",
            "generator": "make_fixtures.py",
            "fixtures": FIXTURES,
            "graph_invariants": {
                "C7": {"vertices": 7, "ordered_confusable_pairs": 21, "edges": 7},
                "C7_box_C7": {"vertices": 49, "ordered_confusable_pairs": 441, "edges": 196,
                              "closed_neighborhood_size": 9},
            },
        }, fh, indent=2, sort_keys=True)
        fh.write("\n")

    n_pass = sum(1 for f in FIXTURES if f["expected_verdict"] == "PASS")
    n_fail = len(FIXTURES) - n_pass
    print("wrote %d fixtures (%d expected PASS, %d expected FAIL) under %s"
          % (len(FIXTURES), n_pass, n_fail, FIX))
    return 0


if __name__ == "__main__":
    sys.exit(main())
