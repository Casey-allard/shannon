#!/usr/bin/env python3
"""Build synthetic, toy POVM/Gram fixtures for verifier-logic self-tests.

EVERYTHING WRITTEN BY THIS SCRIPT IS SYNTHETIC TOY TEST DATA.
None of these fixtures is a code on C7^{\\boxtimes 2}; none is an m=11 POVM
witness or any evidence about alpha*(C7^2) or Theta(C7).

Schema (per fixture directory, under fixtures/<fixture_id>/):
  matrices.npz : arrays rho, effects, gram (and frames when applicable)
  metadata.json: graph, declared m/n/r, per-array shape/dtype/nbytes/sha256,
                 matrices.npz sha256, expected verdict + expected failing checks

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_fixtures.py
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import shutil
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
FIXTURES_DIR = ROOT / "fixtures"

NOTICE = (
    "SYNTHETIC TOY FIXTURE ONLY. Constructed small-matrix test data for "
    "verifier logic (Hermiticity, positivity, completeness, rho-weighted "
    "orthogonality, Gram checks). NOT a code on C7 strong-square, NOT an "
    "m=11 POVM witness, and NOT evidence for or against alpha*(C7^2)=10/11 "
    "or any Theta(C7) bound."
)

TOY_GRAPH = {
    "name": "toy_claw_K1_6",
    "description": (
        "Synthetic toy graph: star/claw K_{1,6}. Vertex 0 is the centre; "
        "vertices 1..6 are leaves. Two vertices are confusable iff equal or "
        "joined by an edge (centre-leaf). Deliberately unrelated to C7."
    ),
    "synthetic": True,
    "n_vertices": 7,
    "edges": [[0, 1], [0, 2], [0, 3], [0, 4], [0, 5], [0, 6]],
}

# Tolerance contract exercised by these fixtures. The checker owns its own
# copy of these constants; manifest values are only a declaration for tests.
TOLERANCE_CONTRACT = {
    "orthogonality_frobenius_max": 1e-12,
    "gram_masked_entry_max_abs": 1e-12,
    "completeness_frobenius_max": 1e-12,
    "frames_completeness_frobenius_max": 1e-12,
    "hermitian_frobenius_max": 1e-12,
    "gram_consistency_frobenius_max": 1e-12,
    "psd_min_eigenvalue_floor": -1e-10,
}

LAMBDA = (1.0 / 3.0, 2.0 / 3.0)  # non-uniform Schmidt weights for r = 2
THETA = 0.37
PHI = 0.41


# --------------------------------------------------------------------------
# small numerical constructors (float64 / complex128; synthetic only)
# --------------------------------------------------------------------------

def rotation_unitary(theta: float, phi: float) -> np.ndarray:
    """Unitary 2x2 matrix with complex off-diagonal phases."""
    c, s = math.cos(theta), math.sin(theta)
    return np.array(
        [[c, -np.exp(1j * phi) * s],
         [np.exp(-1j * phi) * s, c]],
        dtype=np.complex128,
    )


def rho_from_basis(U: np.ndarray, weights) -> np.ndarray:
    w = np.asarray(weights, dtype=np.float64)
    return (U * w[None, :]) @ U.conj().T


def inv_sqrt_psd(rho: np.ndarray) -> np.ndarray:
    w, V = np.linalg.eigh((rho + rho.conj().T) * 0.5)
    if np.any(w <= 0.0):
        raise ValueError("rho is not positive definite")
    return (V / np.sqrt(w)[None, :]) @ V.conj().T


def effects_from_frames(V: np.ndarray, rho_inv_sqrt: np.ndarray) -> np.ndarray:
    """A_i^u = rho^{-1/2} v_i^u (v_i^u)^* rho^{-1/2}."""
    m, n, r = V.shape
    dtype = np.result_type(V.dtype, rho_inv_sqrt.dtype)
    A = np.zeros((m, n, r, r), dtype=dtype)
    for i in range(m):
        for u in range(n):
            v = V[i, u]
            if np.any(v != 0):
                beta = np.outer(v, v.conj())
                A[i, u] = rho_inv_sqrt @ beta @ rho_inv_sqrt
    return A


def gram_from_frames(V: np.ndarray) -> np.ndarray:
    """G[(i,u),(j,v)] = <v_i^u, v_j^v> (Hermitian PSD Gram matrix)."""
    m, n, r = V.shape
    Vc = V.reshape(m * n, r)
    return Vc @ Vc.conj().T


def disjoint_frames(U: np.ndarray, weights=LAMBDA) -> np.ndarray:
    """Classical rank-one frame code: message i uses leaves 1+2i, 2+2i with
    basis labels e0 (weight lambda_0) and e1 (weight lambda_1)."""
    m, n, r = 3, 7, 2
    V = np.zeros((m, n, r), dtype=U.dtype)
    for i in range(m):
        for a in range(r):
            u = 1 + 2 * i + a
            V[i, u, :] = U[:, a] * math.sqrt(weights[a])
    return V


def shared_perturbed_frames(delta: float) -> np.ndarray:
    """Real, diagonal base with messages 0 and 1 sharing leaf 1 on orthogonal
    labels, plus a controlled tiny non-orthogonal perturbation delta.

    msg0: leaf1 = sqrt(l0) e0, leaf2 = sqrt(l1) e1
    msg1: leaf1 = sqrt(l1) e1 + delta e0, leaf3 = sqrt(l0) e0 + delta' e1
    msg2: leaf5 = sqrt(l0) e0, leaf6 = sqrt(l1) e1
    with delta' = -sqrt(l1/l0) delta cancelling the off-diagonal of the
    frame-completeness sum. Leading masked overlap is sqrt(l0) |delta|.
    """
    lam0, lam1 = LAMBDA
    s0, s1 = math.sqrt(lam0), math.sqrt(lam1)
    dprime = -math.sqrt(lam1 / lam0) * delta
    V = np.zeros((3, 7, 2), dtype=np.float64)
    V[0, 1] = [s0, 0.0]
    V[0, 2] = [0.0, s1]
    V[1, 1] = [delta, s1]
    V[1, 3] = [s0, dprime]
    V[2, 5] = [s0, 0.0]
    V[2, 6] = [0.0, s1]
    return V


# --------------------------------------------------------------------------
# fixture specs
# --------------------------------------------------------------------------

def arrays_from_frames(V: np.ndarray, rho: np.ndarray,
                       effects=None, gram=None) -> dict:
    rinv = inv_sqrt_psd(rho)
    A = effects_from_frames(V, rinv) if effects is None else effects
    G = gram_from_frames(V) if gram is None else gram
    return {"rho": rho, "effects": A, "gram": G, "frames": V}


def build_specs() -> list[dict]:
    specs: list[dict] = []
    graph = copy.deepcopy(TOY_GRAPH)

    def add(fid, description, construction, m, r, arrays, verdict, failing,
            tamper_recorded_hash=None):
        specs.append({
            "fixture_id": fid,
            "description": description,
            "construction": construction,
            "label": "SYNTHETIC_TOY_FIXTURE_NOT_ALPHA_STAR_CLAIM",
            "synthetic": True,
            "m": m,
            "n": graph["n_vertices"],
            "r": r,
            "toy_graph": copy.deepcopy(graph),
            "arrays": arrays,
            "expected": {
                "verdict": verdict,
                "failing_checks": sorted(failing),
            },
            "tamper_recorded_hash": tamper_recorded_hash,
        })

    # ---- 1. positive real diagonal rank-one classical fixture -----------
    U_real = np.eye(2, dtype=np.float64)
    V = disjoint_frames(U_real)
    rho = rho_from_basis(U_real, LAMBDA)
    add(
        "good_real_diag_m3_r2",
        "Positive synthetic fixture: real diagonal rho=diag(1/3,2/3), rank-one "
        "frame realization of a trivial 3-message classical code on the toy "
        "claw (disjoint leaf pairs), effects = diagonal rank-one projectors.",
        "msg i in {0,1,2} uses leaves 1+2i (label e0, weight 1/3) and 2+2i "
        "(label e1, weight 2/3); rho=diag(1/3,2/3); centre effects are zero; "
        "A_i^u = rho^{-1/2} v_i^u (v_i^u)^* rho^{-1/2}.",
        3, 2, arrays_from_frames(V, rho), "pass", [],
    )

    # ---- 2. positive complex rotated fixture -----------------------------
    U = rotation_unitary(THETA, PHI)
    V = disjoint_frames(U)
    rho = rho_from_basis(U, LAMBDA)
    add(
        "good_complex_rotated_m3_r2",
        "Positive synthetic fixture: complex Hermitian non-diagonal "
        "rho=U diag(1/3,2/3) U^*, effects = U diag(e_a) U^* projectors. "
        "Exercises complex128 Hermitian/eigenvalue code paths.",
        "Same leaf assignment as good_real_diag_m3_r2 but in the rotated "
        "basis U[:,a] with U = [[cos t, -e^{i phi} sin t], "
        "[e^{-i phi} sin t, cos t]], t=0.37, phi=0.41.",
        3, 2, arrays_from_frames(V, rho), "pass", [],
    )

    # ---- 3. trivial r=1 classical fixture --------------------------------
    V1 = np.zeros((2, 7, 1), dtype=np.float64)
    V1[0, 1, 0] = 1.0
    V1[1, 2, 0] = 1.0
    rho1 = np.array([[1.0]], dtype=np.float64)
    add(
        "good_trivial_r1_m2",
        "Positive synthetic fixture: truly trivial rank-one classical code, "
        "local dimension r=1, two messages at nonadjacent leaves 1 and 2.",
        "rho=[[1]]; message 0 has scalar effect 1 at leaf 1; message 1 has "
        "scalar effect 1 at leaf 2; all other effects 0.",
        2, 1, arrays_from_frames(V1, rho1), "pass", [],
    )

    # ---- 4. tolerance-boundary positive control --------------------------
    Vb = shared_perturbed_frames(1e-12)
    rhob = np.diag(np.asarray(LAMBDA, dtype=np.float64))
    add(
        "boundary_good_below_tol",
        "Positive tolerance-boundary control (synthetic): same shared-leaf "
        "construction as bad_gram_residual_above_tol but with delta=1e-12, "
        "giving masked overlap ~5.7735e-13, strictly below the 1e-12 "
        "threshold; expected PASS under the declared tolerance contract.",
        "Messages 0 and 1 share leaf 1 on near-orthogonal labels; delta=1e-12, "
        "delta'=-sqrt(l1/l0) delta; all other checks exact to float64 roundoff.",
        3, 2, arrays_from_frames(Vb, rhob), "pass", [],
    )

    # ---- 5. bad: non-PSD effect ------------------------------------------
    V = disjoint_frames(U_real)
    rho = rho_from_basis(U_real, LAMBDA)
    base = arrays_from_frames(V, rho)
    A_bad = base["effects"].copy()
    A_bad[0, 1] = np.array([[1.2, 0.0], [0.0, -0.2]], dtype=np.float64)
    A_bad[0, 2] = np.array([[-0.2, 0.0], [0.0, 1.2]], dtype=np.float64)
    add(
        "bad_nonpsd_effect",
        "Negative synthetic fixture: effects of message 0 at leaves 1 and 2 "
        "are replaced by the indefinite Hermitian pair diag(1.2,-0.2) and "
        "diag(-0.2,1.2). They still sum to I_2, so ONLY effect positivity "
        "should fail (min eigenvalue -0.2).",
        "Good real base; effects[0,1]=diag(1.2,-0.2), "
        "effects[0,2]=diag(-0.2,1.2); rho/frames/gram remain the good base.",
        3, 2, {"rho": base["rho"], "effects": A_bad,
               "gram": base["gram"], "frames": base["frames"]},
        "fail", ["effects_psd"],
    )

    # ---- 6. bad: non-PSD Gram --------------------------------------------
    V = disjoint_frames(U)
    rho = rho_from_basis(U, LAMBDA)
    base = arrays_from_frames(V, rho)
    G_bad = base["gram"].copy()
    G_bad[0, 0] -= 0.5  # original diagonal entry is lambda_0 = 1/3
    add(
        "bad_nonpsd_gram",
        "Negative synthetic fixture: stored Gram matrix is perturbed on its "
        "(0,0) diagonal by -0.5 (entry becomes -1/6), making it non-PSD "
        "while effects/rho remain the good complex base. Checks gram_psd "
        "(and the auxiliary gram-vs-frames consistency check).",
        "Good complex base; gram[0,0] -= 0.5; no other array changed.",
        3, 2, {"rho": base["rho"], "effects": base["effects"],
               "gram": G_bad, "frames": base["frames"]},
        "fail", ["gram_consistency", "gram_psd"],
    )

    # ---- 7. bad: confusable overlap, same vertex -------------------------
    lam0, lam1 = LAMBDA
    s0, s1 = math.sqrt(lam0), math.sqrt(lam1)
    V = np.zeros((3, 7, 2), dtype=np.float64)
    V[0, 1] = [s0, 0.0]
    V[0, 2] = [0.0, s1]
    V[1, 1] = [s0, 0.0]      # same vertex leaf 1 and same label as message 0
    V[1, 3] = [0.0, s1]
    V[2, 5] = [s0, 0.0]
    V[2, 6] = [0.0, s1]
    rho = np.diag(np.asarray(LAMBDA, dtype=np.float64))
    add(
        "bad_confusable_overlap_same_vertex",
        "Negative synthetic fixture: messages 0 and 1 both place label e0 "
        "at the same leaf 1 (self-confusable vertex), giving a large "
        "confusable overlap lambda_0 = 1/3 in both effect orthogonality and "
        "the masked Gram entries; PSD/completeness/dimensions still hold.",
        "msg0: leaf1(e0,l0), leaf2(e1,l1); msg1: leaf1(e0,l0), "
        "leaf3(e1,l1); msg2: leaf5(e0,l0), leaf6(e1,l1).",
        3, 2, arrays_from_frames(V, rho), "fail",
        ["effect_orthogonality", "gram_residual"],
    )

    # ---- 8. bad: confusable overlap, adjacent distinct vertices ----------
    V = np.zeros((3, 7, 2), dtype=np.float64)
    V[0, 1] = [s0, 0.0]
    V[0, 2] = [0.0, s1]
    V[1, 3] = [s0, 0.0]
    V[1, 4] = [0.0, s1]
    V[2, 0] = [s0, 0.0]      # centre vertex 0, adjacent to every leaf
    V[2, 5] = [0.0, s1]
    add(
        "bad_confusable_overlap_adjacent",
        "Negative synthetic fixture: message 2 puts label e0 at the toy "
        "graph's centre vertex 0, which is adjacent to every leaf; it "
        "overlaps message 0 at leaf 1 and message 1 at leaf 3 with residual "
        "lambda_0 = 1/3. Tests the adjacency part of confusability, not "
        "only same-vertex overlap.",
        "msg0: leaves1,2; msg1: leaves3,4; msg2: centre0(e0,l0) and "
        "leaf5(e1,l1).",
        3, 2, arrays_from_frames(V, rho), "fail",
        ["effect_orthogonality", "gram_residual"],
    )

    # ---- 9. bad: unequal completeness sum --------------------------------
    V = disjoint_frames(U_real)
    V[2, 6] = [0.0, 0.0]     # drop message 2's label-e1 contribution
    rho = rho_from_basis(U_real, LAMBDA)
    add(
        "bad_unequal_completeness",
        "Negative synthetic fixture: message 2's frame/effect at leaf 6 is "
        "set to zero, so sum_u A_2^u = diag(1,0) != I_2 (Frobenius residual "
        "1) and sum_u v_2^u (v_2^u)^* = diag(1/3,0) != rho (residual 2/3). "
        "Positivity, orthogonality, Gram and dimensions remain valid.",
        "Good real base with frames[2,6,:]=0; effects and gram recomputed "
        "consistently from the modified frames.",
        3, 2, arrays_from_frames(V, rho), "fail",
        ["completeness", "frames_completeness"],
    )

    # ---- 10. bad: wrong dimension ----------------------------------------
    V = disjoint_frames(U)
    rho = rho_from_basis(U, LAMBDA)
    base = arrays_from_frames(V, rho)
    rho_bad_dim = np.array(
        [[0.40, 0.02 + 0.01j, 0.00],
         [0.02 - 0.01j, 0.35, 0.01j],
         [0.00, -0.01j, 0.25]],
        dtype=np.complex128,
    )
    add(
        "bad_wrong_dimension",
        "Negative synthetic fixture: rho is stored as a 3x3 positive "
        "definite matrix while effects/frames/gram are built for r=2 "
        "(m=3, n=7). Metadata honestly records rho shape (3,3) and hashes; "
        "only the semantic dimension check should fail, without crashing.",
        "Good complex base with rho replaced by rho_bad_dim (3x3).",
        3, 2, {"rho": rho_bad_dim, "effects": base["effects"],
               "gram": base["gram"], "frames": base["frames"]},
        "fail", ["dimensions"],
    )

    # ---- 11. bad: Gram/orthogonality residual above 1e-12 ----------------
    V = shared_perturbed_frames(1e-10)
    rho = np.diag(np.asarray(LAMBDA, dtype=np.float64))
    add(
        "bad_gram_residual_above_tol",
        "Negative synthetic fixture: shared-leaf construction with "
        "delta=1e-10 gives masked Gram/effect overlap ~sqrt(1/3)*1e-10 = "
        "5.7735e-11, which is above the 1e-12 orthogonality threshold while "
        "completeness residual (~3e-20) and all other checks remain well "
        "inside tolerance. Contrast with boundary_good_below_tol.",
        "Same as boundary_good_below_tol with delta=1e-10.",
        3, 2, arrays_from_frames(V, rho), "fail",
        ["effect_orthogonality", "gram_residual"],
    )

    # ---- 12. bad: metadata hash mismatch ---------------------------------
    V = disjoint_frames(U_real)
    rho = rho_from_basis(U_real, LAMBDA)
    add(
        "bad_hash_metadata_mismatch",
        "Negative synthetic integrity fixture: arrays are the good real "
        "base, but metadata.json deliberately records a wrong sha256 for "
        "the effects array (npz and metadata file hashes are otherwise "
        "consistent). Only metadata integrity should fail.",
        "Good real base; metadata arrays.effects.sha256 replaced by a stale "
        "wrong digest after hashing.",
        3, 2, arrays_from_frames(V, rho), "fail", ["metadata_integrity"],
        tamper_recorded_hash="effects",
    )

    return specs


# --------------------------------------------------------------------------
# writers
# --------------------------------------------------------------------------

def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def array_record(arr: np.ndarray) -> dict:
    arr = np.asarray(arr)
    return {
        "shape": [int(x) for x in arr.shape],
        "dtype": str(arr.dtype),
        "nbytes": int(arr.nbytes),
        "sha256": sha256_bytes(np.ascontiguousarray(arr).tobytes()),
    }


def write_fixture(spec: dict) -> dict:
    fid = spec["fixture_id"]
    fdir = FIXTURES_DIR / fid
    fdir.mkdir(parents=True, exist_ok=True)
    arrays = spec["arrays"]
    npz_path = fdir / "matrices.npz"
    np.savez(npz_path, **arrays)
    npz_sha = sha256_file(npz_path)

    meta = {
        "schema": "pod6-w21-synthetic-povm-gram-fixture-v1",
        "fixture_id": fid,
        "label": spec["label"],
        "synthetic": True,
        "notice": NOTICE,
        "description": spec["description"],
        "construction": spec["construction"],
        "toy_graph": spec["toy_graph"],
        "m": spec["m"],
        "n": spec["n"],
        "r": spec["r"],
        "npz_file": "matrices.npz",
        "npz_sha256": npz_sha,
        "npz_nbytes": int(npz_path.stat().st_size),
        "hash_rule": (
            "per-array sha256 is over C-contiguous raw array bytes as stored "
            "(np.ascontiguousarray(arr).tobytes()); shape and dtype are "
            "checked separately; npz_sha256 is over the matrices.npz file bytes"
        ),
        "arrays": {name: array_record(arrays[name]) for name in sorted(arrays)},
        "expected": spec["expected"],
    }
    if spec.get("tamper_recorded_hash"):
        target = spec["tamper_recorded_hash"]
        meta["arrays"][target]["sha256"] = sha256_bytes(
            b"deliberately-stale-wrong-metadata-digest"
        )
        meta["tamper_note"] = (
            "Recorded sha256 for array '%s' is deliberately wrong to test "
            "metadata integrity; all other hashes are correct." % target
        )
    meta_path = fdir / "metadata.json"
    meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return {
        "fixture_id": fid,
        "dir": fid,  # relative to the manifest directory (fixtures/)
        "label": spec["label"],
        "synthetic": True,
        "expected_verdict": spec["expected"]["verdict"],
        "expected_failing_checks": spec["expected"]["failing_checks"],
        "npz_sha256": npz_sha,
        "metadata_sha256": sha256_file(meta_path),
    }


def main() -> None:
    if FIXTURES_DIR.exists():
        # Only remove the generated fixtures directory inside this agent's dir.
        resolved = FIXTURES_DIR.resolve()
        if resolved.parent != ROOT.resolve() or resolved.name != "fixtures":
            raise RuntimeError("refusing to remove unexpected path %s" % resolved)
        shutil.rmtree(resolved)
    FIXTURES_DIR.mkdir(parents=True, exist_ok=True)

    specs = build_specs()
    entries = [write_fixture(spec) for spec in specs]

    manifest = {
        "schema": "pod6-w21-synthetic-povm-gram-manifest-v1",
        "notice": NOTICE,
        "generated_by": "build_fixtures.py",
        "synthetic_only": True,
        "claim_scope": (
            "Unit-test fixtures for POVM positivity/completeness/orthogonality "
            "and Gram PSD/residual logic only; NOT alpha*(C7^2) evidence."
        ),
        "tolerance_contract": TOLERANCE_CONTRACT,
        "check_names": [
            "metadata_integrity",
            "dimensions",
            "rho_hermitian",
            "rho_psd",
            "effects_hermitian",
            "effects_psd",
            "completeness",
            "effect_orthogonality",
            "gram_hermitian",
            "gram_psd",
            "gram_residual",
            "frames_completeness",
            "gram_consistency",
        ],
        "fixtures": entries,
    }
    manifest_path = FIXTURES_DIR / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    print("wrote %d fixtures under %s" % (len(entries), FIXTURES_DIR))
    for entry in entries:
        print("  %-38s expected=%s failing=%s" % (
            entry["fixture_id"], entry["expected_verdict"],
            ",".join(entry["expected_failing_checks"]) or "-"))


if __name__ == "__main__":
    main()
