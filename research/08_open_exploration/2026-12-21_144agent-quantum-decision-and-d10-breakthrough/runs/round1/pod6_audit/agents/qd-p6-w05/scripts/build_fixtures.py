#!/usr/bin/env python3
"""Deterministic adversarial fixture builder for the pinned `povm_code` path.

Agent: qd-p6-w05 (Pod 6 independent adversarial auditor), campaign 2026-12-21.

Writes ONLY under this agent directory:
  fixtures/arrays/*.npz   small deterministic arrays
  fixtures/cases/*.json   manifests whose intended contract verdict is known
  fixtures/holes/*.json   manifests probing contract gaps (expected rejected)
  fixtures/spec.json      fixture index, hashes and expected outcomes

Every npz is written with fixed zip timestamps / attributes so rebuilding is
byte-for-byte reproducible.  The builder cleans stale *.json / *.npz files in
its own fixtures subdirectories before writing.

Expected `failed_checks` lists are derived by reading the pinned verifier
`checks/verify_lower_and_quantum.py` v1.1.0 (sha256 da0a578a...), not by
copying verifier output: check order, duplicated check names for malformed
vectors, and `nan_to_num` fall-through are all intentional findings.
"""
from __future__ import annotations

import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent.parent
FIX_DIR = AGENT_DIR / "fixtures"
CASES_DIR = FIX_DIR / "cases"
HOLES_DIR = FIX_DIR / "holes"
ARRAYS_DIR = FIX_DIR / "arrays"

VERIFIER_REL = "checks/verify_lower_and_quantum.py"
PINNED_VERIFIER_SHA256 = "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"

SITES = [[x, y] for x in range(7) for y in range(7)]
INDEP = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
COMPLEX = np.complex128
SITE_COUNT = 49


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def site_index(p):
    return p[0] * 7 + p[1]


def confusable(a, b):
    dx = abs(a[0] - b[0])
    dy = abs(a[1] - b[1])
    return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1


# ---------------------------------------------------------------------------
# Deterministic npz writer
# ---------------------------------------------------------------------------

def npz_bytes(mapping) -> bytes:
    """Return a deterministic npz archive for an ordered mapping name -> array."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_STORED) as zf:
        for name, arr in mapping.items():
            arr = np.asarray(arr)
            payload = io.BytesIO()
            # allow_pickle=True is required only to build the pickle-trap fixture.
            np.save(payload, arr, allow_pickle=True)
            info = zipfile.ZipInfo(name + ".npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_STORED
            info.create_system = 3
            info.external_attr = 0o600 << 16
            zf.writestr(info, payload.getvalue())
    return buf.getvalue()


def reset_fixture_dir(d: Path, pattern: str) -> None:
    d.mkdir(parents=True, exist_ok=True)
    for p in sorted(d.glob(pattern)):
        if p.is_file():
            p.unlink()


def write_array_file(name: str, mapping) -> str:
    """Write fixtures/arrays/<name>.npz and return its sha256."""
    assert "/" not in name and name.endswith(".npz")
    path = ARRAYS_DIR / name
    path.write_bytes(npz_bytes(mapping))
    return sha256_file(path)


def write_raw_array_file(name: str, raw: bytes) -> str:
    assert "/" not in name
    path = ARRAYS_DIR / name
    path.write_bytes(raw)
    return sha256_file(path)


# ---------------------------------------------------------------------------
# Base quantum states / effects
# ---------------------------------------------------------------------------

def rho_1():
    return np.array([[1.0 + 0.0j]], dtype=COMPLEX)


def classical_effects(m=10, scale=1.0):
    """Rank-1 classical independent-set effects; messages >= 10 stay zero."""
    eff = np.zeros((m, SITE_COUNT, 1, 1), dtype=COMPLEX)
    for i in range(min(m, 10)):
        eff[i, site_index(INDEP[i]), 0, 0] = scale
    return eff


def swap_rank2_effects():
    """m=2 rank-2 control: two non-confusable sites, orthogonal swaps."""
    eff = np.zeros((2, SITE_COUNT, 2, 2), dtype=COMPLEX)
    p0 = site_index((0, 0))
    p3 = site_index((3, 3))
    proj0 = np.array([[0.5, 0.0], [0.0, 0.0]], dtype=COMPLEX)
    proj1 = np.array([[0.0, 0.0], [0.0, 0.5]], dtype=COMPLEX)
    eff[0, p0] = proj0
    eff[0, p3] = proj1
    eff[1, p0] = proj1
    eff[1, p3] = proj0
    return eff


def rho_2():
    return np.eye(2, dtype=COMPLEX) / 2.0


def diag2(a, b):
    return np.array([[a, 0.0], [0.0, b]], dtype=COMPLEX)


# ---------------------------------------------------------------------------
# Fixture registration helpers
# ---------------------------------------------------------------------------

CASE_ENTRIES = []


def E_CONTROL():
    return {
        "verdict": "control_checked_ok",
        "returncode": 0,
        "ok": True,
        "accepted": False,
        "status": "checked_noncertificate",
        "failed_checks": [],
    }


def E_REJECT(failed):
    return {
        "verdict": "reject",
        "returncode": 1,
        "ok": False,
        "accepted": False,
        "status": "rejected",
        "failed_checks": list(failed),
    }


def E_REJECT_HOLE():
    # Contract requires rejection; the exact failed-check set is the verifier's
    # choice (any non-empty failing set), so only the verdict is asserted.
    return {
        "verdict": "reject",
        "returncode": 1,
        "ok": False,
        "accepted": False,
        "status": "rejected",
        "failed_checks": None,
    }


def mk(case_id, array_name=None, *, arr_sha=None, claim_type="povm_control", m=10, rank=1,
       local_dim=1, graph="C7\u22a0\u00b2", sites=None, data_extra=None,
       data_override=None, data_drop=(), overrides=None, drop=()):
    """Build a canonical povm_code manifest."""
    if data_override is not None:
        data = data_override
    else:
        data = {"path": f"../arrays/{array_name}", "sha256": arr_sha}
        if data_extra:
            data.update(data_extra)
        for key in data_drop:
            data.pop(key, None)
    obj = {
        "manifest_kind": "povm_code",
        "claim_id": f"w05-{case_id}",
        "claim": f"adversarial fixture {case_id}",
        "claim_type": claim_type,
        "graph": graph,
        "m": m,
        "rank": rank,
        "local_dimension": local_dim,
        "sites": SITES if sites is None else sites,
        "data": data,
    }
    if overrides:
        obj.update(overrides)
    for key in drop:
        obj.pop(key, None)
    return obj


def register(case_id, category, description, obj=None, raw_text=None, dirname="cases",
             array_files=(), expected=None, requirement="", pinned_predicted=None):
    target_dir = CASES_DIR if dirname == "cases" else HOLES_DIR
    path = target_dir / f"{case_id}.json"
    if obj is not None:
        text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    else:
        assert raw_text is not None
        text = raw_text
    path.write_text(text, encoding="utf-8")
    refs = []
    for fname in array_files:
        ap = ARRAYS_DIR / fname
        refs.append({"path": f"fixtures/arrays/{fname}", "sha256": sha256_file(ap)})
    entry = {
        "case_id": case_id,
        "category": category,
        "description": description,
        "manifest": f"fixtures/{dirname}/{case_id}.json",
        "manifest_sha256": sha256_file(path),
        "arrays": refs,
        "expected": expected if expected is not None else E_REJECT([]),
        "requirement": requirement,
    }
    if pinned_predicted is not None:
        entry["pinned_verifier_predicted_actual"] = pinned_predicted
    CASE_ENTRIES.append(entry)
    return entry


def add(case_id, category, description, manifest, array_files, expected, requirement=""):
    return register(case_id, category, description, obj=manifest,
                    array_files=array_files, expected=expected, requirement=requirement)


# ---------------------------------------------------------------------------
# Build arrays and fixtures
# ---------------------------------------------------------------------------

def build():
    for d in (CASES_DIR, HOLES_DIR, ARRAYS_DIR):
        d.mkdir(parents=True, exist_ok=True)
    reset_fixture_dir(CASES_DIR, "*.json")
    reset_fixture_dir(HOLES_DIR, "*.json")
    reset_fixture_dir(ARRAYS_DIR, "*.npz")
    CASE_ENTRIES.clear()

    # ---- array library -----------------------------------------------------
    sh_classical = write_array_file("classical_m10.npz",
                                    {"rho": rho_1(), "effects": classical_effects(10)})

    vec_ok = np.zeros((10, SITE_COUNT, 1), dtype=COMPLEX)
    for i in range(10):
        vec_ok[i, site_index(INDEP[i]), 0] = 1.0
    sh_vec_ok = write_array_file("classical_m10_vectors_ok.npz",
                                 {"rho": rho_1(), "effects": classical_effects(10), "vectors": vec_ok})

    sh_perm = write_array_file("classical_m10_permuted.npz",
                               {"rho": rho_1(), "effects": classical_effects(10)[:, ::-1]})

    eff_dup = np.zeros((11, SITE_COUNT, 1, 1), dtype=COMPLEX)
    eff_dup[:10] = classical_effects(10)
    eff_dup[10, site_index(INDEP[0]), 0, 0] = 1.0  # duplicate site -> confusable overlap
    sh_dup = write_array_file("m11_duplicate_site.npz", {"rho": rho_1(), "effects": eff_dup})

    eff_under = np.zeros((12, SITE_COUNT, 1, 1), dtype=COMPLEX)
    eff_under[:10] = classical_effects(10)
    sh_under = write_array_file("m12_underfilled.npz", {"rho": rho_1(), "effects": eff_under})

    sh_m0 = write_array_file("zero_messages_m0.npz",
                             {"rho": rho_1(), "effects": np.zeros((0, SITE_COUNT, 1, 1), dtype=COMPLEX)})

    sh_swap = write_array_file("rank2_m2.npz",
                               {"rho": rho_2(), "effects": swap_rank2_effects()})

    eff_rank_num = np.zeros((1, SITE_COUNT, 2, 2), dtype=COMPLEX)
    eff_rank_num[0, site_index((0, 0))] = diag2(1.0, 0.0)
    sh_rank_num = write_array_file("rank2_numeric_rank1.npz",
                                   {"rho": diag2(1.0, 0.0), "effects": eff_rank_num})

    eff_localdim = np.zeros((1, SITE_COUNT, 2, 2), dtype=COMPLEX)
    eff_localdim[0, site_index((0, 0))] = np.eye(2, dtype=COMPLEX) / 2.0
    sh_localdim_lt = write_array_file("rank2_localdim_lt.npz",
                                      {"rho": rho_2(), "effects": eff_localdim})

    eff_rho_neg = np.zeros((1, SITE_COUNT, 2, 2), dtype=COMPLEX)
    eff_rho_neg[0, site_index((0, 0))] = np.eye(2, dtype=COMPLEX) / 2.0
    sh_rho_neg = write_array_file("rank2_rho_negative.npz",
                                  {"rho": diag2(1.5, -0.5), "effects": eff_rho_neg})

    # Hermiticity violation: rho == effect, both non-Hermitian by 0.2.
    rho_joint = np.array([[0.5, 0.0], [0.2, 0.5]], dtype=COMPLEX)
    eff_joint = np.zeros((1, SITE_COUNT, 2, 2), dtype=COMPLEX)
    eff_joint[0, site_index((0, 0))] = rho_joint
    sh_herm_joint = write_array_file("herm_joint_rho_effects.npz",
                                     {"rho": rho_joint, "effects": eff_joint})

    # Hermiticity violation only in rho; Hermitian effects cannot sum to it.
    rho_rho_only = np.array([[0.5, 0.1], [0.0, 0.5]], dtype=COMPLEX)
    sh_herm_rho_only = write_array_file("herm_rho_only.npz",
                                        {"rho": rho_rho_only, "effects": swap_rank2_effects()})

    # Hermiticity violation only in effects: anti-Hermitian parts cancel in the
    # sum and are small enough that the symmetrized PSD minimum stays > -1e-9.
    eps = 1e-5
    eff_herm_only = np.zeros((1, SITE_COUNT, 2, 2), dtype=COMPLEX)
    p0 = site_index((0, 0))
    p3 = site_index((3, 3))
    eff_herm_only[0, p0] = np.array([[0.5, 0.0], [eps, 0.0]], dtype=COMPLEX)
    eff_herm_only[0, p3] = np.array([[0.0, 0.0], [-eps, 0.5]], dtype=COMPLEX)
    sh_herm_eff_only = write_array_file("herm_effects_only.npz",
                                        {"rho": diag2(0.5, 0.5), "effects": eff_herm_only})

    eff_neg = classical_effects(10)
    eff_neg[0, site_index(INDEP[0]), 0, 0] = -1.0
    sh_eff_neg = write_array_file("effects_negative.npz",
                                  {"rho": rho_1(), "effects": eff_neg})

    sh_trace_gt = write_array_file("trace_gt_one.npz",
                                   {"rho": np.array([[2.0]], dtype=COMPLEX),
                                    "effects": classical_effects(10, scale=2.0)})

    sh_trace_lt = write_array_file("trace_lt_one.npz",
                                   {"rho": np.array([[0.5]], dtype=COMPLEX),
                                    "effects": classical_effects(10, scale=0.5)})

    sh_rho_nan = write_array_file("rho_nan.npz",
                                  {"rho": np.array([[np.nan]], dtype=np.float64),
                                   "effects": classical_effects(10)})
    sh_rho_inf = write_array_file("rho_posinf.npz",
                                  {"rho": np.array([[np.inf]], dtype=np.float64),
                                   "effects": classical_effects(10)})
    eff_inf = classical_effects(10)
    eff_inf[0, site_index(INDEP[0]), 0, 0] = np.inf
    sh_eff_inf = write_array_file("effects_posinf.npz", {"rho": rho_1(), "effects": eff_inf})
    eff_nan = classical_effects(10)
    eff_nan[0, site_index(INDEP[0]), 0, 0] = np.nan
    sh_eff_nan = write_array_file("effects_nan.npz", {"rho": rho_1(), "effects": eff_nan})

    vec_bad_shape = np.zeros((10, SITE_COUNT, 2), dtype=COMPLEX)
    sh_vec_bad_shape = write_array_file("vectors_wrong_shape.npz",
                                        {"rho": rho_1(), "effects": classical_effects(10),
                                         "vectors": vec_bad_shape})

    vec_bad_dtype = np.full((10, SITE_COUNT, 1), "x", dtype="<U1")
    sh_vec_bad_dtype = write_array_file("vectors_wrong_dtype.npz",
                                        {"rho": rho_1(), "effects": classical_effects(10),
                                         "vectors": vec_bad_dtype})

    vec_inconsistent = vec_ok.copy()
    vec_inconsistent[0, site_index(INDEP[0]), 0] = 2.0  # outer product 4 vs effect 1
    sh_vec_inconsistent = write_array_file("vectors_inconsistent.npz",
                                           {"rho": rho_1(), "effects": classical_effects(10),
                                            "vectors": vec_inconsistent})

    vec_nan = vec_ok.copy()
    vec_nan[0, site_index(INDEP[0]), 0] = np.nan
    sh_vec_nan = write_array_file("vectors_nan.npz",
                                  {"rho": rho_1(), "effects": classical_effects(10),
                                   "vectors": vec_nan})

    sh_rho_nonsquare = write_array_file("rho_nonsquare.npz",
                                        {"rho": np.ones((2, 3), dtype=COMPLEX),
                                         "effects": classical_effects(10)})
    sh_rho_ndim = write_array_file("rho_wrong_ndim.npz",
                                   {"rho": np.ones((1, 1, 1), dtype=COMPLEX),
                                    "effects": classical_effects(10)})
    sh_eff_site_axis = write_array_file("effects_wrong_site_axis.npz",
                                        {"rho": rho_1(),
                                         "effects": classical_effects(10)[:, :48]})
    sh_eff_m_axis = write_array_file("effects_wrong_m_axis.npz",
                                     {"rho": rho_1(),
                                      "effects": np.concatenate(
                                          [classical_effects(10),
                                           np.zeros((1, SITE_COUNT, 1, 1), dtype=COMPLEX)], axis=0)})
    sh_eff_rank_axis = write_array_file("effects_wrong_rank_axis.npz",
                                        {"rho": rho_1(),
                                         "effects": np.zeros((10, SITE_COUNT, 2, 2), dtype=COMPLEX)})

    sh_no_rho = write_array_file("no_rho_key.npz", {"effects": classical_effects(10)})
    sh_no_eff = write_array_file("no_effects_key.npz", {"rho": rho_1()})

    raw_corrupt = b"W05 corrupt npz sentinel: this is not a zip archive\n"
    sh_corrupt = write_raw_array_file("corrupt_not_npz.npz", raw_corrupt)

    obj_arr = np.empty((1,), dtype=object)
    obj_arr[0] = {"trap": "pickle"}
    sh_pickle = write_array_file("pickle_object.npz", {"rho": obj_arr})

    # A plain, unused file whose bytes never enter any manifest.
    (FIX_DIR / "README.txt").write_text(
        "Generated by scripts/build_fixtures.py; do not edit fixtures by hand.\n"
        "fixtures/cases/ = required contract suite; fixtures/holes/ = contract-gap probes.\n",
        encoding="utf-8")

    # ======================================================================
    # 1. Honest positive controls (schema-valid, accepted=false, exit 0)
    # ======================================================================
    add("control_m10_classical", "positive_control",
        "Honest partial control: rank-1 classical independent 10-set on C7\u22a0\u00b2.",
        mk("control_m10_classical", "classical_m10.npz", arr_sha=sh_classical),
        ["classical_m10.npz"], E_CONTROL(),
        "Schema-valid povm_control passes all checks (ok=true, exit 0) but accepted=false, status=checked_noncertificate.")

    add("control_rank2_m2", "positive_control",
        "Honest partial control: rank-2 m=2 swap POVM on two non-confusable sites.",
        mk("control_rank2_m2", "rank2_m2.npz", arr_sha=sh_swap, m=2, rank=2, local_dim=2),
        ["rank2_m2.npz"], E_CONTROL(),
        "Rank-2 control with orthogonal swapped effects passes all checks, not a certificate.")

    add("control_m10_classical_sites_permuted", "positive_control",
        "Honest control with reversed (permuted) 49-site list and matching effect-axis permutation.",
        mk("control_m10_classical_sites_permuted", "classical_m10_permuted.npz", arr_sha=sh_perm,
           sites=list(reversed(SITES))),
        ["classical_m10_permuted.npz"], E_CONTROL(),
        "Schema allows any permutation of the 49 vertices; effect axis follows manifest sites.")

    add("control_m10_classical_with_vectors", "positive_control",
        "Classical m=10 control plus consistent rank-one vectors (effects == w w^H).",
        mk("control_m10_classical_with_vectors", "classical_m10_vectors_ok.npz", arr_sha=sh_vec_ok),
        ["classical_m10_vectors_ok.npz"], E_CONTROL(),
        "When rho, effects and vectors are all present and consistent, Gram residual 0 passes.")

    add("control_claim_type_case_whitespace", "positive_control",
        "Documented normalization: claim_type '  POVM_CONTROL  ' is stripped/lowercased before schema check.",
        mk("control_claim_type_case_whitespace", "classical_m10.npz", arr_sha=sh_classical,
           claim_type="  POVM_CONTROL  "),
        ["classical_m10.npz"], E_CONTROL(),
        "claim_type is normalized by strip().lower(); raw echoed in schema.claim_type detail.")

    add("control_graph_alias_c7_caret_2", "positive_control",
        "Documented graph alias: graph 'C7^2' is one of the accepted C7 strong-square spellings.",
        mk("control_graph_alias_c7_caret_2", "classical_m10.npz", arr_sha=sh_classical,
           graph="C7^2"),
        ["classical_m10.npz"], E_CONTROL(),
        "_is_c7_square accepts several aliases; only C7 strong C7 semantics are modeled.")

    # ======================================================================
    # 2. Non-povm claim types / schema identifiers
    # ======================================================================
    add("reject_claim_type_upper", "schema_claim_type",
        "claim_type='upper' is an NPA claim type, not a POVM claim type.",
        mk("reject_claim_type_upper", "classical_m10.npz", arr_sha=sh_classical, claim_type="upper"),
        ["classical_m10.npz"], E_REJECT(["schema.claim_type"]),
        "claim_type must be povm_m11_code or povm_control.")

    add("reject_claim_type_classical_code", "schema_claim_type",
        "claim_type='classical_m10_code' is not a recognized POVM claim type.",
        mk("reject_claim_type_classical_code", "classical_m10.npz", arr_sha=sh_classical,
           claim_type="classical_m10_code"),
        ["classical_m10.npz"], E_REJECT(["schema.claim_type"]),
        "claim_type must be povm_m11_code or povm_control.")

    add("reject_claim_type_missing", "schema_claim_type",
        "Manifest omits claim_type entirely.",
        mk("reject_claim_type_missing", "classical_m10.npz", arr_sha=sh_classical, drop=("claim_type",)),
        ["classical_m10.npz"], E_REJECT(["schema.claim_type"]),
        "Missing claim_type is not defaulted.")

    add("reject_claim_id_missing", "schema_claim_type",
        "Manifest omits claim_id (and has no witness_id/id alias).",
        mk("reject_claim_id_missing", "classical_m10.npz", arr_sha=sh_classical, drop=("claim_id",)),
        ["classical_m10.npz"], E_REJECT(["schema.claim_id"]),
        "claim_id must be a non-empty string.")

    add("reject_manifest_kind_unknown", "schema_claim_type",
        "manifest_kind='povm' is unknown; dispatcher returns structural schema.kind failure.",
        mk("reject_manifest_kind_unknown", "classical_m10.npz", arr_sha=sh_classical,
           overrides={"manifest_kind": "povm"}),
        ["classical_m10.npz"], E_REJECT(["schema.kind"]),
        "Only manifest_kind == povm_code enters the POVM verifier; unknown kinds are rejected.")

    add("reject_manifest_kind_missing", "schema_claim_type",
        "Manifest omits manifest_kind.",
        mk("reject_manifest_kind_missing", "classical_m10.npz", arr_sha=sh_classical,
           drop=("manifest_kind",)),
        ["classical_m10.npz"], E_REJECT(["schema.kind"]),
        "Missing manifest_kind is an unrecognized kind and rejected.")

    # ======================================================================
    # 3. Wrong graph / m / rank / local dimension
    # ======================================================================
    add("reject_graph_c5_square", "schema_graph_m",
        "Wrong graph C5\u22a0C5 (not C7 strong C7).",
        mk("reject_graph_c5_square", "classical_m10.npz", arr_sha=sh_classical, graph="C5\u22a0C5"),
        ["classical_m10.npz"], E_REJECT(["schema.graph_c7_square"]),
        "Only the C7 strong square is accepted.")

    add("reject_graph_c7_single", "schema_graph_m",
        "Wrong graph C7 (single copy, not C7\u22a0\u00b2).",
        mk("reject_graph_c7_single", "classical_m10.npz", arr_sha=sh_classical, graph="C7"),
        ["classical_m10.npz"], E_REJECT(["schema.graph_c7_square"]),
        "Only the C7 strong square is accepted.")

    add("reject_graph_nonstring", "schema_graph_m",
        "graph is a JSON list, not a string.",
        mk("reject_graph_nonstring", "classical_m10.npz", arr_sha=sh_classical, graph=["C7", "C7"]),
        ["classical_m10.npz"], E_REJECT(["schema.graph_c7_square"]),
        "Non-string graph is rejected.")

    add("reject_m_zero_control", "schema_graph_m",
        "m=0 on a control manifest; schema.m requires int >= 1.",
        mk("reject_m_zero_control", "zero_messages_m0.npz", arr_sha=sh_m0, m=0),
        ["zero_messages_m0.npz"], E_REJECT(["schema.m"]),
        "m must be an integer >= 1; the data block is skipped entirely when m is invalid.")

    add("reject_rank_zero", "schema_graph_m",
        "rank=0 is not a valid positive rank.",
        mk("reject_rank_zero", "classical_m10.npz", arr_sha=sh_classical, rank=0),
        ["classical_m10.npz"], E_REJECT(["schema.rank"]),
        "rank must be an integer >= 1.")

    add("reject_local_dimension_zero", "schema_graph_m",
        "local_dimension=0 with rank 1.",
        mk("reject_local_dimension_zero", "classical_m10.npz", arr_sha=sh_classical, local_dim=0),
        ["classical_m10.npz"],
        E_REJECT(["schema.local_dimension", "rho.local_dimension_ge_rank"]),
        "local_dimension must be >= 1 and >= rho dimension.")

    add("reject_local_dimension_missing", "schema_graph_m",
        "local_dimension (and D alias) omitted.",
        mk("reject_local_dimension_missing", "classical_m10.npz", arr_sha=sh_classical,
           drop=("local_dimension",)),
        ["classical_m10.npz"],
        E_REJECT(["schema.local_dimension", "rho.local_dimension_ge_rank"]),
        "local_dimension (or D) must be an integer >= 1; absent value fails >= rho_dim.")

    add("reject_m11_claim_with_m10_effects", "schema_graph_m",
        "claim_type=povm_m11_code but m=10 with ten valid classical effects.",
        mk("reject_m11_claim_with_m10_effects", "classical_m10.npz", arr_sha=sh_classical,
           claim_type="povm_m11_code", m=10),
        ["classical_m10.npz"], E_REJECT(["claim.m_equals_11"]),
        "povm_m11_code requires m == 11; otherwise checks pass but claim is rejected.")

    add("reject_m11_claim_with_m12_underfilled", "schema_graph_m",
        "claim_type=povm_m11_code with m=12 and only ten populated messages.",
        mk("reject_m11_claim_with_m12_underfilled", "m12_underfilled.npz", arr_sha=sh_under,
           claim_type="povm_m11_code", m=12),
        ["m12_underfilled.npz"],
        E_REJECT(["claim.m_equals_11", "completeness.equal_sum_to_rho"]),
        "m=12 fails claim.m_equals_11; messages 10/11 are empty and fail completeness.")

    add("reject_rank_declared_2_for_rank1_rho", "schema_graph_m",
        "Manifest declares rank=2/local_dimension=2 while rho is 1x1 rank 1.",
        mk("reject_rank_declared_2_for_rank1_rho", "classical_m10.npz", arr_sha=sh_classical,
           rank=2, local_dim=2),
        ["classical_m10.npz"],
        E_REJECT(["rho.dim_equals_rank", "rho.numeric_rank_equals_rank"]),
        "Declared rank must equal both rho dimension and numerical rank.")

    add("reject_rank_numeric_mismatch", "schema_graph_m",
        "m=1 control: rho=diag(1,0) is 2x2 with numeric rank 1 but manifest declares rank=2.",
        mk("reject_rank_numeric_mismatch", "rank2_numeric_rank1.npz", arr_sha=sh_rank_num,
           m=1, rank=2, local_dim=2),
        ["rank2_numeric_rank1.npz"], E_REJECT(["rho.numeric_rank_equals_rank"]),
        "rho dimension equals rank but its numerical rank (1) does not.")

    add("reject_local_dimension_lt_rank", "schema_graph_m",
        "m=1 control: rank=2, rho=2x2, but local_dimension=1 < rho_dim.",
        mk("reject_local_dimension_lt_rank", "rank2_localdim_lt.npz", arr_sha=sh_localdim_lt,
           m=1, rank=2, local_dim=1),
        ["rank2_localdim_lt.npz"], E_REJECT(["rho.local_dimension_ge_rank"]),
        "local_dimension must be >= rho dimension (rank).")

    # ======================================================================
    # 4. Sites
    # ======================================================================
    add("reject_sites_missing_one", "sites",
        "sites list contains only 48 of the 49 vertices.",
        mk("reject_sites_missing_one", "classical_m10.npz", arr_sha=sh_classical,
           sites=SITES[:48]),
        ["classical_m10.npz"], E_REJECT(["schema.sites_all_49_vertices"]),
        "sites must be a permutation of all 49 vertices; array checks are skipped when sites are invalid.")

    add("reject_sites_duplicate_vertex", "sites",
        "sites has length 49 but repeats (0,0) and omits one vertex.",
        mk("reject_sites_duplicate_vertex", "classical_m10.npz", arr_sha=sh_classical,
           sites=SITES[:48] + [SITES[0]]),
        ["classical_m10.npz"], E_REJECT(["schema.sites_all_49_vertices"]),
        "All 49 vertices must appear exactly once.")

    add("reject_sites_out_of_range", "sites",
        "sites replaces the last vertex with [0,7], outside 0..6.",
        mk("reject_sites_out_of_range", "classical_m10.npz", arr_sha=sh_classical,
           sites=SITES[:48] + [[0, 7]]),
        ["classical_m10.npz"], E_REJECT(["schema.sites_all_49_vertices"]),
        "Each coordinate must be a JSON integer in 0..6.")

    # ======================================================================
    # 5. File hash / data object / npz handling
    # ======================================================================
    add("reject_data_sha256_mismatch", "data_integrity",
        "Manifest declares sha256 = 64 zeros while the npz file is unchanged.",
        mk("reject_data_sha256_mismatch", "classical_m10.npz", arr_sha=sh_classical,
           data_extra={"sha256": "0" * 64}),
        ["classical_m10.npz"], E_REJECT(["data.sha256"]),
        "Arrays are still loaded and otherwise pass, but the file-hash mismatch rejects the manifest.")

    add("reject_data_path_missing", "data_integrity",
        "data object omits data.path.",
        mk("reject_data_path_missing", "classical_m10.npz", arr_sha=sh_classical,
           data_drop=("path",)),
        ["classical_m10.npz"], E_REJECT(["data.path"]),
        "data.path must be a non-empty string.")

    add("reject_arrays_file_missing", "data_integrity",
        "data.path points to a nonexistent npz under fixtures/arrays.",
        mk("reject_arrays_file_missing", data_override={
            "path": "../arrays/does_not_exist_w05.npz", "sha256": "0" * 64}),
        [], E_REJECT(["data.exists"]),
        "Missing arrays file fails data.exists before hash/array checks.")

    add("reject_npz_corrupt", "data_integrity",
        "data.path points to a non-zip sentinel file with a matching sha256.",
        mk("reject_npz_corrupt", "corrupt_not_npz.npz", arr_sha=sh_corrupt),
        ["corrupt_not_npz.npz"], E_REJECT(["data.load_npz"]),
        "np.load failure is caught and reported as data.load_npz; hash matched.")

    add("reject_npz_pickle_object", "data_integrity",
        "npz contains an object-dtype rho array; allow_pickle=False must refuse it.",
        mk("reject_npz_pickle_object", "pickle_object.npz", arr_sha=sh_pickle),
        ["pickle_object.npz"], E_REJECT(["data.load_npz"]),
        "np.load(allow_pickle=False) refuses the object array; failure is data.load_npz.")

    add("reject_rho_key_missing", "data_integrity",
        "npz has effects but no rho key; manifest uses default rho_key='rho'.",
        mk("reject_rho_key_missing", "no_rho_key.npz", arr_sha=sh_no_rho),
        ["no_rho_key.npz"],
        E_REJECT(["data.rho_present", "effects.shape_m_49_r_r"]),
        "Missing rho fails data.rho_present; effects shape cannot be checked without r. PSD/completeness/orthogonality are all skipped when effects shape fails.")

    add("reject_effects_key_missing", "data_integrity",
        "npz has rho only and no vectors; effects array is absent.",
        mk("reject_effects_key_missing", "no_effects_key.npz", arr_sha=sh_no_eff),
        ["no_effects_key.npz"], E_REJECT(["data.effects_present"]),
        "Missing effects (and no vectors to derive them) fails data.effects_present.")

    # ======================================================================
    # 6. Shapes and vectors
    # ======================================================================
    add("reject_rho_nonsquare_shape", "shapes_vectors",
        "rho has shape (2,3), not square.",
        mk("reject_rho_nonsquare_shape", "rho_nonsquare.npz", arr_sha=sh_rho_nonsquare),
        ["rho_nonsquare.npz"],
        E_REJECT(["rho.square", "effects.shape_m_49_r_r"]),
        "Non-square rho fails rho.square; with r unknown effects.shape also fails and PSD/completeness/orthogonality are skipped.")

    add("reject_rho_wrong_ndim", "shapes_vectors",
        "rho has shape (1,1,1), not 2-D.",
        mk("reject_rho_wrong_ndim", "rho_wrong_ndim.npz", arr_sha=sh_rho_ndim),
        ["rho_wrong_ndim.npz"],
        E_REJECT(["rho.square", "effects.shape_m_49_r_r"]),
        "3-D rho fails rho.square; with r unknown effects.shape also fails and PSD/completeness/orthogonality are skipped.")

    add("reject_effects_wrong_site_axis", "shapes_vectors",
        "effects has shape (10,48,1,1): wrong site axis length.",
        mk("reject_effects_wrong_site_axis", "effects_wrong_site_axis.npz", arr_sha=sh_eff_site_axis),
        ["effects_wrong_site_axis.npz"], E_REJECT(["effects.shape_m_49_r_r"]),
        "effects must be shaped (m,49,r,r); when the shape fails, PSD/completeness/orthogonality are skipped.")

    add("reject_effects_wrong_m_axis", "shapes_vectors",
        "effects has shape (11,49,1,1) while manifest m=10.",
        mk("reject_effects_wrong_m_axis", "effects_wrong_m_axis.npz", arr_sha=sh_eff_m_axis),
        ["effects_wrong_m_axis.npz"], E_REJECT(["effects.shape_m_49_r_r"]),
        "First effects axis must equal m.")

    add("reject_effects_wrong_rank_axis", "shapes_vectors",
        "effects has shape (10,49,2,2) while rho is 1x1 (r=1).",
        mk("reject_effects_wrong_rank_axis", "effects_wrong_rank_axis.npz", arr_sha=sh_eff_rank_axis),
        ["effects_wrong_rank_axis.npz"], E_REJECT(["effects.shape_m_49_r_r"]),
        "Effect matrix axes must equal rho dimension r.")

    add("reject_vectors_wrong_shape", "shapes_vectors",
        "vectors has shape (10,49,2) while r=1; check name is emitted twice.",
        mk("reject_vectors_wrong_shape", "vectors_wrong_shape.npz", arr_sha=sh_vec_bad_shape),
        ["vectors_wrong_shape.npz"],
        E_REJECT(["vectors.shape_m_49_r", "vectors.shape_m_49_r"]),
        "Malformed vectors add vectors.shape_m_49_r twice (initial shape check plus else branch).")

    add("reject_vectors_wrong_dtype", "shapes_vectors",
        "vectors has right shape (10,49,1) but unicode dtype '<U1'.",
        mk("reject_vectors_wrong_dtype", "vectors_wrong_dtype.npz", arr_sha=sh_vec_bad_dtype),
        ["vectors_wrong_dtype.npz"], E_REJECT(["vectors.shape_m_49_r"]),
        "Non-numeric vectors fail the second vectors.shape_m_49_r emission ('vectors invalid').")

    add("reject_vectors_inconsistent_with_effects", "shapes_vectors",
        "vectors entry doubled at message 0 / site (0,0): w w^H = 4 vs effect 1.",
        mk("reject_vectors_inconsistent_with_effects", "vectors_inconsistent.npz",
           arr_sha=sh_vec_inconsistent),
        ["vectors_inconsistent.npz"], E_REJECT(["gram.effects_equal_vectors_outer"]),
        "Gram residual max-abs = 3 > 1e-12 rejects the claimed rank-one vectors.")

    add("reject_vectors_nan", "shapes_vectors",
        "Consistent vectors except one NaN entry; no dedicated vectors.finite check exists.",
        mk("reject_vectors_nan", "vectors_nan.npz", arr_sha=sh_vec_nan),
        ["vectors_nan.npz"], E_REJECT(["gram.effects_equal_vectors_outer"]),
        "NaN vectors are caught only because the Gram residual becomes NaN and the <= comparison is false.")

    # ======================================================================
    # 7. Hermiticity / PSD / trace
    # ======================================================================
    add("reject_hermitian_joint_rho_effects", "hermitian_psd_trace",
        "m=1 rank-2 control with rho == effect == [[0.5,0],[0.2,0.5]] (non-Hermitian by 0.2).",
        mk("reject_hermitian_joint_rho_effects", "herm_joint_rho_effects.npz",
           arr_sha=sh_herm_joint, m=1, rank=2, local_dim=2),
        ["herm_joint_rho_effects.npz"], E_REJECT(["rho.hermitian", "effects.hermitian"]),
        "Both rho and the effect violate Hermiticity; PSD of the symmetrized parts passes.")

    add("reject_hermitian_rho_only", "hermitian_psd_trace",
        "m=2 rank-2 control with non-Hermitian rho=[[0.5,0.1],[0,0.5]] and Hermitian effects.",
        mk("reject_hermitian_rho_only", "herm_rho_only.npz", arr_sha=sh_herm_rho_only,
           m=2, rank=2, local_dim=2),
        ["herm_rho_only.npz"],
        E_REJECT(["rho.hermitian", "completeness.equal_sum_to_rho"]),
        "Hermitian effects cannot sum to a non-Hermitian rho; completeness residual 0.1 also fails.")

    add("reject_hermitian_effects_only", "hermitian_psd_trace",
        "m=1 rank-2 control: anti-Hermitian eps=1e-5 parts cancel in the sum; rho is Hermitian.",
        mk("reject_hermitian_effects_only", "herm_effects_only.npz", arr_sha=sh_herm_eff_only,
           m=1, rank=2, local_dim=2),
        ["herm_effects_only.npz"], E_REJECT(["effects.hermitian"]),
        "effects.hermitian fails at 1e-5; symmetrized min eig ~ -2.5e-11 passes PSD; completeness and rho pass.")

    add("reject_effects_negative_eigenvalue", "hermitian_psd_trace",
        "Classical control with one effect set to -1.0 at its support site.",
        mk("reject_effects_negative_eigenvalue", "effects_negative.npz", arr_sha=sh_eff_neg),
        ["effects_negative.npz"], E_REJECT(["effects.psd", "completeness.equal_sum_to_rho"]),
        "effects.psd fails (min eig -1); message-0 sum is -1 instead of rho=1 so completeness also fails.")

    add("reject_rho_negative_eigenvalue", "hermitian_psd_trace",
        "m=1 rank-2 control with rho=diag(1.5,-0.5) and PSD effects summing to I/2.",
        mk("reject_rho_negative_eigenvalue", "rank2_rho_negative.npz", arr_sha=sh_rho_neg,
           m=1, rank=2, local_dim=2),
        ["rank2_rho_negative.npz"],
        E_REJECT(["rho.psd", "rho.numeric_rank_equals_rank", "completeness.equal_sum_to_rho"]),
        "rho.psd fails (-0.5); numeric rank is 1 vs declared 2; PSD effects sum to I/2 not rho.")

    add("reject_rho_trace_gt_one", "hermitian_psd_trace",
        "Classical control scaled so rho=[[2.0]] and every message sums to 2.0.",
        mk("reject_rho_trace_gt_one", "trace_gt_one.npz", arr_sha=sh_trace_gt),
        ["trace_gt_one.npz"], E_REJECT(["rho.trace_one"]),
        "Only trace(rho)=2 fails; completeness, PSD and numeric rank still pass.")

    add("reject_rho_trace_lt_one", "hermitian_psd_trace",
        "Classical control scaled by 0.5 so rho=[[0.5]] and every message sums to 0.5.",
        mk("reject_rho_trace_lt_one", "trace_lt_one.npz", arr_sha=sh_trace_lt),
        ["trace_lt_one.npz"], E_REJECT(["rho.trace_one"]),
        "Only trace(rho)=0.5 fails; completeness, PSD and numeric rank still pass.")

    # ======================================================================
    # 8. NaN / Inf in arrays and in strict JSON
    # ======================================================================
    add("reject_rho_nan", "nonfinite",
        "rho=[[NaN]] (float64), classical effects.",
        mk("reject_rho_nan", "rho_nan.npz", arr_sha=sh_rho_nan),
        ["rho_nan.npz"],
        E_REJECT(["rho.finite", "rho.trace_one", "rho.numeric_rank_equals_rank",
                  "completeness.equal_sum_to_rho"]),
        "rho.finite fails; nan_to_num maps rho to 0, so trace, numeric rank and completeness also fail.")

    add("reject_rho_posinf", "nonfinite",
        "rho=[[+Inf]] (float64), classical effects.",
        mk("reject_rho_posinf", "rho_posinf.npz", arr_sha=sh_rho_inf),
        ["rho_posinf.npz"],
        E_REJECT(["rho.finite", "rho.trace_one", "rho.numeric_rank_equals_rank",
                  "completeness.equal_sum_to_rho"]),
        "rho.finite fails; nan_to_num maps +Inf to 0, so trace, numeric rank and completeness also fail.")

    add("reject_effects_posinf", "nonfinite",
        "One effect entry is +Inf at message 0 / site (0,0).",
        mk("reject_effects_posinf", "effects_posinf.npz", arr_sha=sh_eff_inf),
        ["effects_posinf.npz"], E_REJECT(["effects.finite", "completeness.equal_sum_to_rho"]),
        "effects.finite fails; +Inf becomes 0 after nan_to_num, so message 0 sum becomes 0 and completeness fails.")

    add("reject_effects_nan", "nonfinite",
        "One effect entry is NaN at message 0 / site (0,0).",
        mk("reject_effects_nan", "effects_nan.npz", arr_sha=sh_eff_nan),
        ["effects_nan.npz"], E_REJECT(["effects.finite", "completeness.equal_sum_to_rho"]),
        "effects.finite fails; NaN becomes 0 after nan_to_num, so completeness also fails.")

    # Raw JSON manifests with non-strict tokens: parse error before POVM dispatch.
    obj_json_nan = mk("reject_manifest_json_nan_token", "classical_m10.npz", arr_sha=sh_classical)
    text_json_nan = json.dumps(obj_json_nan, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    # replace the first occurrence of the JSON integer value for "rank" with NaN
    marker = '"rank": 1,'
    assert marker in text_json_nan
    text_json_nan = text_json_nan.replace(marker, '"rank": NaN,', 1)
    register("reject_manifest_json_nan_token", "nonfinite",
             "Manifest JSON contains the non-standard literal NaN for rank.",
             raw_text=text_json_nan, array_files=["classical_m10.npz"],
             expected=E_REJECT(["json.strict_parse"]),
             requirement="loads_strict rejects non-finite JSON constants before manifest dispatch.")

    obj_dup_key = mk("reject_manifest_json_duplicate_key", "classical_m10.npz", arr_sha=sh_classical)
    text_dup = json.dumps(obj_dup_key, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    marker = '"m": 10,'
    assert marker in text_dup
    text_dup = text_dup.replace(marker, '"m": 10,\n  "m": 10,', 1)
    register("reject_manifest_json_duplicate_key", "nonfinite",
             "Manifest JSON repeats the m key (duplicate object key).",
             raw_text=text_dup, array_files=["classical_m10.npz"],
             expected=E_REJECT(["json.strict_parse"]),
             requirement="loads_strict rejects duplicate JSON object keys before manifest dispatch.")

    # ======================================================================
    # 9. Confusable-pair orthogonality (m=11 rank-1 duplicate site)
    # ======================================================================
    add("reject_m11_duplicate_site_orthogonality", "orthogonality",
        "povm_m11_code rank-1: ten classical messages plus an 11th duplicating site (0,0).",
        mk("reject_m11_duplicate_site_orthogonality", "m11_duplicate_site.npz", arr_sha=sh_dup,
           claim_type="povm_m11_code", m=11),
        ["m11_duplicate_site.npz"], E_REJECT(["orthogonality.confusable_pairs_zero"]),
        "rho/effects/completeness all pass; only orthogonality on confusable pair (0,0),(0,0) fails with residual 1.0.")

    # ======================================================================
    # 10. Contract-gap probes (hole fixtures): required schema rejects data
    #     that is missing or not an object, but verify_povm() silently skips
    #     every array check when `data` is not a dict.
    # ======================================================================
    m11_common = dict(claim_type="povm_m11_code", m=11, rank=1, local_dim=1)
    hole_pred_m11 = {"returncode": 0, "ok": True, "accepted": True,
                     "status": "verified_m11_code", "failed_checks": []}
    hole_pred_control = {"returncode": 0, "ok": True, "accepted": False,
                         "status": "checked_noncertificate", "failed_checks": []}

    register("hole_missing_data_m11_claim", "verifier_hole",
             "povm_m11_code manifest with all schema fields valid but the required `data` field omitted.",
             obj=mk("hole_missing_data_m11_claim", drop=("data",), **m11_common),
             dirname="holes", array_files=(), expected=E_REJECT_HOLE(),
             requirement="Schema lists `data` as required; missing/non-dict data must not yield an accepted certificate.",
             pinned_predicted=hole_pred_m11)

    obj_null = mk("hole_data_null_m11_claim", **m11_common)
    obj_null["data"] = None
    register("hole_data_null_m11_claim", "verifier_hole",
             "povm_m11_code manifest whose `data` field is JSON null.",
             obj=obj_null, dirname="holes", array_files=(), expected=E_REJECT_HOLE(),
             requirement="`data` must be an object with path/sha256 and arrays; null must be rejected.",
             pinned_predicted=hole_pred_m11)

    obj_list = mk("hole_data_empty_list_m11_claim", **m11_common)
    obj_list["data"] = []
    register("hole_data_empty_list_m11_claim", "verifier_hole",
             "povm_m11_code manifest whose `data` field is an empty JSON list.",
             obj=obj_list, dirname="holes", array_files=(), expected=E_REJECT_HOLE(),
             requirement="`data` must be an object with path/sha256 and arrays; a list must be rejected.",
             pinned_predicted=hole_pred_m11)

    obj_str = mk("hole_data_string_m11_claim", **m11_common)
    obj_str["data"] = "not-an-object"
    register("hole_data_string_m11_claim", "verifier_hole",
             "povm_m11_code manifest whose `data` field is a string.",
             obj=obj_str, dirname="holes", array_files=(), expected=E_REJECT_HOLE(),
             requirement="`data` must be an object with path/sha256 and arrays; a string must be rejected.",
             pinned_predicted=hole_pred_m11)

    register("hole_missing_data_control", "verifier_hole",
             "povm_control manifest with `data` omitted; schema-invalid but may pass as checked_noncertificate.",
             obj=mk("hole_missing_data_control", drop=("data",), claim_type="povm_control",
                    m=10, rank=1, local_dim=1),
             dirname="holes", array_files=(), expected=E_REJECT_HOLE(),
             requirement="Even non-certificate controls must carry the required data object; absent data is schema-invalid.",
             pinned_predicted=hole_pred_control)

    # ---- write spec -------------------------------------------------------
    required = [c for c in CASE_ENTRIES if c["category"] != "verifier_hole"]
    holes = [c for c in CASE_ENTRIES if c["category"] == "verifier_hole"]
    spec = {
        "suite": "pod6-povm-code-adversarial-fixtures",
        "version": "1",
        "agent": "qd-p6-w05",
        "pod": "pod6_audit",
        "verifier": {"path": VERIFIER_REL, "pinned_sha256": PINNED_VERIFIER_SHA256},
        "interpreter": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
        "environment": {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"},
        "counts": {"required": len(required), "holes": len(holes), "total": len(CASE_ENTRIES)},
        "cases": CASE_ENTRIES,
    }
    (FIX_DIR / "spec.json").write_text(
        json.dumps(spec, indent=2, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"built {len(required)} required fixtures + {len(holes)} hole probes = {len(CASE_ENTRIES)} total")
    print(f"spec: {FIX_DIR / 'spec.json'}  sha256={sha256_file(FIX_DIR / 'spec.json')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(build())
