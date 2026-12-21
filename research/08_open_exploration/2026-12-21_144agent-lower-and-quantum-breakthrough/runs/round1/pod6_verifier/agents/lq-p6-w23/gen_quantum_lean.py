#!/usr/bin/env python3
"""Generate adversarial Pod-4 (NPA/POVM) and Pod-5 (Lean) manifests.

All binaries/JSON live under qcases/ in this agent directory. Nothing here
touches the shared verifier.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
Q = HERE / "qcases"
SITES = [[x, y] for x in range(7) for y in range(7)]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(name, obj):
    p = Q / name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    return p


def main():
    Q.mkdir(parents=True, exist_ok=True)
    for old in Q.iterdir():
        if old.is_file():
            old.unlink()
    cases = []

    def add(name, obj, expected_ok, expected_accepted, why, category):
        write_json(name + ".json", obj)
        cases.append({"name": name, "file": f"qcases/{name}.json", "expected_ok": expected_ok,
                      "expected_accepted": expected_accepted, "why": why, "category": category})

    # ============================ NPA ============================
    psd2 = Q / "psd2.npy"
    np.save(psd2, np.array([[2.0, 0.0], [0.0, 1.0]], dtype=np.float64))
    nonherm = Q / "nonherm.npy"
    np.save(nonherm, np.array([[1.0, 0.5], [0.0, 1.0]], dtype=np.float64))
    nanmat = Q / "nanmat.npy"
    np.save(nanmat, np.array([[float("nan"), 0.0], [0.0, 1.0]], dtype=np.float64))
    empty = Q / "empty.npy"
    np.save(empty, np.zeros((0, 0), dtype=np.float64))
    strmat = Q / "strmat.npy"
    np.save(strmat, np.array([["a", "b"], ["c", "d"]], dtype="<U1"))
    sha_psd2, sha_nonherm, sha_nanmat, sha_empty, sha_strmat = (
        sha(psd2), sha(nonherm), sha(nanmat), sha(empty), sha(strmat))

    def npa(cid, **over):
        obj = {
            "manifest_kind": "npa_degree4",
            "claim_id": cid,
            "claim_type": "upper",
            "graph": "C7⊠²",
            "level": 4,
            "definition": {"moment_basis": "degree-4 NPA", "localizers": ["2x2 cliques"]},
            "solver": {"name": "CLARABEL", "version": "0.11.1", "status": "optimal"},
            "objectives": {"primal": 10.5, "dual": 10.5, "primal_dual_gap": 0.0},
            "residuals": {"primal": 1e-9, "dual": 1e-9},
            "psd_min_eigenvalues": {"moment": -1e-10, "localizer": -1e-10},
            "dual_receipt": {
                "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
                "claimed_min_eigenvalue": 1.0,
                "matrices": [{"name": "dual_block_0", "path": "psd2.npy", "sha256": sha_psd2,
                              "shape": [2, 2], "dtype": "float64", "min_eigenvalue": 1.0}],
            },
        }
        obj.update(over)
        return obj

    add("npa_good_matrix", npa("adv-npa-good"), True, True,
        "valid upper manifest with matrix-backed PSD receipt", "npa_valid")
    add("npa_good_eig_only", npa("adv-npa-eig-only", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "claimed_min_eigenvalue": 0.5, "eigenvalues": [1.0, 0.5]}), True, True,
        "ALLOWED BY SCHEMA: receipt is only a self-asserted eigenvalue list, no matrix bound by sha256; note strength limit",
        "npa_note")
    add("npa_crash_shape_nested", npa("adv-npa-crash-shape", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "matrices": [{"path": "psd2.npy", "sha256": sha_psd2, "shape": [["a"], ["b"]],
                      "dtype": "float64"}]}), False, None,
        "shape entries are lists -> [int(x) for x in shape_decl] raises TypeError uncaught", "npa_crash")
    add("npa_crash_shape_null", npa("adv-npa-crash-null-shape", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "matrices": [{"path": "psd2.npy", "sha256": sha_psd2, "shape": [None, 2],
                      "dtype": "float64"}]}), False, None,
        "shape [None,2] -> int(None) raises TypeError uncaught", "npa_crash")
    add("npa_lax_shape_strings", npa("adv-npa-lax-shape-str", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "claimed_min_eigenvalue": 1.0,
        "matrices": [{"path": "psd2.npy", "sha256": sha_psd2, "shape": ["2", "2"],
                      "dtype": "float64"}]}), False, None,
        "declared shape ['2','2'] is not an integer list but int() coercion accepts it", "npa_lax")
    add("npa_lax_shape_f18", npa("adv-npa-lax-shape-float", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "claimed_min_eigenvalue": 1.0,
        "matrices": [{"path": "psd2.npy", "sha256": sha_psd2, "shape": [2.9, 2.1],
                      "dtype": "float64"}]}), False, None,
        "declared shape [2.9,2.1] truncated by int() to [2,2] and accepted", "npa_lax")
    add("npa_solver_backend_scs", npa("adv-npa-scs-backend",
                                      solver={"name": "CLARABEL", "backend": "SCS", "status": "optimal"}),
        False, None,
        "only the 'name' field is inspected; a declared SCS backend next to name CLARABEL passes CLARABEL-only",
        "npa_lax")
    add("npa_solvers_two", npa("adv-npa-two-solvers", solvers=["CLARABEL", "SCS"]), False, None,
        "multiple solvers including SCS must reject", "npa_invalid")
    add("npa_level_bool", npa("adv-npa-level-bool", level=True), False, None,
        "bool level rejected by is_int", "npa_invalid")
    add("npa_residual_negative", npa("adv-npa-res-neg", residuals={"primal": -1e-9, "dual": 1e-9}),
        False, None, "negative residual must reject", "npa_invalid")
    add("npa_missing_psd", {k: v for k, v in npa("adv-npa-no-psd").items()
                            if k != "psd_min_eigenvalues"}, False, None,
        "missing PSD eigenvalues", "npa_invalid")
    add("npa_missing_residuals", {k: v for k, v in npa("adv-npa-no-resid").items()
                                  if k != "residuals"}, False, None,
        "missing residuals", "npa_invalid")
    add("npa_missing_definition", {k: v for k, v in npa("adv-npa-no-def").items()
                                   if k != "definition"}, False, None,
        "missing definition", "npa_invalid")
    add("npa_missing_objectives", {k: v for k, v in npa("adv-npa-no-obj").items()
                                   if k != "objectives"}, False, None,
        "missing objectives", "npa_invalid")
    add("npa_missing_dual_receipt", npa("adv-npa-no-receipt", dual_receipt=None), False, None,
        "upper claim with no dual receipt", "npa_invalid")
    add("npa_gap_inconsistent", npa("adv-npa-gap", objectives={"primal": 10.5, "dual": 12.0}),
        False, None, "primal/dual disagree", "npa_invalid")
    add("npa_nonhermitian_matrix", npa("adv-npa-nonherm", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "matrices": [{"path": "nonherm.npy", "sha256": sha_nonherm, "shape": [2, 2],
                      "dtype": "float64"}]}), False, None,
        "non-Hermitian receipt matrix must reject", "npa_invalid")
    add("npa_nan_matrix", npa("adv-npa-nanmat", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "matrices": [{"path": "nanmat.npy", "sha256": sha_nanmat, "shape": [2, 2],
                      "dtype": "float64"}]}), False, None,
        "NaN matrix must reject cleanly", "npa_invalid")
    add("npa_empty_matrix_no_eigs", npa("adv-npa-empty-mat", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "matrices": [{"path": "empty.npy", "sha256": sha_empty, "shape": [0, 0],
                      "dtype": "float64"}]}), False, None,
        "empty matrix silently skipped by _load_declared_matrix (returns None without a failing check); no receipt data left",
        "npa_invalid")
    add("npa_str_matrix", npa("adv-npa-strmat", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "matrices": [{"path": "strmat.npy", "sha256": sha_strmat, "shape": [2, 2],
                      "dtype": "<U1"}]}), False, None,
        "unicode matrix must reject on numeric_dtype", "npa_invalid")
    add("npa_eig_below_tol", npa("adv-npa-eig-low", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "eigenvalues": [-1e-5, 1.0]}), False, None,
        "eigenvalue -1e-5 below PSD tolerance", "npa_invalid")
    add("npa_claimed_min_mismatch", npa("adv-npa-min-mismatch", dual_receipt={
        "threshold": 11.0, "margin": 0.5, "claimed_dual_objective": 10.5,
        "claimed_min_eigenvalue": 9.0,
        "matrices": [{"path": "psd2.npy", "sha256": sha_psd2, "shape": [2, 2],
                      "dtype": "float64"}]}), False, None,
        "claimed min eigenvalue does not match computed", "npa_invalid")

    # ============================ POVM ============================
    indep = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
             (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]

    def save_npz(name, **arrays):
        p = Q / name
        np.savez(p, **arrays)
        return p.name, sha(p)

    def povm(cid, data, **over):
        obj = {
            "manifest_kind": "povm_code",
            "claim_id": cid,
            "claim_type": "povm_control",
            "graph": "C7⊠²",
            "m": 10,
            "rank": 1,
            "local_dimension": 1,
            "sites": SITES,
            "data": {"path": data[0], "sha256": data[1]},
        }
        obj.update(over)
        return obj

    # valid m=10 rank-1 control
    eff = np.zeros((10, 49, 1, 1), dtype=np.complex128)
    for i, (sx, sy) in enumerate(indep):
        eff[i, sx * 7 + sy, 0, 0] = 1.0
    rho1 = np.array([[1.0]], dtype=np.complex128)
    d_m10 = save_npz("povm_m10.npz", rho=rho1, effects=eff)
    add("povm_good_m10_control", povm("adv-povm-m10", d_m10), True, False,
        "valid classical m=10 rank-1 control", "povm_valid")

    # valid rank-2 m=2 control
    eff2 = np.zeros((2, 49, 2, 2), dtype=np.complex128)
    p0, p3 = 0, 24
    proj0 = np.array([[1.0, 0.0], [0.0, 0.0]]) / 2
    proj1 = np.array([[0.0, 0.0], [0.0, 1.0]]) / 2
    eff2[0, p0] = proj0
    eff2[0, p3] = proj1
    eff2[1, p0] = proj1
    eff2[1, p3] = proj0
    rho2 = np.eye(2, dtype=np.complex128) / 2
    d_m2 = save_npz("povm_m2r2.npz", rho=rho2, effects=eff2)
    add("povm_good_m2_rank2", povm("adv-povm-m2r2", d_m2, m=2, rank=2, local_dimension=2),
        True, False, "valid rank-2 m=2 control", "povm_valid")

    # valid vectors-only rank-2 control
    vec = np.zeros((2, 49, 2), dtype=np.complex128)
    s = np.sqrt(0.5)
    vec[0, p0] = [s, 0.0]
    vec[0, p3] = [0.0, s]
    vec[1, p0] = [0.0, s]
    vec[1, p3] = [s, 0.0]
    d_vec = save_npz("povm_vec.npz", rho=rho2, vectors=vec)
    add("povm_good_vectors_only", povm("adv-povm-vec", d_vec, m=2, rank=2, local_dimension=2),
        True, False, "effects derived from rank-1 vectors; matches rho", "povm_valid")

    # crash: vectors non-numeric dtype, effects absent
    d_vec_uni = save_npz("povm_vec_unicode.npz", rho=rho2,
                         vectors=np.full((2, 49, 2), "a", dtype="<U1"))
    add("povm_crash_vectors_unicode",
        povm("adv-povm-vec-unicode", d_vec_uni, m=2, rank=2, local_dimension=2),
        False, None,
        "vectors dtype <U1 and no effects: effects derivation calls ndarray.conj() on unicode -> TypeError uncaught",
        "povm_crash")

    # crash: empty rho -> np.max on empty
    d_rho_empty = save_npz("povm_rho_empty.npz", rho=np.zeros((0, 0), dtype=np.float64),
                           effects=np.zeros((2, 49, 0, 0), dtype=np.float64))
    add("povm_crash_rho_empty",
        povm("adv-povm-rho-empty", d_rho_empty, m=2, rank=1, local_dimension=1),
        False, None,
        "rho shape (0,0): np.max(np.abs(...)) on empty array -> ValueError uncaught",
        "povm_crash")

    # NaN rho / effects: must reject without crashing
    rho_nan = np.array([[float("nan"), 0.0], [0.0, 1.0]], dtype=np.float64)
    d_nan_rho = save_npz("povm_rho_nan.npz", rho=rho_nan,
                         effects=np.zeros((2, 49, 2, 2), dtype=np.float64))
    add("povm_rho_nan", povm("adv-povm-rho-nan", d_nan_rho, m=2, rank=1, local_dimension=2),
        False, None, "NaN rho must reject cleanly", "povm_invalid")
    eff_nan = eff2.copy()
    eff_nan[0, p0, 0, 0] = float("nan")
    d_nan_eff = save_npz("povm_eff_nan.npz", rho=rho2, effects=eff_nan)
    add("povm_effects_nan", povm("adv-povm-eff-nan", d_nan_eff, m=2, rank=2, local_dimension=2),
        False, None, "NaN effect matrix must reject cleanly", "povm_invalid")

    d_no_rho = save_npz("povm_no_rho.npz", effects=eff)
    add("povm_missing_rho", povm("adv-povm-no-rho", d_no_rho), False, None,
        "npz lacks rho", "povm_invalid")
    add("povm_bad_data_path", povm("adv-povm-no-file", ("missing_xyz.npz", "0" * 64)),
        False, None, "data.path missing", "povm_invalid")
    add("povm_wrong_sha", povm("adv-povm-bad-sha", (d_m10[0], "0" * 64)), False, None,
        "data.sha256 mismatch", "povm_invalid")
    add("povm_bad_graph", povm("adv-povm-graph", d_m10, graph="C7"), False, None,
        "graph is not C7⊠²", "povm_invalid")
    dup_sites = [list(x) for x in SITES]
    dup_sites[-1] = dup_sites[0]
    add("povm_sites_dup", povm("adv-povm-sites-dup", d_m10, sites=dup_sites), False, None,
        "sites not a permutation of all 49 vertices", "povm_invalid")
    add("povm_rank_bool", povm("adv-povm-rank-bool", d_m10, rank=True), False, None,
        "bool rank must reject", "povm_invalid")
    add("povm_localdim_lt_rank", povm("adv-povm-ld-lt-rank", d_m2, m=2, rank=2, local_dimension=1),
        False, None, "local_dimension < rho dimension", "povm_invalid")
    rho_trace2 = np.eye(2, dtype=np.complex128)
    d_trace2 = save_npz("povm_trace2.npz", rho=rho_trace2, effects=eff2 * 2)
    add("povm_trace_two", povm("adv-povm-trace2", d_trace2, m=2, rank=2, local_dimension=2),
        False, None, "rho trace 2 != 1", "povm_invalid")
    eff_neg = eff.copy()
    eff_neg[0, indep[0][0] * 7 + indep[0][1], 0, 0] = -1.0
    d_neg = save_npz("povm_neg.npz", rho=rho1, effects=eff_neg)
    add("povm_negative_effect", povm("adv-povm-neg", d_neg), False, None,
        "negative effect must reject", "povm_invalid")
    add("povm_m11_claim_with_m10_data", povm("adv-povm-m11-m10", d_m10, claim_type="povm_m11_code"),
        False, None, "m=11 claim with m=10 data must reject", "povm_invalid")
    eff_nonherm = eff2.copy()
    eff_nonherm[0, p0] = np.array([[0.5, 0.1], [0.0, 0.0]])
    d_nonherm = save_npz("povm_nonherm.npz", rho=rho2, effects=eff_nonherm)
    add("povm_nonhermitian_effect", povm("adv-povm-nonherm", d_nonherm, m=2, rank=2, local_dimension=2),
        False, None, "non-Hermitian effect must reject", "povm_invalid")

    # ============================ LEAN ============================
    def lean(cid, files, log_text=None, axioms=None, version="4.32.2", exit_code=0,
             omit_axioms=False, **over):
        logs = []
        if log_text is not None:
            lp = Q / f"{cid}.log"
            lp.write_text(log_text, encoding="utf-8")
            logs.append(lp.name)
        obj = {
            "manifest_kind": "lean_module",
            "claim_id": cid,
            "files": files,
            "lean": {"version": version, "exit_code": exit_code},
            "axioms": {} if axioms is None else axioms,
        }
        if logs:
            obj["lean"]["stdout_path"] = logs[0]
        if omit_axioms:
            obj.pop("axioms")
        obj.update(over)
        return obj

    def leanfile(name, text):
        p = Q / name
        p.write_text(text, encoding="utf-8")
        return p, {"path": name, "sha256": sha(p), "declarations": ["foo"]}

    good_p, good_e = leanfile("good.lean", "theorem foo : True := by trivial\n")
    add("lean_good", lean("adv-lean-good", [good_e],
                          "'foo' does not depend on any axioms\n", {"foo": []}), True, True,
        "valid clean Lean module", "lean_valid")

    add("lean_bad_sorry_control",
        lean("adv-lean-sorry", [leanfile("bad_sorry.lean", "theorem foo : True := by\n  sorry\n")[1]],
             "'foo' does not depend on any axioms\n", {"foo": []}), False, None,
        "plain sorry must be rejected statically", "lean_invalid")

    add("lean_char_literal_bypass",
        lean("adv-lean-char-bypass",
             [leanfile("char_bypass.lean", "def quote : Char := '\"'\ntheorem foo : True := by sorry\n")[1]],
             "'foo' does not depend on any axioms\n", {"foo": []}), False, None,
        "char literal '\"' opens a phantom string in strip_lean_comments_and_strings and hides the real sorry",
        "lean_finding")

    add("lean_rawstring_bypass",
        lean("adv-lean-raw-bypass",
             [leanfile("raw_bypass.lean", 'def s := r#"a\\"#\ntheorem foo : True := by sorry\n')[1]],
             "'foo' does not depend on any axioms\n", {"foo": []}), False, None,
        "raw string r#\"a\\\"# is misparsed as an escaped normal string; rest of file (incl. sorry) is blanked",
        "lean_finding")

    add("lean_sorryax_identifier",
        lean("adv-lean-sorryax",
             [leanfile("sorryax.lean", "theorem foo : True := by exact sorryAx True\n")[1]],
             "'foo' does not depend on any axioms\n", {"foo": []}), False, None,
        "token sorryAx is not in LEAN_FORBIDDEN_TOKENS (only 'sorry'); direct use of the sorry axiom bypasses static scan",
        "lean_finding")

    add("lean_axiom_override",
        lean("adv-lean-axoverride", [good_e],
             "'foo' depends on axioms: [sorryAx]\n'foo' does not depend on any axioms\n",
             {"foo": []}), False, None,
        "capture contains a real disallowed sorryAx line, but the later 'does not depend' line overwrites it in parse_print_axioms",
        "lean_finding")

    add("lean_axiom_override_reverse",
        lean("adv-lean-axoverride-rev", [good_e],
             "'foo' does not depend on any axioms\n'foo' depends on axioms: [sorryAx]\n",
             {"foo": []}), False, None,
        "same override regardless of line order (NONE regex is applied after DEPENDS regex)",
        "lean_finding")

    add("lean_axioms_key_missing",
        lean("adv-lean-no-axioms", [good_e], "'foo' does not depend on any axioms\n",
             omit_axioms=True), False, None,
        "schema_document lists axioms as required, but a manifest with no 'axioms' key passes (only parsed axioms are checked)",
        "lean_finding")

    add("lean_axioms_wrong_type",
        lean("adv-lean-axioms-list", [good_e], "'foo' does not depend on any axioms\n",
             axioms=["propext"]), False, None,
        "axioms as a list (not object) silently skips claimed-matches checks and passes",
        "lean_finding")

    add("lean_version_4_32_20",
        lean("adv-lean-ver-43220", [good_e], "'foo' does not depend on any axioms\n",
             {"foo": []}, version="4.32.20"), False, None,
        "version check is substring: '4.32.20' contains '4.32.2' and is accepted though it is not Lean 4.32.2",
        "lean_finding")

    add("lean_version_14_32_2",
        lean("adv-lean-ver-14322", [good_e], "'foo' does not depend on any axioms\n",
             {"foo": []}, version="14.32.2"), False, None,
        "version check is substring: '14.32.2' contains '4.32.2'", "lean_finding")

    add("lean_claimed_mismatch",
        lean("adv-lean-claim-mismatch", [good_e], "'foo' does not depend on any axioms\n",
             {"foo": ["propext"]}), False, None,
        "claimed axioms do not match parsed axioms", "lean_invalid")

    add("lean_exit_nonzero",
        lean("adv-lean-exit1", [good_e], "'foo' does not depend on any axioms\n",
             {"foo": []}, exit_code=1), False, None, "nonzero lean exit_code", "lean_invalid")

    add("lean_missing_file",
        lean("adv-lean-missing", [{"path": "no_such_file.lean", "sha256": "0" * 64,
                                   "declarations": ["foo"]}],
             "'foo' does not depend on any axioms\n", {"foo": []}), False, None,
        "referenced Lean file missing", "lean_invalid")

    add("lean_bad_axiom_control",
        lean("adv-lean-bad-axiom", [good_e],
             "'foo' depends on axioms: [propext, sorryAx]\n", {"foo": ["propext", "sorryAx"]}),
        False, None, "capture explicitly lists sorryAx", "lean_invalid")

    add("lean_truncated_capture",
        lean("adv-lean-truncated", [good_e], "kernel output unavailable\n", {"foo": []}),
        False, None, "no #print axioms line parsed", "lean_invalid")

    # unreadable Lean file (sha computed before chmod)
    unp, une = leanfile("unreadable.lean", "theorem foo : True := by trivial\n")
    add("lean_unreadable_file",
        lean("adv-lean-unreadable", [une], "'foo' does not depend on any axioms\n", {"foo": []}),
        False, None, "unreadable file: target.read_bytes() raises PermissionError uncaught",
        "lean_crash")
    os.chmod(unp, 0)

    out = {"cases": cases, "note": "expected_ok is the red-team contract; expected_accepted None means don't care"}
    (HERE / "qmanifest.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {len(cases)} quantum/lean cases to {Q}")


if __name__ == "__main__":
    main()
