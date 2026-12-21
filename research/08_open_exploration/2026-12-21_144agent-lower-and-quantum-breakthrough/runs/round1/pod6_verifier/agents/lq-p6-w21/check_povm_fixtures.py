#!/usr/bin/env python3
"""Independent checker for the w21 synthetic toy POVM/Gram fixtures.

ALL FIXTURES ARE SYNTHETIC TOY TEST DATA, NOT codes on C7^{\\boxtimes 2}
and NOT alpha*(C7^2)=11 evidence.

Checks per fixture (see README.md for the exact contract):
  metadata_integrity   : matrices.npz sha256, per-array shape/dtype/nbytes/
                         sha256 as recorded in metadata.json (and manifest)
  dimensions           : declared m,n,r vs actual array shapes; toy graph
                         validity; rho (r,r); effects (m,n,r,r);
                         gram (m*n,m*n); optional frames (m,n,r)
  rho_hermitian        : ||rho - rho^*||_F <= 1e-12
  rho_psd              : min eig(rho) >= -1e-10
  effects_hermitian    : max_{i,u} ||A_i^u - (A_i^u)^*||_F <= 1e-12
  effects_psd          : min_{i,u} min eig(A_i^u) >= -1e-10
  completeness         : max_i ||sum_u A_i^u - I_r||_F <= 1e-12
  effect_orthogonality : max_{i<j, (u,v) confusable}
                             ||A_i^u rho A_j^v||_F <= 1e-12
  gram_hermitian       : ||G - G^*||_F <= 1e-12
  gram_psd             : min eig(G) >= -1e-10
  gram_residual        : max_{i<j, (u,v) confusable}
                             |G[(i,u),(j,v)]| <= 1e-12
  frames_completeness  : max_i ||sum_u v_i^u (v_i^u)^* - rho||_F <= 1e-12
  gram_consistency     : ||G - V V^*||_F <= 1e-12

Confusability is recomputed here from the toy graph's edge list (u,v
confusable iff u==v or {u,v} is an edge); it is not read from any stored mask.

Run (self-test: asserts computed verdicts and exact failing-check sets match
fixtures/manifest.json):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    check_povm_fixtures.py --selftest
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent

# The checker's own tolerances (independent of manifest declarations).
TOL_EFFECT_ORTHO = 1e-12
TOL_GRAM_RESIDUAL = 1e-12
TOL_COMPLETENESS = 1e-12
TOL_FRAMES_COMPLETENESS = 1e-12
TOL_HERMITIAN = 1e-12
TOL_GRAM_CONSISTENCY = 1e-12
PSD_MIN_EIG_FLOOR = -1e-10

REQUIRED_ARRAYS = ("rho", "effects", "gram")
OPTIONAL_ARRAYS = ("frames",)
ALL_CHECKS = [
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
]

NOTICE = (
    "SYNTHETIC TOY FIXTURES ONLY -- unit tests for verifier logic; not a "
    "code on C7 strong-square and not alpha*(C7^2)=11 evidence."
)


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def array_sha256(arr: np.ndarray) -> str:
    return sha256_bytes(np.ascontiguousarray(arr).tobytes())


def frob(X) -> float:
    X = np.asarray(X)
    return float(np.sqrt(np.sum(np.abs(X) ** 2)))


def hermitian_residual(X) -> float:
    X = np.asarray(X)
    return frob(X - X.conj().T)


def min_eig_hermitian(X) -> float:
    X = np.asarray(X)
    H = 0.5 * (X + X.conj().T)
    return float(np.linalg.eigvalsh(H)[0])


def confusable_matrix(n: int, edges) -> np.ndarray:
    """Recompute confusability from the toy graph edges (diag + adjacency)."""
    conf = np.zeros((n, n), dtype=bool)
    np.fill_diagonal(conf, True)
    for edge in edges:
        if not isinstance(edge, (list, tuple)) or len(edge) != 2:
            raise ValueError("bad edge %r" % (edge,))
        u, v = int(edge[0]), int(edge[1])
        if not (0 <= u < n and 0 <= v < n):
            raise ValueError("edge endpoint out of range: %r" % (edge,))
        if u == v:
            raise ValueError("self-loop edge not allowed: %r" % (edge,))
        conf[u, v] = True
        conf[v, u] = True
    return conf


def _record(passed, residual=None, tolerance=None, **detail) -> dict:
    rec = {
        "passed": passed,
        "residual": None if residual is None else float(residual),
        "tolerance": None if tolerance is None else float(tolerance),
    }
    rec.update(detail)
    return rec


def _finalize(out: dict) -> dict:
    checks = out["checks"]
    for name in ALL_CHECKS:
        if name not in checks:
            checks[name] = {"passed": None, "skipped": True,
                            "reason": "not reached"}
    out["failed_checks"] = sorted(
        name for name in ALL_CHECKS
        if checks[name].get("passed") is False
    )
    out["skipped_checks"] = sorted(
        name for name in ALL_CHECKS
        if checks[name].get("passed") is None
    )
    out["pass"] = (len(out["failed_checks"]) == 0
                   and len(out["skipped_checks"]) == 0)
    out["verdict"] = "pass" if out["pass"] else "fail"
    return out


# --------------------------------------------------------------------------
# core fixture check
# --------------------------------------------------------------------------

def check_fixture_dir(fdir, manifest_entry: dict | None = None) -> dict:
    """Check one fixture directory. Never raises on malformed fixture data;
    errors are recorded as failed/skipped checks."""
    fdir = Path(fdir)
    out = {
        "fixture_id": fdir.name,
        "path": str(fdir),
        "label": None,
        "synthetic": None,
        "notice": NOTICE,
        "checks": {},
        "errors": [],
    }
    checks = out["checks"]
    meta_path = fdir / "metadata.json"
    npz_path = fdir / "matrices.npz"

    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        out["errors"].append("metadata.json unreadable: %r" % (exc,))
        checks["metadata_integrity"] = _record(
            False, detail=["metadata.json unreadable: %r" % (exc,)])
        return _finalize(out)

    out["fixture_id"] = meta.get("fixture_id", fdir.name)
    out["label"] = meta.get("label")
    out["synthetic"] = meta.get("synthetic")
    out["toy_graph_name"] = meta.get("toy_graph", {}).get("name")
    out["metadata_expected"] = meta.get("expected")

    # ---------------- metadata_integrity ----------------
    integrity_problems: list[str] = []
    actual_npz_sha = None
    actual_meta_sha = None
    arrays: dict[str, np.ndarray] = {}
    if not npz_path.is_file():
        integrity_problems.append("missing matrices.npz")
    else:
        actual_npz_sha = sha256_file(npz_path)
        actual_meta_sha = sha256_file(meta_path)
        if meta.get("npz_sha256") != actual_npz_sha:
            integrity_problems.append(
                "matrices.npz sha256 mismatch: metadata=%r actual=%r"
                % (meta.get("npz_sha256"), actual_npz_sha))
        if manifest_entry is not None:
            if manifest_entry.get("npz_sha256") != actual_npz_sha:
                integrity_problems.append(
                    "manifest npz_sha256 mismatch: %r vs actual %r"
                    % (manifest_entry.get("npz_sha256"), actual_npz_sha))
            if manifest_entry.get("metadata_sha256") != actual_meta_sha:
                integrity_problems.append(
                    "manifest metadata_sha256 mismatch: %r vs actual %r"
                    % (manifest_entry.get("metadata_sha256"), actual_meta_sha))
        try:
            with np.load(npz_path, allow_pickle=False) as npz:
                arrays = {name: npz[name] for name in npz.files}
        except Exception as exc:  # noqa: BLE001
            integrity_problems.append("npz load failed: %r" % (exc,))

    if arrays:
        array_meta = meta.get("arrays", {})
        missing = sorted(set(array_meta) - set(arrays))
        unexpected = sorted(set(arrays) - set(array_meta))
        for name in missing:
            integrity_problems.append("array missing from npz: %s" % name)
        for name in unexpected:
            integrity_problems.append("array not described in metadata: %s" % name)
        for name in sorted(set(array_meta) & set(arrays)):
            rec = array_meta[name]
            arr = arrays[name]
            if [int(x) for x in arr.shape] != list(rec.get("shape", [])):
                integrity_problems.append(
                    "%s shape mismatch: metadata=%r actual=%r"
                    % (name, rec.get("shape"), list(arr.shape)))
            if str(arr.dtype) != str(rec.get("dtype")):
                integrity_problems.append(
                    "%s dtype mismatch: metadata=%r actual=%r"
                    % (name, rec.get("dtype"), str(arr.dtype)))
            if int(arr.nbytes) != int(rec.get("nbytes", -1)):
                integrity_problems.append(
                    "%s nbytes mismatch: metadata=%r actual=%r"
                    % (name, rec.get("nbytes"), int(arr.nbytes)))
            digest = array_sha256(arr)
            if digest != rec.get("sha256"):
                integrity_problems.append(
                    "%s sha256 mismatch: metadata=%r actual=%r"
                    % (name, rec.get("sha256"), digest))
    checks["metadata_integrity"] = _record(
        len(integrity_problems) == 0,
        detail=integrity_problems,
        npz_sha256=actual_npz_sha,
        metadata_sha256=actual_meta_sha,
    )

    # ---------------- dimensions ----------------
    dim_problems: list[str] = []
    graph = meta.get("toy_graph", {})
    try:
        m = int(meta["m"])
        n = int(meta["n"])
        r = int(meta["r"])
    except Exception as exc:  # noqa: BLE001
        m = n = r = 0
        dim_problems.append("metadata m/n/r invalid: %r" % (exc,))

    conf = None
    try:
        if int(graph.get("n_vertices", -1)) != n:
            dim_problems.append(
                "toy_graph.n_vertices %r != metadata n %r"
                % (graph.get("n_vertices"), n))
        if not graph.get("synthetic", False):
            dim_problems.append("toy_graph.synthetic is not True")
        conf = confusable_matrix(n, graph.get("edges", []))
    except Exception as exc:  # noqa: BLE001
        dim_problems.append("toy graph invalid: %r" % (exc,))

    for name in REQUIRED_ARRAYS:
        if name not in arrays:
            dim_problems.append("missing required array %r" % name)
    if "rho" in arrays and list(arrays["rho"].shape) != [r, r]:
        dim_problems.append(
            "rho shape %r != (%d,%d)" % (list(arrays["rho"].shape), r, r))
    if "effects" in arrays:
        eff = arrays["effects"]
        if eff.ndim != 4 or list(eff.shape) != [m, n, r, r]:
            dim_problems.append(
                "effects shape %r != (%d,%d,%d,%d)"
                % (list(eff.shape), m, n, r, r))
    if "gram" in arrays and list(arrays["gram"].shape) != [m * n, m * n]:
        dim_problems.append(
            "gram shape %r != (%d,%d)"
            % (list(arrays["gram"].shape), m * n, m * n))
    frames_present = "frames" in arrays
    if frames_present and list(arrays["frames"].shape) != [m, n, r]:
        dim_problems.append(
            "frames shape %r != (%d,%d,%d)"
            % (list(arrays["frames"].shape), m, n, r))

    if dim_problems:
        checks["dimensions"] = _record(False, detail=dim_problems)
        return _finalize(out)
    checks["dimensions"] = _record(True, detail=[], m=m, n=n, r=r)

    rho = arrays["rho"]
    effects = arrays["effects"]
    gram = arrays["gram"]
    frames = arrays.get("frames")

    # ---------------- rho ----------------
    res = hermitian_residual(rho)
    checks["rho_hermitian"] = _record(
        res <= TOL_HERMITIAN, residual=res, tolerance=TOL_HERMITIAN)
    mn = min_eig_hermitian(rho)
    checks["rho_psd"] = _record(
        mn >= PSD_MIN_EIG_FLOOR,
        residual=max(0.0, -mn), tolerance=-PSD_MIN_EIG_FLOOR,
        min_eigenvalue=mn,
        detail="min eigenvalue %.6e >= floor %.1e" % (mn, PSD_MIN_EIG_FLOOR))

    # ---------------- effects: Hermitian + PSD ----------------
    max_herm = 0.0
    hern_arg = None
    min_eig = float("inf")
    psd_arg = None
    negative_count = 0
    for i in range(m):
        for u in range(n):
            A = effects[i, u]
            h = hermitian_residual(A)
            if h > max_herm:
                max_herm = h
                hern_arg = [i, u]
            e = min_eig_hermitian(A)
            if e < min_eig:
                min_eig = e
                psd_arg = [i, u]
            if e < PSD_MIN_EIG_FLOOR:
                negative_count += 1
    checks["effects_hermitian"] = _record(
        max_herm <= TOL_HERMITIAN, residual=max_herm,
        tolerance=TOL_HERMITIAN, argmax=hern_arg, num_effects=m * n)
    checks["effects_psd"] = _record(
        min_eig >= PSD_MIN_EIG_FLOOR,
        residual=max(0.0, -min_eig), tolerance=-PSD_MIN_EIG_FLOOR,
        min_eigenvalue=min_eig, argmin=psd_arg,
        count_below_floor=negative_count, num_effects=m * n,
        detail="min eigenvalue %.6e >= floor %.1e"
               % (min_eig, PSD_MIN_EIG_FLOOR))

    # ---------------- completeness ----------------
    eye = np.eye(r, dtype=effects.dtype)
    comp_res = []
    for i in range(m):
        S = np.sum(effects[i], axis=0)
        comp_res.append(frob(S - eye))
    imax = int(np.argmax(comp_res))
    max_comp = float(comp_res[imax])
    checks["completeness"] = _record(
        max_comp <= TOL_COMPLETENESS, residual=max_comp,
        tolerance=TOL_COMPLETENESS, argmax_message=imax,
        per_message_residuals=[float(x) for x in comp_res],
        detail="max_i ||sum_u A_i^u - I_%d||_F = %.6e" % (r, max_comp))

    # ---------------- confusable cross-message orthogonality ----------
    conf_ordered = [(u, v) for u in range(n) for v in range(n)
                    if bool(conf[u, v])]
    adj_ordered = [(u, v) for u, v in conf_ordered if u != v]
    max_ortho = -1.0
    ortho_arg = None
    max_ortho_same = -1.0
    max_ortho_adj = -1.0
    num_blocks = 0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in conf_ordered:
                X = effects[i, u] @ rho @ effects[j, v]
                val = frob(X)
                num_blocks += 1
                if val > max_ortho:
                    max_ortho = val
                    ortho_arg = [i, j, u, v]
                if u == v:
                    if val > max_ortho_same:
                        max_ortho_same = val
                else:
                    if val > max_ortho_adj:
                        max_ortho_adj = val
    if max_ortho < 0.0:
        max_ortho = 0.0
    checks["effect_orthogonality"] = _record(
        max_ortho <= TOL_EFFECT_ORTHO, residual=max_ortho,
        tolerance=TOL_EFFECT_ORTHO, argmax=[int(x) for x in ortho_arg]
        if ortho_arg else None,
        num_pair_blocks=num_blocks,
        max_same_vertex_residual=float(max(0.0, max_ortho_same)),
        max_adjacent_residual=float(max(0.0, max_ortho_adj)),
        detail="max_{i<j, u~=v or u=v||A_i^u rho A_j^v||_F = %.6e"
               % max_ortho)

    # ---------------- gram ----------------
    res = hermitian_residual(gram)
    checks["gram_hermitian"] = _record(
        res <= TOL_HERMITIAN, residual=res, tolerance=TOL_HERMITIAN)
    mn_g = min_eig_hermitian(gram)
    checks["gram_psd"] = _record(
        mn_g >= PSD_MIN_EIG_FLOOR,
        residual=max(0.0, -mn_g), tolerance=-PSD_MIN_EIG_FLOOR,
        min_eigenvalue=mn_g,
        detail="min eigenvalue %.6e >= floor %.1e"
               % (mn_g, PSD_MIN_EIG_FLOOR))

    max_g = -1.0
    g_arg = None
    max_g_same = -1.0
    max_g_adj = -1.0
    num_g = 0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in conf_ordered:
                val = float(abs(gram[i * n + u, j * n + v]))
                num_g += 1
                if val > max_g:
                    max_g = val
                    g_arg = [i, j, u, v]
                if u == v:
                    if val > max_g_same:
                        max_g_same = val
                else:
                    if val > max_g_adj:
                        max_g_adj = val
    if max_g < 0.0:
        max_g = 0.0
    checks["gram_residual"] = _record(
        max_g <= TOL_GRAM_RESIDUAL, residual=max_g,
        tolerance=TOL_GRAM_RESIDUAL,
        argmax=[int(x) for x in g_arg] if g_arg else None,
        num_entries_checked=num_g,
        max_same_vertex_residual=float(max(0.0, max_g_same)),
        max_adjacent_residual=float(max(0.0, max_g_adj)),
        detail="max_{i<j, confusable (u,v)} |G[(i,u),(j,v)]| = %.6e"
               % max_g)

    # ---------------- optional frame-side checks ----------------
    if frames_present:
        frame_comp = []
        for i in range(m):
            S = np.zeros((r, r), dtype=np.result_type(frames.dtype, rho.dtype))
            for u in range(n):
                v = frames[i, u]
                S = S + np.outer(v, v.conj())
            frame_comp.append(frob(S - rho))
        imax_f = int(np.argmax(frame_comp))
        max_fc = float(frame_comp[imax_f])
        checks["frames_completeness"] = _record(
            max_fc <= TOL_FRAMES_COMPLETENESS, residual=max_fc,
            tolerance=TOL_FRAMES_COMPLETENESS, argmax_message=imax_f,
            per_message_residuals=[float(x) for x in frame_comp],
            detail="max_i ||sum_u v_i^u (v_i^u)^* - rho||_F = %.6e"
                   % max_fc)
        Vc = frames.reshape(m * n, r)
        Gcalc = Vc @ Vc.conj().T
        gc_res = frob(Gcalc - gram)
        checks["gram_consistency"] = _record(
            gc_res <= TOL_GRAM_CONSISTENCY, residual=gc_res,
            tolerance=TOL_GRAM_CONSISTENCY,
            detail="||G - V V^*||_F = %.6e" % gc_res)
    else:
        checks["frames_completeness"] = {
            "passed": None, "skipped": True,
            "reason": "frames array not present in fixture"}
        checks["gram_consistency"] = {
            "passed": None, "skipped": True,
            "reason": "frames array not present in fixture"}

    return _finalize(out)


# --------------------------------------------------------------------------
# manifest / selftest / reports
# --------------------------------------------------------------------------

def expected_tolerance_contract() -> dict:
    return {
        "orthogonality_frobenius_max": TOL_EFFECT_ORTHO,
        "gram_masked_entry_max_abs": TOL_GRAM_RESIDUAL,
        "completeness_frobenius_max": TOL_COMPLETENESS,
        "frames_completeness_frobenius_max": TOL_FRAMES_COMPLETENESS,
        "hermitian_frobenius_max": TOL_HERMITIAN,
        "gram_consistency_frobenius_max": TOL_GRAM_CONSISTENCY,
        "psd_min_eigenvalue_floor": PSD_MIN_EIG_FLOOR,
    }


def run_all(root: Path, manifest_path: Path) -> dict:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    contract = manifest.get("tolerance_contract", {})
    own = expected_tolerance_contract()
    contract_mismatches = []
    for k, v in own.items():
        if contract.get(k) != v:
            contract_mismatches.append(
                {"key": k, "manifest": contract.get(k), "checker": v})

    results = []
    for entry in manifest.get("fixtures", []):
        fdir = root / entry["dir"]
        res = check_fixture_dir(fdir, manifest_entry=entry)
        res["manifest_expected_verdict"] = entry.get("expected_verdict")
        res["manifest_expected_failing_checks"] = sorted(
            entry.get("expected_failing_checks", []))
        verdict_ok = res["verdict"] == entry.get("expected_verdict")
        failset_ok = (res["failed_checks"]
                      == sorted(entry.get("expected_failing_checks", [])))
        meta_expected = res.get("metadata_expected") or {}
        meta_match = (
            meta_expected.get("verdict") == entry.get("expected_verdict")
            and sorted(meta_expected.get("failing_checks", []))
            == sorted(entry.get("expected_failing_checks", [])))
        res["selftest"] = {
            "verdict_ok": verdict_ok,
            "failing_checks_ok": failset_ok,
            "metadata_expected_matches_manifest": meta_match,
            "pass": bool(verdict_ok and failset_ok and meta_match),
        }
        results.append(res)

    summary = {
        "total": len(results),
        "computed_pass": sum(1 for r in results if r["verdict"] == "pass"),
        "computed_fail": sum(1 for r in results if r["verdict"] == "fail"),
        "fixtures_expected_match": sum(
            1 for r in results if r["selftest"]["pass"]),
        "tolerance_contract_matches": len(contract_mismatches) == 0,
        "tolerance_contract_mismatches": contract_mismatches,
    }
    summary["all_expected_match"] = (
        summary["fixtures_expected_match"] == summary["total"])
    summary["selftest_pass"] = bool(
        summary["all_expected_match"]
        and summary["tolerance_contract_matches"])
    return {
        "report_schema": "pod6-w21-independent-check-report-v1",
        "checker": "check_povm_fixtures.py",
        "notice": NOTICE,
        "tolerances": own,
        "fixtures_root": str(root),
        "manifest": str(manifest_path),
        "fixtures": results,
        "summary": summary,
    }


def render_text(report: dict) -> str:
    lines = []
    lines.append("=" * 78)
    lines.append("w21 synthetic toy POVM/Gram fixture -- independent checker")
    lines.append("=" * 78)
    lines.append("NOTICE: " + report["notice"])
    lines.append("tolerances: " + json.dumps(report["tolerances"], sort_keys=True))
    lines.append("")
    for res in report["fixtures"]:
        lines.append("[%s] %s" % (res["verdict"].upper(), res["fixture_id"]))
        lines.append("       label: %s ; graph: %s ; synthetic=%s" % (
            res.get("label"), res.get("toy_graph_name"), res.get("synthetic")))
        if res.get("metadata_expected") is not None:
            lines.append("       declared expected: %s" % json.dumps(
                res["metadata_expected"], sort_keys=True))
        if res["failed_checks"]:
            lines.append("       failed_checks: %s"
                         % ",".join(res["failed_checks"]))
        if res["skipped_checks"]:
            lines.append("       skipped_checks: %s"
                         % ",".join(res["skipped_checks"]))
        for name in ALL_CHECKS:
            rec = res["checks"].get(name, {})
            passed = rec.get("passed")
            if passed is None:
                status = "SKIP"
            elif passed:
                status = "ok"
            else:
                status = "FAIL"
            residual = rec.get("residual")
            tol = rec.get("tolerance")
            if residual is not None and tol is not None:
                lines.append("       %-22s %-4s residual=%.6e tol=%.1e"
                             % (name, status, float(residual), float(tol)))
            else:
                lines.append("       %-22s %-4s" % (name, status))
            if not passed and passed is not None:
                det = {k: v for k, v in rec.items()
                       if k not in ("passed", "residual", "tolerance")}
                lines.append("         detail: " + json.dumps(
                    det, sort_keys=True, default=str))
        st = res["selftest"]
        lines.append("       selftest: verdict_ok=%s failing_checks_ok=%s "
                     "metadata_ok=%s" % (
                         st["verdict_ok"], st["failing_checks_ok"],
                         st["metadata_expected_matches_manifest"]))
        lines.append("")
    s = report["summary"]
    lines.append("-" * 78)
    lines.append("summary: total=%d computed_pass=%d computed_fail=%d "
                 "fixtures_expected_match=%d" % (
                     s["total"], s["computed_pass"], s["computed_fail"],
                     s["fixtures_expected_match"]))
    lines.append("tolerance_contract_matches=%s all_expected_match=%s "
                 "SELFTEST_PASS=%s" % (
                     s["tolerance_contract_matches"],
                     s["all_expected_match"], s["selftest_pass"]))
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=str(ROOT / "fixtures"),
                    help="fixtures root directory containing manifest.json")
    ap.add_argument("--manifest", default=None,
                    help="manifest path (default: <root>/manifest.json)")
    ap.add_argument("--report-json", default=str(ROOT / "results" / "check_report.json"))
    ap.add_argument("--report-txt", default=str(ROOT / "results" / "check_report.txt"))
    ap.add_argument("--selftest", action="store_true",
                    help="assert computed verdicts and exact failed-check sets "
                         "match the manifest; exit nonzero on mismatch")
    args = ap.parse_args(argv)

    root = Path(args.root).resolve()
    manifest_path = Path(args.manifest).resolve() if args.manifest else root / "manifest.json"
    report = run_all(root, manifest_path)

    if args.report_json:
        p = Path(args.report_json)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(report, indent=2, default=str) + "\n",
                     encoding="utf-8")
    txt = render_text(report)
    if args.report_txt:
        p = Path(args.report_txt)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(txt, encoding="utf-8")
    sys.stdout.write(txt)

    if args.selftest and not report["summary"]["selftest_pass"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
