#!/usr/bin/env python3
"""CLI fail-closed / adversarial-input audit for copied verifier v1.1.0.

Writes fixtures only under this worker's evidence/fixtures/ and exact captured
outputs under evidence/cli/.  Never writes under checks/, seeds/, or any other
pod's directory.  Deterministic: rerunning reproduces the same files/report.

Run from anywhere with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/run_cli_failclosed_tests.py
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


def find_campaign_root(start: Path) -> Path:
    for cand in (start, *start.parents):
        if (cand / "checks" / "verify_lower_and_quantum.py").is_file() and (cand / "COMMON_BRIEF.md").is_file():
            return cand
    raise SystemExit(f"cannot locate campaign root from {start}")


HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
ROOT = find_campaign_root(HERE)
VERIFIER = ROOT / "checks" / "verify_lower_and_quantum.py"
FIX = AGENT_DIR / "evidence" / "fixtures"
CLI = AGENT_DIR / "evidence" / "cli"
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def write_json(path: Path, obj) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return path


def write_raw(path: Path, data: bytes) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


def disc_obj(wid, d, points, claimed=None):
    return {
        "witness_id": wid, "kind": "discrete_z7", "d": d,
        "claimed_M": len(points) if claimed is None else claimed,
        "points": points,
        "source": {"pod": "pod6_audit", "agent": "qd-p6-w01", "method": "synthetic CLI audit fixture"},
    }


def tor_obj(wid, d, points, claimed=None):
    return {
        "witness_id": wid, "kind": "continuous_torus", "d": d,
        "claimed_M": len(points) if claimed is None else claimed,
        "points": points,
        "source": {"pod": "pod6_audit", "agent": "qd-p6-w01", "method": "synthetic CLI audit fixture"},
    }


def npa_obj(cid):
    return {
        "manifest_kind": "npa_degree4",
        "claim_id": cid,
        "claim": "alpha*(C7⊠²) <= 10",
        "claim_type": "upper",
        "graph": "C7⊠²",
        "level": 4,
        "definition": {"moment_basis": "degree-4 NPA", "localizers": ["clique 2x2"]},
        "solver": {"name": "CLARABEL", "version": "0.11.1", "status": "optimal"},
        "objectives": {"primal": 10.0, "dual": 10.0},
        "residuals": {"primal": 1e-9, "dual": 1e-9},
        "psd_min_eigenvalues": {"moment": -1e-9, "localizer": -1e-9},
        "dual_receipt": {
            "threshold": 11.0,
            "margin": 1.0,
            "claimed_dual_objective": 10.0,
            "claimed_min_eigenvalue": 1.0,
            "eigenvalues": [2.0, 1.0],
        },
    }


def main(argv=None) -> int:
    # Safety: only reset directories strictly inside this worker's evidence dir.
    for target in (FIX, CLI):
        resolved = target.resolve()
        if AGENT_DIR.resolve() not in resolved.parents:
            raise SystemExit(f"refusing to reset directory outside worker evidence: {resolved}")
        if target.exists():
            shutil.rmtree(target)
        target.mkdir(parents=True, exist_ok=True)

    F = FIX
    cases = []

    def add(name, argv, expect, finding=None, note=None):
        cases.append({"name": name, "argv": argv, "expect": expect,
                      "finding": finding, "note": note})

    # ---------------- basic fixtures ----------------
    valid = write_json(F / "valid_d1.json", disc_obj("audit-cli-valid-d1", 1, [[0], [2], [4]]))
    write_json(F / "valid_d1_copy.json", disc_obj("audit-cli-valid-d1", 1, [[0], [2], [4]]))
    write_json(F / "valid_d1_other.json", disc_obj("audit-cli-valid-d1-other", 1, [[0], [2], [4]]))
    malformed = write_raw(F / "malformed.json", b'{"kind": "discrete_z7", "d": 1, "points": [[0],')
    empty = write_raw(F / "empty.json", b"")
    nonutf8 = write_raw(F / "nonutf8.json", b'\xff\xfe{"kind": "discrete_z7"}')
    dupkey_bytes = (
        b'{"kind":"discrete_z7","kind":"discrete_z7","d":1,"claimed_M":1,"points":[[0]],'
        b'"witness_id":"dk","source":{"pod":"p","agent":"a","method":"m"}}')
    dupkey = write_raw(F / "dup_key.json", dupkey_bytes)
    dupkey_nested = write_raw(
        F / "dup_key_nested.json",
        b'{"kind":"discrete_z7","d":1,"claimed_M":1,"points":[[0]],"witness_id":"dkn",'
        b'"source":{"pod":"p","agent":"a","method":"m","pod":"q"}}')
    nan = write_raw(
        F / "nan.json",
        b'{"kind":"discrete_z7","d":1,"claimed_M":1,"points":[[NaN]],"witness_id":"nan",'
        b'"source":{"pod":"p","agent":"a","method":"m"}}')
    inf = write_raw(
        F / "inf.json",
        b'{"kind":"discrete_z7","d":1,"claimed_M":1,"points":[[Infinity]],"witness_id":"inf",'
        b'"source":{"pod":"p","agent":"a","method":"m"}}')
    neginf = write_raw(
        F / "neginf.json",
        b'{"kind":"discrete_z7","d":1,"claimed_M":1,"points":[[-Infinity]],"witness_id":"ninf",'
        b'"source":{"pod":"p","agent":"a","method":"m"}}')
    overflow_float = write_raw(
        F / "overflow_float.json",
        b'{"kind":"discrete_z7","d":1,"claimed_M":1,"points":[[1e400]],"witness_id":"of",'
        b'"source":{"pod":"p","agent":"a","method":"m"}}')
    wrongkind = write_json(F / "wrongkind.json", {"manifest_kind": "totally_unknown_kind", "claim_id": "x"})
    array_json = write_raw(F / "array.json", b"[1, 2, 3]")
    null_json = write_raw(F / "null.json", b"null")

    torus_valid = write_json(F / "torus_valid.json", tor_obj("audit-cli-torus-valid", 1, [["0"], ["7/6"], ["7/3"]]))
    torus_float = write_json(F / "torus_float.json", tor_obj("audit-cli-torus-float", 1, [[0.5], ["1"]]))

    # ---------------- NPA fixtures ----------------
    npa_float_only = write_json(F / "npa_float_only.json", npa_obj("audit-cli-npa-float-only"))
    o = npa_obj("audit-cli-npa-default-threshold")
    del o["dual_receipt"]["threshold"]
    del o["dual_receipt"]["margin"]
    npa_default_threshold = write_json(F / "npa_default_threshold.json", o)
    o = npa_obj("audit-cli-npa-residual-singlekey")
    o["residuals"] = {"primal_dual_gap": 0.0}
    npa_singlekey = write_json(F / "npa_residual_singlekey.json", o)
    o = npa_obj("audit-cli-npa-neg-residual")
    o["residuals"] = {"primal": -1e-9, "dual": 1e-9}
    npa_negres = write_json(F / "npa_neg_residual.json", o)
    o = npa_obj("audit-cli-npa-large-residual")
    o["residuals"] = {"primal": 2e-6, "dual": 1e-9}
    npa_largeres = write_json(F / "npa_large_residual.json", o)
    o = npa_obj("audit-cli-npa-huge-int")
    o["objectives"] = {"primal": 10 ** 400, "dual": 10.0}
    npa_hugeint = write_json(F / "npa_huge_int.json", o)
    o = npa_obj("audit-cli-npa-optimal-inaccurate")
    o["solver"] = {"name": "CLARABEL", "version": "0.11.1", "status": "optimal_inaccurate"}
    npa_opt_inacc = write_json(F / "npa_optimal_inaccurate.json", o)

    # ---------------- POVM fixtures ----------------
    sites = [[x, y] for x in range(7) for y in range(7)]

    def povm_obj(cid, **over):
        obj = {
            "manifest_kind": "povm_code", "claim_id": cid,
            "claim": "synthetic audit manifest", "claim_type": "povm_m11_code",
            "graph": "C7⊠²", "m": 11, "rank": 1, "local_dimension": 1,
            "sites": sites,
        }
        obj.update(over)
        return obj

    povm_nodata = write_json(F / "povm_nodata.json", povm_obj("audit-cli-povm-nodata"))
    povm_datanull = write_json(F / "povm_datanull.json", povm_obj("audit-cli-povm-datanull", data=None))
    povm_data_empty = write_json(F / "povm_dataempty.json", povm_obj("audit-cli-povm-dataempty", data=[]))
    povm_missingnpz = write_json(F / "povm_missingnpz.json", povm_obj(
        "audit-cli-povm-missingnpz", data={"path": "no_such_arrays.npz", "sha256": "0" * 64}))

    # ---------------- Lean fixtures ----------------
    lean_dir = F / "lean"
    lean_src = "import Init\n\ntheorem audit_w01_trivial : True := trivial\n"
    src_path = write_raw(lean_dir / "Trivial.lean", lean_src.encode("utf-8"))
    src_sha = sha256_bytes(lean_src.encode("utf-8"))

    def lean_obj(cid, capture, axioms):
        return {
            "manifest_kind": "lean_module", "claim_id": cid,
            "files": [{"path": "Trivial.lean", "sha256": src_sha,
                       "declarations": ["audit_w01_trivial"]}],
            "lean": {"version": "4.32.2", "exit_code": 0,
                     "print_axioms_output": capture},
            "axioms": axioms,
        }

    capture_true = "'audit_w01_trivial' does not depend on any axioms\n"
    lean_ok = write_json(lean_dir / "manifest_ok.json", lean_obj("audit-cli-lean-ok", capture_true, {"audit_w01_trivial": []}))
    capture_fake = "'audit_w01_trivial' depends on axioms: [propext]\n"
    lean_fake = write_json(lean_dir / "manifest_fake_capture.json",
                           lean_obj("audit-cli-lean-fake", capture_fake, {"audit_w01_trivial": ["propext"]}))

    # ---------------- scan-dir fixtures ----------------
    scan_badkind = F / "scan_only_badkind"
    write_json(scan_badkind / "wrongkind.json", {"kind": "not_recognized_kind", "x": 1})

    scan_mixed = F / "scan_mixed"
    write_json(scan_mixed / "ok.json", disc_obj("audit-cli-scan-mixed-ok", 1, [[0], [2], [4]]))
    write_raw(scan_mixed / "bad.json", b'{"kind":"discrete_z7", bad json')

    scan_mixed_dup = F / "scan_mixed_dup"
    write_json(scan_mixed_dup / "ok.json", disc_obj("audit-cli-scan-mixeddup-ok", 1, [[0], [2], [4]]))
    write_raw(scan_mixed_dup / "dup.json", dupkey_bytes)

    scan_empty = F / "scan_empty"
    scan_empty.mkdir(parents=True, exist_ok=True)

    gate = F / "gate" / "runs" / "round1" / "pod1_gate_fixture"
    gate_valid = write_json(gate / "valid.json", disc_obj("audit-cli-gate-target", 1, [[0], [2], [4]]))

    scan_symlink = F / "scan_symlink"
    scan_symlink.mkdir(parents=True, exist_ok=True)
    link = scan_symlink / "link.json"
    link.symlink_to(Path("..") / "gate" / "runs" / "round1" / "pod1_gate_fixture" / "valid.json")

    parentscan = F / "parentscan"
    write_json(parentscan / "runs" / "round1" / "pod1_gate_fixture" / "valid.json",
               disc_obj("audit-cli-parentscan-target", 1, [[0], [2], [4]]))

    # ---------------- cases ----------------
    add("00_no_args", [], {"exit": 2, "json_parsed": False, "stderr_nonempty": True},
        note="usage error")
    add("01_selftest", ["--selftest"], {"exit": 0, "report_ok": True, "selftest_passed": 64,
                                        "selftest_total": 64, "selftest_failed": 0})
    add("02_valid_witness", ["--witness", str(valid)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []})
    add("03_missing_witness", ["--witness", str(F / "does_not_exist.json")],
        {"exit": 1, "report_ok": False, "result_kinds": ["io_error"],
         "failed_includes": ["io.exists"]}, note="missing explicit witness fails closed exit 1")
    add("04_missing_manifest", ["--manifest", str(F / "does_not_exist_manifest.json")],
        {"exit": 1, "report_ok": False, "result_kinds": ["io_error"],
         "failed_includes": ["io.exists"]}, note="missing explicit manifest fails closed exit 1")
    add("05_malformed_json", ["--manifest", str(malformed)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("06_empty_file", ["--manifest", str(empty)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("07_non_utf8", ["--manifest", str(nonutf8)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("08_duplicate_key", ["--manifest", str(dupkey)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("09_duplicate_key_nested", ["--manifest", str(dupkey_nested)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("10_NaN", ["--manifest", str(nan)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("11_Infinity", ["--manifest", str(inf)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("12_neg_Infinity", ["--manifest", str(neginf)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("13_overflow_float_1e400", ["--manifest", str(overflow_float)],
        {"exit": 1, "report_ok": False, "result_kinds": ["parse_error"],
         "failed_includes": ["json.strict_parse"]})
    add("14_wrong_kind", ["--manifest", str(wrongkind)],
        {"exit": 1, "report_ok": False, "failed_includes": ["schema.kind"]})
    add("15_top_level_array", ["--manifest", str(array_json)],
        {"exit": 1, "report_ok": False, "failed_includes": ["schema.kind"]})
    add("16_top_level_null", ["--manifest", str(null_json)],
        {"exit": 1, "report_ok": False, "failed_includes": ["schema.kind"]})
    add("17_duplicate_ids", ["--witness", str(valid), "--witness", str(F / "valid_d1_copy.json")],
        {"exit": 1, "report_ok": False, "failed_includes": ["global.unique_id"]},
        note="duplicate witness_id globally rejected")
    add("18_witness_passed_via_manifest_flag", ["--manifest", str(valid)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        note="--witness/--manifest do not enforce object class")
    add("19_torus_valid", ["--witness", str(torus_valid)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []})
    add("20_torus_float_coord", ["--witness", str(torus_float)],
        {"exit": 1, "report_ok": False, "failed_includes": ["schema.coords_exact_rational_in_range"]})

    # NPA behavioural probes
    add("30_npa_float_only_receipt", ["--manifest", str(npa_float_only)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F1_npa_self_declared_float_receipt_accepted",
        note="no matrices: eigenvalues list + residual/psd floats only; status verified_upper_exclusion")
    add("31_npa_default_threshold_11", ["--manifest", str(npa_default_threshold)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F1_npa_self_declared_float_receipt_accepted",
        note="threshold omitted from manifest/receipt; verifier defaults to 11.0")
    add("32_npa_single_residual_key", ["--manifest", str(npa_singlekey)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F2_npa_primal_and_dual_presence_single_key",
        note="key residuals.primal_dual_gap satisfies both has_primal_res and has_dual_res")
    add("33_npa_negative_residual", ["--manifest", str(npa_negres)],
        {"exit": 1, "report_ok": False, "failed_includes": ["residuals.bounded"]})
    add("34_npa_large_residual", ["--manifest", str(npa_largeres)],
        {"exit": 1, "report_ok": False, "failed_includes": ["residuals.bounded"]})
    add("35_npa_huge_int_crash", ["--manifest", str(npa_hugeint)],
        {"exit": 1, "json_parsed": False, "stdout_empty": True, "stderr_includes": ["OverflowError"]},
        finding="F3_uncaught_overflow_int_to_float",
        note="json integer 10**400 is accepted by strict parser then float(primal) raises OverflowError; no JSON report")
    add("36_npa_optimal_inaccurate_status", ["--manifest", str(npa_opt_inacc)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F8_npa_optimal_inaccurate_status_accepted",
        note="solver.status 'optimal_inaccurate' is treated as decisive (source line 1053)")

    # POVM behavioural probes
    add("40_povm_missing_data_BYPASS", ["--manifest", str(povm_nodata)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F4_povm_missing_data_false_accept",
        note="no data field at all: schema-only manifest is accepted as verified_m11_code")
    add("41_povm_data_null_BYPASS", ["--manifest", str(povm_datanull)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F4_povm_missing_data_false_accept")
    add("42_povm_data_empty_list_BYPASS", ["--manifest", str(povm_data_empty)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F4_povm_missing_data_false_accept")
    add("43_povm_data_dict_missing_npz", ["--manifest", str(povm_missingnpz)],
        {"exit": 1, "report_ok": False, "failed_includes": ["data.exists"]})

    # Lean behavioural probes
    add("50_lean_capture_only", ["--manifest", str(lean_ok)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []})
    add("51_lean_rerun_lean_ok", ["--manifest", str(lean_ok), "--rerun-lean"],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        note="pinned Lean 4.32.2 replay of a trivial theorem succeeds")
    add("52_lean_fabricated_capture_no_rerun", ["--manifest", str(lean_fake)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F5_lean_capture_trusted_without_rerun",
        note="capture claims propext for an axiom-free theorem; accepted when --rerun-lean is absent")
    add("53_lean_fabricated_capture_rerun", ["--manifest", str(lean_fake), "--rerun-lean"],
        {"exit": 1, "report_ok": False,
         "failed_includes": ["capture.parsed_matches_replay", "axioms.claimed_matches"]},
        note="--rerun-lean catches the fabricated capture")

    # scan-dir probes
    add("60_scan_missing_dir", ["--scan-dir", str(F / "no_such_dir")],
        {"exit": 1, "report_ok": False, "result_kinds": ["scan_error"],
         "failed_includes": ["scan.dir_exists"]})
    add("61_scan_only_wrongkind", ["--scan-dir", str(scan_badkind)],
        {"exit": 1, "report_ok": False, "result_kinds": ["scan_error"],
         "failed_includes": ["scan.candidates_found"]})
    add("62_scan_empty_dir", ["--scan-dir", str(scan_empty)],
        {"exit": 1, "report_ok": False, "result_kinds": ["scan_error"],
         "failed_includes": ["scan.candidates_found"]})
    add("63_scan_mixed_valid_malformed", ["--scan-dir", str(scan_mixed)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": [],
         "discovery_parse_errors": 1},
        finding="F6_scan_dir_ignores_parse_errors",
        note="malformed JSON candidate silently skipped; overall ok=true, exit 0")
    add("64_scan_mixed_valid_dupkey", ["--scan-dir", str(scan_mixed_dup)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": [],
         "discovery_parse_errors": 1},
        finding="F6_scan_dir_ignores_parse_errors")
    add("65_scan_otherpod_gate_no_authorize", ["--scan-dir", str(gate)],
        {"exit": 1, "report_ok": False, "result_kinds": ["sync_gate"],
         "failed_includes": ["sync_gate.pod_scan_authorized"]},
        note="gate fires on scan-dir root whose resolved path matches /runs/round1/pod1...")
    add("66_scan_otherpod_gate_authorized", ["--scan-dir", str(gate), "--authorize-pod-scan"],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []})
    add("67_explicit_manifest_otherpod_no_gate", ["--manifest", str(gate_valid)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F7_pod_scan_gate_scope_loose",
        note="explicit --manifest/--witness bypasses the pod-scan gate entirely")
    add("68_scan_symlink_crosses_gate", ["--scan-dir", str(scan_symlink)],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F7_pod_scan_gate_scope_loose",
        note="non-pod scan root containing symlink to pod1-like target read without --authorize-pod-scan")
    add("69_scan_parent_dir_no_gate", ["--scan-dir", str(parentscan / "runs" / "round1")],
        {"exit": 0, "report_ok": True, "accepted": 1, "failed": []},
        finding="F7_pod_scan_gate_scope_loose",
        note="scan root .../runs/round1 does not match /runs/round1/pod...; os.walk descends into pod1-like subdir without --authorize-pod-scan")

    # ---------------- execute ----------------
    records = []
    all_expectations_ok = True
    for case in cases:
        name = case["name"]
        cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER), *case["argv"]]
        try:
            proc = subprocess.run(cmd, cwd=str(ROOT), env=ENV, capture_output=True, text=True, timeout=900)
            exit_code = proc.returncode
            stdout, stderr = proc.stdout, proc.stderr
        except subprocess.TimeoutExpired as exc:
            exit_code = None
            stdout = exc.stdout.decode("utf-8", errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
            stderr = "TIMEOUT"
        out_file = CLI / f"{name}.stdout.json"
        err_file = CLI / f"{name}.stderr.txt"
        out_file.write_text(stdout, encoding="utf-8")
        err_file.write_text(stderr, encoding="utf-8")
        report = None
        try:
            report = json.loads(stdout)
        except Exception:
            report = None
        results = report.get("results", []) if isinstance(report, dict) else []
        failed = []
        for r in results:
            for c in r.get("checks", []):
                if not c.get("ok"):
                    failed.append(c.get("name"))
        actual = {
            "exit": exit_code,
            "json_parsed": report is not None,
            "stdout_empty": stdout == "",
            "stderr_nonempty": bool(stderr.strip()),
            "stderr_includes": [w for w in ("OverflowError", "Traceback", "Error") if w in stderr],
            "report_ok": report.get("ok") if isinstance(report, dict) else None,
            "accepted": sum(1 for r in results if r.get("accepted")) if isinstance(report, dict) else None,
            "failed": failed,
            "failed_includes": failed,
            "result_kinds": [r.get("kind") for r in results] if isinstance(report, dict) else None,
            "discovery_parse_errors": (len(report.get("discovery", {}).get("parse_errors", []))
                                       if isinstance(report, dict) and "discovery" in report else None),
        }
        if isinstance(report, dict) and "selftest" in report:
            st = report["selftest"]
            actual["selftest_passed"] = st.get("passed")
            actual["selftest_total"] = st.get("total")
            actual["selftest_failed"] = st.get("failed")

        mismatches = []
        for key, want in case["expect"].items():
            if key in ("failed_includes", "stderr_includes", "result_kinds"):
                got = actual.get(key) or []
                for sub in want:
                    if not any(sub in str(g) for g in got):
                        mismatches.append(f"{key}: missing {sub!r} in {got!r}")
            elif key == "failed":
                if (actual.get("failed") or []) != want:
                    mismatches.append(f"failed: expected {want!r} got {actual.get('failed')!r}")
            else:
                got = actual.get(key)
                if got != want:
                    mismatches.append(f"{key}: expected {want!r} got {got!r}")
        ok_expect = not mismatches
        all_expectations_ok = all_expectations_ok and ok_expect
        rec = {
            "name": name,
            "argv": case["argv"],
            "expect": case["expect"],
            "actual": actual,
            "expectation_mismatches": mismatches,
            "expectation_ok": ok_expect,
            "finding": case.get("finding"),
            "note": case.get("note"),
            "stdout_file": str(out_file.relative_to(AGENT_DIR)),
            "stderr_file": str(err_file.relative_to(AGENT_DIR)),
            "stdout_sha256": sha256_bytes(stdout.encode("utf-8")),
            "stdout_bytes": len(stdout.encode("utf-8")),
            "stderr_bytes": len(stderr.encode("utf-8")),
        }
        if isinstance(report, dict) and "results" in report:
            rec["summary"] = report.get("summary")
            rec["discovery"] = report.get("discovery")
            rec["result_status"] = [{"path": r.get("path"), "kind": r.get("kind"), "id": r.get("id"),
                                     "ok": r.get("ok"), "accepted": r.get("accepted"),
                                     "status": r.get("status")} for r in results]
        records.append(rec)
        status = "OK " if ok_expect else "MISMATCH"
        print(f"[{status}] {name}: exit={exit_code} report_ok={actual['report_ok']} accepted={actual['accepted']} "
              f"failed={failed[:4]}{' ...' if len(failed) > 4 else ''}")
        if mismatches:
            for m in mismatches:
                print(f"         {m}")

    # Separate --json-out atomic-write consistency check.
    json_out = AGENT_DIR / "evidence" / "cli_json_out_report.json"
    cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER), "--witness", str(valid),
           "--json-out", str(json_out)]
    proc = subprocess.run(cmd, cwd=str(ROOT), env=ENV, capture_output=True, text=True, timeout=300)
    json_out_ok = proc.returncode == 0 and json_out.is_file() and json_out.read_text(encoding="utf-8") == proc.stdout
    print(f"[{'OK ' if json_out_ok else 'MISMATCH'}] 70_json_out: exit={proc.returncode} stdout_equals_file={json_out_ok}")

    summary = {
        "tool": "run_cli_failclosed_tests.py",
        "verifier": str(VERIFIER),
        "verifier_sha256": sha256_bytes(VERIFIER.read_bytes()),
        "python": sys.version,
        "cases": len(records),
        "expectations_ok": all_expectations_ok and json_out_ok,
        "json_out_consistent": bool(json_out_ok),
        "findings_demonstrated": sorted({r["finding"] for r in records if r.get("finding")}),
        "records": records,
    }
    report_path = AGENT_DIR / "evidence" / "cli_failclosed_report.json"
    report_path.write_text(json.dumps(summary, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"cases={len(records)} expectations_ok={all_expectations_ok and json_out_ok} "
          f"findings={summary['findings_demonstrated']}")
    print(f"report: {report_path}")
    return 0 if (all_expectations_ok and json_out_ok) else 1


if __name__ == "__main__":
    raise SystemExit(main())
