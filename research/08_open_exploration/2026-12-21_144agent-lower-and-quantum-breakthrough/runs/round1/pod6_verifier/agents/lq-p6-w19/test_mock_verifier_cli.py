#!/opt/homebrew/opt/python@3.15/bin/python3
"""Black-box tests for the w19 mock verifier CLI contract prototype.

Run with the campaign-pinned interpreter:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      test_mock_verifier_cli.py

The tests spawn the mock CLI as a subprocess with ``-B -W error``, check exit
codes and canonical-JSON stdout determinism (including across PYTHONHASHSEED),
exercise --selftest, all single-file modes, sync-gated discovery, --json-out,
and --max-report.  All fixtures live in TemporaryDirectory; nothing is written
outside the temp root and the optional evidence file requested by the caller.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLI = HERE / "mock_verifier_cli.py"
SCHEMA_PATH = HERE / "schema" / "result.schema.json"
PINNED = "/opt/homebrew/opt/python@3.15/bin/python3"
PYTHON = PINNED if Path(PINNED).is_file() else sys.executable

POD4_SCHEMA = "lq-breakthrough.pod4.manifest.v1"
POD5_SCHEMA = "lq-breakthrough.pod5.manifest.v1"


# ---------------------------------------------------------------------------
# Fixture builders (independent of the CLI's selftest builders)
# ---------------------------------------------------------------------------
def wjson(path: Path, obj: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, sort_keys=True, indent=2), encoding="utf-8")


def wbytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def disc_obj(points: list, d: int, wid: str = "t-disc", claimed: int | None = None) -> dict:
    return {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(points) if claimed is None else claimed,
        "points": points,
        "source": {"pod": "fixture", "agent": "test", "method": "grid"},
    }


def torus_obj(points: list, d: int, wid: str = "t-torus", claimed: int | None = None) -> dict:
    return {
        "witness_id": wid,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points) if claimed is None else claimed,
        "points": points,
        "source": {"pod": "fixture", "agent": "test", "method": "grid"},
    }


def grid_disc(d: int) -> list:
    import itertools

    return [list(t) for t in itertools.product((0, 2, 4), repeat=d)]


def grid_torus(d: int) -> list:
    import itertools

    return [list(t) for t in itertools.product((0, 1, 2), repeat=d)]


def upper_obj() -> dict:
    return {
        "schema": POD4_SCHEMA,
        "kind": "pod4_quantum_manifest",
        "manifest_id": "t-pod4-upper",
        "half": "upper",
        "claim": {"target": "alpha_star_C7_sq", "relation": "<=", "value": 10},
        "definition": {
            "npa_level": 4,
            "moment_basis": {"description": "degree-4 fixture basis", "size": 12},
            "localizers": [{"id": "Q0", "clique": [0, 1], "description": "2x2 clique localizer"}],
        },
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal",
            "version": "fixture",
            "tol_gap_abs": 1e-9,
            "tol_gap_rel": 1e-9,
            "tol_feas": 1e-9,
            "primal_objective": 10.0,
            "dual_objective": 10.000000001,
            "primal_residual": 1e-9,
            "dual_residual": 1e-9,
            "duality_gap": 1e-9,
            "max_equality_residual": 1e-10,
            "psd_min_eigenvalue": 1e-8,
            "psd_min_eigenvalue_blocks": {"T0": 1e-8},
        },
        "dual_eigenvalue_receipt": {
            "method": "fixture-numeric-dual-eig",
            "dual_objective": 10.000000001,
            "margin": 1e-6,
            "certificate_file": "dual.npz",
        },
        "scripts": ["run_sdp.py"],
        "outputs": ["sdp_result.json"],
        "arrays": [],
    }


def lower_obj(arr_rel: str, arr_sha: str) -> dict:
    return {
        "schema": POD4_SCHEMA,
        "kind": "pod4_quantum_manifest",
        "manifest_id": "t-pod4-lower",
        "half": "lower",
        "claim": {"target": "alpha_star_C7_sq", "relation": ">=", "value": 11},
        "code": {
            "m": 11,
            "rank": 4,
            "local_dimension": 8,
            "site_list": [[i % 7, (i // 7) % 7] for i in range(11)],
            "effects": {"array_path": arr_rel, "key": "E", "shape": [11, 8, 8], "dtype": "complex128"},
            "residuals": {"gram": 1e-13, "orthogonality": 2e-13, "completeness": 3e-13},
        },
        "verifier_script": "verify_povm.py",
        "arrays": [{"path": arr_rel, "key": "E", "shape": [11, 8, 8], "dtype": "complex128", "sha256": arr_sha}],
    }


def make_upper(root: Path, rel_dir: str, obj: dict | None = None) -> Path:
    d = root / rel_dir
    wjson(d / "manifest.json", obj if obj is not None else upper_obj())
    return d


def make_lower(root: Path, rel_dir: str) -> Path:
    d = root / rel_dir
    arr = b"fixture-effects-array-bytes"
    wbytes(d / "arrays" / "effects.bin", arr)
    wbytes(d / "verify_povm.py", b"# fixture separate verifier placeholder\n")
    wjson(d / "manifest.json", lower_obj("arrays/effects.bin", sha(arr)))
    return d


def make_pod5(root: Path, rel_dir: str, source: str | None = None, axioms: str | None = None) -> Path:
    d = root / rel_dir
    src = (source if source is not None else "theorem fixture_theorem : True := trivial\n").encode("utf-8")
    alog = axioms if axioms is not None else "'fixture_theorem' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
    wbytes(d / "Fixture.lean", src)
    wbytes(d / "Fixture.compile.log", b"Build completed successfully.\n")
    wbytes(d / "Fixture.axioms.log", alog.encode("utf-8"))
    wjson(
        d / "manifest.json",
        {
            "schema": POD5_SCHEMA,
            "kind": "pod5_lean",
            "manifest_id": "t-pod5",
            "modules": [
                {
                    "module": "Fixture",
                    "path": "Fixture.lean",
                    "sha256": sha(src),
                    "compile_log": "Fixture.compile.log",
                    "compile_ok": True,
                    "axioms_log": "Fixture.axioms.log",
                    "axioms": ["propext", "Classical.choice", "Quot.sound"],
                    "sorry_count": 0,
                }
            ],
        },
    )
    return d


def build_tree(root: Path) -> None:
    r1 = root / "runs" / "round1"
    (r1 / "pod3_blowup").mkdir(parents=True, exist_ok=True)
    wjson(r1 / "pod1_lower_records" / "agents" / "a1" / "witness_d3.json", disc_obj(grid_disc(3), 3, "w-d3"))
    wjson(r1 / "pod2_torus_highd" / "agents" / "a2" / "witness_t2.json", torus_obj([["0", "0"], ["1/2", "1"], ["1", "2"], ["7/3", "3/2"]], 2, "w-t2"))
    make_upper(root, "runs/round1/pod4_quantum_alpha/upper/agents/a3")
    make_lower(root, "runs/round1/pod4_quantum_alpha/lower/agents/a4")
    make_pod5(root, "runs/round1/pod5_lean/agents/a5")
    # out-of-scope / ignored material
    wjson(r1 / "pod6_verifier" / "agents" / "x" / "witness_pod6.json", disc_obj([[0, 0]], 2, "pod6-only"))
    wjson(r1 / "pod1_lower_records" / "scratch" / "witness_scratch.json", disc_obj([[0, 0]], 2, "scratch-only"))
    wjson(root / "runs" / "round2" / "witness_r2.json", disc_obj([[0, 0]], 2, "r2-only"))
    wjson(r1 / "pod1_lower_records" / "agents" / "a1" / "notes.json", {"note": "ignored non-artifact"})
    wbytes(r1 / "pod1_lower_records" / "agents" / "a1" / "script.py", b"print('not json')\n")
    try:
        os.symlink(
            r1 / "pod6_verifier" / "agents" / "x" / "witness_pod6.json",
            r1 / "pod1_lower_records" / "agents" / "a1" / "link.json",
        )
    except OSError:
        pass


# ---------------------------------------------------------------------------
# Subprocess runner
# ---------------------------------------------------------------------------
def run_cli(args: list[str], extra_env: dict | None = None) -> tuple[int, bytes, bytes]:
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if extra_env:
        env.update(extra_env)
    proc = subprocess.run(
        [PYTHON, "-B", "-W", "error", str(CLI), *args],
        capture_output=True,
        env=env,
        timeout=300,
    )
    return proc.returncode, proc.stdout, proc.stderr


def parse_doc(stdout: bytes, stderr: bytes, context: str) -> dict:
    assert stderr == b"", f"{context}: unexpected stderr: {stderr[:400]!r}"
    assert stdout.endswith(b"\n"), f"{context}: stdout not newline-terminated"
    text = stdout.decode("ascii")
    assert text.count("\n") == 1, f"{context}: stdout must be a single JSON line"
    doc = json.loads(text)
    assert isinstance(doc, dict), f"{context}: top-level JSON is not an object"
    return doc


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
def test_help_is_only_non_json_stdout() -> None:
    rc, out, err = run_cli(["--help"])
    assert rc == 0, f"help rc={rc}"
    assert err == b"", f"help stderr={err[:200]!r}"
    assert b"usage:" in out and b"--selftest" in out and b"--walk" in out and b"--sync" in out


def test_selftest_passes_and_is_deterministic() -> None:
    rc_a, out_a, err_a = run_cli(["--selftest"], {"PYTHONHASHSEED": "0"})
    rc_b, out_b, err_b = run_cli(["--selftest"], {"PYTHONHASHSEED": "424242"})
    assert rc_a == 0 and rc_b == 0, f"selftest rc {rc_a} {rc_b}"
    assert out_a == out_b, "selftest stdout differs across PYTHONHASHSEED"
    assert err_a == err_b == b"", "selftest wrote to stderr"
    doc = parse_doc(out_a, err_a, "selftest")
    assert doc["schema"] == "lq-breakthrough.verifier.result.v1"
    assert doc["mode"] == "selftest" and doc["status"] == "pass" and doc["ok"] is True
    assert doc["exit_code"] == 0
    assert doc["selftest"]["total"] >= 15 and doc["selftest"]["failed"] == 0
    assert all(c["passed"] for c in doc["selftest"]["cases"])
    # No temp paths / timing leakage in stdout.
    for needle in (b"TemporaryDirectory", b"/var/folders", b"/tmp/", b"timestamp", b"duration"):
        assert needle not in out_a, f"nondeterministic token leaked: {needle!r}"


def test_selftest_json_out_identical() -> None:
    with tempfile.TemporaryDirectory() as td:
        out_path = Path(td) / "nested" / "result.json"
        rc, out, err = run_cli(["--selftest", "--json-out", str(out_path)])
        assert rc == 0
        doc = parse_doc(out, err, "selftest-json-out")
        assert out_path.read_bytes() == out, "--json-out bytes differ from stdout bytes"
        assert out_path.read_text(encoding="ascii") == out.decode("ascii")
        assert doc["mode"] == "selftest"


def test_single_file_valid_modes() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        build_tree(root)
        r1 = root / "runs" / "round1"
        cases = [
            ("--discrete", r1 / "pod1_lower_records" / "agents" / "a1" / "witness_d3.json", "discrete", "discrete_z7"),
            ("--torus", r1 / "pod2_torus_highd" / "agents" / "a2" / "witness_t2.json", "torus", "continuous_torus"),
            ("--pod4-manifest", r1 / "pod4_quantum_alpha" / "upper" / "agents" / "a3" / "manifest.json", "pod4_manifest", "pod4_upper"),
            ("--pod4-manifest", r1 / "pod4_quantum_alpha" / "lower" / "agents" / "a4" / "manifest.json", "pod4_manifest", "pod4_lower"),
            ("--pod5-manifest", r1 / "pod5_lean" / "agents" / "a5" / "manifest.json", "pod5_lean", "pod5_lean"),
        ]
        for flag, path, mode, kind in cases:
            args = [flag, str(path), "--root", str(root)]
            rc, out, err = run_cli(args)
            assert rc == 0, f"{flag} {path.name}: rc={rc} out={out[:300]!r}"
            doc = parse_doc(out, err, f"single-file {flag}")
            assert doc["mode"] == mode and doc["status"] == "pass" and doc["ok"] is True
            assert doc["exit_code"] == 0 and doc["summary"]["total"] == 1 and doc["summary"]["passed"] == 1
            item = doc["items"][0]
            assert item["kind"] == kind and item["status"] == "pass"
            assert item["path"] == path.relative_to(root).as_posix()
            assert item["sha256"] == sha(path.read_bytes())
            assert item["bytes"] == path.stat().st_size
            # repeat is byte-identical
            rc2, out2, err2 = run_cli(args)
            assert (rc2, out2, err2) == (rc, out, err), f"{flag}: repeat run differs"


def test_explicit_half_and_half_mismatch() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        build_tree(root)
        r1 = root / "runs" / "round1"
        upper = r1 / "pod4_quantum_alpha" / "upper" / "agents" / "a3" / "manifest.json"
        lower = r1 / "pod4_quantum_alpha" / "lower" / "agents" / "a4" / "manifest.json"
        rc, out, err = run_cli(["--pod4-manifest", str(upper), "--half", "upper", "--root", str(root)])
        assert rc == 0, f"explicit --half upper failed: {out[:300]!r}"
        doc = parse_doc(out, err, "explicit-half-upper")
        assert doc["mode"] == "pod4_manifest" and doc["items"][0]["kind"] == "pod4_upper"
        rc2, out2, err2 = run_cli(["--pod4-manifest", str(lower), "--half", "upper", "--root", str(root)])
        assert rc2 == 1, f"mismatched half should fail verification, rc={rc2}"
        doc2 = parse_doc(out2, err2, "explicit-half-mismatch")
        assert doc2["status"] == "fail" and "half_resolved_and_consistent" in doc2["items"][0]["failures"]
        assert doc2["items"][0]["kind"] == "pod4_lower"


def test_invalid_witnesses_exit_1() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        bad_dir = root / "bad"
        bad_disc = bad_dir / "conflict.json"
        wjson(bad_disc, disc_obj([[0, 0, 0], [1, 6, 0]], 3))
        bad_torus = bad_dir / "near.json"
        wjson(bad_torus, torus_obj([[0, 0], ["1/7", 0]], 2))
        scs = upper_obj()
        scs["solver_receipt"]["solver"] = "SCS"
        scs_path = bad_dir / "scs" / "manifest.json"
        wjson(scs_path, scs)
        cases = [
            (["--discrete", str(bad_disc), "--root", str(root)], "conflict"),
            (["--torus", str(bad_torus), "--root", str(root)], "near-conflict"),
            (["--pod4-manifest", str(scs_path), "--root", str(root)], "scs-only"),
        ]
        for args, label in cases:
            rc, out, err = run_cli(args)
            assert rc == 1, f"{label}: rc={rc}"
            doc = parse_doc(out, err, label)
            assert doc["status"] == "fail" and doc["ok"] is False and doc["exit_code"] == 1
            assert doc["summary"]["failed"] == 1 and doc["items"][0]["status"] == "fail"
            assert len(doc["items"][0]["failures"]) >= 1
            rc2, out2, err2 = run_cli(args)
            assert (rc2, out2, err2) == (rc, out, err), f"{label}: repeat differs"


def test_usage_errors_exit_2() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        build_tree(root)
        # mutually exclusive modes
        rc, out, err = run_cli(["--discrete", "x", "--torus", "y"])
        assert rc == 2
        doc = parse_doc(out, err, "mutually-exclusive")
        assert doc["status"] == "usage_error" and doc["errors"][0]["code"] == "usage"
        # --walk must be refused without --sync and must not discover anything
        rc, out, err = run_cli(["--walk", "--root", str(root), "--max-report", "0"])
        assert rc == 2
        doc = parse_doc(out, err, "walk-without-sync")
        assert doc["status"] == "usage_error" and doc["errors"][0]["code"] == "sync_required"
        assert doc["items"] == [] and "discovery" not in doc
        # pod6 is never discoverable
        rc, out, err = run_cli(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod6_verifier"])
        assert rc == 2
        doc = parse_doc(out, err, "pod6-refused")
        assert doc["errors"][0]["code"] == "pod_dir_not_allowed"
        rc, out, err = run_cli(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod6"])
        assert rc == 2 and parse_doc(out, err, "pod6-alias-refused")["errors"][0]["code"] == "pod_dir_not_allowed"
        # --half only with --pod4-manifest; --pod-dir only with --walk
        rc, out, err = run_cli(["--discrete", "x", "--half", "upper"])
        assert rc == 2 and parse_doc(out, err, "half-only")["errors"][0]["code"] == "half_only_with_pod4"
        rc, out, err = run_cli(["--pod-dir", "pod1"])
        assert rc == 2 and parse_doc(out, err, "pod-dir-only")["errors"][0]["code"] == "pod_dir_only_with_walk"
        # no mode
        rc, out, err = run_cli([])
        assert rc == 2 and parse_doc(out, err, "no-mode")["errors"][0]["code"] == "mode_required"
        # negative max-report
        rc, out, err = run_cli(["--selftest", "--max-report", "-1"])
        assert rc == 2 and parse_doc(out, err, "negative-max-report")["errors"][0]["code"] == "max_report_negative"


def test_walk_gated_discovery_and_determinism() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        build_tree(root)
        args = ["--walk", "--sync", "--root", str(root), "--max-report", "0"]
        rc_a, out_a, err_a = run_cli(args, {"PYTHONHASHSEED": "0"})
        rc_b, out_b, err_b = run_cli(args, {"PYTHONHASHSEED": "987654"})
        assert rc_a == rc_b == 0, f"walk rc {rc_a} {rc_b}"
        assert out_a == out_b, "walk stdout differs across PYTHONHASHSEED"
        doc = parse_doc(out_a, err_a, "walk")
        expected_paths = sorted(
            [
                "runs/round1/pod1_lower_records/agents/a1/witness_d3.json",
                "runs/round1/pod2_torus_highd/agents/a2/witness_t2.json",
                "runs/round1/pod4_quantum_alpha/lower/agents/a4/manifest.json",
                "runs/round1/pod4_quantum_alpha/upper/agents/a3/manifest.json",
                "runs/round1/pod5_lean/agents/a5/manifest.json",
            ]
        )
        assert [it["path"] for it in doc["items"]] == expected_paths, [it["path"] for it in doc["items"]]
        assert [it["kind"] for it in doc["items"]] == [
            "discrete_z7",
            "continuous_torus",
            "pod4_lower",
            "pod4_upper",
            "pod5_lean",
        ]
        assert doc["summary"]["total"] == 5 and doc["summary"]["passed"] == 5 and doc["summary"]["failed"] == 0
        assert doc["summary"]["truncated"] is False
        assert doc["sync_attested"] is True and doc["status"] == "pass"
        disc = doc["discovery"]
        assert disc["pod_dirs"] == sorted(
            [
                "runs/round1/pod1_lower_records",
                "runs/round1/pod2_torus_highd",
                "runs/round1/pod3_blowup",
                "runs/round1/pod4_quantum_alpha",
                "runs/round1/pod5_lean",
            ]
        )
        assert disc["files_scanned"] == 12 and disc["json_files"] == 6 and disc["ignored_json"] == 1
        assert disc["skipped_symlinks"] == 1 and disc["skipped_dirs"] == 1
        assert not any("pod6" in p or "round2" in p or "scratch" in p for p in [it["path"] for it in doc["items"]])
        # json-out bytes must equal stdout bytes
        out_path = root / "evidence" / "walk.json"
        rc_c, out_c, err_c = run_cli(args + ["--json-out", str(out_path)])
        assert rc_c == 0 and out_c == out_a and err_c == b""
        assert out_path.read_bytes() == out_a
        # --pod-dir filter and subdir allowance
        rc_d, out_d, err_d = run_cli(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod1", "--max-report", "0"])
        doc_d = parse_doc(out_d, err_d, "walk-pod1")
        assert rc_d == 0 and doc_d["summary"]["total"] == 1 and doc_d["items"][0]["kind"] == "discrete_z7"
        rc_e, out_e, err_e = run_cli(
            ["--walk", "--sync", "--root", str(root), "--pod-dir", "runs/round1/pod4_quantum_alpha/upper", "--max-report", "0"]
        )
        doc_e = parse_doc(out_e, err_e, "walk-pod4-upper-subdir")
        assert rc_e == 0 and doc_e["summary"]["total"] == 1 and doc_e["items"][0]["kind"] == "pod4_upper"
        assert doc_e["discovery"]["pod_dirs"] == ["runs/round1/pod4_quantum_alpha/upper"]


def test_walk_nothing_found_exit_4() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "runs" / "round1").mkdir(parents=True)
        rc, out, err = run_cli(["--walk", "--sync", "--root", str(root)])
        assert rc == 4, f"empty walk rc={rc}"
        doc = parse_doc(out, err, "walk-empty")
        assert doc["status"] == "nothing_found" and doc["ok"] is False and doc["exit_code"] == 4
        assert doc["summary"]["total"] == 0 and doc["items"] == []
        rc2, out2, err2 = run_cli(["--walk", "--sync", "--root", str(root)])
        assert (rc2, out2, err2) == (rc, out, err)


def test_walk_max_report_truncation() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        r1 = root / "runs" / "round1" / "pod1_lower_records"
        for i in range(5):
            wjson(r1 / "agents" / f"w{i}.json", disc_obj(grid_disc(3), 3, f"w{i}"))
        rc, out, err = run_cli(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod1", "--max-report", "2"])
        assert rc == 0
        doc = parse_doc(out, err, "walk-max-report")
        assert len(doc["items"]) == 2 and doc["summary"]["total"] == 5 and doc["summary"]["passed"] == 5
        assert doc["summary"]["truncated"] is True and doc["summary"]["max_report"] == 2
        assert sum(doc["counts_by_kind"].values()) == 5
        rc2, out2, err2 = run_cli(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod1", "--max-report", "0"])
        doc2 = parse_doc(out2, err2, "walk-unlimited")
        assert rc2 == 0 and len(doc2["items"]) == 5 and doc2["summary"]["truncated"] is False


def test_input_errors_exit_3() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        rc, out, err = run_cli(["--discrete", str(root / "missing.json"), "--root", str(root)])
        assert rc == 3, f"missing input rc={rc}"
        doc = parse_doc(out, err, "missing-discrete")
        assert doc["status"] == "input_error" and doc["ok"] is False and doc["exit_code"] == 3
        assert doc["errors"][0]["code"] == "input_missing"
        rc2, out2, err2 = run_cli(["--walk", "--sync", "--root", str(root), "--pod-dir", "pod1"])
        assert rc2 == 3
        doc2 = parse_doc(out2, err2, "missing-pod-dir")
        assert doc2["errors"][0]["code"] == "pod_dir_missing"


def test_schema_document_consistency() -> None:
    schema = json.loads(SCHEMA_PATH.read_text(encoding="utf-8"))
    required_top = set(schema["required"])
    props = schema["properties"]
    docs: list[dict] = []
    rc, out, err = run_cli(["--selftest"])
    docs.append(parse_doc(out, err, "schema-selftest"))
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        build_tree(root)
        rc, out, err = run_cli(["--walk", "--sync", "--root", str(root), "--max-report", "0"])
        docs.append(parse_doc(out, err, "schema-walk"))
        rc, out, err = run_cli([])
        docs.append(parse_doc(out, err, "schema-usage"))
    for doc in docs:
        assert required_top <= set(doc), f"missing top-level keys: {required_top - set(doc)}"
        assert doc["schema"] == props["schema"]["const"]
        assert doc["mode"] in props["mode"]["enum"], doc["mode"]
        assert doc["status"] in props["status"]["enum"], doc["status"]
        assert doc["exit_code"] in props["exit_code"]["enum"], doc["exit_code"]
        assert set(doc["summary"]) == set(props["summary"]["required"])
        assert set(doc["counts_by_kind"]) == set(props["counts_by_kind"]["required"])
        for item in doc["items"]:
            assert set(props["items"]["items"]["required"]) <= set(item)
            assert item["kind"] in props["items"]["items"]["properties"]["kind"]["enum"]
            assert item["status"] in ("pass", "fail")


def test_no_pycache_or_stray_files() -> None:
    stray = [p for p in HERE.rglob("*") if p.name == "__pycache__" or p.suffix == ".pyc"]
    assert stray == [], f"bytecode artifacts found: {stray}"
    tmp_stray = [p for p in HERE.rglob("*.tmp.*") if p.is_file()]
    assert tmp_stray == [], f"stray temp files found: {tmp_stray}"


TESTS = (
    test_help_is_only_non_json_stdout,
    test_selftest_passes_and_is_deterministic,
    test_selftest_json_out_identical,
    test_single_file_valid_modes,
    test_explicit_half_and_half_mismatch,
    test_invalid_witnesses_exit_1,
    test_usage_errors_exit_2,
    test_walk_gated_discovery_and_determinism,
    test_walk_nothing_found_exit_4,
    test_walk_max_report_truncation,
    test_input_errors_exit_3,
    test_schema_document_consistency,
    test_no_pycache_or_stray_files,
)


def main() -> int:
    failures: list[tuple[str, str]] = []
    for test in TESTS:
        try:
            test()
        except AssertionError as exc:
            failures.append((test.__name__, str(exc) or "assertion failed"))
            print(f"FAIL {test.__name__}: {exc}")
        except Exception as exc:  # noqa: BLE001
            failures.append((test.__name__, f"{type(exc).__name__}: {exc}"))
            print(f"ERROR {test.__name__}: {type(exc).__name__}: {exc}")
        else:
            print(f"PASS {test.__name__}")
    print(f"RESULT tests={len(TESTS)} passed={len(TESTS) - len(failures)} failed={len(failures)}")
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
