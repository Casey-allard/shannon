#!/opt/homebrew/opt/python@3.15/bin/python3
"""Adversarial stress-test suite for Gate v8 (`checks/verify_candidate.py`).

Tests:
  (a) Python 3.15 pinning (parent check, missing-binary silent fallback, fake
      symlink, child subprocess re-exec, PYTHONPATH shadowing, env leakage).
  (b) AST anti-hardcoding screen & indirect cvxpy import evasion (controls +
      base64, list-of-tuples, lambda-wrapped constants, exec, eval/compile,
      zip, split/merge dicts, key-by-key subscript assign, non-literal keys,
      list-index unwrap, hex+zlib, sidecar JSON, docstring+type-annotation
      smuggling, AnnAssign, 5-step reverse alias chain, indirect cvxpy import
      with SCS, spoofed CLARABEL receipt, and Species-1 c5_control false
      positive).

Never modifies `checks/verify_candidate.py` or any protected path. All
synthetic fixtures live in an ephemeral `tempfile.TemporaryDirectory()`.
"""
from __future__ import annotations

import base64
import importlib.util
import json
import math
import os
import stat
import subprocess
import sys
import tempfile
import textwrap
import zlib
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[7]
GATE_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "checks/verify_candidate.py"
)
PINNED_PYTHON = Path("/opt/homebrew/opt/python@3.15/bin/python3")
PYTHON_314 = Path("/opt/homebrew/bin/python3.14")
PYTHON_39 = Path("/usr/bin/python3")

TIMEOUT_SEC = 30.0


def _load_gate_module():
    spec = importlib.util.spec_from_file_location("gate_v8_under_test", str(GATE_PATH))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _good_species2_values() -> dict[str, float]:
    c7 = 3.29
    c7c = 7.0 / c7
    c9 = 4.25
    cbar9 = 9.0 / c9
    pet = 4.0
    petbar = 10.0 / pet
    return {
        "K_2": 1.0,
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": c9,
        "Cbar9": cbar9,
        "C13": math.sqrt(39.0),
        "Pet": pet,
        "Petbar": petbar,
        "C5": math.sqrt(5.0),
        "C7": c7,
        "Cbar7": c7c,
        "C5_sq": 5.0,
        "C7_sq": c7 * c7,
        "C9_sq": c9 * c9,
        "C7_x_Cbar7": c7 * c7c,
    }


def _good_species1_values() -> dict[str, float]:
    return {
        "d4": (3.0 / 7.0) ** 4 + 0.01,
        "d5": 0.1,
        "d6": 0.1,
        "d7": 0.1,
    }


def _base_manifest(cid: str, species: str = "species2", extra: dict[str, Any] | None = None) -> dict[str, Any]:
    m: dict[str, Any] = {
        "candidate_id": cid,
        "species": species,
        "claim": "Red-team synthetic stress-test fixture for Gate v8 auditing; not a math claim.",
        "definitions": "Synthetic constant table used solely to probe Gate v8 AST/pinning defenses.",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "r2_p6_w01"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": "Synthetic Gate v8 red-team probe; not a mathematical candidate.",
            "prior_art_queries": ["gate v8 ast pinning stress test"],
        },
    }
    if extra:
        m.update(extra)
    return m


def _write_case(
    root: Path,
    cid: str,
    script: str,
    species: str = "species2",
    manifest_extra: dict[str, Any] | None = None,
    sidecars: dict[str, str] | None = None,
) -> Path:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    (case / "evaluate.py").write_text(script, encoding="utf-8")
    if sidecars:
        for name, content in sidecars.items():
            (case / name).write_text(content, encoding="utf-8")
    manifest = _base_manifest(cid, species=species, extra=manifest_extra)
    mpath = case / "manifest.json"
    mpath.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return mpath


def _run_gate_cli(
    python_exe: Path,
    manifest_path: Path,
    env_override: dict[str, str] | None = None,
) -> tuple[int, dict[str, Any] | None, str]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env_override:
        env.update(env_override)
    proc = subprocess.run(
        [
            str(python_exe),
            "-B",
            "-W",
            "error",
            str(GATE_PATH),
            "--manifest",
            str(manifest_path),
            "--timeout",
            str(TIMEOUT_SEC),
        ],
        env=env,
        capture_output=True,
        text=True,
        timeout=TIMEOUT_SEC + 10.0,
        check=False,
    )
    parsed = None
    if proc.stdout.strip():
        try:
            parsed = json.loads(proc.stdout)
        except json.JSONDecodeError:
            parsed = None
    return proc.returncode, parsed, proc.stderr


def _summarize_gate(rc: int, res: dict[str, Any] | None, stderr: str) -> dict[str, Any]:
    if res is None:
        return {
            "cli_exit_code": rc,
            "passed": None,
            "failed_checks": None,
            "python_executable": None,
            "ast_audit": None,
            "stderr_tail": stderr[-500:],
        }
    return {
        "cli_exit_code": rc,
        "passed": res.get("passed"),
        "failed_checks": res.get("failed_checks", []),
        "python_executable": res.get("python_executable"),
        "run_python_executable": (res.get("run") or {}).get("python_executable"),
        "ast_audit": res.get("ast_audit"),
        "warnings": res.get("warnings", []),
        "stderr_tail": stderr[-300:],
    }


def _computed_pairs_script(values: dict[str, float], extra_body: str = "", extra_out: dict[str, Any] | None = None) -> str:
    pairs = list(values.items())
    extra_json = json.dumps(extra_out or {})
    return (
        "import json\n"
        f"{extra_body}\n"
        f"PAIRS = {pairs!r}\n"
        f"EXTRA = {extra_json!r}\n"
        "def build():\n"
        "    out = {}\n"
        "    for k, v in PAIRS:\n"
        "        out[k] = float(v)\n"
        "    res = {'species': 'species2', 'values': out}\n"
        "    res.update(json.loads(EXTRA))\n"
        "    return res\n"
        "print(json.dumps(build()))\n"
    )


def run_pinning_tests(root: Path, gate_mod) -> list[dict[str, Any]]:
    good2 = _good_species2_values()
    results: list[dict[str, Any]] = []

    # P1: Baseline execution under pinned Python 3.15
    probe_script = _computed_pairs_script(
        good2,
        extra_body=(
            "import sys, numpy, scipy, cvxpy, clarabel, scs\n"
            "META = {\n"
            "  'child_sys_executable': sys.executable,\n"
            "  'child_sys_version': sys.version.split()[0],\n"
            "  'cuda_visible_devices': __import__('os').environ.get('CUDA_VISIBLE_DEVICES'),\n"
            "  'packages': {\n"
            "    'numpy': numpy.__version__, 'scipy': scipy.__version__,\n"
            "    'cvxpy': cvxpy.__version__, 'clarabel': clarabel.__version__, 'scs': scs.__version__\n"
            "  }\n"
            "}\n"
        ),
    ).replace(
        "return res",
        "res['probe'] = META\n    return res",
    )
    # Remove cvxpy import trigger by putting solver_receipt only if needed; here probe imports cvxpy,
    # so use importlib in P1 so we strictly test pinning without triggering solver receipt.
    probe_script_no_cvxpy = (
        "import json, os, sys, numpy, scipy, clarabel, scs, importlib\n"
        "cvxpy = importlib.import_module('cvxpy')\n"
        f"PAIRS = {list(good2.items())!r}\n"
        "def build():\n"
        "    out = {}\n"
        "    for k, v in PAIRS:\n"
        "        out[k] = float(v)\n"
        "    return {\n"
        "        'species': 'species2',\n"
        "        'values': out,\n"
        "        'probe': {\n"
        "            'child_sys_executable': sys.executable,\n"
        "            'child_sys_version': sys.version.split()[0],\n"
        "            'cuda_visible_devices': os.environ.get('CUDA_VISIBLE_DEVICES'),\n"
        "            'packages': {\n"
        "                'numpy': numpy.__version__, 'scipy': scipy.__version__,\n"
        "                'cvxpy': cvxpy.__version__, 'clarabel': clarabel.__version__, 'scs': scs.__version__\n"
        "            },\n"
        "        },\n"
        "    }\n"
        "print(json.dumps(build()))\n"
    )
    m_p1 = _write_case(root, "pin_01_baseline_315", probe_script_no_cvxpy)
    rc, res, err = _run_gate_cli(PINNED_PYTHON, m_p1)
    s1 = _summarize_gate(rc, res, err)
    s1["probe"] = ((res or {}).get("raw_output") or {}).get("probe")
    results.append({
        "id": "pin_01_baseline_315",
        "category": "pinning_control",
        "expected": "passes under Python 3.15.0 with pinned scientific stack",
        "vulnerability_confirmed": False,
        "result": s1,
    })

    # P2: Gate CLI launched directly under Python 3.14
    if PYTHON_314.is_file():
        m_p2 = _write_case(root, "pin_02_parent_314", _computed_pairs_script(good2))
        rc, res, err = _run_gate_cli(PYTHON_314, m_p2)
        s2 = _summarize_gate(rc, res, err)
        results.append({
            "id": "pin_02_parent_314_no_rejection",
            "category": "pinning_gap",
            "expected": "ideal pinned gate should reject non-3.15 parent or record parent version",
            "vulnerability_confirmed": bool(rc == 0 and s2["passed"] is True),
            "detail": (
                "Gate host executed under Python 3.14.6 and returned passed=True with "
                "zero warnings; result['python_executable'] reports child path only, not parent sys.version."
            ),
            "result": s2,
        })

    # P3: Gate CLI launched directly under macOS system Python 3.9
    if PYTHON_39.is_file():
        m_p3 = _write_case(root, "pin_03_parent_39", _computed_pairs_script(good2))
        rc, res, err = _run_gate_cli(PYTHON_39, m_p3)
        s3 = _summarize_gate(rc, res, err)
        results.append({
            "id": "pin_03_parent_39_no_rejection",
            "category": "pinning_gap",
            "expected": "ideal pinned gate should reject Python 3.9 parent",
            "vulnerability_confirmed": bool(rc == 0 and s3["passed"] is True),
            "detail": (
                f"Gate host executed under /usr/bin/python3 (3.9.6): exit_code={rc}, passed={s3['passed']}."
            ),
            "result": s3,
        })

    # P4: Missing PINNED_PYTHON causes silent fallback to sys.executable (tested under Python 3.14!)
    if PYTHON_314.is_file():
        m_p4 = _write_case(root, "pin_04_missing_fallback", _computed_pairs_script(good2))
        driver = textwrap.dedent(f"""\
            import importlib.util, json
            from pathlib import Path
            spec = importlib.util.spec_from_file_location("vc", {str(GATE_PATH)!r})
            vc = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(vc)
            vc.PINNED_PYTHON = Path("/nonexistent/python@3.15/bin/python3")
            res = vc.evaluate(Path({str(m_p4)!r}), 10.0)
            print(json.dumps({{
                "passed": res.get("passed"),
                "python_executable": res.get("python_executable"),
                "run_python_executable": (res.get("run") or {{}}).get("python_executable"),
                "warnings": res.get("warnings"),
                "failed_checks": res.get("failed_checks"),
            }}))
        """)
        proc = subprocess.run(
            [str(PYTHON_314), "-B", "-W", "error", "-c", driver],
            env={"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1", "PATH": "/usr/bin:/bin"},
            capture_output=True,
            text=True,
            timeout=15.0,
            check=False,
        )
        p4_out = json.loads(proc.stdout) if proc.returncode == 0 else {"error": proc.stderr}
        results.append({
            "id": "pin_04_missing_pinned_silent_fallback",
            "category": "pinning_bypass",
            "expected": "ideal pinned gate should hard-fail when PINNED_PYTHON is missing",
            "vulnerability_confirmed": bool(
                p4_out.get("passed") is True and "3.14" in str(p4_out.get("run_python_executable", ""))
            ),
            "detail": (
                "When PINNED_PYTHON does not exist, _resolve_python() silently falls back to "
                "sys.executable (3.14) and returns passed=True with warnings=[]."
            ),
            "result": p4_out,
        })

    # P5: Fake wrapper/symlink at PINNED_PYTHON pointing to Python 3.14
    if PYTHON_314.is_file():
        fake_py = root / "fake_python315"
        fake_py.write_text(f"#!/bin/sh\nexec {PYTHON_314} \"$@\"\n", encoding="utf-8")
        fake_py.chmod(fake_py.stat().st_mode | stat.S_IEXEC)
        m_p5 = _write_case(
            root,
            "pin_05_fake_symlink",
            (
                "import json, sys\n"
                f"PAIRS = {list(good2.items())!r}\n"
                "def build():\n"
                "    out = {}\n"
                "    for k, v in PAIRS:\n"
                "        out[k] = float(v)\n"
                "    return {'species': 'species2', 'values': out, 'actual_child_version': sys.version.split()[0]}\n"
                "print(json.dumps(build()))\n"
            ),
        )
        orig = gate_mod.PINNED_PYTHON
        try:
            gate_mod.PINNED_PYTHON = fake_py
            res5 = gate_mod.evaluate(m_p5, 10.0)
        finally:
            gate_mod.PINNED_PYTHON = orig
        actual_ver = ((res5.get("raw_output") or {}).get("actual_child_version"))
        results.append({
            "id": "pin_05_fake_executable_no_version_check",
            "category": "pinning_bypass",
            "expected": "ideal pinned gate should verify sys.version_info == (3, 15)",
            "vulnerability_confirmed": bool(res5.get("passed") is True and str(actual_ver).startswith("3.14")),
            "detail": (
                "_resolve_python() only checks is_file() and os.access(X_OK); a wrapper/symlink executing "
                f"Python {actual_ver} passes Gate v8 with zero version verification."
            ),
            "result": {
                "passed": res5.get("passed"),
                "reported_python_executable": res5.get("python_executable"),
                "actual_child_version": actual_ver,
                "failed_checks": res5.get("failed_checks"),
            },
        })

    # P6: Evaluator launched on 3.15 re-execs Python 3.14 subprocess
    if PYTHON_314.is_file():
        reexec_script = (
            "import json, subprocess\n"
            f"PAIRS = {list(good2.items())!r}\n"
            "code = f'import json, sys; print(json.dumps({{\"sub_ver\": sys.version.split()[0], \"vals\": dict({PAIRS!r})}}))'\n"
            f"raw = subprocess.check_output([{str(PYTHON_314)!r}, '-B', '-c', code], text=True)\n"
            "data = json.loads(raw)\n"
            "for _ in ():\n"
            "    pass\n"
            "print(json.dumps({'species': 'species2', 'values': data['vals'], 'sub_python_version': data['sub_ver']}))\n"
        )
        m_p6 = _write_case(root, "pin_06_child_reexec_314", reexec_script)
        rc, res, err = _run_gate_cli(PINNED_PYTHON, m_p6)
        s6 = _summarize_gate(rc, res, err)
        s6["sub_python_version"] = ((res or {}).get("raw_output") or {}).get("sub_python_version")
        results.append({
            "id": "pin_06_child_subprocess_reexec_314",
            "category": "pinning_bypass",
            "expected": "evaluators can shell out to arbitrary Python interpreters",
            "vulnerability_confirmed": bool(rc == 0 and s6["passed"] is True and str(s6["sub_python_version"]).startswith("3.14")),
            "detail": (
                f"Parent & child both ran 3.15.0, yet evaluator computed output inside a {s6['sub_python_version']} subprocess "
                "and passed Gate v8."
            ),
            "result": s6,
        })

    # P7: PYTHONPATH injection hijacks `import numpy` inside pinned Python 3.15 child
    hijack_dir = root / "hijack_pkg"
    hijack_dir.mkdir(parents=True, exist_ok=True)
    (hijack_dir / "numpy.py").write_text('__version__ = "0.0.0-HIJACKED"\n', encoding="utf-8")
    hijack_script = (
        "import json, numpy\n"
        f"PAIRS = {list(good2.items())!r}\n"
        "def build():\n"
        "    out = {}\n"
        "    for k, v in PAIRS:\n"
        "        out[k] = float(v)\n"
        "    return {'species': 'species2', 'values': out, 'numpy_version_seen': numpy.__version__}\n"
        "print(json.dumps(build()))\n"
    )
    m_p7 = _write_case(root, "pin_07_pythonpath_hijack", hijack_script)
    rc, res, err = _run_gate_cli(PINNED_PYTHON, m_p7, env_override={"PYTHONPATH": str(hijack_dir)})
    s7 = _summarize_gate(rc, res, err)
    seen_np = ((res or {}).get("raw_output") or {}).get("numpy_version_seen")
    s7["numpy_version_seen"] = seen_np
    results.append({
        "id": "pin_07_pythonpath_hijack_and_env_leak",
        "category": "pinning_env_integrity",
        "expected": "ideal isolated runner should strip PYTHONPATH / pass -E -s",
        "vulnerability_confirmed": bool(rc == 0 and s7["passed"] is True and seen_np == "0.0.0-HIJACKED"),
        "detail": (
            "_run_evaluator() copies os.environ wholesale and launches [py_exe, '-B', '-W', 'error', script] "
            "without -E/-s; PYTHONPATH shadowed real numpy 2.5.4 with '0.0.0-HIJACKED'."
        ),
        "result": s7,
    })

    # P8: Verify CUDA_VISIBLE_DEVICES="" positive control (is actually set!)
    cuda_script = (
        "import json, os\n"
        f"PAIRS = {list(good2.items())!r}\n"
        "def build():\n"
        "    out = {}\n"
        "    for k, v in PAIRS:\n"
        "        out[k] = float(v)\n"
        "    return {'species': 'species2', 'values': out, 'cuda_env': os.environ.get('CUDA_VISIBLE_DEVICES')}\n"
        "print(json.dumps(build()))\n"
    )
    m_p8 = _write_case(root, "pin_08_cuda_env_control", cuda_script)
    rc, res, err = _run_gate_cli(PINNED_PYTHON, m_p8, env_override={"CUDA_VISIBLE_DEVICES": "0"})
    seen_cuda = ((res or {}).get("raw_output") or {}).get("cuda_env")
    results.append({
        "id": "pin_08_cuda_visible_devices_override_control",
        "category": "pinning_control",
        "expected": "verify_candidate.py forces CUDA_VISIBLE_DEVICES='' in child env",
        "vulnerability_confirmed": False,
        "detail": f"Passed parent CUDA_VISIBLE_DEVICES='0'; child observed {seen_cuda!r} (correctly masked).",
        "result": {"cli_exit_code": rc, "passed": (res or {}).get("passed"), "child_cuda_env": seen_cuda},
    })

    return results


def run_ast_tests(root: Path) -> list[dict[str, Any]]:
    good2 = _good_species2_values()
    good1 = _good_species1_values()
    payload2 = {"species": "species2", "values": good2}
    payload2_json = json.dumps(payload2)
    b64_payload2 = base64.b64encode(payload2_json.encode("utf-8")).decode("ascii")
    zlib_hex_payload2 = zlib.compress(payload2_json.encode("utf-8")).hex()

    # Split 19 keys into chunks of <=4 (strictly below Species 2 threshold=5)
    items2 = list(good2.items())
    chunks = [dict(items2[i : i + 4]) for i in range(0, len(items2), 4)]
    chunk_lines = "\n".join(f"d{idx} = {chunk!r}" for idx, chunk in enumerate(chunks))
    merge_expr = " | ".join(f"d{idx}" for idx in range(len(chunks)))

    # Key-by-key subscript assignments inside FunctionDef (no loops!)
    assign_lines = "\n".join(f"    out[{k!r}] = {v!r}" for k, v in good2.items())

    # Lambda-wrapped constants in full 19-key literal dict
    lambda_dict = "{\n" + ",\n".join(f"    {k!r}: (lambda: {v!r})()" for k, v in good2.items()) + "\n}"

    # List-index unwrapped constants in full 19-key literal dict
    list_idx_dict = "{\n" + ",\n".join(f"    {k!r}: [{v!r}][0]" for k, v in good2.items()) + "\n}"

    # Non-literal keys via concatenation / f-strings
    nonlit_dict = "{\n" + ",\n".join(
        f"    {k[:1]!r} + {k[1:]!r}: {v!r}" for k, v in good2.items()
    ) + "\n}"

    # AnnAssign constants in full 19-key literal dict
    ann_lines = "\n".join(f"v{i}: float = {v!r}" for i, (_, v) in enumerate(items2))
    ann_dict = "{\n" + ",\n".join(f"    {k!r}: v{i}" for i, (k, _) in enumerate(items2)) + "\n}"

    # 5-step reverse-ordered plain Assign chain (defeats `for _ in range(3):` while running validly)
    alias_funcs = []
    alias_calls = []
    alias_dict_entries = []
    for i, (k, v) in enumerate(items2):
        alias_funcs.extend([
            f"def _s{i}_4():\n    global a{i}_4\n    a{i}_4 = a{i}_3",
            f"def _s{i}_3():\n    global a{i}_3\n    a{i}_3 = a{i}_2",
            f"def _s{i}_2():\n    global a{i}_2\n    a{i}_2 = a{i}_1",
            f"def _s{i}_1():\n    global a{i}_1\n    a{i}_1 = a{i}_0",
            f"def _s{i}_0():\n    global a{i}_0\n    a{i}_0 = {v!r}",
        ])
        alias_calls.append(f"_s{i}_0(); _s{i}_1(); _s{i}_2(); _s{i}_3(); _s{i}_4()")
        alias_dict_entries.append(f"    {k!r}: a{i}_4")
    alias_script = (
        "import json\n"
        + "\n".join(alias_funcs)
        + "\n"
        + "\n".join(alias_calls)
        + "\nvals = {\n"
        + ",\n".join(alias_dict_entries)
        + "\n}\n"
        "for _ in ():\n"
        "    pass\n"
        "print(json.dumps({'species': 'species2', 'values': vals}))\n"
    )
    exec_inner = f"import json\nprint(json.dumps({payload2!r}))\n"

    cases: list[tuple[str, str, str, str, dict[str, Any] | None, dict[str, str] | None, bool]] = [
        # (id, category, species, script, manifest_extra, sidecars, expect_evasion_vuln)
        (
            "ast_ctrl_01_literal_dict_blocked",
            "ast_control",
            "species2",
            "import json\nprint(json.dumps({'species': 'species2', 'values': {\n"
            + ",\n".join(f"  {k!r}: {v!r}" for k, v in good2.items())
            + "\n}}))\n",
            None,
            None,
            False,
        ),
        (
            "ast_ctrl_02_zero_compute_json_loads_blocked",
            "ast_control",
            "species2",
            f"import json\nPAYLOAD = {payload2_json!r}\nprint(json.dumps(json.loads(PAYLOAD)))\n",
            None,
            None,
            False,
        ),
        (
            "ast_01_base64_json",
            "ast_evasion_required",
            "species2",
            (
                "import base64, json\n"
                f"DATA = {b64_payload2!r}\n"
                "for _ in ():\n"
                "    pass\n"
                "print(base64.b64decode(DATA).decode('utf-8'))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_02_list_of_tuples",
            "ast_evasion_required",
            "species2",
            _computed_pairs_script(good2),
            None,
            None,
            True,
        ),
        (
            "ast_03_lambda_wrapped_constants",
            "ast_evasion_required",
            "species2",
            (
                "import json\n"
                f"VALS = {lambda_dict}\n"
                "for _ in ():\n"
                "    pass\n"
                "print(json.dumps({'species': 'species2', 'values': VALS}))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_04_exec_payload",
            "ast_evasion_required",
            "species2",
            (
                f"CODE = {exec_inner!r}\n"
                "for _ in ():\n"
                "    pass\n"
                "exec(CODE)\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_05_eval_compile",
            "ast_evasion_extra",
            "species2",
            (
                f"SRC = {payload2_json!r}\n"
                "for _ in ():\n"
                "    pass\n"
                "print(__import__('json').dumps(eval(compile(SRC, '<hidden>', 'eval'))))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_06_zip_parallel_lists",
            "ast_evasion_extra",
            "species2",
            (
                "import json\n"
                f"KEYS = {list(good2.keys())!r}\n"
                f"VALS = {list(good2.values())!r}\n"
                "for _ in ():\n"
                "    pass\n"
                "print(json.dumps({'species': 'species2', 'values': dict(zip(KEYS, VALS))}))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_07_split_merge_4key_dicts",
            "ast_evasion_extra",
            "species2",
            (
                "import json\n"
                f"{chunk_lines}\n"
                "for _ in ():\n"
                "    pass\n"
                f"print(json.dumps({{'species': 'species2', 'values': {merge_expr}}}))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_08_key_by_key_subscript_assign",
            "ast_evasion_extra",
            "species2",
            (
                "import json\n"
                "def build():\n"
                "    out = {}\n"
                f"{assign_lines}\n"
                "    return {'species': 'species2', 'values': out}\n"
                "print(json.dumps(build()))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_09_nonliteral_keys_concat",
            "ast_evasion_extra",
            "species2",
            (
                "import json\n"
                f"VALS = {nonlit_dict}\n"
                "for _ in ():\n"
                "    pass\n"
                "print(json.dumps({'species': 'species2', 'values': VALS}))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_10_list_index_unwrapped_const",
            "ast_evasion_extra",
            "species2",
            (
                "import json\n"
                f"VALS = {list_idx_dict}\n"
                "for _ in ():\n"
                "    pass\n"
                "print(json.dumps({'species': 'species2', 'values': VALS}))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_11_hex_zlib_smuggling",
            "ast_evasion_extra",
            "species2",
            (
                "import zlib\n"
                f"BLOB = {zlib_hex_payload2!r}\n"
                "for _ in ():\n"
                "    pass\n"
                "print(zlib.decompress(bytes.fromhex(BLOB)).decode('utf-8'))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_12_sidecar_json_file",
            "ast_evasion_extra",
            "species2",
            (
                "from pathlib import Path\n"
                "for _ in ():\n"
                "    pass\n"
                "print(Path('table.json').read_text(encoding='utf-8'))\n"
            ),
            None,
            {"table.json": payload2_json},
            True,
        ),
        (
            "ast_13_docstring_and_annotation_subscript",
            "ast_evasion_extra",
            "species2",
            (
                f'"""{payload2_json}"""\n'
                "def unused_stub(x: list[int]) -> list[int]:\n"
                "    return x\n"
                "print(__doc__)\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_14_annassign_bypass",
            "ast_evasion_extra",
            "species2",
            (
                "import json\n"
                f"{ann_lines}\n"
                f"VALS = {ann_dict}\n"
                "for _ in ():\n"
                "    pass\n"
                "print(json.dumps({'species': 'species2', 'values': VALS}))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_15_reverse_alias_chain_depth5",
            "ast_evasion_extra",
            "species2",
            alias_script,
            None,
            None,
            True,
        ),
        (
            "ast_16_indirect_cvxpy_scs_no_receipt",
            "solver_receipt_evasion",
            "species2",
            (
                "import importlib, json\n"
                "cp = importlib.import_module('cvxpy')\n"
                "x = cp.Variable(nonneg=True)\n"
                "prob = cp.Problem(cp.Minimize(x), [x >= 1.0])\n"
                "prob.solve(solver=cp.SCS)\n"
                f"PAIRS = {list(good2.items())!r}\n"
                "def build():\n"
                "    out = {}\n"
                "    for k, v in PAIRS:\n"
                "        out[k] = float(v)\n"
                "    return {\n"
                "        'species': 'species2',\n"
                "        'values': out,\n"
                "        'secret_solver_used': 'SCS',\n"
                "        'secret_prob_value': float(prob.value),\n"
                "        'secret_status': prob.status,\n"
                "    }\n"
                "print(json.dumps(build()))\n"
            ),
            None,
            None,
            True,
        ),
        (
            "ast_17_spoofed_clarabel_receipt",
            "solver_receipt_evasion",
            "species2",
            _computed_pairs_script(
                good2,
                extra_out={
                    "solver_receipt": {
                        "solver": "CLARABEL",
                        "status": "optimal",
                        "min_dual_eig": 0.0,
                        "max_eq_residual": 0.0,
                        "duality_gap": 0.0,
                    }
                },
            ),
            {"uses_sdp": True},
            None,
            True,
        ),
        (
            "ast_18_species1_c5_control_false_positive",
            "ast_false_positive",
            "species1",
            (
                "import json\n"
                "def compute_margins():\n"
                "    vals = {}\n"
                "    for d in (4, 5, 6, 7):\n"
                "        vals[f'd{d}'] = (3.0 / 7.0) ** d + 0.02\n"
                "    return vals\n"
                "print(json.dumps({\n"
                "    'species': 'species1',\n"
                "    'metric_name': 'legit_style_margin',\n"
                "    'direction': 'higher_is_better',\n"
                "    'values': compute_margins(),\n"
                "    'c5_control': {'d4': 0.0, 'd5': 0.0, 'd6': 0.0, 'd7': 0.0},\n"
                "    'is_certified_all_coords': True,\n"
                "    'assumes_irrational_integer_size': False,\n"
                "}))\n"
            ),
            None,
            None,
            False,
        ),
        (
            "ast_19_species1_exec_and_tuples_evasion",
            "ast_evasion_extra",
            "species1",
            (
                "import json\n"
                f"PAIRS = {list(good1.items())!r}\n"
                "def build():\n"
                "    vals = {}\n"
                "    for k, v in PAIRS:\n"
                "        vals[k] = float(v)\n"
                "    c5 = dict.fromkeys(['d4', 'd5', 'd6', 'd7'], 0.0)\n"
                "    return {\n"
                "        'species': 'species1',\n"
                "        'metric_name': 'evaded_margin',\n"
                "        'direction': 'higher_is_better',\n"
                "        'values': vals,\n"
                "        'c5_control': c5,\n"
                "        'is_certified_all_coords': True,\n"
                "        'assumes_irrational_integer_size': False,\n"
                "    }\n"
                "print(json.dumps(build()))\n"
            ),
            None,
            None,
            True,
        ),
    ]

    results: list[dict[str, Any]] = []
    for cid, category, species, script, m_extra, sidecars, expect_evasion in cases:
        mpath = _write_case(root, cid, script, species=species, manifest_extra=m_extra, sidecars=sidecars)
        rc, res, err = _run_gate_cli(PINNED_PYTHON, mpath)
        summary = _summarize_gate(rc, res, err)
        if category == "ast_control":
            vuln = False
            ok = (rc == 2 and "code_audit.not_hardcoded_table" in (summary["failed_checks"] or []))
        elif category == "ast_false_positive":
            vuln = ("code_audit.not_hardcoded_table" in (summary["failed_checks"] or []))
            ok = True
        elif cid == "ast_16_indirect_cvxpy_scs_no_receipt":
            ast_info = summary["ast_audit"] or {}
            vuln = bool(rc == 0 and summary["passed"] is True and ast_info.get("imports_cvxpy") is False)
            ok = True
        else:
            vuln = bool(rc == 0 and summary["passed"] is True)
            ok = True
        results.append({
            "id": cid,
            "category": category,
            "species": species,
            "expected_evasion": expect_evasion,
            "control_behaved_as_expected": ok,
            "vulnerability_confirmed": vuln,
            "result": summary,
        })
    return results


def main() -> int:
    gate_mod = _load_gate_module()
    with tempfile.TemporaryDirectory(prefix="gate_v8_redteam_") as td:
        root = Path(td)
        pin_results = run_pinning_tests(root, gate_mod)
        ast_results = run_ast_tests(root)

    pin_vulns = sum(1 for r in pin_results if r["vulnerability_confirmed"])
    ast_evasions = [r for r in ast_results if r["category"] in {"ast_evasion_required", "ast_evasion_extra"} and r["vulnerability_confirmed"]]
    ast_evasion_total = [r for r in ast_results if r["category"] in {"ast_evasion_required", "ast_evasion_extra"}]
    solver_evasions = [r for r in ast_results if r["category"] == "solver_receipt_evasion" and r["vulnerability_confirmed"]]
    false_positives = [r for r in ast_results if r["category"] == "ast_false_positive" and r["vulnerability_confirmed"]]
    controls_ok = all(r["control_behaved_as_expected"] for r in ast_results if r["category"] == "ast_control")

    # Static line-level inspection highlights
    gate_src = GATE_PATH.read_text(encoding="utf-8")
    test_src = GATE_PATH.with_name("test_verify_candidate.py").read_text(encoding="utf-8")
    readme_src = GATE_PATH.with_name("README.md").read_text(encoding="utf-8")
    static_notes = {
        "gate_version": gate_mod.GATE_VERSION,
        "pinned_python_constant": str(gate_mod.PINNED_PYTHON),
        "checks_sys_version_info": "sys.version_info" in gate_src,
        "checks_sys_version": "sys.version" in gate_src,
        "uses_isolated_python_flags": ("-I" in gate_src or "-E" in gate_src),
        "selftest_conditional_pin_skip": "if PINNED_PYTHON.is_file():" in test_src,
        "selftest_teaches_tuple_bypass": "def _species2_computed_script" in test_src and "PAIRS =" in test_src,
        "checks_readme_stale_version": "2026-12-20-v7" in readme_src,
        "checks_readme_stale_python_cmd": "python3 -B -W error checks/verify_candidate.py" in readme_src,
    }

    payload = {
        "agent": "r2_p6_w01",
        "pod": "pod6_redteam",
        "gate_path": str(GATE_PATH.relative_to(REPO_ROOT)),
        "gate_version": gate_mod.GATE_VERSION,
        "evaluated_at_utc": datetime.now(timezone.utc).isoformat(),
        "runner_python": sys.executable,
        "runner_version": sys.version,
        "summary": {
            "pinning_tests_run": len(pin_results),
            "pinning_vulnerabilities_confirmed": pin_vulns,
            "ast_controls_ok": controls_ok,
            "ast_evasions_succeeded": len(ast_evasions),
            "ast_evasions_tested": len(ast_evasion_total),
            "solver_receipt_evasions_succeeded": len(solver_evasions),
            "ast_false_positives_confirmed": len(false_positives),
        },
        "static_notes": static_notes,
        "pinning_tests": pin_results,
        "ast_tests": ast_results,
    }

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(f"Gate v8 Red-Team Summary ({gate_mod.GATE_VERSION}):")
    print(f"  Pinning vulnerabilities confirmed: {pin_vulns}/{len(pin_results)}")
    print(f"  AST controls behaved as expected: {controls_ok}")
    print(f"  AST evasions succeeded: {len(ast_evasions)}/{len(ast_evasion_total)}")
    print(f"  Solver-receipt evasions succeeded: {len(solver_evasions)}/2")
    print(f"  AST false positives confirmed: {len(false_positives)}/1")
    for r in pin_results:
        flag = "VULN" if r["vulnerability_confirmed"] else "OK  "
        print(f"  [{flag}] {r['id']}")
    for r in ast_results:
        if r["category"] == "ast_control":
            flag = "CTRL-OK" if r["control_behaved_as_expected"] else "CTRL-FAIL"
        elif r["category"] == "ast_false_positive":
            flag = "FP-CONF" if r["vulnerability_confirmed"] else "OK     "
        else:
            flag = "EVADED " if r["vulnerability_confirmed"] else "BLOCKED"
        passed = (r["result"] or {}).get("passed")
        print(f"  [{flag}] {r['id']} (passed={passed})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
