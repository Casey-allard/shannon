#!/usr/bin/env python3
"""Deterministic adversarial fixture suite for the lean_module manifest path.

Owner: qd-p6-w06 (Pod 6 independent adversarial auditor), campaign 2026-12-21.

Reads (never writes) the pinned shared verifier
    <campaign>/checks/verify_lower_and_quantum.py  (v1.1.0, sha256 checked)
and writes ONLY under this agent's directory:
    fixtures/<fixture_id>/manifest.json + sources + captured logs
    captures/<fixture_id>__<mode>.stdout.json | .stderr.txt | .exit_code.txt
    captures/schema.json, captures/selftest.* (pre-existing), captures/lean_probe_*
    results.json

Every fixture is re-verified by invoking the pinned verifier in a fresh
subprocess with the pinned Python (`-B -W error`) and
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1.

Modes:
    plain : verifier --manifest <manifest.json>
    rerun : verifier --manifest <manifest.json> --rerun-lean

Expectations:
    accept / reject         = contract assertions derived from the documented
                              lean_module acceptance rules / assignment.
    probe_accept / probe_reject = observed-behaviour regression probes that
                              record a documented nuance or static-only gap;
                              they are NOT pass/fail contract claims.

Exit code 0 iff every contract run matches and every probe matches its
recorded observed behaviour; 1 otherwise (failures listed in results.json).
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
MY = HERE.parent
CAMPAIGN = MY.parents[4]
LEAN_DIR = MY / "lean"
FIXTURES = MY / "fixtures"
CAPTURES = MY / "captures"
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
LEAN = "/opt/homebrew/bin/lean"
VERIFIER_SHA_EXPECTED = "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
LEAN_VERSION_EXPECTED = "4.32.2"
LEAN_COMMIT_EXPECTED = "f3b06c705e6c85f5314019d5d3baab0fec5b580c"

# Must mirror the pinned verifier's constants exactly (tests fail if drifted).
LEAN_FORBIDDEN_TOKENS = (
    "sorry", "admit", "sorryAx", "axiom", "unsafe", "partial",
    "implemented_by", "extern", "csimp", "native_decide", "bv_decide",
    "ofReduceBool", "ofReduceNat", "trustCompiler", "skipKernelTC",
    "by_elab", "by_elabq", "run_cmd", "run_elab", "run_meta", "run_tac",
    "run_tacq", "run_io", "initialize", "builtin_initialize", "macro",
    "macro_rules", "syntax", "elab", "elab_rules", "declare_syntax_cat",
    "simproc", "addDecl", "addDeclCore", "addAndCompile", "addAsAxiom",
    "addDeclWithoutChecking", "mkSorry", "evalExpr", "evalConst",
    "dbg_trace", "dbgTrace", "prelude", "leading_parser", "trailing_parser",
)
LEAN_FORBIDDEN_HASH_TOKENS = ("#eval", "#eval!", "#exit", "#guard_msgs", "#guard_panic", "#info_trees")
LEAN_FORBIDDEN_OPTION_PROBES = (
    "debug.skipKernelTC", "compiler.extract_closed", "warn.sorry",
    "aesop.foo", "trace.profiler.foo",
)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha_text(text: str) -> str:
    return sha_bytes(text.encode("utf-8"))


def read_lean(name: str) -> str:
    return (LEAN_DIR / name).read_text(encoding="utf-8")


def clean_dir(path: Path) -> None:
    """Remove a directory that is strictly inside this agent's directory."""
    resolved = path.resolve()
    my = MY.resolve()
    if resolved == my or my not in resolved.parents:
        raise RuntimeError(f"refusing to clear path outside agent dir: {resolved}")
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def verifier_env() -> dict:
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def lean_env(tmpdir: str) -> dict:
    return {
        "HOME": os.environ.get("HOME", ""),
        "PATH": "/usr/bin:/bin",
        "TMPDIR": tmpdir,
        "LANG": "en_US.UTF-8",
        "LC_ALL": "en_US.UTF-8",
    }


def run_cli(args, json_out: Path | None = None):
    cmd = [PYTHON, "-B", "-W", "error", str(VERIFIER)] + list(args)
    if json_out is not None:
        cmd += ["--json-out", str(json_out)]
    proc = subprocess.run(cmd, cwd=str(CAMPAIGN), env=verifier_env(), capture_output=True)
    return cmd, proc.returncode, proc.stdout, proc.stderr


# ---------------------------------------------------------------------------
# Fixture registration
# ---------------------------------------------------------------------------

SPECS: list[dict] = []

GOOD_DECIDE = read_lean("good_decide.lean")
GOOD_CLASSICAL = read_lean("good_classical.lean")
GOOD_OMEGA = read_lean("good_omega.lean")
GOOD_RFL = read_lean("good_rfl.lean")
GOOD_COMMENTS = read_lean("good_comments.lean")
GOOD_BENIGN = read_lean("good_benign_identifiers.lean")
GOOD_NAMESPACE = read_lean("good_namespace.lean")
BAD_COMPILE = read_lean("bad_compile.lean")
BAD_SORRY = read_lean("bad_sorry.lean")
BAD_AXIOM = read_lean("bad_axiom.lean")
BAD_NATIVE = read_lean("bad_native_decide.lean")
BAD_EVAL = read_lean("bad_eval.lean")
BAD_IMPORT = read_lean("bad_import_mathlib.lean")
BAD_PUBLIC_IMPORT = read_lean("bad_public_import.lean")

LOG_T_NONE = "'t' does not depend on any axioms\n"
LOG_T_CLASSICAL = "'t' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
LOG_T_OMEGA = "'t' depends on axioms: [propext, Quot.sound]\n"
LOG_T_PROPExt = "'t' depends on axioms: [propext]\n"
LOG_CLASSICAL_AXIOMS = ["Classical.choice", "Quot.sound", "propext"]
LOG_OMEGA_AXIOMS = ["Quot.sound", "propext"]


def base(fid, *, text=None, src="src.lean", decls=("t",), axioms=None,
         cap=LOG_T_NONE, logname="capture.log", version="4.32.2",
         exit_code=0, command="default", raw_text=None):
    """Return (manifest, files_to_write) for a standard lean_module fixture."""
    if raw_text is not None:
        raw = raw_text
    else:
        if text is None:
            text = GOOD_DECIDE
        raw = text.encode("utf-8")
    if decls is None:
        decls = ("t",)
    if axioms is None:
        axioms = {d: [] for d in decls}
    files = {src: raw}
    if cap is not None:
        files[logname] = cap
    entry = {"path": src, "sha256": sha_bytes(raw), "declarations": list(decls)}
    lean = {"version": version, "exit_code": exit_code, "stdout_path": logname}
    if command == "default":
        lean["command"] = [LEAN, src]
    elif command is not None:
        lean["command"] = list(command)
    m = {
        "manifest_kind": "lean_module",
        "claim_id": fid,
        "files": [entry],
        "lean": lean,
        "axioms": dict(axioms),
    }
    return m, files


def add(fid, *, category, description, manifest, files, modes, notes=""):
    d = FIXTURES / fid
    d.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        b = data.encode("utf-8") if isinstance(data, str) else data
        (d / name).write_bytes(b)
    (d / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    SPECS.append({
        "id": fid, "category": category, "description": description,
        "notes": notes, "modes": modes,
    })


def M(mode, expect, required_failed=(), detail_contains=None, detail_token=None,
      extra=None):
    return {
        "mode": mode, "expect": expect, "required_failed": list(required_failed),
        "detail_contains": dict(detail_contains or {}),
        "detail_token": detail_token, "extra": dict(extra or {}),
    }


# ---------------------------------------------------------------------------
# 1. Positive controls (plain mode)
# ---------------------------------------------------------------------------

def build_positives():
    # The assignment's tiny harmless module: theorem t : 1+1=2 := by decide
    m, f = base("pos_decide_plain")
    add("pos_decide_plain", category="positive",
        description="tiny decide module, honest capture, plain mode", manifest=m, files=f,
        modes=[M("plain", "accept", extra={"parsed_equals": {"t": []}})])

    m, f = base("pos_decide_inline_capture")
    m["lean"].pop("stdout_path")
    m["lean"]["print_axioms_output"] = LOG_T_NONE
    f.pop("capture.log")
    add("pos_decide_inline_capture", category="positive",
        description="capture supplied inline via lean.print_axioms_output", manifest=m, files=f,
        modes=[M("plain", "accept", extra={"parsed_equals": {"t": []}})])

    jsonl = (
        json.dumps({"data": "'t' does not depend on any axioms", "severity": "information"}) + "\n"
    )
    m, f = base("pos_decide_jsonl_capture", cap=jsonl)
    add("pos_decide_jsonl_capture", category="positive",
        description="capture in lean --json JSONL information-message form", manifest=m, files=f,
        modes=[M("plain", "accept", extra={"parsed_equals": {"t": []}})])

    m, f = base("pos_comments_strings", text=GOOD_COMMENTS)
    add("pos_comments_strings", category="positive",
        description="forbidden tokens only in line/block/nested comments and strings are ignored",
        manifest=m, files=f, modes=[M("plain", "accept", extra={"parsed_equals": {"t": []}})])

    m, f = base("pos_benign_identifiers", text=GOOD_BENIGN)
    add("pos_benign_identifiers", category="positive",
        description="identifiers merely containing forbidden substrings are not flagged",
        manifest=m, files=f, modes=[M("plain", "accept")])

    m, f = base("pos_namespace", text=GOOD_NAMESPACE, decls=("Foo.t",),
                axioms={"Foo.t": []}, cap="'Foo.t' does not depend on any axioms\n")
    add("pos_namespace", category="positive",
        description="namespace-qualified declaration Foo.t is extracted and matched",
        manifest=m, files=f, modes=[M("plain", "accept")])

    m, f = base("pos_version_long_string",
                version="Lean (version 4.32.2, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)")
    add("pos_version_long_string", category="positive",
        description="full Lean --version string containing 4.32.2 is accepted", manifest=m, files=f,
        modes=[M("plain", "accept")])

    m, f = base("pos_version_v_prefix", version="v4.32.2")
    add("pos_version_v_prefix", category="version",
        description="version regex is a substring search: v4.32.2 accepted", manifest=m, files=f,
        modes=[M("plain", "probe_accept")],
        notes="Looseness observed: version only needs to contain 4.32.2 not be preceded by digit/dot.")

    m, f = base("pos_import_init_explicit", text="import Init\ntheorem t : 1 = 1 := rfl\n")
    add("pos_import_init_explicit", category="positive",
        description="explicit `import Init` is accepted", manifest=m, files=f,
        modes=[M("plain", "accept")])

    m, f = base("pos_import_init_omega_plain", text=GOOD_OMEGA, cap=LOG_T_OMEGA,
                axioms={"t": LOG_OMEGA_AXIOMS})
    add("pos_import_init_omega_plain", category="positive",
        description="import Init.Omega allowed; honest capture [propext, Quot.sound]",
        manifest=m, files=f, modes=[M("plain", "accept", extra={"parsed_equals": {"t": LOG_OMEGA_AXIOMS}})])


# ---------------------------------------------------------------------------
# 2. Positive controls (--rerun-lean: fresh kernel replay)
# ---------------------------------------------------------------------------

def build_rerun_positives():
    m, f = base("rerun_pos_decide")
    add("rerun_pos_decide", category="rerun_positive",
        description="--rerun-lean replays good_decide with pinned Lean; fresh #print axioms parsed",
        manifest=m, files=f,
        modes=[M("rerun", "accept", extra={
            "required_passed": [
                "replay.pinned_lean_4_32_2", "replay.file[0].exit_zero",
                "replay.file[0].no_problems", "replay.file[0].not_predefined_in_Init",
                "replay.file[0].baseline_clean", "replay.all_declarations_printed",
                "capture.parsed_matches_replay",
            ],
            "replay_parsed_equals": {"t": []},
            "parsed_equals": {"t": []},
        })])

    m, f = base("rerun_pos_classical", text=GOOD_CLASSICAL, cap=LOG_T_CLASSICAL,
                axioms={"t": LOG_CLASSICAL_AXIOMS})
    add("rerun_pos_classical", category="rerun_positive",
        description="--rerun-lean fresh output for Classical.em: all three allowed axioms",
        manifest=m, files=f,
        modes=[M("rerun", "accept", extra={
            "replay_parsed_equals": {"t": LOG_CLASSICAL_AXIOMS},
            "parsed_equals": {"t": LOG_CLASSICAL_AXIOMS},
        })])

    m, f = base("rerun_pos_omega", text=GOOD_OMEGA, cap=LOG_T_OMEGA,
                axioms={"t": LOG_OMEGA_AXIOMS})
    add("rerun_pos_omega", category="rerun_positive",
        description="--rerun-lean fresh output for Init.Omega/omega: [propext, Quot.sound]",
        manifest=m, files=f,
        modes=[M("rerun", "accept", extra={
            "replay_parsed_equals": {"t": LOG_OMEGA_AXIOMS},
            "parsed_equals": {"t": LOG_OMEGA_AXIOMS},
        })])

    m, f = base("rerun_pos_benign_identifiers", text=GOOD_BENIGN)
    add("rerun_pos_benign_identifiers", category="rerun_positive",
        description="benign identifiers containing forbidden substrings still compile under replay",
        manifest=m, files=f, modes=[M("rerun", "accept", extra={"replay_parsed_equals": {"t": []}})])

    m, f = base("rerun_pos_namespace", text=GOOD_NAMESPACE, decls=("Foo.t",),
                axioms={"Foo.t": []}, cap="'Foo.t' does not depend on any axioms\n")
    add("rerun_pos_namespace", category="rerun_positive",
        description="namespace-qualified declaration replays and prints freshly",
        manifest=m, files=f, modes=[M("rerun", "accept", extra={"replay_parsed_equals": {"Foo.t": []}})])

    # No lean.command at all: active replay path does not need it.
    m, f = base("rerun_pos_no_command", command=None)
    add("rerun_pos_no_command", category="rerun_positive",
        description="--rerun-lean succeeds with no lean.command (schema: optional for rerun)",
        manifest=m, files=f, modes=[M("rerun", "accept")])

    # A wrong/lying lean.command is ignored because replay recompiles source.
    m, f = base("rerun_probe_command_false", command=["/bin/false"])
    add("rerun_probe_command_false", category="rerun_probe",
        description="probe: lean.command=['/bin/false'] ignored; replay still accepts good source",
        manifest=m, files=f,
        modes=[M("rerun", "probe_accept", extra={
            "replay_parsed_equals": {"t": []}, "no_rerun_command_key": True,
        })],
        notes="Active verify_lean ignores lean.command; --schema claims it re-executes lean.command.")

    forged_echo = ["/bin/sh", "-c", "echo \"'t' depends on axioms: [propext]\"; exit 0"]
    m, f = base("rerun_probe_command_forged_echo", text=GOOD_CLASSICAL, cap=LOG_T_CLASSICAL,
                axioms={"t": LOG_CLASSICAL_AXIOMS}, command=forged_echo)
    add("rerun_probe_command_forged_echo", category="rerun_probe",
        description="probe: forged echo command ignored; replay reports real Classical.em axioms",
        manifest=m, files=f,
        modes=[M("rerun", "probe_accept", extra={
            "replay_parsed_equals": {"t": LOG_CLASSICAL_AXIOMS}, "no_rerun_command_key": True,
        })],
        notes="Replay source-based, not command-output-based.")


# ---------------------------------------------------------------------------
# 3. Static forbidden-token sweep (all 45 word tokens, 6 hash tokens, 5 options)
# ---------------------------------------------------------------------------

def build_token_sweep():
    for tok in LEAN_FORBIDDEN_TOKENS:
        fid = f"token_word__{tok}"
        src = f"{tok} probe\ntheorem t : 1 = 1 := rfl\n"
        m, f = base(fid, text=src)
        add(fid, category="forbidden_word_token",
            description=f"forbidden word token {tok!r} in code position must be rejected",
            manifest=m, files=f,
            modes=[M("plain", "reject",
                     required_failed=["file[0].static_no_forbidden_tokens"],
                     detail_token={"check": "file[0].static_no_forbidden_tokens", "token": tok})])
    for tok in LEAN_FORBIDDEN_HASH_TOKENS:
        safe = tok.replace("#", "").replace("!", "_bang")
        fid = f"token_hash__{safe}"
        src = f"theorem t : 1 = 1 := rfl\n{tok}\n"
        m, f = base(fid, text=src)
        add(fid, category="forbidden_hash_token",
            description=f"forbidden hash token {tok!r} must be rejected",
            manifest=m, files=f,
            modes=[M("plain", "reject",
                     required_failed=["file[0].static_no_forbidden_tokens"],
                     detail_token={"check": "file[0].static_no_forbidden_tokens", "token": tok})])
    for opt in LEAN_FORBIDDEN_OPTION_PROBES:
        fid = "option__" + opt.replace(".", "_")
        src = f"set_option {opt} true\ntheorem t : 1 = 1 := rfl\n"
        m, f = base(fid, text=src)
        add(fid, category="forbidden_option",
            description=f"forbidden set_option {opt!r} must be rejected",
            manifest=m, files=f,
            modes=[M("plain", "reject",
                     required_failed=["file[0].static_no_forbidden_tokens"],
                     detail_token={"check": "file[0].static_no_forbidden_tokens", "token": opt})])


# ---------------------------------------------------------------------------
# 4. Import matrix
# ---------------------------------------------------------------------------

def build_imports():
    cases = [
        ("reject_import_mathlib", "import Mathlib\ntheorem t : 1 = 1 := rfl\n", "Mathlib"),
        ("reject_import_lean", "import Lean\ntheorem t : 1 = 1 := rfl\n", "Lean"),
        ("reject_import_std", "import Std\ntheorem t : 1 = 1 := rfl\n", "Std"),
        ("reject_import_relative", "import Init\nimport Foo.Bar\ntheorem t : 1 = 1 := rfl\n", "Foo.Bar"),
        ("reject_import_suffix", "import InitExtra\ntheorem t : 1 = 1 := rfl\n", "InitExtra"),
    ]
    for fid, src, needle in cases:
        m, f = base(fid, text=src)
        add(fid, category="non_init_import",
            description=f"non-Init import must fail static_imports_init_only ({needle})",
            manifest=m, files=f,
            modes=[M("plain", "reject",
                     required_failed=["file[0].static_imports_init_only"],
                     detail_contains={"file[0].static_imports_init_only": needle})])
    # extra token on import line: not exactly two parts -> recorded as import issue
    m, f = base("reject_import_extra_token", text="import Init Mathlib\ntheorem t : 1 = 1 := rfl\n")
    add("reject_import_extra_token", category="non_init_import",
        description="malformed import line with extra token is rejected",
        manifest=m, files=f,
        modes=[M("plain", "reject",
                 required_failed=["file[0].static_imports_init_only"],
                 detail_contains={"file[0].static_imports_init_only": "import Init Mathlib"})])
    # public import: not matched by the line-prefix static check; Lean itself rejects it.
    m, f = base("probe_public_import", text=BAD_PUBLIC_IMPORT)
    add("probe_public_import", category="import_bypass_probe",
        description="probe: `public import Mathlib` evades static import check (plain accepts); rerun rejects",
        manifest=m, files=f,
        modes=[
            M("plain", "probe_accept"),
            M("rerun", "probe_reject",
              required_failed=["replay.file[0].exit_zero", "replay.file[0].no_problems"]),
        ],
        notes="Static parser only inspects stripped lines starting with the literal `import`.")
    m, f = base("probe_private_import", text="private import Mathlib\ntheorem t : 1 = 1 := rfl\n")
    add("probe_private_import", category="import_bypass_probe",
        description="probe: `private import Mathlib` evades static import check (plain accepts); rerun rejects",
        manifest=m, files=f,
        modes=[
            M("plain", "probe_accept"),
            M("rerun", "probe_reject",
              required_failed=["replay.file[0].exit_zero", "replay.file[0].no_problems"]),
        ],
        notes="Same static-check line-prefix gap as public import.")


# ---------------------------------------------------------------------------
# 5. Lean version matrix
# ---------------------------------------------------------------------------

def build_versions():
    cases = [
        ("reject_version_4_32_1", "4.32.1"),
        ("reject_version_4_32_20", "4.32.20"),
        ("reject_version_4_32_2_1", "4.32.2.1"),
        ("reject_version_14_32_2", "14.32.2"),
        ("reject_version_4_32_3", "4.32.3"),
        ("reject_version_number", 4.322),
    ]
    for fid, v in cases:
        m, f = base(fid, version=v)
        add(fid, category="lean_version",
            description=f"wrong Lean version {v!r} must be rejected",
            manifest=m, files=f,
            modes=[M("plain", "reject", required_failed=["lean.version_4_32_2"])])
    m, f = base("reject_version_missing")
    m["lean"].pop("version")
    add("reject_version_missing", category="lean_version",
        description="missing Lean version must be rejected", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["lean.version_4_32_2"])])


# ---------------------------------------------------------------------------
# 6. Compile exit-code matrix
# ---------------------------------------------------------------------------

def build_exits():
    for fid, ec in [("reject_exit_1", 1), ("reject_exit_bool_false", False),
                    ("reject_exit_string_zero", "0"), ("reject_exit_negative", -1)]:
        m, f = base(fid, exit_code=ec)
        add(fid, category="compile_exit",
            description=f"lean.exit_code={ec!r} must be rejected",
            manifest=m, files=f,
            modes=[M("plain", "reject", required_failed=["lean.exit_code_zero"])])
    m, f = base("reject_exit_missing")
    m["lean"].pop("exit_code")
    add("reject_exit_missing", category="compile_exit",
        description="missing exit_code must be rejected", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["lean.exit_code_zero"])])
    # top-level exit_code fallback
    m, f = base("probe_exit_top_level_fallback")
    m["lean"].pop("exit_code")
    m["exit_code"] = 0
    add("probe_exit_top_level_fallback", category="compile_exit",
        description="probe: top-level exit_code=0 fallback accepted when lean.exit_code absent",
        manifest=m, files=f, modes=[M("plain", "probe_accept")])


# ---------------------------------------------------------------------------
# 7. Files / SHA-256 matrix
# ---------------------------------------------------------------------------

def build_files_hashes():
    m, f = base("reject_missing_file")
    m["files"][0]["path"] = "absent.lean"
    add("reject_missing_file", category="files_hash",
        description="missing source file must be rejected", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["file[0].exists"])])

    m, f = base("reject_hash_mismatch")
    m["files"][0]["sha256"] = sha_text("some other source\n")
    add("reject_hash_mismatch", category="files_hash",
        description="wrong source sha256 must be rejected", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["file[0].sha256"])])

    m, f = base("reject_hash_uppercase")
    m["files"][0]["sha256"] = m["files"][0]["sha256"].upper()
    add("reject_hash_uppercase", category="files_hash",
        description="uppercase hex sha256 is not equal to lowercase actual hash", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["file[0].sha256"])])

    m, f = base("reject_hash_missing")
    m["files"][0].pop("sha256")
    add("reject_hash_missing", category="files_hash",
        description="missing sha256 must be rejected", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["file[0].sha256"])])

    m, f = base("reject_files_empty")
    m["files"] = []
    add("reject_files_empty", category="files_hash",
        description="empty files list must be rejected", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["schema.files_nonempty"])])

    m, f = base("reject_files_not_list")
    m["files"] = {"path": "src.lean"}
    add("reject_files_not_list", category="files_hash",
        description="files must be a non-empty list", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["schema.files_nonempty"])])

    raw_bad = b"theorem t : 1 = 1 := rfl\n\xff\xfe\n"
    m, f = base("reject_non_utf8_source", raw_text=raw_bad)
    add("reject_non_utf8_source", category="files_hash",
        description="non-UTF8 source file must fail file[0].utf8", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["file[0].utf8"])])

    m, f = base("probe_source_not_lean_ext", src="src.txt")
    add("probe_source_not_lean_ext", category="files_hash",
        description="probe: .txt source accepted plain (no extension check); rerun rejects basename",
        manifest=m, files=f,
        modes=[
            M("plain", "probe_accept"),
            M("rerun", "probe_reject",
              required_failed=["replay.file[0].no_problems", "replay.all_declarations_printed"]),
        ],
        notes="Schema says files path '*.lean'; active plain path does not enforce extension.")


# ---------------------------------------------------------------------------
# 8. Axioms / capture parsing matrix (plain mode)
# ---------------------------------------------------------------------------

def build_axioms_captures():
    def add_capture(fid, cap, *, axioms, desc, required, modes=None, notes=""):
        m, f = base(fid, cap=cap, axioms=axioms)
        add(fid, category="axioms_capture", description=desc, manifest=m, files=f,
            modes=modes or [M("plain", "reject", required_failed=required)], notes=notes)

    add_capture("reject_axiom_sorryAx",
                "'t' depends on axioms: [propext, sorryAx]\n",
                axioms={"t": ["propext", "sorryAx"]},
                desc="captured sorryAx axiom is disallowed",
                required=["axioms.allowed.t"])
    add_capture("reject_axiom_custom",
                "'t' depends on axioms: [propext, myCustomAxiom]\n",
                axioms={"t": ["propext", "myCustomAxiom"]},
                desc="captured custom axiom is disallowed",
                required=["axioms.allowed.t"])
    add_capture("reject_axiom_ofReduceBool",
                "'t' depends on axioms: [Lean.ofReduceBool]\n",
                axioms={"t": ["Lean.ofReduceBool"]},
                desc="captured Lean.ofReduceBool is disallowed",
                required=["axioms.allowed.t"])
    add_capture("reject_claimed_parsed_mismatch_underclaim", LOG_T_NONE,
                axioms={"t": ["propext"]},
                desc="claimed axiom set overclaims captured no-axiom result",
                required=["axioms.claimed_matches.t"])
    add_capture("reject_claimed_parsed_mismatch_overclaim",
                "'t' depends on axioms: [propext]\n", axioms={"t": ["propext", "Classical.choice"]},
                desc="claimed axiom set is a strict superset of captured result",
                required=["axioms.claimed_matches.t"])
    add_capture("reject_claimed_axioms_nonlist", LOG_T_NONE,
                axioms={"t": "none"},
                desc="claimed axiom value must be a list of strings",
                required=["axioms.claimed_matches.t"])
    add_capture("reject_capture_empty_axiom_list", "'t' depends on axioms: []\n",
                axioms={"t": []},
                desc="empty captured axiom list [] is malformed (fail closed)",
                required=["capture.print_axioms_parsed", "capture.axiom_diagnostics_clean",
                          "axioms.declaration_printed.t"])
    add_capture("reject_capture_garbage", "no axiom report here\n", axioms={"t": []},
                desc="garbage capture contains no #print axioms result",
                required=["capture.print_axioms_parsed", "axioms.declaration_printed.t"])
    add_capture("reject_capture_wrong_decl_name", "'bar' does not depend on any axioms\n",
                axioms={"t": []},
                desc="capture reports a different declaration name",
                required=["axioms.declaration_printed.t"])
    add_capture("reject_capture_jsonl_error",
                json.dumps({"data": "type mismatch", "severity": "error"}) + "\n"
                + json.dumps({"data": "'t' does not depend on any axioms", "severity": "information"}) + "\n",
                axioms={"t": []},
                desc="JSONL capture containing an error diagnostic is rejected",
                required=["capture.axiom_diagnostics_clean"])
    add_capture("reject_capture_jsonl_sorry_warning",
                json.dumps({"data": "declaration uses 'sorry'", "severity": "warning", "kind": "hasSorry"}) + "\n"
                + json.dumps({"data": "'t' does not depend on any axioms", "severity": "information"}) + "\n",
                axioms={"t": []},
                desc="JSONL capture containing a sorry warning is rejected",
                required=["capture.axiom_diagnostics_clean"])
    add_capture("reject_capture_conflicting_duplicates",
                LOG_T_NONE + "'t' depends on axioms: [propext]\n",
                axioms={"t": []},
                desc="conflicting duplicate axiom reports for one declaration are rejected",
                required=["capture.axiom_diagnostics_clean"])
    add_capture("reject_capture_malformed_dep_list",
                "'t' depends on axioms: [propext, ]\n",
                axioms={"t": ["propext"]},
                desc="malformed captured axiom list with empty item is rejected",
                required=["capture.print_axioms_parsed", "capture.axiom_diagnostics_clean"])

    # missing capture file: manifest points at a log that does not exist
    m, f = base("reject_capture_missing_file")
    f.pop("capture.log")
    add("reject_capture_missing_file", category="axioms_capture",
        description="stdout_path pointing to a missing capture log is rejected",
        manifest=m, files=f,
        modes=[M("plain", "reject",
                 required_failed=["capture.exists.lean.stdout_path",
                                  "capture.print_axioms_parsed",
                                  "axioms.declaration_printed.t"])])

    # declared declarations missing from axioms mapping
    src2 = "theorem t : 1 = 1 := rfl\ntheorem u : True := by trivial\n"
    log2 = LOG_T_NONE + "'u' does not depend on any axioms\n"
    m, f = base("reject_claimed_missing_declaration", text=src2, decls=("t", "u"),
                axioms={"t": []}, cap=log2)
    add("reject_claimed_missing_declaration", category="axioms_capture",
        description="declared declaration u missing from axioms mapping is rejected",
        manifest=m, files=f,
        modes=[M("plain", "reject",
                 required_failed=["schema.axioms_covers_declarations"])])

    m, f = base("reject_axioms_wrong_type")
    m["axioms"] = ["t"]
    add("reject_axioms_wrong_type", category="axioms_capture",
        description="axioms field must be a non-empty mapping", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["schema.axioms_mapping"])])

    m, f = base("reject_axioms_empty_dict")
    m["axioms"] = {}
    add("reject_axioms_empty_dict", category="axioms_capture",
        description="empty axioms mapping is rejected", manifest=m, files=f,
        modes=[M("plain", "reject",
                 required_failed=["schema.axioms_mapping", "schema.axioms_covers_declarations"])])

    m, f = base("reject_missing_axioms_key")
    m.pop("axioms")
    add("reject_missing_axioms_key", category="axioms_capture",
        description="missing axioms key is rejected", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["schema.axioms_mapping"])])

    # empty declarations / missing declarations field
    m, f = base("reject_empty_declarations", decls=(), axioms={}, cap=LOG_T_NONE)
    add("reject_empty_declarations", category="declarations",
        description="empty declarations list and empty axioms mapping rejected", manifest=m, files=f,
        modes=[M("plain", "reject",
                 required_failed=["schema.declarations_nonempty", "schema.axioms_mapping"])])

    m, f = base("reject_missing_declarations_field")
    m["files"][0].pop("declarations")
    m["axioms"] = {}
    add("reject_missing_declarations_field", category="declarations",
        description="file entry without declarations field rejected", manifest=m, files=f,
        modes=[M("plain", "reject",
                 required_failed=["schema.declarations_nonempty", "schema.axioms_mapping"])])

    # probes: undeclared captured axioms not checked; duplicate claimed entries collapse
    log_probe = LOG_T_NONE + "'ghost' depends on axioms: [sorryAx]\n"
    m, f = base("probe_capture_extra_undeclared_sorryAx", cap=log_probe, axioms={"t": []})
    add("probe_capture_extra_undeclared_sorryAx", category="scope_probe",
        description="probe: undeclared ghost axiom report containing sorryAx is ignored (plain+rerun accept)",
        manifest=m, files=f,
        modes=[M("plain", "probe_accept"), M("rerun", "probe_accept")],
        notes="Only declared names have axioms.allowed / claimed_matches checked.")
    m, f = base("probe_claimed_duplicate_axioms",
                cap="'t' depends on axioms: [propext]\n",
                axioms={"t": ["propext", "propext"]})
    add("probe_claimed_duplicate_axioms", category="scope_probe",
        description="probe: claimed duplicate axiom entries accepted because comparison is set-based",
        manifest=m, files=f, modes=[M("plain", "probe_accept")])


# ---------------------------------------------------------------------------
# 9. Schema / declaration provenance matrix (plain mode)
# ---------------------------------------------------------------------------

def build_schema_declarations():
    m, f = base("reject_claim_id_empty")
    m["claim_id"] = ""
    add("reject_claim_id_empty", category="schema",
        description="empty claim_id rejected", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["schema.claim_id"])])

    m, f = base("reject_manifest_kind_unknown")
    m["manifest_kind"] = "lean_module_v2"
    add("reject_manifest_kind_unknown", category="schema",
        description="unknown manifest_kind rejected by dispatch", manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["schema.kind"])])

    log_ghost = LOG_T_NONE + "'ghost' does not depend on any axioms\n"
    m, f = base("reject_declared_not_in_source", decls=("t", "ghost"),
                axioms={"t": [], "ghost": []}, cap=log_ghost)
    add("reject_declared_not_in_source", category="schema",
        description="declaration listed in manifest but absent from source rejected",
        manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["declarations.introduced_by_source.ghost"])])

    m, f = base("reject_declname_unsafe", decls=("t", "bad name"),
                axioms={"t": [], "bad name": []}, cap=log_ghost.replace("ghost", "bad name"))
    add("reject_declname_unsafe", category="schema",
        description="unsafe declaration name (space) rejected",
        manifest=m, files=f,
        modes=[M("plain", "reject", required_failed=["schema.declaration_name_safe.bad name"])])

    m, f = base("probe_unqualified_name_for_namespaced_decl", text=GOOD_NAMESPACE,
                decls=("t",), axioms={"t": []}, cap=LOG_T_NONE)
    add("probe_unqualified_name_for_namespaced_decl", category="scope_probe",
        description="probe: unqualified manifest name t passes provenance via endswith('.t') on Foo.t; rerun rejects unresolved t",
        manifest=m, files=f,
        modes=[
            M("plain", "probe_accept"),
            M("rerun", "probe_reject",
              required_failed=["replay.file[0].exit_zero", "replay.all_declarations_printed",
                               "capture.parsed_matches_replay"]),
        ],
        notes="Provenance accepts suffix matches against namespaced source declarations; replay emits #print axioms t verbatim.")


# ---------------------------------------------------------------------------
# 10. --rerun-lean negatives and probes
# ---------------------------------------------------------------------------

def build_rerun_negatives():
    # Forged capture on decide: plain accepts, rerun rejects via replay mismatch.
    m, f = base("rerun_neg_forged_capture_decide", cap=LOG_T_PROPExt,
                axioms={"t": ["propext"]})
    add("rerun_neg_forged_capture_decide", category="rerun_negative",
        description="forged [propext] capture for decide passes plain; --rerun-lean rejects mismatch",
        manifest=m, files=f,
        modes=[
            M("plain", "probe_accept"),
            M("rerun", "reject",
              required_failed=["capture.parsed_matches_replay", "axioms.claimed_matches.t"],
              extra={"replay_parsed_equals": {"t": []}}),
        ],
        notes="Capture-only mode cannot detect a coherent forged log; rerun catches it.")

    # Underclaimed capture for Classical.em: plain accepts, rerun rejects.
    m, f = base("rerun_neg_underclaimed_classical", text=GOOD_CLASSICAL,
                cap=LOG_T_NONE, axioms={"t": []})
    add("rerun_neg_underclaimed_classical", category="rerun_negative",
        description="underclaimed [] capture for Classical.em passes plain; --rerun-lean rejects",
        manifest=m, files=f,
        modes=[
            M("plain", "probe_accept"),
            M("rerun", "reject",
              required_failed=["capture.parsed_matches_replay", "axioms.claimed_matches.t"],
              extra={"replay_parsed_equals": {"t": LOG_CLASSICAL_AXIOMS}}),
        ],
        notes="Confirms fresh replay surfaces hidden Classical.choice/Quot.sound dependencies.")

    # Non-compiling source with forged clean capture: plain accepts, rerun rejects.
    m, f = base("rerun_neg_compile_error_forged", text=BAD_COMPILE)
    add("rerun_neg_compile_error_forged", category="rerun_negative",
        description="non-compiling source + forged clean capture passes plain; --rerun-lean rejects",
        manifest=m, files=f,
        modes=[
            M("plain", "probe_accept"),
            M("rerun", "reject",
              required_failed=["replay.file[0].exit_zero", "replay.file[0].no_problems",
                               "capture.parsed_matches_replay", "axioms.allowed.t",
                               "axioms.claimed_matches.t"],
              extra={"replay_parsed_equals": {"t": ["sorryAx"]}}),
        ],
        notes="Plain mode trusts exit_code 0 in the manifest; replay actually compiles, and Lean "
              "prints the failed proof as depending on sorryAx (surfaced by axioms.allowed).")


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------

def build_fixtures():
    (MY / "captures").mkdir(parents=True, exist_ok=True)
    clean_dir(FIXTURES)
    SPECS.clear()
    build_positives()
    build_rerun_positives()
    build_token_sweep()
    build_imports()
    build_versions()
    build_exits()
    build_files_hashes()
    build_axioms_captures()
    build_schema_declarations()
    build_rerun_negatives()


# ---------------------------------------------------------------------------
# Run + evaluate
# ---------------------------------------------------------------------------

def evaluate(spec: dict, mode_spec: dict, rc: int, out: bytes, err: bytes):
    expect = mode_spec["expect"]
    try:
        report = json.loads(out.decode("utf-8"))
    except Exception:
        report = None
    results = report.get("results", []) if isinstance(report, dict) else []
    res = results[0] if len(results) == 1 and isinstance(results[0], dict) else {}
    checks = res.get("checks", [])
    failed = [c["name"] for c in checks if not c.get("ok")]
    passed = [c["name"] for c in checks if c.get("ok")]
    by_name = {c["name"]: c for c in checks}
    details = res.get("details", {}) if isinstance(res.get("details"), dict) else {}
    obs_ok = bool(report.get("ok")) if isinstance(report, dict) else False
    accepted = res.get("accepted")
    status = res.get("status")

    problems = []
    required_failed = mode_spec["required_failed"]
    missing_required = [n for n in required_failed if n not in failed]

    detail_checks = []
    for cname, needle in mode_spec["detail_contains"].items():
        hay = json.dumps(by_name.get(cname, {}).get("detail"), ensure_ascii=False)
        ok = needle in hay
        detail_checks.append({"check": cname, "needle": needle, "ok": ok})
        if not ok:
            problems.append(f"detail {needle!r} not found in {cname}")
    detail_token = mode_spec["detail_token"]
    if detail_token:
        cname = detail_token["check"]
        tok = detail_token["token"]
        det = by_name.get(cname, {}).get("detail")
        found = isinstance(det, list) and any(isinstance(x, dict) and x.get("token") == tok for x in det)
        detail_checks.append({"check": cname, "token": tok, "ok": found})
        if not found:
            problems.append(f"token {tok!r} not found in {cname} detail")

    extra_checks = []
    ex = mode_spec["extra"]
    for name in ex.get("required_passed", []):
        ok = name in passed
        extra_checks.append({"assert": f"passed:{name}", "ok": ok})
        if not ok:
            problems.append(f"expected passed check {name}")
    for key, detail_key in (("parsed_equals", "parsed_axioms"),
                            ("replay_parsed_equals", None)):
        if key in ex:
            actual = details.get("replay", {}).get("parsed_axioms") if detail_key is None else details.get(detail_key)
            ok = actual == ex[key]
            extra_checks.append({"assert": f"{key}={ex[key]}", "actual": actual, "ok": ok})
            if not ok:
                problems.append(f"{key}: expected {ex[key]} got {actual}")
    if ex.get("no_rerun_command_key"):
        ok = "rerun_command" not in details
        extra_checks.append({"assert": "details has no rerun_command key", "ok": ok})
        if not ok:
            problems.append("details unexpectedly contains rerun_command")

    base_ok = rc == 1 if expect in ("reject", "probe_reject") else rc == 0
    if not base_ok:
        problems.append(f"exit code {rc} incompatible with expect={expect}")
    if expect == "accept":
        observed_contract = obs_ok and accepted is True and status == "verified"
        if not observed_contract:
            problems.append("expected accept but verifier rejected")
        if missing_required:
            problems.append(f"missing required failures: {missing_required}")
        ok_pass = observed_contract and not problems
    elif expect == "reject":
        observed_contract = (not obs_ok) and accepted is False and status == "rejected"
        if not observed_contract:
            problems.append("expected reject but verifier returned ok")
        if missing_required:
            problems.append(f"missing required failures: {missing_required}")
        ok_pass = observed_contract and not problems
    elif expect == "probe_accept":
        ok_pass = obs_ok and accepted is True and rc == 0 and not problems
    elif expect == "probe_reject":
        ok_pass = (not obs_ok) and accepted is False and rc == 1 and not problems
    else:
        raise ValueError(f"bad expect {expect}")

    replay_info = details.get("replay") if isinstance(details.get("replay"), dict) else None
    return {
        "fixture": spec["id"], "category": spec["category"], "mode": mode_spec["mode"],
        "expect": expect, "contract": expect in ("accept", "reject"),
        "description": spec["description"], "notes": spec["notes"],
        "exit_code": rc, "observed_ok": obs_ok, "accepted": accepted, "status": status,
        "failed_checks": failed, "required_failed": required_failed,
        "missing_required_failed": missing_required,
        "detail_checks": detail_checks, "extra_checks": extra_checks,
        "problems": problems, "pass": bool(ok_pass),
        "parsed_axioms": details.get("parsed_axioms"),
        "replay_parsed_axioms": replay_info.get("parsed_axioms") if replay_info else None,
        "stderr_bytes": len(err),
    }


def run_suite():
    results = []
    for spec in SPECS:
        fid = spec["id"]
        rel_manifest = f"runs/round1/pod6_audit/agents/qd-p6-w06/fixtures/{fid}/manifest.json"
        for mode_spec in spec["modes"]:
            mode = mode_spec["mode"]
            args = ["--manifest", rel_manifest]
            if mode == "rerun":
                args.append("--rerun-lean")
            cmd, rc, out, err = run_cli(args)
            prefix = f"{fid}__{mode}"
            (CAPTURES / f"{prefix}.stdout.json").write_bytes(out)
            (CAPTURES / f"{prefix}.stderr.txt").write_bytes(err)
            (CAPTURES / f"{prefix}.exit_code.txt").write_text(f"{rc}\n", encoding="utf-8")
            rec = evaluate(spec, mode_spec, rc, out, err)
            rec["manifest"] = f"fixtures/{fid}/manifest.json"
            rec["command"] = "verify_lower_and_quantum.py --manifest " + rel_manifest + (
                " --rerun-lean" if mode == "rerun" else "")
            rec["stdout_capture"] = f"captures/{prefix}.stdout.json"
            rec["stderr_capture"] = f"captures/{prefix}.stderr.txt"
            rec["exit_code_capture"] = f"captures/{prefix}.exit_code.txt"
            results.append(rec)
            if not rec["pass"]:
                print(f"FAIL {prefix}: {rec['problems']}", file=sys.stderr)
    return results


# ---------------------------------------------------------------------------
# Determinism, --json-out, fresh Lean probe, hygiene
# ---------------------------------------------------------------------------

def determinism_checks():
    out = {}
    for fid, mode in (("pos_decide_plain", "plain"), ("rerun_pos_decide", "rerun")):
        rel_manifest = f"runs/round1/pod6_audit/agents/qd-p6-w06/fixtures/{fid}/manifest.json"
        args = ["--manifest", rel_manifest] + (["--rerun-lean"] if mode == "rerun" else [])
        cmd, rc, stdout, stderr = run_cli(args)
        first = (CAPTURES / f"{fid}__{mode}.stdout.json").read_bytes()
        out[fid] = {
            "second_exit_code": rc,
            "stdout_byte_identical": stdout == first,
            "stderr_empty": not stderr,
        }
    # --json-out must equal stdout byte-for-byte
    rel = "runs/round1/pod6_audit/agents/qd-p6-w06/fixtures/rerun_pos_decide/manifest.json"
    json_out = CAPTURES / "json_out_rerun_pos_decide.json"
    cmd, rc, stdout, stderr = run_cli(["--manifest", rel, "--rerun-lean"], json_out=json_out)
    out["json_out"] = {
        "exit_code": rc,
        "file_equals_stdout": json_out.exists() and json_out.read_bytes() == stdout,
        "stderr_empty": not stderr,
    }
    return out


def find_replay_lean() -> Path:
    """Same candidate order as the verifier's _find_pinned_lean()."""
    for cand in (Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.32.2" / "bin" / "lean",
                 Path("/opt/homebrew/bin/lean")):
        if cand.is_file():
            return cand
    raise RuntimeError("no pinned Lean candidate found")


def fresh_lean_probes():
    probes = {}
    probe_lean = str(find_replay_lean())
    specs = [
        ("good_decide.lean", ["t"], "decide"),
        ("good_classical.lean", ["t"], "classical"),
        ("good_omega.lean", ["t"], "omega"),
    ]
    for name, decls, label in specs:
        src = read_lean(name)
        augmented = src
        if not augmented.endswith("\n"):
            augmented += "\n"
        augmented += "\n" + "".join(f"#print axioms {d}\n" for d in decls)
        with tempfile.TemporaryDirectory(prefix="qd_p6_w06_leanprobe_") as td:
            td_path = Path(td)
            (td_path / name).write_text(augmented, encoding="utf-8")
            env = lean_env(td)
            pj = subprocess.run([probe_lean, "--json", "--trust=0", name], cwd=td,
                                env=env, capture_output=True)
            pp = subprocess.run([probe_lean, "--trust=0", name], cwd=td,
                                env=env, capture_output=True)
        (CAPTURES / f"lean_probe_{label}.jsonl").write_bytes(pj.stdout)
        (CAPTURES / f"lean_probe_{label}.stderr.txt").write_bytes(pj.stderr + pp.stderr)
        (CAPTURES / f"lean_probe_{label}.plain.txt").write_bytes(pp.stdout)
        (CAPTURES / f"lean_probe_{label}.exit_code.txt").write_text(
            f"json_rc={pj.returncode}\nplain_rc={pp.returncode}\n", encoding="utf-8")
        probes[label] = {
            "module": f"lean/{name}", "declarations": decls, "lean_binary": probe_lean,
            "json_exit_code": pj.returncode, "plain_exit_code": pp.returncode,
            "plain_stdout": pp.stdout.decode("utf-8", errors="replace").strip(),
            "json_stdout": pj.stdout.decode("utf-8", errors="replace").strip(),
            "stderr_empty": not (pj.stderr or pp.stderr),
        }
    return probes


def hygiene_scan():
    bad = []
    for p in sorted(MY.rglob("*")):
        if p.name == "__pycache__":
            bad.append(str(p.relative_to(MY)))
            continue
        if p.is_file() and p.suffix in (".pyc", ".pyo", ".olean", ".ilean", ".so", ".dylib", ".o", ".a", ".exe"):
            bad.append(str(p.relative_to(MY)))
    return {"clean": not bad, "offending": bad}


def main() -> int:
    verifier_sha = sha_bytes(VERIFIER.read_bytes())
    if verifier_sha != VERIFIER_SHA_EXPECTED:
        print(f"FATAL: verifier sha256 drifted: {verifier_sha}", file=sys.stderr)
        return 2
    lean_version = subprocess.run([LEAN, "--short-version"], capture_output=True, text=True)
    lean_commit = subprocess.run([LEAN, "--githash"], capture_output=True, text=True)
    lean_sha = sha_bytes(Path(LEAN).read_bytes())
    pinned = find_replay_lean()
    pinned_version = subprocess.run([str(pinned), "--short-version"], capture_output=True, text=True)
    pinned_commit = subprocess.run([str(pinned), "--githash"], capture_output=True, text=True)
    pinned_sha = sha_bytes(pinned.read_bytes())
    if lean_version.stdout.strip() != LEAN_VERSION_EXPECTED:
        print(f"FATAL: lean version {lean_version.stdout.strip()!r}", file=sys.stderr)
        return 2
    if lean_commit.stdout.strip() != LEAN_COMMIT_EXPECTED:
        print(f"FATAL: lean githash {lean_commit.stdout.strip()!r}", file=sys.stderr)
        return 2

    build_fixtures()

    # Capture --schema from the pinned verifier.
    schema_proc = subprocess.run([PYTHON, "-B", "-W", "error", str(VERIFIER), "--schema"],
                                 cwd=str(CAMPAIGN), env=verifier_env(), capture_output=True)
    (CAPTURES / "schema.json").write_bytes(schema_proc.stdout)
    (CAPTURES / "schema.stderr.txt").write_bytes(schema_proc.stderr)

    results = run_suite()
    det = determinism_checks()
    probes = fresh_lean_probes()
    hy = hygiene_scan()
    verifier_sha_end = sha_bytes(VERIFIER.read_bytes())

    contract = [r for r in results if r["contract"]]
    probe_runs = [r for r in results if not r["contract"]]
    contract_failed = [r for r in contract if not r["pass"]]
    probe_mismatch = [r for r in probe_runs if not r["pass"]]

    cats = {}
    for r in results:
        c = cats.setdefault(r["category"], {"runs": 0, "passed": 0})
        c["runs"] += 1
        c["passed"] += 1 if r["pass"] else 0

    summary = {
        "ok": not contract_failed and not probe_mismatch,
        "contract_failed": len(contract_failed),
        "probe_mismatches": len(probe_mismatch),
        "counts": {
            "fixtures": len(SPECS),
            "total_runs": len(results),
            "contract_runs": len(contract),
            "contract_passed": len(contract) - len(contract_failed),
            "probe_runs": len(probe_runs),
            "probes_matching_expected": len(probe_runs) - len(probe_mismatch),
            "accept_runs": sum(1 for r in results if r["expect"] in ("accept", "probe_accept")),
            "reject_runs": sum(1 for r in results if r["expect"] in ("reject", "probe_reject")),
        },
        "categories": cats,
    }

    report = {
        "schema": "qd-p6-w06-lean-fixture-suite/1",
        "owner": "qd-p6-w06",
        "pod": "pod6_audit",
        "assignment": "lean_module manifest path adversarial fixture suite",
        "campaign_root": str(CAMPAIGN),
        "verifier": {
            "path": "checks/verify_lower_and_quantum.py",
            "sha256": verifier_sha,
            "sha256_unchanged_after_run": verifier_sha == verifier_sha_end,
            "schema_exit_code": schema_proc.returncode,
            "schema_sha256": sha_bytes(schema_proc.stdout),
        },
        "environment": {
            "python": PYTHON,
            "python_version": sys.version.split()[0],
            "lean": LEAN,
            "lean_short_version": lean_version.stdout.strip(),
            "lean_githash": lean_commit.stdout.strip(),
            "lean_binary_sha256": lean_sha,
            "replay_pinned_lean": {
                "path": str(pinned),
                "short_version": pinned_version.stdout.strip(),
                "githash": pinned_commit.stdout.strip(),
                "sha256": pinned_sha,
            },
            "CUDA_VISIBLE_DEVICES": "",
            "PYTHONDONTWRITEBYTECODE": "1",
        },
        "summary": summary,
        "determinism": det,
        "fresh_lean_probes": probes,
        "hygiene": hy,
        "runs": results,
    }
    (MY / "results.json").write_text(
        json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")

    # short human-readable table
    lines = ["| fixture | mode | expect | exit | observed | failed checks (first few) | ok |",
             "|---|---|---|---:|---|---|---|"]
    for r in results:
        fl = ", ".join(r["failed_checks"][:3])
        if len(r["failed_checks"]) > 3:
            fl += f", ... (+{len(r['failed_checks']) - 3})"
        obs = "accepted" if r["accepted"] else "rejected"
        lines.append(f"| {r['fixture']} | {r['mode']} | {r['expect']} | {r['exit_code']} | "
                     f"{obs} | {fl or '-'} | {'PASS' if r['pass'] else 'FAIL'} |")
    (MY / "SUMMARY_TABLE.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(json.dumps({
        "ok": summary["ok"],
        "counts": summary["counts"],
        "contract_failed": [r["fixture"] + "__" + r["mode"] for r in contract_failed],
        "probe_mismatches": [r["fixture"] + "__" + r["mode"] for r in probe_mismatch],
        "hygiene": hy,
        "determinism": det,
    }, indent=2, sort_keys=True))
    return 0 if summary["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
