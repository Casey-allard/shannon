#!/usr/bin/env python3
"""Deterministic self-tests for lean_replay_harness.py and the shared
verifier's active `--rerun-lean` path (qd-pod6/qd-p6-w16).

All fixtures are generated under THIS directory's `tmp/selftest_work/` (a
fixed path so captured reports are byte-deterministic), then removed.  No
files outside this worker directory are written.

Run from the campaign root:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    runs/round1/pod6_audit/agents/qd-p6-w16/selftest_harness.py
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
VERIFIER = CAMP / "checks" / "verify_lower_and_quantum.py"
HARNESS = HERE / "lean_replay_harness.py"
TINY_SRC = HERE / "fixtures" / "tiny" / "TinyReplay.lean"
TINY_CAPTURE = HERE / "fixtures" / "tiny" / "captured_stdout.jsonl"
TINY_MANIFEST = HERE / "fixtures" / "tiny" / "manifest.json"
WORK = HERE / "tmp" / "selftest_work"
OUT = HERE / "outputs" / "selftest"
REPORT_OUT = HERE / "outputs" / "selftest_report.json"

EXPECTED_AXIOMS = {
    "QdP6W16.decide_demo": [],
    "QdP6W16.em_demo": ["Classical.choice", "Quot.sound", "propext"],
    "QdP6W16.one_eq_one": [],
    "QdP6W16.propext_demo": ["propext"],
    "QdP6W16.true_intro": [],
}
EXPECTED_VERIFIER_BINARY_SHA256 = "1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def write_text(path: Path, text: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_bytes(path: Path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def sub_env():
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["TMPDIR"] = str(HERE / "tmp")
    return env


def run(cmd, timeout=600):
    proc = subprocess.run(
        [str(x) for x in cmd], cwd=str(CAMP), env=sub_env(),
        capture_output=True, timeout=timeout,
    )
    return {
        "exit_code": proc.returncode,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
    }


def py_prefix():
    return [sys.executable, "-B", "-W", "error"]


def run_harness(extra_args):
    """Run harness with pinned python; return result incl. parsed JSON."""
    cmd = py_prefix() + [HARNESS] + list(extra_args)
    res = run(cmd)
    parsed = None
    parse_error = None
    try:
        parsed = json.loads(res["stdout"].decode("utf-8"))
    except Exception as exc:
        parse_error = f"{type(exc).__name__}: {exc}"
    return {"result": res, "report": parsed, "parse_error": parse_error}


def run_verifier(extra_args):
    cmd = py_prefix() + [VERIFIER] + list(extra_args)
    res = run(cmd)
    parsed = None
    parse_error = None
    try:
        parsed = json.loads(res["stdout"].decode("utf-8"))
    except Exception as exc:
        parse_error = f"{type(exc).__name__}: {exc}"
    return {"result": res, "report": parsed, "parse_error": parse_error}


def save_raw(test_name: str, label: str, run_result):
    """Save stdout/stderr of a run deterministically under outputs/selftest."""
    res = run_result["result"]
    d = OUT / test_name
    write_bytes(d / f"{label}.stdout.json", res["stdout"])
    if res["stderr"]:
        write_bytes(d / f"{label}.stderr.txt", res["stderr"])


def base_manifest():
    return json.loads(TINY_MANIFEST.read_text(encoding="utf-8"))


def make_positive(d: Path, src: bytes | None = None, manifest_mutator=None,
                  capture: bytes | None = None, capture_name="captured_stdout.jsonl"):
    d.mkdir(parents=True, exist_ok=True)
    src = TINY_SRC.read_bytes() if src is None else src
    cap = TINY_CAPTURE.read_bytes() if capture is None else capture
    write_bytes(d / "TinyReplay.lean", src)
    write_bytes(d / capture_name, cap)
    write_bytes(d / "captured_stderr.txt", b"")
    man = base_manifest()
    man["files"][0]["sha256"] = sha256_bytes(src)
    if capture_name != "captured_stdout.jsonl":
        man["lean"]["stdout_path"] = capture_name
    if manifest_mutator is not None:
        manifest_mutator(man)
    write_text(d / "manifest.json", json.dumps(man, sort_keys=True, indent=2) + "\n")
    return d / "manifest.json"


def main() -> int:
    if WORK.exists():
        shutil.rmtree(WORK)
    if OUT.exists():
        shutil.rmtree(OUT)
    (HERE / "tmp").mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)

    tests = []

    def record(name, assertions, extra=None):
        ok = all(a["ok"] for a in assertions)
        entry = {"name": name, "ok": bool(ok), "assertions": assertions}
        if extra is not None:
            entry.update(extra)
        tests.append(entry)
        return ok

    def ass(name, cond, detail=None):
        return {"name": name, "ok": bool(cond), "detail": detail}

    # ------------------------------------------------------------------
    # 1. Positive canonical manifest: harness + verifier (static/rerun).
    # ------------------------------------------------------------------
    pos_dir = WORK / "positive"
    pos_manifest = make_positive(pos_dir)
    h_pos = run_harness(["--manifest", pos_manifest,
                         "--json-out", WORK / "reports" / "positive_harness.json",
                         "--log-dir", WORK / "logs" / "positive"])
    save_raw("positive", "harness", h_pos)
    v_pos_rerun = run_verifier(["--manifest", pos_manifest, "--rerun-lean",
                                "--json-out", WORK / "reports" / "positive_verifier_rerun.json"])
    save_raw("positive", "verifier_rerun", v_pos_rerun)
    v_pos_static = run_verifier(["--manifest", pos_manifest])
    save_raw("positive", "verifier_static", v_pos_static)
    h_pos_nover = run_harness(["--manifest", pos_manifest, "--no-verifier"])
    save_raw("positive", "harness_no_verifier", h_pos_nover)
    # Determinism: a second identical harness run must give identical stdout.
    h_pos_repeat = run_harness(["--manifest", pos_manifest,
                                "--json-out", WORK / "reports" / "positive_harness.json",
                                "--log-dir", WORK / "logs" / "positive"])
    det_match = h_pos["result"]["stdout"] == h_pos_repeat["result"]["stdout"]
    v_repeat = run_verifier(["--manifest", pos_manifest, "--rerun-lean"])
    ver_det_match = v_pos_rerun["result"]["stdout"] == v_repeat["result"]["stdout"]

    hp = h_pos["report"]
    vp = v_pos_rerun["report"]
    vr = vp["results"][0] if vp and vp.get("results") else {}
    vd = vr.get("details", {})
    decl_map_h = {k: v["axioms"] for k, v in hp["manifests"][0]["declarations"].items()} if hp else None
    file0_h = hp["manifests"][0]["files"][0] if hp else {}
    record("positive_canonical_manifest", [
        ass("harness_exit_0", h_pos["result"]["exit_code"] == 0, h_pos["result"]["exit_code"]),
        ass("harness_report_ok", bool(hp and hp["ok"])),
        ass("harness_exit_1_stderr_empty", hp and len(h_pos["result"]["stderr"]) == 0),
        ass("harness_declarations_match_expected", decl_map_h == EXPECTED_AXIOMS, decl_map_h),
        ass("harness_replay_exit_zero", bool(file0_h.get("replay") and file0_h["replay"]["exit_code"] == 0)),
        ass("harness_baseline_init_all_unknown", bool(file0_h.get("baseline") and
            len(file0_h["baseline"]["unknown"]) == 5 and not file0_h["baseline"]["existing_in_init"])),
        ass("harness_pinned_binary_sha256", bool(hp and hp["pinned_lean"]["resolved"] and
            hp["pinned_lean"]["resolved"]["sha256"] == EXPECTED_VERIFIER_BINARY_SHA256)),
        ass("harness_no_verifier_also_ok", bool(h_pos_nover["report"] and h_pos_nover["report"]["ok"] and
            h_pos_nover["result"]["exit_code"] == 0)),
        ass("verifier_static_exit_0", v_pos_static["result"]["exit_code"] == 0 and
            bool(v_pos_static["report"] and v_pos_static["report"]["ok"])),
        ass("verifier_rerun_exit_0", v_pos_rerun["result"]["exit_code"] == 0),
        ass("verifier_rerun_report_ok", bool(vp and vp["ok"])),
        ass("verifier_status_verified", vr.get("status") == "verified", vr.get("status")),
        ass("verifier_parsed_axioms_match_expected", vd.get("parsed_axioms") == EXPECTED_AXIOMS,
            vd.get("parsed_axioms")),
        ass("verifier_replay_used_pinned_direct_binary",
            bool(vd.get("replay") and vd["replay"].get("identity", {}).get("sha256") == EXPECTED_VERIFIER_BINARY_SHA256),
            vd.get("replay", {}).get("lean_binary") if isinstance(vd.get("replay"), dict) else None),
        ass("verifier_cross_check_parsed_match", bool(hp and hp["manifests"][0]["verifier"] and
            hp["manifests"][0]["verifier"]["parsed_axioms"] == EXPECTED_AXIOMS)),
        ass("harness_positive_deterministic", det_match),
        ass("verifier_positive_deterministic", ver_det_match),
        ass("harness_default_timeout_zero", bool(hp and hp["config"]["timeout_seconds"] == 0)),
    ], extra={
        "harness_exit": h_pos["result"]["exit_code"],
        "verifier_static_exit": v_pos_static["result"]["exit_code"],
        "verifier_rerun_exit": v_pos_rerun["result"]["exit_code"],
        "determinism": {
            "harness_positive_stdout_sha256": sha256_bytes(h_pos["result"]["stdout"]),
            "harness_repeat_matched": det_match,
            "verifier_positive_stdout_sha256": sha256_bytes(v_pos_rerun["result"]["stdout"]),
            "verifier_repeat_matched": ver_det_match,
        },
    })

    # ------------------------------------------------------------------
    # 2. Stale capture: static-only accepts, fresh replay rejects.
    # ------------------------------------------------------------------
    stale_dir = WORK / "stale_capture"
    stale_cap_lines = []
    for line in TINY_CAPTURE.read_text(encoding="utf-8").splitlines():
        obj = json.loads(line)
        if obj.get("data", "").startswith("'QdP6W16.em_demo'"):
            obj["data"] = "'QdP6W16.em_demo' depends on axioms: [propext]"
        stale_cap_lines.append(json.dumps(obj, sort_keys=True, separators=(",", ":")))
    stale_capture = ("\n".join(stale_cap_lines) + "\n").encode("utf-8")

    def stale_mut(man):
        man["axioms"]["QdP6W16.em_demo"] = ["propext"]

    stale_manifest = make_positive(stale_dir, capture=stale_capture, manifest_mutator=stale_mut)
    v_stale_static = run_verifier(["--manifest", stale_manifest])
    save_raw("stale_capture", "verifier_static", v_stale_static)
    v_stale_rerun = run_verifier(["--manifest", stale_manifest, "--rerun-lean"])
    save_raw("stale_capture", "verifier_rerun", v_stale_rerun)
    h_stale = run_harness(["--manifest", stale_manifest])
    save_raw("stale_capture", "harness", h_stale)
    hsr = h_stale["report"]
    vsr = v_stale_rerun["report"]["results"][0] if v_stale_rerun["report"] else {}
    h_decl = hsr["manifests"][0]["declarations"] if hsr else {}
    record("stale_capture_detected_only_by_fresh_replay", [
        ass("verifier_static_only_accepts_stale", v_stale_static["result"]["exit_code"] == 0 and
            bool(v_stale_static["report"] and v_stale_static["report"]["ok"])),
        ass("verifier_rerun_rejects_stale", v_stale_rerun["result"]["exit_code"] == 1 and
            bool(v_stale_rerun["report"]) and not v_stale_rerun["report"]["ok"]),
        ass("verifier_failed_capture_matches_replay",
            "capture.parsed_matches_replay" in [c["name"] for c in vsr.get("checks", []) if not c["ok"]]),
        ass("verifier_failed_claimed_matches_em_demo",
            "axioms.claimed_matches.QdP6W16.em_demo" in [c["name"] for c in vsr.get("checks", []) if not c["ok"]]),
        ass("harness_own_claim_mismatch_detected",
            bool(h_decl) and h_decl["QdP6W16.em_demo"]["axioms"] == EXPECTED_AXIOMS["QdP6W16.em_demo"]
            and h_decl["QdP6W16.em_demo"]["claimed_matches"] is False),
        ass("harness_exit_1", h_stale["result"]["exit_code"] == 1 and bool(hsr and not hsr["ok"])),
    ], extra={"harness_exit": h_stale["result"]["exit_code"],
              "verifier_static_exit": v_stale_static["result"]["exit_code"],
              "verifier_rerun_exit": v_stale_rerun["result"]["exit_code"]})

    # ------------------------------------------------------------------
    # 3. Missing capture is still rejected even when fresh replay succeeds.
    # ------------------------------------------------------------------
    nocap_dir = WORK / "missing_capture"
    nocap_manifest = make_positive(nocap_dir)
    (nocap_dir / "captured_stdout.jsonl").unlink()
    (nocap_dir / "captured_stderr.txt").unlink()
    nm = json.loads(nocap_manifest.read_text(encoding="utf-8"))
    nm["lean"].pop("stdout_path", None)
    nm["lean"].pop("stderr_path", None)
    write_text(nocap_manifest, json.dumps(nm, sort_keys=True, indent=2) + "\n")
    v_nocap = run_verifier(["--manifest", nocap_manifest, "--rerun-lean"])
    save_raw("missing_capture", "verifier_rerun", v_nocap)
    h_nocap = run_harness(["--manifest", nocap_manifest])
    save_raw("missing_capture", "harness", h_nocap)
    vnr = v_nocap["report"]["results"][0] if v_nocap["report"] else {}
    vnr_failed = [c["name"] for c in vnr.get("checks", []) if not c["ok"]]
    hnr = h_nocap["report"]
    record("missing_capture_rejected_even_with_fresh_replay", [
        ass("verifier_rerun_rejects", v_nocap["result"]["exit_code"] == 1 and not v_nocap["report"]["ok"]),
        ass("verifier_failed_capture_parsed", "capture.print_axioms_parsed" in vnr_failed, vnr_failed),
        ass("verifier_replay_still_passed_all_decls",
            vnr.get("details", {}).get("parsed_axioms") == EXPECTED_AXIOMS),
        ass("harness_replay_own_ok_but_verifier_gate_fails",
            bool(hnr) and hnr["manifests"][0]["failed_checks"] == ["verifier.ok", "cross_check.parsed_axioms_match"]
            or (bool(hnr) and "verifier.ok" in hnr["manifests"][0]["failed_checks"])),
        ass("harness_exit_1", h_nocap["result"]["exit_code"] == 1),
    ], extra={"harness_exit": h_nocap["result"]["exit_code"],
              "verifier_rerun_exit": v_nocap["result"]["exit_code"]})

    # ------------------------------------------------------------------
    # 4. Forbidden `sorry`: static scan + fresh replay problems.
    # ------------------------------------------------------------------
    sorry_dir = WORK / "forbidden_sorry"
    sorry_src = ("import Init\n\nnamespace QdP6W16\n\n"
                 "theorem qd_bad : False := by\n  sorry\n\n"
                 "#print axioms QdP6W16.qd_bad\n").encode("utf-8")
    sorry_cap = b"'QdP6W16.qd_bad' depends on axioms: [sorryAx]\n"

    def sorry_mut(man):
        man["files"][0]["declarations"] = ["QdP6W16.qd_bad"]
        man["axioms"] = {"QdP6W16.qd_bad": ["sorryAx"]}
        man["lean"]["stdout_path"] = "captured_stdout.log"

    sorry_manifest = make_positive(sorry_dir, src=sorry_src, capture=sorry_cap,
                                   capture_name="captured_stdout.log", manifest_mutator=sorry_mut)
    v_sorry = run_verifier(["--manifest", sorry_manifest, "--rerun-lean"])
    save_raw("forbidden_sorry", "verifier_rerun", v_sorry)
    h_sorry = run_harness(["--manifest", sorry_manifest])
    save_raw("forbidden_sorry", "harness", h_sorry)
    vsr2 = v_sorry["report"]["results"][0] if v_sorry["report"] else {}
    vs_failed = [c["name"] for c in vsr2.get("checks", []) if not c["ok"]]
    hs = h_sorry["report"]["manifests"][0] if h_sorry["report"] else {}
    hs_replay_problems = hs.get("files", [{}])[0].get("replay", {}).get("problems", [])
    record("forbidden_sorry_rejected", [
        ass("verifier_rejects", v_sorry["result"]["exit_code"] == 1),
        ass("verifier_static_no_forbidden_tokens_failed",
            "file[0].static_no_forbidden_tokens" in vs_failed, vs_failed),
        ass("verifier_allowed_axiom_failed", "axioms.allowed.QdP6W16.qd_bad" in vs_failed, vs_failed),
        ass("harness_replay_sorry_warning",
            any(p.get("code") == "replay_sorry_warning" for p in hs_replay_problems), hs_replay_problems),
        ass("harness_own_allowed_false", hs.get("declarations", {}).get("QdP6W16.qd_bad", {}).get("allowed") is False),
        ass("harness_exit_1", h_sorry["result"]["exit_code"] == 1),
    ], extra={"harness_exit": h_sorry["result"]["exit_code"],
              "verifier_rerun_exit": v_sorry["result"]["exit_code"]})

    # ------------------------------------------------------------------
    # 5. `lean.command` is ignored by the active --rerun-lean path.
    # ------------------------------------------------------------------
    bogus_dir = WORK / "bogus_command"
    bogus_manifest = make_positive(bogus_dir, manifest_mutator=lambda man: man["lean"].__setitem__(
        "command", ["/bin/false", "deliberately-not-lean", "--bogus"]))
    v_bogus = run_verifier(["--manifest", bogus_manifest, "--rerun-lean"])
    save_raw("bogus_command", "verifier_rerun", v_bogus)
    h_bogus = run_harness(["--manifest", bogus_manifest])
    save_raw("bogus_command", "harness", h_bogus)
    vbr = v_bogus["report"]["results"][0] if v_bogus["report"] else {}
    vb_replay = vbr.get("details", {}).get("replay", {})
    record("manifest_command_is_ignored_by_active_rerun", [
        ass("manifest_records_bogus_command",
            json.loads(bogus_manifest.read_text(encoding="utf-8"))["lean"]["command"][0] == "/bin/false"),
        ass("verifier_rerun_still_ok", v_bogus["result"]["exit_code"] == 0 and
            bool(v_bogus["report"] and v_bogus["report"]["ok"])),
        ass("verifier_replayed_with_pinned_binary_not_command",
            vb_replay.get("identity", {}).get("sha256") == EXPECTED_VERIFIER_BINARY_SHA256,
            vb_replay.get("lean_binary")),
        ass("verifier_has_no_rerun_command_key", "rerun_command" not in vbr.get("details", {})),
        ass("harness_ok_using_canonical_replay", h_bogus["result"]["exit_code"] == 0 and
            bool(h_bogus["report"] and h_bogus["report"]["ok"])),
    ], extra={"harness_exit": h_bogus["result"]["exit_code"],
              "verifier_rerun_exit": v_bogus["result"]["exit_code"]})

    # ------------------------------------------------------------------
    # 6. Ancestor path resolution (within 8 ancestors) and >8 failure.
    # ------------------------------------------------------------------
    anc_root = WORK / "ancestor" / "root"
    anc_src_dir = anc_root / "src"
    write_bytes(anc_src_dir / "TinyReplay.lean", TINY_SRC.read_bytes())
    write_bytes(anc_src_dir / "captured_stdout.jsonl", TINY_CAPTURE.read_bytes())
    write_bytes(anc_src_dir / "captured_stderr.txt", b"")
    anc_man = base_manifest()
    anc_man["files"][0]["path"] = "root/src/TinyReplay.lean"
    anc_man["lean"]["stdout_path"] = "root/src/captured_stdout.jsonl"
    anc_man["lean"]["stderr_path"] = "root/src/captured_stderr.txt"
    anc_manifest_path = WORK / "ancestor" / "root" / "a" / "b" / "manifest.json"
    write_text(anc_manifest_path, json.dumps(anc_man, sort_keys=True, indent=2) + "\n")
    v_anc = run_verifier(["--manifest", anc_manifest_path, "--rerun-lean"])
    save_raw("ancestor_paths", "verifier_rerun", v_anc)
    h_anc = run_harness(["--manifest", anc_manifest_path])
    save_raw("ancestor_paths", "harness", h_anc)
    anc_frec = h_anc["report"]["manifests"][0]["files"][0] if h_anc["report"] else {}
    record("ancestor_relative_path_resolution_within_8", [
        ass("harness_resolved_via_ancestor", anc_frec.get("resolved_path") == str(anc_src_dir / "TinyReplay.lean"),
            anc_frec.get("resolved_path")),
        ass("verifier_rerun_ok", v_anc["result"]["exit_code"] == 0 and bool(v_anc["report"] and v_anc["report"]["ok"])),
        ass("harness_ok", h_anc["result"]["exit_code"] == 0 and bool(h_anc["report"] and h_anc["report"]["ok"])),
    ], extra={"harness_exit": h_anc["result"]["exit_code"],
              "verifier_rerun_exit": v_anc["result"]["exit_code"]})

    deep_root = WORK / "too_deep" / "root"
    deep_src_dir = deep_root / "src"
    write_bytes(deep_src_dir / "TinyReplay.lean", TINY_SRC.read_bytes())
    write_bytes(deep_src_dir / "captured_stdout.jsonl", TINY_CAPTURE.read_bytes())
    deep_man = base_manifest()
    deep_man["files"][0]["path"] = "root/src/TinyReplay.lean"
    deep_man["lean"]["stdout_path"] = "root/src/captured_stdout.jsonl"
    deep_dir = deep_root.joinpath(*[f"d{i}" for i in range(1, 10)])
    deep_manifest_path = deep_dir / "manifest.json"
    write_text(deep_manifest_path, json.dumps(deep_man, sort_keys=True, indent=2) + "\n")
    v_deep = run_verifier(["--manifest", deep_manifest_path, "--rerun-lean"])
    save_raw("too_deep_paths", "verifier_rerun", v_deep)
    h_deep = run_harness(["--manifest", deep_manifest_path])
    save_raw("too_deep_paths", "harness", h_deep)
    vdr = v_deep["report"]["results"][0] if v_deep["report"] else {}
    vd_failed = [c["name"] for c in vdr.get("checks", []) if not c["ok"]]
    hdeep_rec = h_deep["report"]["manifests"][0] if h_deep["report"] else {}
    record("path_resolution_exact_8_ancestor_bound", [
        ass("verifier_rejects_beyond_8_ancestors", v_deep["result"]["exit_code"] == 1),
        ass("verifier_failed_file_exists", "file[0].exists" in vd_failed, vd_failed),
        ass("harness_rejects_beyond_8_ancestors", h_deep["result"]["exit_code"] == 1 and
            "file[0].exists" in hdeep_rec.get("failed_checks", []), hdeep_rec.get("failed_checks")),
    ], extra={"harness_exit": h_deep["result"]["exit_code"],
              "verifier_rerun_exit": v_deep["result"]["exit_code"]})

    # ------------------------------------------------------------------
    # 7. Manifest exit_code metadata is enforced independently of replay.
    # ------------------------------------------------------------------
    ex_dir = WORK / "nonzero_exit_metadata"
    ex_manifest = make_positive(ex_dir, manifest_mutator=lambda man: man["lean"].__setitem__("exit_code", 1))
    v_ex = run_verifier(["--manifest", ex_manifest, "--rerun-lean"])
    save_raw("nonzero_exit_metadata", "verifier_rerun", v_ex)
    h_ex = run_harness(["--manifest", ex_manifest])
    save_raw("nonzero_exit_metadata", "harness", h_ex)
    vexr = v_ex["report"]["results"][0] if v_ex["report"] else {}
    vex_failed = [c["name"] for c in vexr.get("checks", []) if not c["ok"]]
    record("manifest_nonzero_exit_metadata_rejected", [
        ass("verifier_failed_exit_code_zero", "lean.exit_code_zero" in vex_failed, vex_failed),
        ass("harness_failed_exit_code_zero",
            "lean.exit_code_zero" in h_ex["report"]["manifests"][0]["failed_checks"]),
        ass("both_exit_1", v_ex["result"]["exit_code"] == 1 and h_ex["result"]["exit_code"] == 1),
    ], extra={"harness_exit": h_ex["result"]["exit_code"],
              "verifier_rerun_exit": v_ex["result"]["exit_code"]})

    # ------------------------------------------------------------------
    # 8. Legacy `pod5-lean-evidence/1` layout normalization.
    # ------------------------------------------------------------------
    p5_dir = WORK / "pod5_style"
    p5_dir.mkdir(parents=True, exist_ok=True)
    write_bytes(p5_dir / "TinyReplay.lean", TINY_SRC.read_bytes())
    write_bytes(p5_dir / "captured_stdout.jsonl", TINY_CAPTURE.read_bytes())
    p5_decls = list(base_manifest()["files"][0]["declarations"])
    p5_obj = {
        "schema": "pod5-lean-evidence/1",
        "agent": "selftest",
        "pod": "pod6_audit",
        "lean": {"version": "4.32.2", "toolchain": "leanprover/lean4:v4.32.2"},
        "modules": [{
            "module": "QdP6W16TinyReplay",
            "source_path": "TinyReplay.lean",
            "sha256": sha256_bytes(TINY_SRC.read_bytes()),
            "declarations": p5_decls,
            "axioms": copy.deepcopy(EXPECTED_AXIOMS),
            "stdout": {"path": "captured_stdout.jsonl",
                       "sha256": sha256_bytes(TINY_CAPTURE.read_bytes())},
            "exit_status": 0,
        }],
    }
    p5_manifest = p5_dir / "manifest.json"
    write_text(p5_manifest, json.dumps(p5_obj, sort_keys=True, indent=2) + "\n")
    v_p5 = run_verifier(["--manifest", p5_manifest, "--rerun-lean"])
    save_raw("pod5_legacy_style", "verifier_rerun", v_p5)
    h_p5 = run_harness(["--manifest", p5_manifest])
    save_raw("pod5_legacy_style", "harness", h_p5)
    record("pod5_legacy_layout_supported", [
        ass("verifier_rerun_ok", v_p5["result"]["exit_code"] == 0 and bool(v_p5["report"] and v_p5["report"]["ok"])),
        ass("harness_style_recorded", bool(h_p5["report"]) and
            h_p5["report"]["manifests"][0]["style"] == "pod5-lean-evidence/1"),
        ass("harness_ok", h_p5["result"]["exit_code"] == 0 and bool(h_p5["report"] and h_p5["report"]["ok"])),
    ], extra={"harness_exit": h_p5["result"]["exit_code"],
              "verifier_rerun_exit": v_p5["result"]["exit_code"]})

    # ------------------------------------------------------------------
    # 9. --scan-dir discovery (ignored non-lean JSON + recorded parse error).
    # ------------------------------------------------------------------
    scan_dir = WORK / "scan"
    make_positive(scan_dir / "good")
    write_text(scan_dir / "ignored_nonlean.json",
               json.dumps({"kind": "discrete_z7", "witness_id": "ignored"}, sort_keys=True) + "\n")
    write_text(scan_dir / "malformed.json", "{not valid json\n")
    h_scan = run_harness(["--scan-dir", scan_dir,
                          "--json-out", WORK / "reports" / "scan_harness.json"])
    save_raw("scan_dir", "harness", h_scan)
    scr = h_scan["report"]
    record("scan_dir_discovers_only_lean_manifests", [
        ass("harness_ok", h_scan["result"]["exit_code"] == 0 and bool(scr and scr["ok"])),
        ass("summary_one_manifest", bool(scr and scr["summary"]["manifests"] == 1), scr["summary"] if scr else None),
        ass("discovery_scanned_3_json", bool(scr and scr["discovery"]["scanned_json"] == 3),
            scr["discovery"] if scr else None),
        ass("discovery_candidates_1", bool(scr and scr["discovery"]["candidates"] == 1)),
        ass("discovery_records_parse_error", bool(scr and len(scr["discovery"]["parse_errors"]) == 1)),
    ], extra={"harness_exit": h_scan["result"]["exit_code"]})

    empty_scan = WORK / "scan_empty"
    empty_scan.mkdir(parents=True, exist_ok=True)
    write_text(empty_scan / "ignored_nonlean.json",
               json.dumps({"kind": "discrete_z7", "witness_id": "ignored2"}, sort_keys=True) + "\n")
    h_empty = run_harness(["--scan-dir", empty_scan])
    save_raw("scan_empty", "harness", h_empty)
    record("scan_dir_without_lean_manifest_is_scan_error", [
        ass("harness_exit_1", h_empty["result"]["exit_code"] == 1),
        ass("scan_errors_1", bool(h_empty["report"] and len(h_empty["report"]["scan_errors"]) == 1)),
        ass("summary_zero_manifests", bool(h_empty["report"] and h_empty["report"]["summary"]["manifests"] == 0)),
    ], extra={"harness_exit": h_empty["result"]["exit_code"]})

    # ------------------------------------------------------------------
    # 10. Optional timeout is an operational failure, not a certificate.
    # ------------------------------------------------------------------
    h_to = run_harness(["--manifest", pos_manifest, "--no-verifier", "--timeout", "0.000001"])
    save_raw("timeout_operational", "harness", h_to)
    htor = h_to["report"]["manifests"][0] if h_to["report"] else {}
    to_problems = htor.get("files", [{}])[0].get("replay", {}).get("problems", [])
    record("timeout_is_operational_failure", [
        ass("harness_exit_1", h_to["result"]["exit_code"] == 1),
        ass("timeout_recorded_in_config", bool(h_to["report"] and h_to["report"]["config"]["timeout_seconds"] == 1e-06)),
        ass("timeout_problem_recorded", any(p.get("code") == "replay_timeout" for p in to_problems), to_problems),
        ass("timeout_marked_timed_out", htor.get("files", [{}])[0].get("replay", {}).get("timed_out") is True),
    ], extra={"harness_exit": h_to["result"]["exit_code"]})

    passed = sum(1 for t in tests if t["ok"])
    failed = len(tests) - passed
    report = {
        "tool": "selftest_harness.py",
        "version": "1.0.0",
        "ok": failed == 0,
        "total": len(tests),
        "passed": passed,
        "failed": failed,
        "fixture_root": os.path.relpath(str(WORK), os.getcwd()),
        "tests": tests,
    }
    text = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
    REPORT_OUT.parent.mkdir(parents=True, exist_ok=True)
    REPORT_OUT.write_text(text, encoding="utf-8")

    # Cleanup ephemeral fixture tree (all under THIS worker dir).
    if WORK.exists():
        shutil.rmtree(WORK)
    tmpdir = HERE / "tmp"
    if tmpdir.exists() and not any(tmpdir.iterdir()):
        tmpdir.rmdir()

    for t in tests:
        status = "PASS" if t["ok"] else "FAIL"
        print(f"{status} {t['name']}")
        if not t["ok"]:
            for a in t["assertions"]:
                if not a["ok"]:
                    print(f"    failed assertion: {a['name']} detail={a.get('detail')}")
    print(f"selftest_harness: {passed}/{len(tests)} passed; exit {0 if failed == 0 else 1}")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
