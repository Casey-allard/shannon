#!/usr/bin/env python3
"""Deterministic tests for lean_axiom_audit.py (stdlib unittest only).

Run (from the agent directory):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      test_lean_axiom_audit.py -v

The Lean-capture tests use a fresh TemporaryDirectory (TMPDIR) and the
standalone Lean 4.32.2 toolchain binary; no files are written outside
temporary directories except when a caller passes --out.
"""

from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import lean_axiom_audit as laa  # noqa: E402


class StaticScanTests(unittest.TestCase):
    def test_clean_module_passes(self) -> None:
        src = "\n".join(
            [
                "import Init",
                "namespace LqPod6Fixture",
                "theorem refl_eq (n : Nat) : n = n := rfl",
                "theorem em (p : Prop) : p ∨ ¬p := Classical.em p",
                "end LqPod6Fixture",
                "",
            ]
        )
        res = laa.scan_lean_source(src)
        self.assertTrue(res.ok, res.to_dict())
        self.assertEqual(res.findings, [])

    def test_each_required_token_detected_with_position(self) -> None:
        for token in ("sorry", "admit", "axiom", "native_decide"):
            with self.subTest(token=token):
                src = f"theorem t : True := by\n  -- line\n  {token}\n"
                res = laa.scan_lean_source(src)
                self.assertFalse(res.ok)
                self.assertEqual(len(res.findings), 1, res.to_dict())
                f = res.findings[0]
                self.assertEqual(f.token, token)
                self.assertEqual(f.line, 3)
                self.assertEqual(f.column, 3)

    def test_comments_and_strings_are_ignored(self) -> None:
        src = "\n".join(
            [
                "-- sorry admit axiom native_decide",
                "/-- doc comment: sorry admit axiom native_decide -/",
                "/- outer /- nested sorry axiom native_decide -/ still comment -/",
                'def s1 : String := "sorry admit axiom native_decide"',
                'def s2 : String := "quote \\" sorry and -- /- not comments"',
                "def c1 : Char := '\"'",
                "def c2 : Char := '\\''",
                "def c3 : Char := '\\\\'",
                "theorem clean : True := True.intro",
                "",
            ]
        )
        res = laa.scan_lean_source(src)
        self.assertTrue(res.ok, res.to_dict())

    def test_scanner_resyncs_after_tricky_char_literal(self) -> None:
        src = "\n".join(
            [
                "def c1 : Char := '\"'",
                'def s : String := "still a string, not code"',
                "theorem bad : 1 = 2 := by sorry",
                "",
            ]
        )
        res = laa.scan_lean_source(src)
        self.assertFalse(res.ok)
        self.assertEqual([f.token for f in res.findings], ["sorry"])
        self.assertEqual(res.findings[0].line, 3)

    def test_identifiers_containing_tokens_are_not_flagged(self) -> None:
        src = "\n".join(
            [
                "def sorry_free : Nat := 0",
                "def admit_tactic : Nat := 0",
                "def axiom_free : Nat := 0",
                "def native_decide_helper : Nat := 0",
                "def my_sorry' : Nat := 0",
                "def no_sorry! : Nat := 0",
                "def Foo.native_decide_ok : Nat := 0",
                "def Axiom : Type := Nat",
                "",
            ]
        )
        res = laa.scan_lean_source(src)
        self.assertTrue(res.ok, res.to_dict())

    def test_guillemet_escaped_forbidden_name_fails_closed(self) -> None:
        src = "def «sorry» : Nat := 0\ndef «native_decide» : Nat := 0\n"
        res = laa.scan_lean_source(src)
        self.assertFalse(res.ok)
        self.assertEqual(
            [f.token for f in res.findings], ["«sorry»", "«native_decide»"]
        )

    def test_interpolated_string_literal_vs_hole(self) -> None:
        literal = 'def msg : String := s!"literal sorry axiom admit native_decide"\n'
        res = laa.scan_lean_source(literal)
        self.assertTrue(res.ok, res.to_dict())

        hole = 'def msg : String := s!"value {sorry}"\n'
        res = laa.scan_lean_source(hole)
        self.assertFalse(res.ok)
        self.assertEqual([f.token for f in res.findings], ["sorry"])

        nested_string_in_hole = (
            'def msg : String := s!"{(if true then "sorry axiom" else "ok")}"\n'
        )
        res = laa.scan_lean_source(nested_string_in_hole)
        self.assertTrue(res.ok, res.to_dict())

        nested_brace = 'def msg : String := s!"{{sorry}}"\n'
        res = laa.scan_lean_source(nested_brace)
        self.assertFalse(res.ok)
        self.assertEqual([f.token for f in res.findings], ["sorry"])

    def test_unterminated_constructs_are_lex_errors(self) -> None:
        for src in ("/- never closed", 'def s := "never closed', 'def m := s!"{sorry'):
            with self.subTest(src=src):
                res = laa.scan_lean_source(src)
                self.assertFalse(res.ok)
                self.assertTrue(res.lex_errors, res.to_dict())

    def test_scan_file_sha256_and_json_shape(self) -> None:
        with tempfile.TemporaryDirectory(prefix="lq-p6-w05-scan-") as td:
            p = Path(td) / "Good.lean"
            p.write_text("theorem good : True := True.intro\n", encoding="utf-8")
            out = laa.scan_lean_file(p)
            self.assertTrue(out["ok"])
            self.assertEqual(out["sha256"], laa.file_sha256(p))
            self.assertEqual(len(out["sha256"]), 64)
            self.assertEqual(out["forbidden_tokens"], list(laa.FORBIDDEN_TOKENS))
            json.dumps(out)


class PrintAxiomsParserTests(unittest.TestCase):
    def test_standard_output_forms(self) -> None:
        stdout = "\n".join(
            [
                "'good1' does not depend on any axioms",
                "'good2' depends on axioms: [propext, Classical.choice, Quot.sound]",
                "",
            ]
        )
        parsed = laa.parse_print_axioms_output(stdout)
        self.assertTrue(parsed["ok"], parsed)
        verdict = laa.verify_print_axioms(parsed, ["good1", "good2"])
        self.assertTrue(verdict["ok"], verdict)
        self.assertEqual(verdict["axioms"]["good1"], [])
        self.assertEqual(
            verdict["axioms"]["good2"],
            ["Classical.choice", "Quot.sound", "propext"],
        )

    def test_actual_lean_multiline_wrapped_output(self) -> None:
        names = [
            "longAxiomNameWithPadding_10_xxxxxxxxxxxxxxxxxxxxxx",
            "longAxiomNameWithPadding_11_xxxxxxxxxxxxxxxxxxxxxx",
            "longAxiomNameWithPadding_12_xxxxxxxxxxxxxxxxxxxxxx",
            "longAxiomNameWithPadding_13_xxxxxxxxxxxxxxxxxxxxxx",
        ]
        stdout = (
            "'uses_many' depends on axioms: ["
            + ",\n ".join(names)
            + "]\n"
        )
        parsed = laa.parse_print_axioms_output(stdout)
        self.assertTrue(parsed["ok"], parsed)
        self.assertEqual(parsed["by_declaration"]["uses_many"], names)

    def test_primed_namespaced_unicode_names(self) -> None:
        stdout = "\n".join(
            [
                "'Foo.Bar.primed'' does not depend on any axioms",
                "'Foo.Bar.«weird name»' depends on axioms: [propext]",
                "'Foo.Bar.unicode_α' does not depend on any axioms",
                "",
            ]
        )
        parsed = laa.parse_print_axioms_output(stdout)
        self.assertTrue(parsed["ok"], parsed)
        verdict = laa.verify_print_axioms(
            parsed,
            ["Foo.Bar.primed'", "Foo.Bar.«weird name»", "Foo.Bar.unicode_α"],
        )
        self.assertTrue(verdict["ok"], verdict)
        self.assertEqual(verdict["axioms"]["Foo.Bar.«weird name»"], ["propext"])

    def test_bad_axiom_token_rejected(self) -> None:
        stdout = "'foo' depends on axioms: [propext, Classical.choice, Quot.sound, badAxiomToken]\n"
        parsed = laa.parse_print_axioms_output(stdout)
        self.assertTrue(parsed["ok"])
        verdict = laa.verify_print_axioms(parsed, ["foo"])
        self.assertFalse(verdict["ok"])
        self.assertEqual(verdict["disallowed_axioms"], {"foo": ["badAxiomToken"]})
        self.assertTrue(
            any("badAxiomToken" in e for e in verdict["errors"]), verdict["errors"]
        )

    def test_near_miss_axiom_names_rejected(self) -> None:
        for bad in ("Propext", "propext.extra", "sorryAx", "Lean.ofReduceBool", "Classical.Choice"):
            with self.subTest(bad=bad):
                parsed = laa.parse_print_axioms_output(
                    f"'foo' depends on axioms: [{bad}]\n"
                )
                verdict = laa.verify_print_axioms(parsed, ["foo"])
                self.assertFalse(verdict["ok"])
                self.assertEqual(verdict["disallowed_axioms"], {"foo": [bad]})

    def test_all_three_allowed_axioms_pass_and_case_is_exact(self) -> None:
        parsed = laa.parse_print_axioms_output(
            "'foo' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
        )
        self.assertTrue(laa.verify_print_axioms(parsed, ["foo"])["ok"])
        parsed2 = laa.parse_print_axioms_output(
            "'foo' depends on axioms: [propext, Classical.choice]\n"
        )
        self.assertTrue(laa.verify_print_axioms(parsed2, ["foo"])["ok"])

    def test_missing_unexpected_duplicate_and_unparsed(self) -> None:
        parsed = laa.parse_print_axioms_output(
            "'foo' does not depend on any axioms\n"
            "'foo' does not depend on any axioms\n"
            "'bar' does not depend on any axioms\n"
            "warning: something odd\n"
        )
        verdict = laa.verify_print_axioms(parsed, ["foo", "baz"])
        self.assertFalse(verdict["ok"])
        self.assertEqual(verdict["missing_declarations"], ["baz"])
        self.assertEqual(verdict["unexpected_declarations"], ["bar"])
        self.assertEqual(verdict["duplicate_declarations"], ["foo"])
        self.assertEqual(len(verdict["unparsed_lines"]), 1)

    def test_malformed_bracket_and_garbage(self) -> None:
        parsed = laa.parse_print_axioms_output(
            "'foo' depends on axioms: [propext, Classical.choice\n"
        )
        self.assertFalse(parsed["ok"])
        self.assertTrue(parsed["errors"])
        parsed2 = laa.parse_print_axioms_output("this is not an axiom line\n")
        self.assertFalse(parsed2["ok"])
        self.assertEqual(len(parsed2["unparsed_lines"]), 1)
        parsed3 = laa.parse_print_axioms_output(
            "'foo' depends on axioms: [propext, ]\n"
        )
        self.assertFalse(parsed3["ok"])
        self.assertTrue(parsed3["errors"])

    def test_empty_output_and_empty_axiom_list(self) -> None:
        parsed = laa.parse_print_axioms_output("")
        verdict = laa.verify_print_axioms(parsed, ["foo"])
        self.assertFalse(verdict["ok"])
        self.assertEqual(verdict["missing_declarations"], ["foo"])
        parsed2 = laa.parse_print_axioms_output("'foo' depends on axioms: []\n")
        self.assertTrue(laa.verify_print_axioms(parsed2, ["foo"])["ok"])


GOOD_MODULE = """import Init
namespace LqPod6Fixture
theorem refl_eq (n : Nat) : n = n := rfl
theorem em (p : Prop) : p ∨ ¬p := Classical.em p
theorem add_zero (n : Nat) : n + 0 = n := Nat.add_zero n
end LqPod6Fixture
"""


class LeanCaptureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        try:
            cls.lean_info = laa.resolve_lean_binary()
        except laa.LeanBinaryError as exc:
            raise unittest.SkipTest(f"standalone Lean 4.32.2 unavailable: {exc}")

    def _capture(self, content: str, declarations: list[str], name: str = "Fixture.lean"):
        with tempfile.TemporaryDirectory(prefix="lq-p6-w05-test-") as td:
            p = Path(td) / name
            p.write_text(content, encoding="utf-8")
            entry = laa.audit_one(p, declarations)
            return entry, p

    def test_lean_binary_is_exactly_4_32_2(self) -> None:
        self.assertEqual(self.lean_info.version, "4.32.2")
        self.assertTrue(self.lean_info.path.endswith("v4.32.2/bin/lean"), self.lean_info.path)
        self.assertIsNotNone(self.lean_info.commit)
        self.assertTrue(self.lean_info.commit.startswith("f3b06c7"))

    def test_environment_shim_outside_repo_is_different_and_rejected(self) -> None:
        rows = laa.probe_lean_binaries()
        shim = [r for r in rows if r["path"] == "/opt/homebrew/bin/lean"]
        if not shim or shim[0]["version"] in (None, "4.32.2"):
            self.skipTest("/opt/homebrew/bin/lean is not present as a different default toolchain")
        with self.assertRaises(laa.LeanBinaryError):
            laa.resolve_lean_binary("/opt/homebrew/bin/lean")

    def test_good_init_only_module_passes_capture_and_manifest_validation(self) -> None:
        decls = [
            "LqPod6Fixture.refl_eq",
            "LqPod6Fixture.em",
            "LqPod6Fixture.add_zero",
        ]
        with tempfile.TemporaryDirectory(prefix="lq-p6-w05-test-") as td:
            p = Path(td) / "Good.lean"
            p.write_text(GOOD_MODULE, encoding="utf-8")
            entry = laa.audit_one(p, decls)
            self.assertTrue(entry["verdict"]["ok"], entry["verdict"]["errors"])
            self.assertTrue(entry["static_scan"]["ok"])
            self.assertEqual(entry["compile_exit_code"], 0, entry["compile_stdout"])
            self.assertEqual(entry["exit_code"], 0, entry["stdout"] + entry["stderr"])
            self.assertEqual(entry["sha256"], laa.file_sha256(p))
            self.assertEqual(entry["declarations"], decls)
            self.assertEqual(entry["axioms"]["LqPod6Fixture.refl_eq"], [])
            self.assertEqual(
                set(entry["axioms"]["LqPod6Fixture.em"]), set(laa.ALLOWED_AXIOMS)
            )
            self.assertTrue(set(entry["axioms"]["LqPod6Fixture.add_zero"]) <= laa.ALLOWED_AXIOMS)
            self.assertIn("does not depend on any axioms", entry["stdout"])
            self.assertIn("depends on axioms:", entry["stdout"])
            self.assertTrue(entry["command"][0].endswith("v4.32.2/bin/lean"))
            self.assertEqual(entry["command"][1], "Pod5Capture.lean")
            self.assertIn("import Pod5Target", entry["capture_source"])

            manifest = laa.build_manifest([entry], lean_info=self.lean_info)
            self.assertEqual(manifest["schema"], laa.SCHEMA)
            self.assertTrue(manifest["verdict"]["ok"], manifest["verdict"])
            self.assertEqual(manifest["allowed_axioms"], laa.ALLOWED_AXIOMS_ORDERED)
            # Required per-entry manifest fields.
            for key in (
                "path",
                "sha256",
                "declarations",
                "command",
                "stdout",
                "stderr",
                "axioms",
            ):
                self.assertIn(key, entry)
            report = laa.validate_manifest(manifest, base_dir=td)
            self.assertTrue(report["ok"], report["errors"])

            # Tampering checks.
            bad_sha = copy.deepcopy(manifest)
            bad_sha["entries"][0]["sha256"] = "0" * 64
            self.assertFalse(laa.validate_manifest(bad_sha, base_dir=td)["ok"])

            bad_stdout = copy.deepcopy(manifest)
            bad_stdout["entries"][0]["stdout"] = entry["stdout"] + (
                "'sneaky' depends on axioms: [bogusAxiom]\n"
            )
            self.assertFalse(laa.validate_manifest(bad_stdout, base_dir=td)["ok"])

            bad_axioms = copy.deepcopy(manifest)
            bad_axioms["entries"][0]["axioms"]["LqPod6Fixture.refl_eq"] = ["propext"]
            self.assertFalse(laa.validate_manifest(bad_axioms, base_dir=td)["ok"])

            bad_allowed = copy.deepcopy(manifest)
            bad_allowed["allowed_axioms"] = ["propext", "Classical.choice", "Quot.sound", "sorryAx"]
            self.assertFalse(laa.validate_manifest(bad_allowed, base_dir=td)["ok"])

            # Fresh recapture agrees with the recorded entry.
            report_fresh = laa.validate_manifest(manifest, base_dir=td, recapture=True)
            self.assertTrue(report_fresh["ok"], report_fresh["errors"])

    def test_sorry_fails_static_and_kernel_gates(self) -> None:
        entry, _ = self._capture(
            "theorem bad_sorry : 1 = 2 := by sorry\n", ["bad_sorry"]
        )
        self.assertFalse(entry["verdict"]["ok"])
        self.assertFalse(entry["static_scan"]["ok"])
        self.assertEqual([f["token"] for f in entry["static_scan"]["findings"]], ["sorry"])
        self.assertEqual(entry["compile_exit_code"], 0, entry["compile_stdout"])
        self.assertEqual(entry["axioms"].get("bad_sorry"), ["sorryAx"])
        self.assertEqual(entry["kernel"]["disallowed_axioms"], {"bad_sorry": ["sorryAx"]})
        self.assertIn("declaration uses `sorry`", entry["compile_stdout"])
        self.assertTrue(any("sorryAx" in e for e in entry["verdict"]["errors"]))

    def test_admit_fails_static_gate(self) -> None:
        entry, _ = self._capture("theorem bad_admit : 1 = 2 := by admit\n", ["bad_admit"])
        self.assertFalse(entry["verdict"]["ok"])
        self.assertFalse(entry["static_scan"]["ok"])
        self.assertEqual([f["token"] for f in entry["static_scan"]["findings"]], ["admit"])

    def test_custom_axiom_fails_static_and_kernel_gates(self) -> None:
        content = "axiom cheat : False\ntheorem bad_axiom : False := cheat\n"
        entry, _ = self._capture(content, ["cheat", "bad_axiom"])
        self.assertFalse(entry["verdict"]["ok"])
        self.assertEqual([f["token"] for f in entry["static_scan"]["findings"]], ["axiom"])
        self.assertEqual(entry["axioms"].get("cheat"), ["cheat"])
        self.assertEqual(entry["axioms"].get("bad_axiom"), ["cheat"])
        self.assertEqual(
            entry["kernel"]["disallowed_axioms"],
            {"cheat": ["cheat"], "bad_axiom": ["cheat"]},
        )

    def test_native_decide_fails_static_and_kernel_gates(self) -> None:
        entry, _ = self._capture(
            "theorem bad_native : 1 + 1 = 2 := by native_decide\n", ["bad_native"]
        )
        self.assertFalse(entry["verdict"]["ok"])
        self.assertEqual(
            [f["token"] for f in entry["static_scan"]["findings"]], ["native_decide"]
        )
        axs = entry["axioms"].get("bad_native", [])
        self.assertTrue(axs, entry)
        self.assertTrue(any("native_decide" in ax for ax in axs), axs)
        self.assertTrue(any("native_decide" in ax for ax in entry["kernel"]["disallowed_axioms"]["bad_native"]))

    def test_unknown_declaration_fails_capture(self) -> None:
        entry, _ = self._capture(
            "theorem good : True := True.intro\n", ["good", "does_not_exist"]
        )
        self.assertFalse(entry["verdict"]["ok"])
        self.assertEqual(entry["compile_exit_code"], 0)
        self.assertNotEqual(entry["exit_code"], 0)
        self.assertEqual(entry["kernel"]["missing_declarations"], ["does_not_exist"])
        self.assertTrue(
            any("Unknown constant" in u["text"] for u in entry["kernel"]["unparsed_lines"]),
            entry["kernel"],
        )

    def test_bad_axiom_token_from_lean_module_is_rejected(self) -> None:
        # A user-defined axiom with an arbitrary token name: parse/allow-list
        # must reject any token outside the strict three-element set.
        entry, _ = self._capture(
            "axiom badAxiomToken : True\ntheorem uses_bad : True := badAxiomToken\n",
            ["uses_bad"],
        )
        self.assertFalse(entry["verdict"]["ok"])
        self.assertEqual(entry["axioms"].get("uses_bad"), ["badAxiomToken"])
        self.assertEqual(
            entry["kernel"]["disallowed_axioms"], {"uses_bad": ["badAxiomToken"]}
        )

    def test_state_pollution_syntax_error_fails(self) -> None:
        entry, _ = self._capture("theorem broken : True := \n", ["broken"])
        self.assertFalse(entry["verdict"]["ok"])
        self.assertNotEqual(entry["compile_exit_code"], 0)


class CliTests(unittest.TestCase):
    def _run(self, *args: str) -> subprocess.CompletedProcess[str]:
        env = os.environ.copy()
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        return subprocess.run(
            [sys.executable, "-B", "-W", "error", str(HERE / "lean_axiom_audit.py"), *args],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            env=env,
        )

    def test_cli_scan_and_parse_exit_codes(self) -> None:
        with tempfile.TemporaryDirectory(prefix="lq-p6-w05-cli-") as td:
            good = Path(td) / "Good.lean"
            good.write_text("theorem good : True := True.intro\n", encoding="utf-8")
            cp = self._run("scan", str(good), "--json")
            self.assertEqual(cp.returncode, 0, cp.stdout + cp.stderr)
            self.assertTrue(json.loads(cp.stdout)["ok"])

            bad = Path(td) / "Bad.lean"
            bad.write_text("theorem bad : 1 = 2 := by sorry\n", encoding="utf-8")
            cp = self._run("scan", str(bad), "--json")
            self.assertEqual(cp.returncode, 1, cp.stdout + cp.stderr)

            log = Path(td) / "good.log"
            log.write_text("'x' depends on axioms: [propext]\n", encoding="utf-8")
            cp = self._run("parse", str(log), "--declaration", "x")
            self.assertEqual(cp.returncode, 0, cp.stdout + cp.stderr)

            badlog = Path(td) / "bad.log"
            badlog.write_text("'x' depends on axioms: [bogus]\n", encoding="utf-8")
            cp = self._run("parse", str(badlog), "--declaration", "x")
            self.assertEqual(cp.returncode, 1, cp.stdout + cp.stderr)

    def test_cli_capture_and_check_manifest(self) -> None:
        try:
            laa.resolve_lean_binary()
        except laa.LeanBinaryError as exc:
            self.skipTest(str(exc))
        with tempfile.TemporaryDirectory(prefix="lq-p6-w05-cli-") as td:
            p = Path(td) / "Good.lean"
            p.write_text(GOOD_MODULE, encoding="utf-8")
            out = Path(td) / "manifest.json"
            cp = self._run(
                "capture",
                "--lean-file",
                str(p),
                "--declaration",
                "LqPod6Fixture.refl_eq",
                "--declaration",
                "LqPod6Fixture.em",
                "--out",
                str(out),
                "--quiet",
            )
            self.assertEqual(cp.returncode, 0, cp.stdout + cp.stderr)
            manifest = json.loads(out.read_text(encoding="utf-8"))
            self.assertTrue(manifest["verdict"]["ok"])
            cp2 = self._run("check-manifest", str(out), "--base", td, "--json")
            self.assertEqual(cp2.returncode, 0, cp2.stdout + cp2.stderr)
            cp3 = self._run("check-manifest", str(out), "--base", td, "--recapture")
            self.assertEqual(cp3.returncode, 0, cp3.stdout + cp3.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
