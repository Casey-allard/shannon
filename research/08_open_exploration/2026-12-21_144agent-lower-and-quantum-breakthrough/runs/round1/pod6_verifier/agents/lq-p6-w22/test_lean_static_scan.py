#!/usr/bin/env python3
"""Deterministic tests for the w22 Lean static scanner / #print axioms parser prototype."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import lean_static_scan as L  # noqa: E402


def hits_of(source: str, **kwargs):
    return L.scan_lean_source(source, **kwargs).hits


def hit_tuples(source: str, **kwargs):
    return [(h.token, h.line, h.form) for h in hits_of(source, **kwargs)]


class StaticScannerTests(unittest.TestCase):
    def test_comments_and_docstrings_ignored(self):
        src = (
            "/-! module doc: sorry admit axiom native_decide -/\n"
            "-- line comment: sorry admit axiom native_decide\n"
            "/- block comment: sorry admit axiom native_decide -/\n"
            "/- outer /- nested: sorry admit axiom native_decide -/ still outer: sorry -/\n"
            "/-- docstring: sorry admit axiom native_decide -/\n"
            "def ok := 1\n"
        )
        result = L.scan_lean_source(src)
        self.assertEqual(result.hits, [])
        self.assertEqual(result.errors, [])
        self.assertTrue(result.ok)

    def test_strings_raw_strings_and_char_literals_ignored(self):
        src = (
            'def a := "sorry admit axiom native_decide \\"still string sorry\\""\n'
            'def b := r"sorry admit axiom native_decide"\n'
            'def c := r#"sorry " admit axiom native_decide"#\n'
            'def d := r##"sorry " # admit axiom native_decide"##\n'
            "def e := 's'\n"
            "def f := '\"'\n"
            "def g := '\\\\'\n"
            "def h := '\\''\n"
        )
        result = L.scan_lean_source(src)
        self.assertEqual(result.hits, [])
        self.assertEqual(result.errors, [])
        self.assertTrue(result.ok)

    def test_identifier_substrings_not_flagged(self):
        src = (
            "def sorry_free := 1\n"
            "def my_axiom := 2\n"
            "def admissible := 3\n"
            "def native_decide_helper := 4\n"
            "def SubmodHaemersAxioms := 5\n"
            "def axioms := 6\n"
            "def sorryAx := 7\n"
            "def axiom_free := 8\n"
            "#print axioms sorry_free\n"
            "#check my_axiom\n"
        )
        self.assertEqual(hits_of(src), [])

    def test_unicode_identifiers_not_flagged(self):
        src = (
            "def αsorry := 1\n"
            "def sorryα := 2\n"
            "def λ_axiom_free := 3\n"
            "def «sorry_free» := 4\n"
            "def «sorry_free_quoted» := 5\n"
        )
        self.assertEqual(hits_of(src), [])

    def test_each_forbidden_token_detected_at_exact_line(self):
        src = (
            "theorem a : True := by sorry\n"
            "theorem b : True := by admit\n"
            "axiom c : False\n"
            "theorem d : 2 + 2 = 4 := by native_decide\n"
        )
        result = L.scan_lean_source(src)
        self.assertEqual(
            [(h.token, h.line) for h in result.hits],
            [("sorry", 1), ("admit", 2), ("axiom", 3), ("native_decide", 4)],
        )
        for h in result.hits:
            line_text = src.splitlines()[h.line - 1]
            self.assertEqual(line_text.index(h.token) + 1, h.col)
        self.assertFalse(result.ok)
        self.assertEqual(result.errors, [])

    def test_unicode_prefix_columns_are_code_points(self):
        src = "def α := by sorry\n"
        hits = hits_of(src)
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0].token, "sorry")
        self.assertEqual(hits[0].line, 1)
        self.assertEqual(hits[0].col, src.index("sorry") + 1)

    def test_dotted_components_are_checked_conservatively(self):
        # Dot is not an identifier-continuation character in Lean; a dotted name
        # is a sequence of identifier components, so a component equal to a
        # forbidden token is flagged just as verify_axioms.sh's Name check does.
        self.assertEqual(hit_tuples("theorem bad : False := Foo.sorry\n"), [("sorry", 1, "ident")])
        self.assertEqual(hits_of("theorem ok : True := Foo.sorry_free\n"), [])
        self.assertEqual(hits_of("theorem ok : True := Foo.axioms\n"), [])
        self.assertEqual(hit_tuples("theorem bad : True := by exact sorry.elim\n"), [("sorry", 1, "ident")])

    def test_french_quoted_identifiers(self):
        r1 = L.scan_lean_source("def «sorry» := 1\n")
        self.assertEqual([(h.token, h.line, h.col, h.form) for h in r1.hits],
                         [("sorry", 1, 5, "french_ident")])
        self.assertEqual(hits_of("def «sorry_free» := 1\n"), [])
        r3 = L.scan_lean_source("def «sorry» := 1\n", flag_french_quoted=False)
        self.assertEqual(r3.hits, [])

    def test_nested_block_comments_and_line_tracking(self):
        src = (
            "/- outer\n"
            "  /- inner\n"
            "    sorry admit axiom\n"
            "  -/\n"
            "  still comment sorry\n"
            "-/\n"
            "theorem live : True := by sorry\n"
        )
        self.assertEqual(hit_tuples(src), [("sorry", 7, "ident")])

    def test_block_comment_quotes_and_line_markers_do_not_escape(self):
        src = (
            '/- "sorry" -- admit /- nested "axiom" -/ native_decide -/\n'
            "theorem live : True := by sorry\n"
        )
        self.assertEqual(hit_tuples(src), [("sorry", 2, "ident")])

    def test_line_comment_does_not_open_block_comment(self):
        src = (
            "-- /- not a block comment: sorry\n"
            "/- real comment sorry -/ theorem live : True := by sorry\n"
        )
        self.assertEqual(hit_tuples(src), [("sorry", 2, "ident")])

    def test_char_literal_quotes_do_not_open_strings(self):
        src = (
            "def dq := '\"'\n"
            "def bs := '\\\\'\n"
            "def sq := '\\''\n"
            "theorem live : True := by sorry\n"
        )
        self.assertEqual(hit_tuples(src), [("sorry", 4, "ident")])

    def test_raw_string_backslash_does_not_hide_next_line(self):
        src = 'def raw := r"abc\\\\"\ntheorem live : True := by sorry\n'
        self.assertEqual(hit_tuples(src), [("sorry", 2, "ident")])

    def test_interpolated_strings_scan_live_code(self):
        src = (
            'def plain := s!"plain sorry admit axiom native_decide"\n'
            'def live := s!"{sorry}"\n'
            'def nested := s!"{ f!"{admit}" }"\n'
            'def expr := s!"{ (axiom_free) }"\n'
            'def inString := s!"{ "sorry" }"\n'
            'def live2 := s!"{sorry_free + sorry}"\n'
        )
        self.assertEqual(
            hit_tuples(src),
            [("sorry", 2, "ident"), ("admit", 3, "ident"), ("sorry", 6, "ident")],
        )

    def test_interpolation_nested_braces(self):
        src = 'def x := s!"{ if True then (sorry : Nat) else 0 }"\n'
        self.assertEqual(hit_tuples(src), [("sorry", 1, "ident")])

    def test_unterminated_constructs_fail_closed(self):
        cases = [
            "/- unterminated sorry",
            'def s := "unterminated sorry',
            'def r := r#"unterminated sorry',
            'def r := r"unterminated sorry',
            'def f := s!"unterminated {sorry',
            "def «unterminated sorry",
            'def f := s!"unterminated sorry',
        ]
        for src in cases:
            with self.subTest(src=src):
                r = L.scan_lean_source(src)
                self.assertTrue(r.errors, f"expected error for {src!r}")
                self.assertFalse(r.ok)

    def test_nul_byte_is_error(self):
        r = L.scan_lean_source('def x := "a"\x00sorry\n')
        self.assertTrue(any("NUL" in e for e in r.errors))
        self.assertEqual([(h.token, h.line) for h in r.hits], [("sorry", 1)])
        self.assertFalse(r.ok)

    def test_crlf_and_line_numbers(self):
        src = "theorem α : True := by sorry\r\ntheorem β : True := by\r\n  sorry\r\n"
        self.assertEqual(
            [(h.token, h.line) for h in hits_of(src)],
            [("sorry", 1), ("sorry", 3)],
        )

    def test_backtick_name_literal_component_is_flagged(self):
        self.assertEqual(hit_tuples("def n := `sorry\n"), [("sorry", 1, "ident")])
        self.assertEqual(hits_of("def n := `sorry_free\n"), [])

    def test_axioms_plural_and_print_axioms_not_flagged(self):
        src = "#print axioms Foo\n#check axioms\n-- axiom\n"
        self.assertEqual(hits_of(src), [])


class PrintAxiomsTests(unittest.TestCase):
    def test_real_lean_single_line_output(self):
        text = (ROOT / "outputs" / "real_axiom_probe.out").read_text(encoding="utf-8")
        report = L.audit_print_axioms(text)
        self.assertTrue(report.ok, report.to_json_dict())
        self.assertEqual(report.report_count, 10)
        self.assertEqual(report.violations, [])
        self.assertEqual(report.errors, [])
        self.assertEqual(report.parsed["t_trivial"], [])
        self.assertEqual(report.parsed["t_propext"], [])
        self.assertEqual(report.parsed["t_quot"], [])
        self.assertEqual(report.parsed["foo'"], [])
        self.assertEqual(report.parsed["a:b;c"], [])
        self.assertEqual(report.parsed["propext"], ["propext"])
        self.assertEqual(report.parsed["Classical.choice"], ["Classical.choice"])
        self.assertEqual(report.parsed["Quot.sound"], ["Quot.sound"])
        self.assertEqual(
            report.parsed["t_classical"],
            ["Classical.choice", "Quot.sound", "propext"],
        )
        self.assertEqual(
            report.parsed["Classical.em"],
            ["Classical.choice", "Quot.sound", "propext"],
        )
        req = [
            "t_trivial", "foo'", "«a:b;c»", "t_propext", "t_classical", "t_quot",
            "propext", "Classical.choice", "Quot.sound", "Classical.em",
        ]
        strict = L.audit_print_axioms(text, required=req, forbid_unexpected=True)
        self.assertTrue(strict.ok, strict.to_json_dict())

    def test_real_lean_wrapped_output(self):
        text = (ROOT / "outputs" / "real_axiom_wrap_probe.out").read_text(encoding="utf-8")
        report = L.audit_print_axioms(text)
        self.assertTrue(report.ok, report.to_json_dict())
        self.assertEqual(report.report_count, 2)
        long_name = (
            "t_classical_with_a_very_long_name_that_pushes_the_axiom_list_past_"
            "the_default_pretty_printer_width_limit"
        )
        self.assertEqual(
            report.parsed[long_name],
            ["Classical.choice", "Quot.sound", "propext"],
        )
        self.assertEqual(report.parsed["t_classical"], ["Classical.choice", "Quot.sound", "propext"])
        strict = L.audit_print_axioms(text, required=[long_name, "t_classical"], forbid_unexpected=True)
        self.assertTrue(strict.ok, strict.to_json_dict())

    def test_real_lean_bad_output(self):
        text = (ROOT / "outputs" / "real_kernel_bad_probe.out").read_text(encoding="utf-8")
        report = L.audit_print_axioms(text)
        self.assertFalse(report.ok)
        self.assertEqual(report.errors, [])
        self.assertEqual(report.report_count, 4)
        self.assertEqual(report.parsed["uses_myAx"], ["myAx"])
        self.assertEqual(report.parsed["uses_sorry"], ["sorryAx"])
        self.assertEqual(report.parsed["uses_admit"], ["sorryAx"])
        self.assertEqual(
            report.parsed["uses_native"],
            ["uses_native._native.native_decide.ax_1_1"],
        )
        violations = {v.decl: v.disallowed for v in report.violations}
        self.assertEqual(violations["uses_myAx"], ["myAx"])
        self.assertEqual(violations["uses_sorry"], ["sorryAx"])
        self.assertEqual(violations["uses_admit"], ["sorryAx"])
        self.assertEqual(
            violations["uses_native"],
            ["uses_native._native.native_decide.ax_1_1"],
        )

    def test_real_interp_output_flags_sorryAx(self):
        text = (ROOT / "outputs" / "real_interp_probe.out").read_text(encoding="utf-8")
        report = L.audit_print_axioms(text)
        self.assertFalse(report.ok)
        self.assertEqual(report.parsed["msgWithSorry"], ["propext", "sorryAx"])
        self.assertEqual(report.violations[0].disallowed, ["sorryAx"])

    def test_empty_axiom_variants(self):
        text = (
            "'A' does not depend on any axioms\n"
            "'B' depends on axioms: []\n"
            "'C' depends on axioms: [\n"
            "]\n"
            "'D' depends on axioms: [   ]\n"
        )
        report = L.audit_print_axioms(text)
        self.assertTrue(report.ok, report.to_json_dict())
        self.assertEqual(report.report_count, 4)
        for name in "ABCD":
            self.assertEqual(report.parsed[name], [])
        # `depends on axioms: [   ]` is an explicit empty list, not the
        # `does not depend on any axioms` sentence.
        self.assertEqual(report.none_reported, ["A"])

    def test_single_axiom_list(self):
        report = L.audit_print_axioms("'A' depends on axioms: [propext]\n")
        self.assertTrue(report.ok)
        self.assertEqual(report.parsed["A"], ["propext"])

    def test_wrapped_list_variants(self):
        text = (
            "'A' depends on axioms: [propext,\n Classical.choice,\n Quot.sound]\n"
            "'B' depends on axioms: [propext, Classical.choice,\r\n Quot.sound]\r\n"
            "'C' depends on axioms: [propext, Classical.choice, Quot.sound\n]\n"
            "\n"
            "'D' depends on axioms:\n [propext]\n"
        )
        # Note: 'D' is intentionally malformed for this parser (the '[' must be
        # on the same line as `depends on axioms:`); assert D is reported as an
        # error rather than silently accepted.
        report = L.audit_print_axioms(text)
        for name in "ABC":
            self.assertEqual(report.parsed[name], ["Classical.choice", "Quot.sound", "propext"])
        self.assertNotIn("D", report.parsed)
        self.assertTrue(any("line 8" in e or "line 9" in e for e in report.errors), report.errors)
        self.assertFalse(report.ok)
        # Without the intentionally malformed D block the three wrapped variants pass.
        good = text.split("\n\n'D'")[0]
        good_report = L.audit_print_axioms(good, required=["A", "B", "C"], forbid_unexpected=True)
        self.assertTrue(good_report.ok, good_report.to_json_dict())

    def test_primed_french_backtick_unicode_names(self):
        text = (
            "'foo'' depends on axioms: [propext]\n"
            "'foo'bar' does not depend on any axioms\n"
            "'«a:b;c»' does not depend on any axioms\n"
            "'Foo.«a'b»' depends on axioms: []\n"
            "`Backtick` depends on axioms: [propext]\n"
            "'α_thm' does not depend on any axioms\n"
        )
        report = L.audit_print_axioms(text)
        self.assertTrue(report.ok, report.to_json_dict())
        self.assertEqual(report.parsed["foo'"], ["propext"])
        self.assertEqual(report.parsed["foo'bar"], [])
        self.assertEqual(report.parsed["a:b;c"], [])
        self.assertEqual(report.parsed["Foo.a'b"], [])
        self.assertEqual(report.parsed["Backtick"], ["propext"])
        self.assertEqual(report.parsed["α_thm"], [])
        strict = L.audit_print_axioms(
            text,
            required=["foo'", "foo'bar", "a:b;c", "Foo.a'b", "Backtick", "α_thm"],
            forbid_unexpected=True,
        )
        self.assertTrue(strict.ok, strict.to_json_dict())

    def test_duplicate_union_prevents_masking(self):
        bad_then_clean = "'A' depends on axioms: [sorryAx]\n'A' does not depend on any axioms\n"
        clean_then_bad = "'A' does not depend on any axioms\n'A' depends on axioms: [sorryAx]\n"
        for text in (bad_then_clean, clean_then_bad):
            with self.subTest(text=text):
                report = L.audit_print_axioms(text)
                self.assertEqual(report.parsed["A"], ["sorryAx"])
                self.assertFalse(report.ok)
                self.assertEqual(report.violations[0].disallowed, ["sorryAx"])
        double_clean = "'A' does not depend on any axioms\n'A' depends on axioms: []\n"
        self.assertTrue(L.audit_print_axioms(double_clean).ok)

    def test_missing_required_and_unexpected(self):
        text = "'A' does not depend on any axioms\n"
        r = L.audit_print_axioms(text, required=["A", "B"])
        self.assertFalse(r.ok)
        self.assertEqual(r.missing, ["B"])
        self.assertTrue(L.audit_print_axioms(text, required=["A"], forbid_unexpected=True).ok)
        r3 = L.audit_print_axioms(
            "'A' does not depend on any axioms\n'X' does not depend on any axioms\n",
            required=["A"],
            forbid_unexpected=True,
        )
        self.assertFalse(r3.ok)
        self.assertEqual(r3.unexpected, ["X"])
        # Raw or canonical quoted required names both normalize.
        self.assertTrue(L.audit_print_axioms("'«a:b;c»' does not depend on any axioms\n",
                                             required=["a:b;c"]).ok)
        self.assertTrue(L.audit_print_axioms("'«a:b;c»' does not depend on any axioms\n",
                                             required=["«a:b;c»"]).ok)

    def test_disallowed_axiom_names(self):
        bad_names = [
            "sorryAx",
            "Lean.ofReduceBool",
            "Lean.ofReduceNat",
            "Lean.reduceBool",
            "Lean.reduceNat",
            "Lean.trustCompiler",
            "myAxiom",
            "uses_native._native.native_decide.ax_1_1",
        ]
        for bad in bad_names:
            with self.subTest(bad=bad):
                report = L.audit_print_axioms(
                    f"'T' depends on axioms: [propext, {bad}]\n"
                )
                self.assertFalse(report.ok)
                self.assertEqual(len(report.violations), 1)
                self.assertEqual(report.violations[0].disallowed, [bad])

    def test_malformed_fails_closed(self):
        cases = [
            "'A' depends on axioms: [propext, sorryAx\n",
            "'A' depends on axioms: [propext] trailing\n",
            "'A' depends on axioms: [propext,\n sorryAx] junk\n",
            "'A' depends on axioms: [propext,, Quot.sound]\n",
            "depends on axioms: [propext]\n",
            "'A' does not depend on any axioms extra\n",
            "'A' depends on axioms: propext\n",
        ]
        for text in cases:
            with self.subTest(text=text):
                report = L.audit_print_axioms(text)
                self.assertFalse(report.ok, report.to_json_dict())
                self.assertTrue(report.errors, report.to_json_dict())

    def test_no_final_newline_ok(self):
        report = L.audit_print_axioms("'A' depends on axioms: [propext]")
        self.assertTrue(report.ok, report.to_json_dict())
        self.assertEqual(report.parsed, {"A": ["propext"]})

    def test_empty_output_and_noise(self):
        empty = L.audit_print_axioms("")
        self.assertFalse(empty.ok)
        self.assertEqual(empty.report_count, 0)
        self.assertTrue(any("no #print axioms reports" in e for e in empty.errors))
        self.assertTrue(L.audit_print_axioms("", require_nonempty=False).ok)
        noise = (
            "fixtures/x.lean:1:0: warning: declaration uses `sorry`\n"
            "some info line\n"
            "'ok' does not depend on any axioms\n"
            "fixtures/x.lean:9:0: info: done\n"
        )
        report = L.audit_print_axioms(noise)
        self.assertTrue(report.ok, report.to_json_dict())
        self.assertEqual(report.parsed, {"ok": []})

    def test_allowed_override(self):
        text = "'A' depends on axioms: [myAx]\n"
        self.assertFalse(L.audit_print_axioms(text).ok)
        self.assertTrue(L.audit_print_axioms(text, allowed={"myAx"}).ok)

    def test_ansi_and_bom_stripped(self):
        text = "\ufeff\x1b[32m'A' does not depend on any axioms\x1b[0m\n"
        report = L.audit_print_axioms(text)
        self.assertTrue(report.ok, report.to_json_dict())
        self.assertEqual(report.parsed, {"A": []})


class AxiomSetTests(unittest.TestCase):
    def test_parse_braces(self):
        self.assertEqual(
            L.parse_axiom_set("{propext, Classical.choice, Quot.sound}"),
            L.ALLOWED_AXIOMS,
        )

    def test_parse_wrapped_and_brackets(self):
        self.assertEqual(
            L.parse_axiom_set("{\n propext,\n Classical.choice,\n Quot.sound\n}"),
            L.ALLOWED_AXIOMS,
        )
        self.assertEqual(L.parse_axiom_set("[propext]"), frozenset({"propext"}))
        self.assertEqual(L.parse_axiom_set("propext, Quot.sound"),
                         frozenset({"propext", "Quot.sound"}))

    def test_empty_sets(self):
        for text in ("[]", "{}", "", "   \n", "[\n]"):
            with self.subTest(text=text):
                self.assertEqual(L.parse_axiom_set(text), frozenset())

    def test_bad_sets_raise(self):
        for text in (
            "{propext,, Quot.sound}",
            "{propext, Classical choice}",
            "{propext, Quot.sound",
            "propext, Quot.sound}",
            ",",
        ):
            with self.subTest(text=text):
                with self.assertRaises(ValueError):
                    L.parse_axiom_set(text)


class FixtureFileTests(unittest.TestCase):
    def test_clean_real_lean_fixture_scans_clean(self):
        r = L.scan_lean_file(ROOT / "fixtures" / "clean_lexical_source.lean")
        self.assertTrue(r.ok, r.to_json_dict())
        self.assertEqual(r.hits, [])
        self.assertEqual(r.errors, [])

    def test_real_lexical_probe_conservative_french_hit(self):
        path = ROOT / "fixtures" / "real_lexical_probe.lean"
        r = L.scan_lean_file(path)
        self.assertEqual(
            [(h.token, h.form) for h in r.hits],
            [("sorry", "french_ident"), ("sorry", "french_ident")],
        )
        text = path.read_text(encoding="utf-8")
        expected_lines = [
            i for i, line in enumerate(text.splitlines(), 1) if "«sorry»" in line
        ]
        self.assertEqual([h.line for h in r.hits], expected_lines)

    def test_real_kernel_bad_fixture_hits(self):
        r = L.scan_lean_file(ROOT / "fixtures" / "real_kernel_bad_probe.lean")
        self.assertEqual(
            [(h.token, h.line) for h in r.hits],
            [("axiom", 2), ("sorry", 6), ("admit", 8), ("native_decide", 10)],
        )

    def test_real_interp_fixture_hits(self):
        path = ROOT / "fixtures" / "real_interp_probe.lean"
        r = L.scan_lean_file(path)
        self.assertEqual([(h.token, h.line) for h in r.hits], [("sorry", 2)])
        line2 = path.read_text(encoding="utf-8").splitlines()[1]
        self.assertEqual(r.hits[0].col, line2.index("sorry") + 1)

    def test_raw_string_quote_fixture_clean(self):
        r = L.scan_lean_file(ROOT / "fixtures" / "raw_string_embedded_quote.lean")
        self.assertTrue(r.ok, r.to_json_dict())
        self.assertEqual(r.hits, [])

    def test_raw_string_backslash_fixture_hits(self):
        r = L.scan_lean_file(ROOT / "fixtures" / "raw_string_backslash_then_sorry.lean")
        self.assertEqual([(h.token, h.line) for h in r.hits], [("sorry", 3)])

    def test_char_quote_fixture_hits(self):
        r = L.scan_lean_file(ROOT / "fixtures" / "char_quote_then_sorry.lean")
        self.assertEqual([(h.token, h.line) for h in r.hits], [("sorry", 3)])

    def test_french_sorry_fixture_hits(self):
        r = L.scan_lean_file(ROOT / "fixtures" / "real_french_sorry_probe.lean")
        self.assertEqual([(h.token, h.form) for h in r.hits], [("sorry", "french_ident")])
        self.assertEqual(r.hits[0].line, 2)

    def test_missing_file_read_error(self):
        r = L.scan_lean_file(ROOT / "fixtures" / "does_not_exist_w22.lean")
        self.assertFalse(r.ok)
        self.assertTrue(r.errors)
        self.assertIn("read error", r.errors[0])


if __name__ == "__main__":
    unittest.main(verbosity=2)
