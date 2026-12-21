# w22 — Static Lean 4 scan tokenization edge cases & `#print axioms` parsing

Agent: `lq-p6-w22` (Pod 6 verifier). Scope: read-only inspection of the
repository and shared `checks/verify_lower_and_quantum.py`; all writes confined
to this directory. No subagents, no git, no installs, no GPU.

## Status (PASS/FAIL)

- **Prototype `lean_static_scan.py` + tests: PASS.** 49/49 tests in
  `outputs/unittest.log`; real Lean 4.32.2 probes in `outputs/lean_runs.log`.
- **Real Lean probe behavior confirmed:** nested comments, doc/module comments,
  normal/raw strings, char literals, unicode/primed/French-quoted identifiers,
  interpolated strings, and wrapped `#print axioms` output were all compiled
  with `/opt/homebrew/bin/lean` (Lean 4.32.2). Fixtures marked "real Lean" were
  recompiled and their exit codes are recorded in `outputs/lean_runs.log`.
- **Shared verifier read-only probe: FAIL on tokenization/parser edge cases.**
  `probe_shared_verifier.py` reproduces concrete false positives and false
  negatives in the current `checks/verify_lower_and_quantum.py`; details and
  raw JSON are in `outputs/shared_verifier_probe.json`. The shared verifier was
  **not edited**.

## Concrete findings in the shared verifier (for the lead to fix)

All cases below were executed read-only against
`checks/verify_lower_and_quantum.py` via `probe_shared_verifier.py`.

### A. `strip_lean_comments_and_strings` / `lean_static_scan`

| # | Kind | Case | Shared result | Correct result / Lean evidence |
|---|---|---|---|---|
| F1 | false positive + false negative | Lean char literal `'"'` is not handled. In `fixtures/clean_lexical_source.lean` the `"` inside `'"'` opens a phantom string, then text after the next quote is scanned as code. | 4 false-positive hits at line 29: `sorry` col 31, `admit` col 37, `axiom` col 43, `native_decide` col 49. In `fixtures/char_quote_then_sorry.lean` it hides the live `sorry` on line 3 (0 hits). | Real Lean compiles clean fixture with `rc=0`; `char_quote_then_sorry.lean` gives warning `declaration uses 'sorry'` and `#print axioms` = `[sorryAx]`. Prototype: 0 hits on clean, hit `sorry` line 3 on char fixture. |
| F2 | false positive | Raw string `r#"a " sorry b"#` (`fixtures/raw_string_embedded_quote.lean`): the embedded `"` is treated as the end of a normal string, so `sorry` is reported as code. | 1 hit `sorry` line 2 col 28. | Real Lean `rc=0` (no warning). Prototype: 0 hits. |
| F3 | false negative | Raw string ending in a backslash, `r"abc\"`, followed by live code (`fixtures/raw_string_backslash_then_sorry.lean`): shared scanner treats `\"` as an escaped quote and swallows following code as if it were still inside a string. | 0 hits. | Real Lean `rc=0` with warning line 3 and `#print axioms rawThenSorry` = `[sorryAx]`. Prototype: hit `sorry` line 3. |
| F4 | false negative | Interpolated string live code `s!"value = {(sorry : Nat)}"` (`fixtures/real_interp_probe.lean`): whole interpolated literal is blanked, but `{...}` bodies are Lean code. | 0 hits. | Real Lean `rc=0`, warning `declaration uses 'sorry'`, `#print axioms msgWithSorry` = `[propext, sorryAx]`. Prototype: hit `sorry` line 2. |

The shared scanner's correct behavior was also checked: nested block comments,
identifier substrings (`sorry_free`, `my_axiom`, `SubmodHaemersAxioms`, unicode
`αsorry`/`sorryα`), and `#print axioms` plural are not flagged; all four
forbidden tokens in `fixtures/real_kernel_bad_probe.lean` are found at the same
lines as the prototype; French-quoted `«sorry»` is flagged conservatively in
both.

### B. `parse_print_axioms`

| # | Kind | Case | Shared result | Correct result |
|---|---|---|---|---|
| F5 | false negative (masking) | Duplicate reports for the same declaration. Because shared has one pass for `depends on axioms` then a second pass for `does not depend on any axioms`, **any** clean sentence overwrites a bad report regardless of order. | `'A' depends on axioms: [sorryAx]\n'A' does not depend on any axioms\n` → `{"A": []}`; even `'A' does not depend...\n'A' depends on axioms: [sorryAx]\n` → `{"A": []}`. | Must merge by set union in output order; prototype returns `{"A": ["sorryAx"]}` and rejects both. |
| F6 | false negative (mis-keyed names) | Real Lean output for primed names: `'foo'' depends on axioms: [propext]` means name `foo'`. The shared unquoted alternative matches from `foo` and consumes the closing quote as part of the name. | key `foo''` instead of `foo'`; `'foo'bar'` → key `foo'bar'`. A manifest declaring `foo'` fails with missing declaration. | Prototype keys: `foo'`, `foo'bar`. |
| F7 | false negative (mis-keyed French names) | Real Lean output `'«a:b;c»' does not depend on any axioms` (a French-quoted name). Shared keeps the French quotes in the key. | key `«a:b;c»`. Manifest declaring the actual name `a:b;c` is reported missing. | Prototype canonicalizes each dot segment by stripping `«»`: key `a:b;c`; accepting either raw or canonical form in `required`. |
| F8 | fail-open malformed list | `'A' depends on axioms: [propext, sorryAx` (unclosed), `[propext] trailing`, `[propext,, Quot.sound]`. | Unclosed → `{}` (ignored); trailing junk → accepted as `["propext"]`; double comma → silently drops empty item and returns `["Quot.sound","propext"]`. A malformed line can be hidden if another clean report for the same declaration exists (F5). | Prototype records an error and sets `ok=False` for every malformed report; list items must be nonempty, whitespace-free, bracket-free; an empty body `[]` is the only empty list accepted. |

Working shared behavior confirmed: real single-line and line-wrapped
`#print axioms` output parsed correctly, `[]` / `does not depend` yield empty
axioms, and real bad output (`myAx`, `sorryAx`, generated
`uses_native._native.native_decide.ax_1_1`) is parsed and rejected by the
whitelist.

## Recommended integration logic

`lean_static_scan.py` is self-contained (stdlib only) and can be copied into
`checks/verify_lower_and_quantum.py`, or its functions reused by the lead.
Exact constants and regexes:

```python
FORBIDDEN_TOKENS = frozenset({"sorry", "admit", "axiom", "native_decide"})
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})

# char literal (skip before treating ' as punctuation/quote)
_CHAR_LITERAL_RE = re.compile(
    r"'(?:[^'\\\n]|\\[nrt\\'\"0]|\\x[0-9a-fA-F]{2}|\\u[0-9a-fA-F]{4})'"
)

# #print axioms lines (Lean 4.32.2 prints plain report lines at column 0;
# leading spaces/tabs are tolerated). ``...`` is a defensive legacy variant.
_NAME_SQ = r"'(?:«[^»\n]*»|[^'\n]|'(?=[^\s]))*'"
_NAME_BT = r"`[^`\n]+`"
_NAME_ALT = rf"(?:{_NAME_SQ}|{_NAME_BT})"
_REPORT_NONE_RE = re.compile(
    rf"^[ \t]*(?P<name>{_NAME_ALT})[ \t]+does not depend on any axioms[ \t\r]*$"
)
_REPORT_DEPENDS_HEAD_RE = re.compile(
    rf"^[ \t]*(?P<name>{_NAME_ALT})[ \t]+depends on axioms:[ \t]*\[(?P<tail>.*)$"
)
```

### Static scan algorithm (single left-to-right pass, O(N))

1. Skip whitespace; skip `--` to end of line; skip `/-` block comments with a
   **nesting depth counter** on `/-` and `-/`. This covers doc comments `/--`
   and module docs `/-!`. An unterminated comment is an error (fail closed).
2. Skip normal `"..."` literals handling `\\` escapes; skip raw strings
   `r"..."`, `r#"..."#`, `r##"..."##` (no escapes, no interpolation: closes at
   the first `"` followed by the matching `#` run); skip char literals using
   `_CHAR_LITERAL_RE` **before** treating `"` or `'` as a delimiter.
3. Interpolated strings: if an identifier token ends in `!` and is immediately
   followed by `"` (`s!"..."`, `m!"..."`, `f!"..."`, `println!"..."`), skip
   plain literal text (honoring backslash escapes) but recursively scan every
   `{...}` body as live code, tracking nested braces, nested strings/comments,
   and nested interpolations. Lean confirms `s!"{sorry}"` produces `sorryAx`.
4. Identifiers are maximal-munch:
   - ASCII: start `[A-Za-z_]`, continuation `[A-Za-z0-9_'?!]`.
   - Unicode: start `_` or a Unicode letter (`unicodedata.category(c)[0] == 'L'`),
     continuation letters/numbers/marks plus `_ ' ! ?`.
   - French-quoted identifiers `«...»` are one atomic component, decoded by
     stripping `«»`.
5. Flag a token iff its **entire decoded identifier text equals** one of
   `FORBIDDEN_TOKENS`. Thus:
   - `sorry_free`, `my_axiom`, `admissible`, `native_decide_helper`,
     `SubmodHaemersAxioms`, `axioms`, `sorryAx`, `sorry'`, `αsorry`, `sorryα`
     are **not** flagged; a standalone `sorry`/`admit`/`axiom`/`native_decide`
     is flagged.
   - Dot is a token separator, so a component such as `Foo.sorry` is flagged
     (matching `verify_axioms.sh`'s `checkNameForbidden` component policy);
     `Foo.sorry_free` is not.
   - `#print axioms Foo` has the plural identifier `axioms`, not `axiom`, so it
     is not a static hit. An `axiom Foo : P` declaration is a static hit.
     References to an already-declared axiom constant (e.g. `exact myAx`) have
     no keyword and are caught by the kernel `#print axioms` list check below.
   - `«sorry»` / `` `sorry `` are conservatively flagged (they denote the name
     `sorry`, although Lean does not treat `«sorry»` as the sorry term itself);
     keep this fail-closed behavior, since the kernel audit is authoritative.
6. Unterminated comments/strings/raw strings/French identifiers/interpolations
   and NUL bytes produce errors ⇒ `ok=False`.

### `#print axioms` parser algorithm

1. Strip ANSI escapes, normalize CRLF/CR to LF, drop a leading BOM. Split lines.
2. For each line: match `_REPORT_NONE_RE` or `_REPORT_DEPENDS_HEAD_RE`.
   - **none**: record canonical name with empty axiom set; never clear an
     existing set.
   - **depends**: take `tail` after `[`; if it contains `]`, require only
     whitespace after it; otherwise accumulate subsequent lines until the first
     `]`, again requiring only whitespace after it. An EOF before `]` is an
     error. Join accumulated body with newlines and split on commas.
3. Axiom list validation: empty body `[]` / `[   ]` → empty set (allowed).
   Otherwise each comma item must be nonempty after `.strip()`, contain no
   whitespace and no `[`/`]`; nonempty items are exact axiom names. Do **not**
   normalize or whitelist via substring: the subset check is
   `set(axioms) - ALLOWED_AXIOMS == empty`. This rejects `sorryAx`,
   `Lean.ofReduceBool`, `Lean.ofReduceNat`, `Lean.reduceBool`,
   `Lean.trustCompiler`, custom axioms, and compiler-generated names such as
   `uses_native._native.native_decide.ax_1_1`.
4. Canonical declaration name: remove outer single/backtick quotes; split on
   dots outside French quotes; strip `«»` from each segment; rejoin with `.`.
   Examples: `'foo''` → `foo'`; `'«a:b;c»'` → `a:b;c`; `'Foo.«a'b»'` →
   `Foo.a'b`; unicode names pass through unchanged.
5. Merge duplicate reports by **union** (`dict.setdefault(name, set()).update(...)`)
   regardless of output order; a later clean report can never erase an earlier
   unauthorized axiom. Both `depends` and `does not depend` are processed in one
   pass.
6. Fail closed: any line containing `depends on axioms` or `does not depend on
   any axioms` that is not consumed by a complete report is an error; every
   `required` declaration must appear; optionally reject unexpected
   declarations; empty output fails unless explicitly permitted.
7. `parse_axiom_set(text)` parses `{propext, Classical.choice, Quot.sound}` /
   `[propext]` / bare comma lists, including newlines and empty `[]`/`{}`.

`audit_print_axioms` returns `ok`, `parsed`, `violations`, `errors`, `missing`,
`unexpected`, `report_count`; CLI exits 0 only on `ok`.

## Test and probe evidence

Commands (all Python uses the locked interpreter and `-B -W error`; all had
`CUDA_VISIBLE_DEVICES=""`):

```bash
# from this directory
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  test_lean_static_scan.py
# -> Ran 49 tests in 0.008s; OK (outputs/unittest.log)

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  probe_shared_verifier.py
# -> outputs/shared_verifier_probe.json / .log

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  lean_static_scan.py scan fixtures/clean_lexical_source.lean               # rc 0
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  lean_static_scan.py scan fixtures/real_kernel_bad_probe.lean              # rc 1, 4 hits
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  lean_static_scan.py scan fixtures/real_interp_probe.lean                  # rc 1, sorry line 2
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  lean_static_scan.py print-axioms outputs/real_axiom_probe.out             # rc 0, 10 reports
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  lean_static_scan.py print-axioms outputs/real_axiom_wrap_probe.out        # rc 0, 2 reports
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  lean_static_scan.py print-axioms outputs/real_kernel_bad_probe.out        # rc 1, 4 violations
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  lean_static_scan.py print-axioms outputs/real_interp_probe.out            # rc 1, sorryAx
```

Raw Lean probes were compiled directly with the local `lean` (4.32.2), all
without writing `.olean`/`.ilean` files; exit codes and full stdout/stderr are
in `outputs/lean_runs.log`. Highlights:

- `clean_lexical_source.lean` rc 0, no warnings/hits.
- `real_axiom_probe.lean` rc 0; outputs include `'foo''` (name `foo'`),
  `'«a:b;c»'`, `'propext' depends on axioms: [propext]`, and
  `'Classical.em'` with all three allowed axioms.
- `real_axiom_wrap_probe.lean` rc 0; real Lean wraps the axiom list after
  commas into three lines with a leading space on continuations.
- `real_kernel_bad_probe.lean` rc 0 with `sorry` warnings; `#print axioms`
  reports `[myAx]`, `[sorryAx]`, `[sorryAx]`,
  `[uses_native._native.native_decide.ax_1_1]`.
- `real_interp_probe.lean` rc 0 with warning; `[propext, sorryAx]`.
- `raw_string_backslash_then_sorry.lean` and `char_quote_then_sorry.lean`: rc 0
  with `sorry` warning and `[sorryAx]`.
- `raw_string_embedded_quote.lean`: rc 0, no warning (the word `sorry` is raw
  string content).
- `real_lexical_probe.lean`: rc 0; the only scanner hits are the two
  conservative `«sorry»` occurrences (definition line 18 and `#check` line 33);
  all substring/unicode/comment/string probes have no hits.

## Files

| File | Purpose |
|---|---|
| `lean_static_scan.py` | Prototype comment/string-aware Lean scanner, `#print axioms` parser/auditor, `parse_axiom_set`, CLI (`scan`, `print-axioms`) |
| `test_lean_static_scan.py` | 49 deterministic `unittest` tests |
| `probe_shared_verifier.py` | Read-only probe of the shared verifier's scanner/parser; writes JSON report |
| `fixtures/clean_lexical_source.lean` | Real-Lean-verified clean fixture |
| `fixtures/real_axiom_probe.lean`, `fixtures/real_axiom_wrap_probe.lean` | Real Lean `#print axioms` format/wrapping probes |
| `fixtures/real_kernel_bad_probe.lean` | Real Lean `#print axioms` bad-axiom probe |
| `fixtures/real_interp_probe.lean` | Real Lean interpolated-string live `sorry` probe |
| `fixtures/raw_string_embedded_quote.lean`, `fixtures/raw_string_backslash_then_sorry.lean`, `fixtures/char_quote_then_sorry.lean` | Real Lean raw-string/char-literal framing probes |
| `fixtures/real_lexical_probe.lean`, `fixtures/real_french_sorry_probe.lean` | Real Lean identifier/French-quote probes |
| `outputs/unittest.log` | Test result (`Ran 49 tests ... OK`) |
| `outputs/lean_runs.log` + `outputs/real_*.out/.err` | Captured real Lean runs |
| `outputs/cli_evidence.log` | Prototype CLI runs with exit codes |
| `outputs/shared_verifier_probe.json` / `.log` | Shared verifier edge-case evidence |
| `submission.json` | Structured handoff |

## Limitations

- The static scanner is a lexical scan, not a Lean parser; `verify_axioms.sh`'s
  Lean-parser Stage 1 audit remains stronger where available. The kernel
  `#print axioms` check is authoritative for proof dependencies.
- Interpolated-string detection uses the Lean convention `ident!"..."`; exotic
  user-defined interpolator syntaxes not matching that form are not treated as
  code. `«sorry»` is intentionally conservative (flagged) even though the
  French-quoted identifier is not the `sorry` term.
- `#print axioms` parsing is line-oriented and expects report lines beginning
  at column 0 after optional spaces/tabs (as real Lean 4.32.2 CLI emits). Lines
  with a prefixed `file:line: info:` wrapper are rejected as malformed rather
  than silently skipped; strip such known prefixes before calling if needed.
- No upper-bound/Bucket 1–37 claims are made here; this is verifier tooling
  only.
