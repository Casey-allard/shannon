#!/usr/bin/env python3
"""Verify LaTeX syntax, references, Lean cross-references, and exact numeric bounds in paper/main.tex."""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

PAPER_DIR = Path(__file__).resolve().parent
MAIN_TEX = PAPER_DIR / "main.tex"
REFS_BIB = PAPER_DIR / "refs.bib"
SHANNON_DIR = PAPER_DIR.parent / "ShannonC7"

PENDING_MODULES = [
    "Pow8Lower.lean",
    "Pow9Lower.lean",
    "Pow20Lower.lean",
    "NonPerronBarrier.lean",
    "ComplementDuality.lean",
    "HigherOrderPartitionRank.lean",
    "SheafAndSFTBarriers.lean",
    "ConicSubmultCollapse.lean",
    "Pow15to19Lower.lean",
    "ContinuousTorusAndCatalytic.lean",
]


def strip_verbatim_and_comments(tex: str) -> str:
    """Remove verbatim blocks and unescaped % comments while preserving line structure."""
    tex_no_verb = re.sub(r"\\begin\{verbatim\}.*?\\end\{verbatim\}", "", tex, flags=re.DOTALL)
    out_lines = []
    for line in tex_no_verb.splitlines():
        i = 0
        res = []
        while i < len(line):
            ch = line[i]
            if ch == "\\" and i + 1 < len(line):
                res.append(line[i : i + 2])
                i += 2
                continue
            if ch == "%":
                break
            res.append(ch)
            i += 1
        out_lines.append("".join(res))
    return "\n".join(out_lines)


def check_braces_and_envs(clean_tex: str) -> list[str]:
    errors: list[str] = []

    # Check balanced {} outside escaped \{ and \}
    depth = 0
    line_no = 1
    i = 0
    while i < len(clean_tex):
        ch = clean_tex[i]
        if ch == "\n":
            line_no += 1
        elif ch == "\\" and i + 1 < len(clean_tex):
            i += 2
            continue
        elif ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth < 0:
                errors.append(f"Unmatched '}}' near line {line_no}")
                depth = 0
        i += 1
    if depth != 0:
        errors.append(f"Unclosed '{{' count at EOF: {depth}")

    # Check \begin{env}...\end{env}
    stack: list[tuple[str, int]] = []
    for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", clean_tex):
        kind, env = m.group(1), m.group(2)
        ln = clean_tex.count("\n", 0, m.start()) + 1
        if kind == "begin":
            stack.append((env, ln))
        else:
            if not stack:
                errors.append(f"Unexpected \\end{{{env}}} at line {ln}")
            else:
                top_env, top_ln = stack.pop()
                if top_env != env:
                    errors.append(
                        f"Mismatched environment: \\begin{{{top_env}}} (line {top_ln}) closed by \\end{{{env}}} (line {ln})"
                    )
    for env, ln in stack:
        errors.append(f"Unclosed \\begin{{{env}}} from line {ln}")

    # Check math delimiters: \[, \], \(, \), $$, $
    if clean_tex.count(r"\[") != clean_tex.count(r"\]"):
        errors.append(f"Mismatched \\[ ({clean_tex.count(r'\[')}) vs \\] ({clean_tex.count(r'\]')})")
    if clean_tex.count(r"\(") != clean_tex.count(r"\)"):
        errors.append(f"Mismatched \\( ({clean_tex.count(r'\(')}) vs \\) ({clean_tex.count(r'\)')})")

    # Count unescaped $ and $$
    i = 0
    single_dollar = 0
    double_dollar = 0
    while i < len(clean_tex):
        if clean_tex[i] == "\\" and i + 1 < len(clean_tex):
            i += 2
            continue
        if clean_tex[i] == "$":
            if i + 1 < len(clean_tex) and clean_tex[i + 1] == "$":
                double_dollar += 1
                i += 2
                continue
            single_dollar += 1
        i += 1
    if single_dollar % 2 != 0:
        errors.append(f"Odd number of single '$' delimiters: {single_dollar}")
    if double_dollar % 2 != 0:
        errors.append(f"Odd number of '$$' delimiters: {double_dollar}")

    return errors


def check_refs_and_cites(clean_tex: str, bib_text: str) -> tuple[list[str], list[str]]:
    errors: list[str] = []
    warnings: list[str] = []

    labels = set(re.findall(r"\\label\{([^}]+)\}", clean_tex))
    refs = re.findall(r"\\(?:eq)?ref\{([^}]+)\}", clean_tex)
    for r in refs:
        if r not in labels:
            errors.append(f"Unresolved \\ref/\\eqref: {r}")

    bib_keys = set(re.findall(r"@\w+\s*\{\s*([^,\s]+)\s*,", bib_text))
    cited_keys: set[str] = set()
    for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", clean_tex):
        for k in m.group(1).split(","):
            key = k.strip()
            if key:
                cited_keys.add(key)
                if key not in bib_keys:
                    errors.append(f"Unresolved \\cite key: {key}")

    unused_bib = sorted(bib_keys - cited_keys)
    if unused_bib:
        warnings.append(f"Unused BibTeX entries: {', '.join(unused_bib)}")

    unused_labels = sorted(labels - set(refs))
    if unused_labels:
        warnings.append(f"Unreferenced \\label entries (informational): {', '.join(unused_labels)}")

    return errors, warnings


def extract_lean_decls(lean_path: Path) -> set[str]:
    text = lean_path.read_text(encoding="utf-8")
    decls = set()
    pattern = re.compile(
        r"^(?:private\s+|protected\s+|noncomputable\s+)*(?:theorem|lemma|def|abbrev|structure|inductive)\s+([A-Za-z0-9_']+(?:\.[A-Za-z0-9_']+)*)(?:\.\{[^}]*\})?",
        re.MULTILINE,
    )
    for m in pattern.finditer(text):
        decls.add(m.group(1))
    return decls


def check_lean_xref_table(clean_tex: str) -> tuple[list[str], int]:
    errors: list[str] = []
    m = re.search(
        r"\\label\{tab:lean-xref\}.*?\\endhead(.*?)\\end\{longtable\}",
        clean_tex,
        flags=re.DOTALL,
    )
    if not m:
        return ["Could not locate tab:lean-xref longtable body in main.tex"], 0

    body = m.group(1)
    rows = [r.strip() for r in re.split(r"\\\\", body) if "&" in r]
    checked_count = 0
    decl_cache: dict[str, set[str]] = {}

    for row in rows:
        cols = [c.strip() for c in re.split(r"(?<!\\)&", row)]
        if len(cols) < 3:
            continue
        mod_m = re.search(r"\\texttt\{([^}]+\.lean)\}", cols[1])
        if not mod_m:
            errors.append(f"Cross-ref row missing .lean module in column 2: {row}")
            continue
        mod_name = mod_m.group(1).replace(r"\_", "_")
        lean_path = SHANNON_DIR / mod_name
        if not lean_path.exists():
            errors.append(f"Referenced Lean module missing on disk: {lean_path}")
            continue
        if mod_name not in decl_cache:
            decl_cache[mod_name] = extract_lean_decls(lean_path)

        decls_in_col = re.findall(r"\\leanid\{([^}]+)\}", cols[2])
        if not decls_in_col:
            errors.append(f"Cross-ref row missing \\leanid declarations: {row}")
            continue
        for d in decls_in_col:
            decl = d.replace(r"\_", "_")
            checked_count += 1
            if decl not in decl_cache[mod_name]:
                # Allow namespaced declarations inside ShannonC7.<subns> if written qualified or suffix
                if not any(x == decl or x.endswith("." + decl) for x in decl_cache[mod_name]):
                    errors.append(f"Missing Lean declaration '{decl}' in {mod_name}")

    return errors, checked_count


def check_numeric_consistency(clean_tex: str) -> tuple[list[str], int]:
    errors: list[str] = []
    checks = 0

    def assert_lean_const(lean_file: str, def_name: str, expected_val: str) -> None:
        nonlocal checks
        checks += 1
        path = SHANNON_DIR / lean_file
        if not path.exists():
            errors.append(f"Missing Lean file for numeric check: {lean_file}")
            return
        text = path.read_text(encoding="utf-8")
        pat = re.compile(rf"def\s+{re.escape(def_name)}\s*:\s*ℕ\s*:=\s*{re.escape(expected_val)}\b")
        if not pat.search(text):
            errors.append(f"Lean file {lean_file} does not define {def_name} := {expected_val}")
        if expected_val not in clean_tex:
            errors.append(f"main.tex is missing exact constant {expected_val} ({def_name})")

    assert_lean_const("W2BLower.lean", "c7_lower_num_w2b", "3258838151461088")
    assert_lean_const("W2BLower.lean", "c7_lower_den_w2b", "1000000000000000")
    assert_lean_const("ParityPeakLower.lean", "c7_lower_num_parity_peak", "3258838085571675")
    assert_lean_const("TandonLower.lean", "c7_lower_num_m1", "3258835618853760")
    assert_lean_const("PortfolioLower.lean", "c7_portfolio_num", "3258827798879807")
    assert_lean_const("FrontierLower.lean", "c7_lower_num", "3258822357711717")
    assert_lean_const("ComplementLower.lean", "c7_compl_lower_num", "2036699207167477")

    # Check rational upper bound in CubicBounds.lean and main.tex
    checks += 1
    cubic_text = (SHANNON_DIR / "CubicBounds.lean").read_text(encoding="utf-8")
    if "3317667207395" not in cubic_text or "3317667207395" not in clean_tex:
        errors.append("Rational upper bound numerator 3317667207395 mismatch between CubicBounds.lean and main.tex")

    # Check key finite-power integer bounds (supporting LaTeX {,} thousands separators)
    clean_tex_no_commas = clean_tex.replace("{,}", "")
    finite_checks = [
        ("SmallPowers.lean", r"indepNum\s*=\s*3\b", "3"),
        ("SmallPowers.lean", r"indepNum\s*=\s*10\b", "10"),
        ("AlphaC7Cube.lean", r"indepNum\s*=\s*33\b", "33"),
        ("SmallPowers.lean", r"108\s*≤", "108"),
        ("AlphaC7Quad.lean", r"indepNum\s*≤\s*114\b", "114"),
        ("SmallPowers.lean", r"367\s*≤", "367"),
        ("AlphaC7Quad.lean", r"indepNum\s*≤\s*399\b", "399"),
        ("Pow6Lower.lean", r"1109\s*≤", "1109"),
        ("Pow8Lower.lean", r"12119\s*≤", "12119"),
        ("Pow9Lower.lean", r"39652\s*≤", "39652"),
        ("ValidTuple.lean", r"134753\s*≤", "134753"),
        ("Pow20Lower.lean", r"134753\s*≤", "134753"),
        ("Pow15to19Lower.lean", r"49496279\s*≤", "49496279"),
        ("Pow15to19Lower.lean", r"150928469\s*≤", "150928469"),
        ("Pow15to19Lower.lean", r"499837158\s*≤", "499837158"),
        ("Pow15to19Lower.lean", r"1638223423\s*≤", "1638223423"),
        ("Pow15to19Lower.lean", r"5352795852\s*≤", "5352795852"),
        ("Pow15to19Lower.lean", r"23\s*≤", "23"),
        ("ContinuousTorusAndCatalytic.lean", r"indepNum\s*=\s*14\b", "14"),
        ("ContinuousTorusAndCatalytic.lean", r"13\s*≤", "13"),
        ("ContinuousTorusAndCatalytic.lean", r"73\s*≤", "73"),
        ("Pow20Lower.lean", r"18184254657\s*≤", "18184254657"),
        ("ComplementLower.lean", r"35\s*≤", "35"),
    ]
    for fname, lean_pat, tex_tok in finite_checks:
        checks += 1
        ftext = (SHANNON_DIR / fname).read_text(encoding="utf-8")
        if not re.search(lean_pat, ftext):
            errors.append(f"Pattern {lean_pat} not found in {fname}")
        if tex_tok not in clean_tex_no_commas:
            errors.append(f"Token {tex_tok} not found in main.tex")

    return errors, checks


def main() -> int:
    if not MAIN_TEX.exists() or not REFS_BIB.exists():
        print("ERROR: main.tex or refs.bib missing", file=sys.stderr)
        return 1

    raw_tex = MAIN_TEX.read_text(encoding="utf-8")
    bib_text = REFS_BIB.read_text(encoding="utf-8")
    clean_tex = strip_verbatim_and_comments(raw_tex)

    all_errors: list[str] = []
    all_warnings: list[str] = []

    all_errors.extend(check_braces_and_envs(clean_tex))
    ref_errs, ref_warns = check_refs_and_cites(clean_tex, bib_text)
    all_errors.extend(ref_errs)
    all_warnings.extend(ref_warns)

    xref_errs, n_decls = check_lean_xref_table(clean_tex)
    all_errors.extend(xref_errs)

    num_errs, n_nums = check_numeric_consistency(clean_tex)
    all_errors.extend(num_errs)

    present_pending = [m for m in PENDING_MODULES if (SHANNON_DIR / m).exists()]
    missing_pending = [m for m in PENDING_MODULES if not (SHANNON_DIR / m).exists()]

    print(f"[verify_paper] Lean cross-ref declarations verified: {n_decls}")
    print(f"[verify_paper] Exact numeric consistency checks:     {n_nums}")
    print(f"[verify_paper] Concurrent Track A-1/A-2 modules present: {len(present_pending)}/{len(PENDING_MODULES)} ({present_pending})")
    if missing_pending:
        print(f"[verify_paper] Pending modules not yet on disk:        {', '.join(missing_pending)}")

    for w in all_warnings:
        print(f"[verify_paper] WARNING: {w}")

    if all_errors:
        for e in all_errors:
            print(f"[verify_paper] ERROR: {e}", file=sys.stderr)
        return 1

    print("[verify_paper] ALL CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
