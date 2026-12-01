#!/usr/bin/env python3
"""Verify LaTeX syntax, references, jargon hygiene, Lean cross-references, and exact arithmetic in main.tex."""

from __future__ import annotations

import re
import sys
from pathlib import Path

PAPER_DIR = Path(__file__).resolve().parent
MAIN_TEX = PAPER_DIR / "main.tex"
REFS_BIB = PAPER_DIR / "refs.bib"
SHANNON_DIR = PAPER_DIR.parent / "ShannonC7"


def strip_verbatim_and_comments(tex: str) -> str:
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

    if clean_tex.count(r"\[") != clean_tex.count(r"\]"):
        errors.append(f"Mismatched \\[ vs \\]")
    if clean_tex.count(r"\(") != clean_tex.count(r"\)"):
        errors.append(f"Mismatched \\( vs \\)")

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
    return errors, warnings


def check_jargon(clean_tex: str) -> list[str]:
    """Ensure zero internal project jargon appears outside \\leanid{...} / \\texttt{...}."""
    stripped = re.sub(r"\\(?:leanid|texttt|url)\{[^}]+\}", "", clean_tex)
    banned = [
        r"\bWave\s*\d+",
        r"\bSprint\s*\d+",
        r"\bMilestone\b",
        r"\bW2-?B\b",
        r"\bExact\s+Attack\b",
        r"\bEpistemic\s+Stratification\b",
        r"\bUniversal\s+Wall\b",
        r"\bbreakthrough\b",
    ]
    errors = []
    for pat in banned:
        for m in re.finditer(pat, stripped, flags=re.IGNORECASE):
            ln = stripped.count("\n", 0, m.start()) + 1
            errors.append(f"Banned internal jargon '{m.group(0)}' in prose near line {ln}")
    return errors


def extract_lean_decls(lean_path: Path) -> set[str]:
    text = lean_path.read_text(encoding="utf-8")
    decls = set()
    pattern = re.compile(
        r"^(?:private\s+|protected\s+|noncomputable\s+|@\[[^\]]+\]\s+)*(?:theorem|lemma|def|abbrev|structure|inductive)\s+([A-Za-z0-9_']+(?:\.[A-Za-z0-9_']+)*)(?:\.\{[^}]*\})?",
        re.MULTILINE,
    )
    for m in pattern.finditer(text):
        decls.add(m.group(1))
    return decls


def check_lean_xref_table(clean_tex: str) -> tuple[list[str], int]:
    errors: list[str] = []
    m = re.search(
        r"\\label\{tab:lean-xref\}.*?\\midrule(.*?)\\bottomrule",
        clean_tex,
        flags=re.DOTALL,
    )
    if not m:
        return ["Could not locate tab:lean-xref body in main.tex"], 0

    body = m.group(1)
    rows = [r.strip() for r in re.split(r"\\\\", body) if "&" in r]
    checked_count = 0
    decl_cache: dict[str, set[str]] = {}

    for row in rows:
        cols = [c.strip() for c in re.split(r"(?<!\\)&", row)]
        if len(cols) < 3:
            continue
        mods = [x.replace(r"\_", "_") for x in re.findall(r"\\(?:leanid|texttt)\{([^}]+\.lean)\}", cols[1])]
        if not mods:
            errors.append(f"Cross-ref row missing .lean module in col 2: {row}")
            continue
        union_decls: set[str] = set()
        for mod_name in mods:
            lean_path = SHANNON_DIR / mod_name
            if not lean_path.exists():
                errors.append(f"Referenced Lean module missing: {lean_path}")
                continue
            if mod_name not in decl_cache:
                decl_cache[mod_name] = extract_lean_decls(lean_path)
            union_decls |= decl_cache[mod_name]

        decls_in_col = re.findall(r"\\leanid\{([^}]+)\}", cols[2])
        if not decls_in_col:
            errors.append(f"Cross-ref row missing \\leanid declarations: {row}")
            continue
        for d in decls_in_col:
            decl = d.replace(r"\_", "_")
            checked_count += 1
            if decl not in union_decls and not any(x == decl or x.endswith("." + decl) for x in union_decls):
                errors.append(f"Missing Lean declaration '{decl}' in {mods}")

    return errors, checked_count


def check_numeric_consistency(clean_tex: str) -> tuple[list[str], int]:
    errors: list[str] = []
    checks = 0
    clean_tex_no_commas = clean_tex.replace("{,}", "")
    clean_tex_no_align = re.sub(r"\\\\|&\\phantom\{[^}]*\}", "", clean_tex_no_commas)
    clean_tex_nospace = re.sub(r"\s+", "", clean_tex_no_align)

    def assert_lean_const(lean_file: str, def_name: str, expected_val: str) -> None:
        nonlocal checks
        checks += 1
        text = (SHANNON_DIR / lean_file).read_text(encoding="utf-8")
        pat = re.compile(rf"def\s+{re.escape(def_name)}\s*:\s*ℕ\s*:=\s*(?:\n\s*)?{re.escape(expected_val)}\b")
        if not pat.search(text):
            errors.append(f"{lean_file} does not define {def_name} := {expected_val}")
        if expected_val not in clean_tex_nospace:
            errors.append(f"main.tex missing exact constant {expected_val} ({def_name})")

    m330_str = (
        "204534519950315864077743764814923743298268040096249008648405"
        "355482903681746017539356394885458234298161301772185330870417"
        "38629897743344961680103068530042136047994106118177"
    )
    assert len(m330_str) == 170
    assert_lean_const("Wave25Lower.lean", "m330Card_w25", m330_str)
    assert_lean_const("Wave25Lower.lean", "c7_lower_num_w25", "3258839180620259")
    assert_lean_const("Wave25Lower.lean", "c7_lower_den_w25", "1000000000000000")
    assert_lean_const("ComplementLower.lean", "complFrontierCard", "17773182766527676262000236813691736098131128")
    assert_lean_const("ComplementLower.lean", "c7_compl_lower_num", "2036699207167477")

    # Arbitrary-precision integer inequalities
    checks += 2
    m330 = int(m330_str)
    num_c7 = 3258839180620259
    den_c7 = 10 ** 15
    if not (num_c7 ** 330 <= (den_c7 ** 330) * m330 < (num_c7 + 1) ** 330):
        errors.append("Failed exact 330-th power sharpness inequality for m330!")
    m140 = 17773182766527676262000236813691736098131128
    num_c7c = 2036699207167477
    if not (num_c7c ** 140 <= (den_c7 ** 140) * m140):
        errors.append("Failed exact 140-th power inequality for complFrontierCard!")

    # Intermediate Wave 24/25 exact integers
    exact_tokens = [
        ("Wave25Lower.lean", "121977107319906017802671"),
        ("Wave25Lower.lean", "44507301201847525884338"),
        ("Wave25Lower.lean", "77469806118058491918333"),
        ("Wave25Lower.lean", "4255265560462820705086671369270019006148139138368531922293942365994332106951407644367"),
        ("Wave25Lower.lean", "885646908191062035599268056958891006735912014197289116700243338493432529594098383976"),
        ("Wave24Lower.lean", "5416543392"),
        ("Wave24Lower.lean", "841392805134096"),
        ("Wave24Lower.lean", "6235145752679"),
        ("Wave24Lower.lean", "833973957234294119"),
        ("Wave24Lower.lean", "112070996835280771006055"),
        ("CubicBounds.lean", "3317667207395"),
        ("Pow6Lower.lean", "1109"),
        ("Pow8Lower.lean", "12119"),
        ("Pow9Lower.lean", "39652"),
        ("Pow20Lower.lean", "134753"),
        ("Pow15to19Lower.lean", "49496279"),
        ("Pow15to19Lower.lean", "150928469"),
        ("Pow15to19Lower.lean", "499837158"),
        ("Pow15to19Lower.lean", "1638223423"),
        ("Pow15to19Lower.lean", "5352795852"),
        ("Pow20Lower.lean", "18184254657"),
    ]
    for fname, tok in exact_tokens:
        checks += 1
        ftext = (SHANNON_DIR / fname).read_text(encoding="utf-8")
        if tok not in ftext:
            errors.append(f"Token {tok} not found in {fname}")
        if tok not in clean_tex_nospace:
            errors.append(f"Token {tok} missing from main.tex")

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
    all_errors.extend(check_jargon(clean_tex))

    xref_errs, n_decls = check_lean_xref_table(clean_tex)
    all_errors.extend(xref_errs)

    num_errs, n_nums = check_numeric_consistency(clean_tex)
    all_errors.extend(num_errs)

    print(f"[verify_paper] Lean cross-ref declarations verified: {n_decls}")
    print(f"[verify_paper] Exact numeric consistency checks:     {n_nums}")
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
