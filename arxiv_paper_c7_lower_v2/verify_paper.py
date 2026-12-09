#!/usr/bin/env python3
"""Verify LaTeX syntax, references, jargon hygiene, Lean cross-references, and exact arithmetic in v2 main.tex."""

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
        errors.append(r"Mismatched \[ vs \]")
    if clean_tex.count(r"\(") != clean_tex.count(r"\)"):
        errors.append(r"Mismatched \( vs \)")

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
        r"\bStage\s*\d+",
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


def compute_champ_card_6144() -> int:
    t2a = {
        "B": [("B", "B"), ("H", "D"), ("V", "A"), ("D", "V"), ("A", "H")],
        "N": [("N", "N"), ("A", "A"), ("A", "D"), ("D", "A"), ("D", "D")],
        "A": [("A", "N"), ("N", "D")],
        "D": [("D", "N"), ("N", "A")],
        "O": [("O", "N"), ("N", "O")],
        "H": [("H", "N"), ("N", "V")],
        "V": [("V", "N"), ("N", "H")],
    }
    t3b = {
        "B": [
            ("B", "B", "B"), ("B", "H", "A"), ("N", "A", "V"), ("N", "D", "H"), ("N", "V", "D"),
            ("A", "B", "H"), ("A", "H", "N"), ("A", "H", "D"), ("D", "B", "V"), ("D", "V", "N"),
            ("D", "V", "D"), ("H", "N", "D"), ("H", "D", "N"), ("H", "D", "D"), ("V", "N", "A"),
            ("V", "A", "B"), ("V", "D", "A"),
        ],
        "N": [
            ("B", "V", "D"), ("N", "N", "N"), ("N", "V", "A"), ("A", "N", "H"), ("A", "D", "H"),
            ("A", "H", "N"), ("D", "N", "V"), ("D", "D", "H"), ("D", "H", "N"), ("H", "V", "D"),
        ],
        "A": [("N", "B", "A"), ("N", "A", "N"), ("A", "B", "B"), ("A", "A", "V"), ("A", "H", "A")],
        "D": [("N", "B", "D"), ("N", "D", "N"), ("D", "B", "B"), ("D", "A", "V"), ("D", "H", "A")],
        "O": [],
        "H": [("N", "N", "H"), ("N", "H", "N"), ("H", "N", "N"), ("H", "V", "V")],
        "V": [("N", "N", "V"), ("N", "V", "N"), ("V", "N", "N"), ("V", "V", "V")],
    }
    c4a = [
        ("B", "B", "B", "B"), ("B", "N", "V", "B"), ("B", "A", "H", "B"), ("B", "D", "V", "B"),
        ("B", "H", "N", "B"), ("B", "H", "D", "B"), ("B", "V", "A", "B"), ("N", "B", "B", "V"),
        ("N", "N", "V", "H"), ("N", "A", "V", "H"), ("N", "D", "H", "H"), ("N", "H", "N", "H"),
        ("N", "H", "A", "H"), ("N", "V", "D", "V"), ("A", "B", "B", "V"), ("A", "N", "H", "H"),
        ("A", "A", "V", "H"), ("A", "D", "H", "H"), ("A", "H", "A", "H"), ("A", "V", "N", "H"),
        ("A", "V", "D", "H"), ("D", "B", "B", "H"), ("D", "N", "V", "V"), ("D", "A", "V", "V"),
        ("D", "D", "H", "V"), ("D", "H", "N", "V"), ("D", "H", "A", "V"), ("D", "V", "D", "V"),
        ("H", "B", "B", "A"), ("H", "N", "V", "D"), ("H", "A", "H", "D"), ("H", "A", "V", "N"),
        ("H", "D", "H", "N"), ("H", "D", "V", "D"), ("H", "H", "N", "N"), ("H", "H", "N", "D"),
        ("H", "H", "A", "N"), ("H", "H", "D", "D"), ("H", "V", "A", "D"), ("H", "V", "D", "N"),
        ("V", "B", "B", "N"), ("V", "B", "B", "D"), ("V", "N", "V", "N"), ("V", "N", "V", "A"),
        ("V", "A", "H", "A"), ("V", "D", "V", "A"), ("V", "H", "D", "A"), ("V", "V", "N", "A"),
        ("V", "V", "A", "A"),
    ]
    w = {"B": 319, "N": 308, "A": 6, "D": 6, "O": 0, "H": 1, "V": 1}
    for _ in range(6):
        w = {a: sum(w[x] * w[y] for x, y in lst) for a, lst in t2a.items()}
    w = {a: sum(w[x] * w[y] * w[z] for x, y, z in lst) for a, lst in t3b.items()}
    return sum(w[a] * w[b] * w[c] * w[d] for a, b, c, d in c4a)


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

    m340_str = (
        "276335088448268767868005348700953426502293650030786711507566"
        "342556920432286756357642973823894022365756955187626012220204"
        "1256964597221122368096868201217344818783311115874485441"
    )
    assert len(m340_str) == 175
    assert_lean_const("Wave26Lower.lean", "m340Card_w26", m340_str)
    assert_lean_const("Wave26Lower.lean", "c7_lower_num_w26", "3258840066218353")
    assert_lean_const("Wave26Lower.lean", "c7_lower_den_w26", "1000000000000000")
    assert_lean_const("Stage20Records.lean", "c7_compl_lower_num_s20", "2056599295491104")
    assert_lean_const("Stage20Records.lean", "c7_compl_lower_den_s20", "1000000000000000")

    # Arbitrary-precision integer sharpness inequalities
    checks += 2
    m340 = int(m340_str)
    num_c7 = 3258840066218353
    den = 10 ** 15
    if not (num_c7 ** 340 <= (den ** 340) * m340 < (num_c7 + 1) ** 340):
        errors.append("Failed exact 340-th power sharpness inequality for m340!")

    champ6144 = compute_champ_card_6144()
    s_champ = str(champ6144)
    if len(s_champ) != 1924 or not s_champ.startswith("98095816777333077646") or not s_champ.endswith("0765245441"):
        errors.append("Unexpected champCard6144 digits/prefix/suffix!")
    num_c7c = 2056599295491104
    if not (num_c7c ** 6144 <= (den ** 6144) * champ6144 < (num_c7c + 1) ** 6144):
        errors.append("Failed exact 6144-th power sharpness inequality for champCard6144!")

    # Exact intermediate Wave26Lower, Stage20Records, Stage21Records, Stage21C2Records constants
    exact_tokens = [
        ("Wave26Lower.lean", "18184849857"),
        ("Wave26Lower.lean", "5417458344"),
        ("Wave26Lower.lean", "6682409489071"),
        ("Wave26Lower.lean", "2168581262535"),
        ("Wave26Lower.lean", "902702618694905167"),
        ("Wave26Lower.lean", "319815425606940743"),
        ("Wave26Lower.lean", "331817978848716312193"),
        ("Wave26Lower.lean", "119862784795595905616"),
        ("Wave26Lower.lean", "44469199701243452198295"),
        ("Wave26Lower.lean", "2278627390226881"),
        ("Wave26Lower.lean", "305564702669106036481"),
        ("Wave26Lower.lean", "15095006132130513456436466279"),
        ("Wave26Lower.lean", "275393380062379167515397396275745368759"),
        ("Wave26Lower.lean", "1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473"),
        ("Wave26Lower.lean", "318731932543456034936053075258510337065917412290364705017392671847041774715142750281308"),
        ("Wave25Lower.lean", "44507301201847525884338"),
        ("CubicBounds.lean", "3317667207395"),
        ("Pow6Lower.lean", "1109"),
        ("Stage21Records.lean", "12143"),
        ("Stage21C2Records.lean", "39684"),
        ("Pow20Lower.lean", "134753"),
        ("Pow15to19Lower.lean", "49496279"),
        ("Pow15to19Lower.lean", "150928469"),
        ("Pow15to19Lower.lean", "499837158"),
        ("Stage21C2Records.lean", "1643048719"),
        ("Stage21C2Records.lean", "5359696580"),
        ("Stage20Records.lean", "319"),
        ("Stage20Records.lean", "308"),
        ("Stage20Records.lean", "320"),
        ("Stage20Records.lean", "1280"),
        ("Stage20Records.lean", "74"),
        ("Stage20Records.lean", "236"),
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
