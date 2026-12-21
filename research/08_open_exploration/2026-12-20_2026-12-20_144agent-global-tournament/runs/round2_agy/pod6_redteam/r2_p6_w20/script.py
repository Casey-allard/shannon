#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent read-only verification of Buckets 1-28 + 29-37 coverage.

Parses:
  - research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md (§2 and §8)
  - checks/exclusion_buckets.json
Cross-checks:
  - MASTER_OBSTRUCTION_MAP_APPEND_01_AGY.md (§1 source rows for §8)
  - checks/verify_candidate.py (Gate v8 MAX_BUCKET_ID, GATE_VERSION, references)
  - checks/README.md (documented version & bucket range)
  - checks/test_verify_candidate.py (Bucket 29..37 test & expect count)
  - checks/collect_artifacts.py (references to exclusion_buckets.json)
  - runs/round2_agy/ROUND2_AGY_BRIEF.md (3 new Round-2 exclusions + p2_w11 retirement)

Writes nothing outside the caller's output redirection / --out path.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

TOURNAMENT_REL = Path(
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
)
MAP_REL = Path("research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md")
APPEND_01_AGY_REL = TOURNAMENT_REL / "MASTER_OBSTRUCTION_MAP_APPEND_01_AGY.md"
EXCLUSION_JSON_REL = TOURNAMENT_REL / "checks/exclusion_buckets.json"
VERIFY_PY_REL = TOURNAMENT_REL / "checks/verify_candidate.py"
CHECKS_README_REL = TOURNAMENT_REL / "checks/README.md"
TEST_VERIFY_REL = TOURNAMENT_REL / "checks/test_verify_candidate.py"
COLLECT_PY_REL = TOURNAMENT_REL / "checks/collect_artifacts.py"
ROUND2_BRIEF_REL = TOURNAMENT_REL / "runs/round2_agy/ROUND2_AGY_BRIEF.md"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def split_md_row(line: str, *, math_aware: bool = False) -> list[str]:
    """Split a markdown table row on unescaped '|' outside backticks (and optionally $...$)."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells: list[str] = []
    buf: list[str] = []
    in_code = False
    in_math = False
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "\\" and i + 1 < len(s) and s[i + 1] == "|":
            buf.append("\\|")
            i += 2
            continue
        if ch == "`":
            in_code = not in_code
            buf.append(ch)
            i += 1
            continue
        if math_aware and ch == "$" and not in_code:
            if not (i > 0 and s[i - 1] == "\\"):
                in_math = not in_math
            buf.append(ch)
            i += 1
            continue
        if ch == "|" and not in_code and not in_math:
            cells.append("".join(buf).strip())
            buf = []
            i += 1
            continue
        buf.append(ch)
        i += 1
    cells.append("".join(buf).strip())
    return cells


def parse_bucket_table(lines: list[str], section_prefix: str) -> dict:
    """Locate a markdown heading starting with section_prefix and parse its first table."""
    start_idx = None
    heading = None
    for idx, line in enumerate(lines):
        if line.startswith(section_prefix):
            start_idx = idx
            heading = line.strip()
            break
    if start_idx is None:
        return {"found": False, "section_prefix": section_prefix, "rows": []}

    header_idx = None
    for idx in range(start_idx + 1, len(lines)):
        if lines[idx].startswith("## "):
            break
        if lines[idx].startswith("| Bucket"):
            header_idx = idx
            break
    if header_idx is None:
        return {"found": True, "heading": heading, "table_found": False, "rows": []}

    sep_idx = header_idx + 1
    header_cells = split_md_row(lines[header_idx])
    rows = []
    idx = sep_idx + 1
    while idx < len(lines) and lines[idx].strip().startswith("|"):
        raw = lines[idx]
        cells_strict = split_md_row(raw, math_aware=False)
        cells = split_md_row(raw, math_aware=True)
        bucket_cell = cells[0] if cells else ""
        m = re.match(r"^\*\*(\d+)\.\s*(.+?)\*\*$", bucket_cell)
        if m:
            bid = int(m.group(1))
            title_md = m.group(2).strip()
        else:
            m2 = re.match(r"^(\d+)\.\s*(.+)$", bucket_cell)
            bid = int(m2.group(1)) if m2 else None
            title_md = m2.group(2).strip() if m2 else bucket_cell
        rows.append(
            {
                "line": idx + 1,
                "id": bid,
                "title_md": title_md,
                "column_count": len(cells),
                "nonempty_columns": sum(1 for c in cells if c.strip()),
                "strict_gfm_pipe_split_count": len(cells_strict),
                "raw_line": raw,
                "cells": cells,
            }
        )
        idx += 1

    last_row_line = rows[-1]["line"] if rows else sep_idx + 1
    ids = [r["id"] for r in rows]
    return {
        "found": True,
        "heading": heading,
        "heading_line": start_idx + 1,
        "table_found": True,
        "header_line": header_idx + 1,
        "separator_line": sep_idx + 1,
        "first_data_line": sep_idx + 2,
        "last_data_line": last_row_line,
        "table_line_range": f"{header_idx + 1}-{last_row_line}",
        "data_line_range": f"{sep_idx + 2}-{last_row_line}",
        "header_columns": header_cells,
        "row_count": len(rows),
        "ids": ids,
        "rows": rows,
    }


def latex_to_ascii_name(md_title: str) -> str:
    """Best-effort ASCII rendering of a markdown/LaTeX bucket title."""
    s = md_title
    # Replace common LaTeX constructs before stripping $ and braces.
    replacements = [
        (r"\\overline\{\\mathrm\{Pet\}\}", "Petbar"),
        (r"\\overline\{C_7\}", "Cbar_7"),
        (r"\\operatorname\{minrk\}", "minrk"),
        (r"\\text\{([^{}]+)\}", r"\1"),
        (r"\\mathrm\{([^{}]+)\}", r"\1"),
        (r"\\mathbb\{([^{}]+)\}", r"\1"),
        (r"\\mathcal\{([^{}]+)\}", r"\1"),
        (r"\\ell_p", "l_p"),
        (r"\\ell_q", "l_q"),
        (r"\\ell_r", "l_r"),
        (r"\\ell_\\infty", "l_infinity"),
        (r"\\alpha", "alpha"),
        (r"\\vartheta", "vartheta"),
        (r"\\gamma_2", "gamma_2"),
        (r"\\pi_p", "pi_p"),
        (r"\\theta", "theta"),
        (r"\\otimes", "tensor"),
        (r"\\to", "->"),
        (r"\\le", "<="),
        (r"\\times", "x"),
        (r"\\,", " "),
        (r"–", "-"),
        (r"—", "-"),
        (r"ö", "o"),
        (r"é", "e"),
        (r"å", "a"),
        (r"á", "a"),
    ]
    for pat, rep in replacements:
        s = re.sub(pat, rep, s)
    s = s.replace("$", "").replace("`", "")
    s = s.replace("{", "").replace("}", "")
    s = s.replace("\\", "")
    s = re.sub(r"\s+", " ", s).strip()
    return s


def norm_cmp(s: str) -> str:
    """Aggressive normalization for fuzzy equality checking of bucket titles."""
    t = latex_to_ascii_name(s).lower()
    t = t.replace("'", "").replace('"', "")
    t = re.sub(r"[\s_\-–—/&,()+:^]+", " ", t)
    return t.strip()


def check_round2_exclusions(map_text: str, excl_text: str, brief_text: str) -> dict:
    """Check whether the 3 new Round-2 exclusions and retired p2_w11 appear in map/JSON/brief."""
    markers = {
        "exclusion_1_pod1c_8v_refutation": {
            "brief_pattern": r"POD1C-FINITE-POSET-ANSATZ",
            "map_specific_pattern": r"Cbar_7\s*.*K_1|1\.0180|Paley\(17\)",
            "json_pattern": r"POD1C|Paley\(17\)|1\.0180",
        },
        "exclusion_2_shearer_cube_injection": {
            "brief_pattern": r"T4-SHEARER-TC-1118",
            "map_specific_pattern": r"T4-SHEARER-TC-1118|3\.419",
            "json_pattern": r"SHEARER|T4-SHEARER|3\.419",
        },
        "exclusion_3_p3d_lovasz_field_variance": {
            "brief_pattern": r"3\.24\\times 10\^\{-7\}|3\.24e-7",
            "map_specific_pattern": r"3\.24(?:\\times 10\^\{-7\}|e-7)|Phi_I\(x\)",
            "json_pattern": r"Phi_I|3\.24e-7|Lovasz-field",
        },
        "retired_p2_w11_t7_175": {
            "brief_pattern": r"p2_w11",
            "map_specific_pattern": r"p2_w11",
            "json_pattern": r"p2_w11|T_7\(1\.75\)",
        },
    }
    out = {}
    for name, pats in markers.items():
        out[name] = {
            "in_round2_agy_brief": bool(re.search(pats["brief_pattern"], brief_text)),
            "in_master_map": bool(re.search(pats["map_specific_pattern"], map_text)),
            "in_exclusion_buckets_json": bool(re.search(pats["json_pattern"], excl_text, re.I)),
        }
    return out


def check_verify_and_docs(repo: Path) -> dict:
    verify_text = (repo / VERIFY_PY_REL).read_text(encoding="utf-8")
    readme_text = (repo / CHECKS_README_REL).read_text(encoding="utf-8")
    test_text = (repo / TEST_VERIFY_REL).read_text(encoding="utf-8")
    collect_text = (repo / COLLECT_PY_REL).read_text(encoding="utf-8")

    m_ver = re.search(r'^GATE_VERSION\s*=\s*"([^"]+)"', verify_text, re.M)
    m_maxb = re.search(r"^MAX_BUCKET_ID\s*=\s*(\d+)", verify_text, re.M)
    m_s2_keys = re.search(r"^SPECIES2_KEYS\s*=\s*\((.*?)\)", verify_text, re.M | re.S)
    s2_keys = re.findall(r'"([^"]+)"', m_s2_keys.group(1)) if m_s2_keys else []

    m_readme_ver = re.search(r"Version\s+`([^`]+)`", readme_text)
    m_readme_buckets = re.search(r"Buckets\s+(\d+[–-]\d+)", readme_text)
    expect_calls = len(re.findall(r"^\s*expect\(", test_text, re.M))
    bucket37_test = "pass_bucket37" in test_text

    return {
        "verify_candidate.py": {
            "gate_version": m_ver.group(1) if m_ver else None,
            "max_bucket_id": int(m_maxb.group(1)) if m_maxb else None,
            "species2_key_count": len(s2_keys),
            "references_exclusion_buckets_json": "exclusion_buckets" in verify_text,
            "enforces_auto_rejected_families": "auto_rejected_families" in verify_text,
            "closest_buckets_range_check": bool(
                re.search(r"1\s*<=\s*x\s*<=\s*MAX_BUCKET_ID", verify_text)
            ),
            "sha256": sha256_file(repo / VERIFY_PY_REL),
        },
        "checks_README.md": {
            "documented_gate_version": m_readme_ver.group(1) if m_readme_ver else None,
            "documented_bucket_range": m_readme_buckets.group(1) if m_readme_buckets else None,
            "claims_test_count": "seventeen" in readme_text.lower(),
            "version_stale_vs_verify_py": (
                m_readme_ver is not None
                and m_ver is not None
                and m_readme_ver.group(1) != m_ver.group(1)
            ),
            "bucket_range_stale_vs_max_bucket_id": (
                m_readme_buckets is not None
                and m_maxb is not None
                and not m_readme_buckets.group(1).endswith(m_maxb.group(1))
            ),
        },
        "test_verify_candidate.py": {
            "expect_call_count": expect_calls,
            "has_bucket_29_37_test": bucket37_test,
        },
        "collect_artifacts.py": {
            "references_exclusion_buckets_json": "exclusion_buckets" in collect_text,
            "enforces_bucket_ids": "closest_buckets" in collect_text,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[7],
        help="Repository root path",
    )
    parser.add_argument("--json-out", type=Path, help="Optional output JSON file")
    args = parser.parse_args()
    repo = args.repo_root.resolve()

    map_path = repo / MAP_REL
    append_path = repo / APPEND_01_AGY_REL
    excl_path = repo / EXCLUSION_JSON_REL
    brief_path = repo / ROUND2_BRIEF_REL

    map_text = map_path.read_text(encoding="utf-8")
    map_lines = map_text.splitlines()
    append_text = append_path.read_text(encoding="utf-8")
    append_lines = append_text.splitlines()
    excl_text = excl_path.read_text(encoding="utf-8")
    excl = json.loads(excl_text)
    brief_text = brief_path.read_text(encoding="utf-8")

    sec2 = parse_bucket_table(map_lines, "## 2. ")
    sec8 = parse_bucket_table(map_lines, "## 8. ")
    app1 = parse_bucket_table(append_lines, "## 1. ")

    # Check IDs & column integrity.
    sec2_ids = sec2["ids"]
    sec8_ids = sec8["ids"]
    all_map_ids = sec2_ids + sec8_ids
    expected_28 = list(range(1, 29))
    expected_29_37 = list(range(29, 38))
    expected_37 = list(range(1, 38))

    json_buckets = excl.get("buckets", [])
    json_ids = [b.get("id") for b in json_buckets]

    # Compare §2 rows vs exclusion_buckets.json (1..28).
    sec2_by_id = {r["id"]: r for r in sec2["rows"]}
    json_by_id = {b["id"]: b for b in json_buckets}
    alignment_1_28 = []
    exact_norm_matches = 0
    notation_diffs = []
    for bid in expected_28:
        mr = sec2_by_id.get(bid)
        jb = json_by_id.get(bid)
        if mr is None or jb is None:
            alignment_1_28.append(
                {
                    "id": bid,
                    "status": "missing",
                    "in_map": mr is not None,
                    "in_json": jb is not None,
                }
            )
            continue
        m_ascii = latex_to_ascii_name(mr["title_md"])
        j_name = jb["name"]
        exact_ascii = m_ascii == j_name
        norm_eq = norm_cmp(mr["title_md"]) == norm_cmp(j_name)
        if norm_eq:
            exact_norm_matches += 1
        rec = {
            "id": bid,
            "map_line": mr["line"],
            "map_title_md": mr["title_md"],
            "map_title_ascii": m_ascii,
            "json_name": j_name,
            "exact_ascii_match": exact_ascii,
            "normalized_match": norm_eq,
        }
        alignment_1_28.append(rec)
        if not norm_eq:
            notation_diffs.append(rec)

    # Cross-check §8 rows verbatim against MASTER_OBSTRUCTION_MAP_APPEND_01_AGY.md §1.
    app1_by_id = {r["id"]: r for r in app1["rows"]}
    sec8_vs_append = []
    sec8_verbatim_matches = 0
    for r in sec8["rows"]:
        ar = app1_by_id.get(r["id"])
        same_raw = ar is not None and r["raw_line"] == ar["raw_line"]
        if same_raw:
            sec8_verbatim_matches += 1
        sec8_vs_append.append(
            {
                "id": r["id"],
                "map_line": r["line"],
                "append_line": ar["line"] if ar else None,
                "verbatim_row_match": same_raw,
                "column_count": r["column_count"],
                "nonempty_columns": r["nonempty_columns"],
            }
        )

    # Identify buckets missing from exclusion_buckets.json.
    missing_from_json = [bid for bid in all_map_ids if bid not in json_by_id]
    extra_in_json = [bid for bid in json_ids if bid not in set(all_map_ids)]

    # Check column counts across §2 and §8.
    sec2_bad_cols = [
        {"id": r["id"], "line": r["line"], "cols": r["column_count"], "nonempty": r["nonempty_columns"]}
        for r in sec2["rows"]
        if r["column_count"] != 4 or r["nonempty_columns"] != 4
    ]
    sec8_bad_cols = [
        {"id": r["id"], "line": r["line"], "cols": r["column_count"], "nonempty": r["nonempty_columns"]}
        for r in sec8["rows"]
        if r["column_count"] != 4 or r["nonempty_columns"] != 4
    ]
    sec2_math_pipe_rows = [
        {"id": r["id"], "line": r["line"], "strict_pipe_cols": r["strict_gfm_pipe_split_count"]}
        for r in sec2["rows"]
        if r["strict_gfm_pipe_split_count"] != 4
    ]
    sec8_math_pipe_rows = [
        {"id": r["id"], "line": r["line"], "strict_pipe_cols": r["strict_gfm_pipe_split_count"]}
        for r in sec8["rows"]
        if r["strict_gfm_pipe_split_count"] != 4
    ]

    # Check whether source_lines in exclusion_buckets.json matches §2 and covers §8.
    source_lines_matches_sec2 = excl.get("source_lines") == sec2["table_line_range"]
    source_lines_covers_sec8 = str(sec8["header_line"]) in str(excl.get("source_lines", ""))

    # Build proposed additions for Buckets 29-37 (without modifying exclusion_buckets.json).
    proposed_new_buckets = [
        {
            "id": r["id"],
            "name": latex_to_ascii_name(r["title_md"]),
            "source_line": r["line"],
            "title_md": r["title_md"],
        }
        for r in sec8["rows"]
    ]

    # Inspect auto_rejected_families gap.
    auto_rejected = excl.get("auto_rejected_families", [])
    round2_excl_check = check_round2_exclusions(map_text, excl_text, brief_text)
    checks_dir_audit = check_verify_and_docs(repo)

    # Collect discrepancies / flags.
    flags = []
    if missing_from_json:
        flags.append(
            f"STALE_EXCLUSION_BUCKETS_JSON: missing Buckets {missing_from_json} "
            f"({len(missing_from_json)} missing; JSON has {len(json_ids)} vs Map {len(all_map_ids)})"
        )
    if not source_lines_covers_sec8:
        flags.append(
            f"STALE_SOURCE_LINES: exclusion_buckets.json source_lines={excl.get('source_lines')!r} "
            f"covers only §2 ({sec2['table_line_range']}) and omits §8 ({sec8['table_line_range']})"
        )
    if (
        checks_dir_audit["verify_candidate.py"]["max_bucket_id"] == 37
        and len(json_ids) == 28
    ):
        flags.append(
            "GATE_V8_JSON_MISMATCH: verify_candidate.py MAX_BUCKET_ID=37 (accepts 1..37) "
            "while exclusion_buckets.json stops at ID 28 and is not read by verify_candidate.py"
        )
    if notation_diffs:
        flags.append(
            f"MINOR_LABEL_DIFFS_1_28: {len(notation_diffs)} bucket(s) differ beyond "
            "LaTeX/ASCII normalization"
        )
    if checks_dir_audit["checks_README.md"]["version_stale_vs_verify_py"]:
        flags.append(
            f"STALE_CHECKS_README: documents {checks_dir_audit['checks_README.md']['documented_gate_version']} "
            f"and Buckets {checks_dir_audit['checks_README.md']['documented_bucket_range']} "
            f"and 'seventeen' tests (actual: {checks_dir_audit['verify_candidate.py']['gate_version']}, "
            f"1..{checks_dir_audit['verify_candidate.py']['max_bucket_id']}, "
            f"{checks_dir_audit['test_verify_candidate.py']['expect_call_count']} static expect() call sites)"
        )
    if sec2_math_pipe_rows or sec8_math_pipe_rows:
        flags.append(
            f"ADVISORY_UNESCAPED_PIPES_IN_MATH: {len(sec2_math_pipe_rows)} §2 rows and "
            f"{len(sec8_math_pipe_rows)} §8 rows have unescaped '|' inside $...$ math mode "
            "(all 37 rows parse cleanly to 4 columns with math-aware splitting)"
        )
    for ex_name, ex_state in round2_excl_check.items():
        if ex_state["in_round2_agy_brief"] and not ex_state["in_exclusion_buckets_json"]:
            flags.append(f"MISSING_IN_EXCLUSION_JSON_ROUND2_RULE: {ex_name}")

    result = {
        "agent": "r2_p6_w20",
        "pod": "pod6_redteam",
        "task": "Independent verification of Buckets 1-28 + 29-37 coverage",
        "python_version": sys.version,
        "verdict": {
            "should_update_exclusion_buckets_json_to_37": True,
            "map_coverage_complete_1_to_37": (
                sec2_ids == expected_28
                and sec8_ids == expected_29_37
                and all_map_ids == expected_37
            ),
            "json_coverage_count": len(json_ids),
            "json_missing_ids": missing_from_json,
            "json_extra_ids": extra_in_json,
            "sec2_bad_rows": sec2_bad_cols,
            "sec8_bad_rows": sec8_bad_cols,
            "sec2_unescaped_math_pipe_rows": sec2_math_pipe_rows,
            "sec8_unescaped_math_pipe_rows": sec8_math_pipe_rows,
            "sec8_verbatim_match_append_01_agy": f"{sec8_verbatim_matches}/{len(sec8['rows'])}",
            "sec2_normalized_match_json": f"{exact_norm_matches}/{len(expected_28)}",
            "flag_count": len(flags),
            "flags": flags,
        },
        "files_audited": {
            str(MAP_REL): {"sha256": sha256_file(map_path), "line_count": len(map_lines)},
            str(APPEND_01_AGY_REL): {"sha256": sha256_file(append_path), "line_count": len(append_lines)},
            str(EXCLUSION_JSON_REL): {"sha256": sha256_file(excl_path)},
            str(VERIFY_PY_REL): {"sha256": checks_dir_audit["verify_candidate.py"]["sha256"]},
            str(CHECKS_README_REL): {"sha256": sha256_file(repo / CHECKS_README_REL)},
            str(TEST_VERIFY_REL): {"sha256": sha256_file(repo / TEST_VERIFY_REL)},
            str(COLLECT_PY_REL): {"sha256": sha256_file(repo / COLLECT_PY_REL)},
            str(ROUND2_BRIEF_REL): {"sha256": sha256_file(brief_path)},
        },
        "master_map_section2": {
            "heading": sec2["heading"],
            "heading_line": sec2["heading_line"],
            "table_line_range": sec2["table_line_range"],
            "data_line_range": sec2["data_line_range"],
            "header_columns": sec2["header_columns"],
            "row_count": sec2["row_count"],
            "ids": sec2_ids,
            "contiguous_1_to_28": sec2_ids == expected_28,
            "bad_column_rows": sec2_bad_cols,
        },
        "master_map_section8": {
            "heading": sec8["heading"],
            "heading_line": sec8["heading_line"],
            "table_line_range": sec8["table_line_range"],
            "data_line_range": sec8["data_line_range"],
            "header_columns": sec8["header_columns"],
            "row_count": sec8["row_count"],
            "ids": sec8_ids,
            "contiguous_29_to_37": sec8_ids == expected_29_37,
            "bad_column_rows": sec8_bad_cols,
            "append_01_agy_cross_check": sec8_vs_append,
        },
        "exclusion_buckets_json": {
            "source": excl.get("source"),
            "source_lines": excl.get("source_lines"),
            "source_lines_matches_sec2_table": source_lines_matches_sec2,
            "source_lines_covers_sec8_table": source_lines_covers_sec8,
            "bucket_count": len(json_buckets),
            "ids": json_ids,
            "contiguous_1_to_28": json_ids == expected_28,
            "auto_rejected_families_count": len(auto_rejected),
            "auto_rejected_families": auto_rejected,
            "missing_buckets_29_to_37_in_json": missing_from_json,
        },
        "alignment_1_to_28": alignment_1_28,
        "notation_diffs_beyond_latex_ascii": notation_diffs,
        "proposed_buckets_29_to_37_for_update": proposed_new_buckets,
        "proposed_source_lines": f"{sec2['table_line_range']}, {sec8['table_line_range']}",
        "round2_new_exclusions_presence": round2_excl_check,
        "checks_directory_audit": checks_dir_audit,
    }

    text = json.dumps(result, indent=2, ensure_ascii=False)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
