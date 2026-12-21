#!/usr/bin/env python3
"""Pod 5 lead (p5_lead) verification & synthesis script.

Performs a fresh standalone Lean 4.32.2 audit across all .lean files in
runs/round1/pod5_lean/staging/ by invoking p5_w22/audit_lean_staging.py
(three-layer: lexer-aware static scan, unmodified lean compile + #print axioms,
and full .olean kernel-environment constant/axiom BFS), verifies zero
modifications to ShannonC7/, extracts exact source-level theorem/lemma names
and #print axioms targets across all 21 top-level staging files, reconciles
worker rollup counts for p5_w01..p5_w23, and writes p5_lead/output.json.

Strictly read-only with respect to ShannonC7/, staging/, and all worker dirs.
Writes only inside p5_lead/.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def find_repo_root(start: Path) -> Path:
    cur = start.resolve()
    for p in [cur, *cur.parents]:
        if (p / "ShannonC7").is_dir() and (p / "research").is_dir():
            return p
    raise RuntimeError(f"Could not locate repo root from {start}")


def strip_lean_comments_and_strings(text: str) -> str:
    """Replace Lean comments, string literals, and non-prime char literals with spaces, preserving newlines."""
    out: list[str] = []
    i = 0
    n = len(text)
    block_depth = 0
    in_line = False
    in_str = False

    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""

        if in_line:
            if ch == "\n":
                in_line = False
                out.append("\n")
            else:
                out.append(" ")
            i += 1
            continue

        if block_depth > 0:
            if ch == "/" and nxt == "-":
                block_depth += 1
                out.extend([" ", " "])
                i += 2
            elif ch == "-" and nxt == "/":
                block_depth -= 1
                out.extend([" ", " "])
                i += 2
            elif ch == "\n":
                out.append("\n")
                i += 1
            else:
                out.append(" ")
                i += 1
            continue

        if in_str:
            if ch == "\\" and i + 1 < n:
                out.append(" ")
                out.append("\n" if nxt == "\n" else " ")
                i += 2
            elif ch == '"':
                in_str = False
                out.append(" ")
                i += 1
            elif ch == "\n":
                out.append("\n")
                i += 1
            else:
                out.append(" ")
                i += 1
            continue

        # Normal code state
        if ch == "-" and nxt == "-":
            in_line = True
            out.extend([" ", " "])
            i += 2
        elif ch == "/" and nxt == "-":
            block_depth = 1
            out.extend([" ", " "])
            i += 2
        elif ch == '"':
            in_str = True
            out.append(" ")
            i += 1
        elif ch == "'":
            # Distinguish identifier prime (e.g. f', thm') from char literal ('a', '\n').
            prev = text[i - 1] if i > 0 else ""
            is_ident_prev = prev.isalnum() or prev in ("_", "'", "?", "!")
            if not is_ident_prev:
                # Try matching a char literal of length 1 or escaped char.
                if i + 2 < n and text[i + 1] != "\\" and text[i + 2] == "'":
                    out.extend([" ", " ", " "])
                    i += 3
                    continue
                if i + 3 < n and text[i + 1] == "\\" and text[i + 3] == "'":
                    out.extend([" ", " ", " ", " "])
                    i += 4
                    continue
            out.append(ch)
            i += 1
        else:
            out.append(ch)
            i += 1

    return "".join(out)


SCOPE_OPEN_RE = re.compile(
    r"^\s*(?:noncomputable\s+)?(namespace|section)\b(?:\s+([^\s]+))?"
)
SCOPE_END_RE = re.compile(r"^\s*end\b(?:\s+([^\s]+))?")
THM_DECL_RE = re.compile(
    r"^\s*(?:@\[[^\]]*\]\s*)*"
    r"(?:(private|protected)\s+)?"
    r"(?:(noncomputable|unsafe|partial)\s+)*"
    r"(theorem|lemma)\s+([A-Za-z_][A-Za-z0-9_'.!?]*)"
)
PRINT_AXIOMS_RE = re.compile(
    r"#print\s+axioms\s+([A-Za-z_][A-Za-z0-9_'.!?]*)"
)


def extract_decls_and_axioms(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")
    stripped = strip_lean_comments_and_strings(raw)
    lines = stripped.splitlines()

    # Stack entries: (kind, name_or_None)
    scope_stack: list[tuple[str, str | None]] = []
    theorems: list[dict] = []
    print_axioms: list[dict] = []

    def current_ns() -> str:
        parts = [name for kind, name in scope_stack if kind == "namespace" and name]
        return ".".join(parts)

    def join_ns(name: str) -> str:
        ns = current_ns()
        return f"{ns}.{name}" if ns else name

    for lineno, line in enumerate(lines, start=1):
        m_open = SCOPE_OPEN_RE.match(line)
        if m_open:
            kind = m_open.group(1)
            nm = m_open.group(2)
            # Note: `namespace Foo.Bar` pushes single entry ("namespace", "Foo.Bar").
            scope_stack.append((kind, nm))
            continue

        m_end = SCOPE_END_RE.match(line)
        if m_end:
            end_nm = m_end.group(1)
            if not scope_stack:
                continue
            if end_nm is None:
                scope_stack.pop()
            else:
                # Pop matching scope (or top if qualified mismatch).
                idx = None
                for k in range(len(scope_stack) - 1, -1, -1):
                    if scope_stack[k][1] == end_nm:
                        idx = k
                        break
                if idx is not None:
                    scope_stack = scope_stack[:idx]
                else:
                    scope_stack.pop()
            continue

        m_thm = THM_DECL_RE.match(line)
        if m_thm:
            vis = m_thm.group(1) or "public"
            kw = m_thm.group(3)
            short_name = m_thm.group(4)
            theorems.append(
                {
                    "name": short_name,
                    "full_name": join_ns(short_name),
                    "kind": kw,
                    "visibility": vis,
                    "line": lineno,
                }
            )

        for m_ax in PRINT_AXIOMS_RE.finditer(line):
            ax_target = m_ax.group(1)
            print_axioms.append(
                {
                    "target": ax_target,
                    "full_target_guess": join_ns(ax_target),
                    "line": lineno,
                }
            )

    return {
        "line_count": len(raw.splitlines()),
        "bytes": len(raw.encode("utf-8")),
        "theorems": theorems,
        "theorem_count": len(theorems),
        "public_theorem_count": sum(1 for t in theorems if t["visibility"] == "public"),
        "private_theorem_count": sum(1 for t in theorems if t["visibility"] == "private"),
        "protected_theorem_count": sum(1 for t in theorems if t["visibility"] == "protected"),
        "print_axioms_cmds": print_axioms,
        "print_axioms_count": len(print_axioms),
        "final_unclosed_scopes": scope_stack,
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_shannon_c7_integrity(repo_root: Path, staging_dir: Path) -> dict:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    def run_git(args: list[str]) -> str:
        res = subprocess.run(
            ["git", *args],
            cwd=str(repo_root),
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        return res.stdout.strip()

    status_short = run_git(["status", "--short", "--ignored", "--", "ShannonC7/"])
    diff_stat = run_git(["diff", "--stat", "HEAD", "--", "ShannonC7/"])
    last_commit = run_git(["log", "-1", "--format=%H %ci %s", "--", "ShannonC7/"])

    root_sc7 = repo_root / "ShannonC7"
    stag_sc7 = staging_dir / "ShannonC7"

    root_files = {
        str(p.relative_to(root_sc7)): p
        for p in sorted(root_sc7.rglob("*"))
        if p.is_file()
    }
    stag_files = {
        str(p.relative_to(stag_sc7)): p
        for p in sorted(stag_sc7.rglob("*"))
        if p.is_file()
    } if stag_sc7.is_dir() else {}

    common = sorted(set(root_files) & set(stag_files))
    only_root = sorted(set(root_files) - set(stag_files))
    only_staging = sorted(set(stag_files) - set(root_files))

    mismatches: list[str] = []
    for rel in common:
        if sha256_file(root_files[rel]) != sha256_file(stag_files[rel]):
            mismatches.append(rel)

    root_lean = [r for r in root_files if r.endswith(".lean")]
    stag_lean = [r for r in stag_files if r.endswith(".lean")]
    only_root_lean = [r for r in only_root if r.endswith(".lean")]

    return {
        "git_status_short_ignored_empty": status_short == "",
        "git_status_short_ignored": status_short,
        "git_diff_stat_head_empty": diff_stat == "",
        "git_diff_stat_head": diff_stat,
        "last_commit_touching_shannonc7": last_commit,
        "root_total_files": len(root_files),
        "root_lean_files": len(root_lean),
        "staging_mirror_total_files": len(stag_files),
        "staging_mirror_lean_files": len(stag_lean),
        "common_files_checked_sha256": len(common),
        "common_sha256_mismatches": mismatches,
        "only_in_root_shannonc7": only_root,
        "only_in_root_shannonc7_lean_count": len(only_root_lean),
        "only_in_staging_mirror": only_staging,
        "zero_modifications_confirmed": (
            status_short == ""
            and diff_stat == ""
            and len(mismatches) == 0
            and len(only_staging) == 0
        ),
    }


def collect_worker_rollup(pod_dir: Path) -> dict:
    workers: list[dict] = []
    status_counts: dict[str, int] = {}
    for wdir in sorted(pod_dir.glob("p5_w*")):
        if not wdir.is_dir():
            continue
        sub_path = wdir / "submission.json"
        if not sub_path.is_file():
            workers.append({"agent": wdir.name, "has_submission": False})
            continue
        with sub_path.open("r", encoding="utf-8") as f:
            sub = json.load(f)
        st = sub.get("status", "unknown")
        status_counts[st] = status_counts.get(st, 0) + 1
        workers.append(
            {
                "agent": sub.get("agent", wdir.name),
                "has_submission": True,
                "subteam": sub.get("subteam"),
                "status": st,
                "is_candidate": sub.get("is_candidate"),
                "gate_passed": sub.get("gate_passed"),
                "closest_buckets": sub.get("closed_bucket_check", {}).get("closest_buckets", []),
                "claim": sub.get("claim", ""),
            }
        )
    return {
        "worker_count": len(workers),
        "status_counts": status_counts,
        "candidates_count": sum(1 for w in workers if w.get("is_candidate")),
        "gate_passed_count": sum(1 for w in workers if w.get("gate_passed")),
        "workers": workers,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--skip-audit-rerun",
        action="store_true",
        help="Reuse existing p5_lead/audit_report.json instead of rerunning p5_w22 auditor.",
    )
    args = parser.parse_args()

    lead_dir = Path(__file__).resolve().parent
    pod_dir = lead_dir.parent
    staging_dir = pod_dir / "staging"
    repo_root = find_repo_root(lead_dir)
    auditor_script = pod_dir / "p5_w22" / "audit_lean_staging.py"
    audit_report_path = lead_dir / "audit_report.json"
    output_path = lead_dir / "output.json"

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    audit_rc = 0
    audit_stdout = ""
    audit_stderr = ""
    if not args.skip_audit_rerun:
        cmd = [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(auditor_script),
            "--staging-dir",
            str(staging_dir),
            "--out",
            str(audit_report_path),
        ]
        res = subprocess.run(
            cmd,
            cwd=str(repo_root),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        audit_rc = res.returncode
        audit_stdout = res.stdout.strip()
        audit_stderr = res.stderr.strip()
        if audit_rc != 0:
            print(f"AUDITOR FAILED (rc={audit_rc}):\n{audit_stdout}\n{audit_stderr}", file=sys.stderr)
            return audit_rc
    elif not audit_report_path.is_file():
        print(f"ERROR: --skip-audit-rerun given but {audit_report_path} missing", file=sys.stderr)
        return 2

    with audit_report_path.open("r", encoding="utf-8") as f:
        audit_report = json.load(f)

    # Extract source-level theorem names and #print axioms for every standalone file.
    standalone_modules: list[dict] = []
    all_theorem_names_count = 0
    all_public_thm_count = 0
    all_private_thm_count = 0
    all_protected_thm_count = 0
    all_print_axioms_count = 0
    total_lines = 0
    total_bytes = 0

    for rec in audit_report["files"]:
        if rec.get("scope") != "standalone_staging":
            continue
        rel_file = rec["file"]
        fpath = staging_dir / rel_file
        parsed = extract_decls_and_axioms(fpath)
        ka = rec.get("kernel_audit") or {}
        comp = rec.get("compile") or {}
        stat = rec.get("static") or {}

        all_theorem_names_count += parsed["theorem_count"]
        all_public_thm_count += parsed["public_theorem_count"]
        all_private_thm_count += parsed["private_theorem_count"]
        all_protected_thm_count += parsed["protected_theorem_count"]
        all_print_axioms_count += parsed["print_axioms_count"]
        total_lines += parsed["line_count"]
        total_bytes += parsed["bytes"]

        standalone_modules.append(
            {
                "file": rel_file,
                "sha256": rec["sha256"],
                "status": rec["status"],
                "rejection_reasons": rec["rejection_reasons"],
                "lines": parsed["line_count"],
                "bytes": parsed["bytes"],
                "compile_rc": comp.get("returncode"),
                "compile_elapsed_s": comp.get("elapsed_s"),
                "error_count": comp.get("error_count"),
                "warning_count": comp.get("warning_count"),
                "sorry_warnings": comp.get("sorry_warnings"),
                "static_violations": stat.get("violations", []),
                "comment_only_keyword_lines_ignored": stat.get(
                    "raw_comment_only_keyword_lines", 0
                ),
                "imports": stat.get("imports", []),
                "kernel_total_constants": ka.get("total_constants", 0),
                "kernel_theorem_constants": ka.get("theorem_constants", 0),
                "kernel_def_constants": ka.get("def_constants", 0),
                "kernel_induct_constants": ka.get("induct_constants", 0),
                "kernel_safe_used_axioms": ka.get("safe_used_axioms", []),
                "kernel_all_used_axioms": ka.get("all_used_axioms", []),
                "kernel_bad_decls": ka.get("bad_decls", []),
                "kernel_thm_refs_to_unsafe_rec": ka.get("thm_refs_to_unsafe_rec", []),
                "print_axioms_commands_auditor": stat.get("print_axioms_commands", 0),
                "print_axioms_output_blocks_auditor": comp.get("print_axioms_count", 0),
                "print_axioms_disallowed": comp.get("print_axioms_disallowed", []),
                "print_axioms_unique_axioms": comp.get("print_axioms_unique_axioms", []),
                "source_print_axioms_count": parsed["print_axioms_count"],
                "source_theorem_count": parsed["theorem_count"],
                "source_public_theorem_count": parsed["public_theorem_count"],
                "source_private_theorem_count": parsed["private_theorem_count"],
                "source_protected_theorem_count": parsed["protected_theorem_count"],
                "final_unclosed_scopes": parsed["final_unclosed_scopes"],
                "theorems": parsed["theorems"],
                "print_axioms_targets": parsed["print_axioms_cmds"],
            }
        )

    # Check snapshot files summary from fresh audit report.
    snapshot_files = [
        rec for rec in audit_report["files"] if rec.get("scope") != "standalone_staging"
    ]
    snapshot_reject_reasons: dict[str, int] = {}
    for rec in snapshot_files:
        for rr in rec.get("rejection_reasons", []):
            key = rr.split(":", 1)[0]
            snapshot_reject_reasons[key] = snapshot_reject_reasons.get(key, 0) + 1

    # Compare with p5_w23 index counts if present (within pod5_lean only).
    w23_reconciliation: dict = {}
    w23_idx_path = pod_dir / "p5_w23" / "staging_index.json"
    if w23_idx_path.is_file():
        with w23_idx_path.open("r", encoding="utf-8") as f:
            w23_idx = json.load(f)
        w23_by_file: dict[str, int] = {}
        w23_pa_parsed: dict[str, int] = {}
        w23_pa_directives: dict[str, int] = {}
        w23_bytes: dict[str, int] = {}
        for mod in w23_idx.get("modules", []):
            fn = mod.get("file")
            if fn:
                w23_by_file[fn] = int(mod.get("total_theorems_and_lemmas", 0))
                ver = mod.get("verification") or {}
                w23_pa_parsed[fn] = int(ver.get("axiom_checks_parsed", 0))
                w23_pa_directives[fn] = int(ver.get("print_axiom_directives_count", 0))
                w23_bytes[fn] = int(mod.get("bytes", 0))
        diffs_pa = []
        diffs_thm = []
        diffs_bytes = []
        for m in standalone_modules:
            fn = m["file"]
            if fn in w23_pa_parsed and (
                w23_pa_parsed[fn] != m["print_axioms_output_blocks_auditor"]
                or w23_pa_directives[fn] != m["print_axioms_commands_auditor"]
            ):
                diffs_pa.append(
                    {
                        "file": fn,
                        "auditor_cmds": m["print_axioms_commands_auditor"],
                        "auditor_output_blocks": m["print_axioms_output_blocks_auditor"],
                        "p5_lead_source_cmds": m["source_print_axioms_count"],
                        "p5_w23_directives": w23_pa_directives[fn],
                        "p5_w23_parsed": w23_pa_parsed[fn],
                    }
                )
            if fn in w23_by_file and w23_by_file[fn] != m["source_theorem_count"]:
                diffs_thm.append(
                    {
                        "file": fn,
                        "p5_lead_source_count": m["source_theorem_count"],
                        "p5_w23_count": w23_by_file[fn],
                    }
                )
            if fn in w23_bytes and w23_bytes[fn] != m["bytes"]:
                diffs_bytes.append(
                    {
                        "file": fn,
                        "raw_utf8_bytes": m["bytes"],
                        "p5_w23_bytes": w23_bytes[fn],
                    }
                )
        w23_reconciliation = {
            "w23_summary_total_bytes": w23_idx.get("summary", {}).get("total_bytes"),
            "w23_summary_total_theorems": w23_idx.get("summary", {}).get("total_theorems_and_lemmas"),
            "w23_summary_total_axiom_checks_parsed": w23_idx.get("summary", {}).get("total_axiom_checks_parsed"),
            "print_axioms_diffs": diffs_pa,
            "theorem_count_diffs": diffs_thm,
            "bytes_diffs": diffs_bytes,
        }

    shannonc7_check = check_shannon_c7_integrity(repo_root, staging_dir)
    worker_rollup = collect_worker_rollup(pod_dir)

    out = {
        "agent": "p5_lead",
        "pod": "pod5_lean",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "lean_bin": audit_report["lean_bin"],
        "lean_version": audit_report["lean_version"],
        "auditor_script": "runs/round1/pod5_lean/p5_w22/audit_lean_staging.py",
        "auditor_exit_code": audit_rc,
        "auditor_stdout": audit_stdout,
        "auditor_elapsed_s": audit_report["elapsed_s"],
        "kernel_auditor_error": audit_report["kernel_auditor_error"],
        "allowed_axioms": audit_report["allowed_axioms"],
        "audit_summary": audit_report["summary"],
        "standalone_source_totals": {
            "files": len(standalone_modules),
            "substantive_files": sum(1 for m in standalone_modules if m["source_theorem_count"] > 0),
            "placeholder_files": sum(1 for m in standalone_modules if m["source_theorem_count"] == 0),
            "total_lines": total_lines,
            "total_bytes": total_bytes,
            "source_declared_theorems_lemmas": all_theorem_names_count,
            "source_public": all_public_thm_count,
            "source_private": all_private_thm_count,
            "source_protected": all_protected_thm_count,
            "source_print_axioms_cmds": all_print_axioms_count,
            "total_warnings": sum(m["warning_count"] or 0 for m in standalone_modules),
            "total_errors": sum(m["error_count"] or 0 for m in standalone_modules),
        },
        "snapshot_rejection_reason_counts": snapshot_reject_reasons,
        "shannon_c7_integrity": shannonc7_check,
        "w23_reconciliation": w23_reconciliation,
        "worker_rollup": worker_rollup,
        "standalone_modules": standalone_modules,
    }

    output_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    s = audit_report["summary"]
    print(
        f"p5_lead DONE: standalone={s['standalone_passed']}/{s['standalone_files']} PASS, "
        f"source_thms={all_theorem_names_count} (pub={all_public_thm_count}, priv={all_private_thm_count}, prot={all_protected_thm_count}), "
        f"kernel_thms={s['standalone_total_theorems']}, kernel_consts={s['standalone_total_constants']}, "
        f"print_axioms={s['standalone_print_axioms_output_lines']}/{s['standalone_print_axioms_commands']}, "
        f"snapshots={s['external_snapshot_files']} (compile_ok={s['external_snapshot_compile_ok']}, static_viol={s['external_snapshot_static_violations']}), "
        f"ShannonC7_zero_mods={shannonc7_check['zero_modifications_confirmed']}, "
        f"workers={worker_rollup['worker_count']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
