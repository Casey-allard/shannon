#!/usr/bin/env python3
"""Stage 41 Phase 3 Audit B — Standalone Hygiene, Read-Only Isolation, & Link Verifier.

Independently audits:
  1. Every markdown link (`file://` and relative, including `#L...` line ranges)
     across ALL `.md` files in `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/`.
  2. Strict zero-shared-code isolation of all `phase3_audit/scripts/audit_b_*.py`
     scripts (AST import check confirming zero imports from `phase1_moves` or
     `research/stage1..40`).
  3. Hygiene: 0 `.pyc` / `__pycache__`, 0 ELF binaries under stage41, empty
     `scratch/`, and 0 git modifications to any
     read-only path (`ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`,
     `shannon/`, `research/stage1..40/`, `phase1_moves/`).
  4. Corridor-number audit across all Stage 41 Move dossiers & Audit reports.
"""

import ast
import json
import os
import re
import subprocess
import time
from urllib.parse import unquote


REPO_ROOT = "/home/callard/shannon"
STAGE41_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual"
SCRATCH_DIR = "/home/callard/shannon/scratch"
AUDIT_SCRIPTS_DIR = os.path.join(STAGE41_DIR, "phase3_audit", "scripts")
OUT_JSON = os.path.join(AUDIT_SCRIPTS_DIR, "audit_b_hygiene_links_out.json")

LINK_RE = re.compile(r"\[([^\]]*)\]\(([^)\s]+)\)")


def audit_markdown_links():
    md_files = []
    for root, _, files in os.walk(STAGE41_DIR):
        for fn in sorted(files):
            if fn.endswith(".md"):
                md_files.append(os.path.join(root, fn))
    md_files.sort()

    total_links = 0
    broken = []
    per_file = {}
    for md_path in md_files:
        with open(md_path, "r", encoding="utf-8") as f:
            text = f.read()
        matches = LINK_RE.findall(text)
        file_broken = []
        file_checked = 0
        for label, raw_target in matches:
            if raw_target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            file_checked += 1
            total_links += 1
            frag = None
            target = raw_target
            if "#" in target:
                target, frag = target.split("#", 1)
            if target.startswith("file://"):
                abs_path = unquote(target[len("file://"):])
            else:
                abs_path = os.path.normpath(os.path.join(os.path.dirname(md_path), unquote(target)))
            if not os.path.exists(abs_path):
                rec = {"md": md_path, "label": label, "target": raw_target, "reason": "missing_path"}
                broken.append(rec)
                file_broken.append(rec)
                continue
            if frag and os.path.isfile(abs_path):
                m_line = re.fullmatch(r"L(\d+)(?:-L(\d+))?", frag)
                if m_line:
                    l1 = int(m_line.group(1))
                    l2 = int(m_line.group(2)) if m_line.group(2) else l1
                    with open(abs_path, "r", encoding="utf-8", errors="replace") as tf:
                        n_lines = sum(1 for _ in tf)
                    if l1 < 1 or l2 < l1 or l2 > n_lines:
                        rec = {
                            "md": md_path, "label": label, "target": raw_target,
                            "reason": f"line_range_out_of_bounds(1..{n_lines})",
                        }
                        broken.append(rec)
                        file_broken.append(rec)
        per_file[os.path.relpath(md_path, STAGE41_DIR)] = {
            "checked": file_checked,
            "broken": len(file_broken),
        }
    return {
        "n_md_files": len(md_files),
        "total_file_links_checked": total_links,
        "n_broken": len(broken),
        "broken_links": broken,
        "per_file": per_file,
    }


def audit_zero_shared_code():
    py_files = sorted(
        os.path.join(AUDIT_SCRIPTS_DIR, fn)
        for fn in os.listdir(AUDIT_SCRIPTS_DIR)
        if fn.startswith("audit_b_") and fn.endswith(".py")
    )
    violations = []
    imports_by_file = {}
    forbidden_prefixes = ("m1_", "m2_", "m3_", "m4_", "phase1_moves", "research")
    for path in py_files:
        with open(path, "r", encoding="utf-8") as f:
            tree = ast.parse(f.read(), filename=path)
        mods = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    mods.add(alias.name)
            elif isinstance(node, ast.ImportFrom):
                if node.module:
                    mods.add(node.module)
        imports_by_file[os.path.basename(path)] = sorted(mods)
        for m in mods:
            if any(m == fp or m.startswith(fp) for fp in forbidden_prefixes):
                violations.append({"file": os.path.basename(path), "module": m})
    return {
        "n_scripts_checked": len(py_files),
        "imports_by_file": imports_by_file,
        "n_violations": len(violations),
        "violations": violations,
    }


def audit_hygiene_and_readonly():
    pyc_or_cache = []
    elf_binaries = []
    for root, dirs, files in os.walk(STAGE41_DIR):
        if "__pycache__" in dirs:
            pyc_or_cache.append(os.path.join(root, "__pycache__"))
        for fn in files:
            p = os.path.join(root, fn)
            if fn.endswith((".pyc", ".pyo")):
                pyc_or_cache.append(p)
            else:
                try:
                    with open(p, "rb") as bf:
                        head = bf.read(4)
                    if head == b"\x7fELF":
                        elf_binaries.append(p)
                except OSError:
                    pass

    scratch_leftovers = []
    if os.path.isdir(SCRATCH_DIR):
        for entry in sorted(os.listdir(SCRATCH_DIR)):
            scratch_leftovers.append(os.path.join(SCRATCH_DIR, entry))

    # Git status check against read-only paths
    proc = subprocess.run(
        ["git", "-C", REPO_ROOT, "status", "--porcelain"],
        capture_output=True, text=True, check=True,
    )
    status_lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    readonly_tracked_prefixes = (
        "ShannonC7/",
        "papers/paper/",
        "arxiv_paper_",
        "RESULTS.md",
    )
    ro_stage_re = re.compile(r"^research/stage([1-9]|[1-3][0-9]|40)(?:_|/)")
    readonly_violations = []
    for ln in status_lines:
        code = ln[:2]
        rel = ln[3:].strip()
        if " -> " in rel:
            rel = rel.split(" -> ", 1)[1].strip()
        # Any modification/addition/deletion on strictly read-only repo paths (tracked or untracked)
        if rel.startswith(readonly_tracked_prefixes) or ro_stage_re.match(rel):
            readonly_violations.append(ln)
        elif code != "??" and rel.startswith(("shannon/", "research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/")):
            readonly_violations.append(ln)

    return {
        "n_pyc_or_pycache": len(pyc_or_cache),
        "pyc_or_pycache": pyc_or_cache,
        "n_elf_binaries": len(elf_binaries),
        "elf_binaries": elf_binaries,
        "n_scratch_leftovers": len(scratch_leftovers),
        "scratch_leftovers": scratch_leftovers,
        "n_readonly_git_violations": len(readonly_violations),
        "readonly_git_violations": readonly_violations,
        "n_total_git_status_lines": len(status_lines),
    }


def audit_corridor_strings():
    """Verify honest corridor strings across all 4 Move dossiers and flag any typo."""
    dossiers = [
        "phase1_moves/M1_LAS2_G27_AND_C7_DECISION.md",
        "phase1_moves/M2_SPECTRAL_PRIMAL_AND_CUBE_GEOMETRY.md",
        "phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md",
        "phase1_moves/M4_DENSEV_FMAX6_AND_U_DUAL.md",
    ]
    out = {}
    for rel in dossiers:
        p = os.path.join(STAGE41_DIR, rel)
        with open(p, "r", encoding="utf-8") as f:
            txt = f.read()
        out[rel] = {
            "has_lean_lb_3258840066": "3.258840066" in txt,
            "has_c23_lb_325884075": "3.25884075" in txt,
            "has_theta_ub_3317667": "3.317667" in txt,
            "has_stale_325787_typo": "3.25787" in txt,
        }
    return out


def main():
    t0 = time.time()
    print("=== AUDIT B HYGIENE, ISOLATION, & LINK VERIFIER ===")
    links = audit_markdown_links()
    iso = audit_zero_shared_code()
    hyg = audit_hygiene_and_readonly()
    corr = audit_corridor_strings()

    print(f"[1] Markdown links: {links['n_md_files']} .md files, {links['total_file_links_checked']} links checked, {links['n_broken']} broken")
    for b in links["broken_links"]:
        print(f"    BROKEN: {b}")
    print(f"[2] Zero-shared-code isolation: {iso['n_scripts_checked']} scripts checked, {iso['n_violations']} violations")
    print(f"[3] Hygiene: pyc/pycache={hyg['n_pyc_or_pycache']}, elf={hyg['n_elf_binaries']}, scratch={hyg['n_scratch_leftovers']}, readonly_git_violations={hyg['n_readonly_git_violations']}")
    print(f"[4] Corridor audit: {corr}")

    all_clean = (
        links["n_broken"] == 0
        and iso["n_violations"] == 0
        and hyg["n_pyc_or_pycache"] == 0
        and hyg["n_elf_binaries"] == 0
        and hyg["n_scratch_leftovers"] == 0
        and hyg["n_readonly_git_violations"] == 0
    )
    res = {
        "all_hygiene_and_links_clean": all_clean,
        "links": links,
        "zero_shared_code": iso,
        "hygiene": hyg,
        "corridor_strings": corr,
        "elapsed_s": time.time() - t0,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"Saved {OUT_JSON} (all_clean={all_clean}, {res['elapsed_s']:.2f}s).")


if __name__ == "__main__":
    main()
