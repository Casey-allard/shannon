#!/usr/bin/env python3
"""Stage 38 Phase 3 — Audit B: Full Link-Integrity & Repository Hygiene Scanner."""

import json
import os
import re
import subprocess
import time

STAGE38_ROOT = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack"
SCRATCH_ROOT = "/home/callard/shannon/scratch"
LINK_RE = re.compile(r"file:///([^\s)\]>\"'`]+)")


def check_links() -> dict:
    md_files = []
    for root, _, files in os.walk(STAGE38_ROOT):
        for fn in sorted(files):
            if fn.endswith(".md"):
                md_files.append(os.path.join(root, fn))
    md_files.sort()

    total_links = 0
    broken_links = []
    line_range_warnings = []
    per_file = {}

    for path in md_files:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()
        file_links = 0
        file_broken = 0
        for lineno, line in enumerate(lines, start=1):
            for m in LINK_RE.finditer(line):
                total_links += 1
                file_links += 1
                raw = m.group(1)
                # Strip trailing punctuation if any (rare in markdown links)
                anchor = None
                if "#" in raw:
                    fpath_rel, anchor = raw.split("#", 1)
                else:
                    fpath_rel = raw
                fpath = "/" + fpath_rel
                if not os.path.exists(fpath):
                    file_broken += 1
                    broken_links.append({
                        "source_md": path,
                        "source_line": lineno,
                        "target": fpath,
                        "anchor": anchor,
                    })
                elif anchor and re.match(r"^L(\d+)(?:-L(\d+))?$", anchor):
                    lm = re.match(r"^L(\d+)(?:-L(\d+))?$", anchor)
                    l1 = int(lm.group(1))
                    l2 = int(lm.group(2)) if lm.group(2) else l1
                    if os.path.isfile(fpath):
                        with open(fpath, "r", encoding="utf-8", errors="replace") as tf:
                            nlines = sum(1 for _ in tf)
                        if l1 < 1 or l2 > nlines or l1 > l2:
                            line_range_warnings.append({
                                "source_md": path,
                                "source_line": lineno,
                                "target": fpath,
                                "anchor": anchor,
                                "target_lines": nlines,
                            })
        per_file[os.path.relpath(path, STAGE38_ROOT)] = {
            "links": file_links,
            "broken": file_broken,
        }

    return {
        "n_md_files": len(md_files),
        "total_links": total_links,
        "broken_count": len(broken_links),
        "broken_links": broken_links,
        "line_range_warnings": line_range_warnings,
        "per_file": per_file,
    }


def check_hygiene() -> dict:
    pyc_or_pycache = []
    elf_binaries = []
    for root, dirs, files in os.walk(STAGE38_ROOT):
        for d in dirs:
            if d == "__pycache__":
                pyc_or_pycache.append(os.path.join(root, d))
        for fn in files:
            p = os.path.join(root, fn)
            if fn.endswith((".pyc", ".pyo")):
                pyc_or_pycache.append(p)
            else:
                try:
                    with open(p, "rb") as f:
                        hdr = f.read(4)
                    if hdr == b"\x7fELF":
                        elf_binaries.append(p)
                except OSError:
                    pass

    scratch_files = []
    if os.path.isdir(SCRATCH_ROOT):
        for root, _, files in os.walk(SCRATCH_ROOT):
            for fn in files:
                scratch_files.append(os.path.join(root, fn))

    # Git status check (read-only check)
    git_out = subprocess.check_output(
        ["git", "-C", "/home/callard/shannon", "status", "--porcelain"],
        text=True,
    )
    modified_outside_stage38 = []
    for line in git_out.splitlines():
        if not line.strip():
            continue
        rel = line[3:].strip()
        if not rel.startswith("research/05_exact_theta_stages/stage38_full_frontier_attack/"):
            modified_outside_stage38.append(line)

    return {
        "pyc_or_pycache": pyc_or_pycache,
        "elf_binaries": elf_binaries,
        "scratch_files": scratch_files,
        "modified_outside_stage38": modified_outside_stage38,
    }


def main():
    t0 = time.time()
    links = check_links()
    hyg = check_hygiene()
    out = {
        "elapsed_sec": time.time() - t0,
        "links": links,
        "hygiene": hyg,
    }
    out_path = os.path.join(STAGE38_ROOT, "phase3_audit", "audit_b_hygiene_links_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"=== LINK & HYGIENE SCAN: {links['n_md_files']} .md files, "
          f"{links['total_links']} file-URIs, {links['broken_count']} broken, "
          f"{len(links['line_range_warnings'])} line-range warnings ===", flush=True)
    if links["broken_links"]:
        for b in links["broken_links"]:
            print("  BROKEN:", b, flush=True)
    if links["line_range_warnings"]:
        for w in links["line_range_warnings"]:
            print("  LINE_WARN:", w, flush=True)
    print(f"=== HYGIENE: pyc/pycache={len(hyg['pyc_or_pycache'])}, elf={len(hyg['elf_binaries'])}, "
          f"scratch={len(hyg['scratch_files'])}, outside_stage38={len(hyg['modified_outside_stage38'])} ===", flush=True)


if __name__ == "__main__":
    main()
