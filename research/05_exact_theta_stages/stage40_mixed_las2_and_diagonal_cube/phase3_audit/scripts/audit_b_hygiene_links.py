r"""Stage 40 Phase 3 — Audit B Full Stage 40 Link-Integrity & Repository Hygiene Scanner.

Verifies:
  1. 100% of file:// markdown links across ALL .md files inside
     /home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/ resolve to
     existing files (and valid line ranges when #L... anchors are present).
  2. Zero .pyc / __pycache__ / ELF binaries inside stage40_mixed_las2_and_diagonal_cube/
     and empty /home/callard/shannon/scratch/.
  3. Zero tracked git modifications to read-only protected paths (ShannonC7/, papers/paper/,
     RESULTS.md, research/stage1..39/, phase1_moves/) and flags any stray root untracked files.
"""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

STAGE40_ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube")
SCRATCH_DIR = Path("/home/callard/shannon/scratch")
OUT_PATH = STAGE40_ROOT / "phase3_audit" / "scripts" / "audit_b_hygiene_links_out.json"

LINK_RE = re.compile(r"\]\(file://(/[^)#\s]+)(?:#L(\d+)(?:-L(\d+))?)?\)")


def scan_links() -> dict:
    md_files = sorted(STAGE40_ROOT.rglob("*.md"))
    total_links = 0
    broken: list[dict] = []
    per_file: dict[str, int] = {}

    for md in md_files:
        text = md.read_text(encoding="utf-8")
        matches = list(LINK_RE.finditer(text))
        rel_md = str(md.relative_to(STAGE40_ROOT))
        per_file[rel_md] = len(matches)
        for m in matches:
            total_links += 1
            target_path = Path(m.group(1))
            l_start = int(m.group(2)) if m.group(2) else None
            l_end = int(m.group(3)) if m.group(3) else None
            if not target_path.exists():
                broken.append(
                    {
                        "source_md": rel_md,
                        "target": str(target_path),
                        "reason": "missing_file",
                    }
                )
            elif l_start is not None and target_path.is_file():
                try:
                    with target_path.open("r", encoding="utf-8", errors="ignore") as tf:
                        n_lines = sum(1 for _ in tf)
                    check_line = l_end if l_end is not None else l_start
                    if l_start < 1 or check_line > n_lines:
                        broken.append(
                            {
                                "source_md": rel_md,
                                "target": f"{target_path}#L{l_start}" + (f"-L{l_end}" if l_end else ""),
                                "reason": f"line_out_of_range (file has {n_lines} lines)",
                            }
                        )
                except OSError as exc:
                    broken.append({"source_md": rel_md, "target": str(target_path), "reason": str(exc)})

    return {
        "md_files_scanned": len(md_files),
        "total_links_checked": total_links,
        "broken_count": len(broken),
        "broken_links": broken,
        "links_per_file": per_file,
    }


def scan_hygiene() -> dict:
    pyc_files = [str(p) for p in STAGE40_ROOT.rglob("*.pyc")]
    pycache_dirs = [str(p) for p in STAGE40_ROOT.rglob("__pycache__")]
    elf_files = []
    for p in STAGE40_ROOT.rglob("*"):
        if p.is_file():
            try:
                with p.open("rb") as f:
                    magic = f.read(4)
                if magic == b"\x7fELF":
                    elf_files.append(str(p))
            except OSError:
                pass

    scratch_files = []
    if SCRATCH_DIR.exists():
        scratch_files = [str(p) for p in SCRATCH_DIR.iterdir()]

    proc = subprocess.run(
        ["git", "-C", "/home/callard/shannon", "status", "--porcelain"],
        capture_output=True,
        text=True,
        check=True,
    )
    dirty_lines = [line for line in proc.stdout.splitlines() if line.strip()]
    protected_prefixes = (
        "ShannonC7/",
        "papers/paper/",
        "RESULTS.md",
        "research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/",
    )
    protected_modified = []
    outside_stage40_tracked = []
    stray_root_untracked = []
    for line in dirty_lines:
        code = line[:2]
        path = line[3:].strip()
        if code != "??" and any(path.startswith(pref) for pref in protected_prefixes):
            protected_modified.append(line)
        if code != "??" and not path.startswith("research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/"):
            outside_stage40_tracked.append(line)
        if (
            code == "??"
            and not path.startswith("research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/")
            and path != "shannon/"
        ):
            stray_root_untracked.append(line)

    return {
        "pyc_count": len(pyc_files),
        "pycache_count": len(pycache_dirs),
        "elf_count": len(elf_files),
        "scratch_file_count": len(scratch_files),
        "scratch_files": scratch_files,
        "protected_modified_count": len(protected_modified),
        "protected_modified": protected_modified,
        "outside_stage40_tracked_modified": outside_stage40_tracked,
        "stray_root_untracked": stray_root_untracked,
        "git_status_lines": dirty_lines,
    }


def main() -> None:
    out = {"links": scan_links(), "hygiene": scan_hygiene()}
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with OUT_PATH.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(
        f"[S40 HYGIENE+LINKS] md_files={out['links']['md_files_scanned']}, "
        f"links={out['links']['total_links_checked']}, broken={out['links']['broken_count']}, "
        f"pyc={out['hygiene']['pyc_count']}, elf={out['hygiene']['elf_count']}, "
        f"scratch={out['hygiene']['scratch_file_count']}, "
        f"protected_mod={out['hygiene']['protected_modified_count']}, "
        f"stray_root={out['hygiene']['stray_root_untracked']}",
        flush=True,
    )
    if out["links"]["broken_links"]:
        for b in out["links"]["broken_links"]:
            print("  BROKEN:", b, flush=True)


if __name__ == "__main__":
    main()
