#!/usr/bin/env python3
"""Read the active Shannon decision and optionally query prior work. No job submission."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").is_file())
BOARD = ROOT / "docs/RESEARCH_BOARD.md"


def current(board):
    link = re.search(r'^\[Active campaign\]\(([^)]+)\)', board, re.M)
    if not link:
        raise ValueError("Missing Active campaign link in docs/RESEARCH_BOARD.md")
    path = (BOARD.parent / link[1]).resolve()
    if not path.is_relative_to(ROOT / "research") or path.name != "README.md":
        raise ValueError(f"Unexpected campaign path {path}")
    record = json.loads((ROOT / "research/campaigns.json").read_text())
    records = [c for c in record["campaigns"] if
               (c["phase"], c["name"]) == (path.parent.parent.name, path.parent.name)]
    if len(records) != 1 or records[0]["status"] != "active":
        raise ValueError(f"Check registry status for {path}")
    decision = re.search(r'^## Current decision\n(.+?)(?=^## |\Z)', path.read_text(), re.M | re.S)
    if not decision or not decision[1].strip():
        raise ValueError(f"Missing Current decision in {path}")
    print(path.relative_to(ROOT), decision[1].strip(), sep="\n\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prior", nargs="+", metavar="TERM",
                        help="Quoted candidate and primitives. Search both indexes for each term.")
    args = parser.parse_args()
    env = os.environ.copy()
    env.update(CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1")
    problems = []
    def run(*argv):
        sys.stdout.flush()
        if subprocess.run(argv, cwd=ROOT, env=env).returncode:
            problems.append(" ".join(argv))
    run("git","status","-sb")
    run("git","log","-1","--oneline")
    try:
        current(BOARD.read_text())
    except (OSError, ValueError, KeyError) as exc:
        problems.append(str(exc))
    print("\nRead memory/WORKING_STATE.md and docs/RESEARCH_BOARD.md. Check live ownership "
          "before assigning work. Local Git tracking refs can be stale. No jobs started.")
    for term in args.prior or ():
        run(sys.executable, "-B", "scripts/atlas_query.py", "--search", term)
        run(sys.executable, "-B", "scripts/archive_search.py", "--compact", term)
    if problems:
        print("Incomplete handoff or lookup. Inspect directly:", *problems, sep="\n", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
