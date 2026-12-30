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


def current(board, *, journal=False, blind=False):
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
    campaign = path.read_text()
    decision = re.search(r'^## Current decision\n(.*?)(?=^## |\Z)', campaign, re.M | re.S)
    if not decision or not decision[1].strip():
        raise ValueError(f"Missing Current decision in {path}")
    if blind:
        # Extract only the explicitly authored prompt. Never fall back to the solution.
        question = re.findall(r'^### Independent question[ \t]*\n(.*?)(?=^### |\Z)',
                              decision[1], re.M | re.S)
        if len(question) != 1 or not question[0].strip():
            raise ValueError("Expected one Independent question in the current decision")
        print(question[0].strip())
        return
    print(path.relative_to(ROOT), decision[1].strip(), sep="\n\n")
    if journal:
        evidence = re.search(r'^## Evidence\n(.*?)(?=^## |\Z)', campaign, re.M | re.S)
        if evidence and evidence[1].strip():
            print("\n## Evidence\n", evidence[1].strip(), sep="\n")
        else:
            print("\nNo separate Evidence section. Consult the campaign and its Git history.")
        print(f"\nHistory: git log --oneline origin/main -- {path.parent.relative_to(ROOT)}/")
    else:
        print("\nResearch journal: python3 -B scripts/shannon_turn.py --journal")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blind", action="store_true",
                        help="Print just the independent question from the local decision. "
                             "Coordinator verifies upstream with the normal command first.")
    parser.add_argument("--journal", action="store_true",
                        help="Also print the active campaign's evidence and history lookup.")
    parser.add_argument("--prior", nargs="+", metavar="TERM",
                        help="Quoted candidate and primitives. Search both indexes for each term.")
    args = parser.parse_args()
    if args.blind:
        if args.journal or args.prior:
            parser.error("--blind cannot include the journal or prior search")
        try:
            current(BOARD.read_text(), blind=True)
        except (OSError, ValueError, KeyError) as exc:
            parser.error(str(exc))
        return 0
    env = os.environ.copy()
    env.update(CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1")
    problems = []
    def run(*argv):
        sys.stdout.flush()
        if subprocess.run(argv, cwd=ROOT, env=env).returncode:
            problems.append(" ".join(argv))
    print("Source of truth: https://github.com/Casey-allard/shannon/tree/main")
    run("git", "status", "-sb")
    run("git", "log", "-1", "--oneline")
    remote = subprocess.run(["git", "ls-remote", "origin", "refs/heads/main"],
                            cwd=ROOT, env={**env, "GIT_TERMINAL_PROMPT": "0"},
                            text=True, stdout=subprocess.PIPE)
    local = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    if remote.returncode or not remote.stdout.strip():
        problems.append("Could not verify origin/main. The decision below is local only.")
    elif local != remote.stdout.split()[0]:
        problems.append("HEAD differs from origin/main. Fetch and inspect both histories before integration.")
    else:
        print("HEAD matches origin/main at", local)
    if problems:
        print("Unverified local snapshot. See docs/SHANNON_WORKFLOW.md.")
    try:
        current(BOARD.read_text(), journal=args.journal)
    except (OSError, ValueError, KeyError) as exc:
        problems.append(str(exc))
    print("\nRead docs/RESEARCH_GOAL.md, memory/WORKING_STATE.md and docs/RESEARCH_BOARD.md. Check live ownership "
          "before assigning work. See docs/SHANNON_WORKFLOW.md. No jobs started.")
    for term in args.prior or ():
        run(sys.executable, "-B", "scripts/atlas_query.py", "--search", term)
        run(sys.executable, "-B", "scripts/archive_search.py", "--compact", term)
    if problems:
        print("Incomplete handoff or lookup. Inspect directly:", *problems, sep="\n", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
