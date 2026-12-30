#!/usr/bin/env python3
"""Print indexed strategic context from a single Git revision. Never submit a job."""
import argparse
import json
from pathlib import Path
import posixpath
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT).decode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision", default="origin/main",
                        help="local Git ref after fetching (default origin/main)")
    args = parser.parse_args()
    rev = git("rev-parse", "--verify", "--end-of-options", args.revision + "^{commit}").strip()

    def read(path):
        return git("show", rev + ":" + path)

    registry = json.loads(read("research/campaigns.json"))
    matrix = json.loads(read("docs/OBSTRUCTION_MATRIX.json"))
    board = read("docs/RESEARCH_BOARD.md")
    link = re.search(r"^\[Active campaign\]\(([^)]+)\)", board, re.M)
    if not link:
        raise ValueError("Missing board link")
    path = posixpath.normpath(posixpath.join("docs", link[1]))
    active = ["research/{phase}/{name}/README.md".format(**c)
              for c in registry["campaigns"] if c["status"] == "active"]
    if active.count(path) != 1:
        raise ValueError("Check board and registry at " + rev)
    decision = re.search(r"^## Current decision\n(.*?)(?=^## |\Z)", read(path), re.M | re.S)
    if not decision:
        raise ValueError("Missing current decision in " + path)

    campaigns, buckets = registry["campaigns"], matrix["buckets"]
    seams = matrix["open_seams"]
    print("Indexed evidence at", rev, "Treat historical claims as evidence to check.")
    goal = read("docs/RESEARCH_GOAL.md").split("\n## ", 1)[0].strip()
    if not goal:
        raise ValueError("Missing standing objective")
    print(goal)
    print(len(campaigns), "campaigns,", len(buckets), "obstructions,", len(seams), "seam records")
    for p in registry["phases"]:
        print("Phase", p["id"], p["summary"])
    for c in campaigns:
        print("Campaign", c["phase"] + "/" + c["name"], c["status"], c["summary"])
    for b in buckets:
        print("B" + str(b["id"]), b["status"], b["name"], "|", b["killed_mechanism"],
              "| Failed:", b["failed_assumption"], "| Reopen:", b["escape_condition"])
    for s in seams:
        print(s["id"], s["status"], s["title"], "|", s["exact_statement"])
    print("Current decision at", path)
    print(decision[1].strip())
    print("END INDEX", rev)


if __name__ == "__main__":
    main()
