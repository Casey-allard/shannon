#!/usr/bin/env python3
"""Repository layout & bloat diagnostic for the Shannon C7 research repo.

Companion to `research_index.py`. Where `research_index.py --check` is the
*correctness gate* (registry <-> folders <-> generated READMEs agree), this
script is a *visibility report*: it shows where the repo is heavy or oddly
named so a human can decide what to do. It never deletes, moves or renames
anything, and by design exits 0 unless git itself fails, so it cannot fight
the correctness gate.

Run it any time (stdlib only, no venv needed):

    python3 -B scripts/repo_layout_check.py            # human summary
    python3 -B scripts/repo_layout_check.py --json     # machine-readable
    python3 -B scripts/research_index.py --check       # the actual gate

Context: the 2026-12-22 repo-organization pass chose "keep + guardrails".
Existing large binaries and run-exhaust are intentionally KEPT (this is a full
research record); `.gitignore`/`.gitattributes` stop NEW ones. The counts below
are therefore largely *legacy and expected*, reported for awareness, not as
regressions.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

# Robust root discovery, per CONTRIBUTING.md rule 4 (never parents[k] counting).
ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())

COMPUTE_EXTS = {".npz", ".npy"}
TRANSIENT_EXTS = {".stdout", ".stderr", ".err", ".out", ".log"}
LARGE_BYTES = 2 * 1024 * 1024  # 2 MB
DATE_PREFIX = re.compile(r"^\d{4}-\d{2}-\d{2}_")
DOUBLE_DATE = re.compile(r"^\d{4}-\d{2}-\d{2}_\d{4}-\d{2}-\d{2}_")
Dated_SLUG = re.compile(r"^\d{4}-\d{2}-\d{2}_[a-z0-9][a-z0-9_-]*$")
# Phases whose campaigns use the YYYY-MM-DD_<slug> convention.
DATED_PHASES = ("08_open_exploration",)


def tracked_files() -> list[str]:
    proc = subprocess.run(
        ["git", "ls-files", "-z"], cwd=str(ROOT), capture_output=True, check=True
    )
    return [p for p in proc.stdout.decode("utf-8").split("\0") if p]


def human(n: int) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or unit == "TB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{n} B"
        n /= 1024
    return f"{n:.1f} TB"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", action="store_true", help="emit JSON instead of a summary")
    ap.add_argument("--top", type=int, default=10, help="how many offenders to list per section")
    args = ap.parse_args()

    files = tracked_files()
    sizes: dict[str, int] = {}
    for rel in files:
        p = ROOT / rel
        try:
            if p.is_file():
                sizes[rel] = p.stat().st_size
        except OSError:
            pass

    compute = {r: s for r, s in sizes.items() if Path(r).suffix.lower() in COMPUTE_EXTS}
    transient = {r: s for r, s in sizes.items() if Path(r).suffix.lower() in TRANSIENT_EXTS}
    large = {r: s for r, s in sizes.items() if s > LARGE_BYTES}

    # Campaign naming + completeness, read from the filesystem under research/.
    res = ROOT / "research"
    doubled_date: list[str] = []
    bad_slug: list[str] = []
    missing_readme: list[str] = []
    if res.is_dir():
        for phase_dir in sorted(res.iterdir()):
            if not phase_dir.is_dir() or not re.fullmatch(r"\d\d_[a-z0-9_]+", phase_dir.name):
                continue
            for camp in sorted(phase_dir.iterdir()):
                if not camp.is_dir():
                    continue
                name = camp.name
                if DOUBLE_DATE.match(name):
                    doubled_date.append(f"{phase_dir.name}/{name}")
                if phase_dir.name in DATED_PHASES and not Dated_SLUG.match(name):
                    bad_slug.append(f"{phase_dir.name}/{name}")
                # Only the dated phases use README.md as the campaign entry doc
                # (from _template/). Older phases register other entry docs
                # (STAGE*_SUMMARY.md, FINAL_REPORT.md, ...) in campaigns.json,
                # and research_index.py already verifies those exist.
                if phase_dir.name in DATED_PHASES and not (camp / "README.md").is_file():
                    missing_readme.append(f"{phase_dir.name}/{name}")

    # Delegate the correctness gate; report but do not re-implement it.
    gate = subprocess.run(
        [sys.executable, "-B", "scripts/research_index.py", "--check"],
        cwd=str(ROOT), capture_output=True, text=True, check=False,
    )
    gate_ok = gate.returncode == 0
    gate_lines = [ln for ln in gate.stdout.splitlines() if ln.strip()]

    report = {
        "root": str(ROOT),
        "tracked_files": len(files),
        "compute_arrays": {
            "count": len(compute),
            "bytes": sum(compute.values()),
            "top": sorted(compute.items(), key=lambda kv: -kv[1])[: args.top],
            "note": "legacy, kept by the 2026-12-22 keep+guardrails decision; .gitignore blocks new ones",
        },
        "large_files_over_2mb": {
            "count": len(large),
            "bytes": sum(large.values()),
            "top": sorted(large.items(), key=lambda kv: -kv[1])[: args.top],
        },
        "transient_exhaust": {
            "count": len(transient),
            "bytes": sum(transient.values()),
            "note": "legacy, kept; .gitignore blocks new *.stdout/.stderr/.err/.out/.log",
        },
        "naming": {
            "doubled_date_prefix": doubled_date,
            "bad_slug_in_dated_phases": bad_slug,
            "note": "advisory: campaign folders are never renamed (repo rule); flags prevent NEW slips",
        },
        "missing_campaign_readme": missing_readme,
        "missing_campaign_readme_note": "dated phases only; older phases use other registered entry docs, validated by research_index.py",
        "registry_gate": {"ok": gate_ok, "output": gate_lines},
    }

    if args.json:
        print(json.dumps(report, indent=2))
        return 0

    c = report["compute_arrays"]; t = report["transient_exhaust"]; L = report["large_files_over_2mb"]
    print("Shannon repo layout report")
    print(f"  root: {ROOT}")
    print(f"  tracked files: {len(files)}")
    print()
    print(f"  compute arrays (.npz/.npy): {c['count']} files, {human(c['bytes'])}  [legacy, kept; new ones ignored]")
    for r, s in c["top"]:
        print(f"      {human(s):>10}  {r}")
    print()
    print(f"  files > 2 MB: {L['count']} files, {human(L['bytes'])}")
    for r, s in L["top"]:
        print(f"      {human(s):>10}  {r}")
    print()
    print(f"  transient exhaust (.stdout/.stderr/.err/.out/.log): {t['count']} files, {human(t['bytes'])}  [legacy, kept; new ones ignored]")
    print()
    nm = report["naming"]
    print(f"  naming anomalies (advisory, not renamed):")
    print(f"      doubled date prefix: {len(nm['doubled_date_prefix'])}")
    for x in nm["doubled_date_prefix"]:
        print(f"          {x}")
    print(f"      bad slug in dated phases: {len(nm['bad_slug_in_dated_phases'])}")
    for x in nm["bad_slug_in_dated_phases"]:
        print(f"          {x}")
    print()
    print(f"  dated-phase campaigns missing README.md: {len(report['missing_campaign_readme'])}")
    for x in report["missing_campaign_readme"]:
        print(f"          {x}")
    print()
    print(f"  registry gate (research_index.py --check): {'OK' if gate_ok else 'PROBLEMS'}")
    if not gate_ok:
        for ln in gate_lines:
            print(f"      {ln}")
    print()
    verdict = "LAYOUT OK (gate green)" if gate_ok and not missing_readme else "LAYOUT ATTENTION (see above)"
    print(verdict)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())