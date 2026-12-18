#!/usr/bin/env python3
"""Sync or verify the Live Research Dashboard in README.md from stats.json and ShannonC7/*.lean."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATS_PATH = ROOT / "stats.json"
README_PATH = ROOT / "README.md"
SHANNON_DIR = ROOT / "ShannonC7"

START_MARKER = "<!-- LIVE_STATS_START -->"
END_MARKER = "<!-- LIVE_STATS_END -->"


def validate_stats_against_lean(stats: dict) -> list[str]:
    errors: list[str] = []
    checks = [
        ("W2BLower.lean", "c7_lower_num_w2b", str(stats["corridor"]["lower_num"])),
        ("W2BLower.lean", "c7_lower_den_w2b", str(stats["corridor"]["lower_den"])),
        ("ComplementLower.lean", "c7_compl_lower_num", str(stats["complement_corridor"]["lower_num"])),
    ]
    for fname, decl, val in checks:
        text = (SHANNON_DIR / fname).read_text(encoding="utf-8")
        if not re.search(rf"def\s+{re.escape(decl)}\s*:\s*ℕ\s*:=\s*{re.escape(val)}\b", text):
            errors.append(f"{fname}: mismatch for {decl} == {val}")

    cubic_text = (SHANNON_DIR / "CubicBounds.lean").read_text(encoding="utf-8")
    up_num = str(stats["corridor"]["upper_rational_num"])
    if up_num not in cubic_text:
        errors.append(f"CubicBounds.lean missing upper numerator {up_num}")

    pow_checks = [
        ("SmallPowers.lean", "3", 1, "lean_lower"),
        ("SmallPowers.lean", "10", 2, "lean_lower"),
        ("AlphaC7Cube.lean", "33", 3, "lean_lower"),
        ("AlphaC7Quad.lean", "114", 4, "lean_upper"),
        ("AlphaC7Quad.lean", "399", 5, "lean_upper"),
        ("Pow6Lower.lean", "1109", 6, "lean_lower"),
        ("Pow8Lower.lean", "12119", 8, "lean_lower"),
        ("Pow9Lower.lean", "39652", 9, "lean_lower"),
        ("Pow20Lower.lean", "134753", 10, "lean_lower"),
        ("Pow15to19Lower.lean", "49496279", 15, "lean_lower"),
        ("Pow15to19Lower.lean", "150928469", 16, "lean_lower"),
        ("Pow15to19Lower.lean", "499837158", 17, "lean_lower"),
        ("Pow15to19Lower.lean", "1638223423", 18, "lean_lower"),
        ("Pow15to19Lower.lean", "5352795852", 19, "lean_lower"),
        ("Pow20Lower.lean", "18184254657", 20, "lean_lower"),
    ]
    by_d = {row["d"]: row for row in stats["finite_powers"]}
    for fname, expected_num, d, key in pow_checks:
        actual = str(by_d[d][key])
        if actual != expected_num:
            errors.append(f"stats.json d={d} {key}={actual} != {expected_num}")
        text = (SHANNON_DIR / fname).read_text(encoding="utf-8")
        if expected_num not in text:
            errors.append(f"{fname} missing {expected_num}")
    return errors


def render_dashboard(stats: dict) -> str:
    c = stats["corridor"]
    cc = stats["complement_corridor"]
    lv = stats["lean_verification"]
    lines = [
        START_MARKER,
        f"*Last synced: `{stats['updated_utc']}` | Toolchain: `{stats['lean_toolchain']}` (`Mathlib {stats['mathlib_rev']}`) | Kernel Axioms: `{{propext, Classical.choice, Quot.sound}}` (`{lv['sorry_count']}` sorry, `{lv['native_decide_count']}` native_decide)*",
        "",
        "### Quick Links",
        "- **Compiled Paper PDF:** [`papers/paper/main.pdf`](papers/paper/main.pdf) (`15` pages) · **LaTeX Source:** [`papers/paper/main.tex`](papers/paper/main.tex) · **arXiv Bundle:** [`papers/paper/arxiv_source.tar.gz`](papers/paper/arxiv_source.tar.gz)",
        "- **Canonical Breakthrough Log:** [`BREAKTHROUGHS.md`](BREAKTHROUGHS.md) · **Machine-Readable Stats:** [`stats.json`](stats.json) · **Full Theorem Summary:** [`RESULTS.md`](RESULTS.md)",
        "",
        "### Live Asymptotic Corridor",
        "",
        "| Problem | Certified Lower Bound (Tier I Lean 4) | Certified Upper Bound (Tier I Lean 4) | Width | Status vs. Prior Literature |",
        "|---|---|---|---|---|",
        f"| **$\\Theta(C_7)$** | **`{c['lower_num']} / 10^15`** (`{c['lower_decimal']}`, `d={c['lower_dim']}`) | **`7*cos(pi/7)/(1+cos(pi/7))`** (`< {c['upper_rational_num']} / 10^12`, `≈ {c['upper_approx']}`) | `{c['width_approx']}` | `{c['gain_over_polak_schrijver']}` vs. Polak–Schrijver; beats BPZ v2 & Tandon |",
        f"| **$\\Theta(\\overline{{C_7}})$** | **`{cc['lower_num']} / 10^15`** (`{cc['lower_decimal']}`, `d={cc['lower_dim']}`) | **`1 + sec(pi/7)`** (`≈ {cc['upper_approx']}`) | `~0.073334` | Strictly beats Bohman–Holzman (`17^(1/4) ≈ {cc['bohman_holzman_approx']}`) |",
        "",
        "### Finite-Power Frontier (`α(C_7^⊠d)`) — Tier I (Lean 4) vs. Tier II (Exact-Integer)",
        "",
        "| $d$ | Lean 4 Certified (Tier I) | Exact-Integer Frontier (Tier II) | Frontier Rate | Lean Declaration / Reference |",
        "|---:|---|---|---:|---|",
    ]
    for row in stats["finite_powers"]:
        d = row["d"]
        ll, lu = row["lean_lower"], row["lean_upper"]
        fl, fu = row["exact_frontier_lower"], row["exact_frontier_upper"]
        if ll is not None and lu is not None:
            lean_str = f"`= {ll:,}`" if ll == lu else f"`{ll:,} .. {lu:,}`"
        elif ll is not None:
            lean_str = f"`>= {ll:,}`"
        else:
            lean_str = "—"

        if fl is not None and fu is not None:
            front_str = f"`= {fl:,}`" if fl == fu else f"`{fl:,} .. {fu:,}`"
        elif fl is not None:
            front_str = f"`>= {fl:,}`"
        else:
            front_str = "—"

        decl = f"`{row['lean_decl']}`" if row["lean_decl"] else row["tier"]
        lines.append(f"| {d} | {lean_str} | {front_str} | `{row['rate_approx']}` | {decl} |")

    lines.extend(
        [
            "",
            "### Recent Verified Milestones",
            "",
            "| ID | Tier | Summary | Reference |",
            "|---|---|---|---|",
        ]
    )
    for b in stats["breakthroughs"]:
        lines.append(f"| `{b['id']}` | {b['tier']} | {b['summary']} | `{b['ref']}` |")

    lines.extend(
        [
            "",
            f"- **Active Research Tracks:** Sprint 4 Cracks 1–3 (`{stats['research_tracks']['sprint_4_cracks']}`); Sprint 5 (`{stats['research_tracks']['sprint_5_socratic_frontier']}`)",
            END_MARKER,
        ]
    )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Verify README.md and stats.json are synced with Lean sources")
    args = parser.parse_args()

    stats = json.loads(STATS_PATH.read_text(encoding="utf-8"))
    errors = validate_stats_against_lean(stats)
    if errors:
        for e in errors:
            print(f"[update_live_stats] ERROR: {e}", file=sys.stderr)
        return 1

    readme = README_PATH.read_text(encoding="utf-8")
    if START_MARKER not in readme or END_MARKER not in readme:
        print("[update_live_stats] ERROR: Missing LIVE_STATS markers in README.md", file=sys.stderr)
        return 1

    block = render_dashboard(stats)
    updated = re.sub(
        re.escape(START_MARKER) + r".*?" + re.escape(END_MARKER),
        lambda _: block,
        readme,
        flags=re.DOTALL,
    )

    if args.check:
        if updated != readme:
            print("[update_live_stats] ERROR: README.md live dashboard is out of date; run python3 -B scripts/update_live_stats.py", file=sys.stderr)
            return 1
        print("[update_live_stats] OK: stats.json and README.md match ShannonC7/*.lean.")
        return 0

    README_PATH.write_text(updated, encoding="utf-8")
    print("[update_live_stats] Updated README.md live dashboard cleanly.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
