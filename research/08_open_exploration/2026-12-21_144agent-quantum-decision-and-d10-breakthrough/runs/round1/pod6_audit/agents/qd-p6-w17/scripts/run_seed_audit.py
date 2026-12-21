#!/usr/bin/env python3
"""Fresh pinned-verifier audit of every campaign seed file.

Worker: qd-p6-w17 (Pod 6, independent adversarial auditor)
Campaign: 2026-12-21_144agent-quantum-decision-and-d10-breakthrough

What this script does (stdlib only, deterministic apart from timings):

1. Lists ``campaign_root/seeds/`` and records size + SHA-256 of every file.
2. Runs ``checks/verify_lower_and_quantum.py --schema`` and ``--selftest``
   fresh as subprocesses, capturing exact stdout/stderr/exit code.
3. For every JSON seed witness, runs the pinned verifier FRESH as a
   subprocess (``--witness <seed> --json-out <report>``), capturing exact
   stdout/stderr/exit code and wall-clock duration.
4. The two raw whitespace-separated coordinate seed files
   (``d5_M367.txt``, ``d8_M12143.txt``) are not JSON witnesses.  They are
   wrapped VERBATIM (no coordinate is changed, added, removed or reordered)
   into ``kind: discrete_z7`` witness JSONs under this agent's ``wrappers/``
   directory, and those wrappers are then verified fresh the same way.  The
   wrapper carries the source seed path and seed SHA-256 in its metadata.
5. Writes exact captured stdout/stderr + runner metadata for every
   subprocess under ``out/raw/``, and a consolidated ``out/summary.json`` and
   ``out/SUMMARY.md``.

All writes stay under this agent's directory.  The child environment pins
``CUDA_VISIBLE_DEVICES=""``, ``PYTHONDONTWRITEBYTECODE=1`` and a TMPDIR
inside this agent's directory.  No git, no installs, no network.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
VERIFIER_REL = "checks/verify_lower_and_quantum.py"
EXPECTED_VERIFIER_SHA256 = (
    "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
)
D10_EXPECTED_SHA256 = (
    "c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b"
)
D10_EXPECTED_M = 134705

# Expected (d, M) for each seed file, from the campaign brief / file names.
SEED_EXPECTATIONS = {
    "d5_M367.txt": {"d": 5, "M": 367},
    "d6_M1120.json": {"d": 6, "M": 1120},
    "d8_M12143.txt": {"d": 8, "M": 12143},
    "d10_M134705.json": {"d": 10, "M": 134705},
}

AGENT_DIR = Path(__file__).resolve().parent.parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
SEEDS_DIR = CAMPAIGN_ROOT / "seeds"
VERIFIER = CAMPAIGN_ROOT / VERIFIER_REL
OUT_DIR = AGENT_DIR / "out"
RAW_DIR = OUT_DIR / "raw"
WRAPPERS_DIR = AGENT_DIR / "wrappers"
TMP_DIR = AGENT_DIR / "tmp_work"


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(path: Path) -> str:
    """Path relative to the campaign root (POSIX form) for portable records."""
    return path.resolve().relative_to(CAMPAIGN_ROOT.resolve()).as_posix()


def child_env() -> dict:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["TMPDIR"] = str(TMP_DIR)
    return env


def run_capture(cmd, prefix: str, extra_meta=None):
    """Run one subprocess fresh, capture exact bytes + exit code + timing."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    started = now_utc()
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=str(CAMPAIGN_ROOT),
        env=child_env(),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=1800,
    )
    duration_s = time.perf_counter() - t0
    finished = now_utc()
    stdout_path = RAW_DIR / (prefix + ".stdout")
    stderr_path = RAW_DIR / (prefix + ".stderr")
    stdout_path.write_bytes(proc.stdout)
    stderr_path.write_bytes(proc.stderr)
    meta = {
        "label": prefix,
        "command": [str(c) for c in cmd],
        "cwd": str(CAMPAIGN_ROOT),
        "env_pins": {
            "CUDA_VISIBLE_DEVICES": "",
            "PYTHONDONTWRITEBYTECODE": "1",
            "TMPDIR": str(TMP_DIR),
        },
        "started_utc": started,
        "finished_utc": finished,
        "duration_s": round(duration_s, 6),
        "exit_code": proc.returncode,
        "stdout_bytes": len(proc.stdout),
        "stderr_bytes": len(proc.stderr),
        "stdout_sha256": sha256_bytes(proc.stdout),
        "stderr_sha256": sha256_bytes(proc.stderr),
        "stdout_path": rel(stdout_path),
        "stderr_path": rel(stderr_path),
    }
    if extra_meta:
        meta.update(extra_meta)
    meta_path = RAW_DIR / (prefix + ".runner.json")
    meta_path.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    meta["runner_meta_path"] = rel(meta_path)
    return proc, duration_s, meta


def parse_coordinate_seed(path: Path):
    """Parse a raw whitespace-separated coordinate seed strictly.

    Comment lines beginning with '#' and blank lines are skipped and counted.
    Every other line must consist of base-10 integer tokens in [0, 6], all rows
    with the same width.  Coordinates are returned verbatim in file order.
    """
    rows = []
    comments = []
    blank_lines = 0
    text = path.read_text(encoding="utf-8")
    for lineno, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if not stripped:
            blank_lines += 1
            continue
        if stripped.startswith("#"):
            comments.append({"line": lineno, "text": line})
            continue
        tokens = stripped.split()
        vals = []
        for tok in tokens:
            if not tok.isdigit():
                raise ValueError(f"{path.name}:{lineno}: non-digit token {tok!r}")
            v = int(tok)
            if not (0 <= v <= 6):
                raise ValueError(f"{path.name}:{lineno}: coordinate {v} outside [0,6]")
            vals.append(v)
        rows.append(vals)
    widths = sorted({len(r) for r in rows})
    if len(widths) != 1:
        raise ValueError(f"{path.name}: inconsistent row widths {widths}")
    return rows, widths[0], comments, blank_lines


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    WRAPPERS_DIR.mkdir(parents=True, exist_ok=True)
    TMP_DIR.mkdir(parents=True, exist_ok=True)

    if not VERIFIER.is_file():
        raise SystemExit(f"missing verifier: {VERIFIER}")
    if not SEEDS_DIR.is_dir():
        raise SystemExit(f"missing seeds dir: {SEEDS_DIR}")

    # ---- verifier identity -------------------------------------------------
    verifier_sha = sha256_file(VERIFIER)
    verifier_stat = VERIFIER.stat()
    verifier_info = {
        "path": VERIFIER_REL,
        "sha256": verifier_sha,
        "expected_sha256": EXPECTED_VERIFIER_SHA256,
        "sha256_matches_documented_v110": verifier_sha == EXPECTED_VERIFIER_SHA256,
        "size_bytes": verifier_stat.st_size,
        "mtime_utc": datetime.fromtimestamp(verifier_stat.st_mtime, timezone.utc).isoformat(),
    }

    # ---- fresh --schema ----------------------------------------------------
    schema_cmd = [PYTHON, "-B", "-W", "error", VERIFIER_REL, "--schema"]
    schema_proc, schema_dur, schema_meta = run_capture(schema_cmd, "verifier_schema")
    schema_obj = None
    try:
        schema_obj = json.loads(schema_proc.stdout)
    except Exception as exc:  # pragma: no cover - evidence path
        schema_obj = {"_parse_error": repr(exc)}
    schema_summary = {
        "exit_code": schema_proc.returncode,
        "duration_s": round(schema_dur, 6),
        "tool": schema_obj.get("tool") if isinstance(schema_obj, dict) else None,
        "version": schema_obj.get("version") if isinstance(schema_obj, dict) else None,
        "stdout_path": rel(RAW_DIR / "verifier_schema.stdout"),
        "stderr_path": rel(RAW_DIR / "verifier_schema.stderr"),
        "runner_meta_path": schema_meta["runner_meta_path"],
    }

    # ---- fresh --selftest --------------------------------------------------
    selftest_cmd = [PYTHON, "-B", "-W", "error", VERIFIER_REL, "--selftest"]
    st_proc, st_dur, st_meta = run_capture(selftest_cmd, "verifier_selftest")
    st_obj = None
    try:
        st_obj = json.loads(st_proc.stdout)
    except Exception as exc:  # pragma: no cover
        st_obj = {"_parse_error": repr(exc)}
    st_block = st_obj.get("selftest", {}) if isinstance(st_obj, dict) else {}
    st_tests = st_block.get("tests", []) if isinstance(st_block, dict) else []
    selftest_summary = {
        "exit_code": st_proc.returncode,
        "duration_s": round(st_dur, 6),
        "report_ok": st_obj.get("ok") if isinstance(st_obj, dict) else None,
        "selftest_ok": st_block.get("ok") if isinstance(st_block, dict) else None,
        "tests_total": len(st_tests),
        "tests_matched": sum(1 for t in st_tests if t.get("matched")),
        "tests_unmatched": [t.get("name") for t in st_tests if not t.get("matched")],
        "stdout_path": rel(RAW_DIR / "verifier_selftest.stdout"),
        "stderr_path": rel(RAW_DIR / "verifier_selftest.stderr"),
        "runner_meta_path": st_meta["runner_meta_path"],
    }

    # ---- seed inventory ----------------------------------------------------
    seed_names = sorted(p.name for p in SEEDS_DIR.iterdir() if p.is_file())
    inventory = []
    for name in seed_names:
        p = SEEDS_DIR / name
        stat = p.stat()
        with p.open("rb") as fh:
            head = fh.read(120)
        inventory.append(
            {
                "file": name,
                "path": rel(p),
                "size_bytes": stat.st_size,
                "sha256": sha256_file(p),
                "mtime_utc": datetime.fromtimestamp(stat.st_mtime, timezone.utc).isoformat(),
                "first_bytes_repr": repr(head[:80]),
                "looks_like_json_object": head.lstrip().startswith(b"{"),
                "expected": SEED_EXPECTATIONS.get(name),
            }
        )
    unexpected_seed_files = [n for n in seed_names if n not in SEED_EXPECTATIONS]
    missing_expected_seed_files = [n for n in SEED_EXPECTATIONS if n not in seed_names]

    # ---- verify each seed --------------------------------------------------
    records = []
    for name in seed_names:
        p = SEEDS_DIR / name
        seed_sha = sha256_file(p)
        seed_bytes = p.stat().st_size
        expect = SEED_EXPECTATIONS.get(name, {})
        stem = p.stem
        is_json = False
        try:
            with p.open("rb") as fh:
                first = fh.read(64).lstrip()
            is_json = first.startswith(b"{")
        except Exception:
            is_json = False

        wrap_info = None
        if is_json:
            witness_path = p
            witness_sha = seed_sha
        else:
            rows, d, comments, blank_lines = parse_coordinate_seed(p)
            claimed_M = len(rows)
            witness_id = f"qd-p6-w17-wrapped-seed-{stem}-v1"
            wrapper = {
                "witness_id": witness_id,
                "kind": "discrete_z7",
                "d": d,
                "claimed_M": claimed_M,
                "points": rows,
                "source": {
                    "pod": "pod6_audit",
                    "agent": "qd-p6-w17",
                    "method": (
                        "verbatim wrap of raw whitespace-separated seed coordinates "
                        "for pinned verifier v1.1.0"
                    ),
                },
                "notes": (
                    f"Derived wrapper only: every coordinate of seeds/{name} was copied "
                    "verbatim in file order; comment/blank lines skipped. "
                    f"seed_path=seeds/{name}; seed_sha256={seed_sha}; "
                    f"comment_lines={len(comments)}; blank_lines={blank_lines}. "
                    "No claim or coordinate was altered."
                ),
            }
            wrapper_path = WRAPPERS_DIR / f"{stem}.witness.json"
            wrapper_path.write_text(
                json.dumps(wrapper, sort_keys=False, separators=(",", ":")) + "\n",
                encoding="utf-8",
            )
            witness_path = wrapper_path
            witness_sha = sha256_file(wrapper_path)
            wrap_info = {
                "raw_seed_path": rel(p),
                "raw_seed_sha256": seed_sha,
                "wrapper_path": rel(wrapper_path),
                "wrapper_sha256": witness_sha,
                "parsed_rows": claimed_M,
                "parsed_d": d,
                "comment_lines": comments,
                "blank_lines": blank_lines,
                "verbatim_coordinate_preservation": True,
            }

        report_path = OUT_DIR / f"{stem}.verify_report.json"
        cmd = [
            PYTHON,
            "-B",
            "-W",
            "error",
            VERIFIER_REL,
            "--witness",
            rel(witness_path),
            "--json-out",
            rel(report_path),
        ]
        prefix = f"seed_{stem}"
        proc, dur, meta = run_capture(
            cmd,
            prefix,
            extra_meta={
                "seed_path": rel(p),
                "witness_path": rel(witness_path),
            },
        )
        parse_error = None
        try:
            report = json.loads(proc.stdout)
        except Exception as exc:
            report = None
            parse_error = repr(exc)

        results = report.get("results", []) if isinstance(report, dict) else []
        result = results[0] if results else {}
        checks = result.get("checks", [])
        failed_checks = [c.get("name") for c in checks if not c.get("ok")]
        details = result.get("details", {})
        bound = details.get("bound_certificate", {})
        json_out_matches_stdout = None
        if report_path.is_file():
            json_out_matches_stdout = report_path.read_bytes() == proc.stdout

        rec = {
            "seed_file": name,
            "seed_path": rel(p),
            "seed_bytes": seed_bytes,
            "seed_sha256": seed_sha,
            "witness_format": "json_witness_direct" if is_json else "raw_txt_wrapped_verbatim",
            "witness_path": rel(witness_path),
            "witness_sha256": witness_sha,
            "wrapper": wrap_info,
            "kind": result.get("kind"),
            "witness_id": result.get("id"),
            "d_declared": details.get("d"),
            "claimed_M": details.get("claimed_M"),
            "verified_M": details.get("len_points"),
            "unique_points": None,
            "accepted": result.get("accepted"),
            "ok": result.get("ok"),
            "status": result.get("status"),
            "failed_checks": failed_checks,
            "checks_total": len(checks),
            "checks_passed": sum(1 for c in checks if c.get("ok")),
            "check_outcomes": {c.get("name"): bool(c.get("ok")) for c in checks},
            "beats_certified_baseline": details.get("beats_certified_baseline"),
            "root_M": bound.get("root_M"),
            "minimal_integer_M_to_beat_baseline": bound.get("minimal_integer_M_to_beat_baseline"),
            "meets_or_exceeds_minimal_target": bound.get("meets_or_exceeds_minimal_target"),
            "verifier_reported_sha256": details.get("sha256"),
            "verifier_reported_sha256_equals_witness_sha": (
                details.get("sha256") == witness_sha
            ),
            "verifier_reported_sha256_equals_seed_sha": (
                details.get("sha256") == seed_sha
            ),
            "exit_code": proc.returncode,
            "duration_s": round(dur, 6),
            "stdout_path": meta["stdout_path"],
            "stderr_path": meta["stderr_path"],
            "runner_meta_path": meta["runner_meta_path"],
            "verify_report_path": rel(report_path),
            "stdout_matches_json_out": json_out_matches_stdout,
            "stdout_sha256": meta["stdout_sha256"],
            "stderr_bytes": meta["stderr_bytes"],
            "parse_error": parse_error,
            "expected_d": expect.get("d"),
            "expected_M": expect.get("M"),
            "d_matches_expected": details.get("d") == expect.get("d") if expect else None,
            "M_matches_expected": (
                details.get("len_points") == expect.get("M") if expect else None
            ),
        }
        if name == "d10_M134705.json":
            rec["expected_sha256"] = D10_EXPECTED_SHA256
            rec["expected_M_from_assignment"] = D10_EXPECTED_M
            rec["seed_sha256_matches_expected"] = seed_sha == D10_EXPECTED_SHA256
            rec["verifier_reported_sha256_matches_expected"] = (
                details.get("sha256") == D10_EXPECTED_SHA256
            )
            rec["verified_M_matches_expected"] = details.get("len_points") == D10_EXPECTED_M
        records.append(rec)

    # ---- confirmation block ------------------------------------------------
    by_name = {r["seed_file"]: r for r in records}

    def _conf(name):
        r = by_name.get(name)
        if r is None:
            return {"present": False}
        return {
            "present": True,
            "verified_M": r["verified_M"],
            "d": r["d_declared"],
            "accepted": r["accepted"],
            "status": r["status"],
            "failed_checks": r["failed_checks"],
            "seed_sha256": r["seed_sha256"],
            "witness_path": r["witness_path"],
            "exit_code": r["exit_code"],
            "duration_s": r["duration_s"],
            "beats_certified_baseline": r["beats_certified_baseline"],
        }

    confirmations = {
        "verifier_sha256_matches_documented_v110": verifier_info[
            "sha256_matches_documented_v110"
        ],
        "verifier_sha256": verifier_sha,
        "selftest": selftest_summary,
        "d10_M134705": _conf("d10_M134705.json"),
        "d5_M367": _conf("d5_M367.txt"),
        "d6_M1120": _conf("d6_M1120.json"),
        "d8_M12143": _conf("d8_M12143.txt"),
    }
    if "d10_M134705.json" in by_name:
        r10 = by_name["d10_M134705.json"]
        confirmations["d10_M134705"]["expected_sha256"] = D10_EXPECTED_SHA256
        confirmations["d10_M134705"]["seed_sha256_matches_expected"] = r10[
            "seed_sha256_matches_expected"
        ]
        confirmations["d10_M134705"]["verifier_reported_sha256"] = r10[
            "verifier_reported_sha256"
        ]
        confirmations["d10_M134705"]["verifier_reported_sha256_matches_expected"] = r10[
            "verifier_reported_sha256_matches_expected"
        ]

    all_records_accepted = all(r["accepted"] is True for r in records)
    all_exit_zero = all(r["exit_code"] == 0 for r in records)
    all_no_failed = all(not r["failed_checks"] for r in records)

    summary = {
        "agent": "qd-p6-w17",
        "pod": "pod6_audit",
        "generated_utc": now_utc(),
        "campaign_root": str(CAMPAIGN_ROOT),
        "python": PYTHON,
        "verifier": verifier_info,
        "schema_run": schema_summary,
        "selftest_run": selftest_summary,
        "seed_inventory": inventory,
        "unexpected_seed_files": unexpected_seed_files,
        "missing_expected_seed_files": missing_expected_seed_files,
        "records": records,
        "confirmations": confirmations,
        "overall": {
            "seeds_found": len(seed_names),
            "witnesses_verified": len(records),
            "all_accepted": all_records_accepted,
            "all_exit_code_zero": all_exit_zero,
            "all_failed_checks_empty": all_no_failed,
            "total_verifier_witness_duration_s": round(
                sum(r["duration_s"] for r in records), 6
            ),
        },
    }

    (OUT_DIR / "seed_inventory.json").write_text(
        json.dumps(
            {"generated_utc": summary["generated_utc"], "seeds_dir": "seeds", "files": inventory},
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    (OUT_DIR / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    # ---- human summary table ----------------------------------------------
    md = []
    md.append("# qd-p6-w17 — fresh pinned-verifier seed audit (summary)")
    md.append("")
    md.append(f"- Generated (UTC): `{summary['generated_utc']}`")
    md.append(f"- Pinned verifier: `{VERIFIER_REL}` v1.1.0, sha256 `{verifier_sha}`")
    md.append(
        f"- Verifier SHA-256 matches documented v1.1.0: "
        f"**{verifier_info['sha256_matches_documented_v110']}**"
    )
    md.append(
        f"- Verifier `--selftest`: exit {st_proc.returncode}, "
        f"{selftest_summary['tests_matched']}/{selftest_summary['tests_total']} matched, "
        f"{selftest_summary['duration_s']} s"
    )
    md.append("")
    md.append("## Seed files (campaign_root/seeds/, SHA-256 of bytes as stored)")
    md.append("")
    md.append("| Seed file | Bytes | SHA-256 | Format |")
    md.append("|---|---:|---|---|")
    for r in records:
        fmt = "JSON witness (run directly)" if r["witness_format"] == "json_witness_direct" else "raw coordinates (wrapped verbatim)"
        md.append(f"| `{r['seed_path']}` | {r['seed_bytes']} | `{r['seed_sha256']}` | {fmt} |")
    md.append("")
    md.append("## Fresh pinned-verifier results")
    md.append("")
    md.append(
        "| Seed | kind | d | claimed M | verified M | accepted | status | failed checks | beats baseline | exit | duration (s) |"
    )
    md.append("|---|---|---:|---:|---:|---|---|---|---|---:|---:|")
    for r in records:
        failed = ", ".join(r["failed_checks"]) if r["failed_checks"] else "none"
        md.append(
            f"| `{r['seed_file']}` | {r['kind']} | {r['d_declared']} | {r['claimed_M']} | "
            f"{r['verified_M']} | {r['accepted']} | {r['status']} | {failed} | "
            f"{r['beats_certified_baseline']} | {r['exit_code']} | {r['duration_s']} |"
        )
    md.append("")
    md.append("## Confirmations")
    md.append("")
    r10 = by_name.get("d10_M134705.json")
    if r10:
        md.append(
            f"- **d10 M134705**: seed SHA-256 `{r10['seed_sha256']}` "
            f"({'MATCHES' if r10.get('seed_sha256_matches_expected') else 'DOES NOT MATCH'} "
            f"expected `{D10_EXPECTED_SHA256}`); verifier-reported SHA-256 "
            f"`{r10['verifier_reported_sha256']}`; verified M = **{r10['verified_M']}**; "
            f"accepted = **{r10['accepted']}**; status = **{r10['status']}**; "
            f"failed checks = {r10['failed_checks'] or 'none'}."
        )
    for nm in ("d5_M367.txt", "d6_M1120.json", "d8_M12143.txt"):
        r = by_name.get(nm)
        if r:
            md.append(
                f"- **{nm}**: verified d = **{r['d_declared']}**, verified M = "
                f"**{r['verified_M']}**; accepted = **{r['accepted']}**; status = "
                f"**{r['status']}**; failed checks = {r['failed_checks'] or 'none'}; "
                f"beats certified baseline = {r['beats_certified_baseline']} "
                f"(minimal integer M to beat baseline at this d: "
                f"{r['minimal_integer_M_to_beat_baseline']})."
            )
    md.append("")
    md.append("## Method notes")
    md.append("")
    md.append(
        "- Each witness was verified by a **fresh subprocess** of the pinned verifier "
        "(`python3 -B -W error checks/verify_lower_and_quantum.py --witness <path> "
        "--json-out <report>`), with `CUDA_VISIBLE_DEVICES=\"\"`, "
        "`PYTHONDONTWRITEBYTECODE=1`, and `TMPDIR` inside this agent directory."
    )
    md.append(
        "- Exact child stdout/stderr bytes are stored under `out/raw/seed_*.stdout` and "
        "`out/raw/seed_*.stderr`; per-run commands, timestamps, exit codes and timings "
        "are in `out/raw/seed_*.runner.json`; the verifier's `--json-out` reports are "
        "`out/<seed>.verify_report.json` and were checked byte-identical to stdout."
    )
    md.append(
        "- `d5_M367.txt` and `d8_M12143.txt` are raw whitespace-separated coordinate files, "
        "not JSON witnesses; they were wrapped verbatim (no coordinate changed or "
        "reordered) under `wrappers/`, and the wrappers were verified. `d6_M1120.json` and "
        "`d10_M134705.json` are JSON `discrete_z7` witnesses and were passed to the "
        "verifier directly from `seeds/`."
    )
    md.append(
        "- For each witness the pinned verifier ran both independent exact checks: "
        "big-int bitmask/grid (`conflict_bigint_bitmask`) and direct bucketed cyclic "
        "Chebyshev (`conflict_direct_cyclic`), plus schema, uniqueness, method-agreement "
        "and exact rational bound-certificate checks."
    )
    md.append("")
    (OUT_DIR / "SUMMARY.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    # ---- console digest ----------------------------------------------------
    print(json.dumps(
        {
            "overall": summary["overall"],
            "confirmations": confirmations,
            "unexpected_seed_files": unexpected_seed_files,
            "missing_expected_seed_files": missing_expected_seed_files,
            "outputs": {
                "summary_json": rel(OUT_DIR / "summary.json"),
                "summary_md": rel(OUT_DIR / "SUMMARY.md"),
                "seed_inventory_json": rel(OUT_DIR / "seed_inventory.json"),
            },
        },
        indent=2,
        sort_keys=True,
    ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
