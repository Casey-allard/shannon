#!/usr/bin/env python3
"""Adversarial probe harness for checks/verify_lower_and_quantum.py (read-only).

Runs the shared verifier as a subprocess under the campaign-locked interpreter
and environment, drives it with the fixtures from gen_cases.py, and writes
findings to probe_results.json / probe_summary.md.

Never imports or edits the shared verifier.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
VERIFIER = Path(os.environ.get("LQ_VERIFIER_PATH", str(CAMPAIGN / "checks" / "verify_lower_and_quantum.py")))
PY = "/opt/homebrew/opt/python@3.15/bin/python3"
ENV = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1")
TRACEBACK_RE = re.compile(r"Traceback \(most recent call last\)")
REJECT_WORD_RE = re.compile(r"\b(REJECT(?:ED)?|FAIL(?:ED|URE)?|INVALID|NOT\s+(?:OK|ACCEPTED)|status[\"']?\s*[:=]\s*[\"']?(?:reject|fail))\b", re.I)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_tree(root: Path):
    out = {}
    if not root.exists():
        return out
    for p in sorted(root.rglob("*")):
        try:
            rel = str(p.relative_to(root))
            if p.is_symlink():
                out[rel] = "symlink:" + os.readlink(p)
            elif p.is_file():
                st = p.stat()
                out[rel] = f"file:{st.st_size}:{st.st_mtime_ns}:{sha256(p)}"
            elif p.is_dir():
                out[rel] = "dir"
        except OSError as e:
            out[str(p)] = f"err:{e}"
    return out


def run(cmd: list[str], timeout: float, mem_limit_bytes: int | None = None):
    t0 = time.monotonic()
    preexec = None
    if mem_limit_bytes is not None:
        def preexec():
            resource.setrlimit(resource.RLIMIT_AS, (mem_limit_bytes, mem_limit_bytes))
    try:
        cp = subprocess.run(cmd, cwd=str(HERE), env=ENV, capture_output=True,
                            text=True, errors="replace", timeout=timeout, preexec_fn=preexec)
        return {"returncode": cp.returncode, "stdout": cp.stdout, "stderr": cp.stderr,
                "timeout": False, "elapsed_s": round(time.monotonic() - t0, 3)}
    except subprocess.TimeoutExpired as e:
        out = e.stdout if isinstance(e.stdout, str) else (e.stdout or b"").decode("utf-8", "replace")
        err = e.stderr if isinstance(e.stderr, str) else (e.stderr or b"").decode("utf-8", "replace")
        return {"returncode": None, "stdout": out, "stderr": err, "timeout": True,
                "elapsed_s": round(time.monotonic() - t0, 3)}
    except Exception as e:  # pragma: no cover
        return {"returncode": None, "stdout": "", "stderr": f"harness-error: {e!r}", "timeout": False,
                "elapsed_s": round(time.monotonic() - t0, 3)}


def normalize(res):
    """Normalise volatile fields (timings, paths inside agent dir)."""
    def norm(s: str) -> str:
        s = s.replace(str(HERE), "<AGENT_DIR>")
        s = s.replace(str(CAMPAIGN), "<CAMPAIGN>")
        s = re.sub(r"[0-9]+\.[0-9]+s\b", "<T>s", s)
        s = re.sub(r"[0-9]+\.[0-9]+ ?ms\b", "<T>ms", s)
        s = re.sub(r"[0-9]+\.?[0-9]*e-?[0-9]+", "<F>", s)
        s = re.sub(r"\b[0-9]{10,}\b", "<BIG>", s)
        return s
    return (res["returncode"], res["timeout"], norm(res["stdout"]), norm(res["stderr"]))


def discover_adapter():
    """Return (list_of_candidate_argv_templates, help_info)."""
    help_res = run([PY, "-B", "-W", "error", str(VERIFIER), "--help"], timeout=60)
    text = (help_res["stdout"] or "") + "\n" + (help_res["stderr"] or "")
    info = {"help_returncode": help_res["returncode"], "help_timeout": help_res["timeout"],
            "help_text": text[:8000]}
    # Candidate option names that plausibly take a witness path.
    opt_pat = re.compile(r"(--[A-Za-z0-9][A-Za-z0-9_-]*)")
    all_opts = sorted(set(opt_pat.findall(text)))
    interesting = []
    for o in all_opts:
        low = o.lower()
        if low in ("--help", "--selftest", "--version", "--quiet", "--verbose", "--json"):
            continue
        if any(k in low for k in ("witness", "file", "path", "input", "verify", "check", "target", "manifest", "case")):
            interesting.append(o)
    candidates = []
    preferred = [o for o in interesting if "witness" in o.lower()]
    rest = [o for o in interesting if o not in preferred]
    for o in preferred + rest:
        candidates.append([o, "{PATH}"])
    candidates.append(["{PATH}"])
    # common subcommand forms if help shows them
    for sub in ("verify", "check", "verify-witness", "witness"):
        if re.search(r"(^|\s)" + re.escape(sub) + r"(\s|$)", text):
            candidates.append([sub, "{PATH}"])
    info["options_seen"] = all_opts
    info["candidate_templates"] = candidates
    return candidates, info


def classify(res: dict):
    """Classify via exit code + parsed JSON report (the verifier emits one JSON object).

    accept   : rc == 0 and report ok is true and zero failed checks
    reject   : nonzero rc, or rc == 0 with report ok false / failed > 0
    crash    : nonzero rc with a Python traceback on stderr
    """
    if res["timeout"]:
        return "timeout"
    report = None
    text = (res["stdout"] or "").strip()
    if text:
        try:
            report = json.loads(text)
        except Exception:
            report = None
    if report is not None and isinstance(report, dict):
        ok = report.get("ok")
        summary = report.get("summary") or {}
        failed = summary.get("failed")
        parsed_ok = bool(ok) and failed in (0, None)
        if res["returncode"] == 0 and parsed_ok:
            return "accept"
        if res["returncode"] == 0 and not parsed_ok:
            return "inconsistent_accept_exit_with_reject_text"
        if TRACEBACK_RE.search(res["stderr"] or ""):
            return "crash_traceback"
        return "reject"
    if res["returncode"] == 0:
        return "accept_nonjson"
    if TRACEBACK_RE.search(res["stderr"] or ""):
        return "crash_traceback"
    return "reject"


def invoke(template, path: str, timeout: float, mem_limit_bytes=None):
    argv = [PY, "-B", "-W", "error", str(VERIFIER)]
    argv += [path if a == "{PATH}" else a for a in template]
    return run(argv, timeout=timeout, mem_limit_bytes=mem_limit_bytes)


def main():
    out = {"generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "verifier": str(VERIFIER),
           "verifier_exists": VERIFIER.is_file()}
    if not VERIFIER.is_file():
        out["status"] = "verifier_missing"
        (HERE / "probe_results.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
        print("verifier not published yet:", VERIFIER)
        return 0
    out["status"] = "probed"
    out["verifier_sha256"] = sha256(VERIFIER)
    out["verifier_size"] = VERIFIER.stat().st_size

    manifest = json.loads((HERE / "manifest.json").read_text())
    cases = manifest["cases"]
    extras = manifest["io_extra"]

    # ---------------- snapshots for side effects ----------------
    before_checks = snapshot_tree(CAMPAIGN / "checks")
    before_my = snapshot_tree(HERE)
    before_tmp_escape = Path("/tmp/lq_p6_w23_escape").exists()

    # ---------------- CLI-level probes ----------------
    cli = {}
    st1 = run([PY, "-B", "-W", "error", str(VERIFIER), "--selftest"], timeout=600)
    st2 = run([PY, "-B", "-W", "error", str(VERIFIER), "--selftest"], timeout=600)
    cli["selftest"] = {
        "run1": {k: st1[k] for k in ("returncode", "timeout", "elapsed_s", "stderr")},
        "stdout_run1": st1["stdout"][-6000:], "stdout_run2": st2["stdout"][-6000:],
        "deterministic": normalize(st1) == normalize(st2),
        "run2_class": classify(st2),
    }
    noargs = run([PY, "-B", "-W", "error", str(VERIFIER)], timeout=60)
    cli["no_args"] = {k: noargs[k] for k in ("returncode", "timeout", "elapsed_s")}
    cli["no_args"]["class"] = classify(noargs)
    cli["no_args"]["stdout_tail"] = noargs["stdout"][-800:]
    cli["no_args"]["stderr_tail"] = noargs["stderr"][-800:]
    bogus = run([PY, "-B", "-W", "error", str(VERIFIER), "--definitely-not-a-flag-lq23"], timeout=60)
    cli["unknown_flag"] = {k: bogus[k] for k in ("returncode", "timeout", "elapsed_s")}
    cli["unknown_flag"]["class"] = classify(bogus)
    cli["unknown_flag"]["stderr_tail"] = bogus["stderr"][-400:]
    out["cli"] = cli

    # ---------------- adapter discovery ----------------
    templates, help_info = discover_adapter()
    out["help"] = help_info
    valid_probe = "cases/d1_valid_3.json"
    invalid_probe = "cases/d2_dup.json"
    chosen = None
    adapter_trials = []
    for tmpl in templates:
        rv = invoke(tmpl, valid_probe, timeout=60)
        ri = invoke(tmpl, invalid_probe, timeout=60)
        cv, ci = classify(rv), classify(ri)
        ok = (cv == "accept" and ci in ("reject",))
        adapter_trials.append({"template": tmpl, "valid_class": cv, "invalid_class": ci,
                               "valid_rc": rv["returncode"], "invalid_rc": ri["returncode"],
                               "valid_stderr_tail": rv["stderr"][-300:]})
        if ok and chosen is None:
            chosen = tmpl
    out["adapter_trials"] = adapter_trials
    out["chosen_template"] = chosen
    if chosen is None:
        # fall back to first template, record it, and still probe everything
        chosen = templates[0] if templates else ["{PATH}"]
        out["adapter_note"] = "no template separated valid/invalid; using fallback"
        out["chosen_template"] = chosen

    # ---------------- per-case probes ----------------
    results = []
    for c in cases:
        path = c["file"]
        expected = c["expected"]
        timeout = 45.0 if c["group"] == "discrete_perf" else 60.0
        memlimit = None
        r1 = invoke(chosen, path, timeout=timeout, mem_limit_bytes=memlimit)
        r2 = invoke(chosen, path, timeout=timeout, mem_limit_bytes=memlimit)
        cls = classify(r1)
        det = normalize(r1) == normalize(r2)
        entry = {
            "name": c["name"], "group": c["group"], "expected": expected, "verdict": cls,
            "returncode": r1["returncode"], "timeout": r1["timeout"], "elapsed_s": r1["elapsed_s"],
            "deterministic": det, "stdout": r1["stdout"][-1500:], "stderr": r1["stderr"][-1500:],
            "why": c["why"], "file": path,
        }
        flags = []
        if cls == "timeout":
            flags.append("TIMEOUT")
        elif cls == "crash_traceback":
            flags.append("CRASH_TRACEBACK")
        elif cls == "inconsistent_accept_exit_with_reject_text":
            flags.append("INCONSISTENT_EXIT_VS_TEXT")
        elif expected == "accept" and cls != "accept":
            flags.append("FALSE_REJECT_OR_BROKEN_VALID")
        elif expected == "reject" and cls == "reject":
            pass
        elif expected == "reject" and cls == "accept":
            flags.append("FALSE_ACCEPT")
        elif expected == "robust" and cls in ("accept", "reject"):
            pass
        if not det:
            flags.append("NONDETERMINISTIC")
        entry["flags"] = flags
        results.append(entry)

    for e in extras:
        r1 = invoke(chosen, e["file"], timeout=60)
        cls = classify(r1)
        entry = {"name": e["name"], "group": "io_extra", "expected": e["expected"], "verdict": cls,
                 "returncode": r1["returncode"], "timeout": r1["timeout"], "elapsed_s": r1["elapsed_s"],
                 "deterministic": True, "stdout": r1["stdout"][-1000:], "stderr": r1["stderr"][-1500:],
                 "why": e["why"], "file": e["file"], "flags": []}
        if cls == "timeout":
            entry["flags"].append("TIMEOUT")
        elif cls == "crash_traceback":
            entry["flags"].append("CRASH_TRACEBACK")
        elif e["expected"] == "accept" and cls != "accept":
            entry["flags"].append("FALSE_REJECT_OR_BROKEN_VALID")
        elif e["expected"] == "reject" and cls == "accept":
            entry["flags"].append("FALSE_ACCEPT")
        results.append(entry)

    out["cases"] = results

    # ---------------- side-effect checks ----------------
    after_checks = snapshot_tree(CAMPAIGN / "checks")
    after_my = snapshot_tree(HERE)
    new_my = {k: v for k, v in after_my.items() if k not in before_my or before_my[k] != v}
    # ignore our own result outputs
    own = {"probe_results.json", "probe_summary.md", "PROBE_LOG.txt"}
    new_my = {k: v for k, v in new_my.items() if k not in own}
    out["side_effects"] = {
        "checks_dir_unchanged": before_checks == after_checks,
        "checks_diff_keys": sorted(set(before_checks) ^ set(after_checks)) +
                            [k for k in sorted(set(before_checks) & set(after_checks))
                             if before_checks[k] != after_checks[k]],
        "agent_dir_unexpected_changes": new_my,
        "escape_file_created": (not before_tmp_escape) and Path("/tmp/lq_p6_w23_escape").exists(),
    }

    # ---------------- summary ----------------
    flagged = [r for r in results if r["flags"]]
    summary = {
        "status": "probed",
        "verifier_sha256": out["verifier_sha256"],
        "verifier_size": out["verifier_size"],
        "chosen_template": chosen,
        "selftest_returncode": cli["selftest"]["run1"]["returncode"],
        "selftest_timeout": cli["selftest"]["run1"]["timeout"],
        "selftest_deterministic": cli["selftest"]["deterministic"],
        "total_cases": len(results),
        "flagged_count": len(flagged),
        "by_flag": {},
        "verdict_counts": {},
    }
    for r in results:
        summary["verdict_counts"][r["verdict"]] = summary["verdict_counts"].get(r["verdict"], 0) + 1
        for f in r["flags"]:
            summary["by_flag"][f] = summary["by_flag"].get(f, 0) + 1
    out["summary"] = summary

    (HERE / "probe_results.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")

    # markdown
    lines = []
    lines.append("# Adversarial probe report — lq-p6-w23")
    lines.append("")
    lines.append(f"- verifier: `{VERIFIER}`")
    lines.append(f"- verifier sha256: `{out['verifier_sha256']}` ({out['verifier_size']} bytes)")
    lines.append(f"- chosen CLI template: `{chosen}`")
    lines.append(f"- selftest: rc={cli['selftest']['run1']['returncode']} timeout={cli['selftest']['run1']['timeout']} "
                 f"deterministic={cli['selftest']['deterministic']} elapsed={cli['selftest']['run1']['elapsed_s']}s")
    lines.append(f"- cases: {len(results)}; flagged: {len(flagged)}; verdicts: {summary['verdict_counts']}")
    lines.append(f"- flags: {summary['by_flag']}")
    lines.append(f"- side effects: checks_dir_unchanged={out['side_effects']['checks_dir_unchanged']} "
                 f"escape_file_created={out['side_effects']['escape_file_created']} "
                 f"agent_dir_unexpected={list(out['side_effects']['agent_dir_unexpected_changes'])[:10]}")
    lines.append("")
    lines.append("## Flagged cases")
    lines.append("")
    if not flagged:
        lines.append("None.")
    for r in flagged:
        lines.append(f"### {r['name']} — {', '.join(r['flags'])}")
        lines.append(f"- file: `{r['file']}`; expected={r['expected']}; verdict={r['verdict']}; "
                     f"rc={r['returncode']}; timeout={r['timeout']}; elapsed={r['elapsed_s']}s; deterministic={r['deterministic']}")
        lines.append(f"- why: {r['why']}")
        if r["stderr"].strip():
            lines.append("- stderr tail: `" + r["stderr"].strip().replace("`", "'")[-600:] + "`")
        if r["stdout"].strip():
            lines.append("- stdout tail: `" + r["stdout"].strip().replace("`", "'")[-600:] + "`")
        lines.append("")
    lines.append("## Full matrix")
    lines.append("")
    lines.append("| case | group | expected | verdict | rc | det | flags |")
    lines.append("|---|---|---|---|---:|---|---|")
    for r in results:
        lines.append(f"| {r['name']} | {r['group']} | {r['expected']} | {r['verdict']} | "
                     f"{r['returncode']} | {r['deterministic']} | {','.join(r['flags'])} |")
    (HERE / "probe_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1))
    print("FLAGGED:", [(r["name"], r["flags"]) for r in flagged])
    return 0


if __name__ == "__main__":
    sys.exit(main())
