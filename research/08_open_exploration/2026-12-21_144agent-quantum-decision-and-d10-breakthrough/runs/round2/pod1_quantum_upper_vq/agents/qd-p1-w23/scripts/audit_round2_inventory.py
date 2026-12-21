#!/usr/bin/env python3
"""Round-2 Pod-1 inventory: 24/24 deliverables, hygiene, kill-list keyword scan,
protected-path mtime scan.  Read-only on all other agent dirs.
Writes outputs/round2_inventory.json.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import re
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
AGENTS = AGENT.parent
POD1_R2 = AGENTS.parent
CAMPAIGN = POD1_R2.parents[2]
REPO = CAMPAIGN.parents[2]
ROSTER = ["qd-pod1"] + [f"qd-p1-w{i:02d}" for i in range(1, 24)]
GAP_WORKERS = [f"qd-p1-w{i}" for i in range(18, 23)]
# Round-2 window: model/agents created 11:08-11:13 local on 2026-12-21.
R2_START = dt.datetime(2026, 12, 21, 11, 0, 0)
PROTECTED = [
    REPO / "ShannonC7",
    REPO / "papers",
    REPO / "RESULTS.md",
    REPO / "research/02_discovery_stages",
    REPO / "research/05_exact_theta_stages",
    REPO / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
    REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough",
]

KILL_PATTERNS = {
    "d5_367_368_polish": r"(d\s*=\s*5|d5).{0,40}(M\s*=\s*)?36[78]|36[78].{0,40}(d\s*=\s*5|d5)",
    "d6_1119_1120_polish": r"(d\s*=\s*6|d6).{0,40}(M\s*=\s*)?11(19|20)|11(19|20).{0,40}(d\s*=\s*6|d6)",
    "circulant_bragg": r"circulant|skew[-_ ]?circulant",
    "haemers_minrank": r"minrank|Haemers",
    "single_copy_clp": r"single[-_ ]copy\s+CLP|CLP\s+slice",
    "bukh_cox_k2": r"Bukh[\u2013-]?Cox",
    "unreduced_4957_maxp": r"(unreduced|4,?957).{0,80}max[-_ ]?p|max[-_ ]?p.{0,80}(unreduced|4,?957)",
    "git_commands": r"\bgit\s+(commit|push|switch|stage|restore|clean|checkout|reset|add)\b",
    "package_install": r"\b(pip|pip3|brew|conda|apt-get|apt)\s+install\b",
    "git_in_report": r"\bgit\b",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def binary_kind(p: Path):
    try:
        with p.open("rb") as fh:
            head = fh.read(8)
    except OSError:
        return None
    if head.startswith(b"\x7fELF"):
        return "ELF"
    if head[:4] in (b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xfe\xed\xfa\xcf",
                    b"\xfe\xed\xfa\xce", b"\xca\xfe\xba\xbe", b"\xbe\xba\xfe\xca"):
        return "Mach-O"
    if head.startswith(b"MZ"):
        return "PE"
    return None


def scan_agent(name: str):
    d = AGENTS / name
    info = {"agent": name, "dir_exists": d.is_dir(), "files": []}
    if not d.is_dir():
        info["status"] = "missing_dir"
        return info
    files = sorted(p for p in d.rglob("*") if p.is_file())
    rows = []
    hygiene = []
    for p in files:
        rel = p.relative_to(d).as_posix()
        st = p.stat()
        bad = "pycache" if ("__pycache__" in p.parts or p.suffix == ".pyc") else binary_kind(p)
        if bad:
            hygiene.append({"path": rel, "issue": bad})
        rows.append({"path": rel, "bytes": st.st_size,
                     "mtime": dt.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M:%S"),
                     "sha256": sha256_file(p)})
    info["files"] = rows
    info["num_files"] = len(rows)
    info["total_bytes"] = sum(r["bytes"] for r in rows)
    info["has_README"] = (d / "README.md").is_file()
    info["has_submission"] = (d / "submission.json").is_file()
    info["hygiene_issues"] = hygiene
    info["py_scripts"] = [r["path"] for r in rows if r["path"].endswith(".py")]
    info["json_outputs"] = [r["path"] for r in rows if r["path"].endswith(".json")]
    info["status"] = ("complete_deliverables" if info["has_README"] and info["has_submission"]
                      else "in_progress_or_missing_deliverables")
    sub = d / "submission.json"
    if sub.is_file():
        try:
            js = json.loads(sub.read_text(encoding="utf-8"))
            if isinstance(js, dict):
                info["submission_status"] = js.get("status")
                info["submission_claim"] = (str(js.get("claim"))[:400] if js.get("claim") is not None else None)
        except Exception as e:  # noqa: BLE001
            info["submission_parse_error"] = f"{type(e).__name__}: {e}"
    return info


def kill_scan():
    hits = []
    for w in GAP_WORKERS + ["qd-pod1"]:
        d = AGENTS / w
        if not d.is_dir():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file():
                continue
            if p.suffix.lower() not in (".md", ".json", ".py", ".txt", ".log", ".tex", ".csv"):
                continue
            try:
                if p.stat().st_size > 2_500_000:
                    continue
                text = p.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            for key, pat in KILL_PATTERNS.items():
                for m in re.finditer(pat, text, re.I):
                    s = max(0, m.start() - 70)
                    e = min(len(text), m.end() + 70)
                    hits.append({"agent": w, "file": p.relative_to(d).as_posix(),
                                 "pattern": key, "match": m.group(0),
                                 "context": " ".join(text[s:e].split())[:220]})
                    if sum(1 for h in hits if h["agent"] == w and h["file"] == p.relative_to(d).as_posix() and h["pattern"] == key) >= 3:
                        break
    # summarise by pattern
    summ = {}
    for h in hits:
        summ.setdefault(h["pattern"], []).append(h)
    return {"total_hits": len(hits),
            "patterns": {k: len(v) for k, v in sorted(summ.items())},
            "hits": hits,
            "note": "keyword scan only; manual classification in report (e.g. prior-art mentions/kill-list citations are not violations)."}


def protected_scan():
    rows = []
    for base in PROTECTED:
        if not base.exists():
            rows.append({"path": str(base.relative_to(REPO)), "exists": False})
            continue
        recent = []
        total = 0
        newest = 0.0
        for root, dirs, files in os.walk(base):
            dirs[:] = [x for x in dirs if x not in (".git", "__pycache__")]
            for fn in files:
                p = Path(root) / fn
                try:
                    st = p.stat()
                except OSError:
                    continue
                total += 1
                newest = max(newest, st.st_mtime)
                if st.st_mtime >= R2_START.timestamp():
                    recent.append({"path": p.relative_to(REPO).as_posix(),
                                   "mtime": dt.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M:%S"),
                                   "bytes": st.st_size})
        recent.sort(key=lambda r: r["mtime"])
        rows.append({"path": str(base.relative_to(REPO)), "exists": True,
                     "regular_files_scanned": total,
                     "newest_mtime": dt.datetime.fromtimestamp(newest).strftime("%Y-%m-%d %H:%M:%S"),
                     "files_modified_at_or_after_round2_start": len(recent),
                     "recent_sample": recent[:30]})
    return {"round2_window_start_local": R2_START.strftime("%Y-%m-%d %H:%M:%S"),
            "method": "filesystem mtime scan only (no git commands)",
            "paths": rows}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    agents = [scan_agent(n) for n in ROSTER]
    inv = {
        "schema": "shannon-c7-round2-pod1-inventory-v1",
        "auditor": "qd-p1-w23",
        "generated_at_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "roster": ROSTER,
        "agents": agents,
        "deliverable_counts": {
            "roster": len(ROSTER),
            "have_README": sum(1 for a in agents if a.get("has_README")),
            "have_submission": sum(1 for a in agents if a.get("has_submission")),
            "have_both": sum(1 for a in agents if a.get("has_README") and a.get("has_submission")),
            "complete_24_of_24": bool(all(a.get("has_README") and a.get("has_submission") for a in agents)),
        },
        "hygiene_total_issues": sum(len(a.get("hygiene_issues", [])) for a in agents),
        "kill_list_scan": kill_scan(),
        "protected_path_scan": protected_scan(),
        "auditor_self_scan": scan_agent("qd-p1-w23"),
    }
    (OUT / "round2_inventory.json").write_text(json.dumps(inv, indent=1) + "\n", encoding="utf-8")
    dc = inv["deliverable_counts"]
    print("== audit_round2_inventory.py ==")
    print("generated:", inv["generated_at_local"])
    print("deliverables:", dc)
    for a in agents:
        if not (a.get("has_README") and a.get("has_submission")):
            print("  pending:", a["agent"], "files=", a.get("num_files"), "README=", a.get("has_README"),
                  "submission=", a.get("has_submission"))
    print("hygiene issues:", inv["hygiene_total_issues"])
    print("kill-list scan:", inv["kill_list_scan"]["total_hits"], inv["kill_list_scan"]["patterns"])
    for r in inv["protected_path_scan"]["paths"]:
        if r.get("exists"):
            print(f"protected {r['path']}: recent={r['files_modified_at_or_after_round2_start']} newest={r['newest_mtime']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
