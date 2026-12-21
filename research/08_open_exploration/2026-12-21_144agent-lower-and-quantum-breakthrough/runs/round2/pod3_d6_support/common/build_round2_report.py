#!/usr/bin/env python3
"""Aggregate Round-2 Pod3 d6 support submissions into ROUND2_REPORT.json."""
from __future__ import annotations
import hashlib, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
POD = HERE.parent
ROOT = POD.parents[5]
C = 32588407547461085
SCALE = 10 ** 16


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def beats(M: int, d: int) -> bool:
    return M * SCALE ** d > C ** d


def main() -> None:
    roster = json.loads((POD / "ROSTER.json").read_text())
    members = []
    missing = []
    candidates = []
    for e in roster["workers"]:
        name = e["name"]
        adir = POD / e["dir"]
        subp = adir / "submission.json"
        info = {"agent": name, "dir": e["dir"], "task": e["task"],
                "has_readme": (adir / "README.md").exists(),
                "has_submission": subp.exists(),
                "files_count": len([p for p in adir.rglob("*") if p.is_file()]) if adir.exists() else 0}
        if subp.exists():
            try:
                sub = json.loads(subp.read_text())
                info.update({"status": sub.get("status"), "claim": sub.get("claim", ""),
                             "scripts": sub.get("scripts", []), "outputs": sub.get("outputs", []),
                             "witnesses": sub.get("witnesses", [])})
                for w in sub.get("witnesses", []) or []:
                    if not isinstance(w, dict):
                        continue
                    path = Path(w.get("path", ""))
                    if not path.is_absolute():
                        path = ROOT / path
                    if not path.exists():
                        # allow path relative to agent dir
                        path2 = adir / w.get("path", "")
                        if path2.exists():
                            path = path2
                    rec = {"agent": name, "path": str(path), "exists": path.exists(),
                           "sha256": w.get("sha256"), "d": w.get("d"), "M": w.get("M")}
                    if path.exists():
                        rec["sha256_actual"] = sha256_file(path)
                        rec["sha256_match"] = rec["sha256"] in (None, rec["sha256_actual"])
                        try:
                            doc = json.loads(path.read_text())
                            if doc.get("kind") == "discrete_z7" and "points" in doc:
                                rec["d"] = int(doc["d"])
                                rec["M"] = int(doc.get("claimed_M", len(doc["points"])))
                                rec["beats_baseline"] = beats(rec["M"], rec["d"])
                        except Exception as exc:
                            rec["parse_error"] = str(exc)
                    candidates.append(rec)
            except Exception as exc:
                info["parse_error"] = str(exc)
        if not (info["has_readme"] and info["has_submission"]):
            missing.append(name)
        members.append(info)
    # auto-discover direct-child witness-style JSONs for d6
    for e in roster["workers"]:
        adir = POD / e["dir"]
        if not adir.exists():
            continue
        for p in sorted(adir.glob("*.json")):
            try:
                raw = p.read_bytes()
                if b'"kind"' not in raw[:2048] or b'"discrete_z7"' not in raw[:2048]:
                    continue
                doc = json.loads(raw)
            except Exception:
                continue
            if not isinstance(doc, dict) or doc.get("kind") != "discrete_z7" or "points" not in doc:
                continue
            M = int(doc.get("claimed_M", len(doc["points"])))
            d = int(doc.get("d", 0))
            if d != 6:
                continue
            if not any(Path(c["path"]).resolve() == p.resolve() for c in candidates if c.get("exists")):
                candidates.append({"agent": e["name"], "path": str(p), "exists": True,
                                   "sha256_actual": sha256_file(p), "d": d, "M": M,
                                   "beats_baseline": beats(M, d),
                                   "auto_discovered": True})
    d6 = [c for c in candidates if c.get("exists") and c.get("d") == 6 and isinstance(c.get("M"), int)]
    best = max(d6, key=lambda c: c["M"]) if d6 else None
    improving = [c for c in d6 if c["M"] > 1120]
    beat = [c for c in d6 if c.get("beats_baseline")]
    report = {
        "pod": "pod3_d6_support", "round": 2, "tree": roster["tree"],
        "tasks": roster["tasks"], "shared_task": roster["shared_task"],
        "headcount": roster["headcount"],
        "baseline": {"B": "3.2588407547461085", "d6_threshold_M": 1198,
                     "exact_rule": "M*10^(16d) > 32588407547461085^d"},
        "members_total": len(roster["workers"]),
        "members_complete": len(roster["workers"]) - len(missing),
        "missing_members": missing,
        "members": members,
        "d6_candidates": d6,
        "best_d6_candidate": best,
        "candidates_above_1120": improving,
        "baseline_beating_candidates": beat,
    }
    (POD / "ROUND2_REPORT.json").write_text(json.dumps(report, indent=1))
    print(json.dumps({"members_total": report["members_total"],
                      "members_complete": report["members_complete"],
                      "missing_members": missing,
                      "d6_candidates": len(d6),
                      "best": None if best is None else (best.get("agent"), best.get("M"), best.get("sha256_actual")),
                      "above_1120": len(improving), "baseline_beating": len(beat)}, indent=1))


if __name__ == "__main__":
    main()
