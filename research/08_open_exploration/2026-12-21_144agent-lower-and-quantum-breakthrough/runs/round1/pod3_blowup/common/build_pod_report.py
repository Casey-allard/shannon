#!/usr/bin/env python3
"""Aggregate Pod 3 member submissions into POD_REPORT.json/md (stdlib only)."""
from __future__ import annotations
import hashlib
import json
import re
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


def root_cmp(a: tuple[int, int], b: tuple[int, int]) -> int:
    """Compare a[0]^(1/a[1]) vs b[0]^(1/b[1]) exactly via integer powers."""
    (M1, d1), (M2, d2) = a, b
    lhs = M1 ** d2
    rhs = M2 ** d1
    return (lhs > rhs) - (lhs < rhs)


def peek_json(path: Path):
    try:
        with path.open("rb") as f:
            head = f.read(4096)
        if b'"kind"' not in head:
            return None
        with path.open("r", encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return None


def main() -> None:
    roster = json.loads((POD / "ROSTER.json").read_text())
    members = []
    all_witnesses = []
    missing = []
    for entry in roster["workers"]:
        name = entry["name"]
        adir = POD / entry["dir"]
        subp = adir / "submission.json"
        readme = adir / "README.md"
        files = sorted([p for p in adir.rglob("*") if p.is_file()]) if adir.exists() else []
        info = {
            "agent": name,
            "dir": entry["dir"],
            "assigned_task": entry["task"],
            "files_count": len(files),
            "has_readme": readme.exists(),
            "has_submission": subp.exists(),
            "scripts": [],
            "outputs": [],
            "witnesses": [],
            "kill_records": [],
        }
        if subp.exists():
            try:
                sub = json.loads(subp.read_text())
            except Exception as exc:
                info["submission_parse_error"] = str(exc)
                sub = {}
            info["status"] = sub.get("status", "unknown")
            info["claim"] = sub.get("claim", "")
            info["scripts"] = sub.get("scripts", [])
            info["outputs"] = sub.get("outputs", [])
            info["submission_files"] = sub.get("files", [])
            info["falsifier"] = sub.get("falsifier", "")
            info["closed_bucket_check"] = sub.get("closed_bucket_check", {})
            info["kill_records"] = sub.get("kill_records", [])
            wl = sub.get("witnesses", [])
            for w in wl if isinstance(wl, list) else []:
                if not isinstance(w, dict):
                    continue
                wp = Path(w.get("path", ""))
                if not wp.is_absolute():
                    wp = ROOT / wp
                rec = dict(w)
                rec.setdefault("agent", name)
                if wp.exists():
                    rec["sha256_actual"] = sha256_file(wp)
                    rec["sha256_match"] = rec.get("sha256") in (None, rec["sha256_actual"])
                    try:
                        doc = json.loads(wp.read_text())
                        is_compact = (doc.get("representation") == "compact_generator"
                                      or "points" not in doc
                                      or doc.get("kind") == "compact_generator")
                        if is_compact:
                            d = int(doc.get("D", doc.get("d", w.get("d", 0))))
                            M = int(doc.get("M", doc.get("claimed_M", w.get("M", 0))))
                            rec.update({"kind": "compact_generator", "d": d, "M": M,
                                        "beats_baseline": beats(M, d) if d and M else None,
                                        "representation": "compact_generator"})
                        elif doc.get("kind") == "discrete_z7":
                            M = int(doc.get("claimed_M", len(doc.get("points", []))))
                            d = int(doc["d"])
                            rec.update({"kind": "discrete_z7", "d": d, "M": M,
                                        "beats_baseline": beats(M, d), "representation": "materialized_points"})
                        elif doc.get("kind") == "continuous_torus":
                            M = int(doc.get("claimed_M", len(doc.get("points", []))))
                            d = int(doc["d"])
                            rec.update({"kind": "continuous_torus", "d": d, "M": M,
                                        "beats_baseline": beats(M, d), "representation": "materialized"})
                        elif doc.get("kind") == "compact_generator" or doc.get("operation"):
                            d = int(doc.get("D", doc.get("d", w.get("d", 0))))
                            M = int(doc.get("M", doc.get("claimed_M", w.get("M", 0))))
                            rec.update({"kind": "compact_generator", "d": d, "M": M,
                                        "beats_baseline": beats(M, d), "representation": "compact_generator"})
                    except Exception as exc:
                        rec["parse_error"] = str(exc)
                else:
                    rec["exists"] = False
                info["witnesses"].append(rec)
                all_witnesses.append(rec)
        # auto-discover direct-child witness/generator JSONs not listed in submission
        listed_paths = set()
        for w in info["witnesses"]:
            listed_paths.add(Path(w.get("path", "")).name)
        if adir.exists():
            for p in sorted(adir.iterdir()):
                if not p.is_file() or p.suffix != ".json" or p.name in listed_paths:
                    continue
                nm = p.name.lower()
                if not any(k in nm for k in ("witness", "generator", "discrete", "torus")):
                    continue
                doc = peek_json(p)
                if not isinstance(doc, dict):
                    continue
                kind = doc.get("kind")
                if kind == "discrete_z7" and "points" in doc and doc.get("representation") != "compact_generator":
                    M = int(doc.get("claimed_M", len(doc.get("points", []))))
                    d = int(doc["d"])
                elif kind == "continuous_torus":
                    M = int(doc.get("claimed_M", len(doc.get("points", []))))
                    d = int(doc["d"])
                elif kind == "compact_generator" or doc.get("operation"):
                    d = int(doc.get("D", doc.get("d", 0)))
                    M = int(doc.get("M", doc.get("claimed_M", 0)))
                else:
                    continue
                rec = {"agent": name, "path": str(p.relative_to(ROOT)), "sha256": sha256_file(p),
                       "sha256_actual": sha256_file(p), "sha256_match": True, "kind": kind,
                       "d": d, "M": M, "beats_baseline": beats(M, d) if d and M else None,
                       "representation": kind, "auto_discovered": True}
                info["witnesses"].append(rec)
                all_witnesses.append(rec)
        if not (info["has_readme"] and info["has_submission"]):
            missing.append(name)
        members.append(info)

    # best materialized exact witness root (exclude compact generators from "certified root" unless marked exact)
    mat = [w for w in all_witnesses if w.get("kind") == "discrete_z7"
           and w.get("representation") != "compact_generator"
           and w.get("d") and w.get("M")]
    best = None
    for w in mat:
        key = (int(w["M"]), int(w["d"]))
        if best is None or root_cmp(key, (int(best["M"]), int(best["d"]))) > 0:
            best = w
    beating = [w for w in mat + [x for x in all_witnesses if x.get("kind") == "continuous_torus"]
               if w.get("beats_baseline")]
    report = {
        "pod": "pod3_blowup",
        "tree": roster.get("tree"),
        "tasks": roster.get("tasks"),
        "shared_task": roster.get("shared_task"),
        "headcount": roster.get("headcount"),
        "roster_path": str((POD / "ROSTER.json").relative_to(ROOT)),
        "baseline": {"B": "3.2588407547461085", "exact_rule": "M*10^(16d) > 32588407547461085^d"},
        "members_total": len(roster["workers"]),
        "members_with_readme_and_submission": len(roster["workers"]) - len(missing),
        "missing_members": missing,
        "members": members,
        "witness_counts": {
            "total_records": len(all_witnesses),
            "discrete_materialized": sum(1 for w in all_witnesses if w.get("kind") == "discrete_z7" and w.get("representation") != "compact_generator"),
            "continuous_torus": sum(1 for w in all_witnesses if w.get("kind") == "continuous_torus"),
            "compact_generator": sum(1 for w in all_witnesses if w.get("kind") == "compact_generator"),
            "baseline_beating": len(beating),
        },
        "baseline_beating_witnesses": beating,
        "best_materialized_discrete_witness": best,
    }
    (POD / "POD_REPORT.json").write_text(json.dumps(report, indent=1))
    print(json.dumps({k: report[k] for k in ("members_total", "members_with_readme_and_submission",
                                               "missing_members", "witness_counts")}, indent=1))
    print("best materialized:", None if best is None else (best.get("agent"), best.get("d"), best.get("M")))


if __name__ == "__main__":
    main()
