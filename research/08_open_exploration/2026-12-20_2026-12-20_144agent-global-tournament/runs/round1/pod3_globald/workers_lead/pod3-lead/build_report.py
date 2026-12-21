#!/usr/bin/env python3
"""Pod-3 lead aggregator: build POD_REPORT.json / POD_REPORT.md from official
workers_lead/ artifacts and candidates_lead/ candidate directories.

Lead-owned artifact.  Reads only inside pod3_globald/ plus the shared campaign
checks.  Never writes outside pod3_globald/.
"""
from __future__ import annotations

import json
import math
import os
import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
POD = HERE.parents[1]
OFFICIAL_WORKERS = POD / "workers_lead"
OFFICIAL_CANDIDATES = POD / "candidates_lead"
BASELINES = {d: (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
WORKER_IDS = [f"p3-w{i:02d}" for i in range(1, 24)]


def load_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def scan_workers():
    rows = []
    for wid in WORKER_IDS:
        d = OFFICIAL_WORKERS / wid
        sub = load_json(d / "submission.json")
        files = sorted(p.name for p in d.glob("*") if p.is_file()) if d.is_dir() else []
        row = {
            "worker": wid,
            "dir": str(d.relative_to(POD)),
            "exists": d.is_dir(),
            "files": files,
            "has_submission": sub is not None,
            "has_script": any(n.endswith(".py") for n in files),
            "has_output": "output.json" in files,
            "has_readme": "README.md" in files,
            "complete": bool(sub and any(n.endswith(".py") for n in files)
                             and "output.json" in files and "README.md" in files),
        }
        if sub:
            row.update({
                "agent": sub.get("agent"),
                "subteam": sub.get("subteam"),
                "claim": sub.get("claim"),
                "status": sub.get("status"),
                "is_candidate": sub.get("is_candidate"),
                "gate_passed": sub.get("gate_passed"),
                "scripts": sub.get("scripts"),
                "candidate_dir": (os.path.basename(str(sub.get("candidate_dir")).rstrip("/"))
                                  if sub.get("candidate_dir") else None),
            })
        rows.append(row)
    return rows


def scan_candidates():
    out = {}
    if not OFFICIAL_CANDIDATES.is_dir():
        return out
    for cdir in sorted(p for p in OFFICIAL_CANDIDATES.iterdir() if p.is_dir()):
        if cdir.name.startswith("."):
            continue
        manifest = load_json(cdir / "manifest.json")
        output = load_json(cdir / "output.json")
        gate = load_json(cdir / "gate_result.json")
        entry = {
            "dir": str(cdir.relative_to(POD)),
            "has_manifest": manifest is not None,
            "has_evaluate": (cdir / "evaluate.py").is_file(),
            "has_output": output is not None,
            "has_gate_result": gate is not None,
        }
        if manifest:
            entry.update({
                "candidate_id": manifest.get("candidate_id"),
                "agent": (manifest.get("source") or {}).get("agent"),
                "metric_name": manifest.get("metric_name"),
                "claim": manifest.get("claim"),
                "closest_buckets": (manifest.get("novelty") or {}).get("closest_buckets"),
            })
        if output and isinstance(output.get("values"), dict):
            vals = {k: output["values"].get(k) for k in ("d4", "d5", "d6", "d7")}
            entry["values"] = vals
            entry["excess_over_baseline"] = {
                f"d{d}": (float(vals[f"d{d}"]) - BASELINES[d]) if isinstance(vals.get(f"d{d}"), (int, float)) and not isinstance(vals.get(f"d{d}"), bool) else None
                for d in (4, 5, 6, 7)
            }
            entry["ratio_over_baseline"] = {
                f"d{d}": (float(vals[f"d{d}"]) / BASELINES[d]) if isinstance(vals.get(f"d{d}"), (int, float)) and not isinstance(vals.get(f"d{d}"), bool) else None
                for d in (4, 5, 6, 7)
            }
            entry["beats_baseline_d5_d6_d7"] = all(
                isinstance(vals.get(f"d{d}"), (int, float)) and not isinstance(vals.get(f"d{d}"), bool)
                and float(vals[f"d{d}"]) > BASELINES[d]
                for d in (5, 6, 7)
            )
            entry["named_metric"] = output.get("metric_name", entry.get("metric_name"))
        if gate:
            entry["gate_version"] = gate.get("gate_version")
            entry["gate_passed"] = bool(gate.get("passed"))
            entry["gate_failed_checks"] = gate.get("failed_checks", [])
            if not gate.get("passed"):
                # smallest falsifying witness: first failing baseline check
                wit = []
                for ch in gate.get("checks", []):
                    if not ch.get("passed"):
                        wit.append({"id": ch.get("id"), "observed": ch.get("observed"), "required": ch.get("required")})
                entry["gate_failed_witnesses"] = wit
        out[cdir.name] = entry
    return out


def main() -> int:
    workers = scan_workers()
    candidates = scan_candidates()
    complete = [r for r in workers if r["complete"]]
    passed = [cid for cid, e in candidates.items() if e.get("gate_passed")]
    incomplete_cands = [cid for cid, e in candidates.items()
                        if not (e["has_manifest"] and e["has_evaluate"] and e["has_output"] and e["has_gate_result"])]
    # Candidate statuses from worker submissions keyed by candidate_dir / agent
    worker_status = {}
    for r in workers:
        if r.get("candidate_dir"):
            base = os.path.basename(str(r["candidate_dir"]).rstrip("/"))
            worker_status[base] = {"worker": r["worker"], "status": r.get("status")}
    by_agent = {r.get("agent"): r for r in workers if r.get("agent")}
    for cid, e in candidates.items():
        ws = worker_status.get(cid)
        if ws:
            e["worker"] = ws["worker"]
            e["worker_status"] = ws["status"]
        elif e.get("agent") in by_agent:
            r = by_agent[e["agent"]]
            e["worker"] = r["worker"]
            e["worker_status"] = r.get("status")
    recheck_path = HERE / "lead_recheck.json"
    recheck = load_json(recheck_path) or {}
    for cid, e in candidates.items():
        rc = recheck.get(cid)
        if rc:
            e["lead_recheck"] = {k: rc.get(k) for k in ("exit", "seconds", "matches_output_json")}

    canonical = load_json(POD / "canonical_stats.json") or []
    report = {
        "pod": "pod3_globald",
        "title": "Pod 3 — Global-in-d Optimal-Face Dichotomy (Species 1)",
        "lead": "pod3-globald",
        "tree": "c5f2cc0dd3e255de",
        "shared_task": "task-3",
        "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "roster": {
            "headcount": 24,
            "members": ["pod3-globald (lead)"] + WORKER_IDS,
            "official_worker_root": "workers_lead/",
            "official_candidate_root": "candidates_lead/",
        },
        "workers": workers,
        "worker_summary": {
            "expected": 23,
            "complete": len(complete),
            "incomplete": [r["worker"] for r in workers if not r["complete"]],
            "by_status": {},
        },
        "candidates": candidates,
        "gate_counts": {
            "total_candidate_dirs": len(candidates),
            "passed": len(passed),
            "failed": len(candidates) - len(passed),
            "passed_ids": passed,
            "failed_ids": [c for c in candidates if c not in passed],
            "incomplete_candidate_dirs": incomplete_cands,
        },
        "scaling_table": {
            "baseline_(3/7)^d": {f"d{d}": BASELINES[d] for d in (4, 5, 6, 7)},
            "candidates": {
                cid: {
                    "metric_name": candidates[cid].get("named_metric"),
                    "gate_passed": candidates[cid].get("gate_passed"),
                    "values": candidates[cid].get("values"),
                    "ratio_over_baseline": candidates[cid].get("ratio_over_baseline"),
                }
                for cid in sorted(candidates)
            },
        },
        "outcomes": {
            "gate_passed_finite_level": passed,
            "gate_passed_survivors_finite_level": [c for c in passed if candidates[c].get("worker_status") != "killed"],
            "gate_passed_but_mechanism_killed": [c for c in passed if candidates[c].get("worker_status") == "killed"],
            "gate_failed_kills": [c for c in candidates if c not in passed],
            "quarantined_backup_not_counted": True,
        },
        "canonical_record_stats": canonical,
        "notes": [
            "All Species-1 margins are finite-level (d=4..7) diagnostics on the staged record codes; none is an all-d certificate or a Theta(C7) bound.",
            "Passing the frozen 60 s gate only makes a candidate eligible for adversarial verification (Pod 6).",
            "Root-spawned backup workers and pre-redirect partial files are quarantined and excluded from the official 24 roster; only workers_lead/ and candidates_lead/ count.",
            "All 17 candidate gate_result.json files were regenerated with the frozen verifier version recorded per candidate (gate_version field); the split is 13 gate-passed / 4 gate-failed, and 17/17 agree with the independent validator p3-w23 (workers_complete=23/23, zero errors).",
            "Canonical recomputation reproduces exp111: b=1 non-principal mass 63.42% (d4) -> 24.19% (d7 M3686; 20.05% for M3670), heavy b=1 F7 rank d/d (counts 34/52/70/72/70), max non-principal |xhat|/M = 0.68461/0.67406/0.67918/0.74058/0.69248. The map's literal '88-93% mass in 3 consecutive cosets' is NOT reproduced by a single-coordinate length-3 slab (44.0-47.4%); b=1..3 Hamming shells do reach 89.4-92.8% (p3-w02).",
            "Prior-art/duplicate audit (p3-w03, 28 archive queries, 16 ledger entries) found no gate-passing margin breaks a fresh closed-bucket assumption: most are finite-level diagnostics adjacent to Buckets 12/18/21/22; open-adjacent only: spectral entropy deficit, sixth Fourier moment, log-volume entropy deficit. 'Passed' means numerically above (3/7)^d on five fixed codes only.",
            "Independent zero-shared-code audit (p3-w20) reproduces all per-code Fourier biases and matches canonical_stats.json to <=1.11e-16. Negative results: b=1 mass surplus turns negative at d=7 (-0.0651 for M3670); the exact clique-Fourier balance margin equals (3/7)^d - 1/M and fails at d=5,6,7; mean pairwise mutual information fails at d=5 (0.005476 < 0.014458); P3-LOCAL-DECAY-KILL ties (3/7)^d exactly; S3/S3_abs passes the weak gate but is killed as Bucket-22 duplicate.",
        ],
    }
    for r in workers:
        st = r.get("status") or "missing"
        report["worker_summary"]["by_status"][st] = report["worker_summary"]["by_status"].get(st, 0) + 1

    (POD / "POD_REPORT.json").write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    # Also write the lead's own worker output/submission.
    lead_dir = OFFICIAL_WORKERS / "pod3-lead"
    lead_dir.mkdir(parents=True, exist_ok=True)
    (lead_dir / "output.json").write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    lead_sub = {
        "agent": "pod3-globald",
        "pod": "pod3_globald",
        "subteam": "lead_synthesis",
        "claim": "Pod 3 aggregated global-in-d optimal-face margin portfolio: %d candidate directories, %d gate-passed finite-level margins, %d gate-failed kills; canonical d=4..7 record-code statistics reproduced; no all-d Theta(C7) certificate claimed." % (
            len(candidates), len(passed), len(candidates) - len(passed)),
        "status": "numerical",
        "is_candidate": False,
        "gate_passed": False,
        "scripts": ["build_report.py"],
        "outputs": ["output.json"],
        "files": ["README.md"],
        "falsifier": "Re-run a candidate evaluate.py and the frozen verifier; any mismatch with the recorded values/gate_result falsifies the aggregate table.",
        "closed_bucket_check": {
            "closest_buckets": [18, 22, 27],
            "why_not_closed": "The aggregate only reports finite-level full-grid Fourier/entropy/energy diagnostics on staged record codes; none is proposed as a new all-d spectral bound. Killed mechanisms are retained with exact witnesses.",
        },
    }
    (lead_dir / "submission.json").write_text(json.dumps(lead_sub, indent=2) + "\n", encoding="utf-8")

    # Markdown report
    L = []
    L.append("# Pod 3 — Global-in-d Optimal-Face Dichotomy (Species 1)\n")
    L.append(f"**Lead:** `pod3-globald` · **tree** `c5f2cc0dd3e255de` · **shared task** `task-3`  ")
    L.append(f"**Generated (UTC):** {report['generated_at_utc']}  ")
    L.append("**Official roster:** 24 = lead + 23 descendants `p3-w01..p3-w23` (official artifacts in `workers_lead/`, `candidates_lead/`).\n")
    L.append("> Every value below is **finite-level (d = 4..7)** on the staged record codes. Passing the frozen 60 s Species-1 gate makes a candidate *eligible for adversarial verification*; it is **not** an all-d certificate and is never a Θ(C₇) bound.\n")
    L.append("## 1. Roster and worker artifacts\n")
    L.append("| worker | subteam | status | candidate | files (script/output/README/submission) |")
    L.append("|---|---|---|---|---|")
    for r in workers:
        L.append("| {} | {} | {} | {} | {}/{}/{}/{} |".format(
            r["worker"], r.get("subteam", "-"), r.get("status", "MISSING"),
            r.get("candidate_dir", "-") or "-",
            "Y" if r["has_script"] else "N", "Y" if r["has_output"] else "N",
            "Y" if r["has_readme"] else "N", "Y" if r["has_submission"] else "N"))
    L.append("\nWorkers complete: **%d/23**; incomplete: %s\n" % (len(complete), report["worker_summary"]["incomplete"]))
    L.append("## 2. Gate results (frozen `checks/verify_candidate.py`)\n")
    gc = report["gate_counts"]
    L.append(f"- Candidate directories: **{gc['total_candidate_dirs']}**; gate passed: **{gc['passed']}**; gate failed: **{gc['failed']}**; incomplete: {gc['incomplete_candidate_dirs']}")
    L.append(f"- Passed IDs: {', '.join('`%s`' % x for x in gc['passed_ids']) or '—'}")
    L.append(f"- Failed IDs: {', '.join('`%s`' % x for x in gc['failed_ids']) or '—'}\n")
    L.append("## 3. d = 4..7 scaling table\n")
    L.append("Baseline local-conditioning decay `(3/7)^d`: " + ", ".join(f"d{d} = {BASELINES[d]:.8g}" for d in (4, 5, 6, 7)) + "\n")
    L.append("| candidate | metric | gate | d4 | d5 | d6 | d7 | d5/d4 ratio to baseline | d6 ratio | d7 ratio |")
    L.append("|---|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for cid in sorted(candidates):
        e = candidates[cid]
        v = e.get("values") or {}
        rr = e.get("ratio_over_baseline") or {}
        def f(k):
            x = v.get(k)
            return ("%.6g" % x) if isinstance(x, (int, float)) and not isinstance(x, bool) else "—"
        def g(k):
            x = rr.get(k)
            return ("%.3g" % x) if isinstance(x, (int, float)) and not isinstance(x, bool) else "—"
        L.append("| `%s` | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            cid, e.get("named_metric") or e.get("metric_name"), e.get("gate_passed"),
            f("d4"), f("d5"), f("d6"), f("d7"), g("d5"), g("d6"), g("d7")))
    L.append("\n## 4. Survivors (gate passed, finite-level only)\n")
    for cid in gc["passed_ids"]:
        e = candidates[cid]
        L.append(f"- **`{cid}`** — worker status `{e.get('worker_status', 'n/a')}`; {e.get('claim', '')[:400]}  \n  dir `{e['dir']}`; values {e.get('values')}; failed checks none.")
    L.append("\n## 5. Kills (gate failed, exact witness)\n")
    for cid in gc["failed_ids"]:
        e = candidates[cid]
        L.append(f"- **`{cid}`** — worker status `{e.get('worker_status', 'n/a')}`; failed checks: {e.get('gate_failed_checks')}  \n  witness: {json.dumps(e.get('gate_failed_witnesses'), default=str)[:800]}  \n  dir `{e['dir']}`")
    L.append("\n## 6. Canonical record-code statistics (recomputed from stored coordinates)\n")
    L.append("| code | d | M | M^(1/d) | M/θ^d | max_{χ≠0}\\|x̂\\|/M | b=1 non-princ. mass | L4 non-princ. | heavy b=1 F7 rank |")
    L.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for s in canonical:
        L.append("| {name} | {dim} | {M} | {mr:.4f} | {mt:.4f} | {mx:.5f} | {b1:.2%} | {l4:.3f} | {rg}/{dim} |".format(
            name=s.get("name"), dim=s.get("d"), M=s.get("M"), mr=s.get("M_root", 0),
            mt=s.get("M_over_theta_d", 0), mx=s.get("max_nonprincipal_abs_xhat_over_M", 0),
            b1=s.get("b1_mass_fraction_nonprincipal", 0), l4=s.get("l4_energy_over_M4", 0),
            rg=s.get("heavy_b1_f7_rank", 0)))
    L.append("\n## 7. Caveats / blockers\n")
    for n in report["notes"]:
        L.append(f"- {n}")
    L.append("- Root-spawned backup workers that wrote `p3_wNN/` and pre-redirect partial dirs are quarantined and not counted.")
    L.append("- The shared Species-1 gate only checks finiteness and strict `margin > (3/7)^d` at d=5,6,7; it cannot distinguish a genuine non-tautological global obstruction from a finite-level diagnostic. Pod 6 adversarial audit is still required.")
    (POD / "POD_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(json.dumps({"workers_complete": len(complete), "candidate_dirs": len(candidates),
                      "gate_passed": len(passed), "passed_ids": passed}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
