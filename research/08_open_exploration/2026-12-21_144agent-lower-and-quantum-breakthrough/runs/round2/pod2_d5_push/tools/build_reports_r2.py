#!/usr/bin/env python3
"""Lead integration for Round 2 (pod2_d5_push): ROUND2_ROSTER.json,
ROUND2_WITNESS_LEDGER.json, ROUND2_REPORT.json/md, ROUND2_SHA256SUMS.txt."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

POD = Path(__file__).resolve().parent.parent
CAMPAIGN = POD.parent.parent.parent
sys.path.insert(0, str(POD / "tools"))
from pod2_exact import check_bound, sha256_file, verify_discrete  # noqa: E402

ALLOWED = {"proved (Lean)", "proved (written proof)",
           "computer-assisted (exact arithmetic)", "numerical", "refuted",
           "conjecture", "killed"}

ASSIGN = {
 'lq-pod2': 'lead: exhaustive k=2 quotient enumeration (140,050 H; 97,240 valid), F-size/greedy table, integration',
 'lq-p2-w01': 'exhaustive k=2 pivot-(0,1) quotient search (117,649 H) + greedy/MILP',
 'lq-p2-w02': 'exhaustive k=2 other-pivot quotient search (22,401 H) + exact MILP',
 'lq-p2-w03': 'independent random k=2 sampling + all k=1 lines',
 'lq-p2-w04': 'k=1 all 2,801 lines deep MIS/MILP/SA',
 'lq-p2-w05': 'k=3 exhaustive classification + k=2/k=3 quotient census + BMRST verify',
 'lq-p2-w06': 'exact upper bounds on alpha(C7^5) + nonlinear algebraic constructions',
 'lq-p2-w07': 'tabu/plateau local search from seed 367',
 'lq-p2-w08': 'simulated annealing / penalty search + LNS around seed',
 'lq-p2-w09': 'breakout / dynamic-weight penalty local search',
 'lq-p2-w10': 'LNS with exact HiGHS MILP reoptimization of random/void windows',
 'lq-p2-w11': 'K=3/K=4 exchange pool MILP with clique cuts and LP bounds',
 'lq-p2-w12': 'solution-space traversal via small exchanges (1/2/3-removal pools)',
 'lq-p2-w13': 'exact bitset branch-and-bound MIS engine on pools',
 'lq-p2-w14': 'symmetry/orbit analysis and translation-invariant search',
 'lq-p2-w15': 'slice-based / exact 1- and 2-slice MILP reoptimization',
 'lq-p2-w16': 'from-scratch ARW/C++ ILS search',
 'lq-p2-w17': 'MILP cutting-plane / exact 1-swap, 2-swap scans',
 'lq-p2-w18': 'defect/ejection-chain analysis around seed (exact k<=4 negative)',
 'lq-p2-w19': 'coordinate-band Milp/LNS windows',
 'lq-p2-w20': 'memetic/population search + exact local obstructions',
 'lq-p2-w21': 'full-graph MILP with clique formulation and LP bound',
 'lq-p2-w22': 'independent exact checkers/selftests + alternate 367-code library + audit',
 'lq-p2-w23': 'Delsarte/Fourier-multiplier LP bounds + theory-guided search',
}


def discover_witnesses():
    out = []
    for p in sorted((POD / "agents").rglob("*.json")):
        try:
            if p.stat().st_size > 20_000_000:
                continue
            obj = json.loads(p.read_text())
        except Exception:
            continue
        if isinstance(obj, dict) and obj.get("kind") == "discrete_z7" and isinstance(obj.get("points"), list):
            out.append((p, obj))
    return out


def main():
    members = []
    for name, role in [("lq-pod2", "lead")] + [(f"lq-p2-w{i:02d}", "worker") for i in range(1, 24)]:
        adir = POD / "agents" / name
        sp = adir / "submission.json"
        sub = None
        err = None
        if sp.exists():
            try:
                sub = json.loads(sp.read_text())
            except Exception as e:  # noqa: BLE001
                err = str(e)
        else:
            err = "missing submission.json"
        st = (sub or {}).get("status")
        members.append({
            "agent": name, "role": role, "dir": f"agents/{name}",
            "assignment": ASSIGN.get(name), "has_submission": sub is not None,
            "has_readme": (adir / "README.md").exists(), "status": st,
            "status_valid": st in ALLOWED, "claim": (sub or {}).get("claim"),
            "error": err, "files_count": sum(1 for x in adir.rglob("*") if x.is_file()),
        })
    roster = {"pod": "pod2_d5_push", "round": 2, "tree": "tree-cf3b9aaf4be9b9c1",
              "tasks": "lq-pod2,lq-reallocate", "shared_task": "task-30",
              "headcount": 24, "n_lead": 1, "n_workers": 23, "members": members}
    (POD / "ROUND2_ROSTER.json").write_text(json.dumps(roster, indent=1) + "\n")

    ledger = []
    t0 = time.time()
    for p, obj in discover_witnesses():
        rel = str(p.relative_to(POD))
        pts = obj["points"]
        d = obj.get("d", 5)
        M = obj.get("claimed_M", len(pts))
        is_bad_fixture = ("fixtures" in rel) or Path(rel).name.startswith("bad_")
        rec = {"path": rel, "sha256": sha256_file(p), "bytes": p.stat().st_size,
               "witness_id": obj.get("witness_id"), "kind": "discrete_z7", "d": d,
               "claimed_M": M, "len_points": len(pts), "expected_negative_fixture": is_bad_fixture}
        try:
            if len(pts) <= 2000:
                v = verify_discrete(pts, d, methods=("kdtree", "pair", "bitset"))
            else:
                v = verify_discrete(pts, d, methods=("kdtree", "bitset"))
            rec["verification"] = v
            rec["ok"] = bool(v.get("ok")) and len(pts) == M
        except Exception as e:  # noqa: BLE001
            rec["ok"] = False
            rec["verification"] = {"ok": False, "reason": f"{type(e).__name__}: {e}"}
        if isinstance(M, int):
            rec["bound"] = check_bound(M, d)
        ledger.append(rec)
        print(f"checked {rel}: M={M} ok={rec['ok']} fixture={is_bad_fixture} t={time.time()-t0:.1f}s", flush=True)
    (POD / "ROUND2_WITNESS_LEDGER.json").write_text(json.dumps(ledger, indent=1) + "\n")

    fixtures = [r for r in ledger if r["expected_negative_fixture"]]
    valid = [r for r in ledger if r["ok"] is True and not r["expected_negative_fixture"]]
    bad = [r for r in ledger if r["ok"] is False]
    # prefer the canonical seed copy as best representative when M ties
    best = max(valid, key=lambda r: (r["claimed_M"], 1 if "seed_d5_M367_witness" in r["path"] else 0, -len(r["path"]))) if valid else None
    hits = [r for r in valid if r["claimed_M"] >= 368]
    sha_lines = []
    for p, _ in discover_witnesses():
        sha_lines.append(f"{sha256_file(p)}  {p.relative_to(POD)}")
    (POD / "ROUND2_SHA256SUMS.txt").write_text("\n".join(sorted(set(sha_lines))) + "\n")

    report = {
        "pod": "pod2_d5_push", "round": 2, "tree": "tree-cf3b9aaf4be9b9c1", "shared_task": "task-30",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "headcount": 24,
        "members_with_submission": sum(m["has_submission"] for m in members),
        "members_with_readme": sum(m["has_readme"] for m in members),
        "status_valid_count": sum(m["status_valid"] for m in members),
        "witness_json_count": len(ledger),
        "witness_verified_ok_count": len(valid),
        "witness_failed_count": len(bad),
        "negative_fixture_files_count": len(fixtures),
        "failed_are_expected_negative_fixtures": all(r["expected_negative_fixture"] for r in bad),
        "candidate_policy": "files under fixtures/ or named bad_* are intentional negative/validation controls, not candidate records; they are excluded from best/record accounting",
        "witness_M_ge_368_count": len(hits),
        "best_verified": best,
        "record_found": bool(hits),
        "target_M368_reached": bool(hits),
        "best_exact_verified_M": (best or {}).get("claimed_M"),
        "baseline_beaten": False,
        "certified_baseline_unchanged": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954",
        "members": members,
        "witness_ledger": "ROUND2_WITNESS_LEDGER.json",
        "sha256_manifest": "ROUND2_SHA256SUMS.txt",
        "lead_exhaustive_k2_quotient": {
            "subspaces_total": 140050, "valid_H_cap_B_zero": 97240,
            "F_size_min": 122, "F_size_max": 228, "F_size_mean": 188.3628136569313,
            "greedy_max_I": 7, "greedy_max_M": 343, "greedy7_subspaces": 62,
            "note": "single-priority greedy per H; exact alpha=8 (M=392) not excluded, 62 greedy-7 planes saved in lead_k2_all_valid.npz",
            "files": ["agents/lq-pod2/lead_k2_quotient.py", "agents/lq-pod2/lead_k2_collect.py",
                      "agents/lq-pod2/lead_k2_all_valid.npz", "agents/lq-pod2/lead_k2_collect.log"],
        },
        "key_round2_findings": [
            "No zero-conflict Z7^5 independent set with M>=368 was found by any of 24 agents; best exact verified size remains the seed M=367 (root 3.257865966783516), below the M=368 threshold.",
            "k=2 quotient family exhaustively enumerated twice independently: 140,050 planes, 97,240 valid; |F| in [122,228]; 1-order greedy max |I|=7 (M=343); no M=392 found; exact alpha=8 remains open.",
            "k=3 quotient family closed exactly (w05): all 140,050 3-dim subspaces enumerated, 1,920 valid, every quotient support is all 48 nonzero elements of F7^2 -> alpha=1 -> every k=3 coset-union code has M=343.",
            "k=1 quotient family: all 2,801 lines -> 2,680 valid; greedy/ILS best |I|=39 (M=273), target 53 (M=371); exact alpha open.",
            "Exact upper bound alpha(C7^5) <= 401 (vartheta^5 in (401,402); w06, w23 Delsarte LP equals theta^5); integer window [368,401] not closed; target 368 is ~91.6% of theta ceiling.",
            "Exact local obstructions around seed 367: no r-removal/(r+1)-insertion augmentation for r<=4 (w18; w12 r<=3; w20 r<=2; w16 r<=2); K=1/K=2 exchange pools exact optimum 367; K=3 pool (2109 vars, 24935 edges) LP gain bound 5.954 with clique cuts, MILP undecided (no gain>=1 found); K=4 pool built not solved.",
            "Exact 1-slice and 2-slice local optimality of seed (w15), width-2 coordinate band exact MIS=seed count gain 0 (w19), many LNS windows gain 0 (w10); 70 alternative 367-codes from r<=3 exchange pools; 14 distinct 367 codes verified in w22 library; all maximal with 0 addable vertices.",
            "Full-graph clique MILP (w21): 16,807 vars, 16,807 maximal cliques size 32, LP optimum 16807/32=525.21875, no incumbent before time limit.",
        ],
        "blockers": [
            "No M=368 witness; d5 threshold not reached; corridor unmoved.",
            "Open: exact alpha=8 check for the 62 greedy-7 k=2 planes (and other k=2 planes); exact alpha for top k=1 lines; multi-step traversal of alternative 367-codes; K=3/K=4 MILP completion; deeper nonlocal search (r>=5, memetic/tabu runs) was stopped at hard sync.",
            "Negative search/local-obstruction results are not global optimality proofs for alpha(C7^5)=367.",
        ],
        "hygiene": {"compiled_binaries_removed": ["agents/lq-p2-w08/sa_d5", "agents/lq-p2-w16/d5_ils_tmp (Mach-O arm64, deleted by lead)"],
                    "pycache_or_pyc_found": 0},
    }
    (POD / "ROUND2_REPORT.json").write_text(json.dumps(report, indent=1) + "\n")

    L = []
    L.append("# Pod 2 Round-2 report — direct discrete d=5 push (M=367→368)\n")
    L.append(f"- Pod: `pod2_d5_push`; Round 2 reallocation R2-2/R2-3; tree `tree-cf3b9aaf4be9b9c1`; shared task `task-30`")
    L.append(f"- Headcount: **24** (1 lead + 23 existing workers reallocated; no new workers)")
    L.append(f"- Submissions: {report['members_with_submission']}/24; READMEs: {report['members_with_readme']}/24; valid statuses: {report['status_valid_count']}/24")
    L.append(f"- Witness JSONs: {len(ledger)} total = {len(valid)} candidate witnesses verified ok + {len(fixtures)} intentional fixture/control files (excluded from candidate accounting; failed negative fixtures: {report['failed_are_expected_negative_fixtures']})")
    L.append(f"- **Witnesses with M>=368: {len(hits)}. Target M=368 reached: {bool(hits)}. Certified baseline unchanged: {report['certified_baseline_unchanged']}**\n")
    L.append("## Best exact verified result\n")
    if best:
        L.append(f"- Best exact zero-conflict `Z_7^5` code: **M={best['claimed_M']}** ({best['path']}, sha256 `{best['sha256']}`, root {best['bound']['root_float']:.12f}, beats baseline `{best['bound']['beats_certified_baseline']}`, threshold 368 not met).")
        L.append("- This matches the read-only seed `seeds/d5_M367.txt`; no new record was found.")
    else:
        L.append("- No valid witness found.")
    L.append("\n## Lead result — exhaustive k=2 linear-quotient search\n")
    L.append("- All **140,050** 2-dim F7-subspaces H of F7^5 enumerated: **97,240 valid** (`H∩{-1,0,1}^5={0}`), independently confirmed by w05 and split by w01 (pivot (0,1): 84,168 of 117,649) + w02 (other pivots: 13,072 of 22,401).")
    L.append("- Quotient `G=F7^5/H ≅ F7^3` (343 cosets), `F=π(B)\\{0}`: `|F|` ∈ [122,228], mean 188.363. One-priority greedy max `|I|=7` → M=343 (62 planes); w01 with 8+300 orders max 7; w02 exact MILP on one minimal-|F| plane gave α=7. Theta caps `|I|≤8` → M≤392. Exact α=8 (M=392) remains open for saved greedy-7 planes.")
    L.append("- Full table: `agents/lq-pod2/lead_k2_all_valid.npz` (pivot, r1, r2, |F|, greedy size).\n")
    L.append("## Other exact results (all below M=368)\n")
    for s in report["key_round2_findings"][2:]:
        L.append(f"- {s}")
    L.append("\n## Open items / blockers\n")
    for s in report["blockers"]:
        L.append(f"- {s}")
    L.append("\n## Member ledger\n")
    L.append("| agent | role | status | README | files | claim |")
    L.append("|---|---|---|---|---:|---|")
    for m in members:
        claim = (m.get("claim") or "").replace("|", "/").replace("\n", " ")[:170]
        L.append(f"| {m['agent']} | {m['role']} | {m.get('status')} | {'yes' if m['has_readme'] else 'NO'} | {m['files_count']} | {claim} |")
    L.append("\n## Hygiene\n")
    L.append("- Compiled Mach-O binaries found and deleted: `agents/lq-p2-w08/sa_d5`, `agents/lq-p2-w16/d5_ils_tmp`; source only remains. No `__pycache__`/`.pyc`.")
    L.append("- No git operations; all writes only under `runs/round2/pod2_d5_push/`; no protected/old paths written.")
    (POD / "ROUND2_REPORT.md").write_text("\n".join(L) + "\n")
    print("WROTE ROUND2 reports:", report["members_with_submission"], len(ledger), len(valid), len(hits))


if __name__ == "__main__":
    main()
