#!/usr/bin/env python3
"""round2_ledger.py -- independent Round-2 verification ledger for Pod 3 d10 push.

Scans every JSON under round2 agents/qd-p3-w01..w22 (and optionally the lead dir
qd-pod3, flagged) whose object has kind == "discrete_z7".  For each unique
canonical point set:
  * strict schema validation + raw/canonical sha256
  * my exact checker: separable cyclic box sums ("boxsum"; exact for d=10 via
    chunked Boolean separable sums) ALWAYS; bitset_np additionally for potential
    records (M > 134753) or when --with-bitset-np is set.
  * pinned campaign verifier checks/verify_lower_and_quantum.py v1.1.0
    (subprocess, JSON report under ledger/pinned/) for potential records
    (M > round1 best 134753); for identical Round-1 reference sets the captured
    round-1 pinned reports in outputs/ are reused. Other below-record candidates
    are recorded pinned_deferred (my exact boxsum certificate applies).
  * exact integer baseline comparison M*10^(16d) > 32588407547461085^d.
Flags invalid/retracted artifacts (path keywords or checker conflict),
candidates M > 134753, new records vs round-1 best, baseline beats.

Incremental: caches per canonical set under ledger/mine and ledger/pinned so a
rerun only verifies newly appeared files/sets.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import z7_exact as zx  # noqa: E402

MY = HERE.parent
R2_AGENTS = MY.parent
CR = MY.parents[4]
PINNED = CR / "checks" / "verify_lower_and_quantum.py"
PY = sys.executable
LEDGER_DIR = MY / "ledger"
MINE_DIR = LEDGER_DIR / "mine"
PINNED_DIR = LEDGER_DIR / "pinned"
R1_LEDGER = CR / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w23" / "partB_verification_ledger.json"

ROUND1_BEST_D10 = 134753
ROUND1_REF_CANON = {}
# (d, raw prefix) -> canonical sha256 and pinned report (captured in round2 outputs)
ROUND1_REFS = {
    "w02_134753": {"path": CR / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json",
                   "raw_sha256_prefix": "661c3bf2", "M": 134753,
                   "pinned_report": "outputs/pinned_round1ref_w02_134753.json"},
    "w03_134753": {"path": CR / "runs/round1/pod3_lower_bound/agents/qd-p3-w03/qd-p3-w03-discrete-d10-M134753-v1.json",
                   "raw_sha256_prefix": "18da2fd6", "M": 134753,
                   "pinned_report": "outputs/pinned_round1ref_w03_134753.json"},
    "seed_134705": {"path": CR / "seeds/d10_M134705.json",
                    "raw_sha256_prefix": "c44357cc", "M": 134705,
                    "pinned_report": "outputs/pinned_round1ref_seed134705.json"},
}

INVALID_KEYWORDS = ("INVALID", "invalid", "rejected", "REJECTED", "retract", "RETRACT",
                    "quarantine", "QUARANTINE", "bug_mask", "badmask")


def safe_name(canon, d, M):
    return f"d{d}_M{M}_{canon[:16]}"


def my_cache_path(canon, d, M):
    return MINE_DIR / (safe_name(canon, d, M) + ".json")


def pinned_cache_path(canon, d, M):
    return PINNED_DIR / (safe_name(canon, d, M) + ".json")


def run_mine(obj, canon, d, M, with_bitset_np=False):
    MINE_DIR.mkdir(parents=True, exist_ok=True)
    p = my_cache_path(canon, d, M)
    if p.exists():
        rep = json.loads(p.read_text())
        methods = rep.get("methods", {})
        if not with_bitset_np or "bitset_np" in methods:
            return rep
    pts = obj["points"]
    if with_bitset_np or M > 20000:
        methods = ["bitset_np", "boxsum"] if with_bitset_np else ["boxsum"]
    elif M <= 5000:
        methods = ["bitset", "bitset_np", "boxsum", "direct"]
    else:
        methods = ["bitset_np", "boxsum"]
    res = zx.verify_points(pts, d, methods=tuple(methods))
    rep = {"d": d, "M": M, "canonical_points_sha256": canon,
           "methods": {k: {"conflict": bool(v["conflict"]), "pair": v["pair"], "seconds": v["seconds"]}
                       for k, v in res["methods"].items()},
           "agree": res["agree"], "any_conflict": res["any_conflict"],
           "accepted_my": bool(not res["any_conflict"] and len(set(map(tuple, pts))) == M),
           "method_set_note": "+".join(methods)}
    p.write_text(json.dumps(rep, indent=1))
    return rep


def run_pinned(path, canon, d, M, timeout):
    PINNED_DIR.mkdir(parents=True, exist_ok=True)
    cache = pinned_cache_path(canon, d, M)
    if cache.exists():
        return json.loads(cache.read_text())
    out_path = PINNED_DIR / (safe_name(canon, d, M) + ".pinned_report.json")
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    t0 = time.time()
    rec = {"cmd": [PY, "-B", "-W", "error", str(PINNED), "--witness", str(path),
                   "--json-out", str(out_path)], "timeout_s": timeout,
           "witness_path_used": str(path)}
    try:
        proc = subprocess.run(rec["cmd"], cwd=str(CR), env=env, timeout=timeout,
                              capture_output=True, text=True)
        rec["returncode"] = proc.returncode
        rec["seconds"] = round(time.time() - t0, 2)
        rec["timed_out"] = False
        if out_path.exists():
            top = json.loads(out_path.read_text())
            rr = top.get("results", [{}])[0] if isinstance(top, dict) else {}
            rec["pinned_ok"] = bool(top.get("ok"))
            rec["summary"] = top.get("summary")
            rec["accepted"] = rr.get("accepted")
            rec["status"] = rr.get("status")
            rec["failed_checks"] = [c["name"] for c in rr.get("checks", []) if not c.get("ok")]
            det = rr.get("details", {})
            rec["pinned_reported_d"] = det.get("d")
            rec["pinned_reported_M"] = det.get("claimed_M")
            rec["pinned_methods"] = det.get("methods")
            rec["pinned_beats_baseline"] = det.get("beats_certified_baseline")
            rec["pinned_report_path"] = str(out_path.relative_to(MY))
        else:
            rec["pinned_ok"] = False
            rec["accepted"] = False
            rec["status"] = "no_json_report"
            rec["stderr_tail"] = (proc.stderr or "")[-500:]
    except subprocess.TimeoutExpired:
        rec["timed_out"] = True
        rec["seconds"] = round(time.time() - t0, 2)
        rec["returncode"] = None
        rec["accepted"] = None
        rec["status"] = "pinned_timeout"
        rec["note"] = f"pinned verifier did not finish within {timeout}s"
    cache.write_text(json.dumps(rec))
    return rec


def seed_from_outputs():
    """Seed caches with the round-2 captured round-1 reference reports."""
    for key, info in ROUND1_REFS.items():
        try:
            raw = Path(info["path"]).read_bytes()
            obj = json.loads(raw.decode())
            d = obj["d"]
            M = len(obj["points"])
            canon = zx.canonical_sha256(obj["points"], d)
            # my report
            myrep_path = MY / (info["pinned_report"].replace("pinned_round1ref_", "round1ref_").replace(".json", "_my.json"))
            # naming: pinned_round1ref_w02_134753.json -> round1ref_w02_my.json
            if key.startswith("w02"):
                myrep_path = MY / "outputs/round1ref_w02_my.json"
            elif key.startswith("w03"):
                myrep_path = MY / "outputs/round1ref_w03_my.json"
            else:
                myrep_path = MY / "outputs/round1ref_seed134705_my.json"
            if myrep_path.exists():
                mr = json.loads(myrep_path.read_text())
                rep = {"d": d, "M": M, "canonical_points_sha256": canon,
                       "methods": {k: {"conflict": v["conflict"], "pair": v.get("pair"),
                                       "seconds": v["seconds"]} for k, v in mr.get("methods", {}).items()},
                       "agree": mr.get("agree"), "any_conflict": mr.get("any_conflict"),
                       "accepted_my": mr.get("accepted"),
                       "method_set_note": "seeded from round2 outputs round1ref my report"}
                my_cache_path(canon, d, M).write_text(json.dumps(rep, indent=1))
            pr = MY / info["pinned_report"]
            if pr.exists():
                top = json.loads(pr.read_text())
                rr = top.get("results", [{}])[0]
                rec = {"cmd": ["pinned", "seeded-from", str(pr.relative_to(MY))],
                       "witness_path_used": str(info["path"]), "timed_out": False,
                       "pinned_ok": bool(top.get("ok")), "summary": top.get("summary"),
                       "accepted": rr.get("accepted"), "status": rr.get("status"),
                       "failed_checks": [c["name"] for c in rr.get("checks", []) if not c.get("ok")],
                       "pinned_reported_d": rr.get("details", {}).get("d"),
                       "pinned_reported_M": rr.get("details", {}).get("claimed_M"),
                       "pinned_methods": rr.get("details", {}).get("methods"),
                       "pinned_beats_baseline": rr.get("details", {}).get("beats_certified_baseline"),
                       "pinned_report_path": str(pr.relative_to(MY)),
                       "note": "captured round-2 pinned verification of round-1 reference witness"}
                pinned_cache_path(canon, d, M).write_text(json.dumps(rec))
            ROUND1_REF_CANON[key] = {"d": d, "M": M, "canonical": canon}
        except Exception as exc:  # noqa: BLE001
            print(f"[seed] warning {key}: {exc}", flush=True)


def discover(include_lead=True):
    files = []
    agents_seen = set()
    json_scanned = 0
    targets = sorted(R2_AGENTS.glob("qd-p3-w*"))
    if include_lead:
        targets += sorted(R2_AGENTS.glob("qd-pod3"))
    for ag in targets:
        if ag.name == MY.name:
            continue
        agents_seen.add(ag.name)
        for p in sorted(ag.rglob("*.json")):
            json_scanned += 1
            try:
                raw = p.read_bytes()
                obj = json.loads(raw.decode("utf-8"))
            except Exception:
                continue
            if not (isinstance(obj, dict) and obj.get("kind") == "discrete_z7"):
                continue
            d = obj.get("d")
            pts = obj.get("points")
            if not isinstance(d, int) or not isinstance(pts, list) or not pts:
                continue
            try:
                canon = zx.canonical_sha256(pts, d)
            except Exception:
                continue
            rel = str(p.relative_to(R2_AGENTS))
            flags = [kw for kw in INVALID_KEYWORDS if kw in rel]
            files.append({"agent": ag.name, "path": str(p), "rel": rel,
                          "raw_sha256": zx.sha256_bytes(raw) if hasattr(zx, "sha256_bytes") else hashlib.sha256(raw).hexdigest(),
                          "bytes": len(raw), "witness_id": obj.get("witness_id"), "d": d,
                          "claimed_M": obj.get("claimed_M"), "M": len(pts),
                          "canonical_points_sha256": canon,
                          "schema_errors": zx.validate_witness_structure(obj),
                          "path_flags": flags, "obj": obj})
    return files, sorted(agents_seen), json_scanned


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=float, default=900.0)
    ap.add_argument("--pinned-records", action="store_true",
                    help="run pinned verifier for unique sets with M > 134753")
    ap.add_argument("--pinned-all-new", action="store_true",
                    help="run pinned verifier for every unique set not already cached")
    ap.add_argument("--with-bitset-np", action="store_true",
                    help="also run bitset_np for every unique set (default: only M>134753 or <=20000)")
    ap.add_argument("--include-lead", action="store_true", default=True)
    args = ap.parse_args(argv)
    t_start = time.time()
    seed_from_outputs()
    files, agents_seen, json_scanned = discover(include_lead=args.include_lead)
    by_canon = {}
    for f in files:
        by_canon.setdefault(f["canonical_points_sha256"], []).append(f)
    # known round-1 reference canonical shas
    ref_canons = {v["canonical"] for v in ROUND1_REF_CANON.values()}

    unique = {}
    for ci, (canon, group) in enumerate(sorted(by_canon.items()), 1):
        f0 = group[0]
        d, M, obj = f0["d"], f0["M"], f0["obj"]
        t0 = time.time()
        want_bitset = args.with_bitset_np or M > ROUND1_BEST_D10 or d != 10
        mine = run_mine(obj, canon, d, M, with_bitset_np=want_bitset)
        # pinned policy
        pinned_cached = pinned_cache_path(canon, d, M)
        if pinned_cached.exists():
            pinned = json.loads(pinned_cached.read_text())
        elif canon in ref_canons:
            pinned = {"status": "seeded_missing", "accepted": None,
                      "note": "round1 reference set; pinned report not yet captured"}
        elif args.pinned_all_new or (args.pinned_records and M > ROUND1_BEST_D10):
            pinned = run_pinned(Path(f0["path"]), canon, d, M, args.timeout)
        else:
            pinned = {"status": "pinned_deferred", "accepted": None, "timed_out": None,
                      "note": "pinned not run in this pass (below-record candidate or wrap-up); my exact boxsum certificate recorded"}
        bound = zx.compare_baseline(M, d)
        path_flags = sorted({kw for g in group for kw in g["path_flags"]})
        unique[canon] = {
            "d": d, "M": M, "canonical_points_sha256": canon,
            "witness_ids": sorted({str(g["witness_id"]) for g in group}),
            "agents": sorted({g["agent"] for g in group}),
            "n_files": len(group),
            "files": sorted({g["rel"] for g in group}),
            "path_flags": path_flags,
            "is_round1_reference_set": canon in ref_canons,
            "my_checker": mine["methods"],
            "my_checker_agree": mine["agree"],
            "my_checker_accepted": mine["accepted_my"],
            "method_set_note": mine.get("method_set_note"),
            "pinned": pinned,
            "bound": bound,
            "beats_certified_baseline": bound["beats_certified_baseline"],
            "exceeds_round1_best_134753": bool(M > ROUND1_BEST_D10),
            "is_valid": bool(mine["accepted_my"]),
            "wall_seconds": round(time.time() - t0, 2),
        }
        print(f"[{ci}/{len(by_canon)}] {f0['agent']} d={d} M={M} valid={mine['accepted_my']} "
              f"pinned={pinned.get('status')} beatsB={bound['beats_certified_baseline']} "
              f"exceeds134753={M > ROUND1_BEST_D10} flags={path_flags} ({time.time()-t0:.1f}s)",
              flush=True)

    # per-file records
    entries = []
    for f in files:
        ur = unique[f["canonical_points_sha256"]]
        entries.append({
            "agent": f["agent"], "path_rel_to_round2_agents": f["rel"],
            "raw_sha256": f["raw_sha256"], "bytes": f["bytes"],
            "witness_id": f["witness_id"], "d": f["d"], "M": f["M"],
            "claimed_M": f["claimed_M"],
            "schema_valid": not f["schema_errors"], "schema_errors": f["schema_errors"],
            "canonical_points_sha256": f["canonical_points_sha256"],
            "my_checker_accepted": ur["my_checker_accepted"],
            "pinned_status": ur["pinned"].get("status"),
            "pinned_accepted": ur["pinned"].get("accepted"),
            "beats_certified_baseline": ur["beats_certified_baseline"],
            "threshold_M": ur["bound"]["threshold_M"],
            "deficit_to_threshold": ur["bound"]["deficit_to_threshold"],
            "exceeds_round1_best_134753": ur["exceeds_round1_best_134753"],
            "is_valid": ur["is_valid"],
            "path_flags": f["path_flags"],
            "invalid_or_retracted": bool(f["path_flags"] or not ur["my_checker_accepted"]),
        })
    entries.sort(key=lambda e: (e["d"], -e["M"], e["agent"], e["path_rel_to_round2_agents"]))

    # best valid by dimension (round2 candidates)
    best_by_d = {}
    for canon, ur in unique.items():
        if not ur["is_valid"]:
            continue
        d = ur["d"]
        cur = best_by_d.get(str(d))
        if cur is None or ur["M"] > cur["M"]:
            best_by_d[str(d)] = {"d": d, "M": ur["M"], "canonical_points_sha256": canon,
                                 "agents": ur["agents"], "witness_ids": ur["witness_ids"],
                                 "my_checker_accepted": True,
                                 "pinned_status": ur["pinned"].get("status"),
                                 "pinned_accepted": ur["pinned"].get("accepted"),
                                 "beats_certified_baseline": ur["beats_certified_baseline"],
                                 "exceeds_round1_best_134753": ur["exceeds_round1_best_134753"],
                                 "bound": ur["bound"]}
    invalid = []
    for canon, ur in unique.items():
        if not ur["is_valid"] or ur["path_flags"]:
            invalid.append({"d": ur["d"], "M": ur["M"], "canonical_points_sha256": canon,
                            "agents": ur["agents"], "files": ur["files"],
                            "path_flags": ur["path_flags"],
                            "my_checker_accepted": ur["my_checker_accepted"],
                            "my_checker_conflicts": {k: v for k, v in ur["my_checker"].items() if v["conflict"]},
                            "pinned_status": ur["pinned"].get("status"),
                            "pinned_accepted": ur["pinned"].get("accepted")})
    above = [{"d": ur["d"], "M": ur["M"], "canonical_points_sha256": canon,
              "agents": ur["agents"], "files": ur["files"],
              "is_valid": ur["is_valid"],
              "my_checker_accepted": ur["my_checker_accepted"],
              "pinned": ur["pinned"],
              "beats_certified_baseline": ur["beats_certified_baseline"]}
             for canon, ur in unique.items() if ur["M"] > ROUND1_BEST_D10]
    beating = [{"d": ur["d"], "M": ur["M"], "canonical_points_sha256": canon,
                "agents": ur["agents"], "is_valid": ur["is_valid"],
                "my_checker_accepted": ur["my_checker_accepted"], "pinned": ur["pinned"]}
               for canon, ur in unique.items() if ur["beats_certified_baseline"] and ur["is_valid"]]

    round1_ref_summary = {}
    for key, info in ROUND1_REF_CANON.items():
        canon = info["canonical"]
        ur = unique.get(canon)
        pr = MY / ROUND1_REFS[key]["pinned_report"]
        prec = None
        if pr.exists():
            top = json.loads(pr.read_text())
            rr = top.get("results", [{}])[0]
            prec = {"pinned_ok": bool(top.get("ok")), "accepted": rr.get("accepted"),
                    "status": rr.get("status"),
                    "failed_checks": [c["name"] for c in rr.get("checks", []) if not c.get("ok")],
                    "sha256": rr.get("details", {}).get("sha256")}
        round1_ref_summary[key] = {
            "d": info["d"], "M": info["M"], "canonical_points_sha256": canon,
            "path": str(ROUND1_REFS[key]["path"]), "raw_sha256_prefix": ROUND1_REFS[key]["raw_sha256_prefix"],
            "raw_sha256": zx.sha256_file(ROUND1_REFS[key]["path"]),
            "my_checker": (ur["my_checker"] if ur else None),
            "my_checker_accepted": (ur["my_checker_accepted"] if ur else None),
            "pinned": prec,
        }

    ledger = {
        "ledger_id": "qd-p3-w23-ROUND2-verification-ledger-v1",
        "agent": "qd-p3-w23", "seat": "nonK5", "pod": "pod3_d10_push",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "scope": "Round-2 candidate discrete_z7 witness JSONs under runs/round2/pod3_d10_push/agents/qd-p3-w01..w22 (and qd-pod3 lead dir flagged); round-1 reference best d10 witnesses re-verified separately",
        "verifier": {"pinned": "checks/verify_lower_and_quantum.py", "pinned_sha256": zx.sha256_file(PINNED),
                     "pinned_version": "1.1.0", "my_checker": "scripts/z7_exact.py",
                     "my_methods": ["boxsum exact separable cyclic box sums (chunked Boolean for d>=10)",
                                    "bitset_np word-parallel coordinate-value big-int bitsets",
                                    "bitset/direct for small M"]},
        "baseline": zx.BASELINE_STR, "integer_rule": "M*10^(16d) > 32588407547461085^d",
        "round1_best_d10": ROUND1_BEST_D10, "target_d10_threshold": zx.threshold(10),
        "scan": {"agents_scanned": agents_seen, "n_agents": len(agents_seen),
                 "n_json_files_scanned": json_scanned, "n_candidate_files": len(files),
                 "n_unique_point_sets": len(unique), "wall_seconds": round(time.time() - t_start, 1)},
        "round1_reference_best_d10": round1_ref_summary,
        "candidates_exceeding_134753": above,
        "candidates_exceeding_134753_valid": [x for x in above if x["is_valid"]],
        "baseline_beating_findings": beating,
        "n_baseline_beating": len(beating),
        "invalid_or_retracted": invalid,
        "best_valid_by_d_round2_candidates": best_by_d,
        "best_valid_overall_including_round1_refs": {
            **{k: {"d": v["d"], "M": v["M"], "source": "round2 candidate",
                   "canonical_points_sha256": v["canonical_points_sha256"]} for k, v in best_by_d.items()},
            "10": {"d": 10, "M": max([ROUND1_BEST_D10] + [v["M"] for v in best_by_d.values() if v["d"] == 10]),
                   "source": "max(round1 best 134753, best valid round2 candidate)"},
        },
        "unique_point_sets": unique,
        "files": entries,
        "honest_limits": [
            "No baseline-beating witness unless baseline_beating_findings is non-empty (then reported immediately).",
            "Pinned verifier v1.1.0 at d=10 uses O(M^2 d) bitset / bucketed methods and takes minutes per witness; it is run for candidates with M>134753 and reused for identical round-1 reference sets; below-record candidates carry my exact boxsum certificate and pinned status pinned_deferred.",
            "Round-1 134753 witnesses have two distinct canonical point sets (w02 canonicalPS raw sha 661c3bf2..., w03 raw sha 18da2fd6...); both are valid, both show 32 size-367 cosets with allowed(c)=16807 and are maximal (see outputs/coset_*.json).",
        ],
    }
    out = MY / "ROUND2_verification_ledger.json"
    out.write_text(json.dumps(ledger, indent=1))
    print(f"\nledger written: {out}")
    print(f"agents={len(agents_seen)} json_scanned={json_scanned} candidate_files={len(files)} unique={len(by_canon)} "
          f"valid={sum(1 for u in unique.values() if u['is_valid'])} invalid={len(invalid)} above134753={len(above)} beating={len(beating)}")
    for d in sorted(best_by_d, key=int):
        b = best_by_d[d]
        print(f"  best valid round2 d={d}: M={b['M']} pinned={b['pinned_status']} beatsB={b['beats_certified_baseline']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
