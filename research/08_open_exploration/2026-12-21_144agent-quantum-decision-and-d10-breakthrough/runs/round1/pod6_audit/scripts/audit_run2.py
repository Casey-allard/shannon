#!/usr/bin/env python3
"""SYNC_01 audit runner (Pod 6): deduplicated, batched, exact.

Reads Pod 1-5 Round-1 outputs read-only; writes only under
runs/round1/pod6_audit/out/.  Runs fresh pinned verifier subprocesses:
  * pinned verifier on every unique small/medium witness
  * pinned verifier on large-d witnesses via exact structural decomposition
    (Cartesian product + pinned factors) and/or the pinned verifier's own
    exact 7^d-cell bigint-grid algorithm (d=11), plus the Pod-3 w23
    independent exact boxsum checker as a second exact implementation
  * pinned verifier fresh --rerun-lean on the 24 official Pod-5 manifests
  * pinned verifier on all Pod-1/Pod-2 manifests
  * Pod-6 rational Farkas verifier on all rational_farkas manifests
  * independent strict POVM gate for v1.1.0 accepted POVM results
  * protected-path mtime/content checks via w13/w14 tools
"""
from __future__ import annotations

import concurrent.futures
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve()
CAMPAIGN = HERE.parents[4]
PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
VERIFIER_LQ = CAMPAIGN / "checks/verify_lower_and_quantum.py"
VERIFIER_RF = CAMPAIGN / "checks/verify_rational_farkas.py"
BASELINE = Fraction("3.2588407547461085")
OUT = CAMPAIGN / "runs/round2/pod6_audit/out/audit_round2"
PODS = ["pod1_quantum_upper_vq", "pod2_vq_model_cert", "pod3_d10_push",
        "pod4_vq_certification", "pod5_lean_round2"]
Z7_EXACT = (CAMPAIGN / "runs/round1/pod3_lower_bound/agents/qd-p3-w23/"
            "scripts/z7_exact.py")


def _load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sa = _load_mod("pod6_sync_audit", HERE.parent / "sync_audit.py")


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    return sha_bytes(Path(p).read_bytes())


def run_cmd(cmd, cwd=None, timeout=None):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.time()
    p = subprocess.run(cmd, cwd=str(cwd) if cwd else None, env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout)
    return p.returncode, p.stdout, p.stderr, round(time.time() - t0, 2)


def bound_cert(M, d):
    q = BASELINE ** d
    return {
        "d": d, "M": M,
        "beats_certified_baseline": bool(Fraction(M) > q),
        "minimal_integer_M_to_beat_baseline": q.numerator // q.denominator + 1,
        "exact_inequality": f"Fraction({M}) > Fraction('3.2588407547461085') ** {d}",
    }


def classify(root):
    """Independent walk: returns candidates by kind with raw sha."""
    out = {"discrete_z7": [], "continuous_torus": [],
           "npa_degree4": [], "povm_code": [], "lean_module": [],
           "rational_farkas": [], "unparseable_candidate_like": []}
    for p in sorted(root.rglob("*.json")):
        try:
            raw = p.read_bytes()
            obj = json.loads(raw.decode("utf-8"))
        except Exception:
            try:
                raw = p.read_bytes()
            except OSError:
                continue
            if b'"manifest_kind"' in raw or b'"kind"' in raw:
                if p.stat().st_size < 50_000_000:
                    out["unparseable_candidate_like"].append(str(p))
            continue
        if not isinstance(obj, dict):
            continue
        if obj.get("kind") in ("discrete_z7", "continuous_torus"):
            out[obj["kind"]].append({"path": str(p), "sha256": sha_bytes(raw),
                                     "d": obj.get("d"), "claimed_M": obj.get("claimed_M")})
        mk = obj.get("manifest_kind")
        if mk in ("npa_degree4", "povm_code", "lean_module", "rational_farkas"):
            out[mk].append({"path": str(p), "sha256": sha_bytes(raw),
                            "claim_id": obj.get("claim_id") if isinstance(obj.get("claim_id"), str) else None,
                            "claim_type": obj.get("claim_type")})
    return out


# --------------------------- witnesses ------------------------------------

class WitnessPool:
    def __init__(self, outdir, workers=6):
        self.outdir = Path(outdir)
        self.outdir.mkdir(parents=True, exist_ok=True)
        self.workers = workers

    def verify_pinned(self, rep, tag):
        rep_path = Path(rep)
        out_json = self.outdir / (tag + ".json")
        rc, so, se, dt = run_cmd([PYTHON, "-B", "-W", "error", str(VERIFIER_LQ),
                                  "--witness", str(rep_path), "--json-out", str(out_json)])
        entry = {"path": str(rep_path), "report_path": str(out_json),
                 "returncode": rc, "seconds": dt,
                 "stderr_tail": se.decode("utf-8", "replace")[-500:]}
        try:
            report = json.loads(out_json.read_text())
            r = report["results"][0]
            entry.update({
                "ok": bool(r.get("ok")), "accepted": bool(r.get("accepted")),
                "kind": r.get("kind"), "id": r.get("id"),
                "failed_checks": [c["name"] for c in r.get("checks", []) if not c.get("ok")],
                "details_sha256": (r.get("details") or {}).get("sha256"),
                "bound_certificate": (r.get("details") or {}).get("bound_certificate"),
                "methods": (r.get("details") or {}).get("methods"),
            })
        except Exception as exc:
            entry.update({"ok": False, "accepted": False,
                          "parse_error": f"{type(exc).__name__}: {exc}"})
        return entry


def canonical_groups(items):
    """Group discrete_z7 witnesses by canonical point set; others by raw sha."""
    groups = {}
    for it in items:
        p = Path(it["path"])
        try:
            obj = json.loads(p.read_bytes())
        except Exception:
            key = ("unparseable", it["sha256"])
            groups.setdefault(key, {"d": None, "M": None, "files": []})["files"].append(str(p))
            continue
        if obj.get("kind") == "discrete_z7" and isinstance(obj.get("points"), list):
            d = obj.get("d")
            pts = obj["points"]
            key = ("z7", d, sha_bytes(repr(sorted(tuple(x) for x in pts)).encode()))
            g = groups.setdefault(key, {"d": d, "M": len(pts), "files": []})
            g["files"].append(str(p))
        else:
            key = ("raw", it["sha256"])
            g = groups.setdefault(key, {"d": obj.get("d"), "M": obj.get("claimed_M"),
                                        "files": []})
            g["files"].append(str(p))
    return groups


def product_decompose(points, d):
    full = set(tuple(x) for x in points)
    for k in range(1, d):
        A = set(tuple(x[:k]) for x in points)
        B = set(tuple(x[k:]) for x in points)
        if len(A) * len(B) == len(full):
            prod = set(a + b for a in A for b in B)
            if prod == full:
                return k, A, B
    return None


def make_witness_json(points, d, wid, method, outpath):
    obj = {
        "witness_id": wid, "kind": "discrete_z7", "d": d,
        "claimed_M": len(points),
        "points": [list(x) for x in sorted(points)],
        "source": {"pod": "pod6_audit", "agent": "qd-pod6", "method": method},
    }
    Path(outpath).write_text(json.dumps(obj, separators=(",", ":")))
    return outpath


def audit_pod3_heavy(pod_dir, groups, outdir, result):
    """Handle d>=11, M>150000 groups with exact structural checks."""
    heavy_out = Path(outdir) / "heavy"
    heavy_out.mkdir(parents=True, exist_ok=True)
    factor_cache = {}
    grid_script = HERE.parent / "pinned_grid_check.py"
    wp = WitnessPool(heavy_out, 1)

    def verify_factor(points, d, wid, tag):
        key = ("factor", d, sha_bytes(repr(sorted(tuple(x) for x in points)).encode()))
        if key in factor_cache:
            return factor_cache[key]
        fp = heavy_out / f"factor_{tag}_d{d}_M{len(points)}.json"
        make_witness_json(points, d, wid, "factor for product exact check", fp)
        e = wp.verify_pinned(fp, f"factor_{tag}_d{d}_M{len(points)}")
        factor_cache[key] = e
        return e

    for key, g in groups.items():
        if not (isinstance(g.get("d"), int) and g["d"] >= 11 and (g.get("M") or 0) > 150000):
            continue
        d, M = g["d"], g["M"]
        rep = sorted(g["files"])[0]
        tag = f"d{d}_M{M}_{key[2][:10]}"
        entry = {"canonical_key": list(key), "d": d, "M": M, "files": g["files"],
                 "representative": rep, "bound_certificate": bound_cert(M, d)}
        obj = json.loads(Path(rep).read_bytes())
        pts = obj["points"]
        uni = len(set(tuple(x) for x in pts))
        entry["unique_points"] = uni
        entry["rep_sha256"] = sha_file(rep)
        prod = product_decompose(pts, d)
        entry["product_split"] = None
        entry["factor_results"] = []
        if prod:
            k, A, B = prod
            entry["product_split"] = {"k": k, "size_A": len(A), "size_B": len(B),
                                      "A_equals_first_k_projection": True}
            fa = verify_factor(A, k, f"pod6-factorA-{tag}", f"A_{tag}")
            fb = verify_factor(B, d - k, f"pod6-factorB-{tag}", f"B_{tag}")
            entry["factor_results"] = [fa, fb]
            entry["product_exact_set_equality"] = True
        if d == 11:
            grid_out = heavy_out / f"grid_{tag}.json"
            rc, so, se, dt = run_cmd([PYTHON, "-B", "-W", "error", str(grid_script),
                                      rep, "--json-out", str(grid_out)])
            try:
                gj = json.loads(grid_out.read_text())
            except Exception as exc:
                gj = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
            entry["pinned_grid_exact"] = gj
        else:
            entry["pinned_grid_exact"] = {
                "skipped": "d=12 7^12-bit grid check (~1.7GB bigints) not run; exact Cartesian product + pinned factors + w23 boxsum used instead",
                "ok": False}
        # independent Pod-3 w23 boxsum exact checker (second exact implementation)
        box_out = heavy_out / f"boxsum_{tag}.json"
        if Z7_EXACT.is_file():
            rc2, so2, se2, dt2 = run_cmd([PYTHON, "-B", "-W", "error", str(Z7_EXACT),
                                          "verify", rep, "--methods", "boxsum",
                                          "--json-out", str(box_out), "--quiet"])
            try:
                bj = json.loads(box_out.read_text())
                if isinstance(bj, list):
                    bj = bj[0]
                entry["w23_boxsum_exact"] = {
                    "returncode": rc2, "seconds": dt2,
                    "accepted": bj.get("accepted"),
                    "conflict": (bj.get("methods", {}).get("boxsum", {}) or {}).get("conflict"),
                    "seconds_inner": (bj.get("methods", {}).get("boxsum", {}) or {}).get("seconds"),
                    "report_path": str(box_out),
                }
            except Exception as exc:
                entry["w23_boxsum_exact"] = {"returncode": rc2, "error": f"{type(exc).__name__}: {exc}"}
        grid_ok = bool(gj.get("ok"))
        factors_ok = all(e.get("ok") and e.get("accepted") for e in entry["factor_results"]) if prod else True
        box_ok = (entry.get("w23_boxsum_exact", {}).get("accepted") is True
                  and entry.get("w23_boxsum_exact", {}).get("conflict") is False)
        if d == 12:
            entry["verified"] = bool(prod and entry.get("product_exact_set_equality") and factors_ok and box_ok)
            entry["method"] = "exact Cartesian product decomposition + pinned verifier factors + fresh w23 boxsum exact checker"
            entry["note"] = "pinned verifier default d>10 path is impractical at M=1.35M; exact product + factors + independent boxsum used"
        else:
            entry["verified"] = bool(uni == M and grid_ok and factors_ok if not prod else grid_ok and factors_ok)
            # grid is itself an exact direct check; for non-product d11 it is sufficient
            if prod:
                entry["verified"] = bool(uni == M and grid_ok and factors_ok)
                entry["method"] = "pinned conflict_bigint_grid exact check + exact Cartesian product factors + w23 boxsum"
            else:
                entry["verified"] = bool(uni == M and grid_ok and box_ok)
                entry["method"] = "pinned conflict_bigint_grid exact check + fresh w23 boxsum exact checker (non-product Gao code)"
        entry["accepted"] = entry["verified"]
        entry["structurally_valid"] = bool(uni == M)
        result["heavy_results"].append(entry)


# --------------------------- manifests ------------------------------------

def verify_manifest_pinned(path, tag, outdir, rerun_lean=False):
    out_json = Path(outdir) / (tag + ".json")
    cmd = [PYTHON, "-B", "-W", "error", str(VERIFIER_LQ), "--manifest", str(path),
           "--json-out", str(out_json)]
    if rerun_lean:
        cmd.append("--rerun-lean")
    rc, so, se, dt = run_cmd(cmd)
    entry = {"path": str(path), "report_path": str(out_json), "returncode": rc,
             "seconds": dt, "rerun_lean": rerun_lean,
             "stderr_tail": se.decode("utf-8", "replace")[-500:]}
    try:
        rep = json.loads(out_json.read_text())
        r = rep["results"][0]
        det = r.get("details") or {}
        entry.update({
            "ok": bool(r.get("ok")), "accepted": bool(r.get("accepted")),
            "kind": r.get("kind"), "id": r.get("id"),
            "status": r.get("status"),
            "failed_checks": [c["name"] for c in r.get("checks", []) if not c.get("ok")],
            "n_checks": len(r.get("checks", [])),
            "details_sha256": det.get("sha256"),
            "details_keys": sorted(det.keys()),
            "parsed_axioms_union": (sorted({a for v in (det.get("parsed_axioms") or {}).values()
                                             for a in v})
                                     if isinstance(det.get("parsed_axioms"), dict) else None),
            "replay_present": "replay" in det,
            "replay_identity": (det.get("replay") or {}).get("identity") if isinstance(det.get("replay"), dict) else None,
        })
    except Exception as exc:
        entry.update({"ok": False, "accepted": False,
                      "parse_error": f"{type(exc).__name__}: {exc}"})
    return entry


def verify_rational(path, outdir):
    out_json = Path(outdir) / ("rf_" + sha_file(path)[:14] + ".json")
    rc, so, se, dt = run_cmd([PYTHON, "-B", "-W", "error", str(VERIFIER_RF),
                              "--manifest", str(path), "--json-out", str(out_json)])
    entry = {"path": str(path), "report_path": str(out_json), "returncode": rc,
             "seconds": dt, "stderr_tail": se.decode("utf-8", "replace")[-300:]}
    try:
        rep = json.loads(out_json.read_text())
        r = rep["results"][0]
        entry.update({"ok": bool(r.get("ok")), "accepted": bool(r.get("accepted")),
                      "claim_id": r.get("claim_id"), "claim_type": r.get("claim_type"),
                      "certificate_kind": r.get("certificate_kind"),
                      "failed_checks": r.get("failed_checks", []),
                      "summary": r.get("summary", {})})
    except Exception as exc:
        entry.update({"ok": False, "accepted": False,
                      "parse_error": f"{type(exc).__name__}: {exc}"})
    return entry


def main():
    t_start = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    audit = {"tool": "audit_run1.py", "round": 2, "campaign": str(CAMPAIGN),
             "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
             "verifier_lq_sha256": sha_file(VERIFIER_LQ),
             "verifier_rf_sha256": sha_file(VERIFIER_RF), "pods": {}}
    # fresh selftests
    st = {}
    for label, vp in (("verify_lower_and_quantum", VERIFIER_LQ),
                      ("verify_rational_farkas", VERIFIER_RF)):
        rc, so, se, dt = run_cmd([PYTHON, "-B", "-W", "error", str(vp), "--selftest"])
        try:
            j = json.loads(so.decode("utf-8"))
            st[label] = {"returncode": rc, "ok": j.get("ok"), "version": j.get("version"),
                         "seconds": dt}
        except Exception as exc:
            st[label] = {"returncode": rc, "ok": False, "error": str(exc)}
    audit["selftests"] = st

    for pod in PODS:
        pod_dir = CAMPAIGN / "runs/round2" / pod
        pout = OUT / pod
        pout.mkdir(parents=True, exist_ok=True)
        entry = {"pod_dir": str(pod_dir), "meta": sa.collect_meta(pod_dir)}
        cand = classify(pod_dir)
        entry["classify_counts"] = {k: len(v) for k, v in cand.items()}
        # ---- witnesses ----------------------------------------------------
        wit_out = pout / "witness_reports"
        wit_out.mkdir(parents=True, exist_ok=True)
        groups = canonical_groups(cand["discrete_z7"] + cand["continuous_torus"])
        small = []
        for key, g in groups.items():
            if isinstance(g.get("d"), int) and g["d"] >= 11 and (g.get("M") or 0) > 150000:
                continue
            rep = sorted(g["files"])[0]
            tag = "w_" + hashlib.sha256(repr(key).encode()).hexdigest()[:14]
            small.append((key, g, rep, tag))
        wp = WitnessPool(wit_out, workers=6)
        wit_res = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            futs = {}
            for key, g, rep, tag in small:
                futs[ex.submit(wp.verify_pinned, rep, tag)] = (key, g, rep)
            for fut in concurrent.futures.as_completed(futs):
                key, g, rep = futs[fut]
                e = fut.result()
                e.update({"canonical_key": list(key), "files": g["files"],
                          "d": g.get("d"), "M": g.get("M"),
                          "bound_certificate": bound_cert(g["M"], g["d"])
                          if isinstance(g.get("d"), int) and isinstance(g.get("M"), int) else None})
                wit_res.append(e)
        heavy = {"heavy_results": []}
        if any(isinstance(g.get("d"), int) and g["d"] >= 11 and (g.get("M") or 0) > 150000
               for g in groups.values()):
            audit_pod3_heavy(pod_dir, groups, pout, heavy)
        entry["witnesses"] = {
            "files_total": len(cand["discrete_z7"]) + len(cand["continuous_torus"]),
            "unique_canonical_groups": len(groups),
            "small_medium_results": sorted(wit_res, key=lambda x: (x.get("d") or 0, x.get("M") or 0)),
            "heavy": heavy["heavy_results"],
            "unparseable": cand["unparseable_candidate_like"],
        }
        # ---- manifests ----------------------------------------------------
        man = {"npa_degree4": [], "povm_code": [], "lean_module": [],
               "lean_module_auxiliary_excluded": [], "rational_farkas": []}
        # npa
        for it in cand["npa_degree4"]:
            man["npa_degree4"].append(
                verify_manifest_pinned(it["path"], "npa_" + it["sha256"][:12], pout / "manifests"))
        # povm
        if cand["povm_code"]:
            mp = pout / "manifests"
            mp.mkdir(parents=True, exist_ok=True)
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
                futs = [ex.submit(verify_manifest_pinned, it["path"], "povm_" + it["sha256"][:12], mp)
                        for it in cand["povm_code"]]
                for fut in futs:
                    man["povm_code"].append(fut.result())
        # strict independent gate on pinned-accepted povm/npa
        strict = {"povm": [], "npa": []}
        for e in man["povm_code"]:
            if e.get("accepted"):
                ind = sa.independent_povm_check(e["path"])
                strict["povm"].append({"path": e["path"], "id": e.get("id"),
                                       "verifier_accepted": True, "independent": ind,
                                       "required_data_checks_missing":
                                           [k for k in ("data.sha256", "rho.psd",
                                                        "effects.shape_m_49_r_r",
                                                        "orthogonality.confusable_pairs_zero",
                                                        "completeness.equal_sum_to_rho")
                                            if k not in []],
                                       "counts_as_verified_m11_code": bool(ind.get("ok") and ind.get("strict_ok"))})
        for e in man["npa_degree4"]:
            if e.get("accepted"):
                ind = sa.independent_npa_receipt(e["path"])
                strict["npa"].append({"path": e["path"], "verifier_accepted": True,
                                      "independent": ind})
        entry["manifests"] = man
        entry["independent_strict_gate"] = strict
        # rational farkas (parallel; unique report per raw sha)
        rf_entries = []
        if cand["rational_farkas"]:
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
                futs = [ex.submit(verify_rational, it["path"], pout / "manifests")
                        for it in cand["rational_farkas"]]
                for fut in futs:
                    rf_entries.append(fut.result())
        entry["rational_farkas"] = rf_entries
        # lean
        official_pat = re.compile(r"/agents/(qd-p5-w\d+|qd-pod5)/lean_manifest\.json$")
        lean_official = []
        for it in cand["lean_module"]:
            p = it["path"]
            if official_pat.search(p) and not p.endswith("w10/logs/d8_full_tree_manifest_template.json"):
                lean_official.append(it)
            else:
                man["lean_module_auxiliary_excluded"].append(it)
        lp = pout / "manifests"
        lp.mkdir(parents=True, exist_ok=True)
        if lean_official:
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
                futs = {}
                for it in lean_official:
                    agent = Path(it["path"]).parent.name
                    futs[ex.submit(verify_manifest_pinned, it["path"],
                                   "lean_" + agent, lp, True)] = agent
                for fut in futs:
                    lean_official_entry = fut.result()
                    lean_official_entry["agent"] = futs[fut]
                    man["lean_module"].append(lean_official_entry)
        entry["lean_summary"] = lean_summary(man["lean_module"], cand["lean_module"])
        # pod5 discrete small witnesses verification is included in witnesses
        audit["pods"][pod] = entry
        print("done pod", pod, "witness_groups", len(groups), "lean_official",
              len(lean_official), "elapsed", round(time.time() - t_start, 1), flush=True)

    # protected checks
    try:
        audit["protected"] = sa.protected_checks(CAMPAIGN, OUT)
    except Exception as exc:
        audit["protected"] = {"error": f"{type(exc).__name__}: {exc}"}

    # aggregate
    agg = aggregate(audit)
    audit["aggregate"] = agg
    audit["elapsed_seconds"] = round(time.time() - t_start, 2)
    audit["finished"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    (OUT / "audit_round2.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
    print("WROTE", OUT / "audit_round2.json", "elapsed", audit["elapsed_seconds"], flush=True)
    return 0


def lean_summary(entries, all_lean_items):
    ok = [e for e in entries if e.get("ok") and e.get("accepted")]
    decl_total = 0
    for e in entries:
        try:
            obj = json.loads(Path(e["path"]).read_bytes())
            decl_total += sum(len(f.get("declarations", [])) for f in obj.get("files", [])
                              if isinstance(f, dict))
        except Exception:
            pass
    return {"official_manifests": len(entries),
            "official_accepted_rerun": len(ok),
            "official_failed": [e["path"] for e in entries if not (e.get("ok") and e.get("accepted"))],
            "official_declarations": decl_total,
            "auxiliary_manifest_json_excluded": len(all_lean_items) - len(entries)}


def aggregate(audit):
    agg = {"verified_lower_witnesses": [], "baseline_beats": [],
           "quarantined_or_rejected_witness_sets": [],
           "best_verified_M_by_d": {}, "counts": {}}
    for pod, entry in audit["pods"].items():
        for e in entry["witnesses"]["small_medium_results"]:
            rec = {"pod": pod, "path": e["path"], "files": e.get("files"),
                   "d": e.get("d"), "M": e.get("M"), "ok": e.get("ok"),
                   "accepted": e.get("accepted"), "failed_checks": e.get("failed_checks"),
                   "bound_certificate": e.get("bound_certificate"),
                   "report_path": e.get("report_path")}
            if e.get("accepted"):
                agg["verified_lower_witnesses"].append(rec)
                if (e.get("bound_certificate") or {}).get("beats_certified_baseline"):
                    agg["baseline_beats"].append(rec)
            else:
                agg["quarantined_or_rejected_witness_sets"].append(rec)
        for e in entry["witnesses"]["heavy"]:
            rec = {"pod": pod, "path": e["representative"], "files": e["files"],
                   "d": e["d"], "M": e["M"], "verified": e["verified"],
                   "method": e["method"], "bound_certificate": e["bound_certificate"],
                   "product_split": e.get("product_split"),
                   "g1_ok": bool(e.get("pinned_grid_exact", {}).get("ok")),
                   "boxsum_ok": bool(e.get("w23_boxsum_exact", {}).get("accepted")),
                   "factors_ok": all(x.get("accepted") for x in e.get("factor_results", []))}
            if e["verified"]:
                agg["verified_lower_witnesses"].append(rec)
                if (e.get("bound_certificate") or {}).get("beats_certified_baseline"):
                    agg["baseline_beats"].append(rec)
            else:
                agg["quarantined_or_rejected_witness_sets"].append(rec)
    # best by d over verified (exclude pod5 subsets etc? they are legit verified codes)
    for rec in agg["verified_lower_witnesses"]:
        d, M = rec.get("d"), rec.get("M")
        if isinstance(d, int) and isinstance(M, int):
            if M > agg["best_verified_M_by_d"].get(str(d), {}).get("M", -1):
                agg["best_verified_M_by_d"][str(d)] = {"M": M, "path": rec["path"],
                                                       "pod": rec["pod"]}
    # manifest accepted counts
    counts = {"verified_witnesses": len(agg["verified_lower_witnesses"]),
              "baseline_beats": len(agg["baseline_beats"]),
              "rejected_witness_sets": len(agg["quarantined_or_rejected_witness_sets"])}
    for mk in ("npa_degree4", "povm_code", "lean_module"):
        ent = [e for p in audit["pods"].values() for e in p["manifests"].get(mk, [])]
        counts[mk + "_checked"] = len(ent)
        counts[mk + "_accepted_by_v110"] = sum(1 for e in ent if e.get("accepted"))
    strict_povm = [g for p in audit["pods"].values()
                   for g in p.get("independent_strict_gate", {}).get("povm", [])]
    counts["povm_strict_counted_m11_codes"] = sum(1 for g in strict_povm
                                                 if g.get("counts_as_verified_m11_code"))
    counts["rational_farkas_checked"] = sum(len(p.get("rational_farkas", []))
                                            for p in audit["pods"].values())
    counts["rational_farkas_accepted"] = sum(1 for p in audit["pods"].values()
                                             for e in p.get("rational_farkas", [])
                                             if e.get("accepted"))
    agg["counts"] = counts
    return agg


if __name__ == "__main__":
    raise SystemExit(main())
