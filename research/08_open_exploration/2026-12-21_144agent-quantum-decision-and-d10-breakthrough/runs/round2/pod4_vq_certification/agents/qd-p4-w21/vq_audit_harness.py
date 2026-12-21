#!/usr/bin/env python3
"""Reusable independent audit harness for Round-2 Pod-4 V_Q certification outputs.

Two jobs:
  1. Independently re-verify the reference V_Q artifacts (Round-1 Pod-1 lead):
     hashes, block shapes / row counts, and the V_Q Gram-block spectra at the two
     saved candidate vectors.  This anchors the "as they appear" audit of the
     Round-2 workers (all copies/hashes/numbers must be consistent with this).
  2. Walk the Round-2 Pod-4 worker outputs, inventory + hash every file, parse
     JSON, check deliverable completeness, scan for overclaims, and cross-check
     key numbers against the independently verified reference values.

Nothing outside the caller's output directory is written.  Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ...
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import time
from datetime import datetime, timezone

import numpy as np

try:
    import scipy.sparse as sp
except Exception:  # pragma: no cover
    sp = None

# ---------------------------------------------------------------------------
# Paths (all relative to the campaign root; resolved from this file location)
# ---------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
# .../runs/round2/pod4_vq_certification/agents/qd-p4-w21
POD4_R2 = os.path.dirname(os.path.dirname(HERE))
ROUND2 = os.path.dirname(POD4_R2)
CAMPAIGN = os.path.dirname(os.path.dirname(ROUND2))
P1_OUT = os.path.join(
    CAMPAIGN, "runs", "round1", "pod1_quantum_upper", "agents", "qd-pod1", "outputs"
)
# Round-1 reference campaign (read-only): old SCS candidate / reduction map
PRIOR_CAMPAIGN = os.path.join(
    os.path.dirname(os.path.dirname(CAMPAIGN)), "2026-12-21_144agent-lower-and-quantum-breakthrough"
)

# Independently reproduced reference values (see verify_vq_reference()).
REF_VQ = {
    "n": 4957,
    "n_vq_blocks": 10,
    "vq_total_rows": 13552,
    "old_n_blocks": 22,
    "old_svec_rows": 19496,
    "total_psd_rows": 33048,
    "aug_eq_rows": 746,
    "ineq_rows": 44,
    "y_len": 33838,
    "scs_p": 0.00016973879645575465,
    "scs_pobj": -0.00016973879645575465,
    "scs_dobj": -8.491002575205157e-05,
    "scs_pres": 4.301805911983549e-06,
    "scs_dres": 3.134241500516611e-05,
    "scs_min_psd_eig": -1.2767528853957488e-05,
    "vq_only_min_eig_at_scs": -2.1264925190153423e-06,
    "old_candidate_union_min_eig": -0.042622297525739636,
    "old_candidate_vq_min_eig_printed": -0.042622297477293514,
    "old_candidate_p": 0.020405447160986193,
    "vq_block_names": ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv",
                       "B1_std", "B2_triv", "B2_std", "E_triv", "E_std"],
    "vq_block_b": [21, 10, 6, 3, 12, 6, 12, 6, 24, 12],
    "vq_block_nreal": [84, 40, 24, 12, 48, 24, 48, 24, 96, 48],
    "vq_block_rows": [3570, 820, 300, 78, 1176, 300, 1176, 300, 4656, 1176],
    "vq_block_min_eigs_at_scs": {
        "A1_triv": -2.1264925190153423e-06,
        "A1_std": -2.4580711593376224e-14,
        "A2_triv": -1.5874240225494274e-14,
        "A2_std": -1.5874240149742448e-14,
        "B1_triv": -3.6869497184226746e-14,
        "B1_std": -3.686949857600662e-14,
        "B2_triv": -9.424136254057396e-14,
        "B2_std": -1.5916898004653636e-14,
        "E_triv": -1.334943221061215e-13,
        "E_std": -1.655719060534145e-14,
    },
}

REF_FILES = ["vq_blocks.npz", "vq_blocks_meta.json", "vq_blocks_at_scs.json",
             "scs_vq_probe.json", "scs_vq_x.npz", "vq_block_probe.json",
             "vq_blocks_meta.json"]

# Claim-word patterns for the overclaim scan.  Reported with context; a
# qualified/negated occurrence is separated from a bare positive claim.
CLAIM_PATTERNS = [
    r"alpha\*?\s*\(?\s*C\s*7?\s*[\u2282\U0001d4b2\^]?\s*2?\s*\)?\s*(?:<=|\u2264|≤)\s*10",
    r"\b(?:certified|certificate)\b",
    r"\b(?:proved|proven|rigorous(?:ly)?)\b",
    r"\b(?:infeasible|infeasibility)\b",
    r"\b(?:optimal|solved)\b",
    r"\b(?:accepted|accepted=true)\b",
    r"\b(?:exclusion|excluded)\b",
    r"\bm\s*=\s*11\s*(?:excluded|infeasible)\b",
]
NEGATION_RE = re.compile(
    r"(?:\bno\b|\bnot\b|\bnever\b|\bwithout\b|\bnon-?|\bn't\b|rather than|instead of|zero\b|none\b|cannot|can't|un\w*ccepted)",
    re.I,
)
QUALIFY_RE = re.compile(r"(?:diagnostic|heuristic|caveat|incomplete|partial|numerical only|not a certificate|no certificate|not certified|unverified|draft|tentative)", re.I)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(path: str):
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return json.load(fh)


def read_text(path: str, limit: int | None = None) -> str:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return fh.read() if limit is None else fh.read(limit)


def _eig_from_svec(v: np.ndarray, d: int) -> np.ndarray:
    """Reconstruct the real symmetric d x d matrix from upper-triangle row-major
    sqrt2-scaled svec and return its eigenvalues."""
    M = np.zeros((d, d), dtype=np.float64)
    r = 0
    v = np.asarray(v, dtype=np.float64)
    for i in range(d):
        for j in range(i, d):
            val = v[r] / math.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return np.linalg.eigvalsh(M)


# ---------------------------------------------------------------------------
# Reference verification (the "rerun" anchor)
# ---------------------------------------------------------------------------
def verify_vq_reference() -> dict:
    checks = []

    def add(cid, passed, observed, required):
        checks.append({"id": cid, "passed": bool(passed), "observed": observed, "required": required})

    hashes = {}
    sizes = {}
    for f in sorted(set(REF_FILES)):
        p = os.path.join(P1_OUT, f)
        if os.path.isfile(p):
            hashes[f] = sha256_file(p)
            sizes[f] = os.path.getsize(p)
    add("ref.files_exist", all(f in hashes for f in ("vq_blocks.npz", "vq_blocks_meta.json",
                                                        "scs_vq_probe.json", "scs_vq_x.npz",
                                                        "vq_blocks_at_scs.json", "vq_block_probe.json")),
        sorted(hashes), "all six reference files present")
    if "vq_blocks.npz" not in hashes:
        return {"checks": checks, "hashes": hashes, "sizes": sizes, "passed": False,
                "n_checks": len(checks), "n_failed": sum(1 for c in checks if not c["passed"]),
                "failed_checks": [c["id"] for c in checks if not c["passed"]]}

    meta = load_json(os.path.join(P1_OUT, "vq_blocks_meta.json"))
    probe = load_json(os.path.join(P1_OUT, "scs_vq_probe.json"))
    at_scs = load_json(os.path.join(P1_OUT, "vq_blocks_at_scs.json"))
    old_probe = load_json(os.path.join(P1_OUT, "vq_block_probe.json"))
    blocks = meta["blocks"]

    add("ref.n_4957", meta["n"] == REF_VQ["n"], meta["n"], "n == 4957")
    add("ref.n_vq_blocks_10", len(blocks) == REF_VQ["n_vq_blocks"], len(blocks), "10 V_Q blocks")
    add("ref.total_rows_13552", meta["total_rows"] == REF_VQ["vq_total_rows"],
        meta["total_rows"], "total_rows == 13552")
    add("ref.block_names", [b["name"] for b in blocks] == REF_VQ["vq_block_names"],
        [b["name"] for b in blocks], str(REF_VQ["vq_block_names"]))
    add("ref.block_b", [b["b"] for b in blocks] == REF_VQ["vq_block_b"],
        [b["b"] for b in blocks], str(REF_VQ["vq_block_b"]))
    add("ref.block_nreal", [b["nreal"] for b in blocks] == REF_VQ["vq_block_nreal"],
        [b["nreal"] for b in blocks], str(REF_VQ["vq_block_nreal"]))
    add("ref.block_rows", [b["rows"] for b in blocks] == REF_VQ["vq_block_rows"],
        [b["rows"] for b in blocks], str(REF_VQ["vq_block_rows"]))
    add("ref.row_count_formula", all(b["rows"] == b["nreal"] * (b["nreal"] + 1) // 2 for b in blocks),
        [b["nreal"] * (b["nreal"] + 1) // 2 for b in blocks], "rows = nreal(nreal+1)/2")
    add("ref.svec_total_33838", REF_VQ["total_psd_rows"] + REF_VQ["aug_eq_rows"] + REF_VQ["ineq_rows"] == REF_VQ["y_len"],
        REF_VQ["total_psd_rows"] + REF_VQ["aug_eq_rows"] + REF_VQ["ineq_rows"], "33048+746+44 == 33838")

    # shapes / finiteness of the stored rows
    shapes = {}
    finite_ok = True
    with np.load(os.path.join(P1_OUT, "vq_blocks.npz"), allow_pickle=False) as z:
        for k, bl in enumerate(blocks):
            key = f"R{k}"
            present = key in z.files
            shapes[key] = list(z[key].shape) if present else None
            if not present or tuple(z[key].shape) != (bl["rows"], meta["n"]):
                finite_ok = False
            elif not np.all(np.isfinite(z[key])):
                finite_ok = False
        add("ref.npz_keys_R0..R9", all(f"R{k}" in z.files for k in range(10)),
            list(z.files), "R0..R9 present")
    add("ref.npz_shapes_and_finite", finite_ok, shapes, "each Rk is (rows_k, 4957) finite")

    # --- independent spectrum at the saved strengthened-SCS candidate
    with np.load(os.path.join(P1_OUT, "scs_vq_x.npz"), allow_pickle=False) as zx:
        x = np.asarray(zx["x"], dtype=np.float64)
        ylen = int(zx["y"].shape[0])
    add("ref.scs_vq_x_len_4957", x.shape == (4957,), list(x.shape), "[4957]")
    add("ref.scs_vq_y_len_33838", ylen == REF_VQ["y_len"], ylen, "33838 == 33048+746+44")
    add("ref.scs_x0_p", abs(float(x[0]) - REF_VQ["scs_p"]) <= 1e-18, float(x[0]), str(REF_VQ["scs_p"]))

    repro = {}
    all_min = []
    with np.load(os.path.join(P1_OUT, "vq_blocks.npz"), allow_pickle=False) as z:
        for k, bl in enumerate(blocks):
            v = np.asarray(z[f"R{k}"], dtype=np.float64) @ x
            ev = _eig_from_svec(v, bl["nreal"])
            rep = REF_VQ["vq_block_min_eigs_at_scs"][bl["name"]]
            repro[bl["name"]] = {"min_eig": float(ev[0]), "reported": rep,
                                 "abs_diff": abs(float(ev[0]) - rep)}
            all_min.append(float(ev[0]))
    add("ref.vq_block_min_eigs_match_reported_at_scs",
        all(r["abs_diff"] <= 1e-11 for r in repro.values()),
        {k: r["abs_diff"] for k, r in repro.items()}, "all |mine - reported| <= 1e-11")
    add("ref.vq_only_min_eig_matches_probe",
        abs(min(all_min) - REF_VQ["vq_only_min_eig_at_scs"]) <= 1e-15,
        min(all_min), str(REF_VQ["vq_only_min_eig_at_scs"]))
    add("ref.scs_min_psd_eig_reported_is_old_block", probe["min_psd_eig"] == REF_VQ["scs_min_psd_eig"],
        probe["min_psd_eig"], "min over all 32 blocks = K0_old M2_triv value")
    add("ref.scs_probe_pobj", abs(probe["pobj"] - REF_VQ["scs_pobj"]) <= 1e-20, probe["pobj"], str(REF_VQ["scs_pobj"]))
    add("ref.scs_probe_dobj", abs(probe["dobj"] - REF_VQ["scs_dobj"]) <= 1e-20, probe["dobj"], str(REF_VQ["scs_dobj"]))
    add("ref.scs_probe_pres", abs(probe["pres"] - REF_VQ["scs_pres"]) <= 1e-20, probe["pres"], str(REF_VQ["scs_pres"]))
    add("ref.scs_probe_dres", abs(probe["dres"] - REF_VQ["scs_dres"]) <= 1e-20, probe["dres"], str(REF_VQ["scs_dres"]))
    add("ref.scs_probe_diagnostic_only", probe.get("diagnostic_only") is True, probe.get("diagnostic_only"), "True")

    # --- independent spectrum at the earlier (pre-V_Q) SCS candidate
    red_map = os.path.join(P1_OUT, "reduction_map.npz")
    old_x = os.path.join(P1_OUT, "scs_probe_x.npz")
    old_repro = {"available": os.path.isfile(red_map) and os.path.isfile(old_x)}
    if old_repro["available"] and sp is not None:
        with np.load(red_map, allow_pickle=False) as rm:
            T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
        with np.load(old_x, allow_pickle=False) as zx:
            xr = np.asarray(zx["x"], dtype=np.float64)
        xold = np.asarray(T @ xr, dtype=np.float64).ravel()
        mins = []
        with np.load(os.path.join(P1_OUT, "vq_blocks.npz"), allow_pickle=False) as z:
            for k, bl in enumerate(blocks):
                v = np.asarray(z[f"R{k}"], dtype=np.float64) @ xold
                mins.append(float(_eig_from_svec(v, bl["nreal"])[0]))
        old_repro.update({
            "x_len": int(xold.shape[0]),
            "p": float(xold[0]),
            "union_min_eig_mine": float(min(mins)),
            "union_min_eig_reported_at_scs_json": float(at_scs["union_min_eig"]),
            "abs_diff_vs_at_scs_json": abs(float(min(mins)) - float(at_scs["union_min_eig"])),
            "abs_diff_vs_vq_block_probe_json": abs(float(min(mins)) - float(old_probe["KV_min_eig"])),
        })
        add("ref.old_candidate_vq_min_eig_reproduced",
            abs(float(min(mins)) - float(old_probe["KV_min_eig"])) <= 1e-9,
            old_repro["abs_diff_vs_vq_block_probe_json"], "<= 1e-9 (float32 storage)")
        add("ref.old_candidate_p_matches", abs(float(xold[0]) - REF_VQ["old_candidate_p"]) <= 1e-18,
            float(xold[0]), str(REF_VQ["old_candidate_p"]))

    return {
        "passed": all(c["passed"] for c in checks),
        "n_checks": len(checks), "n_failed": sum(1 for c in checks if not c["passed"]),
        "failed_checks": [c["id"] for c in checks if not c["passed"]],
        "checks": checks,
        "hashes": hashes,
        "sizes": sizes,
        "vq_block_spectrum_at_scs": repro,
        "old_candidate_repro": old_repro,
        "meta_blocks": blocks,
    }


# ---------------------------------------------------------------------------
# Round-2 output walk / claim scan
# ---------------------------------------------------------------------------
def _rel(path: str, root: str) -> str:
    return os.path.relpath(path, root).replace(os.sep, "/")


def inventory_round2(exclude_agent: str = "qd-p4-w21") -> dict:
    """Walk all Round-2 Pod-4 agent dirs (and pod lead), excluding self."""
    agents_root = os.path.join(POD4_R2, "agents")
    out = {}
    if not os.path.isdir(agents_root):
        return out
    with open(os.path.join(POD4_R2, "ROSTER.json"), "r", encoding="utf-8") as fh:
        roster = json.load(fh)
    expected = [a["name"] for a in roster.get("agents", [])]
    out["_expected_agents"] = expected
    for name in sorted(os.listdir(agents_root)):
        if name == exclude_agent:
            continue
        d = os.path.join(agents_root, name)
        if not os.path.isdir(d):
            continue
        files = []
        total_bytes = 0
        for dirpath, dirnames, filenames in os.walk(d):
            dirnames[:] = sorted(x for x in dirnames if x != "__pycache__")
            for fn in sorted(filenames):
                p = os.path.join(dirpath, fn)
                try:
                    st = os.stat(p)
                    rec = {"path": _rel(p, agents_root), "size": st.st_size,
                           "mtime": datetime.fromtimestamp(st.st_mtime, timezone.utc).isoformat()}
                    if fn.endswith(".json") or fn.endswith(".md") or fn.endswith(".py") or fn.endswith(".txt"):
                        rec["sha256"] = sha256_file(p)
                    files.append(rec)
                    total_bytes += st.st_size
                except OSError:
                    continue
        out[name] = {"files": files, "n_files": len(files), "total_bytes": total_bytes}
    return out


def _scan_text_for_claims(text: str, source: str, max_matches: int = 200) -> dict:
    hits = []
    for pat in CLAIM_PATTERNS:
        for m in re.finditer(pat, text, flags=re.I):
            s = max(0, m.start() - 90)
            e = min(len(text), m.end() + 90)
            ctx = text[s:e].replace("\n", " ")
            prior = text[max(0, m.start() - 40):m.start()]
            negated = bool(NEGATION_RE.search(prior)) or bool(NEGATION_RE.search(ctx))
            qualified = bool(QUALIFY_RE.search(ctx))
            hits.append({"pattern": pat, "match": m.group(0), "source": source,
                         "context": ctx, "negated_or_qualified": bool(negated or qualified)})
            if len(hits) >= max_matches:
                break
        if len(hits) >= max_matches:
            break
    return {"n_hits": len(hits), "n_bare": sum(1 for h in hits if not h["negated_or_qualified"]),
            "hits": hits}


def _walk_json_numbers(obj, prefix=""):
    """Yield (path, key, value) for numeric leaf values in nested JSON."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk_json_numbers(v, f"{prefix}.{k}" if prefix else str(k))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            if len(obj) <= 40:
                yield from _walk_json_numbers(v, f"{prefix}[{i}]")
    elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
        yield prefix, obj


def audit_workers() -> dict:
    inv = inventory_round2()
    expected = inv.pop("_expected_agents", [])
    agents_root = os.path.join(POD4_R2, "agents")
    per_agent = {}
    unparseable = []
    bare_claims = []
    summary = {"expected_worker_dirs": expected, "present_with_files": [],
               "missing_or_empty": []}

    for name in expected:
        if name == "qd-p4-w21":
            continue
        d = os.path.join(agents_root, name)
        if not os.path.isdir(d):
            summary["missing_or_empty"].append({"agent": name, "reason": "dir_missing"})
            continue
        rec = inv.get(name, {"files": [], "n_files": 0, "total_bytes": 0})
        if rec["n_files"] == 0:
            summary["missing_or_empty"].append({"agent": name, "reason": "empty"})
            continue
        summary["present_with_files"].append(name)

        files = [f["path"] for f in rec["files"]]
        has_submission = any(f.endswith("submission.json") for f in files)
        has_readme = any(f.endswith("README.md") for f in files)
        has_script = any(f.endswith(".py") for f in files)
        has_output = any(("/outputs/" in f) or f.lower().endswith((".txt", ".log", ".npz", ".npy", ".json"))
                         for f in files)

        agent_info = {"n_files": rec["n_files"], "total_bytes": rec["total_bytes"],
                      "deliverables": {"submission.json": has_submission, "README.md": has_readme,
                                       "runnable_script_py": has_script, "captured_output": has_output},
                      "json_files": {}, "submission": None, "claim_scan": {}, "numbers": {}}

        # parse JSON + scan text
        for f in rec["files"]:
            p = os.path.join(agents_root, f["path"])
            if f["path"].endswith(".json"):
                try:
                    with open(p, "r", encoding="utf-8", errors="replace") as fh:
                        j = json.load(fh)
                    agent_info["json_files"][f["path"]] = {"ok": True,
                                                             "top_keys": list(j.keys())[:40] if isinstance(j, dict) else type(j).__name__}
                    if f["path"].endswith("submission.json"):
                        agent_info["submission"] = j
                    # status-like values
                    nums = {}
                    for path, val in _walk_json_numbers(j):
                        if any(tok in path.lower() for tok in ("accepted", "certified", "infeasible",
                                                               "solved", "optimal", "min_eig", "max_p",
                                                               "pobj", "dobj", "pres", "dres",
                                                               "elapsed", "rows", "n_par", "npar",
                                                               "n_vars", "nblocks")):
                            nums[path] = val
                    if nums:
                        agent_info["numbers"][f["path"]] = nums
                except Exception as exc:
                    unparseable.append({"path": f["path"], "error": repr(exc)})
                    agent_info["json_files"][f["path"]] = {"ok": False, "error": repr(exc)}
            if f["path"].endswith((".md", ".txt", ".json", ".log")) and f["size"] <= 2_000_000:
                try:
                    text = read_text(p)
                except Exception:
                    continue
                if f["path"].endswith(".json"):
                    # for JSON scan only string values
                    pass
                scan = _scan_text_for_claims(text, f["path"])
                if scan["n_hits"]:
                    agent_info["claim_scan"][f["path"]] = scan
                    if scan["n_bare"]:
                        bare_claims.append({"agent": name, "path": f["path"],
                                            "n_bare": scan["n_bare"],
                                            "bare_examples": [h["context"][:240] for h in scan["hits"]
                                                              if not h["negated_or_qualified"]][:8]})
        # submission-derived verdict extraction
        sub = agent_info["submission"]
        if isinstance(sub, dict):
            agent_info["verdict_fields"] = {
                k: sub[k] for k in ("honest_verdict", "verdict", "status", "claim_status",
                                    "assumption_broken", "mechanism", "agent", "assignment")
                if k in sub
            }
            agent_info["submission_keys"] = list(sub.keys())
        per_agent[name] = agent_info

    # collect workspace-level new files outside agents (lead dir, interface docs)
    extras = []
    for dp, dn, fns in os.walk(POD4_R2):
        dn[:] = [x for x in dn if x != "agents" and x != "__pycache__"]
        for fn in fns:
            p = os.path.join(dp, fn)
            try:
                st = os.stat(p)
                extras.append({"path": _rel(p, POD4_R2), "size": st.st_size,
                               "mtime": datetime.fromtimestamp(st.st_mtime, timezone.utc).isoformat()})
            except OSError:
                pass

    return {"status": "audited", "roster_expected_workers": [e for e in expected if e != "qd-p4-w21"],
            "present_with_files": summary["present_with_files"],
            "missing_or_empty": summary["missing_or_empty"],
            "per_agent": per_agent,
            "unparseable_json": unparseable,
            "bare_claim_candidates": bare_claims,
            "non_agent_files_in_pod4_r2": extras}


# ---------------------------------------------------------------------------
# Cross-check of Round-2 worker claims against reference constants
# ---------------------------------------------------------------------------
def crosscheck_numbers(worker_audit: dict, ref: dict) -> dict:
    """Check every occurrence of key reference numbers found in worker JSON
    number fields / claim texts against the independently verified values."""
    checks = []
    agent_root = os.path.join(POD4_R2, "agents")

    def add(aid, cid, passed, observed, required):
        checks.append({"agent": aid, "id": cid, "passed": bool(passed),
                       "observed": observed, "required": required})

    # numeric tokens to look for in md/txt/json text
    tokens = {
        "4957": 4957, "13552": 13552, "33048": 33048, "33838": 33838,
        "19496": 19496, "-0.00016974": -0.00016974, "-1.2767528853957488e-05": -1.2767528853957488e-05,
        "-0.042622297": -0.042622297, "0.020405447": 0.020405447,
        "16464": 16464, "2058": 2058,
    }
    for name in worker_audit.get("present_with_files", []):
        d = os.path.join(agent_root, name)
        found = {}
        for dp, dn, fns in os.walk(d):
            dn[:] = [x for x in dn if x != "__pycache__"]
            for fn in fns:
                if not fn.endswith((".md", ".txt", ".json", ".log", ".py")):
                    continue
                p = os.path.join(dp, fn)
                try:
                    if os.path.getsize(p) > 3_000_000:
                        continue
                    text = read_text(p)
                except Exception:
                    continue
                for tok, val in tokens.items():
                    if tok in text:
                        found.setdefault(tok, []).append(_rel(p, agent_root))
        if found:
            add(name, "ref_tokens_present", True,
                {k: len(v) for k, v in found.items()}, "informational: reference-number tokens found")

        # if the agent supplied a submission with key_numbers, scan for impossible values
        sub = worker_audit["per_agent"].get(name, {}).get("submission")
        if isinstance(sub, dict):
            kn = sub.get("key_numbers")
            if isinstance(kn, dict):
                # check named numeric claims if recognizable
                for k, v in kn.items():
                    if isinstance(v, (int, float)) and not isinstance(v, bool):
                        kl = k.lower()
                        if "vq_total_rows" in kl or "total_rows" in kl:
                            if "vq" in kl or "13552" in kl or "block" in kl:
                                add(name, f"kn.{k}", int(v) == 13552, v, "== 13552 (V_Q svec rows)")
                        if kl in ("n", "n_vars", "nvar", "n_var") and int(v) in (4957,):
                            add(name, f"kn.{k}", True, v, "4957")
    return {"n_checks": len(checks),
            "n_failed": sum(1 for c in checks if not c["passed"]),
            "checks": checks}


def now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


# ---------------------------------------------------------------------------
# Round-2 Pod-1 VQ_MODEL_INTERFACE.md + model/ verification (reference for workers)
# ---------------------------------------------------------------------------
INTERFACE_MD = os.path.join(ROUND2, "pod1_quantum_upper_vq", "VQ_MODEL_INTERFACE.md")
MODEL_DIR = os.path.join(ROUND2, "pod1_quantum_upper_vq", "model")


def verify_interface_model() -> dict:
    """Verify the hash table in VQ_MODEL_INTERFACE.md and the algebraic
    consistency of the exported 4957-variable / 4208-reduced VQ model."""
    checks = []

    def add(cid, passed, observed, required):
        checks.append({"id": cid, "passed": bool(passed), "observed": observed, "required": required})

    res = {"interface_exists": os.path.isfile(INTERFACE_MD)}
    if not res["interface_exists"]:
        return {"passed": False, "checks": [], "note": "interface absent"}
    res["interface_sha256"] = sha256_file(INTERFACE_MD)
    res["interface_size"] = os.path.getsize(INTERFACE_MD)
    text = read_text(INTERFACE_MD)
    # parse markdown hash rows: | `file` | bytes | `hash` |
    rows = re.findall(r"\|\s*`([^`]+)`\s*\|\s*(\d+)\s*\|\s*`([0-9a-f]{64})`\s*\|", text)
    listed = {}
    for fn, sz, h in rows:
        listed[fn] = {"size": int(sz), "sha256": h}
    res["n_listed"] = len(listed)
    ok_exist = ok_size = ok_hash = 0
    bad = []
    for fn, rec in listed.items():
        p = os.path.join(MODEL_DIR, fn)
        if not os.path.isfile(p):
            bad.append({"file": fn, "why": "missing"})
            continue
        ok_exist += 1
        if os.path.getsize(p) != rec["size"]:
            bad.append({"file": fn, "why": "size", "actual": os.path.getsize(p), "listed": rec["size"]})
        else:
            ok_size += 1
        h = sha256_file(p)
        if h != rec["sha256"]:
            bad.append({"file": fn, "why": "sha256", "actual": h, "listed": rec["sha256"]})
        else:
            ok_hash += 1
    res["hash_table"] = {"listed": len(listed), "exist": ok_exist, "size_match": ok_size,
                         "sha256_match": ok_hash, "bad": bad[:20]}
    add("interface.md_hash_table", len(listed) == 21 and ok_exist == ok_size == ok_hash == len(listed),
        {"listed": len(listed), "exist": ok_exist, "size": ok_size, "hash": ok_hash, "bad": bad[:5]},
        "all 21 listed model files exist with declared size+sha256")
    # declared machine-readable manifest must match actual bytes too
    man_p = os.path.join(MODEL_DIR, "VQ_MODEL_SHA256.json")
    if os.path.isfile(man_p):
        man = load_json(man_p)
        res["manifest_sha256"] = sha256_file(man_p)
        entries = man.get("files", man.get("entries", man))
        n_ok = n_bad = 0
        for fn, rec in (entries.items() if isinstance(entries, dict) else []):
            if not isinstance(rec, dict):
                continue
            hh = rec.get("sha256") or rec.get("sha256_hex")
            pp = os.path.join(MODEL_DIR, fn)
            if hh and os.path.isfile(pp) and sha256_file(pp) == hh:
                n_ok += 1
            else:
                n_bad += 1
        res["machine_manifest"] = {"n_ok": n_ok, "n_bad": n_bad}
        add("interface.machine_manifest_matches", n_bad == 0 and n_ok > 0, {"ok": n_ok, "bad": n_bad},
            "VQ_MODEL_SHA256.json entries match actual bytes")

    # ---- independent algebraic/array checks on the exported model
    try:
        import scipy.sparse as sp
        def sp_load(name):
            with np.load(os.path.join(MODEL_DIR, name), allow_pickle=False) as z:
                shape = tuple(int(s) for s in z["shape"])
                return sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=shape)

        Arow = sp_load("VQ_full_Apsd_rowmajor.npz")
        Acol = sp_load("VQ_full_Apsd_colmajor.npz")
        add("model.Apsd_shape_33048x4957", Arow.shape == (33048, 4957) and Acol.shape == (33048, 4957),
            [list(Arow.shape), list(Acol.shape)], "(33048, 4957)")
        perm = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_svec_col_row_perm.npy"), allow_pickle=False), dtype=np.int64)
        diff_perm = Acol - Arow[perm]
        add("model.colmajor_equals_rowmajor_permuted",
            diff_perm.nnz == 0 or float(np.max(np.abs(diff_perm.data))) <= 1e-15 if diff_perm.nnz else True,
            {"nnz_diff": int(diff_perm.nnz),
             "max_abs_diff": (float(np.max(np.abs(diff_perm.data))) if diff_perm.nnz else 0.0),
             "perm_len": int(perm.shape[0])},
            "A_colmajor[k] == A_rowmajor[perm[k]] for all k (exact float equality)")
        eqall = sp_load("VQ_full_Aeq793_all.npz")
        eq749 = sp_load("VQ_full_Aeq749.npz")
        add("model.Aeq_shapes", eqall.shape == (793, 4957) and eq749.shape == (749, 4957),
            [list(eqall.shape), list(eq749.shape)], "(793,4957), (749,4957)")
        idx749 = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_eq749_row_indices.npy"), allow_pickle=False), dtype=np.int64)
        sel_ok = eq749.shape == (749, 4957) and np.array_equal(
            (eqall[idx749] - eq749).toarray() if (eqall[idx749] - eq749).nnz else np.zeros((749, 4957)),
            np.zeros((749, 4957)))
        add("model.Aeq749_is_row_subset_of_Aeq793", bool(sel_ok), int(idx749.shape[0]), "rows selected by VQ_eq749_row_indices")
        # ranks via Gram matrices (float64; Aeq entries are int64)
        G_all = (eqall @ eqall.T).toarray()
        ev = np.linalg.eigvalsh(0.5 * (G_all + G_all.T))
        tol = max(1.0, float(ev[-1])) * 1e-10
        rank_all = int(np.sum(ev > tol))
        G_749 = (eq749 @ eq749.T).toarray()
        ev7 = np.linalg.eigvalsh(0.5 * (G_749 + G_749.T))
        rank_749 = int(np.sum(ev7 > max(1.0, float(ev7[-1])) * 1e-10))
        res["ranks"] = {"rank_Aeq793_float": rank_all, "rank_Aeq749_float": rank_749,
                        "min_eig_Aeq793": float(ev[0]), "sing_val_sq_749_min": float(ev7[0])}
        add("model.Aeq793_rank_749", rank_all == 749, rank_all, "rank 749 over R (float Gram eig, tol 1e-10*max)")
        add("model.Aeq749_rank_749", rank_749 == 749, rank_749, "rank 749")

        # T = 4957 x 4208; Aeq793 @ T == 0
        with np.load(os.path.join(MODEL_DIR, "VQ_T_4208_float.npz"), allow_pickle=False) as zt:
            Tshape = tuple(int(s) for s in zt["shape"])
            T = sp.csr_matrix((zt["data"], zt["indices"], zt["indptr"]), shape=Tshape)
        add("model.T_shape_4957x4208", T.shape == (4957, 4208), list(T.shape), "(4957,4208)")
        prod = eqall @ T
        max_eq_T = float(np.max(np.abs(prod.data))) if prod.nnz else 0.0
        res["Aeq793_T_max_abs"] = max_eq_T
        add("model.Aeq793_at_T_zero", max_eq_T <= 1e-9, max_eq_T, "<= 1e-9 (exact rational elimination in float64)")

        # reduced matrices = full @ T
        for nm, full in (("Apsd_rowmajor", Arow),):
            red = sp_load(f"VQ_red4208_{nm}.npz")
            add(f"model.red4208_{nm}_shape", red.shape == (33048, 4208), list(red.shape), "(33048,4208)")
            # compare full@T to red (sparse difference)
            d = full @ T - red
            md = float(np.max(np.abs(d.data))) if d.nnz else 0.0
            add(f"model.red4208_{nm}_equals_full_at_T", md <= 1e-8, {"max_abs_diff": md, "nnz_diff": int(d.nnz)},
                "<= 1e-8")
        red_col = sp_load("VQ_red4208_Apsd_colmajor.npz")
        dcol = red_col - sp_load("VQ_red4208_Apsd_rowmajor.npz")[perm]
        mdc = float(np.max(np.abs(dcol.data))) if dcol.nnz else 0.0
        add("model.red4208_colmajor_is_permuted_rowmajor", mdc <= 1e-15, mdc, "<= 1e-15")

        bpsd = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_full_bpsd.npy"), allow_pickle=False), dtype=np.float64)
        nz = np.flatnonzero(bpsd)
        res["bpsd_nonzero"] = {"indices": nz.tolist()[:10], "values": bpsd[nz].tolist()[:10],
                               "n_nz": int(nz.size)}
        add("model.bpsd_single_nz_at_3444_eq_1",
            nz.size == 1 and int(nz[0]) == 3444 and abs(float(bpsd[3444]) - 1.0) <= 1e-15,
            res["bpsd_nonzero"], "only index 3444 (=1, old:M2_triv top-left)")
        bineq = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_full_bineq.npy"), allow_pickle=False), dtype=np.float64)
        nzi = np.flatnonzero(bineq)
        res["bineq_nonzero"] = {"indices": nzi.tolist()[:10], "values": bineq[nzi].tolist()[:10]}
        add("model.bineq_single_nz_at_1_eq_1",
            nzi.size == 1 and int(nzi[0]) == 1 and abs(float(bineq[1]) - 1.0) <= 1e-15,
            res["bineq_nonzero"], "only index 1 (=1, 49p<=1)")
        qv = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_full_q.npy"), allow_pickle=False), dtype=np.float64)
        okq = bool(np.allclose(qv, -np.eye(4957)[0]) if False else (qv[0] == -1.0 and np.count_nonzero(qv) == 1))
        add("model.q_is_minus_e0", okq, {"q0": float(qv[0]), "nz": int(np.count_nonzero(qv))}, "q=-e_0")
        qr = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_red4208_q.npy"), allow_pickle=False), dtype=np.float64)
        qr_calc = np.asarray(T.T @ qv, dtype=np.float64).ravel()
        add("model.qred_equals_TT_q", float(np.max(np.abs(qr - qr_calc))) <= 1e-12,
            float(np.max(np.abs(qr - qr_calc))), "<= 1e-12")
        dims = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_psd_dims.npy"), allow_pickle=False), dtype=np.int64)
        res["psd_dims"] = {"len": int(dims.shape[0]), "sum_svec": int(np.sum(dims * (dims + 1) // 2)),
                           "dims": dims.tolist()}
        add("model.psd_dims_32_sum_rows_33048",
            dims.shape[0] == 32 and int(np.sum(dims * (dims + 1) // 2)) == 33048,
            {"len": int(dims.shape[0]), "sum_rows": int(np.sum(dims * (dims + 1) // 2))},
            "32 blocks, 33048 svec rows")
        # last 10 dims must be V_Q dims [84,40,24,12,48,24,48,24,96,48]
        add("model.psd_dims_last10_vq", dims[-10:].tolist() == [84, 40, 24, 12, 48, 24, 48, 24, 96, 48],
            dims[-10:].tolist(), "VQ dims [84,40,24,12,48,24,48,24,96,48]")
        # blocks file identical to Round-1 reference
        add("model.VQ_blocks_rowmajor_hash_equals_round1",
            sha256_file(os.path.join(MODEL_DIR, "VQ_blocks_rowmajor.npz")) ==
            sha256_file(os.path.join(P1_OUT, "vq_blocks.npz")),
            sha256_file(os.path.join(MODEL_DIR, "VQ_blocks_rowmajor.npz"))[:16], "same sha256 as Round-1 vq_blocks.npz")
    except Exception as exc:
        add("model.algebra_checks_exception", False, repr(exc), "no exception")

    res["passed"] = all(c["passed"] for c in checks)
    res["n_checks"] = len(checks)
    res["n_failed"] = sum(1 for c in checks if not c["passed"])
    res["failed_checks"] = [c["id"] for c in checks if not c["passed"]]
    res["checks"] = checks
    return res


# ---------------------------------------------------------------------------
# Verify hash claims made by workers (where resolvable)
# ---------------------------------------------------------------------------
def verify_worker_hash_claims(worker_audit: dict) -> dict:
    agents_root = os.path.join(POD4_R2, "agents")
    claims = []

    def try_check(relpath: str, claimed_sha: str, claimed_bytes, source: str, agent: str):
        p = os.path.join(CAMPAIGN, relpath)
        if not os.path.isfile(p):
            return
        actual = sha256_file(p)
        actual_mtime = os.path.getmtime(p)
        src_path = os.path.join(agents_root, source)
        source_mtime = os.path.getmtime(src_path) if os.path.isfile(src_path) else None
        claims.append({"agent": agent, "source": source, "path": relpath,
                       "claimed_sha256": claimed_sha, "actual_sha256": actual,
                       "match": actual == claimed_sha,
                       "claimed_bytes": claimed_bytes,
                       "actual_bytes": os.path.getsize(p),
                       "bytes_match": (claimed_bytes is None or claimed_bytes == os.path.getsize(p)),
                       "changed_after_source_snapshot": bool(source_mtime is not None and actual_mtime > source_mtime + 1.0),
                       "source_mtime": source_mtime, "actual_mtime": actual_mtime})

    for name in worker_audit.get("present_with_files", []):
        if name in ("qd-p4-w21",):
            continue
        for dp, dn, fns in os.walk(os.path.join(agents_root, name)):
            dn[:] = [x for x in dn if x != "__pycache__"]
            for fn in fns:
                if not fn.endswith(".json"):
                    continue
                p = os.path.join(dp, fn)
                try:
                    if os.path.getsize(p) > 20_000_000:
                        continue
                    j = load_json(p)
                except Exception:
                    continue
                relsrc = os.path.relpath(p, agents_root).replace(os.sep, "/")

                def walk(o, d=0):
                    if d > 8:
                        return
                    if isinstance(o, dict):
                        # pattern: dict with sha256 + path/file
                        if isinstance(o.get("sha256"), str) and len(o["sha256"]) == 64:
                            rp = o.get("path") or o.get("file") or o.get("relpath")
                            if isinstance(rp, str) and "/" in rp:
                                try_check(rp, o["sha256"], o.get("size") or o.get("bytes"), relsrc, name)
                        # pattern: entries mapping relpath -> dict(sha256)
                        for k, v in o.items():
                            if isinstance(k, str) and "/" in k and isinstance(v, dict) and \
                                    isinstance(v.get("sha256"), str) and len(v["sha256"]) == 64:
                                try_check(k, v["sha256"], v.get("size") or v.get("bytes"), relsrc, name)
                            if isinstance(k, str) and "/" in k and isinstance(v, dict) and \
                                    isinstance(v.get("actual_sha256"), str) and len(v["actual_sha256"]) == 64:
                                try_check(k, v["actual_sha256"], v.get("actual_bytes"), relsrc, name)
                            # manifest nested: entries[basename] with declared_sha256 and parent key is manifest path
                            if k == "entries" and isinstance(v, dict):
                                # find nearest manifest path in enclosing dict impossible here; try model dir basename
                                for bn, rec in v.items():
                                    if isinstance(rec, dict):
                                        hh = rec.get("actual_sha256") or rec.get("declared_sha256")
                                        if isinstance(hh, str) and len(hh) == 64:
                                            cand = os.path.join("runs/round2/pod1_quantum_upper_vq/model", str(bn))
                                            try_check(cand, hh, rec.get("actual_bytes") or rec.get("declared_bytes"),
                                                      relsrc, name)
                            walk(v, d + 1)
                    elif isinstance(o, list):
                        for v in o[:2000]:
                            walk(v, d + 1)

                walk(j)

    # de-duplicate by (path, claimed_sha)
    uniq = {}
    for c in claims:
        uniq[(c["path"], c["claimed_sha256"])] = c
    vals = list(uniq.values())
    mism = [c for c in vals if not c["match"] or not c["bytes_match"]]
    return {"n_claims_checked": len(vals),
            "n_match": sum(1 for c in vals if c["match"]),
            "n_mismatch": sum(1 for c in vals if not c["match"]),
            "n_bytes_mismatch": sum(1 for c in vals if not c["bytes_match"]),
            "n_stale_changed_after_source_snapshot": sum(1 for c in mism if c.get("changed_after_source_snapshot")),
            "n_unexplained_mismatch": sum(1 for c in mism if not c.get("changed_after_source_snapshot")),
            "mismatches": mism[:30],
            "unexplained_mismatches": [c for c in mism if not c.get("changed_after_source_snapshot")][:20],
            "claims": vals[:500]}


# ---------------------------------------------------------------------------
# Export-sign audit: are VQ PSD rows A = -R (convention) or +R (bug)?
# ---------------------------------------------------------------------------
def verify_export_sign() -> dict:
    """Independently test the sign convention of the published Round-2 VQ export.

    Metadata/interface require conic form A x + s = b with A = -R, so
    s = b - A x = +R x = svec(K_V(x)) >= 0.  If rows 19496:33048 instead equal
    +R from Round-1 vq_blocks.npz, then s = -K_V(x), i.e. the exported block
    enforces -K_V >= 0 (K_V <= 0): an invalid overconstraint.
    """
    out = {"convention_required": "A_psd = -R; slack s = b - A x = svec(K_V(x)) >= 0",
           "reference_R_source": os.path.join(P1_OUT, "vq_blocks.npz")}
    try:
        import scipy.sparse as sp
        with open(os.path.join(MODEL_DIR, "VQ_psd_labels.json"), "r", encoding="utf-8") as fh:
            labj = json.load(fh)
        dims = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_psd_dims.npy"), allow_pickle=False), dtype=np.int64)
        offs = [0]
        for d in dims:
            offs.append(offs[-1] + int(d) * (int(d) + 1) // 2)
        off_vq = int(offs[22])
        off_end = int(offs[32])
        with np.load(os.path.join(MODEL_DIR, "VQ_full_Apsd_rowmajor.npz"), allow_pickle=False) as z:
            A = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(int(s) for s in z["shape"]))
        A_vq = A[off_vq:off_end]
        # stack Round-1 R0..R9 (float32 -> float64) in the same block order
        with np.load(os.path.join(P1_OUT, "vq_blocks.npz"), allow_pickle=False) as zr:
            R_stack = sp.vstack([sp.csr_matrix(np.asarray(zr[f"R{k}"], dtype=np.float64)) for k in range(10)]).tocsr()
        diff_plus = A_vq - R_stack
        diff_minus = A_vq + R_stack
        plus_max = float(np.max(np.abs(diff_plus.data))) if diff_plus.nnz else 0.0
        minus_max = float(np.max(np.abs(diff_minus.data))) if diff_minus.nnz else 0.0
        plus_nnz = int(diff_plus.nnz)
        minus_nnz = int(diff_minus.nnz)
        out.update({
            "vq_row_range": [off_vq, off_end],
            "n_vq_rows": int(off_end - off_vq),
            "export_minus_plusR_max_abs": plus_max,
            "export_minus_plusR_nnz": plus_nnz,
            "export_plus_plusR_max_abs": minus_max,
            "export_plus_plusR_nnz": minus_nnz,
            "export_sign_is_plusR": bool(plus_max == 0.0 and plus_nnz == 0),
            "export_sign_is_minusR": bool(minus_max == 0.0 and minus_nnz == 0),
        })
        # reduced rows too
        with np.load(os.path.join(MODEL_DIR, "VQ_T_4208_float.npz"), allow_pickle=False) as zt:
            T = sp.csr_matrix((zt["data"], zt["indices"], zt["indptr"]),
                              shape=tuple(int(s) for s in zt["shape"]))
        with np.load(os.path.join(MODEL_DIR, "VQ_red4208_Apsd_rowmajor.npz"), allow_pickle=False) as zr:
            Ared = sp.csr_matrix((zr["data"], zr["indices"], zr["indptr"]),
                                 shape=tuple(int(s) for s in zr["shape"]))
        Ared_vq = Ared[off_vq:off_end]
        R_T = (R_stack @ T).tocsr()
        dp = Ared_vq - R_T
        dm = Ared_vq + R_T
        out["reduced_export_minus_plusR_max_abs"] = float(np.max(np.abs(dp.data))) if dp.nnz else 0.0
        out["reduced_export_plus_plusR_max_abs"] = float(np.max(np.abs(dm.data))) if dm.nnz else 0.0
        out["reduced_export_sign_is_plusR"] = bool(dp.nnz == 0 or float(np.max(np.abs(dp.data))) <= 1e-9)
        out["reduced_export_sign_is_minusR"] = bool(dm.nnz == 0 or float(np.max(np.abs(dm.data))) <= 1e-9)

        # Consequence at the Round-1 weak candidate: exported slack vs true K_V.
        with np.load(os.path.join(P1_OUT, "scs_probe_x.npz"), allow_pickle=False) as zx:
            xr = np.asarray(zx["x"], dtype=np.float64)
        with np.load(os.path.join(P1_OUT, "reduction_map.npz"), allow_pickle=False) as rm:
            Trm = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                                shape=tuple(rm["T_shape"]))
        xw = np.asarray(Trm @ xr, dtype=np.float64).ravel()
        bpsd = np.asarray(np.load(os.path.join(MODEL_DIR, "VQ_full_bpsd.npy"), allow_pickle=False), dtype=np.float64)
        slack = bpsd - np.asarray(A @ xw).ravel()
        ev_exported = _eig_from_svec(slack[off_vq:off_vq + int(dims[22] * (dims[22] + 1) // 2)], int(dims[22]))
        # true K_V from R (same candidate)
        v_true = np.asarray(R_stack[0: int(dims[22] * (dims[22] + 1) // 2)] @ xw).ravel()
        ev_true = _eig_from_svec(v_true, int(dims[22]))
        out["weak_candidate_block0_A1_triv"] = {
            "exported_slack_min_eig": float(ev_exported[0]),
            "exported_slack_max_eig": float(ev_exported[-1]),
            "true_KV_min_eig": float(ev_true[0]),
            "true_KV_max_eig": float(ev_true[-1]),
            "exported_slack_is_negated_true_KV": bool(
                abs(float(ev_exported[0]) + float(ev_true[-1])) < 1e-9 and
                abs(float(ev_exported[-1]) + float(ev_true[0])) < 1e-9),
        }
        # trace argument: PSD requires trace >= 0; exported slack trace is negative of true trace
        M_true = None
        out["weak_candidate_true_KV_trace"] = float(np.trace(_eig_from_svec(v_true, int(dims[22])) * 0) + 0.0) if False else None
        # (compute trace directly from reconstructed symmetric matrix)
        def _sym(v, d):
            M = np.zeros((d, d)); r = 0
            for i in range(d):
                for j in range(i, d):
                    val = v[r] / math.sqrt(2.0) if i != j else v[r]
                    M[i, j] = val; M[j, i] = val; r += 1
            return M
        d0 = int(dims[22])
        Mt = _sym(v_true, d0)
        out["weak_candidate_block0_true_KV_trace"] = float(np.trace(Mt))
        Ms = _sym(slack[off_vq:off_vq + d0 * (d0 + 1) // 2], d0)
        out["weak_candidate_block0_exported_slack_trace"] = float(np.trace(Ms))
        if out.get("export_sign_is_minusR"):
            out["sign_consequence"] = (
                "CORRECTED (current export): rows 19496:33048 equal -R exactly, so the conic PSD slack is "
                "s = b - A x = +R x = +svec(K_V(x)) >= 0, i.e. the valid K_V(x) >= 0 Gram localizer constraint. "
                "At the weak candidate the exported slack block A1_triv has min/max eig exactly the true K_V "
                "[-0.0426222975, +2.6737433901] (trace +15.4766). No sign defect in the current export.")
        elif out.get("export_sign_is_plusR"):
            out["sign_consequence"] = (
                "DEFECT: rows 19496:33048 store A=+R, so the conic PSD slack is s = b - A x = -R x = -svec(K_V(x)); "
                "the exported block enforces K_V(x) <= 0, opposite to the valid constraint K_V(x) >= 0 (INVALID OVERCONSTRAINT). "
                "Fix: negate the 13,552 VQ rows (19496:33048) in both rowmajor and colmajor Apsd and the reduced arrays.")
        else:
            out["sign_consequence"] = "UNRECOGNIZED: VQ rows match neither +R nor -R of the Round-1 R stack."
        out["consequence_if_plusR"] = out["sign_consequence"]
    except Exception as exc:
        out["error"] = repr(exc)
    return out
