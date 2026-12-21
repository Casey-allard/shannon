#!/usr/bin/env python3
"""Monitor Round-2 Pod-4-Upper agent dirs for saved CLARABEL solutions.

Read-only over sibling Round-2 agent dirs (and, for provenance, the frozen
Round-1 w02/w05/w06 dirs).  Writes only inside this agent's outputs dir.

Run locked:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/monitor_r2.py
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent.parent
R2_HALF = HERE.parent.parent
R2_AGENTS = R2_HALF / "agents"
R1_HALF = R2_HALF.parents[1] / "round1" / "pod4_quantum_alpha" / "upper"
R1_AGENTS = R1_HALF / "agents"
OUT = HERE / "outputs" / "monitor_r2.json"

CLUE_KEYS = ("status", "solver", "x_vector", "x", "primal", "dual", "objectives",
             "residuals", "psd_min", "dual_receipt", "blocks", "solution",
             "primal_x", "dual_y", "dual_z", "slack", "iterations", "obj_val",
             "p", "trace", "receipt")
NAME_PAT = re.compile(
    r"(primal|dual|solution|clarabel|solve|result|receipt|manifest|degree4|deg4|"
    r"npa4|k_?lift|maxp)", re.I)


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def scan_tree(root: Path, label: str, skip_self: bool = True):
    out = {"label": label, "root": str(root), "exists": root.exists(),
           "files": [], "candidates": []}
    if not root.exists():
        return out
    for dp, dn, fn in os.walk(root):
        if skip_self and str(HERE) in dp:
            continue
        if "__pycache__" in dp:
            continue
        for f in sorted(fn):
            p = Path(dp) / f
            try:
                st = p.stat()
            except OSError:
                continue
            rel = str(p.relative_to(root))
            rec = {"agent": rel.split(os.sep)[0], "path": rel,
                   "size": st.st_size, "mtime": st.st_mtime,
                   "mtime_iso": time.strftime("%H:%M:%S", time.localtime(st.st_mtime))}
            info = None
            ext = p.suffix.lower()
            try:
                if ext == ".json" and st.st_size < 5_000_000:
                    with open(p, "r", encoding="utf-8") as fh:
                        obj = json.load(fh)
                    if isinstance(obj, dict):
                        keys = list(obj.keys())
                        txt = json.dumps(obj, default=str)[:200000].upper()
                        info = {"kind": "json", "keys": keys[:40],
                                "mentions_clarabel": "CLARABEL" in txt,
                                "mentions_scs": "SCS" in txt,
                                "clue_keys": sorted(set(k for k in keys
                                                        if any(c in k.lower() for c in CLUE_KEYS)))[:30]}
                        if obj.get("manifest_kind"):
                            info["manifest_kind"] = obj.get("manifest_kind")
                        if "claim_type" in obj:
                            info["claim_type"] = obj.get("claim_type")
                        if isinstance(obj.get("solver"), (str, dict)):
                            info["solver"] = obj.get("solver")
                        if "status" in obj:
                            info["status"] = obj.get("status")
                    elif isinstance(obj, list):
                        info = {"kind": "json_list", "len": len(obj)}
                elif ext == ".npz":
                    with np.load(p, allow_pickle=False) as z:
                        keys = list(z.keys())
                        info = {"kind": "npz", "keys": keys[:40],
                                "shapes": {k: list(z[k].shape) for k in keys[:20]},
                                "dtypes": {k: str(z[k].dtype) for k in keys[:20]}}
                elif ext == ".npy":
                    arr = np.load(p, mmap_mode="r", allow_pickle=False)
                    info = {"kind": "npy", "shape": list(arr.shape),
                            "dtype": str(arr.dtype)}
                elif ext in (".log", ".txt", ".md", ".py") and st.st_size < 2_000_000:
                    with open(p, "r", encoding="utf-8", errors="replace") as fh:
                        txt = fh.read()
                    tl = txt.upper()
                    info = {"kind": ext[1:], "mentions_clarabel": "CLARABEL" in tl,
                            "mentions_scs": "SCS" in tl,
                            "solver_status_hits": re.findall(
                                r"(?:status[^\n]{0,60}|AlmostSolved|Solved|NumericalError|"
                                r"PrimalInfeasible|DualInfeasible|SolverError|optimal_inaccurate|"
                                r"optimal)", txt, flags=re.I)[:12]}
                if info and ext in (".json", ".npz", ".npy"):
                    rec["info"] = info
            except Exception as exc:
                rec["info_error"] = f"{type(exc).__name__}: {exc}"
            if NAME_PAT.search(p.name):
                rec["name_hit"] = True
            out["files"].append(rec)
            inf = rec.get("info") or {}
            is_solution_like = bool(rec.get("name_hit")) or (
                inf.get("kind") == "json" and bool(inf.get("clue_keys"))) or (
                inf.get("kind") == "npz" and any(
                    any(c in k.lower() for c in ("x", "dual", "primal", "z", "slack", "s"))
                    for k in inf.get("keys", []))) or (
                inf.get("kind") == "npy" and NAME_PAT.search(p.name))
            clar = inf.get("mentions_clarabel") or (
                inf.get("kind") == "npz" and "clarabel" in p.name.lower()) or (
                inf.get("solver") and "clarabel" in str(inf.get("solver")).upper())
            if is_solution_like and ext in (".json", ".npz", ".npy") and clar:
                out["candidates"].append(rec)
            elif is_solution_like and ext in (".json", ".npz", ".npy") and \
                    inf.get("kind") in ("json", "npz"):
                out["candidates"].append(rec)
    return out


def main():
    res = {"generated_unix": time.time(),
           "generated_iso": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
           "r2": scan_tree(R2_AGENTS, "round2_pod4_upper_agents"),
           "r1_targets": {}}
    for a in ("lq-p4u-w02", "lq-p4u-w05", "lq-p4u-w06"):
        res["r1_targets"][a] = scan_tree(R1_AGENTS / a,
                                         f"round1_{a}", skip_self=False)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2, default=str)
    # console summary
    r2files = res["r2"]["files"]
    print("R2 agent files:", len(r2files))
    for f in r2files:
        if f.get("info") or f.get("name_hit"):
            print(" ", f["agent"], f["path"], f["size"], f.get("info",
                  {"name_hit": True}))
    print("R2 candidates (solution-like json/npz/npy):",
          [(c["agent"], c["path"]) for c in res["r2"]["candidates"]])
    for a, v in res["r1_targets"].items():
        print("R1", a, "files", len(v["files"]),
              "candidates", [(c["agent"], c["path"]) for c in v["candidates"]])
    # new R1 files since round 1 audit cutoff (~22:13 EST)
    latest = 0.0
    for a, v in res["r1_targets"].items():
        for f in v["files"]:
            latest = max(latest, f["mtime"])
    print("R1 targets latest mtime:", time.strftime("%Y-%m-%d %H:%M:%S",
                                                    time.localtime(latest)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
