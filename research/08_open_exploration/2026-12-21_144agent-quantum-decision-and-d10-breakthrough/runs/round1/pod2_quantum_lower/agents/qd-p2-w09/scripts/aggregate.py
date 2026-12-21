#!/usr/bin/env python3
"""Aggregate search JSONL records, select best candidates, save full arrays."""
from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import engine as E

OUT = HERE.parent / "outputs"
LOGDIR = OUT / "logs"
RAWDIR = OUT / "raw_arrays"
ARRAYDIR = OUT / "arrays"


def load_records(patterns=("main_w*.jsonl",), exclude_errors=True):
    recs = []
    for pat in patterns:
        for p in sorted(LOGDIR.glob(pat)):
            with open(p) as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    r = json.loads(line)
                    if exclude_errors and ("error" in r or "residual_metric" not in r):
                        continue
                    recs.append(r)
    return recs


def dedup_by_id(recs):
    d = {}
    for r in recs:
        # later records overwrite earlier ones
        d[r["id"]] = r
    return list(d.values())


def save_full(rec, prefix=None):
    raw = Path(rec["raw_array"])
    with np.load(raw) as z:
        Q = np.asarray(z["Q"], dtype=np.complex128)
        lam = np.asarray(z["lam"], dtype=np.float64)
    if rec.get("real"):
        Q = np.real(Q).astype(np.float64)
    prefix = prefix or rec["id"]
    meta = {"id": rec["id"], "r": rec["r"], "K": rec["K"], "real": rec["real"],
            "family": rec["family"], "seed": rec["seed"],
            "variant": rec.get("variant"), "source_r": rec.get("source_r"),
            "init_cross": rec.get("init_cross"), "best_cross": rec.get("best_cross")}
    man = E.save_candidate(ARRAYDIR, prefix, Q, lam, meta=meta)
    man["path"] = str(ARRAYDIR / (prefix + ".npz"))
    return man


def main():
    recs = dedup_by_id(load_records())
    # group best per (r,K,real)
    groups = {}
    for r in recs:
        key = (r["r"], r["K"], bool(r["real"]))
        if key not in groups or r["residual_metric"] < groups[key]["residual_metric"]:
            groups[key] = r
    best_r8 = sorted([r for r in recs if r["r"] == 8],
                     key=lambda x: x["residual_metric"])
    best_r7 = sorted([r for r in recs if r["r"] == 7],
                     key=lambda x: x["residual_metric"])
    best_r6 = sorted([r for r in recs if r["r"] == 6],
                     key=lambda x: x["residual_metric"])

    # candidates to save full: best per group + top 5 r8 + best per family at r8
    chosen = {}

    def add(rec, tag):
        if rec["id"] not in chosen:
            chosen[rec["id"]] = (rec, tag)

    for key, rec in sorted(groups.items()):
        add(rec, f"best_r{key[0]}_K{key[1]}_{'real' if key[2] else 'cplx'}")
    for rec in best_r8[:5]:
        add(rec, "top_r8")
    for fam in sorted({r["family"] for r in recs if r["r"] == 8}):
        for rec in best_r8:
            if rec["family"] == fam:
                add(rec, f"best_r8_family_{fam}")
                break
    # best per family per K for r8 K1 and K8
    for Ksel in (1, 8):
        fams = sorted({r["family"] for r in best_r8 if r["K"] == Ksel})
        for fam in fams:
            for rec in best_r8:
                if rec["K"] == Ksel and rec["family"] == fam:
                    add(rec, f"best_r8_K{Ksel}_family_{fam}")
                    break
    saved = []
    for cid, (rec, tag) in chosen.items():
        prefix = "best_" + rec["id"]
        man = save_full(rec, prefix=prefix)
        saved.append({"id": cid, "tag": tag, "manifest": man,
                      "record": rec})

    def strip(rec):
        out = dict(rec)
        out.pop("lam", None)
        return out

    summary = {
        "n_records": len(recs),
        "n_groups": len(groups),
        "best_by_group": {
            f"r{k[0]}_K{k[1]}_{'real' if k[2] else 'cplx'}": strip(v)
            for k, v in sorted(groups.items())
        },
        "top_r8": [strip(r) for r in best_r8[:25]],
        "top_r7": [strip(r) for r in best_r7[:10]],
        "top_r6": [strip(r) for r in best_r6[:10]],
        "saved_candidates": saved,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "search_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(f"records={len(recs)} groups={len(groups)} saved={len(saved)}")
    print("\nBest per (r,K,real):")
    for k, v in sorted(groups.items()):
        print(f" r={k[0]} K={k[1]:>2} {'real' if k[2] else 'cplx'} "
              f"res={v['residual_metric']:.4e} Fo={v['best_Fo']:.4g} "
              f"min_eig={v['min_eig_beta']:.1e} {v['id']}")
    print("\nTop 12 overall r=8:")
    for v in best_r8[:12]:
        print(f" res={v['residual_metric']:.4e} init={v['init_cross']:.4e} "
              f"Fo={v['best_Fo']:.4g} K={v['K']} {'real' if v['real'] else 'cplx'} "
              f"{v['id']}")
    print("\nBest r=7:", best_r7[0]["residual_metric"], best_r7[0]["id"])
    print("Best r=6:", best_r6[0]["residual_metric"], best_r6[0]["id"])


if __name__ == "__main__":
    main()
