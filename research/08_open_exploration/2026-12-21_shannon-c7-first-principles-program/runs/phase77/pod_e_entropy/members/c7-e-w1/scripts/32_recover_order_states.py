#!/usr/bin/env python3
"""32_recover_order_states.py -- recover exact order records from
02_order_mix.py state files (order_<tag>.json), whose best/archive store a
coordinate permutation relative to the base candidate K rather than a K.

For each order_*.json under outputs/states/, determine the base K: tags
containing "new" were run with --candidate outputs/newbest_candidate.json
(the current best D7721 record at wave2 launch); older tags used the
preferred baseline. Reconstruct Kord = Kbase[:, order], exact-evaluate with
M.eval_K, and write any record improving the base to
outputs/queue/recovered_orders.jsonl plus outputs/recovered_order_records.json.
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p76_lib as M  # noqa: E402
import n21_lib as L  # noqa: E402


def load_K(path):
    with open(path) as f:
        o = json.load(f)

    def ex(x):
        if isinstance(x, list):
            return x
        if isinstance(x, dict):
            if "K" in x:
                return x["K"]
            for k in ("best", "candidate"):
                if k in x and isinstance(x[k], dict):
                    return ex(x[k])
        raise SystemExit("no K in " + str(path))
    return np.array(ex(o), dtype=np.int64) % 7


def main():
    cand_new = OUT / "newbest_candidate.json"
    cand_old = OUT / "00_current_best_candidate.json"
    Knew = load_K(cand_new)
    Kold = load_K(cand_old)
    recnew = M.eval_K(Knew)
    recold = M.eval_K(Kold)
    bases = {"new": (Knew, recnew), "old": (Kold, recold)}
    out_recs = []
    files = sorted(glob.glob(str(OUT / "states" / "order_*.json")))
    for fp in files:
        try:
            with open(fp) as f:
                d = json.load(f)
        except Exception:
            continue
        tag = d.get("tag") or os.path.basename(fp)[len("order_"):-5]
        # map tag -> base candidate file
        cand = None
        if tag.startswith("w3_sa_cur"):
            cand = cand_new
        elif tag.startswith("w3_sa_7577"):
            cand = OUT / "cand_D7577.json"
        elif tag.startswith("w3_evo_7661"):
            cand = OUT / "cand_D7661.json"
        elif tag.startswith("w4_sa_7569"):
            cand = OUT / "cand_D7569.json"
        elif tag.startswith("w4_sa_7577"):
            cand = OUT / "cand_D7577.json"
        elif "new" in tag:
            cand = cand_new
        if cand is not None and Path(cand).exists():
            Kbase = load_K(cand)
            recbase = M.eval_K(Kbase)
            basekind = str(Path(cand).name)
        else:
            Kbase, recbase = bases["old"]
            basekind = "old"
        entries = []
        b = d.get("best")
        if isinstance(b, dict) and "order" in b:
            entries.append(b)
        for a in d.get("archive") or []:
            if isinstance(a, dict) and "order" in a:
                entries.append(a)
        seen = set()
        for e in entries:
            perm = tuple(int(x) for x in e["order"])
            if perm in seen or len(perm) != 21 or sorted(perm) != list(range(21)):
                continue
            seen.add(perm)
            Kord = Kbase[:, list(perm)]
            rr = L.rref_mod7(Kord)
            if rr is None:
                continue
            rec = M.eval_K(Kord, check_hitting=False)
            if rec is None:
                continue
            if rec["R_phi"] < recbase["R_phi"] - 1e-12:
                rec = dict(rec)
                rec["src"] = f"recovered_order:{tag}"
                rec["order_perm"] = list(perm)
                rec["base_kind"] = basekind
                rec["fast_R_phi"] = e.get("R_phi")
                out_recs.append(rec)
    out_recs.sort(key=lambda r: r["R_phi"])
    with open(OUT / "queue" / "recovered_orders.jsonl", "w") as f:
        for r in out_recs[:200]:
            f.write(json.dumps(L.compact(r)) + "\n")
    with open(OUT / "recovered_order_records.json", "w") as f:
        json.dump({"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
                   "base_new_R_phi": recnew["R_phi"], "base_new_D": recnew["D"],
                   "base_old_R_phi": recold["R_phi"], "base_old_D": recold["D"],
                   "n_order_states": len(files), "n_improving_records": len(out_recs),
                   "best": L.compact(out_recs[0]) if out_recs else None,
                   "top": [L.compact(r) for r in out_recs[:40]]}, f)
    print(f"recovered {len(out_recs)} exact order-improving records from {len(files)} order states")
    if out_recs:
        b = out_recs[0]
        print("BEST", repr(b["R_phi"]), "R2", repr(b["R2"]), "D", b["D"],
              "piv", b["pivots"], "src", b.get("src"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
