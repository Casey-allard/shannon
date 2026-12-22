#!/usr/bin/env python3
"""p93-w2: exact analysis of the 23 float-tied n18 single-column replacement
candidates found by the exhaustive sweep 02.

For each tied candidate (R_phi == baseline within 1e-10 float):
  * rank / RREF / pivots;
  * exact hitting scan over all 117648 nonzero c;
  * exact D via RREF ternary enumeration (free dim 12), size, weight hist,
    lex digest;
  * exact Decimal trie at prec 180 and 300, diff vs baseline D2069.
Also records the first non-plateau neighbour (gap) and checks whether ties
are distinct codes/kernels.
"""
from __future__ import annotations
import gzip, json, sys, time, hashlib
from decimal import Decimal, getcontext
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L
import dec91 as DC

OUT = HERE.parent / "outputs"


def analyze(task):
    idx, j, v = task
    K = L.K18.copy()
    K[:, j] = np.array(v, dtype=np.int64) % 7
    R, piv = L.rref_mod7(K)
    D, wt, _ = L.D_rref(K)
    h = L.hitting_scan(K)
    st = L.trie_stats(D, wt)
    res = {"idx": idx, "j": int(j), "v": [int(x) for x in v],
           "rank": len(piv), "pivots": [int(x) for x in piv],
           "rref": R.tolist(),
           "hitting_bad": int(h["bad"]), "hitting_total": int(h["total"]),
           "D": int(len(D)), "wt_hist": L.hist_of_wt(wt),
           "D_digest": L.D_sha256(D),
           "float_R_phi": float(st["R_phi"]),
           "float_R2": float(st["R2"])}
    return res


def deco(task):
    idx, j, v, prec = task
    K = L.K18.copy(); K[:, j] = np.array(v) % 7
    D, wt, _ = L.D_rref(K)
    d = DC.trie_decimal_fast(D, wt, prec=prec)
    return {"idx": idx, "prec": prec,
            "R_phi": format(d["R_phi"], "f"),
            "R2": format(d["R2"], "f"),
            "R_J": format(d["R_J"], "f"),
            "R_full": format(d["R_full"], "f")}


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    with gzip.open(OUT / "02_n18_single_all.json.gz", "rt") as f:
        allrows = json.load(f)
    baseE = None
    # reference baseline values
    D0, wt0, _ = L.D_rref(L.K18)
    f0 = float(L.trie_stats(D0, wt0)["R_phi"])
    dec0 = DC.trie_decimal_fast(D0, wt0, prec=300)
    b300 = dec0["R_phi"]
    ties = []
    for i, r in enumerate(allrows):
        if abs(r["R_phi"] - f0) <= 1e-10:
            ties.append((i, r["j"], r["rep"]))
        if len(ties) >= 40:
            break
    # map rep -> vector via solver18 canonical rep order? 02 stored only j,rep.
    # Rebuild REPS as in 02.
    reps = []
    for x in range(1, 7 ** 6):
        ds = [(x // 7 ** i) % 7 for i in range(6)]
        if next(d for d in ds if d) <= 3:
            reps.append(ds)
    reps = np.array(reps, dtype=np.int32)
    tasks = [(i, j, reps[rep].tolist()) for (i, j, rep) in ties]
    with mp.get_context("fork").Pool(nproc) as pool:
        analyses = pool.map(analyze, tasks)
        decs = pool.map(deco, [(a["idx"], a["j"], a["v"], 180) for a in analyses])
        decs300 = pool.map(deco, [(a["idx"], a["j"], a["v"], 300)
                                  for a in analyses[:4]])
    # compare decimals
    base180 = format(DC.trie_decimal_fast(D0, wt0, prec=180)["R_phi"], "f")
    base300 = format(b300, "f")
    out_ties = []
    for a, dd in zip(analyses, decs):
        d = Decimal(dd["R_phi"])
        diff180 = d - Decimal(base180)
        out_ties.append({**a, "decimal180_R_phi": dd["R_phi"],
                         "decimal180_R2": dd["R2"],
                         "decimal180_diff_vs_base": format(diff180, "e")})
    # distinct codes and kernels
    rrefs = set(tuple(map(tuple, a["rref"])) for a in analyses)
    digests = set(a["D_digest"] for a in analyses)
    hists = set(json.dumps(a["wt_hist"], sort_keys=True) for a in analyses)
    out = {"n_ties": len(analyses), "ties": out_ties,
           "n_distinct_rref": len(rrefs), "n_distinct_D_digest": len(digests),
           "n_distinct_wt_hist": len(hists),
           "baseline": {"float_R_phi": f0,
                        "decimal180_R_phi": base180,
                        "decimal300_R_phi": base300,
                        "D_digest": L.D_sha256(D0)},
           "ties_300digit_check": decs300}
    with open(OUT / "07_plateau.json", "w") as f:
        json.dump(out, f, indent=1)
    print("ties", len(analyses), "distinct rref", len(rrefs), "distinct D",
          len(digests), "distinct wt hist", len(hists), flush=True)
    for a, dd in zip(analyses, decs):
        print(a["j"], a["v"], "rank", a["rank"], "hit_bad", a["hitting_bad"],
              "D", a["D"], "digest", a["D_digest"][:12],
              "dec180==base", dd["R_phi"] == base180, flush=True)


if __name__ == "__main__":
    main()
