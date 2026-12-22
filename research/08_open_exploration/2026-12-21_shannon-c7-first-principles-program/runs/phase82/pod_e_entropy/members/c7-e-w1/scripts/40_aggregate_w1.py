#!/usr/bin/env python3
"""Aggregate wave1 exhaustive feasible-column sweep; reconstruct top candidates."""
import glob, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n24lib as L
MEM = HERE.parent
ENUM = MEM / "outputs" / "enum"
OUT = MEM / "outputs"

def main():
    recs = []
    for fp in sorted(glob.glob(str(ENUM / "records_w1_s*.jsonl"))):
        with open(fp) as fh:
            for line in fh:
                line = line.strip()
                if line:
                    r = json.loads(line); recs.append(r)
    summ = []
    for fp in sorted(glob.glob(str(ENUM / "summary_w1_s*.json"))):
        with open(fp) as fh:
            summ.append(json.load(fh))
    # feasible total per column from base structures
    R, piv = L.rref_mod7(L.K24)
    bad, E = L.hit_tables(R)
    feas = {}
    for j in range(24):
        st = L.feasible_column_structure(E[j], 8)
        feas[j] = {"total_v": st["total"], "r": st["r"], "Y": len(st["Y"])}
    percol = {}
    for j in range(24):
        rr = [r for r in recs if r["j"] == j]
        if not rr:
            continue
        Rv = [r["R_phi"] for r in rr]
        percol[str(j)] = {"evaluated": len(rr), "feasible_total_incl_zero": feas[j]["total_v"],
                          "R_phi_min": min(Rv), "R_phi_max": max(Rv),
                          "D_min": min(r["D"] for r in rr), "D_max": max(r["D"] for r in rr),
                          "D_values": sorted(set(int(r["D"]) for r in rr))[:30],
                          "below_baseline": sum(1 for v in Rv if v < 1.0993884731214152 - 1e-10)}
    recs.sort(key=lambda r: r["R_phi"])
    # reconstruct top distinct RREF candidates (limited to top 400 by Rphi)
    cand_dir = OUT / "candidates"; cand_dir.mkdir(exist_ok=True)
    seen = set(); top_unique = []
    baseR = L.K24 % 7
    for r in recs[:2000]:
        K2 = baseR.copy()
        K2[:, r["j"]] = (K2[:, r["j"]] + np.array(r["v"], dtype=np.int64)) % 7
        rr = L.rref_mod7(K2)
        if rr is None:
            continue
        K2r, piv2 = rr
        key = K2r.astype(np.int64).tobytes()
        if key in seen:
            continue
        seen.add(key)
        top_unique.append((r["R_phi"], r, K2r.tolist(), list(piv2)))
    top_unique.sort(key=lambda z: z[0])
    # save top 40 unique candidates as candidate json files
    saved = []
    for idx, (rv, r, Krows, piv2) in enumerate(top_unique[:40]):
        path = cand_dir / f"w1_top_{idx:02d}.json"
        L.save_json(path, {"K": Krows, "R_phi": rv, "D": r["D"], "pivots": piv2,
                           "R2": r["R2"], "R_J": r["R_J"], "R_full": r["R_full"], "src": r})
        saved.append({"idx": idx, "path": str(path), "R_phi": rv, "D": r["D"], "pivots": piv2,
                      "j": r["j"], "v": r["v"]})
    out = {"member": "c7-pod-e/p82-w1", "phase": 82, "tag": "wave1_enum_aggregate",
           "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
           "total_records": len(recs), "feasible_base": {str(k): v for k, v in feas.items()},
           "per_col": percol, "n_shards": len(summ),
           "shard_summaries": [{k: s[k] for k in ("shard", "counts", "elapsed", "best_R")} for s in summ],
           "top20_records": [{"R_phi": r["R_phi"], "D": r["D"], "j": r["j"], "v": r["v"],
                              "R2": r["R2"], "R_J": r["R_J"], "R_full": r["R_full"],
                              "pivots": r["pivots"]} for r in recs[:20]],
           "top40_unique_candidates": saved,
           "n_unique_candidates_reconstructed": len(top_unique),
           "baseline_float": 1.0993884731214152}
    L.save_json(OUT / "40_wave1_aggregate.json", out)
    print(json.dumps({k: out[k] for k in ["total_records", "per_col", "shard_summaries",
                                          "top20_records"]}, indent=1)[:6000])
    print("saved", len(saved), "candidates; total unique reconstructed", len(top_unique))

if __name__ == "__main__":
    main()
