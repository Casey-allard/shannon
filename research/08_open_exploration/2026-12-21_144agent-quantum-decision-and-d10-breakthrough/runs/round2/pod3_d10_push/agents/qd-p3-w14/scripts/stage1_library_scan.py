#!/usr/bin/env python3
"""Round-2 seat qd-p3-w14, stage 1: independent re-verification of the 21-code
d5 M367 library and exact orientation census, plus identification of all valid
orientations with t>=9 for the high-t gadgets."""
from pathlib import Path
import json
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
sys.path.insert(0, str(HERE))
import d5lib as L

OUT = R2 / "outputs"
OUT.mkdir(exist_ok=True)


def main():
    t0 = time.time()
    lib = L.load_census_library(str(R2 / "inputs" / "prior_codes_census.json"))
    with (R2 / "inputs" / "orientation_counts.json").open() as f:
        ref_occ = {r["hash"]: r for r in json.load(f)}
    with (R2 / "inputs" / "gadget_d5_canonical.json").open() as f:
        canon_g = json.load(f)
    X_canon = np.array(canon_g["X"], dtype=np.int64)
    I_canon = np.array(canon_g["I"], dtype=np.int64)
    print(f"loaded {len(lib)} library codes", flush=True)
    records = []
    high_t = []
    for c in lib:
        I = c["points"]
        assert len(I) == 367 and L.independent(I)
        pairs = L.private_pairs(I)
        tpriv = len(pairs)
        vstates, by_t = L.state_orientations(pairs)
        ref = ref_occ.get(c["hash"], {})
        ref_by_t = {int(k): v for k, v in ref.get("valid_orientation_counts_by_t", {}).items() if v > 0}
        my_by_t_nz = {k: v for k, v in by_t.items() if k > 0}
        match = (ref_by_t == my_by_t_nz) if ref_by_t else None
        rec = {"hash": c["hash"], "hash12": c["hash12"],
               "t_private_pairs_recomputed": tpriv, "by_t": {str(k): v for k, v in sorted(by_t.items())},
               "matches_prior_orientation_counts": match,
               "valid_states_count_t_ge_9": int(sum(v for k, v in by_t.items() if k >= 9))}
        if any(k >= 9 for k in by_t):
            # collect the explicit high-t states
            sel = vstates[np.array([np.count_nonzero(s) >= 9 for s in vstates])]
            hl = []
            for s in sel:
                t = int(np.count_nonzero(s))
                PH, PV = L.orientation_endpoints(pairs, s)
                NPH = L.neighbourhood_mask(PH)
                NPV = L.neighbourhood_mask(PV)
                Z = NPH & NPV
                ov = int(Z[L.enc_batch(X_canon)].sum()) if len(X_canon) else 0
                hl.append({"state": [int(x) for x in s], "t": t,
                           "Z_size": int(Z.sum()), "canonical_X_overlap_unshifted": ov})
            rec["high_t_states"] = hl
            high_t.append({"hash": c["hash"], "hash12": c["hash12"], "tpriv": tpriv,
                           "states": hl})
        records.append(rec)
        print(f"{c['hash12']} tpriv={tpriv} t>=9states={rec['valid_states_count_t_ge_9']} "
              f"match_counts={match}", flush=True)

    summary = {
        "library_size": len(lib),
        "tpriv_histogram": {str(k): sum(1 for r in records if r["t_private_pairs_recomputed"] == k)
                            for k in sorted(set(r["t_private_pairs_recomputed"] for r in records))},
        "all_orientation_counts_reproduced": all(r["matches_prior_orientation_counts"] for r in records if r["matches_prior_orientation_counts"] is not None),
        "codes_with_valid_t_ge_9": [r["hash12"] for r in records if r["valid_states_count_t_ge_9"] > 0],
        "records": records,
        "high_t": high_t,
        "seconds": round(time.time() - t0, 2),
    }
    with (OUT / "stage1_library_scan.json").open("w") as f:
        json.dump(summary, f, indent=1)
    print("tpriv histogram:", summary["tpriv_histogram"])
    print("orientation counts reproduced:", summary["all_orientation_counts_reproduced"])
    print("codes with valid t>=9:", summary["codes_with_valid_t_ge_9"])
    zs = [(h["hash12"], t, min(s["Z_size"] for s in h["states"] if s["t"] == t),
           max(s["Z_size"] for s in h["states"] if s["t"] == t))
          for h in high_t for t in (9, 10) if any(s["t"] == t for s in h["states"])]
    print("high_t Z-size ranges:", zs)
    print("seconds", summary["seconds"])


if __name__ == "__main__":
    main()
