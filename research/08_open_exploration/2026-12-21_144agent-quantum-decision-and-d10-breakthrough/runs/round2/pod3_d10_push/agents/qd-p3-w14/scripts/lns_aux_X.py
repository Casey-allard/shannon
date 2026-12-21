#!/usr/bin/env python3
"""Large-neighbourhood search for an independent set X inside V\\Z of a t=10
orientation of the d5 X5-code (hash 09358577e9e3).  Target |X|>=366 to beat the
d10 canonical M=134753 (<- pair with canonical gadget t=8,s=367)."""
from pathlib import Path
import json
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
sys.path.insert(0, str(HERE))
import d5lib as L
import z7engine as E

OUT = R2 / "outputs"


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--iters", type=int, default=150000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--time_limit", type=float, default=300.0)
    ap.add_argument("--tag", default="xlns")
    args = ap.parse_args()
    t0 = time.time()
    rng = np.random.default_rng(args.seed)
    lib = L.load_census_library(str(R2 / "inputs" / "prior_codes_census.json"))
    X5 = [c for c in lib if c["hash12"] == "09358577e9e3"][0]
    I = X5["points"]
    # NB: the prior saved state indices refer to the census private_pairs order
    with (R2 / "inputs" / "prior_codes_census.json").open() as f:
        census_raw = json.load(f)
    rec_raw = [c for c in census_raw["codes"] if c["hash"][:12] == "09358577e9e3"][0]
    pairs = [(tuple(r), tuple(q)) for r, q in rec_raw["private_pairs"]]
    assert set(pairs) == set(L.private_pairs(I))
    with (R2 / "inputs" / "aux_ils_result.json").open() as f:
        aux = json.load(f)
    state = aux["state"]
    assert len(state) == 10 and all(isinstance(x, int) for x in state)
    PH, PV = L.orientation_endpoints(pairs, state)
    assert L.independent(PH) and L.independent(PV)
    Z = L.neighbourhood_mask(PH) & L.neighbourhood_mask(PV)
    allowed = ~Z
    allowed_idx = np.flatnonzero(allowed)
    warm = np.array(aux["best_points"], dtype=np.int64)
    assert L.independent(warm) and not Z[L.enc_batch(warm)].any()
    print(f"[xlns] state={state} |Z|={int(Z.sum())} warm |X|={len(warm)}", flush=True)
    pk = E.Packing(5).load_points(warm)
    best = pk.copy()
    # ensure pk only contains allowed points
    assert allowed[L.enc_batch(pk.pts.astype(np.int64))].all()
    cur = pk.count
    hist = []
    saved_best = len(warm)
    for it in range(args.iters):
        if time.time() - t0 > args.time_limit:
            break
        k = int(rng.choice([2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 28, 40]))
        M = pk.count
        if M == 0:
            break
        sel = rng.choice(M, size=min(k, M), replace=False)
        rem = pk.pts[sel].astype(np.int64)
        snap_c = pk.c.copy(); snap_occ = pk.occ.copy(); snap_pts = pk.pts.copy(); snap_count = pk.count
        for p in rem:
            pk.remove_vec(p.astype(np.int8))
        cand = E.local_removal_candidates(pk, rem)
        cand = cand[allowed[cand]]
        E.refill_free(pk, cand, rng)
        if pk.count >= snap_count:
            cur = pk.count
        elif pk.count == snap_count - 1 and rng.random() < 0.15:
            cur = pk.count  # occasional downhill for diversification
        else:
            pk.c = snap_c; pk.occ = snap_occ; pk.pts = snap_pts; pk.count = snap_count
            continue
        if pk.count > best.count:
            best = pk.copy()
            saved_best = int(best.count)
            np.save(OUT / f"{args.tag}_best_X.npy", best.pts.astype(np.int64))
            hist.append({"it": it, "count": int(best.count), "t": round(time.time() - t0, 1)})
            print(f"[xlns-{args.tag}] it={it} NEW BEST |X|={best.count} t={time.time()-t0:.1f}s", flush=True)
            if best.count >= 366:
                print(f"[xlns-{args.tag}] TARGET |X|>=366 REACHED: {best.count}", flush=True)
        # periodically restart from best if drifted too low
        if it % 2000 == 1999 and pk.count < best.count - 3:
            pk = best.copy()
    ok = L.independent(best.pts.astype(np.int64))
    disj = bool(not Z[L.enc_batch(best.pts.astype(np.int64))].any())
    summary = {"tag": args.tag, "seed": args.seed, "iters": it + 1, "seconds": round(time.time() - t0, 1),
               "state": state, "Z_size": int(Z.sum()), "best_X": int(best.count),
               "independent": bool(ok), "disjoint_Z": disj,
               "beats_d10_134753_if_X_ge_366": bool(best.count >= 366),
               "history": hist, "script_args": {"iters": args.iters, "time_limit": args.time_limit}}
    with (OUT / f"{args.tag}_summary.json").open("w") as f:
        json.dump(summary, f, indent=1)
    print("SUMMARY", json.dumps({k: v for k, v in summary.items() if k != "history"}), flush=True)


if __name__ == "__main__":
    main()
