#!/usr/bin/env python3
"""Energy LNS over d=5 size-367 codes for the auxiliary set X of a high-t
orientation: maximise G = |S intersect (V\\Z)| = |S| - |S cap Z|.

A size-367 code S with |S cap Z| <= 1 yields X = S\\Z of size >=366, which
paired with the canonical t=8 gadget (s=367) gives a d=10 Gao product of size
>= 134761 > 134753.  For a t=10 orientation Z=N(PH) cap N(PV).

Moves: remove one bad point (in Z) plus k-1 random points, greedily refill
non-Z vertices first (maximising X), then fill back to size 367 with any legal
vertices.  Accept if G does not decrease (occasional small downhill).
"""
from pathlib import Path
import argparse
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
    ap = argparse.ArgumentParser()
    ap.add_argument("--t", type=int, default=10)
    ap.add_argument("--which", type=int, default=0, help="index among states with best overlap")
    ap.add_argument("--iters", type=int, default=100000)
    ap.add_argument("--time_limit", type=float, default=240.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="elns")
    args = ap.parse_args()
    t0 = time.time()
    rng = np.random.default_rng(args.seed)

    with (R2 / "inputs" / "prior_codes_census.json").open() as f:
        cen = json.load(f)
    rec = [c for c in cen["codes"] if c["hash"][:12] == "09358577e9e3"][0]
    I = np.array(rec["points"], dtype=np.int64)
    pairs = [(tuple(r), tuple(q)) for r, q in rec["private_pairs"]]
    with (R2 / "inputs" / "cross_code_aux_t9plus.json").open() as f:
        cross = json.load(f)
    rs = [r for r in cross["results"] if r["t"] == args.t]
    # sort by (best_overlap, Z_size) then pick `which`
    rs.sort(key=lambda r: (r["best_overlap"], r["Z_size"]))
    target = rs[args.which]
    state = target["state"]
    PH, PV = L.orientation_endpoints(pairs, state)
    assert L.independent(PH) and L.independent(PV)
    Z = L.neighbourhood_mask(PH) & L.neighbourhood_mask(PV)
    Zbool = Z
    print(f"[elns] t={args.t} which={args.which} state={state} |Z|={int(Z.sum())} "
          f"known_overlap={target['best_overlap']}", flush=True)
    # start code: best translated known aux code
    code_by_hash = {c["hash"]: c for c in cen["codes"]}
    start_hash = target["best_aux_code"]
    shift = np.array(target["best_shift"], dtype=np.int64)
    S0 = (np.array(code_by_hash[start_hash]["points"], dtype=np.int64) + shift[None, :]) % 7
    assert len(S0) == 367 and L.independent(S0)
    pk = E.Packing(5).load_points(S0)
    flat = L.enc_batch(pk.pts.astype(np.int64))
    E0 = int(Zbool[flat].sum())
    assert E0 == target["best_overlap"], (E0, target["best_overlap"])
    G0 = pk.count - E0
    print(f"[elns] start hash={start_hash[:12]} shift={shift.tolist()} E={E0} G={G0}", flush=True)

    def energy(pk):
        fl = L.enc_batch(pk.pts.astype(np.int64))
        return int(Zbool[fl].sum())

    bestG = G0
    best_pts = pk.pts.astype(np.int64).copy()
    best_E = E0
    curG = G0
    it = 0
    for it in range(args.iters):
        if time.time() - t0 > args.time_limit:
            break
        occ_bad = np.flatnonzero(pk.occ & Zbool)
        if len(occ_bad) == 0:
            if pk.count >= 367:
                bestG = pk.count; best_pts = pk.pts.astype(np.int64).copy(); best_E = 0
                print(f"[elns] E=0 367-code FOUND at it={it}!", flush=True)
                break
            # E=0 but only |S|<367: it is just an allowed independent set; do not
            # overwrite the best G; pick a random selected point to try to grow.
            bad_flat = int(rng.choice(L.enc_batch(pk.pts.astype(np.int64))))
        else:
            bad_flat = int(rng.choice(occ_bad))
        # find index of bad point in pk.pts
        bad_coord = L.COORDS[bad_flat].astype(np.int64)
        # locate row
        rows = np.flatnonzero(np.all(pk.pts.astype(np.int64) == bad_coord[None, :], axis=1))
        assert len(rows) == 1
        M = pk.count
        k = int(rng.choice([1, 1, 2, 2, 3, 4]))
        sel = rng.choice(M, size=min(k, M), replace=False)
        sel = np.unique(np.concatenate([sel, rows]))
        rem = pk.pts[sel].astype(np.int64)
        snap_c = pk.c.copy(); snap_occ = pk.occ.copy(); snap_pts = pk.pts.copy(); snap_count = pk.count
        for p in rem:
            pk.remove_vec(p.astype(np.int8))
        cand = E.local_removal_candidates(pk, rem)
        candN = cand[~Zbool[cand]]
        candZ = cand[Zbool[cand]]
        rng.shuffle(candN)
        for i in candN:
            i = int(i)
            if pk.c[i] == 0 and not pk.occ[i]:
                pk.add_idx(i)
        # fill back up to 367 with Z-vertices (or leftovers) if possible
        if pk.count < 367:
            rng.shuffle(candZ)
            for i in candZ:
                i = int(i)
                if pk.c[i] == 0 and not pk.occ[i]:
                    pk.add_idx(i)
                    if pk.count >= 367:
                        break
        # also allow any other legal vertices that became free (should be in cand)
        newE = energy(pk)
        newG = pk.count - newE
        accept = False
        if newG > curG:
            accept = True
        elif newG == curG:
            accept = (pk.count == snap_count) or (newG > 0 and rng.random() < 0.5)
        elif newG == curG - 1 and rng.random() < 0.08:
            accept = True
        if accept:
            curG = newG
            if newG > bestG:
                bestG = newG
                best_E = newE
                best_pts = pk.pts.astype(np.int64).copy()
                np.save(OUT / f"{args.tag}_best_code.npy", best_pts)
                X = best_pts[~Zbool[L.enc_batch(best_pts)]]
                np.save(OUT / f"{args.tag}_best_X.npy", X)
                print(f"[elns-{args.tag}] it={it} NEW BEST G={bestG} (E={best_E}, |S|={len(best_pts)}) "
                      f"X={len(X)} t={time.time()-t0:.1f}s", flush=True)
                if len(X) >= 366:
                    print(f"[elns-{args.tag}] TARGET X>=366 REACHED: {len(X)}", flush=True)
                    break
        else:
            pk.c = snap_c; pk.occ = snap_occ; pk.pts = snap_pts; pk.count = snap_count
        if it % 5000 == 4999 and curG < bestG - 2:
            pk = E.Packing(5).load_points(best_pts)
            curG = bestG
    X = best_pts[~Zbool[L.enc_batch(best_pts)]]
    assert L.independent(X) and not Zbool[L.enc_batch(X)].any()
    summary = {"tag": args.tag, "t": args.t, "which": args.which, "state": state,
               "Z_size": int(Z.sum()), "iters": it + 1, "seconds": round(time.time() - t0, 1),
               "best_G": int(bestG), "best_X_size": int(len(X)), "best_E": int(best_E),
               "best_code_size": int(len(best_pts)),
               "target_366_reached": bool(len(X) >= 366), "seed": args.seed,
               "beats_134753_if_materialized": bool(len(X) >= 366)}
    with (OUT / f"{args.tag}_summary.json").open("w") as f:
        json.dump(summary, f, indent=1)
    print("SUMMARY", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
