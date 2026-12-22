#!/usr/bin/env python3
"""p91-w2 exhaustive factor-internal column scalings and shears, plus random
GL gauge invariance checks.  For n18 (rank6) and n9 (rank3): scaling a column
by a in {2,3,4,5} (a=6 is exact sign gauge), and shears col_j += d col_i.
Also random GL(9,7) row-gauge restarts on K27 verifying exact D invariance."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib91 as L

OUT = HERE.parent / "outputs"


def scan_hit(K):
    r, n = K.shape
    Kf = K.astype(np.float32)
    tot = 7 ** r
    bad = 0
    chunk = 65536
    for s in range(0, tot, chunk):
        e = min(tot, s + chunk)
        idx = np.arange(s, e, dtype=np.int64)
        Cf = np.empty((e - s, r), dtype=np.float32)
        for i in range(r):
            Cf[:, i] = ((idx // (7 ** i)) % 7).astype(np.float32)
        prod = Cf @ Kf
        pi = np.rint(prod).astype(np.int16) % 7
        hit = ((pi == 3) | (pi == 4)).any(axis=1)
        if s == 0:
            hit[0] = True
        bad += int((~hit).sum())
    return bad


def run_factor(which):
    if which == "n18":
        K0 = L.K18.copy()
    else:
        K0 = L.K9.copy()
    r, n = K0.shape
    D0, wt0, _ = L.D_rref(K0)
    base = float(L.trie_stats(D0, wt0)["R_phi"])
    cand = []

    def add(kind, detail, Kp):
        bad = scan_hit(Kp)
        if bad != 0:
            return {"kind": kind, "detail": detail, "hit_bad": int(bad), "valid": False}
        if L.rank_mod7(Kp) < r:
            return {"kind": kind, "detail": detail, "hit_bad": 0, "valid": False}
        D, wt = L.D_mitm(Kp)
        st = L.trie_stats(D, wt)
        return {"kind": kind, "detail": detail, "hit_bad": 0, "valid": True,
                "D": int(len(D)), "R_phi": float(st["R_phi"]), "R2": float(st["R2"]),
                "delta": float(st["R_phi"] - base),
                "K": Kp.tolist()}
    t0 = time.time()
    for j in range(n):
        for a in (2, 3, 4, 5):
            Kp = K0.copy(); Kp[:, j] = (Kp[:, j] * a) % 7
            cand.append(add("scale", [j, a], Kp))
    for j in range(n):
        for i in range(n):
            if i == j:
                continue
            for d in range(1, 7):
                Kp = K0.copy(); Kp[:, j] = (Kp[:, j] + d * Kp[:, i]) % 7
                cand.append(add("shear", [j, i, d], Kp))
    valid = [c for c in cand if c["valid"]]
    valid.sort(key=lambda c: c["R_phi"])
    below = [c for c in valid if c["delta"] < -1e-12]
    res = {"which": which, "baseline_R": base, "proposed": len(cand),
           "hit_valid_rank": len(valid), "below": len(below),
           "best": valid[0] if valid else None,
           "top15": valid[:15], "all_valid": valid,
           "seconds": round(time.time() - t0, 2)}
    with open(OUT / f"07_probes_{which}.json", "w") as f:
        json.dump(res, f, indent=1)
    print("DONE", which, "proposed", len(cand), "valid", len(valid), "below", len(below),
          "best", valid[0]["R_phi"] if valid else None, "base", base, "sec", res["seconds"], flush=True)


def gauge_check():
    """Random GL(9,7) row-gauge restarts on K27: rowspace/RREF/D identical."""
    rng = np.random.default_rng(910901)
    base_R = L.BASE_RPHI_FLOAT_TOKEN
    out = []
    D27, wt27 = L.baseline_D27()
    base_sha = L.D_sha256(D27)
    for trial in range(6):
        A = np.eye(9, dtype=np.int64)
        for _ in range(40):
            i, j = (int(x) for x in rng.choice(9, size=2, replace=False))
            A[i] = (A[i] + int(rng.integers(1, 7)) * A[j]) % 7
            if rng.random() < 0.3:
                A[i] = (A[i] * int(rng.integers(1, 7))) % 7
            if rng.random() < 0.2:
                A[[i, j]] = A[[j, i]]
        Kp = (A @ L.K27) % 7
        R0, p0 = L.rref_mod7(L.K27)
        Rp, pp = L.rref_mod7(Kp)
        same_rref = bool(np.array_equal(R0, Rp))
        t = time.time()
        Dp, wtp = L.D_mitm(Kp)
        st = L.trie_stats(Dp, wtp)
        rec = {"trial": trial, "rref_equal": same_rref, "pivots": [int(x) for x in pp],
               "D": int(len(Dp)), "D_sha_equal": bool(L.D_sha256(Dp) == base_sha),
               "R_phi": float(st["R_phi"]), "delta": float(st["R_phi"] - base_R),
               "seconds": round(time.time() - t, 2)}
        out.append(rec)
        print("gauge", trial, rec, flush=True)
    res = {"experiment": "random GL(9,7) row-gauge restarts on K27", "seed": 910901,
           "results": out, "all_ties": all(abs(x["delta"]) < 1e-11 and x["rref_equal"] and x["D_sha_equal"] for x in out)}
    with open(OUT / "07_gauge_checks.json", "w") as f:
        json.dump(res, f, indent=1)
    print("DONE gauge all_ties", res["all_ties"], flush=True)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "n18"):
        run_factor("n18")
    if what in ("all", "n9"):
        run_factor("n9")
    if what in ("all", "gauge"):
        gauge_check()
