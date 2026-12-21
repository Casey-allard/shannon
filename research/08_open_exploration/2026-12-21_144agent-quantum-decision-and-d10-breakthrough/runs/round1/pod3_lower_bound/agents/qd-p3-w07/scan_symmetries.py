#!/usr/bin/env python3
"""Scan symmetry images of the d=5 M=367 code I inside the two large
allowed inner regions left by the seed routing.

  G_B region = Z7^5 \\ N[R union Q]     (allowed slice for the 363 B-cosets)
  G_R region = Z7^5 \\ N[XV union Q]    (allowed slice for the 4 R-cosets)

Every subset of an independent set is independent, so an image of I (size 367)
intersected with a region is an admissible inner family.  We scan:
  * all 16807 translations of I;
  * all 2^5 sign-flip x 16807 translations;
  * a deterministic random sample of full Aut(C7^5) images
    (D7^5 semidirect S5, order 14^5 * 120).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scan_symmetries.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

from outerlib import NVERT, POW7, bitmask, closed_neighborhood_mask, popcount

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
PRIOR = CAMP.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"


def main():
    t0 = time.time()
    with open(PRIOR / "runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json") as f:
        g = json.load(f)
    Ipts = np.array(g["I"], dtype=np.int64)
    I = bitmask(g["I"])
    R = bitmask(g["R"])
    Q = bitmask(g["Q"])
    XV = bitmask(g["XV"])
    B = I & ~R
    X0 = bitmask(g["X0"])
    XH = bitmask(g["XH"])
    ALL = (1 << NVERT) - 1

    def region(parts):
        u = 0
        for p in parts:
            u |= p
        return ALL & ~closed_neighborhood_mask(u)

    regions = {
        "G_B_region": (region([R, Q]), popcount(B)),
        "G_R_region": (region([XV, Q]), popcount(X0 | XH)),
    }
    out = {}
    POW = np.array(POW7, dtype=np.int64)

    for rname, (rb, seed_n) in regions.items():
        reg = np.frombuffer(
            np.packbits(np.array([(rb >> i) & 1 for i in range(NVERT)], dtype=np.uint8)),
            dtype=np.uint8,
        )
        regfull = np.array([(rb >> i) & 1 for i in range(NVERT)], dtype=np.uint8)
        entry = {"region_size": int(popcount(rb)), "seed_slice_size": int(seed_n)}
        best = (seed_n, None)

        # translations
        ts = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
        hist = {}
        for st in range(0, len(ts), 512):
            chunk = ts[st:st + 512]
            idx = ((Ipts[None, :, :] + chunk[:, None, :]) % 7) @ POW
            ins = regfull[idx].sum(axis=1)
            for k, t in zip(ins, chunk):
                k = int(k)
                hist[k] = hist.get(k, 0) + 1
                if k > best[0] or (k == best[0] and best[1] is None):
                    best = (k, tuple(int(x) for x in t))
        entry["translations_only"] = {
            "best": int(best[0]),
            "best_shift": best[1],
            "hist_tail": dict(sorted(hist.items())[-10:]),
            "seconds": round(time.time() - t0, 1),
        }
        print(rname, "translations", entry["translations_only"], flush=True)

        # sign flips x translations
        signs = np.array(list(itertools.product((1, -1), repeat=5)), dtype=np.int64)
        best_s = (seed_n, None)
        hist_s = {}
        for si, sg in enumerate(signs):
            P = (Ipts * sg) % 7
            for st in range(0, len(ts), 512):
                chunk = ts[st:st + 512]
                idx = ((P[None, :, :] + chunk[:, None, :]) % 7) @ POW
                ins = regfull[idx].sum(axis=1)
                for k, t in zip(ins, chunk):
                    k = int(k)
                    hist_s[k] = hist_s.get(k, 0) + 1
                    if k > best_s[0]:
                        best_s = (k, {"signs": [int(x) for x in sg],
                                      "shift": [int(x) for x in t]})
            if si % 8 == 7:
                print(rname, "signed", si + 1, "/32 best", best_s[0], flush=True)
        entry["signed_translations"] = {
            "best": int(best_s[0]),
            "best_params": best_s[1],
            "hist_tail": dict(sorted(hist_s.items())[-10:]),
            "seconds": round(time.time() - t0, 1),
        }
        print(rname, "signed_translations", entry["signed_translations"], flush=True)
        out[rname] = entry

    # random full automorphism sample: coordinate permutation + signs + translation
    rng = np.random.default_rng(20261221)
    nsamp = 4000
    for rname, (rb, seed_n) in regions.items():
        regfull = np.array([(rb >> i) & 1 for i in range(NVERT)], dtype=np.uint8)
        best = (out[rname]["signed_translations"]["best"], None)
        hist = {}
        for si in range(nsamp):
            perm = rng.permutation(5)
            sg = rng.choice(np.array([1, -1], dtype=np.int64), size=5)
            t = rng.integers(0, 7, size=5)
            P = (Ipts[:, perm] * sg + t) % 7
            idx = (P @ POW)
            k = int(regfull[idx].sum())
            hist[k] = hist.get(k, 0) + 1
            if k > best[0]:
                best = (k, {"perm": [int(x) for x in perm],
                            "signs": [int(x) for x in sg],
                            "shift": [int(x) for x in t]})
        out[rname]["random_full_aut"] = {
            "samples": nsamp,
            "best": int(best[0]),
            "best_params": best[1],
            "hist_tail": dict(sorted(hist.items())[-8:]),
            "seconds": round(time.time() - t0, 1),
        }
        print(rname, "random_full_aut", out[rname]["random_full_aut"], flush=True)

    out["seconds_total"] = round(time.time() - t0, 1)
    with open(HERE / "symmetry_scan.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote symmetry_scan.json", out["seconds_total"], "s")


if __name__ == "__main__":
    main()
