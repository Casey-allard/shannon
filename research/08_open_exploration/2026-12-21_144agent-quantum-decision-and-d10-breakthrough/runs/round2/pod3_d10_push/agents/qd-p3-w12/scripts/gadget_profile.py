#!/usr/bin/env python3
"""Exact Gao-gadget analysis for a d=5 M=367 code with its private pairs.

Gadget definition (Tandon Definition 2):
  I independent size a=367; t endpoint-disjoint private pairs (r_i,q_i)
  (r_i in I, q_i private neighbour, r_i distinct);
  independent complementary transversals P^H,P^V (one endpoint per pair in each);
  independent auxiliary X with X ∩ N(P^H) ∩ N(P^V) = empty.
  Profile (a,t,s,o,h,v) with s=|X|, X0=X\\(N(PH)∪N(PV)), XH=X∩N(PH),
  XV=X∩N(PV), o=|X0|,h=|XH|,v=|XV|.
  Symmetric Gao binary product M = (a-t)^2 + 2 t s.

This script:
  1. exact private-pair census of the input code;
  2. enumerates orientations of all distinct-centre private pairs (or a chosen
     subset count) and reports valid complementary transversals + |Z|;
  3. for promising orientations, searches auxiliary X of the form translation
     of the input code (and optionally other candidate codes) minus X∩Z,
     with optional greedy repair in V\\Z;
  4. reports best exact profile and M.
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from d5_census import load_points, census, flat_of, N, Q, D, W, OFFS  # noqa: E402
from tsa import NIDX  # same neighborhood table (N,243)  # noqa: E402


def indicator(flats):
    m = np.zeros(N, dtype=np.float32)
    m[np.asarray(flats, dtype=np.int64)] = 1.0
    return m.reshape((Q,) * D)


def neighborhood_mask(flats):
    m = np.zeros(N, dtype=bool)
    for p in flats:
        m[NIDX[int(p)]] = True
    return m


def independent_flats(flats):
    flats = np.asarray(flats, dtype=np.int64)
    for p in flats:
        row = NIDX[int(p)]
        if int(np.sum(np.isin(row, flats))) > 1:
            return False
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--points-json", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--aux-codes-json", default="",
                    help="optional json {'codes':[{points:[...]},...]} of extra X candidates")
    ap.add_argument("--max-pairs", type=int, default=0,
                    help="use at most this many private pairs (0 = all distinct centres)")
    ap.add_argument("--max-orient", type=int, default=200,
                    help="evaluate auxiliary X for this many valid orientations (smallest |Z| first)")
    ap.add_argument("--greedy-repair", action="store_true")
    a = ap.parse_args()

    pts = load_points(a.points_json)
    cen = census(pts)
    pairs_all = [(int(r), int(q)) for r, q in cen["private_pairs"]]
    # one representative pair per distinct centre (try each distinct centre)
    by_centre = {}
    for r, q in pairs_all:
        by_centre.setdefault(r, []).append(q)
    centres = sorted(by_centre)
    # take one private q per centre (first); note if a centre has alternatives
    pairs = [(r, by_centre[r][0]) for r in centres]
    if a.max_pairs:
        pairs = pairs[:a.max_pairs]
    p = len(pairs)
    print(f"code t={cen['t']} distinct_centres={cen['distinct_centres']} using pairs={p}", flush=True)

    # endpoints: index 2i -> r_i, 2i+1 -> q_i
    E = []
    for r, q in pairs:
        E.extend([r, q])
    E = np.asarray(E, dtype=np.int64)
    # conflict matrix among endpoints
    Ec = np.stack(np.unravel_index(E, (Q,) * D), axis=1).astype(np.int64)
    C = np.zeros((2 * p, 2 * p), dtype=bool)
    for i in range(2 * p):
        dd = np.abs(Ec - Ec[i])
        dd = np.minimum(dd, Q - dd)
        C[i] = dd.max(axis=1) <= 1
        C[i, i] = False
    # list endpoints per pair for H/V
    states = range(1 << p) if p <= 20 else None
    valid = []
    if states is not None:
        for s in states:
            Hidx = [2 * i + ((s >> i) & 1) for i in range(p)]
            Vidx = [2 * i + (1 - ((s >> i) & 1)) for i in range(p)]
            ok = True
            for i in range(p):
                if C[Hidx[i]][Hidx[i + 1:]].any() if i + 1 < p else False:
                    ok = False; break
            if ok:
                for i in range(p):
                    if Vidx and any(C[Vidx[i]][Vidx[j]] for j in range(i + 1, p)):
                        ok = False; break
            if ok:
                valid.append(s)
    else:
        raise SystemExit("too many pairs for brute force orientations; pass --max-pairs <= 20")
    print(f"valid complementary-transversal orientations: {len(valid)} / {1 << p}", flush=True)

    # auxiliary candidate codes: input code + optional extras
    cand_codes = [("self", np.asarray(flat_of(pts), dtype=np.int64))]
    if a.aux_codes_json:
        with open(a.aux_codes_json) as f:
            aj = json.load(f)
        for i, c in enumerate(aj.get("codes", [])):
            cp = c.get("points") or c.get("best_points")
            if cp and len(cp) == 367:
                cand_codes.append((c.get("name", f"ext{i}"), np.asarray(flat_of(cp), dtype=np.int64)))
    # precompute FFT of indicator for each candidate code
    ffts = {}
    for name, fl in cand_codes:
        ffts[name] = np.fft.fftn(indicator(fl)).astype(np.complex128)

    # limit orientations for X search: compute |Z| for all valid and sort
    # computing Z for every valid orientation can be expensive; cap sample if too many
    ori_info = []
    for s in valid:
        Hidx = [2 * i + ((s >> i) & 1) for i in range(p)]
        Vidx = [2 * i + (1 - ((s >> i) & 1)) for i in range(p)]
        H = E[Hidx].tolist(); V = E[Vidx].tolist()
        mH = neighborhood_mask(H); mV = neighborhood_mask(V)
        Z = mH & mV
        ori_info.append((int(Z.sum()), s, H, V, Z))
    ori_info.sort(key=lambda t: t[0])
    print(f"|Z| min/median/max over valid = {ori_info[0][0]}/{ori_info[len(ori_info)//2][0]}/{ori_info[-1][0]}", flush=True)

    best = None
    tested = 0
    for zsize, s, H, V, Z in ori_info[:a.max_orient]:
        tested += 1
        Zarr = Z.reshape((Q,) * D).astype(np.float32)
        FZ = np.fft.fftn(Zarr)
        mH = neighborhood_mask(H)
        mV = neighborhood_mask(V)
        for name, fl in cand_codes:
            corr = np.fft.ifftn(ffts[name] * np.conj(FZ)).real
            ov = np.rint(corr).astype(np.int64).reshape(-1)
            minov = int(ov.min())
            # shifts achieving min overlap
            shifts = np.flatnonzero(ov == minov)
            for sh in shifts[:3]:
                sh = int(sh)
                # translate candidate flats by (cyclic) shift index: since flat index
                # is base-7 with wrap independent per coordinate, translation by
                # adding coordinate vectors is not flat addition; compute coords.
                cshift = np.array(np.unravel_index(sh, (Q,) * D), dtype=np.int64)
                fc = np.unravel_index(fl, (Q,) * D)
                nc = np.stack(fc, axis=1)
                nnc = (nc + cshift[None, :]) % Q
                Xf = (nnc * W).sum(axis=1).astype(np.int64)
                # ensure overlap with Z exactly minov
                assert int(Z[Xf].sum()) == minov
                if minov:
                    Xf = Xf[~Z[Xf]]
                Xf = np.unique(Xf)
                # X independent (translation of independent code) and disjoint Z
                sX = int(len(Xf))
                h = int(mH[Xf].sum()); v = int(mV[Xf].sum())
                assert h + v <= sX, (h, v, sX)
                o = sX - h - v
                prof = (367, p, sX, o, h, v)
                M = (367 - p) ** 2 + 2 * p * sX
                if best is None or M > best["M"]:
                    best = {"M": M, "profile": list(prof), "orientation_state": s,
                            "Z_size": int(zsize), "aux_code": name, "shift": cshift.tolist(),
                            "H": H, "V": V, "X": Xf.tolist(), "t_used": p}
                    print(f"new best M={M} profile={prof} aux={name} shift={cshift.tolist()} |Z|={zsize}", flush=True)
    out = {"code_private_census": {k: v for k, v in cen.items() if k != "points"},
           "pairs_used": [[int(r), int(q)] for r, q in pairs],
           "n_valid_orientations": len(valid), "orientations_tested": tested,
           "best": best}
    if best is not None:
        out["best_points_X"] = [list(map(int, np.unravel_index(int(x), (Q,) * D))) for x in best.pop("X")]
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1)
    print("BEST:", json.dumps({k: v for k, v in (best or {}).items() if k not in ("H", "V")}))


if __name__ == "__main__":
    main()
