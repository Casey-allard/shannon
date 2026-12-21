#!/usr/bin/env python3
"""Exact Gao-gadget subset search for a d=5 M=367 code.

Given private pairs (r_i,q_i) (one per distinct centre), enumerate all
orientations of all p pairs, compute the conflict graph on pairs (an edge if
the two chosen H endpoints conflict or the two chosen V endpoints conflict),
find independent subsets (= valid complementary transversals P^H,P^V).
For candidate orientations/subsets evaluate auxiliary X via translations of
the code itself and of the 21 known prior d5 codes; report best exact profile
(a=367,t,s,o,h,v) and symmetric Gao product M=(367-t)^2+2*t*s.
"""
from __future__ import annotations

import argparse, itertools, json, sys, time
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from d5_census import load_points, census, flat_of, N, Q, D, W  # noqa: E402
from tsa import NIDX  # noqa: E402


def neighborhood_mask(flats):
    m = np.zeros(N, dtype=bool)
    for p in flats:
        m[NIDX[int(p)]] = True
    return m


def indicator(flats):
    m = np.zeros(N, dtype=np.float32)
    m[np.asarray(flats, dtype=np.int64)] = 1.0
    return m.reshape((Q,) * D)


def mis_all(adj, n, max_sets=64):
    """All maximum independent sets (as bitmasks) of n-vertex graph."""
    best = [0]
    out = []

    def dfs(cand, chosen):
        if cand == 0:
            sz = chosen.bit_count()
            if sz > best[0]:
                best[0] = sz; out.clear(); out.append(chosen)
            elif sz == best[0] and len(out) < max_sets:
                out.append(chosen)
            return
        if chosen.bit_count() + cand.bit_count() < best[0]:
            return
        # branch on lowest vertex
        v = (cand & -cand).bit_length() - 1
        # include v
        dfs(cand & ~adj[v] & ~(1 << v), chosen | (1 << v))
        # exclude v
        dfs(cand & ~(1 << v), chosen)

    dfs((1 << n) - 1, 0)
    return best[0], out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--points-json", required=True)
    ap.add_argument("--census-json", default="data/prior_codes_census_readonly_snapshot.json")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-k", type=int, default=8)
    ap.add_argument("--max-orient-eval", type=int, default=400,
                    help="max (orientation,subset) candidates to evaluate auxiliary X for")
    ap.add_argument("--no-extra-codes", action="store_true")
    ap.add_argument("--alt-double", action="store_true", help="use the other private q for centres with >1")
    a = ap.parse_args()

    pts = load_points(a.points_json)
    cen = census(pts)
    by_centre = {}
    for r, q in cen["private_pairs"]:
        by_centre.setdefault(int(r), []).append(int(q))
    centres = sorted(by_centre)
    pairs = [(r, by_centre[r][-1] if a.alt_double else by_centre[r][0]) for r in centres]
    p = len(pairs)
    print(f"t={cen['t']} distinct_centres={p}", flush=True)
    E = np.array([x for r, q in pairs for x in (r, q)], dtype=np.int64)
    Ec = np.stack(np.unravel_index(E, (Q,) * D), axis=1).astype(np.int64)
    C = np.zeros((2 * p, 2 * p), dtype=bool)
    for i in range(2 * p):
        dd = np.abs(Ec - Ec[i]); dd = np.minimum(dd, Q - dd)
        C[i] = dd.max(axis=1) <= 1; C[i, i] = False

    # auxiliary candidate codes
    cand_names = ["self"]
    cand_flats = [np.asarray(flat_of(pts), dtype=np.int64)]
    if not a.no_extra_codes:
        with open(a.census_json) as f:
            cj = json.load(f)
        for c in cj["codes"]:
            fl = np.asarray(flat_of(c["points"]), dtype=np.int64)
            if len(fl) == 367:
                cand_names.append("prior_" + c["hash"][:12])
                cand_flats.append(fl)
    ffts = [np.fft.fftn(indicator(fl)).astype(np.complex128) for fl in cand_flats]
    print(f"aux candidate codes: {len(cand_names)}", flush=True)

    t0 = time.time()
    # For each orientation, get maximum independent subset(s) of the conflict graph
    # collect candidates with k>=min_k, sorted by k desc then Z asc later.
    cands = []  # (k, state, subset_mask, nconf)
    maxk_overall = 0
    n_orients = 1 << p
    for s in range(n_orients):
        Hidx = [2 * i + ((s >> i) & 1) for i in range(p)]
        Vidx = [2 * i + (1 - ((s >> i) & 1)) for i in range(p)]
        adj = [0] * p
        for i in range(p):
            Hi = Hidx[i]; Vi = Vidx[i]
            for j in range(i + 1, p):
                if C[Hi][Hidx[j]] or C[Vi][Vidx[j]]:
                    adj[i] |= (1 << j); adj[j] |= (1 << i)
        k, sets = mis_all(adj, p)
        if k > maxk_overall:
            maxk_overall = k
            print(f"  new max valid subset k={k} at state {s} ({time.time()-t0:.1f}s)", flush=True)
        if k >= a.min_k:
            for sub in sets:
                cands.append((k, s, sub))
    print(f"orientations={n_orients} max_valid_subset_k={maxk_overall} candidates(k>={a.min_k})={len(cands)} prep={time.time()-t0:.1f}s", flush=True)
    cands.sort(key=lambda x: -x[0])
    best = None
    evaluated = 0
    seen_keys = set()
    for k, s, sub in cands:
        if evaluated >= a.max_orient_eval:
            break
        key = (s, sub)
        if key in seen_keys:
            continue
        seen_keys.add(key)
        sub_idx = [i for i in range(p) if (sub >> i) & 1]
        H = [int(E[2 * i + ((s >> i) & 1)]) for i in sub_idx]
        V = [int(E[2 * i + (1 - ((s >> i) & 1))]) for i in sub_idx]
        mH = neighborhood_mask(H); mV = neighborhood_mask(V)
        Z = mH & mV
        FZ = np.fft.fftn(Z.reshape((Q,) * D).astype(np.float32))
        evaluated += 1
        for name, FF in zip(cand_names, ffts):
            corr = np.fft.ifftn(FF * np.conj(FZ)).real
            ov = np.rint(corr).astype(np.int64).reshape(-1)
            minov = int(ov.min())
            shifts = np.flatnonzero(ov == minov)
            for sh in shifts[:2]:
                cshift = np.array(np.unravel_index(int(sh), (Q,) * D), dtype=np.int64)
                fl = cand_flats[cand_names.index(name)]
                nc = np.stack(np.unravel_index(fl, (Q,) * D), axis=1) + cshift[None, :]
                Xf = (((nc % Q) * W).sum(axis=1)).astype(np.int64)
                Xf = np.unique(Xf[~Z[Xf]])
                sX = int(len(Xf)); h = int(mH[Xf].sum()); v = int(mV[Xf].sum())
                if h + v > sX:
                    continue
                o = sX - h - v
                prof = [367, k, sX, o, h, v]
                M = (367 - k) ** 2 + 2 * k * sX
                if best is None or M > best["M"]:
                    best = {"M": M, "profile": prof, "k": k, "state": s,
                            "subset_bitmask": int(sub), "Z_size": int(Z.sum()),
                            "aux_code": name, "shift": cshift.tolist(),
                            "H": H, "V": V, "X": Xf.tolist()}
                    print(f"  best M={M} profile={prof} aux={name} |Z|={int(Z.sum())}", flush=True)
    out = {"t_private": cen["t"], "distinct_centres": p,
           "pairs_used": [[int(r), int(q)] for r, q in pairs],
           "max_valid_subset_k": maxk_overall,
           "n_candidates_ge_min_k": len(cands), "evaluated": evaluated,
           "aux_candidates": cand_names, "best": best}
    if best is not None:
        best_save = dict(best)
        out["best"] = best_save
        out["best_points_X"] = [list(map(int, np.unravel_index(int(x), (Q,) * D))) for x in best["X"]]
        out["best_points_H"] = [list(map(int, np.unravel_index(int(x), (Q,) * D))) for x in best["H"]]
        out["best_points_V"] = [list(map(int, np.unravel_index(int(x), (Q,) * D))) for x in best["V"]]
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1)
    print("DONE best:", None if best is None else {k: best[k] for k in ("M", "profile", "k", "state", "aux_code", "shift", "Z_size")})


if __name__ == "__main__":
    main()
