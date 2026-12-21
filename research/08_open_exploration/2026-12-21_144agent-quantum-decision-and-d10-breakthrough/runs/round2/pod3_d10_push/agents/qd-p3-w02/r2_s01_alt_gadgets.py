#!/usr/bin/env python3
"""Round-2 s01: exhaustive gadget-orientation analysis of the 21 alternate
d=5 M=367 codes (from round-1 prior_codes_census.json, read-only input copy).

For every code:
  * exact re-verification of independence and private-neighbour census via
    exact integer closed-neighbourhood (NEIGH_IDX) indexing;
  * group private neighbours by centre (endpoint-disjoint selection allows at
    most one private neighbour per centre);
  * exhaustively enumerate all partial selections x orientations
    (skip / PH gets centre or private neighbour), checking independence of
    P^H and P^V;
  * report maximum valid t = #selected private pairs, valid counts by t,
    and example configurations (with |Z| = |N(PH) cap N(PV)|).
"""
import sys
import json
import itertools
import time
from functools import lru_cache
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G

OUT = G.ROOT / "out"
N5 = 7 ** 5


def build_neigh_idx():
    coords = np.zeros((N5, 5), dtype=np.int64)
    v = np.arange(N5, dtype=np.int64)
    for c in range(4, -1, -1):
        coords[:, c] = v % 7
        v //= 7
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    idx = np.zeros((N5, 243), dtype=np.int32)
    for i, off in enumerate(offs):
        sh = (coords + off) % 7
        col = np.zeros(N5, dtype=np.int64)
        for c in range(5):
            col = col * 7 + sh[:, c]
        idx[:, i] = col
    return idx, coords


def pts_to_idx(pts):
    idx = np.zeros(len(pts), dtype=np.int64)
    for c in range(5):
        idx = idx * 7 + np.array([int(p[c]) for p in pts], dtype=np.int64)
    return idx


def idx_to_pts(idx):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.zeros((len(idx), 5), dtype=np.int64)
    v = idx.copy()
    for c in range(4, -1, -1):
        out[:, c] = v % 7
        v //= 7
    return out


def main():
    t0 = time.time()
    NEIGH_IDX, COORDS = build_neigh_idx()
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())
    codes = census["codes"]
    print("loaded", len(codes), "alternate 367-codes")

    rep = {"n_codes": len(codes), "codes": []}
    for ci, c in enumerate(codes):
        pts = [tuple(int(x) for x in p) for p in c["points"]]
        assert len(pts) == len(set(pts)) == 367
        I_idx = pts_to_idx(pts)
        # exact independence
        Sb = np.zeros(N5, dtype=bool)
        Sb[I_idx] = True
        # every point's closed neighborhood intersects I exactly at itself
        assert np.all(np.sum(Sb[NEIGH_IDX[I_idx]], axis=1) == 1)
        # exact private-neighbour census: count of I in closed neighborhood
        cnt = np.zeros(N5, dtype=np.int16)
        np.add.at(cnt, NEIGH_IDX[I_idx].ravel(), 1)
        priv = np.flatnonzero((cnt == 1) & (~Sb))
        # group by centre
        groups = defaultdict(list)
        for q in priv.tolist():
            nbrs = NEIGH_IDX[q][Sb[NEIGH_IDX[q]]]
            assert len(nbrs) == 1
            r = int(nbrs[0])
            groups[r].append(q)
        assert sum(len(v) for v in groups.values()) == len(priv)
        assert len(priv) == c["t_private_pairs"], (ci, len(priv), c["t_private_pairs"])
        centres = sorted(groups.keys())
        # universe of possible endpoints
        universe = sorted(set(centres) | set(int(q) for v in groups.values() for q in v))
        ubit = {v: i for i, v in enumerate(universe)}
        # conflict mask within universe (closed neighborhood includes self)
        um = np.zeros(len(universe), dtype=np.int64)
        for i, v in enumerate(universe):
            nb = set(int(x) for x in NEIGH_IDX[v])
            mask = 0
            for j, w in enumerate(universe):
                if w in nb:
                    mask |= (1 << j)
            um[i] = mask

        @lru_cache(maxsize=None)
        def is_indep(mask):
            if mask == 0:
                return True
            low = mask & -mask
            i = low.bit_length() - 1
            rest = mask ^ low
            return is_indep(rest) and (um[i] & rest) == 0

        # choices per centre: (state 0 = skip) or (dir=1: r in PH,q in PV; dir=2: q in PH,r in PV)
        choices = []
        for r in centres:
            ch = [(0, None)]
            for q in groups[r]:
                ch.append((1, (r, q)))
                ch.append((2, (r, q)))
            choices.append(ch)

        valid_by_t = defaultdict(int)
        valid_total = 0
        max_t = 0
        examples = []
        # DFS to build masks
        def dfs(k, t, ph, pv, sel):
            nonlocal valid_total, max_t, examples
            if k == len(choices):
                if t > 0 and is_indep(ph) and is_indep(pv):
                    valid_total += 1
                    valid_by_t[t] += 1
                    if t > max_t:
                        max_t = t
                        examples = []
                    if t == max_t and len(examples) < 12:
                        examples.append({
                            "t": t,
                            "pairs_selected": [(list(map(int, idx_to_pts([r])[0])), list(map(int, idx_to_pts([q])[0]))) for (r, q) in sel],
                            "PH": [list(map(int, idx_to_pts([universe[i]])[0])) for i in range(len(universe)) if (ph >> i) & 1],
                            "PV": [list(map(int, idx_to_pts([universe[i]])[0])) for i in range(len(universe)) if (pv >> i) & 1],
                            "PH_mask": int(ph), "PV_mask": int(pv),
                        })
                return
            for state, pair in choices[k]:
                if state == 0:
                    dfs(k + 1, t, ph, pv, sel)
                else:
                    r, q = pair
                    if state == 1:
                        dfs(k + 1, t + 1, ph | (1 << ubit[r]), pv | (1 << ubit[q]), sel + [(r, q)])
                    else:
                        dfs(k + 1, t + 1, ph | (1 << ubit[q]), pv | (1 << ubit[r]), sel + [(r, q)])

        dfs(0, 0, 0, 0, [])
        rng = np.random.default_rng(1)
        rec = {
            "index": ci, "hash": c["hash"], "M": 367,
            "private_neighbours": len(priv), "n_centres": len(centres),
            "centre_multiplicities": sorted([len(groups[r]) for r in centres], reverse=True),
            "max_valid_t": int(max_t),
            "n_valid_orientations": int(valid_total),
            "valid_by_t": {str(k): int(v) for k, v in sorted(valid_by_t.items())},
            "examples_at_max_t": examples,
            "universe_size": len(universe),
        }
        # |Z| for first example
        if examples:
            PH = [tuple(x) for x in examples[0]["PH"]]
            PV = [tuple(x) for x in examples[0]["PV"]]
            NPH = np.zeros(N5, dtype=bool); NPH[NEIGH_IDX[pts_to_idx(PH)].ravel()] = True
            NPV = np.zeros(N5, dtype=bool); NPV[NEIGH_IDX[pts_to_idx(PV)].ravel()] = True
            Z = NPH & NPV
            rec["Z_size_example0"] = int(Z.sum())
        rep["codes"].append(rec)
        print(f"code {ci:2d} hash {c['hash'][:8]} priv={len(priv)} centres={len(centres)} "
              f"max_valid_t={max_t} n_valid={valid_total} Z0={rec.get('Z_size_example0')}", flush=True)

    best = max(rep["codes"], key=lambda r: r["max_valid_t"])
    rep["best_code_index"] = best["index"]
    rep["best_max_valid_t"] = best["max_valid_t"]
    # binary Gao size for pairs (a=367,s=367 => 367^2+t1*t2)
    t1, t2 = best["max_valid_t"], best["max_valid_t"]
    rep["best_symmetric_d10_if_s367"] = 367 * 367 + t1 * t2
    print("BEST max valid t:", best["max_valid_t"], "code", best["index"],
          "-> d10 367^2+t^2 =", 367 * 367 + t1 * t2)
    (OUT / "r2_s01_alt_gadgets.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("elapsed %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
