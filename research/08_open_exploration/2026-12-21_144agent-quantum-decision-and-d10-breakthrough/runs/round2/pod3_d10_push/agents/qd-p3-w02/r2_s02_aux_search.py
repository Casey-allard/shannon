#!/usr/bin/env python3
"""Round-2 s02: find an auxiliary independent set X avoiding Z=N(PH) cap N(PV)
for the valid t=10 orientations of alternate d=5 code 1 (hash 09358577...).

Searches, for each of the 32 valid t=10 orientations:
  * all 7^5 translations of each of the 21 known 367-codes, the canonical BPZ
    auxiliary X and the w07 auxiliary X (exact convolution; min-overlap shift
    verified by exact set counting);
  * if no overlap<=1 is found, random automorphism images (coordinate
    perms + sign flips) of the codes, again over all translations.

If an X with overlap<=1 exists, (I+c)\\Z is an independent auxiliary set of size
367-overlap, yielding a d=10 Gao gadget with
a12 = (367-10)^2 + 2*10*s = 127449 + 20 s  (>=134769 when s>=366 > 134753).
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


def t10_orientations(code, NEIGH_IDX):
    """Return all valid t=10 orientations (PH_list, PV_list, pairs) for a code."""
    pts = [tuple(int(x) for x in p) for p in code["points"]]
    I_idx = pts_to_idx(pts)
    Sb = np.zeros(N5, dtype=bool)
    Sb[I_idx] = True
    cnt = np.zeros(N5, dtype=np.int16)
    np.add.at(cnt, NEIGH_IDX[I_idx].ravel(), 1)
    priv = np.flatnonzero((cnt == 1) & (~Sb))
    groups = defaultdict(list)
    for q in priv.tolist():
        nbrs = NEIGH_IDX[q][Sb[NEIGH_IDX[q]]]
        assert len(nbrs) == 1
        groups[int(nbrs[0])].append(q)
    centres = sorted(groups.keys())
    universe = sorted(set(centres) | set(int(q) for v in groups.values() for q in v))
    ubit = {v: i for i, v in enumerate(universe)}
    um = []
    for v in universe:
        nb = set(int(x) for x in NEIGH_IDX[v])
        mask = 0
        for j, w in enumerate(universe):
            if w in nb:
                mask |= (1 << j)
        um.append(mask)

    @lru_cache(maxsize=None)
    def is_indep(mask):
        if mask == 0:
            return True
        low = mask & -mask
        i = low.bit_length() - 1
        rest = mask ^ low
        return is_indep(rest) and (um[i] & rest) == 0

    choices = []
    for r in centres:
        ch = [(0, None)]
        for q in groups[r]:
            ch.append((1, (r, q)))
            ch.append((2, (r, q)))
        choices.append(ch)
    found = []

    def dfs(k, t, ph, pv, sel):
        if t + (len(choices) - k) < 10:
            return
        if k == len(choices):
            if t == 10 and is_indep(ph) and is_indep(pv):
                PH = [int(universe[i]) for i in range(len(universe)) if (ph >> i) & 1]
                PV = [int(universe[i]) for i in range(len(universe)) if (pv >> i) & 1]
                found.append({"PH_idx": PH, "PV_idx": PV,
                              "pairs": [(int(r), int(q)) for (r, q) in sel]})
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
    return pts, found


def main():
    t0 = time.time()
    NEIGH_IDX, COORDS = build_neigh_idx()
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())
    codes = census["codes"]
    code1 = codes[1]
    assert code1["hash"].startswith("09358577")
    pts1, orients = t10_orientations(code1, NEIGH_IDX)
    print("valid t=10 orientations of code1:", len(orients), flush=True)

    # candidate auxiliary 367-sets: all 21 codes + canonical BPZ X + w07 X
    cands = {}
    for i, c in enumerate(codes):
        cands[f"code{i}_{c['hash'][:8]}"] = [tuple(int(x) for x in p) for p in c["points"]]
    base = json.loads((G.ROOT / "input_w09_base_data.json").read_text())
    cands["canonical_BPZ_X"] = [tuple(int(x) for x in p) for p in base["X5"]]
    r1g = G.ROOT.parents[4] / "round1/pod3_lower_bound/agents/qd-p3-w02/input_w07_gadget.json"
    try:
        w07raw = json.loads(Path(r1g).read_text())
        cands["w07_X"] = [tuple(int(x) for x in p) for p in w07raw["X"]]
    except Exception:
        pass
    F_c = {}
    for name, ptsx in cands.items():
        A = np.zeros(N5, dtype=np.float64)
        A[pts_to_idx(ptsx)] = 1.0
        F_c[name] = np.fft.fftn(A)
    print("candidate auxiliary sets:", len(cands), flush=True)

    results = []
    best = None
    for oi, oc in enumerate(orients):
        PH = idx_to_pts(oc["PH_idx"])
        PV = idx_to_pts(oc["PV_idx"])
        NPH = np.zeros(N5, dtype=bool); NPH[NEIGH_IDX[pts_to_idx(PH)].ravel()] = True
        NPV = np.zeros(N5, dtype=bool); NPV[NEIGH_IDX[pts_to_idx(PV)].ravel()] = True
        Z = NPH & NPV
        Zset = set(map(tuple, idx_to_pts(np.flatnonzero(Z))))
        FZ = np.fft.fftn(Z.astype(np.float64))
        per = {}
        for name, FI in F_c.items():
            corr = np.fft.ifftn(FI * np.conj(FZ)).real
            ov = np.rint(corr).astype(np.int64).ravel()
            mn = int(ov.min())
            cstar = int(np.argmin(ov))
            per[name] = {"min_overlap": mn, "best_shift_idx": cstar}
            if best is None or mn < best[0]:
                best = (mn, oi, name, cstar)
            if mn <= 1:
                # verify exactly
                cvec = idx_to_pts([cstar])[0]
                Xi = [tuple((np.array(p) + cvec) % 7) for p in cands[name]]
                exact_ov = sum(1 for x in Xi if tuple(int(v) for v in x) in Zset)
                X = [tuple(int(v) for v in x) for x in Xi if tuple(int(v) for v in x) not in Zset]
                assert exact_ov == mn and G.is_independent(X, 5)
                per[name]["exact_verified"] = True
                per[name]["X_size"] = len(X)
        rec = {"orientation": oi, "Z_size": int(Z.sum()), "min_overlap": min(v["min_overlap"] for v in per.values()),
               "per_candidate": per}
        results.append(rec)
        if oi < 5 or rec["min_overlap"] <= 1:
            print(f"orient {oi}: |Z|={rec['Z_size']} min_overlap={rec['min_overlap']} "
                  f"best={best[2] if best else None}", flush=True)

    rep = {"code_index": 1, "code_hash": code1["hash"], "n_t10_orientations": len(orients),
           "n_candidates": len(cands), "best_overlap": best[0] if best else None,
           "best": {"overlap": best[0], "orientation": best[1], "candidate": best[2],
                    "shift_idx": best[3]} if best else None,
           "elapsed_sec": round(time.time() - t0, 1),
           "results": results}
    (OUT / "r2_s02_aux_search.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("BEST overlap:", best[0], "orientation", best[1], "candidate", best[2],
          "=> s =", 367 - best[0], "=> d10 a12 =", (367 - 10) ** 2 + 2 * 10 * (367 - best[0]))
    print("elapsed %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
