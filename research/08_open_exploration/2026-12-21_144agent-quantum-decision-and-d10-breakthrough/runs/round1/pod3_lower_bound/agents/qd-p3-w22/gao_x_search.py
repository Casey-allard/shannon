#!/usr/bin/env python3
"""Search all affine automorphism images X = g(I)+t (g in D14 wr S4, 921984 maps)
as auxiliary Gao sets for the d=4 M=108 gadget, for every valid partial
selection/orientation of its six private pairs.  Goal: find full-size s=108
auxiliary sets X disjoint from Z = N(P_H) cap N(P_V) for high t.

Only the 372 states with t>=3 need searching: for t<=2 the translate scan in
d4_analysis.py already found full-size s=108 auxiliaries.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u gao_x_search.py
"""
from __future__ import annotations

import itertools
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np

import z7lib

AGENT_DIR = Path(__file__).resolve().parent
D = 4
OFFS = z7lib.offsets(D)
FLAT = (7,) * D
NFLAT = 7 ** D


def is_indep_small(ps):
    ps = list(ps)
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            if z7lib.confusable(ps[i], ps[j]):
                return False
    return True


def main():
    I = z7lib.load_points(AGENT_DIR / "d4_M108_seed.txt", D)
    pairs, _, _ = z7lib.private_pairs(I, D)
    R_pts = [r for r, q in pairs]
    Q_pts = [q for r, q in pairs]
    assert len(R_pts) == 6
    perms = list(itertools.permutations(range(D)))
    signs_list = list(itertools.product((1, 6), repeat=D))
    linear_maps = [(perm, signs) for perm in perms for signs in signs_list]
    assert len(linear_maps) == 384

    def apply_linear(pts, perm, signs):
        arr = np.asarray(pts, dtype=np.int64)
        out = np.empty_like(arr)
        for j in range(D):
            out[:, j] = (signs[j] * arr[:, perm[j]]) % 7
        return out

    ts_all = np.array(list(itertools.product(range(7), repeat=D)), dtype=np.int64)

    def flat_idx(arr):
        # arr shape (...,4) -> flat C-order index
        return np.ravel_multi_index(tuple(arr[..., k] for k in range(D)), FLAT)

    # enumerate valid states with t>=3
    states = []
    for state in itertools.product((0, 1, 2), repeat=6):
        sel = [i for i in range(6) if state[i] > 0]
        if len(sel) < 3:
            continue
        PH = [R_pts[i] if state[i] == 1 else Q_pts[i] for i in sel]
        PV = [Q_pts[i] if state[i] == 1 else R_pts[i] for i in sel]
        if is_indep_small(PH) and is_indep_small(PV):
            states.append((state, sel, PH, PV))
    print("states with t>=3:", len(states), flush=True)

    t0 = time.time()
    records = []
    full_by_t = Counter()
    best_full_by_t = {}
    for si, (state, sel, PH, PV) in enumerate(states):
        tt = len(sel)
        NPHf = np.zeros(NFLAT, dtype=bool)
        NPVf = np.zeros(NFLAT, dtype=bool)
        for p in PH:
            for e in OFFS:
                q = tuple((p[i] + int(e[i])) % 7 for i in range(D))
                NPHf[np.ravel_multi_index(q, FLAT)] = True
        for p in PV:
            for e in OFFS:
                q = tuple((p[i] + int(e[i])) % 7 for i in range(D))
                NPVf[np.ravel_multi_index(q, FLAT)] = True
        Zf = NPHf & NPVf
        zidx = np.flatnonzero(Zf)
        Z_arr = np.stack(np.unravel_index(zidx, FLAT), axis=1)  # (nz,4)
        found = None
        g_tried = 0
        for (perm, signs) in linear_maps:
            gI = apply_linear(I, perm, signs)  # (108,4)
            # forbidden translations: t = z - p (mod 7)
            diff = (Z_arr[:, None, :] - gI[None, :, :]) % 7  # (nz,108,4)
            tidx = flat_idx(diff).reshape(-1)
            forb = np.zeros(NFLAT, dtype=bool)
            forb[tidx] = True
            allowed = np.flatnonzero(~forb)
            g_tried += 1
            if allowed.size:
                X = (gI[None, :, :] + ts_all[allowed][:, None, :]) % 7  # (na,108,4)
                xf = flat_idx(X)
                assert not Zf[xf].any()
                h = NPHf[xf].sum(axis=1).astype(np.int64)
                v = NPVf[xf].sum(axis=1).astype(np.int64)
                o = 108 - h - v
                assert np.all(o >= 0)
                keys = list(zip(o.tolist(), np.minimum(h, v).tolist(), np.maximum(h, v).tolist()))
                bi = max(range(len(keys)), key=lambda i: keys[i])
                prof = (108, tt, 108, int(o[bi]), int(h[bi]), int(v[bi]))
                if found is None or tuple(prof) > tuple(found["profile"]):
                    found = {
                        "profile": list(prof),
                        "perm": list(perm), "signs": list(signs),
                        "t": [int(x) for x in ts_all[allowed[bi]]],
                        "translation_choices_allowed": int(allowed.size),
                    }
                # one g with a full-size X is enough for existence; keep best over
                # the allowed translations of this g, then stop.
                break
        rec = {"state": list(state), "selected": sel, "t": tt,
               "full_s108_affine": found is not None,
               "linear_maps_tried": g_tried}
        if found is not None:
            rec.update(found)
            full_by_t[tt] += 1
            if tt not in best_full_by_t or tuple(found["profile"]) > tuple(best_full_by_t[tt]["profile"]):
                best_full_by_t[tt] = rec
        records.append(rec)
        if (si + 1) % 25 == 0:
            print(f"  {si+1}/{len(states)} states, elapsed {time.time()-t0:.1f}s, full_by_t={dict(full_by_t)}",
                  flush=True)

    out = {
        "method": "search all affine automorphism images X=g(I)+t, g in Aut(C7^4)=D14 wr S4 (384 linear x 2401 translations), for every valid Gao state with t>=3",
        "states_t_ge_3": len(states),
        "full_s108_states_by_t": {str(k): v for k, v in sorted(full_by_t.items())},
        "best_full_profile_by_t": {str(k): v for k, v in sorted(best_full_by_t.items())},
        "records": records,
        "seconds": round(time.time() - t0, 2),
    }
    (AGENT_DIR / "gao_x_search_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print("full_s108_states_by_t:", dict(sorted(full_by_t.items())))
    for k, v in sorted(best_full_by_t.items()):
        print("best full profile t=", k, v["profile"], "perm", v["perm"], "signs", v["signs"], "t", v["t"])
    print("seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
