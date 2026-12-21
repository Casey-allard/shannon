#!/usr/bin/env python3
"""Part (d) step 1: auxiliary X not restricted to a translate of the gadget's
own base code.  For every valid high-t orientation (t >= TMIN) of the d=5
M=367 codes found in the read-only prior campaign, test X = B + c for ALL
translations c in Z7^5 of EVERY other known 367-code B in the library
(21 distinct exact-verified d=5 M=367 independent sets).

For an orientation with transversals P_H, P_V (from t selected private pairs)
and Z = N(P_H) cap N(P_V), an independent X satisfies the Gao gadget
condition iff X cap Z = empty.  With |X|=367, the binary Gao product gives
M = (367-t)^2 + 2*t*367 = 367^2 + t^2.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error cross_code_aux_search.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
D = 5
N = 7 ** D
SHAPE = (7,) * D
AXES = tuple(range(D))
OFFS5 = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=D)]
TMIN = 9


def flat(p):
    i = 0
    for x in p:
        i = i * 7 + x
    return i


def unflat(i):
    out = [0] * D
    for k in range(D - 1, -1, -1):
        out[k] = i % 7
        i //= 7
    return tuple(out)


def confusable(a, b):
    return all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(D))


def Nset(ps):
    out = set()
    for p in ps:
        for e in OFFS5:
            out.add(tuple((p[k] + e[k]) % 7 for k in range(D)))
    return out


def enumerate_valid_states(pairs, tmin):
    t = len(pairs)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    get = [{0: None, 1: (R[i], Q[i]), 2: (Q[i], R[i])} for i in range(t)]
    compat = [[None] * t for _ in range(t)]
    for i in range(t):
        for j in range(i + 1, t):
            m = {}
            for a in (0, 1, 2):
                for b in (0, 1, 2):
                    if a == 0 or b == 0:
                        m[(a, b)] = True
                        continue
                    phi, pvi = get[i][a]
                    phj, pvj = get[j][b]
                    m[(a, b)] = (not confusable(phi, phj)) and (not confusable(pvi, pvj))
            compat[i][j] = m
    out = []
    state = [0] * t

    def rec(i, picked):
        if i == t:
            if picked >= tmin:
                out.append((tuple(state), picked))
            return
        for a in (0, 1, 2):
            ok = True
            for j in range(i):
                if not compat[j][i][(state[j], a)]:
                    ok = False
                    break
            if ok:
                state[i] = a
                rec(i + 1, picked + (1 if a else 0))

    rec(0, 0)
    return out


def ph_pv(state, pairs):
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    PH = []
    PV = []
    for i, a in enumerate(state):
        if a == 0:
            continue
        if a == 1:
            PH.append(R[i]); PV.append(Q[i])
        else:
            PH.append(Q[i]); PV.append(R[i])
    return PH, PV


def main():
    census = json.loads((AGENT_DIR / "prior_codes_census.json").read_text())
    codes = census["codes"]
    code_by_hash = {c["hash"]: c for c in codes}
    # Precompute FFTs of every candidate auxiliary code
    aux = []
    for c in codes:
        arr = np.zeros(SHAPE, dtype=np.float64)
        for p in c["points"]:
            arr[tuple(p)] = 1.0
        aux.append({
            "hash": c["hash"], "t_priv": c["t_private_pairs"],
            "F": np.fft.rfftn(arr), "points": [tuple(p) for p in c["points"]],
        })

    # Target high-t orientations across all codes (only code(s) with t>=TMIN)
    results = []
    t0all = time.time()
    best = None
    for code in codes:
        pairs = [(tuple(r), tuple(q)) for r, q in code["private_pairs"]]
        states = enumerate_valid_states(pairs, TMIN)
        if not states:
            continue
        I = [tuple(p) for p in code["points"]]
        print(f"code {code['hash'][:12]} t_priv={code['t_private_pairs']}: {len(states)} orientations with t>={TMIN}", flush=True)
        for si, (state, t) in enumerate(states):
            PH, PV = ph_pv(state, pairs)
            nph = Nset(PH)
            npv = Nset(PV)
            Z = nph & npv
            gZ = np.zeros(SHAPE, dtype=np.float64)
            for p in Z:
                gZ[p] = 1.0
            FZ = np.fft.rfftn(gZ)
            hits = []
            best_min = (999, None, None)
            for ai, A in enumerate(aux):
                r = np.rint(np.fft.irfftn(np.conj(A["F"]) * FZ, s=SHAPE, axes=AXES)).astype(np.int64)
                mn = int(r.min())
                if mn < best_min[0]:
                    bf = int(np.flatnonzero(r.reshape(-1) == mn)[0])
                    best_min = (mn, ai, unflat(bf))
                if mn == 0:
                    flat_r = r.reshape(-1)
                    for bf in np.flatnonzero(flat_r == 0).tolist():
                        hits.append((ai, unflat(bf)))
            rec = {
                "gadget_code": code["hash"],
                "state": list(state), "t": t,
                "Z_size": len(Z),
                "best_overlap": best_min[0],
                "best_aux_code": aux[best_min[1]]["hash"] if best_min[1] is not None else None,
                "best_aux_t_priv": aux[best_min[1]]["t_priv"] if best_min[1] is not None else None,
                "best_shift": list(best_min[2]) if best_min[2] is not None else None,
                "zero_hit_count": len(hits),
                "zero_hits": [
                    {"aux_code": aux[ai]["hash"], "aux_t_priv": aux[ai]["t_priv"], "shift": list(c)}
                    for ai, c in hits[:20]
                ],
            }
            if hits:
                # compute exact profile for first few hits and keep all verified details
                verified = []
                Zt = Z
                for ai, c in hits[:10]:
                    B = aux[ai]["points"]
                    X = {tuple((p[k] + c[k]) % 7 for k in range(D)) for p in B}
                    assert len(X) == 367
                    assert X.isdisjoint(Zt)
                    # independence already known for B; translation invariant
                    h = len(X & nph)
                    v = len(X & npv)
                    verified.append({
                        "aux_code": aux[ai]["hash"], "shift": list(c),
                        "r": 0, "h": h, "v": v,
                        "profile": [367, t, 367, 367 - h - v, h, v],
                    })
                rec["verified_hits"] = verified
                M = 367 ** 2 + t ** 2
                rec["M_self_with_this_aux"] = M
                if best is None or M > best["M"]:
                    best = {
                        "M": M, "t": t, "gadget_code": code["hash"],
                        "state": list(state), "aux": verified[0], "Z_size": len(Z),
                    }
                print(f"  HIT orient {si}: t={t} Z={len(Z)} hits={len(hits)} M={M} "
                      f"aux={verified[0]['aux_code'][:10]} c={verified[0]['shift']} h={verified[0]['h']} v={verified[0]['v']}", flush=True)
            else:
                if best_min[0] <= 3:
                    print(f"  near orient {si}: t={t} Z={len(Z)} best_overlap={best_min[0]} aux={aux[best_min[1]]['hash'][:10]} c={best_min[2]}", flush=True)
            results.append(rec)
            if (si + 1) % 20 == 0:
                print(f"   progress {si+1}/{len(states)} elapsed {time.time()-t0all:.1f}s", flush=True)

    out = {
        "TMIN": TMIN,
        "target_code_hashes": sorted({r["gadget_code"] for r in results}),
        "aux_codes_count": len(aux),
        "orientations_tested": len(results),
        "zero_hit_orientations": sum(1 for r in results if r["zero_hit_count"] > 0),
        "best": best,
        "results": results,
        "seconds": round(time.time() - t0all, 1),
    }
    (AGENT_DIR / "cross_code_aux_t9plus.json").write_text(json.dumps(out, indent=1) + "\n")
    print("BEST:", json.dumps(best, indent=1))
    print("seconds", out["seconds"])


if __name__ == "__main__":
    main()
