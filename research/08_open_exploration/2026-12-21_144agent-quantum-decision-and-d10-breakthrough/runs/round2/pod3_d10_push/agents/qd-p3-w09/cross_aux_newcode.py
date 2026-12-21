#!/usr/bin/env python3
"""For a newly found d=5 M=367 code, enumerate valid Gao orientations with
picked-pair count >= TMIN, compute Z=N(PH) cap N(PV), and screen X = B+c for
all translations of every known 367-code (21 round-1 prior codes + this code
itself + optional extra code files).  Records min overlaps and all zero hits.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error cross_aux_newcode.py <code.json> [tmin]
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
R1_CENSUS = CAMPAIGN_ROOT / "runs/round1/pod3_lower_bound/agents/qd-p3-w09/prior_codes_census.json"
D = 5
N = 7 ** D
SHAPE = (7,) * D
AXES = tuple(range(D))
OFFS5 = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=D)]


def confusable(a, b):
    return all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(D))


def Nset(ps):
    out = set()
    for p in ps:
        for e in OFFS5:
            out.add(tuple((int(p[k]) + e[k]) % 7 for k in range(D)))
    return out


def enumerate_valid_states_tmin(pairs, tmin):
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
        if picked + (t - i) < tmin:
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
    code_path = Path(sys.argv[1])
    tmin = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    code = json.loads(code_path.read_text())
    I = [tuple(int(x) for x in p) for p in code["points"]]
    pairs = [(tuple(r), tuple(q)) for r, q in code["private_pairs"]]
    assert len(I) == len(set(I)) == 367
    # aux code library: prior 21 codes + this new code
    census = json.loads(R1_CENSUS.read_text())
    aux_sources = [(c["hash"], [tuple(p) for p in c["points"]], c["t_private_pairs"]) for c in census["codes"]]
    aux_sources.append((code.get("hash", code_path.stem), I, len(pairs)))
    aux = []
    for h, pts, tp in aux_sources:
        arr = np.zeros(SHAPE, dtype=np.float64)
        for p in pts:
            arr[p] = 1.0
        aux.append({"hash": h, "t_priv": tp, "F": np.fft.rfftn(arr), "points": pts})

    states = enumerate_valid_states_tmin(pairs, tmin)
    print("orientations with t>=", tmin, ":", len(states), flush=True)
    results = []
    best = None
    hits_all = []
    t0 = time.time()
    for si, (state, t) in enumerate(states):
        PH, PV = ph_pv(state, pairs)
        nph = Nset(PH)
        npv = Nset(PV)
        Z = nph & npv
        gZ = np.zeros(SHAPE, dtype=np.float64)
        for p in Z:
            gZ[p] = 1.0
        FZ = np.fft.rfftn(gZ)
        best_min = (999, None, None)
        hits = []
        for ai, A in enumerate(aux):
            r = np.rint(np.fft.irfftn(np.conj(A["F"]) * FZ, s=SHAPE, axes=AXES)).astype(np.int64)
            mn = int(r.min())
            if mn < best_min[0]:
                bf = int(np.flatnonzero(r.reshape(-1) == mn)[0])
                c = (bf // 7 ** (D - 1), (bf // 7 ** (D - 2)) % 7, (bf // 7 ** (D - 3)) % 7,
                     (bf // 7) % 7, bf % 7)
                best_min = (mn, ai, c)
            if mn == 0:
                for bf in np.flatnonzero(r.reshape(-1) == 0).tolist():
                    c = (bf // 7 ** (D - 1), (bf // 7 ** (D - 2)) % 7, (bf // 7 ** (D - 3)) % 7,
                         (bf // 7) % 7, bf % 7)
                    hits.append((ai, c))
        rec = {
            "orientation_index": si, "state": list(state), "t": t, "Z_size": len(Z),
            "best_overlap": best_min[0],
            "best_aux_hash": aux[best_min[1]]["hash"],
            "best_aux_t_priv": aux[best_min[1]]["t_priv"],
            "best_shift": list(best_min[2]),
            "zero_hit_count": len(hits),
            "zero_hits": [{"aux_hash": aux[ai]["hash"], "aux_t_priv": aux[ai]["t_priv"],
                           "shift": list(c)} for ai, c in hits[:20]],
        }
        if hits:
            ai, c = hits[0]
            B = aux[ai]["points"]
            X = {tuple((p[k] + c[k]) % 7 for k in range(D)) for p in B}
            assert len(X) == 367 and X.isdisjoint(Z) and X.isdisjoint(set())
            # exact independence of B already known but verify translated X via set? skip heavy; check overlap zero
            h = len(X & nph)
            v = len(X & npv)
            rec["first_hit_profile"] = [367, t, 367, 367 - h - v, h, v]
            rec["first_hit_M"] = 367 ** 2 + t * t
            M = rec["first_hit_M"]
            hits_all.append(rec)
            print(f"HIT orient {si} t={t} Z={len(Z)} aux={aux[ai]['hash'][:12]} "
                  f"c={c} h={h} v={v} M={M}", flush=True)
            if best is None or M > best["M"]:
                best = {"M": M, "t": t, "state": list(state), "aux_hash": aux[ai]["hash"],
                        "shift": list(c), "h": h, "v": v, "profile": rec["first_hit_profile"]}
        results.append(rec)
        if (si + 1) % 50 == 0:
            print("progress", si + 1, "/", len(states), "elapsed", round(time.time() - t0, 1), flush=True)
    from collections import Counter
    ov_hist = Counter(r["best_overlap"] for r in results)
    out = {
        "code_file": str(code_path), "t_priv": len(pairs), "tmin": tmin,
        "orientations_tested": len(states),
        "zero_hit_orientations": len(hits_all),
        "best_overlap_histogram": {str(k): ov_hist[k] for k in sorted(ov_hist)},
        "best": best,
        "hit_orientations": hits_all[:50],
        "results": results,
        "seconds": round(time.time() - t0, 1),
    }
    out_path = AGENT_DIR / f"cross_aux_{code_path.stem}_t{tmin}.json"
    out_path.write_text(json.dumps(out, indent=1) + "\n")
    print("DONE best", best, "seconds", out["seconds"], "hist", out["best_overlap_histogram"], flush=True)


if __name__ == "__main__":
    main()
