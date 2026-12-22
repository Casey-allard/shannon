#!/usr/bin/env python3
"""Phase96 c7-e-w1: pairwise coset combinations and SA/ILS over general U.

Part 1: exact enumeration of every two-column U (targets chosen from
  {0,+-t,+-2t,+-3t} plus the smallest-loss targets above baseline), using the
  exact pair marginals of D_B and the full R_A spectrum.
Part 2: simulated annealing over general W (rA x d_eff), target t_y=W z_y,
  starting from the best rank1 solutions and rank2 perturbations.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as L

OUT = HERE.parent / "outputs"

CASES = [
    ("n21", "n18", 39, L.RECORDS95[39]),
    ("n21", "n21", 42, L.RECORDS95[42]),
    ("n12", "n21", 33, L.RECORDS95[33]),
    ("n21", "n24", 45, L.RECORDS95[45]),
    ("n21", "n27", 48, L.RECORDS95[48]),
    ("n21", "n30new", 51, L.RECORDS95[51]),
]


def target_set(Aname):
    n = int(Aname[1:])
    R = L.spectrum(n)["Rphi"]
    R0 = float(R[0])
    t = L.TSTAR[Aname]
    T = []
    labels = []
    for c in range(7):
        vec = ((c * t) % 7).astype(np.int64)
        T.append(vec)
        labels.append(f"c{c}t")
    # smallest-loss targets above baseline: add representatives of the lowest
    # few distinct values (both signs are included as separate targets if their
    # vector is not already in T)
    above = np.flatnonzero(R > R0 + 1e-15)
    vals = R[above]
    order = np.argsort(vals)
    seen_val = []
    added = 0
    for idx in order[:2000]:
        code = int(above[idx])
        v = float(R[code])
        if any(abs(v - x) < 1e-13 for x in seen_val):
            continue
        seen_val.append(v)
        rA = {12: 4, 21: 7}[int(Aname[1:])]
        vec = np.array(L.L.decode_mod7(code, rA), dtype=np.int64)
        T.append(vec)
        labels.append(f"above{added}:v={v:.9f}")
        added += 1
        if added >= 2:
            break
    return np.asarray(T), labels


def pairwise_scan(Btab, Aname, T):
    rA = {12: 4, 21: 7}[int(Aname[1:])]
    R = L.spectrum(int(Aname[1:]))["Rphi"]
    p = Btab["p"]
    D = Btab["D"].astype(np.int16)
    n = D.shape[1]
    m = len(T)
    # combined codes for every (a,b) in {-1,0,1}^2 and target pair (u,v)
    RA = {}
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            tv = (a * T[:, None, :] + b * T[None, :, :]) % 7  # m,m,rA
            codes = L.L.encode_mod7(tv.reshape(-1, rA)).reshape(m, m)
            RA[(a, b)] = R[codes]
    best = None
    for i in range(n):
        for j in range(i + 1, n):
            idx = (D[:, i] + 1) * 3 + (D[:, j] + 1)
            J = np.bincount(idx, weights=p, minlength=9).reshape(3, 3)
            Rmat = np.zeros((m, m))
            for a in (-1, 0, 1):
                for b in (-1, 0, 1):
                    Rmat += J[a + 1, b + 1] * RA[(a, b)]
            # mask u=v=0 (all targets zero => R0); already valid baseline
            k = int(np.argmin(Rmat))
            u, v = divmod(k, m)
            Rval = float(Rmat[u, v])
            if best is None or Rval < best["R_A_mean"]:
                best = dict(i=i, j=j, R_A_mean=Rval,
                            targets=[T[u].tolist(), T[v].tolist()])
    return best


def eval_W(Btab, R_A, W, codes_base=None, tdig_base=None):
    z = Btab["D"][:, Btab["piv"]].astype(np.int64) % 7
    tgt = (z @ W.T) % 7
    codes = L.L.encode_mod7(tgt)
    return float(Btab["R_phi"] + Btab["p"] @ R_A[codes]), tgt, codes


def sa_general_U(Btab, Aname, nstarts=4, iters=4000, seed=96200,
                 verbose=False):
    n = int(Aname[1:])
    rA = L.RA[n]
    RA = L.spectrum(n)["Rphi"]
    tab = L.scalar_coset_table(Aname)
    R0 = float(tab[0])
    delta = float(tab[0] - tab[1])
    d = Btab["d_eff"]
    z = Btab["D"][:, Btab["piv"]].astype(np.int64) % 7
    N = len(Btab["p"])
    p = Btab["p"]
    rng = np.random.default_rng(seed)
    # best coordinate rank1 start
    C = L.coordinate_restrictions(Btab)
    bc, _ = L.max_coordinate_pnz(Btab)
    a_coord = (C[bc["j"]] % 7).astype(np.int64)
    tA = L.TSTAR[Aname]
    # W for rank1: target = W z = (a.z) * tA  (since -U y = (a.y)tA)
    W_r1 = np.outer(tA, a_coord) % 7
    starts = [W_r1]
    # rank2 directions from smallest-loss target(s)
    above = np.flatnonzero(RA > R0 + 1e-15)
    order = np.argsort(RA[above])
    wloss = np.array(L.L.decode_mod7(int(above[order[0]]), rA), dtype=np.int64)
    for s in range(nstarts - 1):
        b = rng.integers(0, 7, size=d, dtype=np.int64)
        # keep a fraction of the coordinate part
        W = (W_r1 + np.outer(wloss, b)) % 7
        starts.append(W)
    best = None
    for si, W0 in enumerate(starts):
        W = W0.copy()
        Rcur, tdig, codes = eval_W(Btab, RA, W)
        bestloc = (Rcur, W.copy())
        T0, T1 = 2e-4, 1e-9
        pows = 7 ** np.arange(rA, dtype=np.int64)
        for it in range(iters):
            T = T0 * (T1 / T0) ** (it / max(iters - 1, 1))
            k = int(rng.integers(0, rA))
            j = int(rng.integers(0, d))
            new = int(rng.integers(0, 7))
            old = int(W[k, j])
            if new == old:
                continue
            delta_v = new - old
            nd = (tdig[:, k] + delta_v * z[:, j]) % 7
            codes_new = codes + (nd - tdig[:, k]) * pows[k]
            Rn = float(Btab["R_phi"] + p @ RA[codes_new])
            if Rn <= Rcur or rng.random() < math.exp(-(Rn - Rcur) / max(T, 1e-30)):
                W[k, j] = new
                tdig[:, k] = nd
                codes = codes_new
                Rcur = Rn
                if Rn < bestloc[0]:
                    bestloc = (Rn, W.copy())
        if best is None or bestloc[0] < best[0]:
            best = bestloc
        if verbose:
            print(f"    U-SA start {si}: bestloc={bestloc[0]:.15f} "
                  f"global={best[0]:.15f}", flush=True)
    return dict(R=float(best[0]), W=best[1].tolist(), d=d, rA=rA)


def main():
    t0 = time.time()
    report = dict(cases=[], elapsed=None)
    for Aname, Bname, nout, record in CASES:
        Btab = L.build_B(Bname, verbose=True)
        tab = L.scalar_coset_table(Aname)
        R0 = float(tab[0])
        delta = float(tab[0] - tab[1])
        T, labels = target_set(Aname)
        print(f"=== A={Aname} B={Bname} n={nout}: |T|={len(T)} pairs target scan",
              flush=True)
        pw = pairwise_scan(Btab, Aname, T)
        baseline = Btab["R_phi"] + R0
        # total R of pairwise U = R_B + mean R_A; compare to record float
        Rpair = Btab["R_phi"] + pw["R_A_mean"]
        print(f"  pairwise best: pair=({pw['i']},{pw['j']}) "
              f"R_Amean={pw['R_A_mean']:.15f} R={Rpair:.15f} "
              f"gain={baseline-Rpair:.12g} vs single gain={delta*L.max_coordinate_pnz(Btab)[0]['pnz']:.12g}",
              flush=True)
        t1 = time.time()
        sa = sa_general_U(Btab, Aname, nstarts=2,
                          iters=(700 if Bname != "n30new" else 350),
                          seed=96200 + nout, verbose=True)
        print(f"  general-U SA best R={sa['R']:.15f} gain={baseline-sa['R']:.12g} "
              f"sec={time.time()-t1:.1f}", flush=True)
        report["cases"].append(dict(
            Aname=Aname, Bname=Bname, nout=nout,
            baseline=float(baseline), record=record,
            single_gain=float(delta * L.max_coordinate_pnz(Btab)[0]["pnz"]),
            pairwise=dict(R=float(Rpair), gain=float(baseline - Rpair),
                          pair=[pw["i"], pw["j"]], R_A_mean=pw["R_A_mean"],
                          targets=pw["targets"],
                          improves=bool(Rpair < float(record) - 1e-11)),
            generalU=dict(R=float(sa["R"]), gain=float(baseline - sa["R"]),
                          improves=bool(sa["R"] < float(record) - 1e-11)),
            sec_pair=round(t1 - t0, 2)))
        report["elapsed"] = round(time.time() - t0, 2)
        (OUT / "07_pairwise_generalU.json").write_text(json.dumps(report, indent=1))
    print("DONE sec", report["elapsed"], flush=True)


if __name__ == "__main__":
    main()
