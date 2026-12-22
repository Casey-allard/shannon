#!/usr/bin/env python3
"""Full disjoint-basis packing lower bound for B=n21 (A=n12 target, n33)."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
MEM = HERE.parent; OUT = MEM / "outputs"; WORK = MEM / "work"
RUNS = HERE.parents[4]
P95W2 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w2"
sys.path.insert(0, str(P95W2 / "scripts"))
import lib95 as L
U1 = L.U1
sys.path.insert(0, str(HERE))
from importlib import import_module

def main():
    t0 = time.time()
    Z = np.load(WORK / "D_21.npz"); D = Z["D"].astype(np.int64) % 7; wt = Z["wt"]
    M, n = D.shape
    d, _ = L.rank_mod7(D); d = int(d)
    pw = U1 ** wt.astype(np.float64); ZB = float(pw.sum())
    order = np.argsort(wt, kind="stable")
    used = np.zeros(M, bool)
    INV = L.BASE.INV7
    bases = []; wmax = []

    def build_basis():
        # reduced basis rows as lists; pivots
        rows = []; pivs = []
        sel = []
        for idx in order:
            if used[idx]:
                continue
            v = [int(x) for x in D[idx]]
            for row, p in zip(rows, pivs):
                c = v[p]
                if c:
                    # v = v - c*row mod7
                    v = [(a - c * b) % 7 for a, b in zip(v, row)]
            p = -1
            for j in range(n):
                if v[j]:
                    p = j; break
            if p < 0:
                continue
            inv = INV[v[p]]
            if inv != 1:
                v = [(a * inv) % 7 for a in v]
            rows.append(v); pivs.append(p); sel.append(int(idx))
            if len(sel) == d:
                return sel
        return None

    while True:
        sel = build_basis()
        if sel is None:
            break
        for i in sel:
            used[i] = True
        bases.append(sel); wmax.append(int(wt[sel].max()))
        if len(bases) % 25 == 0 or len(bases) == 1:
            Ls = float(sum(U1 ** w / ZB for w in wmax))
            print(f"bases={len(bases)} wmax_last={wmax[-1]} L={Ls:.8f} sec={time.time()-t0:.1f}", flush=True)
    Lb = float(sum(U1 ** w / ZB for w in wmax))
    delta = 0.0035518952554371985; loss = 0.04854721834766851
    gcoord = 0.45388848535858334 * delta
    bound = delta - (delta + loss) * Lb
    out = dict(d=d, M=int(M), n_bases=len(bases), wmax=wmax, Z=ZB, L_lower=Lb,
               bound_rank2plus=bound, gcoord=gcoord,
               excluded_vs_coord=bool(bound < gcoord), excluded_vs_zero=bool(bound < 0),
               sec=time.time() - t0)
    (OUT / "04b_bound_n21_full.json").write_text(json.dumps(out, indent=1))
    print("FINAL", {k: v for k, v in out.items() if k != "wmax"}, flush=True)

if __name__ == "__main__":
    main()
