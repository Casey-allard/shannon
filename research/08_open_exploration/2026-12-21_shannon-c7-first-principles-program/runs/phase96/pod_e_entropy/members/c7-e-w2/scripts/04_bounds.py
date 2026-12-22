#!/usr/bin/env python3
"""p96-w2: rigorous rank>=2 exclusion bound for every original (A,B) source
via disjoint spanning bases of D_B.

For any nonzero F7-linear functional psi on span(D_B), psi is nonzero on at
least one row of every spanning basis.  For k pairwise disjoint bases
B_i with max weights w_i, P(psi!=0) >= sum_i u^{w_i}/Z_B =: L.
For a rank>=2 linear map L: F7^d -> F7^r (r>=2) toward A:
  if t_A not in image(L): no y maps to +-t_A, so no gain at all.
  else H = L^{-1}(span(t_A)) is a hyperplane and P(y outside H) >= L.
  Outside H: L y is nonzero and not +-t_A, so R_A(Ly) >= R_A(0)+loss_min.
  Inside H: improvement per unit mass <= delta.
Hence total gain <= delta*(1-Pout) - loss_min*Pout = delta-(delta+loss_min)*Pout
                     <= delta-(delta+loss_min)*L.
We compare this upper bound with the coordinate gain g_cur and with the best
rank-1 gain found.  Works for A=n21 and A=n12 (delta/loss_min per spectrum).
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEM = HERE.parent; OUT = MEM / "outputs"; WORK = MEM / "work"
RUNS = HERE.parents[4]
P95W2 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w2"
sys.path.insert(0, str(P95W2 / "scripts"))
import lib95 as L
U1 = L.U1

TABLES = [("n3", "3", "n21"), ("n12", "12", "n21"), ("n15", "15", "n21"),
          ("n18", "18", "n21"), ("n21", "21", "n21"),
          ("n24old", "24old", "n21"), ("n27", "27", "n21"),
          ("n30new", "30", "n21"), ("n21_as_B12", "21", "n12")]
# deltas/losses from independently reloaded spectra
SPEC = {n: np.load(P95W2 / "work" / f"spec_{n}.npz")["Rphi"].astype(np.float64) for n in (12, 21)}
DELTA = {"n21": 0.000595336259905821, "n12": 0.0035518952554371985}
LOSS = {"n21": 0.05588606702368182, "n12": 0.04854721834766851}
# coordinate gain for each (B,A): pnz_best * delta
PNZ = {"n3": 0.25474932103706693, "n12": 0.45388848535858334,
       "n15": 0.4819118020902591, "n18": 0.4968534945908337,
       "n21": 0.4968534945908337, "n24old": 0.4968534945908337,
       "n27": 0.4968534945908337, "n30new": 0.5101904411334427,
       "n21_as_B12": 0.4968534945908337}


class Basis:
    def __init__(self, n):
        self.rows = []
        self.piv = []
        self.n = n

    def reduce(self, v):
        v = np.asarray(v, dtype=np.int64) % 7
        for row, p in zip(self.rows, self.piv):
            c = int(v[p])
            if c:
                v = (v - c * row) % 7
        return v

    def add(self, v):
        v = self.reduce(v)
        nz = np.nonzero(v)[0]
        if len(nz) == 0:
            return False
        p = int(nz[0])
        inv = L.BASE.INV7[int(v[p])]
        v = (v * inv) % 7
        self.rows.append(v); self.piv.append(p)
        # eliminate pivot from earlier rows (not needed for reduction consistency? do it)
        for i in range(len(self.rows) - 1):
            c = int(self.rows[i][p])
            if c:
                self.rows[i] = (self.rows[i] - c * v) % 7
        return True


def main():
    out = []
    for tag, Dname, Aname in TABLES:
        Z = np.load(WORK / f"D_{Dname}.npz"); D = Z["D"].astype(np.int64) % 7; wt = Z["wt"]
        M, n = D.shape
        d, piv = L.rank_mod7(D)
        d = int(d)
        pw = U1 ** wt.astype(np.float64); ZB = float(pw.sum())
        order = np.argsort(wt, kind="stable")
        used = np.zeros(M, bool)
        delta = DELTA[Aname]; loss = LOSS[Aname]
        bases = []; wmax = []
        Lsum = 0.0
        while True:
            B = Basis(n); sel = []
            for idx in order:
                if used[idx]:
                    continue
                if B.add(D[idx]):
                    sel.append(int(idx)); used[int(idx)] = True
                    if len(sel) == d:
                        break
            if len(sel) < d:
                for i in sel:
                    used[i] = False
                break
            bases.append(sel); wmax.append(int(wt[sel].max()))
            Lsum += float(U1 ** wmax[-1] / ZB)
            if delta - (delta + loss) * Lsum < -0.001 or len(bases) >= 60:
                break
        Lb = float(Lsum)
        bound = delta - (delta + loss) * Lb
        gcoord = PNZ[tag] * delta
        rec = dict(tag=tag, Dname=Dname, A=Aname, M=int(M), d=d, n_bases=len(bases),
                   wmax=wmax, Z=ZB, L_lower=float(Lb),
                   delta=delta, loss_min=loss,
                   rank2plus_gain_upper=float(bound),
                   coord_gain=float(gcoord),
                   rank2plus_excluded_vs_coord=bool(bound < gcoord),
                   rank2plus_excluded_vs_zero=bool(bound < 0.0))
        out.append(rec)
        print(f"{tag:12s} d={d:2d} bases={len(bases)} wmax(min,max)=({min(wmax) if wmax else 0},{max(wmax) if wmax else 0}) L={Lb:.6f} "
              f"rank2+gain<={bound:.6e} coord_gain={gcoord:.6e} "
              f"excluded_vs_coord={rec['rank2plus_excluded_vs_coord']}", flush=True)
    (OUT / "04_bounds.json").write_text(json.dumps(out, indent=1))
    print("saved 04_bounds.json", flush=True)


if __name__ == "__main__":
    main()
