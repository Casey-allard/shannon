#!/usr/bin/env python3
"""p95-w2: float additive DP up to 300 using updated record costs (n24..n51)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CURRENT = {3: 0.152490662953650, 6: 0.29684740434135826, 9: 0.41896528721671098,
           12: 0.55908828028961521, 15: 0.68748495605098632,
           18: 0.82014870366002817, 21: 0.94689781016811920848,
           24: 1.0993884731217695325, 27: 1.23911399087673914426,
           30: 1.36563321956745005411, 33: 1.5059860904577344141,
           36: 1.6343827662191206, 39: 1.7670465138281628,
           42: 1.8937956203362614, 45: 2.0462862832899127,
           48: 2.18578192322747821997, 51: 2.31253102973556926260,
           54: 2.4528839006258536, 57: 2.58128057638722473636,
           60: 2.71394432399626658283, 63: 2.8406934305043576}
NEW = {24: 1.0992368116137703, 33: 1.5042213188876499,
       36: 1.6340958666492456, 39: 1.7667507189269576,
       42: 1.8934998254350486, 45: 2.045990488388699,
       48: 2.1857160061436685, 51: 2.3122272948665064}
N = 300


def dp(costs):
    best = [float("inf")] * (N + 1)
    comp = [None] * (N + 1)
    for n, c in costs.items():
        if n <= N:
            best[n] = c
            comp[n] = [(n, 1)]
    for t in range(1, N + 1):
        for k in range(1, t // 2 + 1):
            if best[k] + best[t - k] < best[t] - 1e-15:
                best[t] = best[k] + best[t - k]
                comp[t] = comp[k] + comp[t - k]
    return best, comp


def main():
    old_b, _ = dp(CURRENT)
    nc = dict(CURRENT)
    nc.update(NEW)
    new_b, new_c = dp(nc)
    rows = []
    for n in range(1, N + 1):
        if new_b[n] < old_b[n] - 1e-12:
            rows.append(dict(n=n, old=float(old_b[n]), new=float(new_b[n]),
                             delta=float(old_b[n] - new_b[n]), comp=new_c[n]))
    out = dict(N=N, improved=[r["n"] for r in rows],
               rows=[dict(n=r["n"], old="%.17g" % r["old"], new="%.17g" % r["new"],
                          delta="%.17g" % r["delta"], composition=r["comp"])
                     for r in rows])
    (OUT / "10_propagation_dp.json").write_text(json.dumps(out, indent=1))
    print("improved", len(rows), "lengths:", out["improved"])


if __name__ == "__main__":
    main()
