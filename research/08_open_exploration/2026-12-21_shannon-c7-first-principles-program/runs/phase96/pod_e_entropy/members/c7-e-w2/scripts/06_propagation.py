#!/usr/bin/env python3
"""p96-w2: min-plus propagation over multiples of 3 up to 300 after the nested
nested single-column improvements; verifies the Phase95 table is reproduced
from its primitive tokens."""
from __future__ import annotations
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
N = 300
BASE = {3: 0.15249066295365032, 6: 0.29684740434135826, 9: 0.41896528721671098,
        12: 0.5590882802896152, 15: 0.6874849560509863, 18: 0.8201487036600282,
        21: 0.9468978101681192, 27: 1.2391139908767391, 30: 1.3656332195674501}
P95NEW = {24: 1.0992368116137703, 33: 1.5042213188876499, 36: 1.6340958666492456,
          39: 1.7667507189269576, 42: 1.8934998254350486, 45: 2.045990488388699,
          48: 2.1857160061436685, 51: 2.3122272948665064}
# new nested best values from our 05_nested_validate exact Rphi floats
VAL = json.loads((OUT / "05_nested_validate.json").read_text())
NEST = {int(k): v["Rphi_float"] for k, v in VAL.items()}


def dp(tokens):
    best = [float("inf")] * (N + 1)
    comp = [None] * (N + 1)
    for n, c in tokens.items():
        if n <= N and c < best[n]:
            best[n] = c; comp[n] = [(n, 1)]
    for t in range(3, N + 1, 3):
        for k in range(3, t // 2 + 1, 3):
            if best[k] + best[t - k] < best[t] - 1e-15:
                best[t] = best[k] + best[t - k]
                comp[t] = comp[k] + comp[t - k]
    return best, comp


def main():
    t95 = dict(BASE); t95.update(P95NEW)
    b95, c95 = dp(t95)
    # compare against phase95 w2 DP rows
    p95 = {r["n"]: float(r["new"]) for r in json.loads((OUT.parents[4] / "phase95/pod_e_entropy/members/c7-e-w2/outputs/10_propagation_dp.json").read_text())["rows"]}
    maxdiff = max(abs(b95[n] - v) for n, v in p95.items())
    print("Phase95 replay maxdiff vs w2 DP rows:", maxdiff, "count", len(p95), flush=True)
    tnew = dict(t95); tnew.update(NEST)
    bn, cn = dp(tnew)
    rows = []
    for n in range(3, N + 1, 3):
        if bn[n] < b95[n] - 1e-12:
            rows.append(dict(n=n, old=float(b95[n]), new=float(bn[n]),
                             delta=float(b95[n] - bn[n]), composition=cn[n]))
    out = dict(N=N, replay_maxdiff=float(maxdiff), improved_count=len(rows),
               improved=[r["n"] for r in rows],
               rows=[dict(n=r["n"], old="%.17g" % r["old"], new="%.17g" % r["new"],
                          delta="%.17g" % r["delta"], composition=r["composition"]) for r in rows],
               nested_tokens={str(k): v for k, v in NEST.items()})
    (OUT / "06_propagation.json").write_text(json.dumps(out, indent=1))
    print("improved", len(rows), "lengths:", out["improved"])
    for r in rows[:15]:
        print(r["n"], "%.17g"%(r["old"]), "->", "%.17g"%(r["new"]), "delta", r["delta"], r["composition"])
    print("...")
    for r in rows[-5:]:
        print(r["n"], "%.17g"%(r["old"]), "->", "%.17g"%(r["new"]), "delta", r["delta"], r["composition"])


if __name__ == "__main__":
    main()
