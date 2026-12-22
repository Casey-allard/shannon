#!/usr/bin/env python3
"""p96-w2: independently predict all nested coordinate single-column (
A'=n21/n12 target, B'=each of the eight Phase95 improved records) records,
including exact D-size formulas from independently computed coordinate value
counts, and compare with current records."""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEM = HERE.parent; OUT = MEM / "outputs"
RUNS = HERE.parents[4]
P95W2 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w2"
sys.path.insert(0, str(P95W2 / "scripts"))
import lib95 as L

# current records after Phase95 (floats from brief / w1 final summary)
CUR95 = {24: 1.0992368116137703, 25: None, 33: 1.5042213188876499,
         36: 1.6340958666492456, 39: 1.7667507189269576,
         42: 1.8934998254350486, 45: 2.045990488388699,
         48: 2.1857160061436685, 51: 2.3122272948665064,
         54: 2.451119129055769, 57: 2.580984781486035,
         60: 2.713648529095077, 63: 2.840397635603168,
         66: 2.992736637048819, 69: 3.132375998526534,
         72: 3.259125105034625, 45.0: 2.045990488388699}
# known other records (pre-Phase95 base small factors) for context
CUR = {3: 0.15249066295365032, 6: 0.29684740434135826, 9: 0.41896528721671098,
       12: 0.5590882802896152, 15: 0.6874849560509863, 18: 0.8201487036600282,
       21: 0.9468978101681192, 24: 1.0992368116137703, 27: 1.2391139908767391,
       30: 1.3656332195674501, 33: 1.5042213188876499, 36: 1.6340958666492456,
       39: 1.7667507189269576, 42: 1.8934998254350486, 45: 2.045990488388699,
       48: 2.1857160061436685, 51: 2.3122272948665064, 54: 2.451119129055769,
       57: 2.5809847814860346, 60: 2.7136485290950766, 63: 2.8403976356031678,
       66: 2.992736637048819, 69: 3.1323759985265344, 72: 3.259125105034625}
# Phase95 new-record Rphi (from w2 validate_candidates / w1 summary)
R95NEW = {24: 1.0992368116137703, 33: 1.5042213188876499, 36: 1.6340958666492456,
          39: 1.7667507189269576,
          42: 1.8934998254350486, 45: 2.045990488388699, 48: 2.1857160061436685,
          51: 2.3122272948665064}
# exact values from Phase95 w1 08_final_summary (for cross check floats)
P95W1 = RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1"
summ = json.loads((P95W1 / "outputs" / "08_final_summary.json").read_text())
for n in R95NEW:
    R95NEW[n] = float(summ["new_records"][str(n)]["Rphi"])


def main():
    pnz = json.loads((OUT / "02_nested_pnz.json").read_text())
    R21 = np.load(P95W2 / "work" / "spec_21.npz")["Rphi"].astype(np.float64)
    R12 = np.load(P95W2 / "work" / "spec_12.npz")["Rphi"].astype(np.float64)

    def enc(v):
        return int(sum(int(x) * (7 ** i) for i, x in enumerate(v)))
    t21 = [0, 0, 3, 0, 0, 6, 0]; t12 = [0, 0, 0, 5]
    R21_0 = float(R21[0]); R21_t = float(R21[enc(t21)])
    R12_0 = float(R12[0]); R12_t = float(R12[enc(t12)])
    d21 = R21_0 - R21_t; d12 = R12_0 - R12_t
    print("deltas", repr(d21), repr(d12), flush=True)
    targets = {"n21": dict(n=21, R0=R21_0, Rt=R21_t, delta=d21, s0=7721, st=7517),
               "n12": dict(n=12, R0=R12_0, Rt=R12_t, delta=d12, s0=153, st=149)}
    rows = []
    best_by_len = {}
    for nr in (24, 33, 36, 39, 42, 45, 48, 51):
        p = np.array(pnz[str(nr)]["pnz"]); c0 = np.array(pnz[str(nr)]["c0"])
        cp = np.array(pnz[str(nr)]["cp"]); cm = np.array(pnz[str(nr)]["cm"])
        RB = R95NEW[nr]
        for an, T in targets.items():
            nout = nr + T["n"]
            base = RB + T["R0"]
            bestj = int(p.argmax())
            # all columns sorted
            order = np.argsort(-p)
            pred = base - p * T["delta"]
            bestR = float(pred[bestj])
            Dsize = int(c0[bestj] * T["s0"] + (cp[bestj] + cm[bestj]) * T["st"])
            cur = min([v for k, v in CUR.items() if k == nout], default=None)
            rec = dict(Bn=nr, An=an, n=nout, bestj=bestj, pnz=float(p[bestj]),
                       R=bestR, baseline=float(base), cur95=cur,
                       improves95=bool(cur is not None and bestR < cur - 1e-12),
                       gap=float(bestR - cur) if cur is not None else None,
                       Dsize=Dsize, Dformula=f"{int(c0[bestj])}*{T['s0']} + ({int(cp[bestj])}+{int(cm[bestj])})*{T['st']}",
                       rank=int({24: 8, 33: 11, 36: 12, 39: 13, 42: 14, 45: 15, 48: 16, 51: 17}[nr]) + (7 if an == "n21" else 4),
                       top5=[(int(j), float(p[j])) for j in order[:5]])
            rows.append(rec)
            print(f"nested B'=n{nr} A'=n{an} n={nout}: j*={bestj} pnz={p[bestj]:.15f} "
                  f"R={bestR:.15f} cur95={cur} improves={rec['improves95']} gap={rec['gap']} D={Dsize}", flush=True)
            if bestR < cur - 1e-12:
                if nout not in best_by_len or bestR < best_by_len[nout]["R"]:
                    best_by_len[nout] = rec
    # compare with w1 predictions
    w1 = json.loads((RUNS / "phase96" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs" / "02_nested_coord.json").read_text())
    w1pred = {}
    for c in w1["candidates"]:
        for key in ("nested_n21", "nested_n12"):
            e = c[key]; w1pred[(e["n"], int(e["B_n"]), e["A"])] = e
    maxdiff = 0.0
    for rec in rows:
        key = (rec["n"], rec["Bn"], f"n{rec['An']}")
        if key in w1pred:
            e = w1pred[key]
            maxdiff = max(maxdiff, abs(float(e["Rphi_pred"]) - rec["R"]),
                          abs(float(e["pnz"]) - rec["pnz"]))
    print("max diff vs w1 nested predictions", maxdiff, flush=True)
    out = dict(deltas=dict(n21=d21, n12=d12), all=rows, best_improving_by_len=best_by_len,
               max_abs_diff_vs_w1=maxdiff,
               current_after_these={str(k): float(min(v, best_by_len[k]["R"]) if k in best_by_len else v)
                                    for k, v in CUR.items() if k >= 24})
    (OUT / "03_nested_predict.json").write_text(json.dumps(out, indent=1))
    print("best improving by len:", {k: (v["Bn"], v["bestj"], v["R"]) for k, v in best_by_len.items()}, flush=True)
    print("saved", flush=True)


if __name__ == "__main__":
    main()
