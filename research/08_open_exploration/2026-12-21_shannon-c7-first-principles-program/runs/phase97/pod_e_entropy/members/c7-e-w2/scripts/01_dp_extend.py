#!/usr/bin/env python3
"""p97-w2 01: independent extension of the exact F2+additive Pareto recurrence.

Verifies N<=300 against Phase96 w1 best records, then extends to N (default 9999).
Also computes the additive-only closure of the Phase96 corpus (natural baseline
beyond300) and reports every length where the recursive F2 recurrence is strictly
lower than that baseline.
"""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib97 as L

N = int(os.environ.get("N", "9999"))
TOL = float(os.environ.get("TOL", "1e-13"))


def op_short(s):
    op = s["op"]
    if op[0] == "atom":
        return f"atom(n{op[1]})"
    if op[0] == "add":
        return f"add(n{op[1]},n{op[2]})"
    if op[0] == "f2":
        return f"F2[A=n{op[1]}](B=n{op[2]},k={op[3]})"
    return str(op)


def recipe_full(s, memo=None, depth=0):
    if memo is None:
        memo = {}
    key = id(s)
    if key in memo:
        return memo[key]
    op = s["op"]
    if op[0] == "atom":
        r = f"n{op[1]}"
    elif op[0] == "add":
        r = "add(" + recipe_full(s["children"][0], memo) + "," + recipe_full(s["children"][1], memo) + ")"
    elif op[0] == "f2":
        r = f"F2[A=n{op[1]},k={op[3]}](" + recipe_full(s["children"][0], memo) + ")"
    else:
        r = str(op)
    memo[key] = r
    return r


def main():
    t0 = time.time()
    AD = L.ACosetData()
    atoms = L.build_atoms()
    print("atoms:", {n: (round(atoms[n]["R"], 15), round(atoms[n]["pmax"], 15)) for n in sorted(atoms)}, flush=True)
    # H fixed point floats
    pf = {}
    for A in L.F2_A:
        q0, qt = AD.q0[A], AD.qt[A]
        pks = [(q0[k] / (1.0 - (qt[k] - q0[k]))) if qt[k] > q0[k] else q0[k] for k in range(len(q0))]
        pf[A] = float(max(pks))
    print("float fixed points:", pf, flush=True)

    t1 = time.time()
    dp = L.dp_closure(AD, N, tol=TOL, verbose=True)
    tdp = time.time() - t1
    print(f"DP N={N} tol={TOL} time={tdp:.2f}s", flush=True)

    # validation vs Phase96 w1 closure (all n<=300)
    w1c = L.read_json(L.P96W1OUT / "05_nested_closure.json")
    wrows = {int(r["n"]): r for r in w1c["closure"]}
    maxdr = maxdp = 0.0
    bad = []
    for n in range(3, 301, 3):
        bs = min(dp[n], key=lambda s: s["R"])
        wr = wrows[n]["R_new"]
        wp = wrows[n]["pmax"]
        maxdr = max(maxdr, abs(bs["R"] - wr))
        maxdp = max(maxdp, abs(bs["p"] - wp))
        if abs(bs["R"] - wr) > 1e-12:
            bad.append(n)
    print(f"validation n<=300: max|dR|={maxdr:.3e} max|dpmax|={maxdp:.3e} bad={bad}", flush=True)

    meta_by_id = L.metadata_replay(dp, AD, N)
    def meta_at(st):
        return meta_by_id[id(st)]
    meta = {n: meta_at(min(dp[n], key=lambda s: s["R"])) for n in dp if dp[n]}
    # full best-state table
    rows = []
    best_by_n = {}
    for n in range(3, N + 1, 3):
        if n not in dp or not dp[n]:
            continue
        bs = min(dp[n], key=lambda s: s["R"])
        best_by_n[n] = bs
        rows.append(dict(n=n, R_phi_float=bs["R"], pmax_float=bs["p"],
                         frontier_size=len(dp[n]), op=op_short(bs),
                         rank=meta[n]["rank"], D_size=str(meta[n]["size"]),
                         pmax_j=meta[n]["j"]))
    print(f"best table rows={len(rows)}; frontier max beyond300="
          f"{max(len(dp[n]) for n in range(303, N + 1, 3) if n in dp)}", flush=True)

    # additive-only baseline beyond 300 from Phase96 closure corpus (all n<=300)
    base_tokens = {int(r["n"]): float(r["R_new"]) for r in w1c["closure"]}
    assert len(base_tokens) == 100
    INF = float("inf")
    addbest = [INF] * (N + 1)
    for n, v in base_tokens.items():
        if n <= N:
            addbest[n] = v
    for n in range(3, N + 1, 3):
        for a in range(3, n // 2 + 1, 3):
            b = n - a
            v = addbest[a] + addbest[b]
            if v < addbest[n]:
                addbest[n] = v
    imp = []
    for n in range(303, N + 1, 3):
        if n not in dp or not dp[n]:
            continue
        r = best_by_n[n]["R"]
        if r < addbest[n] - 1e-12:
            imp.append(dict(n=n, R_rec=float(r), R_addbase=float(addbest[n]),
                            delta=float(addbest[n] - r),
                            rel_gain=float((addbest[n] - r) / addbest[n])))
    print(f"vs additive-only closure of Phase96 corpus: improved {len(imp)} of "
          f"{(N - 300) // 3} beyond300 lengths", flush=True)
    for r in imp[:12]:
        print(f"  n{r['n']} rec={r['R_rec']:.15f} addbase={r['R_addbase']:.15f} "
              f"delta={r['delta']:.6e} recipe={next(x['op'] for x in rows if x['n']==r['n'])}", flush=True)

    # selected recipes (first 40 new lengths + milestones)
    sel_n = list(range(303, min(N, 423) + 1, 3))
    milestones = [n for n in (450, 600, 900, 1200, 1500, 1800, 2100, 3000, 6000, 9000, N) if n <= N and n % 3 == 0]
    sel_n = sorted(set(sel_n + milestones))
    selected = []
    for n in sel_n:
        bs = best_by_n[n]
        selected.append(dict(n=n, R_phi_float=bs["R"], pmax_float=bs["p"],
                             op=op_short(bs), recipe=recipe_full(bs),
                             rank=meta[n]["rank"], D_size=str(meta[n]["size"]),
                             vs_additive_baseline=float(addbest[n] - bs["R"])))

    out = dict(N=N, tol=TOL, elapsed_sec=round(time.time() - t0, 2),
               dp_sec=round(tdp, 2), atoms={str(n): {k: atoms[n][k] for k in ("R", "pmax", "j", "size")} for n in atoms},
               fixed_point_float=pf,
               validation_phase96=dict(n_checked=100, max_abs_dR=float(maxdr),
                                       max_abs_dpmax=float(maxdp), bad=bad),
               n_rows=len(rows), rows=rows,
               additive_baseline_beyond300=dict(
                   n_improved=len(imp), n_total=(N - 300) // 3,
                   first=imp[:20], last=imp[-10:]),
               selected=selected)
    (L.OUT / "01_dp_extend.json").write_text(json.dumps(out, indent=1))
    print("saved 01_dp_extend.json", flush=True)


if __name__ == "__main__":
    main()
