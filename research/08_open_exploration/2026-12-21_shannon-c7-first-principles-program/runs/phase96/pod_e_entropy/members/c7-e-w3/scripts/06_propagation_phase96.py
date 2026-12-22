#!/usr/bin/env python3
"""Phase 96 c7-e-w3 step 06: independent propagation DP baseline (Phase95),
nested-candidate closure (Phase96), and all-copy lowering thresholds.

Blocks are the Phase95 primitive records (3,6,9,12,15,18,21,30new) plus the
eight Phase95 single-column new records (24,33,36,39,42,45,48,51); then
the verified nested candidates of step 05 are added as new primitive blocks
(giving a candidate at a length that was previously only a composition).
All arithmetic is exact Decimal from this member's 260-digit R_phi tokens.
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
PH95 = HERE.parents[4] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w5" / "outputs"
DEC = 260
getcontext().prec = DEC
NMAX = 300


def dp_run(blocks, nmax=NMAX):
    names = sorted(blocks)
    dp = [None] * (nmax + 1)
    comp = [None] * (nmax + 1)
    dp[0] = Decimal(0)
    comp[0] = []
    for n in range(1, nmax + 1):
        best = None
        bestc = None
        for b in names:
            if b > n:
                break
            if dp[n - b] is None:
                continue
            cand = dp[n - b] + blocks[b]
            if best is None or cand < best:
                best = cand
                bestc = comp[n - b] + [b]
        dp[n] = best
        comp[n] = bestc
    return dp, comp


def all_copy_thresholds(blocks, nmax=NMAX):
    """For each block L: for every n, T_n(L)=max_{k>=1,m=n-kL}
    (dp[n]-dp_withoutL[m])/k.  A lowered block value x<v_L improves n iff
    x < T_n(L) for some k."""
    names = sorted(blocks)
    dp, comp = dp_run(blocks, nmax)
    out = {}
    for L in names:
        sub = {k: v for k, v in blocks.items() if k != L}
        dpm, compm = dp_run(sub, nmax)
        vL = blocks[L]
        rows = {}
        for n in range(L, nmax + 1):
            if dp[n] is None:
                continue
            bestT = None
            bestk = None
            kmax = n // L
            for k in range(1, kmax + 1):
                m = n - k * L
                if dpm[m] is None:
                    continue
                T = (dp[n] - dpm[m]) / Decimal(k)
                if bestT is None or T > bestT:
                    bestT = T
                    bestk = k
            if bestT is None:
                continue
            r = vL - bestT
            rows[n] = dict(T=str(bestT), required_drop=str(r), k=bestk)
        # summary
        any_drop = sorted([n for n, r in rows.items() if Decimal(r["required_drop"]) <= Decimal("1e-100")])
        pos = sorted([(Decimal(r["required_drop"]), n) for n, r in rows.items()
                      if Decimal(r["required_drop"]) > Decimal("1e-100")])
        out[str(L)] = dict(v=str(vL), any_strict_drop_improves=any_drop,
                           n_any_drop=len(any_drop),
                           min_positive_required_drop=(str(pos[0][0]) if pos else None),
                           min_positive_at_n=int(pos[0][1]) if pos else None,
                           required_drop_le_1e_3=[dict(n=int(n), drop=str(d)) for d, n in pos if d <= Decimal("1e-3")],
                           rows=rows)
    return out, dp, comp


def fmt(x):
    return format(x, ".50g") if x is not None else None


def main():
    t0 = time.time()
    rtok = json.loads((OUT / "01_Rphi_tokens.json").read_text())
    j01 = json.loads((OUT / "01_factors_records.json").read_text())
    # blocks after Phase95
    blocks95 = {}
    for nm, n in (("n3", 3), ("n6", 6), ("n9", 9), ("n12", 12), ("n15", 15),
                  ("n18", 18), ("n21", 21), ("n30new", 30)):
        blocks95[n] = Decimal(rtok[nm])
    for rec in j01["records"]:
        blocks95[int(rec["n"])] = Decimal(rec["R_phi"])
    blocks95 = {k: blocks95[k] for k in sorted(blocks95)}
    dp95, comp95 = dp_run(blocks95)
    # compare with w5 Phase95 DP records
    w5p = json.loads((PH95 / "ptc_phase95_propagation_audit.json").read_text())
    checks = []
    def ck(name, ok, detail=""):
        checks.append(dict(check=name, ok=bool(ok), detail=str(detail)))
        if not ok:
            print("FAIL", name, detail, flush=True)
    mism = []
    for n in range(1, NMAX + 1):
        key = str(n)
        if dp95[n] is None:
            ck(f"w5_no_record_n{n}", key not in w5p["new_DP_records"])
            continue
        if key in w5p["new_DP_records"]:
            wv = Decimal(w5p["new_DP_records"][key]["R_phi"])
            d = dp95[n] - wv
            if abs(d) >= Decimal("1e-215"):
                mism.append((n, str(d)))
            ck(f"phase95_DP_n{n}_matches_w5", abs(d) < Decimal("1e-215"),
               f"{d:.3e} own_comp={comp95[n]} w5_comp={w5p['new_DP_records'][key].get('composition')}")
        else:
            ck(f"phase95_DP_n{n}_w5_present", False, "own DP has record, w5 absent")
    print("Phase95 baseline DP reproduced; mismatches:", mism[:5], flush=True)

    # nested candidates from step 05
    nested = json.loads((OUT / "05_nested_candidates.json").read_text())
    blocks96 = dict(blocks95)
    for c in nested["candidates"]:
        n = int(c["n"])
        v = Decimal(c["R_phi"])
        if n in blocks96:
            ck(f"nested_n{n}_lowers_block", v < blocks96[n], f"{v} vs {blocks96[n]}")
            blocks96[n] = v
        else:
            # n was not a primitive block before; add it
            blocks96[n] = v
    blocks96 = {k: blocks96[k] for k in sorted(blocks96)}
    dp96, comp96 = dp_run(blocks96)
    improved = []
    for n in range(1, NMAX + 1):
        if dp96[n] is None:
            continue
        if dp95[n] is None or dp96[n] < dp95[n]:
            improved.append(dict(n=n, old=(str(dp95[n]) if dp95[n] is not None else None),
                                 new=str(dp96[n]),
                                 delta=(str(dp96[n] - dp95[n]) if dp95[n] is not None else None),
                                 new_composition=comp96[n],
                                 old_composition=(comp95[n] if dp95[n] is not None else None)))
    # thresholds for the new nested block lengths
    nested_lengths = sorted(int(c["n"]) for c in nested["candidates"])
    thresholds = {}
    for L in nested_lengths:
        sub = {k: v for k, v in blocks96.items() if k != L}
        dpm, _ = dp_run(sub)
        vL = blocks96[L]
        rows = {}
        for n in range(L, NMAX + 1):
            if dp96[n] is None:
                continue
            bestT = None; bestk = None
            for k in range(1, n // L + 1):
                m = n - k * L
                if dpm[m] is None:
                    continue
                T = (dp96[n] - dpm[m]) / Decimal(k)
                if bestT is None or T > bestT:
                    bestT = T; bestk = k
            if bestT is None:
                continue
            r = vL - bestT
            rows[n] = dict(T=str(bestT), required_drop=str(r), k=bestk)
        any_drop = sorted([n for n, r in rows.items() if Decimal(r["required_drop"]) <= Decimal("1e-100")])
        pos = sorted([(Decimal(r["required_drop"]), n) for n, r in rows.items()
                      if Decimal(r["required_drop"]) > Decimal("1e-100")])
        thresholds[str(L)] = dict(
            v=str(vL), any_strict_drop_improves=any_drop, n_any_drop=len(any_drop),
            min_positive_required_drop=(str(pos[0][0]) if pos else None),
            min_positive_at_n=(int(pos[0][1]) if pos else None),
            n_with_required_drop_le_2e_3=[dict(n=int(n), drop=str(d)) for d, n in pos if d <= Decimal("2e-3")],
            rows_nontrivial={str(n): r for n, r in rows.items() if Decimal(r["required_drop"]) <= Decimal("0.02")})
    # full thresholds for Phase95 records too (for comparison with rank1 bounds)
    # compute for the eight Phase95 record lengths (which are blocks in blocks95)
    p95_rec_lengths = sorted(int(r["n"]) for r in j01["records"])
    thr_rec = {}
    for L in p95_rec_lengths:
        if L not in blocks96:
            continue
        sub = {k: v for k, v in blocks96.items() if k != L}
        dpm, _ = dp_run(sub)
        vL = blocks96[L]
        # note: if L is a nested length, compare against nested value; else Phase95
        rows = {}
        for n in range(L, NMAX + 1):
            if dp96[n] is None:
                continue
            bestT = None
            for k in range(1, n // L + 1):
                m = n - k * L
                if dpm[m] is None:
                    continue
                T = (dp96[n] - dpm[m]) / Decimal(k)
                if bestT is None or T > bestT:
                    bestT = T
            if bestT is None:
                continue
            rows[n] = vL - bestT
        pos = sorted([(d, n) for n, d in rows.items() if d > Decimal("1e-100")])
        thr_rec[str(L)] = dict(v=str(vL),
                               any_strict_drop_improves=sorted([n for n, d in rows.items() if d <= Decimal("1e-100")]),
                               min_positive_required_drop=(str(pos[0][0]) if pos else None),
                               min_positive_at_n=(int(pos[0][1]) if pos else None))
    # rank1 additional-drop bounds from step 03
    r1 = json.loads((OUT / "03_rank1_analysis.json").read_text()) if (OUT / "03_rank1_analysis.json").exists() else None
    rank1_bounds = {}
    if r1:
        rec_by_key = {}
        for rec in j01["records"]:
            rec_by_key[(int(rec["A"][1:]), rec["B"])] = int(rec["n"])
        for key, pr in r1["pairs"].items():
            if not pr.get("is_record_pair"):
                continue
            nn = rec_by_key.get((pr["A"], pr["B"]))
            if nn is None:
                continue
            if pr.get("optimal_rank1_G") is not None:
                curG = pr["record_coordinate_G"]
                add = max(0.0, pr["optimal_rank1_G"] - curG)
                rank1_bounds[str(nn)] = dict(d_eff=pr["d_eff"], method="exhaustive",
                                             optimal_rank1_G=pr["optimal_rank1_G"],
                                             record_G=curG,
                                             additional_drop_max=add)
            else:
                rank1_bounds[str(nn)] = dict(
                    d_eff=pr["d_eff"], method="heuristic",
                    heuristic_G=pr["heuristic_best"]["G"],
                    record_G=pr["record_coordinate_G"],
                    heuristic_additional_drop=max(0.0, pr["heuristic_best"]["G"] - pr["record_coordinate_G"]),
                    rigorous_additional_drop_bound=pr["bound_rank1_G"] - pr["record_coordinate_G"])

    out = dict(phase=96, member="c7-e-w3", step="06_propagation_phase96",
               blocks95={str(k): str(v) for k, v in blocks95.items()},
               blocks96={str(k): str(v) for k, v in blocks96.items()},
               phase95_DP={str(n): dict(R_phi=str(dp95[n]), composition=comp95[n])
                           for n in range(1, NMAX + 1) if dp95[n] is not None},
               phase96_DP={str(n): dict(R_phi=str(dp96[n]), composition=comp96[n])
                           for n in range(1, NMAX + 1) if dp96[n] is not None},
               improved_vs_phase95=improved,
               improved_lengths=[x["n"] for x in improved],
               nested_thresholds=thresholds,
               phase95_record_thresholds=thr_rec,
               rank1_additional_drop_bounds=rank1_bounds,
               checks=checks, checks_total=len(checks),
               checks_passed=sum(1 for c in checks if c["ok"]),
               checks_failed=sum(1 for c in checks if not c["ok"]),
               wall_seconds=round(time.time() - t0, 2))
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    (OUT / "06_propagation_phase96.json").write_text(json.dumps(out, indent=1))
    (OUT / "06_phase96_tokens.json").write_text(json.dumps(
        {str(n): str(dp96[n]) for n in range(1, NMAX + 1) if dp96[n] is not None}, indent=1))
    print("improved lengths vs Phase95:", [x["n"] for x in improved], flush=True)
    for x in improved:
        print("  n", x["n"], "delta", str(Decimal(x["delta"]))[:22], "comp", x["new_composition"], flush=True)
    for L in nested_lengths:
        t = thresholds[str(L)]
        print("threshold L", L, "any-drop lowers", t["n_any_drop"], "lengths; smallest positive drop",
              t["min_positive_required_drop"], "at n", t["min_positive_at_n"], flush=True)
    print("VERDICT", out["verdict"], out["checks_passed"], "/", out["checks_total"],
          "wall", out["wall_seconds"], flush=True)


if __name__ == "__main__":
    main()
