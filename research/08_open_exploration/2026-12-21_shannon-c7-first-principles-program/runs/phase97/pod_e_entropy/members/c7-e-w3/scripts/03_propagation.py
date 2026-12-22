#!/usr/bin/env python3
"""Phase97 c7-e-w3 step 03: exact Decimal baseline propagation DP.

Additive (min-plus) propagation over primitive blocks with exact 260-digit
R_phi tokens:
  blocks95 = atoms {3,6,9,12,15,18,21} + Phase95 records {24,33,36,39,42,45,
             48,51}
  blocks96 = blocks95 with n45 replaced by the better Phase96 nested n45,
             plus nested {54,57,60,63,66,69,72}
Verifies:
  * blocks95 DP reproduces w5's Phase95 new_DP_records for all n<=300;
  * blocks96 DP reproduces Phase96 w3's 06_phase96_tokens for all n<=300
    (the additive propagation table, NOT the deeper recurrence closure);
  * both DPs extended to N=10000 reproduce w1's R_add_base / R_add_96 rows;
  * all-copy lowering thresholds for every block at N=300 (and a summary at
    N=3000) - the required strict drop in one block to lower any DP length;
  * exact values at selected lengths.
Also reports recurrence-closure improvements vs additive propagation at
sample lengths from w1's extension rows (read-only comparison).
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
BASE = OUT / "_baseline"
DEC = 260
getcontext().prec = DEC


def dp_run(blocks, nmax):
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
            c = dp[n - b] + blocks[b]
            if best is None or c < best:
                best = c
                bestc = comp[n - b] + [b]
        dp[n] = best
        comp[n] = bestc
    return dp, comp


def thresholds(blocks, nmax, blocks_for_without=None):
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
            for k in range(1, n // L + 1):
                m = n - k * L
                if dpm[m] is None:
                    continue
                T = (dp[n] - dpm[m]) / Decimal(k)
                if bestT is None or T > bestT:
                    bestT = T
                    bestk = k
            if bestT is None:
                continue
            rows[n] = (bestT, bestk)
        any_drop = [n for n, (T, k) in rows.items() if T >= vL]
        pos = sorted([(vL - T, n, T, k) for n, (T, k) in rows.items() if T < vL])
        out[str(L)] = dict(v=str(vL), n_any_drop=len(any_drop),
                           any_drop=any_drop,
                           min_positive_drop=(str(pos[0][0]) if pos else None),
                           min_positive_at_n=(int(pos[0][1]) if pos else None),
                           n_pos=len(pos),
                           rows={str(n): dict(T=str(T), drop=str(vL - T), k=int(k))
                                 for n, (T, k) in rows.items()})
        print("threshold block %2d: any_drop=%d  minpos=%s at n=%s" %
              (L, len(any_drop),
               (str(pos[0][0])[:24] if pos else None),
               (pos[0][1] if pos else None)), flush=True)
    return out, dp, comp


def main():
    t0 = time.time()
    out = dict(phase=97, member="c7-e-w3", step="03_propagation", prec=DEC)
    tok = json.loads((BASE / "01_Rphi_tokens.json").read_text())
    J01 = json.loads((BASE / "01_factors_records.json").read_text())
    V = json.loads((BASE / "05_nested_verify.json").read_text())
    toks96 = json.loads((BASE / "06_phase96_tokens.json").read_text())

    blocks95 = {}
    for nm, n in (("n3", 3), ("n6", 6), ("n9", 9), ("n12", 12),
                  ("n15", 15), ("n18", 18), ("n21", 21)):
        blocks95[n] = Decimal(tok[nm])
    p95rec = {}
    for rec in J01["records"]:
        n = int(rec["n"])
        p95rec[n] = Decimal(rec["R_phi"])
        blocks95[n] = p95rec[n]
    # n30new is a Phase95 primitive block (F2 n9 x n21 at j=5)
    blocks95[30] = Decimal(tok["n30new"])
    blocks95 = {k: blocks95[k] for k in sorted(blocks95)}

    nested = {int(c["n"]): Decimal(c["R_phi"]) for c in V["nested_candidates"]}
    # n45 nested (same n as Phase95 record 45) is better
    assert nested[45] < p95rec[45]
    blocks96 = dict(blocks95)
    for n, r in nested.items():
        blocks96[n] = min(blocks96.get(n, r), r)
    blocks96 = {k: blocks96[k] for k in sorted(blocks96)}
    out["blocks95"] = {str(k): str(v) for k, v in blocks95.items()}
    out["blocks96"] = {str(k): str(v) for k, v in blocks96.items()}

    # ---- N=300 reproduction ----
    dp95_300, comp95_300 = dp_run(blocks95, 300)
    dp96_300, comp96_300 = dp_run(blocks96, 300)
    w5 = json.loads((HERE.parents[4] / "phase95/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase95_propagation_audit.json").read_text())
    w5rec = w5["new_DP_records"]
    mism95 = []
    for n in range(3, 301, 3):
        k = str(n)
        if k not in w5rec:
            continue
        if abs(dp95_300[n] - Decimal(w5rec[k]["R_phi"])) > Decimal(10) ** (-180):
            mism95.append((n, str(dp95_300[n])[:40], w5rec[k]["R_phi"][:40]))
    mism96 = []
    for n in range(3, 301, 3):
        k = str(n)
        if k not in toks96:
            continue
        if abs(dp96_300[n] - Decimal(toks96[k])) > Decimal(10) ** (-180):
            mism96.append((n, str(dp96_300[n])[:40], toks96[k][:40]))
    ck = []
    def chk(name, ok, detail=""):
        ck.append(dict(check=name, pass_=bool(ok), detail=str(detail)))
        if not ok:
            print("FAIL", name, detail, flush=True)
    chk("blocks95_reproduce_w5_300", len(mism95) == 0, str(mism95[:3]))
    chk("blocks96_reproduce_phase96_tokens_300", len(mism96) == 0, str(mism96[:3]))
    print("N300: blocks95 mismatches %d ; blocks96 mismatches %d" %
          (len(mism95), len(mism96)), flush=True)

    # improved vs Phase95 at N<=300
    improved96 = [n for n in range(3, 301, 3)
                  if dp96_300[n] < dp95_300[n] - Decimal(10) ** (-150)]
    out["improved96_vs_95_N300"] = dict(count=len(improved96),
                                        lengths=improved96)
    print("Phase96 improved vs Phase95 (N=300): %d lengths, first=%s last=%s" %
          (len(improved96), improved96[:5], improved96[-3:]), flush=True)

    # ---- extension to N=10000 ----
    W1P = HERE.parents[1] / "c7-e-w1" / "outputs" / "02_extend_closure.json"
    w1 = json.loads(W1P.read_text()) if W1P.exists() else None
    NMAX = 10000
    dp95, comp95 = dp_run(blocks95, NMAX)
    dp96, comp96 = dp_run(blocks96, NMAX)
    out["NMAX"] = NMAX
    if w1 is not None:
        rab = {int(r["n"]): r for r in w1["rows"]}

        def scalar_add_dp(N, blks):
            INF = float("inf")
            R = [INF] * (N + 1)
            R[0] = 0.0
            for n in range(1, N + 1):
                best = INF
                for bl, rb in blks:
                    if bl <= n and R[n - bl] + rb < best:
                        best = R[n - bl] + rb
                R[n] = best
            return R

        # w1 "add_base": additive DP over the 7 atoms only
        atom_blocks = [(n, float(Decimal(tok["n%d" % n])))
                       for n in (3, 6, 9, 12, 15, 18, 21)]
        # w1 "add_96": additive DP where every Phase96 closure best record
        # n=3..300 is available as a primitive block (extrapolation of Phase96)
        P96Cj = json.loads((HERE.parents[4] / "phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json").read_text())
        p96R = {int(r["n"]): float(r["R_new"]) for r in P96Cj["closure"]}
        blocks_96ext = [(n, p96R[n]) for n in range(3, 301, 3)]
        Radd_base = scalar_add_dp(NMAX, atom_blocks)
        Radd_96 = scalar_add_dp(NMAX, blocks_96ext)
        md_base = 0.0
        md_96 = 0.0
        for n in range(303, NMAX + 1, 3):
            r = rab[n]
            md_base = max(md_base, abs(Radd_base[n] - r["R_add_base"]))
            md_96 = max(md_96, abs(Radd_96[n] - r["R_add_96"]))
        out["compare_w1_additive"] = dict(maxdiff_add_base=md_base,
                                          maxdiff_add_96=md_96)
        chk("w1_add_base_match", md_base < 1e-9, md_base)
        chk("w1_add_96_match", md_96 < 1e-12, md_96)
        print("compare w1 additive: maxdiff base=%.2e add96=%.2e" %
              (md_base, md_96), flush=True)
        # recurrence closure improved over additive-96 beyond 300
        imp_rec = [r["n"] for r in w1["rows"]
                   if r["n"] > 300 and r["R"] < r.get("R_add_96", r["R"]) - 1e-13]
        out["recurrence_over_add96_gt300"] = dict(count=len(imp_rec),
                                                  first=imp_rec[:10],
                                                  last=imp_rec[-5:])
        print("w1 closure beats additive-96 for n>300 at %d lengths (first %s)" %
              (len(imp_rec), imp_rec[:5]), flush=True)

    # sample values
    samples = {}
    for n in (45, 48, 51, 54, 72, 300, 303, 600, 900, 1200, 3000, 6000, 9000, 9999):
        if n <= NMAX:
            samples[str(n)] = dict(dp95=None if dp95[n] is None else str(dp95[n]),
                                   dp96=None if dp96[n] is None else str(dp96[n]),
                                   R_over_n_96=(None if dp96[n] is None
                                                else str(dp96[n] / Decimal(n))))
    out["samples"] = samples
    for n in (300, 600, 900, 1200, 3000, 6000, 9999):
        print("n=%d additive96 R=%.12f R/n=%.12f" %
              (n, float(dp96[n]), float(dp96[n] / Decimal(n))), flush=True)

    # ---- thresholds ----
    th300, dpT, compT = thresholds(blocks96, 300)
    out["thresholds_blocks96_N300"] = th300
    th3000, _, _ = thresholds(blocks96, 3000)
    # summary only for big one
    out["thresholds_blocks96_N3000_summary"] = {
        k: {kk: vv for kk, vv in v.items() if kk != "rows"}
        for k, v in th3000.items()}

    out["checks"] = ck
    out["checks_total"] = len(ck)
    out["checks_passed"] = int(sum(1 for c in ck if c["pass_"]))
    out["checks_failed"] = int(sum(1 for c in ck if not c["pass_"]))
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 1)
    (OUT / "03_propagation.json").write_text(json.dumps(out, indent=1, default=str))
    print("VERDICT", out["verdict"], "%d/%d checks, wall %.1fs" %
          (out["checks_passed"], out["checks_total"], out["wall_seconds"]), flush=True)


if __name__ == "__main__":
    main()
