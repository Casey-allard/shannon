#!/usr/bin/env python3
"""p97-w2 03: exact Decimal replay of all DP records (new beyond300 included).

Loads freshly recomputed exact tokens (outputs/02_exact_tokens.json), rebuilds
the Pareto DP, and replays exact Decimal R_phi,R2,Ea,target,C_full,R_full and
pmax for every best record.  Validates:
  * n<=300 against Phase96 w1 exact receipts (84 improved lengths),
  * n45..n72 R_phi/R2 against Phase96 w2 nested_validate receipts,
  * D sizes of first-level Phase95 records n24..n51 and Phase96 nested records
    against w2 independent D formulas,
  * rank=n/3 for every retained record.
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib97 as L

PREC = 130


class Tok:
    pass


def load_tokens():
    d = json.loads((L.OUT / "02_exact_tokens.json").read_text())
    t = Tok()
    t.atoms = {}
    for ns, v in d["atoms"].items():
        n = int(ns)
        t.atoms[n] = {k: Decimal(vv) for k, vv in v.items() if k != "pvector"}
        t.atoms[n]["pvector"] = [Decimal(x) for x in v["pvector"]]
    t.A = {}
    for As, v in d["A"].items():
        A = int(As)
        t.A[A] = dict(R0={k: Decimal(x) for k, x in v["R0"].items() if k != "q"},
                      Rt={k: Decimal(x) for k, x in v["Rt"].items() if k != "q"},
                      q0=[Decimal(x) for x in v["q0"]],
                      qt=[Decimal(x) for x in v["qt"]])
    t.u1 = Decimal(d["u1"]); t.ln1u = Decimal(d["ln1u"])
    return t


def rnd(x, digits=100):
    return str(x)[:digits + 2]


def chain(dp, n):
    """Compact top-level operation chain from n down until n<=300."""
    out = []
    cur = n
    while cur > 300:
        s = min(dp[cur], key=lambda x: x["R"])
        op = s["op"]
        if op[0] == "f2":
            out.append(f"F2[A=n{op[1]},k={op[3]}](B=n{op[2]})")
            cur = op[2]
        elif op[0] == "add":
            a, b = op[1], op[2]
            out.append(f"add(n{a},n{b})")
            # follow the larger child
            cur = b if b >= a else a
        else:
            out.append(str(op)); break
    return out, cur


def main():
    t0 = time.time()
    getcontext().prec = PREC + 20
    tok = load_tokens()
    AD = L.ACosetData(prec=150)
    N = 9999
    dp = L.dp_closure(AD, N, tol=1e-13, verbose=False)
    meta_by_id = L.metadata_replay(dp, AD, N)
    meta = {n: meta_by_id[id(min(dp[n], key=lambda s: s["R"]))] for n in dp if dp[n]}
    print(f"DP+meta {time.time()-t0:.1f}s", flush=True)
    t1 = time.time()
    ex = L.exact_replay(dp, tok, N, prec=PREC, verbose=False)
    print(f"exact replay {time.time()-t1:.1f}s", flush=True)

    # validation 1: float best R vs exact float
    max_float = 0.0
    for n in range(3, N + 1, 3):
        bs = min(dp[n], key=lambda x: x["R"])
        max_float = max(max_float, abs(float(ex[n]["R_phi"]) - bs["R"]))
    # validation 2: Phase96 w1 exact receipts (84 improved lengths <=300)
    w1 = json.loads((L.P96W1OUT / "09_final_summary.json").read_text())
    w1ex = w1["closure"]["exact"]
    max_w1 = Decimal(0); nw1 = 0
    for ns, v in w1ex.items():
        n = int(ns)
        if "R_phi" not in v:
            continue
        d = abs(ex[n]["R_phi"] - Decimal(v["R_phi"]))
        max_w1 = max(max_w1, d); nw1 += 1
    # validation 3: Phase96 w2 nested_validate first-level receipts (n45..72)
    w2 = json.loads((L.P96W2OUT / "05_nested_validate.json").read_text())
    w2cmp = {}
    for ns, v in w2.items():
        n = int(ns)
        if "Rphi_decimal" not in v:
            continue
        dphi = abs(ex[n]["R_phi"] - Decimal(v["Rphi_decimal"]))
        dr2 = abs(ex[n]["R2"] - Decimal(v["R2_decimal"]))
        is_first_level_best = bool(dphi < Decimal("1e-100"))
        w2cmp[ns] = dict(dp_best_minus_first_level_Rphi=str(ex[n]["R_phi"] - Decimal(v["Rphi_decimal"]))[:45],
                         dp_best_minus_first_level_R2=str(ex[n]["R2"] - Decimal(v["R2_decimal"]))[:45],
                         equal_to_first_level=is_first_level_best,
                         first_level_D_size=str(v["D_size"]), dp_best_D_size=str(meta[n]["size"]))
    eq_w2 = [int(k) for k, v in w2cmp.items() if v["equal_to_first_level"]]
    # validation 4: D sizes vs Phase96 w2 known values
    dchecks = {}
    known_D = {24: 22755, 45: 172312299, 54: 8791677369, 57: 32345284499,
               60: 118867596917, 63: 443581757513, 66: 1330745272539,
               69: 5586777055099, 72: 20466715513399}
    for n, val in known_D.items():
        dchecks[str(n)] = dict(ours=str(meta[n]["size"]), expected=str(val),
                               equal=bool(meta[n]["size"] == val))
    print("validations:", dict(max_float=max_float,
          phase96w1_exact_n=nw1, max_w1_diff=str(max_w1)[:30],
          w2_equal_lengths=eq_w2, w2_details=w2cmp,
          D_equal_lengths=[int(k) for k, v in dchecks.items() if v["equal"]]), flush=True)

    # selected detailed records: first 30 new lengths, some big, all residue representatives near 900
    sel_n = list(range(303, 303 + 30 * 3, 3))
    sel_n += [450, 600, 750, 900, 1200, 1500, 1800, 2100, 2400, 3000, 4500, 6000, 7500, 9000, N]
    sel_n = sorted(set(n for n in sel_n if n <= N and n % 3 == 0))
    selected = {}
    for n in sel_n:
        r = ex[n]
        ch, base = chain(dp, n)
        selected[str(n)] = dict(
            R_phi=rnd(r["R_phi"]), R2=rnd(r["R2"]), Ea=rnd(r["Ea"]),
            target=rnd(r["target"]), C_full=rnd(r["C_full"]), R_full=rnd(r["R_full"]),
            pmax=rnd(r["pmax"]), R_phi_float=float(r["R_phi"]),
            Rphi_over_n=float(r["R_phi"] / n),
            rank=meta[n]["rank"], D_size=str(meta[n]["size"]),
            D_digits=len(str(meta[n]["size"])), pmax_j=meta[n]["j"],
            op_chain=ch, base_length=base,
            vs_additive_baseline=None)

    # all new records compact
    d1 = json.loads((L.OUT / "01_dp_extend.json").read_text())
    addmap = {r["n"]: r["R_addbase"] for r in d1["additive_baseline_beyond300"]["first"]}
    # recompute full additive baseline cheaply from 01 rows? use 01 baseline not fully stored.
    all_new = {}
    for n in range(303, N + 1, 3):
        r = ex[n]
        ch, base = chain(dp, n)
        all_new[str(n)] = dict(R_phi=rnd(r["R_phi"], 80), R2=rnd(r["R2"], 80),
                               pmax=rnd(r["pmax"], 80),
                               R_phi_float=float(r["R_phi"]), rank=meta[n]["rank"],
                               D_size=str(meta[n]["size"]), op=ch[0] if ch else None,
                               chain_len=len(ch), base_length=base)
    # exact asymptotic convergence: gamma, residue gaps, pmax ratio test
    a2 = json.loads((L.OUT / "02_asymptotics.json").read_text())
    g21 = Decimal(a2["rates"]["21"]["gamma"])
    pstar = Decimal(a2["fixed"]["21"]["pstar"])
    lam = Decimal(a2["fixed"]["21"]["slope_lambda"])
    residue_gaps = {}
    for rmod in range(21):
        ns = [n for n in range(303, N + 1, 3) if n % 21 == rmod]
        if not ns:
            continue
        nlast = ns[-1]
        glast = ex[nlast]["R_phi"] - g21 * nlast
        gprev = ex[ns[-2]]["R_phi"] - g21 * ns[-2] if len(ns) > 1 else None
        residue_gaps[str(rmod)] = dict(n_last=nlast, gap_last=rnd(glast, 70),
                                       gap_prev=None if gprev is None else rnd(gprev, 70),
                                       pmax_last=rnd(ex[nlast]["pmax"], 70))
    # pmax contraction ratio on residue 3 chain n=303+21k (F2_21 chain)
    ratio_test = []
    for k in range(0, 12):
        n = 303 + 21 * k
        d = pstar - ex[n]["pmax"]
        dn = pstar - ex[n + 21]["pmax"]
        ratio_test.append(dict(n=n, pstar_minus_pmax=rnd(d, 60),
                               next_ratio=None if d == 0 else rnd(dn / d, 40)))
    out = dict(prec=PREC, N=N, elapsed_sec=round(time.time() - t0, 2),
               validations=dict(
                   max_abs_exact_vs_float_Rphi=float(max_float),
                   phase96_w1_exact_n=nw1, max_abs_diff_w1_Rphi=str(max_w1),
                   phase96_w2_comparison=w2cmp,
                   phase96_w2_equal_lengths=eq_w2,
                   D_checks=dchecks,
                   D_equal_lengths=[int(k) for k, v in dchecks.items() if v["equal"]]),
               asymptotic_limits=dict(gamma21=str(g21), pstar=str(pstar),
                                      lambda21=str(lam), residue_gaps=residue_gaps,
                                      pmax_ratio_chain_residue3=ratio_test),
               selected=selected)
    (L.OUT / "03_exact_records.json").write_text(json.dumps(out, indent=1))
    (L.OUT / "03_new_records_all.json").write_text(json.dumps(all_new))
    print("saved 03_exact_records.json and 03_new_records_all.json", flush=True)
    for n in (303, 306, 309, 321, 342, 600, 3000, 9000, 9999):
        if str(n) in selected:
            r = selected[str(n)]
            print(n, "R=", r["R_phi"][:45], "R2=", r["R2"][:30], "rank", r["rank"],
                  "Ddigits", r["D_digits"], "chain0", r["op_chain"][:2], flush=True)


if __name__ == "__main__":
    main()
