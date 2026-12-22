#!/usr/bin/env python3
"""Phase97 c7-e-w3 step 02: exact Decimal replay of the recurrence records.

Independently rebuilds, from the exact atoms (own D caches + 260-digit
R_phi tokens) and the exact q/Delta/R tables of step 01:
  * all seven atom records (R_phi, pmax, argmax, rank, D);
  * all eight Phase95 single-column records as F2(atom or additive atom)
    exact R_phi/rank/D/pnz, compared with the Phase95 260-digit tokens and
    coordinate pnz arrays;
  * the Phase95 n30new record (= F2(atom n9, A=n21, j=5)) exact;
  * all 16 Phase96 nested pair predictions (8 source records x A in {12,21})
    exact R_phi/D against the Phase96 w3 receipts;
  * the nine Phase96 nested candidates (n45,n54 two options,n57,...,n72):
    exact R_phi, pmax, rank, D, compared with 05_nested_verify tokens and
    Phase96 closure pmax;
  * every recipe chain published by Phase97 w1 (outputs/02_extend_closure)
    as an exact Decimal recurrence evaluation: R, final pmax, and per-op
    pmax_after vs the published floats; compares exact R with w5's
    extension_R_records for n <= 1200 when present.
Writes outputs/02_exact_records.json and prints a summary.
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import reclib as RC

OUT = HERE.parent / "outputs"
BASE = OUT / "_baseline"
DEC = 140
getcontext().prec = DEC

CHECKS = []
def ck(name, ok, detail=""):
    CHECKS.append(dict(check=name, pass_=bool(ok), detail=str(detail)))
    if not ok:
        print("FAIL", name, detail, flush=True)


def close(a, b, tol=Decimal(10) ** (-110)):
    return abs(Decimal(a) - Decimal(b)) < tol


def main():
    t0 = time.time()
    out = dict(phase=97, member="c7-e-w3", step="02_exact_records", prec=DEC)

    # ---------- atoms ----------
    atoms = {}
    brief_pmax = {3: 0.2547493210370669, 6: 0.38613105376323537,
                  9: 0.38613105376323537, 12: 0.45388848535858317,
                  15: 0.481911802090259, 18: 0.4968534945908336,
                  21: 0.4968534945908336}
    for n in (3, 6, 9, 12, 15, 18, 21):
        r = RC.atom(n)
        atoms[n] = r
        dpm = abs(float(r.pmax) - brief_pmax[n])
        ck(f"atom_pmax_n{n}", dpm < 2e-15, dpm)
        print("atom n%d R=%.16f pmax=%.16f argmax=%d rank=%d D=%d" %
              (n, float(r.R), float(r.pmax), r.argmax, r.rank, r.D), flush=True)
    out["atoms"] = {str(n): r.brief() for n, r in atoms.items()}

    # ---------- useful atomic building blocks ----------
    n24new = RC.f2(atoms[3], 21, 1)        # y=B=n3 first, x=A=n21 last
    n24old = RC.additive(atoms[21], atoms[3])  # Phase95 blockdiag n21 then n3
    n27old = RC.additive(atoms[18], atoms[9])  # Phase95 blockdiag n18 then n9
    n30new = RC.f2(atoms[9], 21, 1, j=5)   # Phase95 n30new uses coordinate j=5 (tie with 4 but different unweighted count)
    out["building_blocks"] = dict(n24new=n24new.brief(), n24old=n24old.brief(),
                                  n27old=n27old.brief(), n30new=n30new.brief())
    ck("n24new_D", n24new.D == 22755, n24new.D)
    ck("n24new_rank", n24new.rank == 8, n24new.rank)
    ck("n24old_D", n24old.D == 23163, n24old.D)
    ck("n27old_D", n27old.D == 97243, n27old.D)
    ck("n30new_D", n30new.D == 355543, n30new.D)
    print("n24new D=%d rank=%d R=%.15f" % (n24new.D, n24new.rank, float(n24new.R)))
    print("n24old D=%d ; n27old D=%d ; n30new D=%d R=%.15f" %
          (n24old.D, n27old.D, n30new.D, float(n30new.R)))

    # ---------- Phase95 eight records ----------
    J01 = json.loads((BASE / "01_factors_records.json").read_text())
    REC95 = {int(r["n"]): r for r in J01["records"]}
    # build the 8 phase95 records as recurrence nodes
    p95 = {}
    p95[24] = n24new
    p95[33] = RC.f2(atoms[21], 12, 1)
    p95[36] = RC.f2(atoms[15], 21, 1)
    p95[39] = RC.f2(atoms[18], 21, 1)
    p95[42] = RC.f2(atoms[21], 21, 1)
    p95[45] = RC.f2(n24old, 21, 1)
    p95[48] = RC.f2(n27old, 21, 1)
    p95[51] = RC.f2(n30new, 21, 1)
    rep95 = {}
    for n, r in p95.items():
        exp = REC95[n]
        dR = abs(r.R - Decimal(exp["R_phi"]))
        ck(f"p95_n{n}_R", dR < Decimal(10) ** (-100), dR)
        ck(f"p95_n{n}_D", r.D == int(exp["D"]), f"{r.D} vs {exp['D']}")
        ck(f"p95_n{n}_rank", r.rank == int(exp["rank"]), f"{r.rank} vs {exp['rank']}")
        rep95[str(n)] = dict(R=str(r.R), R_float=float(r.R), diff_vs_token=str(dR),
                             pmax=str(r.pmax), pmax_float=float(r.pmax),
                             argmax=r.argmax, rank=r.rank, D=r.D,
                             D_expected=int(exp["D"]))
        print("p95 n%d R=%.16f diff=%.2e D=%d(arg %d) rank=%d pmax=%.15f" %
              (n, float(r.R), float(dR), r.D, int(exp["D"]), r.rank,
               float(r.pmax)), flush=True)
    out["phase95_records"] = rep95

    # compare full pnz arrays with Phase96 w3 record_coord (260 digits)
    V = json.loads((BASE / "05_nested_verify.json").read_text())
    rc = V["record_coord"]
    pnz_cmp = {}
    for n, r in p95.items():
        exp = [Decimal(x) for x in rc[str(n)]["pnz"]]
        md = max(abs(r.pnz[k] - exp[k]) for k in range(r.n))
        pnz_cmp[str(n)] = str(md)
        ck(f"p95_n{n}_pnz", md < Decimal(10) ** (-100), md)
        ck(f"p95_n{n}_Dtot", r.D == int(rc[str(n)]["Dtot"]),
           f"{r.D} vs {rc[str(n)]['Dtot']}")
    out["phase95_pnz_diff_vs_phase96_w3"] = pnz_cmp

    # ---------- all 16 nested pair predictions ----------
    pairs = V["pairs"]
    pair_out = []
    md = 0
    for pr in pairs:
        Bn = int(pr["B_n"])
        A = int(pr["A"])
        r = RC.f2(p95[Bn], A, 1)
        dR = abs(r.R - Decimal(pr["R_phi"]))
        md = max(md, dR)
        ck(f"pair_B{Bn}_A{A}_R", dR < Decimal(10) ** (-100), dR)
        ck(f"pair_B{Bn}_A{A}_D", r.D == int(pr["D"]), f"{r.D} vs {pr['D']}")
        pair_out.append(dict(B_n=Bn, A=A, n_out=int(pr["n_out"]),
                             R=str(r.R), R_float=float(r.R),
                             diff_vs_token=str(dR), D=r.D,
                             D_token=int(pr["D"]), pmax=str(r.pmax),
                             pmax_float=float(r.pmax), argmax=r.argmax,
                             rank=r.rank, best_j=int(pr["best_j"])))
    out["nested_pairs"] = pair_out
    print("16 nested pairs exact: max |dR| =", md, flush=True)

    # ---------- Phase96 first-level nested candidates (from Phase95 records) ----------
    # These are the eight nested candidates of Phase96 05_nested_verify:
    # B' in the eight PHASE95 records, A' in {n21,n12}, best coordinate.
    first_nodes = {
        45: RC.f2(p95[24], 21, 1),
        54: RC.f2(p95[42], 12, 1),
        57: RC.f2(p95[36], 21, 1),
        60: RC.f2(p95[39], 21, 1),
        63: RC.f2(p95[42], 21, 1),
        66: RC.f2(p95[45], 21, 1),
        69: RC.f2(p95[48], 21, 1),
        72: RC.f2(p95[51], 21, 1),
    }
    # closure-improved candidates: n66 and n69 etc can themselves be built on
    # the improved n45 (second-level tower), as in Phase96 w1 05_nested_closure.
    n45new = first_nodes[45]
    closure_nodes = {
        45: n45new,
        54: first_nodes[54],
        57: first_nodes[57],
        60: first_nodes[60],
        63: first_nodes[63],
        66: RC.f2(n45new, 21, 1),
        69: first_nodes[69],
        72: first_nodes[72],
    }
    # expected tokens from Phase96 05_nested_verify nested_candidates (8 first-level)
    NC = {int(c["n"]): c for c in V["nested_candidates"]}
    # Phase96 closure pmax for best states
    P96C = HERE.parents[4] / "phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json"
    pmax96 = {}
    if P96C.exists():
        cj = json.loads(P96C.read_text())
        for r in cj["improved"]:
            pmax96[int(r["n"])] = r["pmax"]
    first_out = {}
    for n, r in first_nodes.items():
        c = NC[n]
        dR = abs(r.R - Decimal(c["R_phi"]))
        ck(f"first_nested_n{n}_R", dR < Decimal(10) ** (-100), dR)
        ck(f"first_nested_n{n}_D", r.D == int(c["D"]), f"{r.D} vs {c['D']}")
        ck(f"first_nested_n{n}_rank", r.rank == int(c["rank"]),
           f"{r.rank} vs {c['rank']}")
        rec = dict(n=n, R=str(r.R), R_float=float(r.R), pmax=str(r.pmax),
                   pmax_float=float(r.pmax), argmax=r.argmax, rank=r.rank,
                   D=r.D, diff_vs_token=str(dR), D_token=int(c["D"]),
                   pmax_expected_of_B=float(Decimal(c["pnz"])))
        first_out[str(n)] = rec
        print("first-nested n%d R=%.16f diff=%.2e pmax=%.16f rank=%d D=%d" %
              (n, float(r.R), float(dR), float(r.pmax), r.rank, r.D), flush=True)
    out["phase96_first_level_nested"] = first_out

    # closure tokens from Phase96 w1 05_nested_closure.json (exact 260-digit)
    P96C = HERE.parents[4] / "phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json"
    closure_exact = {}
    if P96C.exists():
        cj = json.loads(P96C.read_text())
        for k, v in cj.get("exact", {}).items():
            if "Rphi" in v:
                closure_exact[int(k)] = v
        for r in cj.get("improved", []):
            pmax96[int(r["n"])] = r["pmax"]
    closure_out = {}
    for n, r in closure_nodes.items():
        rec = dict(n=n, R=str(r.R), R_float=float(r.R), pmax=str(r.pmax),
                   pmax_float=float(r.pmax), argmax=r.argmax, rank=r.rank,
                   D=r.D)
        if n in closure_exact:
            v = closure_exact[n]
            dR = abs(r.R - Decimal(v["Rphi"]))
            ck(f"closure_n{n}_R", dR < Decimal(10) ** (-100), dR)
            rec["diff_vs_closure_token"] = str(dR)
            if "pmax" in v:
                dpm = abs(r.pmax - Decimal(v["pmax"]))
                ck(f"closure_n{n}_pmax", dpm < Decimal(10) ** (-100), dpm)
                rec["diff_pmax_vs_closure"] = str(dpm)
        rec["expected_first_level_note"] = (
            "Phase96 first-level token" if n != 66 else
            "second-level tower from improved n45; NC n66 is first-level from Phase95 n45")
        closure_out[str(n)] = rec
        print("closure n%d R=%.16f pmax=%.16f rank=%d D=%d" %
              (n, float(r.R), float(r.pmax), r.rank, r.D), flush=True)
    out["phase96_closure_candidates"] = closure_out

    n54_alt = RC.f2(p95[33], 21, 1)
    out["n54_alt_B33_A21"] = dict(n=n54_alt.n, R=str(n54_alt.R),
                                   R_float=float(n54_alt.R),
                                   rank=n54_alt.rank, D=n54_alt.D)
    ck("n54_best_beats_alt", closure_nodes[54].R < n54_alt.R,
       f"{float(closure_nodes[54].R)} vs {float(n54_alt.R)}")
    print("n54 alt (B33,A21) R=%.16f D=%d (best %.16f)" %
          (float(n54_alt.R), n54_alt.D, float(closure_nodes[54].R)), flush=True)

    # ---------- Phase97 w1 extension recipes, exact replay ----------
    W1 = HERE.parents[1] / "c7-e-w1" / "outputs" / "02_extend_closure.json"
    w5 = HERE.parents[1] / "c7-e-w5" / "outputs" / "ptc_phase97_recurrence_audit.json"
    ext_out = {}
    if W1.exists():
        w1 = json.loads(W1.read_text())
        w5ext = {}
        if w5.exists():
            w5j = json.loads(w5.read_text())
            for e in w5j.get("extension_R_records", []):
                w5ext[int(e["n"])] = e
        recs = w1["recipes"]
        mdR = 0.0
        for k, rc_ in sorted(recs.items(), key=lambda kv: int(kv[0])):
            n = int(k)
            chains = rc_["chains"]
            # each chain is a seed atom + F2 ops; the full state is the
            # additive product (sum R, max pmax, concat coordinates) of chains
            total = None
            pm_ok = True
            pm_maxdiff = 0.0
            chain_info = []
            for ch in chains:
                seed = int(ch["seed"])
                r = RC.atom(seed)
                for op in ch["ops"]:
                    A = int(op["A"][1:])
                    # argk only records the best x-coordinate for the next step
                    r = RC.f2(r, A, 1)
                    dpm = abs(float(r.pmax) - float(op["pmax_after"]))
                    pm_maxdiff = max(pm_maxdiff, dpm)
                    pm_ok = pm_ok and dpm < 2e-13
                chain_info.append(dict(seed=seed, n_ops=len(ch["ops"]),
                                       n=r.n, pmax_float=float(r.pmax)))
                total = r if total is None else RC.additive(total, r)
            r = total
            dR = abs(float(r.R) - float(rc_["R"]))
            mdR = max(mdR, dR)
            ck(f"w1recipe_n{n}_R", dR < 5e-9, dR)
            ck(f"w1recipe_n{n}_pmax", pm_ok, pm_maxdiff)
            ck(f"w1recipe_n{n}_n", r.n == n, r.n)
            er = dict(n=n, n_chains=len(chains), chains=chain_info,
                      R=str(r.R), R_float=float(r.R), R_w1=float(rc_["R"]),
                      absdiff_R_vs_w1=float(dR),
                      pmax=str(r.pmax), pmax_float=float(r.pmax),
                      absdiff_pmax_vs_w1=float(abs(float(r.pmax) - float(rc_["pmax"]))),
                      pmax_after_maxdiff=pm_maxdiff,
                      rank=r.rank, D=r.D)
            if n in w5ext:
                e = w5ext[n]
                d5 = abs(r.R - Decimal(e["R_decimal"]))
                er["diff_vs_w5_decimal"] = str(d5)
                er["w5_decimal_prefix"] = str(e["R_decimal"])[:60]
                ck(f"w1recipe_n{n}_w5", d5 < Decimal(10) ** (-100), d5)
            ext_out[str(n)] = er
            print("recipe n%d chains=%d Rdiff_w1=%.2e pmaxdiff=%.2e rank=%d D=%d" %
                  (n, len(chains), dR,
                   abs(float(r.pmax) - float(rc_["pmax"])), r.rank, r.D), flush=True)
        out["w1_recipes_exact"] = ext_out
        out["w1_recipes_maxdiff_R"] = float(mdR)
        print("w1 recipes: %d, max |dR| = %.2e" % (len(ext_out), mdR), flush=True)

    out["checks"] = CHECKS
    out["checks_total"] = len(CHECKS)
    out["checks_passed"] = int(sum(1 for c in CHECKS if c["pass_"]))
    out["checks_failed"] = int(sum(1 for c in CHECKS if not c["pass_"]))
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 1)
    (OUT / "02_exact_records.json").write_text(json.dumps(out, indent=1, default=str))
    print("VERDICT", out["verdict"], "%d/%d checks, wall %.1fs" %
          (out["checks_passed"], out["checks_total"], out["wall_seconds"]), flush=True)


if __name__ == "__main__":
    main()
