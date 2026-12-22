#!/usr/bin/env python3
"""Phase96 c7-e-w1: assemble final summary JSON from all outputs."""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def load(name):
    p = OUT / name
    return json.loads(p.read_text()) if p.exists() else None


def main():
    exact_small = load("01_exact_small.json")
    nested_coord = load("02_nested_coord.json")
    sa = load("03_sa_ils.json")
    relaxed = load("04_exact_relaxed.json")
    closure = load("05_nested_closure.json")
    receipts = load("06_nested_candidates.json")
    pairwise = load("07_pairwise_generalU.json")
    verify = load("08_verify_formula.json")

    summary = dict(
        phase=96, member="c7-e-w1", role="multi-column/rank1 functional search, nested F2 closure, exact nested receipts",
        exact_small_rank1={},
        exact_small_relaxed={},
        sa_ils_large={},
        pairwise_generalU=pairwise,
        nested_single_column=[],
        nested_exact_receipts=[],
        closure={},
        verification=verify,
    )
    if exact_small:
        for B, r in exact_small["results"].items():
            summary["exact_small_rank1"][B] = dict(
                d_eff=r["d_eff"], N=r["size"], pnz_best=r["best_coord"]["pnz"],
                gain21=r["n21"]["gain_max"], R21_min=r["n21"]["Rmin"],
                argmax21_full=r["n21"]["argmax_full"],
                gain12=r["n12"]["gain_max"], R12_min=r["n12"]["Rmin"],
                M1=r["good_mass"]["M1"])
    if relaxed:
        for B, r in relaxed["results"].items():
            summary["exact_small_relaxed"][B] = dict(
                pnz_best=r["pnz_best"],
                S21=r["n21"]["S_max"], S21_leq=bool(r["n21"]["S_max"] <= r["pnz_best"] + 1e-12),
                P1_21=r["n21"]["P1_max"],
                S12=r["n12"]["S_max"], S12_leq=bool(r["n12"]["S_max"] <= r["pnz_best"] + 1e-12))
    if sa:
        for c in sa["cases"]:
            obj = c["objectives"]
            summary["sa_ils_large"][f"{c['Aname']}x{c['Bname']}"] = dict(
                nout=c["nout"], d_eff=c["d_eff"], N=c["N"],
                pnz_best=c["pnz_best"], delta=c["delta"],
                actual_F=obj["actual"]["F"],
                actual_Rmin=obj["actual"]["Rmin_direct"],
                actual_improves=obj["actual"]["improves_current"],
                relaxed_Smax=obj["relaxed"]["S_max"],
                relaxed_F=obj["relaxed"]["F"],
                relaxed_leq_pnz=obj["relaxed"]["S_leq_pnz_best"],
                P1_max=obj["P1"]["P1_max"],
                P1_leq_pnz=obj["P1"]["P1_leq_pnz_best"],
                argmax_actual=obj["actual"]["a_full"])
    if nested_coord:
        seen = set()
        for imp in nested_coord["improvements"]:
            n = imp["n"]
            if n in seen:
                continue
            seen.add(n)
            summary["nested_single_column"].append(
                dict(n=n, A=imp["A"], B_tag=imp["B_tag"], B_j=imp["B_j"],
                     pnz=imp["pnz"], Rphi_pred=imp["Rphi_pred"],
                     current_Phase95=imp["current"], delta_VS_current=imp["gap"]))
    if receipts:
        for r in receipts["receipts"]:
            summary["nested_exact_receipts"].append(dict(
                n=r["n"], A_outer=r["A_outer"], B_source=r["B_source"],
                best_j=r["best_j"], rank=r["rank"], D_size=r["D_size"],
                D_formula=r["D_formula"],
                R_phi_exact=r["exact"]["R_phi"],
                R2_exact=r["exact"]["R2"],
                R_full_exact=r["exact"]["R_full"],
                Ea_exact=r["exact"]["Ea"],
                target_exact=r["exact"]["target"],
                C_full_exact=r["exact"]["C_full"], Z_exact=r["exact"]["Z"],
                strictly_lower=r["strictly_lower"],
                is_best_for_n=r["is_best_for_n"],
                delta_vs_current=r["delta_vs_current"]))
    if closure:
        imp = closure["improved"]
        ex = closure["exact"]
        summary["closure"] = dict(
            n_improved=len(imp), improved_lengths=[r["n"] for r in imp],
            exact_ok=sum(1 for v in ex.values() if "Rphi" in v),
            exact_improves=sum(1 for v in ex.values() if v.get("improves")),
            exact={k: dict(R_phi=v.get("Rphi"), pmax=v.get("pmax"),
                           improves=v.get("improves"))
                   for k, v in ex.items()},
            best_records={str(r["n"]): dict(R_float=r["R_new"],
                                            old=r["R_old"],
                                            delta=r.get("delta_vs_old"),
                                            comp=r["comp"], pmax=r["pmax"])
                          for r in imp})
    (OUT / "09_final_summary.json").write_text(json.dumps(summary, indent=1))
    print("summary written")
    print("exact_small", len(summary["exact_small_rank1"]),
          "relaxed", len(summary["exact_small_relaxed"]),
          "sa", len(summary["sa_ils_large"]),
          "nested_single", len(summary["nested_single_column"]),
          "receipts", len(summary["nested_exact_receipts"]),
          "closure_improved", summary["closure"].get("n_improved"),
          "closure_exact", summary["closure"].get("exact_ok"))


if __name__ == "__main__":
    main()
