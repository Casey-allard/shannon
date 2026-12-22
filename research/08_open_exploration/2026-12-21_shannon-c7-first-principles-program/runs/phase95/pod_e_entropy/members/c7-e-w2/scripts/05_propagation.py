#!/usr/bin/env python3
"""p95-w2: propagation / threshold ledger (no new record found this phase).

Loads the authoritative Phase94 exact tokens (read-only) and reports the
updated thresholds for n48,n51,n57,n60 and the periodic family, both for a
hypothetical n27 improvement and for a hypothetical n30 improvement.
"""
from __future__ import annotations
import json, sys, importlib.util
from pathlib import Path
from decimal import Decimal, getcontext

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib95 as L

OUT = HERE.parent / "outputs"
P94E = L.ROOT_RUNS / "phase94" / "pod_e_entropy" / "members"
W3O = P94E / "c7-e-w3" / "outputs"
W3S = P94E / "c7-e-w3" / "scripts"


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, str(path))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def main():
    getcontext().prec = 260
    D = Decimal
    prop94 = json.loads((W3O / "08_propagate_new_best.json").read_text())
    b94 = load_mod(W3S / "baseline_data_94.py", "baseline_data_94")
    r21 = D(prop94["factor_Rphi"]["n21"])
    r18 = D(prop94["factor_Rphi"]["n18"])
    r9 = D(prop94["factor_Rphi"]["n9"])
    r12 = D(b94.N12_RPHI)
    r24 = D(b94.N24_RPHI_DIRECT)
    r27 = D(b94.AUTH27["R_phi"])
    r30 = D(prop94["new_records"]["n30"])
    r48 = D(prop94["new_records"]["n48"])
    r51 = D(prop94["new_records"]["n51"])
    r57 = D(b94.AUTH57["R_phi"])
    r60 = D(b94.AUTH60["R_phi"])
    r33 = r21 + r12
    out = dict(prec=int(getcontext().prec), no_new_record=True,
               unchanged_current=dict(n27=str(r27)[:100], n30=str(r30)[:100],
                                      n48=str(r48)[:100], n51=str(r51)[:100],
                                      n57=str(r57)[:100], n60=str(r60)[:100]),
               periodic=dict(
                   formula="R_phi(n30_new + k*n21) = R_phi(n30_new) + k*R_phi(n21)",
                   status="unchanged; any n30 improvement delta>0 lowers all k>=0 by delta",
               ))
    # thresholds on n27 improvement delta27 = R27_current - R27_new
    thr_n48 = r48 - r21
    thr_n51 = r51 - r24
    thr_n57 = r57 - r30
    thr_n60 = r60 - r33
    out["n27_thresholds"] = dict(
        n48_via_n21_n27_threshold=str(thr_n48),
        n48_required_delta=str(r27 - thr_n48),
        n48_required_delta_float=float(r27 - thr_n48),
        n48_auto_improved_if_delta_gt=str(r27 - thr_n48),
        n48_note="current n48=n30new+n18 is already lower than old n21+n27 by Delta30; n27 must improve by more than Delta30",
        n51_via_n27_n24_threshold=str(thr_n51),
        n51_required_delta=str(r27 - thr_n51),
        n51_required_delta_float=float(r27 - thr_n51),
        n57_via_n30new_n27_threshold=str(thr_n57),
        n57_required_delta=str(r27 - thr_n57),
        n57_required_delta_float=float(r27 - thr_n57),
        n60_via_n33_n27_threshold=str(thr_n60),
        n60_required_delta=str(r27 - thr_n60),
        n60_required_delta_float=float(r27 - thr_n60),
        n27_periodic_note=("any n27 improvement delta>0 lowers n27+k*n21 (k>=1 is old n48+n21k family, "
                           "superseded for n48 by n30new+n18 unless delta>Delta30)"),
    )
    # thresholds on n30 improvement
    thr_nonauto = D(prop94["threshold_analysis"]["max_non_auto_threshold"])
    out["n30_thresholds"] = dict(
        beat_current_record=0.0,
        auto_lowered_if_delta_gt_0=["n48=n30+n18", "n51=n30+n21",
                                    "periodic n30+k*n21 all k>=0"],
        max_non_auto_threshold=str(thr_nonauto),
        required_delta_for_any_nonauto_record=str(r30 - thr_nonauto),
        required_delta_for_any_nonauto_record_float=float(r30 - thr_nonauto),
        note=("With current n30=1.365633219567... > all non-auto thresholds (max 1.358801327...), "
              "a small n30 improvement only lowers the auto family; no n42/n45/n54/n57/n60 gains."),
    )
    # auto family check: n48/n51 difference from old n21+n27 etc
    out["checks"] = dict(
        r21_plus_r27_minus_r48=str(r21 + r27 - r48),
        delta30=str(D(prop94["delta_n30"])),
        r33=str(r33),
        n60_formula_ok=str(r60 - (2 * r21 + r18))[:60],
    )
    out["conclusion"] = ("No new n27 or n30 record found by general F2 optimisation in this member. "
                         "Therefore all Phase94 current records and thresholds are unchanged; no propagation needed. "
                         "Only new result is the optimality/no-go classification of F2 mixing for n27 and n30.")
    (OUT / "05_propagation_thresholds.json").write_text(json.dumps(out, indent=1))
    print("n27 -> n48 required delta", out["n27_thresholds"]["n48_required_delta_float"])
    print("n27 -> n51 required delta", out["n27_thresholds"]["n51_required_delta_float"])
    print("n27 -> n57 required delta", out["n27_thresholds"]["n57_required_delta_float"])
    print("n27 -> n60 required delta", out["n27_thresholds"]["n60_required_delta_float"])
    print("n30 non-auto max threshold", str(thr_nonauto)[:60], "required delta", out["n30_thresholds"]["required_delta_for_any_nonauto_record_float"])
    print("saved outputs/05_propagation_thresholds.json")


if __name__ == "__main__":
    main()
