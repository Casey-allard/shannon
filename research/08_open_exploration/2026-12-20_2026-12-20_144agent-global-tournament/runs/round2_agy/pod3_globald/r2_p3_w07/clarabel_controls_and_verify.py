#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact CLARABEL receipts on C_5 controls (d=2..4), C_7 progression (d=1..3),
and brute-force q^d x q^d matrix identity verification (C_5^1, C_7^1, C_5^2, C_7^2)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import script as sc
import proto_terwilliger as pt


def main():
    out: dict = {"bruteforce_verify": {}, "controls": {}, "c7_progression": {}}

    print("=== 1. Brute-force q^d x q^d identity verification ===", flush=True)
    for q, d in ((5, 1), (7, 1), (5, 2), (7, 2)):
        pm = pt.TerwilligerPdModel(q, d, verbose=False)
        chk = pm.verify_against_bruteforce(seed=0)
        assert chk["max_diff_M0"] < 1e-11
        assert chk["max_diff_M1"] < 1e-11
        assert chk["max_diff_MQ"] < 1e-11
        out["bruteforce_verify"][f"C{q}_d{d}"] = chk
        print(f"  C{q}_d{d}: diff=({chk['max_diff_M0']:.2e}, {chk['max_diff_M1']:.2e}, {chk['max_diff_MQ']:.2e})", flush=True)

    print("\n=== 2. Exact CLARABEL C_5 controls (d=2,3,4) ===", flush=True)
    for d in (2, 3, 4):
        m = sc.TerwilligerClarabel(5, d)
        r01 = m.solve(use_MQ=False, objective="phi", tol=1e-9)
        rQ = m.solve(use_MQ=True, objective="phi", tol=1e-9)
        out["controls"][f"C5_d{d}"] = {
            "M0_M1_phi": sc.strip_arrays(r01),
            "M0_M1_MQ_phi": sc.strip_arrays(rQ),
        }

    print("\n=== 3. Exact CLARABEL C_7 progression (d=1,2,3) ===", flush=True)
    for d in (1, 2, 3):
        m = sc.TerwilligerClarabel(7, d)
        r01 = m.solve(use_MQ=False, objective="phi", tol=1e-9)
        rQ = m.solve(use_MQ=True, objective="phi", tol=1e-9)
        rE = m.solve(use_MQ=True, objective="edge", tol=1e-9)
        entry = {
            "M0_M1_phi": sc.strip_arrays(r01),
            "M0_M1_MQ_phi": sc.strip_arrays(rQ),
            "M0_M1_MQ_min_edge": sc.strip_arrays(rE),
        }
        if d == 3:
            cuts = []
            rounds = []
            cur = rQ
            for rnd in range(3):
                nc, st = m.find_rlt3_cuts(cur["_a"], cur["_z"], max_neg=30, max_ub=30, max_clique=60, tol=1e-5)
                if not nc:
                    break
                cuts.extend(nc)
                cur = m.solve(use_MQ=True, objective="phi", extra_cuts=cuts, tol=1e-9)
                rounds.append({"round": rnd, "n_cuts": len(cuts), "rlt3_stats": st, "result": sc.strip_arrays(cur)})
            entry["rlt3_rounds"] = rounds
            rEc = m.solve(use_MQ=True, objective="edge", extra_cuts=cuts, tol=1e-9)
            entry["M0_M1_MQ_RLT3_min_edge"] = sc.strip_arrays(rEc)
        out["c7_progression"][f"d{d}"] = entry

    p = HERE / "clarabel_controls.json"
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {p}", flush=True)


if __name__ == "__main__":
    main()
