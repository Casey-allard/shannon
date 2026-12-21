#!/usr/bin/env python3
"""Self-tests for receipt_checker.py (positive + intentional-failure fixtures).

Run locked:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  selftest_receipt_checker.py
"""
from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import receipt_checker as rc  # noqa: E402

WORK = HERE / "outputs" / "selftest_fixtures"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def sdp_fixture(kind: str):
    x = [0.8, 0.2]
    if kind == "bad_psd":
        # flip sign of x2 coefficient in block diag(x1, x2): block = diag(.8, -.2)
        coef = np.zeros((2, 2, 2))
        coef[0] = np.diag([1.0, 0.0])
        coef[1] = np.diag([0.0, -1.0])
        baseline = False
    else:
        coef = np.zeros((2, 2, 2))
        coef[0] = np.diag([1.0, 0.0])
        coef[1] = np.diag([0.0, 1.0])
        baseline = True
    solvers = "SCS" if kind == "scs" else "CLARABEL"
    receipt = {
        "schema": "sdp_receipt_v1",
        "claim_id": f"selftest-{kind}",
        "sense": "max",
        "n_vars": 2,
        "objective": {"c": [1.0, 0.0], "const": 0.0},
        "solver": {"name": solvers, "status": "optimal"},
        "solution": {"x": x},
        "equalities": [{"A": [[1.0, 1.0]], "b": [1.0]}],
        "inequalities": [{"G": [[1.0, 0.0]], "h": [0.8]}],
        "psd_blocks": [{"name": "diag_block", "size": 2,
                        "const": [[0.0, 0.0], [0.0, 0.0]],
                        "coef": coef.tolist(), "coef_layout": "n_first"}],
        "dual": {"y": [0.0], "lambda": [1.0],
                 "Z": [[[0.0, 0.0], [0.0, 0.0]]]},
        "claimed": {"status": "numerical certificate (CLARABEL), not exact"},
    }
    if kind == "scs":
        receipt["claimed"] = {"status": "dual certificate proved optimal"}
    return receipt


def npa_fixture(kind: str, d: Path):
    rng = np.random.default_rng(0)
    A = rng.normal(size=(6, 6))
    M = A @ A.T + 0.01 * np.eye(6)
    mp = d / f"matrix_{kind}.npy"
    np.save(mp, M)
    min_eig = float(np.linalg.eigvalsh(M)[0])
    solver = {"name": "SCS"} if kind == "scs" else {"name": "CLARABEL", "status": "optimal"}
    obj = {
        "manifest_kind": "npa_degree4",
        "claim_id": f"selftest-npa-{kind}",
        "claim_type": "upper",
        "level": 4,
        "definition": "selftest dummy degree-4 NPA SDP description",
        "solver": solver,
        "objectives": {"primal": 0.0204, "dual": 0.0204, "gap": 0.0},
        "residuals": {"equality_max": 1e-10, "psd_min_eig": 1e-9},
        "psd_min_eigenvalues": {"moment": 1e-9, "localizer": 1e-9},
        "dual_receipt": {
            "threshold": 11.0,
            "margin": 11.0 - 0.0204,
            "claimed_dual_objective": 0.0204,
            "claimed_min_eigenvalue": min_eig,
            "matrices": [{"path": mp.name, "sha256": sha(mp),
                          "shape": [6, 6], "dtype": "float64",
                          "min_eigenvalue": min_eig}],
        },
        "claimed_bound": 0.0204,
    }
    if kind == "bad_hash":
        obj["dual_receipt"]["matrices"][0]["sha256"] = "0" * 64
    return obj


def main():
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True, exist_ok=True)
    results = []

    def record(name, ok, detail):
        results.append({"name": name, "ok": bool(ok), "detail": detail})

    # --- sdp_receipt_v1 fixtures ---
    for kind, want_level, want_overclaim in [
        ("good", "numerical_certificate_clarabel", False),
        ("scs", "rejected_scs_only", True),
        ("bad_psd", "residual_fail", True),
    ]:
        rec = rc.evaluate_receipt(sdp_fixture(kind), WORK)
        ok = (rec["receipt_level"] == want_level
              and rec["overclaim_suspected"] == want_overclaim)
        record(f"sdp_receipt_v1.{kind}", ok,
               {"level": rec["receipt_level"],
                "overclaim": rec["overclaim_suspected"],
                "min_eig": rec["psd_blocks"]["min_eig"],
                "dual_margin": (rec.get("dual") or {}).get("dual_margin"),
                "gap": (rec.get("dual") or {}).get("gap_dual_minus_primal_internal_max")})
        if kind == "good":
            ok2 = (rec["primal_feasible_at_tol"] and rec["dual"]["dual_feasible"]
                   and abs(rec["dual"]["gap_dual_minus_primal_internal_max"]) < 1e-12)
            record("sdp_receipt_v1.good_numbers", ok2,
                   {"primal": rec["primal_value_reported_sense"],
                    "dual_internal": rec["dual"]["dual_value_internal_max"],
                    "gap": rec["dual"]["gap_dual_minus_primal_internal_max"]})

    # --- npa_degree4 fixtures ---
    for kind, want in [("good", "manifest_pass_upper_exclusion_numerical_only"),
                       ("scs", "manifest_fail"),
                       ("bad_hash", "manifest_fail")]:
        d = WORK / f"npa_{kind}"
        d.mkdir()
        obj = npa_fixture(kind, d)
        p = d / "manifest.json"
        p.write_text(json.dumps(obj, indent=2), encoding="utf-8")
        ev = rc.evaluate_npa_degree4(p)
        ok = ev["receipt_level"] == want
        if kind == "good":
            rm = ev["dual_receipt"].get("matrices_recomputed") or []
            ok = ok and bool(rm)
            ok = ok and abs(rm[0]["min_eigenvalue_recomputed"]
                            - obj["dual_receipt"]["claimed_min_eigenvalue"]) < 1e-12
        if kind == "scs":
            ok = ok and any("solver discipline" in x for x in ev["problems"])
        if kind == "bad_hash":
            ok = ok and any("sha256 mismatch" in x for x in ev["problems"])
        record(f"npa_degree4.{kind}", ok,
               {"level": ev["receipt_level"], "problems": ev["problems"],
                "flags": ev["red_team_flags"]})

    n_ok = sum(1 for r in results if r["ok"])
    out = {"selftest": "receipt_checker", "n_cases": len(results),
           "n_pass": n_ok, "ok": n_ok == len(results), "results": results}
    rc.dump_json(out, HERE / "outputs" / "selftest_receipt_checker.json")
    print(json.dumps(out, indent=2))
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
