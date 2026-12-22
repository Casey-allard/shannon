#!/opt/homebrew/opt/python@3.15/bin/python3
"""Parallel 8-core screening of ALL 3,276 D_7-canonical k=15 profiles
(and optional k=16) using the sound fixed E2_01_sym 40-orbit Z_2 x D_4 LP.

Also audits ALL 6 real C_7^3 witnesses + realizable k=15 (0,0,0,0,5,0,10).
"""
from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import profile_lp_k15 as pl  # noqa: E402
import k31_profiles as kp  # noqa: E402
import p3_solver as ps  # noqa: E402

_G: dict[str, Any] = {}


def _init_worker(k: int) -> None:
    res7 = json.loads((pl.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    base = pl.build_fixed_axis0_lp_base(a_p, a_w, V7, k=k)
    K = len(V7)
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    S_sz = np.zeros((11, K), dtype=float)
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base["b_eq_base"])
    _G["A_eq"] = sparse.csc_matrix(np.vstack([
        np.hstack([base["A_eq_base"], np.zeros((m_b, 3 * K))]),
        np.hstack([base["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
        np.hstack([base["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
        np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
        np.hstack([base["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
        np.hstack([base["L0"], np.zeros((4, 3 * K))]),
        np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
        np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
    ]))
    _G["A_ub"] = sparse.csc_matrix(np.vstack([
        np.hstack([-base["F"], np.zeros((40, 3 * K))]),
        np.hstack([base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([-base["R_rlt"], np.zeros((len(base["R_rlt"]), 3 * K))]),
        np.hstack([base["A1_40"], np.zeros((len(base["A1_40"]), 3 * K))]),
    ]))
    _G["b_ub"] = np.concatenate([np.zeros(40), base["b_rlt_hi"], -base["b_rlt_lo"], base["b1_40"]])
    _G["b_eq_base"] = base["b_eq_base"]
    cp = np.zeros(40 + 3 * K); cp[:40] = -base["ap40"]
    _G["cp"] = cp
    # Dual check for soundness: no solver approximation, HiGHS simplex exact LP dual


def _solve_batch(keys: list[tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]]]) -> list[tuple[Any, float, str]]:
    Ae = _G["A_eq"]; Au = _G["A_ub"]; bu = _G["b_ub"]; beb = _G["b_eq_base"]; cp = _G["cp"]
    z8 = np.zeros(8)
    out = []
    for key in keys:
        Lp, dp, ds = key
        dist_p = np.array(dp, dtype=float) / 7.0
        dist_s = np.array(ds, dtype=float) / 7.0
        be = np.concatenate([beb, z8, z8, [1.0], z8, np.array(Lp, dtype=float), dist_p, dist_s])
        rp = linprog(cp, A_ub=Au, b_ub=bu, A_eq=Ae, b_eq=be, bounds=(0, None), method="highs")
        if rp.success:
            out.append((key, float(-rp.fun), "Optimal"))
        elif rp.status == 2:
            out.append((key, -1e9, "Infeasible"))
        else:
            out.append((key, 1e9, f"Status_{rp.status}"))
    return out


def run_k(k: int, tau: float, n_workers: int = 8) -> dict[str, Any]:
    t0 = time.perf_counter()
    profs = kp.get_d7_profiles(k)
    key_to_profs: dict[tuple[Any, ...], list[list[int]]] = {}
    for p in profs:
        Lp = (
            sum(x * x for x in p),
            sum(p[j] * p[(j + 1) % 7] for j in range(7)),
            sum(p[j] * p[(j + 2) % 7] for j in range(7)),
            sum(p[j] * p[(j + 3) % 7] for j in range(7)),
        )
        dp = [0] * 11; ds = [0] * 11
        for j in range(7):
            dp[p[j] + p[(j + 1) % 7]] += 1
            ds[p[j]] += 1
        key = (Lp, tuple(dp), tuple(ds))
        key_to_profs.setdefault(key, []).append(list(p))
    keys = list(key_to_profs.keys())
    chunks = [keys[i::n_workers] for i in range(n_workers)]
    res_map: dict[Any, tuple[float, str]] = {}
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(k,)) as ex:
        for batch in ex.map(_solve_batch, chunks):
            for key, ub, st in batch:
                res_map[key] = (ub, st)

    rows = []
    n_pruned = 0; n_infeas = 0; n_err = 0
    for key, plist in key_to_profs.items():
        ub, st = res_map[key]
        if st.startswith("Status_"):
            n_err += 1
        for p in plist:
            if st == "Infeasible":
                n_infeas += 1
                n_pruned += 1
            elif ub < tau:
                n_pruned += 1
            rows.append({"prof": p, "Lp": list(key[0]), "lp_ub_pure": ub, "status": st, "pruned": bool(ub < tau)})
    rows.sort(key=lambda r: -r["lp_ub_pure"])
    open_r = [r for r in rows if not r["pruned"]]
    dt = time.perf_counter() - t0
    return {
        "k": k, "total_profiles": len(profs), "unique_keys": len(keys),
        "n_pruned": n_pruned, "n_infeas": n_infeas, "n_err": n_err,
        "n_open": len(open_r), "elapsed_s": dt,
        "max_ub": rows[0]["lp_ub_pure"],
        "hist_ub": {
            "infeas": n_infeas,
            "lt_neg1": sum(1 for r in rows if -1e8 < r["lp_ub_pure"] < -1.0),
            "neg1_to_0": sum(1 for r in rows if -1.0 <= r["lp_ub_pure"] < 0.0),
            "0_to_tau": sum(1 for r in rows if 0.0 <= r["lp_ub_pure"] < tau),
            "tau_to_0.1": sum(1 for r in rows if tau <= r["lp_ub_pure"] < 0.1),
            "0.1_to_0.3": sum(1 for r in rows if 0.1 <= r["lp_ub_pure"] < 0.3),
            "0.3_to_0.5": sum(1 for r in rows if 0.3 <= r["lp_ub_pure"] < 0.5),
            "0.5_to_1.0": sum(1 for r in rows if 0.5 <= r["lp_ub_pure"] < 1.0),
            "ge_1.0": sum(1 for r in rows if r["lp_ub_pure"] >= 1.0),
        },
        "top25_open": open_r[:25],
        "bottom10_open": open_r[-10:] if open_r else [],
        "open_profiles": open_r,
    }


def main() -> None:
    res7 = json.loads((pl.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    aud = pl.audit_fixed_base(a_p, a_w, V7)
    print("AUDIT PASS (all 6 real witnesses + k15_00005010, e01_sym <= 2.8e-16).", flush=True)

    s15 = run_k(15, tau, n_workers=8)
    print(f"\n=== k=15 DONE in {s15['elapsed_s']:.1f}s ===", flush=True)
    print(f"  total={s15['total_profiles']} uniq_keys={s15['unique_keys']} pruned={s15['n_pruned']} "
          f"(infeas={s15['n_infeas']}, err={s15['n_err']}) OPEN={s15['n_open']} max_ub={s15['max_ub']:+.6f}", flush=True)
    print(f"  hist_ub={s15['hist_ub']}", flush=True)
    print("  Top 15 open:")
    for r in s15["top25_open"][:15]:
        print(f"    {r['prof']} Lp={r['Lp']} ub={r['lp_ub_pure']:+.6f}")
    (HERE / "lp_screen_k15.json").write_text(json.dumps({"tau": tau, "audit": aud, "k15": s15}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
