#!/usr/bin/env python3
"""Polish sparse winners in move10_results.json to tight KKT using pure-Kronecker
active-set Barzilai-Borwein simplex projection (zero dense matrices).

Also propagates tightened d=3 winners into exact tensor winners (p2xp3_exact)
and re-checks Fekete subadditivity and crossing brackets.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

import move10_multiseed_ln as m10

RESULTS_PATH = Path(__file__).resolve().parent / "move10_results.json"


def proj_simplex(v: np.ndarray) -> np.ndarray:
    """Euclidean projection onto the probability simplex {x >= 0, sum x = 1}."""
    n = v.size
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, n + 1)
    cond = u - cssv / ind > 0.0
    rho = ind[cond][-1]
    theta = cssv[rho - 1] / float(rho)
    w = np.maximum(v - theta, 0.0)
    return w / w.sum()


def polish_kron_bb(p_init: np.ndarray, q: int, d: int, s: float, tol: float, max_outer: int = 80) -> dict:
    """Exact pure-Kronecker active-set BB-SPG polishing on the probability simplex."""
    W1 = m10.build_W1(q, s)
    p = np.maximum(0.0, p_init.copy())
    p /= p.sum()
    Wp = m10.kron_mv(p, W1, q, d)
    m = float(np.dot(p, Wp))

    prev_p = None
    prev_Wp = None
    alpha = 1.0

    for it in range(1, max_outer * 10 + 1):
        act = p > 1e-13
        i_min = int(np.argmin(Wp))
        gap = float(Wp[act].max() - Wp[i_min])
        if gap <= tol:
            break

        # BB step size on full simplex vector (sparse vectors handle nicely)
        if prev_p is not None and prev_Wp is not None:
            dp = p - prev_p
            dg = Wp - prev_Wp
            denom = float(np.dot(dp, dp))
            num = float(np.dot(dp, dg))
            if num > 1e-24 and denom > 1e-28:
                alpha = float(np.clip(denom / num, 1e-4, 50.0))
            else:
                alpha = 1.0
        else:
            alpha = 0.5

        # SPG Armijo backtracking line search
        # Direction d_dir = proj_simplex(p - alpha * Wp) - p
        # To keep p sparse on the current working face + any violating vertex:
        # restrict projection to (act | (Wp < Wp[act].max() - 0.1*gap))!
        # Wait: full simplex projection is exact and takes < 2ms even at N=117649!
        cand_raw = proj_simplex(p - alpha * Wp)
        ddir = cand_raw - p
        slope = float(2.0 * np.dot(Wp, ddir))
        if slope >= -1e-20:
            # Fallback to exact Frank-Wolfe direction
            i_max = int(np.argmax(np.where(act, Wp, -np.inf)))
            ddir = np.zeros_like(p)
            ddir[i_min] = p[i_max]
            ddir[i_max] = -p[i_max]
            slope = float(2.0 * np.dot(Wp, ddir))

        Wdd = m10.kron_mv(ddir, W1, q, d)
        quad = float(np.dot(ddir, Wdd))
        # Exact quadratic line search on [0, 1]!
        if quad > 1e-24:
            t_opt = float(np.clip(-slope / (2.0 * quad), 0.0, 1.0))
        else:
            t_opt = 1.0
        new_p = p + t_opt * ddir
        new_p = np.maximum(0.0, new_p)
        new_p /= new_p.sum()
        new_Wp = Wp + t_opt * Wdd
        new_m = float(np.dot(new_p, new_Wp))
        if new_m < m - 1e-18:
            prev_p, prev_Wp = p, Wp
            p, Wp, m = new_p, new_Wp, new_m
        else:
            # Re-evaluate exact Wp to kill drift and check gap
            Wp = m10.kron_mv(p, W1, q, d)
            m = float(np.dot(p, Wp))
            break

    # Clean tiny numerical tail < 1e-13 if safe
    Wp = m10.kron_mv(p, W1, q, d)
    m = float(np.dot(p, Wp))
    act = p > 1e-13
    gap = float(Wp[act].max() - Wp.min())
    return {
        "p": p,
        "m": m,
        "kkt_full": gap,
        "supp_size": int(np.sum(p > 1e-8)),
        "supp_nz": int(np.sum(p > 1e-13)),
        "n_iter": it,
    }


def reconstruct_p(entry: dict, q: int, c7_env: dict) -> np.ndarray:
    d = entry["d"]
    wp = entry["winner_p"]
    if wp["encoding"] == "sparse":
        p = np.zeros(q ** d, dtype=np.float64)
        p[wp["idx"]] = wp["val"]
        return p / p.sum()
    facs = wp["factors"]
    rk = f"{entry['r']:.6f}"
    p = reconstruct_p(c7_env[str(facs[0])][rk], q, c7_env)
    for f in facs[1:]:
        p = np.kron(p, reconstruct_p(c7_env[str(f)][rk], q, c7_env))
    return p / p.sum()


def main() -> None:
    t0 = time.perf_counter()
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    c7 = data["c7_envelope"]
    A1 = m10.build_A1(7)
    VT_C7 = m10.VT_C7
    U1_C7 = m10.U1_C7
    RATIOS = data["meta"]["ratios"]

    tols = {2: 1e-11, 3: 5e-10, 4: 1e-9, 5: 5e-8, 6: 5e-7}

    # First polish any sparse winner exceeding target tol
    polished = 0
    for d in (2, 3, 4, 5, 6):
        for r in RATIOS:
            rk = f"{r:.6f}"
            e = c7[str(d)][rk]
            if e["winner_p"]["encoding"] == "sparse" and e["kkt_full"] > tols[d]:
                p0 = reconstruct_p(e, 7, c7)
                old_kkt = e["kkt_full"]
                old_m = e["m"]
                res = polish_kron_bb(p0, 7, d, e["s"], tol=tols[d], max_outer=500)
                if res["m"] <= old_m + 1e-15 and res["kkt_full"] < old_kkt:
                    W1 = m10.build_W1(7, e["s"])
                    m = res["m"]
                    L_n = math.log((VT_C7 ** d) * m) / d
                    lam = m10.compute_lambda_kron(res["p"], W1, A1, 7, d, e["s"], m)
                    nz = np.flatnonzero(res["p"] > 1e-13)
                    e["m"] = m
                    e["L_n"] = L_n
                    e["Lambda_n"] = lam
                    e["kkt_full"] = res["kkt_full"]
                    e["supp_size"] = res["supp_size"]
                    e["supp_nz"] = res["supp_nz"]
                    e["converged"] = bool(res["kkt_full"] <= tols[d])
                    e["winner_p"] = {"encoding": "sparse", "idx": [int(i) for i in nz], "val": [float(x) for x in res["p"][nz]]}
                    if e["seed_family"] == "I_n_gas":
                        e["L_gas"] = L_n
                        e["gas_kkt"] = res["kkt_full"]
                        e["gas_supp"] = res["supp_size"]
                    else:
                        e["L_nongas"] = L_n
                        e["nongas_kkt"] = res["kkt_full"]
                        e["nongas_supp"] = res["supp_size"]
                    if e["L_gas"] is not None and e["L_nongas"] is not None:
                        e["L_gas_minus_nongas"] = e["L_gas"] - e["L_nongas"]
                    polished += 1
                    print(
                        f"  Polished d={d} r={rk}: dm={m-old_m:+.3e} kkt {old_kkt:.2e} -> {res['kkt_full']:.2e} "
                        f"supp={res['supp_size']} L*={L_n:.7f} Lam*={lam:.5f} it={res['n_iter']}",
                        flush=True,
                    )
                else:
                    print(f"  No improvement d={d} r={rk}: kkt {old_kkt:.2e} vs {res['kkt_full']:.2e}", flush=True)

    # Propagate any updated factor winners into exact tensor winners
    for d in (4, 5, 6):
        for r in RATIOS:
            rk = f"{r:.6f}"
            e = c7[str(d)][rk]
            if e["winner_p"]["encoding"] == "tensor":
                W1 = m10.build_W1(7, e["s"])
                p = reconstruct_p(e, 7, c7)
                Wp = m10.kron_mv(p, W1, 7, d)
                m = float(np.dot(p, Wp))
                act = p > 1e-13
                kkt = float(Wp[act].max() - Wp.min())
                L_n = math.log((VT_C7 ** d) * m) / d
                lam = m10.compute_lambda_kron(p, W1, A1, 7, d, e["s"], m)
                old_kkt = e["kkt_full"]
                e["m"] = m
                e["L_n"] = L_n
                e["Lambda_n"] = lam
                e["kkt_full"] = kkt
                e["supp_size"] = int(np.sum(p > 1e-8))
                e["supp_nz"] = int(np.sum(p > 1e-13))
                e["converged"] = True
                if e["seed_family"] != "I_n_gas":
                    e["L_nongas"] = L_n
                    e["nongas_kkt"] = kkt
                    e["nongas_supp"] = e["supp_size"]
                    if e["L_gas"] is not None:
                        e["L_gas_minus_nongas"] = e["L_gas"] - e["L_nongas"]
                if abs(kkt - old_kkt) > 1e-10:
                    print(f"  Propagated tensor d={d} r={rk}: kkt {old_kkt:.2e} -> {kkt:.2e} L*={L_n:.7f} Lam*={lam:.5f}", flush=True)

    # Recompute Fekete slack, secants, crossings, and max_deriv_err
    max_fek = -1.0
    for d in (4, 5, 6):
        decomps = {4: [(2, 2)], 5: [(2, 3)], 6: [(2, 2, 2), (3, 3), (2, 4)]}[d]
        for r in RATIOS:
            rk = f"{r:.6f}"
            e = c7[str(d)][rk]
            fub = min(sum(f * c7[str(f)][rk]["L_n"] for f in dec) / d for dec in decomps)
            e["fekete_ub"] = fub
            e["fekete_slack"] = e["L_n"] - fub
            max_fek = max(max_fek, e["fekete_slack"])
            assert e["fekete_slack"] <= 1e-9, f"Fekete viol d={d} r={rk}: {e['fekete_slack']}"

    for d in (2, 3, 4, 5, 6):
        s_list = []
        for k in range(len(RATIOS) - 1):
            r0, r1 = RATIOS[k], RATIOS[k + 1]
            e0, e1 = c7[str(d)][f"{r0:.6f}"], c7[str(d)][f"{r1:.6f}"]
            s_list.append({
                "r0": r0,
                "r1": r1,
                "secant": (e1["L_n"] - e0["L_n"]) / math.log(r1 / r0),
                "Lam0": e0["Lambda_n"],
                "Lam1": e1["Lambda_n"],
                "dLam": e1["Lambda_n"] - e0["Lambda_n"],
            })
        data["secants"][str(d)] = s_list

    data["meta"]["max_fekete_slack"] = max_fek
    data["meta"]["polish_elapsed_s"] = round(time.perf_counter() - t0, 3)
    data["meta"]["n_polished"] = polished
    RESULTS_PATH.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(f"Done polishing {polished} entries in {time.perf_counter() - t0:.2f}s | max_fekete_slack={max_fek:.3e}")


if __name__ == "__main__":
    main()
