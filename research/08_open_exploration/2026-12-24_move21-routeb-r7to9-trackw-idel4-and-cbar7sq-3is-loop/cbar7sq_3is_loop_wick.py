#!/usr/bin/env python3
"""Move 22 (F14-C1): Cbar_7^2 `3IS + loop` plateau attack (6 parallel workers on wick CPU).

Move 20 proved `loop_X0XaXb` carries 8.39%-11.53% of the non-commutative dual SOS trace
(0.00% classically!), unlike `pal4` (0.01%-0.20%) and `4IS` (1.1%-2.1%). Now test whether
adding `loop` + `pal3` on top of T2_3IS_16, T2_3IS_24, and full T2_3IS_30 breaks Move 17's
4.017111 plateau!

Jobs (Pool(6), 1 BLAS thread/worker, CUDA_VISIBLE_DEVICES=""):
  1. T2_pal_loop_16        (m=169, max_blk=338)
  2. T2_3IS_16_pal3_loop_8 (m=233, max_blk=466)
  3. T2_3IS_24_loop_8      (m=273, max_blk=546)
  4. T2_3IS_30_loop_2      (m=273, max_blk=546)
  5. T2_3IS_30_loop_4      (m=289, max_blk=578)
  6. T2_3IS_30_pal3        (m=289, max_blk=578)

Exports `dual_cert` (7 decimals) for ONLY the single tightest converged (d_err < 2e-3) run.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
import warnings
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))
import move12_tracial_sos_anatomy as m12


def make_basis(G: dict, spec: str) -> list[tuple[int, ...]]:
    N, A = G["N"], G["A"]
    non0 = [i for i in range(1, N) if not A[0, i]]
    T2 = [(0,)] + [(0, a) for a in non0]
    pal3 = [(0, a, 0) for a in non0]
    o3, ol = m12.length3_word_orbits(G)
    assert len(o3) == 30 and len(ol) == 40
    if spec == "T2_pal_loop_16":
        return T2 + pal3 + [w for o in ol[:16] for w in o]
    if spec == "T2_3IS_16_pal3_loop_8":
        return T2 + [w for o in o3[:16] for w in o] + pal3 + [w for o in ol[:8] for w in o]
    if spec == "T2_3IS_24_loop_8":
        return T2 + [w for o in o3[:24] for w in o] + [w for o in ol[:8] for w in o]
    if spec == "T2_3IS_30_loop_2":
        return T2 + [w for o in o3 for w in o] + [w for o in ol[:2] for w in o]
    if spec == "T2_3IS_30_loop_4":
        return T2 + [w for o in o3 for w in o] + [w for o in ol[:4] for w in o]
    if spec == "T2_3IS_30_pal3":
        return T2 + [w for o in o3 for w in o] + pal3
    raise ValueError(spec)


def run_job(spec: str) -> dict:
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[k] = "1"
    os.environ["CUDA_VISIBLE_DEVICES"] = ""

    t0 = time.perf_counter()
    G = m12.make_abelian_graph(
        "Cbar_7^2", (7, 7), lambda d: d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5), m12.stab_d4
    )
    N, A, T = G["N"], G["A"], G["T"]
    chi_table, chi_orbs = G["chi_table"], G["chi_orbs"]
    orbs = m12.non_edge_orbits(G)

    basis_words = make_basis(G, spec)
    m = len(basis_words)
    canon = m12.make_canon_tracial(G)

    key_to_idx: dict[tuple[int, ...], int] = {(): -1, (0,): 0}
    entries_by_pair: list[tuple[int, int, int, int]] = []
    rev_words = [w[::-1] for w in basis_words]

    border_keys = []
    for wt in basis_words:
        k = canon(wt)
        if k is None:
            border_keys.append(-2)
            continue
        if k not in key_to_idx:
            key_to_idx[k] = len(key_to_idx) - 1
        border_keys.append(key_to_idx[k])

    for s_i, ws_rev in enumerate(rev_words):
        for t_i, wt in enumerate(basis_words):
            for a in range(N):
                wt_sh = tuple(int(T[a, x]) for x in wt)
                k = canon(ws_rev + wt_sh)
                if k is None:
                    continue
                if k not in key_to_idx:
                    key_to_idx[k] = len(key_to_idx) - 1
                entries_by_pair.append((s_i, t_i, a, key_to_idx[k]))

    n_vars = len(key_to_idx) - 1
    block_specs = []
    for c_rep, mult, _orb in chi_orbs:
        chi = chi_table[c_rep]
        is_chi0 = (c_rep == 0)
        acc = defaultdict(complex)
        for s_i, t_i, a, ki in entries_by_pair:
            acc[(ki, s_i, t_i)] += chi[a]

        if is_chi0:
            dim = m + 1
            rows_r, cols_r, vars_r, vals_r = [], [], [], []
            const_r = np.zeros((dim, dim), dtype=float)
            const_r[0, 0] = 1.0
            sqN = math.sqrt(N)
            for t_i, ki in enumerate(border_keys):
                if ki == -2:
                    continue
                if ki == -1:
                    const_r[0, t_i + 1] += sqN; const_r[t_i + 1, 0] += sqN
                else:
                    rows_r.extend([0, t_i + 1]); cols_r.extend([t_i + 1, 0])
                    vars_r.extend([ki, ki]); vals_r.extend([sqN, sqN])
            for (ki, s_i, t_i), val in acc.items():
                rv = float(val.real)
                if abs(rv) < 1e-13:
                    continue
                if ki == -1:
                    const_r[s_i + 1, t_i + 1] += rv
                else:
                    rows_r.append(s_i + 1); cols_r.append(t_i + 1); vars_r.append(ki); vals_r.append(rv)
            block_specs.append({
                "chi_rep": c_rep, "mult": mult, "is_chi0": True, "pure_real": True,
                "dim": dim, "const": const_r,
                "rows": np.array(rows_r, dtype=np.int32), "cols": np.array(cols_r, dtype=np.int32),
                "vars": np.array(vars_r, dtype=np.int32), "vals": np.array(vals_r, dtype=float),
            })
        else:
            max_im = max((abs(v.imag) for v in acc.values()), default=0.0)
            pure_real = max_im < 1e-12
            dim = m if pure_real else 2 * m
            const_mat = np.zeros((dim, dim), dtype=float)
            rows_b, cols_b, vars_b, vals_b = [], [], [], []
            for (ki, s_i, t_i), val in acc.items():
                rv, iv = float(val.real), float(val.imag)
                if abs(rv) >= 1e-13:
                    if ki == -1:
                        if pure_real:
                            const_mat[s_i, t_i] += rv
                        else:
                            const_mat[s_i, t_i] += rv; const_mat[m + s_i, m + t_i] += rv
                    else:
                        if pure_real:
                            rows_b.append(s_i); cols_b.append(t_i); vars_b.append(ki); vals_b.append(rv)
                        else:
                            rows_b.extend([s_i, m + s_i]); cols_b.extend([t_i, m + t_i])
                            vars_b.extend([ki, ki]); vals_b.extend([rv, rv])
                if (not pure_real) and abs(iv) >= 1e-13:
                    if ki == -1:
                        const_mat[s_i, m + t_i] -= iv; const_mat[m + s_i, t_i] += iv
                    else:
                        rows_b.extend([s_i, m + s_i]); cols_b.extend([m + t_i, t_i])
                        vars_b.extend([ki, ki]); vals_b.extend([-iv, iv])
            block_specs.append({
                "chi_rep": c_rep, "mult": mult, "is_chi0": False, "pure_real": pure_real,
                "dim": dim, "const": const_mat,
                "rows": np.array(rows_b, dtype=np.int32), "cols": np.array(cols_b, dtype=np.int32),
                "vars": np.array(vars_b, dtype=np.int32), "vals": np.array(vals_b, dtype=float),
            })

    max_blk = max(b["dim"] for b in block_specs)
    build_s = time.perf_counter() - t0
    print(f"-> [Cbar_7^2 | {spec}] m={m} max_blk={max_blk} n_vars={n_vars} build={build_s:.1f}s ...", flush=True)

    y = cp.Variable(n_vars)
    constraints = []
    for b in block_specs:
        d = b["dim"]
        flat_idx = b["cols"] * d + b["rows"]
        A_sp = csc_matrix((b["vals"], (flat_idx, b["vars"])), shape=(d * d, n_vars))
        M_expr = cp.reshape(b["const"].ravel(order="F") + A_sp @ y, (d, d), order="F")
        constraints.append(M_expr >> 0)

    prob = cp.Problem(cp.Maximize(N * y[0]), constraints)
    t_s = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.SCS, eps=2e-5, max_iters=8000, acceleration_lookback=20, verbose=False)
    solve_s = time.perf_counter() - t_s
    val = float(prob.value) if prob.value is not None else None
    status = str(prob.status)

    comm_defects = []
    if y.value is not None:
        yv = np.array(y.value, dtype=float)
        for oi, orb in enumerate(orbs):
            a = orb[0]
            k2 = canon((0, a))
            k4 = canon((0, a, 0, a))
            t2 = float(yv[key_to_idx[k2]]) if (k2 in key_to_idx and key_to_idx[k2] >= 0) else None
            t4 = float(yv[key_to_idx[k4]]) if (k4 in key_to_idx and key_to_idx[k4] >= 0) else None
            comm_defects.append({
                "orbit_idx": oi, "rep_pt": list(G["pts"][a]), "orbit_size": len(orb),
                "tau_X0Xa": t2, "tau_X0XaX0Xa": t4,
                "delta_comm": (t2 - t4) if (t2 is not None and t4 is not None) else None,
            })

    dual_info = None
    dual_export = None
    if status in ("optimal", "optimal_inaccurate") and all(c.dual_value is not None for c in constraints):
        coeff_sum = np.zeros(n_vars, dtype=float)
        const_dual = 0.0
        min_dual_eig = float("inf")
        total_tr = 0.0
        word_class_energy = defaultdict(float)
        exported_blocks = []

        for b, con in zip(block_specs, constraints):
            Z = np.array(con.dual_value, dtype=float)
            Z = 0.5 * (Z + Z.T)
            min_dual_eig = min(min_dual_eig, float(np.linalg.eigvalsh(Z)[0]))
            const_dual += float(np.sum(Z * b["const"]))
            if len(b["vars"]) > 0:
                np.add.at(coeff_sum, b["vars"], Z[b["rows"], b["cols"]] * b["vals"])

            if b["is_chi0"]:
                word_class_energy["const_1"] += float(Z[0, 0]); total_tr += float(Z[0, 0])
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi + 1, wi + 1]); word_class_energy[m12.classify_basis_word(w, A)] += e; total_tr += e
            elif b["pure_real"]:
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi, wi]); word_class_energy[m12.classify_basis_word(w, A)] += e; total_tr += e
            else:
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi, wi] + Z[m + wi, m + wi]); word_class_energy[m12.classify_basis_word(w, A)] += e; total_tr += e

            if b["is_chi0"] or b["pure_real"]:
                exported_blocks.append({
                    "chi_rep": b["chi_rep"], "mult": b["mult"],
                    "is_chi0": b["is_chi0"], "pure_real": True,
                    "H_re": np.round(Z, 7).tolist(), "H_im": None,
                })
            else:
                Z11, Z12 = Z[:m, :m], Z[:m, m:]
                Z21, Z22 = Z[m:, :m], Z[m:, m:]
                exported_blocks.append({
                    "chi_rep": b["chi_rep"], "mult": b["mult"],
                    "is_chi0": False, "pure_real": False,
                    "H_re": np.round(Z11 + Z22, 7).tolist(),
                    "H_im": np.round(Z21 - Z12, 7).tolist(),
                })

        target = np.zeros(n_vars, dtype=float)
        target[0] = -float(N)
        max_dual_coeff_err = float(np.max(np.abs(coeff_sum - target)))
        ub_ref = max(const_dual, val)
        d_floor = math.ceil(1.0 / (ub_ref - 4.0)) if (ub_ref > 4.0 + 1e-6 and max_dual_coeff_err < 2e-3) else None
        dual_info = {
            "const_dual_M": const_dual,
            "dual_gap": abs(const_dual - val) if val is not None else None,
            "min_dual_eig": min_dual_eig,
            "max_dual_coeff_err": max_dual_coeff_err,
            "d_min_floor": d_floor,
            "total_dual_trace": total_tr,
            "word_class_trace_share": {k: float(v / total_tr) for k, v in sorted(word_class_energy.items())},
        }
        if max_dual_coeff_err < 2e-3:
            dual_export = {"basis_words": [list(w) for w in basis_words], "blocks": exported_blocks}

    print(
        f"   done [Cbar_7^2 | {spec}] val={val if val is not None else float('nan'):.7f} ({status}, {solve_s:.1f}s) "
        f"d_err={dual_info['max_dual_coeff_err'] if dual_info else -1:.2e} "
        f"d_min={dual_info['d_min_floor'] if dual_info else -1} "
        f"dc={[round(x['delta_comm'], 5) if x['delta_comm'] is not None else None for x in comm_defects]}",
        flush=True,
    )
    out = {
        "graph": "Cbar_7^2", "mode": spec, "commutative": False,
        "m_basis": m, "max_block_dim": max_blk, "n_vars": n_vars,
        "val": val, "status": status, "build_s": round(build_s, 2), "solve_s": round(solve_s, 2),
        "comm_defects": comm_defects, "dual_info": dual_info,
    }
    if dual_export is not None:
        out["dual_cert"] = dual_export
    return out


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("cbar7sq_3is_loop_wick_out.json")
    t0 = time.perf_counter()
    specs = [
        "T2_pal_loop_16",
        "T2_3IS_16_pal3_loop_8",
        "T2_3IS_24_loop_8",
        "T2_3IS_30_loop_2",
        "T2_3IS_30_loop_4",
        "T2_3IS_30_pal3",
    ]
    with Pool(processes=6) as pool:
        runs = pool.map(run_job, specs)

    best_idx = None
    best_val = float("inf")
    for idx, r in enumerate(runs):
        di = r.get("dual_info") or {}
        if "dual_cert" in r and di.get("max_dual_coeff_err", 1.0) < 2e-3 and r["val"] is not None:
            if r["val"] < best_val:
                best_val = r["val"]; best_idx = idx
    for idx, r in enumerate(runs):
        if idx != best_idx and "dual_cert" in r:
            del r["dual_cert"]

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "tightest_exported": runs[best_idx]["mode"] if best_idx is not None else None,
        "runs": runs,
    }
    out_path.write_text(json.dumps(out))
    print(f"Saved {out_path} ({out_path.stat().st_size / 1e6:.2f} MB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
