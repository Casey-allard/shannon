#!/usr/bin/env python3
"""Move 18 Track 2: Quartic T_4^tr commutator attack on Cbar_7^2 (+ C_5^2 Gate G1 control).

Runs 10 parallel symmetry-reduced tracial/commutative SDPs on `wick` CPU (1 BLAS thread/worker,
CUDA_VISIBLE_DEVICES=""):
  1. C_5^2    | T2_pal4              (comm=0, m=33, control: must equal 5.000000, export dual)
  2. Cbar_7^2 | T2_pal4              (comm=0, m=49, n_vars=1002, export dual)
  3. Cbar_7^2 | T2_pal3_pal4         (comm=0, m=73, n_vars=2508, export dual)
  4. Cbar_7^2 | T2_4IS_8             (comm=0, m=89)
  5. Cbar_7^2 | T2_3IS_8_pal4_las    (comm=1, m=113, n_vars=20, classical control)
  6. Cbar_7^2 | T2_3IS_8_pal4        (comm=0, m=113, n_vars=6995)
  7. Cbar_7^2 | T2_3IS_8_4IS_4       (comm=0, m=121, n_vars=9881)
  8. Cbar_7^2 | T2_3IS_8_pal3_pal4   (comm=0, m=137)
  9. Cbar_7^2 | T2_3IS_8_pal4_4IS_4  (comm=0, m=145, n_vars=13822)
 10. Cbar_7^2 | T2_3IS_16_pal4       (comm=0, m=177)

Always exports `dual_cert` for C_5^2|T2_pal4, Cbar_7^2|T2_pal4, Cbar_7^2|T2_pal3_pal4, and
keeps `dual_cert` for ONLY the single tightest converged (max_dual_coeff_err < 2e-3) quartic run
among jobs 4, 6..10 to keep the output JSON compact (< 10 MB).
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


def classify_basis_word_q(w: tuple[int, ...], A: np.ndarray) -> str:
    L = len(w)
    if L == 1:
        return "deg1_X0"
    if L == 2:
        return "deg2_X0Xa"
    if L == 3:
        if w[0] == w[2]:
            return "pal3_X0XaX0"
        if A[w[0], w[2]]:
            return "loop_X0XaXb"
        return "3IS_X0XaXb"
    if L == 4:
        if w[0] == w[2] and w[1] == w[3]:
            return "pal4_X0XaX0Xa"
        # Check pairwise distinct and pairwise non-adjacent
        if len(set(w)) == 4 and not any(A[w[i], w[j]] for i in range(4) for j in range(i + 1, 4)):
            return "4IS_X0XaXbXc"
        return "deg4_other"
    return f"len{L}"


def build_graph(graph_name: str) -> dict:
    if graph_name == "C_5^2":
        return m12.make_abelian_graph(
            "C_5^2", (5, 5), lambda d: d[0] in (0, 1, 4) and d[1] in (0, 1, 4), m12.stab_d4
        )
    if graph_name == "Cbar_7^2":
        return m12.make_abelian_graph(
            "Cbar_7^2", (7, 7), lambda d: d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5), m12.stab_d4
        )
    raise ValueError(f"Unknown graph {graph_name}")


def get_4is_orbits(G: dict) -> list[list[tuple[int, int, int, int]]]:
    N, A, stab_perms = G["N"], G["A"], G["stab_perms"]
    non0 = [i for i in range(1, N) if not A[0, i]]
    words = []
    for a in non0:
        for b in non0:
            if b == a or A[a, b]:
                continue
            for c in non0:
                if c == a or c == b or A[a, c] or A[b, c]:
                    continue
                words.append((0, a, b, c))
    seen = set()
    orbs = []
    for w in words:
        if w in seen:
            continue
        orb = sorted({tuple(int(p[x]) for x in w) for p in stab_perms})
        for u in orb:
            seen.add(u)
        orbs.append(orb)
    orbs.sort(key=lambda o: (len(o), o[0]))
    return orbs


def make_basis(G: dict, spec: str) -> list[tuple[int, ...]]:
    N, A = G["N"], G["A"]
    non0 = [i for i in range(1, N) if not A[0, i]]
    T2 = [(0,)] + [(0, a) for a in non0]
    pal3 = [(0, a, 0) for a in non0]
    pal4 = [(0, a, 0, a) for a in non0]
    o_3is, _o_loop = m12.length3_word_orbits(G)
    orbs4 = get_4is_orbits(G) if ("4IS" in spec) else []

    if spec == "T2_pal4":
        return T2 + pal4
    if spec == "T2_pal3_pal4":
        return T2 + pal3 + pal4
    if spec == "T2_4IS_8":
        return T2 + [w for o in orbs4[:8] for w in o]
    if spec == "T2_3IS_8_pal4":
        return T2 + [w for o in o_3is[:8] for w in o] + pal4
    if spec == "T2_3IS_8_4IS_4":
        return T2 + [w for o in o_3is[:8] for w in o] + [w for o in orbs4[:4] for w in o]
    if spec == "T2_3IS_8_pal3_pal4":
        return T2 + [w for o in o_3is[:8] for w in o] + pal3 + pal4
    if spec == "T2_3IS_8_pal4_4IS_4":
        return T2 + [w for o in o_3is[:8] for w in o] + pal4 + [w for o in orbs4[:4] for w in o]
    if spec == "T2_3IS_16_pal4":
        return T2 + [w for o in o_3is[:16] for w in o] + pal4
    raise ValueError(f"Unknown spec {spec}")


def run_job(args: tuple[str, str, str, bool, int, bool]) -> dict:
    graph_name, mode, spec, commutative, scs_iters, want_export = args
    # Enforce single-thread BLAS inside worker
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[k] = "1"
    os.environ["CUDA_VISIBLE_DEVICES"] = ""

    t0 = time.perf_counter()
    alpha_target = 5.0 if graph_name == "C_5^2" else 4.0
    G = build_graph(graph_name)
    N, A, T = G["N"], G["A"], G["T"]
    chi_table, chi_orbs = G["chi_table"], G["chi_orbs"]
    orbs = m12.non_edge_orbits(G)

    basis_words = make_basis(G, spec)
    m = len(basis_words)
    canon = m12.make_canon_comm(G) if commutative else m12.make_canon_tracial(G)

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
                    const_r[0, t_i + 1] += sqN
                    const_r[t_i + 1, 0] += sqN
                else:
                    rows_r.extend([0, t_i + 1])
                    cols_r.extend([t_i + 1, 0])
                    vars_r.extend([ki, ki])
                    vals_r.extend([sqN, sqN])
            for (ki, s_i, t_i), val in acc.items():
                rv = float(val.real)
                if abs(rv) < 1e-13:
                    continue
                if ki == -1:
                    const_r[s_i + 1, t_i + 1] += rv
                else:
                    rows_r.append(s_i + 1)
                    cols_r.append(t_i + 1)
                    vars_r.append(ki)
                    vals_r.append(rv)
            block_specs.append({
                "chi_rep": c_rep, "mult": mult, "is_chi0": True, "pure_real": True,
                "dim": dim, "const": const_r,
                "rows": np.array(rows_r, dtype=np.int32),
                "cols": np.array(cols_r, dtype=np.int32),
                "vars": np.array(vars_r, dtype=np.int32),
                "vals": np.array(vals_r, dtype=float),
            })
        else:
            max_im = max((abs(v.imag) for v in acc.values()), default=0.0)
            pure_real = max_im < 1e-12
            dim = m if pure_real else 2 * m
            const_mat = np.zeros((dim, dim), dtype=float)
            rows_b, cols_b, vars_b, vals_b = [], [], [], []
            for (ki, s_i, t_i), val in acc.items():
                rv = float(val.real)
                iv = float(val.imag)
                if abs(rv) >= 1e-13:
                    if ki == -1:
                        if pure_real:
                            const_mat[s_i, t_i] += rv
                        else:
                            const_mat[s_i, t_i] += rv
                            const_mat[m + s_i, m + t_i] += rv
                    else:
                        if pure_real:
                            rows_b.append(s_i); cols_b.append(t_i); vars_b.append(ki); vals_b.append(rv)
                        else:
                            rows_b.extend([s_i, m + s_i]); cols_b.extend([t_i, m + t_i])
                            vars_b.extend([ki, ki]); vals_b.extend([rv, rv])
                if (not pure_real) and abs(iv) >= 1e-13:
                    if ki == -1:
                        const_mat[s_i, m + t_i] -= iv
                        const_mat[m + s_i, t_i] += iv
                    else:
                        rows_b.extend([s_i, m + s_i]); cols_b.extend([m + t_i, t_i])
                        vars_b.extend([ki, ki]); vals_b.extend([-iv, iv])
            block_specs.append({
                "chi_rep": c_rep, "mult": mult, "is_chi0": False, "pure_real": pure_real,
                "dim": dim, "const": const_mat,
                "rows": np.array(rows_b, dtype=np.int32),
                "cols": np.array(cols_b, dtype=np.int32),
                "vars": np.array(vars_b, dtype=np.int32),
                "vals": np.array(vals_b, dtype=float),
            })

    max_blk = max(b["dim"] for b in block_specs)
    build_s = time.perf_counter() - t0
    print(f"-> [{graph_name} | {mode}] comm={int(commutative)} m={m} max_blk={max_blk} n_vars={n_vars} build={build_s:.1f}s ...", flush=True)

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
        prob.solve(solver=cp.SCS, eps=2e-5, max_iters=scs_iters, acceleration_lookback=20, verbose=False)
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
            evs = np.linalg.eigvalsh(Z)
            min_dual_eig = min(min_dual_eig, float(evs[0]))
            const_dual += float(np.sum(Z * b["const"]))
            if len(b["vars"]) > 0:
                np.add.at(coeff_sum, b["vars"], Z[b["rows"], b["cols"]] * b["vals"])

            if b["is_chi0"]:
                word_class_energy["const_1"] += float(Z[0, 0]); total_tr += float(Z[0, 0])
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi + 1, wi + 1])
                    word_class_energy[classify_basis_word_q(w, A)] += e
                    total_tr += e
            elif b["pure_real"]:
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi, wi])
                    word_class_energy[classify_basis_word_q(w, A)] += e
                    total_tr += e
            else:
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi, wi] + Z[m + wi, m + wi])
                    word_class_energy[classify_basis_word_q(w, A)] += e
                    total_tr += e

            if want_export:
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
        d_floor = math.ceil(1.0 / (ub_ref - alpha_target)) if (
            graph_name == "Cbar_7^2" and ub_ref > alpha_target + 1e-6 and max_dual_coeff_err < 2e-3
        ) else None
        dual_info = {
            "const_dual_M": const_dual,
            "dual_gap": abs(const_dual - val) if val is not None else None,
            "min_dual_eig": min_dual_eig,
            "max_dual_coeff_err": max_dual_coeff_err,
            "d_min_floor": d_floor,
            "total_dual_trace": total_tr,
            "word_class_trace_share": {k: float(v / total_tr) for k, v in sorted(word_class_energy.items())},
        }
        if want_export and max_dual_coeff_err < 2e-3:
            dual_export = {"basis_words": [list(w) for w in basis_words], "blocks": exported_blocks}

    print(
        f"   done [{graph_name} | {mode}] val={val if val is not None else float('nan'):.7f} ({status}, {solve_s:.1f}s) "
        f"d_err={dual_info['max_dual_coeff_err'] if dual_info else -1:.2e} "
        f"d_min={dual_info['d_min_floor'] if dual_info else -1} "
        f"dc={[round(x['delta_comm'], 5) if x['delta_comm'] is not None else None for x in comm_defects]}",
        flush=True,
    )
    out = {
        "graph": graph_name, "mode": mode, "spec": spec, "commutative": commutative,
        "m_basis": m, "max_block_dim": max_blk, "n_vars": n_vars,
        "val": val, "status": status, "build_s": round(build_s, 2), "solve_s": round(solve_s, 2),
        "comm_defects": comm_defects, "dual_info": dual_info,
    }
    if dual_export is not None:
        out["dual_cert"] = dual_export
    return out


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("cbar7sq_t4tr_wick_out.json")
    t0 = time.perf_counter()

    # Keep export flags for the 3 mandatory certs + candidate pool (we prune extra large certs after Pool finishes)
    jobs = [
        ("C_5^2",    "T2_pal4",             "T2_pal4",             False, 8000, True),
        ("Cbar_7^2", "T2_pal4",             "T2_pal4",             False, 8000, True),
        ("Cbar_7^2", "T2_pal3_pal4",        "T2_pal3_pal4",        False, 8000, True),
        ("Cbar_7^2", "T2_4IS_8",            "T2_4IS_8",            False, 8000, True),
        ("Cbar_7^2", "T2_3IS_8_pal4_las",   "T2_3IS_8_pal4",       True,  5000, False),
        ("Cbar_7^2", "T2_3IS_8_pal4",       "T2_3IS_8_pal4",       False, 8000, True),
        ("Cbar_7^2", "T2_3IS_8_4IS_4",      "T2_3IS_8_4IS_4",      False, 8000, True),
        ("Cbar_7^2", "T2_3IS_8_pal3_pal4",  "T2_3IS_8_pal3_pal4",  False, 8000, True),
        ("Cbar_7^2", "T2_3IS_8_pal4_4IS_4", "T2_3IS_8_pal4_4IS_4", False, 8000, True),
        ("Cbar_7^2", "T2_3IS_16_pal4",      "T2_3IS_16_pal4",      False, 8000, True),
    ]
    with Pool(processes=10) as pool:
        runs = pool.map(run_job, jobs)

    # Prune dual_cert from jobs 4, 6..10 except the single tightest converged Cbar_7^2 quartic run
    always_keep = {("C_5^2", "T2_pal4"), ("Cbar_7^2", "T2_pal4"), ("Cbar_7^2", "T2_pal3_pal4")}
    best_idx = None
    best_val = float("inf")
    for idx, r in enumerate(runs):
        key = (r["graph"], r["mode"])
        if key in always_keep or r["commutative"]:
            continue
        di = r.get("dual_info") or {}
        if "dual_cert" in r and di.get("max_dual_coeff_err", 1.0) < 2e-3 and r["val"] is not None:
            if r["val"] < best_val:
                best_val = r["val"]
                best_idx = idx
    for idx, r in enumerate(runs):
        key = (r["graph"], r["mode"])
        if key not in always_keep and idx != best_idx and "dual_cert" in r:
            del r["dual_cert"]

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "tightest_exported_quartic": runs[best_idx]["mode"] if best_idx is not None else None,
        "runs": runs,
    }
    out_path.write_text(json.dumps(out))
    print(f"Saved {out_path} ({out_path.stat().st_size / 1e6:.2f} MB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
