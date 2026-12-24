#!/usr/bin/env python3
"""Move 15 Part 3: Multi-orbit degree-3 tracial SOS anatomy (T_2 -> T_{2+all_pal} ->
T_{2+multi_3IS} -> T_{2+multi_pal+multi_3IS+multi_loop}) + commutative Las3 comparison
on C_5^2 (Gate G1), Cbar_7^2 (alpha=4), and C_7^2 (alpha=10).

Imports Move 12's exact verified abelian Cayley + Stab_0 symmetry-reduction engine.
Designed to run on remote `wick` CPU (CUDA_VISIBLE_DEVICES="").
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

# Allow importing move12_tracial_sos_anatomy from same directory on wick
sys.path.insert(0, str(Path(__file__).resolve().parent))
import move12_tracial_sos_anatomy as m12


def build_multi_basis(G: dict, mode: str) -> list[tuple[int, ...]]:
    N = G["N"]
    A = G["A"]
    non0 = [i for i in range(1, N) if not A[0, i]]
    orbs = m12.non_edge_orbits(G)
    o_3is, o_loop = m12.length3_word_orbits(G)

    W: list[tuple[int, ...]] = [(0,)]
    for a in non0:
        W.append((0, a))
    if mode in ("T2", "Las2"):
        return W
    if mode == "T2_all_pal":
        for a in non0:
            W.append((0, a, 0))
        return W
    if mode == "T2_3IS_4":
        for o in o_3is[:4]:
            W.extend(o)
        return W
    if mode == "T2_3IS_8":
        for o in o_3is[:8]:
            W.extend(o)
        return W
    if mode == "T2_3IS_6_las":
        for o in o_3is[:6]:
            W.extend(o)
        return W
    if mode == "T2_3IS_8_las":
        for o in o_3is[:8]:
            W.extend(o)
        return W
    if mode == "T2_all_pal_3IS_4":
        for a in non0:
            W.append((0, a, 0))
        for o in o_3is[:4]:
            W.extend(o)
        return W
    if mode == "T2_all_pal_3IS_6":
        for a in non0:
            W.append((0, a, 0))
        for o in o_3is[:6]:
            W.extend(o)
        return W
    if mode == "T2_all_pal_3IS_6_loop_4":
        for a in non0:
            W.append((0, a, 0))
        for o in o_3is[:6]:
            W.extend(o)
        for o in o_loop[:4]:
            W.extend(o)
        return W
    if mode == "T2_all_pal_3IS_6_loop_6":
        for a in non0:
            W.append((0, a, 0))
        for o in o_3is[:6]:
            W.extend(o)
        for o in o_loop[:6]:
            W.extend(o)
        return W
    if mode == "T2_all_pal_loop_6":
        for a in non0:
            W.append((0, a, 0))
        for o in o_loop[:6]:
            W.extend(o)
        return W
    raise ValueError(f"Unknown mode: {mode}")


def solve_fast_tracial(
    G: dict,
    basis_words: list[tuple[int, ...]],
    mode: str,
    commutative: bool = False,
    export_dual: bool = False,
    scs_max_iters: int = 15000,
    scs_eps: float = 1e-5,
) -> dict:
    """Same exact formulation as Move 12, with fast SCS settings for larger multi-orbit bases."""
    t0 = time.perf_counter()
    N = G["N"]
    T = G["T"]
    chi_table = G["chi_table"]
    chi_orbs = G["chi_orbs"]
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
    max_herm_err = 0.0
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
            sym_check = defaultdict(float)
            for (ki, s_i, t_i), val in acc.items():
                rv = float(val.real)
                if abs(val.imag) > max_herm_err:
                    max_herm_err = abs(val.imag)
                if abs(rv) < 1e-13:
                    continue
                if ki == -1:
                    const_r[s_i + 1, t_i + 1] += rv
                else:
                    rows_r.append(s_i + 1)
                    cols_r.append(t_i + 1)
                    vars_r.append(ki)
                    vals_r.append(rv)
                    sym_check[(ki, s_i, t_i)] += rv
            for (ki, s_i, t_i), v in sym_check.items():
                max_herm_err = max(max_herm_err, abs(v - sym_check.get((ki, t_i, s_i), 0.0)))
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
            sym_r = defaultdict(float)
            sym_i = defaultdict(float)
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
                        sym_r[(ki, s_i, t_i)] += rv
                if (not pure_real) and abs(iv) >= 1e-13:
                    if ki == -1:
                        const_mat[s_i, m + t_i] -= iv
                        const_mat[m + s_i, t_i] += iv
                    else:
                        rows_b.extend([s_i, m + s_i]); cols_b.extend([m + t_i, t_i])
                        vars_b.extend([ki, ki]); vals_b.extend([-iv, iv])
                        sym_i[(ki, s_i, t_i)] += iv
            for (ki, s_i, t_i), v in sym_r.items():
                max_herm_err = max(max_herm_err, abs(v - sym_r.get((ki, t_i, s_i), 0.0)))
            for (ki, s_i, t_i), v in sym_i.items():
                max_herm_err = max(max_herm_err, abs(v + sym_i.get((ki, t_i, s_i), 0.0)))
            block_specs.append({
                "chi_rep": c_rep, "mult": mult, "is_chi0": False, "pure_real": pure_real,
                "dim": dim, "const": const_mat,
                "rows": np.array(rows_b, dtype=np.int32),
                "cols": np.array(cols_b, dtype=np.int32),
                "vars": np.array(vars_b, dtype=np.int32),
                "vals": np.array(vals_b, dtype=float),
            })

    assert max_herm_err < 1e-10, f"Herm err {max_herm_err}"
    max_blk = max(b["dim"] for b in block_specs)
    build_s = time.perf_counter() - t0
    print(
        f"  -> [{G['name']:8s} | {mode:24s}] comm={int(commutative)} m={m:3d} "
        f"max_blk={max_blk:3d} n_vars={n_vars:5d} build={build_s:.1f}s ...",
        flush=True,
    )

    y = cp.Variable(n_vars)
    constraints = []
    for b in block_specs:
        d = b["dim"]
        if len(b["vars"]) == 0:
            constraints.append(cp.Constant(b["const"]) >> 0)
            continue
        flat_idx = b["cols"] * d + b["rows"]
        A_sp = csc_matrix((b["vals"], (flat_idx, b["vars"])), shape=(d * d, n_vars))
        M_expr = cp.reshape(b["const"].ravel(order="F") + A_sp @ y, (d, d), order="F")
        constraints.append(M_expr >> 0)

    prob = cp.Problem(cp.Maximize(N * y[0]), constraints)
    t_solve = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.SCS, eps=scs_eps, max_iters=scs_max_iters, acceleration_lookback=20)
    solve_s = time.perf_counter() - t_solve
    val = float(prob.value) if prob.value is not None else None
    status = str(prob.status)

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
                word_class_energy["const_1"] += float(Z[0, 0])
                total_tr += float(Z[0, 0])
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi + 1, wi + 1])
                    word_class_energy[m12.classify_basis_word(w, G["A"])] += e
                    total_tr += e
            elif b["pure_real"]:
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi, wi])
                    word_class_energy[m12.classify_basis_word(w, G["A"])] += e
                    total_tr += e
            else:
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi, wi] + Z[m + wi, m + wi])
                    word_class_energy[m12.classify_basis_word(w, G["A"])] += e
                    total_tr += e

            if export_dual:
                if b["is_chi0"] or b["pure_real"]:
                    exported_blocks.append({
                        "chi_rep": b["chi_rep"], "mult": b["mult"],
                        "is_chi0": b["is_chi0"], "pure_real": True,
                        "H_re": np.round(Z, 12).tolist(), "H_im": None,
                    })
                else:
                    Z11, Z12 = Z[:m, :m], Z[:m, m:]
                    Z21, Z22 = Z[m:, :m], Z[m:, m:]
                    exported_blocks.append({
                        "chi_rep": b["chi_rep"], "mult": b["mult"],
                        "is_chi0": False, "pure_real": False,
                        "H_re": np.round(Z11 + Z22, 12).tolist(),
                        "H_im": np.round(Z21 - Z12, 12).tolist(),
                    })

        target = np.zeros(n_vars, dtype=float)
        target[0] = -float(N)
        max_dual_coeff_err = float(np.max(np.abs(coeff_sum - target)))
        dual_info = {
            "const_dual_M": const_dual,
            "dual_gap": abs(const_dual - val) if val is not None else None,
            "min_dual_eig": min_dual_eig,
            "max_dual_coeff_err": max_dual_coeff_err,
            "total_dual_trace": total_tr,
            "word_class_trace_share": {k: float(v / total_tr) for k, v in sorted(word_class_energy.items())},
        }
        if export_dual:
            dual_export = {"basis_words": [list(w) for w in basis_words], "blocks": exported_blocks}

    d_err_s = f"{dual_info['max_dual_coeff_err']:.2e}" if dual_info else "n/a"
    m_eig_s = f"{dual_info['min_dual_eig']:.2e}" if dual_info else "n/a"
    print(
        f"     done [{G['name']:8s} | {mode:24s}] val={val:.7f} ({status}, {solve_s:.2f}s) "
        f"d_err={d_err_s} min_eig={m_eig_s}",
        flush=True,
    )
    out = {
        "graph": G["name"],
        "mode": mode,
        "commutative": commutative,
        "m_basis": m,
        "max_block_dim": max_blk,
        "n_vars": n_vars,
        "val": val,
        "status": status,
        "build_s": round(build_s, 2),
        "solve_s": round(solve_s, 2),
        "dual_info": dual_info,
    }
    if dual_export is not None:
        out["dual_cert"] = dual_export
    return out


def _run_job(args):
    g_key, mode, comm, exp_d, iters = args
    if g_key == "C_5^2":
        G = m12.make_abelian_graph("C_5^2", (5, 5), lambda d: d[0] in (0, 1, 4) and d[1] in (0, 1, 4), m12.stab_d4)
    elif g_key == "Cbar_7^2":
        G = m12.make_abelian_graph("Cbar_7^2", (7, 7), lambda d: d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5), m12.stab_d4)
    elif g_key == "C_7^2":
        G = m12.make_abelian_graph("C_7^2", (7, 7), lambda d: d[0] in (0, 1, 6) and d[1] in (0, 1, 6), m12.stab_d4)
    else:
        raise ValueError(g_key)
    return solve_fast_tracial(G, build_multi_basis(G, mode), mode, comm, exp_d, scs_max_iters=iters)


def main() -> None:
    from multiprocessing import Pool
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("t3tr_multiorbit_wick_out.json")
    t0 = time.perf_counter()

    # Keep exact multi-orbit bases with fast parallel execution (1 core per SDP on wick 32c CPU).
    # Note: drop the heaviest loop_4/loop_6 only if needed; run them alongside faster jobs in parallel!
    jobs = [
        # 1. Gate G1 (C_5^2, alpha=5)
        ("C_5^2", "T2", False, False, 10000),
        ("C_5^2", "T2_all_pal", False, False, 15000),
        ("C_5^2", "T2_all_pal_3IS_4", False, True, 15000),
        # 2. Cbar_7^2 (49v, alpha=4, Move 12 T2=4.055552, Las2=4.022228)
        ("Cbar_7^2", "T2", False, False, 10000),
        ("Cbar_7^2", "T2_all_pal", False, False, 15000),
        ("Cbar_7^2", "T2_3IS_4", False, False, 15000),
        ("Cbar_7^2", "T2_3IS_8", False, True, 15000),
        ("Cbar_7^2", "T2_all_pal_3IS_6", False, True, 15000),
        ("Cbar_7^2", "T2_3IS_6_las", True, False, 15000),
        ("Cbar_7^2", "T2_3IS_8_las", True, False, 15000),
        # 3. C_7^2 (49v, alpha=10, Move 12 T2=10.063514, Las2=10.014242)
        ("C_7^2", "T2", False, False, 10000),
        ("C_7^2", "T2_all_pal", False, True, 15000),
        ("C_7^2", "T2_all_pal_3IS_6", False, True, 15000),
        ("C_7^2", "T2_3IS_6_las", True, False, 15000),
    ]
    n_workers = min(len(jobs), 14)
    print(f"Launching {len(jobs)} independent tracial SDPs across {n_workers} CPU cores on wick ...", flush=True)
    with Pool(processes=n_workers) as pool:
        runs = pool.map(_run_job, jobs)

    out = {"total_elapsed_s": round(time.perf_counter() - t0, 2), "n_workers": n_workers, "runs": runs}
    out_path.write_text(json.dumps(out))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1e6:.2f} MB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
