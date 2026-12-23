#!/usr/bin/env python3
"""Chunk 25 Beta: Clique-Space Spectral Duals (phi_spec) & rank(B)<n / vartheta_K Graph Atlas.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-24/).

  - Part A: Verify ||B_tilde^T 1_I||_2^2 == |I| (incl. G_27 where rank(B)=21 < 27).
            Solve 4 clique-space spectral SDPs (phi_spec_ge_psd, phi_spec_eq_psd,
            phi_spec_ge_op, phi_spec_eq_op) via CLARABEL + SCS cross-check across the
            12-graph W32.3 suite, checking Gates 1-3 and G_27 < 9.
  - Part B: Atlas of {C_5, C_7, Cbar_7, C_9, Cbar_9, Petersen, Paley(13), Kneser(7,2), G_27}
            recording n, |K|, rank(B), alpha, ||BB^+ 1_I - 1_I||_2, vartheta, and vartheta_K.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import pathlib
import time
import warnings
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
VARTHETA_C5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int64)).astype(np.int64)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_kneser(n: int, k: int) -> np.ndarray:
    subs = list(itertools.combinations(range(n), k))
    m = len(subs)
    A = np.zeros((m, m), dtype=np.int64)
    sets = [set(s) for s in subs]
    for i in range(m):
        for j in range(i + 1, m):
            if not (sets[i] & sets[j]):
                A[i, j] = A[j, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int64)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_h8() -> np.ndarray:
    p17 = build_paley(17)
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(p17[np.ix_(s8, s8)])


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int64)
    IB = np.eye(B.shape[0], dtype=np.int64)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int64)
    return (P > 0).astype(np.int64)


def exact_alpha_milp(A: np.ndarray) -> tuple[int, list[int]]:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    Ml = lil_matrix((len(edges), n), dtype=np.float64)
    for r, (i, j) in enumerate(edges):
        Ml[r, i] = 1.0
        Ml[r, j] = 1.0
    res = milp(
        c=-np.ones(n, dtype=np.float64),
        integrality=np.ones(n, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(Ml.tocsc(), -np.inf, np.ones(len(edges), dtype=np.float64)),
    )
    assert res.success
    verts = [i for i in range(n) if res.x[i] > 0.5]
    sub = A[np.ix_(verts, verts)]
    assert int(np.sum(np.triu(sub, k=1))) == 0
    return len(verts), verts


def bron_kerbosch(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(int(j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    out.sort()
    return out


def build_B_and_Btilde(A: np.ndarray, cliques: list[tuple[int, ...]]) -> tuple[np.ndarray, np.ndarray]:
    n = A.shape[0]
    B = np.zeros((n, len(cliques)), dtype=np.float64)
    for j, cl in enumerate(cliques):
        for i in cl:
            B[i, j] = 1.0
    dk = np.sum(B, axis=1)
    B_tilde = (1.0 / np.sqrt(dk))[:, None] * B
    return B, B_tilde


def solve_phi_spec(
    A: np.ndarray,
    B_tilde: np.ndarray,
    psd: bool,
    equality: bool,
    cross_check_scs: bool = False,
) -> dict[str, Any]:
    n, k = B_tilde.shape
    Z = cp.Variable((k, k), symmetric=True)
    t = cp.Variable()
    M = B_tilde @ Z @ B_tilde.T
    cons = []
    if psd:
        cons.append(Z >> 0)
        cons.append(t * np.eye(k) - Z >> 0)
    else:
        cons.append(t * np.eye(k) - Z >> 0)
        cons.append(t * np.eye(k) + Z >> 0)

    ni, nj = np.nonzero(np.triu(comp_adj(A), k=1))
    if equality:
        cons.append(cp.diag(M) == 1.0)
        if len(ni) > 0:
            cons.append(M[ni, nj] == 1.0)
    else:
        cons.append(cp.diag(M) >= 1.0)
        if len(ni) > 0:
            cons.append(M[ni, nj] >= 1.0)

    prob = cp.Problem(cp.Minimize(t), cons)
    st_c = "error"
    val = None
    Z_val = None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        st_c = str(prob.status)
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and t.value is not None and Z.value is not None:
            val = float(t.value)
            Z_val = Z.value.copy()
    except Exception:
        pass

    scs_diff = None
    if val is None or cross_check_scs:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and t.value is not None and Z.value is not None:
            vs = float(t.value)
            if val is None:
                val = vs
                Z_val = Z.value.copy()
            else:
                scs_diff = abs(val - vs)
        elif val is None:
            return {"feasible": False, "status_clarabel": st_c, "status_scs": str(prob.status), "val": None, "clarabel_scs_diff": None}

    assert val is not None and Z_val is not None
    Mv = B_tilde @ Z_val @ B_tilde.T
    if equality:
        d_viol = float(np.max(np.abs(np.diag(Mv) - 1.0)))
        ne_viol = float(np.max(np.abs(Mv[ni, nj] - 1.0))) if len(ni) > 0 else 0.0
    else:
        d_viol = float(max(0.0, 1.0 - np.min(np.diag(Mv))))
        ne_viol = float(max(0.0, 1.0 - np.min(Mv[ni, nj]))) if len(ni) > 0 else 0.0
    op_check = float(np.max(np.abs(np.linalg.eigvalsh(Z_val))))
    assert d_viol <= 1e-5 and ne_viol <= 1e-5 and abs(op_check - val) <= 1e-4, (
        f"phi_spec resid fail: d={d_viol} ne={ne_viol} op={op_check} val={val}"
    )
    return {
        "feasible": True,
        "status_clarabel": st_c,
        "val": val,
        "op_check": op_check,
        "diag_viol": d_viol,
        "nonedge_viol": ne_viol,
        "clarabel_scs_diff": scs_diff,
    }


def solve_vartheta_and_vtK(A: np.ndarray, B: np.ndarray) -> dict[str, Any]:
    n = A.shape[0]
    ei, ej = np.nonzero(np.triu(A, k=1))
    # Standard vartheta
    X = cp.Variable((n, n), symmetric=True)
    c1 = [X >> 0, cp.trace(X) == 1.0]
    if len(ei) > 0:
        c1.append(X[ei, ej] == 0.0)
    p1 = cp.Problem(cp.Maximize(cp.sum(X)), c1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        p1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    vt = float(p1.value)

    # Reduced-rank vartheta_K
    U, sv, _ = np.linalg.svd(B, full_matrices=False)
    r = int(np.sum(sv > 1e-10))
    Ur = U[:, :r]
    Z = cp.Variable((r, r), symmetric=True)
    Xk = Ur @ Z @ Ur.T
    c2 = [Z >> 0, cp.trace(Z) == 1.0]
    if len(ei) > 0:
        c2.append(Xk[ei, ej] == 0.0)
    p2 = cp.Problem(cp.Maximize(cp.sum(Xk)), c2)
    vk = None
    st_c = "error"
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        st_c = str(p2.status)
        if p2.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and p2.value is not None:
            vk = float(p2.value)
    except Exception:
        pass
    st_s = "skipped"
    if vk is None:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            p2.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
        st_s = str(p2.status)
        if p2.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and p2.value is not None:
            vk = float(p2.value)
    return {
        "reduced_rank": r,
        "vartheta": vt,
        "vartheta_K": vk,
        "status_clarabel": st_c,
        "status_scs": st_s,
    }


def eval_gates(res_map: dict[str, dict[str, Any]]) -> dict[str, Any]:
    req = ("C_5", "C_5^2", "C_7", "C_7^2", "Cbar_7", "C_7 x Cbar_7", "G_27")
    if any(not res_map[g]["feasible"] for g in req):
        return {"all_feasible": False, "gate1_submult": False, "gate2_C5": False, "gate3_W32_3": False, "all_pass": False, "G27_beats_9": False}
    v = {g: float(res_map[g]["val"]) for g in req}
    g1 = (v["C_5^2"] <= v["C_5"] ** 2 + 1e-4) and (v["C_7^2"] <= v["C_7"] ** 2 + 1e-4) and (v["C_7 x Cbar_7"] <= v["C_7"] * v["Cbar_7"] + 1e-4)
    g2 = v["C_5"] >= VARTHETA_C5 - 1e-4
    g3 = (v["C_7"] < VARTHETA_C7 - 1e-4) and (v["Cbar_7"] > VARTHETA_CBAR7 + 1e-4)
    return {
        "all_feasible": True,
        "gate1_submult": bool(g1),
        "gate2_C5": bool(g2),
        "gate3_W32_3": bool(g3),
        "all_pass": bool(g1 and g2 and g3),
        "G27_beats_9": bool(v["G_27"] < 9.0 - 1e-4 and v["G_27"] >= 6.0 - 1e-4),
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    graphs = {
        "K_2": build_cycle(2),
        "P_3": build_path(3),
        "P_6": build_path(6),
        "C_5": build_cycle(5),
        "C_7": build_cycle(7),
        "Cbar_7": comp_adj(build_cycle(7)),
        "H_8": build_h8(),
        "Hbar_8": comp_adj(build_h8()),
        "G_27": build_g27(),
    }
    graphs["C_5^2"] = strong_product(graphs["C_5"], graphs["C_5"])
    graphs["C_7^2"] = strong_product(graphs["C_7"], graphs["C_7"])
    graphs["C_7 x Cbar_7"] = strong_product(graphs["C_7"], graphs["Cbar_7"])

    cliques = {gn: bron_kerbosch(A) for gn, A in graphs.items()}
    BBt = {gn: build_B_and_Btilde(graphs[gn], cliques[gn]) for gn in graphs}

    # Verify ||B_tilde^T 1_I||_2^2 == |I| on 6 key graphs (incl. G_27!)
    vi_checks = {}
    for gn in ("C_5", "C_7", "Cbar_7", "H_8", "Hbar_8", "G_27"):
        al, iv = exact_alpha_milp(graphs[gn])
        ind = np.zeros(graphs[gn].shape[0], dtype=np.float64)
        ind[iv] = 1.0
        v_I = BBt[gn][1].T @ ind
        n2 = float(np.dot(v_I, v_I))
        assert abs(n2 - float(al)) < 1e-11
        vi_checks[gn] = {"alpha": al, "norm_vI_sq": n2}

    # Part A: 4 clique-space spectral duals
    scs_set = {"C_5", "C_7", "Cbar_7", "G_27"}
    specs = {
        "ge_psd": (True, False),
        "eq_psd": (True, True),
        "ge_op": (False, False),
        "eq_op": (False, True),
    }
    part_a_results: dict[str, Any] = {}
    part_a_gates: dict[str, Any] = {}
    for sname, (psd, eq) in specs.items():
        rmap = {gn: solve_phi_spec(graphs[gn], BBt[gn][1], psd=psd, equality=eq, cross_check_scs=(gn in scs_set)) for gn in graphs}
        part_a_results[sname] = rmap
        part_a_gates[sname] = eval_gates(rmap)

    # Part B: rank(B) < n & vartheta_K atlas
    atlas_graphs = {
        "C_5": graphs["C_5"],
        "C_7": graphs["C_7"],
        "Cbar_7": graphs["Cbar_7"],
        "C_9": build_cycle(9),
        "Cbar_9": comp_adj(build_cycle(9)),
        "Petersen": build_kneser(5, 2),
        "Paley_13": build_paley(13),
        "Kneser_7_2": build_kneser(7, 2),
        "G_27": graphs["G_27"],
    }
    atlas_rows = {}
    any_strict_vtK = []
    for gn, A in atlas_graphs.items():
        cl = bron_kerbosch(A)
        B, _ = build_B_and_Btilde(A, cl)
        al, iv = exact_alpha_milp(A)
        ind = np.zeros(A.shape[0], dtype=np.float64)
        ind[iv] = 1.0
        proj_err = float(np.linalg.norm(B @ (np.linalg.pinv(B) @ ind) - ind))
        vt_info = solve_vartheta_and_vtK(A, B)
        strict_gap = (
            vt_info["vartheta_K"] is not None
            and vt_info["vartheta_K"] < vt_info["vartheta"] - 1e-4
        )
        if strict_gap and proj_err < 1e-8:
            any_strict_vtK.append(gn)
        atlas_rows[gn] = {
            "n": int(A.shape[0]),
            "n_cliques": len(cl),
            "rank_B": vt_info["reduced_rank"],
            "alpha": al,
            "proj_err_1I": proj_err,
            "1I_in_im_B": bool(proj_err < 1e-8),
            **vt_info,
            "strict_vtK_lt_vt": bool(strict_gap),
        }

    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Beta-Clique-Space-Spectral-Duals-And-Atlas",
            "chunk": 25,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_vI_checks": vi_checks,
        "part_a_phi_spec": part_a_results,
        "part_a_gates": part_a_gates,
        "part_b_atlas": atlas_rows,
        "summary": {
            "any_phi_spec_passes_W32_3": bool(any(g["all_pass"] for g in part_a_gates.values())),
            "any_phi_spec_G27_beats_9": bool(any(g["G27_beats_9"] for g in part_a_gates.values())),
            "ge_psd_key": {g: round(part_a_results["ge_psd"][g]["val"], 6) if part_a_results["ge_psd"][g]["feasible"] else None for g in ("C_5", "C_7", "Cbar_7", "G_27")},
            "eq_psd_key": {g: round(part_a_results["eq_psd"][g]["val"], 6) if part_a_results["eq_psd"][g]["feasible"] else None for g in ("C_5", "C_7", "Cbar_7", "G_27")},
            "atlas_rank_deficient": [g for g, r in atlas_rows.items() if r["rank_B"] < r["n"]],
            "atlas_strict_vtK_with_1I_in_imB": any_strict_vtK,
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    lines = [
        "# Chunk 25 — `Beta-Clique-Space-Spectral-Duals-And-Atlas` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Clique-Space Spectral Duals (`phi_spec`, 12 Graphs)",
        "",
        "| Graph | `ge_psd` | `eq_psd` | `ge_op` | `eq_op` |",
        "|---|---:|---:|---:|---:|",
    ]
    gnames = list(res["part_a_phi_spec"]["ge_psd"].keys())
    for gn in gnames:
        vals = []
        for k in ("ge_psd", "eq_psd", "ge_op", "eq_op"):
            r = res["part_a_phi_spec"][k][gn]
            vals.append(f"{r['val']:.6f}" if r["feasible"] else "infeas")
        lines.append(f"| `{gn}` | {vals[0]} | {vals[1]} | {vals[2]} | {vals[3]} |")
    lines.extend(["", "### Gates", ""])
    for k, g in res["part_a_gates"].items():
        lines.append(f"- `{k}`: `{g}`")
    lines.extend(
        [
            "",
            "## 2. Part B — `rank(B) < n` & `vartheta_K` Atlas",
            "",
            "| Graph | `n` | `|K|` | `rank(B)` | `alpha` | `||BB^+1_I - 1_I||` | `vartheta` | `vartheta_K` |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for gn, r in res["part_b_atlas"].items():
        vks = f"{r['vartheta_K']:.6f}" if r["vartheta_K"] is not None else "infeas"
        lines.append(
            f"| `{gn}` | {r['n']} | {r['n_cliques']} | {r['rank_B']} | {r['alpha']} | {r['proj_err_1I']:.4f} | {r['vartheta']:.6f} | {vks} |"
        )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
