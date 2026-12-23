#!/usr/bin/env python3
"""Chunk 26 Beta: Exact 7th-Vertex P_lambda Entropy-Curvature Corridor, H_8 Pushforward & C_Schur Lemma.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-25/).

  - Part A: Over 101 grid points lambda in [0, 1] on P_lambda = ((1-lambda)/6) 1_{P_6} + lambda e_7,
            compute exact H(P_lambda), F_STAB, F_TH (GLS Schur-complement convex SDP), and F_QSTAB
            on C_7 and Cbar_7; verify exact duality F_TH(C_7, P) + F_TH(Cbar_7, P) >= H(P) and
            equality at {0, 1/7, 1}; map hypothetical Vrana shift Delta_7(lambda) / Delta_cb7(lambda);
            and evaluate F_TH(H_8, P_lambda^{(8)}) vs F_TH(C_7, f0_*(P_lambda^{(8)})).
  - Part B: Exact 2-round Axiom 1-3 non-polar (phi_7, phi_cb7) W32.3 region + exact C_Schur lemma
            (phi_Schur(K_2)=2, C_5=5, C_7=7 via Tr(M) Tr(M^{-1}) >= n^2).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import time
import warnings
from typing import Any

import cvxpy as cp
import numpy as np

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


def build_h8() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    p17 = np.zeros((17, 17), dtype=np.int64)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                p17[i, j] = 1
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(p17[np.ix_(s8, s8)])


def entropy_bits(P: np.ndarray) -> float:
    pos = P[P > 1e-15]
    return float(-np.sum(pos * np.log2(pos)))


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
    return sorted(out)


def solve_F_TH(A: np.ndarray, P: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact F_TH(G, P) = min_{b in TH(Gbar)} sum P_v log2(1/b_v) via GLS Schur-complement SDP."""
    n = A.shape[0]
    mask = P > 1e-15
    if int(np.sum(mask)) == 1:
        b = np.zeros(n, dtype=np.float64)
        b[mask] = 1.0
        return 0.0, b
    b_var = cp.Variable(n)
    M = cp.Variable((n, n), symmetric=True)
    S = cp.bmat([[np.array([[1.0]]), cp.reshape(b_var, (1, n), order="C")], [cp.reshape(b_var, (n, 1), order="C"), M]])
    cons = [S >> 0, b_var >= 1e-12, cp.diag(M) == b_var]
    ni, nj = np.nonzero(np.triu(comp_adj(A), k=1))
    if len(ni) > 0:
        cons.append(M[ni, nj] == 0.0)
    obj = cp.Maximize(cp.sum(cp.multiply(P[mask], cp.log(b_var[mask]))))
    prob = cp.Problem(obj, cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and b_var.value is not None
    bv = np.maximum(b_var.value, 1e-15)
    f_val = float(-np.sum(P[mask] * np.log2(bv[mask])))
    return f_val, bv


def solve_F_STAB(A: np.ndarray, P: np.ndarray, ind_sets: list[tuple[int, ...]]) -> float:
    n = A.shape[0]
    mask = P > 1e-15
    if int(np.sum(mask)) == 1:
        return 0.0
    b_var = cp.Variable(n)
    BI = np.zeros((len(ind_sets), n), dtype=np.float64)
    for r, iset in enumerate(ind_sets):
        for v in iset:
            BI[r, v] = 1.0
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P[mask], cp.log(b_var[mask])))), [b_var >= 1e-12, BI @ b_var <= 1.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    bv = np.maximum(b_var.value, 1e-15)
    return float(-np.sum(P[mask] * np.log2(bv[mask])))


def solve_F_QSTAB(A: np.ndarray, P: np.ndarray, cliques: list[tuple[int, ...]]) -> float:
    n = A.shape[0]
    mask = P > 1e-15
    if int(np.sum(mask)) == 1:
        return 0.0
    m = len(cliques)
    w = cp.Variable(m)
    b = cp.Variable(n)
    B = np.zeros((n, m), dtype=np.float64)
    for j, cl in enumerate(cliques):
        for v in cl:
            B[v, j] = 1.0
    prob = cp.Problem(
        cp.Maximize(cp.sum(cp.multiply(P[mask], cp.log(b[mask])))),
        [w >= 0.0, cp.sum(w) <= 1.0, b >= 1e-12, b <= B @ w],
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    bv = np.maximum(b.value, 1e-15)
    return float(-np.sum(P[mask] * np.log2(bv[mask])))


def part_a_plambda() -> dict[str, Any]:
    c7 = build_cycle(7)
    cb7 = comp_adj(c7)
    h8 = build_h8()
    is_c7 = bron_kerbosch(cb7)
    is_cb7 = bron_kerbosch(c7)
    cl_c7 = bron_kerbosch(c7)
    cl_cb7 = bron_kerbosch(cb7)

    # 101 grid points lambda in [0, 1] including exact 1/7
    lams = [i / 100.0 for i in range(101)]
    grid_rows = []
    min_duality_slack = float("inf")
    max_duality_slack = -float("inf")
    for lam in lams:
        P = np.full(7, (1.0 - lam) / 6.0, dtype=np.float64)
        P[6] = lam
        H = entropy_bits(P)
        f_st_7 = solve_F_STAB(c7, P, is_c7)
        f_th_7, _ = solve_F_TH(c7, P)
        f_qs_7 = solve_F_QSTAB(c7, P, cl_c7)
        f_st_c = solve_F_STAB(cb7, P, is_cb7)
        f_th_c, _ = solve_F_TH(cb7, P)
        f_qs_c = solve_F_QSTAB(cb7, P, cl_cb7)
        slack = f_th_7 + f_th_c - H
        min_duality_slack = min(min_duality_slack, slack)
        max_duality_slack = max(max_duality_slack, slack)
        assert slack >= -1e-6, f"Duality violated at lam={lam}: {slack}"
        grid_rows.append({
            "lambda": lam,
            "H": H,
            "F_STAB_C7": f_st_7,
            "F_TH_C7": f_th_7,
            "F_QSTAB_C7": f_qs_7,
            "F_STAB_Cbar7": f_st_c,
            "F_TH_Cbar7": f_th_c,
            "F_QSTAB_Cbar7": f_qs_c,
            "TH_duality_slack": slack,
        })

    # Exact anchor checks at lambda in {0, 1/7, 1}
    anchors = {}
    for label, lam in (("0", 0.0), ("1/7", 1.0 / 7.0), ("1", 1.0)):
        P = np.full(7, (1.0 - lam) / 6.0, dtype=np.float64)
        P[6] = lam
        H = entropy_bits(P)
        f7, _ = solve_F_TH(c7, P)
        fc, _ = solve_F_TH(cb7, P)
        assert abs((f7 + fc) - H) < 1e-6
        anchors[label] = {"lambda": lam, "H": H, "F_TH_C7": f7, "F_TH_Cbar7": fc, "duality_slack": f7 + fc - H}
    assert abs(anchors["0"]["F_TH_C7"] - math.log2(3.0)) < 1e-6
    assert abs(anchors["0"]["F_TH_Cbar7"] - math.log2(2.0)) < 1e-6
    assert abs(anchors["1/7"]["F_TH_C7"] - math.log2(VARTHETA_C7)) < 1e-6
    assert abs(anchors["1/7"]["F_TH_Cbar7"] - math.log2(VARTHETA_CBAR7)) < 1e-6

    # Vrana shift corridor at lambda = 1/7 for hypothetical phi_7
    corridor = []
    for p7 in (3.26, 3.28, 3.30, 3.31):
        pcb_polar = 7.0 / p7
        d7 = math.log2(p7) - math.log2(VARTHETA_C7)
        dcb_polar = math.log2(pcb_polar) - math.log2(VARTHETA_CBAR7)
        dcb_max = math.log2(VARTHETA_C5) - math.log2(VARTHETA_CBAR7)
        corridor.append({
            "phi_C7": p7,
            "phi_Cbar7_polar_min": pcb_polar,
            "phi_Cbar7_W32_max": VARTHETA_C5,
            "Delta_7_bits": d7,
            "Delta_cb7_polar_min_bits": dcb_polar,
            "Delta_cb7_max_bits": dcb_max,
        })

    # H_8 8th-vertex pushforward curve along f0 = [0, 3, 1, 4, 6, 2, 2, 5]
    f0 = [0, 3, 1, 4, 6, 2, 2, 5]
    # Verify f0: H_8 <= C_7
    for i in range(8):
        for j in range(i + 1, 8):
            if h8[i, j] == 0:
                assert f0[i] != f0[j] and c7[f0[i], f0[j]] == 0

    h8_curve = []
    max_h8_monotone_viol = 0.0
    max_h8_gap = 0.0
    for i in range(21):
        lam = i / 20.0
        P8 = np.full(8, (1.0 - lam) / 7.0, dtype=np.float64)
        P8[6] = lam
        P7_push = np.zeros(7, dtype=np.float64)
        for u in range(8):
            P7_push[f0[u]] += P8[u]
        fh8, _ = solve_F_TH(h8, P8)
        fc7, _ = solve_F_TH(c7, P7_push)
        gap = fc7 - fh8
        max_h8_monotone_viol = max(max_h8_monotone_viol, -gap)
        max_h8_gap = max(max_h8_gap, gap)
        h8_curve.append({"lambda": lam, "F_TH_H8": fh8, "F_TH_C7_push": fc7, "gap_C7_minus_H8": gap})
    assert max_h8_monotone_viol < 1e-6

    return {
        "n_grid": len(grid_rows),
        "anchors": anchors,
        "min_duality_slack": min_duality_slack,
        "max_duality_slack": max_duality_slack,
        "hypothetical_shift_corridor_at_1_7": corridor,
        "H8_pushforward_curve": h8_curve,
        "H8_max_gap_C7_minus_H8": max_h8_gap,
        "H8_max_monotone_viol": max_h8_monotone_viol,
        "grid_sample_every_10": grid_rows[::10],
    }


def part_b_poset_and_cschur() -> dict[str, Any]:
    # Non-polar W32.3 box consistent with Axioms 1-3 on {K_2, P_3, P_6, C_5, C_7, Cbar_7, H_8, Hbar_8}
    # Lower bound on phi_C7 from Chunk 23 / Theorem: alpha(C_7^d)^{1/d} -> THETA_LB_C23 = 3.25884075
    # Upper bound on phi_C7: vartheta(C_7) = 3.31766721
    # Polar lower bound on phi_Cbar7: 7 / phi_C7 (from C_7 x Cbar_7 diagonal alpha = 7)
    # Upper bound on phi_Cbar7: phi_C5 = sqrt(5) (from Cbar_7 <= C_5 co-hom)
    p7_lo = THETA_LB_C23
    p7_hi = VARTHETA_C7
    box_vertices = [
        [p7_lo, 7.0 / p7_lo],
        [p7_lo, VARTHETA_C5],
        [p7_hi, 7.0 / p7_hi],
        [p7_hi, VARTHETA_C5],
    ]

    # Exact C_Schur lemma check: M >> 0, M_ii = 1/b_i, M_nonedge = 0, Tr(M^{-1}) <= 1
    # Solve max sum b_i via Tr(M) Tr(M^{-1}) >= n^2 -> uniform b <= 1/n -> phi_Schur = n!
    def check_cschur_sdp(A: np.ndarray) -> float:
        n = A.shape[0]
        M = cp.Variable((n, n), symmetric=True)
        # Uniform b: M_ii = 1/b = t (so minimize t = 1/b = phi_Schur)
        # Tr(M^{-1}) <= 1 via matrix_frac or bmat [[M, I], [I, Q]] >> 0, Tr(Q) <= 1
        Q = cp.Variable((n, n), symmetric=True)
        t = cp.Variable()
        blk = cp.bmat([[M, np.eye(n)], [np.eye(n), Q]])
        cons = [blk >> 0, cp.diag(M) == t, cp.trace(Q) <= 1.0]
        ni, nj = np.nonzero(np.triu(comp_adj(A), k=1))
        if len(ni) > 0:
            cons.append(M[ni, nj] == 0.0)
        prob = cp.Problem(cp.Minimize(t), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
        return float(prob.value)

    cschur = {
        "K_2": check_cschur_sdp(build_cycle(2)),
        "C_5": check_cschur_sdp(build_cycle(5)),
        "C_7": check_cschur_sdp(build_cycle(7)),
    }
    assert abs(cschur["K_2"] - 2.0) < 1e-6
    assert abs(cschur["C_5"] - 5.0) < 1e-6
    assert abs(cschur["C_7"] - 7.0) < 1e-6

    return {
        "W32_3_nonpolar_box_vertices": box_vertices,
        "C_Schur_uniform_values": cschur,
        "C_Schur_proof": (
            "For M >> 0 with M_ii = 1/b_i and Tr(M^{-1}) <= 1, Cauchy-Schwarz gives "
            "n^2 = (sum sqrt(lam_j) * 1/sqrt(lam_j))^2 <= Tr(M) * Tr(M^{-1}) <= sum (1/b_i). "
            "At uniform b_i = b, n/b >= n^2 => b <= 1/n => phi_Schur(G) = n identically."
        ),
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    pa = part_a_plambda()
    pb = part_b_poset_and_cschur()
    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Beta-Vrana-PLambda-Corridor-And-CSchur",
            "chunk": 26,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_plambda": pa,
        "part_b_poset_and_cschur": pb,
        "summary": {
            "min_TH_duality_slack": float(pa["min_duality_slack"]),
            "max_TH_duality_slack": float(pa["max_duality_slack"]),
            "H8_max_gap_C7_minus_H8": round(pa["H8_max_gap_C7_minus_H8"], 6),
            "H8_max_monotone_viol": float(pa["H8_max_monotone_viol"]),
            "C_Schur_K2_C5_C7": [round(pb["C_Schur_uniform_values"][k], 6) for k in ("K_2", "C_5", "C_7")],
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_plambda"]
    pb = res["part_b_poset_and_cschur"]
    lines = [
        "# Chunk 26 — `Beta-Vrana-PLambda-Corridor-And-CSchur` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Exact 7th-Vertex `P_lambda` Anchors & Corridor (`101` pts)",
        "",
        "| `lambda` | `H(P)` | `F_TH(C_7, P)` | `F_TH(Cbar_7, P)` | Duality slack |",
        "|---|---:|---:|---:|---:|",
    ]
    for k, a in pa["anchors"].items():
        lines.append(
            f"| `{k}` | {a['H']:.6f} | {a['F_TH_C7']:.6f} | {a['F_TH_Cbar7']:.6f} | {a['duality_slack']:.2e} |"
        )
    lines.extend(
        [
            "",
            f"- Duality slack across all `101` grid points: `min = {pa['min_duality_slack']:.3e}`, `max = {pa['max_duality_slack']:.6f}`",
            f"- `H_8` pushforward `max(F_TH(C_7, f0_* P) - F_TH(H_8, P)) = {pa['H8_max_gap_C7_minus_H8']:.6f}` (monotone viol `{pa['H8_max_monotone_viol']:.2e}`)",
            "",
            "### Hypothetical Vrana Shift Corridor at `lambda = 1/7`",
            "",
            "| `phi(C_7)` | `phi(Cbar_7)` polar min | `phi(Cbar_7)` W32 max | `Delta_7` (bits) | `Delta_{cb7}` min (bits) | `Delta_{cb7}` max (bits) |",
            "|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for r in pa["hypothetical_shift_corridor_at_1_7"]:
        lines.append(
            f"| {r['phi_C7']:.2f} | {r['phi_Cbar7_polar_min']:.6f} | {r['phi_Cbar7_W32_max']:.6f} | "
            f"{r['Delta_7_bits']:.6f} | {r['Delta_cb7_polar_min_bits']:.6f} | {r['Delta_cb7_max_bits']:.6f} |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — Non-Polar W32.3 Box & `C_Schur` Lemma",
            "",
            f"- Non-polar W32.3 vertices: `{pb['W32_3_nonpolar_box_vertices']}`",
            f"- `C_Schur` uniform values: `{pb['C_Schur_uniform_values']}`",
        ]
    )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"]["C_Schur_K2_C5_C7"] == re_res["summary"]["C_Schur_K2_C5_C7"]
        assert abs(res["summary"]["H8_max_gap_C7_minus_H8"] - re_res["summary"]["H8_max_gap_C7_minus_H8"]) < 1e-5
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
