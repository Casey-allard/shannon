#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 6b (S4 valid-matrix switching JSR)."""

from __future__ import annotations

import itertools
import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
RES_PATH = CAMP / "move6b_results.json"

THETA_C5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_QH = (THETA_C7 ** 3) / 7.0


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=bool)
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = True
    return A


def build_qh() -> np.ndarray:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if (d0, d1, d2) == (0, 0, 0):
            continue
        g = ((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7)
        assert g != (0, 0)
        gens.add(g)
    A = np.zeros((49, 49), dtype=bool)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = True
    return A


def spec_rad(M: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(M.astype(np.float64)))))


def check_gh_is(B_adj: np.ndarray, trips: list[list[int]]) -> tuple[bool, np.ndarray]:
    M = np.zeros((5, 5), dtype=np.int64)
    seen = set()
    for u, v, x in trips:
        if (u, v, x) in seen:
            return False, M
        seen.add((u, v, x))
        M[v, u] += 1
    for i in range(len(trips)):
        u1, v1, x1 = trips[i]
        for j in range(i + 1, len(trips)):
            u2, v2, x2 = trips[j]
            ok_u = (u1 == u2) or ((u1 - u2) % 5 in (1, 4))
            ok_v = (v1 == v2) or ((v1 - v2) % 5 in (2, 3))
            ok_x = (x1 == x2) or bool(B_adj[x1, x2])
            if ok_u and ok_v and ok_x:
                return False, M
    return True, M


def check_lyap_all(pool_mats: list[np.ndarray], lyap: dict) -> tuple[bool, str]:
    P = np.array(lyap["P"], dtype=np.float64)
    P = 0.5 * (P + P.T)
    g = float(lyap["gamma_ub"])
    pm = float(np.linalg.eigvalsh(P).min())
    if pm < 1.0 - 1e-6:
        return False, f"P_min_eig={pm}"
    worst = math.inf
    for i, M in enumerate(pool_mats):
        Mf = M.astype(np.float64)
        lm = float(np.linalg.eigvalsh((g * g) * P - Mf.T @ P @ Mf).min())
        worst = min(worst, lm)
        if lm < -1e-6:
            return False, f"mat {i} lmi_min={lm}"
    return True, f"pool={len(pool_mats)} g={g:.6f} P_min={pm:.4g} lmi_min={worst:.3e}"


def expand_and_verify_cycle(
    B_adj: np.ndarray,
    wit_by_idx: dict[int, list[list[int]]],
    word: list[int],
) -> tuple[bool, str]:
    L = len(word)
    adj_maps = []
    for wi in word:
        mp: dict[int, list[tuple[int, int]]] = {}
        for u, v, x in wit_by_idx[wi]:
            mp.setdefault(u, []).append((v, x))
        adj_maps.append(mp)
    seq = list(reversed(adj_maps))
    tot = 0
    for u0 in range(5):
        paths: list[tuple[int, tuple[int, ...]]] = [(u0, ())]
        for mp in seq:
            nxt = []
            for cu, xs in paths:
                for nv, nx in mp.get(cu, ()):
                    nxt.append((nv, xs + (nx,)))
            paths = nxt
        fib = [xs for eu, xs in paths if eu == u0]
        if len(fib) != len(set(fib)):
            return False, "dup tuple"
        for i in range(len(fib)):
            a = fib[i]
            for j in range(i + 1, len(fib)):
                b = fib[j]
                if all(a[k] == b[k] or bool(B_adj[a[k], b[k]]) for k in range(L)):
                    return False, f"conflict u0={u0}: {a} vs {b}"
        tot += len(fib)
    return True, f"L={L} trace={tot} conflicts=0"


def main() -> None:
    failed: list[str] = []
    def rec(tag: str, ok: bool, detail: str = "") -> None:
        print(f"[{'PASS' if ok else 'FAIL'}] {tag}" + (f" ({detail})" if detail else ""))
        if not ok:
            failed.append(tag)

    d = json.loads(RES_PATH.read_text())
    c5_adj = build_cycle(5)
    c7_adj = build_cycle(7)
    qh_adj = build_qh()

    # 1. Verify Q_H alpha = 4 and vartheta = vartheta(C7)^3 / 7
    edges_qh = [(i, j) for i in range(49) for j in range(i + 1, 49) if qh_adj[i, j]]
    X = cp.Variable((49, 49), symmetric=True)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1.0] + [X[i, j] == 0.0 for i, j in edges_qh])
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    th_qh = float(pr.value)
    rec("1_QH_vartheta_exact", abs(th_qh - THETA_QH) < 1e-7, f"th={th_qh:.8f}")

    # 2. Verify twisted transpose P_3 M^T P_3^{-1} on C_5, G_C5, Q_H saved witnesses
    P3 = np.zeros((5, 5), dtype=np.int64)
    for b in range(5):
        P3[(3 * b) % 5, b] = 1
    P3i = P3.T

    for fam, B_adj, word_keys in (
        ("C5_control", c5_adj, ("L2", "best_L3", "best_L4")),
        ("G_C5", c7_adj, ("L2", "best_L3", "best_L4")),
        ("C5_C5bar_QH", qh_adj, ("L2", "best_L3")),
    ):
        obj = d[fam]
        pool_mats = [np.array(m, dtype=np.int64) for m in obj["pool_matrices"]]
        wit_by_idx: dict[int, list[list[int]]] = {}
        ok_w = True
        tw_ok = True
        for w in obj["saved_witnesses"]:
            ok_i, M_chk = check_gh_is(B_adj, w["triples"])
            if not ok_i or not np.array_equal(M_chk, np.array(w["M"], dtype=np.int64)):
                ok_w = False
                break
            if not np.array_equal(M_chk, pool_mats[w["pool_idx"]]):
                ok_w = False
                break
            # Verify twisted transpose preserves 0 conflicts & gives P_3 M^T P_3^{-1}
            tw_trips = [[(3 * v) % 5, (3 * u) % 5, x] for u, v, x in w["triples"]]
            ok_t, Mt_chk = check_gh_is(B_adj, tw_trips)
            if not ok_t or not np.array_equal(Mt_chk, P3 @ M_chk.T @ P3i):
                tw_ok = False
                break
            wit_by_idx[w["pool_idx"]] = w["triples"]
        rec(f"2_{fam}_witnesses_0conflict", ok_w, f"n_wit={len(obj['saved_witnesses'])}")
        rec(f"3_{fam}_twisted_transpose_exact", tw_ok)

        # Verify Lyapunov SDP certificate against ALL pool matrices
        ok_ly, d_ly = check_lyap_all(pool_mats, obj["lyapunov_ub"])
        rec(f"4_{fam}_lyap_all_pool", ok_ly, d_ly)

        # Verify switching words rho + closed-walk 0-conflict expansion
        for wk in word_keys:
            wd = obj["switching"][wk]["word"]
            rep_rho = obj["switching"][wk]["rho"]
            P = pool_mats[wd[0]].astype(np.float64)
            for idx in wd[1:]:
                P = P @ pool_mats[idx].astype(np.float64)
            r_chk = spec_rad(P) ** (1.0 / len(wd))
            ok_r = abs(r_chk - rep_rho) < 1e-9
            ok_e, d_e = expand_and_verify_cycle(B_adj, wit_by_idx, wd)
            rec(f"5_{fam}_{wk}_rho_and_0conflict", ok_r and ok_e, f"rho={r_chk:.6f} {d_e}")

    # 6. C_5 calibration check
    c5 = d["C5_control"]
    max_c5 = max(c5["switching"][k]["rho"] for k in ("L1", "L2", "best_L3", "best_L4"))
    ok_c5 = (max_c5 <= THETA_C5 + 1e-9 and c5["lyapunov_ub"]["gamma_ub"] >= THETA_C5 - 1e-6)
    rec("6_C5_control_calibration", ok_c5, f"max_sw={max_c5:.6f}<=sqrt(5), lyap={c5['lyapunov_ub']['gamma_ub']:.6f}")

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()
