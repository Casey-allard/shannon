#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 6a (SD-KKT exact tensor-power scaling)."""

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
RES_PATH = CAMP / "move6a_results.json"

LN2 = math.log(2.0)
SLOPE = 2.0 * LN2
MAIN_S = ("0.60", "0.70", "0.80", "0.90", "0.95")


def build_W_tensor(q: int, n: int, s: float) -> np.ndarray:
    W1 = np.eye(q, dtype=np.float64)
    for i in range(q):
        W1[i, (i + 1) % q] = s
        W1[i, (i - 1) % q] = s
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def build_cycle_adj(q: int, n: int) -> np.ndarray:
    cs = list(itertools.product(range(q), repeat=n))
    N = len(cs)
    A = np.zeros((N, N), dtype=bool)
    for i in range(N):
        u = cs[i]
        for j in range(i + 1, N):
            v = cs[j]
            if all((u[k] - v[k]) % q in (0, 1, q - 1) for k in range(n)):
                A[i, j] = A[j, i] = True
    return A


def build_g27() -> np.ndarray:
    vs = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=bool)
    for i, u in enumerate(vs):
        for j, v in enumerate(vs):
            if i == j:
                continue
            if u[0] == v[0] and u[0] in ("a", "b"):
                adj = False
            elif {u[0], v[0]} == {"a", "b"}:
                adj = (u[1] != v[1])
            elif u[0] in ("a", "b") and v[0] == "c":
                adj = (u[1] in (v[1], v[2]))
            elif u[0] == "c" and v[0] in ("a", "b"):
                adj = (v[1] in (u[1], u[2]))
            else:
                adj = (len({u[1], u[2]} & {v[1], v[2]}) == 0)
            A[i, j] = adj
    assert np.all(A.sum(axis=1) == 10)
    return A


def exact_alpha_milp(A: np.ndarray) -> int:
    n = A.shape[0]
    rr, cc = [], []
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rr.extend([k, k])
                cc.extend([i, j])
                k += 1
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(csc_matrix((np.ones(len(rr)), (rr, cc)), shape=(k, n)), -np.inf, np.ones(k)),
        options={"presolve": True},
    )
    assert res.status == 0
    return int(round(-res.fun))


def indep_cycle_metrics(p: np.ndarray, W: np.ndarray, q: int, n: int, s: float, alpha_n: int) -> dict:
    Wp = W @ p
    m = float(p @ Wp)
    g_n = math.log(1.0 / (alpha_n * m)) / n
    H_p = -float(np.sum(p[p > 1e-18] * np.log(p[p > 1e-18])))
    Delta_n = (H_p + math.log(m)) / n
    act = np.flatnonzero(p > 1e-8)
    kkt_res = float(np.max(Wp[act]) - np.min(Wp))
    kkt_spread = float(np.max(Wp[act]) - np.min(Wp[act]))

    # Explicit q_xy loop over nonzero entries
    cs = np.array(list(itertools.product(range(q), repeat=n)), dtype=int)
    dist_ne = (cs[:, None, :] != cs[None, :, :]).astype(int)
    tot_ne = dist_ne.sum(axis=2)
    nz_p = np.flatnonzero(p > 1e-13)
    # Build sparse list of (x, y, q_xy)
    xs, ys, ws = [], [], []
    for x in nz_p:
        for y in nz_p:
            val = p[x] * p[y] * W[x, y]
            if val > 1e-26:
                xs.append(x)
                ys.append(y)
                ws.append(val)
    xs_a = np.array(xs, dtype=int)
    ys_a = np.array(ys, dtype=int)
    ws_a = np.array(ws, dtype=np.float64)
    ws_a /= ws_a.sum()
    ea = float(np.sum(ws_a * tot_ne[xs_a, ys_a]))
    Lambda_n = ea / n

    # Exact subset-averaged f_p(k) via explicit (x, y_S, y_i) grouping
    f_k = []
    for k in range(n):
        tot = 0.0
        cnt = 0
        for S in itertools.combinations(range(n), k):
            for i in range(n):
                if i in S:
                    continue
                cnt += 1
                grp: dict[tuple, dict[int, float]] = {}
                for x, y, w in zip(xs_a.tolist(), ys_a.tolist(), ws_a.tolist()):
                    key = (x,) + tuple(int(cs[y, j]) for j in S)
                    yi = int(cs[y, i])
                    d = grp.setdefault(key, {})
                    d[yi] = d.get(yi, 0.0) + w
                ec = 0.0
                for d in grp.values():
                    gs = sum(d.values())
                    c = sum((v / gs) ** 2 for v in d.values())
                    ec += gs * c
                tot += 1.0 - ec
        f_k.append(tot / cnt)
    ln_inv_s = math.log(1.0 / s)
    R_lin_avg = (SLOPE * sum(f_k) - ea * ln_inv_s) / n
    rho_avg = sum(f_k) / ea if ea > 1e-12 else None
    rho_crit = ln_inv_s / SLOPE
    return {
        "m": m,
        "g_n": g_n,
        "Lambda_n": Lambda_n,
        "Delta_n": Delta_n,
        "R_lin_avg": R_lin_avg,
        "rho_ratio": (rho_avg / rho_crit) if rho_avg is not None else None,
        "eta_kkt": (R_lin_avg / g_n) if g_n > 1e-12 else None,
        "kkt_res": kkt_res,
        "kkt_spread": kkt_spread,
    }


def indep_dnn(W: np.ndarray) -> float:
    n = W.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    pr = cp.Problem(cp.Minimize(cp.sum(cp.multiply(W, X))), [X >> 0, X >= 0, cp.sum(X) == 1.0])
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    return float(pr.value)


def main() -> None:
    failed: list[str] = []
    def rec(tag: str, ok: bool, detail: str = "") -> None:
        print(f"[{'PASS' if ok else 'FAIL'}] {tag}" + (f" ({detail})" if detail else ""))
        if not ok:
            failed.append(tag)

    data = json.loads(RES_PATH.read_text())

    # 1. Exact graphs & G_27 alpha
    A72 = build_cycle_adj(7, 2)
    A73 = build_cycle_adj(7, 3)
    A52 = build_cycle_adj(5, 2)
    AG = build_g27()
    alpha_g = exact_alpha_milp(AG)
    rec("1_G27_alpha_milp", alpha_g == data["alpha_exact"]["G27"], f"alpha={alpha_g}")

    # 2. Verify saved I_10 and 4 I_33 orbits (0 conflicts + exact deg hist + lt1)
    def check_is_shadow(A: np.ndarray, W_fn, vs: list[int], saved: dict) -> tuple[bool, str]:
        if len(set(vs)) != len(vs) or int(A[np.ix_(vs, vs)].sum()) != 0:
            return False, "conflict"
        mask = np.ones(A.shape[0], dtype=bool)
        mask[vs] = False
        out = np.flatnonzero(mask)
        degs = A[np.ix_(out, vs)].sum(axis=1)
        vals, cnts = np.unique(degs, return_counts=True)
        h = {str(int(v)): int(c) for v, c in zip(vals, cnts)}
        if h != saved["deg_hist"]:
            return False, f"hist {h} != {saved['deg_hist']}"
        for sk in MAIN_S:
            W = W_fn(float(sk))
            dw = W[np.ix_(out, vs)].sum(axis=1)
            nlt = int(np.sum(dw < 1.0 - 1e-12))
            if nlt != saved["by_s"][sk]["n_lt_1"]:
                return False, f"lt1@{sk}: {nlt} != {saved['by_s'][sk]['n_lt_1']}"
        return True, f"deg1={saved['n_deg1']}"

    ok_i10, d_i10 = check_is_shadow(A72, lambda s: build_W_tensor(7, 2, s), data["saved_I10"]["vertices"], data["saved_I10"])
    rec("2_I10_0conflict_shadow", ok_i10, d_i10)
    for lbl, obj in data["I33_all_1016_summary"]["saved_witnesses"].items():
        ok_i, d_i = check_is_shadow(A73, lambda s: build_W_tensor(7, 3, s), obj["vertices"], obj)
        rec(f"2_I33_{lbl}", ok_i, d_i)

    # 3. Verify ALL saved minimizers (C7^2, C7^3, C5^2, G27) at s in MAIN_S
    for fam, q, n in (("C7_2", 7, 2), ("C7_3", 7, 3), ("C5_2", 5, 2)):
        alpha_n = data["alpha_exact"][fam]
        row_map = {f"{r['s']:.2f}": r for r in data[fam]["rows"]}
        fam_ok = True
        worst_err = 0.0
        worst_kkt = 0.0
        bad = ""
        for sk in MAIN_S:
            p = np.array(data[fam]["saved_p"][sk], dtype=np.float64)
            if np.min(p) < -1e-12 or abs(float(p.sum()) - 1.0) > 1e-10:
                fam_ok, bad = False, f"{sk} bad simplex"
                break
            W = build_W_tensor(q, n, float(sk))
            m_chk = indep_cycle_metrics(p, W, q, n, float(sk), alpha_n)
            rep = row_map[sk]
            worst_kkt = max(worst_kkt, m_chk["kkt_res"])
            if m_chk["kkt_res"] > 1e-8 or m_chk["kkt_spread"] > 1e-8:
                fam_ok, bad = False, f"{sk} kkt={m_chk['kkt_res']:.2e}"
                break
            for key_c, key_r in (("m", "m_n"), ("g_n", "g_n"), ("Lambda_n", "Lambda_n"),
                                 ("Delta_n", "Delta_n"), ("R_lin_avg", "R_lin_avg")):
                err = abs(m_chk[key_c] - rep[key_r])
                worst_err = max(worst_err, err)
                if err > 1e-8:
                    fam_ok, bad = False, f"{sk} {key_c} err={err:.2e}"
                    break
            if not fam_ok:
                break
        rec(f"3_{fam}_all_5_s_exact", fam_ok, f"worst_err={worst_err:.2e} worst_kkt={worst_kkt:.2e} {bad}")

    # G_27 saved minimizers
    g_rows = {f"{r['s']:.2f}": r for r in data["G27"]["rows"]}
    g_ok = True
    g_err = 0.0
    g_kkt = 0.0
    g_bad = ""
    for sk in MAIN_S:
        s = float(sk)
        p = np.array(data["G27"]["saved_p"][sk], dtype=np.float64)
        W = np.eye(27) + s * AG.astype(np.float64)
        Wp = W @ p
        m = float(p @ Wp)
        act = p > 1e-8
        kkt = float(np.max(Wp[act]) - np.min(Wp))
        g_kkt = max(g_kkt, kkt)
        gn = math.log(1.0 / (alpha_g * m))
        qm = (p[:, None] * p[None, :] * W) / m
        lam = float(np.sum(qm * AG))
        rs = qm.sum(axis=1)
        nz = rs > 1e-18
        pr = qm[nz] / rs[nz, None]
        f0 = 1.0 - float(np.dot(rs[nz], np.sum(pr * pr, axis=1)))
        rl = SLOPE * f0 - lam * math.log(1.0 / s)
        rep = g_rows[sk]
        for v1, v2 in ((m, rep["m_n"]), (gn, rep["g_n"]), (lam, rep["Lambda_n"]), (rl, rep["R_lin_avg"])):
            g_err = max(g_err, abs(v1 - v2))
        if kkt > 1e-8 or g_err > 1e-8:
            g_ok, g_bad = False, f"{sk} kkt={kkt:.2e} err={g_err:.2e}"
            break
    rec("3_G27_all_5_s_exact", g_ok, f"worst_err={g_err:.2e} worst_kkt={g_kkt:.2e} {g_bad}")

    # 4. Independent CLARABEL DNN checks
    for fam, W_fn, s_list in (
        ("C7_2", lambda s: build_W_tensor(7, 2, s), (0.70, 0.90)),
        ("G27", lambda s: np.eye(27) + s * AG.astype(np.float64), (0.60, 0.70)),
    ):
        rmap = {f"{r['s']:.2f}": r for r in data[fam]["rows"]}
        ok_d = True
        msgs = []
        for s in s_list:
            md = indep_dnn(W_fn(s))
            mp = rmap[f"{s:.2f}"]["m_n"]
            if md > mp + 1e-7 or abs(md - rmap[f"{s:.2f}"]["dnn"]["m_dnn"]) > 1e-6:
                ok_d = False
            msgs.append(f"s={s}:dnn={md:.6f}<=m={mp:.6f}")
        rec(f"4_DNN_{fam}", ok_d, ", ".join(msgs))

    # 5. Audit vs A1's S14 tensor basin (0.096525 / 0.098425) & verify Move 6a strictly beats it!
    fa_map = {f"{r['s']:.2f}": r for r in data["flat_vs_tensor_audit_C7_2"]}
    i10_vs = data["saved_I10"]["vertices"]
    mask2 = np.ones(49, dtype=bool)
    mask2[i10_vs] = False
    out2 = np.flatnonzero(mask2)
    deg1_2 = out2[A72[np.ix_(out2, i10_vs)].sum(axis=1) == 1]
    s14 = sorted(i10_vs + deg1_2.tolist())
    ok_f = True
    f_msgs = []
    for sk in ("0.70", "0.80", "0.90"):
        s = float(sk)
        Wt = build_W_tensor(7, 2, s)
        xt = np.linalg.solve(Wt[np.ix_(s14, s14)], np.ones(len(s14)))
        xt /= xt.sum()
        pt = np.zeros(49)
        pt[s14] = xt
        m_s14_t = float(pt @ (Wt @ pt))
        m_m6a_t = fa_map[sk]["tensor_m"]
        Wf = np.eye(49) + s * A72.astype(np.float64)
        xf = np.linalg.solve(Wf[np.ix_(s14, s14)], np.ones(len(s14)))
        xf /= xf.sum()
        pf = np.zeros(49)
        pf[s14] = xf
        m_s14_f = float(pf @ (Wf @ pf))
        m_m6a_f = fa_map[sk]["flat_m"]
        if m_m6a_t > m_s14_t + 1e-10 or m_m6a_f > m_s14_f + 1e-10:
            ok_f = False
        f_msgs.append(f"s={sk}:t={m_m6a_t:.6f}<S14({m_s14_t:.6f})")
    rec("5_move6a_beats_A1_S14_tensor_and_flat", ok_f, ", ".join(f_msgs))

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()
