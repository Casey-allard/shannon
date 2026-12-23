#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 6c (repaired dual Marton Track W)."""

from __future__ import annotations

import itertools
import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
RES_PATH = CAMP / "move6c_results.json"

SLOPE = 2.0 * math.log(2.0)
C5_ADJ = np.zeros((5, 5), dtype=bool)
for _u in range(5):
    C5_ADJ[_u, (_u + 1) % 5] = C5_ADJ[_u, (_u - 1) % 5] = True


def indep_marton_dual(counts: list[float]) -> tuple[float, np.ndarray, np.ndarray, float, float]:
    P = np.array(counts, dtype=np.float64)
    P /= P.sum()
    act = np.flatnonzero(P > 0.0).tolist()
    k = len(act)
    Pa = P[act]
    H_P = -float(np.sum(Pa * np.log(Pa)))
    edges = [(a, b) for a in range(k) for b in range(a + 1, k) if C5_ADJ[act[a], act[b]]]
    Y = cp.Variable((k + 1, k + 1), symmetric=True)
    x = cp.Variable(k)
    cons = [Y >> 0, Y[0, 0] == 1.0]
    for i in range(k):
        cons += [Y[0, i + 1] == x[i], Y[i + 1, i + 1] == x[i], x[i] >= 1e-12]
    for i, j in edges:
        cons += [Y[i + 1, j + 1] == 0.0]
    pr = cp.Problem(cp.Maximize(Pa @ cp.log(x)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    xv = np.array(x.value, dtype=np.float64)
    lam = H_P + float(Pa @ np.log(xv))
    D = 0.5 * (cons[0].dual_value + cons[0].dual_value.T)
    D /= D[0, 0]
    d = D[0, 1:]
    Wa = 0.5 * (D[1:, 1:] / np.outer(d, d) + (D[1:, 1:] / np.outer(d, d)).T)
    W_star = np.zeros((5, 5), dtype=np.float64)
    for a in range(k):
        for b in range(k):
            W_star[act[a], act[b]] = Wa[a, b]
    wn = np.zeros((5, 5), dtype=np.float64)
    for i in act:
        wn[i, i] = 1.0
    for i in act:
        for j in act:
            if C5_ADJ[i, j]:
                wn[i, j] = W_star[i, j] / math.sqrt(W_star[i, i] * W_star[j, j])
    ev = float(np.min(np.linalg.eigvalsh(Wa - np.ones((k, k)))))
    lam_d = float(Pa @ np.log(np.diag(Wa)))
    return lam, W_star, wn, ev, abs(lam - lam_d)


def build_type_csr(counts: list[int], wn: np.ndarray, s: float) -> tuple[np.ndarray, list[tuple[int, int]], csr_matrix]:
    seed = []
    for sym, cnt in enumerate(counts):
        seed.extend([sym] * cnt)
    verts = sorted(set(itertools.permutations(seed)))
    arr = np.array(verts, dtype=np.int8)
    m, n = arr.shape
    pows = np.array([5 ** (n - 1 - k) for k in range(n)], dtype=np.int64)
    c2i = {int(np.dot(v, pows)): i for i, v in enumerate(arr)}
    shifts = np.array([d for d in itertools.product((-1, 0, 1), repeat=n) if any(d)], dtype=np.int8)
    edge_set = set()
    for i, u in enumerate(arr):
        codes = ((u[None, :] + shifts) % 5).astype(np.int64) @ pows
        for c in codes.tolist():
            j = c2i.get(c)
            if j is not None and j > i:
                edge_set.add((i, j))
    edges = sorted(edge_set)
    rr, cc, vv = list(range(m)), list(range(m)), [1.0] * m
    for i, j in edges:
        wt = 1.0
        for k in range(n):
            a, b = int(arr[i, k]), int(arr[j, k])
            if a != b:
                wt *= s * wn[a, b]
        rr.extend([i, j])
        cc.extend([j, i])
        vv.extend([wt, wt])
    return arr, edges, csr_matrix((vv, (rr, cc)), shape=(m, m), dtype=np.float64)


def main() -> None:
    failed: list[str] = []
    def rec(tag: str, ok: bool, detail: str = "") -> None:
        print(f"[{'PASS' if ok else 'FAIL'}] {tag}" + (f" ({detail})" if detail else ""))
        if not ok:
            failed.append(tag)

    d = json.loads(RES_PATH.read_text())

    # 1. Independently verify all 5 Marton dual kernels
    for label, counts in (
        ("U", [1, 1, 1, 1, 1]),
        ("P_5_deg", [2, 1, 1, 1, 0]),
        ("P_6", [2, 1, 1, 1, 1]),
        ("P_7", [2, 2, 1, 1, 1]),
        ("P_star", [0.700903, 0.013184, 0.010228, 0.008450, 0.267235]),
    ):
        lam, Ws, wn, ev, lerr = indep_marton_dual(counts)
        rep = d["marton_duals"][label]
        ok = (
            abs(lam - rep["lam"]) < 1e-7
            and lerr < 1e-6
            and ev >= -1e-6
            and np.allclose(Ws, np.array(rep["W_star"]), atol=1e-4, rtol=1e-4)
        )
        rec(f"1_dual_{label}", ok, f"lam={lam:.8f} lerr={lerr:.2e} ev={ev:+.2e}")

    # 2. Independently verify exact vartheta on U_5 and P_5_deg + all saved minimizers
    for fname, dual_key in (("U_5", "U"), ("P_5_deg", "P_5_deg"), ("P_6", "P_6"), ("P_7", "P_7")):
        fam = d["families"][fname]
        wn = np.array(d["marton_duals"][dual_key]["w_norm"], dtype=np.float64)
        lam = float(d["marton_duals"][dual_key]["lam"])
        eps_fs = float(fam["eps_fs"])
        rmap = {}
        for r in fam["rows"]:
            sk = "1.618" if abs(r["s"] - 1.618033988749895) < 1e-4 else f"{r['s']:.2f}"
            rmap[sk] = r

        if fname in ("U_5", "P_5_deg"):
            arr0, edges0, _ = build_type_csr(fam["counts"], wn, 1.0)
            X = cp.Variable((fam["m_verts"], fam["m_verts"]), symmetric=True)
            pr = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1.0] + [X[i, j] == 0.0 for i, j in edges0])
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            th_c = float(pr.value)
            rec(f"2_theta_{fname}", abs(th_c - fam["vartheta"]) < 1e-5, f"th={th_c:.6f} vs {fam['vartheta']:.6f}")

        ok_f = True
        worst_err = 0.0
        worst_kkt = 0.0
        worst_ch = 0.0
        bad = ""
        for sk, p_data in fam["saved_p"].items():
            rep = rmap[sk]
            s = float(rep["s"])
            arr, _, W = build_type_csr(fam["counts"], wn, s)
            m, n = arr.shape
            if fam["saved_p_sparse"]:
                p = np.zeros(m, dtype=np.float64)
                for i, val in p_data:
                    p[i] = val
            else:
                p = np.array(p_data, dtype=np.float64)
            if np.min(p) < -1e-12 or abs(float(p.sum()) - 1.0) > 1e-10:
                ok_f, bad = False, f"{sk} bad simplex"
                break
            Wp = W @ p
            mn = float(p @ Wp)
            act = p > 1e-8
            kkt = float(np.max(Wp[act]) - np.min(Wp))
            worst_kkt = max(worst_kkt, kkt)
            if kkt > 1e-7:
                ok_f, bad = False, f"{sk} kkt={kkt:.2e}"
                break
            H_p = -float(np.sum(p[p > 1e-18] * np.log(p[p > 1e-18])))
            Del = (H_p + math.log(mn)) / n
            Del_adj = Del - eps_fs

            coo = W.tocoo()
            pw = p[coo.row] * p[coo.col] * coo.data
            nz = pw > 1e-26
            qx_i, qy_i, qw = coo.row[nz], coo.col[nz], pw[nz]
            qw /= qw.sum()
            qxc, qyc = arr[qx_i].astype(np.int64), arr[qy_i].astype(np.int64)
            dm = (qxc != qyc)
            t_pair = np.zeros(len(qw), dtype=np.float64)
            for k in range(n):
                m_k = dm[:, k]
                if np.any(m_k):
                    t_pair[m_k] += np.log(1.0 / (s * wn[qxc[m_k, k], qyc[m_k, k]]))
            Tq = float(np.dot(qw, t_pair)) / n
            Hq = -float(np.sum(qw * np.log(qw)))
            ch_err = abs(Del - ((Hq - H_p) / n - Tq))
            worst_ch = max(worst_ch, ch_err)

            # Recompute exact S_n-averaged R_lin_avg
            dc = (qyc - qxc + 2) % 5
            is_unif = (np.sum(act) == m and float(np.max(p) - np.min(p)) < 1e-10)
            fk_list = []
            if is_unif:
                sel = (qx_i == 0)
                d0, w0 = dc[sel], qw[sel] / qw[sel].sum()
                for kk in range(n):
                    gk = np.zeros(len(w0), dtype=np.int64)
                    for sc in range(kk):
                        gk = gk * 5 + d0[:, sc]
                    fk = gk * 5 + d0[:, kk]
                    uk, inv = np.unique(fk, return_inverse=True)
                    km = np.bincount(inv, weights=w0)
                    _, pinv = np.unique(uk // 5, return_inverse=True)
                    gm = np.bincount(pinv, weights=km)
                    ps = km / gm[pinv]
                    fk_list.append(1.0 - float(np.dot(gm, np.bincount(pinv, weights=ps * ps))))
            else:
                for kk in range(n):
                    tot, cnt = 0.0, 0
                    for S in itertools.combinations(range(n), kk):
                        gk = qx_i.astype(np.int64).copy()
                        for sc in S:
                            gk = gk * 5 + dc[:, sc]
                        for ii in range(n):
                            if ii in S:
                                continue
                            fk = gk * 5 + dc[:, ii]
                            uk, inv = np.unique(fk, return_inverse=True)
                            km = np.bincount(inv, weights=qw)
                            _, pinv = np.unique(uk // 5, return_inverse=True)
                            gm = np.bincount(pinv, weights=km)
                            ps = km / gm[pinv]
                            tot += 1.0 - float(np.dot(gm, np.bincount(pinv, weights=ps * ps)))
                            cnt += 1
                    fk_list.append(tot / cnt)
            rlin = (SLOPE * sum(fk_list)) / n - Tq

            for v1, v2 in ((mn, rep["m_norm"]), (Del, rep["Delta_n"]), (Del_adj, rep["Delta_adj"]),
                           (Tq, rep["T_q"]), (rlin, rep["R_lin_avg"])):
                worst_err = max(worst_err, abs(v1 - v2))
            if ch_err > 1e-7 or worst_err > 1e-7:
                ok_f, bad = False, f"{sk} ch={ch_err:.2e} err={worst_err:.2e}"
                break
        rec(f"3_{fname}_saved_p_exact", ok_f, f"err={worst_err:.2e} kkt={worst_kkt:.2e} ch={worst_ch:.2e} {bad}")

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()
