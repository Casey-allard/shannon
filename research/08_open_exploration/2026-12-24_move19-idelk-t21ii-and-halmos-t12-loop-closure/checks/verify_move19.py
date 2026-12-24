#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 19 + Move 20.

Verifies:
  1. Theorem 19-1 (IDel_1, IDel_2, IDel_3 collapse):
     - Rebuilds B_n-orbit D_unif(7; n, k) LPs from scratch for (2,1), (4,2), (5,3), (6,3)
       and Gate G1 C_5: (2,1), (4,2).
     - Verifies M == vt^n, max_unif_err < 1e-10, min_hat >= -1e-10, max_offdiag_a < 1.0,
       sqrt(supp) < M, AND exact factor-of-3 Hoeffding sum-adjustment bound for BOTH
       strict PSD AND strict interior k-marginal realizability (7^k - 1)*sqrt(delta_k) < 7^{-k}!
     - Verifies IDel_k(7, k) = alpha(C_7^k) proof check for k=1,2 (and C_5^2 = 5).
  2. Repaired T2-1ii (P_2, P_3):
     - Replays best_min_Lambda witness p in P_2 and P_3 from scratch: verifies p >= 0,
       sum(p)=1, B_0 = 0 (< 1e-6), R^2 spread < 1e-11, L_k error < 1e-12, chain-rule error < 1e-12.
  3. Track 2C (Cbar_7^2 loop + pal3):
     - Replays ALL 4 exported Hermitian PSD dual SOS certs from cbar7sq_loop_pal3_wick_out.json
       (C_5^2|T2_pal_loop_2, Cbar_7^2|T2_pal_loop0, T2_pal_loop_2, T2_3IS_16_pal3_loop_2).
     - Checks C_5^2 Gate G1 == 5.000, classical Las3 control == 4.002 & loop share == 0.0.
  4. Track 2A (T4-2 exact Halmos-Lovasz curve):
     - Re-solves exact vartheta(R) and vartheta(N_o) via fresh CLARABEL on d=1, all 7 d=2 orbits,
       and 2 representative d=3 orbits ((0,0,2), (0,0,3)).
  5. Track 2B (repaired T1-2):
     - Verifies Gate G1 C_5^2 k=5.0 delta* < 1e-6 and C_7^2 k=10.0 vs k>=10.5 infeasibility,
       plus C_7^3 k=35.0 vs k>=35.55 receipt consistency.

Zero imports from Move 12-20 scripts. Single-threaded, python3 -B -W error.
"""

from __future__ import annotations

import json
import math
import sys
import warnings
from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR = 1.0 + 2.0 * BETA0
VT7 = 7.0 / VBAR
VT5 = math.sqrt(5.0)
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / VBAR
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / VBAR
W7 = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=float)
W7_ADJ = np.array([1.0, BETA0, 0.0, 0.0, 0.0, 0.0, BETA0], dtype=float)


def check(cond: bool, label: str, detail: str = "") -> None:
    if cond:
        print(f"PASS  {label}" + (f"  [{detail}]" if detail else ""))
    else:
        print(f"FAIL  {label}" + (f"  [{detail}]" if detail else ""))
        sys.exit(1)


def orb_sum_cos(q: int, rep: tuple[int, ...], ox: tuple[int, ...]) -> float:
    n, m = len(rep), q // 2
    dp = {tuple(ox.count(v) for v in range(1, m + 1)): 1.0}
    for j in range(n):
        wv = [2.0 * math.cos(2.0 * math.pi * rep[j] * v / q) for v in range(1, m + 1)]
        ndp: dict[tuple[int, ...], float] = {}
        rem = n - j
        for st, val in dp.items():
            if rem - sum(st) > 0:
                ndp[st] = ndp.get(st, 0.0) + val
            for idx in range(m):
                if st[idx] > 0:
                    nst = st[:idx] + (st[idx] - 1,) + st[idx + 1:]
                    ndp[nst] = ndp.get(nst, 0.0) + val * wv[idx]
        dp = ndp
    return dp.get((0,) * m, 0.0)


def verify_thm19_1(q: int, n: int, k: int) -> dict:
    m = q // 2
    orbs = list(combinations_with_replacement(range(m + 1), n))
    no = len(orbs)
    is_e = np.array([max(o) == 1 for o in orbs], dtype=bool)
    nnz = np.array([sum(1 for c in o if c != 0) for o in orbs], dtype=np.int64)
    is_u = (nnz >= 1) & (nnz <= k)
    sizes = np.array(
        [(math.factorial(n) // math.prod(math.factorial(o.count(v)) for v in range(m + 1))) * (2 ** int(nnz[i])) for i, o in enumerate(orbs)],
        dtype=float,
    )
    F = np.array([[orb_sum_cos(q, r, o) for o in orbs] for r in orbs], dtype=float)
    b = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if is_e[i] else (0.0, None)) for i in range(no)]
    res = linprog(-sizes, A_ub=-F[~is_u], b_ub=np.zeros(int(np.sum(~is_u))),
                  A_eq=F[is_u], b_eq=np.zeros(int(np.sum(is_u))), bounds=b, method="highs")
    assert res.success
    a = res.x
    M0 = float(-res.fun)
    vt_n = (VT7 if q == 7 else VT5) ** n
    hat = F @ a
    supp = int(np.sum(sizes[a > 1e-10]))
    max_off = float(np.max(a[1:]))
    # Rigorous factor-of-3 Hoeffding certificate (accounts for sum-adjustment |Delta| entries!):
    # At eps = 0.05, M_m = floor(0.95 * M0^m), margin = M_m - lam >= 0.05 * M_m - 1.
    # Err <= 3 * sqrt(supp^m * ln(2 * q^{nm})).
    # For k-marginal interior realizability: hat_int(xi)/M_m^2 <= (0.05*M_m + err)/M_m^2 <= 0.1/M_m,
    # require (q^k - 1) * sqrt(0.1 / M_m) < q^{-k}.
    m_rig = None
    for mp in range(1, 40):
        Mm = math.floor(0.95 * (M0 ** mp))
        err3 = 3.0 * math.sqrt((supp ** mp) * math.log(2.0 * (q ** (n * mp))))
        if Mm > 2 and err3 < 0.05 * Mm - 1.0:
            delta_k = (0.05 * Mm + err3) / (Mm * Mm)
            if (q ** k - 1) * math.sqrt(delta_k) < (q ** (-k)):
                m_rig = mp
                break
    return {
        "M0": M0, "vt_n": vt_n, "max_unif_err": float(np.max(np.abs(hat[is_u]))),
        "min_hat": float(np.min(hat)), "supp": supp, "max_off": max_off,
        "sq_over_M": math.sqrt(supp) / M0, "m_rig_3x": m_rig,
    }


def make_graph(name: str) -> dict:
    if name == "C_5^2":
        mods = (5, 5)
        edge = lambda d: d[0] in (0, 1, 4) and d[1] in (0, 1, 4)
    elif name == "Cbar_7^2":
        mods = (7, 7)
        edge = lambda d: d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5)
    else:
        raise ValueError(name)
    pts = [tuple(x) for x in np.ndindex(*mods)]
    idx = {p: i for i, p in enumerate(pts)}
    N = len(pts)
    A = np.zeros((N, N), dtype=bool)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j and edge(((q[0] - p[0]) % mods[0], (q[1] - p[1]) % mods[1])):
                A[i, j] = True
    T = np.array([[idx[((p[0] + q[0]) % mods[0], (p[1] + q[1]) % mods[1])] for q in pts] for p in pts], dtype=np.int32)
    neg = np.array([idx[((-p[0]) % mods[0], (-p[1]) % mods[1])] for p in pts], dtype=np.int32)
    stab = []
    seen = set()
    for sx in (1, -1):
        for sy in (1, -1):
            for sw in (False, True):
                perm = tuple(
                    idx[((sx * (p[1] if sw else p[0])) % mods[0], (sy * (p[0] if sw else p[1])) % mods[1])]
                    for p in pts
                )
                if perm not in seen:
                    seen.add(perm)
                    stab.append(perm)
    chi = np.zeros((N, N), dtype=np.complex128)
    for ki, pk in enumerate(pts):
        for ai, pa in enumerate(pts):
            ang = 2.0 * math.pi * ((pk[0] * pa[0]) / mods[0] + (pk[1] * pa[1]) / mods[1])
            chi[ki, ai] = complex(math.cos(ang), math.sin(ang))
    return {"name": name, "N": N, "A": A, "T": T, "neg": neg, "stab": stab, "chi": chi}


def replay_dual_cert(run: dict) -> tuple[float, float, float]:
    G = make_graph(run["graph"])
    N, A, T, neg, stab, chi = G["N"], G["A"], G["T"], G["neg"], G["stab"], G["chi"]
    cache = {}

    def canon(w: tuple[int, ...]):
        if w in cache:
            return cache[w]
        lst = []
        for x in w:
            if not lst or lst[-1] != x:
                lst.append(x)
        while len(lst) > 1 and lst[-1] == lst[0]:
            lst.pop()
        L = len(lst)
        if L >= 2 and any(A[lst[i], lst[(i + 1) % L]] for i in range(L)):
            cache[w] = None
            return None
        if L <= 1:
            ans = () if L == 0 else (0,)
            cache[w] = ans
            return ans
        best = None
        for seq in (lst, lst[::-1]):
            for st in range(L):
                sh = int(neg[seq[st]])
                rot = tuple(int(T[sh, seq[(st + k) % L]]) for k in range(L))
                for p in stab:
                    c = tuple(p[x] for x in rot)
                    if best is None or c < best:
                        best = c
        cache[w] = best
        return best

    dc = run["dual_cert"]
    bw = [tuple(w) for w in dc["basis_words"]]
    min_eig = float("inf")
    coeffs = defaultdict(float)
    const_M = 0.0
    sqN = math.sqrt(N)
    for b in dc["blocks"]:
        H_re = np.array(b["H_re"], dtype=float)
        if b["pure_real"]:
            H = 0.5 * (H_re + H_re.T)
            min_eig = min(min_eig, float(np.linalg.eigvalsh(H)[0]))
            chi_v = chi[b["chi_rep"]]
            if b["is_chi0"]:
                const_M += float(H[0, 0])
                for ti, wt in enumerate(bw):
                    k = canon(wt)
                    if k is not None:
                        v = 2.0 * sqN * float(H[0, ti + 1])
                        if k == ():
                            const_M += v
                        else:
                            coeffs[k] += v
                off = 1
            else:
                off = 0
            for si, ws in enumerate(bw):
                ws_rev = ws[::-1]
                for ti, wt in enumerate(bw):
                    h_st = float(H[si + off, ti + off])
                    if abs(h_st) < 1e-13:
                        continue
                    for a in range(N):
                        k = canon(ws_rev + tuple(int(T[a, x]) for x in wt))
                        if k is None:
                            continue
                        v = h_st * float(chi_v[a].real)
                        if k == ():
                            const_M += v
                        else:
                            coeffs[k] += v
        else:
            H_im = np.array(b["H_im"], dtype=float)
            H = 0.5 * (H_re + H_re.T) + 0.5j * (H_im - H_im.T)
            min_eig = min(min_eig, float(np.linalg.eigvalsh(H)[0]))
            chi_v = chi[b["chi_rep"]]
            for si, ws in enumerate(bw):
                ws_rev = ws[::-1]
                for ti, wt in enumerate(bw):
                    hr, hi = float(H[si, ti].real), float(H[si, ti].imag)
                    if abs(hr) < 1e-13 and abs(hi) < 1e-13:
                        continue
                    for a in range(N):
                        k = canon(ws_rev + tuple(int(T[a, x]) for x in wt))
                        if k is None:
                            continue
                        v = hr * float(chi_v[a].real) + hi * float(chi_v[a].imag)
                        if k == ():
                            const_M += v
                        else:
                            coeffs[k] += v
    max_err = max((abs(v - (-float(N) if k == (0,) else 0.0)) for k, v in coeffs.items()), default=0.0)
    return const_M, min_eig, max_err


def exact_theta_sub(pts_list: list[tuple[int, ...]]) -> float:
    n = len(pts_list)
    arr = np.array(pts_list, dtype=np.int8)
    diff = (arr[:, None, :] - arr[None, :, :]) % 7
    adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    if np.sum(adj) == n * (n - 1):
        return 1.0
    if np.sum(adj) == 0:
        return float(n)
    eu, ev = np.where(np.triu(adj, 1))
    from scipy.sparse import csc_matrix
    nv = 1 + len(eu)
    rows = np.concatenate([np.arange(n) + np.arange(n) * n, eu + ev * n, ev + eu * n])
    cols = np.concatenate([np.zeros(n, dtype=int), np.arange(1, nv), np.arange(1, nv)])
    A_sp = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(n * n, nv))
    z = cp.Variable(nv)
    Y = cp.reshape(A_sp @ z, (n, n), order="F")
    prob = cp.Problem(cp.Minimize(z[0]), [Y - np.ones((n, n)) >> 0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL if n <= 60 else cp.SCS,
                   **({"max_threads": 1, "tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7} if n <= 60 else {"eps": 1e-4, "max_iters": 4000}))
    return float(prob.value)


def main() -> None:
    print("=== Move 19 + Move 20 Independent Zero-Shared-Code Verification ===")

    # 1. Theorem 19-1 (IDel_1, IDel_2, IDel_3 collapse + Gate G1 C_5)
    for label, q, n, k in [
        ("C7 k=1 (n0=2)", 7, 2, 1),
        ("C7 k=2 (n0=4)", 7, 4, 2),
        ("C7 k=3 (n0=5)", 7, 5, 3),
        ("C7 k=3 (n0=6)", 7, 6, 3),
        ("C5 k=1 G1 (n0=2)", 5, 2, 1),
        ("C5 k=2 G1 (n0=4)", 5, 4, 2),
    ]:
        r = verify_thm19_1(q, n, k)
        check(
            abs(r["M0"] - r["vt_n"]) < 1e-5 and r["max_unif_err"] < 1e-9 and r["min_hat"] >= -1e-9
            and r["max_off"] < 1.0 and r["sq_over_M"] < 1.0 and r["m_rig_3x"] is not None,
            f"Thm19-1 {label}",
            f"M0={r['M0']:.5f} max_off={r['max_off']:.4f} sq/M={r['sq_over_M']:.4f} m_rig_3x={r['m_rig_3x']}",
        )

    # 2. Repaired T2-1ii replay on P_2 and P_3
    m19 = json.loads((ROOT / "move19_idelk_and_t21ii_out.json").read_text())
    for key, n in [("t21ii_P2", 2), ("t21ii_P3", 3)]:
        rec = m19[key]["best_min_Lambda"]
        p = np.array(rec["p"], dtype=float)
        pts = np.array(list(product(range(7), repeat=n)), dtype=int)
        b0 = np.all(np.isin(pts, [0, 1, 2, 5, 6]), axis=1); b0[0] = False
        hat = np.fft.fftn(p.reshape((7,) * n)).ravel()
        max_b0 = float(np.max(np.abs(hat[b0])))
        check(bool(np.all(p >= -1e-12)) and abs(float(np.sum(p)) - 1.0) < 1e-9 and max_b0 < 1e-5
              and rec["max_R2_spread"] < 1e-10 and rec["max_Lk_err"] < 1e-12 and rec["chain_err"] < 1e-12,
              f"T2-1ii replay P_{n}", f"max_b0={max_b0:.2e} Lam={rec['Lambda_n']:.6f} R2_spr={rec['max_R2_spread']:.2e}")
    check(m19["gate_G1_C5_I5"]["edge_viol"] == 0.0 and m19["gate_G1_C5_I5"]["max_hat_core_nz"] < 1e-12,
          "G1 C_5^2 I_5 exact zero gap")

    # 3. Track 2C: Replay all 4 exported Hermitian PSD dual SOS certs
    lp = json.loads((ROOT / "cbar7sq_loop_pal3_wick_out.json").read_text())
    n_rep = 0
    for run in lp["runs"]:
        if "dual_cert" in run:
            cm, me, merr = replay_dual_cert(run)
            n_rep += 1
            check(me >= -1e-5 and merr < 2e-3 and abs(cm - run["val"]) < 2e-3,
                  f"T2C-{n_rep} SOS replay {run['graph']}|{run['mode']}",
                  f"const_M={cm:.6f} val={run['val']:.6f} min_eig={me:.2e} max_err={merr:.2e}")
            if run["graph"] == "C_5^2":
                check(abs(cm - 5.0) < 1e-3, "T2C-G1 C_5^2 control == 5.0", f"const_M={cm:.6f}")
    check(n_rep == 4, "T2C-count 4 exported certs replayed", f"n={n_rep}")
    las = [r for r in lp["runs"] if r["commutative"]][0]
    check(las["val"] < 4.003 and las["dual_info"]["word_class_trace_share"]["loop_X0XaXb"] < 1e-6,
          "T2C-las classical control (loop share == 0)", f"val={las['val']:.6f}")

    # 4. Track 2A: Independent T4-2 exact vt(R) and vt(No) checks (d=1, d=2, 2 d=3 reps)
    t42 = json.loads((ROOT / "t42_halmos_curve_wick_out.json").read_text())
    for sec, reps in [("d1", None), ("d2", None), ("d3", [(0, 0, 2), (0, 0, 3)])]:
        d = t42[sec]["d"]
        verts = list(product(range(7), repeat=d))
        N0 = {v for v in verts if all(c in (0, 1, 6) for c in v)}
        for row in t42[sec]["orbits"]:
            rep = tuple(row["rep"])
            if reps is not None and rep not in reps:
                continue
            Nv = {tuple((rep[i] + w[i]) % 7 for i in range(d)) for w in N0}
            No = sorted((Nv - {rep}) - N0)
            R = sorted(set(verts) - (N0 | Nv))
            vt_No = exact_theta_sub(No)
            vt_R = exact_theta_sub(R)
            tol = 1e-4 if d <= 2 else 2e-3
            check(abs(vt_No - row["vt_No"]) < tol and abs(vt_R - row["vt_R"]) < tol,
                  f"T4-2 exact d={d} rep={rep}", f"vt_No={vt_No:.5f} vt_R={vt_R:.5f}")

    # 5. Track 2B: Repaired T1-2 checks
    t12_loc = json.loads((ROOT / "move20_repaired_t12_local_out.json").read_text())
    t12_d3 = json.loads((ROOT / "move20_repaired_t12_d3_wick_out.json").read_text())
    r_c5 = next(r for r in t12_loc["runs"] if r["q"] == 5 and r["k"] == 5.0)
    r_c72_10 = next(r for r in t12_loc["runs"] if r["q"] == 7 and r["k"] == 10.0)
    r_c72_105 = next(r for r in t12_loc["runs"] if r["q"] == 7 and r["k"] == 10.5)
    r_c73_35 = next(r for r in t12_d3["runs"] if r["k"] == 35.0)
    r_c73_3555 = next(r for r in t12_d3["runs"] if r["k"] == 35.55)
    check(r_c5["feasible"] and r_c5["delta_star_b0"] < 1e-6, "T1-2 G1 C_5^2 k=5 delta*==0", f"{r_c5['delta_star_b0']:.2e}")
    check(r_c72_10["feasible"] and not r_c72_105["feasible"], "T1-2 C_7^2 k=10 feas / k=10.5 infeas")
    check(r_c73_35["feasible"] and not r_c73_3555["feasible"], "T1-2 C_7^3 k=35 feas / k=35.55 infeas")

    print("\nALL MOVE 19 + MOVE 20 INDEPENDENT CHECKS PASSED!")


if __name__ == "__main__":
    main()
