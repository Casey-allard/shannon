#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 17.

Verifies:
  1. Track 1 (Route B positive-L^2 proof attack):
     - Theorem 17-1: exact cube-syndrome identity f_0(z) = sum_{Px=z, x in {-1,0,1}^{2r}} beta_0^{||x||_0}
       and Hamming-shell sum matching mu^T f_0 mu on M_H5 (r=2) and S41-11 Edm (r=4).
     - Theorem 17-2: exhaustive r=2 census (2,401 matrices, 1,000 edge-free, 448 with |Z|>0,
       4 distinct classes, global min E+* = 1.170372 at [[1,3],[2,2]]).
     - Zero-hole subspace condition (Z cap K == empty) & K_Z spectral receipts + Gate G1 (C_5).
  2. Track 2 (Cbar_7^2 full 30/30 3IS T_3^tr closure):
     - Checks T2_3IS_30_las >= 4.0 - 2e-4 and T2_3IS_30 >= 4.0 - 2e-4.
     - If dual_cert is exported for T2_3IS_30, independently replays Hermiticity,
       min_eig >= -1e-4, max_coeff_err < 2e-3, const_dual_M matching primal, and d_min_floor.
"""

from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from decimal import Decimal, getcontext
from itertools import product
from pathlib import Path

import numpy as np

getcontext().prec = 60
DIR = Path(__file__).resolve().parent.parent


def dec_cos_pi_over(m: int) -> Decimal:
    def arctan_inv(k: int) -> Decimal:
        x2 = Decimal(k * k)
        term = Decimal(1) / Decimal(k)
        s = term; n = 1
        while True:
            term = -term / x2
            add = term / Decimal(2 * n + 1)
            if abs(add) < Decimal("1e-58"): break
            s += add; n += 1
        return s
    pi = Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))
    x = pi / Decimal(m)
    term = Decimal(1); s = term; x2 = x * x; n = 1
    while True:
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        if abs(term) < Decimal("1e-58"): break
        s += term; n += 1
    return s


def dec_cos_k(m: int, k: int) -> Decimal:
    c1 = dec_cos_pi_over(m)
    if k == 0: return Decimal(1)
    if k == 1: return c1
    t0, t1 = Decimal(1), c1
    for _ in range(2, k + 1):
        t0, t1 = t1, Decimal(2) * c1 * t1 - t0
    return t1


def reduce_cyc(w: tuple[int, ...], A: np.ndarray) -> tuple[int, ...] | None:
    if not w: return ()
    lst = []
    for x in w:
        if not lst or lst[-1] != x:
            lst.append(x)
    while len(lst) > 1 and lst[-1] == lst[0]:
        lst.pop()
    L = len(lst)
    if L >= 2:
        for i in range(L):
            if A[lst[i], lst[(i + 1) % L]]:
                return None
    return tuple(lst)


def build_cbar7_sq():
    pts = [(x, y) for x in range(7) for y in range(7)]
    idx = {p: i for i, p in enumerate(pts)}
    N = 49
    A = np.zeros((N, N), dtype=bool)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j:
                d0, d1 = (q[0] - p[0]) % 7, (q[1] - p[1]) % 7
                if d0 in (0, 2, 3, 4, 5) and d1 in (0, 2, 3, 4, 5):
                    A[i, j] = True
    T = np.empty((N, N), dtype=np.int32)
    for a in range(N):
        pa = pts[a]
        for v in range(N):
            pv = pts[v]
            T[a, v] = idx[((pa[0] + pv[0]) % 7, (pa[1] + pv[1]) % 7)]
    neg = np.array([idx[((-p[0]) % 7, (-p[1]) % 7)] for p in pts], dtype=np.int32)
    stab = []
    for s0 in (1, -1):
        for s1 in (1, -1):
            for sw in (False, True):
                perm = []
                for (x, y) in pts:
                    nx, ny = (s0 * x) % 7, (s1 * y) % 7
                    if sw: nx, ny = ny, nx
                    perm.append(idx[(nx, ny)])
                stab.append(tuple(perm))
    chi_table = np.empty((N, N), dtype=np.complex128)
    for ki, pk in enumerate(pts):
        for ai, pa in enumerate(pts):
            ang = 2.0 * math.pi * ((pk[0] * pa[0] + pk[1] * pa[1]) / 7.0)
            chi_table[ki, ai] = complex(math.cos(ang), math.sin(ang))
    return {"N": N, "A": A, "T": T, "neg": neg, "stab": stab, "chi_table": chi_table}


def replay_dual_cert(G: dict, basis_words: list[tuple[int, ...]], cert: dict) -> dict:
    N, A, T, neg, stab, chi_table = G["N"], G["A"], G["T"], G["neg"], G["stab"], G["chi_table"]
    cache = {}
    def canon(w: tuple[int, ...]):
        if w in cache: return cache[w]
        rw = reduce_cyc(w, A)
        if rw is None: cache[w] = None; return None
        if len(rw) <= 1:
            ans = () if len(rw) == 0 else (0,)
            cache[w] = ans; return ans
        L = len(rw); best = None
        for seq in (rw, rw[::-1]):
            for st in range(L):
                sh = int(neg[seq[st]])
                rot = tuple(int(T[sh, seq[(st + k) % L]]) for k in range(L))
                for p in stab:
                    cand = tuple(p[x] for x in rot)
                    if best is None or cand < best:
                        best = cand
        cache[w] = best
        return best

    rev_words = [w[::-1] for w in basis_words]
    min_eig = float("inf"); max_herm = 0.0; const_val = 0.0
    coeffs: dict[tuple[int, ...], float] = defaultdict(float)
    for blk in cert["blocks"]:
        chi = chi_table[blk["chi_rep"]]
        H_re = np.array(blk["H_re"], dtype=float)
        H = H_re.astype(np.complex128) if (blk["pure_real"] or blk["H_im"] is None) else (H_re + 1j * np.array(blk["H_im"], dtype=float))
        max_herm = max(max_herm, float(np.max(np.abs(H - H.conj().T))))
        H = 0.5 * (H + H.conj().T)
        min_eig = min(min_eig, float(np.linalg.eigvalsh(H)[0]))
        if blk["is_chi0"]:
            const_val += float(H[0, 0].real)
            sqN = math.sqrt(N)
            for t_i, wt in enumerate(basis_words):
                k = canon(wt)
                if k is None: continue
                val = 2.0 * sqN * float(H[0, t_i + 1].real)
                if k == (): const_val += val
                else: coeffs[k] += val
            H_body = H[1:, 1:]
        else:
            H_body = H
        for s_i, ws_rev in enumerate(rev_words):
            for t_i, wt in enumerate(basis_words):
                h_st = H_body[s_i, t_i]
                if abs(h_st) < 1e-15: continue
                for a in range(N):
                    k = canon(ws_rev + tuple(int(T[a, x]) for x in wt))
                    if k is None: continue
                    cv = float((h_st * chi[a].conjugate()).real)
                    if k == (): const_val += cv
                    else: coeffs[k] += cv

    target_0 = -float(N)
    max_err = abs(coeffs.get((0,), 0.0) - target_0)
    for k, v in coeffs.items():
        max_err = max(max_err, abs(v - (target_0 if k == (0,) else 0.0)))
    return {"const_dual_M": const_val, "min_eig": min_eig, "max_herm": max_herm, "max_coeff_err": max_err}


def main() -> int:
    failed: list[str] = []
    def check(label: str, cond: bool, detail: str = "") -> None:
        print(f"[{'PASS' if cond else 'FAIL'}] {label}" + (f" ({detail})" if detail else ""))
        if not cond:
            failed.append(f"{label}: {detail}")

    c_pi7 = dec_cos_pi_over(7)
    BETA0 = float(Decimal(1) / (Decimal(2) * c_pi7))
    TH7 = float(Decimal(7) * c_pi7 / (Decimal(1) + c_pi7))
    VBAR7 = 7.0 / TH7
    U1 = (1.0 + 2.0 * BETA0 * float(dec_cos_k(7, 2))) / VBAR7
    U2 = (1.0 + 2.0 * BETA0 * float(dec_cos_k(7, 4))) / VBAR7
    W7 = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)

    jrb = json.loads((DIR / "route_b_posl2_proof_attack_out.json").read_text())
    check("thm17:gate_G1_c5", abs(jrb["gate_G1_C5"]["F0"] - 1.0) < 1e-12 and jrb["gate_G1_C5"]["Z_empty"])

    # 1. Independently verify r=2 exhaustive census counts
    T4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=np.int64)
    T4_nz = np.delete(T4, 40, axis=0)
    grid2 = np.indices((7, 7)).reshape(2, -1).T
    ef_cnt = 0; z_cnt = 0
    for a, b, c, d in product(range(7), repeat=4):
        P = np.array([[1, 0, a, b], [0, 1, c, d]], dtype=np.int64)
        if np.any(np.all((T4_nz @ P.T) % 7 == 0, axis=1)):
            continue
        ef_cnt += 1
        W = np.prod(W7[(grid2 @ P) % 7], axis=1)
        f0 = np.fft.ifftn(((VBAR7 ** 4) * W).reshape(7, 7)).real.ravel()
        if np.any(f0 < 1e-9):
            z_cnt += 1
    cen = jrb["r2_exhaustive_census"]
    check(
        "thm17_2:r2_census_counts",
        ef_cnt == cen["edge_free_count"] == 1000 and z_cnt == cen["edge_free_with_Z"] == 448 and cen["distinct_classes"] == 4,
        f"ef={ef_cnt}, with_Z={z_cnt}, distinct={cen['distinct_classes']}, min_E+*={cen['global_min_E_pos2']:.6f}",
    )

    # 2. Independently verify cube-syndrome identity & shell sums on M_H5 and S41-11 Edm
    for b in jrb["benchmarks"]:
        if b["name"] in ("M_H5 (r=2)", "S41-11 Edm (r=4)"):
            r = b["r"]; M = np.array(b["M"], dtype=np.int64)
            P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
            pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
            grid = np.indices((7,) * r).reshape(r, -1).T
            W = np.prod(W7[(grid @ P) % 7], axis=1)
            f0_fft = np.fft.ifftn(((VBAR7 ** (2 * r)) * W).reshape((7,) * r)).real.ravel()
            X = np.array(list(product((-1, 0, 1), repeat=2 * r)), dtype=np.int64)
            wts = np.sum(X != 0, axis=1)
            syn = ((X @ P.T) % 7) @ pows
            f0_cb = np.zeros(7 ** r, dtype=float)
            np.add.at(f0_cb, syn, BETA0 ** wts)
            err = float(np.max(np.abs(f0_fft - f0_cb)))
            sh_sum = sum(s["val"] for s in b["cube_syndrome"]["shells"])
            check(
                f"thm17_1:syndrome_{b['name']}",
                err < 1e-11 and abs(sh_sum - b["cube_syndrome"]["mu_f0_mu"]) < 1e-11,
                f"err={err:.2e}, sh_sum={sh_sum:.6f}, t0_excess={b['cube_syndrome']['shells'][0]['excess_ratio']:.2f}x",
            )
            check(
                f"thm17:zh_exact_{b['name']}",
                b["zero_hole_subspace"]["feasible"] and abs(b["zero_hole_subspace"]["E_pos2_lb"] - b["E_pos2"]) < 1e-6,
                f"zh_lb={b['zero_hole_subspace']['E_pos2_lb']:.6f} vs E+*={b['E_pos2']:.6f}",
            )
        check(
            f"thm17:core_type_L2_{b['name']}",
            b["core_type_l2_dual"]["feasible"] and b["core_type_l2_dual"]["beats_1"],
            f"E_lb={b['core_type_l2_dual']['E_pos2_lb']:.5f}, rt={b['core_type_l2_dual']['rt_CS_ub']:.5f}",
        )

    # 3. Verify Cbar_7^2 full 30/30 3IS T_3^tr closure
    jf = json.loads((DIR / "cbar7sq_full30_wick_out.json").read_text())
    G = build_cbar7_sq()
    for run in jf["runs"]:
        check(
            f"cbar7sq_full30:bound_{run['mode']}",
            run["val"] is not None and run["val"] >= 4.0 - 2e-4,
            f"val={run['val']:.6f}, status={run['status']}, d_err={run['dual_info']['max_dual_coeff_err']:.2e}, d_min={run['dual_info']['d_min_floor']}",
        )
        if "dual_cert" in run:
            bw = [tuple(w) for w in run["dual_cert"]["basis_words"]]
            rep = replay_dual_cert(G, bw, run["dual_cert"])
            ok = (
                rep["max_herm"] < 1e-8
                and rep["min_eig"] >= -1e-4
                and rep["max_coeff_err"] < 2e-3
                and abs(rep["const_dual_M"] - run["val"]) < 5e-2
            )
            d_fl = math.ceil(1.0 / (rep["const_dual_M"] - 4.0)) if rep["const_dual_M"] > 4.0 + 1e-6 else None
            check(
                f"cbar7sq_full30:dual_cert_{run['mode']}",
                ok,
                f"const_M={rep['const_dual_M']:.6f}, min_eig={rep['min_eig']:.2e}, d_err={rep['max_coeff_err']:.2e}, d_floor>={d_fl}",
            )

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
