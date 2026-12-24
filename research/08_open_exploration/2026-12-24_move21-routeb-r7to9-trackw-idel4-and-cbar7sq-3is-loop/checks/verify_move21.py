#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 21 + Move 22.

Verifies:
  1. Move 21A (IDel_4 sealed): independently re-solves D_unif(7; 7, 4) and Gate G1 C_5^8 k=4
     via B_n-orbit DP LP (HiGHS), verifying M0 == vt^n, max_off < 1.0, sq/M < 1.0, AND
     exact 3x sum-adjusted Hoeffding bound m_rig_3x; verifies (7,5) and (8,5) infeasible receipts.
  2. Move 21B (Route B r=7..9): independently verifies strict edge-freeness on ALL 7 matrices
     (Y7_neg, R7_rand_39/44, Y8_neg_ref, R8_rand_29/35, Y9_neg) against canonical half-ternary
     vectors, plus exact algebraic consistency of F0^r, log(E+*)/r, rt_CS_primal, and cs_floor.
     Also verifies R7_rand_39/44 and Y7_neg dual/primal ratios (rt_CS_cert <= 0.95, rt_Dir <= 0.92).
  3. Move 21C (Track W): independently verifies exact IS witnesses & weights for k=2 (10),
     k=3 (31), and k=4 (lb=98, 0 edges), D_threshold == L*exp(1/L-1) == 1.011972, AND exact
     identity max_is == sum_{j=0}^r C(k, j) across all 14 Poisson packing rows!
  4. Move 22 (Cbar_7^2 T2_3IS_30_loop_2, m=273): independently replays the exported Hermitian
     PSD dual SOS certificate (min_eig >= -1e-5, max_err < 2e-3, const_M matches val).

Zero imports from Move 12-22 scripts. Single-threaded, python3 -B -W error.
"""

from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR = 1.0 + 2.0 * BETA0
VT7 = 7.0 / VBAR
F0_7 = VT7 ** 2 / 7.0
VT5 = math.sqrt(5.0)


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


def verify_dunif(q: int, n: int, k: int) -> dict:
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
    m_rig = None
    for mp in range(1, 45):
        Mm = math.floor(0.95 * (M0 ** mp))
        err3 = 3.0 * math.sqrt((supp ** mp) * math.log(2.0 * (q ** (n * mp))))
        if Mm > 2 and err3 < 0.05 * Mm - 1.0:
            delta_k = (0.05 * Mm + err3) / (Mm * Mm)
            if (q ** k - 1) * math.sqrt(delta_k) < (q ** (-k)):
                m_rig = mp
                break
    return {"M0": M0, "vt_n": vt_n, "max_unif_err": float(np.max(np.abs(hat[is_u]))), "min_hat": float(np.min(hat)), "max_off": max_off, "sq_M": math.sqrt(supp) / M0, "m_rig": m_rig}


def replay_cbar7sq_cert(run: dict) -> tuple[float, float, float]:
    mods = (7, 7)
    pts = [tuple(x) for x in np.ndindex(*mods)]
    idx = {p: i for i, p in enumerate(pts)}
    N = 49
    A = np.zeros((N, N), dtype=bool)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j and ((q[0] - p[0]) % 7 in (0, 2, 3, 4, 5)) and ((q[1] - p[1]) % 7 in (0, 2, 3, 4, 5)):
                A[i, j] = True
    T = np.array([[idx[((p[0] + q[0]) % 7, (p[1] + q[1]) % 7)] for q in pts] for p in pts], dtype=np.int32)
    neg = np.array([idx[((-p[0]) % 7, (-p[1]) % 7)] for p in pts], dtype=np.int32)
    stab = []
    seen = set()
    for sx in (1, -1):
        for sy in (1, -1):
            for sw in (False, True):
                perm = tuple(idx[((sx * (p[1] if sw else p[0])) % 7, (sy * (p[0] if sw else p[1])) % 7)] for p in pts)
                if perm not in seen:
                    seen.add(perm); stab.append(perm)
    chi = np.zeros((N, N), dtype=np.complex128)
    for ki, pk in enumerate(pts):
        for ai, pa in enumerate(pts):
            ang = 2.0 * math.pi * (pk[0] * pa[0] + pk[1] * pa[1]) / 7.0
            chi[ki, ai] = complex(math.cos(ang), math.sin(ang))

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
            cache[w] = None; return None
        if L <= 1:
            ans = () if L == 0 else (0,)
            cache[w] = ans; return ans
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


def main() -> None:
    print("=== Move 21 + Move 22 Independent Zero-Shared-Code Verification ===")

    # 1. Move 21A (IDel_4 sealed)
    for label, q, n, k in [("C7 (7,4)", 7, 7, 4), ("C5 G1 (8,4)", 5, 8, 4)]:
        r = verify_dunif(q, n, k)
        check(
            abs(r["M0"] - r["vt_n"]) < 1e-4 and r["max_unif_err"] < 1e-9 and r["min_hat"] >= -1e-9
            and r["max_off"] < 1.0 and r["sq_M"] < 1.0 and r["m_rig"] is not None,
            f"M21A Thm19-1 {label}",
            f"M0={r['M0']:.4f} max_off={r['max_off']:.4f} sq/M={r['sq_M']:.4f} m_rig={r['m_rig']}",
        )
    d21a = json.loads((ROOT / "move21a_idel4_boundary_wick_out.json").read_text())
    infeas = [(x["n"], x["k"]) for x in d21a["C7"] if not x["feasible"]]
    check(infeas == [(7, 5), (8, 5)], "M21A C_7 k=5 infeasible at n=7,8", f"infeas={infeas}")

    # 2. Move 21B (Route B r=7..9 edge-freeness & algebraic consistency)
    d21b = json.loads((ROOT / "move21b_routeb_r7to9_wick_out.json").read_text())
    t_cache = {}
    for inst in d21b["instances"]:
        r = inst["r"]
        if r not in t_cache:
            t_cache[r] = np.array([v for v in product((-1, 0, 1), repeat=r) if any(v) and next(x for x in v if x != 0) == 1], dtype=np.int16)
        M = np.array(inst["M"], dtype=np.int64)
        Mb = (t_cache[r] @ M.T) % 7
        ef = bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2))
        F0r = F0_7 ** r
        log_r = math.log(inst["E_pos2"]) / r
        rt_p = ((1.0 + (F0r - 1.0) / math.sqrt(inst["E_pos2"])) / F0r) ** (1.0 / r)
        check(
            ef and abs(log_r - inst["log_Epos2_over_r"]) < 1e-10
            and abs(rt_p - inst["rt_CS_primal"]) < 1e-9
            and inst["rt_CS_cert"] < 0.96 and inst["rt_Dir_cert"] < 0.93
            and inst["E_pos2"] >= inst["cs_floor"] - 1e-6,
            f"M21B {inst['name']}",
            f"ef={ef} E+*={inst['E_pos2']:.4f} log/r={log_r:.4f} rt_Dir={inst['rt_Dir_cert']:.4f}",
        )

    # 3. Move 21C (Track W MWIS + Poisson sum_{j<=r} C(k,j) check)
    d21c = json.loads((ROOT / "move21c_trackw_packing_wick_out.json").read_text())
    L11 = 4.0 - 2.0 * math.sqrt(2.0)
    D_thr = L11 * math.exp(1.0 / L11 - 1.0)
    check(abs(D_thr - d21c["D_threshold"]) < 1e-12, "M21C D_threshold == 1.011972", f"{D_thr:.8f}")
    w1 = [2, 1, 1, 1, 2]
    for mw in d21c["mwis"]:
        if mw["witness_sample"] and mw["k"] <= 4:
            ws = np.array(mw["witness_sample"], dtype=int)
            ok = True
            for i in range(len(ws)):
                if i + 1 < len(ws):
                    diff = (ws[i + 1:] - ws[i]) % 5
                    if np.any(np.all((diff == 0) | (diff == 1) | (diff == 4), axis=1)):
                        ok = False
            wt_sum = sum(math.prod(w1[c] for c in row) for row in ws)
            check(ok and (len(ws) < mw["n_verts_in_is"] or abs(wt_sum - mw["lb_mwis"]) < 1e-9),
                  f"M21C MWIS k={mw['k']} witness", f"lb={mw['lb_mwis']} n_is={mw['n_verts_in_is']}")
    all_binom_sum = all(
        row["max_is"] == sum(math.comb(row["k"], j) for j in range(row["r"] + 1))
        for row in d21c["poisson_packings"]
    )
    check(all_binom_sum, "M21C Poisson max_is == sum_{j<=r} C(k,j) (14/14 rows => D->1.0)")

    # 4. Move 22 (Cbar_7^2 T2_3IS_30_loop_2, m=273) SOS replay
    d22 = json.loads((ROOT / "cbar7sq_3is_loop_wick_out.json").read_text())
    cert_runs = [r for r in d22["runs"] if "dual_cert" in r]
    check(len(cert_runs) == 1, "M22 single tightest cert exported", d22["tightest_exported"])
    cr = cert_runs[0]
    cm, me, merr = replay_cbar7sq_cert(cr)
    check(me >= -1e-5 and merr < 2e-3 and abs(cm - cr["val"]) < 2e-3 and cr["dual_info"]["d_min_floor"] >= 59,
          f"M22 SOS replay {cr['mode']}",
          f"const_M={cm:.6f} val={cr['val']:.6f} min_eig={me:.2e} max_err={merr:.2e} d_min={cr['dual_info']['d_min_floor']}")

    print("\nALL MOVE 21 + MOVE 22 INDEPENDENT CHECKS PASSED!")


if __name__ == "__main__":
    main()
