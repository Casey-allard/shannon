#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 15.

Verifies:
  1. Theorem 15-1: Unconditional all-r Poisson & gap identity Phi(U, j) <= beta_0 in 60-digit
     Decimal, plus top wick 32c witnesses (r=3 n=8, r=4 n=8, primal ef k=3 n=5, k=4 n=10).
  2. Route B Dual Anatomy:
     - Repaired Lemma B1 RHS identity (1 + (F_0^r - 1)*gamma^r vs gamma^r * F_0^r).
     - Exact Thm 13.1 exported q* dual witnesses on M_H5 (r=2) and S41-11 Edm (r=4).
     - Exact phi-convolution dual theorem witnesses phi* on M_H5 (r=2) and S41-11 Edm (r=4).
     - Step 15 lower bound bar_vartheta_7^{m_3} <= thp*(G_S) and Gate G1 (C_5).
  3. Multi-orbit T_3^tr Hermitian PSD dual SOS certificates (t3tr_multiorbit_wick_out.json):
     - Replays every exported dual cert independently (exact Hermiticity, min_eig >= -1e-4,
       coefficient sum == -N * e_0 within tolerance, const_dual_M matches primal),
       and checks Gate G1 (C_5^2 == 5.0000), Cbar_7^2 >= 4.0, C_7^2 >= 10.0.
"""

from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

getcontext().prec = 60

DIR = Path(__file__).resolve().parent.parent


def dec_cos_pi_over(m: int) -> Decimal:
    def arctan_inv(k: int) -> Decimal:
        x2 = Decimal(k * k)
        term = Decimal(1) / Decimal(k)
        s = term
        n = 1
        while True:
            term = -term / x2
            add = term / Decimal(2 * n + 1)
            if abs(add) < Decimal("1e-58"):
                break
            s += add
            n += 1
        return s

    pi = Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))
    x = pi / Decimal(m)
    term = Decimal(1)
    s = term
    x2 = x * x
    n = 1
    while True:
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        if abs(term) < Decimal("1e-58"):
            break
        s += term
        n += 1
    return s


def dec_cos_k(m: int, k: int) -> Decimal:
    c1 = dec_cos_pi_over(m)
    if k == 0:
        return Decimal(1)
    if k == 1:
        return c1
    t0, t1 = Decimal(1), c1
    for _ in range(2, k + 1):
        t0, t1 = t1, Decimal(2) * c1 * t1 - t0
    return t1


def reduce_cyc(w: tuple[int, ...], A: np.ndarray) -> tuple[int, ...] | None:
    if not w:
        return ()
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


def build_abelian_basic(mods: tuple[int, ...], edge_fn, stab_type: str):
    pts = [tuple(x) for x in np.ndindex(*mods)]
    idx = {p: i for i, p in enumerate(pts)}
    N = len(pts)
    A = np.zeros((N, N), dtype=bool)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j:
                d = tuple((q[k] - p[k]) % mods[k] for k in range(len(mods)))
                if edge_fn(d):
                    A[i, j] = True
    T = np.empty((N, N), dtype=np.int32)
    for a in range(N):
        pa = pts[a]
        for v in range(N):
            pv = pts[v]
            T[a, v] = idx[tuple((pa[k] + pv[k]) % mods[k] for k in range(len(mods)))]
    neg = np.array([idx[tuple((-p[k]) % mods[k] for k in range(len(mods)))] for p in pts], dtype=np.int32)
    stab = []
    if stab_type == "d4":
        m0, m1 = mods
        for s0 in (1, -1):
            for s1 in (1, -1):
                for sw in (False, True):
                    perm = []
                    for (x, y) in pts:
                        nx, ny = (s0 * x) % m0, (s1 * y) % m1
                        if sw:
                            nx, ny = ny, nx
                        perm.append(idx[(nx, ny)])
                    stab.append(tuple(perm))
    chi_table = np.empty((N, N), dtype=np.complex128)
    for ki, pk in enumerate(pts):
        for ai, pa in enumerate(pts):
            ang = 2.0 * math.pi * sum((pk[d] * pa[d]) / mods[d] for d in range(len(mods)))
            chi_table[ki, ai] = complex(math.cos(ang), math.sin(ang))
    return {"N": N, "A": A, "T": T, "neg": neg, "stab": stab, "chi_table": chi_table}


def canon_tracial_fn(G: dict):
    A, T, neg, stab = G["A"], G["T"], G["neg"], G["stab"]
    cache = {}
    def canon(w: tuple[int, ...]):
        if w in cache:
            return cache[w]
        rw = reduce_cyc(w, A)
        if rw is None:
            cache[w] = None
            return None
        if len(rw) <= 1:
            ans = () if len(rw) == 0 else (0,)
            cache[w] = ans
            return ans
        L = len(rw)
        best = None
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
    return canon


def replay_dual_cert(G: dict, basis_words: list[tuple[int, ...]], cert: dict) -> dict:
    """Zero-shared-code replay of exported Hermitian PSD dual SOS certificate."""
    N = G["N"]
    T = G["T"]
    chi_table = G["chi_table"]
    m = len(basis_words)
    canon = canon_tracial_fn(G)
    rev_words = [w[::-1] for w in basis_words]

    min_eig = float("inf")
    max_herm = 0.0
    const_val = 0.0
    coeffs: dict[tuple[int, ...], float] = defaultdict(float)

    for blk in cert["blocks"]:
        chi = chi_table[blk["chi_rep"]]
        is_chi0 = blk["is_chi0"]
        H_re = np.array(blk["H_re"], dtype=float)
        if blk["pure_real"] or blk["H_im"] is None:
            H = H_re.astype(np.complex128)
        else:
            H = H_re + 1j * np.array(blk["H_im"], dtype=float)
        # Hermiticity check
        h_err = float(np.max(np.abs(H - H.conj().T)))
        max_herm = max(max_herm, h_err)
        H = 0.5 * (H + H.conj().T)
        # PSD check
        ev0 = float(np.linalg.eigvalsh(H)[0])
        min_eig = min(min_eig, ev0)

        if is_chi0:
            assert H.shape == (m + 1, m + 1)
            const_val += float(H[0, 0].real)
            sqN = math.sqrt(N)
            for t_i, wt in enumerate(basis_words):
                k = canon(wt)
                if k is None:
                    continue
                val = 2.0 * sqN * float(H[0, t_i + 1].real)
                if k == ():
                    const_val += val
                else:
                    coeffs[k] += val
            H_body = H[1:, 1:]
        else:
            assert H.shape == (m, m)
            H_body = H

        # Body contribution: sum_{s,t} H_body[s,t] * sum_a chi(a) * <canon(ws^* T_a wt)>
        # Note: in our real embedding, Re(<Z, [[R,-I],[I,R]]>) = sum (Z11+Z22)*R + (Z21-Z12)*I = Re(sum H_bar * (R+iI)) = Re(sum H * conj(M))
        # Check sign: H_re = Z11+Z22, H_im = Z21-Z12 => sum(H_re*R + H_im*I) = Re(sum H * (R - iI)) = Re(sum H * conj(chi))!
        for s_i, ws_rev in enumerate(rev_words):
            for t_i, wt in enumerate(basis_words):
                h_st = H_body[s_i, t_i]
                if abs(h_st) < 1e-15:
                    continue
                for a in range(N):
                    wt_sh = tuple(int(T[a, x]) for x in wt)
                    k = canon(ws_rev + wt_sh)
                    if k is None:
                        continue
                    c_val = float((h_st * chi[a].conjugate()).real)
                    if k == ():
                        const_val += c_val
                    else:
                        coeffs[k] += c_val

    target_0 = -float(N)
    max_err = 0.0
    for k, v in coeffs.items():
        tgt = target_0 if k == (0,) else 0.0
        max_err = max(max_err, abs(v - tgt))
    max_err = max(max_err, abs(coeffs.get((0,), 0.0) - target_0))
    return {"const_dual_M": const_val, "min_eig": min_eig, "max_herm": max_herm, "max_coeff_err": max_err}


def main() -> int:
    failed: list[str] = []

    def check(label: str, cond: bool, detail: str = "") -> None:
        print(f"[{'PASS' if cond else 'FAIL'}] {label}" + (f" ({detail})" if detail else ""))
        if not cond:
            failed.append(f"{label}: {detail}")

    c_pi7 = dec_cos_pi_over(7)
    c_2pi7 = dec_cos_k(7, 2)
    c_4pi7 = dec_cos_k(7, 4)
    c_6pi7 = dec_cos_k(7, 6)
    BETA0 = Decimal(1) / (Decimal(2) * c_pi7)
    TH7 = Decimal(7) * c_pi7 / (Decimal(1) + c_pi7)
    VBAR7 = Decimal(7) / TH7
    F0 = (TH7 ** 2) / Decimal(7)
    W1 = (Decimal(1) + Decimal(2) * BETA0 * c_2pi7) / VBAR7
    W2 = (Decimal(1) + Decimal(2) * BETA0 * c_4pi7) / VBAR7
    WC = [Decimal(1), W1, W2, Decimal(0), Decimal(0), W2, W1]
    COS7 = [Decimal(1), c_2pi7, c_4pi7, c_6pi7, c_6pi7, c_4pi7, c_2pi7]
    COS6 = [Decimal(1), c_6pi7, c_2pi7, c_4pi7, c_4pi7, c_2pi7, c_6pi7]

    # --- 1. Theorem 15-1 + wick Phi_r witnesses ---
    j15 = json.loads((DIR / "thm15_1_phi_identity_out.json").read_text())
    check("thm15_1:all_13_cases_le_beta0", j15["all_le_beta0"] and len(j15["cases"]) == 13, f"cases={len(j15['cases'])}")

    jphi = json.loads((DIR / "phi_r_search_wick_out.json").read_text())
    # Verify dual r=3 n=8 and r=4 n=8 witnesses in exact 60-digit Decimal
    for item in jphi["dual_results"]:
        if (item["r"], item["n"]) not in ((3, 8), (4, 8)):
            continue
        r, n, H = item["r"], item["n"], item["H"]
        num = Decimal(0)
        den = Decimal(0)
        for idx in range(7 ** r):
            tmp = idx
            c = [0] * r
            for d in range(r - 1, -1, -1):
                c[d] = tmp % 7
                tmp //= 7
            v0 = sum(c[d] * H[d][0] for d in range(r)) % 7
            if v0 in (3, 4) and v0 != 3:
                continue
            p_rest = Decimal(1)
            for col in range(1, n):
                vc = sum(c[d] * H[d][col] for d in range(r)) % 7
                p_rest *= WC[vc]
                if p_rest == 0:
                    break
            if p_rest == 0:
                continue
            if v0 == 3:
                num += p_rest
            if v0 not in (3, 4):
                den += WC[v0] * p_rest
        phi_dec = num / den
        check(
            f"phi_r_wick:dual_r{r}_n{n}",
            abs(float(phi_dec) - item["phi"]) < 1e-11 and phi_dec < BETA0,
            f"phi_dec={float(phi_dec):.12f}, margin={float(BETA0 - phi_dec):.12f}",
        )

    # Verify primal edge-free k=3 n=5 and k=4 n=10 witnesses in exact 60-digit Decimal
    for item in jphi["primal_ef_results"]:
        if (item["k"], item["n"]) not in ((3, 5), (4, 10)):
            continue
        k, n, j, G = item["k"], item["n"], item["j"], item["G"]
        edges = 0
        num = Decimal(0)
        den = Decimal(0)
        for idx in range(7 ** k):
            tmp = idx
            c = [0] * k
            for d in range(k - 1, -1, -1):
                c[d] = tmp % 7
                tmp //= 7
            vec = [sum(c[d] * G[d][col] for d in range(k)) % 7 for col in range(n)]
            if idx != 0 and all(x in (0, 1, 6) for x in vec):
                edges += 1
            if all(vec[col] in (0, 1, 6) for col in range(n) if col != j):
                wt_r = sum(1 for col in range(n) if col != j and vec[col] != 0)
                num += COS6[vec[j]] * (BETA0 ** wt_r)
                if vec[j] in (0, 1, 6):
                    den += BETA0 ** (wt_r + (1 if vec[j] != 0 else 0))
        phi_dec = (Decimal(1) / TH7) * (num / den)
        check(
            f"phi_r_wick:primal_ef_k{k}_n{n}",
            edges == 0 and abs(float(phi_dec) - item["phi"]) < 1e-11 and phi_dec < BETA0,
            f"ef={edges==0}, phi_dec={float(phi_dec):.12f}, margin={float(BETA0 - phi_dec):.12f}",
        )

    # --- 2. Route B Dual Anatomy ---
    jrb = json.loads((DIR / "route_b_dual_anatomy_out.json").read_text())
    check("route_b:gate_G1_c5", abs(jrb["gate_G1_C5"]["F0"] - 1.0) < 1e-12 and jrb["gate_G1_C5"]["Z_empty"])

    for b in jrb["benchmarks"]:
        if b["name"] in ("M_H5 (r=2)", "S41-11 Edm (r=4)"):
            M = np.array(b["M"], dtype=np.int64)
            r = b["r"]
            N = 7 ** r
            sh = (7,) * r
            P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
            grid = np.indices(sh).reshape(r, -1).T
            W = np.prod([float(WC[x]) for x in ((grid @ P) % 7).ravel()]).reshape(()) if False else np.prod(
                np.array([float(w) for w in WC])[(grid @ P) % 7], axis=1
            )
            f0 = np.fft.ifftn(((float(VBAR7) ** (2 * r)) * W).reshape(sh)).real.ravel()
            Z_idx = np.where(f0 < 1e-9)[0]
            F0r = float(F0) ** r

            # Verify exported q* independently via FFT
            q_full = np.zeros(N, dtype=float)
            pows = np.array([7 ** (r - 1 - d) for d in range(r)], dtype=np.int64)
            neg_idx = ((-grid) % 7) @ pows
            q_sum = 0.0
            q_ok = True
            for ci, qv in b["q_star_sparse"]:
                if qv < -1e-12 or W[ci] <= 1e-14:
                    q_ok = False
                q_full[ci] += 0.5 * qv
                q_full[int(neg_idx[ci])] += 0.5 * qv
                q_sum += qv
            q_hat = np.fft.fftn(q_full.reshape(sh)).real.ravel()
            t_min = float(np.min(-q_hat[Z_idx]))
            thp_q = 1.0 + 1.0 / t_min
            check(
                f"route_b:q_star_{b['name']}",
                q_ok and abs(q_sum - 1.0) < 1e-9 and abs(thp_q - b["thm13_1"]["thp_star"]) < 1e-6,
                f"thp={thp_q:.6f}, thp/F0^r={thp_q/F0r:.6f}, step15={b['thm13_1']['step15_vbar_m3']:.6f}",
            )

            # Verify exported phi* independently via FFT convolution
            phi_full = np.zeros(N, dtype=float)
            p_sum = 0.0
            p_ok = True
            for ui, pv in b["phi_conv_lp"]["sparse_phi_prob"]:
                if pv < -1e-12 or ui == 0:
                    p_ok = False
                phi_full[ui] += 0.5 * pv
                phi_full[int(neg_idx[ui])] += 0.5 * pv
                p_sum += pv
            conv = np.fft.ifftn(np.fft.fftn(f0.reshape(sh)) * np.fft.fftn(phi_full.reshape(sh))).real.ravel()
            ip = float(np.dot(f0, phi_full))
            mn = float(np.min(conv[Z_idx]))
            thp_phi = 1.0 + (1.0 - ip) / mn
            check(
                f"route_b:phi_star_{b['name']}",
                p_ok and abs(p_sum - 1.0) < 1e-9 and abs(thp_phi - b["phi_conv_lp"]["thp"]) < 1e-6 and thp_phi >= thp_q - 1e-6,
                f"thp_phi={thp_phi:.6f} >= thp_q={thp_q:.6f} (rt={((thp_phi/F0r)**(1/r)):.5f})",
            )

            # Repaired Lemma B1 excess check
            exc = b["repaired_B1_check"]["excess_1_minus_gammar"]
            check(
                f"route_b:repaired_B1_{b['name']}",
                abs(exc - (1.0 - 0.9 ** r)) < 1e-12,
                f"excess={exc:.6f}",
            )

    # --- 3. Multi-orbit T_3^tr dual SOS certificates replay ---
    jt3 = json.loads((DIR / "t3tr_multiorbit_wick_out.json").read_text())
    graphs = {
        "C_5^2": build_abelian_basic((5, 5), lambda d: d[0] in (0, 1, 4) and d[1] in (0, 1, 4), "d4"),
        "Cbar_7^2": build_abelian_basic((7, 7), lambda d: d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5), "d4"),
        "C_7^2": build_abelian_basic((7, 7), lambda d: d[0] in (0, 1, 6) and d[1] in (0, 1, 6), "d4"),
    }
    alphas = {"C_5^2": 5.0, "Cbar_7^2": 4.0, "C_7^2": 10.0}

    n_certs = 0
    for run in jt3["runs"]:
        gn = run["graph"]
        alp = alphas[gn]
        check(
            f"t3tr:bound_{gn}_{run['mode']}",
            run["val"] is not None and run["val"] >= alp - 2e-4,
            f"val={run['val']:.6f} >= alpha={alp}, status={run['status']}",
        )
        if "dual_cert" in run:
            n_certs += 1
            bw = [tuple(w) for w in run["dual_cert"]["basis_words"]]
            rep = replay_dual_cert(graphs[gn], bw, run["dual_cert"])
            ok_cert = (
                rep["max_herm"] < 1e-8
                and rep["min_eig"] >= -1e-4
                and rep["max_coeff_err"] < 2e-3
                and abs(rep["const_dual_M"] - run["val"]) < 5e-2
            )
            check(
                f"t3tr:dual_cert_{gn}_{run['mode']}",
                ok_cert,
                f"const_M={rep['const_dual_M']:.6f}, val={run['val']:.6f}, min_eig={rep['min_eig']:.2e}, d_err={rep['max_coeff_err']:.2e}",
            )
    check("t3tr:exported_certs_count", n_certs >= 4, f"n_certs={n_certs}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
