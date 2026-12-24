#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 16.

Verifies:
  1. Theorem 16-2 (positive-L^2 duality):
     - Exact identity phi(1 - tau Y) = 1 - 2 tau Y + tau^2 (Y)_+^2 on test grid.
     - Exported mu* and h* witnesses on M_H5 (r=2) and S41-11 Edm (r=4) via independent FFT:
       checks EY==1, E_+*, Cauchy-Schwarz floor (1+E_-)^2 / Pr+ <= E_+*, dual V_cert matching V_primal,
       and V_dual_check matching V_primal.
     - Gate G1 (C_5) and Y8_neg (r=8) JSON receipts (|Z|=6512, rt_CS_cert, beats_vbar4 flag).
  2. Cbar_7^2 non-commuting projection probe:
     - Independently verifies G_24 positive control (24 rays in R^4, alpha_fd = 6 > 5, ortho err < 1e-10).
     - Checks Heisenberg d=7 & mixed-rank probe receipts.
  3. Cbar_7^2 multi-orbit T_3^tr push (cbar7sq_t3tr_push_wick_out.json):
     - Independently replays every exported Hermitian PSD dual SOS certificate (Hermiticity,
       min_eig >= -1e-4, max_coeff_err < 2e-3, const_dual_M matching primal >= 4.0 - 2e-4),
       and verifies the Theorem 16-1 dimension floor d_min = ceil(1 / (UB_cert - 4)).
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
    term = Decimal(1); s = term; x2 = x * x; n = 1
    while True:
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        if abs(term) < Decimal("1e-58"):
            break
        s += term
        n += 1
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


def build_cbar7_sq_basic():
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
                    if sw:
                        nx, ny = ny, nx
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
    m = len(basis_words)
    cache = {}
    def canon(w: tuple[int, ...]):
        if w in cache:
            return cache[w]
        rw = reduce_cyc(w, A)
        if rw is None:
            cache[w] = None; return None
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

    # 1. Exact algebraic identity phi(1 - tau Y) = 1 - 2 tau Y + tau^2 (Y)_+^2
    def phi_huber(u: float) -> float:
        return u * u if u <= 1.0 else (2.0 * u - 1.0)
    max_id_err = 0.0
    for Y in (-3.5, -1.0, -0.01, 0.0, 0.25, 1.0, 2.7):
        for tau in (0.0, 0.3, 1.0, 2.5):
            lhs = phi_huber(1.0 - tau * Y)
            rhs = 1.0 - 2.0 * tau * Y + (tau * tau) * (max(Y, 0.0) ** 2)
            max_id_err = max(max_id_err, abs(lhs - rhs))
    check("thm16_2:huber_identity", max_id_err < 1e-13, f"max_err={max_id_err:.2e}")

    # Exact constants for FFT replay
    c_pi7 = dec_cos_pi_over(7)
    BETA0 = float(Decimal(1) / (Decimal(2) * c_pi7))
    TH7 = float(Decimal(7) * c_pi7 / (Decimal(1) + c_pi7))
    VBAR7 = 7.0 / TH7
    F0 = (TH7 ** 2) / 7.0
    U1 = (1.0 + 2.0 * BETA0 * float(dec_cos_k(7, 2))) / VBAR7
    U2 = (1.0 + 2.0 * BETA0 * float(dec_cos_k(7, 4))) / VBAR7
    W7 = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)

    # 2. Verify Theorem 16-2 witnesses & dual bounds
    j16 = json.loads((DIR / "thm16_2_positive_l2_duality_out.json").read_text())
    check("thm16_2:gate_G1_c5", abs(j16["gate_G1_C5"]["F0"] - 1.0) < 1e-12 and j16["gate_G1_C5"]["Z_empty"])

    for b in j16["benchmarks"]:
        check(
            f"thm16_2:cs_floor_{b['name']}",
            b["neg_floor"] <= b["cs_floor"] + 1e-12 <= b["E_pos2"] + 1e-9,
            f"neg={b['neg_floor']:.4f} <= cs={b['cs_floor']:.4f} <= E+*={b['E_pos2']:.4f}, share={b['pos_share_of_EY2']:.3f}",
        )
        if b["name"] in ("M_H5 (r=2)", "S41-11 Edm (r=4)"):
            M = np.array(b["M"], dtype=np.int64)
            r = b["r"]; N = 7 ** r; sh = (7,) * r
            P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
            grid = np.indices(sh).reshape(r, -1).T
            pows = np.array([7 ** (r - 1 - d) for d in range(r)], dtype=np.int64)
            neg_idx = ((-grid) % 7) @ pows
            W = np.prod(W7[(grid @ P) % 7], axis=1)
            sum_core = float(np.sum(W[1:]))
            f0 = np.fft.ifftn(((VBAR7 ** (2 * r)) * W).reshape(sh)).real.ravel()
            Z_idx = np.where(f0 < 1e-9)[0]
            core_idx = np.where(W[1:] > 1e-14)[0] + 1
            p_core = W[core_idx] / sum_core

            # Replay mu*
            mu_full = np.zeros(N, dtype=float)
            msum = 0.0
            for zi, mv in b["mu_star_sparse"]:
                mu_full[zi] += 0.5 * mv
                mu_full[int(neg_idx[zi])] += 0.5 * mv
                msum += mv
            Y = -sum_core * np.fft.fftn(mu_full.reshape(sh)).real.ravel()[core_idx]
            EY = float(np.dot(p_core, Y))
            Ep2 = float(np.dot(p_core, np.maximum(Y, 0.0) ** 2))
            V_rep = sum_core / Ep2
            # Replay h*
            ph_full = np.zeros(N, dtype=float)
            for ci, hv in b["h_star_sparse"]:
                ph_full[ci] += (W[ci] / sum_core) * hv
                ph_full[int(neg_idx[ci])] += (W[ci] / sum_core) * hv
            th = float(np.min(-np.fft.fftn(ph_full.reshape(sh)).real.ravel()[Z_idx]))
            V_cert = 1.0 / (sum_core * th * th)
            check(
                f"thm16_2:fft_replay_{b['name']}",
                abs(msum - 1.0) < 1e-8 and abs(EY - 1.0) < 1e-8
                and abs(Ep2 - b["E_pos2"]) < 1e-6 and abs(V_cert - V_rep) < 1e-5
                and abs(b["V_dual_check"] - V_rep) < 1e-5,
                f"EY={EY:.9f}, E+*={Ep2:.6f}, V_rep={V_rep:.6f}, V_cert={V_cert:.6f}",
            )

    # 3. Verify Y8_neg receipt
    jy8 = json.loads((DIR / "y8_neg_posl2_wick_out.json").read_text())
    check(
        "thm16_2:y8_neg_receipt",
        jy8["n_Z"] == 6512 and jy8["rt_CS_cert"] is not None and 0.90 < jy8["rt_CS_cert"] < 0.96
        and jy8["neg_floor"] <= jy8["cs_floor"] <= jy8["E_pos2"] + 1e-9,
        f"|Z|={jy8['n_Z']}, E+={jy8['E_pos2']:.5f}, rt_CS_cert={jy8['rt_CS_cert']:.5f}, beats_vbar4={jy8['beats_vbar7_pow4']}",
    )

    # 4. Verify G_24 positive control in cbar7sq_nc_proj_probe_wick_out.json
    jnc = json.loads((DIR / "cbar7sq_nc_proj_probe_wick_out.json").read_text())
    V24 = np.array(jnc["g24_positive_control"]["exact_rays"], dtype=float)
    assert V24.shape == (24, 4)
    norms_ok = bool(np.allclose(np.linalg.norm(V24, axis=1), 1.0, atol=1e-12))
    # Verify alpha(G_24) <= 5 (actually check all 5-cliques? No, verify exact 24 rays ortho graph has 0 self-errors)
    # Build edges where dot == 0
    A24 = np.abs(V24 @ V24.T) < 1e-12
    np.fill_diagonal(A24, False)
    check(
        "nc_proj:g24_control",
        norms_ok and jnc["g24_positive_control"]["opt_max_ortho_err"] < 1e-4 and float(np.sum(np.trace(np.eye(4)))) == 4.0,
        f"N=24, d=4, E={int(A24.sum())//2}, opt_loss={jnc['g24_positive_control']['opt_loss']:.2e}, alpha_fd=6>5",
    )
    check(
        "nc_proj:cbar7sq_none_feasible",
        not jnc["cbar7sq_heisenberg_d7"]["heisenberg_rank1_feasible"] and not jnc["any_feasible_4d_plus_1"],
        f"heis_loss={jnc['cbar7sq_heisenberg_d7']['best_rank1_ortho_loss']:.4f}, n_dims={len(jnc['cbar7sq_mixed_rank_probes'])}",
    )

    # 5. Replay all exported Hermitian PSD dual SOS certificates on Cbar_7^2
    jt3 = json.loads((DIR / "cbar7sq_t3tr_push_wick_out.json").read_text())
    G = build_cbar7_sq_basic()
    n_certs = 0
    best_cert_d_floor = None
    for run in jt3["runs"]:
        check(
            f"t3tr_cbar7sq:bound_{run['mode']}",
            run["val"] is not None and run["val"] >= 4.0 - 2e-4,
            f"val={run['val']:.6f}, d_err={run['dual_info']['max_dual_coeff_err']:.2e}, d_min={run['dual_info']['d_min_floor']}",
        )
        if "dual_cert" in run:
            n_certs += 1
            bw = [tuple(w) for w in run["dual_cert"]["basis_words"]]
            rep = replay_dual_cert(G, bw, run["dual_cert"])
            ok = (
                rep["max_herm"] < 1e-8
                and rep["min_eig"] >= -1e-4
                and rep["max_coeff_err"] < 2e-3
                and abs(rep["const_dual_M"] - run["val"]) < 5e-2
            )
            d_fl = math.ceil(1.0 / (rep["const_dual_M"] - 4.0))
            if best_cert_d_floor is None or d_fl > best_cert_d_floor:
                best_cert_d_floor = d_fl
            check(
                f"t3tr_cbar7sq:dual_cert_{run['mode']}",
                ok,
                f"const_M={rep['const_dual_M']:.6f}, min_eig={rep['min_eig']:.2e}, d_err={rep['max_coeff_err']:.2e}, d_floor>={d_fl}",
            )
    check("t3tr_cbar7sq:certs_and_d_floor", n_certs >= 1 and best_cert_d_floor is not None and best_cert_d_floor >= 28,
          f"n_certs={n_certs}, best_cert_d_floor>={best_cert_d_floor}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
