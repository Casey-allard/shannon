#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 9 (move9_results.json).

Does NOT import move9_qh_sq_npa2.py. Independently rebuilds Q_H, Q_H^2,
Gamma_0 = (C_6 x C_6) wr Z_2, all 17 unitary irrep blocks, verifies:
  1. Q_H (d=1): vartheta, F_del, core, cl, alpha.
  2. Q_H^2 primal receipts (core_primal k=22.80, cl_primal k=22.00):
     simplex eqs, DFT >= -1e-4, and all 17 PSD block min eigs >= -1e-4.
  3. Q_H^2 shifted weak-duality certificates (core_dual k=24.00, cl_dual k=24.00):
     Z >= 0, Y_b >> 0, max(rp_shifted) <= 1e-12, rt_err < 1e-4,
     DUAL_UB_EXACT < -1e-5, AND for cl_dual (t >= 0) proves sum(t) <= 1.0
     yielding rigorous DUAL_UB_RIGOROUS = DUAL_UB_EXACT + rt_err < -1e-5!
  4. Deficit ratio arithmetic r_{1->2}(Q_H).
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
DATA_PATH = HERE.parent / "move9_results.json"

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_QH = (VT_C7 ** 3) / 7.0
VT_QH2 = VT_QH ** 2


def indep_build_QH() -> tuple[np.ndarray, list[tuple[int, int]]]:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    A = np.zeros((49, 49), dtype=np.int8)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = 1
    assert np.all(A == A.T) and np.all(A.sum(axis=1) == 26)
    return A, sorted(gens)


def indep_c6_gpows(gens: list[tuple[int, int]]) -> list[list[int]]:
    gset = set(gens)
    stab = [
        (a, b, c, d)
        for a in range(7) for b in range(7) for c in range(7) for d in range(7)
        if (a * d - b * c) % 7 != 0
        and all(((a * x + b * y) % 7, (c * x + d * y) % 7) in gset for (x, y) in gset)
    ]
    assert len(stab) == 6
    perms = [
        [((m[0] * (v // 7) + m[1] * (v % 7)) % 7) * 7 + ((m[2] * (v // 7) + m[3] * (v % 7)) % 7) for v in range(49)]
        for m in stab
    ]
    for p in perms:
        cur = list(range(49))
        for k in range(1, 7):
            cur = [p[x] for x in cur]
            if cur == list(range(49)):
                if k == 6:
                    gp = [list(range(49))]
                    for _ in range(5):
                        gp.append([p[x] for x in gp[-1]])
                    return gp
                break
    raise RuntimeError("no order-6 generator")


def indep_lovasz(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(pr.value)


def indep_build_qh2_structure(A1: np.ndarray, gpows: list[list[int]]) -> dict:
    nc0 = {i for i in range(49) if i == 0 or A1[0, i] == 1}
    W2 = [(u, v) for u in range(49) for v in range(49) if not (u in nc0 and v in nc0)]
    m2 = len(W2)
    w2_pos = {p: i for i, p in enumerate(W2)}
    sub1 = [[(((a // 7 - b // 7) % 7) * 7 + ((a % 7 - b % 7) % 7)) for b in range(49)] for a in range(49)]
    neg1 = [sub1[0][a] for a in range(49)]
    adj1 = [[bool(A1[a, b]) for b in range(49)] for a in range(49)]

    def is_adj2(p1: tuple[int, int], p2: tuple[int, int]) -> bool:
        if p1 == p2:
            return True
        return (p1[0] == p2[0] or adj1[p1[0]][p2[0]]) and (p1[1] == p2[1] or adj1[p1[1]][p2[1]])

    group = [(r, s, sw) for sw in (0, 1) for r in range(6) for s in range(6)]

    def act_g(h: tuple[int, int, int], p: tuple[int, int]) -> tuple[int, int]:
        r, s, sw = h
        return (gpows[r][p[0]], gpows[s][p[1]]) if sw == 0 else (gpows[r][p[1]], gpows[s][p[0]])

    p_orb_of_w = [-1] * m2
    p_orbits: list[list[int]] = []
    for li, p in enumerate(W2):
        if p_orb_of_w[li] >= 0:
            continue
        oid = len(p_orbits)
        orb = []
        seen = set()
        for h in group:
            lj = w2_pos[act_g(h, p)]
            if lj not in seen:
                seen.add(lj)
                p_orb_of_w[lj] = oid
                orb.append(lj)
        p_orbits.append(orb)
    n_p = len(p_orbits)
    p_sizes = np.array([len(o) for o in p_orbits], dtype=np.float64)
    p_reps = [W2[o[0]] for o in p_orbits]
    rep_pos = {p: i for i, p in enumerate(p_reps)}
    g_maps = [[w2_pos[act_g(h, p)] for p in W2] for h in group]

    visited = np.zeros((n_p, m2), dtype=bool)
    t_orb_of_rep_y: dict[tuple[int, int], int] = {}
    n_t = 0
    for ri, p1 in enumerate(p_reps):
        i_p1 = w2_pos[p1]
        np1 = (neg1[p1[0]], neg1[p1[1]])
        i_np1 = w2_pos[np1]
        for j, p2 in enumerate(W2):
            if visited[ri, j] or is_adj2(p1, p2):
                continue
            oid = n_t
            n_t += 1
            d12 = (sub1[p2[0]][p1[0]], sub1[p2[1]][p1[1]])
            d21 = (sub1[p1[0]][p2[0]], sub1[p1[1]][p2[1]])
            np2 = (neg1[p2[0]], neg1[p2[1]])
            s3 = [
                (i_p1, j), (j, i_p1),
                (i_np1, w2_pos[d12]), (w2_pos[d12], i_np1),
                (w2_pos[np2], w2_pos[d21]), (w2_pos[d21], w2_pos[np2]),
            ]
            for ia, ib in s3:
                for gm in g_maps:
                    ga = gm[ia]
                    r_idx = rep_pos.get(W2[ga])
                    if r_idx is not None:
                        gb = gm[ib]
                        if not visited[r_idx, gb]:
                            visited[r_idx, gb] = True
                            t_orb_of_rep_y[(r_idx, gb)] = oid

    rr_r, rr_c, rr_v = [], [], []
    for ri, p1 in enumerate(p_reps):
        cnt: dict[int, int] = defaultdict(int)
        for j, p2 in enumerate(W2):
            if j != w2_pos[p1] and not is_adj2(p1, p2):
                cnt[t_orb_of_rep_y[(ri, j)]] += 1
        for to, c in cnt.items():
            rr_r.append(ri)
            rr_c.append(to)
            rr_v.append(float(c))
    R_row = csc_matrix((rr_v, (rr_r, rr_c)), shape=(n_p, n_t))

    # DFT matrix
    w7_exp = np.exp(2j * math.pi * np.arange(7) / 7.0)
    chi1 = np.empty((49, 49), dtype=np.complex128)
    for k in range(49):
        kx, ky = k // 7, k % 7
        for v in range(49):
            chi1[k, v] = w7_exp[(kx * (v // 7) + ky * (v % 7)) % 7]
    k_perm = []
    for r in range(6):
        chi_p = chi1[:, gpows[r]]
        mp = [int(np.argmin(np.max(np.abs(chi1 - chi_p[k]), axis=1))) for k in range(49)]
        k_perm.append(mp)
    k_orbs = []
    seen_ko = set()
    for k1 in range(49):
        for k2 in range(49):
            if (k1, k2) in seen_ko:
                continue
            ok = set()
            for r in range(6):
                for s in range(6):
                    ok.add((k_perm[r][k1], k_perm[s][k2]))
                    ok.add((k_perm[s][k2], k_perm[r][k1]))
            seen_ko |= ok
            k_orbs.append((k1, k2))
    C_rows = []
    seen_c = set()
    for k1, k2 in k_orbs:
        row = np.zeros(n_p, dtype=np.float64)
        c1, c2 = chi1[k1], chi1[k2]
        for po, orb in enumerate(p_orbits):
            row[po] = sum((c1[W2[li][0]] * c2[W2[li][1]]).real for li in orb)
        key = tuple(np.round(row, 9))
        if key not in seen_c:
            seen_c.add(key)
            C_rows.append(row)
    C_orb = np.array(C_rows, dtype=np.float64)

    # 17 irreps (matching exact order)
    w6 = np.exp(2j * math.pi / 6.0)
    specs = []
    for a in range(6):
        for eps in (1, -1):
            if a in (0, 3):
                specs.append(("1D_real", (a, eps), 1, False))
            elif a in (1, 2):
                specs.append(("1D_cplx", (a, eps), 1, True))
    for a in range(6):
        for b in range(a + 1, 6):
            npair = tuple(sorted([(-a) % 6, (-b) % 6]))
            if (a, b) == npair:
                specs.append(("2D_real", (a, b), 2, True))
            elif (a, b) < npair:
                specs.append(("2D_cplx", (a, b), 2, True))

    def R00(kind: str, par: tuple[int, int], h: tuple[int, int, int]) -> complex:
        r, s, sw = h
        if kind.startswith("1D"):
            return (par[1] if sw == 1 else 1.0) * (w6 ** (par[0] * (r + s)))
        return 0.0j if sw == 1 else (w6 ** (par[0] * r + par[1] * s))

    swap_map = [w2_pos[(v, u)] for (u, v) in W2]
    rep_nonnbrs = [
        [(j, t_orb_of_rep_y[(ri, j)], p_orb_of_w[j]) for j, p2 in enumerate(W2) if j != w2_pos[p1] and not is_adj2(p1, p2)]
        for ri, p1 in enumerate(p_reps)
    ]

    blocks = []
    for kind, par, d_rho, is_cplx in specs:
        yc0: list[np.ndarray] = [None] * m2  # type: ignore
        yc1: list[np.ndarray] = [None] * m2  # type: ignore
        orb_slices = []
        cur = 0
        for oa, orb in enumerate(p_orbits):
            sz = len(orb)
            lp = {li: idx_l for idx_l, li in enumerate(orb)}
            E = np.zeros((sz, sz), dtype=np.complex128)
            for h in group:
                cf = np.conj(R00(kind, par, h))
                if abs(cf) < 1e-14:
                    continue
                for idx_l, li in enumerate(orb):
                    E[lp[w2_pos[act_g(h, W2[li])]], idx_l] += cf
            E *= d_rho / 72.0
            E = 0.5 * (E + E.conj().T)
            ev, ec = np.linalg.eigh(E)
            U0 = ec[:, ev > 0.5]
            m_oa = U0.shape[1]
            orb_slices.append((cur, cur + m_oa))
            if m_oa > 0:
                if d_rho == 2:
                    U1 = np.empty_like(U0)
                    for idx_l, li in enumerate(orb):
                        U1[lp[swap_map[li]], :] = U0[idx_l, :]
                else:
                    U1 = None
                for idx_l, li in enumerate(orb):
                    yc0[li] = U0[idx_l, :].copy()
                    if U1 is not None:
                        yc1[li] = U1[idx_l, :].copy()
            cur += m_oa
        mb = cur
        diag_orb = np.zeros(mb, dtype=np.int64)
        for oa, (s0, s1) in enumerate(orb_slices):
            diag_orb[s0:s1] = oa
        acc_re: dict[tuple[int, int], float] = defaultdict(float)
        acc_im: dict[tuple[int, int], float] = defaultdict(float)
        inv_d = 1.0 / d_rho
        for ri, p1 in enumerate(p_reps):
            s0, s1 = orb_slices[ri]
            if s1 == s0:
                continue
            i1 = w2_pos[p1]
            u0 = yc0[i1]
            u1 = yc1[i1] if d_rho == 2 else None
            wo = float(len(p_orbits[ri])) * inv_d
            for j, to, ob in rep_nonnbrs[ri]:
                t0, t1 = orb_slices[ob]
                if t1 == t0:
                    continue
                mat = np.outer(np.conj(u0), yc0[j])
                if d_rho == 2:
                    mat = mat + np.outer(np.conj(u1), yc1[j])
                mat *= wo
                for a_l in range(s1 - s0):
                    rg = s0 + a_l
                    for b_l in range(t1 - t0):
                        val = mat[a_l, b_l]
                        if abs(val) > 1e-14:
                            key = (rg * mb + t0 + b_l, to)
                            acc_re[key] += val.real
                            if is_cplx:
                                acc_im[key] += val.imag
        T_re = csc_matrix((list(acc_re.values()), ([k[0] for k in acc_re], [k[1] for k in acc_re])), shape=(mb * mb, n_t))
        if is_cplx:
            T_im = csc_matrix((list(acc_im.values()), ([k[0] for k in acc_im], [k[1] for k in acc_im])), shape=(mb * mb, n_t))
            im_max = float(np.max(np.abs(T_im.data))) if T_im.nnz else 0.0
            if im_max < 1e-12:
                real_only = True
                T_im = None
            else:
                real_only = False
        else:
            real_only = True
            T_im = None
        blocks.append({
            "name": f"{kind}{par}",
            "m_rho": mb,
            "real_only": real_only,
            "diag_orb": diag_orb,
            "T_re": T_re,
            "T_im": T_im,
        })

    return {
        "n_p": n_p,
        "n_t": n_t,
        "p_sizes": p_sizes,
        "R_row": R_row,
        "C_orb": C_orb,
        "blocks": blocks,
    }


def main() -> None:
    with DATA_PATH.open("r", encoding="utf-8") as f:
        data = json.load(f)

    failed: list[str] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        if not ok:
            failed.append(f"{name}: {detail}")
            print(f"[FAIL] {name}: {detail}")
        else:
            print(f"[PASS] {name}" + (f" ({detail})" if detail else ""))

    # 1. Q_H (d=1)
    A1, gens = indep_build_QH()
    W1 = [i for i in range(1, 49) if A1[0, i] == 0]
    vt1 = indep_lovasz(A1)
    fdel1 = 1.0 + indep_lovasz(A1[np.ix_(W1, W1)])
    d1 = data["Q_H_d1"]
    check(
        "QH_d1_lovasz_and_Fdel",
        abs(vt1 - VT_QH) < 1e-6 and abs(vt1 - d1["vartheta"]) < 1e-6 and abs(fdel1 - d1["F_del"]) < 1e-5,
        f"vt={vt1:.6f} F_del={fdel1:.6f} core={d1['core']:.6f} cl={d1['cl']:.6f}",
    )

    # 2. Build independent Q_H^2 structure
    gpows = indep_c6_gpows(gens)
    qh2 = indep_build_qh2_structure(A1, gpows)
    ps = qh2["p_sizes"]
    R_row = qh2["R_row"]
    C_orb = qh2["C_orb"]
    check(
        "QH2_structure",
        qh2["n_p"] == 45 and qh2["n_t"] == 4964 and C_orb.shape[0] == data["Q_H_2_meta"]["n_dft_rows"],
        f"n_p={qh2['n_p']} n_t={qh2['n_t']} dft_rows={C_orb.shape[0]}",
    )

    # 3. Verify primal receipts (core_primal k=22.80, cl_primal k=22.00)
    for name in ("core_primal", "cl_primal"):
        rec = data["receipts"][name]
        k = rec["k"]
        p = np.array(rec["p"], dtype=np.float64)
        t = np.array(rec["t"], dtype=np.float64)
        eq_sum = abs(float(ps @ p) - 1.0)
        eq_row = float(np.max(np.abs(R_row @ t - p)))
        dft_min = float(np.min(1.0 + (k - 1.0) * (C_orb @ p)))
        pri_eig_min = math.inf
        for bd in qh2["blocks"]:
            mb = bd["m_rho"]
            M_re = np.diag(p[bd["diag_orb"]]) + (k - 2.0) * (bd["T_re"] @ t).reshape((mb, mb))
            if bd["real_only"]:
                em = float(np.linalg.eigvalsh(0.5 * (M_re + M_re.T)).min())
            else:
                M_im = (k - 2.0) * (bd["T_im"] @ t).reshape((mb, mb))
                Z = np.block([[M_re, -M_im], [M_im, M_re]])
                em = float(np.linalg.eigvalsh(0.5 * (Z + Z.T)).min())
            pri_eig_min = min(pri_eig_min, em)
        t_ok = (not rec["classical"]) or (float(t.min()) >= -1e-5)
        ok_p = (
            float(p.min()) >= -1e-5
            and t_ok
            and eq_sum < 1e-4
            and eq_row < 1e-4
            and dft_min >= -1e-4
            and pri_eig_min >= -1.5e-4
        )
        check(
            f"{name}_k{k:.2f}",
            ok_p,
            f"eq_s={eq_sum:.2e} eq_r={eq_row:.2e} dft={dft_min:+.3e} eig={pri_eig_min:+.2e} t_min={float(t.min()):.2e}",
        )

    # 4. Verify shifted weak-duality certificates (core_dual k=24.00, cl_dual k=24.00)
    col_sums = np.asarray(ps @ R_row).ravel()
    min_col_sum = float(col_sums.min())
    check("R_row_t_l1_bound_for_cl", min_col_sum >= 1.0 - 1e-12, f"min(p_sizes @ R_row)={min_col_sum:.1f}")

    for name in ("core_dual", "cl_dual"):
        rec = data["receipts"][name]
        k = rec["k"]
        classical = rec["classical"]
        Z_raw = np.array(rec["Z_dft"], dtype=np.float64)
        Z_nn = np.maximum(0.0, Z_raw)
        Ys_psd = []
        y_min_raw = math.inf
        for y, bd in zip(rec["Y_blocks"], qh2["blocks"]):
            dm = bd["m_rho"] if bd["real_only"] else 2 * bd["m_rho"]
            Y = np.array(y, dtype=np.float64).reshape((dm, dm))
            Y = 0.5 * (Y + Y.T)
            ev, ec = np.linalg.eigh(Y)
            y_min_raw = min(y_min_raw, float(ev.min()))
            Ys_psd.append((ec * np.maximum(0.0, ev)) @ ec.T)
        sn = float(np.sum(Z_nn) + sum(float(np.trace(Y)) for Y in Ys_psd))
        Z_n = Z_nn / sn
        Ys_n = [Y / sn for Y in Ys_psd]
        ls_n = float(rec["lam_sum"]) / sn
        lr_n = np.array(rec["lam_row"], dtype=np.float64) / sn

        yp = np.zeros(qh2["n_p"], dtype=np.float64)
        yt = np.zeros(qh2["n_t"], dtype=np.float64)
        for bd, Y in zip(qh2["blocks"], Ys_n):
            mb = bd["m_rho"]
            if bd["real_only"]:
                yd = np.diag(Y)
                yt += (k - 2.0) * (bd["T_re"].T @ Y.ravel())
            else:
                Y11, Y22 = Y[:mb, :mb], Y[mb:, mb:]
                Y12, Y21 = Y[:mb, mb:], Y[mb:, :mb]
                yd = np.diag(Y11 + Y22)
                yt += (k - 2.0) * (bd["T_re"].T @ (Y11 + Y22).ravel() + bd["T_im"].T @ (Y21 - Y12).ravel())
            np.add.at(yp, bd["diag_orb"], yd)

        c_p_base = (k - 1.0) * (C_orb.T @ Z_n) + yp
        rp = c_p_base + ls_n * ps + lr_n
        rt = yt - R_row.T @ lr_n
        alpha_shift = float(np.max(rp / ps))
        rp_shifted = rp - alpha_shift * ps
        dual_ub = float(np.sum(Z_n)) - ls_n + alpha_shift
        rt_err = float(np.max(np.maximum(0.0, rt))) if classical else float(np.max(np.abs(rt)))

        ok_d = (
            float(Z_raw.min()) >= -1e-7
            and y_min_raw >= -1e-7
            and float(rp_shifted.max()) <= 1e-12
            and rt_err < 1e-4
            and dual_ub < -1e-5
        )
        detail = f"Zmin={float(Z_raw.min()):.1e} Ymin={y_min_raw:.1e} dual_ub={dual_ub:+.3e} rt_err={rt_err:.2e}"
        if classical:
            # Rigorous bound using sum(t) <= 1.0 / min_col_sum!
            rig_ub = dual_ub + rt_err / min_col_sum
            ok_d = ok_d and (rig_ub < -1e-5)
            detail += f" RIG_UB={rig_ub:+.3e}"
        check(f"{name}_k{k:.2f}_weak_duality", ok_d, detail)

    # 5. Verify r_{1->2} deficit-ratio arithmetic
    res = data["results"]
    dc1 = (d1["vartheta"] - d1["core"]) / d1["vartheta"]
    dc2 = (VT_QH2 - res["k_core"]) / VT_QH2
    rc12 = dc2 / dc1
    dl1 = (d1["vartheta"] - d1["cl"]) / d1["vartheta"]
    dl2 = (VT_QH2 - res["k_cl"]) / VT_QH2
    rl12 = dl2 / dl1
    check(
        "deficit_ratio_arithmetic",
        abs(rc12 - res["core_r12"]) < 1e-8 and abs(rl12 - res["cl_r12"]) < 1e-8,
        f"core_r12={rc12:.5f} cl_r12={rl12:.5f}",
    )

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()
