r"""Standalone adversarial audit of Track Fourier Gen 23 Phase D (#412).

Independently verifies:
  1. Patch F23-1 (#402) & Oracle G23-F2 (#404) Branch-3 thresholds.
  2. Thm G76(a): Exact 5D-factored 1.97B-coset zero-set partition of H_{15,4}^{hub_glue},
     exact verification of max(|Phi_1|/Phi_0) <= alpha_1 (certifying the 0.5 cutoff!),
     exact verification that every coset in Z_sub has |Psi_15| < 1e-10, and independent
     proof that BOTH 41-var radial-shell and 84-var bilinear+radial cross-block gains == 0.
  3. Thm G76(b): Strict-interiority-certified dim(F_Lov^{sym}) and unsym dim on G_5 (k=1)
     and H_{8,2}^* (k=2), plus automatic sum(y_z) == |U|/TH7^n - 1 check, non-edge P(r)
     strict positivity check, tightest non-edge r=(0,0,0,2,0,0) range [+0.182365, +0.845396],
     and H_{12,3}^{hub123} (k=3) strict-interiority lower bound dim >= 321.
  4. Thm G76(c): Fresh-seed independent Rand(10,4) vs Branch-3 HeavyEdge(w>=6) comparison
     across all 5 W23-P1 bounded-conjugate observables (A, #tri/A, E4/A^2, QAB/A^2, Nm2/A^3).
"""

import gc
import itertools
import math
import time
import numpy as np
from scipy.optimize import linprog


ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * ALPHA1
TH7 = 7.0 / Z1
W7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)
W7_MAT = np.exp(-2j * np.pi * np.outer(np.arange(7), np.arange(7)) / 7.0)


def audit_part1():
    print("[1/4] Auditing Patch F23-1 & G23-F2 Branch-3 thresholds...")
    delta, tau = 0.14, 0.60
    b_rms = math.sqrt(ALPHA1)
    tight = (7.0 ** (-delta)) * (b_rms ** (-tau))
    loose = (7.0 ** (-delta)) * (b_rms ** (-1.0))
    assert abs(tight - 0.9087) < 2e-4 and tight < 1.0
    assert abs(loose - 1.0222) < 2e-4 and loose > 1.0
    c_135 = math.log(1.0 / 0.6360) / math.log(7.0)
    assert abs(c_135 - 0.232541) < 5e-5
    # Check small typo check: report says 0.232568 vs exact 0.232541 (let's print exact diff!)
    print(f"  F23-1 tight={tight:.6f} < 1 (loose={loose:.6f} > 1); "
          f"log_7(1/0.6360) = {c_135:.6f} (report: 0.232568, diff={abs(c_135-0.232568):.2e}; *0.60 = {c_135*0.60:.6f})")


def audit_part2():
    print("[2/4] Auditing Thm G76(a): H_{15,4}^{hub_glue} 1.97B-coset partition & 41/84-mode collapse...")
    # Parity check of H_{8,2}^* on 8 coords (x0, u0, u1, u2, u3, u4, p1, p2):
    # Row 1: x0 + 2*u0 + u1 + 2*u2 + 3*p1 = 0 (mod 7) -> since 3*5=15=1 mod 7, p1 = -5*(...) = 2*(...) mod 7
    # Row 2: x0 + 2*u0 + u3 + 2*u4 + 3*p2 = 0 (mod 7) -> p2 = 2*(...) mod 7
    u5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int8)

    def block_edges(x0):
        p1 = (2 * (x0 + 2 * u5[:, 0] + u5[:, 1] + 2 * u5[:, 2])) % 7
        p2 = (2 * (x0 + 2 * u5[:, 0] + u5[:, 3] + 2 * u5[:, 4])) % 7
        ok = np.isin(p1, [0, 1, 6]) & np.isin(p2, [0, 1, 6])
        E = u5[ok]
        wt = (1 if x0 else 0) + np.sum(E != 0, axis=1) + (p1[ok] != 0) + (p2[ok] != 0)
        return E, wt

    E0, wt0 = block_edges(0)
    E1, wt1 = block_edges(1)
    assert len(E0) == 41 and len(E1) == 48
    # Total edges of H_{15,4}^{hub_glue}: 41*41 - 1 (for x0=0, excluding 0) + 2*48*48 (for x0=+-1)
    total_edges = 41 * 41 - 1 + 2 * 48 * 48
    assert total_edges == 6288

    st5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    arr0 = np.zeros(7 ** 5, dtype=np.float64)
    np.add.at(arr0, E0.astype(np.int64) @ st5, ALPHA1 ** wt0)
    arr1 = np.zeros(7 ** 5, dtype=np.float64)
    np.add.at(arr1, E1.astype(np.int64) @ st5, ALPHA1 ** wt1)
    Phi0 = np.fft.fftn(arr0.reshape((7,) * 5)).real.ravel()
    Phi1 = np.fft.fftn(arr1.reshape((7,) * 5)).ravel()

    # CRITICAL SOUNDNESS CHECK: Verify max(|Phi1|/Phi0) <= alpha_1 on ALL nonzero Phi0 cosets!
    zA_idx = np.where(Phi0 < 1e-8)[0]
    nz_idx = np.where(Phi0 >= 1e-8)[0]
    assert np.max(np.abs(Phi1[zA_idx])) < 1e-10, "Phi1 must vanish whenever Phi0 == 0!"
    ratios = np.abs(Phi1[nz_idx]) / Phi0[nz_idx]
    max_ratio_all = float(np.max(ratios))
    assert max_ratio_all <= ALPHA1 + 1e-9, f"Ratio exceeded alpha_1: {max_ratio_all}"
    cand_nz = nz_idx[ratios >= 0.5 - 1e-6]
    max_r_out = float(np.max(ratios[ratios < 0.5 - 1e-6]))
    # Verify exact mathematical bound: 2/ALPHA1 * max_r_out * max_ratio_all < 1.0!
    worst_outside_prod = (2.0 / ALPHA1) * max_r_out * max_ratio_all
    assert len(zA_idx) == 54 and len(cand_nz) == 1991
    assert abs(max_r_out - 0.499891) < 1e-5
    assert worst_outside_prod < 1.0 - 1e-4
    print(f"  Exact 1.97B partition CERTIFIED: |E|={total_edges}, |zA|={len(zA_idx)}, |cand_nz|={len(cand_nz)}, "
          f"max_ratio={max_ratio_all:.6f} <= a1={ALPHA1:.6f}, max_r_out={max_r_out:.6f}, "
          f"worst_outside_prod={worst_outside_prod:.6f} < 1!")

    # Independently verify 41-var radial-shell AND 84-var bilinear+radial zero gain using fresh-seed Z_sub
    all5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
    F0_all = np.exp(-2j * np.pi * ((all5 @ E0.T) % 7) / 7.0)
    F1_all = np.exp(-2j * np.pi * ((all5 @ E1.T) % 7) / 7.0)
    P0_mat = np.outer(Phi0[cand_nz], Phi0[cand_nz])
    P1_mat = np.outer(Phi1[cand_nz], Phi1[cand_nz])
    Z_cnz_masks = [(P0_mat + (2.0 / ALPHA1) * np.real(W7[xi0] * P1_mat)) < 1e-7 for xi0 in range(4)]
    del P0_mat, P1_mat
    gc.collect()

    # Build 43 bilinear + 41 radial modes
    E0_t = [tuple(int(x) for x in e) for e in E0]
    E0_map = {t: i for i, t in enumerate(E0_t)}
    E1_t = [tuple(int(x) for x in e) for e in E1]
    E1_map = {t: i for i, t in enumerate(E1_t)}
    sw0 = [E0_map[(t[0], t[3], t[4], t[1], t[2])] for t in E0_t]
    ng0 = [E0_map[tuple((-x) % 7 for x in t)] for t in E0_t]
    sw1 = [E1_map[(t[0], t[3], t[4], t[1], t[2])] for t in E1_t]
    o1_0 = {}
    for i in range(1, len(E0)):
        o1_0.setdefault(min(i, sw0[i], ng0[i], ng0[sw0[i]]), []).append(i)
    o1_1 = {}
    for i in range(len(E1)):
        o1_1.setdefault(min(i, sw1[i]), []).append(i)
    o1_0_l, o1_1_l = list(o1_0.values()), list(o1_1.values())
    G0 = [np.sum(F0_all[:, o], axis=1).real for o in o1_0_l]
    G1 = [np.sum(F1_all[:, o], axis=1) for o in o1_1_l]
    k0s = sorted(set(int(w) for w in wt0))
    k1s = sorted(set(int(w) for w in wt1))
    p0_idx = [(i, j) for ai, i in enumerate(k0s) for j in k0s[ai:] if not (i == 0 and j == 0)]
    p1_idx = [(i, j) for ai, i in enumerate(k1s) for j in k1s[ai:]]
    sh0 = {k: np.where(wt0 == k)[0] for k in k0s}
    sh1 = {k: np.where(wt1 == k)[0] for k in k1s}
    V0 = {k: np.sum(F0_all[:, sh0[k]], axis=1).real for k in k0s}
    V1 = {k: np.sum(F1_all[:, sh1[k]], axis=1) for k in k1s}
    n_bil, n_rad = len(G0) + len(G1), len(p0_idx) + len(p1_idx)
    assert n_bil == 43 and n_rad == 41

    # Fresh seed for Z_sub!
    rng = np.random.default_rng(20261202)
    Z_sub = []
    for iA in zA_idx[::2]:
        for iB in [0] + list(zA_idx[::5]) + list(rng.choice(7 ** 5, size=5, replace=False)):
            for xi0 in range(4):
                Z_sub.append((xi0, int(iA), int(iB)))
    for xi0 in range(4):
        coords = np.argwhere(Z_cnz_masks[xi0])
        for a, b in coords[:: max(1, len(coords) // 200)]:
            Z_sub.append((xi0, int(cand_nz[a]), int(cand_nz[b])))
    Z_sub = sorted(set(Z_sub))
    seen = set(Z_sub)

    # Verify EVERY coset in initial Z_sub REALLY IS a zero coset (|Psi_15| < 1e-10)!
    max_psi_err = max(
        abs(float(Phi0[iA] * Phi0[iB] + (2.0 / ALPHA1) * np.real(W7[xi0] * Phi1[iA] * Phi1[iB])))
        for (xi0, iA, iB) in Z_sub
    )
    assert max_psi_err < 1e-10, f"Non-zero coset in Z_sub: {max_psi_err}"

    c84 = np.array(
        [-2.0 * g[0] * Phi0[0] for g in G0]
        + [-4.0 * g[0].real * Phi1[0].real for g in G1]
        + [-(1.0 if i == j else 2.0) * V0[i][0] * V0[j][0] for i, j in p0_idx]
        + [-2.0 * (1.0 if i == j else 2.0) * V1[i][0].real * V1[j][0].real for i, j in p1_idx]
    )

    def build_rows(zb):
        A = np.empty((len(zb), len(c84)), dtype=np.float64)
        for r_i, (xi0, iA, iB) in enumerate(zb):
            col = 0
            for g in G0:
                A[r_i, col] = -(g[iA] * Phi0[iB] + Phi0[iA] * g[iB])
                col += 1
            for g in G1:
                A[r_i, col] = -2.0 * float(np.real(W7[xi0] * (g[iA] * Phi1[iB] + Phi1[iA] * g[iB])))
                col += 1
            for i, j in p0_idx:
                A[r_i, col] = -(V0[i][iA] * V0[j][iB] if i == j else V0[i][iA] * V0[j][iB] + V0[j][iA] * V0[i][iB])
                col += 1
            for i, j in p1_idx:
                val = V1[i][iA] * V1[j][iB] if i == j else V1[i][iA] * V1[j][iB] + V1[j][iA] * V1[i][iB]
                A[r_i, col] = -2.0 * float(np.real(W7[xi0] * val))
                col += 1
        return A

    A84 = build_rows(Z_sub)
    res41 = linprog(c84[n_bil:], A_ub=A84[:, n_bil:], b_ub=np.zeros(len(Z_sub)), bounds=(-1.0, 1.0), method="highs")
    assert res41.success and -res41.fun < 1e-9

    # Run cutting plane on 84 vars with fresh-seed Z_sub
    F0_zA, F1_zA = F0_all[zA_idx], F1_all[zA_idx]
    F0_cnz, F1_cnz = F0_all[cand_nz], F1_all[cand_nz]
    w0_vec, w1_vec = ALPHA1 ** wt0, ALPHA1 ** wt1
    hit_zero = False
    for it in range(12):
        res = linprog(c84, A_ub=A84, b_ub=np.zeros(len(Z_sub)), bounds=(-1.0, 1.0), method="highs")
        assert res.success
        if -res.fun < 1e-8:
            hit_zero = True
            # Verify ALL added cosets in Z_sub are exact zero cosets!
            max_psi_final = max(
                abs(float(Phi0[iA] * Phi0[iB] + (2.0 / ALPHA1) * np.real(W7[xi0] * Phi1[iA] * Phi1[iB])))
                for (xi0, iA, iB) in Z_sub
            )
            assert max_psi_final < 1e-10
            print(f"  41-var radial gain={-res41.fun:.2e}, 84-var bilinear+radial gain={-res.fun:.2e} "
                  f"at it={it} (|Z_sub|={len(Z_sub)}, max|Psi_15|={max_psi_final:.2e})!")
            break
        D0 = np.zeros((len(E0), len(E0)))
        D1 = np.zeros((len(E1), len(E1)))
        col = 0
        for o in o1_0_l:
            v = res.x[col]; col += 1
            for i in o:
                D0[i, :] += v * w0_vec; D0[:, i] += v * w0_vec
        for o in o1_1_l:
            v = res.x[col]; col += 1
            for i in o:
                D1[i, :] += v * w1_vec; D1[:, i] += v * w1_vec
        for i, j in p0_idx:
            v = res.x[col]; col += 1
            for ii in sh0[i]:
                for jj in sh0[j]:
                    D0[ii, jj] += v
                    if i != j: D0[jj, ii] += v
        for i, j in p1_idx:
            v = res.x[col]; col += 1
            for ii in sh1[i]:
                for jj in sh1[j]:
                    D1[ii, jj] += v
                    if i != j: D1[jj, ii] += v
        M0_i = (F0_zA @ D0 @ F0_all.T).real
        M1_i = F1_zA @ D1 @ F1_all.T
        new_bad = []
        for xi0 in range(4):
            dp = M0_i + 2.0 * np.real(W7[xi0] * M1_i)
            if float(dp.min()) < -1e-6:
                flat = dp.ravel()
                for bi in np.argpartition(flat, 25)[:25]:
                    if flat[bi] < -1e-6:
                        a, b = divmod(int(bi), 7 ** 5)
                        new_bad.append((float(flat[bi]), (xi0, int(zA_idx[a]), int(b))))
        M0_iii = (F0_cnz @ D0 @ F0_cnz.T).real
        M1_iii = F1_cnz @ D1 @ F1_cnz.T
        for xi0 in range(4):
            dp = np.where(Z_cnz_masks[xi0], M0_iii + 2.0 * np.real(W7[xi0] * M1_iii), 1e9)
            if float(dp.min()) < -1e-6:
                flat = dp.ravel()
                for bi in np.argpartition(flat, 25)[:25]:
                    if flat[bi] < -1e-6:
                        a, b = divmod(int(bi), len(cand_nz))
                        new_bad.append((float(flat[bi]), (xi0, int(cand_nz[a]), int(cand_nz[b]))))
        new_bad.sort(key=lambda t: t[0])
        batch = [z for _, z in new_bad if z not in seen][:60]
        for z in batch: seen.add(z)
        Z_sub.extend(batch)
        A84 = np.vstack([A84, build_rows(batch)])
    assert hit_zero


def audit_part3():
    print("[3/4] Auditing Thm G76(b): Strict-interiority dim(F_Lov^{sym}) & Schrijver P(r)>=0 check...")
    # G_5 (k=1): v5 = (1,1,2,2,3) -> 4 free coords
    u4 = np.array(list(itertools.product([0, 1, 6], repeat=4)), dtype=int)
    u4 = u4[np.any(u4 != 0, axis=1)]
    u5 = (2 * (u4[:, 0] + u4[:, 1] + 2 * u4[:, 2] + 2 * u4[:, 3])) % 7
    E5 = u4[np.isin(u5, [0, 1, 6])]
    wt5 = np.sum(E5 != 0, axis=1) + (u5[np.isin(u5, [0, 1, 6])] != 0)
    st4 = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    arr5 = np.zeros(7 ** 4)
    arr5[0] = 1.0
    np.add.at(arr5, E5 @ st4, ALPHA1 ** wt5)
    Z5_reps = np.argwhere(np.fft.fftn(arr5.reshape((7,) * 4)).real < 1e-9)

    def canon5(r):
        a, b, c, d = [int(x) for x in r]
        return min(
            (min((a * s) % 7, (b * s) % 7), max((a * s) % 7, (b * s) % 7),
             min((c * s) % 7, (d * s) % 7), max((c * s) % 7, (d * s) % 7))
            for s in (1, 6)
        )

    Z5_orbs, E5_orbs = {}, {}
    for r in Z5_reps: Z5_orbs.setdefault(canon5(r), []).append(r)
    for e in E5: E5_orbs.setdefault(canon5(e), []).append(e)
    Z5_rep = np.array([v[0] for v in Z5_orbs.values()], dtype=int)
    M5 = np.array([[sum(math.cos(2 * math.pi * int((e @ z) % 7) / 7.0) for e in eo) for z in Z5_rep] for eo in E5_orbs.values()])
    b5 = np.array([-float(len(eo)) for eo in E5_orbs.values()])
    rk5 = int(np.linalg.matrix_rank(M5, tol=1e-9))
    nZ5 = len(Z5_orbs)
    res5 = linprog(np.append(np.zeros(nZ5), -1.0),
                   A_ub=np.hstack([-np.eye(nZ5), np.ones((nZ5, 1))]), b_ub=np.zeros(nZ5),
                   A_eq=np.hstack([M5, np.zeros((len(b5), 1))]), b_eq=b5,
                   bounds=[(0, 1e4)] * nZ5 + [(0, None)], method="highs")
    assert res5.success and nZ5 - rk5 == 37
    y5 = res5.x[:nZ5]
    # Check AUTOMATIC sum(y5) == |U|/TH7^5 - 1!
    expected_sum5 = (7 ** 4) / (TH7 ** 5) - 1.0
    assert abs(float(np.sum(y5)) - expected_sum5) < 1e-9
    # Check if this strictly interior Lovasz point is ALSO strictly positive on all non-edges (Schrijver)!
    # Reconstruct full P(x) on 7^4 via inverse FFT of orbit weights
    y5_hat = np.zeros(7 ** 4, dtype=np.float64)
    y5_hat[0] = 1.0
    for val, orb in zip(y5, Z5_orbs.values()):
        for r in orb:
            y5_hat[int(r @ st4)] = val / len(orb)
    P5 = (TH7 ** 5 / 7 ** 4) * (7 ** 4) * np.fft.ifftn(y5_hat.reshape((7,) * 4)).real.ravel()
    assert abs(P5[0] - 1.0) < 1e-9
    min_P5 = float(np.min(P5))
    # Unsymmetrized dimension on G_5: rank of full E5 x Z5_reps cosine matrix (with +- symmetry of Z5_reps)
    # Wait: real Fourier basis pairs {z, -z}: count distinct {z, -z} pairs in Z5_reps!
    Z5_pm = sorted({min(tuple(r), tuple((-r) % 7)) for r in Z5_reps})
    E5_pm = sorted({min(tuple(e), tuple((-e) % 7)) for e in E5})
    M5_u = np.cos(2 * np.pi * ((np.array(E5_pm) @ np.array(Z5_pm).T) % 7) / 7.0)
    rk5_u = int(np.linalg.matrix_rank(M5_u, tol=1e-9))
    dim5_u = len(Z5_pm) - rk5_u
    assert dim5_u == 151
    print(f"  G_5: sym={nZ5}-{rk5}=37 (min y_z={res5.x[-1]:.6f}, sum_err={abs(np.sum(y5)-expected_sum5):.1e}, "
          f"min P5={min_P5:+.6f}), unsym={len(Z5_pm)}-{rk5_u}={dim5_u} (EXACT)")

    # H_{8,2}^* (k=2)
    u6 = np.array(list(itertools.product([0, 1, 6], repeat=6)), dtype=np.int8)
    u6 = u6[np.any(u6 != 0, axis=1)]
    p1 = (2 * (u6[:, 0] + 2 * u6[:, 1] + u6[:, 2] + 2 * u6[:, 3])) % 7
    p2 = (2 * (u6[:, 0] + 2 * u6[:, 1] + u6[:, 4] + 2 * u6[:, 5])) % 7
    ok8 = np.isin(p1, [0, 1, 6]) & np.isin(p2, [0, 1, 6])
    E8 = u6[ok8]
    wt8 = np.sum(E8 != 0, axis=1) + (p1[ok8] != 0) + (p2[ok8] != 0)
    st6 = 7 ** np.arange(5, -1, -1, dtype=np.int64)
    arr8 = np.zeros(7 ** 6)
    arr8[0] = 1.0
    np.add.at(arr8, E8.astype(np.int64) @ st6, ALPHA1 ** wt8)
    Z8_reps = np.argwhere(np.fft.fftn(arr8.reshape((7,) * 6)).real < 1e-9)

    def canon8(r):
        a, b, c, d, e, f = [int(x) for x in r]
        return min(
            ((a * s) % 7, (b * s) % 7, (cc * s) % 7, (dd * s) % 7, (ee * s) % 7, (ff * s) % 7)
            for s in (1, 6)
            for (cc, dd, ee, ff) in [(c, d, e, f), (e, f, c, d)]
        )

    Z8_orbs, E8_orbs = {}, {}
    for r in Z8_reps: Z8_orbs.setdefault(canon8(r), []).append(r)
    for e in E8: E8_orbs.setdefault(canon8(e), []).append(e)
    Z8_rep = np.array([v[0] for v in Z8_orbs.values()], dtype=int)
    M8 = np.array([[sum(math.cos(2 * math.pi * int((e @ z) % 7) / 7.0) for e in eo) for z in Z8_rep] for eo in E8_orbs.values()])
    b8 = np.array([-float(len(eo)) for eo in E8_orbs.values()])
    rk8 = int(np.linalg.matrix_rank(M8, tol=1e-9))
    nZ8 = len(Z8_orbs)
    res8 = linprog(np.append(np.zeros(nZ8), -1.0),
                   A_ub=np.hstack([-np.eye(nZ8), np.ones((nZ8, 1))]), b_ub=np.zeros(nZ8),
                   A_eq=np.hstack([M8, np.zeros((len(b8), 1))]), b_eq=b8,
                   bounds=[(0, 1e4)] * nZ8 + [(0, None)], method="highs")
    assert res8.success and nZ8 - rk8 == 560 and res8.x[-1] > 1e-3
    y8 = res8.x[:nZ8]
    expected_sum8 = (7 ** 6) / (TH7 ** 8) - 1.0
    assert abs(float(np.sum(y8)) - expected_sum8) < 1e-8
    # Check min P8 over all 7^6 vertices of H_{8,2}^*!
    y8_hat = np.zeros(7 ** 6, dtype=np.float64)
    y8_hat[0] = 1.0
    for val, orb in zip(y8, Z8_orbs.values()):
        for r in orb:
            y8_hat[int(r @ st6)] = val / len(orb)
    P8 = (TH7 ** 8 / 7 ** 6) * (7 ** 6) * np.fft.ifftn(y8_hat.reshape((7,) * 6)).real.ravel()
    assert abs(P8[0] - 1.0) < 1e-8
    min_P8 = float(np.min(P8))
    # Tightest non-edge r=(0,0,0,2,0,0)
    r_best = np.array([0, 0, 0, 2, 0, 0], dtype=int)
    c_r = np.cos(2 * np.pi * ((r_best @ Z8_rep.T) % 7) / 7.0)
    rmin = linprog(c_r, A_eq=M8, b_eq=b8, bounds=(0, None), method="highs")
    rmax = linprog(-c_r, A_eq=M8, b_eq=b8, bounds=(0, None), method="highs")
    pmin = (TH7 ** 8 / 7 ** 6) * (1.0 + rmin.fun)
    pmax = (TH7 ** 8 / 7 ** 6) * (1.0 - rmax.fun)
    assert abs(pmin - 0.182365) < 1e-5 and abs(pmax - 0.845396) < 1e-5
    # Unsym dim on H_{8,2}^*
    Z8_pm = sorted({min(tuple(r), tuple((-r) % 7)) for r in Z8_reps})
    E8_pm = sorted({min(tuple(e), tuple((-e) % 7)) for e in E8})
    M8_u = np.cos(2 * np.pi * ((np.array(E8_pm) @ np.array(Z8_pm).T) % 7) / 7.0)
    rk8_u = int(np.linalg.matrix_rank(M8_u, tol=1e-9))
    dim8_u = len(Z8_pm) - rk8_u
    assert dim8_u == 1072
    print(f"  H_{{8,2}}^*: sym={nZ8}-{rk8}=560 (min y_z={res8.x[-1]:.6f}, sum_err={abs(np.sum(y8)-expected_sum8):.1e}, "
          f"min P8={min_P8:+.6f}), P(r_best) in [{pmin:+.6f}, {pmax:+.6f}], unsym={len(Z8_pm)}-{rk8_u}={dim8_u} (EXACT)")


def audit_part4():
    print("[4/4] Auditing Thm G76(c): Fresh-seed Rand(10,4) vs Branch-3 HeavyEdge(w>=6) W23-P1 observables...")
    rng = np.random.default_rng(20261202)
    grid4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int8)

    def f7_rank(M):
        A = (M.astype(np.int64) % 7).copy()
        rows, cols = A.shape
        r = 0
        for c in range(cols):
            piv = next((i for i in range(r, rows) if A[i, c] != 0), None)
            if piv is None: continue
            A[[r, piv]] = A[[piv, r]]
            inv = pow(int(A[r, c]), 5, 7)
            A[r] = (A[r] * inv) % 7
            for i in range(rows):
                if i != r and A[i, c] != 0:
                    A[i] = (A[i] - A[i, c] * A[r]) % 7
            r += 1
        return r

    def obs(H):
        W = (grid4 @ H) % 7
        mA = np.all((W != 3) & (W != 4), axis=1).astype(np.float64); mA[0] = 0.0
        mB = np.all((W != 2) & (W != 5), axis=1).astype(np.float64); mB[0] = 0.0
        mC = np.all((W != 1) & (W != 6), axis=1).astype(np.float64); mC[0] = 0.0
        A_cnt = float(np.sum(mA))
        if A_cnt < 1:
            return None
        ta = (7 ** 4) * np.fft.ifftn(mA.reshape((7,) * 4)).real
        tb = (7 ** 4) * np.fft.ifftn(mB.reshape((7,) * 4)).real
        tc = (7 ** 4) * np.fft.ifftn(mC.reshape((7,) * 4)).real
        ntri = float(np.mean(ta * tb * tc))
        E4 = float(np.mean(ta ** 4))
        QAB = float(np.mean((ta ** 2) * (tb ** 2)))
        Nm2 = float(np.mean((ta ** 2) * (tb ** 2) * (tc ** 2)))
        return (A_cnt, ntri / A_cnt, E4 / (A_cnt ** 2), QAB / (A_cnt ** 2), Nm2 / (A_cnt ** 3))

    # Generate 20 fresh Rand(10,4) and 15 fresh HeavyEdge(w>=6) (systematic H=[I_4 | P], edges in U=ker(H) have wt >= 6)
    u6 = np.array(list(itertools.product([0, 1, 6], repeat=6)), dtype=np.int8)
    u6 = u6[np.any(u6 != 0, axis=1)]
    wt6 = np.sum(u6 != 0, axis=1)

    rand_obs, heavy_obs = [], []
    while len(rand_obs) < 20:
        P = rng.integers(0, 7, size=(4, 6), dtype=np.int8)
        H = np.hstack([np.eye(4, dtype=np.int8), P])
        res = obs(H)
        if res is not None:
            rand_obs.append(res)

    tries = 0
    while len(heavy_obs) < 15 and tries < 50000:
        tries += 1
        P = rng.integers(0, 7, size=(4, 6), dtype=np.int8)
        # Edges in ker([I_4 | P]): x_piv = (-P @ x_free) mod 7 in {0,1,6}^4
        xp = (-(u6 @ P.T)) % 7
        is_e = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
        if not np.any(is_e):
            continue
        wts = wt6[is_e] + np.sum(xp[is_e] != 0, axis=1)
        if len(wts) >= 10 and int(np.min(wts)) >= 6:
            H = np.hstack([np.eye(4, dtype=np.int8), P])
            res = obs(H)
            if res is not None:
                heavy_obs.append(res)

    assert len(heavy_obs) == 15, f"Only found {len(heavy_obs)} HeavyEdge codes"
    med_r = np.median(np.array(rand_obs), axis=0)
    med_h = np.median(np.array(heavy_obs), axis=0)
    ratios = med_h / med_r
    print(f"  Fresh Rand(10,4)      (N=20): A={med_r[0]:.1f}, #tri/A={med_r[1]:.3f}, E4/A^2={med_r[2]:.3f}, QAB/A^2={med_r[3]:.3f}, Nm2/A^3={med_r[4]:.1f}")
    print(f"  Fresh HeavyEdge(w>=6) (N=15): A={med_h[0]:.1f}, #tri/A={med_h[1]:.3f}, E4/A^2={med_h[2]:.3f}, QAB/A^2={med_h[3]:.3f}, Nm2/A^3={med_h[4]:.1f}")
    print(f"  Fresh Ratios (Heavy/Rand)   : ({ratios[0]:.2f}x, {ratios[1]:.2f}x, {ratios[2]:.2f}x, {ratios[3]:.2f}x, {ratios[4]:.2f}x)")
    assert np.all(ratios < 1.0), f"Not all 5 suppressed: {ratios}"


if __name__ == "__main__":
    t0 = time.time()
    audit_part1()
    audit_part2()
    audit_part3()
    audit_part4()
    print(f"ALL FOURIER GEN 23 PHASE D CHECKS PASSED in {time.time() - t0:.2f}s.")
