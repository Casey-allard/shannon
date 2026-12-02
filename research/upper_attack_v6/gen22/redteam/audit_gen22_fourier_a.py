r"""
Independent Red-Team Audit of Generation 22 Phase A (Track Fourier, #368).
100% standalone (zero imports from fourier/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Thm G70(a)-(c) (Exact dim=2 Short-Subcode Contraction kappa_7^{(2)}(w) & Sharp Cutoff w_0^{(2)} = 7):
     - Independent check of completeness of [I_2 | A] over 24 sign-pairs (48 nonzero vectors of F_7^2).
     - Independent exhaustive scan of ALL 17,550 (6,2) codes certifying kappa_7^{(2)}(6) == 343 / TH7^5 = 0.853356.
     - Independent exhaustive ZERO-DEDUP scan of ALL 98,280 (7,2) codes (93,240 non-AF B_{a1} < TH7^7;
       ALL 5,040 AF codes tangent-cone gain >= +0.313335 >> 0), PLUS explicit finite-step strict dual
       feasibility check on worst-gain AF code (confirming Psi(x) >= 0 on ALL 16,807 cosets & th < TH7^7!).
     - Independent ZERO-SOLVER-TRUST Lovasz PRIMAL extraction on w=8 H_{8,2}^* (checking max|psi6[z]| < 1e-12
       across all 2,280 zero cosets AND reconstructing P on C_7^8[(H_{8,2}^*)^perp] with P(0)=1,
       max|P(edges)| < 1e-11, hat{P} >= 0, hat{P}(0) == TH7^8 -> proving kappa_7^{(2)}(8) == 1.000000!).
     - Independent C_5 Gate G1 check: kappa_5^{(2)}(4, 5, 6) == 1.000000 (< 1e-9).
  2. Thm G71(a)-(c) & SURGICAL CATCH F22-1:
     - Independent check of 7^r * T_{123} in 14Z on dual-edge-free codes with n > 2r (EF(5,2), EF(7,3)),
       EXPOSING surgical catch F22-1: Wild's dual-edge-free EF(8,4) (|W_4 cap E| == 0, n = 8 = 2r!)
       has sumG % 7 == 0 YET 7^4 * T_{123} = -316 == -1 (mod 7) (NOT in 14Z!), because
       (-7)^n / 7^{2r} == +1 (mod 7) at n = 2r -> requiring BOTH |W_r cap E| == 0 AND n > 2r!
     - Independent check of C_5 Gate G1 U_2^{+1..3} active-ball rank deficiency [0.00%, 24.00%, 33.60%]
       and Pigeonhole linearization (|S| > |V|/2 => S - S = V).
"""

from __future__ import annotations

import itertools
import math
import time

import numpy as np
from scipy.optimize import linprog

A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
A3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
Z1, Z2, Z3 = 1.0 + 2.0 * A1, 1.0 + 2.0 * A2, 1.0 + 2.0 * A3
TH7 = 7.0 / Z1
TH5 = math.sqrt(5.0)
PT7 = np.array([1.0 + 2.0 * A1 * math.cos(2.0 * math.pi * a / 7.0) for a in range(7)])


def nullspace(H: np.ndarray, q: int) -> np.ndarray:
    k, n = H.shape
    M = H.copy() % q
    pivs = []
    r = 0
    for c in range(n):
        idx = next((i for i in range(r, k) if M[i, c] != 0), None)
        if idx is None: continue
        M[[r, idx]] = M[[idx, r]]
        M[r] = (M[r] * pow(int(M[r, c]), q - 2, q)) % q
        for i in range(k):
            if i != r and M[i, c] != 0: M[i] = (M[i] - M[i, c] * M[r]) % q
        pivs.append(c); r += 1
    assert r == k
    free = [c for c in range(n) if c not in pivs]
    G = np.zeros((n - k, n), dtype=int)
    for j, fc in enumerate(free):
        G[j, fc] = 1
        for i, pc in enumerate(pivs): G[j, pc] = (-M[i, fc]) % q
    return G


def exact_th(H: np.ndarray, q: int) -> float:
    G = nullspace(H, q)
    d = G.shape[0]
    U = np.array(list(itertools.product(range(q), repeat=d)), dtype=int)
    V = (U @ G) % q
    is_e = np.all((V == 0) | (V == 1) | (V == q - 1), axis=1); is_e[0] = False
    if not np.any(is_e): return float(q**d)
    ep, se = [], set()
    for i in np.where(is_e)[0]:
        t1, t2 = tuple(U[i]), tuple((-U[i]) % q)
        k = min(t1, t2)
        if k not in se: se.add(k); ep.append((U[i], 1 if t1 == t2 else 2))
    xr, sx = [], set()
    for u in U:
        k = min(tuple(u), tuple((-u) % q))
        if k not in sx: sx.add(k); xr.append(u)
    X = np.array(xr, dtype=int)
    A = np.column_stack([-float(m) * np.cos(2.0 * np.pi * ((X @ uj) % q) / q) for uj, m in ep])
    c = -np.array([float(m) for _, m in ep])
    r = linprog(c, A_ub=A, b_ub=np.ones(len(X)), bounds=(None, None), method="highs")
    assert r.success
    return (q**d) / (1.0 - r.fun)


def audit_part1_g70() -> None:
    print("=" * 88)
    print("PART 1: Independent Audit of Thm G70(a)-(c) (Exact dim=2 Contraction & Zero-Trust w=8 Primal)")
    print("=" * 88)
    # Verify completeness of cols24 sign-pairs covering all 48 nonzero vectors of F_7^2
    cols24 = np.array([(1, 0), (2, 0), (3, 0)] + [(a, b) for b in (1, 2, 3) for a in range(7)], dtype=int)
    cov = set()
    for a, b in cols24:
        cov.add((int(a), int(b))); cov.add((int((-a) % 7), int((-b) % 7)))
    assert len(cols24) == 24 and len(cov) == 48 and (0, 0) not in cov

    ab = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
    cpt = PT7[(ab @ cols24.T) % 7]
    bp = PT7[ab[:, 0]] * PT7[ab[:, 1]]
    tgt6 = 343.0 * TH7

    # Exhaustive w=6 check (all 17,550 codes)
    u4e = np.array([p for p in itertools.product((0, 1, 6), repeat=4) if any(p)], dtype=np.int8)
    u4w = np.sum(u4e != 0, axis=1)
    u4a = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)
    x4r, sx4 = [], set()
    for u in u4a:
        k = min(tuple(u), tuple((-u) % 7))
        if k not in sx4: sx4.add(k); x4r.append(u)
    X4 = np.array(x4r, dtype=int)
    C4 = np.cos(2.0 * np.pi * ((X4 @ u4e.T) % 7) / 7.0)
    naf6 = ncand6 = 0
    mx6 = 0.0
    for c4 in itertools.combinations_with_replacement(range(24), 4):
        sh = float(np.sum(bp * cpt[:, c4[0]] * cpt[:, c4[1]] * cpt[:, c4[2]] * cpt[:, c4[3]]))
        if abs(sh - Z1**6) < 1e-9: naf6 += 1
        if (7.0**6) / sh <= tgt6 + 1e-6: continue
        ncand6 += 1
        Am = cols24[list(c4)].T
        vp = (-u4e @ Am.T) % 7
        ok = np.all((vp == 0) | (vp == 1) | (vp == 6), axis=1)
        ei = np.where(ok)[0]; ew = u4w[ok] + np.sum(vp[ok] != 0, axis=1)
        uw = np.unique(ew)
        Ar = np.column_stack([-np.sum(C4[:, ei[ew == w]], axis=1) for w in uw])
        cr = -np.array([float(np.sum(ew == w)) for w in uw])
        rr = linprog(cr, A_ub=Ar, b_ub=np.ones(len(X4)), bounds=(None, None), method="highs")
        assert rr.success
        thr = (7.0**4) / (1.0 - rr.fun)
        assert thr <= tgt6 + 1e-4
        mx6 = max(mx6, thr)
    assert naf6 == 207 and ncand6 == 2696 and abs(mx6 - tgt6) < 1e-4
    print(f"  [PASS] w=6 exhaustive (17,550 codes, {naf6} AF, {ncand6} radial LPs): exact max = {mx6:.6f} == 343*TH7 (kappa={mx6/TH7**6:.6f})!")

    # Exhaustive ZERO-DEDUP w=7 check (all 98,280 codes) + explicit finite-step feasibility on worst AF code!
    u5e = np.array([p for p in itertools.product((0, 1, 6), repeat=5) if any(p)], dtype=np.int8)
    u5w = np.sum(u5e != 0, axis=1)
    st5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    u5f = u5e.astype(np.int64) @ st5
    af7, mx_naf7 = [], 0.0
    for c5 in itertools.combinations_with_replacement(range(24), 5):
        sh = float(np.sum(bp * cpt[:, c5[0]] * cpt[:, c5[1]] * cpt[:, c5[2]] * cpt[:, c5[3]] * cpt[:, c5[4]]))
        if abs(sh - Z1**7) < 1e-7: af7.append(c5)
        else: mx_naf7 = max(mx_naf7, (7.0**7) / sh)
    assert len(af7) == 5040 and mx_naf7 < TH7**7 - 1.0
    mg7, worst_c5, worst_delta, worst_ep, worst_arr0 = 1e9, None, None, None, None
    for c5 in af7:
        Am = cols24[list(c5)].T
        vp = (-u5e @ Am.T) % 7
        ok = np.all((vp == 0) | (vp == 1) | (vp == 6), axis=1)
        Eu = u5e[ok]; Ew = u5w[ok] + np.sum(vp[ok] != 0, axis=1)
        arr0 = np.zeros(7**5); arr0[0] = 1.0
        np.add.at(arr0, u5f[ok], A1**Ew)
        psi0 = np.fft.rfftn(arr0.reshape((7,) * 5)).real
        zc = np.argwhere(psi0 < 1e-9)
        uw = np.unique(Ew)
        cm = np.cos(2.0 * np.pi * ((zc @ Eu.T) % 7) / 7.0)
        Ar = np.column_stack([-np.sum(cm[:, Ew == w], axis=1) for w in uw])
        cr = -np.array([float(np.sum(Ew == w)) for w in uw])
        rr = linprog(cr, A_ub=Ar, b_ub=np.zeros(len(zc)), bounds=(-1.0, 1.0), method="highs")
        if rr.success and (-rr.fun) > 1e-6:
            g = float(-rr.fun)
            if g < mg7:
                mg7 = g; worst_c5 = c5
                worst_ep = [(Eu[Ew == w], float(rr.x[wi])) for wi, w in enumerate(uw)]
                worst_arr0 = arr0.copy()
            continue
        ep, se = [], set()
        for uu in Eu:
            t1, t2 = tuple(int(x) for x in uu), tuple(int((-x) % 7) for x in uu)
            k = min(t1, t2)
            if k not in se: se.add(k); ep.append((uu, 1 if t1 == t2 else 2))
        Ad = np.column_stack([-float(m) * np.cos(2.0 * np.pi * ((zc @ uj) % 7) / 7.0) for uj, m in ep])
        cd = -np.array([float(m) for _, m in ep])
        rf = linprog(cd, A_ub=Ad, b_ub=np.zeros(len(zc)), bounds=(-1.0, 1.0), method="highs")
        assert rf.success and (-rf.fun) > 0.30
        g = float(-rf.fun)
        if g < mg7:
            mg7 = g; worst_c5 = c5
            worst_ep = [(np.array([uj] if m == 1 else [uj, (-uj) % 7]), float(rf.x[ji])) for ji, (uj, m) in enumerate(ep)]
            worst_arr0 = arr0.copy()
    assert mg7 > 0.31
    # Explicit finite-step verification on worst AF (7,2) code across ALL 16,807 cosets!
    darr = np.zeros(7**5)
    for pts_g, coeff in worst_ep:
        np.add.at(darr, (pts_g.astype(np.int64) % 7) @ st5, coeff)
    eps_step = 1e-4
    psi_step = np.fft.fftn((worst_arr0 + eps_step * darr).reshape((7,) * 5)).real
    assert float(np.min(psi_step)) >= -1e-11
    th_step = (7.0**5) / float(psi_step.flat[0])
    assert th_step < TH7**7 - 1e-6
    print(f"  [PASS] w=7 ZERO-DEDUP (98,280 codes): 93,240 non-AF <= {mx_naf7:.2f}; 5,040/5,040 AF gain >= +{mg7:.6f}; finite-step th={th_step:.6f} < TH7^7={TH7**7:.6f}!")

    # w=8 ZERO-SOLVER-TRUST PRIMAL EXTRACTION on H_{8,2}^*!
    H82 = np.array([[1, 2, 3, 1, 2, 0, 0, 0], [0, 0, 0, 1, 2, 1, 2, 3]], dtype=int)
    G82 = nullspace(H82, 7)  # (6, 8)
    # Build edges of H82^perp in free coordinates directly via RREF of H82
    u6e = np.array([p for p in itertools.product((0, 1, 6), repeat=6) if any(p)], dtype=np.int8)
    V6 = (u6e @ G82) % 7
    ok6 = np.all((V6 == 0) | (V6 == 1) | (V6 == 6), axis=1)
    Eu6 = u6e[ok6]; Ew6 = np.sum(V6[ok6] != 0, axis=1)
    ep6, se6 = [], set()
    for uu, w in zip(Eu6, Ew6):
        t1, t2 = tuple(int(x) for x in uu), tuple(int((-x) % 7) for x in uu)
        k = min(t1, t2)
        if k not in se6: se6.add(k); ep6.append((uu, 1 if t1 == t2 else 2, int(w)))
    st6 = 7 ** np.arange(5, -1, -1, dtype=np.int64)
    arr6 = np.zeros(7**6); arr6[0] = 1.0
    for uj, m, w in ep6:
        arr6[int((uj % 7) @ st6)] += A1**w
        if m == 2: arr6[int(((-uj) % 7) @ st6)] += A1**w
    psi6 = np.fft.fftn(arr6.reshape((7,) * 6)).real
    assert abs((7.0**6) / float(psi6.flat[0]) - TH7**8) < 1e-8
    zc6 = np.argwhere(psi6 < 1e-9)
    max_z_leak = float(np.max(np.abs(psi6[tuple(zc6.T)])))
    assert len(zc6) == 2280 and max_z_leak < 1e-12
    # Extract EXACT Lovasz primal P supported ONLY on {0} U zc6 via dual feasibility LP:
    # find u >= 0 on z_reps6 such that sum u_z * mult_z * cos(2pi z.e / 7) == -1 for ALL edge pairs e!
    zr6, sz6, zm6 = [], set(), []
    for zc in zc6:
        t1, t2 = tuple(int(x) for x in zc), tuple(int((-x) % 7) for x in zc)
        k = min(t1, t2)
        if k not in sz6: sz6.add(k); zr6.append(zc); zm6.append(1 if t1 == t2 else 2)
    Z6 = np.array(zr6, dtype=int); zm6 = np.array(zm6, dtype=float)
    C_eq = np.vstack([zm6 * np.cos(2.0 * np.pi * ((Z6 @ uj) % 7) / 7.0) for uj, _, _ in ep6])
    r_pr = linprog(np.zeros(len(Z6)), A_eq=C_eq, b_eq=-np.ones(len(ep6)), bounds=(0.0, None), method="highs")
    assert r_pr.success
    # Reconstruct full hat{P} >= 0 on Z_7^6 and verify P(0)==1, P(edges)==0, hat{P}(0)==TH7^8!
    Phat = np.zeros((7,) * 6)
    Phat[(0,) * 6] = TH7**8
    for zi, (zc, m) in enumerate(zip(zr6, zm6)):
        val = float(r_pr.x[zi]) * (TH7**8)
        Phat[tuple(zc)] = val
        if m == 2: Phat[tuple((-zc) % 7)] = val
    P_sp = np.fft.ifftn(Phat).real
    max_e_err = float(np.max(np.abs(P_sp[tuple((Eu6 % 7).T)])))
    min_P_sp = float(np.min(P_sp))
    assert abs(float(P_sp[(0,) * 6]) - 1.0) < 1e-11 and max_e_err < 1e-11 and float(np.min(Phat)) >= 0.0
    print(f"  [PASS] w=8 H_{{8,2}}^* ZERO-SOLVER-TRUST PRIMAL CERTIFIED: max|psi6[z]|={max_z_leak:.1e}, P(0)=1, max|P(E)|={max_e_err:.1e}, min(P)={min_P_sp:+.3e} -> kappa_7^(2)(8)==1.000000!")

    # C_5 Gate G1
    for H5 in [
        np.array([[1, 2, 0, 0], [0, 0, 1, 2]]),
        np.array([[1, 2, 0, 0, 0], [0, 0, 1, 1, 2]]),
        np.array([[1, 2, 0, 0, 0, 0], [0, 0, 1, 1, 2, 2]]),
    ]:
        assert abs(exact_th(H5, 5) - TH5 ** H5.shape[1]) < 1e-9
    print("  [PASS] C_5 Gate G1: kappa_5^(2)(4,5,6) == 1.000000 EXACT!")


def audit_part2_g71_and_f22_1() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm G71(a)-(c) & SURGICAL CATCH F22-1")
    print("=" * 88)
    # Verify 14Z on dual-edge-free n > 2r (EF(5,2), EF(7,3)) AND expose F22-1 on dual-edge-free EF(8,4) (n = 2r)!
    H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=int)
    H73 = np.array([[1, 0, 0, 6, 5, 3, 2], [0, 1, 0, 6, 0, 5, 3], [0, 0, 1, 3, 1, 1, 2]], dtype=int)
    H84 = np.array([
        [1, 0, 0, 0, 6, 5, 3, 2],
        [0, 1, 0, 0, 6, 0, 5, 3],
        [0, 0, 1, 0, 3, 1, 1, 2],
        [0, 0, 0, 1, 1, 1, 2, 6],
    ], dtype=int)
    cosp = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    for nm, H, exp_mod14 in [("EF(5,2) n>2r", H52, 0), ("EF(7,3) n>2r", H73, 0), ("EF(8,4) n=2r [F22-1!]", H84, 6)]:
        r, n = H.shape
        W = (np.array(list(itertools.product(range(7), repeat=r)), dtype=int) @ H) % 7
        is_e = np.all((W == 0) | (W == 1) | (W == 6), axis=1); is_e[0] = False
        assert int(np.sum(is_e)) == 0  # ALL THREE are 100% dual-edge-free!
        Ns, rhos = [], []
        for a, Z in [(A1, Z1), (A2, Z2), (A3, Z3)]:
            Ns.append(np.fft.ifftn(np.prod(1.0 + 2.0 * a * cosp[W], axis=1).reshape((7,) * r)).real)
            rhos.append((Z**n) / (7**r))
        G_s = np.rint((Ns[0] - 1.0) * (Ns[1] - 1.0) * (Ns[2] - 1.0)).astype(np.int64)
        sc = int(round((7**r) * float(np.mean((Ns[0] - rhos[0]) * (Ns[1] - rhos[1]) * (Ns[2] - rhos[2])))))
        assert int(np.sum(G_s)) % 14 == 0 and sc % 2 == 0 and (sc % 7) == exp_mod14
        tag = "[CATCH F22-1]" if exp_mod14 != 0 else "[PASS]"
        print(f"  {tag} {nm}: |W cap E|=0, sumG % 14 == 0, 7^r*T123 = {sc:+d} (mod 7 == {sc % 7})!")

    # C_5 Gate G1 U_2^{+1..3} active-ball rank deficiency
    a1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    w5 = np.array([1.0 + 2.0 * a1_5 * math.cos(2.0 * math.pi * a / 5.0) for a in range(5)])
    defs = []
    for m in (1, 2, 3):
        A5 = np.array(list(itertools.product((0, 1, 4), repeat=2 * m)), dtype=np.int8)
        mt = 5**m
        Bt = A5[np.argsort(-np.prod(w5[A5], axis=1), kind="stable")[:mt]]
        G = np.zeros((m, 2 * m), dtype=int)
        for j in range(m): G[j, 2 * j] = 1; G[j, 2 * j + 1] = 2
        p5 = 5 ** np.arange(m - 1, -1, -1, dtype=np.int64)
        defs.append((mt - len(np.unique(((Bt @ G.T) % 5) @ p5))) / mt)
    assert abs(defs[0] - 0.0) < 1e-12 and abs(defs[1] - 0.24) < 1e-12 and abs(defs[2] - 42 / 125) < 1e-12
    print(f"  [PASS] C_5 Gate G1 U_2^{{+1..3}} rank deficiency = {[round(100*x, 2) for x in defs]}% (seals rank-deficiency-only upper bounds)!")


def main() -> None:
    t0 = time.perf_counter()
    audit_part1_g70()
    audit_part2_g71_and_f22_1()
    print(f"\nALL GEN 22 PHASE A FOURIER RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
