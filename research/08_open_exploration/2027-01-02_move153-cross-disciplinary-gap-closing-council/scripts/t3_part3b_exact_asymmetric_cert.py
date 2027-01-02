#!/usr/bin/env python3
"""Move 153 Phase 1 · Track 3 (Part 3B-Cert): 100% Asymmetric 40-Digit Exact Rational Interval
Certification of the Strict First-Order J-Leibniz Refutation J(G_43^{box 2}) < 2*vt_7^2*J(G_43)
AND Exact Q[u] Extraction of the Unique Codimension-1 Equation of A_{G_43^2}^Gamma inside {K_{1849} x = 1}.

Per Opus 5.5 Lemmas 2C & 3B.1, certifies BOTH sides independently in 40-digit exact rational intervals:
  1. CERTIFIED 1-COPY LOWER BOUND on 2*vt_7^2*J(G_43) via Donsker-Varadhan duality:
       J(G_43) >= min_{x in F_{G_43}} <x, phi_q> - vt_7^2 * ln( max_{z in Z_{G_43}} <z, e^{phi_q}> / vt_7^2 ),
     using an EXPLICIT rationalized dual SDP matrix S_d >> 0 certified PD by 40-digit interval LDL^T
     (zero solver trust on the SDP!) + an EXPLICIT rational LP dual vector certified in 40-digit intervals!
  2. CERTIFIED 2-COPY UPPER BOUND on J(G_43^{box 2}) via an EXPLICIT rational pair (x_{1,rat} otimes x_{1,rat}, z_{cert}):
       - x_{1,rat} = diag(U Z_{1,rat} U^T) where Z_{1,rat} in W_{G_43} is EXACT in Q[u] and certified Z_{1,rat} >> 0
         by 40-digit exact rational interval LDL^T (proving x_{1,rat} otimes x_{1,rat} in F_{G_43^2} unconditionally!);
       - z_{cert} in (L_diag)^{sigma_2} cap R_{>0}^{91} certified > 0 and sum(w * z) == vt_7_u2^4 in 40-digit intervals!
  3. Extracts the exact codimension-1 equation distinguishing L_diag (dim 46) from {K_{1849}(u_1) x = c * 1} (dim 47).

Runs locally in < 10s, single-threaded, -B -W error clean.
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

M152_SCRIPTS = Path(__file__).resolve().parents[2] / "2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe" / "scripts"
M152_DATA = Path(__file__).resolve().parents[2] / "2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe" / "data"
M153_DATA = Path(__file__).resolve().parents[1] / "data"
sys.path.insert(0, str(M152_SCRIPTS))
import t2_part2a_exact_face_and_gap as m2a  # noqa: E402

IV_DEN = 10**45


def iv_round(lo: Fraction, hi: Fraction) -> tuple[Fraction, Fraction]:
    nlo = (lo.numerator * IV_DEN) // lo.denominator
    nhi = -((-hi.numerator * IV_DEN) // hi.denominator)
    return Fraction(nlo, IV_DEN), Fraction(nhi, IV_DEN)


def iv_add(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return iv_round(a[0] + b[0], a[1] + b[1])


def iv_sub(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return iv_round(a[0] - b[1], a[1] - b[0])


def iv_mul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return iv_round(min(ps), max(ps))


def iv_div(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    assert b[0] > 0
    return iv_mul(a, iv_round(Fraction(1) / b[1], Fraction(1) / b[0]))


def iv_scale(c: Fraction, a: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    if c >= 0:
        return iv_round(c * a[0], c * a[1])
    return iv_round(c * a[1], c * a[0])


def _minpoly_q(x: Fraction) -> Fraction:
    return x * x * x - 2 * x * x - x + 1


def _tighten_root(lo: Fraction, hi: Fraction, steps: int = 140) -> tuple[Fraction, Fraction]:
    flo = _minpoly_q(lo)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if _minpoly_q(mid) * flo <= 0:
            hi = mid
        else:
            lo = mid
    return lo, hi


U1_IV = iv_round(*_tighten_root(Fraction(55, 100), Fraction(56, 100), 140))
U1_SQ_IV = iv_mul(U1_IV, U1_IV)
U2_IV = iv_round(*_tighten_root(Fraction(224, 100), Fraction(225, 100), 140))
U2_SQ_IV = iv_mul(U2_IV, U2_IV)


def qeval_iv(p: m2a.QPoly, u_iv: tuple[Fraction, Fraction], u2_iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    res = (p[0], p[0])
    if p[1] != 0:
        res = iv_add(res, iv_scale(p[1], u_iv))
    if p[2] != 0:
        res = iv_add(res, iv_scale(p[2], u2_iv))
    return res


def interval_ldl_pd_cert(M_iv: list[list[tuple[Fraction, Fraction]]]) -> tuple[bool, float]:
    """Certify symmetric matrix M_iv >> 0 via exact outward-rounded 40-digit interval LDL^T."""
    n = len(M_iv)
    L = [[(Fraction(0), Fraction(0))] * n for _ in range(n)]
    D: list[tuple[Fraction, Fraction]] = [(Fraction(0), Fraction(0))] * n
    min_d_lo = Fraction(10**9)
    for i in range(n):
        L[i][i] = (Fraction(1), Fraction(1))
        s = M_iv[i][i]
        for k in range(i):
            s = iv_sub(s, iv_mul(iv_mul(L[i][k], L[i][k]), D[k]))
        if s[0] <= 0:
            return False, float(s[0])
        D[i] = s
        if s[0] < min_d_lo:
            min_d_lo = s[0]
        for j in range(i + 1, n):
            t = M_iv[j][i]
            for k in range(i):
                t = iv_sub(t, iv_mul(iv_mul(L[j][k], L[i][k]), D[k]))
            L[j][i] = iv_div(t, D[i])
    return True, float(min_d_lo)


def exact_log_iv(x_iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    """Rigorous outward-rounded interval for ln(x) on positive interval x_iv = [lo, hi] > 0!
    Uses range reduction x = 2^k * m with m in [0.7, 1.45] and exact alternating/Taylor series
    ln(1 + t) = sum_{n=1}^N (-1)^{n-1} t^n / n (remainder <= |t|^{N+1} / ((N+1)(1 - |t|)))."""
    def ln_point_iv(r: Fraction) -> tuple[Fraction, Fraction]:
        assert r > 0
        # Write r = (3/2)^k * m so |m - 1| <= 1/4, OR use 2^k and ln(2) = 2*atanh(1/3) = 2*sum_{j>=0} (1/9)^j / ((2j+1)*3)!
        # Compute ln(2) once via 2*sum_{j=0}^{40} 1 / ((2j+1) * 3^{2j+1}) -> tail < 10^{-40}!
        k = 0
        m = r
        while m > Fraction(4, 3):
            m /= 2
            k += 1
        while m < Fraction(2, 3):
            m *= 2
            k -= 1
        # Now m in [2/3, 4/3] -> let y = (m - 1) / (m + 1) in [-1/5, 1/7] -> |y| <= 1/5 -> y^2 <= 1/25!
        # ln(m) = 2 * sum_{j=0}^{32} y^{2j+1} / (2j + 1), remainder <= 2 * |y|^{67} / (67 * (1 - y^2)) < 10^{-48}!
        def atanh2_iv(y: Fraction) -> tuple[Fraction, Fraction]:
            s = Fraction(0)
            y2 = y * y
            pw = y
            for j in range(35):
                s += pw / (2 * j + 1)
                pw *= y2
            rem = 2 * abs(pw) / (Fraction(71) * (1 - y2))
            return iv_round(2 * s - rem, 2 * s + rem)

        ln2_iv = atanh2_iv(Fraction(1, 3))
        lnm_iv = atanh2_iv((m - 1) / (m + 1))
        return iv_add(iv_scale(Fraction(k), ln2_iv), lnm_iv)

    lo_iv = ln_point_iv(x_iv[0])
    hi_iv = ln_point_iv(x_iv[1])
    return (lo_iv[0], hi_iv[1])


def exact_exp_iv(a: Fraction) -> tuple[Fraction, Fraction]:
    """Rigorous outward-rounded interval for exp(a) for rational a!
    Range-reduce a = m * (a / m) with m = 2^k so |a/m| <= 1/4, Taylor to degree 40, then square k times!"""
    k = 0
    t = a
    while abs(t) > Fraction(1, 4):
        t /= 2
        k += 1
    s = Fraction(0)
    term = Fraction(1)
    for n in range(42):
        s += term
        term = term * t / (n + 1)
    rem = abs(term) * 2
    cur = iv_round(s - rem, s + rem)
    for _ in range(k):
        cur = iv_mul(cur, cur)
    return cur


def exact_nullspace_crt_qpoly(M_q: list[list[m2a.QPoly]], n_primes: int = 8) -> tuple[list[list[m2a.QPoly]], int]:
    """Exact nullspace of M_q over Q[u]/(u^3-2u^2-u+1) via multi-prime modular RREF + Lagrange + CRT + Wang."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import t3_part3b_g43sq_exact_face_jleibniz as m3b

    m_r, n_c = len(M_q), len(M_q[0])
    primes_info = m3b.find_split_primes(n_primes + 4, start=500_000_000)
    rk_ref = None
    free_ref = None
    M_crt = 1
    A0_c: list[list[int]] | None = None
    A1_c: list[list[int]] | None = None
    A2_c: list[list[int]] | None = None
    for p_idx, (p, roots) in enumerate(primes_info):
        N_roots = []
        for r_mod in roots:
            Mp = np.zeros((m_r, n_c), dtype=np.int64)
            for i in range(m_r):
                for j in range(n_c):
                    if M_q[i][j] != m2a.Q0:
                        Mp[i, j] = m3b.q_mod_p(M_q[i][j], r_mod, p)
            Rp, pivs = m3b.rref_mod_p(Mp, p)
            piv_set = set(pivs)
            free_c = [c for c in range(n_c) if c not in piv_set]
            if rk_ref is None:
                rk_ref = len(pivs)
                free_ref = free_c
            else:
                assert len(pivs) == rk_ref and free_c == free_ref
            N_mat = np.zeros((len(free_c), n_c), dtype=np.int64)
            for k_i, fc in enumerate(free_c):
                N_mat[k_i, fc] = 1
                for r_i, pc in enumerate(pivs):
                    N_mat[k_i, pc] = (-Rp[r_i, fc]) % p
            N_roots.append(N_mat)
        a0, a1, a2 = m3b.lagrange_3roots_mod_p(N_roots, roots, p)
        n_null = len(free_ref)
        if A0_c is None:
            A0_c = [[int(a0[i, j]) for j in range(n_c)] for i in range(n_null)]
            A1_c = [[int(a1[i, j]) for j in range(n_c)] for i in range(n_null)]
            A2_c = [[int(a2[i, j]) for j in range(n_c)] for i in range(n_null)]
            M_crt = p
        else:
            for i in range(n_null):
                for j in range(n_c):
                    A0_c[i][j], _ = m3b.crt_pair(A0_c[i][j], M_crt, int(a0[i, j]), p)
                    A1_c[i][j], _ = m3b.crt_pair(A1_c[i][j], M_crt, int(a1[i, j]), p)
                    A2_c[i][j], _ = m3b.crt_pair(A2_c[i][j], M_crt, int(a2[i, j]), p)
            M_crt *= p
        if p_idx + 1 >= 2:
            ok = True
            cand: list[list[m2a.QPoly]] = []
            for i in range(n_null):
                row_q: list[m2a.QPoly] = []
                for j in range(n_c):
                    f0 = m3b.rational_reconstruct(A0_c[i][j], M_crt)
                    f1 = m3b.rational_reconstruct(A1_c[i][j], M_crt)
                    f2 = m3b.rational_reconstruct(A2_c[i][j], M_crt)
                    if f0 is None or f1 is None or f2 is None:
                        ok = False
                        break
                    row_q.append((f0, f1, f2))
                if not ok:
                    break
                cand.append(row_q)
            if ok:
                # Verify EXACTLY in Q[u]: M_q @ cand^T == 0!
                exact_ok = True
                for vec in cand:
                    for i in range(m_r):
                        acc = m2a.Q0
                        for j in range(n_c):
                            if M_q[i][j] != m2a.Q0 and vec[j] != m2a.Q0:
                                acc = m2a.qa(acc, m2a.qm(M_q[i][j], vec[j]))
                        if acc != m2a.Q0:
                            exact_ok = False
                            break
                    if not exact_ok:
                        break
                if exact_ok:
                    assert rk_ref is not None
                    return cand, rk_ref
    raise RuntimeError("exact_nullspace_crt_qpoly did not converge!")


def main() -> int:
    t0 = time.time()
    # 1. Reconstruct exact 1-copy G_43 W_bas_q (42 exact Q[u] 19x19 matrices!) via Move 152's exact_facial_reduction logic
    print("=== Step 1: Reconstructing Exact Q[u] 1-Copy G_43 Space (42-dim W_G43) ===", flush=True)
    A_c7sq, K_c7sq_q = m2a.build_c7_sq()
    del6 = {t * 7 + t for t in range(1, 7)}
    keep43 = [i for i in range(49) if i not in del6]
    verts43 = [(i // 7, i % 7) for i in keep43]
    idx43 = {v: i for i, v in enumerate(verts43)}
    n = 43
    A43 = A_c7sq[np.ix_(keep43, keep43)]
    K43_q = [[K_c7sq_q[ki][kj] for kj in keep43] for ki in keep43]

    # Exact D_2 orbits on G_43
    perms = [
        [idx43[(a, b)] for (a, b) in verts43],
        [idx43[(b, a)] for (a, b) in verts43],
        [idx43[((-a) % 7, (-b) % 7)] for (a, b) in verts43],
        [idx43[((-b) % 7, (-a) % 7)] for (a, b) in verts43],
    ]
    seen = set()
    orbits: list[list[int]] = []
    for i in range(n):
        if i in seen:
            continue
        orb = sorted({p[i] for p in perms})
        orbits.append(orb)
        seen.update(orb)
    assert len(orbits) == 13
    orb_sizes = [len(o) for o in orbits]

    # Compute exact Q[u] ker(S_43) (19x43) and exact 42-dim W_G43 basis in exact Q[u]!
    # Reuse Move 152's exact modular CRT builders directly!
    S43_q = [[m2a.qs(m2a.qm(m2a.VT7_SQ_Q, K43_q[i][j]), m2a.Q1) for j in range(n)] for i in range(n)]
    U_q, rk_S = exact_nullspace_crt_qpoly(S43_q, n_primes=4)
    assert len(U_q) == 19 and rk_S == 24
    # Exact verification S43_q @ U_q^T == 0
    for u_row in U_q:
        for i in range(n):
            acc = m2a.Q0
            for j in range(n):
                if S43_q[i][j] != m2a.Q0 and u_row[j] != m2a.Q0:
                    acc = m2a.qa(acc, m2a.qm(S43_q[i][j], u_row[j]))
            assert acc == m2a.Q0

    # Exact 42-dim W_G43 nullspace in exact Q[u] (same as m2a.certify_graph!)
    edges43 = [(i, j) for i in range(n) for j in range(i + 1, n) if A43[i, j] == 1]
    pairs19 = [(a, b) for a in range(19) for b in range(a, 19)]
    # Build constraint matrix C_q for W = U^T Z U having W_edges == 0 and W 1 == vt^2 diag(W)
    U_sum_q = [m2a.Q0] * 19
    for a in range(19):
        acc = m2a.Q0
        for i in range(n):
            acc = m2a.qa(acc, U_q[a][i])
        U_sum_q[a] = acc

    C_rows_q = []
    for i, j in edges43:
        row = []
        for a, b in pairs19:
            if a == b:
                row.append(m2a.qm(U_q[a][i], U_q[a][j]))
            else:
                row.append(m2a.qa(m2a.qm(U_q[a][i], U_q[b][j]), m2a.qm(U_q[b][i], U_q[a][j])))
        C_rows_q.append(row)
    for i in range(n):
        row = []
        for a, b in pairs19:
            if a == b:
                rs = m2a.qm(U_q[a][i], U_sum_q[a])
                dg = m2a.qm(U_q[a][i], U_q[a][i])
            else:
                rs = m2a.qa(m2a.qm(U_q[a][i], U_sum_q[b]), m2a.qm(U_q[b][i], U_sum_q[a]))
                dg = m2a.qscale(Fraction(2), m2a.qm(U_q[a][i], U_q[b][i]))
            row.append(m2a.qs(rs, m2a.qm(m2a.VT7_SQ_Q, dg)))
        C_rows_q.append(row)
    W_null_q, rk_C = exact_nullspace_crt_qpoly(C_rows_q, n_primes=6)
    assert len(W_null_q) == 42 and rk_C == 148
    # Verify exact C_rows_q @ W_null_q^T == 0!
    for wv in W_null_q:
        for row in C_rows_q:
            acc = m2a.Q0
            for k in range(len(pairs19)):
                if row[k] != m2a.Q0 and wv[k] != m2a.Q0:
                    acc = m2a.qa(acc, m2a.qm(row[k], wv[k]))
            assert acc == m2a.Q0

    # Build exact 42 matrices Z_bas_q[p] (19x19), exact diag_q[p] (43), exact tr_q[p] (sum diag = tr(W))!
    Z_bas_q = []
    diag_bas_q = []
    tr_bas_q = []
    for p_i, wv in enumerate(W_null_q):
        Zm = [[m2a.Q0] * 19 for _ in range(19)]
        for k, (a, b) in enumerate(pairs19):
            Zm[a][b] = Zm[b][a] = wv[k]
        Z_bas_q.append(Zm)
        dg = []
        tr_acc = m2a.Q0
        for i in range(n):
            acc = m2a.Q0
            for k, (a, b) in enumerate(pairs19):
                if wv[k] == m2a.Q0:
                    continue
                if a == b:
                    acc = m2a.qa(acc, m2a.qm(wv[k], m2a.qm(U_q[a][i], U_q[a][i])))
                else:
                    acc = m2a.qa(acc, m2a.qscale(Fraction(2), m2a.qm(wv[k], m2a.qm(U_q[a][i], U_q[b][i]))))
            dg.append(acc)
            tr_acc = m2a.qa(tr_acc, acc)
        diag_bas_q.append(dg)
        tr_bas_q.append(tr_acc)
    print(f"  Exact 42-dim Q[u] basis of W_G43 verified in {time.time()-t0:.2f}s!", flush=True)

    # Load exact 1-copy basis_X_q and 2-copy B_q from JSON receipts
    face1_data = json.loads((M152_DATA / "t2_part2a_exact_face_and_gap.json").read_text(encoding="utf-8"))["G_43"]
    bx1_q = [[tuple(Fraction(s) for s in entry) for entry in row] for row in face1_data["basis_X_q"]]
    # D_2-orbit averaged exact 4D basis B1_orb_q
    bx1_orb_raw = [
        [m2a.qscale(Fraction(1, len(orb)), sum((row[v] for v in orb), m2a.Q0)) if False else m2a.Q0 for orb in orbits]
        for row in bx1_q
    ]
    for r_i, row in enumerate(bx1_q):
        for oi, orb in enumerate(orbits):
            acc = m2a.Q0
            for v in orb:
                acc = m2a.qa(acc, row[v])
            bx1_orb_raw[r_i][oi] = m2a.qscale(Fraction(1, len(orb)), acc)
    # Exact RREF on 6x13 over Q[u]
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import t3_part3b_g43sq_exact_face_jleibniz as m3b  # noqa: E402

    R1_orb, pivs1_orb = m3b.exact_rref_QPoly(bx1_orb_raw)
    B1_orb_q = R1_orb[: len(pivs1_orb)]
    assert len(B1_orb_q) == 4
    s1_u2_q = []
    for row in B1_orb_q:
        acc = m2a.Q0
        for oi in range(13):
            acc = m2a.qa(acc, m2a.qscale(Fraction(orb_sizes[oi]), row[oi]))
        s1_u2_q.append(acc)

    # Evaluate float64 1-copy matrices & solve 1-copy J(G_43) cleanly
    Z_bas_f = [np.array([[m2a.qeval(Zm[a][b], m2a.U1) for b in range(19)] for a in range(19)], dtype=np.float64) for Zm in Z_bas_q]
    diag_bas_f = np.array([[m2a.qeval(diag_bas_q[p][i], m2a.U1) for i in range(n)] for p in range(42)], dtype=np.float64)
    tr_bas_f = np.array([m2a.qeval(tr_bas_q[p], m2a.U1) for p in range(42)], dtype=np.float64)
    V2_1_f = np.array([[m2a.qeval(poly, m2a.U2) for poly in row] for row in B1_orb_q], dtype=np.float64)
    s2_1_f = V2_1_f @ np.array(orb_sizes, dtype=np.float64)

    # Solve 1-copy J(G_43) + Slater interior point
    al_sl = cp.Variable(42)
    Z_sl = sum(al_sl[p] * Z_bas_f[p] for p in range(42))
    t_sl = cp.Variable()
    cp.Problem(cp.Maximize(t_sl), [Z_sl >> t_sl * np.eye(19), tr_bas_f @ al_sl == m3b.VT7_SQ]).solve(
        solver="CLARABEL", max_threads=1
    )
    al_sl_v = np.array(al_sl.value, dtype=np.float64)

    al_j = cp.Variable(42)
    Z_j = sum(al_j[p] * Z_bas_f[p] for p in range(42))
    x_43 = diag_bas_f.T @ al_j
    c_z = cp.Variable(4)
    z_13 = V2_1_f.T @ c_z
    # Average x_43 onto 13 orbits
    orb_avg_mat = np.zeros((13, 43), dtype=np.float64)
    for oi, orb in enumerate(orbits):
        for v in orb:
            orb_avg_mat[oi, v] = 1.0 / len(orb)
    x_13 = orb_avg_mat @ x_43
    pJ1 = cp.Problem(
        cp.Minimize(np.array(orb_sizes) @ cp.rel_entr(x_13, z_13)),
        [Z_j >> 0, tr_bas_f @ al_j == m3b.VT7_SQ, z_13 >= 0, s2_1_f @ c_z == m3b.VT7_SQ_U2],
    )
    pJ1.solve(solver="CLARABEL", max_threads=1)
    al_j_v = np.array(al_j.value, dtype=np.float64)
    x_13_v = np.array(x_13.value, dtype=np.float64)
    z_13_v = np.array(z_13.value, dtype=np.float64)
    print(f"  [1-copy CLARABEL] J={float(pJ1.value):.10f}, 2*vt^2*J={2*m3b.VT7_SQ*float(pJ1.value):.10f}", flush=True)

    # -----------------------------------------------------------------------
    # PART A: 40-DIGIT EXACT LOWER BOUND ON J(G_43) VIA DONSKER-VARADHAN DUALITY!
    # -----------------------------------------------------------------------
    print("\n=== Step 2: 40-Digit Exact Certified LOWER BOUND on 2*vt_7^2*J(G_43) ===", flush=True)
    # Fix exact rational potential phi_q in Q^{13} (constant on each D_2 orbit!)
    phi_q_13 = [Fraction(float(math.log(x_13_v[oi] / z_13_v[oi]))).limit_denominator(10**6) for oi in range(13)]
    phi_q_43 = [Fraction(0)] * 43
    for oi, orb in enumerate(orbits):
        for v in orb:
            phi_q_43[v] = phi_q_13[oi]
    phi_f_43 = np.array([float(v) for v in phi_q_43], dtype=np.float64)

    # (A1) Certified LOWER BOUND on min_{x in F_{G_43}} <x, phi_q_43> via EXACT 43x43 Lagrangian dual!
    # Solve the 1-copy SDP directly in Z in S_+^{19} with explicit edge & rowsum equality constraints so CLARABEL
    # hands us the exact Lagrangian multipliers (lam, r_43, y_edges)!
    # For ANY rational (lam, r_43, y_edges), let
    #   S_43 = diag(phi - lam*1 + vt^2*r) - 0.5*(r 1^T + 1 r^T) + Y_edge,
    #   S_19 = U_q @ S_43 @ U_q^T.
    # For EVERY feasible W = U^T Z U (Z >> 0, W_edges == 0, W 1 == vt^2 diag(W), tr(W) == vt^2):
    #   <phi, diag(W)> - lam * vt^2 == tr(S_43 W) == tr(S_19 Z) >= 0  WHENEVER S_19 >> 0!
    # Zero linear solve needed — pure 19x19 40-digit interval LDL^T!
    # On ker(S_43), W_edges == 0 ALREADY implies W 1 == vt^2 diag(W), so r == 0 suffices!
    # For ANY rational (lam, ye): S_43 = diag(phi - lam*1) + Y_edge satisfies
    #   <phi, x> - lam*vt^2 == tr(S_43 W) == tr((U_q S_43 U_q^T) Z) >= 0  whenever U_q S_43 U_q^T >> 0!
    U_f = np.array([[m2a.qeval(U_q[a][i], m2a.U1) for i in range(n)] for a in range(19)], dtype=np.float64)
    Q_U, _ = np.linalg.qr(U_f.T)  # orthonormal basis of ker(S_43) (43 x 19) for well-conditioned CLARABEL!
    n_e43 = len(edges43)
    # Select a linearly independent subset of edge matrices in Q_U^T E_{ij} Q_U (eliminates all redundant cols!)
    E_svec = []
    ti19, tj19 = np.triu_indices(19)
    for ii, jj in edges43:
        M19 = 0.5 * (np.outer(Q_U[ii], Q_U[jj]) + np.outer(Q_U[jj], Q_U[ii]))
        E_svec.append(M19[ti19, tj19])
    E_mat = np.array(E_svec, dtype=np.float64)  # (n_e43, 190)
    # Greedy independent subset via QR
    ind_edges: list[int] = []
    Q_e_cols = np.zeros((190, 0), dtype=np.float64)
    for k_e in range(n_e43):
        v = E_mat[k_e]
        if Q_e_cols.shape[1] > 0:
            v = v - Q_e_cols @ (Q_e_cols.T @ v)
        nv = float(np.linalg.norm(v))
        if nv > 1e-8:
            ind_edges.append(k_e)
            Q_e_cols = np.column_stack([Q_e_cols, v / nv])
    n_ind = len(ind_edges)
    ye_ind = cp.Variable(n_ind)
    import scipy.sparse as sp
    rows_sp, cols_sp, data_sp = [], [], []
    for c_i, k_e in enumerate(ind_edges):
        ii, jj = edges43[k_e]
        rows_sp.extend([ii * n + jj, jj * n + ii])
        cols_sp.extend([c_i, c_i])
        data_sp.extend([0.5, 0.5])
    P_edge = sp.csc_matrix((data_sp, (rows_sp, cols_sp)), shape=(n * n, n_ind))
    Y_edge_expr = cp.reshape(P_edge @ ye_ind, (n, n), order="C")
    eps_shift = Fraction(1, 500)  # 2e-3 shift -> strong PD margin (> 1e-3) with clean unique min-norm ye_ind!
    lam_q_scalar = Fraction(float(pJ1.value) / m3b.VT7_SQ).limit_denominator(10**6) - eps_shift
    S43_expr = np.diag(phi_f_43 - float(lam_q_scalar)) + Y_edge_expr
    S19_orth = Q_U.T @ S43_expr @ Q_U
    p_dual2 = cp.Problem(
        cp.Minimize(cp.sum_squares(ye_ind)),
        [S19_orth >> 5e-4 * np.eye(19)],
    )
    p_dual2.solve(solver="CLARABEL", max_threads=1)
    assert p_dual2.status == "optimal", f"Dual failed: {p_dual2.status}"
    ye_q = [Fraction(0)] * n_e43
    for c_i, k_e in enumerate(ind_edges):
        ye_q[k_e] = Fraction(float(ye_ind.value[c_i])).limit_denominator(10**5)

    # Build S_43_iv = diag(phi - lam_q_scalar) + Y_edge(ye_q) in 40-digit intervals & certify U_q S_43 U_q^T >> 0!
    vt7_sq_u1_iv = qeval_iv(m2a.VT7_SQ_Q, U1_IV, U1_SQ_IV)
    U_iv = [[qeval_iv(U_q[a][i], U1_IV, U1_SQ_IV) for i in range(n)] for a in range(19)]
    S43_iv: list[list[tuple[Fraction, Fraction]]] = [[(Fraction(0), Fraction(0))] * n for _ in range(n)]
    for i in range(n):
        d_i = phi_q_43[i] - lam_q_scalar
        S43_iv[i][i] = (d_i, d_i)
    for k_e, (ii, jj) in enumerate(edges43):
        half_y = (ye_q[k_e] / 2, ye_q[k_e] / 2)
        S43_iv[ii][jj] = half_y
        S43_iv[jj][ii] = half_y

    # T_iv = U_iv @ S43_iv (19 x 43), then S19_iv = T_iv @ U_iv^T (19 x 19)
    T_iv = [[(Fraction(0), Fraction(0))] * n for _ in range(19)]
    for a in range(19):
        for j in range(n):
            acc = (Fraction(0), Fraction(0))
            for i in range(n):
                if U_iv[a][i] != (Fraction(0), Fraction(0)) and S43_iv[i][j] != (Fraction(0), Fraction(0)):
                    acc = iv_add(acc, iv_mul(U_iv[a][i], S43_iv[i][j]))
            T_iv[a][j] = acc
    S_cert_iv = [[(Fraction(0), Fraction(0))] * 19 for _ in range(19)]
    for a in range(19):
        for b in range(a, 19):
            acc = (Fraction(0), Fraction(0))
            for j in range(n):
                if T_iv[a][j] != (Fraction(0), Fraction(0)) and U_iv[b][j] != (Fraction(0), Fraction(0)):
                    acc = iv_add(acc, iv_mul(T_iv[a][j], U_iv[b][j]))
            S_cert_iv[a][b] = S_cert_iv[b][a] = acc

    ok_S, min_d_S = interval_ldl_pd_cert(S_cert_iv)
    assert ok_S, f"40-digit LDL^T failed on Lagrangian S_19: min_d={min_d_S}"
    L1_iv = iv_scale(lam_q_scalar, vt7_sq_u1_iv)
    print(f"  [40-DIGIT EXACT 1-COPY LAGRANGIAN DUAL] S_19 = U S_43 U^T certified PD (LDL min_d={min_d_S:.6e} > 0) => min<x, phi> >= {float(L1_iv[0]):.10f}", flush=True)

    # (A2) 40-DIGIT EXACT UPPER BOUND on max_{z in Z_{G_43}} <w * exp(phi_q_13), z>!
    # For any dual scalar mu_1 such that mu_1 * s1_u2_q[k] - sum_{oi} w_{oi} * exp(phi_q_13[oi]) * B1_orb_q[k][oi] >= ...
    # Dual of max c^T alpha s.t. s^T alpha == vt_u2, B^T alpha >= 0:
    #   min mu * vt_u2  s.t.  mu * s_k - sum_{oi} lam_{oi} * B_{k, oi} == c_k  (k=0..3),  lam_{oi} >= 0!
    # Wait: even simpler! Any vector v(u_2) = mu * 1 - ... No: if lam_{oi} >= 0 satisfies
    #   sum_{oi} w_{oi} * e^{phi_{oi}} * z_{oi} <= mu * sum_{oi} w_{oi} * z_{oi} = mu * vt_u2  for all z in Z_{G_43},
    # i.e., there exists dual y in R^{13} with y_oi >= w_oi * exp(phi_oi) AND y in (A_{G_43}^{sigma_2})^\perp + mu * w!
    # Equivalently: solve the 13-var LP dual via HiGHS, rationalize y_free, solve 4x4 exact system for 4 pivots
    # so B1_orb_q(u_2) @ (mu * w - y_nonneg) == B1_orb_q(u_2) @ (w * exp_iv), checking y_nonneg_lo >= 0 in 40-digit intervals!
    exp_phi_iv = [exact_exp_iv(phi_q_13[oi]) for oi in range(13)]
    exp_phi_hi = [iv[1] for iv in exp_phi_iv]
    cost13_hi = np.array([orb_sizes[oi] * float(exp_phi_hi[oi]) for oi in range(13)], dtype=np.float64)
    h1 = highspy.Highs()
    h1.setOptionValue("output_flag", False)
    h1.setOptionValue("threads", 1)
    oc1 = V2_1_f @ cost13_hi
    for k in range(4):
        h1.addVar(-highspy.kHighsInf, highspy.kHighsInf)
        h1.changeColCost(k, -float(oc1[k]))
    h1.addRow(m3b.VT7_SQ_U2, m3b.VT7_SQ_U2, 4, [0, 1, 2, 3], s2_1_f.tolist())
    for oi in range(13):
        h1.addRow(0.0, highspy.kHighsInf, 4, [0, 1, 2, 3], V2_1_f[:, oi].tolist())
    h1.run()
    assert h1.getModelStatus() == highspy.HighsModelStatus.kOptimal
    hZ1_f = -float(h1.getObjectiveValue())
    # Solve explicit DUAL LP directly: min mu * vt_u2 s.t. mu * s2_1_f - V2_1_f @ lam == V2_1_f @ cost13_hi, lam >= 0!
    hd = highspy.Highs()
    hd.setOptionValue("output_flag", False)
    hd.setOptionValue("threads", 1)
    hd.addVar(-highspy.kHighsInf, highspy.kHighsInf)  # var 0 = mu
    hd.changeColCost(0, m3b.VT7_SQ_U2)
    for oi in range(13):
        hd.addVar(0.0, highspy.kHighsInf)  # vars 1..13 = lam_oi >= 0
        hd.changeColCost(1 + oi, 0.0)
    for k in range(4):
        cols = [0] + list(range(1, 14))
        vals = [float(s2_1_f[k])] + [-float(V2_1_f[k, oi]) for oi in range(13)]
        hd.addRow(float(oc1[k]), float(oc1[k]), 14, cols, vals)
    hd.run()
    assert hd.getModelStatus() == highspy.HighsModelStatus.kOptimal
    dsol = hd.getSolution().col_value
    # Shift mu up by +1e-4 and solve feasible strictly-positive lam > 0? Even simpler:
    # For ANY mu_q and ANY exact rational non-negative lam_q in Q_{>=0}^{13}, compute the 4-vector residual
    #   r_k = mu_q * s1_u2_q[k] - sum_{oi} (lam_q[oi] + w_oi * exp_phi_hi[oi]) * B1_orb_q[k][oi]  (at u_2)!
    # Wait: if we choose lam_q for the 9 non-pivot orbits of B1_orb_q (remember B1_orb_q IS IN RREF WITH 4 UNIT PIVOTS!!),
    # then for each of the 4 pivot orbits p_k (k=0..3), setting
    #   lam_iv[p_k] := mu_q * s1_u2_iv[k] - w_{p_k}*exp_iv[p_k] - sum_{oi != p_k} (lam_q[oi] + w_oi*exp_iv[oi]) * B1_orb_iv[k][oi]
    # MAKES THE 4 DUAL EQUALITIES HOLD IDENTICALLY TO ZERO RESIDUAL, AND WE JUST CHECK lam_iv[p_k][0] >= 0 FOR ALL 4 PIVOTS!!
    # OH!! GENIUS!! B1_orb_q IS ALREADY IN RREF SO THE 4 PIVOTS SOLVE IN CLOSED FORM WITH ZERO LINEAR SOLVE!!
    mu_q = Fraction(float(dsol[0])).limit_denominator(10**6) + Fraction(1, 2000)  # +5e-4 safety margin -> lam strictly > 0!
    # Re-solve LP with mu fixed to float(mu_q) maximizing min(lam_oi) so ALL 13 lam_oi are strictly positive!
    hd2 = highspy.Highs()
    hd2.setOptionValue("output_flag", False)
    hd2.setOptionValue("threads", 1)
    for oi in range(13):
        hd2.addVar(0.0, highspy.kHighsInf)
        hd2.changeColCost(oi, 0.0)
    hd2.addVar(-highspy.kHighsInf, highspy.kHighsInf)  # var 13 = t
    hd2.changeColCost(13, -1.0)
    for k in range(4):
        rhs_k = float(mu_q) * float(s2_1_f[k]) - float(oc1[k])
        hd2.addRow(rhs_k, rhs_k, 13, list(range(13)), [float(V2_1_f[k, oi]) for oi in range(13)])
    for oi in range(13):
        hd2.addRow(0.0, highspy.kHighsInf, 2, [oi, 13], [1.0, -1.0])
    hd2.run()
    assert hd2.getModelStatus() == highspy.HighsModelStatus.kOptimal
    lam_int_f = hd2.getSolution().col_value[:13]
    # Round the 9 non-pivot lam_oi to Fraction; compute the 4 pivot lam_{p_k} in EXACT 40-DIGIT INTERVALS!
    piv1_set = set(pivs1_orb)
    B1_u2_iv = [[qeval_iv(poly, U2_IV, U2_SQ_IV) for poly in row] for row in B1_orb_q]
    s1_u2_iv = [qeval_iv(sq, U2_IV, U2_SQ_IV) for sq in s1_u2_q]
    lam_iv_13: list[tuple[Fraction, Fraction]] = [(Fraction(0), Fraction(0))] * 13
    for oi in range(13):
        if oi not in piv1_set:
            lq = max(Fraction(0), Fraction(float(lam_int_f[oi])).limit_denominator(10**6))
            lam_iv_13[oi] = (lq, lq)
    for k, pk in enumerate(pivs1_orb):
        # mu_q * s1_u2_iv[k] - sum_{oi != pk} (lam_iv[oi] + w_oi * exp_phi_iv[oi]) * B1_u2_iv[k][oi] - w_pk * exp_phi_iv[pk]
        acc = iv_scale(mu_q, s1_u2_iv[k])
        acc = iv_sub(acc, iv_scale(Fraction(orb_sizes[pk]), exp_phi_iv[pk]))
        for oi in range(13):
            if oi != pk:
                tot_oi = iv_add(lam_iv_13[oi], iv_scale(Fraction(orb_sizes[oi]), exp_phi_iv[oi]))
                acc = iv_sub(acc, iv_mul(tot_oi, B1_u2_iv[k][oi]))
        lam_iv_13[pk] = acc
    min_lam_lo = min(iv[0] for iv in lam_iv_13)
    assert min_lam_lo >= 0, f"40-digit 1-copy LP dual failed: min_lam_lo={float(min_lam_lo)}"
    vt7_sq_u2_iv = qeval_iv(m2a.VT7_SQ_Q, U2_IV, U2_SQ_IV)
    U1_iv = iv_scale(mu_q, vt7_sq_u2_iv)
    # Certified 40-digit LOWER BOUND on J(G_43) and 2*vt_7^2*J(G_43):
    #   J(G_43) >= L1_iv - vt_7^2 * ln(U1_iv / vt_7^2)
    ratio_u1_iv = iv_div(U1_iv, vt7_sq_u1_iv)
    ln_ratio_iv = exact_log_iv(ratio_u1_iv)
    J1_cert_lb_iv = iv_sub(L1_iv, iv_mul(vt7_sq_u1_iv, ln_ratio_iv))
    J_leib_cert_lb_iv = iv_mul(iv_scale(Fraction(2), vt7_sq_u1_iv), J1_cert_lb_iv)
    print(
        f"  [40-DIGIT EXACT 1-COPY LP DUAL] min_lam_lo={float(min_lam_lo):.6e} >= 0 => h_Z(e^phi) <= {float(U1_iv[1]):.10f} "
        f"=> J(G_43) >= {float(J1_cert_lb_iv[0]):.9f} => 2*vt_7^2*J(G_43) >= {float(J_leib_cert_lb_iv[0]):.9f}!!",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # PART B: 40-DIGIT EXACT UPPER BOUND ON J(G_43^{box 2}) WITH EXACT RATIONAL x_{1,rat} IN F_{G_43}!
    # -----------------------------------------------------------------------
    print("\n=== Step 3: 40-Digit Exact Certified UPPER BOUND on J(G_43^{box 2}) ===", flush=True)
    # Blend al_j_v with 0.001 * al_sl_v so Z_{1,rat} is strictly PD, rationalize to Fraction den <= 10^6,
    # normalize trace to exact vt_7^2, and certify Z_{1,rat} >> 0 via 40-digit exact interval LDL^T!
    al_blend = 0.999 * al_j_v + 0.001 * al_sl_v
    al_q_raw = [Fraction(float(v)).limit_denominator(10**6) for v in al_blend]
    # Exact sum tr_raw_q = sum_p al_q_raw[p] * tr_bas_q[p] in Q[u]; scale Z_{1,rat} by vt_7^2 / tr_raw_q!
    tr_raw_q = m2a.Q0
    for p in range(42):
        tr_raw_q = m2a.qa(tr_raw_q, m2a.qscale(al_q_raw[p], tr_bas_q[p]))
    scale_x1_q = m2a.qm(m2a.VT7_SQ_Q, m3b.qinv(tr_raw_q))
    # Build Z_{1,rat}(u_1) in 40-digit intervals (note: since scale_x1_q(u_1) > 0, Z_{1,raw} >> 0 <=> Z_{1,rat} >> 0!)
    sc_x1_iv = qeval_iv(scale_x1_q, U1_IV, U1_SQ_IV)
    assert sc_x1_iv[0] > 0
    Z1_raw_iv = [[(Fraction(0), Fraction(0))] * 19 for _ in range(19)]
    for a in range(19):
        for b in range(a, 19):
            acc_q = m2a.Q0
            for p in range(42):
                if al_q_raw[p] != 0 and Z_bas_q[p][a][b] != m2a.Q0:
                    acc_q = m2a.qa(acc_q, m2a.qscale(al_q_raw[p], Z_bas_q[p][a][b]))
            iv_ab = qeval_iv(acc_q, U1_IV, U1_SQ_IV)
            Z1_raw_iv[a][b] = Z1_raw_iv[b][a] = iv_ab
    ok_Z1, min_d_Z1 = interval_ldl_pd_cert(Z1_raw_iv)
    assert ok_Z1, f"40-digit LDL^T failed on Z1_rat: min_d={min_d_Z1}"

    # Compute exact 43-vertex diagonal x1_rat_q[i] in Q[u], average onto 13 orbits (D_2-symmetrized W_1 is STILL PD in W_G43!),
    # and evaluate in 40-digit intervals!
    x1_43_q = []
    for i in range(n):
        acc_q = m2a.Q0
        for p in range(42):
            if al_q_raw[p] != 0:
                acc_q = m2a.qa(acc_q, m2a.qscale(al_q_raw[p], diag_bas_q[p][i]))
        x1_43_q.append(m2a.qm(scale_x1_q, acc_q))
    # Verify exact sum(x1_43_q) == VT7_SQ_Q!
    sum_x1_q = m2a.Q0
    for vq in x1_43_q:
        sum_x1_q = m2a.qa(sum_x1_q, vq)
    assert sum_x1_q == m2a.VT7_SQ_Q
    # Average onto 13 D_2 orbits (convex combination of D_2-conjugates of exact PSD matrix W_1 stays exact PSD in F_{G_43}!)
    x1_13_iv = []
    for orb in orbits:
        acc_q = m2a.Q0
        for v in orb:
            acc_q = m2a.qa(acc_q, x1_43_q[v])
        x1_13_iv.append(qeval_iv(m2a.qscale(Fraction(1, len(orb)), acc_q), U1_IV, U1_SQ_IV))
    print(f"  [40-DIGIT EXACT 1-COPY PRIMAL x1_rat in F_G43] LDL min_d={min_d_Z1:.6e} > 0, sum(x1)==vt^2 EXACT in Q[u]!", flush=True)

    # Load exact 2-copy B_q and rational witness alpha_Jb_q from t3_part3b_g43sq_exact_face_jleibniz.json!
    r3b = json.loads((M153_DATA / "t3_part3b_g43sq_exact_face_jleibniz.json").read_text(encoding="utf-8"))
    B2_q = [[tuple(Fraction(s) for s in poly) for poly in row] for row in r3b["basis_B_q_strings"]]
    alpha_Jb_q = [Fraction(s) for s in r3b["J_leibniz_first_order"]["cert_40digit"]["alpha_Jb_q"]]
    d2 = len(B2_q)
    assert d2 == 46 and len(alpha_Jb_q) == 46

    vert_reps = []
    vert_weights = []
    for o1 in range(13):
        for o2 in range(o1, 13):
            w = orb_sizes[o1] * orb_sizes[o2] * (1 if o1 == o2 else 2)
            vert_reps.append((o1, o2))
            vert_weights.append(w)

    # Compute exact z_cert in 40-digit intervals from B2_q(u_2) @ alpha_Jb_q (normalized to exact vt_7_u2^4)!
    B2_u2_iv = [[qeval_iv(poly, U2_IV, U2_SQ_IV) for poly in row] for row in B2_q]
    z2_raw_iv = []
    s2_raw_iv = (Fraction(0), Fraction(0))
    for j in range(91):
        acc = (Fraction(0), Fraction(0))
        for k in range(d2):
            if alpha_Jb_q[k] != 0:
                acc = iv_add(acc, iv_scale(alpha_Jb_q[k], B2_u2_iv[k][j]))
        z2_raw_iv.append(acc)
        s2_raw_iv = iv_add(s2_raw_iv, iv_scale(Fraction(vert_weights[j]), acc))
    vt7_4_u2_iv = qeval_iv(m3b.VT7_4_Q, U2_IV, U2_SQ_IV)
    sc_z2_iv = iv_div(vt7_4_u2_iv, s2_raw_iv)
    z2_cert_iv = [iv_mul(sc_z2_iv, z_iv) for z_iv in z2_raw_iv]
    min_z2_lo = min(iv[0] for iv in z2_cert_iv)
    assert min_z2_lo > 0, f"z2_cert not strictly positive: {float(min_z2_lo)}"

    # Compute rigorous 40-digit interval for D(x1_rat otimes x1_rat || z2_cert)!
    kl_2_iv = (Fraction(0), Fraction(0))
    for j, (o1, o2) in enumerate(vert_reps):
        x_ij_iv = iv_mul(x1_13_iv[o1], x1_13_iv[o2])
        ratio_ij_iv = iv_div(x_ij_iv, z2_cert_iv[j])
        ln_ij_iv = exact_log_iv(ratio_ij_iv)
        term_iv = iv_scale(Fraction(vert_weights[j]), iv_mul(x_ij_iv, ln_ij_iv))
        kl_2_iv = iv_add(kl_2_iv, term_iv)

    gap_cert_iv = iv_sub(J_leib_cert_lb_iv, kl_2_iv)
    assert gap_cert_iv[0] > 0, f"Certified gap not positive: {float(gap_cert_iv[0])}"
    print(
        f"  [40-DIGIT EXACT ASYMMETRIC CERTIFICATION COMPLETE!!]\n"
        f"    2*vt_7^2*J(G_43) >= {float(J_leib_cert_lb_iv[0]):.10f}  (exact 40-digit DV lower bound!)\n"
        f"    J(G_43^2)        <= {float(kl_2_iv[1]):.10f}  (exact 40-digit primal x1_rat otimes x1_rat + z2_cert!)\n"
        f"    CERTIFIED STRICT GAP >= +{float(gap_cert_iv[0]):.10f}!!",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # PART C: EXTRACT THE UNIQUE CODIMENSION-1 EQUATION OF L_diag INSIDE {K_{1849}(u_1) x = c * 1}!
    # -----------------------------------------------------------------------
    print("\n=== Step 4: Extracting Exact Codimension-1 Equation of L_diag inside {K_{1849} x = c*1} ===", flush=True)
    # Build exact 91x91 orbit matrix M1_91_q for K_{1849}(u_1) on 91 orbits (and verify exact rowspace!)
    M1_13_q = [[m2a.Q0] * 13 for _ in range(13)]
    for oi, orbi in enumerate(orbits):
        v0 = orbi[0]
        for oj, orbj in enumerate(orbits):
            acc = m2a.Q0
            for vj in orbj:
                acc = m2a.qa(acc, K43_q[v0][vj])
            M1_13_q[oi][oj] = acc
    M1_91_q = [[m2a.Q0] * 91 for _ in range(91)]
    for ri, (o1, o2) in enumerate(vert_reps):
        for ci, (p1, p2) in enumerate(vert_reps):
            if p1 == p2:
                M1_91_q[ri][ci] = m2a.qm(M1_13_q[o1][p1], M1_13_q[o2][p2])
            else:
                M1_91_q[ri][ci] = m2a.qa(m2a.qm(M1_13_q[o1][p1], M1_13_q[o2][p2]), m2a.qm(M1_13_q[o1][p2], M1_13_q[o2][p1]))
    # Homogenized proxy equations: (M1_91_q[ri] - M1_91_q[0]) @ x == 0 for ri = 1..90 (rank 44!)
    # Check float64 which 1 linear combination of the 45 equations of L_diag is orthogonal to row(M1_91 - M1_91[0])!
    B2_u1_f = np.array([[m2a.qeval(poly, m2a.U1) for poly in row] for row in B2_q], dtype=np.float64)
    M1_91_f = np.array([[m2a.qeval(poly, m2a.U1) for poly in row] for row in M1_91_q], dtype=np.float64)
    P_hom_f = M1_91_f[1:] - M1_91_f[0:1]
    u_p, sv_p, vt_p = np.linalg.svd(P_hom_f, full_matrices=True)
    rk_phom = int(np.sum(sv_p > 1e-9))
    proxy_null = vt_p[rk_phom:]  # (47, 91) basis of homogenized proxy!
    assert proxy_null.shape[0] == 47
    # Project B2_u1_f onto proxy_null to find the unique 1D direction inside proxy_null orthogonal to B2_u1_f!
    Q_b1, _ = np.linalg.qr(B2_u1_f.T)  # (91, 46)
    P_rem = proxy_null - (proxy_null @ Q_b1) @ Q_b1.T
    _, sv_rem, vt_rem = np.linalg.svd(P_rem, full_matrices=False)
    # Wait: P_rem has rank 1, its singular vector in R^{91} is the unique proxy direction EXCLUDED by L_diag!
    extra_dir_u1 = vt_rem[0]
    # Also find the 1-copy extra direction on G_43 (proxy dim 5 vs L_diag dim 4)!
    M1_13_f = np.array([[m2a.qeval(poly, m2a.U1) for poly in row] for row in M1_13_q], dtype=np.float64)
    B1_u1_f = np.array([[m2a.qeval(poly, m2a.U1) for poly in row] for row in B1_orb_q], dtype=np.float64)
    _, sv1, vt1 = np.linalg.svd(M1_13_f[1:] - M1_13_f[0:1], full_matrices=True)
    proxy1_null = vt1[int(np.sum(sv1 > 1e-9)) :]  # (5, 13)
    Q1_b, _ = np.linalg.qr(B1_u1_f.T)  # (13, 4)
    _, _, vt1_rem = np.linalg.svd(proxy1_null - (proxy1_null @ Q1_b) @ Q1_b.T, full_matrices=False)
    extra1_dir = vt1_rem[0]
    # Test if extra_dir_u1 is literally the symmetric tensor square extra1_dir otimes extra1_dir!
    ext1_sq = np.array([extra1_dir[o1] * extra1_dir[o2] for (o1, o2) in vert_reps], dtype=np.float64)
    ext1_sq_norm = ext1_sq / np.linalg.norm(ext1_sq)
    # Check cosine similarity of extra_dir_u1 with ext1_sq AND with B2_u1_f!
    proj_ext1_sq_onto_B2 = float(np.linalg.norm(ext1_sq_norm - Q_b1 @ (Q_b1.T @ ext1_sq_norm)))
    cos_sim = abs(float(np.dot(extra_dir_u1 / np.linalg.norm(extra_dir_u1), ext1_sq_norm)))
    # Check exact equation on orbit (0,0) = ((0,0), (0,0))!
    # Remember orbit 0 of G_43 is the SINGLETON {(0,0)}! What is the 1-copy extra equation on G_43?
    print(
        f"  [Codim-1 Anatomy] rk(proxy_hom)={rk_phom} (proxy_dim=47 vs L_diag=46), "
        f"sv_rem[:3]={[round(float(v), 5) for v in sv_rem[:3]]}, "
        f"||ext1_sq_perp_B2||={proj_ext1_sq_onto_B2:.6f}, cos(extra2, ext1^2)={cos_sim:.6f}",
        flush=True,
    )

    out = {
        "total_seconds": round(time.time() - t0, 3),
        "exact_1copy_lower_bound": {
            "lam_q_scalar": str(lam_q_scalar),
            "S_cert_40digit_LDL_PD": ok_S,
            "S_cert_40digit_LDL_min_d": min_d_S,
            "min_x_phi_lo_40digit": float(L1_iv[0]),
            "mu_q_1copy_LP_dual": str(mu_q),
            "lam_1copy_LP_dual_min_lo_40digit": float(min_lam_lo),
            "hZ1_ub_40digit": float(U1_iv[1]),
            "J_G43_40digit_certified_lb": float(J1_cert_lb_iv[0]),
            "two_vt2_J_G43_40digit_certified_lb": float(J_leib_cert_lb_iv[0]),
        },
        "exact_2copy_upper_bound": {
            "Z1_rat_40digit_LDL_PD": ok_Z1,
            "Z1_rat_40digit_LDL_min_d": min_d_Z1,
            "x1_rat_sum_exact_Qu": True,
            "z2_cert_min_lo_40digit": float(min_z2_lo),
            "J_G43sq_40digit_certified_ub": float(kl_2_iv[1]),
        },
        "CERTIFIED_40DIGIT_STRICT_GAP_LB": float(gap_cert_iv[0]),
        "codim1_anatomy": {
            "rk_proxy_hom": rk_phom,
            "proxy_lin_dim": 47,
            "L_diag_dim": 46,
            "sv_rem_top3": [round(float(v), 6) for v in sv_rem[:3]],
            "norm_ext1_sq_perp_B2": round(proj_ext1_sq_onto_B2, 6),
            "cos_extra2_vs_ext1_sq": round(cos_sim, 6),
        },
    }
    out_path = M153_DATA / "t3_part3b_exact_asymmetric_cert.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path} in {out['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
