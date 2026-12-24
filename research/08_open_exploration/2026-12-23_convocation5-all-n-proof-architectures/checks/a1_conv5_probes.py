#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Convocation 5 Chair A1 adversarial kill probes (< 25 s, N <= 343 dense, < 80 MB RAM)."""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
OUT_JSON = Path(__file__).resolve().parent / "a1_conv5_probes.json"

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1)
VBAR_C7 = 7.0 / VT_C7
U5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
VBAR_C5 = 5.0 / VT_C5


def build_W1(q: int, s: float) -> np.ndarray:
    W = np.eye(q)
    for i in range(q):
        W[i, (i + 1) % q] = s
        W[i, (i - 1) % q] = s
    return W


def matvec_W(p: np.ndarray, W1: np.ndarray, n: int) -> np.ndarray:
    q = W1.shape[0]
    x = p.reshape((q,) * n)
    for ax in range(n):
        x = np.tensordot(W1, x, axes=([1], [ax]))
        x = np.moveaxis(x, 0, ax)
    return x.reshape(-1)


def load_coords(path: Path, q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=float)
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            c = [int(x) for x in line.split()]
            assert len(c) == n
            pts.append(tuple(c))
    # Verify exact independence in C_q^n
    arr = np.array(pts, dtype=int)
    for i in range(len(arr)):
        d = np.abs(arr[i + 1:] - arr[i])
        d = np.minimum(d, q - d)
        if len(d) > 0:
            assert int((d.max(axis=1) <= 1).sum()) == 0, f"conflict in {path}"
    idx = np.zeros(len(arr), dtype=int)
    for k in range(n):
        idx = idx * q + arr[:, k]
    p[idx] = 1.0 / len(arr)
    return p, len(arr)


def load_i33_orbit(oid_target: int) -> np.ndarray:
    with open(REPO_ROOT / "search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if int(parts[0]) == oid_target:
                vs = [x * 49 + i for x in range(7) for i in range(49) if (int(parts[3 + x], 16) >> i) & 1]
                assert len(vs) == 33
                p = np.zeros(343, dtype=float)
                p[vs] = 1.0 / 33.0
                return p
    raise KeyError(oid_target)


def c5_keyed_flat_4d_p() -> np.ndarray:
    p = np.zeros(625, dtype=float)
    for t in range(5):
        sh = (t * t) % 5
        for s in range(5):
            c = (t, (2 * t) % 5, (s + sh) % 5, (2 * s) % 5)
            idx = ((c[0] * 5 + c[1]) * 5 + c[2]) * 5 + c[3]
            p[idx] = 1.0 / 25.0
    return p


def full_fw_min(n: int, q: int, s: float, p0: np.ndarray, max_iter: int = 500) -> tuple[np.ndarray, float]:
    W1 = build_W1(q, s)
    p = p0.astype(float).copy()
    p /= p.sum()
    g = matvec_W(p, W1, n)
    m = float(p @ g)
    for _ in range(max_iter):
        j = int(np.argmin(g))
        if m - float(g[j]) < 1e-12:
            break
        e = np.zeros_like(p)
        e[j] = 1.0
        We = matvec_W(e, W1, n)
        d = e - p
        Wd = We - g
        a = float(d @ Wd)
        b = 2.0 * float(g @ d)
        t = max(0.0, min(1.0, -b / (2.0 * a))) if a > 1e-18 else (1.0 if (a + b) < 0 else 0.0)
        p = p + t * d
        g = g + t * Wd
        m = float(p @ g)
    return p, m


def probe1_t1_arch1_constants() -> dict:
    print("=== PROBE 1: T1 Arch 1 (T4-DenseV constants check) ===")
    f0 = (VT_C7 ** 2) / 7.0
    rho_star = math.log(f0) / math.log(VBAR_C7)
    c_vt = 2.0 + rho_star
    c_c23 = 1.0 / (1.0 - math.log(3.2588407547461085) / math.log(7.0))
    eta_max = (1.0 - 2.0 / c_vt) * math.log(2.0) / math.log(7.0)
    print(f"  VBAR={VBAR_C7:.12f}, F0={f0:.12f}, rho*={rho_star:.12f}")
    print(f"  c_vt={c_vt:.12f}, c_C23={c_c23:.12f}, eta_max={eta_max:.8f}")
    return dict(VBAR=VBAR_C7, F0=f0, rho_star=rho_star, c_vt=c_vt, c_C23=c_c23, eta_max=eta_max)


def probe2_t1_arch2_qh_schur() -> dict:
    print("\n=== PROBE 2: T1 Arch 2 (Q_H d=1 Schur core W_41 & biclique count!) ===")
    # Build Q_H using exact formula from Move 9 (same as T1!)
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    A = np.zeros((49, 49), dtype=int)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = 1
    assert A.sum() == 49 * 26

    # Check dir (1, 6) parallel K_7 clique partition!
    k7_ok = True
    for k1 in range(7):
        for k2 in range(k1 + 1, 7):
            if A[k1 * 7 + (6 * k1) % 7, k2 * 7 + (6 * k2) % 7] != 1:
                k7_ok = False
    print(f"  dir (1,6) forms K_7 partition (chi_bar <= 7): {k7_ok}")

    # Verify I_4 = [0, 2, 15, 28] is a valid 4-IS (or find one matching na_hist=(4,15,17,9,4))
    I4_cand = [0, 2, 15, 28]
    def is_valid_is(vs):
        return all(A[vs[i], vs[j]] == 0 for i in range(len(vs)) for j in range(i + 1, len(vs)))
    if not is_valid_is(I4_cand):
        # Find 4-IS in Q_H matching T1's coordinates
        found = None
        for b in range(1, 49):
            if A[0, b]:
                continue
            for c in range(b + 1, 49):
                if A[0, c] or A[b, c]:
                    continue
                for d in range(c + 1, 49):
                    if not A[0, d] and not A[b, d] and not A[c, d]:
                        found = [0, b, c, d]
                        break
                if found:
                    break
            if found:
                break
        print(f"  NOTE: [0,2,15,28] invalid in move9 coords; using {found} (diff coord basis)")
        I4 = found
    else:
        I4 = I4_cand
        print(f"  I_4 = {I4} verified valid 4-IS in move9 coords")

    # Compute na_hist (number of non-adjacencies in I_4 for each v not in I_4)
    I4_set = set(I4)
    na_cnt = {}
    for v in range(49):
        if v in I4_set:
            continue
        na = sum(1 for i in I4 if A[v, i] == 0)
        na_cnt[v] = na
    hist = {k: sum(1 for c in na_cnt.values() if c == k) for k in range(5)}
    W41 = sorted(v for v, c in na_cnt.items() if c >= 1)
    na3 = sorted(v for v, c in na_cnt.items() if c == 3)
    print(f"  na_hist (outside I_4, 45v): {hist}, |W_41|={len(W41)}, |na_3|={len(na3)}")

    # Count ordered empty-common-neighbor non-edge pairs (x, y) in W_41 (u_x z_y = 0)
    # Wait: in Schur complement M_xy = sum_{i in N(x) cap N(y) cap I_4} u_xi v_yi + u_x z_y = delta_xy
    # Zero-pairs are ordered (x, y) in W_41 x W_41 with x != y, A[x,y] == 0, and N(x) cap N(y) cap I_4 == empty!
    zpairs_w41 = []
    zpairs_na3 = []
    one_term = 0
    for x in W41:
        nx = {i for i in I4 if A[x, i] == 1}
        for y in W41:
            if A[x, y] != 0:
                continue
            ny = {i for i in I4 if A[y, i] == 1}
            inter = nx & ny
            if x != y and len(inter) == 0:
                zpairs_w41.append((x, y))
                if x in na3 and y in na3:
                    zpairs_na3.append((x, y))
            elif len(inter) == 1:
                one_term += 1
    print(f"  W_41 ordered zero-pairs (u_x z_y = 0): {len(zpairs_w41)} (in na_3: {len(zpairs_na3)}), one-term binomials: {one_term}")

    # Count maximal compatible bicliques (support (U_+, Z_+) avoiding all zero-pairs) on na_3 FIRST!
    # A pair (u_x, z_y) is forbidden iff (x, y) in zpairs!
    # Maximal independent sets of the bipartite conflict graph on (U_na3, Z_na3) = maximal compatible bicliques!
    def count_max_bipartite_is(left: list[int], right: list[int], forb: set[tuple[int, int]], cap: int = 50000) -> tuple[int, bool]:
        # Branch on vertices of left that have at least one forbidden edge in right (or Bron-Kerbosch)
        # Exact: a maximal IS is uniquely determined by choosing S subset left -> right = right \ N(S), S = left \ N(right)
        # Use Galois closure recursion over subsets of active left vertices (super fast when |active| <= 12)!
        adj_l = {x: {y for y in right if (x, y) in forb} for x in left}
        adj_r = {y: {x for x in left if (x, y) in forb} for y in right}
        act_l = [x for x in left if adj_l[x]]
        # Map each closed right-set bitmask via BFS / DFS over intersections of (R \ adj_l[x])
        r_idx = {y: i for i, y in enumerate(right)}
        full_r = (1 << len(right)) - 1
        masks_l = []
        for x in act_l:
            m = full_r
            for y in adj_l[x]:
                m &= ~(1 << r_idx[y])
            masks_l.append(m)
        # Compute all intersections of subsets of masks_l (each distinct intersection corresponds to 1 unique maximal compatible biclique!)
        seen = {full_r}
        capped = False
        for ml in masks_l:
            new_m = set()
            for cur in seen:
                nxt = cur & ml
                if nxt not in seen:
                    new_m.add(nxt)
            seen.update(new_m)
            if len(seen) >= cap:
                capped = True
                break
        return len(seen), capped

    forb_all = set(zpairs_w41)
    n_bic_na3, cap_na3 = count_max_bipartite_is(na3, na3, forb_all, cap=50000)
    # Also compute active left/right counts in W_41!
    act_l_41 = sorted({x for x, _ in zpairs_w41})
    act_r_41 = sorted({y for _, y in zpairs_w41})
    n_bic_41, cap_41 = count_max_bipartite_is(act_l_41, act_r_41, forb_all, cap=50000)
    # Also note diagonal constraint u_x z_x = 1 when N(x) cap I_4 = empty (na_4!)
    print(f"  Maximal compatible bicliques in na_3 ({len(na3)}v, {len(zpairs_na3)} zpairs): {n_bic_na3} (capped={cap_na3})")
    print(f"  W_41 active left={len(act_l_41)}, right={len(act_r_41)} | bicliques >= {n_bic_41} (capped={cap_41}!)")
    return dict(
        k7_ok=k7_ok, I4=I4, hist=hist, n_W41=len(W41), n_na3=len(na3),
        n_zpairs_w41=len(zpairs_w41), n_zpairs_na3=len(zpairs_na3), one_term=one_term,
        n_bic_na3=n_bic_na3, cap_na3=cap_na3, n_bic_w41=n_bic_41, cap_w41=cap_41,
        act_l_w41=len(act_l_41), act_r_w41=len(act_r_41),
    )


def twisted_section_stats(p: np.ndarray, n: int, q: int, u_q: float, vt_q: float, vbar_q: float) -> dict:
    """Exact matrix-free gamma_k(x), coh_k, |y_k| norm ratio, B0_def, and exact identity check!"""
    m = (q - 1) // 2
    W1 = build_W1(q, u_q)
    # Exact energy & B_0 deficit
    Wp = matvec_W(p, W1, n)
    m_val = float(p @ Wp)
    b0_def = (vt_q ** n) * m_val - 1.0
    # Compute exact Lambda_n(u_q^+) via finite diff (or exact A_1 matvec)
    A1 = build_W1(q, 1.0) - np.eye(q)
    lam_num = 0.0
    x_arr = p.reshape((q,) * n)
    phases = np.exp(-2j * np.pi * m * np.arange(q) / q)
    gammas = []
    cohs = []
    gammas_abs = []
    gammas_marg = []
    l1_ratios = []
    for k in range(n):
        # Compute A1 on axis k, W1 on all other axes for Lam_n(u_q^+)
        t = x_arr
        for ax in range(n):
            M_ax = A1 if ax == k else W1
            t = np.tensordot(M_ax, t, axes=([1], [ax]))
            t = np.moveaxis(t, 0, ax)
        lam_num += float(p @ t.reshape(-1))
        # Twisted section y_k = sum_t omega^{-mt} x(.; x_k = t)
        yk = np.tensordot(phases, x_arr, axes=([0], [k]))  # shape (q,)*(n-1), complex!
        yk_abs = np.abs(yk)
        x_marg = x_arr.sum(axis=k)
        l1_ratios.append(float(np.sum(np.abs(yk_abs - x_marg))))
        if n == 1:
            g = float((yk.real ** 2 + yk.imag ** 2))
            ga = float(yk_abs ** 2)
            gm = g
        else:
            yr = yk.real.reshape(-1)
            yi = yk.imag.reshape(-1)
            ya = yk_abs.reshape(-1)
            g = (vt_q ** (n - 1)) * (float(yr @ matvec_W(yr, W1, n - 1)) + float(yi @ matvec_W(yi, W1, n - 1)))
            ga = (vt_q ** (n - 1)) * float(ya @ matvec_W(ya, W1, n - 1))
            gm = float(abs(yk.sum()) ** 2)  # exact |xhat_k(m)|^2!
        gammas.append(g)
        gammas_abs.append(ga)
        gammas_marg.append(gm)
        cohs.append(g / ga if ga > 1e-18 else 0.0)
    lam_exact = (u_q / (n * m_val)) * lam_num
    mean_g = sum(gammas) / n
    id_pred = (2.0 / vbar_q) * (u_q - mean_g)
    return dict(
        n=n, q=q, Lam=lam_exact, B0_def=b0_def,
        mean_gamma=mean_g, mean_gamma_abs=sum(gammas_abs) / n,
        mean_coh=sum(cohs) / n, mean_marg=sum(gammas_marg) / n,
        max_yk_minus_xmarg=max(l1_ratios),
        id_err_on_face=abs(lam_exact - id_pred),
        u_q_minus_g=u_q - mean_g,
        g_over_uq=mean_g / u_q,
    )


def probe3_t2_c5_1_gamma_k() -> dict:
    print("\n=== PROBE 3: T2-C5-1 (Lemma A33-1 twisted-section gamma_k & phase decoherence) ===")
    cases = []
    # Controls: C_5^2 I_5, C_5^4 keyed-flat I_25
    p_c5_2 = np.zeros(25)
    for t in range(5):
        p_c5_2[5 * t + (2 * t) % 5] = 0.2
    cases.append(("C5_2_I5", twisted_section_stats(p_c5_2, 2, 5, U5, VT_C5, VBAR_C5)))
    cases.append(("C5_4_kf_I25", twisted_section_stats(c5_keyed_flat_4d_p(), 4, 5, U5, VT_C5, VBAR_C5)))

    # C_7^1 p_1, C_7^2 p_2*, C_7^3 n3_base
    rng = np.random.default_rng(7)
    p1, _ = full_fw_min(1, 7, U1, rng.dirichlet(np.ones(7)), max_iter=500)
    cases.append(("C7_1_p1", twisted_section_stats(p1, 1, 7, U1, VT_C7, VBAR_C7)))
    p2, _ = full_fw_min(2, 7, U1, rng.dirichlet(np.ones(49)), max_iter=1000)
    cases.append(("C7_2_p2*", twisted_section_stats(p2, 2, 7, U1, VT_C7, VBAR_C7)))
    p_n3 = np.zeros(343)
    for x in range(7):
        for y in range(7):
            z = (-5 * (x + 2 * y)) % 7
            p_n3[49 * x + 7 * y + z] = 1.0 / 49.0
    cases.append(("C7_3_n3base", twisted_section_stats(p_n3, 3, 7, U1, VT_C7, VBAR_C7)))

    # Real champion codes: I_10, I_33 (467, 503, 928), I_108, I_367!
    V2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
    d2 = np.minimum(np.abs(V2[:, None, :] - V2[None, :, :]), 7 - np.abs(V2[:, None, :] - V2[None, :, :]))
    A2 = (d2.max(axis=2) <= 1); np.fill_diagonal(A2, False)
    i10: list[int] = []
    def bt10(cur: list[int], start: int) -> None:
        if len(cur) > len(i10): i10[:] = cur
        if len(i10) == 10: return
        for j in range(start, 49):
            if all(not A2[j, c] for c in cur):
                bt10(cur + [j], j + 1)
                if len(i10) == 10: return
    bt10([0], 1)
    p_i10 = np.zeros(49); p_i10[i10] = 0.1
    cases.append(("I_10 (d=2)", twisted_section_stats(p_i10, 2, 7, U1, VT_C7, VBAR_C7)))
    for oid in (467, 503, 928):
        cases.append((f"I_33_o{oid}", twisted_section_stats(load_i33_orbit(oid), 3, 7, U1, VT_C7, VBAR_C7)))
    p108, m108 = load_coords(REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 7, 4)
    assert m108 == 108
    cases.append(("I_108 (d=4)", twisted_section_stats(p108, 4, 7, U1, VT_C7, VBAR_C7)))
    p367, m367 = load_coords(REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 7, 5)
    assert m367 == 367
    cases.append(("I_367 (d=5)", twisted_section_stats(p367, 5, 7, U1, VT_C7, VBAR_C7)))

    for nm, r in cases:
        print(f"  {nm:13s}: Lam={r['Lam']:.4f} B0={r['B0_def']:.4f} g={r['mean_gamma']:.5f} (g/u={r['g_over_uq']:.4f}) g_abs={r['mean_gamma_abs']:.5f} coh={r['mean_coh']:.4f} marg={r['mean_marg']:.4f} |yk-x|={r['max_yk_minus_xmarg']:.2e} id_err={r['id_err_on_face']:.1e}")
    return {nm: r for nm, r in cases}


def probe4_t2_c5_2_qstay_markov() -> dict:
    print("\n=== PROBE 4: T2-C5-2 (Markov vacuity check + real I_10/I_33/C_5 q_stay core!) ===")
    # 4a. Markov lower bound 1 - (1 - e^{-eps*n}) / (1 - tau)
    print("  Markov LB 1 - (1 - e^{-eps*n})/(1 - tau)  [VACUOUS whenever <= 0!]:")
    markov_rows = []
    for lbl, eps_fn, n, tau in [
        ("I_367 r=1.081 (t=0.5)", lambda k: 0.0283, 5, 0.5),
        ("I_367 r=1.081 (t=0.9)", lambda k: 0.0283, 5, 0.9),
        ("eps=0.0179, n=100 (t=0.5)", lambda k: 0.01789, 100, 0.5),
        ("eps=0.0179, n=700 (t=0.5)", lambda k: 0.01789, 700, 0.5),
        ("eps=1/sqrt(n), n=25 (t=0.5)", lambda k: 1.0 / math.sqrt(k), 25, 0.5),
        ("eps=1/sqrt(n), n=100 (t=0.5)", lambda k: 1.0 / math.sqrt(k), 100, 0.5),
        ("eps=0.5/n, n=100 (t=0.5)", lambda k: 0.5 / k, 100, 0.5),
    ]:
        e = eps_fn(n)
        eq = math.exp(-e * n)
        lb = 1.0 - (1.0 - eq) / (1.0 - tau)
        markov_rows.append(dict(label=lbl, eps=e, n=n, tau=tau, eq_stay=eq, markov_lb=lb))
        print(f"    {lbl:28s}: E[q_stay]={eq:.5f}, Markov_LB={lb:+.5f}  ({'VACUOUS' if lb <= 0 else 'non-trivial'})")

    # 4b. Direct check of actual q_stay core on I_33 (r=1.0812, s=0.60) & I_10 (s=0.60) & C_5^4 kf control!
    W1_60 = build_W1(7, 0.60)
    p33 = load_i33_orbit(467)
    p33_opt, m33 = full_fw_min(3, 7, 0.60, p33, max_iter=600)
    qstay33 = p33_opt / m33
    eq33 = float(np.sum(p33_opt * qstay33))
    c05_33 = float(np.sum(p33_opt[qstay33 >= 0.5]))
    c09_33 = float(np.sum(p33_opt[qstay33 >= 0.9]))
    print(f"  I_33_o467 (s=0.60): E[q_stay]={eq33:.4f}, p*(C(0.5))={c05_33:.4f}, p*(C(0.9))={c09_33:.4f}, Renyi2_D={-math.log(eq33)/3:.5f}")
    # Check C_5^4 keyed-flat control!
    pkf = c5_keyed_flat_4d_p()
    mkf = float(pkf @ matvec_W(pkf, build_W1(5, U5 * 1.081163), 4))
    qskf = pkf / mkf
    print(f"  C_5^4 kf (r=1.081): E[q_stay]={float(np.sum(pkf * qskf)):.6f}, p*(C(0.9))={float(np.sum(pkf[qskf >= 0.9])):.6f}")
    return dict(markov=markov_rows, i33_s060=dict(eq_stay=eq33, c05=c05_33, c09=c09_33))


def main() -> None:
    t0 = time.monotonic()
    res = {
        "probe1": probe1_t1_arch1_constants(),
        "probe2": probe2_t1_arch2_qh_schur(),
        "probe3": probe3_t2_c5_1_gamma_k(),
        "probe4": probe4_t2_c5_2_qstay_markov(),
    }
    res["runtime_s"] = round(time.monotonic() - t0, 3)
    OUT_JSON.write_text(json.dumps(res, indent=2) + "\n")
    print(f"\nSaved {OUT_JSON.name} | Total runtime: {res['runtime_s']:.2f}s")


if __name__ == "__main__":
    main()
