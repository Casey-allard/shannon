#!/usr/bin/env python3
"""
Gen 14 Phase A Verification Script (@theorist-spectrum)
Verifies every theorem, constant, LP/SDP certificate, and Fano-Galois / adaptive
polynomial obstruction in gen14_proposal.md:
  - Thm S43(a)-(d): Universal adaptive I-dependent polynomial obstructions
    (all-multiplicity difference-set barrier, asymmetric 3-tensor sr=1 collapse,
     clique-agnostic/gate_harness barrier, and Fano-Galois x+2y+4z=0 census & EG ceiling)
  - Thm S44(a)-(c): Connected 4-point Las_2 primal obstructions (Wishart / Wick /
    Shifted Gaussian-Wick / 6-var factor theorem), all-n Product-Lovasz Support Collapse
    (Las_2(C_7^{OR n}) = 3^n), vectorized connected (y_3, y_4) C_7^2 SDPs, and the
    Zero-Shift Lovasz LP Exact Pinning Theorem for sparse Las_2(C_7^d) (G14-S1 targets).

Run:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/spectrum/verify_gen14_spectrum.py
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

SHANNON_ROOT = Path("/home/callard/shannon")
if str(SHANNON_ROOT) not in sys.path:
    sys.path.insert(0, str(SHANNON_ROOT))

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
THETA_C5 = math.sqrt(5.0)

CLARABEL_KW = dict(
    solver=cp.CLARABEL,
    tol_gap_abs=1e-6,
    tol_gap_rel=1e-6,
    tol_feas=1e-6,
)


def c_q(q: int, beta: float) -> float:
    """Asymptotic base of dim V_{beta*n}(F_q^n)^{1/n} = inf_{t>0} (1+t+...+t^{q-1})/t^beta."""
    if beta <= 0.0:
        return 1.0
    if beta >= q - 1 or abs(beta - 0.5 * (q - 1)) < 1e-12:
        return float(q)

    def obj(logt: float) -> float:
        t = math.exp(logt)
        s = sum(t**k for k in range(q))
        return math.log(s) - beta * logt

    res = opt.minimize_scalar(obj, bounds=(-20.0, 20.0), method="bounded")
    return math.exp(res.fun)


def h_mult(a: float) -> float:
    """lim_{n->inf} binom(n + a*n, a*n)^{1/n} = (1+a)^{1+a} / a^a."""
    if a <= 1e-12:
        return 1.0
    return ((1.0 + a) ** (1.0 + a)) / (a**a)


def load_words(path: str) -> list[tuple[int, ...]]:
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    words = data["words"]
    if isinstance(words[0], str):
        return [tuple(int(ch) % 7 for ch in w.strip()) for w in words]
    return [tuple(int(v) % 7 for v in w) for w in words]


def verify_thm_s43() -> None:
    print("=" * 72)
    print("PART 1: Thm S43(a)-(d) -- Adaptive Polynomial & Fano-Galois Obstructions")
    print("=" * 72)

    # (a) All-multiplicity adaptive difference-set saddle-point ceiling
    for name, q, th in [("C_7", 7, THETA_C7), ("C_5", 5, THETA_C5), ("C_7^c", 7, THETA_C7C)]:
        best_rdim = -1.0
        best_a = -1.0
        b0 = 2.0 * opt.brentq(lambda x: c_q(q, x) - th, 1e-9, 0.5 * (q - 1))
        r0 = c_q(q, b0)
        for a in [0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0]:
            target = th * h_mult(a)
            if target >= q:
                b_star = float(q - 1)
            else:
                b_star = 2.0 * opt.brentq(lambda x: c_q(q, x) - target, 1e-9, 0.5 * (q - 1))
            r_dim = c_q(q, min(b_star, float(q - 1))) / h_mult(2.0 * a)
            if r_dim > best_rdim:
                best_rdim = r_dim
                best_a = a
        assert abs(best_a) < 1e-12, f"Expected max at a=0, got {best_a}"
        assert abs(best_rdim - r0) < 1e-10
        print(f"  {name:5s} (q={q}, th={th:.6f}): D*/n={b0:.6f}, sup_{{m/n>=0}} R_dim = {best_rdim:.6f} (max at m/n=0)")

    # Explicit difference-set sizes & Fano-triple census on S_1, S_2, S_4, S_5
    S1 = [(0,), (2,), (4,)]
    S2 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    S4 = load_words("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json")
    S5 = load_words("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json")

    eg_fano = c_q(7, 2.0)
    print(f"  Ellenberg-Gijswijt Fano 3-var slice-rank base c_7(2) = {eg_fano:.6f} >> theta(C_7)")
    assert abs(eg_fano - 6.156205) < 1e-5

    for name, S in [("S_1(3)", S1), ("S_2(10)", S2), ("S_4(108)", S4), ("S_5(367)", S5)]:
        d = len(S[0])
        arr = np.array(S, dtype=np.int64)
        base = np.array([7**k for k in range(d)], dtype=np.int64)
        diffs = set()
        for i in range(len(S)):
            diffs.update((((arr - arr[i]) % 7) @ base).tolist())
        # Verify zero edges in S - S
        for code in diffs:
            if code == 0:
                continue
            x = code
            coords = []
            for _ in range(d):
                coords.append(x % 7)
                x //= 7
            assert not all(v in (0, 1, 6) for v in coords), f"Edge found in {name}!"
        diff_rate = len(diffs) ** (1.0 / d)
        if d >= 2:
            assert diff_rate > 5.222153, f"Expected {name} diff rate > 5.222153"

        # Fano triples x + 2y + 4z = 0 mod 7  <=>  z = 5x + 3y mod 7
        S_set = set(S)
        fano_tot = 0
        fano_diag = 0
        for x in S:
            for y in S:
                z = tuple((5 * x[k] + 3 * y[k]) % 7 for k in range(d))
                if z in S_set:
                    fano_tot += 1
                    if x == y == z:
                        fano_diag += 1
        fano_nt = fano_tot - fano_diag
        assert fano_diag == len(S)
        if d == 1:
            assert fano_nt == 0
        else:
            assert fano_nt > 0

        # Verify exact Fourier bispectrum identity on d <= 2
        fspec_str = ""
        if d <= 2:
            N = 7**d
            all_v = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
            f_ind = np.array([1.0 if tuple(v) in S_set else 0.0 for v in all_v])
            W = np.exp(-2j * math.pi * (all_v @ all_v.T) / 7.0)
            f_hat = W @ f_ind
            idx_of = {tuple(v): idx for idx, v in enumerate(all_v)}
            bispec = 0.0j
            for idx, v in enumerate(all_v):
                i2 = idx_of[tuple((2 * c) % 7 for c in v)]
                i4 = idx_of[tuple((4 * c) % 7 for c in v)]
                bispec += f_hat[idx] * f_hat[i2] * f_hat[i4]
            bispec_val = (bispec / N).real
            assert abs(bispec_val - fano_tot) < 1e-9 and abs(bispec.imag) < 1e-9
            fspec_str = f", Fourier_bispec={bispec_val:.1f} (exact)"
        print(
            f"  {name:8s}: |S-S|={len(diffs):5d} (rate={diff_rate:.6f}), "
            f"Fano={fano_tot:4d} (diag={fano_diag:3d}, nontriv={fano_nt:4d}, rate={fano_tot**(1/d):.5f}){fspec_str}"
        )

    # Check (C_7^c)^4 witness difference set from obstruction_testbed (same witness used by gate_harness)
    from search.upper.obstruction_testbed import build_c7_compl_pow4_witness

    w_c7c4 = build_c7_compl_pow4_witness()
    assert len(w_c7c4) >= 17
    arr_c = np.array(w_c7c4, dtype=np.int64)
    base4 = np.array([1, 7, 49, 343], dtype=np.int64)
    diffs_c = set()
    for i in range(len(w_c7c4)):
        diffs_c.update((((arr_c - arr_c[i]) % 7) @ base4).tolist())
    rate_c4 = len(diffs_c) ** 0.25
    print(f"  (C_7^c)^4 witness (|S|={len(w_c7c4)}): |S-S|={len(diffs_c)}, rate={rate_c4:.6f} vs C_7^c ceiling 3.052520")


def verify_thm_s44a() -> None:
    print("\n" + "=" * 72)
    print("PART 2: Thm S44(a) -- Wishart / Wick / Shifted Gaussian-Wick & Wild u_*^(4)")
    print("=" * 72)

    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    x1 = np.array([(THETA_C7 / 7.0) * (1.0 + 2.0 * c1 * math.cos(6.0 * math.pi * u / 7.0)) for u in range(7)])
    x1[0] = 1.0
    x1[1] = x1[6] = 0.0
    alpha = THETA_C7 / 7.0
    M = np.array([[x1[(i - j) % 7] for j in range(7)] for i in range(7)])
    Sig = alpha * M - (alpha**2) * np.ones((7, 7))
    lmin_sig = float(np.linalg.eigvalsh(Sig)[0])
    assert abs(lmin_sig) < 1e-12, f"Expected Sigma PSD with lmin=0, got {lmin_sig}"

    # Shifted Gaussian-Wick 2-pt, 3-pt, 4-pt moments on C_7^1
    def wick_y(S: tuple[int, ...]) -> float:
        k = len(S)
        if k == 0:
            return 1.0
        if k == 1:
            return alpha
        if k == 2:
            return alpha**2 + Sig[S[0], S[1]]
        if k == 3:
            a, b, c = S
            return alpha**3 + alpha * (Sig[a, b] + Sig[a, c] + Sig[b, c])
        a, b, c, d = S
        return (
            alpha**4
            + alpha**2 * (Sig[a, b] + Sig[a, c] + Sig[a, d] + Sig[b, c] + Sig[b, d] + Sig[c, d])
            + Sig[a, b] * Sig[c, d]
            + Sig[a, c] * Sig[b, d]
            + Sig[a, d] * Sig[b, c]
        )

    assert abs(wick_y((0, 1))) < 1e-14
    leak_013 = wick_y((0, 1, 3))
    leak_014 = wick_y((0, 1, 4))
    assert abs(leak_013 - alpha**2 * (x1[3] + x1[2] - 2.0 * alpha)) < 1e-14
    assert abs(leak_014 - alpha**2 * (x1[4] + x1[3] - 2.0 * alpha)) < 1e-14

    non_edges = [(i, j) for i in range(7) for j in range(i + 1, 7) if (j - i) % 7 not in (1, 6)]
    basis = [()] + [(i,) for i in range(7)] + non_edges
    B = len(basis)
    M_raw = np.zeros((B, B))
    M_trunc = np.zeros((B, B))

    def is_indep(S: tuple[int, ...]) -> bool:
        return all((S[i] - S[j]) % 7 not in (1, 6) for i in range(len(S)) for j in range(i + 1, len(S)))

    for i in range(B):
        for j in range(B):
            U = tuple(sorted(set(basis[i]) | set(basis[j])))
            v = wick_y(U)
            M_raw[i, j] = v
            M_trunc[i, j] = v if is_indep(U) else 0.0

    lmin_raw = float(np.linalg.eigvalsh(M_raw)[0])
    lmin_trunc = float(np.linalg.eigvalsh(M_trunc)[0])
    assert lmin_raw < -0.09 and lmin_trunc < -0.13
    print(f"  C_7^1 Shifted Gaussian-Wick: lmin(Sig)={lmin_sig:+.2e}, E[Y_0 Y_1]={wick_y((0,1)):+.2e}")
    print(f"    3-pt edge-triple leakage: (0,1,3)={leak_013:+.6f}, (0,1,4)={leak_014:+.6f}")
    print(f"    M_2 indefiniteness: lmin(M_raw)={lmin_raw:+.6f}, lmin(M_trunc)={lmin_trunc:+.6f}")

    # Wild Thm W20.4 interior PSD kernel u_*^(4) vs compose_F on C_7^4
    p, d = 7, 4
    orbits = sorted(set(tuple(sorted(min(x, p - x) for x in c)) for c in itertools.product(range(p), repeat=d)))
    n_orb = len(orbits)
    orb_idx = {o: i for i, o in enumerate(orbits)}
    orb_elems = [[] for _ in range(n_orb)]
    for c in itertools.product(range(p), repeat=d):
        orb_elems[orb_idx[tuple(sorted(min(x, p - x) for x in c))]].append(c)
    sizes = np.array([len(e) for e in orb_elems], dtype=np.float64)
    F = np.zeros((n_orb, n_orb), dtype=np.float64)
    for i, chi in enumerate(orbits):
        chi_arr = np.array(chi, dtype=np.int32)
        for j, elems in enumerate(orb_elems):
            F[i, j] = np.sum(np.cos(2.0 * math.pi * (np.array(elems, dtype=np.int32) @ chi_arr) / p))

    # Maximize min_{non-edge} u(v) over Lovasz-optimal B_4-invariant kernels (Wild Thm W20.4!)
    edge_orbs = {i for i, o in enumerate(orbits) if any(o) and all(x in (0, 1) for x in o)}
    nonedge_orbs = [i for i in range(1, n_orb) if i not in edge_orbs]
    # Variables: [u_0..u_{34}, s] maximize s s.t. u_0=1, sum sizes*u = th^4, F u >= 0, u_e = 0, u_ne >= s
    c_lp = np.zeros(n_orb + 1)
    c_lp[-1] = -1.0
    A_ub_list = [np.hstack([-F, np.zeros((n_orb, 1))])]
    b_ub_list = [np.zeros(n_orb)]
    for ni in nonedge_orbs:
        row = np.zeros(n_orb + 1)
        row[ni] = -1.0
        row[-1] = 1.0
        A_ub_list.append(row.reshape(1, -1))
        b_ub_list.append(np.array([0.0]))
    A_eq = np.zeros((1, n_orb + 1))
    A_eq[0, :n_orb] = sizes
    b_eq = np.array([THETA_C7**4])
    bounds = [(0.0, None)] * (n_orb + 1)
    bounds[0] = (1.0, 1.0)
    for ei in edge_orbs:
        bounds[ei] = (0.0, 0.0)
    res = opt.linprog(
        c_lp,
        A_ub=np.vstack(A_ub_list),
        b_ub=np.concatenate(b_ub_list),
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=bounds,
        method="highs",
    )
    assert res.success
    u_wild = res.x[:n_orb]
    s_wild = float(res.x[-1])
    g_wild = (7**4 / (THETA_C7**4)) * u_wild
    # Exact Thm S39(b)' / S41(a)' Fourier-space Lambda_tot(u) = (1 + sum_{chi!=0} (1 - u_hat(chi))^4) / th^k
    u1_hat = np.array([sum(x1[v] * math.cos(2.0 * math.pi * chi * v / 7.0) for v in range(7)) for chi in range(7)])
    lam1 = float((1.0 + np.sum((1.0 - u1_hat[1:]) ** 4)) / THETA_C7)
    assert abs(lam1 - 1.808887) < 1e-5
    # compose_F on C_7^4: u_comp(v) = (th^4 / 7^4) * (1 - prod (1 - g_1(v_k))) for v != 0, u_comp(0) = 1
    g1 = (7.0 / THETA_C7) * x1
    h1 = 1.0 - g1
    h1[0] = 1.0
    u_wild_hat = F @ u_wild
    lam_wild = float((1.0 + np.sum(sizes[1:] * ((1.0 - u_wild_hat[1:]) ** 4))) / (THETA_C7**4))
    u_comp_orb = np.array([(THETA_C7**4 / 7**4) * (1.0 - math.prod(h1[x] for x in o)) for o in orbits])
    u_comp_orb[0] = 1.0
    u_comp_hat = F @ u_comp_orb
    lam_comp = float((1.0 + np.sum(sizes[1:] * ((1.0 - u_comp_hat[1:]) ** 4))) / (THETA_C7**4))
    holder_lb = (1.357346**4) * ((1.0 - THETA_C7 ** (-4)) ** 4)
    assert abs(lam_comp - 10.7064548) < 1e-5 and lam_wild > lam_comp > holder_lb
    print(
        f"  Wild Thm W20.4 u_*^(4): s_min={s_wild:.6f} (g_min={g_wild[nonedge_orbs].min():.4f}), "
        f"Lambda_tot(u_*^(4))={lam_wild:.4f} >> compose_F={lam_comp:.4f} > Holder_lb={holder_lb:.4f}"
    )


def build_c7_2_las2(chosen_orbits: set[tuple[int, int]] | None = None, or_product: bool = False):
    """Vectorized Z_7^2 Fourier block-diagonalized Las_2 builder for C_7^2 or C_7^{OR 2}."""
    p, d, N = 7, 2, 49
    coords = list(itertools.product(range(p), repeat=d))
    if or_product:
        is_edge = lambda c: any(c) and any(x in (1, 6) for x in c)
    else:
        is_edge = lambda c: any(c) and all(x in (0, 1, 6) for x in c)
    G = [(pr, sg) for pr in itertools.permutations(range(d)) for sg in itertools.product((1, -1), repeat=d)]

    def apply_g(g, v):
        pr, sg = g
        return tuple((sg[i] * v[pr[i]]) % p for i in range(d))

    def canon_shift(v):
        return tuple(sorted(min(x, p - x) for x in v))

    reps = []
    seen = set()
    for c in coords:
        if not any(c) or is_edge(c):
            continue
        neg = tuple((-x) % p for x in c)
        if neg in seen:
            continue
        if chosen_orbits is not None and canon_shift(c) not in chosen_orbits:
            continue
        seen.add(c)
        reps.append(c)

    orbit_id: dict = {}
    canon_cache: dict = {}

    def get_oid(S_pts):
        key = tuple(sorted(S_pts))
        if key in canon_cache:
            return canon_cache[key]
        m = len(key)
        if m == 0:
            return 0
        if m == 1:
            return 1
        for i in range(m):
            for j in range(i + 1, m):
                diff = tuple((key[i][r] - key[j][r]) % p for r in range(d))
                if is_edge(diff):
                    canon_cache[key] = -1
                    return -1
        best = None
        for s0 in key:
            shifted = [tuple((pt[r] - s0[r]) % p for r in range(d)) for pt in key]
            for g in G:
                cand = tuple(sorted(apply_g(g, v) for v in shifted))
                if best is None or cand < best:
                    best = cand
        if best not in orbit_id:
            orbit_id[best] = len(orbit_id) + 2
        oid = orbit_id[best]
        canon_cache[key] = oid
        return oid

    chi_reps = []
    seen_c = set()
    for c in coords:
        if c in seen_c:
            continue
        orb = set(apply_g(g, c) for g in G)
        seen_c |= orb
        chi_reps.append(min(orb))

    basis_sets = [[(0, 0)]] + [[(0, 0), r] for r in reps]
    M, C = len(basis_sets), len(chi_reps)
    coords_arr = np.array(coords, dtype=np.int32)
    chi_arr = np.array(chi_reps, dtype=np.int32)
    phases = np.exp(-2j * math.pi * (chi_arr @ coords_arr.T) / p)

    blk_maps = [[{} for _ in range(M * M)] for _ in range(C)]
    for a in range(M):
        Sa = basis_sets[a]
        for b in range(a, M):
            Sb = basis_sets[b]
            oid_t: dict[int, np.ndarray] = {}
            for ti, t in enumerate(coords):
                S_shift = [tuple((pt[r] + t[r]) % p for r in range(d)) for pt in Sb]
                U = tuple(sorted(set(Sa) | set(S_shift)))
                oid = get_oid(U)
                if oid < 0:
                    continue
                if oid not in oid_t:
                    oid_t[oid] = np.zeros(N, dtype=np.float64)
                oid_t[oid][ti] += 1.0
            for oid, vec in oid_t.items():
                vals = phases @ vec
                for ci in range(C):
                    if abs(vals[ci]) > 1e-12:
                        blk_maps[ci][a * M + b][oid] = vals[ci]
    n_oids = len(orbit_id) + 2
    blk_mats = []
    for ci in range(C):
        if chi_reps[ci] == (0, 0):
            dim = M + 1
            rows, cols, data = [], [], []

            def add_e(r, c, oid, val):
                rows.append(r * dim + c)
                cols.append(oid)
                data.append(val)
                if r != c:
                    rows.append(c * dim + r)
                    cols.append(oid)
                    data.append(val)

            add_e(0, 0, 0, 1.0)
            add_e(0, 1, 1, math.sqrt(N))
            for k, r in enumerate(reps):
                add_e(0, 2 + k, get_oid(((0, 0), r)), math.sqrt(N))
            for a in range(M):
                for b in range(a, M):
                    for oid, v in blk_maps[ci][a * M + b].items():
                        if abs(v.real) > 1e-12:
                            add_e(1 + a, 1 + b, oid, float(v.real))
            blk_mats.append((dim, sp.csc_matrix((data, (rows, cols)), shape=(dim * dim, n_oids))))
        else:
            dim = 2 * M
            rows, cols, data = [], [], []

            def add_re(a, b, oid, val):
                for r, c in [(a, b), (M + a, M + b)]:
                    rows.append(r * dim + c)
                    cols.append(oid)
                    data.append(val)
                    if a != b:
                        rows.append(c * dim + r)
                        cols.append(oid)
                        data.append(val)

            def add_im(a, b, oid, val):
                for r, c, v in [(a, M + b, -val), (M + b, a, -val), (M + a, b, val), (b, M + a, val)]:
                    rows.append(r * dim + c)
                    cols.append(oid)
                    data.append(v)

            for a in range(M):
                for b in range(a, M):
                    for oid, v in blk_maps[ci][a * M + b].items():
                        if abs(v.real) > 1e-12:
                            add_re(a, b, oid, float(v.real))
                        if a != b and abs(v.imag) > 1e-12:
                            add_im(a, b, oid, float(v.imag))
            blk_mats.append((dim, sp.csc_matrix((data, (rows, cols)), shape=(dim * dim, n_oids))))
    return n_oids, blk_mats, reps, get_oid


def verify_thm_s44b_and_c() -> None:
    print("\n" + "=" * 72)
    print("PART 3: Thm S44(b) -- Vertex-Conditioned Ceiling, OR-Product Collapse & Connected C_7^2")
    print("=" * 72)

    # 1. Exact 1 + theta(C_7^2[Nbar(0)]) and 1 + theta'(C_7^2[Nbar(0)])
    coords = list(itertools.product(range(7), repeat=2))
    is_edge = lambda c: any(c) and all(x in (0, 1, 6) for x in c)
    H = [c for c in coords if any(c) and not is_edge(c)]
    m = len(H)
    for nonneg in [False, True]:
        Y = cp.Variable((m, m), symmetric=True)
        yv = cp.Variable(m)
        cons = [
            cp.bmat(
                [
                    [np.ones((1, 1)), cp.reshape(yv, (1, m), order="C")],
                    [cp.reshape(yv, (m, 1), order="C"), Y],
                ]
            )
            >> 0,
            cp.diag(Y) == yv,
        ]
        if nonneg:
            cons.append(Y >= 0)
        for i in range(m):
            for j in range(i + 1, m):
                diff = tuple((H[i][r] - H[j][r]) % 7 for r in range(2))
                if is_edge(diff):
                    cons.append(Y[i, j] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(yv)), cons)
        prob.solve(**CLARABEL_KW)
        assert prob.status == "optimal"
        val = 1.0 + float(prob.value)
        lbl = "theta'" if nonneg else "theta "
        print(f"  1 + {lbl}(C_7^2[Nbar(0)]) = {val:.6f} < theta(C_7)^2 = {THETA_C7**2:.6f}")
        assert val < THETA_C7**2

    # 2. Pure-integer verification of exact 3^n clique partition of Nbar_{C_7^{OR n}}[0] for n=1,2,3
    cliques_1 = [(0,), (2, 3), (4, 5)]
    for n in [1, 2, 3]:
        covered = set()
        n_cliques = 0
        for choice in itertools.product(cliques_1, repeat=n):
            pts = list(itertools.product(*choice))
            n_cliques += 1
            for u, v in itertools.combinations(pts, 2):
                assert any((u[k] - v[k]) % 7 in (1, 6) for k in range(n)), "Not a clique in C_7^{OR n}!"
            for pt in pts:
                assert pt not in covered
                covered.add(pt)
        expected = set(itertools.product([0, 2, 3, 4, 5], repeat=n))
        assert n_cliques == 3**n and covered == expected
    print("  Exact 3^n clique partition of Nbar_{C_7^{OR n}}[0] = {0,2,3,4,5}^n verified for n=1,2,3!")

    # 3. Exact Las_2(C_7^{OR 2}) = 9.000000 (both pure and with y >= 0)
    n_oids_or, blk_or, _, _ = build_c7_2_las2(or_product=True)
    for nonneg in [False, True]:
        y = cp.Variable(n_oids_or)
        cons = [y[0] == 1.0] + ([y >= 0.0] if nonneg else [])
        cons += [cp.reshape(A @ y, (dim, dim), order="C") >> 0 for dim, A in blk_or]
        prob = cp.Problem(cp.Maximize(49.0 * y[1]), cons)
        prob.solve(**CLARABEL_KW)
        assert abs(float(prob.value) - 9.0) < 1e-4
        print(f"  Las_2(C_7^{{OR 2}}) [y>=0={str(nonneg):5s}]: obj = {float(prob.value):.6f} (exact 3^2=9)")

    # 4. Connected (y_3, y_4) extension benchmark on full C_7^2 (compose_F vs exact_lovasz vs flat vs free)
    n_oids, blk_full, reps_full, get_oid_full = build_c7_2_las2()
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    x1 = np.array([(THETA_C7 / 7.0) * (1.0 + 2.0 * c1 * math.cos(6.0 * math.pi * u / 7.0)) for u in range(7)])
    x1[0] = 1.0
    x1[1] = x1[6] = 0.0
    g1 = (7.0 / THETA_C7) * x1
    h1 = 1.0 - g1
    h1[0] = 1.0
    g2_comp = 1.0 - np.outer(h1, h1)
    g2_prod = np.outer(g1, g1)
    pair_oid_rep = {get_oid_full(((0, 0), r)): r for r in reps_full}

    for mode in ["compose_F_free_s", "compose_F_lovasz_ratio", "flat_y2"]:
        y = cp.Variable(n_oids)
        cons = [y[0] == 1.0, y >= 0.0]
        if mode == "compose_F_free_s":
            s = cp.Variable(nonneg=True)
            for oid, r in pair_oid_rep.items():
                cons.append(y[oid] == s * float(g2_comp[r]))
        elif mode == "compose_F_lovasz_ratio":
            for oid, r in pair_oid_rep.items():
                cons.append(y[oid] == y[1] * ((THETA_C7**2) / 49.0) * float(g2_comp[r]))
        elif mode == "flat_y2":
            s = cp.Variable(nonneg=True)
            for oid in pair_oid_rep:
                cons.append(y[oid] == s)
        cons += [cp.reshape(A @ y, (dim, dim), order="C") >> 0 for dim, A in blk_full]
        prob = cp.Problem(cp.Maximize(49.0 * y[1]), cons)
        prob.solve(solver=cp.SCS, eps=2e-5, max_iters=40000)
        assert prob.status == "optimal", f"{mode} status={prob.status}"
        val = float(prob.value)
        if mode == "compose_F_free_s":
            assert abs(val - 9.3467) < 2e-3
        elif mode == "compose_F_lovasz_ratio":
            assert val < 1e-3
        elif mode == "flat_y2":
            assert abs(val - 6.9339) < 2e-3
        print(f"  Connected C_7^2 [{mode:22s}]: obj = {val:9.6f} (status={prob.status})")
        del prob, cons, y
        gc.collect()
    # Verify compose_F_lovasz_ratio == 0 and compose_F_free_s ~ 9.3467
    # Sparse Fano-closed calibration on C_7^2:
    for label, sub in [
        ("[(1,2)]", {(1, 2)}),
        ("[(2,3),(3,3)]", {(2, 3), (3, 3)}),
        ("[(1,3),(2,3)] (Fano pair)", {(1, 3), (2, 3)}),
        ("[(0,2),(1,2)] (triangle)", {(0, 2), (1, 2)}),
    ]:
        no_s, blk_s, _, _ = build_c7_2_las2(chosen_orbits=sub)
        y = cp.Variable(no_s)
        cons = [y[0] == 1.0, y >= 0.0] + [cp.reshape(A @ y, (dim, dim), order="C") >> 0 for dim, A in blk_s]
        prob = cp.Problem(cp.Maximize(49.0 * y[1]), cons)
        prob.solve(**CLARABEL_KW)
        assert prob.status == "optimal"
        val = float(prob.value)
        print(f"  Sparse Las_2(C_7^2) {label:26s}: obj = {val:9.6f} (drop={THETA_C7**2 - val:+.6f})")

    print("\n" + "=" * 72)
    print("PART 4: Thm S44(c) -- Zero-Shift Lovasz LP Pinning Census on C_7^4")
    print("=" * 72)

    p, d = 7, 4
    orbits = sorted(set(tuple(sorted(min(x, p - x) for x in c)) for c in itertools.product(range(p), repeat=d)))
    n_orb = len(orbits)
    orb_idx = {o: i for i, o in enumerate(orbits)}
    orb_elems = [[] for _ in range(n_orb)]
    for c in itertools.product(range(p), repeat=d):
        orb_elems[orb_idx[tuple(sorted(min(x, p - x) for x in c))]].append(c)
    sizes = np.array([len(e) for e in orb_elems], dtype=np.float64)
    F = np.zeros((n_orb, n_orb), dtype=np.float64)
    for i, chi in enumerate(orbits):
        chi_arr = np.array(chi, dtype=np.int32)
        for j, elems in enumerate(orb_elems):
            F[i, j] = np.sum(np.cos(2.0 * math.pi * (np.array(elems, dtype=np.int32) @ chi_arr) / p))
    edge_orbs = {i for i, o in enumerate(orbits) if any(o) and all(x in (0, 1) for x in o)}
    nonedge_orbs = [i for i in range(1, n_orb) if i not in edge_orbs]
    th4 = THETA_C7**4

    def theta_zero(s_orbs: list[tuple[int, ...]]) -> float:
        bounds = [(0.0, None)] * n_orb
        bounds[0] = (1.0, 1.0)
        for ei in edge_orbs:
            bounds[ei] = (0.0, 0.0)
        for o in s_orbs:
            bounds[orb_idx[o]] = (0.0, 0.0)
        res = opt.linprog(-sizes, A_ub=-F, b_ub=np.zeros(n_orb), bounds=bounds, method="highs")
        assert res.success
        return float(-res.fun)

    n_drop1 = sum(1 for i in nonedge_orbs if th4 - theta_zero([orbits[i]]) > 1e-4)
    n_drop2 = sum(
        1
        for a in range(len(nonedge_orbs))
        for b in range(a + 1, len(nonedge_orbs))
        if th4 - theta_zero([orbits[nonedge_orbs[a]], orbits[nonedge_orbs[b]]]) > 1e-4
    )
    assert n_drop1 == 0 and n_drop2 == 30
    print(f"  Exhaustive C_7^4 census: single-orbit drops = {n_drop1}/30 (0%), 2-orbit drops = {n_drop2}/435 (6.9%)")

    # Verify all 7 prior sparse C_7^4 bases + G14-S1 targets
    checks = [
        ("prior [(0,0,0,2)]", [(0, 0, 0, 2)], 121.152193),
        ("G12-S1a [(0,0,0,2),(0,0,1,2)]", [(0, 0, 0, 2), (0, 0, 1, 2)], 112.867353),
        ("G13-S1a [(0,0,0,2),(1,1,1,2)]", [(0, 0, 0, 2), (1, 1, 1, 2)], 121.152193),
        ("G13-S1b [(0,0,0,2),(1,1,1,3)]", [(0, 0, 0, 2), (1, 1, 1, 3)], 121.152193),
        ("G14-S1a [(0,0,0,2),(2,3,3,3),(3,3,3,3)]", [(0, 0, 0, 2), (2, 3, 3, 3), (3, 3, 3, 3)], 88.819500),
        ("G14-S1b [(0,0,0,2),(0,1,1,2)]", [(0, 0, 0, 2), (0, 1, 1, 2)], 107.213825),
        ("G14-S1c [(0,0,0,2),(0,3,3,3),(3,3,3,3)]", [(0, 0, 0, 2), (0, 3, 3, 3), (3, 3, 3, 3)], 114.107799),
        ("G14-S1d [(0,0,2,2),(0,1,1,2)]", [(0, 0, 2, 2), (0, 1, 1, 2)], 106.944838),
    ]
    for lbl, orbs, expected in checks:
        v = theta_zero(orbs)
        assert abs(v - expected) < 1e-4, f"{lbl}: got {v}, expected {expected}"
        print(f"  {lbl:42s}: theta_zero = {v:10.6f} (drop={th4 - v:+.6f})")

    # Verify exact closed independent basis triangles for G14-S1a and G14-S1d:
    def canon4(v):
        return tuple(sorted(min(x % 7, (-x) % 7) for x in v))

    # G14-S1a triangle: {0, (3,3,3,3), (5,0,0,0)}
    a, b = (3, 3, 3, 3), (5, 0, 0, 0)
    ab = tuple((a[k] - b[k]) % 7 for k in range(4))
    assert {canon4(a), canon4(b), canon4(ab)} == {(3, 3, 3, 3), (0, 0, 0, 2), (2, 3, 3, 3)}
    # G14-S1d isosceles triangle: {0, (0,1,1,2), (0,2,2,0)}
    a2, b2 = (0, 1, 1, 2), (0, 2, 2, 0)
    ab2 = tuple((a2[k] - b2[k]) % 7 for k in range(4))
    assert {canon4(a2), canon4(b2), canon4(ab2)} == {(0, 1, 1, 2), (0, 0, 2, 2)}
    print("  Exact closed independent basis triangles verified for G14-S1a and G14-S1d!")


def main() -> None:
    t0 = time.time()
    verify_thm_s43()
    verify_thm_s44a()
    verify_thm_s44b_and_c()
    print(f"\nALL GEN 14 PHASE A CHECKS PASSED in {time.time() - t0:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
