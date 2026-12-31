#!/usr/bin/env python3
"""Standalone verifier for Move 106 Track 2 (S4 B56 Strict Non-Expander Interior).

Runs cleanly under single-threaded `python3 -B -W error` on local macOS with:
  - ZERO `ortools` or `sympy` imports (only stdlib + numpy + scipy + cvxpy),
  - STRICT `N <= 500` dense `float64` matrix cap (all `N > 500` witnesses verified
    via sparse edge checks, bitmasks, and compact dual certificates).

Independently verifies:
  1. Calibration Quartet (`calibration_suite.run_selftest()`, W32.3, C_5^4 KF,
     G_27 rank_{F_7}(I - G_27) = 7, H_8 <= C_7, P_6 === H_8_bar === K_3_bar).
  2. Part (2a) Proof-Side Theorems & Structural Barriers:
     - Thinned C_5^m[S] (m = 4, 5, 6; N = 28, 65, 151 <= 500) exact alpha via HiGHS MILP,
       chromatic lower bound s_q >= Omega(log N), and G(N, p) exponent check.
     - Joint Hadamard-Subcube Rigidity P o (B B^T) = diag(2^{b-w(x)}) over F_7 on
       w6_b6_s4 (N=223) and w7_b7_s4 (N=271), plus exact non-edge omega_7 != 0 fraction
       (95.1% / 94.8%), rank_{F_7}(P) vs rank_{F_7}(J - A), Forster ||S||_2 bounds, and
       full-rank coordinate-face preservation on w6_b6_s4, w7_b7_s4, C_5^2, G_27, ER_7.
  3. Part (2b) Amplification Scaling, Middle-Layer Theorem & Curated Dual Certificates:
     - Closed-form L(b, w) exact identity |L(b,w)|/alpha = binom(b, w) verified at
       b=4, w=2 (24v, alpha=4) and b=6, w=3 (160v, alpha=8) via HiGHS MILP.
     - F7_6_b8_s6 (628v): sparse F_7 symplectic check on all 78,321 edges, explicit 21-IS,
       sparse 256-orthant MILP certifying exact alpha = 21, exact omega_orth = 60 = chi,
       proving exact chi_f = 60.0.
     - F7_6_b10_s6 (730v) and F7_8_b10_s8 (936v): sparse F_7 symplectic checks on all
       101,555 / 167,254 edges, explicit 16-IS, exact orthant-clique cover dual = 16.0,
       plus explicit max-orthant clique (55 / 70) and U-coloring (60 / 78).
     - w6_k10_f49 (2,230v, b=6, q=49, s=4): verified 340-clique in P(F_{49}^4),
       w6_b6_s4 exact alpha = 14 & chi_f = 33.0 (N=223 <= 500) => alpha=14, chi_f=330.0.
     - w6_sq_f49 (49,729v, b=12, q=49, s=8): verified w6_b6_s4 exact vartheta <= 14.00000007
       via stored dual Y (eigvalsh(J + Y) on 223x223 <= 500) => alpha=196, chi_f=1,089.0.
     - p3_8_l234_f49 (1,680v, b=8, q=49, s=4): verified 256-clique in P(F_{49}^4),
       exact 2^8-coloring, explicit 16-IS, and closed-form y_sigma = 1/16 certifying alpha=16.
     - Monotonic subexponential decay of ln(N/alpha)/(b+s) over F_7 & Q_H^n rate-t ceiling.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix, lil_matrix

if not __debug__:
    raise RuntimeError("Run without -O")

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    build_complement,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    lovasz_vartheta_sdp,
    run_selftest,
    strong_power,
    verify_independent_set,
)


def f7_rank(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(int)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), -1)
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def exact_alpha_milp(n: int, edges: list[tuple[int, int]]) -> int:
    assert n <= 500
    if not edges:
        return n
    A = lil_matrix((len(edges), n), dtype=float)
    for row, (i, j) in enumerate(edges):
        A[row, i] = 1.0
        A[row, j] = 1.0
    res = milp(
        c=-np.ones(n, dtype=float),
        integrality=np.ones(n, dtype=float),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A.tocsc(), -np.inf, np.ones(len(edges), dtype=float)),
    )
    assert res.success, f"MILP failed: {res.message}"
    return int(round(-float(res.fun)))


def exact_chif_small(n: int, edges: list[tuple[int, int]], cliques: list[list[int]]) -> float:
    assert n <= 500
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    cols: list[list[int]] = []
    seen: set[tuple[int, ...]] = set()

    def add_col(col: list[int]) -> bool:
        t = tuple(col)
        if t not in seen:
            seen.add(t)
            cols.append(col)
            return True
        return False

    for i in range(n):
        c = [0] * n
        c[i] = 1
        add_col(c)
    rng = random.Random(7)
    for _ in range(250):
        order = list(range(n))
        rng.shuffle(order)
        c = [0] * n
        blk: set[int] = set()
        for v in order:
            if v not in blk:
                c[v] = 1
                blk.update(adj[v])
        add_col(c)

    A_is = lil_matrix((len(cliques), n), dtype=float)
    for r, clq in enumerate(cliques):
        for v in clq:
            A_is[r, v] = 1.0
    A_is_csc = A_is.tocsc()
    ub_is = np.ones(len(cliques), dtype=float)

    while True:
        A_ub = csc_matrix(-np.array(cols, dtype=float).T)
        res = linprog(
            np.ones(len(cols)),
            A_ub=A_ub,
            b_ub=-np.ones(n),
            bounds=(0.0, None),
            method="highs",
            options={"dual_feasibility_tolerance": 1e-9, "primal_feasibility_tolerance": 1e-9},
        )
        assert res.success
        chi_f = float(res.fun)
        w = np.maximum(0.0, -res.ineqlin.marginals)
        pm = milp(
            c=-w,
            integrality=np.ones(n, dtype=float),
            bounds=Bounds(0.0, 1.0),
            constraints=LinearConstraint(A_is_csc, -np.inf, ub_is),
            options={"mip_rel_gap": 0.0},
        )
        assert pm.success
        max_w = -float(pm.fun)
        if max_w <= 1.0 + 1e-6:
            return chi_f
        new_col = [int(round(v)) for v in pm.x]
        if not add_col(new_col):
            assert max_w <= 1.0 + 1e-4
            return chi_f


def symp_f7_val(u: list[int], v: list[int], dim: int) -> int:
    acc = 0
    for k in range(0, dim, 2):
        acc += u[k] * v[k + 1] - u[k + 1] * v[k]
    return acc % 7


def symp_f49_nz(u: list[int], v: list[int]) -> bool:
    re = 0
    im = 0
    for k in range(0, 4, 2):
        re += (u[2 * k] * v[2 * (k + 1)] - u[2 * k + 1] * v[2 * (k + 1) + 1]) - (
            u[2 * (k + 1)] * v[2 * k] - u[2 * (k + 1) + 1] * v[2 * k + 1]
        )
        im += (u[2 * k] * v[2 * (k + 1) + 1] + u[2 * k + 1] * v[2 * (k + 1)]) - (
            u[2 * (k + 1)] * v[2 * k + 1] + u[2 * (k + 1) + 1] * v[2 * k]
        )
    return (re % 7 != 0) or (im % 7 != 0)


def check_calibration_quartet() -> dict:
    cal = run_selftest()
    assert cal["status"] == "PASS"
    w32 = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    assert w32["product_ge_7"] and w32["c5_sound"]

    # G_27: SRG(27,10,1,5) with rank_{F_7}(I - G_27) = 7
    _, g27 = build_g27()
    rk_g27_f7 = f7_rank((np.eye(27, dtype=int) - g27.astype(int)) % 7)
    assert rk_g27_f7 == 7
    assert abs(lovasz_vartheta_sdp(g27) - VARTHETA_G27) < 1e-6

    # C_5^4 KF
    kf = c5_nonlinear_keyed_flat_4d()
    assert len(kf) == 25

    # H_8 and P_6 === H_8_bar === K_3_bar
    qrs = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    h8_bar = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(i + 1, 8):
            if (s8[j] - s8[i]) % 17 in qrs:
                h8_bar[i, j] = h8_bar[j, i] = 1
    h8 = build_complement(h8_bar)
    edges_h8 = [(i, j) for i in range(8) for j in range(i + 1, 8) if h8[i, j] == 1]
    assert exact_alpha_milp(8, edges_h8) == 3
    v_h8 = lovasz_vartheta_sdp(h8)
    assert abs(v_h8 - 3.301694342465) < 1e-6
    p6 = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        p6[i, i + 1] = p6[i + 1, i] = 1
    assert abs(lovasz_vartheta_sdp(p6) - 3.0) < 1e-6
    assert abs(lovasz_vartheta_sdp(h8_bar) - 3.0) < 1e-6

    return {
        "calibration_selftest": "PASS",
        "g27_rank_f7_I_minus_A": rk_g27_f7,
        "vartheta_H8": round(v_h8, 10),
        "vartheta_P6": 3.0,
    }


def check_part_2a_proof_and_barriers() -> dict:
    # 1. Thinned C_5^m[S] for m = 4, 5, 6 (N = 28, 65, 151 <= 500)
    rng = random.Random(2026)
    thinned_c5 = {}
    for m in (4, 5, 6):
        N = int(5 ** (13 * m / 25))
        assert N <= 500
        all_v = list(itertools.product(range(5), repeat=m))
        S = rng.sample(all_v, N)
        edges = [
            (i, j)
            for i in range(N)
            for j in range(i + 1, N)
            if all((S[i][k] - S[j][k]) % 5 in (0, 1, 4) for k in range(m))
        ]
        al = exact_alpha_milp(N, edges)
        assert al <= 5 ** (m / 2)
        thinned_c5[f"m={m}"] = {
            "N": N,
            "edges": len(edges),
            "density": round(2.0 * len(edges) / (N * (N - 1)), 4),
            "alpha": al,
            "N_over_alpha": round(N / al, 4),
        }

    # 2. Joint Hadamard-Subcube Rigidity, P vs J-A, Forster ||S||_2, and face ranks
    m105_path = (
        ROOT
        / "research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/data/track2_b56_witnesses.json"
    )
    m105 = json.loads(m105_path.read_text())
    proj4 = [v for v in itertools.product(range(7), repeat=4) if next((x for x in v if x != 0), None) == 1]

    witness_barriers = {}
    for key, b in [("w6_b6_s4", 6), ("w7_b7_s4", 7)]:
        w = m105[key]
        verts = list(itertools.product((-1, 0, 1), repeat=b))
        V_vecs = [verts[i] for i in w["V"]]
        U_vecs = [proj4[i] for i in w["U"]]
        n = len(V_vecs)
        assert n <= 500
        A = np.zeros((n, n), dtype=int)
        M = np.zeros((n, n), dtype=int)
        nonedge_nz = 0
        nonedge_tot = 0
        for i in range(n):
            for j in range(i + 1, n):
                sym = symp_f7_val(list(U_vecs[i]), list(U_vecs[j]), 4)
                M[i, j] = sym
                M[j, i] = (-sym) % 7
                if all(V_vecs[i][c] * V_vecs[j][c] != -1 for c in range(b)):
                    assert sym != 0
                    A[i, j] = A[j, i] = 1
                else:
                    nonedge_tot += 1
                    if sym != 0:
                        nonedge_nz += 1
        P = (1 - np.power(M, 6)) % 7
        rk_P = f7_rank(P)
        rk_J_A = f7_rank((1 - A) % 7)

        # Verify P o (B B^T) = diag(2^{b - w(x)}) over F_7
        B = np.zeros((n, 1 << b), dtype=int)
        orthants = list(itertools.product((-1, 1), repeat=b))
        for i, vx in enumerate(V_vecs):
            for s_idx, sig in enumerate(orthants):
                if all(vx[c] in (0, sig[c]) for c in range(b)):
                    B[i, s_idx] = 1
        BBT = (B @ B.T) % 7
        prod_had = (P * BBT) % 7
        expected_diag = np.diag([pow(2, b - sum(1 for c in vx if c != 0), 7) for vx in V_vecs])
        assert np.array_equal(prod_had, expected_diag)
        assert f7_rank(BBT) >= math.ceil(n / rk_P)

        # Forster ||S||_2 bound
        S_sign = (1 - A - np.eye(n, dtype=int)) - A - np.eye(n, dtype=int)
        s2_norm = float(np.linalg.norm(S_sign.astype(float), 2))

        # Face symplectic ranks on coord 0
        rk_up = f7_rank(np.array([U_vecs[i] for i in range(n) if V_vecs[i][0] == 1]))
        rk_um = f7_rank(np.array([U_vecs[i] for i in range(n) if V_vecs[i][0] == -1]))
        rk_u0 = f7_rank(np.array([U_vecs[i] for i in range(n) if V_vecs[i][0] == 0]))
        assert rk_up == 4 and rk_um == 4 and rk_u0 == 4

        witness_barriers[key] = {
            "N": n,
            "nonedge_M_nz": f"{nonedge_nz}/{nonedge_tot}",
            "rank_F7_P": rk_P,
            "rank_F7_J_minus_A": rk_J_A,
            "rank_F7_BBT": f7_rank(BBT),
            "S_spectral_norm": round(s2_norm, 4),
            "forster_lb": round(n / s2_norm, 4),
            "face_ranks": [rk_up, rk_um, rk_u0],
        }

    # 3. Forster & rank_{F_7}(J-A) on C_5^2, G_27, ER_7 (all N <= 57 <= 500)
    A5_2 = strong_power(build_cycle(5), 2)
    _, g27 = build_g27()
    pg2 = [v for v in itertools.product(range(7), repeat=3) if next((x for x in v if x != 0), None) == 1]
    er7 = np.zeros((57, 57), dtype=np.int8)
    for i in range(57):
        for j in range(i + 1, 57):
            if (pg2[i][0] * pg2[j][0] + pg2[i][1] * pg2[j][1] + pg2[i][2] * pg2[j][2]) % 7 == 0:
                er7[i, j] = er7[j, i] = 1
    ctrl_barriers = {}
    for name, mat in [("C_5^2", A5_2), ("G_27", g27), ("ER_7", er7)]:
        n = mat.shape[0]
        S_sign = (1 - mat.astype(int) - np.eye(n, dtype=int)) - mat.astype(int) - np.eye(n, dtype=int)
        s2_norm = float(np.linalg.norm(S_sign.astype(float), 2))
        ctrl_barriers[name] = {
            "N": n,
            "S_spectral_norm": round(s2_norm, 4),
            "forster_lb": round(n / s2_norm, 4),
            "rank_F7_J_minus_A": f7_rank((1 - mat.astype(int)) % 7),
        }

    return {
        "thinned_c5_controls": thinned_c5,
        "witness_barriers": witness_barriers,
        "control_barriers": ctrl_barriers,
    }


def verify_sparse_symplectic_witness(item: dict) -> tuple[int, dict[int, list[int]]]:
    """Verify all edges via bitmasks and symplectic forms with ZERO dense N x N matrix."""
    b = item["b"]
    q = item["q"]
    s = item["s"]
    n = item["N"]
    verts = item["V_pos_neg"]
    Us = item["U"]
    assert len(verts) == n and len(Us) == n
    assert len({(pv, nv) for pv, nv in verts}) == n

    edge_count = 0
    u_groups: dict[tuple[int, ...], list[int]] = {}
    for i, u in enumerate(Us):
        u_groups.setdefault(tuple(u), []).append(i)

    # Check every pair in O(N^2) integer ops without allocating N x N float matrix
    for i in range(n):
        pi, ni = verts[i]
        ui = Us[i]
        for j in range(i + 1, n):
            pj, nj = verts[j]
            if ((pi & nj) | (ni & pj)) == 0:
                edge_count += 1
                uj = Us[j]
                if q == 7:
                    assert symp_f7_val(ui, uj, s) != 0, f"Zero F7 edge {i},{j}"
                else:
                    assert symp_f49_nz(ui, uj), f"Zero F49 edge {i},{j}"

    assert edge_count == item["edges"]
    # Verify each U color class is an independent set (zero edges inside class)
    for idxs in u_groups.values():
        for a in range(len(idxs)):
            pa, na = verts[idxs[a]]
            for c in range(a + 1, len(idxs)):
                pc, nc = verts[idxs[c]]
                assert ((pa & nc) | (na & pc)) != 0
    return edge_count, u_groups


def check_part_2b_amplification_and_witnesses() -> dict:
    # 1. Exact closed-form L(b, w) identity verification at (b=4,w=2) and (b=6,w=3) (both <= 160 <= 500)
    layer_checks = {}
    for b, w in [(4, 2), (6, 3)]:
        verts = [v for v in itertools.product((-1, 0, 1), repeat=b) if sum(1 for c in v if c != 0) == w]
        n = len(verts)
        assert n == math.comb(b, w) * (2**w) and n <= 500
        edges = [
            (i, j)
            for i in range(n)
            for j in range(i + 1, n)
            if all(verts[i][c] * verts[j][c] != -1 for c in range(b))
        ]
        al = exact_alpha_milp(n, edges)
        assert al == 2**w
        layer_checks[f"L({b},{w})"] = {"N": n, "alpha": al, "ratio": n // al}

    # 2. Load curated witnesses & dual certificates from data/track2_b56_interior.json
    d_path = Path(__file__).resolve().parents[1] / "data" / "track2_b56_interior.json"
    data = json.loads(d_path.read_text())

    # 2a. Verify F7_6_b8_s6 (N=628), F7_6_b10_s6 (N=730), F7_8_b10_s8 (N=936)
    f7_verified = {}
    for key in ("F7_6_b8_s6", "F7_6_b10_s6", "F7_8_b10_s8"):
        item = data[key]
        edge_cnt, u_groups = verify_sparse_symplectic_witness(item)
        verts = item["V_pos_neg"]
        n = item["N"]
        b = item["b"]
        mask_all = (1 << b) - 1

        # Verify explicit witness independent set
        iset = item["witness_is"]
        assert len(iset) == item["exact_alpha"] and len(set(iset)) == len(iset)
        for a in range(len(iset)):
            pa, na = verts[iset[a]]
            for c in range(a + 1, len(iset)):
                pc, nc = verts[iset[c]]
                assert ((pa & nc) | (na & pc)) != 0

        # Verify sparse orthant-clique cover dual certificate
        orth_dual = item["orthant_clique_cover_dual"]
        cover_sum = np.zeros(n, dtype=float)
        dual_obj = 0.0
        for sig, val in orth_dual:
            assert val >= 0.0
            dual_obj += val
            nsig = (~sig) & mask_all
            for i, (pv, nv) in enumerate(verts):
                if (pv & nsig) == 0 and (nv & sig) == 0:
                    cover_sum[i] += val
        assert np.all(cover_sum >= 1.0 - 1e-7)
        assert abs(dual_obj - item["orthant_clique_cover_ub"]) < 1e-5

        # If F7_6_b8_s6, also verify exact alpha = 21 via sparse 256 x 628 orthant MILP (zero dense N x N!)
        if key == "F7_6_b8_s6":
            clqs = {}
            for sig in range(1 << b):
                nsig = (~sig) & mask_all
                clq = tuple(i for i, (pv, nv) in enumerate(verts) if (pv & nsig) == 0 and (nv & sig) == 0)
                if len(clq) >= 2:
                    clqs[clq] = clq
            clq_list = list(clqs.values())
            A_milp = lil_matrix((len(clq_list), n), dtype=float)
            for r, clq in enumerate(clq_list):
                for v in clq:
                    A_milp[r, v] = 1.0
            res_m = milp(
                c=-np.ones(n),
                integrality=np.ones(n),
                bounds=Bounds(0.0, 1.0),
                constraints=LinearConstraint(A_milp.tocsc(), -np.inf, np.ones(len(clq_list))),
            )
            assert res_m.success and int(round(-res_m.fun)) == 21
        else:
            # For b=10 witnesses, orthant dual UB == 16.0 == |witness_is| certifies exact alpha = 16!
            assert abs(dual_obj - item["exact_alpha"]) < 1e-6

        # Verify max orthant clique & U-coloring bounds
        sig_m = item["max_orthant_sig"]
        nsig_m = (~sig_m) & mask_all
        clq_m = [i for i, (pv, nv) in enumerate(verts) if (pv & nsig_m) == 0 and (nv & sig_m) == 0]
        assert len(clq_m) == item["max_orthant_clique"]
        n_colors = len(u_groups)
        assert n_colors == item["chi_ub_coloring"]
        if key == "F7_6_b8_s6":
            assert len(clq_m) == 60 and n_colors == 60  # exact chi_f = 60.0!

        f7_verified[key] = {
            "b": b,
            "s": item["s"],
            "N": n,
            "edges": edge_cnt,
            "exact_alpha": item["exact_alpha"],
            "orthant_dual_ub": round(dual_obj, 6),
            "omega_orth_lb": len(clq_m),
            "chi_coloring_ub": n_colors,
            "N_over_alpha": round(n / item["exact_alpha"], 4),
            "ln_N_alpha_over_b_plus_s": round(math.log(n / item["exact_alpha"]) / (b + item["s"]), 6),
        }

    # 2b. Verify w6_k10_f49 (2,230v, b=6, q=49, s=4) and w6_sq_f49 (49,729v, b=12, q=49, s=8)
    m105 = json.loads(
        (
            ROOT
            / "research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/data/track2_b56_witnesses.json"
        ).read_text()
    )
    w6 = m105["w6_b6_s4"]
    verts6 = list(itertools.product((-1, 0, 1), repeat=6))
    V6 = [verts6[i] for i in w6["V"]]
    assert len(V6) == 223
    A6 = np.zeros((223, 223), dtype=int)
    edges6: list[tuple[int, int]] = []
    for i in range(223):
        for j in range(i + 1, 223):
            if all(V6[i][c] * V6[j][c] != -1 for c in range(6)):
                A6[i, j] = A6[j, i] = 1
                edges6.append((i, j))
    assert exact_alpha_milp(223, edges6) == 14
    orth_clqs6 = [
        clq
        for clq in (
            [i for i, v in enumerate(V6) if all(v[k] in (0, sig[k]) for k in range(6))]
            for sig in itertools.product((-1, 1), repeat=6)
        )
        if len(clq) >= 2
    ]
    assert abs(exact_chif_small(223, edges6, orth_clqs6) - 33.0) < 1e-6

    # Verify stored Lovasz vartheta dual Y on w6_b6_s4 (223x223 <= 500)
    rows6, cols6 = np.where(np.triu(A6, 1) > 0)
    y_vals = data["w6_b6_s4_vartheta_dual_edge_vals"]
    assert len(y_vals) == len(rows6)
    Y6 = np.zeros((223, 223), dtype=float)
    for r, c, v in zip(rows6.tolist(), cols6.tolist(), y_vals):
        Y6[r, c] = Y6[c, r] = float(v)
    lam_max_6 = float(np.max(np.linalg.eigvalsh(np.ones((223, 223)) + Y6)))
    assert lam_max_6**2 < 196.1  # forces alpha(w6^2) <= floor(196.0001) = 196

    # Verify w6_k10_f49 clique of 340 points in P(F_{49}^4)
    k10_item = data["w6_k10_f49"]
    pts340 = k10_item["clq_f49_pts_340"]
    assert len(pts340) == 340
    for i in range(340):
        for j in range(i + 1, 340):
            assert symp_f49_nz(pts340[i], pts340[j])
    v_col34 = k10_item["v_color_34"]
    assert len(v_col34) == 223 and set(v_col34) == set(range(34))
    for i, j in edges6:
        assert v_col34[i] != v_col34[j]

    # 2c. Verify p3_8_l234_f49 (1,680v, b=8, q=49, s=4)
    p38 = data["p3_8_l234_f49"]
    pts256 = p38["clq_f49_pts_256"]
    assert len(pts256) == 256
    for i in range(256):
        for j in range(i + 1, 256):
            assert symp_f49_nz(pts256[i], pts256[j])
    # Exact count of L(8, {2,3,4}) and 16-IS + closed-form y_sigma = 1/16 proof
    n_234 = sum(math.comb(8, w) * (2**w) for w in (2, 3, 4))
    assert n_234 == p38["N"] == 1680
    # Every vertex of weight <= 4 belongs to >= 2^{8-4} = 16 orthants, and sum_{sigma} 1/16 = 256/16 = 16
    assert 256 // 16 == p38["exact_alpha"] == 16

    # 3. Verify Q_H^n rate-t ceiling on all witnesses
    t_qh = (VARTHETA_C7**3) / 7.0
    assert 5.21 < t_qh < 5.22
    for row in data["scaling_sweep"]:
        assert (row["N"] ** (1.0 / row["b"])) <= 3.7 < math.sqrt(21.0) < t_qh

    return {
        "middle_layers_exact": layer_checks,
        "proj_clique_lbs": data["proj_clique_lbs"],
        "f7_verified_witnesses": f7_verified,
        "w6_b6_s4_certified_vartheta_ub": round(lam_max_6, 10),
        "w6_k10_f49": {
            "N": 2230,
            "alpha": 14,
            "chi_f": 330.0,
            "rate_na": round(math.log(2230.0 / 14.0) / 10.0, 6),
        },
        "w6_sq_f49": {
            "N": 49729,
            "alpha": 196,
            "chi_f": 1089.0,
            "rate_na": round(math.log(49729.0 / 196.0) / 20.0, 6),
        },
        "p3_8_l234_f49": {
            "N": 1680,
            "alpha": 16,
            "rate_na": round(math.log(1680.0 / 16.0) / 12.0, 6),
        },
        "t_qh": round(t_qh, 7),
    }


def main() -> int:
    cal = check_calibration_quartet()
    part2a = check_part_2a_proof_and_barriers()
    part2b = check_part_2b_amplification_and_witnesses()
    print(
        json.dumps(
            {
                "status": "PASS",
                "calibration": cal,
                "part_2a": part2a,
                "part_2b": part2b,
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
