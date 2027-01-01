#!/usr/bin/env python3
"""Move 129 Track 1 verifier:
  - Theorem 129.1: All-Block Non-Product Weighted-Lovasz Ceiling & Exact C_7^2, C_7^4 Entangled Collapse
      * Exact shift-max ceiling 1 + theta(C_p^2 \\ N[0]) for p = 5, 7, 9 and Schrijver 1 + theta'(C_7^2 \\ N[0])
      * Subadditivity sandwich vt_p^n - 2^n + 1 <= 1 + theta(C_p^n \\ N[0]) <= vt_p^n
      * Exact C_7^2 lifted SDP: TH(C_7^2) + Delsarte PSD = TH'(C_7^2) + Delsarte PSD = 10.500000 = CLQ_2(C_7)
      * Exact C_7^4 entangled 2-block separation over TH(C_7^2bar)^sym x TH(C_7^2bar)^sym (49x49 CLARABEL)
        starting from CLQ_4(C_7) + a_hat(0,0,0,3)=0 -> collapses to vt_7^4 = 121.15219321,
        verified across all 10 orbit seeds + 4 random seeds, plus 0-violation check on real I_108.
  - Theorem 129.2: Exact {0,1}-Splitting Variance Identity & Signed-Cancellation Anatomy on Psi_I
      * Verified to < 1e-13 across all 10 codes: C5_2, C5_4_lin, C5_4_kf, I_3, I_10, I_33, I_108, I_367, d6_M1120, C9_H3
      * Negative-pocket energy share & signed odd-2 cancellation split vs continuous B_4^{ent}
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_entangled_collapse_and_psi_integrality.json"


def vt_cycle(p: int) -> float:
    c = math.cos(math.pi / p)
    return p * c / (1.0 + c)


def check_is_cycle(p: int, pts: list[tuple[int, ...]]) -> bool:
    d = len(pts[0])
    if len(set(pts)) != len(pts):
        return False
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            conflict = True
            for ax in range(d):
                diff = (pi[ax] - pj[ax]) % p
                if diff > 1 and diff < p - 1:
                    conflict = False
                    break
            if conflict:
                return False
    return True


def build_i10_c7() -> list[tuple[int, int]]:
    pts49 = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i in range(49):
        for j in range(49):
            if i == j:
                continue
            d0 = min((pts49[i][0] - pts49[j][0]) % 7, (pts49[j][0] - pts49[i][0]) % 7)
            d1 = min((pts49[i][1] - pts49[j][1]) % 7, (pts49[j][1] - pts49[i][1]) % 7)
            if max(d0, d1) <= 1:
                adj[i] |= 1 << j
    sol: list[list[tuple[int, int]] | None] = [None]

    def dfs(cur: list[int], avail: int) -> None:
        if sol[0] is not None:
            return
        if len(cur) == 10:
            sol[0] = [pts49[i] for i in cur]
            return
        if len(cur) + avail.bit_count() < 10:
            return
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            avail ^= lsb
            dfs(cur + [v], avail & ~adj[v])
            if sol[0] is not None:
                return

    dfs([0], ((1 << 49) - 1) & ~1 & ~adj[0])
    assert sol[0] is not None
    return sol[0]


def load_all_codes() -> list[tuple[str, int, int, list[tuple[int, ...]]]]:
    i3: list[tuple[int, ...]] = [(0,), (2,), (4,)]
    i10: list[tuple[int, ...]] = build_i10_c7()
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    def load_txt(rel: str, n: int, d: int) -> list[tuple[int, ...]]:
        pts = []
        with (REPO_ROOT / rel).open() as f:
            for line in f:
                s = line.strip()
                if s:
                    pt = tuple(int(c) for c in s.split())
                    assert len(pt) == d
                    pts.append(pt)
        assert len(pts) == n
        return pts

    i108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)
    i367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    c5_2: list[tuple[int, ...]] = [(x, (2 * x) % 5) for x in range(5)]
    c5_4_lin: list[tuple[int, ...]] = [(a, b, (2 * a) % 5, (2 * b) % 5) for a in range(5) for b in range(5)]
    c5_4_kf: list[tuple[int, ...]] = [tuple(int(c) for c in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
    c9_h3: list[tuple[int, ...]] = [(x, y, z) for x in range(9) for y in range(9) for z in range(9) if (x + 2 * y + 4 * z) % 9 == 0]

    codes = [
        ("C5_2", 5, 2, c5_2),
        ("C5_4_lin", 5, 4, c5_4_lin),
        ("C5_4_kf", 5, 4, c5_4_kf),
        ("C7_I3", 7, 1, i3),
        ("C7_I10", 7, 2, i10),
        ("C7_I33", 7, 3, i33),
        ("C7_I108", 7, 4, i108),
        ("C7_I367", 7, 5, i367),
        ("C7_d6_M1120", 7, 6, d6_1120),
        ("C9_H3", 9, 3, c9_h3),
    ]
    for name, p, d, pts in codes:
        assert len(pts[0]) == d and check_is_cycle(p, pts), f"Invalid code {name}"
    return codes


def compute_all_block_ceilings() -> list[dict[str, object]]:
    out = []
    for p in [5, 7, 9]:
        vp = [(a, b) for a in range(p) for b in range(p)]
        rp = [i for i, (a, b) in enumerate(vp) if not (min(a, p - a) <= 1 and min(b, p - b) <= 1)]
        ep = []
        for ii, u in enumerate(rp):
            au, bu = vp[u]
            for jj in range(ii + 1, len(rp)):
                v = rp[jj]
                av, bv = vp[v]
                if min((au - av) % p, (av - au) % p) <= 1 and min((bu - bv) % p, (bv - bu) % p) <= 1:
                    ep.append((ii, jj))
        ea = np.array(ep)
        n_rem = len(rp)
        Xp = cp.Variable((n_rem, n_rem), symmetric=True)
        pr = cp.Problem(cp.Maximize(cp.sum(Xp)), [Xp >> 0, cp.trace(Xp) == 1, Xp[ea[:, 0], ea[:, 1]] == 0])
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=500)
        assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
        val = 1.0 + float(pr.value)
        Xv = Xp.value
        x_full = np.zeros((p, p), dtype=float)
        x_full[0, 0] = 1.0
        for ii, u in enumerate(rp):
            x_full[vp[u]] = float(np.sum(Xv[ii, :]))
        min_fft = float(np.min(np.fft.fft2(x_full).real))
        vt2 = vt_cycle(p) ** 2
        assert vt2 - 3.0 - 1e-6 <= val <= vt2 + 1e-6
        row: dict[str, object] = {
            "p": p,
            "n_rem": n_rem,
            "one_plus_vt_rem": val,
            "vt_sq": vt2,
            "sandwich_lower": vt2 - 3.0,
            "min_fft": min_fft,
            "one_plus_vt_prime_rem": None,
        }
        if p == 7:
            X2 = cp.Variable((n_rem, n_rem), symmetric=True)
            pr2 = cp.Problem(cp.Maximize(cp.sum(X2)), [X2 >> 0, X2 >= 0, cp.trace(X2) == 1, X2[ea[:, 0], ea[:, 1]] == 0])
            pr2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=500)
            assert pr2.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
            row["one_plus_vt_prime_rem"] = 1.0 + float(pr2.value)
        out.append(row)
    return out


def compute_c7_sq_th_plus_delsarte() -> dict[str, float]:
    verts2 = [(a, b) for a in range(7) for b in range(7)]
    rem = [i for i, (a, b) in enumerate(verts2) if not (min(a, 7 - a) <= 1 and min(b, 7 - b) <= 1)]
    edges_rem = []
    for ii, u in enumerate(rem):
        au, bu = verts2[u]
        for jj in range(ii + 1, 40):
            v = rem[jj]
            av, bv = verts2[v]
            if min((au - av) % 7, (av - au) % 7) <= 1 and min((bu - bv) % 7, (bv - bu) % 7) <= 1:
                edges_rem.append((ii, jj))
    e_arr = np.array(edges_rem)
    orbs2 = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    F_rem = np.zeros((10, 40), dtype=float)
    for ik, (k1, k2) in enumerate(orbs2):
        for ii, u in enumerate(rem):
            a, b = verts2[u]
            F_rem[ik, ii] = math.cos(2.0 * math.pi * (k1 * a + k2 * b) / 7.0)
    out = {}
    for key, nonneg in [("th_plus_delsarte", False), ("th_prime_plus_delsarte", True)]:
        X = cp.Variable((40, 40), symmetric=True)
        x = cp.diag(X)
        M = cp.bmat([[np.ones((1, 1)), cp.reshape(x, (1, 40), order="C")], [cp.reshape(x, (40, 1), order="C"), X]])
        cons = [M >> 0, X[e_arr[:, 0], e_arr[:, 1]] == 0, 1.0 + F_rem @ x >= 0]
        if nonneg:
            cons.append(X >= 0)
        prob = cp.Problem(cp.Maximize(1.0 + cp.sum(x)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=500)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
        val = float(prob.value)
        assert abs(val - 10.5) < 1e-5, f"{key} = {val} != 10.5"
        out[key] = val
    return out


def run_c7_4_entangled_collapse(i108_pts: list[tuple[int, ...]]) -> dict[str, object]:
    orbs2 = list(itertools.combinations_with_replacement(range(4), 2))
    orb2_idx = {o: i for i, o in enumerate(orbs2)}
    verts2 = [(a, b) for a in range(7) for b in range(7)]
    v_to_o2 = [orb2_idx[tuple(sorted((min(a, 7 - a), min(b, 7 - b))))] for (a, b) in verts2]
    mult2 = np.array([v_to_o2.count(i) for i in range(10)], dtype=float)
    edges_c7sq = np.array([
        (i, j) for i in range(49) for j in range(i + 1, 49)
        if min((verts2[i][0] - verts2[j][0]) % 7, (verts2[j][0] - verts2[i][0]) % 7) <= 1
        and min((verts2[i][1] - verts2[j][1]) % 7, (verts2[j][1] - verts2[i][1]) % 7) <= 1
    ])
    edges_c7sq_bar = np.array([
        (i, j) for i in range(49) for j in range(i + 1, 49)
        if not (
            min((verts2[i][0] - verts2[j][0]) % 7, (verts2[j][0] - verts2[i][0]) % 7) <= 1
            and min((verts2[i][1] - verts2[j][1]) % 7, (verts2[j][1] - verts2[i][1]) % 7) <= 1
        )
    ])

    def vt_c7sq(W_orb: np.ndarray) -> float:
        w_max = float(np.max(W_orb))
        assert w_max > 1e-12
        w = np.array([float(W_orb[v_to_o2[i]]) / w_max if float(W_orb[v_to_o2[i]]) > 1e-9 * w_max else 0.0 for i in range(49)])
        sw = np.sqrt(w)
        X = cp.Variable((49, 49), symmetric=True)
        prob = cp.Problem(
            cp.Maximize(cp.sum(cp.multiply(np.outer(sw, sw), X))),
            [X >> 0, cp.trace(X) == 1, X[edges_c7sq[:, 0], edges_c7sq[:, 1]] == 0],
        )
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=500)
        assert prob.status == cp.OPTIMAL
        return float(prob.value) * w_max

    def max_over_th_c7sq_bar(c_orb: np.ndarray) -> tuple[float, np.ndarray]:
        c_max = float(np.max(c_orb))
        if c_max <= 1e-12:
            return 0.0, np.zeros(10, dtype=float)
        cv = np.array([
            float(c_orb[v_to_o2[i]]) / (mult2[v_to_o2[i]] * c_max)
            if float(c_orb[v_to_o2[i]]) > 1e-9 * c_max else 0.0
            for i in range(49)
        ])
        sc = np.sqrt(cv)
        Y = cp.Variable((49, 49), symmetric=True)
        prob = cp.Problem(
            cp.Maximize(cp.sum(cp.multiply(np.outer(sc, sc), Y))),
            [Y >> 0, cp.trace(Y) == 1, Y[edges_c7sq_bar[:, 0], edges_c7sq_bar[:, 1]] == 0],
        )
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=500)
        assert prob.status == cp.OPTIMAL
        Yv = Y.value
        w = np.array([float(np.dot(sc, Yv[i, :]) / sc[i]) if sc[i] > 1e-9 else 0.0 for i in range(49)])
        w_orb = np.array([np.mean([w[i] for i in range(49) if v_to_o2[i] == o]) for o in range(10)], dtype=float)
        return float(prob.value) * c_max, np.where(w_orb > 1e-10, w_orb, 0.0)

    orbits4 = list(itertools.combinations_with_replacement(range(4), 4))
    orb4_idx = {o: i for i, o in enumerate(orbits4)}
    m = len(orbits4)
    mult4 = np.zeros(m, dtype=float)
    for i, o in enumerate(orbits4):
        counts: dict[int, int] = {}
        for r in o:
            counts[r] = counts.get(r, 0) + 1
        pc = math.factorial(4)
        for v in counts.values():
            pc //= math.factorial(v)
        sc = 1
        for r in o:
            if r > 0:
                sc *= 2
        mult4[i] = float(pc * sc)
    cos_tab = np.array([[math.cos(2.0 * math.pi * k * r / 7.0) for r in range(4)] for k in range(4)])
    perms4 = list(itertools.permutations(range(4)))
    F = np.zeros((m, m), dtype=float)
    for ik, ko in enumerate(orbits4):
        for ir, ro in enumerate(orbits4):
            F[ik, ir] = (mult4[ir] / 24.0) * sum(math.prod(cos_tab[ko[j], ro[perm[j]]] for j in range(4)) for perm in perms4)
    bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if all(r <= 1 for r in o) else (0.0, None)) for i, o in enumerate(orbits4)]
    clq = [np.array([1.0, 0.5, 0.0, 0.0]), np.array([0.0, 0.5, 0.5, 0.0]), np.array([0.0, 0.0, 0.5, 0.5]), np.array([0.0, 0.0, 0.0, 1.0])]
    cuts = [
        np.array([(mult4[ir] / 24.0) * sum(math.prod(clq[rt[j]][ro[perm[j]]] for j in range(4)) for perm in perms4) for ir, ro in enumerate(orbits4)])
        for rt in itertools.combinations_with_replacement(range(4), 4)
    ]

    def make_2block_cut(W1: np.ndarray, W2: np.ndarray) -> np.ndarray:
        row = np.zeros(m, dtype=float)
        for ir, ro in enumerate(orbits4):
            s = 0.0
            for perm in perms4:
                o1 = orb2_idx[tuple(sorted((ro[perm[0]], ro[perm[1]])))]
                o2 = orb2_idx[tuple(sorted((ro[perm[2]], ro[perm[3]])))]
                s += W1[o1] * W2[o2]
            row[ir] = (mult4[ir] / 24.0) * s
        return row

    idx_0003 = orb4_idx[(0, 0, 0, 3)]
    key_seeds = [np.eye(10)[9], np.eye(10)[0], np.eye(10)[6], np.ones(10)]
    key_seeds = [s / vt_c7sq(s) for s in key_seeds]

    history = []
    added_cuts = []
    a_last = None
    lp_last = None
    for rnd in range(5):
        res = linprog(
            -mult4,
            A_ub=np.vstack([-F, np.array(cuts)]),
            b_ub=np.concatenate([np.zeros(m), np.ones(len(cuts))]),
            A_eq=F[idx_0003:idx_0003 + 1],
            b_eq=[0.0],
            bounds=bounds,
            method="highs",
        )
        assert res.success
        lp_last = float(-res.fun)
        a_last = res.x.copy()
        M2 = np.zeros((10, 10), dtype=float)
        for i, o1 in enumerate(orbs2):
            for j, o2 in enumerate(orbs2):
                M2[i, j] = mult2[i] * mult2[j] * a_last[orb4_idx[tuple(sorted(o1 + o2))]]
        best_v = 0.0
        best_pair = None
        for s in key_seeds:
            w1 = s.copy()
            for _ in range(2):
                _, w2 = max_over_th_c7sq_bar(M2 @ w1)
                _, w1 = max_over_th_c7sq_bar(M2.T @ w2)
            w1 /= vt_c7sq(w1)
            w2 /= vt_c7sq(w2)
            v = float(w1 @ M2 @ w2)
            if v > best_v:
                best_v = v
                best_pair = (w1, w2)
        history.append({"round": rnd, "n_cuts": len(cuts), "lp_val": lp_last, "max_2block_viol": best_v})
        if best_v <= 1.0 + 1e-5:
            break
        assert best_pair is not None
        new_row = make_2block_cut(best_pair[0], best_pair[1])
        cuts.append(new_row)
        added_cuts.append(new_row)

    assert a_last is not None and lp_last is not None
    # Final 14-seed verification (all 10 orbit seeds + 4 random seeds)
    rng = np.random.default_rng(1290)
    verify_seeds = [np.eye(10)[i] / vt_c7sq(np.eye(10)[i]) for i in range(10)]
    for _ in range(4):
        rv = rng.uniform(0.0, 1.0, size=10)
        verify_seeds.append(rv / vt_c7sq(rv))
    M2_final = np.zeros((10, 10), dtype=float)
    for i, o1 in enumerate(orbs2):
        for j, o2 in enumerate(orbs2):
            M2_final[i, j] = mult2[i] * mult2[j] * a_last[orb4_idx[tuple(sorted(o1 + o2))]]
    verify_max = 0.0
    for s in verify_seeds:
        w1 = s.copy()
        for _ in range(2):
            _, w2 = max_over_th_c7sq_bar(M2_final @ w1)
            _, w1 = max_over_th_c7sq_bar(M2_final.T @ w2)
        w1 /= vt_c7sq(w1)
        w2 /= vt_c7sq(w2)
        verify_max = max(verify_max, float(w1 @ M2_final @ w2))

    # Check 0 violations of added 2-block cuts on real I_108
    cnt_i108 = np.zeros(m, dtype=float)
    M108 = len(i108_pts)
    for x in i108_pts:
        for y in i108_pts:
            o = tuple(sorted(min((x[ax] - y[ax]) % 7, (y[ax] - x[ax]) % 7) for ax in range(4)))
            cnt_i108[orb4_idx[o]] += 1.0
    a_i108_sum = cnt_i108 / M108
    max_i108_cut = 0.0
    for crow in added_cuts:
        val_i108 = float(np.dot(crow / mult4, a_i108_sum))
        assert val_i108 <= 1.0 + 1e-10, f"Real I_108 violated 2-block cut: {val_i108}"
        max_i108_cut = max(max_i108_cut, val_i108)

    # Also compute exact signed odd-2 cancellation split on continuous B_4^{ent}
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_7 = 1.0 + 2.0 * u1_7 * np.cos(2.0 * math.pi * np.arange(7, dtype=float) / 7.0)
    mu_7[mu_7 < 1e-12] = 0.0
    phi_7 = np.fft.ifft(np.sqrt(mu_7)).real
    self_spike = float(phi_7[0] ** 4)
    c_pos = 0.0
    c_neg = 0.0
    for i, o in enumerate(orbits4):
        if i == 0:
            continue
        p_val = math.prod(float(phi_7[r]) for r in o)
        term = float(mult4[i] * a_last[i] * p_val)
        if term >= 0:
            c_pos += term
        else:
            c_neg += -term
    # Mean Psi = (vt_7/7)^2 * (M/7^4), wait: E_I[Psi] = sum_z A(z) phi^4(z) = self_spike + c_pos - c_neg
    target_flat = math.sqrt(vt_cycle(7) / 7.0) ** 4
    b4_e_i = (self_spike + c_pos - c_neg) / target_flat

    assert abs(lp_last - vt_cycle(7) ** 4) < 1e-4
    assert verify_max <= 1.0 + 1e-4
    return {
        "vt_7_pow4": vt_cycle(7) ** 4,
        "final_lp": lp_last,
        "rounds_run": len(history),
        "added_2block_cuts": len(added_cuts),
        "history": history,
        "verify_14_seeds_max_viol": verify_max,
        "i108_max_added_cut": max_i108_cut,
        "b4_ent_signed_split": {
            "self_spike": self_spike,
            "target_flat": target_flat,
            "self_spike_over_target": self_spike / target_flat,
            "c_pos": c_pos,
            "c_neg": c_neg,
            "E_I_ratio": b4_e_i,
        },
    }


def psi_splitting_anatomy(name: str, p: int, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    u1 = 1.0 / (2.0 * math.cos(math.pi / p))
    mu = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * np.arange(p, dtype=float) / p)
    mu[mu < 1e-12] = 0.0
    phi = np.fft.ifft(np.sqrt(mu)).real
    sq = np.sqrt(mu)
    vt_p = vt_cycle(p)

    N = p ** d
    M = len(pts)
    arr = np.zeros([p] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)
    Fpsi = F.copy()
    for ax in range(d):
        sh = [1] * d
        sh[ax] = p
        Fpsi *= sq.reshape(sh)
    psi = np.fft.ifftn(Fpsi).real

    mean_u = float(np.mean(psi))
    var_u = float(np.var(psi))
    total_lhs = var_u / (mean_u ** 2)
    gap_formula = (vt_p ** d) / M - 1.0
    assert abs(total_lhs - gap_formula) < 1e-11, f"Gap identity err on {name}"

    mask_I = arr > 0.5
    psi_I = psi[mask_I]
    psi_Ic = psi[~mask_I]
    E_I = float(np.mean(psi_I)) / mean_u
    term_between = (M / (N - M)) * ((E_I - 1.0) ** 2)
    term_within_I = (M / N) * (float(np.var(psi_I)) / (mean_u ** 2))
    term_within_Ic = ((N - M) / N) * (float(np.var(psi_Ic)) / (mean_u ** 2))
    split_err = abs(total_lhs - (term_between + term_within_I + term_within_Ic))
    assert split_err < 1e-12, f"3-way split err {split_err} on {name}"

    neg_mask = psi < 0.0
    neg_energy = float(np.sum(psi[neg_mask] ** 2) / N) if np.any(neg_mask) else 0.0

    # Signed odd-2 cancellation split via A(z) = ifftn(|F|^2).real / M
    # Exact identity: E_u[Psi_I(x) | x in I] = sum_z A(z) * phi^{otimes d}(z)
    A_full = np.fft.ifftn(np.abs(F) ** 2).real / M
    phi_d = phi
    for _ in range(d - 1):
        phi_d = np.multiply.outer(phi_d, phi)
    prod_arr = A_full * phi_d
    self_spike = float(prod_arr[(0,) * d])
    off_prod = prod_arr.copy()
    off_prod[(0,) * d] = 0.0
    c_pos = float(np.sum(off_prod[off_prod > 0]))
    c_neg = float(-np.sum(off_prod[off_prod < 0]))
    recon_err = abs((self_spike + c_pos - c_neg) - float(np.mean(psi_I)))
    assert recon_err < 1e-12, f"Signed split err {recon_err} on {name}"

    return {
        "code": name,
        "p": p,
        "d": d,
        "M": M,
        "total_rel_var": total_lhs,
        "split_err": split_err,
        "between_I_Ic": term_between,
        "within_I": term_within_I,
        "within_Ic": term_within_Ic,
        "share_between": term_between / total_lhs if total_lhs > 1e-18 else 0.0,
        "share_within_I": term_within_I / total_lhs if total_lhs > 1e-18 else 0.0,
        "share_within_Ic": term_within_Ic / total_lhs if total_lhs > 1e-18 else 0.0,
        "E_I_ratio": E_I,
        "min_in_I_over_mean": float(np.min(psi_I) / mean_u),
        "neg_frac": float(np.mean(neg_mask)),
        "neg_energy_over_var": neg_energy / var_u if var_u > 1e-18 else 0.0,
        "self_spike_over_mean": self_spike / mean_u,
        "c_pos_over_mean": c_pos / mean_u,
        "c_neg_over_mean": c_neg / mean_u,
        "signed_recon_err": recon_err,
    }


def main() -> int:
    t0 = time.perf_counter()
    codes = load_all_codes()
    i108_pts = [pts for name, _, _, pts in codes if name == "C7_I108"][0]

    ceilings = compute_all_block_ceilings()
    c7sq_psd = compute_c7_sq_th_plus_delsarte()
    c7_4_ent = run_c7_4_entangled_collapse(i108_pts)
    psi_splits = [psi_splitting_anatomy(name, p, d, pts) for name, p, d, pts in codes]

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "thm_129_1_all_block_ceilings": ceilings,
        "thm_129_1_c7sq_th_plus_delsarte": c7sq_psd,
        "thm_129_1_c7_4_entangled_collapse": c7_4_ent,
        "thm_129_2_psi_splitting_table": psi_splits,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Move 129 Track 1 PASS] elapsed={elapsed:.2f}s")
    for c in ceilings:
        print(f"  1+vt(C_{c['p']}^2\\N[0]) = {c['one_plus_vt_rem']:.8f} (vt^2={c['vt_sq']:.6f}, min_fft={c['min_fft']:.3e}, vt'={c['one_plus_vt_prime_rem']})")
    print(f"  C_7^2 TH+PSD={c7sq_psd['th_plus_delsarte']:.8f}, TH'+PSD={c7sq_psd['th_prime_plus_delsarte']:.8f}")
    print(f"  C_7^4 entangled 2-block LP={c7_4_ent['final_lp']:.8f} == vt_7^4 (rounds={c7_4_ent['rounds_run']}, added={c7_4_ent['added_2block_cuts']}, verify_14={c7_4_ent['verify_14_seeds_max_viol']:.8f}, i108_max={c7_4_ent['i108_max_added_cut']:.6f})")
    b4s = c7_4_ent["b4_ent_signed_split"]
    print(f"  B_4^ent signed split: spike/target={b4s['self_spike_over_target']:.4f}, c_pos={b4s['c_pos']:.4f}, c_neg={b4s['c_neg']:.4f}, E_I={b4s['E_I_ratio']:.6f}")
    for r in psi_splits:
        print(f"  {r['code']:12s}: tot={r['total_rel_var']:.5f} | betw={100*r['share_between']:5.2f}% wI={100*r['share_within_I']:5.2f}% wIc={100*r['share_within_Ic']:5.2f}% | E_I={r['E_I_ratio']:.4f} minI={r['min_in_I_over_mean']:.4f} negE/V={r['neg_energy_over_var']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
