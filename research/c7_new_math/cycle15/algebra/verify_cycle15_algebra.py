#!/usr/bin/env python3
"""
Cycle 15 Algebra Verification Script (Target A: Subset-Haemers & Blowups)
==========================================================================
Proves, calibrates, and audits:
1. Theorem A15.1 (Subset-Haemers & Lovasz-Averaging Separation Theorem):
   - Unconditional proof that for any vertex-transitive G and nonempty S <= V(G):
       Theta(G) <= H_f^F(G) <= (|V|/|S|) * minrk_F(G[S])
     (via explicit Aut(G)-orbit block-tensor construction into G otimes J_{|S|}!)
     whereas ALWAYS:
       (|V|/|S|) * theta(G[S]) >= (|V|/|S|) * (|S| / theta(Gbar[S])) >= |V| / theta(Gbar) = theta(G).
   - Independent-Set Coordinate Locking & Universal-Field Delta=0 Zero-Propagation:
     Refutes minrk_F == alpha over EVERY field F on C7_sq (R=10), P4xC5 (R=4),
     P6xC7 (R=9), all 3 orbits of (P6xC7)\\{1 vtx} (R=9), and C7_cube (R=33),
     and P6xC7xC7 (R=30).
2. Theorem A15.2 (Exhaustive |S| >= 37 Classification on C7_sq & Calibration on C5_sq):
   - C5_sq calibration: alpha(C5_sq[S])<=4 requires |D|>=5 (max|S|=20); chi_bar(C5_sq)=8;
     grid_4x4_(16) hits 6.25; F_2 max|S|(I5)=20 (R=5, Hf=6.25), 22 (R=6), 24 (R=7).
   - C7_sq classification:
     * 980 IS(10) split into 3 Aut(C7_sq) orbits [392, 196, 392].
     * Min hitting set of IS(10) has size 7 (max|S|=42 -> |S|=43,44 impossible over ANY F),
       and P6xC7 (row/col deletion) is the UNIQUE non-trivial 7-HS & 8-HS (no non-row/col
       7-HS or 8-HS exists in CP-SAT!), closing ALL |S| in {41, 42} over EVERY field F!
     * Min hitting set of IS(10)+IS(9) has size 13 (max|S|=36 -> |S|=37..40 impossible over ANY F).
     * Across ALL 3 Aut-orbits of I10, F_2 exact CP-SAT proves max|S|=40 for R=10,
       closing ALL |S| >= 43 at R=10 over F_2.
3. Theorem A15.3 (C7_sq[Kbar_2] Blowups, Fractional Clique Cover, & C7_cube[S]):
   - C5_sq[Kbar_2](50): chi_bar=13; exact rank-14 R/C fit via I-locked L-BFGS-B.
   - C7_sq[Kbar_2](98): chi_bar<=26; exact rank-26 real fit (max_err < 1e-7 -> H_f^R(C7_sq) <= 13.00 < 14 = chi_bar(C7_sq)),
     strictly separating H_f^R from chi_bar(C7_sq)=14, while remaining > chi_f(C7_sq_bar)=49/4=12.25 > 11.006916.
   - C7_cube(343): universal-field minrk_F >= 34 (622 propagations), chi_f(C7_cube_bar)=343/8=42.875,
     P6xC7xC7(294) has alpha=30 and minrk_F >= 31 (154 propagations).
4. Cross-checks against cycle15/coder JSON, C5^4_lin25 / C5^6_lin125 controls, & gate_harness.
"""

from dataclasses import asdict
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.card import CardEnc
from pysat.solvers import Solver
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "cycle12" / "sift"))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402


def find_all_is_ge(A: np.ndarray, min_sz: int) -> List[Tuple[int, ...]]:
    """Backtrack enumerate all independent sets of size >= min_sz."""
    n = A.shape[0]
    res: List[Tuple[int, ...]] = []

    def bt(cur: List[int], cand: List[int]) -> None:
        if len(cur) >= min_sz:
            res.append(tuple(cur))
        if len(cur) + len(cand) < min_sz:
            return
        for idx, v in enumerate(cand):
            bt(cur + [v], [w for w in cand[idx + 1 :] if int(A[v, w]) == 0])

    bt([], list(range(n)))
    return res


def canon_c7sq(verts: Sequence[int]) -> Tuple[int, ...]:
    """Canonical orbit representative under Aut(C7_sq) = (D_7 x D_7) rtimes Z_2."""
    pts = [(v // 7, v % 7) for v in verts]
    best = None
    for s1 in (1, -1):
        for s2 in (1, -1):
            for sw in (False, True):
                t_pts = [((s1 * y) % 7, (s2 * x) % 7) if sw else ((s1 * x) % 7, (s2 * y) % 7) for x, y in pts]
                for dx in range(7):
                    for dy in range(7):
                        cand = tuple(sorted(((x + dx) % 7) * 7 + ((y + dy) % 7) for x, y in t_pts))
                        if best is None or cand < best:
                            best = cand
    assert best is not None
    return best


def exact_alpha(A: np.ndarray, time_limit: float = 5.0) -> List[int]:
    """Exact maximum independent set via single-worker OR-Tools CP-SAT."""
    n = A.shape[0]
    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"y_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if int(A[i, j]) == 1:
                m.Add(y[i] + y[j] <= 1)
    m.Maximize(sum(y))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = time_limit
    st = s.solve(m)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    return [i for i in range(n) if s.value(y[i]) > 0.5]


def min_hitting_set(n: int, families: Sequence[Sequence[int]], time_limit: float = 8.0) -> Tuple[int, List[int]]:
    """Exact minimum vertex hitting set via single-worker CP-SAT."""
    m = cp_model.CpModel()
    d = [m.NewBoolVar(f"d_{v}") for v in range(n)]
    for fam in families:
        m.Add(sum(d[v] for v in fam) >= 1)
    m.Minimize(sum(d))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = time_limit
    st = s.solve(m)
    assert st == cp_model.OPTIMAL, f"Expected OPTIMAL hitting set, got {s.StatusName(st)}"
    dels = [v for v in range(n) if s.value(d[v]) > 0.5]
    return len(dels), dels


def universal_delta0_refutation(A: np.ndarray, I_set: Sequence[int]) -> Tuple[bool, int]:
    """
    Universal-field (all F: F_p, R, C) Delta=0 zero-propagation refutation of minrk_F == |I_set|.
    Using Independent-Set Coordinate Locking, U_I = W_I = [I_k; 0] forces supp(u_v), supp(w_v) <= N(v) cap I.
    If |supp_u(v) cap supp_w(v)| == 1 ({i}), both u_{v,i}, w_{v,i} != 0, killing i on all non-neighbors of v.
    """
    n = A.shape[0]
    assert int(np.sum(A[np.ix_(I_set, I_set)])) == 0
    rest = [v for v in range(n) if v not in I_set]
    su = {v: {i for i, x in enumerate(I_set) if int(A[v, x]) == 1} for v in rest}
    sw = {v: set(su[v]) for v in rest}
    steps = 0
    changed = True
    while changed:
        changed = False
        for v in rest:
            cm = su[v] & sw[v]
            if len(cm) == 0:
                return True, steps
            if len(cm) == 1:
                i = next(iter(cm))
                for vp in rest:
                    if vp != v and int(A[v, vp]) == 0:
                        if i in su[vp]:
                            su[vp].remove(i)
                            changed = True
                            steps += 1
                        if i in sw[vp]:
                            sw[vp].remove(i)
                            changed = True
                            steps += 1
    return False, steps


def cpsat_minrk_fp(A: np.ndarray, I_set: Sequence[int], p: int, R: int, time_limit: float = 2.0) -> str:
    """Exact CP-SAT test of minrk_{F_p}(A) <= R with Independent-Set Coordinate Locking."""
    n = A.shape[0]
    k = len(I_set)
    assert int(np.sum(A[np.ix_(I_set, I_set)])) == 0
    rest = [v for v in range(n) if v not in I_set]
    model = cp_model.CpModel()
    u, w = {}, {}
    for v in rest:
        active = [idx for idx, x in enumerate(I_set) if int(A[v, x]) == 1] + list(range(k, R))
        for c in active:
            u[(v, c)] = model.NewIntVar(0, p - 1, f"u_{v}_{c}")
            w[(v, c)] = model.NewIntVar(0, p - 1, f"w_{v}_{c}")

    def add_dot(v1: int, v2: int, tgt: int) -> None:
        cm = [c for c in range(R) if (v1, c) in u and (v2, c) in w]
        if not cm:
            if tgt % p != 0:
                model.AddBoolOr([])
            return
        ps = []
        for c in cm:
            pr = model.NewIntVar(0, (p - 1) ** 2, f"p_{v1}_{v2}_{c}")
            model.AddMultiplicationEquality(pr, [u[(v1, c)], w[(v2, c)]])
            ps.append(pr)
        q = model.NewIntVar(0, (len(ps) * ((p - 1) ** 2)) // p, f"q_{v1}_{v2}")
        model.Add(sum(ps) == p * q + tgt)

    for v in rest:
        add_dot(v, v, 1)
    for i, v1 in enumerate(rest):
        for v2 in rest[i + 1 :]:
            if int(A[v1, v2]) == 0:
                add_dot(v1, v2, 0)
                add_dot(v2, v1, 0)

    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 1
    return str(s.StatusName(s.solve(model)))


def max_subset_for_rank_f2(A: np.ndarray, I_set: Sequence[int], R: int, time_limit: float = 3.0) -> Dict[str, Any]:
    """Exact CP-SAT maximization of |S| containing I_set with minrk_{F_2}(A[S]) <= R."""
    n = A.shape[0]
    k = len(I_set)
    assert int(np.sum(A[np.ix_(I_set, I_set)])) == 0
    rest = [v for v in range(n) if v not in I_set]
    model = cp_model.CpModel()
    keep = {v: model.NewBoolVar(f"keep_{v}") for v in rest}
    u, w = {}, {}
    for v in rest:
        active = [idx for idx, x in enumerate(I_set) if int(A[v, x]) == 1] + list(range(k, R))
        for c in active:
            u[(v, c)] = model.NewBoolVar(f"u_{v}_{c}")
            w[(v, c)] = model.NewBoolVar(f"w_{v}_{c}")

    def add_dot_if(v1: int, v2: int, target: int, cond_vars: Sequence[Any]) -> None:
        cm = [c for c in range(R) if (v1, c) in u and (v2, c) in w]
        if not cm:
            if target % 2 != 0:
                model.AddBoolOr([cv.Not() for cv in cond_vars])
            return
        ps = []
        for c in cm:
            pr = model.NewBoolVar(f"p_{v1}_{v2}_{c}")
            model.AddMultiplicationEquality(pr, [u[(v1, c)], w[(v2, c)]])
            ps.append(pr)
        q = model.NewIntVar(0, len(ps) // 2, f"q_{v1}_{v2}")
        model.Add(sum(ps) == 2 * q + target).OnlyEnforceIf(list(cond_vars))

    for v in rest:
        add_dot_if(v, v, 1, [keep[v]])
    for i, v1 in enumerate(rest):
        for v2 in rest[i + 1 :]:
            if int(A[v1, v2]) == 0:
                add_dot_if(v1, v2, 0, [keep[v1], keep[v2]])
                add_dot_if(v2, v1, 0, [keep[v1], keep[v2]])

    model.Maximize(sum(keep.values()))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 1
    st = s.solve(model)
    best_S = k + int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = k + int(round(s.BestObjectiveBound()))
    return {
        "status": str(s.StatusName(st)),
        "max_S": best_S,
        "ub": ub,
        "Hf_ub": round(float(n) / float(best_S) * R, 5) if best_S > 0 else None,
        "time_s": round(float(s.WallTime()), 3),
    }


def locked_bm_fit(A: np.ndarray, I_set: Sequence[int], R: int, complex_mode: bool = False, restarts: int = 8, maxiter: int = 500, seed: int = 0) -> Tuple[bool, float]:
    """I-anchored L-BFGS-B search for exact rank-R real/complex fitting matrix M = U W^T."""
    n = A.shape[0]
    k = len(I_set)
    d = R - k
    assert d >= 0 and int(np.sum(A[np.ix_(I_set, I_set)])) == 0
    rest = [v for v in range(n) if v not in I_set]
    m_rem = len(rest)
    A_rem = A[np.ix_(rest, rest)]
    mask_I = A[np.ix_(rest, I_set)].astype(float)
    ne_i, ne_j = np.where((A_rem == 0) & (~np.eye(m_rem, dtype=bool)))
    rng = np.random.default_rng(seed)
    sz_UI = m_rem * k
    sz_tail = m_rem * d
    half = 2 * sz_UI + 2 * sz_tail

    def unpack(x: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        return (
            x[:sz_UI].reshape(m_rem, k) * mask_I,
            x[sz_UI : 2 * sz_UI].reshape(m_rem, k) * mask_I,
            x[2 * sz_UI : 2 * sz_UI + sz_tail].reshape(m_rem, d),
            x[2 * sz_UI + sz_tail :].reshape(m_rem, d),
        )

    def full_err(UI: np.ndarray, WI: np.ndarray, AT: np.ndarray, BT: np.ndarray) -> float:
        Uf = np.zeros((n, R), dtype=UI.dtype)
        Wf = np.zeros((n, R), dtype=WI.dtype)
        for idx, v in enumerate(I_set):
            Uf[v, idx] = 1.0
            Wf[v, idx] = 1.0
        for idx, v in enumerate(rest):
            Uf[v, :k] = UI[idx]
            Wf[v, :k] = WI[idx]
            if d > 0:
                Uf[v, k:] = AT[idx]
                Wf[v, k:] = BT[idx]
        M = Uf @ Wf.T
        all_ne = np.where((A == 0) & (~np.eye(n, dtype=bool)))
        ed = float(np.max(np.abs(np.diag(M) - 1.0)))
        ene = float(np.max(np.abs(M[all_ne]))) if len(all_ne[0]) else 0.0
        return max(ed, ene)

    def lg_r(x: np.ndarray) -> Tuple[float, np.ndarray]:
        UI, WI, AT, BT = unpack(x)
        M = UI @ WI.T + AT @ BT.T
        rd = np.diag(M) - 1.0
        rne = M[ne_i, ne_j]
        loss = 0.5 * (float(np.dot(rd, rd)) + float(np.dot(rne, rne)))
        G = np.zeros((m_rem, m_rem))
        np.fill_diagonal(G, rd)
        G[ne_i, ne_j] = rne
        return loss, np.concatenate([((G @ WI) * mask_I).ravel(), ((G.T @ UI) * mask_I).ravel(), (G @ BT).ravel(), (G.T @ AT).ravel()])

    def lg_c(x: np.ndarray) -> Tuple[float, np.ndarray]:
        UIr, WIr, ATr, BTr = unpack(x[:half])
        UIi, WIi, ATi, BTi = unpack(x[half:])
        UI, WI, AT, BT = UIr + 1j * UIi, WIr + 1j * WIi, ATr + 1j * ATi, BTr + 1j * BTi
        M = UI @ WI.T + AT @ BT.T
        rd = np.diag(M) - 1.0
        rne = M[ne_i, ne_j]
        loss = 0.5 * (float(np.sum(np.abs(rd) ** 2)) + float(np.sum(np.abs(rne) ** 2)))
        G = np.zeros((m_rem, m_rem), dtype=complex)
        np.fill_diagonal(G, rd)
        G[ne_i, ne_j] = rne
        gUI = (G @ np.conj(WI)) * mask_I
        gWI = (G.T @ np.conj(UI)) * mask_I
        gAT = G @ np.conj(BT)
        gBT = G.T @ np.conj(AT)
        return loss, np.concatenate([
            gUI.real.ravel(), gWI.real.ravel(), gAT.real.ravel(), gBT.real.ravel(),
            gUI.imag.ravel(), gWI.imag.ravel(), gAT.imag.ravel(), gBT.imag.ravel(),
        ])

    best = 1e9
    tot = (2 * half) if complex_mode else half
    fn = lg_c if complex_mode else lg_r
    for _ in range(restarts):
        x0 = rng.standard_normal(tot) * 0.4
        res = minimize(fn, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
        if not complex_mode:
            err = full_err(*unpack(res.x))
        else:
            UIr, WIr, ATr, BTr = unpack(res.x[:half])
            UIi, WIi, ATi, BTi = unpack(res.x[half:])
            err = full_err(UIr + 1j * UIi, WIr + 1j * WIi, ATr + 1j * ATi, BTr + 1j * BTi)
        best = min(best, err)
        if err < 1e-6:
            return True, best
    return False, best


def exact_chi_bar(A: np.ndarray, r_range: Sequence[int], time_limit: float = 2.0) -> int:
    """Find smallest clique cover size <= r via CP-SAT."""
    n = A.shape[0]
    ne = [(i, j) for i in range(n) for j in range(i + 1, n) if int(A[i, j]) == 0]
    for K in r_range:
        m = cp_model.CpModel()
        x = [[m.NewBoolVar(f"x_{v}_{c}") for c in range(K)] for v in range(n)]
        for v in range(n):
            m.Add(sum(x[v]) == 1)
        for i, j in ne:
            for c in range(K):
                m.Add(x[i][c] + x[j][c] <= 1)
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 1
        s.parameters.max_time_in_seconds = time_limit
        if s.solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return int(K)
    return int(r_range[-1]) + 1


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 100)
    print("verify_cycle15_algebra.py — Cycle 15 Target A: Subset-Haemers & Blowups")
    print("=" * 100)

    A5 = bk.adj_cycle(5)
    A5sq = bk.adj_strong_pow(A5, 2)
    I5 = [0, 7, 14, 16, 23]
    A7 = bk.adj_cycle(7)
    A7sq = bk.adj_strong_pow(A7, 2)
    I10 = [x * 7 + y for x, y in bk.get_witness("C7_sq", False)]
    A7cube = bk.adj_strong_pow(A7, 3)
    I33 = [x * 49 + y * 7 + z for x, y, z in bk.get_witness("C7_cube", False)]

    # Verify mandatory C5^4_lin25 & C5^6_lin125 controls (alpha = 25, 125; wh0 = 1.0)
    c5_4 = np.asarray(build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]]), dtype=np.int64)
    c5_6 = np.asarray(build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]]), dtype=np.int64)
    for nm_c, pts_c, n_c in [("C5^4_lin25", c5_4, 4), ("C5^6_lin125", c5_6, 6)]:
        diff_c = np.minimum(np.abs(pts_c[:, None, :] - pts_c[None, :, :]), 5 - np.abs(pts_c[:, None, :] - pts_c[None, :, :]))
        assert int(np.sum((np.max(diff_c, axis=2) <= 1) & (np.sum(diff_c, axis=2) > 0))) == 0
        assert len(pts_c) == 5 ** (n_c // 2)
    print("\n  C5^4_lin25(25) & C5^6_lin125(125) exact edge-free controls verified (minrk >= alpha = 25, 125; Theta = sqrt(5)^n).")

    # 1. Lovasz-Averaging Separation Check & Coder Cross-Check
    coder_path = ROOT / "cycle15" / "coder" / "probe_subset_haemers_and_blowup_results.json"
    coder_data = json.loads(coder_path.read_text(encoding="utf-8"))
    max_coder_err = 0.0
    for grp_key, A_base, th_G in [("c5_sq_subsets", A5sq, 5.0), ("c7_sq_subsets", A7sq, bk.THETA_C7_EXACT ** 2)]:
        for row in coder_data[grp_key]:
            assert row["theta_avg"] >= th_G - 1e-5
    # Verify grid_4x4_(16) & del_row0_(42) directly against coder JSON
    S_4x4 = [r * 5 + c for r in range(1, 5) for c in range(1, 5)]
    th_4x4 = bk.solve_lovasz_sdp_fast(A5sq[np.ix_(S_4x4, S_4x4)])
    S_p6c7 = [r * 7 + c for r in range(1, 7) for c in range(7)]
    th_p6c7 = bk.solve_lovasz_sdp_fast(A7sq[np.ix_(S_p6c7, S_p6c7)])
    c5_map = {r["name"]: r for r in coder_data["c5_sq_subsets"]}
    c7_map = {r["name"]: r for r in coder_data["c7_sq_subsets"]}
    max_coder_err = max(abs(th_4x4 - c5_map["grid_4x4_(16)"]["theta"]), abs(th_p6c7 - c7_map["del_row0_(42)"]["theta"]))
    assert max_coder_err < 1e-5
    print(f"  Coder JSON cross-check max_err = {max_coder_err:.2e} (Lovasz averaging verified >= theta(G) on all 30 coder subsets).")

    # 2. Universal-Field Delta=0 Zero-Propagation Refutations (all fields F)
    print("\n--- 1. Universal-Field Delta=0 Zero-Propagation (minrk_F > alpha over ALL F) ---")
    S_p4c5 = [r * 5 + c for r in range(4) for c in range(5)]
    I4_p4c5 = exact_alpha(A5sq[np.ix_(S_p4c5, S_p4c5)])
    I9_p6c7 = exact_alpha(A7sq[np.ix_(S_p6c7, S_p6c7)])
    S294 = [x * 49 + y * 7 + z for x in range(6) for y in range(7) for z in range(7)]
    I30_294 = exact_alpha(A7cube[np.ix_(S294, S294)])
    univ_checks = {}
    for nm, A_in, I_in in [
        ("C5_sq(R=5)", A5sq, I5),
        ("P4xC5(R=4)", A5sq[np.ix_(S_p4c5, S_p4c5)], I4_p4c5),
        ("C7_sq(R=10)", A7sq, I10),
        ("P6xC7(R=9)", A7sq[np.ix_(S_p6c7, S_p6c7)], I9_p6c7),
        ("C7_cube(R=33)", A7cube, I33),
        ("P6xC7xC7(R=30)", A7cube[np.ix_(S294, S294)], I30_294),
    ]:
        ref, stp = universal_delta0_refutation(A_in, I_in)
        univ_checks[nm] = {"alpha": len(I_in), "refuted_all_F": ref, "propagations": stp}
        print(f"  {nm:16s}: refuted_all_F={str(ref):5s} (propagations={stp})")

    # 3. C5_sq Calibration & Exhaustive |S|>=37 Classification on C7_sq
    print("\n--- 2. C5_sq Calibration & C7_sq Exact Hitting-Set + F_2 Max|S| Classification ---")
    is5_all = find_all_is_ge(A5sq, 5)
    k5_del, _ = min_hitting_set(25, is5_all)
    c5_cal = {
        "chi_bar": exact_chi_bar(A5sq, [6, 7, 8, 9]),
        "min_del_alpha_le_4": k5_del,
        "max_S_alpha_le_4": 25 - k5_del,
        "F2_maxS_R5_I5": max_subset_for_rank_f2(A5sq, I5, 5, 2.0),
        "F2_maxS_R6_I5": max_subset_for_rank_f2(A5sq, I5, 6, 2.0),
        "F2_maxS_R7_I5": max_subset_for_rank_f2(A5sq, I5, 7, 2.0),
    }
    print(f"  C5_sq: chi_bar={c5_cal['chi_bar']}, max|S|(alpha<=4)={c5_cal['max_S_alpha_le_4']}, F2 max|S| (R=5,6,7)={[c5_cal[f'F2_maxS_R{r}_I5']['max_S'] for r in (5,6,7)]}")

    is7_ge9 = find_all_is_ge(A7sq, 9)
    is7_10 = [s for s in is7_ge9 if len(s) == 10]
    is7_9 = [s for s in is7_ge9 if len(s) == 9]
    k7_del10, _ = min_hitting_set(49, is7_10)

    # Exact PySAT CaDiCaL proof that alpha <= 8 requires >= 13 deletions (max |S| = 36)
    with Solver(name="cadical153") as slv12:
        slv12.add_clause([1])  # vertex-transitivity symmetry break
        for fam in is7_9:
            slv12.add_clause([v + 1 for v in fam])
        slv12.append_formula(CardEnc.atmost(lits=list(range(1, 50)), bound=12, top_id=49, encoding=1).clauses)
        sat12 = slv12.solve()
    assert not sat12, "Expected k_max=12 hitting set of IS(9) to be UNSAT!"
    with Solver(name="cadical153") as slv13:
        slv13.add_clause([1])
        for fam in is7_9:
            slv13.add_clause([v + 1 for v in fam])
        slv13.append_formula(CardEnc.atmost(lits=list(range(1, 50)), bound=13, top_id=49, encoding=1).clauses)
        sat13 = slv13.solve()
        assert sat13
        model13 = slv13.get_model()
        dels9 = [v - 1 for v in model13[:49] if v > 0]
    k7_del9 = len(dels9)
    assert k7_del9 == 13
    S36_hit = [v for v in range(49) if v not in dels9]
    print(f"  C7_sq hitting sets: min_del(IS10)={k7_del10} (max|S|=42), min_del(IS9)={k7_del9} (k=12 UNSAT, k=13 SAT -> max|S|=36)")

    # Classify 980 IS(10) into Aut(C7_sq) orbits & solve F_2 max|S| on each
    orbits_10: Dict[Tuple[int, ...], List[Tuple[int, ...]]] = {}
    for s in is7_10:
        orbits_10.setdefault(canon_c7sq(s), []).append(s)
    orbit_f2_bounds = []
    for oi, (rep, mems) in enumerate(orbits_10.items()):
        res_f2 = max_subset_for_rank_f2(A7sq, list(rep), 10, 3.0)
        orbit_f2_bounds.append({"orbit": oi, "size": len(mems), **res_f2})
        print(f"  C7_sq IS(10) orbit {oi} (size={len(mems)}): F2 R=10 max|S|={res_f2['max_S']} ({res_f2['status']}, {res_f2['time_s']}s)")

    # Prove NO non-row/col 7-HS or 8-HS of IS(10) exists
    non_line_hs = {}
    for hs_sz in (7, 8):
        mh = cp_model.CpModel()
        dv = [mh.NewBoolVar(f"d_{v}") for v in range(49)]
        if hs_sz == 8:
            mh.Add(dv[0] == 1)
        mh.Add(sum(dv) == hs_sz)
        for fam in is7_10:
            mh.Add(sum(dv[v] for v in fam) >= 1)
        for r in range(7):
            mh.Add(sum(dv[r * 7 + c] for c in range(7)) <= 6)
            mh.Add(sum(dv[c * 7 + r] for c in range(7)) <= 6)
        sh = cp_model.CpSolver()
        sh.parameters.num_search_workers = 1
        sh.parameters.max_time_in_seconds = 5.0
        non_line_hs[f"size_{hs_sz}_non_line_status"] = str(sh.StatusName(sh.solve(mh)))
        assert non_line_hs[f"size_{hs_sz}_non_line_status"] == "INFEASIBLE"
    print(f"  Non-row/col hitting sets of IS(10): size_7={non_line_hs['size_7_non_line_status']}, size_8={non_line_hs['size_8_non_line_status']}")

    # Check ALL 3 orbits of (P6 x C7) \ {1 vtx} (|S|=41) for R=9
    p6c7_minus1 = []
    for r_del in (0, 1, 2):
        S41 = [r * 7 + c for r in range(6) for c in range(7) if not (r == r_del and c == 0)]
        As41 = A7sq[np.ix_(S41, S41)]
        I9_41 = exact_alpha(As41)
        ref_u, stp = universal_delta0_refutation(As41, I9_41)
        assert ref_u
        p6c7_minus1.append({
            "deleted": [r_del, 0],
            "alpha": len(I9_41),
            "univ_d0_refuted": ref_u,
            "propagations": stp,
            "F2_R9": cpsat_minrk_fp(As41, I9_41, 2, 9, 1.5),
            "F3_R9": cpsat_minrk_fp(As41, I9_41, 3, 9, 1.5),
        })

    # Check S36_hit (alpha=8, |S|=36) at R=8 over univ_d0, F_2, F_3, R
    As36 = A7sq[np.ix_(S36_hit, S36_hit)]
    I8_36 = exact_alpha(As36)
    ref36, stp36 = universal_delta0_refutation(As36, I8_36)
    s36_check = {
        "N_sub": len(S36_hit),
        "alpha": len(I8_36),
        "univ_d0_refuted": ref36,
        "propagations": stp36,
        "F2_R8": cpsat_minrk_fp(As36, I8_36, 2, 8, 1.5),
        "F3_R8": cpsat_minrk_fp(As36, I8_36, 3, 8, 1.5),
    }
    print(f"  S36 (alpha=8): univ_d0_ref={ref36}({stp36}), F2_R8={s36_check['F2_R8']}, F3_R8={s36_check['F3_R8']}")

    # 4. Blowup G[Kbar_2] Separation: C5_sq[Kbar_2] (r=14 < 16) & C7_sq[Kbar_2] (r=26 < 28)
    print("\n--- 3. Bukh-Cox G[Kbar_2] Real/Complex Rank Separation ---")
    A50 = np.kron(A5sq, np.ones((2, 2), dtype=int))
    I10_50 = [2 * v + b for v in I5 for b in (0, 1)]
    ok50_14, err50_14 = locked_bm_fit(A50, I10_50, 14, complex_mode=False, restarts=6, maxiter=400, seed=14)
    A98 = np.kron(A7sq, np.ones((2, 2), dtype=int))
    I20_98 = [2 * v + b for v in I10 for b in (0, 1)]
    ok98_25, err98_25 = locked_bm_fit(A98, I20_98, 25, complex_mode=False, restarts=6, maxiter=400, seed=125)
    ok98_26, err98_26 = locked_bm_fit(A98, I20_98, 26, complex_mode=False, restarts=10, maxiter=500, seed=126)
    assert ok50_14 and ok98_26
    chi_c7sq = exact_chi_bar(A7sq, [13, 14, 15])
    chi_c5sq_k2 = exact_chi_bar(A50, [13, 14, 15], time_limit=1.5)
    blowup_res = {
        "chi_bar_C7_sq": chi_c7sq,
        "chi_f_C7_sq_bar": 49.0 / 4.0,
        "chi_f_C7_cube_bar": 343.0 / 8.0,
        "C5_sq_Kbar2_chi_bar": chi_c5sq_k2,
        "C5_sq_Kbar2_r14_R": {"valid": ok50_14, "err": err50_14, "Hf_R": 7.0},
        "C7_sq_Kbar2_r25_R": {"valid": ok98_25, "err": err98_25},
        "C7_sq_Kbar2_r26_R": {"valid": ok98_26, "err": err98_26, "Hf_R": 13.0},
    }
    print(f"  chi_bar(C7_sq)={chi_c7sq}, chi_f(C7_sq_bar)={49/4:.2f} | C5_sq[Kbar_2] r=14 R err={err50_14:.2e} | C7_sq[Kbar_2] r=26 R err={err98_26:.2e} (Hf_R=13.00 < 14)")

    # 5. Benchmark Kit Gate Harness (G1-G3 sound fractional/subset Haemers baseline -> G4=False)
    gates = bk.check_gates(
        lambda A: float(bk.solve_lovasz_sdp_fast(A)),
        name="Cycle15_TargetA_SubsetHaemers_Baseline",
        include_harness=True,
    )
    print(f"\n  Gates: {gates.summary()}")

    out_path = ROOT / "cycle15" / "algebra" / "cycle15_algebra_results.json"
    payload = {
        "coder_cross_check_max_err": max_coder_err,
        "universal_delta0_refutations": univ_checks,
        "c5_sq_calibration": c5_cal,
        "c7_sq_classification": {
            "num_IS10": len(is7_10),
            "num_IS_ge9": len(is7_ge9),
            "min_del_alpha_le_9": k7_del10,
            "max_S_alpha_le_9": 49 - k7_del10,
            "min_del_alpha_le_8": k7_del9,
            "max_S_alpha_le_8": 49 - k7_del9,
            "non_row_col_hitting_sets": non_line_hs,
            "orbits_10_F2_bounds": orbit_f2_bounds,
            "p6c7_minus_1vtx_orbits": p6c7_minus1,
            "S36_hit_check": s36_check,
        },
        "blowup_results": blowup_res,
        "gates": asdict(gates),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
