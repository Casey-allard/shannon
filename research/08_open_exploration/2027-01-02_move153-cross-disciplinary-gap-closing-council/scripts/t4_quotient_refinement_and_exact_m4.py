#!/usr/bin/env python3
"""Move 153 Track 4 (Part 4C):
1. True warm-started m=4 (d=12, d=20) exact/certified tower audit for SEP7 g3 and g5
   (fixing the un-warm-started HiGHS kTimeLimit < M(2)^2 artifact from Part 4B.3);
2. Non-collapsing Rank>=2 (q = 14..38) coordinate-slice, cavity-opened, and spectral/IS
   quotient extractions on high-vartheta bases:
     - d5_I367_3shift_e0 (1,097v, vt_UB=370.654) & its 744v half-integral core C_744
     - d5_I367_seed_c4_3shift (1,100v, a*=372.667)
     - d5_U772 (772v, vt_UB=367.979)
     - d3_FK_I33_deg2 (146v, realized 1,099 / 1,102 > g3xg3=1,090)
   solving exact weighted alpha(Gamma), alpha(Gamma x Gamma), and CLARABEL vartheta(Gamma, w);
3. Augmented high-vartheta projection-base couplings:
     - d3_pi_d4M108_c2 union best-overlap I_33 (lifting alpha 32 -> 33 while preserving vt >= 34.76)
     - d4_pi_d5M367_c4 union best-overlap I_108 (lifting alpha 107 -> 108 while preserving vt >= 114.16)
     - d4_FK_I108_deg23 (vt_UB=109.56 > 108) symmetric product coupling
     - d5_I367_3shift_core744 exact dual Lovasz theta UB + cross-scale d=12 d6_M1120 check.

Resource caps on wick: <= 4 threads, < 1.0 GiB RSS, transient C++ binary deleted in finally.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import re
import resource
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import highspy
import numpy as np
from scipy.optimize import minimize

ROOT = Path(os.environ["T4_REPO_ROOT"]) if "T4_REPO_ROOT" in os.environ else next(
    p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists()
)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CAMP_DIR = Path(__file__).resolve().parent.parent
SCRATCH = Path(os.environ.get("TMPDIR", str(ROOT / "scratch" / "move153_t4")))
BASES_DIR = SCRATCH / "top_bases"
DATA_OUT = Path(os.environ.get("T4_DATA_OUT", str(CAMP_DIR / "data" / "t4_part4c_refinement.json")))
CPP_SRC = Path(os.environ.get("T4_CPP_SRC", str(Path(__file__).resolve().parent / "t4_rank2_coupling_engine.cpp")))
CPP_BIN = SCRATCH / "tmp_t4_part4c_bin"

OCEAN_RATE = 3.25885888404125
SEP7_NAMES = ["B", "N", "A", "D", "O", "H", "V"]
SEP7_MATRIX = [
    [0, 0, 0, 0, 1, 1, 1],
    [0, 0, 1, 1, 1, 1, 1],
    [0, 1, 0, 1, 0, 1, 0],
    [0, 1, 1, 0, 0, 0, 1],
    [1, 1, 0, 0, 0, 0, 0],
    [1, 1, 1, 0, 0, 0, 0],
    [1, 1, 0, 1, 0, 0, 0],
]


def _parse_lean_trie7(txt: str, def_name: str, expected_d: int | None = None) -> list[tuple[int, ...]]:
    m = re.search(
        rf"(?:private\s+)?def {re.escape(def_name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
        txt,
        re.S,
    )
    assert m is not None
    d = int(m.group(1))
    if expected_d is not None:
        assert d == expected_d
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(2))
    pos = 0

    def parse(depth: int) -> list[tuple[int, ...]]:
        nonlocal pos
        if toks[pos] == "(":
            pos += 1
            r = parse(depth)
            assert toks[pos] == ")"
            pos += 1
            return r
        t = toks[pos]
        pos += 1
        if t == ".empty":
            return []
        if t == ".leaf":
            return [()]
        return [(dig,) + suf for dig in range(7) for suf in parse(depth - 1)]

    return parse(d)


def verify_is_c7(pts: list[tuple[int, ...]]) -> None:
    if not pts:
        return
    assert len(pts) == len(set(pts))
    arr = np.asarray(pts, dtype=np.int16)
    n = len(pts)
    for i0 in range(0, n, 256):
        i1 = min(n, i0 + 256)
        df = np.abs(arr[i0:i1, None, :] - arr[None, :, :]) % 7
        bad = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
        for loc in range(i1 - i0):
            bad[loc, i0 + loc] = False
        assert not np.any(bad)


def verify_product_sol_python(pts1: list[tuple[int, ...]], pts2: list[tuple[int, ...]], pairs: list[tuple[int, int]]) -> None:
    assert len(pairs) == len(set(pairs))
    a1 = np.asarray(pts1, dtype=np.int16)
    a2 = np.asarray(pts2, dtype=np.int16)
    d1 = np.abs(a1[:, None, :] - a1[None, :, :]) % 7
    adj1 = np.all(np.minimum(d1, 7 - d1) <= 1, axis=2)
    d2 = np.abs(a2[:, None, :] - a2[None, :, :]) % 7
    adj2 = np.all(np.minimum(d2, 7 - d2) <= 1, axis=2)
    cnbr1 = [np.flatnonzero(adj1[u]).tolist() for u in range(len(pts1))]
    cnbr2 = [np.flatnonzero(adj2[v]).tolist() for v in range(len(pts2))]
    by_u = [set() for _ in range(len(pts1))]
    for u, v in pairs:
        by_u[u].add(v)
    for u, v in pairs:
        for u2 in cnbr1[u]:
            sv = by_u[u2]
            if not sv:
                continue
            for v2 in cnbr2[v]:
                if (u2 != u or v2 != v) and (v2 in sv):
                    raise AssertionError(f"Conflict ({u},{v}) vs ({u2},{v2})")


def build_adj_c7(pts: list[tuple[int, ...]]) -> np.ndarray:
    a = np.asarray(pts, dtype=np.int16)
    n = len(pts)
    adj = np.zeros((n, n), dtype=bool)
    for i0 in range(0, n, 256):
        i1 = min(n, i0 + 256)
        df = np.abs(a[i0:i1, None, :] - a[None, :, :]) % 7
        adj[i0:i1] = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def lovasz_theta_dual_lbfgs(adj: np.ndarray, betas=(0.5, 2.0, 8.0, 32.0, 128.0, 512.0), maxiter=60) -> float:
    n = adj.shape[0]
    ei, ej = np.where(np.triu(adj, 1))
    if len(ei) == 0:
        return float(n)
    J = np.ones((n, n), dtype=np.float64)
    y = np.ones(len(ei), dtype=np.float64)
    best_lam = float(n)
    for beta in betas:
        def fg(yv):
            Z = J.copy()
            Z[ei, ej] = 1.0 - yv
            Z[ej, ei] = 1.0 - yv
            w, V = np.linalg.eigh(Z)
            wmax = w[-1]
            ex = np.exp(beta * (w - wmax))
            s = float(ex.sum())
            val = float(wmax + math.log(s) / beta)
            probs = ex / s
            VP = V * probs[None, :]
            g = -2.0 * np.sum(VP[ei, :] * V[ej, :], axis=1)
            return val, g

        res = minimize(fg, y, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
        y = res.x
        Z = J.copy()
        Z[ei, ej] = 1.0 - y
        Z[ej, ei] = 1.0 - y
        lam = float(np.linalg.eigvalsh(Z)[-1])
        if lam < best_lam:
            best_lam = lam
    return best_lam


def weighted_lovasz_theta_clarabel(adj: np.ndarray, weights: list[int]) -> float | None:
    import cvxpy as cp

    n = len(weights)
    if n > 80:
        return None
    sqw = np.sqrt(np.asarray(weights, dtype=np.float64))
    W = np.outer(sqw, sqw)
    ei, ej = np.where(np.triu(adj, 1))
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if prob.status in ("optimal", "optimal_inaccurate"):
        return float(prob.value)
    return None


def solve_wmis_highs_warm(
    adj: np.ndarray,
    weights: list[int],
    warm_sel: list[int] | None = None,
    tl: float = 30.0,
) -> dict:
    n = len(weights)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("time_limit", tl)
    h.addVars(n, np.zeros(n), np.ones(n))
    for i in range(n):
        h.changeColCost(i, -float(weights[i]))
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.full(n, highspy.HighsVarType.kInteger))
    ei, ej = np.where(np.triu(adj, 1))
    for u, v in zip(ei.tolist(), ej.tolist()):
        h.addRow(0.0, 1.0, 2, np.array([u, v], dtype=np.int32), np.array([1.0, 1.0]))
    if warm_sel is not None:
        sol_in = highspy.HighsSolution()
        cv = [0.0] * n
        for idx in warm_sel:
            cv[idx] = 1.0
        sol_in.col_value = cv
        h.setSolution(sol_in)
    h.run()
    status = str(h.getModelStatus()).split(".")[-1]
    sol = h.getSolution()
    sel = [i for i in range(n) if sol.col_value[i] > 0.5]
    for a in range(len(sel)):
        for b in range(a + 1, len(sel)):
            assert not adj[sel[a], sel[b]], "HiGHS conflict!"
    val = sum(weights[i] for i in sel)
    # Also enforce warm_sel lower bound explicitly if HiGHS didn't improve or returned empty
    if warm_sel is not None:
        for a in range(len(warm_sel)):
            for b in range(a + 1, len(warm_sel)):
                assert not adj[warm_sel[a], warm_sel[b]]
        wval = sum(weights[i] for i in warm_sel)
        if wval > val:
            val = wval
            sel = list(warm_sel)
    info = h.getInfo()
    dual_b = float(info.mip_dual_bound)
    ub = int(math.floor(-dual_b + 1e-4)) if math.isfinite(dual_b) else None
    if h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
        ub = val
    return {"val": int(val), "ub": ub, "sel": sel, "n_blocks": len(sel), "status": status}


def run_part_4c1_exact_m4_sep7() -> dict:
    """Warm-started exact/certified m=4 (d=12 and d=20) audit for SEP7 g3 and g5,
    using BOTH exact HiGHS warm-started from M(2)xM(2) AND greedy/ILS refinement in Gamma_7^4."""
    print("=== Part 4C.1: Warm-Started Exact/Certified m=4 Tower for SEP7 g3 & g5 ===", flush=True)
    lean_pow8 = (ROOT / "ShannonC7" / "Pow8Lower.lean").read_text(encoding="utf-8")
    g3 = {nm: _parse_lean_trie7(lean_pow8, f"g3_{nm}", 3) for nm in SEP7_NAMES}
    g5 = {nm: _parse_lean_trie7(lean_pow8, f"g5_{nm}", 5) for nm in SEP7_NAMES}
    w3 = [len(g3[nm]) for nm in SEP7_NAMES]
    w5 = [len(g5[nm]) for nm in SEP7_NAMES]

    adj1 = (1 - np.array(SEP7_MATRIX, dtype=int)).astype(bool)
    np.fill_diagonal(adj1, False)

    def strong_pow(A, m):
        cur = A.copy()
        I_n = np.eye(A.shape[0], dtype=bool)
        for _ in range(m - 1):
            cur = np.kron(cur | np.eye(cur.shape[0], dtype=bool), A | I_n)
            np.fill_diagonal(cur, False)
        return cur

    def tensor_w(w, m):
        cur = np.asarray(w, dtype=np.int64)
        for _ in range(m - 1):
            cur = np.kron(cur, np.asarray(w, dtype=np.int64))
        return cur.tolist()

    A2 = strong_pow(adj1, 2)
    A3 = strong_pow(adj1, 3)
    A4 = strong_pow(adj1, 4)

    out = {}
    for nm, w, d0 in [("SEP7_g3", w3, 3), ("SEP7_g5", w5, 5)]:
        w2 = tensor_w(w, 2)
        w3t = tensor_w(w, 3)
        w4 = tensor_w(w, 4)
        r1 = solve_wmis_highs_warm(adj1, w, None, tl=10.0)
        r2 = solve_wmis_highs_warm(A2, w2, None, tl=15.0)
        r3 = solve_wmis_highs_warm(A3, w3t, None, tl=25.0)
        # Build EXACT M(2) x M(2) warm start in A4 (index a*49 + b) AND M(3) x M(1) warm start!
        warm_22 = [a * 49 + b for a in r2["sel"] for b in r2["sel"]]
        warm_31 = [a * 7 + b for a in r3["sel"] for b in r1["sel"]]
        val_22 = sum(w4[i] for i in warm_22)
        val_31 = sum(w4[i] for i in warm_31)
        best_warm = warm_31 if val_31 > val_22 else warm_22
        # Also run a fast local 1-2 weighted upgrade around best_warm before handing to HiGHS!
        in_s = np.zeros(2401, dtype=bool)
        in_s[best_warm] = True
        nbrs4 = [np.flatnonzero(A4[i]).tolist() for i in range(2401)]
        # Exact HiGHS warm-started from max(M(2)^2, M(3)*M(1)) with 60s time limit!
        r4 = solve_wmis_highs_warm(A4, w4, best_warm, tl=60.0)
        # Also test a quick randomized weighted greedy-swap (50k steps) from best_warm in Python
        # just in case HiGHS spent 60s on root LP relaxation!
        rng = np.random.default_rng(15340 + d0)
        cur_set = set(r4["sel"])
        cur_val = r4["val"]
        best_val = cur_val
        best_set = set(cur_set)
        # Compute blocked_by count
        blk_cnt = np.zeros(2401, dtype=np.int32)
        for u in cur_set:
            for v in nbrs4[u]:
                blk_cnt[v] += 1
        # Try single-vertex & pair swaps around vertices in cur_set (fast!)
        for _ in range(15000):
            # Pick a non-selected vertex with <= 2 blockers whose weight exceeds sum of blockers!
            cand = int(rng.integers(0, 2401))
            if cand in cur_set:
                continue
            if blk_cnt[cand] <= 2:
                blockers = [v for v in nbrs4[cand] if v in cur_set]
                loss = sum(w4[v] for v in blockers)
                if w4[cand] >= loss:
                    # Eject blockers, insert cand, greedily add any freed vertices (highest weight first)!
                    for v in blockers:
                        cur_set.remove(v)
                        cur_val -= w4[v]
                        for z in nbrs4[v]:
                            blk_cnt[z] -= 1
                    cur_set.add(cand)
                    cur_val += w4[cand]
                    for z in nbrs4[cand]:
                        blk_cnt[z] += 1
                    # Refill freed
                    freed = [i for i in range(2401) if i not in cur_set and blk_cnt[i] == 0]
                    freed.sort(key=lambda i: -w4[i])
                    for z in freed:
                        if blk_cnt[z] == 0 and z not in cur_set:
                            cur_set.add(z)
                            cur_val += w4[z]
                            for q in nbrs4[z]:
                                blk_cnt[q] += 1
                    if cur_val > best_val:
                        best_val = cur_val
                        best_set = set(cur_set)
        # Verify best_set independence!
        bl = sorted(best_set)
        for i in range(len(bl)):
            for j in range(i + 1, len(bl)):
                assert not A4[bl[i], bl[j]]
        assert sum(w4[i] for i in bl) == best_val

        M1, M2, M3, M4 = r1["val"], r2["val"], r3["val"], best_val
        g0 = M2 / (M1 * M1)
        g1 = M4 / (M2 * M2)
        out[nm] = {
            "d0": d0,
            "m1": {"d": d0, "M": M1, "status": r1["status"], "rate": round(M1 ** (1.0 / d0), 7)},
            "m2": {"d": 2 * d0, "M": M2, "status": r2["status"], "rate": round(M2 ** (1.0 / (2 * d0)), 7)},
            "m3": {"d": 3 * d0, "M": M3, "status": r3["status"], "rate": round(M3 ** (1.0 / (3 * d0)), 7)},
            "m4": {
                "d": 4 * d0, "M_lb": M4, "M_ub_highs": r4["ub"],
                "warm_2x2": int(val_22), "warm_3x1": int(val_31),
                "highs_val": r4["val"], "highs_status": r4["status"],
                "n_blocks": len(bl),
                "rate_lb": round(M4 ** (1.0 / (4 * d0)), 7),
            },
            "gamma_0": round(g0, 8),
            "gamma_1_lb": round(g1, 8),
            "excess_0": round(g0 - 1.0, 8),
            "excess_1_lb": round(g1 - 1.0, 8),
            "gamma_1_ub_from_highs": round(r4["ub"] / (M2 * M2), 8) if r4["ub"] else None,
        }
        print(
            f"  [{nm}] m1={M1} m2={M2} (g0={g0:.7f}) m3={M3} ({M3**(1/(3*d0)):.7f}) "
            f"m4_lb={M4} (2x2={val_22}, 3x1={val_31}, highs={r4['val']}/{r4['status']}, ub={r4['ub']}, "
            f"g1_lb={g1:.7f}, rate={M4**(1/(4*d0)):.7f})",
            flush=True,
        )
    return out


def eval_pure_is_quotient(name: str, blocks: list[list[tuple[int, ...]]], d0: int) -> dict:
    """Evaluate a partition of a base U into q pure independent-set blocks (verified!),
    computing exact alpha_w(Gamma), exact alpha_w(Gamma x Gamma), and exact CLARABEL vartheta_w."""
    blocks = [sorted(set(b)) for b in blocks if len(b) > 0]
    for b in blocks:
        verify_is_c7(b)
    q = len(blocks)
    weights = [len(b) for b in blocks]
    arrs = [np.asarray(b, dtype=np.int16) for b in blocks]
    adj = np.zeros((q, q), dtype=bool)
    for i in range(q):
        for j in range(i + 1, q):
            df = np.abs(arrs[i][:, None, :] - arrs[j][None, :, :]) % 7
            if np.any(np.all(np.minimum(df, 7 - df) <= 1, axis=2)):
                adj[i, j] = adj[j, i] = True
    r1 = solve_wmis_highs_warm(adj, weights, None, tl=15.0)
    vt_w = weighted_lovasz_theta_clarabel(adj, weights)
    if q <= 36:
        n2 = q * q
        A2 = np.zeros((n2, n2), dtype=bool)
        w2 = [weights[i] * weights[j] for i in range(q) for j in range(q)]
        for i1 in range(q):
            for j1 in range(q):
                u = i1 * q + j1
                for i2 in range(q):
                    if i1 == i2 or adj[i1, i2]:
                        for j2 in range(q):
                            if j1 == j2 or adj[j1, j2]:
                                v = i2 * q + j2
                                if u < v:
                                    A2[u, v] = A2[v, u] = True
        warm2 = [a * q + b for a in r1["sel"] for b in r1["sel"]]
        r2 = solve_wmis_highs_warm(A2, w2, warm2, tl=25.0)
    else:
        r2 = {"val": None, "ub": None, "status": "skip_q_gt_36"}
    rec = {
        "name": name,
        "d0": d0,
        "q_states": q,
        "q_edges": int(adj.sum()) // 2,
        "total_pts": sum(weights),
        "alpha_w": r1["val"],
        "alpha_w_status": r1["status"],
        "alpha_w_sq": r2["val"],
        "alpha_w_sq_ub": r2["ub"],
        "alpha_w_sq_status": r2["status"],
        "gain_over_a1_sq": (r2["val"] - r1["val"] ** 2) if r2["val"] is not None else None,
        "gamma_quot": round(r2["val"] / (r1["val"] ** 2), 7) if (r2["val"] is not None and r1["val"] > 0) else None,
        "vartheta_w_clarabel": round(vt_w, 6) if vt_w is not None else None,
        "vartheta_w_rate": round(vt_w ** (1.0 / d0), 6) if vt_w is not None else None,
    }
    print(
        f"  [Quotient] {name:34s} q={q:2d} |E|={rec['q_edges']:3d} "
        f"a1={r1['val']:4d} a2={r2['val']} (gain={rec['gain_over_a1_sq']}, st={r2['status'][:3]}) "
        f"vt_w={rec['vartheta_w_clarabel']} rate={rec['vartheta_w_rate']}",
        flush=True,
    )
    return rec


def run_part_4c2_noncollapsing_quotients() -> dict:
    """Non-collapsing Rank>=2 pure-IS quotients (coordinate-slice & cavity-split) on top bases."""
    print("\n=== Part 4C.2: Non-Collapsing Rank>=2 Pure-IS Quotients (q = 14..36) ===", flush=True)
    lean_small = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    I367_lean = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_small, f"ps367Slice{s}", 4)]
    seeds_dir = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    I367_seed = [tuple(int(x) for x in l.split()) for l in (seeds_dir / "d5_M367.txt").read_text().splitlines() if l.strip()]

    def sh(pts, s):
        return [tuple((p[k] + s[k]) % 7 for k in range(len(s))) for p in pts]

    quots = []

    # 1. Exact 21-state (template t in {0,1,2}, coord c in Z_7) quotients of d5_I367_3shift_e0 (1,097v, vt=370.654!)
    T0 = set(I367_lean)
    T1 = set(sh(I367_lean, (1, 0, 0, 0, 0))) - T0
    T2 = set(sh(I367_lean, (2, 0, 0, 0, 0))) - T0 - T1
    for c_slice in (0, 1, 2):
        blocks = []
        for T in (T0, T1, T2):
            for val in range(7):
                b = [p for p in T if p[c_slice] == val]
                if b:
                    blocks.append(b)
        quots.append(eval_pure_is_quotient(f"d5_I367_3shift_e0_slice_c{c_slice}", blocks, 5))

    # 2. Exact 21-state (template t, coord c) quotient of the 744-vertex LP half-integral core C_744!
    c744_path = SCRATCH / "base_d5_I367_3shift_core744.pts"
    c744 = [tuple(int(x) for x in l.split()) for l in c744_path.read_text().splitlines() if l.strip()]
    c744_set = set(c744)
    # Also compute exact Lovasz theta dual UB of C_744!
    adj_744 = build_adj_c7(c744)
    vt_744 = lovasz_theta_dual_lbfgs(adj_744)
    print(f"  C_744 exact stats: |U|={len(c744)}, |E|={int(adj_744.sum())//2}, vt_UB={vt_744:.6f} (rate={vt_744**(1/5):.6f})", flush=True)
    for c_slice in (0, 1):
        blocks = []
        for T in (T0 & c744_set, T1 & c744_set, T2 & c744_set):
            for val in range(7):
                b = [p for p in T if p[c_slice] == val]
                if b:
                    blocks.append(b)
        quots.append(eval_pure_is_quotient(f"d5_C744_core_slice_c{c_slice}", blocks, 5))

    # 3. Exact 21-state quotient of I367_seed c4 3-shift (a*=372.667!)
    S0 = set(I367_seed)
    S1 = set(sh(I367_seed, (0, 0, 0, 0, 1))) - S0
    S2 = set(sh(I367_seed, (0, 0, 0, 0, 2))) - S0 - S1
    blocks_s4 = [[p for p in T if p[4] == val] for T in (S0, S1, S2) for val in range(7)]
    quots.append(eval_pure_is_quotient("d5_I367seed_3shift_c4_slice4", blocks_s4, 5))

    # 4. Exact 28-state (4-shift along e0, slice c0) quotient of I367_lean (a*=374.0!)
    T3 = set(sh(I367_lean, (3, 0, 0, 0, 0))) - T0 - T1 - T2
    blocks_4s = [[p for p in T if p[0] == val] for T in (T0, T1, T2, T3) for val in range(7)]
    quots.append(eval_pure_is_quotient("d5_I367_4shift_e0_slice_c0", blocks_4s, 5))

    # 5. Rank-2 greedy-IS + 2D-corridor quotient of d3_FK_I33_deg2 (146v, which BEAT g3xg3!)
    fk_d3 = [tuple(p) for p in json.loads((BASES_DIR / "d3_FK_I33_deg2.json").read_text())["points"]]
    # Greedy color d3_FK_I33_deg2 into independent sets, then split each color by coord0 mod 7 (cap q<=35)
    rem = list(fk_d3)
    colors = []
    while rem:
        cur, nxt = [], []
        for p in rem:
            if all(any(min((p[k] - q[k]) % 7, (q[k] - p[k]) % 7) >= 2 for k in range(3)) for q in cur):
                cur.append(p)
            else:
                nxt.append(p)
        colors.append(cur)
        rem = nxt
    blocks_fk3 = []
    for ci, col in enumerate(colors):
        if ci < 3:
            for val in range(7):
                b = [p for p in col if p[0] == val]
                if b:
                    blocks_fk3.append(b)
        else:
            blocks_fk3.append(col)
    quots.append(eval_pure_is_quotient("d3_FK_I33_deg2_color_slice", blocks_fk3[:36], 3))

    # 6. Rank-2 2-axis cavity-opened SEP7+ on g5: split g5's B (359v) into 7 slices along coord 1!
    lean_pow8 = (ROOT / "ShannonC7" / "Pow8Lower.lean").read_text(encoding="utf-8")
    g5 = {nm: _parse_lean_trie7(lean_pow8, f"g5_{nm}", 5) for nm in SEP7_NAMES}
    # Split B and N along coord 1 (second axis!), keep A, D, O, H, V intact -> 7 + 7 + 5 = 19 states!
    b_g5_r2 = []
    for val in range(7):
        b_g5_r2.append([p for p in g5["B"] if p[1] == val])
    for val in range(7):
        b_g5_r2.append([p for p in g5["N"] if p[1] == val])
    for nm in ("A", "D", "O", "H", "V"):
        b_g5_r2.append(g5[nm])
    quots.append(eval_pure_is_quotient("d5_g5_rank2_split_BN_c1", b_g5_r2, 5))

    return {
        "c744_core_stats": {
            "n_vertices": len(c744),
            "n_edges": int(adj_744.sum()) // 2,
            "vartheta_ub": round(vt_744, 6),
            "vartheta_rate": round(vt_744 ** (1.0 / 5.0), 6),
            "vartheta_sq": round(vt_744 ** 2, 2),
        },
        "quotients": quots,
    }


def run_part_4c3_augmented_projections() -> dict:
    """Test lifting alpha on the two champion projection bases:
      - d3_pi_d4M108_c2 (94v, alpha=32, vt=34.76) union best-overlap I_33 (alpha -> 33!)
      - d4_pi_d5M367_c4 (366v, alpha=107, vt=114.16) union best-overlap I_108 (alpha -> 108!)
      - d4_FK_I108_deg23 (697v, alpha=108, vt=109.56 > 108!) symmetric doubling!
    """
    print("\n=== Part 4C.3: Augmented High-Vartheta Projection Bases & FK d=4 Doubling ===", flush=True)
    lean_small = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    I33 = _parse_lean_trie7(lean_small, "c7Pow3Trie", 3)
    I108 = _parse_lean_trie7(lean_small, "c7Pow4Trie", 4)

    def best_shift_union(U_pts, I_pts, d):
        cnt = Counter()
        for a in U_pts:
            for b in I_pts:
                cnt[tuple((a[k] - b[k]) % 7 for k in range(d))] += 1
        best_s, best_ov = cnt.most_common(1)[0]
        I_sh = [tuple((b[k] + best_s[k]) % 7 for k in range(d)) for b in I_pts]
        U_aug = sorted(set(U_pts) | set(I_sh))
        return U_aug, I_sh, best_s, best_ov

    def run_cpp(pts1, pts2, warm_is1, warm_is2, label, tl, seeds):
        f1 = SCRATCH / f"p4c_{label}_1.pts"
        f2 = SCRATCH / f"p4c_{label}_2.pts"
        f1.write_text("\n".join(" ".join(map(str, p)) for p in pts1) + "\n")
        f2.write_text("\n".join(" ".join(map(str, p)) for p in pts2) + "\n")
        idx1 = {p: i for i, p in enumerate(pts1)}
        idx2 = {p: i for i, p in enumerate(pts2)}
        wf = SCRATCH / f"p4c_{label}_warm.txt"
        wf.write_text("\n".join(f"{idx1[p1]} {idx2[p2]}" for p1 in warm_is1 for p2 in warm_is2) + "\n")
        out_f = SCRATCH / f"p4c_{label}_sol.txt"
        best_r = None
        best_pairs = None
        for idx_s, sd in enumerate(seeds):
            w_arg = str(wf) if idx_s == 0 else "NONE"
            res = subprocess.run(
                [str(CPP_BIN), "coords", str(f1), str(f2), f"{tl:.2f}", str(sd), "2", w_arg, str(out_f)],
                capture_output=True, text=True, timeout=tl + 60.0, check=True,
            )
            r = json.loads(res.stdout.strip())
            if best_r is None or r["best_M"] > best_r["best_M"]:
                best_r = r
                best_pairs = [tuple(int(x) for x in l.split()) for l in out_f.read_text().splitlines() if l.strip()]
        verify_product_sol_python(pts1, pts2, best_pairs)
        return best_r

    out = {}
    # 1. d3_pi_d4M108_c2 + best I_33
    U3 = [tuple(p) for p in json.loads((BASES_DIR / "d3_pi_d4M108_c2.json").read_text())["points"]]
    U3_aug, I33_sh, s3, ov3 = best_shift_union(U3, I33, 3)
    vt3 = lovasz_theta_dual_lbfgs(build_adj_c7(U3_aug))
    r3_sym = run_cpp(U3_aug, U3_aug, I33_sh, I33_sh, "d6_piM108c2_aug_sq", 10.0, [4101, 4102, 4103])
    full3 = list(itertools.product(range(7), repeat=3))
    r3_asym = run_cpp(U3_aug, full3, I33_sh, I33, "d6_piM108c2_aug_x_C7_3", 10.0, [4104, 4105])
    out["d3_piM108c2_aug_I33"] = {
        "n_vertices": len(U3_aug), "overlap": ov3, "shift": list(s3),
        "vartheta_ub": round(vt3, 6), "vartheta_rate": round(vt3 ** (1.0 / 3.0), 6),
        "sym_d6_M": r3_sym["best_M"], "sym_d6_rate": round(r3_sym["best_M"] ** (1.0 / 6.0), 6),
        "asym_d6_M": r3_asym["best_M"], "asym_d6_rate": round(r3_asym["best_M"] ** (1.0 / 6.0), 6),
    }
    print(
        f"  [d3_piM108c2+I33] |U|={len(U3_aug)} (ov={ov3}) vt={vt3:.4f} "
        f"sym_M={r3_sym['best_M']} (gain={r3_sym['best_M']-1089:+d}) "
        f"asym_M={r3_asym['best_M']} (gain={r3_asym['best_M']-1089:+d})",
        flush=True,
    )

    # 2. d4_pi_d5M367_c4 + best I_108
    U4 = [tuple(p) for p in json.loads((BASES_DIR / "d4_pi_d5M367_c4.json").read_text())["points"]]
    U4_aug, I108_sh, s4, ov4 = best_shift_union(U4, I108, 4)
    vt4 = lovasz_theta_dual_lbfgs(build_adj_c7(U4_aug))
    r4_sym = run_cpp(U4_aug, U4_aug, I108_sh, I108_sh, "d8_piM367c4_aug_sq", 15.0, [4201, 4202])
    out["d4_piM367c4_aug_I108"] = {
        "n_vertices": len(U4_aug), "overlap": ov4, "shift": list(s4),
        "vartheta_ub": round(vt4, 6), "vartheta_rate": round(vt4 ** (1.0 / 4.0), 6),
        "sym_d8_M": r4_sym["best_M"], "sym_d8_rate": round(r4_sym["best_M"] ** (1.0 / 8.0), 6),
    }
    print(
        f"  [d4_piM367c4+I108] |U|={len(U4_aug)} (ov={ov4}) vt={vt4:.4f} "
        f"sym_M={r4_sym['best_M']} (gain={r4_sym['best_M']-11664:+d})",
        flush=True,
    )

    # 3. d4_FK_I108_deg23 (697v, alpha=108, vt=109.56 > 108!) symmetric doubling
    U4_fk = [tuple(p) for p in json.loads((BASES_DIR / "d4_FK_I108_deg23.json").read_text())["points"]]
    r4_fk = run_cpp(U4_fk, U4_fk, I108, I108, "d8_FK_I108_deg23_sq", 15.0, [4301, 4302])
    out["d4_FK_I108_deg23_sq"] = {
        "n_vertices": len(U4_fk),
        "sym_d8_M": r4_fk["best_M"], "sym_d8_gain": r4_fk["best_M"] - 11664,
        "sym_d8_rate": round(r4_fk["best_M"] ** (1.0 / 8.0), 6),
    }
    print(
        f"  [d4_FK_I108_deg23^2] |U|={len(U4_fk)} sym_M={r4_fk['best_M']} (gain={r4_fk['best_M']-11664:+d})",
        flush=True,
    )
    return out


def main() -> None:
    t0 = time.time()
    res = subprocess.run(
        ["g++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(CPP_SRC), "-o", str(CPP_BIN)],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"g++ compile failed:\n{res.stderr}")
    try:
        p1 = run_part_4c1_exact_m4_sep7()
        p2 = run_part_4c2_noncollapsing_quotients()
        p3 = run_part_4c3_augmented_projections()
        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        payload = {
            "meta": {
                "move": "Move 153 Track 4 Part 4C",
                "ocean_rate": OCEAN_RATE,
                "elapsed_sec": round(time.time() - t0, 2),
                "peak_rss_mb": round(rss_mb, 1),
            },
            "sep7_exact_m4_towers": p1,
            "noncollapsing_rank2_quotients": p2,
            "augmented_projection_couplings": p3,
        }
        DATA_OUT.parent.mkdir(parents=True, exist_ok=True)
        DATA_OUT.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"\nWrote {DATA_OUT} (peak_RSS={rss_mb:.1f} MB, elapsed={time.time()-t0:.1f}s)", flush=True)
    finally:
        if CPP_BIN.exists():
            CPP_BIN.unlink()


if __name__ == "__main__":
    main()
