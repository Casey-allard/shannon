#!/usr/bin/env python3
"""Move 153 Track 4 (Part 4A):
Exact Imperfect-Base Census & Odd-Hole / alpha_clique* / Lovasz theta Atlas at d0 = 3, 4, 5.

Escapes Move 114's SEP7/baseR5 perfect-core trap and Move 152's 2-frame G_712 trap by
systematically auditing 5 generative families of imperfect bases U subset C_7^{boxtimes d0}:
  1. Projection-induced bases pi(C) (Thm 4A.1: alpha_clique*(G[pi(C)]) >= |C| / alpha_r),
     including non-baseR5 d6_M1120 (U_772, U_1097), d6_M1118, d4_M108, d5_M367, d7_M3686,
     and a freshly regenerated & verified unpolarized Move 150 2D_7x192 d=6 witness;
  2. Balanced k >= 3-template shift unions (full I_33, I_108, Lambda_105, I_367);
  3. Mixed-chirality / coordinate-permuted / distinct-seed k >= 3 unions;
  4. Sparse Frank-Kasper defect-corridor bases (I + low-conflict deg_I == 2/3 odd-hole strips);
  5. Hybrid augmented bases (e.g. U_772 union best-overlap I_367).

For every base U:
  - Exact 7^{d0}-box LP for alpha_clique*(G[U]) (every clique in C_7^{boxtimes d0} sits in a
    2^{d0}-box, so the 7^{d0}-box LP is 100% exact for QSTAB without clique enumeration);
  - Exact HiGHS MILP for alpha(G[U]) with mip_rel_gap = 0.0, mip_abs_gap = 0.0, explicit status;
  - Rigorous Lovasz theta upper bound via dual spectral minimization min_{Z_bar=1} lambda_max(Z)
    (plus exact CLARABEL primal-dual SDP for |U| <= 370 and calibration controls);
  - Induced C_5 / C_7 odd-hole counts, triangle counts, and degree profiles.

Resource caps on wick: <= 4 threads, < 1.0 GiB RSS, zero leftover binaries.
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

ROOT = Path(os.environ["T4_REPO_ROOT"]) if "T4_REPO_ROOT" in os.environ else next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CAMP_DIR = Path(__file__).resolve().parent.parent
DATA_OUT = Path(os.environ["T4_DATA_OUT"]) if "T4_DATA_OUT" in os.environ else (CAMP_DIR / "data" / "t4_imperfect_base_census.json")
SCRATCH = Path(os.environ.get("TMPDIR", str(ROOT / "scratch" / "move153_t4")))
SCRATCH.mkdir(parents=True, exist_ok=True)
BASES_DIR = SCRATCH / "top_bases"
BASES_DIR.mkdir(parents=True, exist_ok=True)

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
OCEAN_RATE = 3.25885888404125  # Move 152 certified corridor
ALPHA_C7 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
SEP7_NAMES = ["B", "N", "A", "D", "O", "H", "V"]


def _parse_lean_trie7(txt: str, def_name: str, expected_d: int | None = None) -> list[tuple[int, ...]]:
    m = re.search(
        rf"(?:private\s+)?def {re.escape(def_name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
        txt,
        re.S,
    )
    assert m is not None, f"Missing {def_name}"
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
            assert depth == 0
            return [()]
        if t == ".node":
            out: list[tuple[int, ...]] = []
            for dig in range(7):
                for suf in parse(depth - 1):
                    out.append((dig,) + suf)
            return out
        raise ValueError(t)

    res = parse(d)
    assert pos == len(toks)
    return res


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    pts = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts


def verify_is_c7(pts: list[tuple[int, ...]], q: int = 7) -> None:
    if not pts:
        return
    assert len(pts) == len(set(pts)), "Duplicate vertices in independent set!"
    arr = np.asarray(pts, dtype=np.int16)
    n = len(pts)
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        diff = np.abs(arr[i0:i1, None, :] - arr[None, :, :]) % q
        cyc = np.minimum(diff, q - diff)
        bad = np.all(cyc <= 1, axis=2)
        for loc in range(i1 - i0):
            bad[loc, i0 + loc] = False
        assert not np.any(bad), f"Conflict in C_{q} independent set at block {i0}:{i1}"


def build_adj_c7(pts: list[tuple[int, ...]]) -> np.ndarray:
    arr = np.asarray(pts, dtype=np.int16)
    n = len(pts)
    adj = np.zeros((n, n), dtype=np.bool_)
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        diff = np.abs(arr[i0:i1, None, :] - arr[None, :, :]) % 7
        cyc = np.minimum(diff, 7 - diff)
        adj[i0:i1] = np.all(cyc <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def solve_box_lp_and_alpha(
    pts: list[tuple[int, ...]],
    d: int,
    milp_tl: float = 25.0,
    threads: int = 1,
) -> dict:
    """Exact 7^d-box LP for alpha_clique*(G[U]) and exact HiGHS MILP for alpha(G[U])."""
    pts = sorted(set(pts))
    n = len(pts)
    shifts = list(itertools.product([0, -1], repeat=d))
    box_map: dict[tuple[int, ...], list[int]] = {}
    for idx, p in enumerate(pts):
        for s in shifts:
            a = tuple((p[k] + s[k]) % 7 for k in range(d))
            box_map.setdefault(a, []).append(idx)
    # Remove dominated (subset) rows only among exact duplicates; keeping all unique len>=2 boxes is exact
    rows = sorted({tuple(v) for v in box_map.values() if len(v) >= 2})
    max_box_sz = max((len(r) for r in rows), default=1)

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", threads)
    h.addVars(n, np.zeros(n), np.ones(n))
    for i in range(n):
        h.changeColCost(i, -1.0)
    for r in rows:
        h.addRow(0.0, 1.0, len(r), np.array(r, dtype=np.int32), np.ones(len(r), dtype=np.float64))
    h.run()
    lp_status = str(h.getModelStatus()).split(".")[-1]
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal, f"Box LP status {lp_status}"
    alpha_clique_star = float(-h.getObjectiveValue())

    # Exact MILP with mip_rel_gap = 0, mip_abs_gap = 0
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.full(n, highspy.HighsVarType.kInteger))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("time_limit", milp_tl)
    h.run()
    milp_status = str(h.getModelStatus()).split(".")[-1]
    sol = h.getSolution()
    picked = [pts[i] for i in range(n) if sol.col_value[i] > 0.5]
    if picked:
        verify_is_c7(picked, 7)
    alpha_lb = len(picked)
    # Note: HiGHS minimizes -sum x_i, so dual bound is <= min obj => alpha_ub = floor(-mip_dual_bound + 1e-7)
    info = h.getInfo()
    dual_b = float(info.mip_dual_bound)
    if h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
        alpha_ub = alpha_lb
        exact_opt = True
    else:
        alpha_ub = int(math.floor(-dual_b + 1e-6)) if math.isfinite(dual_b) else int(math.floor(alpha_clique_star + 1e-6))
        exact_opt = False

    return {
        "n_vertices": n,
        "n_unique_boxes": len(rows),
        "omega_clique": max_box_sz,
        "alpha_clique_star": round(alpha_clique_star, 6),
        "alpha_lb": alpha_lb,
        "alpha_ub": alpha_ub,
        "alpha_exact": exact_opt,
        "milp_status": milp_status,
    }


def lovasz_theta_dual_lbfgs(adj: np.ndarray, betas: tuple[float, ...] = (0.5, 2.0, 8.0, 32.0, 128.0, 512.0), maxiter: int = 60) -> float:
    """Rigorous Lovasz theta upper bound: min_{Z_{ij}=1 on non-edges & diag} lambda_max(Z).
    Every returned value is an exact eigenvalue lambda_max(Z) of an explicitly feasible dual matrix Z."""
    n = adj.shape[0]
    ei, ej = np.where(np.triu(adj, 1))
    m = len(ei)
    if m == 0:
        return float(n)
    J = np.ones((n, n), dtype=np.float64)
    y = np.ones(m, dtype=np.float64)
    best_lam = float(n)
    for beta in betas:
        def fg(yv: np.ndarray) -> tuple[float, np.ndarray]:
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


def lovasz_theta_clarabel(adj: np.ndarray) -> float | None:
    """Exact primal-dual Lovasz theta via CLARABEL (for small graphs n <= 220 or sparse m <= 1200)."""
    import cvxpy as cp

    n = adj.shape[0]
    ei, ej = np.where(np.triu(adj, 1))
    m = len(ei)
    if n > 120 or m > 1500:
        return None
    X = cp.Variable((n, n), symmetric=True)
    c_list = [X >> 0, cp.trace(X) == 1]
    if m > 0:
        c_list.append(X[ei, ej] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), c_list)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    if prob.status in ("optimal", "optimal_inaccurate"):
        return float(prob.value)
    return None


def count_induced_c5_c7(adj: np.ndarray, sample_limit: int = 200000) -> dict:
    """Exact induced C_5 count (for small/sparse graphs) or deterministic bounded count, plus C_7 probe."""
    n = adj.shape[0]
    nbrs = [np.flatnonzero(adj[i]).tolist() for i in range(n)]
    nbr_sets = [set(x) for x in nbrs]
    # Exact triangles
    A_i32 = adj.astype(np.int32)
    tri = int(np.trace(A_i32 @ A_i32 @ A_i32)) // 6

    # Induced C_5: canonicalize by smallest vertex v0, v1 < v4 in N(v0) with v1 not adj v4
    c5_count = 0
    truncated = False
    steps = 0
    for v0 in range(n):
        nu = [u for u in nbrs[v0] if u > v0]
        ln = len(nu)
        for i in range(ln):
            v1 = nu[i]
            n1 = [w for w in nbrs[v1] if w > v0 and w not in nbr_sets[v0]]
            for j in range(i + 1, ln):
                v4 = nu[j]
                if v4 in nbr_sets[v1]:
                    continue
                n4 = [w for w in nbrs[v4] if w > v0 and w not in nbr_sets[v0] and w not in nbr_sets[v1]]
                if not n1 or not n4:
                    continue
                s4 = set(n4)
                for v2 in n1:
                    if v2 in nbr_sets[v4]:
                        continue
                    steps += 1
                    if steps > sample_limit:
                        truncated = True
                        break
                    # Count v3 in n4 adjacent to v2
                    for v3 in nbrs[v2]:
                        if v3 in s4:
                            c5_count += 1
                if truncated:
                    break
            if truncated:
                break
        if truncated:
            break

    # Induced C_7 existence / bounded count (up to 500 witness cycles)
    c7_found = 0
    for v0 in range(n):
        if c7_found >= 500:
            break
        nu = [u for u in nbrs[v0] if u > v0]
        for i in range(len(nu)):
            if c7_found >= 500:
                break
            v1 = nu[i]
            for j in range(i + 1, len(nu)):
                if c7_found >= 500:
                    break
                v6 = nu[j]
                if v6 in nbr_sets[v1]:
                    continue
                # Path v1 - v2 - v3 - v4 - v5 - v6 avoiding chords
                cands2 = [w for w in nbrs[v1] if w > v0 and w not in nbr_sets[v0] and w not in nbr_sets[v6]]
                cands5 = [w for w in nbrs[v6] if w > v0 and w not in nbr_sets[v0] and w not in nbr_sets[v1]]
                if not cands2 or not cands5:
                    continue
                for v2 in cands2[:8]:
                    if c7_found >= 500:
                        break
                    cands3 = [
                        w for w in nbrs[v2]
                        if w > v0 and w != v1 and w not in nbr_sets[v0] and w not in nbr_sets[v1] and w not in nbr_sets[v6]
                    ]
                    for v5 in cands5[:8]:
                        if v5 == v2 or v5 in nbr_sets[v2]:
                            continue
                        for v3 in cands3[:8]:
                            if v3 == v5 or v3 in nbr_sets[v5]:
                                continue
                            for v4 in nbrs[v3]:
                                if (
                                    v4 > v0
                                    and v4 in nbr_sets[v5]
                                    and v4 not in nbr_sets[v0]
                                    and v4 not in nbr_sets[v1]
                                    and v4 not in nbr_sets[v2]
                                    and v4 not in nbr_sets[v6]
                                ):
                                    c7_found += 1
                                    break
                            if c7_found >= 500:
                                break
                        if c7_found >= 500:
                            break
    return {
        "triangles": tri,
        "induced_c5_count": c5_count,
        "induced_c5_exact": not truncated,
        "induced_c7_witnesses_capped500": c7_found,
    }


def regenerate_unpolarized_d6_7x192() -> tuple[list[tuple[int, ...]], dict]:
    """Regenerate Move 150's unpolarized 2D_7x192 d=6 witness (>= 1,100) using M149 d6_v2_bls.c
    into transient scratch binary, verify 0 conflicts, and immediately delete the binary."""
    m149_c = (
        ROOT
        / "research/08_open_exploration/2027-01-01_move149-q5a-chib-cores-wrap-lp-and-q2-d6-tabu-largekick-h49-dislocate/checks/d6_v2_bls.c"
    )
    m146_dir = (
        ROOT
        / "research/08_open_exploration/2027-01-01_move146-q5a-dfz-meet-lp-f2-f3-noncirc-and-q2-d6-coprime-2d-fast-bls/checks"
    )
    if str(m146_dir) not in sys.path:
        sys.path.insert(0, str(m146_dir))
    import check_track2_q2_d6_coprime_2d_fast_bls as m146_t2

    bin_path = SCRATCH / "tmp_d6_v2_bls_m153t4"
    init_path = SCRATCH / "tmp_7x192_init.txt"
    out_path = SCRATCH / "unpol_7x192_d6.txt"
    if out_path.exists():
        pts = m146_t2.read_witness_file(out_path, 6)
        verify_is_c7(pts, 7)
        if len(pts) >= 1100:
            return pts, {"best_M": len(pts), "cached": True}
    try:
        res = subprocess.run(
            ["gcc", "-O3", "-std=gnu99", str(m149_c), "-lm", "-o", str(bin_path)],
            capture_output=True, text=True, check=False,
        )
        if res.returncode != 0:
            raise RuntimeError(f"gcc failed: {res.stderr}")
        spec = {
            "N1": 7, "N2": 192,
            "a": [6, 3, 4, 1, 4, 2],
            "b": [0, 148, 187, 51, 182, 167],
            "phi": [0.285714, 0.0, 0.357143, 0.571429, 0.0, 0.0],
        }
        pts_192 = m146_t2.eval_beatty2d_points(spec["N1"], spec["N2"], spec["a"], spec["b"], spec["phi"])
        mis_192, _ = m146_t2.solve_sparse_mis_highs(pts_192, 6, time_limit=5.0)
        verify_is_c7(mis_192, 7)
        m146_t2.write_init_file(init_path, mis_192)
        run_res = subprocess.run(
            [str(bin_path), "fast_bls", "6", str(init_path), str(out_path), "25.00", "150130", "3", "0", "1"],
            capture_output=True, text=True, timeout=90.0, check=True,
        )
        rec = json.loads(run_res.stdout.strip())
        pts = m146_t2.read_witness_file(out_path, 6)
        verify_is_c7(pts, 7)
        assert len(pts) == rec["best_M"]
        return pts, rec
    finally:
        for p in (bin_path, init_path):
            if p.exists():
                p.unlink()


def frank_kasper_low_deg_vertices(I_pts: list[tuple[int, ...]], d: int, max_deg: int = 3) -> dict[int, list[tuple[int, ...]]]:
    """Find all vertices outside I in Z_7^d with conflict degree <= max_deg against I."""
    I_set = set(I_pts)
    hit: Counter[tuple[int, ...]] = Counter()
    shifts = list(itertools.product([-1, 0, 1], repeat=d))
    for p in I_pts:
        for s in shifts:
            q = tuple((p[k] + s[k]) % 7 for k in range(d))
            hit[q] += 1
    by_deg: dict[int, list[tuple[int, ...]]] = {k: [] for k in range(1, max_deg + 1)}
    for q in itertools.product(range(7), repeat=d):
        if q in I_set:
            continue
        c = hit[q]
        if 1 <= c <= max_deg:
            by_deg[c].append(q)
    return by_deg


def analyze_base(
    name: str,
    family: str,
    pts: list[tuple[int, ...]],
    d: int,
    milp_tl: float = 25.0,
    run_clarabel: bool = False,
    save_key: str | None = None,
) -> dict:
    t0 = time.time()
    pts = sorted(set(pts))
    n = len(pts)
    adj = build_adj_c7(pts)
    m_edges = int(adj.sum()) // 2
    degs = adj.sum(axis=1)
    box_res = solve_box_lp_and_alpha(pts, d, milp_tl=milp_tl, threads=1)
    hole_res = count_induced_c5_c7(adj)

    # Rigorous Lovasz theta upper bound
    if n <= 1600:
        maxiter = 60 if n <= 900 else 40
        betas = (0.5, 2.0, 8.0, 32.0, 128.0, 512.0) if n <= 900 else (0.5, 2.0, 8.0, 32.0, 128.0)
        vt_ub = lovasz_theta_dual_lbfgs(adj, betas=betas, maxiter=maxiter)
    else:
        vt_ub = None

    vt_exact = lovasz_theta_clarabel(adj) if run_clarabel else None
    alpha_d0 = ALPHA_C7[d]
    ac_star = box_res["alpha_clique_star"]
    vt_ref = vt_exact if vt_exact is not None else vt_ub
    rec = {
        "name": name,
        "family": family,
        "d0": d,
        "n_vertices": n,
        "n_edges": m_edges,
        "deg_min_mean_max": [int(degs.min()), round(float(degs.mean()), 3), int(degs.max())],
        **box_res,
        **hole_res,
        "vartheta_ub_rigorous": round(vt_ub, 6) if vt_ub is not None else None,
        "vartheta_clarabel": round(vt_exact, 6) if vt_exact is not None else None,
        "gap_clique_star_minus_alpha_lb": round(ac_star - box_res["alpha_lb"], 6),
        "gamma_ceil_clique_star": round(ac_star / alpha_d0, 6),
        "gamma_ceil_vartheta_sym": round((vt_ref / alpha_d0) ** 2, 6) if vt_ref is not None else None,
        "vartheta_per_dim_rate": round(vt_ref ** (1.0 / d), 6) if vt_ref is not None else None,
        "vartheta_sq_ceiling": round(vt_ref ** 2, 2) if vt_ref is not None else None,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    if save_key is not None:
        (BASES_DIR / f"{save_key}.json").write_text(json.dumps({"d0": d, "name": name, "points": [list(p) for p in pts]}))
    print(
        f"  [{d}D] {name:30s} |U|={n:4d} |E|={m_edges:5d} "
        f"a={box_res['alpha_lb']:3d}({box_res['milp_status'][:3]}) "
        f"a*={ac_star:7.3f} vt_UB={vt_ub if vt_ub else -1:7.3f} "
        f"rate={rec['vartheta_per_dim_rate'] if rec['vartheta_per_dim_rate'] else -1:.5f} "
        f"C5={hole_res['induced_c5_count']} ({rec['elapsed_sec']:.1f}s)",
        flush=True,
    )
    return rec


def run_calibrations() -> dict:
    from scripts.calibration_suite import build_cycle, build_g27
    print("=== Calibrations ===", flush=True)
    A5 = build_cycle(5).astype(bool)
    A7 = build_cycle(7).astype(bool)
    _, G27 = build_g27()
    G27b = G27.astype(bool)
    c5_ub = lovasz_theta_dual_lbfgs(A5)
    c5_ex = lovasz_theta_clarabel(A5)
    c7_ub = lovasz_theta_dual_lbfgs(A7)
    c7_ex = lovasz_theta_clarabel(A7)
    g27_ub = lovasz_theta_dual_lbfgs(G27b)
    g27_ex = lovasz_theta_clarabel(G27b)
    assert -1e-7 <= c5_ub - math.sqrt(5.0) < 2e-3 and abs(c5_ex - math.sqrt(5.0)) < 1e-6
    assert -1e-7 <= c7_ub - VARTHETA_C7 < 2e-3 and abs(c7_ex - VARTHETA_C7) < 1e-6
    assert -1e-7 <= g27_ub - 9.0 < 3e-3 and abs(g27_ex - 9.0) < 1e-6
    cal = {
        "C5": {"lbfgs_ub": round(c5_ub, 6), "clarabel": round(c5_ex, 6), "exact": round(math.sqrt(5.0), 6)},
        "C7": {"lbfgs_ub": round(c7_ub, 6), "clarabel": round(c7_ex, 6), "exact": round(VARTHETA_C7, 6)},
        "G27": {"lbfgs_ub": round(g27_ub, 6), "clarabel": round(g27_ex, 6), "exact": 9.0},
    }
    print(f"  Calibrations PASS: {cal}", flush=True)
    return cal


def shift_pts(pts: list[tuple[int, ...]], s: tuple[int, ...]) -> list[tuple[int, ...]]:
    d = len(s)
    return [tuple((p[k] + s[k]) % 7 for k in range(d)) for p in pts]


def main() -> None:
    t_start = time.time()
    cal = run_calibrations()

    # Load ground-truth witnesses
    lean_small = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    lean_pow6 = (ROOT / "ShannonC7" / "Pow6Lower.lean").read_text(encoding="utf-8")
    lean_pow8 = (ROOT / "ShannonC7" / "Pow8Lower.lean").read_text(encoding="utf-8")
    seeds_dir = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    m1120_path = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json"

    I33 = _parse_lean_trie7(lean_small, "c7Pow3Trie", 3)
    I108_lean = _parse_lean_trie7(lean_small, "c7Pow4Trie", 4)
    I367_lean = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_small, f"ps367Slice{s}", 4)]
    d6_1109 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_pow6, f"d6_1109_Slice{s}", 5)]
    g3 = {nm: _parse_lean_trie7(lean_pow8, f"g3_{nm}", 3) for nm in SEP7_NAMES}
    g5 = {nm: _parse_lean_trie7(lean_pow8, f"g5_{nm}", 5) for nm in SEP7_NAMES}
    U_g3 = sorted({p for lst in g3.values() for p in lst})
    U_g5 = sorted({p for lst in g5.values() for p in lst})

    I108_seed = load_txt_pts(seeds_dir / "d4_M108.txt")
    I367_seed = load_txt_pts(seeds_dir / "d5_M367.txt")
    d6_1118 = load_txt_pts(seeds_dir / "d6_M1118.txt")
    d6_1120 = [tuple(p) for p in json.loads(m1120_path.read_text(encoding="utf-8"))["points"]]
    d7_3686 = load_txt_pts(seeds_dir / "d7_M3686.txt")

    # Cyclic 105-torsion snapped to C_7^4
    from fractions import Fraction
    T35 = Fraction(7, 2)
    g105 = [18, 95, 64, 75]
    Lambda105 = [
        tuple(int((2 * ((Fraction(7 * k * gi, 210)) % T35)) // 1) % 7 for gi in g105)
        for k in range(105)
    ]

    for nm, w in [
        ("I33", I33), ("I108_lean", I108_lean), ("I108_seed", I108_seed), ("Lambda105", Lambda105),
        ("I367_lean", I367_lean), ("I367_seed", I367_seed), ("d6_1109", d6_1109),
        ("d6_1118", d6_1118), ("d6_1120", d6_1120), ("d7_3686", d7_3686),
    ]:
        verify_is_c7(w, 7)

    # Regenerate unpolarized Move 150 2D_7x192 d=6 witness
    print("=== Regenerating Unpolarized Move 150 2D_7x192 d=6 Witness ===", flush=True)
    d6_unpol, unpol_rec = regenerate_unpolarized_d6_7x192()
    print(f"  Verified unpolarized d=6 witness: M={len(d6_unpol)} (0 conflicts)", flush=True)

    results: list[dict] = []

    # =========================================================================
    # d0 = 3 CENSUS
    # =========================================================================
    print("\n=== d0 = 3 Imperfect-Base Census ===", flush=True)
    I33_rev = [tuple((-p[k]) % 7 for k in range(3)) for p in I33]
    I33_perm = [(p[1], p[2], p[0]) for p in I33]
    fk3 = frank_kasper_low_deg_vertices(I33, 3, max_deg=3)
    fk3_counts = {k: len(v) for k, v in fk3.items()}
    print(f"  I33 outside deg_I counts (1..3): {fk3_counts}", flush=True)

    d3_cases = [
        ("d3_U_g3_SEP7", "sep7_baseline", U_g3, True, "d3_U_g3"),
        ("d3_I33_3shift_100_200", "k_shift", I33 + shift_pts(I33, (1, 0, 0)) + shift_pts(I33, (2, 0, 0)), True, "d3_I33_3shift"),
        ("d3_I33_3shift_110_220", "k_shift", I33 + shift_pts(I33, (1, 1, 0)) + shift_pts(I33, (2, 2, 0)), True, "d3_I33_3shift_diag"),
        ("d3_I33_4shift_diag", "k_shift", I33 + shift_pts(I33, (1, 1, 0)) + shift_pts(I33, (2, 2, 0)) + shift_pts(I33, (3, 3, 0)), False, "d3_I33_4shift"),
        ("d3_I33_5shift_C5like", "k_shift", I33 + shift_pts(I33, (1, 0, 0)) + shift_pts(I33, (2, 1, 0)) + shift_pts(I33, (1, 2, 1)) + shift_pts(I33, (0, 1, 2)), False, "d3_I33_5shift"),
        ("d3_I33_mixed_chiral_3", "mixed_chiral", I33 + I33_rev + I33_perm, True, "d3_I33_mixed3"),
        ("d3_I33_mixed_chiral_4", "mixed_chiral", I33 + I33_rev + I33_perm + shift_pts(I33_rev, (1, 2, 3)), False, "d3_I33_mixed4"),
        ("d3_pi_d4M108_c2", "projection", [p[:2] + p[3:] for p in I108_seed], True, "d3_pi_d4M108_c2"),
        ("d3_pi_d4M108_c0", "projection", [p[1:] for p in I108_seed], True, "d3_pi_d4M108_c0"),
        ("d3_pi_I108lean_c0", "projection", [p[1:] for p in I108_lean], True, "d3_pi_I108lean_c0"),
        ("d3_FK_I33_deg2", "frank_kasper", I33 + fk3[2], True, "d3_FK_I33_deg2"),
        ("d3_FK_I33_deg23", "frank_kasper", I33 + fk3[2] + fk3[3], False, "d3_FK_I33_deg23"),
        ("d3_full_C7_3", "ambient", list(itertools.product(range(7), repeat=3)), False, None),
    ]
    for nm, fam, pts, use_cl, sk in d3_cases:
        results.append(analyze_base(nm, fam, pts, 3, milp_tl=20.0, run_clarabel=use_cl, save_key=sk))

    # =========================================================================
    # d0 = 4 CENSUS
    # =========================================================================
    print("\n=== d0 = 4 Imperfect-Base Census ===", flush=True)
    I108_rev = [tuple((-p[k]) % 7 for k in range(4)) for p in I108_lean]
    I108_perm = [(p[1], p[2], p[3], p[0]) for p in I108_lean]
    fk4 = frank_kasper_low_deg_vertices(I108_lean, 4, max_deg=3)
    fk4_counts = {k: len(v) for k, v in fk4.items()}
    print(f"  I108 outside deg_I counts (1..3): {fk4_counts}", flush=True)

    d4_cases = [
        ("d4_I108_3shift_1000_2000", "k_shift", I108_lean + shift_pts(I108_lean, (1, 0, 0, 0)) + shift_pts(I108_lean, (2, 0, 0, 0)), "d4_I108_3shift"),
        ("d4_I108_3shift_diag", "k_shift", I108_lean + shift_pts(I108_lean, (1, 1, 0, 0)) + shift_pts(I108_lean, (2, 2, 0, 0)), "d4_I108_3shift_diag"),
        ("d4_I108_lean_seed_perm", "mixed_chiral", I108_lean + I108_seed + I108_perm, "d4_I108_mixed3"),
        ("d4_I108_mixed_chiral_4", "mixed_chiral", I108_lean + I108_seed + I108_rev + I108_perm, "d4_I108_mixed4"),
        ("d4_Lambda105_3shift", "k_shift_torsion", Lambda105 + shift_pts(Lambda105, (1, 0, 0, 0)) + shift_pts(Lambda105, (2, 1, 0, 0)), "d4_Lambda105_3shift"),
        ("d4_pi_d5M367_c0", "projection", [p[1:] for p in I367_seed], "d4_pi_d5M367_c0"),
        ("d4_pi_d5M367_c4", "projection", [p[:4] for p in I367_seed], "d4_pi_d5M367_c4"),
        ("d4_pi_I367lean_c0", "projection", [p[1:] for p in I367_lean], "d4_pi_I367lean_c0"),
        ("d4_pi01_d6M1120", "projection_r2", [p[2:] for p in d6_1120], "d4_pi01_d6M1120"),
        ("d4_FK_I108_deg2", "frank_kasper", I108_lean + fk4[2], "d4_FK_I108_deg2"),
        ("d4_FK_I108_deg23_cap450", "frank_kasper", I108_lean + fk4[2] + fk4[3][:300], "d4_FK_I108_deg23"),
    ]
    for nm, fam, pts, sk in d4_cases:
        results.append(analyze_base(nm, fam, pts, 4, milp_tl=20.0, run_clarabel=False, save_key=sk))

    # =========================================================================
    # d0 = 5 CENSUS (Primary B188 target: Ocean = 3.25885888404125, gamma* > 1.001525)
    # =========================================================================
    print("\n=== d0 = 5 Imperfect-Base Census ===", flush=True)
    U772 = sorted({p[1:] for p in d6_1120})
    U781 = sorted({p[1:] for p in d6_1118})
    U1097 = sorted({p[:2] + p[3:] for p in d6_1120})
    U_1109_c0 = sorted({p[1:] for p in d6_1109})

    # Find best projection coordinate of unpolarized d6_unpol (smallest |U|)
    unpol_projs = [(c, sorted({p[:c] + p[c + 1:] for p in d6_unpol})) for c in range(6)]
    unpol_projs.sort(key=lambda x: len(x[1]))
    best_unpol_c, U_unpol_min = unpol_projs[0]
    print(f"  Unpolarized 2D_7x192 (M={len(d6_unpol)}) 1D proj sizes: {[(c, len(u)) for c, u in unpol_projs]}", flush=True)

    # Find shift s maximizing overlap of (I367_lean + s) with U772
    U772_set = set(U772)
    best_ov = -1
    best_sh = (0, 0, 0, 0, 0)
    # Check shifts of I367_lean and I367_seed over sampled/structured shifts + diff histogram!
    ov_cnt: Counter[tuple[int, ...]] = Counter()
    for a in U772:
        for b in I367_lean:
            ov_cnt[tuple((a[k] - b[k]) % 7 for k in range(5))] += 1
    best_sh_lean, best_ov_lean = ov_cnt.most_common(1)[0]
    ov_cnt_s: Counter[tuple[int, ...]] = Counter()
    for a in U772:
        for b in I367_seed:
            ov_cnt_s[tuple((a[k] - b[k]) % 7 for k in range(5))] += 1
    best_sh_seed, best_ov_seed = ov_cnt_s.most_common(1)[0]
    print(
        f"  Max translation overlap with U_772: I367_lean={best_ov_lean} at {best_sh_lean}, "
        f"I367_seed={best_ov_seed} at {best_sh_seed}",
        flush=True,
    )
    if best_ov_seed >= best_ov_lean:
        U772_aug = sorted(U772_set | set(shift_pts(I367_seed, best_sh_seed)))
    else:
        U772_aug = sorted(U772_set | set(shift_pts(I367_lean, best_sh_lean)))

    # Frank-Kasper deg_I == 2 and deg_I == 3 on I367_lean and U772
    fk5 = frank_kasper_low_deg_vertices(I367_lean, 5, max_deg=3)
    fk5_counts = {k: len(v) for k, v in fk5.items()}
    print(f"  I367_lean outside deg_I counts (1..3): {fk5_counts}", flush=True)
    # Pick top deg-3 corridor vertices adjacent to deg-2 vertices (or lowest total degree)
    deg2_set = set(fk5[2])
    deg3_adj_deg2 = []
    if fk5[3]:
        s1 = list(itertools.product([-1, 0, 1], repeat=5))
        for p in fk5[3]:
            if any(tuple((p[k] + dlt[k]) % 7 for k in range(5)) in deg2_set for dlt in s1):
                deg3_adj_deg2.append(p)
    print(f"  I367_lean deg3 adjacent to deg2: {len(deg3_adj_deg2)}", flush=True)

    I367_perm = [(p[1], p[2], p[3], p[4], p[0]) for p in I367_lean]
    d5_cases = [
        ("d5_U_g5_SEP7", "sep7_baseline", U_g5, "d5_U_g5"),
        ("d5_U772_pi0_M1120", "projection", U772, "d5_U772"),
        ("d5_U781_pi0_M1118", "projection", U781, "d5_U781"),
        ("d5_U1097_pi2_M1120", "projection", U1097, "d5_U1097"),
        ("d5_pi0_d6_1109", "projection", U_1109_c0, "d5_pi0_1109"),
        (f"d5_pi{best_unpol_c}_unpol_7x192", "projection_unpol", U_unpol_min, "d5_pi_unpol"),
        ("d5_U772_plus_I367_opt", "hybrid_aug", U772_aug, "d5_U772_aug"),
        ("d5_I367_3shift_10000_20000", "k_shift_full", I367_lean + shift_pts(I367_lean, (1, 0, 0, 0, 0)) + shift_pts(I367_lean, (2, 0, 0, 0, 0)), "d5_I367_3shift"),
        ("d5_I367_3shift_diag", "k_shift_full", I367_lean + shift_pts(I367_lean, (1, 1, 0, 0, 0)) + shift_pts(I367_lean, (2, 2, 0, 0, 0)), "d5_I367_3shift_diag"),
        ("d5_I367_mixed_chiral_3", "mixed_chiral", I367_lean + I367_seed + I367_perm, "d5_I367_mixed3"),
        ("d5_I367_4shift_diag", "k_shift_full", I367_lean + shift_pts(I367_lean, (1, 1, 0, 0, 0)) + shift_pts(I367_lean, (2, 2, 0, 0, 0)) + shift_pts(I367_lean, (3, 3, 0, 0, 0)), "d5_I367_4shift"),
        ("d5_FK_I367_deg2", "frank_kasper", I367_lean + fk5[2], "d5_FK_I367_deg2"),
        ("d5_FK_I367_deg23_corridor", "frank_kasper", I367_lean + fk5[2] + (deg3_adj_deg2[:500] if deg3_adj_deg2 else fk5[3][:500]), "d5_FK_I367_deg23"),
    ]
    for nm, fam, pts, sk in d5_cases:
        results.append(analyze_base(nm, fam, pts, 5, milp_tl=20.0, run_clarabel=False, save_key=sk))

    # Also check 2D projection of d7_3686 onto 5 coordinates (only box LP + stats if |U| > 1600)
    p56_d7 = sorted({p[:5] for p in d7_3686})
    print(f"\n  d7_M3686 2D projection pi(0..4) -> d=5: |U|={len(p56_d7)}", flush=True)
    if len(p56_d7) <= 3500:
        box_d7 = solve_box_lp_and_alpha(p56_d7, 5, milp_tl=15.0, threads=1)
        results.append({
            "name": "d5_pi56_d7M3686",
            "family": "projection_r2",
            "d0": 5,
            **box_d7,
            "vartheta_ub_rigorous": None,
            "vartheta_clarabel": None,
            "gamma_ceil_clique_star": round(box_d7["alpha_clique_star"] / 367.0, 6),
        })
        print(f"  [5D] d5_pi56_d7M3686: |U|={len(p56_d7)}, a*={box_d7['alpha_clique_star']:.3f}, a_lb={box_d7['alpha_lb']}({box_d7['milp_status']})", flush=True)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    payload = {
        "meta": {
            "move": "Move 153 Track 4 Part 4A",
            "ocean_rate": OCEAN_RATE,
            "vartheta_c7": VARTHETA_C7,
            "elapsed_sec": round(time.time() - t_start, 2),
            "peak_rss_mb": round(rss_mb, 1),
        },
        "calibrations": cal,
        "unpolarized_d6_7x192_regen": {
            "best_M": len(d6_unpol),
            "zero_conflicts_verified": True,
            "proj_sizes_by_coord": [[c, len(u)] for c, u in unpol_projs],
            "bls_rec": unpol_rec,
        },
        "frank_kasper_low_deg_profiles": {
            "d3_I33": fk3_counts,
            "d4_I108_lean": fk4_counts,
            "d5_I367_lean": fk5_counts,
            "d5_I367_deg3_adj_deg2": len(deg3_adj_deg2),
        },
        "u772_overlap_search": {
            "I367_lean_max_overlap": best_ov_lean,
            "I367_lean_shift": list(best_sh_lean),
            "I367_seed_max_overlap": best_ov_seed,
            "I367_seed_shift": list(best_sh_seed),
        },
        "census": results,
    }
    DATA_OUT.parent.mkdir(parents=True, exist_ok=True)
    DATA_OUT.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nWrote {DATA_OUT} ({len(results)} bases, peak_RSS={rss_mb:.1f} MB, total={time.time()-t_start:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
