#!/usr/bin/env python3
"""Move 153 Track 4 (Part 4B):
Rank>=2 Nonlinear Wall-Crossing Couplings, Generalized SepFamily Quotients,
Superlattice M-Torsion Shifts, and Exact Multi-Scale Doubling Tower Audit.

Drives the factorized C++17 engine `t4_rank2_coupling_engine.cpp` (< 25 MB RAM for 1.44M
product vertices) plus exact HiGHS MILPs (mip_rel_gap=0, mip_abs_gap=0) and exact CLARABEL
weighted Lovasz theta SDPs.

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
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np

ROOT = Path(os.environ["T4_REPO_ROOT"]) if "T4_REPO_ROOT" in os.environ else next(
    p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists()
)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CAMP_DIR = Path(__file__).resolve().parent.parent
SCRATCH = Path(os.environ.get("TMPDIR", str(ROOT / "scratch" / "move153_t4")))
BASES_DIR = SCRATCH / "top_bases"
CENSUS_JSON = Path(os.environ.get("T4_CENSUS_JSON", str(SCRATCH / "t4_imperfect_base_census.json")))
DATA_OUT = Path(os.environ.get("T4_DATA_OUT", str(CAMP_DIR / "data" / "t4_rank2_coupling_results.json")))
CPP_SRC = Path(os.environ.get("T4_CPP_SRC", str(Path(__file__).resolve().parent / "t4_rank2_coupling_engine.cpp")))
CPP_BIN = SCRATCH / "tmp_t4_rank2_engine_bin"

OCEAN_RATE = 3.25885888404125
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA_C7 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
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
            return [()]
        return [(dig,) + suf for dig in range(7) for suf in parse(depth - 1)]

    return parse(d)


def verify_is_c7(pts: list[tuple[int, ...]], q: int = 7) -> None:
    if not pts:
        return
    assert len(pts) == len(set(pts)), "Duplicate points"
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
        assert not np.any(bad), f"Conflict in C_{q} IS at {i0}:{i1}"


def verify_product_sol_python(
    pts1: list[tuple[int, ...]],
    pts2: list[tuple[int, ...]],
    pairs: list[tuple[int, int]],
) -> None:
    """Exact factorized Python independent verification of 0 conflicts in G[U] x G[V]."""
    assert len(pairs) == len(set(pairs)), "Duplicate (u,v) pairs!"
    n1, n2 = len(pts1), len(pts2)
    a1 = np.asarray(pts1, dtype=np.int16)
    a2 = np.asarray(pts2, dtype=np.int16)
    d1 = np.abs(a1[:, None, :] - a1[None, :, :]) % 7
    adj1 = np.all(np.minimum(d1, 7 - d1) <= 1, axis=2)  # closed neighborhood (includes diag)
    d2 = np.abs(a2[:, None, :] - a2[None, :, :]) % 7
    adj2 = np.all(np.minimum(d2, 7 - d2) <= 1, axis=2)

    cnbr1 = [np.flatnonzero(adj1[u]).tolist() for u in range(n1)]
    cnbr2 = [np.flatnonzero(adj2[v]).tolist() for v in range(n2)]
    by_u: list[set[int]] = [set() for _ in range(n1)]
    for u, v in pairs:
        assert 0 <= u < n1 and 0 <= v < n2
        by_u[u].add(v)
    for u, v in pairs:
        for u2 in cnbr1[u]:
            sv = by_u[u2]
            if not sv:
                continue
            for v2 in cnbr2[v]:
                if (u2 != u or v2 != v) and (v2 in sv):
                    raise AssertionError(f"Product conflict between ({u},{v}) and ({u2},{v2})!")


def write_coords_txt(path: Path, pts: list[tuple[int, ...]]) -> None:
    lines = [" ".join(str(x) for x in p) for p in pts]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_adj_txt(path: Path, adj: np.ndarray) -> None:
    n = adj.shape[0]
    lines = [str(n)]
    ei, ej = np.where(np.triu(adj, 1))
    for u, v in zip(ei.tolist(), ej.tolist()):
        lines.append(f"{u} {v}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def solve_wmis_highs(adj: np.ndarray, weights: list[int] | list[float], tl: float = 30.0) -> tuple[float, list[int], str]:
    """Exact weighted MIS via HiGHS with mip_rel_gap=0, mip_abs_gap=0, threads=1."""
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
    h.run()
    status = str(h.getModelStatus()).split(".")[-1]
    sol = h.getSolution()
    sel = [i for i in range(n) if sol.col_value[i] > 0.5]
    # Verify independence of sel
    for a in range(len(sel)):
        for b in range(a + 1, len(sel)):
            assert not adj[sel[a], sel[b]], "HiGHS returned conflicting weighted IS!"
    val = sum(weights[i] for i in sel)
    return float(val), sel, status


def weighted_lovasz_theta_clarabel(adj: np.ndarray, weights: list[int]) -> float | None:
    """Exact weighted Lovasz theta(G, w) via CLARABEL primal SDP (max sum sqrt(w_i w_j) X_ij)."""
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


def find_max_is_box_highs(pts: list[tuple[int, ...]], d: int, tl: float = 10.0) -> list[int]:
    """Quickly find a large/optimal IS indices inside pts via 7^d-box HiGHS MILP (for warm starts)."""
    n = len(pts)
    shifts = list(itertools.product([0, -1], repeat=d))
    box_map: dict[tuple[int, ...], list[int]] = {}
    for idx, p in enumerate(pts):
        for s in shifts:
            a = tuple((p[k] + s[k]) % 7 for k in range(d))
            box_map.setdefault(a, []).append(idx)
    rows = sorted({tuple(v) for v in box_map.values() if len(v) >= 2})
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("time_limit", tl)
    h.addVars(n, np.zeros(n), np.ones(n))
    for i in range(n):
        h.changeColCost(i, -1.0)
    h.changeColsIntegrality(n, np.arange(n, dtype=np.int32), np.full(n, highspy.HighsVarType.kInteger))
    for r in rows:
        h.addRow(0.0, 1.0, len(r), np.array(r, dtype=np.int32), np.ones(len(r), dtype=np.float64))
    h.run()
    sol = h.getSolution()
    sel = [i for i in range(n) if sol.col_value[i] > 0.5]
    verify_is_c7([pts[i] for i in sel], 7)
    return sel


def run_cpp_product(
    mode: str,
    f1: Path,
    f2: Path,
    tl: float,
    seed: int,
    kick_mode: int,
    warm_file: str = "NONE",
    out_file: str = "NONE",
) -> dict:
    res = subprocess.run(
        [str(CPP_BIN), mode, str(f1), str(f2), f"{tl:.2f}", str(seed), str(kick_mode), warm_file, out_file],
        capture_output=True, text=True, timeout=tl + 60.0, check=True,
    )
    return json.loads(res.stdout.strip())


def run_stage_4b0_calibrations(
    g3: dict[str, list[tuple[int, ...]]],
    g5: dict[str, list[tuple[int, ...]]],
    g3_U: list[tuple[int, ...]],
    g5_U: list[tuple[int, ...]],
) -> dict:
    print("=== Stage 4B.0: C++ Product Engine Calibrations & Collective-Barrier Audit ===", flush=True)
    cals = {}

    # 1. C_5 x C_5 == 5
    A5 = np.zeros((5, 5), dtype=bool)
    for i in range(5):
        A5[i, (i + 1) % 5] = A5[(i + 1) % 5, i] = True
    f_c5 = SCRATCH / "cal_c5.adj"
    write_adj_txt(f_c5, A5)
    r_c5 = run_cpp_product("adj", f_c5, f_c5, 0.3, 101, 2)
    assert r_c5["best_M"] == 5, f"C_5^2 failed: {r_c5}"
    cals["C5_sq"] = r_c5

    # 2. C_7 x C_7 == 10
    pts_c7 = [(i,) for i in range(7)]
    f_c7 = SCRATCH / "cal_c7.pts"
    write_coords_txt(f_c7, pts_c7)
    r_c7 = run_cpp_product("coords", f_c7, f_c7, 0.3, 102, 2)
    assert r_c7["best_M"] == 10, f"C_7^2 failed: {r_c7}"
    cals["C7_sq"] = r_c7

    # 3. C_7^2 x C_7^2 == 108 (rediscover I_108 from scratch!)
    pts_c7_2 = list(itertools.product(range(7), repeat=2))
    f_c7_2 = SCRATCH / "cal_c7_2.pts"
    write_coords_txt(f_c7_2, pts_c7_2)
    best_108 = None
    for sd in (201, 202, 203):
        r = run_cpp_product("coords", f_c7_2, f_c7_2, 2.0, sd, 2)
        if best_108 is None or r["best_M"] > best_108["best_M"]:
            best_108 = r
    assert best_108["best_M"] == 108, f"C_7^4 failed to hit 108: {best_108}"
    cals["C7_pow4_rediscover_108"] = best_108

    # 4. U_g3 x U_g3: BOTH from-scratch (measures collective barrier 1089 vs 1090) AND g3xg3=1090 warm-start!
    f_ug3 = SCRATCH / "cal_ug3.pts"
    write_coords_txt(f_ug3, g3_U)
    out_ug3_raw = SCRATCH / "cal_ug3_raw.txt"
    r_ug3_raw = run_cpp_product("coords", f_ug3, f_ug3, 4.0, 301, 2, "NONE", str(out_ug3_raw))
    pairs3_raw = [tuple(int(x) for x in l.split()) for l in out_ug3_raw.read_text().splitlines() if l.strip()]
    verify_product_sol_python(g3_U, g3_U, pairs3_raw)
    assert r_ug3_raw["best_M"] >= 1089

    # Warm-start from exact SEP7 g3 x g3 = 1,090 block union
    idx3 = {p: i for i, p in enumerate(g3_U)}
    blk33 = [("B", "N"), ("B", "D"), ("N", "V"), ("A", "A"), ("D", "V"), ("H", "B"), ("V", "H")]
    warm33 = [(idx3[p1], idx3[p2]) for b1, b2 in blk33 for p1 in g3[b1] for p2 in g3[b2]]
    assert len(warm33) == 1090
    wf33 = SCRATCH / "cal_ug3_warm1090.txt"
    wf33.write_text("\n".join(f"{u} {v}" for u, v in warm33) + "\n")
    out_ug3_w = SCRATCH / "cal_ug3_warm_sol.txt"
    r_ug3_w = run_cpp_product("coords", f_ug3, f_ug3, 6.0, 302, 2, str(wf33), str(out_ug3_w))
    pairs3_w = [tuple(int(x) for x in l.split()) for l in out_ug3_w.read_text().splitlines() if l.strip()]
    verify_product_sol_python(g3_U, g3_U, pairs3_w)
    assert r_ug3_w["best_M"] >= 1090
    cals["U_g3_sq_raw"] = r_ug3_raw
    cals["U_g3_sq_warm1090_polish"] = r_ug3_w

    # 5. U_g5 x U_g5: warm-started from EXACT SEP7 g5 x g5 = 134,753 to test fine-grained escape beyond 134,753!
    f_ug5 = SCRATCH / "cal_ug5.pts"
    write_coords_txt(f_ug5, g5_U)
    idx5 = {p: i for i, p in enumerate(g5_U)}
    blk55 = [("B", "B"), ("N", "H"), ("A", "V"), ("D", "H"), ("H", "A"), ("V", "N"), ("V", "D")]
    warm55 = [(idx5[p1], idx5[p2]) for b1, b2 in blk55 for p1 in g5[b1] for p2 in g5[b2]]
    assert len(warm55) == 134753
    wf55 = SCRATCH / "cal_ug5_warm134753.txt"
    wf55.write_text("\n".join(f"{u} {v}" for u, v in warm55) + "\n")
    out_ug5 = SCRATCH / "cal_ug5_sol.txt"
    r_ug5 = run_cpp_product("coords", f_ug5, f_ug5, 15.0, 401, 1, str(wf55), str(out_ug5))
    pairs5 = [tuple(int(x) for x in l.split()) for l in out_ug5.read_text().splitlines() if l.strip()]
    verify_product_sol_python(g5_U, g5_U, pairs5)
    assert r_ug5["best_M"] >= 134753
    cals["U_g5_sq_warm134753_polish"] = r_ug5
    print(
        f"  Calibrations PASS: C5^2={r_c5['best_M']}, C7^2={r_c7['best_M']}, C7^4={best_108['best_M']}, "
        f"U_g3^2(raw={r_ug3_raw['best_M']}, warm1090->{r_ug3_w['best_M']}), "
        f"U_g5^2(warm134753->{r_ug5['best_M']})",
        flush=True,
    )
    return cals


def run_stage_4b1_product_couplings(census: dict) -> dict:
    """Direct unrestricted nonlinear couplings G[U] x G[V] across d = 6, 7, 8, 10."""
    print("\n=== Stage 4B.1: Unrestricted Strong-Product Nonlinear Couplings (d = 6, 7, 8, 10) ===", flush=True)
    # Load saved bases
    loaded: dict[str, tuple[int, list[tuple[int, ...]]]] = {}
    pts_files: dict[str, Path] = {}
    warm_is_cache: dict[str, list[int]] = {}

    for p in sorted(BASES_DIR.glob("*.json")):
        obj = json.loads(p.read_text(encoding="utf-8"))
        key = p.stem
        pts = sorted({tuple(int(x) for x in pt) for pt in obj["points"]})
        loaded[key] = (int(obj["d0"]), pts)
        fp = SCRATCH / f"base_{key}.pts"
        write_coords_txt(fp, pts)
        pts_files[key] = fp

    # Add LP half-integral core C_744 of d5_I367_3shift and I367_seed c4 3-shift (a*=372.667)!
    if "d5_I367_3shift" in loaded:
        pts_3s = loaded["d5_I367_3shift"][1]
        n3s = len(pts_3s)
        sh5 = list(itertools.product([0, -1], repeat=5))
        bm = {}
        for idx, p in enumerate(pts_3s):
            for s in sh5:
                bm.setdefault(tuple((p[k] + s[k]) % 7 for k in range(5)), []).append(idx)
        rows = sorted({tuple(v) for v in bm.values() if len(v) >= 2})
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.addVars(n3s, np.zeros(n3s), np.ones(n3s))
        for i in range(n3s):
            h.changeColCost(i, -1.0)
        for r in rows:
            h.addRow(0.0, 1.0, len(r), np.array(r, dtype=np.int32), np.ones(len(r)))
        h.run()
        xv = h.getSolution().col_value
        core744 = [pts_3s[i] for i in range(n3s) if xv[i] > 0.1]
        loaded["d5_I367_3shift_core744"] = (5, core744)
        fp = SCRATCH / "base_d5_I367_3shift_core744.pts"
        write_coords_txt(fp, core744)
        pts_files["d5_I367_3shift_core744"] = fp
        print(f"  Extracted LP half-integral core of d5_I367_3shift: |C|={len(core744)}", flush=True)

    # Also add full ambient C_7^2 and C_7^3 for asymmetric U x C_7^{d0} realizability audits
    for d_amb in (2, 3):
        key = f"full_C7_{d_amb}"
        pts = list(itertools.product(range(7), repeat=d_amb))
        loaded[key] = (d_amb, pts)
        fp = SCRATCH / f"base_{key}.pts"
        write_coords_txt(fp, pts)
        pts_files[key] = fp

    def get_warm_is(key: str) -> list[int]:
        if key not in warm_is_cache:
            d0, pts = loaded[key]
            if key == "full_C7_2":
                I10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
                idx = {p: i for i, p in enumerate(pts)}
                warm_is_cache[key] = [idx[p] for p in I10]
            elif key == "full_C7_3":
                ls = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
                I33 = _parse_lean_trie7(ls, "c7Pow3Trie", 3)
                idx = {p: i for i, p in enumerate(pts)}
                warm_is_cache[key] = [idx[p] for p in I33]
            else:
                warm_is_cache[key] = find_max_is_box_highs(pts, d0, tl=8.0)
        return warm_is_cache[key]

    def run_pair(label: str, k1: str, k2: str, tl: float, seeds: list[int], use_warm: bool, kick_mode: int = 2) -> dict:
        d1, pts1 = loaded[k1]
        d2, pts2 = loaded[k2]
        d_tot = d1 + d2
        warm_arg = "NONE"
        if use_warm:
            is1 = get_warm_is(k1)
            is2 = get_warm_is(k2)
            wf = SCRATCH / f"warm_{label}.txt"
            wf.write_text("\n".join(f"{u} {v}" for u in is1 for v in is2) + "\n")
            warm_arg = str(wf)
        best_rec = None
        best_pairs = None
        out_f = SCRATCH / f"sol_{label}.txt"
        for idx_s, sd in enumerate(seeds):
            # Alternate warm + from-scratch when multiple seeds and small enough
            w_this = warm_arg if (use_warm and (idx_s == 0 or len(pts1) * len(pts2) > 150000)) else "NONE"
            km_this = 1 if (w_this != "NONE" and len(pts1) * len(pts2) > 150000) else kick_mode
            rec = run_cpp_product("coords", pts_files[k1], pts_files[k2], tl, sd, km_this, w_this, str(out_f))
            if best_rec is None or rec["best_M"] > best_rec["best_M"]:
                best_rec = rec
                best_pairs = [tuple(int(x) for x in l.split()) for l in out_f.read_text().splitlines() if l.strip()]
        assert best_pairs is not None and len(best_pairs) == best_rec["best_M"]
        # Independent Python 0-conflict verification!
        verify_product_sol_python(pts1, pts2, best_pairs)
        rate = best_rec["best_M"] ** (1.0 / d_tot)
        alpha_prod = ALPHA_C7[d1] * ALPHA_C7[d2]
        gamma = best_rec["best_M"] / float(alpha_prod)
        out = {
            "label": label,
            "base1": k1,
            "base2": k2,
            "d1": d1,
            "d2": d2,
            "d_tot": d_tot,
            "n1": len(pts1),
            "n2": len(pts2),
            "N_prod": len(pts1) * len(pts2),
            "best_M": best_rec["best_M"],
            "init_M": best_rec["init_M"],
            "alpha_prod_baseline": alpha_prod,
            "gain_over_alpha_prod": best_rec["best_M"] - alpha_prod,
            "gamma_realized": round(gamma, 7),
            "rate": round(rate, 6),
            "beats_ocean_target": rate > OCEAN_RATE,
            "steps_per_sec": best_rec["steps_per_sec"],
            "python_zero_conflict_verified": True,
        }
        print(
            f"  [d={d_tot:2d}] {label:34s} N={out['N_prod']:7d} M={out['best_M']:6d} "
            f"(gain={out['gain_over_alpha_prod']:+5d}, gamma={gamma:.6f}, rate={rate:.6f}, {best_rec['steps_per_sec']:.0f}/s)",
            flush=True,
        )
        return out

    runs: list[dict] = []

    # --- d = 6 (3+3) ---
    d6_jobs = [
        ("d6_piM108c2_sq", "d3_pi_d4M108_c2", "d3_pi_d4M108_c2", 8.0, [601, 602, 603], False),
        ("d6_piM108c0_sq", "d3_pi_d4M108_c0", "d3_pi_d4M108_c0", 8.0, [604, 605, 626], False),
        ("d6_I33_3shift_sq", "d3_I33_3shift", "d3_I33_3shift", 5.0, [606, 607], True),
        ("d6_I33_4shift_sq", "d3_I33_4shift", "d3_I33_4shift", 6.0, [608, 609], True),
        ("d6_I33_5shift_sq", "d3_I33_5shift", "d3_I33_5shift", 6.0, [610, 611], True),
        ("d6_I33_mixed4_sq", "d3_I33_mixed4", "d3_I33_mixed4", 6.0, [612, 613], True),
        ("d6_FK_I33_deg2_sq", "d3_FK_I33_deg2", "d3_FK_I33_deg2", 6.0, [614, 615], True),
        ("d6_FK_I33_deg23_sq", "d3_FK_I33_deg23", "d3_FK_I33_deg23", 10.0, [616, 617, 627], True),
        # Asymmetric Plotkin ceilings: U x full C_7^3
        ("d6_asym_piM108c2_x_C7_3", "d3_pi_d4M108_c2", "full_C7_3", 10.0, [620, 621], False),
        ("d6_asym_piM108c0_x_C7_3", "d3_pi_d4M108_c0", "full_C7_3", 10.0, [628, 629], False),
        ("d6_asym_I33_3shift_x_C7_3", "d3_I33_3shift", "full_C7_3", 8.0, [622, 623], True),
        ("d6_asym_FK_deg2_x_C7_3", "d3_FK_I33_deg2", "full_C7_3", 8.0, [624, 625], True),
    ]
    for lbl, k1, k2, tl, sds, uw in d6_jobs:
        if k1 in loaded and k2 in loaded:
            runs.append(run_pair(lbl, k1, k2, tl, sds, uw))

    # --- d = 7 (5+2 and 4+3) ---
    d7_jobs = [
        ("d7_U772_x_C7_2", "d5_U772", "full_C7_2", 8.0, [701, 702], True),
        ("d7_U772aug_x_C7_2", "d5_U772_aug", "full_C7_2", 8.0, [703, 704], True),
        ("d7_Ug5_x_C7_2", "d5_U_g5", "full_C7_2", 8.0, [705, 706], True),
        ("d7_pi_unpol_x_C7_2", "d5_pi_unpol", "full_C7_2", 8.0, [707, 708], True),
        ("d7_I367_3shift_x_C7_2", "d5_I367_3shift", "full_C7_2", 8.0, [709, 710], True),
        ("d7_FK_I367_deg2_x_C7_2", "d5_FK_I367_deg2", "full_C7_2", 8.0, [711, 712], True),
        ("d7_piM367c0_x_piM108c2", "d4_pi_d5M367_c0", "d3_pi_d4M108_c2", 8.0, [713, 714], False),
        ("d7_piM367c0_x_C7_3", "d4_pi_d5M367_c0", "full_C7_3", 10.0, [715, 716], False),
    ]
    for lbl, k1, k2, tl, sds, uw in d7_jobs:
        if k1 in loaded and k2 in loaded:
            runs.append(run_pair(lbl, k1, k2, tl, sds, uw))

    # --- d = 8 (4+4 and 5+3) ---
    d8_jobs = [
        ("d8_piM367c0_sq", "d4_pi_d5M367_c0", "d4_pi_d5M367_c0", 12.0, [801, 802], False),
        ("d8_piM367c4_sq", "d4_pi_d5M367_c4", "d4_pi_d5M367_c4", 15.0, [821, 822, 823], False),
        ("d8_pi01_M1120_sq", "d4_pi01_d6M1120", "d4_pi01_d6M1120", 18.0, [824, 825], False),
        ("d8_I108_3shift_sq", "d4_I108_3shift", "d4_I108_3shift", 10.0, [803, 804], True),
        ("d8_I108_mixed4_sq", "d4_I108_mixed4", "d4_I108_mixed4", 10.0, [805, 806], True),
        ("d8_Lambda105_3shift_sq", "d4_Lambda105_3shift", "d4_Lambda105_3shift", 10.0, [807, 808], True),
        ("d8_FK_I108_deg2_sq", "d4_FK_I108_deg2", "d4_FK_I108_deg2", 10.0, [809, 810], True),
        ("d8_U772_x_piM108c0", "d5_U772", "d3_pi_d4M108_c0", 12.0, [811, 812], True),
        ("d8_I367_3shift_x_piM108c0", "d5_I367_3shift", "d3_pi_d4M108_c0", 12.0, [826, 827], True),
        ("d8_U772aug_x_C7_3", "d5_U772_aug", "full_C7_3", 12.0, [813, 814], True),
        ("d8_Ug5_x_C7_3", "d5_U_g5", "full_C7_3", 12.0, [815, 816], True),
    ]
    for lbl, k1, k2, tl, sds, uw in d8_jobs:
        if k1 in loaded and k2 in loaded:
            runs.append(run_pair(lbl, k1, k2, tl, sds, uw))

    # --- d = 10 (5+5) — Primary B188 Crown Jewel ---
    d10_jobs = [
        ("d10_Ug5_sq", "d5_U_g5", "d5_U_g5", 15.0, [1001, 1002], True),
        ("d10_U772_sq", "d5_U772", "d5_U772", 18.0, [1003, 1004], True),
        ("d10_U772aug_sq", "d5_U772_aug", "d5_U772_aug", 20.0, [1005, 1006], True),
        ("d10_pi_unpol_sq", "d5_pi_unpol", "d5_pi_unpol", 15.0, [1007, 1008], True),
        ("d10_I367_3shift_e0_sq", "d5_I367_3shift", "d5_I367_3shift", 20.0, [1009, 1010], True),
        ("d10_I367_3shift_core744_sq", "d5_I367_3shift_core744", "d5_I367_3shift_core744", 20.0, [1024, 1025], True),
        ("d10_I367_3shift_diag_sq", "d5_I367_3shift_diag", "d5_I367_3shift_diag", 12.0, [1011], True),
        ("d10_I367_mixed3_sq", "d5_I367_mixed3", "d5_I367_mixed3", 12.0, [1013], True),
        ("d10_FK_I367_deg2_sq", "d5_FK_I367_deg2", "d5_FK_I367_deg2", 12.0, [1015], True),
        ("d10_cross_I367_3shift_x_U772aug", "d5_I367_3shift", "d5_U772_aug", 20.0, [1019, 1020], True),
        ("d10_cross_I367_3shift_x_Ug5", "d5_I367_3shift", "d5_U_g5", 20.0, [1022, 1023], True),
    ]
    for lbl, k1, k2, tl, sds, uw in d10_jobs:
        if k1 in loaded and k2 in loaded and len(loaded[k1][1]) * len(loaded[k2][1]) <= 2200000:
            runs.append(run_pair(lbl, k1, k2, tl, sds, uw))

    return {"product_runs": runs}


def build_conflict_signature_quotient(
    name: str,
    templates: list[list[tuple[int, ...]]],
    d0: int,
    max_states: int = 45,
) -> dict:
    """Rank>=2 Generalized SepFamily extractor:
    Given k independent sets I_0, ..., I_{k-1} in C_7^{d0}, assign each u in union(I_j)
    its canonical (owner_template, conflict_mask_against_other_templates) signature.
    Every class is guaranteed an independent set in C_7^{d0}; build exact quotient conflict
    graph Gamma, solve exact weighted alpha(Gamma), alpha(Gamma x Gamma), and CLARABEL theta."""
    k = len(templates)
    # Precompute closed neighborhoods of each template
    shifts = list(itertools.product([-1, 0, 1], repeat=d0))
    cov_sets = []
    for T in templates:
        cov = set()
        for p in T:
            for s in shifts:
                cov.add(tuple((p[c] + s[c]) % 7 for c in range(d0)))
        cov_sets.append(cov)

    t_sets = [set(T) for T in templates]
    all_pts = sorted(set().union(*t_sets))
    classes: dict[tuple[int, int], list[tuple[int, ...]]] = defaultdict(list)
    for u in all_pts:
        # Owner = first template containing u (guarantees every class is subset of one IS!)
        owner = next(j for j in range(k) if u in t_sets[j])
        mask = 0
        for j in range(k):
            if j != owner and u in cov_sets[j]:
                mask |= (1 << j)
        classes[(owner, mask)].append(u)

    # Sort by weight descending; keep top max_states if needed
    sigs = sorted(classes.keys(), key=lambda s: -len(classes[s]))[:max_states]
    q = len(sigs)
    weights = [len(classes[s]) for s in sigs]
    arrs = [np.asarray(classes[s], dtype=np.int16) for s in sigs]

    # Exact conflict graph Gamma
    adj = np.zeros((q, q), dtype=bool)
    for i in range(q):
        for j in range(i + 1, q):
            diff = np.abs(arrs[i][:, None, :] - arrs[j][None, :, :]) % 7
            cyc = np.minimum(diff, 7 - diff)
            if np.any(np.all(cyc <= 1, axis=2)):
                adj[i, j] = adj[j, i] = True

    a1, _, st1 = solve_wmis_highs(adj, weights, tl=15.0)
    vt_w = weighted_lovasz_theta_clarabel(adj, weights)
    if q <= 38:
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
        a2, _, st2 = solve_wmis_highs(A2, w2, tl=25.0)
    else:
        a2, st2 = None, "skip_q_gt_38"

    rec = {
        "name": name,
        "d0": d0,
        "k_templates": k,
        "n_union": len(all_pts),
        "q_states": q,
        "q_edges": int(adj.sum()) // 2,
        "top_weights": weights[:10],
        "alpha_w": int(round(a1)),
        "alpha_w_status": st1,
        "alpha_w_sq": int(round(a2)) if a2 is not None else None,
        "alpha_w_sq_status": st2,
        "gain_over_a1_sq": int(round(a2 - a1 * a1)) if a2 is not None else None,
        "gamma_quot": round(a2 / (a1 * a1), 7) if (a2 is not None and a1 > 0) else None,
        "vartheta_w_clarabel": round(vt_w, 6) if vt_w is not None else None,
        "vartheta_w_rate": round(vt_w ** (1.0 / d0), 6) if vt_w is not None else None,
    }
    print(
        f"  [Rank>=2 SepFam] {name:28s} q={q:2d} |E|={rec['q_edges']:3d} "
        f"a1={rec['alpha_w']:4d} a2={rec['alpha_w_sq']} (gain={rec['gain_over_a1_sq']}) "
        f"vt_w={rec['vartheta_w_clarabel']} rate={rec['vartheta_w_rate']}",
        flush=True,
    )
    return rec


def run_stage_4b2_rank2_sepfamilies_and_torsion() -> dict:
    print("\n=== Stage 4B.2: Explicit Rank-2 SepFamilies & Superlattice M-Torsion Couplings ===", flush=True)
    lean_small = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    lean_pow8 = (ROOT / "ShannonC7" / "Pow8Lower.lean").read_text(encoding="utf-8")
    seeds_dir = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    I33 = _parse_lean_trie7(lean_small, "c7Pow3Trie", 3)
    I108 = _parse_lean_trie7(lean_small, "c7Pow4Trie", 4)
    I367 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_small, f"ps367Slice{s}", 4)]
    I367_seed = [tuple(int(x) for x in l.split()) for l in (seeds_dir / "d5_M367.txt").read_text().splitlines() if l.strip()]
    g3 = {nm: _parse_lean_trie7(lean_pow8, f"g3_{nm}", 3) for nm in SEP7_NAMES}
    g5 = {nm: _parse_lean_trie7(lean_pow8, f"g5_{nm}", 5) for nm in SEP7_NAMES}

    def sh(pts, s):
        d = len(s)
        return [tuple((p[c] + s[c]) % 7 for c in range(d)) for p in pts]

    # Exact SEP7 baseline weighted theta via CLARABEL
    adj_sep7 = (1 - np.array(SEP7_MATRIX, dtype=int)).astype(bool)
    np.fill_diagonal(adj_sep7, False)
    w3_sep = [len(g3[nm]) for nm in SEP7_NAMES]
    w5_sep = [len(g5[nm]) for nm in SEP7_NAMES]
    vt_g3_sep = weighted_lovasz_theta_clarabel(adj_sep7, w3_sep)
    vt_g5_sep = weighted_lovasz_theta_clarabel(adj_sep7, w5_sep)
    print(f"  Baseline SEP7 CLARABEL: vt(g3)={vt_g3_sep:.6f} (rate={vt_g3_sep**(1/3):.6f}), vt(g5)={vt_g5_sep:.6f} (rate={vt_g5_sep**(1/5):.6f})", flush=True)

    sepfams = []
    # Rank-2 2-coordinate shift-grid families (4 templates along 2 independent axes!)
    sepfams.append(build_conflict_signature_quotient(
        "d3_I33_rank2_grid_e0_e1",
        [I33, sh(I33, (1, 0, 0)), sh(I33, (0, 1, 0)), sh(I33, (1, 1, 0))], 3
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d3_I33_rank2_2e0_2e1",
        [I33, sh(I33, (2, 0, 0)), sh(I33, (0, 2, 0)), sh(I33, (2, 2, 0))], 3
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d4_I108_rank2_grid_e0_e1",
        [I108, sh(I108, (1, 0, 0, 0)), sh(I108, (0, 1, 0, 0)), sh(I108, (1, 1, 0, 0))], 4
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d5_I367_3shift_e0_axis",
        [I367, sh(I367, (1, 0, 0, 0, 0)), sh(I367, (2, 0, 0, 0, 0))], 5
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d5_I367_4shift_e0_axis",
        [I367, sh(I367, (1, 0, 0, 0, 0)), sh(I367, (2, 0, 0, 0, 0)), sh(I367, (3, 0, 0, 0, 0))], 5
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d5_I367_seed_c4_3shift",
        [I367_seed, sh(I367_seed, (0, 0, 0, 0, 1)), sh(I367_seed, (0, 0, 0, 0, 2))], 5
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d5_I367_seed_c4_4shift",
        [I367_seed, sh(I367_seed, (0, 0, 0, 0, 1)), sh(I367_seed, (0, 0, 0, 0, 2)), sh(I367_seed, (0, 0, 0, 0, 3))], 5
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d5_I367_rank2_grid_e0_e1",
        [I367, sh(I367, (1, 0, 0, 0, 0)), sh(I367, (0, 1, 0, 0, 0)), sh(I367, (1, 1, 0, 0, 0))], 5
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d5_I367_rank2_2e0_e1",
        [I367, sh(I367, (1, 0, 0, 0, 0)), sh(I367, (2, 0, 0, 0, 0)), sh(I367, (0, 1, 0, 0, 0))], 5
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d5_I367_rank2_grid_e1_e2",
        [I367, sh(I367, (0, 1, 0, 0, 0)), sh(I367, (0, 0, 1, 0, 0)), sh(I367, (0, 1, 1, 0, 0))], 5
    ))
    sepfams.append(build_conflict_signature_quotient(
        "d5_I367_lean_seed_perm3",
        [I367, I367_seed, [(p[1], p[2], p[3], p[4], p[0]) for p in I367]], 5
    ))
    # Genuine Rank-2 2-axis cavity expansion of SEP7 g5: take g5's 2 main frames + 2nd-coord shift of B+O!
    g5_T0 = g5["B"] + g5["O"]
    g5_T1 = g5["N"] + g5["A"] + g5["D"]
    g5_T2 = g5["B"] + g5["H"]
    g5_T3 = sh(g5_T0, (0, 1, 0, 0, 0))
    sepfams.append(build_conflict_signature_quotient(
        "d5_g5_plus_2nd_axis_shift",
        [g5_T0, g5_T1, g5_T2, g5_T3], 5
    ))

    # Rank-2 Superlattice M-Torsion + Nonlinear Coset-Shift Audit at d = 4, 5, 6
    # Test rank-2 abelian subgroups Z_{m1} x Z_{m2} in T_{3.5}^d snapped via floor(2x) mod 7
    rng = np.random.default_rng(1534)
    torsion_res = {}
    for d_t, pairs_m in [
        (4, [(7, 15), (5, 21), (3, 35), (7, 16)]),
        (5, [(7, 50), (7, 52), (5, 70), (11, 32)]),
        (6, [(7, 155), (7, 160), (11, 100), (13, 84)]),
    ]:
        best_for_d = {"best_valid_M": 0, "best_spec": None}
        for m1, m2 in pairs_m:
            # Random search over 2000 rank-2 generator pairs (g1 in Z_{m1}^d, g2 in Z_{m2}^d)
            # Check exact scaled integer torus distance >= 1 (using lcm(2*m1, 2*m2) period = 7*lcm/2)
            L = math.lcm(m1, m2)
            P = 7 * L  # coordinate scale: 1 unit = 2L, torus period = 7L (since 3.5 * 2L = 7L)
            s1 = P // m1  # step per unit of g1
            s2 = P // m2
            thr = 2 * L  # distance >= 1 in T_{3.5} iff cyc_dist >= 2*L
            # Notice: a subgroup Z_{m1} x Z_{m2} is conflict-free iff ALL nonzero elements (a,b) != (0,0)
            # have max_k cyc_dist((a*g1[k]*s1 + b*g2[k]*s2) mod P) >= thr!
            ab = [(a, b) for a in range(m1) for b in range(m2) if not (a == 0 and b == 0)]
            a_vec = np.array([x[0] for x in ab], dtype=np.int64)
            b_vec = np.array([x[1] for x in ab], dtype=np.int64)
            best_ok = False
            best_g = None
            for _ in range(1500):
                g1 = rng.integers(0, m1, size=d_t, dtype=np.int64)
                g2 = rng.integers(0, m2, size=d_t, dtype=np.int64)
                coords = (a_vec[:, None] * (g1[None, :] * s1) + b_vec[:, None] * (g2[None, :] * s2)) % P
                cyc = np.minimum(coords, P - coords)
                if np.all(np.max(cyc, axis=1) >= thr):
                    # Verify snapped C_7^d independent set!
                    full_a = np.repeat(np.arange(m1, dtype=np.int64), m2)
                    full_b = np.tile(np.arange(m2, dtype=np.int64), m1)
                    fc = (full_a[:, None] * (g1[None, :] * s1) + full_b[:, None] * (g2[None, :] * s2)) % P
                    # floor(2 * x) mod 7 where x = fc / (2L) => floor(fc / L) mod 7
                    snapped = [tuple(int((fc[r, k] // L) % 7) for k in range(d_t)) for r in range(m1 * m2)]
                    if len(set(snapped)) == m1 * m2:
                        verify_is_c7(snapped, 7)
                        best_ok = True
                        best_g = (g1.tolist(), g2.tolist())
                        break
            if best_ok and m1 * m2 > best_for_d["best_valid_M"]:
                best_for_d = {
                    "best_valid_M": m1 * m2,
                    "best_spec": {"m1": m1, "m2": m2, "g1": best_g[0], "g2": best_g[1], "rate": round((m1 * m2) ** (1.0 / d_t), 6)},
                }
        torsion_res[f"d={d_t}"] = best_for_d
        print(f"  [Rank-2 Torsion d={d_t}] best_valid_M={best_for_d['best_valid_M']} spec={best_for_d['best_spec']}", flush=True)

    return {
        "sep7_clarabel_baselines": {
            "g3_weights": w3_sep,
            "g3_vartheta_w": round(vt_g3_sep, 6),
            "g3_vartheta_rate": round(vt_g3_sep ** (1.0 / 3.0), 6),
            "g5_weights": w5_sep,
            "g5_vartheta_w": round(vt_g5_sep, 6),
            "g5_vartheta_rate": round(vt_g5_sep ** (1.0 / 5.0), 6),
        },
        "rank2_sepfamilies": sepfams,
        "rank2_torsion_lattices": torsion_res,
    }


def run_stage_4b3_multiscale_towers() -> dict:
    """Exact multi-scale doubling tower & recursive gamma_k decay audit:
    - C_5 calibration (m=1,2,3,4)
    - SEP7 g3 (m=1,2,3,4 -> d=3,6,9,12)
    - SEP7 g5 (m=1,2,3,4 -> d=5,10,15,20)
    - Growing-complexity C_7 reference (d=1,2,4,8)
    - Cross-scale d=6 -> d=12 d6_M1120 doubling check!
    """
    print("\n=== Stage 4B.3: Exact Multi-Scale Doubling Towers & gamma_k Decay Audit ===", flush=True)
    lean_pow8 = (ROOT / "ShannonC7" / "Pow8Lower.lean").read_text(encoding="utf-8")
    g3 = {nm: _parse_lean_trie7(lean_pow8, f"g3_{nm}", 3) for nm in SEP7_NAMES}
    g5 = {nm: _parse_lean_trie7(lean_pow8, f"g5_{nm}", 5) for nm in SEP7_NAMES}
    w3 = [len(g3[nm]) for nm in SEP7_NAMES]
    w5 = [len(g5[nm]) for nm in SEP7_NAMES]

    adj_sep7 = (1 - np.array(SEP7_MATRIX, dtype=int)).astype(bool)
    np.fill_diagonal(adj_sep7, False)

    def strong_power_adj(A: np.ndarray, m: int) -> np.ndarray:
        cur = A.copy()
        n = A.shape[0]
        I_n = np.eye(n, dtype=bool)
        for _ in range(m - 1):
            cur_c = cur | np.eye(cur.shape[0], dtype=bool)
            A_c = A | I_n
            cur = np.kron(cur_c, A_c)
            np.fill_diagonal(cur, False)
        return cur

    def tensor_weights(w: list[int], m: int) -> list[int]:
        cur = np.asarray(w, dtype=np.int64)
        for _ in range(m - 1):
            cur = np.kron(cur, np.asarray(w, dtype=np.int64))
        return cur.tolist()

    towers: dict[str, dict] = {}
    for nm, w, d0 in [("SEP7_g3", w3, 3), ("SEP7_g5", w5, 5)]:
        t_rec = {}
        prev_M = None
        for m in (1, 2, 3, 4):
            Am = strong_power_adj(adj_sep7, m)
            wm = tensor_weights(w, m)
            # For m=4 (2401 vertices), use HiGHS with mip_rel_gap=0 and 45s limit
            tl = 45.0 if m == 4 else 15.0
            val, sel, st = solve_wmis_highs(Am, wm, tl=tl)
            M_int = int(round(val))
            rate = M_int ** (1.0 / (m * d0))
            t_rec[f"m={m}_d={m*d0}"] = {
                "m": m, "d": m * d0, "n_quot_verts": len(wm),
                "M": M_int, "status": st, "rate": round(rate, 7),
                "n_blocks": len(sel),
            }
            print(f"  [{nm} m={m} d={m*d0:2d}] M={M_int} (status={st}, blocks={len(sel)}, rate={rate:.7f})", flush=True)
        # Compute exact doubling multipliers gamma_0 = M(2)/M(1)^2 and gamma_1 = M(4)/M(2)^2
        M1 = t_rec[f"m=1_d={d0}"]["M"]
        M2 = t_rec[f"m=2_d={2*d0}"]["M"]
        M4 = t_rec[f"m=4_d={4*d0}"]["M"]
        g0 = M2 / (M1 * M1)
        g1 = M4 / (M2 * M2)
        t_rec["doubling_gammas"] = {
            "gamma_0": round(g0, 8),
            "gamma_1": round(g1, 8),
            "excess_0": round(g0 - 1.0, 8),
            "excess_1": round(g1 - 1.0, 8),
            "decay_ratio_e1_over_e0": round((g1 - 1.0) / (g0 - 1.0), 4) if g0 > 1.0 else None,
        }
        print(f"  [{nm} Doubling] gamma_0={g0:.8f} (ex={g0-1:.6%}), gamma_1={g1:.8f} (ex={g1-1:.6%})", flush=True)
        towers[nm] = t_rec

    # C_5 exact calibration tower
    A5 = np.zeros((5, 5), dtype=bool)
    for i in range(5):
        A5[i, (i + 1) % 5] = A5[(i + 1) % 5, i] = True
    c5_t = {}
    for m in (1, 2, 3, 4):
        Am = strong_power_adj(A5, m)
        val, _, st = solve_wmis_highs(Am, [1] * (5 ** m), tl=15.0)
        c5_t[f"m={m}"] = {"M": int(round(val)), "status": st}
    c5_t["gamma_0"] = c5_t["m=2"]["M"] / (c5_t["m=1"]["M"] ** 2)
    c5_t["gamma_1"] = c5_t["m=4"]["M"] / (c5_t["m=2"]["M"] ** 2)
    towers["C5_calibration"] = c5_t

    # Growing-complexity C_7 reference ladder (d = 1, 2, 4, 8)
    towers["C7_growing_complexity_ref"] = {
        "d=1": 3, "d=2": 10, "d=4": 108, "d=8_lb": 12143,
        "gamma_0_1to2": round(10 / 9, 6),
        "gamma_1_2to4": round(108 / 100, 6),
        "gamma_2_4to8_lb": round(12143 / (108 * 108), 6),
    }
    return towers


def main() -> None:
    t0 = time.time()
    # Compile C++17 engine transiently
    res = subprocess.run(
        ["g++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(CPP_SRC), "-o", str(CPP_BIN)],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"g++ compile failed:\n{res.stderr}")

    try:
        census = json.loads(CENSUS_JSON.read_text(encoding="utf-8"))
        lean_pow8 = (ROOT / "ShannonC7" / "Pow8Lower.lean").read_text(encoding="utf-8")
        g3 = {nm: _parse_lean_trie7(lean_pow8, f"g3_{nm}", 3) for nm in SEP7_NAMES}
        g5 = {nm: _parse_lean_trie7(lean_pow8, f"g5_{nm}", 5) for nm in SEP7_NAMES}
        g3_U = sorted({p for lst in g3.values() for p in lst})
        g5_U = sorted({p for lst in g5.values() for p in lst})

        cals = run_stage_4b0_calibrations(g3, g5, g3_U, g5_U)
        sepf = run_stage_4b2_rank2_sepfamilies_and_torsion()
        towers = run_stage_4b3_multiscale_towers()
        prod = run_stage_4b1_product_couplings(census)

        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        payload = {
            "meta": {
                "move": "Move 153 Track 4 Part 4B",
                "ocean_rate": OCEAN_RATE,
                "vartheta_c7": VARTHETA_C7,
                "elapsed_sec": round(time.time() - t0, 2),
                "peak_rss_mb": round(rss_mb, 1),
            },
            "calibrations": cals,
            "product_couplings": prod,
            "rank2_sepfamilies_and_torsion": sepf,
            "multiscale_towers": towers,
        }
        DATA_OUT.parent.mkdir(parents=True, exist_ok=True)
        DATA_OUT.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"\nWrote {DATA_OUT} (peak_RSS={rss_mb:.1f} MB, elapsed={time.time()-t0:.1f}s)", flush=True)
    finally:
        if CPP_BIN.exists():
            CPP_BIN.unlink()


if __name__ == "__main__":
    main()
