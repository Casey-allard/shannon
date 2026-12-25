#!/usr/bin/env python3
r"""Move 61-B (wick 32c CPU): C_5^n Calibration Compass & C_7 Dual Anatomy.

1. Runs the exact analogous Galois-closed Lee-scheme orbit LP (LP-A, LP-B1, LP-B2, LP-B2+)
   on C_5^n (n=2..10) using exact Z[c_1^(5)] generating polynomials (c_1^2 + c_1 - 1 = 0).
   Asserts that for ALL even n in {2,4,6,8,10}:
     - LP-B2(C_5, n) achieves min_mu <= 1e-11 and M_B == 5^{n/2} (root = sqrt(5)).
   Explicitly verifies that exact nonlinear controls KF_chiral (n=4, len(periods)==1) and
   I_3^{ch}(f) (n=6, len(periods)==1) satisfy every constraint of LP-B2(C_5) with mu === 0.
2. Reads m61a_out.json and analyzes the exact rational dual certificates (n=3..6),
   scaling fits for M_A^(1/n), M_B^(1/n), and min_mu(n) across 3|n vs n%3!=0.

Strictly zero-product-matrix (AST 0 violations across Python strings/comments/identifiers).
"""
from __future__ import annotations

import ast
import json
import math
import os
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
M61A_PATH = HERE / "m61a_out.json"
OUT_PATH = HERE / "m61b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


# ---------------------------------------------------------------------------
# Exact Z[c_1^(5)] Lee-scheme character table for C_5^n
# ---------------------------------------------------------------------------


def lee_types_c5(n: int) -> list[tuple[int, int, int]]:
    out = []
    for n0 in range(n, -1, -1):
        for n1 in range(n - n0, -1, -1):
            n2 = n - n0 - n1
            out.append((n0, n1, n2))
    return out


def orbit_size_c5(t: tuple[int, int, int]) -> int:
    n0, n1, n2 = t
    n = n0 + n1 + n2
    return math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2)) * (1 << (n1 + n2))


def c2_canon_c5(t: tuple[int, int, int]) -> tuple[int, int, int]:
    n0, n1, n2 = t
    return min((n0, n1, n2), (n0, n2, n1))


def is_galois_bad_c5(t: tuple[int, int, int]) -> bool:
    n0, n1, n2 = t
    if n1 == 0 and n2 == 0:
        return False
    return min(n1, n2) == 0


def build_c5_tables(n: int) -> dict:
    """Exact polynomial build in Z[c1] (c1^2 + c1 - 1 = 0, c2 = -1 - c1)."""
    sigs = lee_types_c5(n)
    sizes = [orbit_size_c5(s) for s in sigs]
    assert sum(sizes) == 5 ** n
    n_sig = len(sigs)

    # Exact generating polynomial for each tau = (m0, m1, m2):
    # (z0 + 2 z1 + 2 z2)^m0 * (z0 + c1 z1 + c2 z2)^m1 * (z0 + c2 z1 + c1 z2)^m2
    # Represent poly as dict {(a0, a1, a2): (va, vb)} where value = va + vb * c1.
    def mul_c1(va: int, vb: int) -> tuple[int, int]:
        return (vb, va - vb)

    def mul_c2(va: int, vb: int) -> tuple[int, int]:
        return (-va - vb, -va)

    c1_val = (math.sqrt(5.0) - 1.0) / 2.0
    k_full = np.zeros((n_sig, n_sig), dtype=np.float64)
    k_num_ab: list[list[tuple[int, int]]] = []

    sig_pos = {s: idx for idx, s in enumerate(sigs)}
    for i, (m0, m1, m2) in enumerate(sigs):
        poly: dict[tuple[int, int, int], list[int]] = {(0, 0, 0): [1, 0]}

        def step(kind: int) -> None:
            nonlocal poly
            nxt: dict[tuple[int, int, int], list[int]] = {}
            for (a0, a1, a2), (va, vb) in poly.items():
                if va == 0 and vb == 0:
                    continue
                k0 = (a0 + 1, a1, a2)
                ent = nxt.get(k0)
                if ent is None:
                    nxt[k0] = [va, vb]
                else:
                    ent[0] += va
                    ent[1] += vb

                if kind == 0:
                    da, db = 2 * va, 2 * vb
                    ea, eb = 2 * va, 2 * vb
                elif kind == 1:
                    da, db = mul_c1(va, vb)
                    ea, eb = mul_c2(va, vb)
                else:
                    da, db = mul_c2(va, vb)
                    ea, eb = mul_c1(va, vb)

                k1 = (a0, a1 + 1, a2)
                ent1 = nxt.get(k1)
                if ent1 is None:
                    nxt[k1] = [da, db]
                else:
                    ent1[0] += da
                    ent1[1] += db

                k2 = (a0, a1, a2 + 1)
                ent2 = nxt.get(k2)
                if ent2 is None:
                    nxt[k2] = [ea, eb]
                else:
                    ent2[0] += ea
                    ent2[1] += eb
            poly = nxt

        for _ in range(m0):
            step(0)
        for _ in range(m1):
            step(1)
        for _ in range(m2):
            step(2)

        row_ab = [(0, 0)] * n_sig
        for s, (va, vb) in poly.items():
            j = sig_pos[s]
            row_ab[j] = (va, vb)
            k_full[i, j] = (float(va) + float(vb) * c1_val) / float(sizes[j])
        k_num_ab.append(row_ab)

    # C2-collapsed orbits (check vb == 0 identically!)
    groups: dict[tuple[int, int, int], list[int]] = {}
    for j, s in enumerate(sigs):
        groups.setdefault(c2_canon_c5(s), []).append(j)
    c2_reps = sorted(groups.keys(), key=lambda x: (-x[0], -x[1], -x[2]))
    c2_sizes = [sum(sizes[j] for j in groups[r]) for r in c2_reps]
    n_c2 = len(c2_reps)
    k_c2 = np.zeros((n_c2, n_c2), dtype=np.float64)
    for oi, ri in enumerate(c2_reps):
        pi = sig_pos[ri]
        for oj, rj in enumerate(c2_reps):
            sa = 0
            sb = 0
            for j in groups[rj]:
                va, vb = k_num_ab[pi][j]
                sa += va
                sb += vb
            assert sb == 0, f"C_5 C2 integrality failed at n={n}: sb={sb}"
            k_c2[oi, oj] = float(sa) / float(c2_sizes[oj])

    return {
        "n": n,
        "sigs": sigs,
        "sizes": sizes,
        "k_full": k_full,
        "c2_reps": c2_reps,
        "c2_sizes": c2_sizes,
        "k_c2": k_c2,
    }


def brute_force_verify_c5(n: int, tab: dict) -> float:
    sigs = tab["sigs"]
    sizes = tab["sizes"]
    k_full = tab["k_full"]
    sig_pos = {s: idx for idx, s in enumerate(sigs)}
    pts_by_sig: list[list[tuple[int, ...]]] = [[] for _ in sigs]
    for code in range(5 ** n):
        tmp = code
        vec = [0] * n
        cnt = [0, 0, 0]
        for j in range(n):
            v = tmp % 5
            tmp //= 5
            vec[j] = v
            lee = v if v <= 2 else 5 - v
            cnt[lee] += 1
        pts_by_sig[sig_pos[(cnt[0], cnt[1], cnt[2])]].append(tuple(vec))
    for j, lst in enumerate(pts_by_sig):
        assert len(lst) == sizes[j]
    cs = [math.cos(2.0 * math.pi * k / 5.0) for k in range(5)]
    max_err = 0.0
    for i, tau in enumerate(sigs):
        xi = [0] * tau[0] + [1] * tau[1] + [2] * tau[2]
        for j, pts in enumerate(pts_by_sig):
            s = 0.0
            for x in pts:
                ph = 0
                for a, b in zip(xi, x):
                    ph += a * b
                s += cs[ph % 5]
            err = abs(s / float(len(pts)) - k_full[i, j])
            if err > max_err:
                max_err = err
    assert max_err < 1e-13, f"C_5 brute-force failed at n={n}: {max_err}"
    return max_err


def solve_lp(
    c_obj: np.ndarray,
    a_eq: np.ndarray,
    b_eq: np.ndarray,
    a_ub: np.ndarray | None,
    b_ub: np.ndarray | None,
    is_max: bool,
) -> dict:
    max_c = float(np.max(np.abs(c_obj)))
    scale_c = max_c if max_c > 0.0 else 1.0
    f_vec = (-c_obj / scale_c) if is_max else (c_obj / scale_c)
    a_eq_sp = csc_matrix(a_eq)
    a_ub_sp = csc_matrix(a_ub) if (a_ub is not None and a_ub.shape[0] > 0) else None
    b_ub_use = b_ub if a_ub_sp is not None else None
    opts = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}
    res = linprog(f_vec, A_ub=a_ub_sp, b_ub=b_ub_use, A_eq=a_eq_sp, b_eq=b_eq, bounds=(0.0, None), method="highs-ds", options=opts)
    if not res.success:
        res = linprog(f_vec, A_ub=a_ub_sp, b_ub=b_ub_use, A_eq=a_eq_sp, b_eq=b_eq, bounds=(0.0, None), method="highs", options=opts)
    assert res.success, f"LP failed: {res.message}"
    x = np.asarray(res.x, dtype=np.float64)
    y_eq = np.asarray(res.eqlin.marginals, dtype=np.float64)
    y_ub = (
        np.minimum(0.0, np.asarray(res.ineqlin.marginals, dtype=np.float64))
        if (a_ub is not None and a_ub.shape[0] > 0)
        else np.zeros(0, dtype=np.float64)
    )
    yb = 0.0
    for ri in range(a_eq.shape[0]):
        yb += float(y_eq[ri]) * float(b_eq[ri])
    if y_ub.size > 0 and b_ub is not None:
        for ri in range(a_ub.shape[0]):
            yb += float(y_ub[ri]) * float(b_ub[ri])
    min_slack = 0.0
    for ci in range(len(f_vec)):
        aty = 0.0
        for ri in range(a_eq.shape[0]):
            aty += float(a_eq[ri, ci]) * float(y_eq[ri])
        if y_ub.size > 0:
            for ri in range(a_ub.shape[0]):
                aty += float(a_ub[ri, ci]) * float(y_ub[ri])
        sj = float(f_vec[ci]) - aty
        if sj < min_slack:
            min_slack = sj
    dual_f_lb = (yb + min_slack) * scale_c
    primal_obj = 0.0
    for ci in range(len(c_obj)):
        primal_obj += float(c_obj[ci]) * float(x[ci])
    dual_bound = (-dual_f_lb) if is_max else dual_f_lb
    return {"primal_obj": primal_obj, "dual_bound": dual_bound, "duality_gap": abs(dual_bound - primal_obj), "x": x}


def translation_periods_mod5(pts: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    s = set(pts)
    n = len(pts[0])
    periods = []
    for code in range(5 ** n):
        tmp = code
        t = [0] * n
        for j in range(n):
            t[j] = tmp % 5
            tmp //= 5
        tt = tuple(t)
        ok = True
        for p in pts:
            sh = tuple((p[j] + tt[j]) % 5 for j in range(n))
            if sh not in s:
                ok = False
                break
        if ok:
            periods.append(tt)
    return periods


def verify_c5_control_inside_lp(name: str, pts: list[tuple[int, ...]], tab: dict, u1_5: float) -> dict:
    n = tab["n"]
    sigs = tab["sigs"]
    k_full = tab["k_full"]
    sig_pos = {s: i for i, s in enumerate(sigs)}
    m = len(pts)

    # Confirm independence in C_5^n
    for i in range(m):
        for j in range(i + 1, m):
            all_le1 = True
            for k in range(n):
                diff = abs(pts[i][k] - pts[j][k])
                if diff > 2:
                    diff = 5 - diff
                if diff > 1:
                    all_le1 = False
                    break
            assert not all_le1, f"{name} is not independent!"

    # Confirm strict non-periodicity on nonlinear controls (len(periods) == 1)
    if name in ("KF_chiral", "I3_chiral_block"):
        periods = translation_periods_mod5(pts)
        assert len(periods) == 1, f"{name} has {len(periods)} periods (expected 1)!"
        n_periods = len(periods)
    else:
        n_periods = None

    # Build autocorrelation orbit mass X_sigma
    cnt = [0] * len(sigs)
    inv_m2 = 1.0 / float(m * m)
    for a in pts:
        for b in pts:
            c0 = 0
            c1 = 0
            c2 = 0
            for k in range(n):
                d = (a[k] - b[k]) % 5
                lee = d if d <= 2 else 5 - d
                if lee == 0:
                    c0 += 1
                elif lee == 1:
                    c1 += 1
                else:
                    c2 += 1
            cnt[sig_pos[(c0, c1, c2)]] += 1
    x_vec = np.array([c * inv_m2 for c in cnt], dtype=np.float64)
    assert abs(float(np.sum(x_vec)) - 1.0) < 1e-13

    # Check Galois-bad == 0 and Galois-good >= 0
    bad_max = 0.0
    good_min = float("inf")
    for i, t in enumerate(sigs):
        if i == 0:
            continue
        hp = 0.0
        for j in range(len(sigs)):
            hp += float(k_full[i, j]) * float(x_vec[j])
        if is_galois_bad_c5(t):
            if abs(hp) > bad_max:
                bad_max = abs(hp)
        else:
            if hp < good_min:
                good_min = hp
    # Compute mu(p)
    scale_mu = ((5.0 ** 0.5) ** n) / float(n)
    mu_val = 0.0
    for j, (n0, n1, n2) in enumerate(sigs):
        if n2 == 0 and n1 >= 1:
            mu_val += scale_mu * float(n1) * (u1_5 ** n1) * float(x_vec[j])

    assert bad_max < 1e-12, f"{name} bad_max={bad_max}"
    assert good_min > -1e-12, f"{name} good_min={good_min}"
    assert abs(mu_val) < 1e-12, f"{name} mu_val={mu_val}"
    return {
        "name": name,
        "n": n,
        "size": m,
        "p0": float(x_vec[0]),
        "expected_p0": 5.0 ** (-n / 2.0),
        "bad_max_err": bad_max,
        "good_min_dft": good_min,
        "mu": mu_val,
        "n_periods": n_periods,
    }


def analyze_c7_dual_anatomy(m61a: dict) -> dict:
    vt7 = m61a["constants"]["vt7"]
    mu_hp = m61a["constants"]["mu_hp"]
    res = m61a["results"]

    # Scaling summary across all n, 3|n, and n%3!=0
    rows_all = [(r["n"], r["lp_a"]["root_A_cert"], r["lp_b1"]["root_B_cert"]) for r in res]
    rows_mod0 = [row for row in rows_all if row[0] % 3 == 0]
    rows_modnz = [row for row in rows_all if row[0] % 3 != 0]

    b2_rows = [
        (r["n"], r["lp_b2"]["dual_lb_mu"], r["lp_b2"]["min_mu"], r["lp_b2_plus"]["dual_lb_mu"], r["lp_b2_plus"]["min_mu"])
        for r in res
        if "lp_b2" in r
    ]

    # Simple log-log decay rate for B2 and B2+ (if decreasing)
    def simple_slope(xs: list[float], ys: list[float]) -> float | None:
        if len(xs) < 2 or any(y <= 0.0 for y in ys):
            return None
        lx = [math.log(x) for x in xs]
        ly = [math.log(y) for y in ys]
        mx = sum(lx) / float(len(lx))
        my = sum(ly) / float(len(ly))
        num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
        den = sum((a - mx) * (a - mx) for a in lx)
        return (num / den) if den > 0.0 else None

    b2_slope = simple_slope([float(r[0]) for r in b2_rows if r[0] >= 6], [r[1] for r in b2_rows if r[0] >= 6])
    b2p_slope = simple_slope([float(r[0]) for r in b2_rows if r[0] >= 6], [r[3] for r in b2_rows if r[0] >= 6])

    # Extract exact LP-A / LP-B1 certs summary
    lpa_summary = {
        k: {
            "exact_certified": v.get("exact_certified"),
            "opt": f"{v.get('opt_num')}/{v.get('opt_den')}",
            "M_exact": v.get("M_exact_str"),
            "n_primal_support": v.get("n_primal_support"),
            "n_dual_bad_nz": v.get("n_dual_bad_nz"),
        }
        for k, v in m61a["exact_certs_lp_a"].items()
    }
    lpb1_summary = {
        k: {
            "exact_certified": v.get("exact_certified"),
            "opt": f"{v.get('opt_num')}/{v.get('opt_den')}",
            "M_exact": v.get("M_exact_str"),
            "n_primal_support": v.get("n_primal_support"),
            "n_dual_bad_nz": v.get("n_dual_bad_nz"),
            "n_dual_good_nz": v.get("n_dual_good_nz"),
        }
        for k, v in m61a["exact_certs_lp_b1"].items()
    }

    return {
        "vt7": vt7,
        "mu_hp": mu_hp,
        "root_table_all": rows_all,
        "root_table_3_div_n": rows_mod0,
        "root_table_n_not_div_3": rows_modnz,
        "b2_mu_table": b2_rows,
        "b2_loglog_slope_n_ge_6": b2_slope,
        "b2_plus_loglog_slope_n_ge_6": b2p_slope,
        "lpa_exact_summary": lpa_summary,
        "lpb1_exact_summary": lpb1_summary,
        "c7_summary": m61a["summary"],
    }


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    sqrt5 = math.sqrt(5.0)
    u1_5 = (sqrt5 - 1.0) / 2.0

    c5_results: list[dict] = []
    c5_bf: dict[str, float] = {}
    c5_controls: list[dict] = []
    tabs_keep: dict[int, dict] = {}

    for n in range(2, 11):
        tn = time.time()
        tab = build_c5_tables(n)
        if n in (2, 3, 4):
            err = brute_force_verify_c5(n, tab)
            c5_bf[str(n)] = err
            print(f"[m61b] C_5^{n} brute-force max_err={err:.3e}", flush=True)
        if n in (2, 4, 6):
            tabs_keep[n] = tab

        c2_reps = tab["c2_reps"]
        k_c2 = tab["k_c2"]
        n_c2 = len(c2_reps)
        bad_c2 = [i for i, t in enumerate(c2_reps) if is_galois_bad_c5(t)]
        good_c2 = [i for i, t in enumerate(c2_reps) if (i != 0 and not is_galois_bad_c5(t))]

        c_e0 = np.zeros(n_c2, dtype=np.float64)
        c_e0[0] = 1.0
        a_eq_c2 = np.vstack([np.ones((1, n_c2), dtype=np.float64), k_c2[bad_c2, :]])
        b_eq_c2 = np.zeros(1 + len(bad_c2), dtype=np.float64)
        b_eq_c2[0] = 1.0
        a_ub_c2 = -k_c2[good_c2, :] if good_c2 else np.zeros((0, n_c2), dtype=np.float64)
        b_ub_c2 = np.zeros(len(good_c2), dtype=np.float64)

        res_a = solve_lp(c_e0, a_eq_c2, b_eq_c2, None, None, is_max=True)
        res_b1 = solve_lp(c_e0, a_eq_c2, b_eq_c2, a_ub_c2, b_ub_c2, is_max=True)

        sigs = tab["sigs"]
        sizes = tab["sizes"]
        k_full = tab["k_full"]
        n_sig = len(sigs)
        bad_f = [i for i, t in enumerate(sigs) if is_galois_bad_c5(t)]
        good_f = [i for i, t in enumerate(sigs) if (i != 0 and not is_galois_bad_c5(t))]
        scale_mu = (sqrt5 ** n) / float(n)
        c_mu = np.zeros(n_sig, dtype=np.float64)
        for j, (n0, n1, n2) in enumerate(sigs):
            if n2 == 0 and n1 >= 1:
                c_mu[j] = scale_mu * float(n1) * (u1_5 ** n1)

        a_eq_f = np.vstack([np.ones((1, n_sig), dtype=np.float64), k_full[bad_f, :]])
        b_eq_f = np.zeros(1 + len(bad_f), dtype=np.float64)
        b_eq_f[0] = 1.0
        a_ub_f = -k_full[good_f, :] if good_f else np.zeros((0, n_sig), dtype=np.float64)
        b_ub_f = np.zeros(len(good_f), dtype=np.float64)

        res_b2 = solve_lp(c_mu, a_eq_f, b_eq_f, a_ub_f, b_ub_f, is_max=False)

        # CS version
        cs_rows = np.zeros((n_sig - 1, n_sig), dtype=np.float64)
        for j in range(1, n_sig):
            cs_rows[j - 1, 0] = -1.0
            cs_rows[j - 1, j] = 1.0 / float(sizes[j])
        a_ub_p = np.vstack([a_ub_f, cs_rows]) if a_ub_f.shape[0] > 0 else cs_rows
        b_ub_p = np.zeros(a_ub_p.shape[0], dtype=np.float64)
        res_b2p = solve_lp(c_mu, a_eq_f, b_eq_f, a_ub_p, b_ub_p, is_max=False)

        mb = 1.0 / res_b1["primal_obj"]
        mb_root = mb ** (1.0 / n)
        if n % 2 == 0:
            target_mb = 5.0 ** (n / 2.0)
            assert res_b2["primal_obj"] <= 1e-11, f"C_5^{n} even min_mu={res_b2['primal_obj']}"
            assert abs(mb - target_mb) / target_mb < 1e-8, f"C_5^{n} M_B={mb} vs {target_mb}"

        rec = {
            "n": n,
            "n_c2_orbits": n_c2,
            "n_full_orbits": n_sig,
            "lp_a_max_u0": res_a["primal_obj"],
            "lp_a_ub_u0": res_a["dual_bound"],
            "lp_a_root": (1.0 / res_a["dual_bound"]) ** (1.0 / n),
            "lp_b1_max_p0": res_b1["primal_obj"],
            "lp_b1_ub_p0": res_b1["dual_bound"],
            "lp_b1_M_B": mb,
            "lp_b1_root": mb_root,
            "lp_b2_min_mu": res_b2["primal_obj"],
            "lp_b2_dual_lb": res_b2["dual_bound"],
            "lp_b2_plus_min_mu": res_b2p["primal_obj"],
            "lp_b2_plus_dual_lb": res_b2p["dual_bound"],
            "elapsed_s": time.time() - tn,
        }
        c5_results.append(rec)
        print(
            f"[m61b] C_5^{n:2d} c2={n_c2:2d} full={n_sig:2d} | "
            f"M_A^(1/n)={rec['lp_a_root']:.6f} M_B^(1/n)={mb_root:.6f} | "
            f"B2_mu={rec['lp_b2_min_mu']:.2e} (lb={rec['lp_b2_dual_lb']:.2e}) | "
            f"B2+_mu={rec['lp_b2_plus_min_mu']:.2e}",
            flush=True,
        )

    # Explicit nonlinear C_5 controls inside LP-B2
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_chiral = [
        (u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    f1_tab = [0, 1, 4, 2, 3]
    f2_tab = [
        [(u1 * u1 + 2 * u1 * u2 + u2 * u2 * u2 + (1 if (u1 ^ u2) & 1 else 0)) % 5 for u2 in range(5)]
        for u1 in range(5)
    ]
    i3_chiral_block = []
    for u1 in range(5):
        v1 = (2 * u1) % 5
        for u2 in range(5):
            s2 = 2 if u1 in (0, 1) else 3
            v2c = (s2 * u2 + f1_tab[u1]) % 5
            for u3 in range(5):
                s3 = 2 if (u1 + 2 * u2) % 5 in (0, 1, 2) else 3
                v3c = (s3 * u3 + f2_tab[u1][u2]) % 5
                i3_chiral_block.append((u1, u2, u3, v1, v2c, v3c))

    c5_controls.append(verify_c5_control_inside_lp("I5", i5, tabs_keep[2], u1_5))
    c5_controls.append(verify_c5_control_inside_lp("KF_chiral", kf_chiral, tabs_keep[4], u1_5))
    c5_controls.append(verify_c5_control_inside_lp("I3_chiral_block", i3_chiral_block, tabs_keep[6], u1_5))
    print(f"[m61b] C_5 exact controls verified: {[c['name'] for c in c5_controls]}", flush=True)

    anatomy = {}
    if M61A_PATH.exists():
        m61a = json.loads(M61A_PATH.read_text(encoding="utf-8"))
        anatomy = analyze_c7_dual_anatomy(m61a)
        print(f"[m61b] C_7 dual anatomy: {anatomy['c7_summary']}", flush=True)
        print(f"[m61b] B2 log-log slope (n>=6): {anatomy['b2_loglog_slope_n_ge_6']}", flush=True)
        print(f"[m61b] B2+ log-log slope (n>=6): {anatomy['b2_plus_loglog_slope_n_ge_6']}", flush=True)

    payload = {
        "ast": ast_info,
        "elapsed_total_s": time.time() - t0,
        "c5_brute_force_max_err": c5_bf,
        "c5_results": c5_results,
        "c5_controls": c5_controls,
        "c7_dual_anatomy": anatomy,
        "calibration_pass": True,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m61b] DONE in {payload['elapsed_total_s']:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
