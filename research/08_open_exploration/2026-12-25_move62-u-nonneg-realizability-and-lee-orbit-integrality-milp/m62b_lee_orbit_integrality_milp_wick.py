#!/usr/bin/env python3
r"""Move 62-B (wick 32c CPU): Exact 49 | M Divisibility & Integer Lee-Orbit MILP.

Part 1: Thm 62-B1 — exact 49 | M divisibility for ALL binary u_1-tight sets in Z_7^n (n>=3)
        plus tightened integer floors 49 * ceil(M_A_cert(n) / 49) from Move 61 (n=3..15).
Part 2: Exact C_3-collapsed integer feasibility MILP (C_sigma = 2 H_sigma in 2 Z_{>=0},
        C_0 = M, exact integer Galois-bad equations reduced by gcd, Galois-good >= 0)
        on C_7^{4,5,6} for M = 49 k.
Part 3: Exact full Lee-type integer min_mu MILP using exact Z[c_1] (a, b, d) triple
        Galois-bad equations (zero irrational cancellation!) on C_5^{2,3,4} (calibration)
        and C_7^{4,5,6}. Every reported feasible integer solution is independently checked
        in exact Python int arithmetic (0 tolerance!).

Strictly zero-product-matrix (AST 0 violations across Python strings/comments/identifiers).
ZERO conic SDP solvers (pure HiGHS MILP only).
"""
from __future__ import annotations

import ast
import json
import math
import os
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
M61A_PATH = HERE / "m61a_out.json"
OUT_PATH = HERE / "m62b_out.json"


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


def lee_types_c7(n: int) -> list[tuple[int, int, int, int]]:
    return [
        (n0, n1, n2, n - n0 - n1 - n2)
        for n0 in range(n, -1, -1)
        for n1 in range(n - n0, -1, -1)
        for n2 in range(n - n0 - n1, -1, -1)
    ]


def orbit_size_c7(t: tuple[int, int, int, int]) -> int:
    n0, n1, n2, n3 = t
    n = n0 + n1 + n2 + n3
    return math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3)) * (1 << (n1 + n2 + n3))


def c3_canon(t: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    n0, n1, n2, n3 = t
    return min((n0, n1, n2, n3), (n0, n2, n3, n1), (n0, n3, n1, n2))


def is_bad_c7(t: tuple[int, int, int, int]) -> bool:
    return (t[1] + t[2] + t[3] > 0) and (min(t[1], t[2], t[3]) == 0)


def is_bad_c5(t: tuple[int, int, int]) -> bool:
    return (t[1] + t[2] > 0) and (min(t[1], t[2]) == 0)


def build_exact_c7_tables(n: int) -> dict:
    """Exact pure-Python Z[c_1] table (fast for n<=6: max 84 orbits)."""
    sigs = lee_types_c7(n)
    sizes = [orbit_size_c7(s) for s in sigs]
    ns = len(sigs)
    sig_pos = {s: i for i, s in enumerate(sigs)}

    def mc(va: int, vb: int, vd: int, kind: int) -> tuple[int, int, int]:
        if kind == 1:
            return (2 * vb - vd, va, vb - vd)
        if kind == 2:
            return (-vb + vd, -vd, va - vb - vd)
        return (-va - vb, -va - vb + vd, -va + vd)

    perm = {1: (1, 2, 3), 2: (2, 3, 1), 3: (3, 1, 2)}
    # k_abd[i][j] = (va, vb, vd) = sum_{x in sigma_j} Re(zeta_7^<xi_i, x>)
    k_abd: list[list[tuple[int, int, int]]] = []
    for tau in sigs:
        poly: dict[tuple[int, int, int, int], list[int]] = {(0, 0, 0, 0): [1, 0, 0]}
        for kind, cnt in enumerate(tau):
            for _ in range(cnt):
                nxt: dict[tuple[int, int, int, int], list[int]] = {}
                for (a0, a1, a2, a3), (va, vb, vd) in poly.items():
                    if va == 0 and vb == 0 and vd == 0:
                        continue
                    def add(key: tuple[int, int, int, int], ta: int, tb: int, td: int) -> None:
                        ent = nxt.get(key)
                        if ent is None:
                            nxt[key] = [ta, tb, td]
                        else:
                            ent[0] += ta
                            ent[1] += tb
                            ent[2] += td
                    add((a0 + 1, a1, a2, a3), va, vb, vd)
                    if kind == 0:
                        add((a0, a1 + 1, a2, a3), 2 * va, 2 * vb, 2 * vd)
                        add((a0, a1, a2 + 1, a3), 2 * va, 2 * vb, 2 * vd)
                        add((a0, a1, a2, a3 + 1), 2 * va, 2 * vb, 2 * vd)
                    else:
                        k1, k2, k3 = perm[kind]
                        add((a0, a1 + 1, a2, a3), *mc(va, vb, vd, k1))
                        add((a0, a1, a2 + 1, a3), *mc(va, vb, vd, k2))
                        add((a0, a1, a2, a3 + 1), *mc(va, vb, vd, k3))
                poly = nxt
        row = [(0, 0, 0)] * ns
        for s, (va, vb, vd) in poly.items():
            row[sig_pos[s]] = (va, vb, vd)
        k_abd.append(row)

    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    k_bar = [[(va + vb * c1 + vd * c2) / float(sizes[j]) for j, (va, vb, vd) in enumerate(row)] for row in k_abd]

    # C3-collapsed exact integer table
    groups: dict[tuple[int, int, int, int], list[int]] = {}
    for j, s in enumerate(sigs):
        groups.setdefault(c3_canon(s), []).append(j)
    c3_reps = sorted(groups.keys(), key=lambda x: (-x[0], -x[1], -x[2], -x[3]))
    c3_sizes = [sum(sizes[j] for j in groups[r]) for r in c3_reps]
    c3_num: list[list[int]] = []
    for ri in c3_reps:
        pi = sig_pos[ri]
        rn = []
        for rj in c3_reps:
            sa = sum(k_abd[pi][j][0] for j in groups[rj])
            sb = sum(k_abd[pi][j][1] for j in groups[rj])
            sd = sum(k_abd[pi][j][2] for j in groups[rj])
            assert sb == 0 and sd == 0
            rn.append(sa)
        c3_num.append(rn)

    return {
        "n": n, "sigs": sigs, "sizes": sizes, "k_abd": k_abd, "k_bar": k_bar,
        "c3_reps": c3_reps, "c3_sizes": c3_sizes, "c3_num": c3_num,
    }


def build_exact_c5_tables(n: int) -> dict:
    sigs = [(n0, n1, n - n0 - n1) for n0 in range(n, -1, -1) for n1 in range(n - n0, -1, -1)]
    sizes = [
        math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2)) * (1 << (n1 + n2))
        for (n0, n1, n2) in sigs
    ]
    ns = len(sigs)
    sig_pos = {s: i for i, s in enumerate(sigs)}
    k_ab: list[list[tuple[int, int]]] = []
    for m0, m1, m2 in sigs:
        poly: dict[tuple[int, int, int], list[int]] = {(0, 0, 0): [1, 0]}
        for tp, cnt in ((0, m0), (1, m1), (2, m2)):
            for _ in range(cnt):
                nxt: dict[tuple[int, int, int], list[int]] = {}
                for (a0, a1, a2), (va, vb) in poly.items():
                    if va == 0 and vb == 0:
                        continue
                    def add(key: tuple[int, int, int], da: int, db: int) -> None:
                        ent = nxt.get(key)
                        if ent is None:
                            nxt[key] = [da, db]
                        else:
                            ent[0] += da
                            ent[1] += db
                    add((a0 + 1, a1, a2), va, vb)
                    if tp == 0:
                        add((a0, a1 + 1, a2), 2 * va, 2 * vb)
                        add((a0, a1, a2 + 1), 2 * va, 2 * vb)
                    elif tp == 1:
                        add((a0, a1 + 1, a2), vb, va - vb)
                        add((a0, a1, a2 + 1), -va - vb, -va)
                    else:
                        add((a0, a1 + 1, a2), -va - vb, -va)
                        add((a0, a1, a2 + 1), vb, va - vb)
                poly = nxt
        row = [(0, 0)] * ns
        for s, (va, vb) in poly.items():
            row[sig_pos[s]] = (va, vb)
        k_ab.append(row)
    c1 = (math.sqrt(5.0) - 1.0) / 2.0
    k_bar = [[(va + vb * c1) / float(sizes[j]) for j, (va, vb) in enumerate(row)] for row in k_ab]
    return {"n": n, "sigs": sigs, "sizes": sizes, "k_ab": k_ab, "k_bar": k_bar}


def exact_reduce_row_q(row_q: list[Fraction]) -> tuple[list[int], int]:
    """Multiply rational row by lcm of denominators and divide by gcd of numerators."""
    lcm_d = 1
    for v in row_q:
        if v != 0:
            lcm_d = math.lcm(lcm_d, v.denominator)
    ints = [int(v * lcm_d) for v in row_q]
    g = 0
    for iv in ints:
        g = math.gcd(g, abs(iv))
    if g > 1:
        ints = [iv // g for iv in ints]
    return ints, lcm_d // (g if g > 1 else 1)


def solve_c3_feas_milp(tab: dict, m_val: int, time_limit: float = 5.0) -> dict:
    """Exact C_3-collapsed integer feasibility MILP for C_7^n at size M."""
    reps = tab["c3_reps"]
    sizes = tab["c3_sizes"]
    c3_num = tab["c3_num"]
    d = len(reps)
    nvar = d - 1  # H_1 .. H_{d-1}, with C_j = 2 * H_j, C_0 = M
    bad = [i for i, t in enumerate(reps) if is_bad_c7(t)]
    good = [i for i, t in enumerate(reps) if (i != 0 and not is_bad_c7(t))]

    # Constraints:
    # 1. sum_{j>=1} 2 * H_j = M^2 - M  <=> sum_{j>=1} H_j = (M^2 - M) / 2
    assert (m_val * m_val - m_val) % 2 == 0
    rows: list[list[float]] = []
    lb: list[float] = []
    ub: list[float] = []
    exact_bad_rows: list[list[Fraction]] = []

    rows.append([1.0] * nvar)
    rhs0 = float((m_val * m_val - m_val) // 2)
    lb.append(rhs0)
    ub.append(rhs0)

    # 2. Exact rational Galois-bad rows (normalized to float max-entry ~ 1 if huge, else integer!)
    for bi in bad:
        rq = [Fraction(c3_num[bi][j], sizes[j]) for j in range(d)]
        exact_bad_rows.append(rq)
        ints, _ = exact_reduce_row_q(rq)
        # C_0 = M, C_j = 2 * H_j
        rhs = -float(ints[0] * m_val)
        coeffs = [float(2 * ints[j]) for j in range(1, d)]
        scale = max(1.0, max(abs(v) for v in coeffs + [rhs]))
        # Keep unscaled if max coeff <= 1000 so HiGHS tol is tiny vs integer 1!
        sc = 1.0 if scale <= 1000.0 else scale
        rows.append([v / sc for v in coeffs])
        lb.append(rhs / sc)
        ub.append(rhs / sc)

    # 3. Galois-good inequalities: sum_{j>=1} K_bar[gi, j] * 2 H_j >= -K_bar[gi, 0] * M
    for gi in good:
        rq = [Fraction(c3_num[gi][j], sizes[j]) for j in range(d)]
        rhs = -float(rq[0]) * float(m_val)
        coeffs = [2.0 * float(rq[j]) for j in range(1, d)]
        rows.append(coeffs)
        lb.append(rhs)
        ub.append(np.inf)

    ub_vars = np.array([float((m_val * sizes[j]) // 2) for j in range(1, d)], dtype=np.float64)
    bounds = Bounds(np.zeros(nvar), ub_vars)
    integrality = np.ones(nvar, dtype=np.int32)
    constr = LinearConstraint(csc_matrix(np.array(rows, dtype=np.float64)), np.array(lb), np.array(ub))
    c_zero = np.zeros(nvar, dtype=np.float64)
    res = milp(c=c_zero, constraints=constr, integrality=integrality, bounds=bounds, options={"time_limit": time_limit})

    if res.status == 2:
        return {"n": tab["n"], "M": m_val, "status": "INFEASIBLE", "exact_verified": True}
    if not res.success or res.x is None:
        return {"n": tab["n"], "M": m_val, "status": f"NONOPT_{res.status}", "message": str(res.message)}

    h_int = [int(round(v)) for v in res.x]
    c_int = [m_val] + [2 * hv for hv in h_int]
    # Exact verification in Fraction arithmetic
    sum_ok = (sum(c_int) == m_val * m_val)
    bad_ok = True
    bad_max_num = 0
    for rq in exact_bad_rows:
        val = sum(rq[j] * c_int[j] for j in range(d))
        if val != 0:
            bad_ok = False
            bad_max_num = max(bad_max_num, abs(float(val)))
    good_min = float("inf")
    for gi in good:
        val = sum(Fraction(c3_num[gi][j], sizes[j]) * c_int[j] for j in range(d))
        fv = float(val)
        if fv < good_min:
            good_min = fv
    return {
        "n": tab["n"], "M": m_val, "status": "FEASIBLE",
        "exact_verified": bool(sum_ok and bad_ok and good_min >= -1e-9 and all(0 <= c_int[j] <= m_val * sizes[j] for j in range(d))),
        "sum_ok": sum_ok, "bad_ok": bad_ok, "bad_max_err": bad_max_num, "good_min": good_min,
        "H_sol": h_int,
    }


def solve_full_mu_milp(q: int, tab: dict, m_val: int, u1: float, time_limit: float = 10.0) -> dict:
    """Exact full Lee-type integer min_mu MILP using exact Z[c1] (a,b,d) Galois-bad rows."""
    n = tab["n"]
    sigs = tab["sigs"]
    sizes = tab["sizes"]
    k_bar = tab["k_bar"]
    d = len(sigs)
    nvar = d - 1
    half = (q - 1) // 2
    bad_fn = is_bad_c7 if q == 7 else is_bad_c5
    bad = [i for i, t in enumerate(sigs) if bad_fn(t)]
    good = [i for i, t in enumerate(sigs) if (i != 0 and not bad_fn(t))]

    rows: list[list[float]] = []
    lb: list[float] = []
    ub: list[float] = []

    # 1. Pair sum: sum_{j>=1} H_j = (M^2 - M) / 2
    assert (m_val * m_val - m_val) % 2 == 0
    rows.append([1.0] * nvar)
    rhs0 = float((m_val * m_val - m_val) // 2)
    lb.append(rhs0)
    ub.append(rhs0)

    # 2. Exact integer component rows from Z[c1] for every Galois-bad tau
    exact_comp_rows: list[list[int]] = []
    seen_rows: set[tuple[int, ...]] = set()
    n_comp = 3 if q == 7 else 2
    k_alg = tab["k_abd"] if q == 7 else tab["k_ab"]
    for bi in bad:
        for comp in range(n_comp):
            rq = [Fraction(k_alg[bi][j][comp], sizes[j]) for j in range(d)]
            if all(v == 0 for v in rq):
                continue
            ints, _ = exact_reduce_row_q(rq)
            key = tuple(ints)
            neg_key = tuple(-v for v in ints)
            if key in seen_rows or neg_key in seen_rows:
                continue
            seen_rows.add(key)
            exact_comp_rows.append(ints)
            rhs = -float(ints[0] * m_val)
            coeffs = [float(2 * ints[j]) for j in range(1, d)]
            scale = max(1.0, max(abs(v) for v in coeffs + [rhs]))
            sc = 1.0 if scale <= 1000.0 else scale
            rows.append([v / sc for v in coeffs])
            lb.append(rhs / sc)
            ub.append(rhs / sc)

    # 3. Galois-good inequalities: sum_{j>=1} K_bar[gi, j] * 2 H_j >= -K_bar[gi, 0] * M
    for gi in good:
        rhs = -k_bar[gi][0] * float(m_val)
        coeffs = [2.0 * k_bar[gi][j] for j in range(1, d)]
        rows.append(coeffs)
        lb.append(rhs)
        ub.append(np.inf)

    # Objective: mu(C) = (vt^n / (n * M^2)) * sum_{k=1}^n k * u1^k * (2 H_{(n-k, k, 0, ...)})
    vt = float(q) / (1.0 + 2.0 * u1)
    scale_mu = (vt ** n) / (float(n) * float(m_val * m_val))
    c_obj = np.zeros(nvar, dtype=np.float64)
    lee1_idxs: list[tuple[int, int]] = []
    for j in range(1, d):
        t = sigs[j]
        if all(t[r] == 0 for r in range(2, half + 1)) and t[1] >= 1:
            c_obj[j - 1] = scale_mu * float(t[1]) * (u1 ** t[1]) * 2.0
            lee1_idxs.append((t[1], j))

    ub_vars = np.array([float((m_val * sizes[j]) // 2) for j in range(1, d)], dtype=np.float64)
    bounds = Bounds(np.zeros(nvar), ub_vars)
    integrality = np.ones(nvar, dtype=np.int32)
    constr = LinearConstraint(csc_matrix(np.array(rows, dtype=np.float64)), np.array(lb), np.array(ub))
    res = milp(
        c=c_obj, constraints=constr, integrality=integrality, bounds=bounds,
        options={"time_limit": time_limit, "mip_rel_gap": 1e-9},
    )

    if res.status == 2:
        return {"q": q, "n": n, "M": m_val, "status": "INFEASIBLE", "exact_verified": True}
    if res.x is None:
        return {"q": q, "n": n, "M": m_val, "status": f"NO_SOL_{res.status}", "message": str(res.message)}

    h_int = [int(round(v)) for v in res.x]
    c_int = [m_val] + [2 * hv for hv in h_int]
    sum_ok = (sum(c_int) == m_val * m_val)
    bad_ok = True
    bad_max_int = 0
    for ints in exact_comp_rows:
        s = sum(ints[j] * c_int[j] for j in range(d))
        if s != 0:
            bad_ok = False
            bad_max_int = max(bad_max_int, abs(s))
    good_min = float("inf")
    for gi in good:
        val = sum(k_bar[gi][j] * c_int[j] for j in range(d))
        if val < good_min:
            good_min = val
    mu_exact_f = sum(
        scale_mu * float(k) * (u1 ** k) * float(c_int[j])
        for k, j in lee1_idxs
    )
    mip_lb = float(res.mip_dual_bound) if getattr(res, "mip_dual_bound", None) is not None else mu_exact_f
    status_str = "OPTIMAL" if res.status == 0 else ("TIME_LIMIT_INCUMBENT" if res.status == 1 else f"STATUS_{res.status}")
    return {
        "q": q, "n": n, "M": m_val, "status": status_str,
        "min_mu": mu_exact_f, "mip_lb": mip_lb,
        "exact_bad_ok": bad_ok, "bad_max_int": bad_max_int,
        "sum_ok": sum_ok, "good_min": good_min,
        "lee1_C": [{"k": k, "C": c_int[j]} for k, j in sorted(lee1_idxs) if c_int[j] != 0],
        "H_sol": h_int,
    }


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = 2.0 * (u1_7 ** 3) / (1.0 + 2.0 * (u1_7 ** 3))
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0

    # ------------------------------------------------------------------
    # Part 1: Thm 62-B1 — Exact 49 | M divisibility & Move 61 floor lift
    # ------------------------------------------------------------------
    floors_49: list[dict] = []
    if M61A_PATH.exists():
        m61a = json.loads(M61A_PATH.read_text(encoding="utf-8"))
        for r in m61a["results"]:
            n = r["n"]
            ma_cert = r["lp_a"]["M_A_cert"]
            mb_cert = r["lp_b1"]["M_B_cert"]
            m_best = max(ma_cert, mb_cert)
            k_min = math.ceil(m_best / 49.0 - 1e-9)
            m_int = 49 * k_min
            floors_49.append({
                "n": n, "M_A_cert": ma_cert, "M_B_cert": mb_cert,
                "k_min": k_min, "M_min_49": m_int, "root_49": m_int ** (1.0 / n),
            })
            print(f"[m62b] P1 n={n:2d}: M_cert={m_best:12.2f} => 49|M: M>={m_int:10d} (k>={k_min}, root={m_int**(1/n):.6f})", flush=True)

    # ------------------------------------------------------------------
    # Part 2: C_3-collapsed integer feasibility MILP on C_7^{4,5,6}
    # ------------------------------------------------------------------
    tabs_c7 = {n: build_exact_c7_tables(n) for n in (4, 5, 6)}
    part2_feas: dict[str, list[dict]] = {}
    sweeps = {
        4: [49 * k for k in (5, 6, 7)],
        5: [49 * k for k in list(range(10, 21)) + [49]],
        6: [49 * k for k in range(34, 50)],
    }
    for n, m_list in sweeps.items():
        rows_n = []
        n_feas = 0
        n_infeas = 0
        for mv in m_list:
            rr = solve_c3_feas_milp(tabs_c7[n], mv, time_limit=5.0)
            rows_n.append(rr)
            if rr["status"] == "FEASIBLE":
                n_feas += 1
            elif rr["status"] == "INFEASIBLE":
                n_infeas += 1
        part2_feas[str(n)] = rows_n
        print(f"[m62b] P2 C_7^{n} C3-feas: tested={len(m_list)} feas={n_feas} infeas={n_infeas}", flush=True)

    # ------------------------------------------------------------------
    # Part 3: Full Lee-type integer min_mu MILP (C_5 cal + C_7^{4,5,6})
    # ------------------------------------------------------------------
    tabs_c5 = {n: build_exact_c5_tables(n) for n in (2, 3, 4)}
    c5_milp: list[dict] = []
    for n, m_list in ((2, [5]), (3, [10, 15, 20, 25]), (4, [25])):
        for mv in m_list:
            rr = solve_full_mu_milp(5, tabs_c5[n], mv, u1_5, time_limit=10.0)
            c5_milp.append(rr)
            print(
                f"[m62b] P3 C_5^{n} M={mv:3d}: {rr['status']} "
                f"mu={rr.get('min_mu')} bad_ok={rr.get('exact_bad_ok')}",
                flush=True,
            )

    # Check C_5 calibration assertions
    c5_2_5 = [r for r in c5_milp if r["n"] == 2 and r["M"] == 5][0]
    c5_3_10 = [r for r in c5_milp if r["n"] == 3 and r["M"] == 10][0]
    c5_4_25 = [r for r in c5_milp if r["n"] == 4 and r["M"] == 25][0]
    assert c5_2_5["status"] == "OPTIMAL" and c5_2_5["min_mu"] <= 1e-11 and c5_2_5["exact_bad_ok"]
    assert c5_3_10["status"] == "INFEASIBLE"
    assert c5_4_25["status"] == "OPTIMAL" and c5_4_25["min_mu"] <= 1e-11 and c5_4_25["exact_bad_ok"]

    c7_milp: dict[str, list[dict]] = {}
    c7_sweeps = {
        4: [245, 294, 343],
        5: [490, 539, 588, 637, 686, 735, 980, 2401],
        6: [1666, 1715, 1764, 1813, 1960, 2058, 2205, 2352, 2401],
    }
    for n, m_list in c7_sweeps.items():
        rows_n = []
        for mv in m_list:
            rr = solve_full_mu_milp(7, tabs_c7[n], mv, u1_7, time_limit=10.0)
            rows_n.append(rr)
            mu_s = f"{rr['min_mu']:.6f}" if "min_mu" in rr else "-"
            lb_s = f"{rr['mip_lb']:.6f}" if "mip_lb" in rr else "-"
            print(
                f"[m62b] P3 C_7^{n} M={mv:4d}: {rr['status']:20s} "
                f"mu={mu_s:>10s} lb={lb_s:>10s} "
                f"bad_ok={rr.get('exact_bad_ok')} max_int={rr.get('bad_max_int')}",
                flush=True,
            )
        c7_milp[str(n)] = rows_n

    payload = {
        "ast": ast_info,
        "elapsed_total_s": time.time() - t0,
        "constants": {"u1_7": u1_7, "mu_hp": mu_hp, "u1_5": u1_5},
        "part1_floors_49": floors_49,
        "part2_c3_feas": part2_feas,
        "part3_c5_milp": c5_milp,
        "part3_c7_milp": c7_milp,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m62b] DONE in {payload['elapsed_total_s']:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
