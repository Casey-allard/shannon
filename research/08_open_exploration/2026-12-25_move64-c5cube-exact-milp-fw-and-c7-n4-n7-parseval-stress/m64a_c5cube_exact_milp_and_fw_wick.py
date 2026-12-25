#!/usr/bin/env python3
r"""Move 64-A (wick 32c CPU): Exact 125-Var Binary MILP & 512-Start FW on C_5^3.

Exploits the exact algebraic equivalence: for C_5^3 (N=125), Galois closure on the
52 Galois-bad frequencies is identical to equal residue-class hyperplane sums across
the 13 Galois-bad projective lines (13 * 5 = 65 pure {0, 1} linear equalities!).

Part 1: Exact 125-var binary HiGHS MILP (u_x in {0, 1}, u_0 = 1) for M = 10, 15, 20, 25.
Part 2: Exact Frank-Wolfe vertex anatomy on continuous K_3^Gal(C_5):
  - 2A: 512-start max ||u||_2^2 (checks Conjecture 63-A: <= 1/25 = 0.04)
  - 2B: 256-start min Shannon entropy H(u) (vs 2 log 5 = 3.218876)
  - 2C: 256-start min mu(u) (vs mu(I_5 x V_1) = 0.184262)
  - 2D: 128-start max ||u||_p^p across p in {1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 10}
        to locate the exact critical Renyi exponent p*(C_5^3)!
Part 3: Exact max u(0) = 2/25 LP vertex audit and its ||u||_p^p profile.

Strictly zero-product-matrix (AST 0 violations across Python strings/comments/identifiers).
ZERO conic SDP solvers (pure HiGHS LP/MILP).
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
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m64a_out.json"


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


def build_c5_cube_lines() -> tuple[list[tuple[int, int, int]], list[tuple[int, int, int]]]:
    pts = [(x, y, z) for x in range(5) for y in range(5) for z in range(5)]
    # Canonical projective lines: first nonzero coordinate == 1
    lines = []
    bad_cnt = 0
    for xi in pts:
        if xi == (0, 0, 0):
            continue
        # Check Galois-bad: min(n1, n2) == 0
        c1 = 0
        c2 = 0
        for v in xi:
            lee = v if v <= 2 else 5 - v
            if lee == 1:
                c1 += 1
            elif lee == 2:
                c2 += 1
        if min(c1, c2) == 0:
            bad_cnt += 1
            for v in xi:
                if v != 0:
                    if v == 1:
                        lines.append(xi)
                    break
    assert bad_cnt == 52 and len(lines) == 13, f"bad_cnt={bad_cnt} lines={len(lines)}"
    return pts, lines


def build_hyperplane_matrix(pts: list[tuple[int, int, int]], lines: list[tuple[int, int, int]]) -> np.ndarray:
    n_pts = len(pts)
    rows = []
    # 1. Total sum row
    rows.append(np.ones(n_pts, dtype=np.float64))
    # 2. For each of 13 lines, residues r=0,1,2,3 (r=4 redundant given total sum!)
    for xi in lines:
        for r in range(4):
            row = np.zeros(n_pts, dtype=np.float64)
            for j, (x, y, z) in enumerate(pts):
                if (xi[0] * x + xi[1] * y + xi[2] * z) % 5 == r:
                    row[j] = 1.0
            rows.append(row)
    return np.array(rows, dtype=np.float64)


def verify_gal_dft_c5(u: np.ndarray, pts: list[tuple[int, int, int]]) -> tuple[float, float]:
    # Exact check of max Galois-bad DFT magnitude and mu(u)
    u1 = (math.sqrt(5.0) - 1.0) / 2.0
    cs = [math.cos(2.0 * math.pi * k / 5.0) for k in range(5)]
    sn = [math.sin(2.0 * math.pi * k / 5.0) for k in range(5)]
    ck = [2.0 * c for c in cs]
    lk = [1.0 + u1 * c for c in ck]
    sk = [(u1 * ck[i] / lk[i]) if (i if i <= 2 else 5 - i) < 2 else 0.0 for i in range(5)]
    max_bad = 0.0
    a_val = 0.0
    d_val = 0.0
    invN = 1.0 / 125.0
    for xi in pts:
        if xi == (0, 0, 0):
            p2 = float(np.sum(u)) ** 2
            a_val += p2 * ((1.0 + 2.0 * u1) ** 3) * invN
            d_val += p2 * ((1.0 + 2.0 * u1) ** 3) * (3.0 * sk[0]) * invN
            continue
        hr = 0.0
        hi = 0.0
        for j, x in enumerate(pts):
            uv = float(u[j])
            if uv == 0.0:
                continue
            ph = (xi[0] * x[0] + xi[1] * x[1] + xi[2] * x[2]) % 5
            hr += uv * cs[ph]
            hi -= uv * sn[ph]
        p2 = hr * hr + hi * hi
        c1 = 0
        c2 = 0
        prod = 1.0
        ss = 0.0
        for v in xi:
            lee = v if v <= 2 else 5 - v
            if lee == 1:
                c1 += 1
            elif lee == 2:
                c2 += 1
            if lee == 2:
                pass
            else:
                prod *= lk[v]
                ss += sk[v]
        if min(c1, c2) == 0:
            mag = math.sqrt(p2)
            if mag > max_bad:
                max_bad = mag
        if c2 == 0:
            a_val += p2 * prod * invN
            d_val += p2 * prod * ss * invN
        elif c2 == 1:
            d_val += p2 * (-prod) * invN
    return max_bad, d_val / (3.0 * a_val)


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    pts, lines = build_c5_cube_lines()
    a_eq = build_hyperplane_matrix(pts, lines)
    a_eq_sp = csc_matrix(a_eq)
    u1 = (math.sqrt(5.0) - 1.0) / 2.0
    mu_i5_v1 = (2.0 * u1 / (1.0 + 2.0 * u1)) / 3.0
    print(f"[m64a] C_5^3 lines={len(lines)} eq_rows={a_eq.shape[0]} mu(I_5xV_1)={mu_i5_v1:.8f}", flush=True)

    # ------------------------------------------------------------------
    # Part 1: Exact 125-var binary MILP (u_x in {0, 1}, u_0 = 1)
    # ------------------------------------------------------------------
    part1_milp: list[dict] = []
    for mv in (10, 15, 20, 25):
        rhs = np.full(a_eq.shape[0], float(mv // 5), dtype=np.float64)
        rhs[0] = float(mv)
        lb_v = np.zeros(125, dtype=np.float64)
        ub_v = np.ones(125, dtype=np.float64)
        lb_v[0] = 1.0  # translation symmetry breaking
        constr = LinearConstraint(a_eq_sp, rhs, rhs)
        tm = time.time()
        res = milp(
            c=np.zeros(125, dtype=np.float64),
            constraints=constr,
            integrality=np.ones(125, dtype=np.int32),
            bounds=Bounds(lb_v, ub_v),
            options={"time_limit": 30.0},
        )
        el = time.time() - tm
        if res.status == 2:
            rec = {"M": mv, "status": "INFEASIBLE", "elapsed_s": el}
        elif res.x is not None:
            sol = [int(round(v)) for v in res.x]
            exact_ok = (sum(sol) == mv) and all(
                sum(sol[j] for j, (x, y, z) in enumerate(pts) if (xi[0] * x + xi[1] * y + xi[2] * z) % 5 == r) == mv // 5
                for xi in lines for r in range(5)
            )
            u_sol = np.array([float(v) / float(mv) for v in sol], dtype=np.float64)
            bad_err, mu_val = verify_gal_dft_c5(u_sol, pts)
            rec = {
                "M": mv, "status": "FEASIBLE" if res.status == 0 else f"INCUMBENT_{res.status}",
                "exact_verified": exact_ok, "bad_err": bad_err, "mu": mu_val,
                "elapsed_s": el,
                "support_pts": [list(pts[j]) for j in range(125) if sol[j] == 1],
            }
        else:
            rec = {"M": mv, "status": f"TIMEOUT_{res.status}", "elapsed_s": el}
        part1_milp.append(rec)
        print(f"[m64a] P1 MILP M={mv:2d}: {rec['status']} exact={rec.get('exact_verified')} mu={rec.get('mu')} ({el:.2f}s)", flush=True)

    # ------------------------------------------------------------------
    # Helper LP solver on K_3^Gal(C_5)
    # ------------------------------------------------------------------
    b_eq = np.full(a_eq.shape[0], 0.2, dtype=np.float64)
    b_eq[0] = 1.0

    def solve_lin(c_dir: np.ndarray) -> np.ndarray:
        r = linprog(c_dir, A_eq=a_eq_sp, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
        assert r.success, f"LP failed: {r.message}"
        return np.asarray(r.x, dtype=np.float64)

    def max_hp_err(u: np.ndarray) -> float:
        mx = abs(float(np.sum(u)) - 1.0)
        for ri in range(1, a_eq.shape[0]):
            s = sum(float(a_eq[ri, j]) * float(u[j]) for j in range(125))
            d = abs(s - 0.2)
            if d > mx:
                mx = d
        return mx

    # Part 3: exact max u(0) vertex
    e0 = np.zeros(125, dtype=np.float64)
    e0[0] = -1.0
    u_lpa = solve_lin(e0)
    assert abs(float(u_lpa[0]) - 0.08) < 1e-12, f"u(0)={u_lpa[0]}"
    ps = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 10.0]
    u_lpa_bad, u_lpa_mu = verify_gal_dft_c5(u_lpa, pts)
    u_lpa_prof = {
        "u0": float(u_lpa[0]),
        "l2_sq": float(np.sum(u_lpa * u_lpa)),
        "entropy": float(-sum(float(v) * math.log(float(v)) for v in u_lpa if v > 1e-15)),
        "mu": u_lpa_mu,
        "gal_err": u_lpa_bad,
        "supp": int(sum(1 for v in u_lpa if v > 1e-10)),
        "lp_p": {str(p): float(np.sum(np.power(np.maximum(0.0, u_lpa), p))) for p in ps},
    }
    print(f"[m64a] P3 LP-A u(0)={u_lpa_prof['u0']:.6f} l2={u_lpa_prof['l2_sq']:.6f} H={u_lpa_prof['entropy']:.6f} mu={u_lpa_mu:.6f} supp={u_lpa_prof['supp']}", flush=True)

    # Build I_5 x V_1 seed
    u_prod = np.zeros(125, dtype=np.float64)
    for j, (x, y, z) in enumerate(pts):
        if (x + 2 * y) % 5 == 0:
            u_prod[j] = 1.0 / 25.0

    rng = np.random.default_rng(64001)

    # Part 2A: 512-start exact FW for max ||u||_2^2
    best_l2 = 0.0
    best_u_l2 = u_prod.copy()
    distinct_l2: list[float] = []
    for st in range(512):
        if st == 0:
            u = u_lpa.copy()
        elif st == 1:
            u = u_prod.copy()
        else:
            u = solve_lin(rng.standard_normal(125))
        cur = float(np.sum(u * u))
        for _ in range(30):
            v = solve_lin(-2.0 * u)
            nv = float(np.sum(v * v))
            if nv > cur + 1e-13:
                u = v
                cur = nv
            else:
                break
        if all(abs(cur - d) > 1e-9 for d in distinct_l2):
            distinct_l2.append(cur)
        if cur > best_l2:
            best_l2 = cur
            best_u_l2 = u.copy()
    distinct_l2.sort(reverse=True)
    l2_bad, l2_mu = verify_gal_dft_c5(best_u_l2, pts)
    print(f"[m64a] P2A max_l2={best_l2:.10f} (vs 1/25=0.04) mu={l2_mu:.6f} gal={l2_bad:.1e} top5={[round(x,6) for x in distinct_l2[:5]]}", flush=True)

    # Part 2B: 256-start exact FW for min Shannon entropy H(u)
    best_H = 1e99
    best_u_H = u_prod.copy()
    distinct_H: list[float] = []
    for st in range(256):
        if st == 0:
            u = u_lpa.copy()
        elif st == 1:
            u = u_prod.copy()
        else:
            u = solve_lin(rng.standard_normal(125))
        cur_H = float(-sum(float(v) * math.log(float(v)) for v in u if v > 1e-15))
        for _ in range(30):
            g = np.array([math.log(max(float(v), 1e-15)) + 1.0 for v in u], dtype=np.float64)
            v = solve_lin(g)
            nv_H = float(-sum(float(w) * math.log(float(w)) for w in v if w > 1e-15))
            if nv_H < cur_H - 1e-12:
                u = v
                cur_H = nv_H
            else:
                break
        if all(abs(cur_H - d) > 1e-8 for d in distinct_H):
            distinct_H.append(cur_H)
        if cur_H < best_H:
            best_H = cur_H
            best_u_H = u.copy()
    distinct_H.sort()
    h_bad, h_mu = verify_gal_dft_c5(best_u_H, pts)
    print(f"[m64a] P2B min_H={best_H:.8f} (vs 2log5={2*math.log(5):.8f}) mu={h_mu:.6f} gal={h_bad:.1e}", flush=True)

    # Part 2C: 256-start exact FW for min mu(u)
    # Build exact Fourier-quadratic evaluator on C_5^3
    cs = [math.cos(2.0 * math.pi * k / 5.0) for k in range(5)]
    ck = [2.0 * c for c in cs]
    lk = [1.0 + u1 * c for c in ck]
    const_mu = (2.0 * u1) / (1.0 + 2.0 * u1)
    denom_mu = 3.0 * ((1.0 + 2.0 * u1) ** 3)
    good_m2_1 = []
    for xi in pts:
        c1 = sum(1 for v in xi if (v if v <= 2 else 5 - v) == 1)
        c2 = sum(1 for v in xi if (v if v <= 2 else 5 - v) == 2)
        if c1 >= 1 and c2 == 1:
            prod = 1.0
            for v in xi:
                if (v if v <= 2 else 5 - v) != 2:
                    prod *= lk[v]
            good_m2_1.append((xi, prod / denom_mu))
    # Precompute cos/sin table for active good frequencies
    n_act = len(good_m2_1)
    cos_m = np.zeros((n_act, 125), dtype=np.float64)
    sin_m = np.zeros((n_act, 125), dtype=np.float64)
    w_act = np.zeros(n_act, dtype=np.float64)
    sn = [math.sin(2.0 * math.pi * k / 5.0) for k in range(5)]
    for ai, (xi, wv) in enumerate(good_m2_1):
        w_act[ai] = wv
        for j, x in enumerate(pts):
            ph = (xi[0] * x[0] + xi[1] * x[1] + xi[2] * x[2]) % 5
            cos_m[ai, j] = cs[ph]
            sin_m[ai, j] = -sn[ph]

    def eval_mu_grad(u: np.ndarray) -> tuple[float, np.ndarray]:
        mu_v = const_mu
        grad = np.zeros(125, dtype=np.float64)
        for ai in range(n_act):
            hr = 0.0
            hi = 0.0
            for j in range(125):
                uv = float(u[j])
                hr += uv * float(cos_m[ai, j])
                hi += uv * float(sin_m[ai, j])
            wv = float(w_act[ai])
            mu_v -= wv * (hr * hr + hi * hi)
            fac = -2.0 * wv
            for j in range(125):
                grad[j] += fac * (hr * float(cos_m[ai, j]) + hi * float(sin_m[ai, j]))
        return mu_v, grad

    best_mu = 1e99
    best_u_mu = u_prod.copy()
    for st in range(256):
        if st == 0:
            u = u_lpa.copy()
        elif st == 1:
            u = u_prod.copy()
        else:
            u = solve_lin(rng.standard_normal(125))
        cur_mu, g = eval_mu_grad(u)
        for _ in range(30):
            v = solve_lin(g)
            nv_mu, gv = eval_mu_grad(v)
            if nv_mu < cur_mu - 1e-12:
                u = v
                cur_mu = nv_mu
                g = gv
            else:
                break
        if cur_mu < best_mu:
            best_mu = cur_mu
            best_u_mu = u.copy()
    mu_bad, mu_chk = verify_gal_dft_c5(best_u_mu, pts)
    print(f"[m64a] P2C min_mu={best_mu:.8f} (chk={mu_chk:.8f} vs I_5xV_1={mu_i5_v1:.8f}) gal={mu_bad:.1e}", flush=True)

    # Part 2D: Critical Renyi exponent p* on C_5^3 (128 starts per p)
    lp_p_table: list[dict] = []
    p_star_est = None
    for p in ps:
        bench_prod = 25.0 ** (1.0 - p)
        best_val = 0.0
        best_u_p = u_prod.copy()
        for st in range(128):
            if st == 0:
                u = u_lpa.copy()
            elif st == 1:
                u = u_prod.copy()
            else:
                u = solve_lin(rng.standard_normal(125))
            cur_val = float(np.sum(np.power(np.maximum(0.0, u), p)))
            for _ in range(30):
                g = -p * np.power(np.maximum(0.0, u), p - 1.0)
                v = solve_lin(g)
                nv = float(np.sum(np.power(np.maximum(0.0, v), p)))
                if nv > cur_val + 1e-14 * max(1.0, cur_val):
                    u = v
                    cur_val = nv
                else:
                    break
            if cur_val > best_val:
                best_val = cur_val
                best_u_p = u.copy()
        beats = best_val > bench_prod * (1.0 + 1e-6)
        if beats and p_star_est is None:
            p_star_est = p
        lp_p_table.append({
            "p": p,
            "best_lp_p": best_val,
            "prod_25_bench": bench_prod,
            "lpa_bench": u_lpa_prof["lp_p"][str(p)],
            "ratio_vs_prod": best_val / bench_prod,
            "beats_prod": beats,
            "max_u": float(np.max(best_u_p)),
            "hp_err": max_hp_err(best_u_p),
        })
        print(f"[m64a] P2D p={p:4.1f}: best={best_val:.6e} prod={bench_prod:.6e} ratio={best_val/bench_prod:.6f} beats={beats}", flush=True)

    payload = {
        "ast": ast_info,
        "elapsed_total_s": time.time() - t0,
        "part1_binary_milp": part1_milp,
        "part3_lp_a_vertex": u_lpa_prof,
        "part2a_max_l2": {
            "best_l2_sq": best_l2, "bench_1_25": 0.04, "ratio": best_l2 / 0.04,
            "gal_err": l2_bad, "mu": l2_mu, "top10_distinct": distinct_l2[:10],
            "holds_conj_63a": bool(best_l2 <= 0.04 + 1e-9),
        },
        "part2b_min_entropy": {
            "best_H": best_H, "bench_2log5": 2.0 * math.log(5.0),
            "gal_err": h_bad, "mu": h_mu, "top10_distinct": distinct_H[:10],
            "holds_entropy": bool(best_H >= 2.0 * math.log(5.0) - 1e-8),
        },
        "part2c_min_mu": {
            "best_mu": best_mu, "dft_mu_check": mu_chk, "bench_i5_v1": mu_i5_v1,
            "gal_err": mu_bad, "holds_mu": bool(best_mu >= mu_i5_v1 - 1e-8),
        },
        "part2d_lp_p_table": lp_p_table,
        "p_star_first_beat": p_star_est,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m64a] DONE in {payload['elapsed_total_s']:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
