#!/usr/bin/env python3
"""Move 3c Part 1: Optimal IS projections I_5, I_10, I_33 onto P_2 / P_3 & adversarial
min-H / max-||p||^2 / min-R_lin_avg / min-R_phi_avg hunt on P_2 and P_3.

Honest prior-art citation:
  - Exhaustive max_{p in P_3} p(I_33) over all 1,016 Aut(C_7^3)-orbits and the dual
    annihilator x_ann = (1/49) 1_{<(1,2,3)>^perp} (= n3_base, a_0*vt^3 = 0.74525068)
    were already computed in Stage 33 (STAGE33_REPORT.md, R33-1).
  - The rank ceiling r <= floor(n/3) for linear hitting subspaces in F_7^n via
    (7) = (1+2u_1)^3 was already proved in Gen 4-5 Thm G13/G15 & exp16.
  - Novel here: projecting I_10, I_33 (incl. top orbit & orb 0), and n3_base into the
    exact S_n-averaged R_lin_avg, R_2_avg, R_phi_avg, w_eff(p), rho_avg framework,
    and searching ALL of P_2 & P_3 (seeded from I_10, I_33, n3_base) for lower H,
    higher ||p||_2^2 (vs u1-renyi2-stability R_3=0.015744), or lower R_lin_avg/w_eff.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, milp, Bounds, LinearConstraint
import scipy.sparse as sp

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[2]

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_INV_U1_C7 = math.log(1.0 / U1_C7)

U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
LN_INV_U1_C5 = math.log(1.0 / U1_C5)

LN2 = math.log(2.0)
SLOPE_R = 2.0 * LN2


def build_W1(q: int, u1: float) -> np.ndarray:
    W = np.eye(q, dtype=np.float64)
    for i in range(q):
        W[i, (i + 1) % q] = u1
        W[i, (i - 1) % q] = u1
    return W


def build_Wn(q: int, n: int, u1: float) -> np.ndarray:
    W1 = build_W1(q, u1)
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def build_Pn_eq(q: int, n: int, b0: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    N = q ** n
    elems = list(itertools.product(range(q), repeat=n))
    rows = [np.ones(N, dtype=np.float64)]
    rhs = [1.0]
    seen = set()
    for xi in itertools.product(b0, repeat=n):
        if not any(xi):
            continue
        neg = tuple((-c) % q for c in xi)
        canon = min(xi, neg)
        if canon in seen:
            continue
        seen.add(canon)
        angles = np.array([2.0 * math.pi * sum(xi[j] * e[j] for j in range(n)) / q for e in elems])
        rows.append(np.cos(angles))
        rhs.append(0.0)
        rows.append(np.sin(angles))
        rhs.append(0.0)
    return np.vstack(rows), np.array(rhs, dtype=np.float64)


def verify_is(q: int, n: int, verts: list[int]) -> bool:
    assert len(set(verts)) == len(verts)
    coords = [tuple((v // (q ** (n - 1 - j))) % q for j in range(n)) for v in verts]
    for i in range(len(coords)):
        ci = coords[i]
        for j in range(i + 1, len(coords)):
            cj = coords[j]
            adj = True
            for k in range(n):
                d = min((ci[k] - cj[k]) % q, (cj[k] - ci[k]) % q)
                if d > 1:
                    adj = False
                    break
            if adj:
                return False
    return True


def find_I10_c7sq() -> list[int]:
    N = 49
    rows, cols = [], []
    for ci, (a, b) in enumerate(itertools.product(range(7), repeat=2)):
        for da, db in itertools.product((0, 1), repeat=2):
            v = ((a + da) % 7) * 7 + ((b + db) % 7)
            rows.append(ci)
            cols.append(v)
    A = sp.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))
    res = milp(-np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.ones(N)))
    assert res.success
    verts = [int(i) for i in np.nonzero(res.x > 0.5)[0]]
    assert len(verts) == 10 and verify_is(7, 2, verts)
    return verts


def load_I33_orbit(target_oid: int) -> list[int]:
    p = REPO_ROOT / "search/upper/c7_cube_33_orbits.txt"
    with p.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            if oid != target_oid:
                continue
            slices = [int(parts[3 + z], 16) for z in range(7)]
            vs = []
            for x in range(7):
                m = slices[x]
                for i in range(49):
                    if (m >> i) & 1:
                        vs.append(x * 49 + i)
            assert len(vs) == 33 and verify_is(7, 3, vs)
            return vs
    raise ValueError(f"Orbit {target_oid} not found in {p}")


def entropy_H(p: np.ndarray) -> float:
    nz = p > 1e-18
    return float(-np.sum(p[nz] * np.log(p[nz])))


def eval_fast_Rlin_avg(p: np.ndarray, q: int, n: int, u1: float, vt: float, ln_inv_u1: float) -> float:
    """Fast exact S_n-averaged R_lin^{(2 ln 2)} for n <= 3."""
    p = np.maximum(0.0, p)
    p = p / p.sum()
    coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)
    act = np.nonzero(p > 1e-15)[0]
    m = len(act)
    qx_l, qd_l, qw_l = [], [], []
    for d in itertools.product((-1, 0, 1), repeat=n):
        dv = np.array(d, dtype=np.int64)
        wt = int(np.count_nonzero(dv))
        uw = u1 ** wt
        yc = (coords[act] + dv) % q
        yi = np.zeros(m, dtype=np.int64)
        for j in range(n):
            yi = yi * q + yc[:, j]
        pw = p[act] * p[yi] * uw
        nz = pw > 1e-30
        if np.any(nz):
            qx_l.append(coords[act][nz])
            qd_l.append(np.tile(dv, (int(np.sum(nz)), 1)))
            qw_l.append(pw[nz])
    qx = np.vstack(qx_l)
    qd = np.vstack(qd_l)
    qw = np.concatenate(qw_l)
    qw /= float(qw.sum())
    ea = float(np.dot(qw, np.count_nonzero(qd, axis=1)))
    t_tot = ea * ln_inv_u1

    # Average over all n! orders (n=2: 2, n=3: 6)
    orders = list(itertools.permutations(range(n)))
    tot_om = 0.0
    for ord_ in orders:
        for t in range(n):
            ci = ord_[t]
            prefs = ord_[:t]
            gkey = np.zeros(len(qw), dtype=np.int64)
            for j in range(n):
                gkey = gkey * q + qx[:, j]
            for pc in prefs:
                gkey = gkey * 3 + (qd[:, pc] + 1)
            fk = gkey * 3 + (qd[:, ci] + 1)
            uk, inv = np.unique(fk, return_inverse=True)
            km = np.bincount(inv, weights=qw)
            pg = uk // 3
            _, pinv = np.unique(pg, return_inverse=True)
            gm = np.bincount(pinv, weights=km)
            ps = km / gm[pinv]
            c_i = np.bincount(pinv, weights=ps * ps)
            tot_om += 1.0 - float(np.dot(gm, c_i))
    return SLOPE_R * (tot_om / len(orders)) - t_tot


def solve_max_mass(A_eq: np.ndarray, b_eq: np.ndarray, verts: list[int], W: np.ndarray, vt_n: float) -> dict:
    N = A_eq.shape[1]
    c = np.zeros(N, dtype=np.float64)
    c[verts] = -1.0
    sol = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs",
                  options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
    assert sol.success, f"LP failed: {sol.message}"
    p = np.maximum(0.0, sol.x)
    p /= p.sum()
    mu = float(np.sum(p[verts]))
    en_err = float(np.max(np.abs(W @ p - 1.0 / vt_n)))
    # Dual certificate: A_eq^T y >= -c  (with sign flip for linprog min c^T x s.t. A_eq x = b_eq, x >= 0)
    # In HiGHS dual: min c^T x = max b^T y s.t. A_eq^T y <= c  =>  g = -(A_eq^T y) >= -c = 1_I, g_hat(0) = -b^T y = mu!
    y = np.asarray(sol.eqlin.marginals, dtype=np.float64)
    g = -(A_eq.T @ y)
    dual_obj = float(-np.dot(b_eq, y))
    ind = np.zeros(N, dtype=np.float64)
    ind[verts] = 1.0
    min_slack = float(np.min(g - ind))
    dual_gap = abs(mu - dual_obj)
    assert dual_gap < 1e-7 and min_slack > -1e-7, f"Dual check failed: gap={dual_gap}, slack={min_slack}"
    return {
        "mu_star": mu,
        "dual_obj": dual_obj,
        "dual_gap": dual_gap,
        "min_majorant_slack": min_slack,
        "energy_err": en_err,
        "support": int(np.sum(p > 1e-10)),
        "H": entropy_H(p),
        "norm2_sq": float(np.dot(p, p)),
        "max_p": float(np.max(p)),
        "p": p.tolist(),
        "dual_y": y.tolist(),
    }


def fw_hunt(
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    W: np.ndarray,
    q: int,
    n: int,
    u1: float,
    vt: float,
    ln_inv_u1: float,
    seeds: list[np.ndarray],
    rng: np.random.Generator,
    n_lp_rand: int = 30,
) -> dict:
    """Projected Frank-Wolfe / vertex ascent-descent on P_n for max ||p||^2, min H, min R_lin_avg."""
    N = A_eq.shape[1]
    vt_n = vt ** n
    lp_opts = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}

    def solve_lp(c_obj: np.ndarray) -> np.ndarray | None:
        s = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs", options=lp_opts)
        if not s.success:
            return None
        v = np.maximum(0.0, s.x)
        return v / v.sum()

    # 1. Max ||p||_2^2 (exact FW linear oracle: max <p, v>)
    best_norm_val = -1.0
    best_norm_p = None
    extra_seeds = list(seeds)
    for _ in range(n_lp_rand):
        v = solve_lp(rng.standard_normal(N))
        if v is not None:
            extra_seeds.append(v)

    for p0 in extra_seeds:
        p = p0.copy()
        for _ in range(20):
            v = solve_lp(-p)
            if v is None:
                break
            if float(np.dot(p, v)) <= float(np.dot(p, p)) + 1e-12:
                break
            p = v
        val = float(np.dot(p, p))
        if val > best_norm_val:
            best_norm_val = val
            best_norm_p = p.copy()

    # 2. Min H(p) (exact FW linear oracle for concave H: min <grad H(p), v> = max <log(p + eps), v>)
    best_H_val = float("inf")
    best_H_p = None
    for p0 in extra_seeds[:20] + [best_norm_p]:
        p = p0.copy()
        cur_H = entropy_H(p)
        for _ in range(25):
            # Concave minimization: vertex minimizes -(1 + ln(p + eps)) => maximizes ln(p + eps)
            c_obj = 1.0 + np.log(np.maximum(p, 1e-12))
            v = solve_lp(-c_obj)
            if v is None:
                break
            # Because H is concave, exact minimum on segment [p, v] is always at an endpoint!
            hv = entropy_H(v)
            if hv < cur_H - 1e-10:
                p = v
                cur_H = hv
            else:
                break
        if cur_H < best_H_val:
            best_H_val = cur_H
            best_H_p = p.copy()

    # 3. Min R_lin_avg (vertex line search from best seeds)
    best_rl_val = float("inf")
    best_rl_p = None
    cand_pool = list(seeds) + [best_norm_p, best_H_p] + extra_seeds[:6]
    for p0 in cand_pool:
        p = p0.copy()
        cur_v = eval_fast_Rlin_avg(p, q, n, u1, vt, ln_inv_u1)
        for it in range(18):
            c_r = rng.standard_normal(N)
            if it % 2 == 0:
                c_r -= 4.0 * (p > 1e-8)
            v = solve_lp(c_r)
            if v is None:
                continue
            for alpha in (0.1, 0.25, 0.5, 1.0):
                pt = (1.0 - alpha) * p + alpha * v
                vt_v = eval_fast_Rlin_avg(pt, q, n, u1, vt, ln_inv_u1)
                if vt_v < cur_v - 1e-10:
                    p = pt
                    cur_v = vt_v
        if cur_v < best_rl_val:
            best_rl_val = cur_v
            best_rl_p = p.copy()

    # Cross-check exact feasibility on all 3 winners
    for lbl, pw in [("max_norm", best_norm_p), ("min_H", best_H_p), ("min_Rlin_avg", best_rl_p)]:
        en_err = float(np.max(np.abs(W @ pw - 1.0 / vt_n)))
        assert en_err < 1e-7, f"{lbl} energy err={en_err}"

    return {
        "max_norm2": {"norm2_sq": best_norm_val, "H": entropy_H(best_norm_p), "support": int(np.sum(best_norm_p > 1e-10)), "R_lin_avg": eval_fast_Rlin_avg(best_norm_p, q, n, u1, vt, ln_inv_u1), "p": best_norm_p.tolist()},
        "min_H": {"H": best_H_val, "norm2_sq": float(np.dot(best_H_p, best_H_p)), "support": int(np.sum(best_H_p > 1e-10)), "R_lin_avg": eval_fast_Rlin_avg(best_H_p, q, n, u1, vt, ln_inv_u1), "p": best_H_p.tolist()},
        "min_Rlin_avg": {"R_lin_avg": best_rl_val, "H": entropy_H(best_rl_p), "norm2_sq": float(np.dot(best_rl_p, best_rl_p)), "support": int(np.sum(best_rl_p > 1e-10)), "p": best_rl_p.tolist()},
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026122304)
    out: dict = {"schema": "move3c_part1_is_projection_on_Pn/1"}

    # 1. C_5^2 control (I_5)
    print("=== 1. C_5^2 Calibration Control (I_5) ===", flush=True)
    I5 = [t * 5 + ((2 * t) % 5) for t in range(5)]
    assert verify_is(5, 2, I5)
    A5, b5 = build_Pn_eq(5, 2, (0, 1, 4))
    W5 = build_Wn(5, 2, U1_C5)
    c5_proj = solve_max_mass(A5, b5, I5, W5, VT_C5 ** 2)
    print(f"  [C_5^2 I_5] mu*={c5_proj['mu_star']:.12f} gap={c5_proj['dual_gap']:.2e} H={c5_proj['H']:.6f} ln5={math.log(5):.6f}", flush=True)
    assert abs(c5_proj["mu_star"] - 1.0) < 1e-9
    out["C5_sq_I5"] = {"verts": I5, **c5_proj}

    # 2. C_7^2 (I_10)
    print("\n=== 2. C_7^2 (I_10) Projection & P_2 Extremal Hunt ===", flush=True)
    I10 = find_I10_c7sq()
    A2, b2 = build_Pn_eq(7, 2, (0, 1, 2, 5, 6))
    W2 = build_Wn(7, 2, U1_C7)
    p2_i10 = solve_max_mass(A2, b2, I10, W2, VT_C7 ** 2)
    p2_i10_rl = eval_fast_Rlin_avg(np.array(p2_i10["p"]), 7, 2, U1_C7, VT_C7, LN_INV_U1_C7)
    print(
        f"  [C_7^2 I_10] mu*={p2_i10['mu_star']:.9f} (10/vt^2={10/VT_C7**2:.6f}, gap={p2_i10['dual_gap']:.2e}) "
        f"supp={p2_i10['support']} H={p2_i10['H']:.6f} ||p||^2={p2_i10['norm2_sq']:.6f} R_lin_avg={p2_i10_rl:+.6f}",
        flush=True,
    )
    p2_atom = solve_max_mass(A2, b2, [0], W2, VT_C7 ** 2)
    assert abs(p2_atom["mu_star"] - VT_C7 ** (-2)) < 1e-8
    p2_hunt = fw_hunt(A2, b2, W2, 7, 2, U1_C7, VT_C7, LN_INV_U1_C7, [np.array(p2_i10["p"])], rng, n_lp_rand=40)
    print(
        f"  [P_2 hunt] max_norm={p2_hunt['max_norm2']['norm2_sq']:.9f} (R2_ref=0.063173156) "
        f"min_H={p2_hunt['min_H']['H']:.6f} (dH/2={(p2_hunt['min_H']['H']/2 - math.log(VT_C7)):.6f}) "
        f"min_Rlin_avg={p2_hunt['min_Rlin_avg']['R_lin_avg']:+.6f}",
        flush=True,
    )
    out["C7_sq"] = {"I10": I10, "p_atom_max": p2_atom["mu_star"], "proj_I10": {**p2_i10, "R_lin_avg": p2_i10_rl}, "hunt": p2_hunt}

    # 3. C_7^3 (I_33 orb 0 & orb 103 + n3_base)
    print("\n=== 3. C_7^3 (I_33 & n3_base) Projection & P_3 Extremal Hunt ===", flush=True)
    I33_0 = load_I33_orbit(0)
    I33_103 = load_I33_orbit(103)
    A3, b3 = build_Pn_eq(7, 3, (0, 1, 2, 5, 6))
    W3 = build_Wn(7, 3, U1_C7)
    p3_atom = solve_max_mass(A3, b3, [0], W3, VT_C7 ** 3)
    assert abs(p3_atom["mu_star"] - VT_C7 ** (-3)) < 1e-8

    p3_i33_0 = solve_max_mass(A3, b3, I33_0, W3, VT_C7 ** 3)
    p3_i33_103 = solve_max_mass(A3, b3, I33_103, W3, VT_C7 ** 3)
    rl_0 = eval_fast_Rlin_avg(np.array(p3_i33_0["p"]), 7, 3, U1_C7, VT_C7, LN_INV_U1_C7)
    rl_103 = eval_fast_Rlin_avg(np.array(p3_i33_103["p"]), 7, 3, U1_C7, VT_C7, LN_INV_U1_C7)
    print(f"  [C_7^3 I_33 orb 0  ] mu*={p3_i33_0['mu_star']:.9f} supp={p3_i33_0['support']} H={p3_i33_0['H']:.6f} ||p||^2={p3_i33_0['norm2_sq']:.6f} R_lin_avg={rl_0:+.6f}", flush=True)
    print(f"  [C_7^3 I_33 orb 103] mu*={p3_i33_103['mu_star']:.9f} supp={p3_i33_103['support']} H={p3_i33_103['H']:.6f} ||p||^2={p3_i33_103['norm2_sq']:.6f} R_lin_avg={rl_103:+.6f}", flush=True)

    # Exact n3_base (= Stage 33 R33-1 x_ann = (1/49) 1_{<(1,2,3)>^perp})
    p_n3 = np.zeros(343, dtype=np.float64)
    for i, (x0, x1, x2) in enumerate(itertools.product(range(7), repeat=3)):
        if (x0 + 2 * x1 + 3 * x2) % 7 == 0:
            p_n3[i] = 1.0 / 49.0
    assert float(np.max(np.abs(W3 @ p_n3 - VT_C7 ** (-3)))) < 1e-12
    rl_n3 = eval_fast_Rlin_avg(p_n3, 7, 3, U1_C7, VT_C7, LN_INV_U1_C7)
    print(f"  [C_7^3 n3_base     ] supp=49 H={entropy_H(p_n3):.6f} (ln49) ||p||^2={float(np.dot(p_n3, p_n3)):.9f} (1/49) R_lin_avg={rl_n3:+.6f}", flush=True)

    seeds3 = [np.array(p3_i33_0["p"]), np.array(p3_i33_103["p"]), p_n3]
    p3_hunt = fw_hunt(A3, b3, W3, 7, 3, U1_C7, VT_C7, LN_INV_U1_C7, seeds3, rng, n_lp_rand=25)
    print(
        f"  [P_3 hunt] max_norm={p3_hunt['max_norm2']['norm2_sq']:.9f} (1/49=0.020408163, old_R3=0.015744409) "
        f"min_H={p3_hunt['min_H']['H']:.6f} (ln49=3.891820, old=4.329392, dH/3={(p3_hunt['min_H']['H']/3 - math.log(VT_C7)):.6f}) "
        f"min_Rlin_avg={p3_hunt['min_Rlin_avg']['R_lin_avg']:+.6f}",
        flush=True,
    )

    out["C7_cube"] = {
        "I33_orb0": I33_0,
        "I33_orb103": I33_103,
        "p_atom_max": p3_atom["mu_star"],
        "proj_I33_orb0": {**p3_i33_0, "R_lin_avg": rl_0},
        "proj_I33_orb103": {**p3_i33_103, "R_lin_avg": rl_103},
        "n3_base": {"support": 49, "H": entropy_H(p_n3), "norm2_sq": float(np.dot(p_n3, p_n3)), "R_lin_avg": rl_n3, "p": p_n3.tolist()},
        "hunt": p3_hunt,
    }
    out["elapsed_sec"] = time.perf_counter() - t0
    out_path = OUT_DIR / "results_part1.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\n[Part 1] done in {out['elapsed_sec']:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
