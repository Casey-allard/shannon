#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 3c (Part 1 & Part 2).

Checks:
  1. TemporaryDirectory py_compile + AST ban audit + strict RFC-8259 JSON parse.
  2. Independent exact 0-conflict verification of I_5, I_10, I_33 (orb 0 & orb 103).
  3. Independent primal/dual B_0-bandlimited majorant verification for mu*(I_10) & mu*(I_33).
  4. Independent brute 6-perm recomputation of H-L, ||p||^2, R_lin_avg, R_2_avg, R_phi_avg,
     w_eff, and rho_avg on P3_proj_I33_orb103 and P3_n3_base (== P3_min_H).
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import py_compile
import tempfile
from pathlib import Path

import numpy as np

CAMP = Path(__file__).resolve().parents[1]
FAILED: list[str] = []


def rec(name: str, ok: bool, detail: str = "") -> None:
    tag = "PASS" if ok else "FAIL"
    print(f"  [{tag}] {name}" + (f" | {detail}" if detail else ""))
    if not ok:
        FAILED.append(f"{name}: {detail}")


def strict_json_load(path: Path) -> dict:
    def reject(v: str):
        raise ValueError(f"Non-RFC8259 constant: {v}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT = 7.0 / (1.0 + 2.0 * U1)
T_EDGE = -math.log(U1)
SLOPE_R = 2.0 * math.log(2.0)


def ind_phi3(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    if c >= 0.5:
        p = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * c - 1.0)))
        return 0.0 if p in (0.0, 1.0) else -(p * math.log(p) + (1 - p) * math.log(1 - p))
    a = (2.0 + math.sqrt(max(0.0, 6.0 * c - 2.0))) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    return (-2 * a * math.log(a) if a > 0 else 0.0) + (-b * math.log(b) if b > 0 else 0.0)


def check_is_indep(q: int, n: int, verts: list[int], exp_sz: int) -> bool:
    if len(verts) != exp_sz or len(set(verts)) != exp_sz:
        return False
    coords = [tuple((v // (q ** (n - 1 - j))) % q for j in range(n)) for v in verts]
    for i in range(exp_sz):
        for j in range(i + 1, exp_sz):
            if all(min((coords[i][k] - coords[j][k]) % q, (coords[j][k] - coords[i][k]) % q) <= 1 for k in range(n)):
                return False
    return True


def build_Aeq_indep(q: int, n: int, b0: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    N = q ** n
    elems = list(itertools.product(range(q), repeat=n))
    rows = [np.ones(N)]
    rhs = [1.0]
    seen = set()
    for xi in itertools.product(b0, repeat=n):
        if not any(xi):
            continue
        c = min(xi, tuple((-x) % q for x in xi))
        if c in seen:
            continue
        seen.add(c)
        ang = np.array([2.0 * math.pi * sum(xi[j] * e[j] for j in range(n)) / q for e in elems])
        rows.append(np.cos(ang))
        rhs.append(0.0)
        rows.append(np.sin(ang))
        rhs.append(0.0)
    return np.vstack(rows), np.array(rhs)


def check_primal_dual(q: int, n: int, b0: tuple[int, ...], verts: list[int], entry: dict) -> tuple[bool, str]:
    A_eq, b_eq = build_Aeq_indep(q, n, b0)
    p = np.array(entry["p"], dtype=np.float64)
    y = np.array(entry["dual_y"], dtype=np.float64)
    pres = float(np.max(np.abs(A_eq @ p - b_eq)))
    g = -(A_eq.T @ y)
    ind = np.zeros(q ** n)
    ind[verts] = 1.0
    slack = float(np.min(g - ind))
    dobj = float(-np.dot(b_eq, y))
    pobj = float(np.sum(p[verts]))
    gap = abs(pobj - dobj)
    ok = (pres < 1e-8) and (float(np.min(p)) >= -1e-12) and (slack > -1e-8) and (gap < 1e-8)
    return ok, f"pres={pres:.2e}, slack={slack:.2e}, gap={gap:.2e}, mu={pobj:.9f}"


def eval_pn_6perm_brute(p_list: list[float]) -> dict:
    p = np.maximum(0.0, np.array(p_list, dtype=np.float64))
    p /= p.sum()
    W1 = np.eye(7)
    for i in range(7):
        W1[i, (i + 1) % 7] = W1[i, (i - 1) % 7] = U1
    W = np.kron(np.kron(W1, W1), W1)
    en_err = float(np.max(np.abs(W @ p - VT ** (-3))))
    coords = list(itertools.product(range(7), repeat=3))
    idx = {c: i for i, c in enumerate(coords)}
    trans = []
    Z = 0.0
    for i, x in enumerate(coords):
        if p[i] <= 1e-15:
            continue
        for d in itertools.product((-1, 0, 1), repeat=3):
            y = ((x[0] + d[0]) % 7, (x[1] + d[1]) % 7, (x[2] + d[2]) % 7)
            j = idx[y]
            if p[j] <= 1e-15:
                continue
            w = p[i] * p[j] * (U1 ** sum(1 for v in d if v != 0))
            if w > 1e-30:
                Z += w
                trans.append((x, d, w))
    trans = [(x, d, w / Z) for x, d, w in trans]
    ea = sum(w * sum(1 for v in d if v != 0) for _, d, w in trans)
    slin = sr2 = sphi = 0.0
    f_acc = [0.0, 0.0, 0.0]
    for perm in itertools.permutations(range(3)):
        s_om = s_r2 = s_phi = 0.0
        for t in range(3):
            ci = perm[t]
            prefs = perm[:t]
            by_p: dict[tuple, list[float]] = {}
            for x, d, w in trans:
                k = (x, tuple(d[j] for j in prefs))
                arr = by_p.setdefault(k, [0.0, 0.0, 0.0])
                arr[d[ci] + 1] += w
            ec = 0.0
            for arr in by_p.values():
                gm = sum(arr)
                q = [v / gm for v in arr]
                c = sum(v * v for v in q)
                ec += gm * c
                s_r2 += gm * (-math.log(c))
                s_phi += gm * ind_phi3(c)
            s_om += 1.0 - ec
            f_acc[t] += 1.0 - ec
        slin += SLOPE_R * s_om - ea * T_EDGE
        sr2 += s_r2 - ea * T_EDGE
        sphi += s_phi - ea * T_EDGE
    f_avg = [v / 6.0 for v in f_acc]
    return {
        "en_err": en_err,
        "norm2_sq": float(np.dot(p, p)),
        "H": float(-np.sum(p[p > 1e-18] * np.log(p[p > 1e-18]))),
        "R_lin_avg": slin / 6.0,
        "R_2_avg": sr2 / 6.0,
        "R_phi_avg": sphi / 6.0,
        "w_eff": (sum(f_avg) / 3.0) / f_avg[0],
        "rho_avg": sum(f_avg) / ea,
    }


def main() -> None:
    print("=== 1. Syntax, AST Audit & Strict JSON ===")
    banned = {"multiprocessing", "concurrent", "ProcessPoolExecutor", "ThreadPoolExecutor"}
    with tempfile.TemporaryDirectory() as td:
        for name in ("part1_is_projection_on_Pn.py", "part2_noncrystal_fk_and_asymmetry.py"):
            sc = CAMP / name
            py_compile.compile(str(sc), cfile=str(Path(td) / (sc.stem + ".pyc")), doraise=True)
            tree = ast.parse(sc.read_text(encoding="utf-8"))
            hits = []
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    hits += [a.name for a in node.names if a.name.split(".")[0] in banned]
                elif isinstance(node, ast.ImportFrom) and node.module and node.module.split(".")[0] in banned:
                    hits.append(node.module)
            rec(f"compile_ast:{name}", len(hits) == 0, f"hits={hits}")

    p1 = strict_json_load(CAMP / "results_part1.json")
    p2 = strict_json_load(CAMP / "results_part2.json")
    rec("json_strict:part1", p1.get("schema") == "move3c_part1_is_projection_on_Pn/1")
    rec("json_strict:part2", p2.get("schema") == "move3c_part2_noncrystal_fk_and_asymmetry/1")

    print("=== 2. Independent IS & B_0-Bandlimited Majorant Verification ===")
    rec("is_I5_C5sq", check_is_indep(5, 2, p1["C5_sq_I5"]["verts"], 5))
    rec("is_I10_C7sq", check_is_indep(7, 2, p1["C7_sq"]["I10"], 10))
    rec("is_I33_orb0", check_is_indep(7, 3, p1["C7_cube"]["I33_orb0"], 33))
    rec("is_I33_orb103", check_is_indep(7, 3, p1["C7_cube"]["I33_orb103"], 33))

    ok10, d10 = check_primal_dual(7, 2, (0, 1, 2, 5, 6), p1["C7_sq"]["I10"], p1["C7_sq"]["proj_I10"])
    rec("dual_majorant_I10", ok10, d10)
    ok33, d33 = check_primal_dual(7, 3, (0, 1, 2, 5, 6), p1["C7_cube"]["I33_orb103"], p1["C7_cube"]["proj_I33_orb103"])
    rec("dual_majorant_I33_orb103", ok33, d33)

    print("=== 3. Independent Brute 6-Perm Verification on P_3 ===")
    for name, plist in [
        ("P3_proj_I33_orb103", p1["C7_cube"]["proj_I33_orb103"]["p"]),
        ("P3_n3_base", p1["C7_cube"]["n3_base"]["p"]),
    ]:
        got = eval_pn_6perm_brute(plist)
        ref = p2["results"][name]
        err = max(abs(got[k] - ref[k]) for k in ("norm2_sq", "H", "R_lin_avg", "R_2_avg", "R_phi_avg", "w_eff", "rho_avg"))
        rec(f"p3_6perm:{name}", err < 1e-9 and got["en_err"] < 1e-8,
            f"err={err:.2e}, en_err={got['en_err']:.2e}, R_lin_avg={got['R_lin_avg']:+.6f}, w_eff={got['w_eff']:.4f}")

    rec("p2_all_monotone", p2["summary"]["all_monotone"] is True)
    rec("p2_all_k3_exact", p2["summary"]["all_k3_exact"] is True)

    status = "PASS" if not FAILED else "FAIL"
    print(f"\nOVERALL: {status} | failed={FAILED}")
    raise SystemExit(0 if not FAILED else 1)


if __name__ == "__main__":
    main()
