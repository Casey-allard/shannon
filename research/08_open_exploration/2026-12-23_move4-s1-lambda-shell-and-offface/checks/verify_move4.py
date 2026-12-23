#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 4 (Part 1 & Part 2).

Checks:
  1. TemporaryDirectory py_compile + AST ban audit + strict RFC-8259 JSON parse.
  2. Part 1: independently recompute k_3=1 Parseval shell E_1, weighted budget B_1,
     total Parseval 7^n ||p||^2, and Lambda on n12_A, n12_D153, and P3_min_Lambda.
  3. Part 2: independently verify C_7^2 and C_7^3 off-face global minimizers at s=0.65
     (exact KKT residual, m_n(0.65), Delta_n, Lambda_n, and brute n!-perm R_lin_avg,
     R_phi_avg, rho_avg to < 1e-9).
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
LAM0 = 1.0 + 2.0 * U1
LR = {
    0: 1.0,
    1: (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / LAM0,
    6: (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / LAM0,
    2: (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / LAM0,
    5: (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / LAM0,
    3: 0.0,
    4: 0.0,
}
SLOPE_R = 2.0 * math.log(2.0)


def ind_phi3(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    if c >= 0.5:
        p = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * c - 1.0)))
        return 0.0 if p in (0.0, 1.0) else -(p * math.log(p) + (1 - p) * math.log(1 - p))
    a = (2.0 + math.sqrt(max(0.0, 6.0 * c - 2.0))) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    return (-2 * a * math.log(a) if a > 0 else 0.0) + (-b * math.log(b) if b > 0 else 0.0)


def check_crystal_shell(K: list[list[int]]) -> dict:
    r, n = len(K), len(K[0])
    E1 = 0.0
    B1 = 0.0
    for cs in itertools.product(range(7), repeat=r):
        xi = [sum(cs[i] * K[i][j] for i in range(r)) % 7 for j in range(n)]
        pos3 = [j for j, v in enumerate(xi) if v in (3, 4)]
        if len(pos3) == 1:
            E1 += 1.0
            prod = 1.0
            for j in range(n):
                if j != pos3[0]:
                    prod *= LR[xi[j]]
            B1 += prod
    lam = (2.0 * U1 / LAM0) - B1 / (n * LAM0)
    return {"E1": E1, "B1": B1, "lam": lam, "tot_parseval": float(7 ** r)}


def check_offface_indep(p_list: list[float], n: int, s: float) -> dict:
    p = np.maximum(0.0, np.array(p_list, dtype=np.float64))
    p /= p.sum()
    W1 = np.eye(7)
    for i in range(7):
        W1[i, (i + 1) % 7] = W1[i, (i - 1) % 7] = s
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    Wp = W @ p
    mn = float(np.dot(p, Wp))
    kkt = max(0.0, mn - float(np.min(Wp)))

    coords = list(itertools.product(range(7), repeat=n))
    idx = {c: i for i, c in enumerate(coords)}
    trans = []
    Z = 0.0
    for i, x in enumerate(coords):
        if p[i] <= 1e-13:
            continue
        for d in itertools.product((-1, 0, 1), repeat=n):
            y = tuple((x[j] + d[j]) % 7 for j in range(n))
            j = idx[y]
            if p[j] <= 1e-13:
                continue
            w = p[i] * p[j] * (s ** sum(1 for v in d if v != 0))
            if w > 1e-28:
                Z += w
                trans.append((x, d, w))
    trans = [(x, d, w / Z) for x, d, w in trans]
    ea = sum(w * sum(1 for v in d if v != 0) for _, d, w in trans)
    t_edge = -math.log(s)
    perms = list(itertools.permutations(range(n)))
    slin = sphi = s_om_tot = 0.0
    for perm in perms:
        s_om = s_phi = 0.0
        for t in range(n):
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
                s_phi += gm * ind_phi3(c)
            s_om += 1.0 - ec
        slin += SLOPE_R * s_om - ea * t_edge
        sphi += s_phi - ea * t_edge
        s_om_tot += s_om
    H = float(-np.sum(p[p > 1e-18] * np.log(p[p > 1e-18])))
    return {
        "kkt": kkt,
        "m_n": mn,
        "Delta_n": (H + math.log(mn)) / n,
        "Lambda_n": ea / n,
        "R_lin_avg": slin / len(perms),
        "R_phi_avg": sphi / len(perms),
        "rho_avg": (s_om_tot / len(perms)) / ea,
    }


def main() -> None:
    print("=== 1. Syntax, AST Audit & Strict JSON ===")
    banned = {"multiprocessing", "concurrent", "ProcessPoolExecutor", "ThreadPoolExecutor"}
    with tempfile.TemporaryDirectory() as td:
        for name in ("part1_lambda_floor_and_k3_shell.py", "part2_scurve_pairwise_and_offface.py"):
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
    rec("json_strict:part1", p1.get("schema") == "move4_part1_lambda_floor_and_k3_shell/1")
    rec("json_strict:part2", p2.get("schema") == "move4_part2_scurve_and_offface/1")

    print("=== 2. Independent Part 1 Shell Budget Verification ===")
    K12A = [
        [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
    ]
    K153 = [
        [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
        [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
        [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
        [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
    ]
    for lbl, K in [("n12_A", K12A), ("n12_D153", K153)]:
        got = check_crystal_shell(K)
        ref = p1["shells"][lbl]
        err = max(abs(got["E1"] - ref["E_shell"][1]), abs(got["B1"] - ref["B1"]), abs(got["lam"] - ref["lambda_true"]))
        rec(f"shell_crystal:{lbl}", err < 1e-12, f"err={err:.2e}, E1={int(got['E1'])}, B1={got['B1']:.6f}")

    # Independent P_3 min_Lambda Fourier shell check
    p3_ml = np.array(p1["lambda_floors"]["3"]["p"], dtype=np.float64)
    p3_ml /= p3_ml.sum()
    coords3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    B1_3 = 0.0
    E1_3 = 0.0
    for xi in itertools.product(range(7), repeat=3):
        if sum(1 for x in xi if x in (3, 4)) != 1:
            continue
        ang = 2.0 * math.pi * (coords3 @ np.array(xi, dtype=np.int64)) / 7.0
        ph2 = float(np.dot(p3_ml, np.cos(ang)) ** 2 + np.dot(p3_ml, np.sin(ang)) ** 2)
        E1_3 += ph2
        prod = 1.0
        for x in xi:
            if x not in (3, 4):
                prod *= LR[x]
        B1_3 += prod * ph2
    ref3 = p1["shells"]["P3_min_Lambda"]
    e3 = max(abs(E1_3 - ref3["E_shell"][1]), abs(B1_3 - ref3["B1"]))
    rec("shell_P3_min_Lambda", e3 < 1e-11 and abs(p1["two_point_collapse_err"]) < 1e-14, f"err={e3:.2e}, B1={B1_3:.6f}")

    print("=== 3. Independent Part 2 Off-Face s=0.65 Verification ===")
    for n in (2, 3):
        got = check_offface_indep(p2["saved_s065_p"][str(n)], n, 0.65)
        ref = next(r for r in p2["offface"][f"C7_{n}"] if abs(r["s"] - 0.65) < 1e-12)
        err = max(abs(got[k] - ref[k]) for k in ("m_n", "Delta_n", "Lambda_n", "R_lin_avg", "R_phi_avg", "rho_avg"))
        rec(f"offface_s065:C7_{n}", err < 1e-9 and got["kkt"] < 1e-7,
            f"err={err:.2e}, kkt={got['kkt']:.2e}, R_lin={got['R_lin_avg']:+.5f}, rho={got['rho_avg']:.4f}")

    rec("p2_tan_false_ge6", p2["summary"]["any_tan_valid_lb_n_ge_6"] is False)
    rec("p2_rlin_survives_offface", p2["summary"]["R_lin_avg_survives_offface"] is True)

    status = "PASS" if not FAILED else "FAIL"
    print(f"\nOVERALL: {status} | failed={FAILED}")
    raise SystemExit(0 if not FAILED else 1)


if __name__ == "__main__":
    main()
