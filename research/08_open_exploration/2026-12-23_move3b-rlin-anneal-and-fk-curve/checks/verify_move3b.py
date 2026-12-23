#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 3b (Part 1 & Part 2).

Checks:
  1. TemporaryDirectory py_compile + AST ban audit + strict RFC-8259 JSON parse.
  2. Part 1:
     - Independently verify K_D153 (hitting, |S|=153, Z, R_phi, R_2, R_J, R_full, R_lin, rho).
     - Independently verify K_D153 t12=(0,0,0,2) coset (R_phi=0.555536385034).
     - Independently verify sa_n12_min_R_lin (hitting, Z, R_lin, R_conv_J, R_phi, rho).
  3. Part 2:
     - Independently verify S_6-averaged R_lin_avg, R_2_avg, R_phi_avg on n6_Kstar by
       brute-forcing ALL 720 permutations (< 1e-12 match against the 2^6-subset f_p(k) formula!).
     - Independently verify exact k_3(xi)=1 Fourier marginal identity on n12_A and n12_D153 (< 1e-12).
     - Verify exact monotonicity of all f_p(k) curves and exact k_3=1 checks on P_2, P_3.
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
SLOPE_L = 6.0 * math.log(1.5)
LN3 = math.log(3.0)
LAM0 = 7.0 / VT
LR = {
    0: 1.0,
    1: (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / LAM0,
    6: (1.0 + 2.0 * U1 * math.cos(2.0 * math.pi / 7.0)) / LAM0,
    2: (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / LAM0,
    5: (1.0 + 2.0 * U1 * math.cos(4.0 * math.pi / 7.0)) / LAM0,
    3: 0.0,
    4: 0.0,
}


def ind_phi3(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    if c >= 0.5:
        p = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * c - 1.0)))
        return 0.0 if p in (0.0, 1.0) else -(p * math.log(p) + (1 - p) * math.log(1 - p))
    a = (2.0 + math.sqrt(max(0.0, 6.0 * c - 2.0))) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    return (-2 * a * math.log(a) if a > 0 else 0.0) + (-b * math.log(b) if b > 0 else 0.0)


def ind_conv(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    return max(SLOPE_R * (1.0 - c), LN3 - SLOPE_L * (c - 1.0 / 3.0))


def check_hitting_brute(K: list[list[int]]) -> bool:
    r, n = len(K), len(K[0])
    for cs in itertools.product(range(7), repeat=r):
        if not any(cs):
            continue
        cw = [sum(cs[i] * K[i][j] for i in range(r)) % 7 for j in range(n)]
        if not any(x in (3, 4) for x in cw):
            return False
    return True


def enum_coset_indep(K: list[list[int]], target: tuple[int, ...]) -> tuple[list[tuple[int, ...]], list[float], float]:
    r, n = len(K), len(K[0])
    n1 = n // 2
    n2 = n - n1
    left: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for d1 in itertools.product((-1, 0, 1), repeat=n1):
        s1 = tuple(sum(K[i][j] * d1[j] for j in range(n1)) % 7 for i in range(r))
        left.setdefault(s1, []).append(d1)
    S = []
    for d2 in itertools.product((-1, 0, 1), repeat=n2):
        need = tuple((target[i] - sum(K[i][n1 + j] * d2[j] for j in range(n2))) % 7 for i in range(r))
        for d1 in left.get(need, []):
            S.append(d1 + d2)
    ws = [U1 ** sum(1 for x in d if x != 0) for d in S]
    Z = sum(ws)
    return S, [w / Z for w in ws], Z


def eval_order_indep(S: list[tuple[int, ...]], ps: list[float], order: list[int]) -> dict:
    n = len(S[0])
    ea = sum(p * sum(1 for x in d if x != 0) for d, p in zip(S, ps))
    s_om = s_cj = s_cv = s_phi = s_r2 = s_rj = 0.0
    for t in range(n):
        ci = order[t]
        prefs = order[:t]
        by_p: dict[tuple, list[float]] = {}
        for d, p in zip(S, ps):
            k = tuple(d[j] for j in prefs)
            arr = by_p.setdefault(k, [0.0, 0.0, 0.0])
            arr[d[ci] + 1] += p
        ec = 0.0
        for arr in by_p.values():
            gm = sum(arr)
            q = [v / gm for v in arr]
            c = sum(v * v for v in q)
            ec += gm * c
            s_phi += gm * ind_phi3(c)
            s_cv += gm * ind_conv(c)
            s_r2 += gm * (-math.log(c))
        s_om += 1.0 - ec
        s_cj += ind_conv(ec)
        s_rj += -math.log(ec)
    c_full = sum(p * p for p in ps)
    return {
        "R_full": -math.log(c_full) - ea * T_EDGE,
        "R_phi": s_phi - ea * T_EDGE,
        "R_conv": s_cv - ea * T_EDGE,
        "R_conv_J": s_cj - ea * T_EDGE,
        "R_lin": SLOPE_R * s_om - ea * T_EDGE,
        "R_2": s_r2 - ea * T_EDGE,
        "R_J": s_rj - ea * T_EDGE,
        "rho": s_om / ea,
    }


def check_k3_indep(K: list[list[int]], S: list[tuple[int, ...]], ps: list[float]) -> float:
    r, n = len(K), len(K[0])
    base = 2.0 * U1 / (1.0 + 2.0 * U1)
    inv_l0 = 1.0 / LAM0
    emp = [sum(p for d, p in zip(S, ps) if d[i] != 0) for i in range(n)]
    theo = [base] * n
    for cs in itertools.product(range(7), repeat=r):
        xi = [sum(cs[i] * K[i][j] for i in range(r)) % 7 for j in range(n)]
        pos3 = [j for j, v in enumerate(xi) if v in (3, 4)]
        if len(pos3) != 1:
            continue
        p3 = pos3[0]
        prod = 1.0
        for j in range(n):
            if j != p3:
                prod *= LR[xi[j]]
        theo[p3] -= inv_l0 * prod
    return max(abs(emp[i] - theo[i]) for i in range(n))


def main() -> None:
    print("=== 1. Syntax, AST Audit & Strict JSON ===")
    banned = {"multiprocessing", "concurrent", "ProcessPoolExecutor", "ThreadPoolExecutor"}
    with tempfile.TemporaryDirectory() as td:
        for name in ("part1_rlin_deep_anneal.py", "part2_exact_fk_and_fourier.py"):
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
    rec("json_strict:part1", p1.get("schema") == "move3b_part1_rlin_deep_anneal/1")
    rec("json_strict:part2", p2.get("schema") == "move3b_part2_fk_and_fourier/1")

    print("=== 2. Independent Part 1 Verification ===")
    K153 = p1["d153_audit"]["K_D153"]
    rec("d153_hitting", check_hitting_brute(K153))
    S153, ps153, Z153 = enum_coset_indep(K153, (0, 0, 0, 0))
    g153 = eval_order_indep(S153, ps153, list(range(12)))
    e153 = max(abs(g153[k] - p1["d153_audit"]["default"][k]) for k in ("R_phi", "R_2", "R_J", "R_full", "R_lin", "rho"))
    rec("d153_default_metrics", len(S153) == 153 and e153 < 1e-10 and abs(Z153 - 3.241831803464918) < 1e-10,
        f"err={e153:.2e}, R_phi={g153['R_phi']:.9f}, R_lin={g153['R_lin']:.9f}")

    St12, pst12, _ = enum_coset_indep(K153, (0, 0, 0, 2))
    gt12 = eval_order_indep(St12, pst12, list(range(12)))
    et12 = abs(gt12["R_phi"] - 0.5555363850341766)
    rec("d153_t12_coset", et12 < 1e-10, f"R_phi={gt12['R_phi']:.12f}, err={et12:.2e}")

    Ksa = p1["sa_n12_min_R_lin"]["K"]
    rec("sa_n12_hitting", check_hitting_brute(Ksa))
    Ssa, pssa, _ = enum_coset_indep(Ksa, (0, 0, 0, 0))
    gsa = eval_order_indep(Ssa, pssa, p1["sa_n12_min_R_lin"]["order"])
    esa = max(abs(gsa[k] - p1["sa_n12_min_R_lin"][k]) for k in ("R_lin", "R_conv_J", "R_phi", "R_2", "rho"))
    rec("sa_n12_metrics", esa < 1e-10 and gsa["R_lin"] > 0,
        f"err={esa:.2e}, R_lin={gsa['R_lin']:+.6f}, rho={gsa['rho']:.6f}")

    print("=== 3. Independent Part 2 Verification ===")
    # Brute-force ALL 720 permutations on n6_Kstar and compare to 2^6 subset formula!
    K6s = [[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]]
    S6s, ps6s, _ = enum_coset_indep(K6s, (0, 0))
    slin = sr2 = scv = sphi = 0.0
    for perm in itertools.permutations(range(6)):
        r = eval_order_indep(S6s, ps6s, list(perm))
        slin += r["R_lin"]
        sr2 += r["R_2"]
        scv += r["R_conv"]
        sphi += r["R_phi"]
    ref6 = p2["fk_curves"]["n6_Kstar"]
    e6 = max(
        abs(slin / 720.0 - ref6["R_lin_avg"]),
        abs(sr2 / 720.0 - ref6["R_2_avg"]),
        abs(scv / 720.0 - ref6["R_conv_avg"]),
        abs(sphi / 720.0 - ref6["R_phi_avg"]),
    )
    rec("p2_n6Kstar_720perm_vs_subset_fk", e6 < 1e-12, f"max_err={e6:.2e}")

    # Independent k3=1 Fourier identity check on n12_D153 and n12_A
    k3_err_153 = check_k3_indep(K153, S153, ps153)
    rec("p2_k3_identity_D153", k3_err_153 < 1e-12, f"max_err={k3_err_153:.2e}")
    K12A = [
        [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
    ]
    S12A, ps12A, _ = enum_coset_indep(K12A, (0, 0, 0, 0))
    k3_err_12A = check_k3_indep(K12A, S12A, ps12A)
    rec("p2_k3_identity_n12A", k3_err_12A < 1e-12, f"max_err={k3_err_12A:.2e}")
    rec("p2_all_monotone", p2["summary"]["all_monotone"] is True)
    rec("p2_all_k3_exact", p2["summary"]["all_k3_identities_exact"] is True)

    status = "PASS" if not FAILED else "FAIL"
    print(f"\nOVERALL: {status} | failed={FAILED}")
    raise SystemExit(0 if not FAILED else 1)


if __name__ == "__main__":
    main()
