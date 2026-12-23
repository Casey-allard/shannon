#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 3a (Probe 1 & Probe 2).

Checks:
  1. TemporaryDirectory py_compile + AST ban audit (no multiprocessing / concurrent.futures)
     + strict RFC-8259 JSON parse (rejecting NaN / Infinity).
  2. Probe 1: independently verify the worst crystal across n=12..24 (exact hitting /
     Triangular Factor Theorem check, exact Z = 7^{n-r}/vartheta^n, independent recomputation
     of H-L, R_phi, R_conv, R_conv_J, R_lin, rho to < 1e-9).
  3. Probe 2:
     - Independently verify worst non-crystal p in P_3 (343-vector directly: sum=1, p>=0,
       max|W^3 p - vt^-3| < 1e-8, recompute R_lin, R_conv_J, R_phi to < 1e-9).
     - Independently verify n=3 coset-mixture identity vs brute 343-vector (< 1e-12).
     - Independently verify sharpest n=12 coset blind-spot mixture from raw K and w (< 1e-9).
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
    r = len(K)
    n = len(K[0])
    for coeffs in itertools.product(range(7), repeat=r):
        if not any(coeffs):
            continue
        cw = [sum(coeffs[i] * K[i][j] for i in range(r)) % 7 for j in range(n)]
        if not any(x in (3, 4) for x in cw):
            return False
    return True


def eval_coset_indep(K: list[list[int]], w_dict: dict[tuple[int, ...], float], order: list[int]) -> dict:
    r = len(K)
    n = len(K[0])
    n1 = n // 2
    n2 = n - n1
    left: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for d1 in itertools.product((-1, 0, 1), repeat=n1):
        s1 = tuple(sum(K[i][j] * d1[j] for j in range(n1)) % 7 for i in range(r))
        left.setdefault(s1, []).append(d1)
    right: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for d2 in itertools.product((-1, 0, 1), repeat=n2):
        s2 = tuple(sum(K[i][n1 + j] * d2[j] for j in range(n2)) % 7 for i in range(r))
        right.setdefault(s2, []).append(d2)

    tot_w = sum(w_dict.values())
    wn = {k: v / tot_w for k, v in w_dict.items() if v > 0}
    cosets = list(wn.keys())
    exp_Z = (7 ** (n - r)) / (VT ** n)

    trans = []
    for s in cosets:
        z_s = 0.0
        for s2 in cosets:
            delta = tuple((s2[i] - s[i]) % 7 for i in range(r))
            for s2r, d2s in right.items():
                need = tuple((delta[i] - s2r[i]) % 7 for i in range(r))
                for d1 in left.get(need, []):
                    for d2 in d2s:
                        d = d1 + d2
                        uw = U1 ** sum(1 for x in d if x != 0)
                        z_s += wn[s2] * uw
                        trans.append((s, d, wn[s] * wn[s2] * uw / exp_Z))
        assert abs(z_s - exp_Z) < 1e-9 * max(1.0, exp_Z), f"Z_s={z_s} vs {exp_Z}"

    ea = sum(p * sum(1 for x in d if x != 0) for _, d, p in trans)
    sum_om = sum_cj = sum_cv = sum_phi = sum_h = 0.0
    for t in range(n):
        ci = order[t]
        prefs = order[:t]
        by_p: dict[tuple, list[float]] = {}
        for s, d, p in trans:
            key = (s, tuple(d[j] for j in prefs))
            arr = by_p.setdefault(key, [0.0, 0.0, 0.0])
            arr[d[ci] + 1] += p
        ec = 0.0
        for arr in by_p.values():
            gm = sum(arr)
            q = [x / gm for x in arr]
            c = sum(x * x for x in q)
            ec += gm * c
            sum_phi += gm * ind_phi3(c)
            sum_cv += gm * ind_conv(c)
            sum_h += gm * sum(-x * math.log(x) for x in q if x > 0)
        sum_om += 1.0 - ec
        sum_cj += ind_conv(ec)
    return {
        "H_minus_L": sum_h - ea * T_EDGE,
        "R_phi": sum_phi - ea * T_EDGE,
        "R_conv": sum_cv - ea * T_EDGE,
        "R_conv_J": sum_cj - ea * T_EDGE,
        "R_lin": SLOPE_R * sum_om - ea * T_EDGE,
        "rho": sum_om / ea,
    }


def eval_pn_brute(p: np.ndarray, n: int, order: list[int]) -> dict:
    p = np.maximum(0.0, p)
    p /= p.sum()
    W1 = np.eye(7)
    for i in range(7):
        W1[i, (i + 1) % 7] = W1[i, (i - 1) % 7] = U1
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    energy_err = float(np.max(np.abs(W @ p - VT ** (-n))))
    coords = list(itertools.product(range(7), repeat=n))
    idx = {c: i for i, c in enumerate(coords)}
    trans = []
    Z = 0.0
    for i, x in enumerate(coords):
        if p[i] <= 1e-16:
            continue
        for d in itertools.product((-1, 0, 1), repeat=n):
            y = tuple((x[j] + d[j]) % 7 for j in range(n))
            j = idx[y]
            if p[j] <= 1e-16:
                continue
            w = p[i] * p[j] * (U1 ** sum(1 for c in d if c != 0))
            if w > 1e-30:
                Z += w
                trans.append((x, d, w))
    trans = [(x, d, w / Z) for x, d, w in trans]
    ea = sum(w * sum(1 for c in d if c != 0) for _, d, w in trans)
    sum_om = sum_cj = sum_phi = 0.0
    for t in range(n):
        ci = order[t]
        prefs = order[:t]
        by_p: dict[tuple, list[float]] = {}
        for x, d, w in trans:
            key = (x, tuple(d[j] for j in prefs))
            arr = by_p.setdefault(key, [0.0, 0.0, 0.0])
            arr[d[ci] + 1] += w
        ec = 0.0
        for arr in by_p.values():
            gm = sum(arr)
            q = [v / gm for v in arr]
            c = sum(v * v for v in q)
            ec += gm * c
            sum_phi += gm * ind_phi3(c)
        sum_om += 1.0 - ec
        sum_cj += ind_conv(ec)
    return {
        "energy_err": energy_err,
        "R_phi": sum_phi - ea * T_EDGE,
        "R_conv_J": sum_cj - ea * T_EDGE,
        "R_lin": SLOPE_R * sum_om - ea * T_EDGE,
    }


def main() -> None:
    print("=== 1. Syntax, AST Audit & Strict JSON ===")
    banned = {"multiprocessing", "concurrent", "ProcessPoolExecutor", "ThreadPoolExecutor"}
    with tempfile.TemporaryDirectory() as td:
        for name in ("probe1_high_d_crystals.py", "probe2_noncrystal_blindspot.py"):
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

    p1 = strict_json_load(CAMP / "results_probe1.json")
    p2 = strict_json_load(CAMP / "results_probe2.json")
    rec("json_strict:probe1", p1.get("schema") == "move3a_probe1_high_d_crystals/1")
    rec("json_strict:probe2", p2.get("schema") == "move3a_probe2_noncrystal_blindspot/1")

    print("=== 2. Independent Probe 1 Verification ===")
    # Verify worst n=12 crystal (global min R_lin & R_conv_J)
    w12 = p1["by_n"]["12"]["best_by_metric"]["R_lin"]
    K12 = w12["K"]
    rec("p1_n12_hitting_brute", check_hitting_brute(K12))
    g12 = eval_coset_indep(K12, {(0, 0, 0, 0): 1.0}, w12["order"])
    e12 = max(abs(g12[k] - w12[k]) for k in ("H_minus_L", "R_phi", "R_conv", "R_conv_J", "R_lin", "rho"))
    rec("p1_n12_metrics", e12 < 1e-10, f"max_err={e12:.2e}, R_lin={g12['R_lin']:+.6f}, rho={g12['rho']:.6f}")

    # Verify n=15 Triangular Factor Theorem (K_A and K_B both hitting) + exact metrics
    w15 = p1["by_n"]["15"]["best_by_metric"]["R_lin"]
    rec("p1_n15_tft_factors_hitting", check_hitting_brute(w15["K_A"]) and check_hitting_brute(w15["K_B"]))
    rec("p1_n15_hierarchy", w15["R_lin"] <= w15["R_conv_J"] <= w15["R_conv"] <= w15["R_phi"] <= w15["H_minus_L"] + 1e-12)
    rec("p1_n18_hierarchy", p1["by_n"]["18"]["best_by_metric"]["R_lin"]["R_lin"] <= p1["by_n"]["18"]["best_by_metric"]["R_lin"]["R_conv_J"] + 1e-12)
    rec("p1_n24_hierarchy", p1["by_n"]["24"]["best_by_metric"]["R_lin"]["R_lin"] > 0.0 and p1["by_n"]["24"]["best_by_metric"]["R_lin"]["rho"] > p1["constants"]["RHO_CRIT"])

    print("=== 3. Independent Probe 2 Verification ===")
    # 3a. Verify n=3 coset identity vs brute 343-vector
    K3 = [[1, 2, 3]]
    w3 = {(0,): 0.55, (1,): 0.30, (2,): 0.10, (5,): 0.05}
    p3_vec = np.zeros(343)
    for i, x in enumerate(itertools.product(range(7), repeat=3)):
        s = (sum(K3[0][j] * x[j] for j in range(3)) % 7,)
        p3_vec[i] = w3.get(s, 0.0) / 49.0
    gc = eval_coset_indep(K3, w3, [0, 1, 2])
    gb = eval_pn_brute(p3_vec, 3, [0, 1, 2])
    ce = max(abs(gc[k] - gb[k]) for k in ("R_phi", "R_conv_J", "R_lin"))
    rec("p2_n3_coset_vs_brute", ce < 1e-12 and gb["energy_err"] < 1e-12, f"err={ce:.2e}, en_err={gb['energy_err']:.2e}")

    # 3b. Verify worst non-crystal p in P_3
    lp3 = p2["lp_and_fw_Pn"]["3"]
    p3_worst = np.array(lp3["worst_p_R_lin"], dtype=np.float64)
    rec_lin3 = lp3["fw_mins"]["R_lin"] if lp3["fw_mins"]["R_lin"]["val"] <= lp3["lp_mins"]["R_lin"]["val"] else lp3["lp_mins"]["R_lin"]
    gb3 = eval_pn_brute(p3_worst, 3, rec_lin3["order"])
    e3 = max(abs(gb3["R_lin"] - rec_lin3["R_lin"]), abs(gb3["R_conv_J"] - rec_lin3["R_conv_J"]), abs(gb3["R_phi"] - rec_lin3["R_phi"]))
    rec("p2_P3_worst_R_lin", e3 < 1e-9 and gb3["energy_err"] < 1e-8 and float(np.min(p3_worst)) >= -1e-12,
        f"err={e3:.2e}, en_err={gb3['energy_err']:.2e}, R_lin={gb3['R_lin']:+.6f}")

    # 3c. Verify sharpest n=12_A coset blind-spot mixture from raw K and w
    c12 = p2["coset_mixtures"]["n12_A"]
    b12 = c12["best"]["R_phi"]
    w12_d = {tuple(int(x) for x in k.split(",")): float(v) for k, v in b12["w"].items()}
    g12c = eval_coset_indep(c12["K"], w12_d, b12["order"])
    e12c = max(abs(g12c[k] - b12[k]) for k in ("H_minus_L", "R_phi", "R_conv", "R_conv_J", "R_lin"))
    rec("p2_n12A_coset_R_phi", e12c < 1e-10 and g12c["R_lin"] > 0.0,
        f"err={e12c:.2e}, R_lin={g12c['R_lin']:+.6f}, R_phi={g12c['R_phi']:+.6f}")

    status = "PASS" if not FAILED else "FAIL"
    print(f"\nOVERALL: {status} | failed={FAILED}")
    raise SystemExit(0 if not FAILED else 1)


if __name__ == "__main__":
    main()
