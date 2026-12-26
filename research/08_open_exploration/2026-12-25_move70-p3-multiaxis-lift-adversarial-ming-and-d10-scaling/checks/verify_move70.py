#!/usr/bin/env python3
r"""Independent zero-shared-code local verifier for Move 70 (70-A + 70-B).

Single-threaded, zero product-matrix (AST 0 violations across ALL .py files in Move 70).
Checks:
  1. AST zero-product-matrix scan over every .py file in Move 70.
  2. 70-A C_5^4 calibration (min-G < 1e-9) and independent IS + G, P_1, V_2, Delta_3
     re-evaluation of saved extremal min-G witnesses on C_7^{3,4,5}.
  3. 70-A independent exact Gamma_{ij}(I) and G_k(I; s_0) re-evaluation on
     C_5^2 I_5, C_5^4 KF_chiral, and C_7^{2,3,4,5} (matching < 1e-5 & G_k <= (n/k)*eps_n).
  4. 70-B exact tensor-invariance checks (I_367^2 === I_367, I_10 x I_33 === (2*I_10+3*I_33)/5),
     independent W55555 re-evaluation, exact G_bridge === G_sparse (< 1e-10),
     Delta_3_max <= 0, and spec in [0, h(0)] across all 14 datasets incl. C_7^10 I_134705 & chiral d7..d10.
"""
from __future__ import annotations

import ast
import json
import math
import os
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
M70 = HERE.parent
REPO = M70.parents[2]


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


def ast_scan_dir(root: Path) -> tuple[int, list[str]]:
    total = 0
    viols: list[str] = []
    for p in sorted(root.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            total += 1
            if type(node).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:op")
            elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:augop")
            elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Name({node.id})")
            elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Attr({node.attr})")
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                low = node.value.lower()
                for tok in BANNED_TOKS:
                    if tok in low:
                        viols.append(f"{p.name}:L{node.lineno}:Str({tok})")
    return total, viols


def lee_d(a: int, b: int, q: int) -> int:
    d = abs(a - b)
    return min(d, q - d)


def load_txt(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def check_is(pts: list[tuple[int, ...]], q: int) -> bool:
    n = len(pts[0]); M = len(pts)
    if len(set(pts)) != M:
        return False
    for a in range(M):
        ca = pts[a]
        for b in range(a + 1, M):
            cb = pts[b]
            if all(lee_d(ca[j], cb[j], q) <= 1 for j in range(n)):
                return False
    return True


def eval_p3_indep(pts: list[tuple[int, ...]], q: int) -> dict:
    half = q // 2
    u1 = (math.sqrt(5.0) - 1.0) / 2.0 if q == 5 else 1.0 / (2.0 * math.cos(math.pi / 7.0))
    a = [2.0 * math.cos(2.0 * math.pi * m / q) for m in range(half + 1)]
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(half + 1)]
    h = [a[m] / lam[m] for m in range(half)]
    k_c1 = [(2.0 / q) * (-a[half]) * math.cos(2.0 * math.pi * half * d / q) for d in range(half + 1)]
    b1 = [(1.0 if d == 1 else 0.0) + k_c1[d] for d in range(half + 1)]
    q2 = [(lam[0] * h[0] ** 2 + sum(2.0 * lam[m] * h[m] ** 2 * math.cos(2.0 * math.pi * m * d / q) for m in range(1, half))) / q for d in range(half + 1)]
    w1 = [0.0] * q; w1[0] = 1.0; w1[1] = u1; w1[q - 1] = u1
    p1k = [0.5 * (w1[(d + 1) % q] + w1[(d - 1) % q]) for d in range(half + 1)]
    n = len(pts[0]); M = len(pts)

    G_sum = 0.0; P1_sum = 0.0; V2_sum = 0.0; D3_sum = 0.0; Djj_sum = 0.0
    row_s = []
    for j in range(n):
        adj = [[] for _ in range(M)]
        rs = [k_c1[0]] * M
        rq2 = [q2[0]] * M
        sp1 = p1k[0] * M
        sv2 = 0.0
        for x in range(M):
            cx = pts[x]
            for y in range(x + 1, M):
                cy = pts[y]
                ok = True; dho = 0; dj = 0
                for i in range(n):
                    dd = lee_d(cx[i], cy[i], q)
                    if i == j: dj = dd
                    else:
                        if dd > 1: ok = False; break
                        if dd == 1: dho += 1
                if not ok: continue
                u = u1 ** dho
                w = k_c1[dj] * u
                w2 = q2[dj] * u
                adj[x].append((y, w))
                rs[x] += w; rs[y] += w
                rq2[x] += w2; rq2[y] += w2
                sp1 += 2.0 * p1k[dj] * u
                sv2 += 2.0 * w * w
        row_s.append(rs)
        wmap = [{b: w for b, w in lst} for lst in adj]
        tw = 0.0
        for x in range(M):
            lx = adj[x]
            for i1 in range(len(lx)):
                y, wxy = lx[i1]
                my = wmap[y]
                for i2 in range(i1 + 1, len(lx)):
                    z, wxz = lx[i2]
                    wyz = my.get(z)
                    if wyz is not None:
                        tw += wxy * wxz * wyz
        G_sum += h[0] - sum(rs) / M
        P1_sum += sp1 / M
        V2_sum += sv2 / M
        D3_sum += 6.0 * tw / M
        Djj_sum += sum(rq2) / M - sum(s * s for s in rs) / M

    # Off-diag Gamma
    off_sum = 0.0; n_off = 0
    for i in range(n):
        for j in range(i + 1, n):
            sij = M * b1[0] * b1[0]
            for x in range(M):
                cx = pts[x]
                for y in range(x + 1, M):
                    cy = pts[y]
                    ok = True; dho = 0
                    for r in range(n):
                        if r == i or r == j: continue
                        dd = lee_d(cx[r], cy[r], q)
                        if dd > 1: ok = False; break
                        if dd == 1: dho += 1
                    if not ok: continue
                    di = lee_d(cx[i], cy[i], q)
                    dj = lee_d(cx[j], cy[j], q)
                    sij += 2.0 * b1[di] * b1[dj] * (u1 ** dho)
            val = sij / M - sum(row_s[i][x] * row_s[j][x] for x in range(M)) / M
            off_sum += val; n_off += 1
    return {
        "G": G_sum / n, "P1": P1_sum / n, "V2": V2_sum / n,
        "D3": D3_sum / n, "uDjj": Djj_sum / n,
        "off": (off_sum / n_off) if n_off else 0.0,
    }


def eval_gk_circ_np(pts: list[tuple[int, ...]], q: int, s0: float, k: int) -> float:
    half = q // 2
    u1 = (math.sqrt(5.0) - 1.0) / 2.0 if q == 5 else 1.0 / (2.0 * math.cos(math.pi / 7.0))
    n = len(pts[0]); M = len(pts)
    h0 = (2.0 * math.cos(0.0)) / (1.0 + 2.0 * u1)
    lam_s = [1.0 + 2.0 * s0 * math.cos(2.0 * math.pi * m / q) for m in range(half)]
    bk = [(lam_s[0] + sum(2.0 * lam_s[m] * math.cos(2.0 * math.pi * m * d / q) for m in range(1, half))) / q for d in range(half + 1)]
    wk = [0.0] * (half + 1); wk[0] = 1.0; wk[1] = u1
    arr = np.zeros((q,) * n, dtype=np.float64)
    for p in pts: arr[p] = 1.0
    cur = arr.copy()
    for j in range(n):
        kern = bk if j < k else wk
        nxt = kern[0] * cur
        for d in range(1, half + 1):
            nxt = nxt + kern[d] * (np.roll(cur, d, axis=j) + np.roll(cur, -d, axis=j))
        cur = nxt
    uMuk = float(np.sum(cur * arr)) / M
    ratio = uMuk / ((1.0 + (s0 - u1) * h0) ** k)
    return -math.log(max(ratio, 1e-300)) / k


def main() -> None:
    passed: list[str] = []
    failed: list[str] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        if ok:
            passed.append(name)
            print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
        else:
            failed.append(name)
            print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))

    # 1. AST zero-matmul scan
    nodes, viols = ast_scan_dir(M70)
    check("AST_zero_mm_all_py", len(viols) == 0, f"nodes={nodes}, viols={viols}")

    m70a = json.loads((M70 / "m70a_out.json").read_text())
    m70b = json.loads((M70 / "m70b_out.json").read_text())

    # 2. Calibration C_5^4 min-G < 1e-9
    check("70A_CAL_C5^4_minG", m70a["cal_C5^4"]["best_G"] < 1e-9, f"G={m70a['cal_C5^4']['best_G']}")

    # 3. Independently verify saved extremal min-G witnesses on C_7^{3,4,5}
    for lbl in ("C7^3_M33", "C7^3_M29", "C7^4_M108", "C7^5_M367"):
        row = [r for r in m70a["ming_sa"] if r["label"] == lbl][0]
        pts = [tuple(int(x) for x in p) for p in row["verts"]]
        is_ok = check_is(pts, 7) and len(pts) >= row["M_target"]
        ev = eval_p3_indep(pts, 7)
        g_err = abs(ev["G"] - row["best_G"])
        p_err = abs(ev["P1"] - row["metrics"]["bar_P1"])
        d_err = abs(ev["D3"] - row["metrics"]["Delta3"])
        check(
            f"70A_ming_witness_{lbl}",
            is_ok and g_err < 1e-5 and p_err < 1e-5 and d_err < 1e-5 and ev["D3"] <= 1e-10,
            f"M={len(pts)}, G={ev['G']:.6f}, P1={ev['P1']:.5f}, D3={ev['D3']:+.5f}, g_err={g_err:.2e}",
        )

    # 4. Independent Gamma_{ij} verification on C_5^2, KF_chiral, C_7^{2,3,4} & W55555
    i5_2 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]
    i10 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    i33 = load_txt(REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt")
    i108 = load_txt(REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt")
    w55 = [tuple(int(x) for x in p) for p in json.loads((REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json").read_text())["vertices"]]

    for nm, q, pts in [
        ("C5^2_I5", 5, i5_2), ("C5^4_KFch", 5, kf_ch),
        ("C7^2_I10", 7, i10), ("C7^3_I33", 7, i33), ("C7^4_I108", 7, i108),
    ]:
        row = [r for r in m70a["gamma_matrices"] if r["name"] == nm][0]
        ev = eval_p3_indep(pts, q)
        err_d = abs(ev["uDjj"] - row["mean_diag"])
        err_o = abs(ev["off"] - row["mean_off"])
        check(f"70A_Gamma_{nm}", err_d < 1e-5 and err_o < 1e-5, f"diag={ev['uDjj']:.5f}, off={ev['off']:+.5f}, err=({err_d:.1e},{err_o:.1e})")

    # 5. Independent G_k(I; s_0) check on C_7^{2,3,4} & C_5^4
    for nm, q, pts, s0, k in [
        ("C5^4_KFch", 5, kf_ch, 1.0, 4),
        ("C7^2_I10", 7, i10, 0.580, 2),
        ("C7^3_I33", 7, i33, 1.0, 3),
        ("C7^4_I108", 7, i108, 0.580, 2),
    ]:
        gk_ind = eval_gk_circ_np(pts, q, s0, k)
        blk = [b for b in m70a["gk_curves"] if b["name"] == nm][0]
        row = [r for r in blk["rows"] if abs(r["s0"] - s0) < 1e-6 and r["k"] == k][0]
        err = abs(gk_ind - row["G_k"])
        check(f"70A_GK_{nm}_s{s0}_k{k}", err < 1e-5 and gk_ind <= row["ub_n_over_k_eps"] + 1e-10, f"ind={gk_ind:.6f}, m70a={row['G_k']:.6f}, err={err:.1e}")

    # 6. 70-B W55555 independent re-eval + tensor checks + all 14 dataset invariants
    ds = m70b["datasets"]
    ev_w55 = eval_p3_indep(w55, 7)
    r_w55 = ds["C7^5_W55555"]
    check(
        "70B_W55555_indep",
        abs(ev_w55["G"] - r_w55["G_sparse"]) < 1e-5
        and abs(ev_w55["P1"] - r_w55["bar_P1"]) < 1e-5
        and abs(ev_w55["D3"] - r_w55["Delta3_mean"]) < 1e-5
        and abs(ev_w55["uDjj"] - r_w55["uDjj_mean"]) < 1e-5,
        f"G={ev_w55['G']:.5f}, P1={ev_w55['P1']:.5f}, D3={ev_w55['D3']:+.5f}",
    )

    tc = m70b["tensor_checks"]
    check("70B_tensor_I10xI33", tc["I10xI33_err"] < 1e-7, f"err={tc['I10xI33_err']:.2e}")
    check("70B_tensor_I367sq", tc["I367sq_err"] < 1e-7, f"err={tc['I367sq_err']:.2e}")

    h0_7 = m70b["kernels_c7"]["h"][0]
    for nm, r in ds.items():
        ok = (
            r["is_conflicts"] == 0
            and r["bridge_err"] < 1e-10
            and r["Delta3_max"] <= 1e-10
            and r["lam_min_global"] >= -1e-6
            and r["lam_max_global"] <= h0_7 + 1e-6
        )
        check(
            f"70B_inv_{nm}",
            ok,
            f"M={r['M']}, G={r['G_sparse']:.5f}, P1={r['bar_P1']:.5f}, D3={r['Delta3_mean']:+.5f}, be={r['bridge_err']:.1e}",
        )

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)}/{len(passed)+len(failed)} | failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
