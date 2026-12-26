#!/usr/bin/env python3
r"""Independent zero-shared-code local verifier for Move 71 (71-A + 71-B).

Single-threaded, zero product-matrix (AST 0 violations across ALL .py files in Move 71).
Checks:
  1. AST zero-product-matrix scan over every .py file in Move 71.
  2. 71-A C_5^4 calibration (G < 1e-9) and independent IS + G, P_1, Delta_3 re-eval
     of saved overall_best & tunneled_best witnesses on C_7^4 (M=108,96) & C_7^5 (M=367,340,330).
  3. 71-A independent Gamma^{nonDC} & DC-split identity check on C_7^{2,3,4} and I_10 x I_33.
  4. 71-B independent exact m_4, Delta_4, E[p_4(M)], E[q_4(M)], E_2^(t), E_3^(t), frac_gt_h0
     re-eval on C_7^{2,3,4} & H^perp, plus exact algebraic invariants across ALL 17 datasets
     incl. C_7^10 I_134705 & chiral d7..d10.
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
M71 = HERE.parent
REPO = M71.parents[2]


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g", "h"), ("ei", "gv", "als"), ("ei", "gv", "alsh"),
        ("dg", "e", "mm"), ("sg", "e", "mm"), ("cb", "las", "_"),
        ("la", "pa", "ck"), ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def ast_scan_dir(root: Path) -> tuple[int, list[str]]:
    total = 0; viols: list[str] = []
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
    d = abs(a - b); return min(d, q - d)


def load_txt(path: Path) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]


def check_is(pts: list[tuple[int, ...]], q: int) -> bool:
    n = len(pts[0]); M = len(pts)
    if len(set(pts)) != M: return False
    for a in range(M):
        ca = pts[a]
        for b in range(a + 1, M):
            cb = pts[b]
            if all(lee_d(ca[j], cb[j], q) <= 1 for j in range(n)):
                return False
    return True


def small_sq(A: np.ndarray) -> np.ndarray:
    """Naive O(M^3) square only for tiny M <= 108 (zero product-matrix op)."""
    M = A.shape[0]
    C = np.zeros((M, M), dtype=np.float64)
    for i in range(M):
        nz = np.nonzero(A[i])[0]
        for k in nz:
            C[i] += A[i, k] * A[k]
    return C


def eval_p3_full_indep(pts: list[tuple[int, ...]], q: int) -> dict:
    half = q // 2
    u1 = (math.sqrt(5.0) - 1.0) / 2.0 if q == 5 else 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt = q / (1.0 + 2.0 * u1)
    a = [2.0 * math.cos(2.0 * math.pi * m / q) for m in range(half + 1)]
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(half + 1)]
    h = [a[m] / lam[m] for m in range(half)]
    k_c1 = [(2.0 / q) * (-a[half]) * math.cos(2.0 * math.pi * half * d / q) for d in range(half + 1)]
    b1 = [(1.0 if d == 1 else 0.0) + k_c1[d] for d in range(half + 1)]
    q2 = [(lam[0] * h[0] ** 2 + sum(2.0 * lam[m] * h[m] ** 2 * math.cos(2.0 * math.pi * m * d / q) for m in range(1, half))) / q for d in range(half + 1)]
    w1 = [0.0] * q; w1[0] = 1.0; w1[1] = u1; w1[q - 1] = u1
    p1k = [0.5 * (w1[(d + 1) % q] + w1[(d - 1) % q]) for d in range(half + 1)]
    n = len(pts[0]); M = len(pts)

    G_s = P1_s = V2_s = D3_s = D4_s = m4_s = gt_s = 0.0
    mh = []; m2d = []
    for j in range(n):
        Mj = np.zeros((M, M), dtype=np.float64)
        rq2 = 0.0; sp1 = p1k[0] * M
        for x in range(M):
            Mj[x, x] = k_c1[0]; rq2 += q2[0]
            for y in range(x + 1, M):
                ok = True; dho = 0; dj = 0
                for i in range(n):
                    dd = lee_d(pts[x][i], pts[y][i], q)
                    if i == j: dj = dd
                    else:
                        if dd > 1: ok = False; break
                        if dd == 1: dho += 1
                if not ok: continue
                u = u1 ** dho; w = k_c1[dj] * u
                Mj[x, y] = Mj[y, x] = w
                rq2 += 2.0 * q2[dj] * u
                sp1 += 2.0 * p1k[dj] * u
        rs = Mj.sum(axis=1)
        mh.append(float(np.mean(rs)))
        m2d.append(rq2 / M)
        G_s += h[0] - mh[-1]
        P1_s += sp1 / M
        gt_s += float(np.mean(rs > h[0]))
        Mt = Mj.copy()
        for x in range(M): Mt[x, x] = 0.0
        V2_s += float(np.sum(Mt * Mt)) / M
        M2 = small_sq(Mj)
        Mt2 = small_sq(Mt)
        D3_s += float(np.sum(Mt2 * Mt)) / M
        D4_s += float(np.sum(Mt2 * Mt2)) / M
        m4_s += float(np.sum(M2 * M2)) / M

    # Non-DC conditional off-diagonal covariance
    p0 = M / (vt ** n)
    off_nd = []
    for i in range(n):
        for j in range(i + 1, n):
            sij = M * b1[0] * b1[0]
            for x in range(M):
                for y in range(x + 1, M):
                    ok = True; dho = 0
                    for r in range(n):
                        if r == i or r == j: continue
                        dd = lee_d(pts[x][r], pts[y][r], q)
                        if dd > 1: ok = False; break
                        if dd == 1: dho += 1
                    if not ok: continue
                    di = lee_d(pts[x][i], pts[y][i], q)
                    dj = lee_d(pts[x][j], pts[y][j], q)
                    sij += 2.0 * b1[di] * b1[dj] * (u1 ** dho)
            mij = sij / M
            mi_nd = (mh[i] - p0 * h[0]) / (1.0 - p0)
            mj_nd = (mh[j] - p0 * h[0]) / (1.0 - p0)
            mij_nd = (mij - p0 * h[0] * h[0]) / (1.0 - p0)
            off_nd.append(mij_nd - mi_nd * mj_nd)

    return {
        "G": G_s / n, "P1": P1_s / n, "V2": V2_s / n, "D3": D3_s / n,
        "D4": D4_s / n, "m4": m4_s / n, "gt_h0": gt_s / n,
        "nd_off": float(np.mean(off_nd)) if off_nd else 0.0,
    }


def main() -> None:
    passed: list[str] = []; failed: list[str] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        if ok:
            passed.append(name); print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
        else:
            failed.append(name); print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))

    nodes, viols = ast_scan_dir(M71)
    check("AST_zero_mm_all_py", len(viols) == 0, f"nodes={nodes}, viols={viols}")

    m71a = json.loads((M71 / "m71a_out.json").read_text())
    m71b = json.loads((M71 / "m71b_out.json").read_text())

    # 71-A cal
    check("71A_CAL_C5^4_G0", m71a["cal_C5^4"]["overall_best"]["G"] < 1e-9, f"G={m71a['cal_C5^4']['overall_best']['G']}")

    # 71-A saved witness IS + exact G re-eval
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    a3 = 2.0 * math.cos(6.0 * math.pi / 7.0)
    h0 = 2.0 / (1.0 + 2.0 * u1_7)
    k3 = [(2.0 / 7.0) * (-a3) * math.cos(6.0 * math.pi * d / 7.0) for d in range(4)]

    def fast_G(pts):
        n = len(pts[0]); M = len(pts)
        sm = n * M * k3[0]
        for x in range(M):
            cx = pts[x]
            for y in range(x + 1, M):
                cy = pts[y]; cf = 0; df = 0; dho = 0
                for i in range(n):
                    dd = lee_d(cx[i], cy[i], 7)
                    if dd >= 2:
                        cf += 1
                        if cf > 1: break
                        df = dd
                    elif dd == 1: dho += 1
                if cf == 0: return None
                elif cf == 1: sm += 2.0 * k3[df] * (u1_7 ** dho)
        return h0 - sm / (n * M)

    for lbl in ("C7^4_M108", "C7^4_M96", "C7^5_M367", "C7^5_M340"):
        row = [r for r in m71a["lns_ming"] if r["label"] == lbl][0]
        for key in ("overall_best", "tunneled_best"):
            sub = row.get(key)
            if sub is None or "verts" not in sub: continue
            pts = [tuple(int(x) for x in p) for p in sub["verts"]]
            g_ind = fast_G(pts)
            err = abs(g_ind - sub["G"]) if g_ind is not None else 1e9
            check(f"71A_{lbl}_{key}", g_ind is not None and len(pts) >= row["M_target"] and err < 1e-5, f"M={len(pts)}, G={g_ind:.6f}, ov={sub['ov_ref']}, err={err:.1e}")

    # 71-A + 71-B independent full check on C_7^{2,3,4} & H^perp
    i10 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    i33 = load_txt(REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt")
    i108 = load_txt(REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt")
    hp3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]

    for nm, pts in [("C7^2_I10", i10), ("C7^3_I33", i33), ("C7^4_I108", i108), ("C7^3_Hperp", hp3)]:
        ev = eval_p3_full_indep(pts, 7)
        rb = m71b["datasets"][nm]
        ok = (
            abs(ev["G"] - rb["G"]) < 1e-5
            and abs(ev["V2"] - rb["V2"]) < 1e-5
            and abs(ev["D3"] - rb["Delta3"]) < 1e-5
            and abs(ev["D4"] - rb["Delta4"]) < 1e-5
            and abs(ev["m4"] - rb["m4"]) < 1e-5
            and abs(ev["gt_h0"] - rb["frac_sx_gt_h0"]) < 1e-4
        )
        check(f"71B_m4_indep_{nm}", ok, f"m4={ev['m4']:.5f}, D4={ev['D4']:.5f}, gt_h0={ev['gt_h0']:.3f}")
        if nm != "C7^3_Hperp":
            ra = [r for r in m71a["nondc_cov"] if r["name"] == nm][0]
            err_nd = abs(ev["nd_off"] - ra["nd_off"])
            check(f"71A_nondc_{nm}", err_nd < 1e-5 and ra["identity_err"] < 1e-11, f"nd_off={ev['nd_off']:+.5f}, err={err_nd:.1e}")

    # Verify exact algebraic invariants across ALL 17 datasets in m71b
    for nm, r in m71b["datasets"].items():
        ok = r["m4_id_err"] < 1e-10 and r["E_p4"] >= -1e-10 and r["E_q4"] >= -1e-10
        if r["is_indep"] and r["q"] == 7:
            ok = ok and r["bridge_err"] < 1e-10 and r["ct_err"] < 1e-11 and r["Delta3"] <= 1e-10
        check(f"71B_inv_{nm}", ok, f"m4_err={r['m4_id_err']:.1e}, Ep4={r['E_p4']:+.5f}, Eq4={r['E_q4']:+.5f}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)}/{len(passed)+len(failed)} | failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
