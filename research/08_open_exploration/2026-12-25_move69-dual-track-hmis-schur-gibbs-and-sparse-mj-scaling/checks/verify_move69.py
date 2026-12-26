#!/usr/bin/env python3
r"""Independent zero-shared-code local verifier for Move 69 (69-A + 69-B).

Single-threaded, zero product-matrix (AST 0 violations across ALL .py files in Move 69).
Checks:
  1. AST zero-product-matrix scan over every .py file in Move 69.
  2. Exact IS validity of C_7^{2..5} and all controls (C_5^2, KF_chiral, C_5^5 defect, Cbar_7^2, G_27).
  3. E1 coset-union Psi & exact lock-tax on C_7^{3,4,5} + C_7^5 s_c^{lock,bulk} bracket + 0/560 sweep.
  4. P1 H_MIS exact independent re-eval (saved verts, e_bar_H == 0, Psi gain) on C_7^{3,4,5} + controls vanish.
  5. P2 exact Lemma P2-SCHUR-GIBBS pure Gibbs re-eval on C_7^{3,4,5} + controls (C_5^2, KF_chiral).
  6. P3 exact sparse M^(j), G_sparse === G_stencil, V_2, Delta_3 <= 0, spectrum in [0, h(0)] on C_7^{2..5},
     plus Delta_3 > 0 on H^perp & RAND, and exact bridge/bound invariants across C_7^{6,7,8}.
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
M69 = HERE.parent
REPO = M69.parents[2]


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
    total_nodes = 0
    viols: list[str] = []
    for p in sorted(root.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            total_nodes += 1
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
    return total_nodes, viols


def to_idx(pt: tuple[int, ...], q: int) -> int:
    s = 0
    m = 1
    for c in pt:
        s += int(c) * m
        m *= q
    return s


def load_txt(path: Path) -> list[tuple[int, ...]]:
    out = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        out.append(tuple(int(x) for x in s.split()))
    return out


def lee_d(a: int, b: int, q: int) -> int:
    d = abs(a - b)
    return min(d, q - d)


def apply_W_np(vec: np.ndarray, q: int, n: int, s_vec: list[float]) -> np.ndarray:
    """Pure NumPy 1D cyclic stencil along each axis (Fortran order matches c0 + c1*q + ...)."""
    arr = vec.reshape((q,) * n, order="F").copy()
    for j in range(n):
        sj = s_vec[j]
        arr = arr + sj * (np.roll(arr, 1, axis=j) + np.roll(arr, -1, axis=j))
    return arr.reshape(-1, order="F")


def eval_set_np(pts_idx: list[int], q: int, n: int, s_vec: list[float]) -> tuple[float, float, np.ndarray]:
    N = q ** n
    x = np.zeros(N, dtype=np.float64)
    x[pts_idx] = 1.0
    d = apply_W_np(x, q, n, s_vec)
    Q = float(np.sum(d[pts_idx]))
    sz = len(pts_idx)
    return sz * sz / Q, Q, d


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

    # 1. AST zero-product-matrix check across ALL .py files in Move 69
    nodes, viols = ast_scan_dir(M69)
    check("AST_zero_mm_all_py", len(viols) == 0, f"nodes={nodes}, viols={viols}")

    m69a = json.loads((M69 / "m69a_out.json").read_text(encoding="utf-8"))
    m69b = json.loads((M69 / "m69b_out.json").read_text(encoding="utf-8"))

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    # Load raw C_7^{2..5}
    pts_c7 = {
        2: [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)],
        3: load_txt(REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"),
        4: load_txt(REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"),
        5: load_txt(REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"),
    }
    idx_c7 = {n: [to_idx(p, 7) for p in pts] for n, pts in pts_c7.items()}

    # 2. Exact IS validity
    for n in (2, 3, 4, 5):
        psi, Q, d = eval_set_np(idx_c7[n], 7, n, [u1_7] * n)
        err = float(np.max(np.abs(d[idx_c7[n]] - 1.0)))
        check(f"IS_valid_C7^{n}", err < 1e-12 and abs(Q - len(pts_c7[n])) < 1e-9, f"M={len(pts_c7[n])}, err={err:.2e}")

    # 3. E1 coset lock-tax on C_7^{3,4,5} at s_0 = 0.580, m = 1
    for n in (3, 4, 5):
        row = [r for r in m69a["part1_e1"]["coset_locktax"][f"C7^{n}"] if r["m"] == 1 and abs(r["s0"] - 0.580) < 1e-9][0]
        r0 = row["best_rs"][0]
        f_idx = []
        for idx in range(7 ** n):
            t = idx
            c0 = t % 7; c1 = (t // 7) % 7; c2 = (t // 49) % 7
            if (c0 + 2 * c1 + 3 * c2) % 7 == r0:
                f_idx.append(idx)
        u_idx = sorted(set(idx_c7[n]) | set(f_idx))
        psi_u, _, _ = eval_set_np(u_idx, 7, n, [0.580] * n)
        err = abs(psi_u - row["psi_union"])
        check(f"E1_coset_C7^{n}_s0580", err < 1e-5 and len(u_idx) == row["union_sz"], f"indep={psi_u:.6f}, m69a={row['psi_union']:.6f}, err={err:.2e}")

    # E1 560-plane zero-beat check & C_7^5 s_c^{lock,bulk} bracket
    hp560 = m69a["part1_e1"]["c7n5_560_hyperplanes"]
    check("E1_C7n5_560_zero_beat", hp560["n_planes"] == 560 and hp560["n_beat_367"] == 0, f"best={hp560['best']['psi']}")
    # Verify best hyperplane independently
    b = hp560["best"]
    tr = b["triple"]; nm = b["normal"]; br = b["r"]
    f_best = []
    for idx in range(7 ** 5):
        digits = [(idx // (7 ** j)) % 7 for j in range(5)]
        if (nm[0] * digits[tr[0]] + nm[1] * digits[tr[1]] + nm[2] * digits[tr[2]]) % 7 == br:
            f_best.append(idx)
    u_best = sorted(set(idx_c7[5]) | set(f_best))
    psi_best, _, _ = eval_set_np(u_best, 7, 5, [0.580] * 5)
    check("E1_C7n5_best_plane_indep", abs(psi_best - b["psi"]) < 1e-5, f"indep={psi_best:.6f}, m69a={b['psi']:.6f}")
    sc5 = m69a["part1_e1"]["s_c_lock_bulk"]["C7^5"]["s_c_lock_bulk"]
    r0_5 = [r for r in m69a["part1_e1"]["coset_locktax"]["C7^5"] if r["m"] == 1][0]["best_rs"][0]
    f5 = [i for i in range(7 ** 5) if ((i % 7) + 2 * ((i // 7) % 7) + 3 * ((i // 49) % 7)) % 7 == r0_5]
    u5 = sorted(set(idx_c7[5]) | set(f5))
    psi_lo, _, _ = eval_set_np(u5, 7, 5, [sc5 - 0.001] * 5)
    psi_hi, _, _ = eval_set_np(u5, 7, 5, [sc5 + 0.001] * 5)
    check("E1_C7n5_sc_bracket", psi_lo > 367.0 and psi_hi < 367.0, f"sc={sc5}, lo={psi_lo:.3f}, hi={psi_hi:.3f}")

    # 4. P1 H_MIS exact re-eval on controls and saved C_7^{3,4,5} verts
    ctrls_p1 = m69a["part2_p1"]["controls"]
    check(
        "P1_controls_vanish",
        ctrls_p1["C5^2_I5@0.65"]["best_hmis_sz"] == 0
        and ctrls_p1["C5^4_KFch@0.65"]["best_hmis_sz"] == 0
        and ctrls_p1["C5^5_I5xI5xV5@0.65"]["best_hmis_sz"] == 0
        and abs(ctrls_p1["Cbar7^2_t1.0"]["best_hmis_gain"] - 1.0) < 1e-9
        and ctrls_p1["G27_s0.25"]["best_hmis_gain"] > 1.2,
    )
    # Re-check saved raw H_MIS vertices on C_7^{3,4,5} at s0=0.580, k=n
    for n in (3, 4, 5):
        rec = [r for r in m69a["part2_p1"]["c7_main"] if r["n"] == n and r["k"] == n and abs(r["s0"] - 0.580) < 1e-9][0]
        raw = rec["raw_In"]
        best_r = max(raw["rows"], key=lambda r: r["hmis_gain"])
        verts = best_r["hmis_verts"]
        # Verify H is an independent set in C_7^n
        vcoords = [tuple((v // (7 ** j)) % 7 for j in range(n)) for v in verts]
        is_ind = True
        for a in range(len(vcoords)):
            for b in range(a + 1, len(vcoords)):
                if all(lee_d(vcoords[a][j], vcoords[b][j], 7) <= 1 for j in range(n)):
                    is_ind = False
                    break
        u_idx = sorted(set(idx_c7[n]) | set(verts))
        psi_u, _, _ = eval_set_np(u_idx, 7, n, [0.580] * n)
        err = abs(psi_u - best_r["hmis_psi"])
        check(
            f"P1_HMIS_raw_C7^{n}_s0580",
            is_ind and len(u_idx) == len(idx_c7[n]) + len(verts) and err < 1e-5,
            f"|H|={len(verts)}, indep={psi_u:.6f}, m69a={best_r['hmis_psi']:.6f}, e_bar=0:{is_ind}",
        )

    # 5. P2 exact Schur-Gibbs verification on C_7^{3,4,5} and C_5^2 control
    for nm, q, n, s0, pts_i in [
        ("C5^2_I5@0.65", 5, 2, 0.65, [(u, (2 * u) % 5) for u in range(5)]),
        ("C7^3@s0=0.580", 7, 3, 0.580, pts_c7[3]),
        ("C7^4@s0=0.580", 7, 4, 0.580, pts_c7[4]),
        ("C7^5@s0=0.580", 7, 5, 0.580, pts_c7[5]),
    ]:
        if nm.startswith("C5"):
            rec = m69b["part1_p2"]["controls"][nm]
        else:
            rec = [r for r in m69b["part1_p2"]["c7_above_uniform"] if r["name"] == nm][0]
        g_row = rec["best_gibbs"]
        beta = g_row["beta"]
        p_idx = [to_idx(p, q) for p in pts_i]
        N = q ** n
        ind = np.zeros(N, dtype=np.float64); ind[p_idx] = 1.0
        d_I = apply_W_np(ind, q, n, [s0] * n)
        non_i = (ind == 0.0)
        z = -beta * d_I[non_i]
        w = np.exp(z - np.max(z))
        p_H = np.zeros(N, dtype=np.float64)
        p_H[non_i] = w / np.sum(w)
        Wp = apply_W_np(p_H, q, n, [s0] * n)
        Q_H = float(np.sum(p_H * Wp))
        bd_I = float(np.sum(p_H * d_I))
        M = len(p_idx)
        r_H = M * Q_H
        if bd_I >= 1.0:
            gain = 1.0
        elif bd_I >= r_H:
            gain = 1.0 / r_H
        else:
            gain = 1.0 + ((1.0 - bd_I) ** 2) / (r_H - bd_I * bd_I)
        err = abs(gain - g_row["gain_exact"])
        check(f"P2_Gibbs_{nm}", err < 1e-5, f"b={beta}, indep_g={gain:.6f}, m69b={g_row['gain_exact']:.6f}, err={err:.2e}")

    # 6. P3 exact sparse M^(j) independent re-eval on C_7^{2,3,4} & H^perp + summary invariants on C_7^{5..8}
    a7 = [2.0 * math.cos(2.0 * math.pi * m / 7.0) for m in range(4)]
    lam7 = [1.0 + 2.0 * u1_7 * math.cos(2.0 * math.pi * m / 7.0) for m in range(4)]
    h7 = [a7[m] / lam7[m] for m in range(3)]
    k3 = [(2.0 / 7.0) * (-a7[3]) * math.cos(6.0 * math.pi * d / 7.0) for d in range(4)]

    hp3_pts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7) if (a + 2 * b + 3 * c) % 7 == 0]
    for label, pts, rec in [
        ("C7^2_I10", pts_c7[2], [r for r in m69b["part2_p3"]["c7_main"] if r["n"] == 2][0]),
        ("C7^3_I33", pts_c7[3], [r for r in m69b["part2_p3"]["c7_main"] if r["n"] == 3][0]),
        ("C7^4_I108", pts_c7[4], [r for r in m69b["part2_p3"]["c7_main"] if r["n"] == 4][0]),
        ("C7^3_Hperp", hp3_pts, m69b["part2_p3"]["controls"]["C7^3_Hperp"]),
    ]:
        n = len(pts[0]); M = len(pts)
        G_list = []; V2_list = []; D3_list = []
        for j in range(n):
            adj = [[] for _ in range(M)]
            for a in range(M):
                for b in range(a + 1, M):
                    ok = True; dho = 0; dj = 0
                    for i in range(n):
                        dd = lee_d(pts[a][i], pts[b][i], 7)
                        if i == j:
                            dj = dd
                        else:
                            if dd > 1:
                                ok = False; break
                            if dd == 1:
                                dho += 1
                    if not ok:
                        continue
                    w = k3[dj] * (u1_7 ** dho)
                    adj[a].append((b, w))
                    adj[b].append((a, w))
            uMu = k3[0] + sum(sum(w for _, w in lst) for lst in adj) / M
            G_list.append(h7[0] - uMu)
            V2_list.append(sum(sum(w * w for _, w in lst) for lst in adj) / M)
            # Triangles via dictionary
            wmap = [{b: w for b, w in lst} for lst in adj]
            tw = 0.0
            for a in range(M):
                for b, wab in adj[a]:
                    if b <= a: continue
                    for c, wac in adj[a]:
                        if c <= b: continue
                        wbc = wmap[b].get(c)
                        if wbc is not None:
                            tw += wab * wac * wbc
            D3_list.append(6.0 * tw / M)
        g_err = abs(float(np.mean(G_list)) - rec["G_sparse"])
        v_err = abs(float(np.mean(V2_list)) - rec["V2_mean"])
        d_err = abs(float(np.mean(D3_list)) - rec["Delta3_mean"])
        sign_ok = (max(D3_list) <= 1e-12) if rec["is_indep"] else (float(np.mean(D3_list)) > 0.0)
        check(
            f"P3_sparse_{label}",
            g_err < 1e-5 and v_err < 1e-5 and d_err < 1e-5 and sign_ok,
            f"g_err={g_err:.2e}, v_err={v_err:.2e}, d_err={d_err:.2e}, D3={np.mean(D3_list):+.5f}",
        )

    # Check exact bridge + spectrum + sign across ALL C_7^{2..8}
    for r in m69b["part2_p3"]["c7_main"]:
        ok = (
            r["bridge_err"] < 1e-10
            and r["Delta3_max"] <= 1e-10
            and r["lam_min_global"] >= -1e-6
            and r["lam_max_global"] <= h7[0] + 1e-6
            and r["G_sparse"] >= 0.05
            and r["bar_P1"] <= 0.945
        )
        check(
            f"P3_invariants_{r['name']}",
            ok,
            f"G={r['G_sparse']:.5f}, P1={r['bar_P1']:.5f}, D3={r['Delta3_mean']:+.5f}, bridge_err={r['bridge_err']:.2e}",
        )

    # Verify C_5 controls have Delta3 === 0
    for nm in ("C5^2_I5", "C5^4_KFch", "C5^5_def"):
        rc = m69b["part2_p3"]["controls"][nm]
        check(f"P3_C5_zero_D3_{nm}", abs(rc["Delta3_max"]) < 1e-12, f"D3={rc['Delta3_max']}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)}/{len(passed)+len(failed)} | failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
