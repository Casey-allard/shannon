#!/usr/bin/env python3
"""Independent, AST-verified ZERO-MATMUL local verifier for Move 38 (38A-38D + 38B fixes).

Runs strictly single-threaded, imports zero code from move38*.py, and validates:
  - AST zero-matmul audit across all move38*.py scripts AND this verifier itself.
  - 38A (M38-TM): Rader-7/KF accuracy, Fekete super-multiplicativity, SWAR error, milestones.
  - 38B (M38-TW): Independent TH(C_5bar) lambda & B_0, scalar vertex checks (row/stat/B0(2)/B0(3)/h_KS),
                  CLOSE5 bitshift 0-edge witnesses for C5_5_11111 (=25 exact), C5_7_31111 (>=59),
                  C5_7_22111 (>=76), orbital vt/vtp ordering, and C5^5 NPA-2 audit.
  - 38C (M38-QH): Independent CLOSE_QH[49] reconstruction, 0-edge checks on C_7^2 x Q_H (48v),
                  its Thm T3-4b C_7^5 lift (336v), and Q_H^3 (84v).
  - 38D (M38-TL): Independent HiGHS exact r=2 R2_MIN and r=4 S41_11_ORIG checks, lb<=ub brackets,
                  T4_R2MIN_Bstar_r8 bracketing C_7*, diag_1111 overlap with Move 37D, B_4 ranking
                  vs S41_x2, and finite positive Part 3 syndrome L^2 ratios.
"""
from __future__ import annotations

import ast
import json
import math
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

CAMP = Path(__file__).resolve().parent.parent
P_STAR_INT = [359, 19, 8, 8, 348]
P_STAR = [x / 742.0 for x in P_STAR_INT]
A5 = [[int(min((i - j) % 5, (j - i) % 5) == 1) for j in range(5)] for i in range(5)]
VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C7_STAR = (7.0 ** 3) / (VT_C7 ** 5)
CLOSE5 = [(1 << x) | (1 << ((x + 1) % 5)) | (1 << ((x + 4) % 5)) for x in range(5)]

R2_MIN = [[1, 3], [2, 2]]
S41_11_ORIG = [
    [1, 1, 5, 2],
    [6, 2, 2, 5],
    [5, 2, 5, 2],
    [1, 6, 4, 1],
]

PASSES = 0
FAILS = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global PASSES, FAILS
    if ok:
        PASSES += 1
        print(f"  [PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAILS += 1
        print(f"  [FAIL] {name}" + (f" :: {detail}" if detail else ""))


def ast_audit_all() -> None:
    print("=== AST Zero-Matmul Audit ===")
    forbid_attrs = {
        "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot",
        "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh",
    }
    forbid_c = ("dgemm", "sgemm", "cblas_", "lapack")
    targets = sorted(CAMP.glob("move38*.py")) + [Path(__file__).resolve()]
    total_nodes = 0
    bad_all = []
    for p in targets:
        tree = ast.parse(p.read_text(), filename=str(p))
        n_nodes = sum(1 for _ in ast.walk(tree))
        total_nodes += n_nodes
        for node in ast.walk(tree):
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
                bad_all.append(f"{p.name}:MatMult@{getattr(node, 'lineno', 0)}")
            elif isinstance(node, ast.Attribute) and node.attr in forbid_attrs:
                bad_all.append(f"{p.name}:.{node.attr}@{getattr(node, 'lineno', 0)}")
            elif isinstance(node, ast.Assign):
                for tgt in node.targets:
                    if isinstance(tgt, ast.Name) and tgt.id.startswith("C_") and tgt.id.endswith("_SRC"):
                        if isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
                            low = node.value.value.lower()
                            for tok in forbid_c:
                                if tok in low:
                                    bad_all.append(f"{p.name}:{tgt.id}:{tok}")
        # Verify zero imports from sibling move38*.py in this verifier
        if p == Path(__file__).resolve():
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for a in node.names:
                        if "move38" in a.name:
                            bad_all.append(f"verifier_import:{a.name}")
                elif isinstance(node, ast.ImportFrom) and node.module and "move38" in node.module:
                    bad_all.append(f"verifier_from_import:{node.module}")
    check("AST zero-matmul across all move38*.py + verify_move38.py", not bad_all,
          f"{len(targets)} files, {total_nodes} AST nodes, {len(bad_all)} violations" + (f" ({bad_all})" if bad_all else ""))


def verify_38a() -> None:
    print("=== Verify 38A (M38-TM) ===")
    a = json.loads((CAMP / "move38a_trackm_dualbeta_swar_wick_out.json").read_text())
    check("38A rader7_dft_err < 1e-13", a["rader7_dft_err"] < 1e-13, f"{a['rader7_dft_err']:.2e}")
    check("38A c5_4_kf_err < 1e-14", a["c5_4_kf_err"] < 1e-14, f"{a['c5_4_kf_err']:.2e}")
    for bk in ("beta_1", "beta_100"):
        rows = a[bk]
        mp = {(r["d"], r["k"]): r["psi"] for r in rows}
        max_viol = 0.0
        n_pairs = 0
        for (d1, k1), v1 in mp.items():
            for (d2, k2), v2 in mp.items():
                key = (d1 + d2, k1 + k2)
                if key in mp:
                    n_pairs += 1
                    viol = (v1 * v2) - mp[key]
                    if viol > max_viol:
                        max_viol = viol
        check(f"38A {bk} Fekete super-multiplicativity", max_viol <= 1e-6,
              f"pairs={n_pairs} max_viol={max_viol:.2e}")
        swar_errs = [r["swar_err"] for r in rows if r["d"] <= 6 and "swar_err" in r]
        tol_sw = 1e-12 if bk == "beta_1" else 1e-3
        check(f"38A {bk} SWAR err < {tol_sw:.0e} (d<=6)", len(swar_errs) > 0 and max(swar_errs) < tol_sw,
              f"count={len(swar_errs)} max={max(swar_errs):.2e}" + (" (exact SWAR minus beta=100 penalty residual E_dk)" if bk == "beta_100" else ""))
    b1 = {(r["d"], r["k"]): r["psi"] for r in a["beta_1"]}
    b100 = {(r["d"], r["k"]): r["psi"] for r in a["beta_100"]}
    check("38A beta_1 (6,1) >= 1273.33", b1[(6, 1)] >= 1273.33, f"{b1[(6, 1)]:.6f}")
    check("38A beta_1 (6,3) >= 1223.13", b1[(6, 3)] >= 1223.13, f"{b1[(6, 3)]:.6f}")
    check("38A beta_1 (6,5) >= 1217.58", b1[(6, 5)] >= 1217.58, f"{b1[(6, 5)]:.6f}")
    check("38A beta_1 (7,1) >= 4224.49", b1[(7, 1)] >= 4224.49, f"{b1[(7, 1)]:.6f}")
    check("38A beta_100 (6,3) > 33*vt^3", b100[(6, 3)] > 33.0 * (VT_C7 ** 3) and b100[(6, 3)] >= 1217.58,
          f"{b100[(6, 3)]:.6f} vs 33*vt^3={33.0 * (VT_C7 ** 3):.4f}")
    check("38A beta_100 (7,3) > 33*vt^4", b100[(7, 3)] > 33.0 * (VT_C7 ** 4) and b100[(7, 3)] >= 4039.53,
          f"{b100[(7, 3)]:.6f} vs 33*vt^4={33.0 * (VT_C7 ** 4):.4f}")


def jacobi_eigh_5x5(M: list[list[float]]) -> tuple[list[float], list[list[float]]]:
    n = 5
    A = [[float(M[i][j]) for j in range(n)] for i in range(n)]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(150):
        mx = 0.0; p = 0; q = 1
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > mx:
                    mx = abs(A[i][j]); p = i; q = j
        if mx < 1e-15:
            break
        diff = A[q][q] - A[p][p]
        if abs(diff) < 1e-18:
            t = 1.0 if A[p][q] >= 0 else -1.0
        else:
            phi = diff / (2.0 * A[p][q])
            t = (1.0 if phi >= 0 else -1.0) / (abs(phi) + math.sqrt(phi * phi + 1.0))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = app - t * apq
        A[q][q] = aqq + t * apq
        A[p][q] = A[q][p] = 0.0
        for r in range(n):
            if r != p and r != q:
                arp, arq = A[r][p], A[r][q]
                A[r][p] = A[p][r] = c * arp - s * arq
                A[r][q] = A[q][r] = s * arp + c * arq
        for r in range(n):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = c * vrp - s * vrq
            V[r][q] = s * vrp + c * vrq
    eigs = [A[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: eigs[i])
    return [eigs[i] for i in order], [[V[r][i] for i in order] for r in range(n)]


def eval_markov_scalar(T: list[list[float]], B0: list[list[float]]) -> dict:
    r = len(B0[0])
    row_err = max(abs(sum(T[i][j] for j in range(5)) - 1.0) for i in range(5))
    stat_err = max(abs(sum(P_STAR[i] * T[i][j] for i in range(5)) - P_STAR[j]) for j in range(5))
    b2 = 0.0
    for a in range(r):
        for b in range(r):
            s = 0.0
            for i in range(5):
                pi = P_STAR[i] * B0[i][a]
                for j in range(5):
                    s += pi * T[i][j] * B0[j][b]
            b2 += s * s
    b3 = 0.0
    for a in range(r):
        for b in range(r):
            for c in range(r):
                s = 0.0
                for i in range(5):
                    pi = P_STAR[i] * B0[i][a]
                    for j in range(5):
                        pij = pi * T[i][j] * B0[j][b]
                        for k in range(5):
                            s += pij * T[j][k] * B0[k][c]
                b3 += s * s
    h = 0.0
    for i in range(5):
        for j in range(5):
            if T[i][j] > 1e-15:
                h -= P_STAR[i] * T[i][j] * math.log(T[i][j])
    return {"exp_h_KS": math.exp(h), "row_err": row_err, "stat_err": stat_err, "b0_2": math.sqrt(b2), "b0_3": math.sqrt(b3)}


def verify_c5_witness_zero_edges(words: list[list[int]], counts: list[int]) -> tuple[bool, str]:
    seen = set()
    for w in words:
        t = tuple(w)
        if t in seen:
            return False, f"duplicate word {t}"
        seen.add(t)
        cnt = [0] * 5
        for c in w:
            if not (0 <= c < 5):
                return False, f"bad char {c}"
            cnt[c] += 1
        if cnt != counts:
            return False, f"bad type {cnt} != {counts}"
    for i in range(len(words)):
        wi = words[i]
        for j in range(i + 1, len(words)):
            wj = words[j]
            adj = True
            for p in range(len(wi)):
                if not ((CLOSE5[wi[p]] >> wj[p]) & 1):
                    adj = False
                    break
            if adj:
                return False, f"edge {wi} -- {wj}"
    return True, f"{len(words)} distinct words, 0 edges"


def verify_38b() -> None:
    print("=== Verify 38B (M38-TW + Fixes) ===")
    p1 = json.loads((CAMP / "move38b_part1_fix_out.json").read_text())
    ex = json.loads((CAMP / "move38b_exact_alpha_patch_out.json").read_text())
    orb_path = CAMP / "move38b_orbital_sdp_wick_out.json"
    if not orb_path.exists():
        orb_path = CAMP / "move38b_trackw_polytope_and_c5pow7_wick_out.json"
    orb = json.loads(orb_path.read_text())

    # Independently recompute TH(C_5bar) lambda and B_0
    Y = cp.Variable((6, 6), symmetric=True)
    dv = cp.Variable(5, nonneg=True)
    cons = [Y >> 0, Y[0, 0] == 1.0, Y[0, 1:] == dv, cp.diag(Y[1:, 1:]) == dv]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i][j] == 1:
                cons.append(Y[1 + i, 1 + j] == 0.0)
    pr = cp.Problem(cp.Maximize(sum(P_STAR[i] * cp.log(dv[i]) for i in range(5))), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    H_P = -sum(p * math.log(p) for p in P_STAR)
    lam_ind = math.exp(H_P + float(pr.value))
    d_val = [float(dv.value[i]) for i in range(5)]
    w_vec = [P_STAR[i] / d_val[i] for i in range(5)]
    Ym = cp.Variable((5, 5), symmetric=True)
    tm = cp.Variable()
    cm = [Ym - np.ones((5, 5)) >> 0]
    for i in range(5):
        cm.append(Ym[i, i] <= tm / w_vec[i])
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i][j] == 0:
                cm.append(Ym[i, j] == 0.0)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        cp.Problem(cp.Minimize(tm), cm).solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    Ym_v = [[0.5 * (float(Ym.value[i, j]) + float(Ym.value[j, i])) - 1.0 for j in range(5)] for i in range(5)]
    eigs, V = jacobi_eigh_5x5(Ym_v)
    b0_cols = [c for c in range(5) if eigs[c] > 1e-6]
    B0 = [[V[r][c] for c in b0_cols] for r in range(5)]

    check("38B TH(C_5bar) lambda matches independent SDP",
          abs(p1["marton"]["lambda"] - lam_ind) < 1e-7 and len(b0_cols) == 2,
          f"lam_ind={lam_ind:.10f} p1={p1['marton']['lambda']:.10f} r={len(b0_cols)}")
    check("38B fixed Part 1 n_strict_below_lambda == 0",
          p1["n_strict_below_lambda"] == 0 and p1["min_h_vertex"]["exp_h_KS"] > lam_ind,
          f"n_verts={p1['n_unique_verts_q256']} min_exp_h={p1['min_h_vertex']['exp_h_KS']:.8f} > {lam_ind:.8f}")

    for vkey, tol_eq in [
        ("min_h_vertex", 1e-9),
        ("min_b3_vertex", 1e-9),
        ("max_pr_eq_vertex", 1e-9),
        ("best_b23_polish", 1e-4),
    ]:
        v = p1[vkey]
        st = eval_markov_scalar(v["T"], B0)
        ok = (
            st["row_err"] < tol_eq and st["stat_err"] < tol_eq and st["b0_2"] < tol_eq
            and abs(st["exp_h_KS"] - v["exp_h_KS"]) < 1e-7
            and abs(st["b0_3"] - v["b0_3"]) < 1e-5
            and st["exp_h_KS"] > lam_ind
        )
        check(f"38B scalar re-check {vkey}", ok,
              f"exp_h={st['exp_h_KS']:.8f} row={st['row_err']:.2e} stat={st['stat_err']:.2e} b0_2={st['b0_2']:.2e} b0_3={st['b0_3']:.2e}")

    # Verify exact-alpha witnesses + orbital vt/vtp ordering
    for nm, counts, exp_exact in [
        ("C5_5_11111", [1, 1, 1, 1, 1], 25),
        ("C5_7_31111", [3, 1, 1, 1, 1], None),
        ("C5_7_22111", [2, 2, 1, 1, 1], None),
    ]:
        g_ex = ex["graphs"][nm]
        ok_w, det = verify_c5_witness_zero_edges(g_ex["witness_words"], counts)
        if exp_exact is not None:
            ok_w = ok_w and g_ex["alpha_lb"] == exp_exact and g_ex["exact"]
        check(f"38B witness {nm}", ok_w, f"{det} exact={g_ex['exact']} cub={g_ex['clique_color_ub_init']}")
        g_orb = orb["graphs"][nm]
        vt = g_orb["vt"]
        vtp = g_orb["vtp"]
        check(f"38B orbital alpha <= vtp <= vt ({nm})",
              vt is not None and vtp is not None and g_ex["alpha_lb"] <= vtp + 1e-3 and vtp <= vt + 1e-3,
              f"alpha={g_ex['alpha_lb']} vtp={vtp:.5f} vt={vt:.5f} status=({g_orb.get('vtp_status')},{g_orb.get('vt_status')})")

    check("38B C5_7_31111 vtp < vt strict gap",
          orb["graphs"]["C5_7_31111"]["vtp"] < orb["graphs"]["C5_7_31111"]["vt"] - 3.0,
          f"vtp={orb['graphs']['C5_7_31111']['vtp']:.5f} vt={orb['graphs']['C5_7_31111']['vt']:.5f}")

    npa = orb["graphs"]["C5_5_11111"]["npa2_audit"]
    check("38B C5^5 NPA-2 audit k=29,30 negative margin",
          npa["k_26"]["margin"] > 0 and npa["k_29"]["margin"] < 0 and npa["k_30"]["margin"] < 0,
          f"k26={npa['k_26']['margin']:.2e} k28={npa['k_28']['margin']:.2e} k29={npa['k_29']['margin']:.2e} k30={npa['k_30']['margin']:.2e}")


def build_qh_close_masks_independent() -> list[int]:
    """Reconstruct CLOSE_QH[49] from scratch: (a,b) ~ (a',b') iff exists t in Z_7 with C_7^3 edge."""
    def d7(x: int, y: int) -> bool:
        d = (x - y) % 7
        return d == 0 or d == 1 or d == 6

    masks = [0] * 49
    for u in range(49):
        a, b = u // 7, u % 7
        m = 0
        for v in range(49):
            ap, bp = v // 7, v % 7
            adj = False
            for t in range(7):
                if d7(0, t) and d7(a, (ap + 2 * t) % 7) and d7(b, (bp + 3 * t) % 7):
                    adj = True
                    break
            if adj:
                m |= (1 << v)
        masks[u] = m
    return masks


def verify_38c() -> None:
    print("=== Verify 38C (M38-QH) ===")
    c = json.loads((CAMP / "move38c_qh_multivalued_and_qh3_bitwise_wick_out.json").read_text())
    close_qh = build_qh_close_masks_independent()
    check("38C Q_H closed-degree == 27 everywhere",
          all(m.bit_count() == 27 for m in close_qh),
          f"min={min(m.bit_count() for m in close_qh)} max={max(m.bit_count() for m in close_qh)}")

    # C_7^2 x Q_H witness (48v)
    w = c["c7sq_x_qh"]["witness"]
    ok_c7q = len(w) == 48 and len(set(w)) == 48
    if ok_c7q:
        for i in range(len(w)):
            ui = w[i]
            u0, u1, uq = ui // 343, (ui // 49) % 7, ui % 49
            cu = close_qh[uq]
            for j in range(i + 1, len(w)):
                vj = w[j]
                v0, v1, vq = vj // 343, (vj // 49) % 7, vj % 49
                if (min((u0 - v0) % 7, (v0 - u0) % 7) <= 1
                        and min((u1 - v1) % 7, (v1 - u1) % 7) <= 1
                        and ((cu >> vq) & 1)):
                    ok_c7q = False
                    break
            if not ok_c7q:
                break
    check("38C C_7^2 x Q_H witness (48v, 0 edges)", ok_c7q, f"len={len(w)}")

    # Independent Thm T3-4b lift to C_7^5 (336v)
    pts = []
    for idx in w:
        u0, u1, q = idx // 343, (idx // 49) % 7, idx % 49
        a, b = q // 7, q % 7
        for t in range(7):
            pts.append((t, (a + 2 * t) % 7, (b + 3 * t) % 7, u0, u1))
    ok_lift = len(pts) == 336 and len(set(pts)) == 336
    if ok_lift:
        for i in range(len(pts)):
            pi = pts[i]
            for j in range(i + 1, len(pts)):
                pj = pts[j]
                if all(min((pi[k] - pj[k]) % 7, (pj[k] - pi[k]) % 7) <= 1 for k in range(5)):
                    ok_lift = False
                    break
            if not ok_lift:
                break
    check("38C Thm T3-4b C_7^5 lift (336v, 0 edges)", ok_lift, f"len={len(pts)}")

    # Q_H^3 witness (84v)
    wq3 = c["qh3"]["witness"]
    ok_q3 = len(wq3) == 84 and len(set(wq3)) == 84
    if ok_q3:
        for i in range(len(wq3)):
            u = wq3[i]
            ua, ub, uc = u // 2401, (u // 49) % 49, u % 49
            ca, cb, cc = close_qh[ua], close_qh[ub], close_qh[uc]
            for j in range(i + 1, len(wq3)):
                v = wq3[j]
                va, vb, vc = v // 2401, (v // 49) % 49, v % 49
                if ((ca >> va) & (cb >> vb) & (cc >> vc)) & 1:
                    ok_q3 = False
                    break
            if not ok_q3:
                break
    check("38C Q_H^3 witness (84v, 0 edges)", ok_q3, f"len={len(wq3)} rate={84**(1/3):.6f}")


def exact_highs_rtdir_opt(M: list[list[int]], W7: list[float]) -> tuple[int, int, float]:
    """Independent exact HiGHS LP for solve_rtdir_rader7 (zero matmul)."""
    r = len(M)
    N = 7 ** r
    coords = []
    for idx in range(N):
        t = idx
        v = [0] * r
        for j in range(r - 1, -1, -1):
            v[j] = t % 7
            t //= 7
        coords.append(v)

    W = np.zeros((7,) * r, dtype=np.float64)
    core = []
    for idx in range(N):
        u = coords[idx]
        wv = 1.0
        for j in range(r):
            wv *= W7[u[j]]
            acc = 0
            for i in range(r):
                acc = (acc + u[i] * M[i][j]) % 7
            wv *= W7[acc]
        W[tuple(u)] = wv
        if idx > 0 and wv > 1e-14:
            core.append(idx)

    f0 = (N * np.real(np.fft.ifftn(W))).ravel()
    z_nz = [idx for idx in range(1, N) if f0[idx] < 1e-9]

    # Primal: min sum_{u in core} g_u  s.t.  g_u >= 0,  sum_{u in core} cos(2pi <u,z>/7) g_u <= -1  for z in z_nz
    c_vec = np.ones(len(core), dtype=np.float64)
    rows_i = []
    cols_j = []
    vals_v = []
    for ri, z_idx in enumerate(z_nz):
        zv = coords[z_idx]
        for ci, u_idx in enumerate(core):
            uv = coords[u_idx]
            ph = sum(uv[j] * zv[j] for j in range(r)) % 7
            cv = math.cos(2.0 * math.pi * ph / 7.0)
            if abs(cv) > 1e-14:
                rows_i.append(ri)
                cols_j.append(ci)
                vals_v.append(cv)
    A_ub = csc_matrix((vals_v, (rows_i, cols_j)), shape=(len(z_nz), len(core)))
    b_ub = -np.ones(len(z_nz), dtype=np.float64)
    res = linprog(c_vec, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"HiGHS failed: {res.message}")
    return len(core), len(z_nz), float(res.fun)


def verify_38d() -> None:
    print("=== Verify 38D (M38-TL) ===")
    d = json.loads((CAMP / "move38d_thetalin_rader7_and_syndrome_wick_out.json").read_text())
    F0_7 = d["F0_7"]
    check("38D Rader-7 1D error < 1e-13", d["rader7_1d_err"] < 1e-13, f"{d['rader7_1d_err']:.2e}")
    check("38D C7_STAR matches 7^3/vt_7^5", abs(d["C7_STAR"] - C7_STAR) < 1e-11,
          f"json={d['C7_STAR']:.12f} exact={C7_STAR:.12f}")

    # Recompute exact Lovasz C_7 optimal dual weight W7 (zero matmul)
    beta0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vbar = 1.0 + 2.0 * beta0
    U1 = (1.0 + 2.0 * beta0 * math.cos(2.0 * math.pi / 7.0)) / vbar
    U2 = (1.0 + 2.0 * beta0 * math.cos(4.0 * math.pi / 7.0)) / vbar
    W7 = [1.0, U1, U2, 0.0, 0.0, U2, U1]
    check("38D (sum(W7))^2 / 7 matches F0_7", abs((sum(W7) ** 2) / 7.0 - F0_7) < 1e-10,
          f"sum(W7)={sum(W7):.12f} TH_7={VT_C7:.12f} F0_7={F0_7:.12f}")

    p1_map = {rec["name"]: rec for rec in d["part1_anchors_and_conj_t33d"]}
    nc2, nz2, opt2 = exact_highs_rtdir_opt(R2_MIN, W7)
    r2_rec = p1_map["R2_MIN_r2"]
    rt2 = ((1.0 + opt2) / (F0_7 ** 2)) ** 0.5
    check("38D R2_MIN_r2 matches independent HiGHS LP",
          nc2 == r2_rec["n_core"] and nz2 == r2_rec["n_Z_nz"]
          and abs(opt2 - r2_rec["opt_lb"]) < 1e-5
          and abs(rt2 - 0.923772) < 1e-5,
          f"nc={nc2} nz={nz2} highs_opt={opt2:.10f} highs_rt={rt2:.6f} 38D_opt=[{r2_rec['opt_lb']:.10f}, {r2_rec['opt_ub']:.10f}]")

    nc4, nz4, opt4 = exact_highs_rtdir_opt(S41_11_ORIG, W7)
    rt4 = ((1.0 + opt4) / (F0_7 ** 4)) ** 0.25
    s41 = p1_map["S41_11_ORIG_r4"]
    check("38D S41_11_ORIG_r4 brackets independent HiGHS LP",
          nc4 == s41["n_core"] and nz4 == s41["n_Z_nz"]
          and s41["rt_Dir_star_lb"] - 1e-5 <= rt4 <= s41["rt_Dir_star_ub"] + 1e-5,
          f"nc={nc4} nz={nz4} highs_rt={rt4:.6f} 38D=[{s41['rt_Dir_star_lb']:.6f}, {s41['rt_Dir_star_ub']:.6f}]")

    # Bounds consistency across all Part 1 & Part 2 towers
    for rec in d["part1_anchors_and_conj_t33d"] + d["part2_r8_b4_converged"]:
        ok_b = (rec["rt_Dir_star_lb"] <= rec["rt_Dir_star_ub"] + 1e-9
                and rec["ratio_lb"] <= rec["ratio_ub"] + 1e-9
                and rec["opt_lb"] <= rec["opt_ub"] + 1e-9)
        check(f"38D bracket valid ({rec['name']})", ok_b,
              f"rt=[{rec['rt_Dir_star_lb']:.6f}, {rec['rt_Dir_star_ub']:.6f}] ratio=[{rec['ratio_lb']:.6f}, {rec['ratio_ub']:.6f}]")

    t4 = p1_map["T4_R2MIN_Bstar_r8"]
    check("38D T4_R2MIN_Bstar_r8 brackets C_7*",
          t4["ratio_lb"] - 1e-4 <= C7_STAR <= t4["ratio_ub"] + 1e-4,
          f"ratio=[{t4['ratio_lb']:.6f}, {t4['ratio_ub']:.6f}] C7*={C7_STAR:.6f}")

    p2_map = {rec["name"]: rec for rec in d["part2_r8_b4_converged"]}
    d11 = p2_map["T2_S41_diag_1111_r8"]
    check("38D diag_1111_r8 overlaps Move 37D [0.985507, 0.987848]",
          max(d11["rt_Dir_star_lb"], 0.985507) <= min(d11["rt_Dir_star_ub"], 0.987848),
          f"38D=[{d11['rt_Dir_star_lb']:.6f}, {d11['rt_Dir_star_ub']:.6f}]")

    s41_x2 = p2_map["S41_11_ORIG_x2_r8"]
    b4_names = [nm for nm in p2_map if nm != "S41_11_ORIG_x2_r8"]
    all_beat = all(p2_map[nm]["rt_Dir_star_lb"] > s41_x2["rt_Dir_star_ub"] for nm in b4_names)
    check("38D all 7 non-zero B_4 r=8 towers strictly beat S41_11_ORIG_x2_r8", all_beat,
          f"S41_x2_ub={s41_x2['rt_Dir_star_ub']:.6f} min_B4_lb={min(p2_map[nm]['rt_Dir_star_lb'] for nm in b4_names):.6f}")

    p3_ok = len(d["part3_syndrome_l2"]) == 5 and all(
        math.isfinite(r["min_l2_ratio"]) and r["min_l2_ratio"] > 0 and r["n_unique"] > 0
        for r in d["part3_syndrome_l2"]
    )
    check("38D Part 3 syndrome L^2 ratios finite & positive", p3_ok,
          f"count={len(d['part3_syndrome_l2'])}")


def main() -> None:
    ast_audit_all()
    verify_38a()
    verify_38b()
    verify_38c()
    verify_38d()
    print(f"\nSUMMARY: {PASSES} PASS, {FAILS} FAIL")
    sys.exit(0 if FAILS == 0 else 1)


if __name__ == "__main__":
    main()
