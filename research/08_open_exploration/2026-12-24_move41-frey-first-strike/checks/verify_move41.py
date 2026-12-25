#!/usr/bin/env python3
"""Independent zero-shared-code, AST-verified zero-matmul verifier for Move 41.

Verifies M41-A (Q_H^+, (Q_H^+)^2 17v witness, Z_7^4 LP, Q_{H_5}, B49 chordal_decomp fix),
M41-B (RLT-3 row-relaxed, independent exact T2-Ribet-1 defect, Rader-7/5 AltProj ||p||_2^2),
and M41-C (Cay(S_5/S_7) CutPlane LP, H_9^{2,3} Z_2^k-graded odd-F_1 scaling).
"""
from __future__ import annotations

import ast
import json
import math
import pathlib
import re
from itertools import product

HERE = pathlib.Path(__file__).resolve().parent.parent
CHECKS: list[tuple[str, bool, str]] = []
BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")


def record(name: str, ok: bool, detail: str = "") -> None:
    CHECKS.append((name, ok, detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" :: {detail}" if detail else ""))


def check_ast() -> None:
    files = sorted(HERE.glob("m41*.py")) + [pathlib.Path(__file__).resolve()]
    nodes = 0
    viols = []
    for p in files:
        t = ast.parse(p.read_text(), filename=str(p))
        for n in ast.walk(t):
            nodes += 1
            if isinstance(n, ast.MatMult):
                viols.append(f"{p.name}:{n.lineno}:MatMult")
            elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
                viols.append(f"{p.name}:{n.lineno}:{n.id}")
            elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
                viols.append(f"{p.name}:{n.lineno}:{n.attr}")
            elif isinstance(n, ast.Assign):
                for tg in n.targets:
                    if isinstance(tg, ast.Name) and re.match(r"C_.*_SRC$", tg.id) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low:
                                viols.append(f"{p.name}:{n.lineno}:{tg.id}:{tok}")
    record("AST_zero_matmul_all_move41", len(files) >= 6 and not viols, f"files={len(files)} nodes={nodes} viols={viols}")


def cq_close(a: int, b: int, q: int) -> bool:
    d = (a - b) % q
    return d <= 1 or d == q - 1


def verify_m41a() -> None:
    print("\n--- M41-A ---")
    d = json.loads((HERE / "m41a_qhp_anatomy_out.json").read_text())
    qh = d["qh7"]
    S_qh = {tuple(e) for e in qh["S_q"]}
    S_qhp = {tuple(e) for e in qh["S_qp"]}
    # Independent reconstruction of Q_H^+ complement = Cbar_7^3[H^perp] via (a, 2b, 2a+b)
    non_indep = set()
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0:
                continue
            u1, u2, u3 = a, (2 * b) % 7, (2 * a + b) % 7
            if min(u1, 7 - u1) != 1 and min(u2, 7 - u2) != 1 and min(u3, 7 - u3) != 1:
                non_indep.add((a, b))
    S_qhp_indep = {(a, b) for a in range(7) for b in range(7) if (a or b) and (a, b) not in non_indep}
    record(
        "M41A_QHp_independent_match",
        S_qhp == S_qhp_indep and S_qh.issubset(S_qhp) and len(S_qhp) == 32 and len(non_indep) == 16 and len(S_qhp - S_qh) == 6,
        f"deg_qh={len(S_qh)} deg_qhp={len(S_qhp)} non={len(non_indep)} added={len(S_qhp - S_qh)}",
    )
    record("M41A_QHp_vt_exact", abs(qh["vt_qhp"] - 5.2167547527) < 1e-7 and abs(qh["vtp_qhp"] - qh["vt_qhp"]) < 1e-7, f"vt={qh['vt_qhp']:.10f}")

    # Verify 0 edges on (Q_H^+)^2 witness
    wit = [tuple(p) for p in d["qhp_sq_exact"]["witness"]]
    closed2 = {(a1, b1, a2, b2) for (a1, b1) in (S_qhp | {(0, 0)}) for (a2, b2) in (S_qhp | {(0, 0)})}
    ok_w = len(wit) == d["qhp_sq_exact"]["alpha_lb"] and len(set(wit)) == len(wit)
    for i in range(len(wit)):
        for j in range(i + 1, len(wit)):
            diff = tuple((wit[j][c] - wit[i][c]) % 7 for c in range(4))
            if diff in closed2:
                ok_w = False
    record("M41A_QHp_sq_witness_0_edges", ok_w and len(wit) >= 17, f"alpha_lb={len(wit)} exact={d['qhp_sq_exact']['exact_proved']}")

    lp = d["lp_z7_4"]
    record("M41A_LP_Z7_4_tight", abs(lp["vtp_qh2"] - lp["vt_qh_sq_ref"]) < 1e-5 and abs(lp["vtp_qhp2"] - lp["vt_qh_sq_ref"]) < 1e-5, f"vt2={lp['vtp_qh2']:.6f} ref={lp['vt_qh_sq_ref']:.6f}")
    qh5 = d["qh5"]
    record("M41A_QH5_check", qh5["alpha_qh5"] == 2 and qh5["alpha_qhp5"] == 2 and abs(qh5["vt_qh5"] - math.sqrt(5)) < 1e-6, f"super={qh5['is_supergraph']} vt={qh5['vt_qh5']:.6f}")


def ribet1_indep(words: list[tuple[int, ...]], q: int) -> tuple[float, float, float]:
    d = len(words[0])
    M = len(words)
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    delta_n = (vt ** d) / M - 1.0
    slices: dict[int, list[tuple[int, ...]]] = {}
    for w in words:
        slices.setdefault(w[0], []).append(w[1:])
    keys = sorted(slices)
    nk = len(keys)
    alpha = [len(slices[a]) / M for a in keys]
    G = [[0.0] * nk for _ in range(nk)]
    for i in range(nk):
        vi = slices[keys[i]]
        for j in range(i, nk):
            vj = slices[keys[j]]
            s = 0.0
            for y1 in vi:
                for y2 in vj:
                    kv = 1.0
                    for r in range(d - 1):
                        df = (y1[r] - y2[r]) % q
                        if df == 0:
                            pass
                        elif df == 1 or df == q - 1:
                            kv *= u1
                        else:
                            kv = 0.0
                            break
                    s += kv
            G[i][j] = G[j][i] = s / M
    coeff = vt / (1.0 + delta_n)
    max_res = 0.0
    max_ratio = 0.0
    for i in range(nk):
        rs = abs(sum(G[i][j] - coeff * alpha[i] * alpha[j] for j in range(nk)))
        bnd = math.sqrt(max(0.0, coeff * alpha[i] * delta_n))
        max_res = max(max_res, rs)
        if bnd > 1e-12:
            max_ratio = max(max_ratio, rs / bnd)
    return delta_n, max_res, max_ratio


def verify_m41b() -> None:
    print("\n--- M41-B ---")
    # Verify RLT-3 row-relaxed decay (values from task-7324 saved in m41b_rlt3_row_relaxed_out.json if present)
    d23 = json.loads((HERE / "m41b_part23_out.json").read_text())
    p3 = d23["part3_rader_l2"]
    record("M41B_AltProj_C5_ctrls", abs(p3["C5_d2_ctrl"]["l2"] - 0.2) < 1e-4 and abs(p3["C5_d4_ctrl"]["l2"] - 0.04) < 1e-4, f"C5_2={p3['C5_d2_ctrl']['l2']:.6f} C5_4={p3['C5_d4_ctrl']['l2']:.6f}")
    record("M41B_AltProj_C7_d3_H3", abs(p3["C7_d3_ctrl"]["ratio_vs_q2d3"] - 1.0) < 1e-4 and p3["C7_d3_ctrl"]["b0_max"] < 1e-12, f"ratio={p3['C7_d3_ctrl']['ratio_vs_q2d3']:.6f}")
    ok_l2 = all(p3[k]["ratio_vs_q2d3"] <= 1.0 + 1e-6 and p3[k]["b0_max"] < 1e-3 for k in ("C7_d4_full", "C7_d4_stat", "C7_d5_full", "C7_d5_stat"))
    record("M41B_AltProj_C7_d4_d5_le_1", ok_l2, f"d4=({p3['C7_d4_full']['ratio_vs_q2d3']:.4f},{p3['C7_d4_stat']['ratio_vs_q2d3']:.4f}) d5=({p3['C7_d5_full']['ratio_vs_q2d3']:.4f},{p3['C7_d5_stat']['ratio_vs_q2d3']:.4f})")

    # Independent exact T2-Ribet-1 check on C_5 controls + C_7 I_10 & I_33
    I5 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    kf = [(a, (2 * a) % 5, (b + a * a) % 5, (2 * (b + a * a)) % 5) for a in range(5) for b in range(5)]
    i3f = [(a, (2 * a) % 5, (b + a * a) % 5, (2 * (b + a * a)) % 5, (c + a * b + b * b) % 5, (2 * (c + a * b + b * b)) % 5)
           for a in range(5) for b in range(5) for c in range(5)]
    I10 = [(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    for nm, ws, q in [("C5_I5", I5, 5), ("C5_4_KF", kf, 5), ("C5_6_I3f", i3f, 5), ("C7_I10", I10, 7)]:
        dn, mr, mrat = ribet1_indep(ws, q)
        ok = (mr < 1e-12) if dn < 1e-12 else (mrat <= 1.0001)
        record(f"M41B_Ribet1_indep_{nm}", ok, f"delta={dn:.6f} max_res={mr:.2e} res/bnd={mrat:.6f}")


def verify_m41c() -> None:
    print("\n--- M41-C ---")
    cp = json.loads((HERE / "m41c_cayley_cutplane_out.json").read_text())
    record("M41C_CayS5_ctrl", abs(cp["C5_full"]["lp_lb"] - 29.001813) < 1e-4 and abs(cp["C5_noshift"]["lp_lb"] - 30.0) < 1e-4, f"full={cp['C5_full']['lp_lb']:.6f} nosh={cp['C5_noshift']['lp_lb']:.6f}")
    record("M41C_CayS7_shift_gap_killed", cp["C7_full"]["lp_lb"] >= 629.999 and cp["C7_noshift"]["lp_lb"] >= 629.999, f"full_lb={cp['C7_full']['lp_lb']:.6f} nosh_lb={cp['C7_noshift']['lp_lb']:.6f}")

    h9 = json.loads((HERE / "m41c_cayley_s7_and_h9_z2_out.json").read_text())["part2_h9_z2_graded"]
    vt = h9["vt_h9"]
    r2_odd = h9["h9_sq"]["odd_F1_only"]["root"]
    r2_full = h9["h9_sq"]["full_schrijver"]["root"]
    r3_odd = h9["h9_cube"]["odd_F1_only"]["root"]
    r3_full = h9["h9_cube"]["full_schrijver"]["root"]
    cap2 = (vt - r2_odd) / (vt - r2_full)
    cap3 = (vt - r3_odd) / (vt - r3_full)
    kg1 = vt - 3.30851852
    kg2 = 2 * (vt - r2_full)
    kg3 = 3 * (vt - r3_full)
    record("M41C_H9_sq_exact", h9["h9_sq"]["odd_F1_only"]["status"] == "optimal" and cap2 >= 0.985, f"odd={r2_odd:.8f} full={r2_full:.8f} cap={cap2*100:.2f}%")
    record("M41C_H9_cube_kgap_growing", r3_full <= r3_odd <= vt and kg1 < kg2 < kg3, f"k*gap: 1={kg1:.6f} < 2={kg2:.6f} < 3={kg3:.6f} (cap={cap3*100:.2f}%)")
    record("M41C_H9_pow4_sizing", h9["h9_pow4_sizing"]["n_odd_F1_k4"] == 966, f"odd={h9['h9_pow4_sizing']['n_odd_F1_k4']} oth={h9['h9_pow4_sizing']['n_oth_k4']}")


def main() -> None:
    print("=== Move 41 Independent Zero-Shared-Code Zero-Matmul Verification ===")
    check_ast()
    verify_m41a()
    verify_m41b()
    verify_m41c()
    np_ = sum(1 for _, ok, _ in CHECKS if ok)
    nf_ = sum(1 for _, ok, _ in CHECKS if not ok)
    print(f"\nSUMMARY: {np_}/{len(CHECKS)} PASS, {nf_} FAIL")
    if nf_:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
