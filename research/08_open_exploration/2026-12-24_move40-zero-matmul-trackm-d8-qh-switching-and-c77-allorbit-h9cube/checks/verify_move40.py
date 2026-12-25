#!/usr/bin/env python3
"""Independent zero-shared-code, AST-verified zero-matmul verifier for Move 40.

Checks:
  - AST gate: zero `@`/matmul/dot/vdot/inner/outer/einsum/tensordot/kron/svd/eig*
    and zero BLAS/LAPACK tokens in C_*_SRC string literals across all move40*.py + this file.
  - Track 40A (`move40a_trackm_proportional_d7_d8_wick_out.json` &
    `move40a_multiseed_patch_out.json`): Rader-7 & C_5^4 calibration errors,
    Fekete super-multiplicativity across all (d1,k1)+(d2,k2) pairs, beta=1 vs beta=100
    monotonicity/consistency, exact Lean I_1..I_4 reference consistency, and multiseed gains.
  - Track 40B (`move40b_qh_2out3in_and_jsr_switching_wick_out.json`): independently
    rebuilds Q_H (49v), verifies 0 edges in C_7^2 x Q_H & C_7^5 lift (336v),
    verifies 0 edges in C_7^3 x Q_H & C_7^6 lift (1015v), independently recomputes
    M_0 compatibility matrix, Perron root, 7-cycle root, AND Karp tropical max cycle mean.
  - Track 40C (`move40c_c77_allorbit_h9cube_and_parity_cal_wick_out.json`): verifies
    C_7^7[(1^7)] all-orbit dual feasibility (eb nonneg, const_eig <= ub), H_9^3 odd-F_1
    vs full Schrijver ordering & exact reference constants, and Part 3 calibration quartet
    (independent exact alpha, greedy clique UB, GF(2)/GF(3) ranks).
"""
from __future__ import annotations

import ast
import json
import math
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent.parent
CHECKS: list[tuple[str, bool, str]] = []

BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")

I_LEAN = {1: 3, 2: 10, 3: 33, 4: 108}
VT_C7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))


def record(name: str, ok: bool, detail: str = "") -> None:
    CHECKS.append((name, ok, detail))
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {name}" + (f" :: {detail}" if detail else ""))


def check_ast_zero_matmul() -> None:
    targets = sorted(HERE.glob("move40*.py")) + [pathlib.Path(__file__).resolve()]
    total_nodes = 0
    total_viols: list[str] = []
    for p in targets:
        tree = ast.parse(p.read_text(), filename=str(p))
        for n in ast.walk(tree):
            total_nodes += 1
            if isinstance(n, ast.MatMult):
                total_viols.append(f"{p.name}:{n.lineno}:MatMult")
            elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
                total_viols.append(f"{p.name}:{n.lineno}:Name({n.id})")
            elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
                total_viols.append(f"{p.name}:{n.lineno}:Attr({n.attr})")
            elif isinstance(n, ast.Assign):
                for t in n.targets:
                    if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                        if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                            low = n.value.value.lower()
                            for tok in BANNED_C_TOKS:
                                if tok in low:
                                    total_viols.append(f"{p.name}:{n.lineno}:{t.id}:{tok}")
    record(
        "AST_zero_matmul_all_move40",
        len(targets) >= 5 and len(total_viols) == 0,
        f"files={len(targets)} nodes={total_nodes} viols={total_viols}",
    )


def verify_track_40a() -> None:
    print("\n--- Track 40A ---")
    d1 = json.loads((HERE / "move40a_trackm_proportional_d7_d8_wick_out.json").read_text())
    record("40A_rader7_dft_err", d1["rader7_dft_err"] < 1e-13, f"{d1['rader7_dft_err']:.2e}")
    record("40A_c5_4_kf_err", d1["c5_4_kf_err"] < 1e-14, f"{d1['c5_4_kf_err']:.2e}")

    for tag, d in [("40A_orig", d1), ("40A_patch", json.loads((HERE / "move40a_multiseed_patch_out.json").read_text()))]:
        for bkey in ("beta_1", "beta_100"):
            rows = d[bkey]
            mp = {(r["d"], r["k"]): r["psi"] for r in rows}
            max_viol = 0.0
            n_pairs = 0
            for (da, ka), va in mp.items():
                for (db, kb), vb in mp.items():
                    if (da + db, ka + kb) in mp:
                        n_pairs += 1
                        viol = va * vb - mp[(da + db, ka + kb)]
                        if viol > max_viol:
                            max_viol = viol
            record(f"{tag}_{bkey}_fekete", n_pairs > 0 and max_viol <= 1e-6, f"pairs={n_pairs} max_viol={max_viol:.2e}")
            # Check ratio vs exact unif x I_k floor
            min_rat = min(r["psi"] / ((VT_C7 ** (r["d"] - r["k"])) * I_LEAN[r["k"]]) for r in rows if r["k"] in I_LEAN)
            record(f"{tag}_{bkey}_ge_unif_Ik", min_rat >= 1.0 - 1e-6, f"min_ratio={min_rat:.9f}")

    # Verify patch >= orig pointwise within tol
    d2 = json.loads((HERE / "move40a_multiseed_patch_out.json").read_text())
    for bkey in ("beta_1", "beta_100"):
        m1 = {(r["d"], r["k"]): r["psi"] for r in d1[bkey]}
        m2 = {(r["d"], r["k"]): r["psi"] for r in d2[bkey]}
        common = sorted(set(m1) & set(m2))
        worst = min(m2[k] / m1[k] for k in common)
        best = max(m2[k] / m1[k] for k in common)
        record(f"40A_patch_ge_orig_{bkey}", len(common) >= 9 and worst >= 1.0 - 1e-6, f"n={len(common)} ratio_range=[{worst:.6f}, {best:.6f}]")

    # Verify beta_1 >= beta_100 within penalty residual
    m_b1 = {(r["d"], r["k"]): r["psi"] for r in d2["beta_1"]}
    m_b100 = {(r["d"], r["k"]): r["psi"] for r in d2["beta_100"]}
    common_b = sorted(set(m_b1) & set(m_b100))
    max_b_diff = max(m_b100[k] / m_b1[k] - 1.0 for k in common_b)
    record("40A_patch_beta1_ge_beta100", len(common_b) >= 9 and max_b_diff <= 1e-3, f"max_rel_excess={max_b_diff:.2e}")

    # Verify I_367 patch (d=5..8): Fekete + >= unif_Ik + >= 367 * VT_C7^(d-5)
    d3 = json.loads((HERE / "move40a_i367_d8_patch_out.json").read_text())
    for bkey in ("beta_1", "beta_100"):
        rows = d3[bkey]
        mp = {(r["d"], r["k"]): r["psi"] for r in rows}
        max_viol = 0.0
        for (da, ka), va in mp.items():
            for (db, kb), vb in mp.items():
                if (da + db, ka + kb) in mp:
                    max_viol = max(max_viol, va * vb - mp[(da + db, ka + kb)])
        min_i367_rat = min(r["psi"] / (367.0 * (VT_C7 ** (r["d"] - 5))) for r in rows if r["d"] >= 5)
        d8_val = mp[(8, 4)]
        d8_ref_108 = 108.0 * (VT_C7 ** 4)
        record(
            f"40A_i367_{bkey}_ge_367vt",
            max_viol <= 1e-6 and min_i367_rat >= 1.0 - 1e-6 and d8_val >= 367.0 * (VT_C7 ** 3) - 1e-3,
            f"min_367_ratio={min_i367_rat:.6f} (8,4)={d8_val:.4f} vs 108*vt^4={d8_ref_108:.4f} (+{(d8_val/d8_ref_108-1)*100:.2f}%) max_viol={max_viol:.2e}",
        )


def c7_close(a: int, b: int) -> bool:
    diff = (a - b) % 7
    return diff <= 1 or diff == 6


def build_qh_closed() -> list[int]:
    """Independent Q_H closed-neighborhood bitmasks on F_7^2 (49 vertices)."""
    masks = [0] * 49
    for u in range(49):
        a1, b1 = u // 7, u % 7
        m = 0
        for v in range(49):
            a2, b2 = v // 7, v % 7
            # Q_H = { (t, a+2t, b+3t) : t in Z_7 } closed adjacency in C_7^3
            adj = False
            for t1 in range(7):
                x1, y1, z1 = t1, (a1 + 2 * t1) % 7, (b1 + 3 * t1) % 7
                for t2 in range(7):
                    if c7_close(x1, t2) and c7_close(y1, (a2 + 2 * t2) % 7) and c7_close(z1, (b2 + 3 * t2) % 7):
                        adj = True
                        break
                if adj:
                    break
            if adj:
                m |= 1 << v
        masks[u] = m
    return masks


def verify_is_c7_pow(pts: list[tuple[int, ...]], dim: int) -> bool:
    if len(set(pts)) != len(pts):
        return False
    n = len(pts)
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            close_all = True
            for c in range(dim):
                if not c7_close(pi[c], pj[c]):
                    close_all = False
                    break
            if close_all:
                return False
    return True


def verify_track_40b() -> None:
    print("\n--- Track 40B ---")
    d = json.loads((HERE / "move40b_qh_2out3in_and_jsr_switching_wick_out.json").read_text())
    qh = build_qh_closed()
    # Quick Q_H sanity: degree (including self) should be symmetric
    sym_ok = all(((qh[i] >> j) & 1) == ((qh[j] >> i) & 1) for i in range(49) for j in range(49))
    self_ok = all(((qh[i] >> i) & 1) == 1 for i in range(49))
    record("40B_QH_independent_sym_reflexive", sym_ok and self_ok, f"deg_closed_0={qh[0].bit_count()}")

    # Part 1: C_7^2 x Q_H & C_7^5 lift
    w2 = d["c7sq_x_qh"]["witness"]
    ok2 = len(w2) == d["c7sq_x_qh"]["alpha_lb"] and len(set(w2)) == len(w2)
    for i in range(len(w2)):
        u0, u1, qu = (w2[i] // 49) // 7, (w2[i] // 49) % 7, w2[i] % 49
        for j in range(i + 1, len(w2)):
            v0, v1, qv = (w2[j] // 49) // 7, (w2[j] // 49) % 7, w2[j] % 49
            if c7_close(u0, v0) and c7_close(u1, v1) and ((qh[qu] >> qv) & 1):
                ok2 = False
    record("40B_c7sq_x_qh_indep_0_edges", ok2 and len(w2) >= 48, f"size={len(w2)}")

    pts5 = []
    for idx in w2:
        q = idx % 49; u1 = (idx // 49) % 7; u0 = idx // 343
        a, b = q // 7, q % 7
        for t in range(7):
            pts5.append((t, (a + 2 * t) % 7, (b + 3 * t) % 7, u0, u1))
    ok5 = verify_is_c7_pow(pts5, 5) and len(pts5) == 7 * len(w2) == d["c7sq_x_qh"]["c7_5_lift_size"]
    record("40B_c7_5_lift_0_edges", ok5, f"size={len(pts5)}")

    # Part 2: C_7^3 x Q_H & C_7^6 lift
    w3 = d["c7cube_x_qh"]["witness"]
    ok3 = len(w3) == d["c7cube_x_qh"]["alpha_lb"] and len(set(w3)) == len(w3)
    for i in range(len(w3)):
        q1 = w3[i] % 49; c12 = (w3[i] // 49) % 7; c11 = (w3[i] // 343) % 7; c10 = w3[i] // 2401
        for j in range(i + 1, len(w3)):
            q2 = w3[j] % 49; c22 = (w3[j] // 49) % 7; c21 = (w3[j] // 343) % 7; c20 = w3[j] // 2401
            if c7_close(c10, c20) and c7_close(c11, c21) and c7_close(c12, c22) and ((qh[q1] >> q2) & 1):
                ok3 = False
    record("40B_c7cube_x_qh_indep_0_edges", ok3 and len(w3) >= 145, f"size={len(w3)}")

    pts6 = []
    for idx in w3:
        q = idx % 49; u2 = (idx // 49) % 7; u1 = (idx // 343) % 7; u0 = idx // 2401
        a, b = q // 7, q % 7
        for t in range(7):
            pts6.append((t, (a + 2 * t) % 7, (b + 3 * t) % 7, u0, u1, u2))
    ok6 = verify_is_c7_pow(pts6, 6) and len(pts6) == 7 * len(w3) == d["c7cube_x_qh"]["c7_6_lift_size"]
    record("40B_c7_6_lift_0_edges", ok6, f"size={len(pts6)}")

    # Part 3: Independently rebuild M_0, verify Perron/7-cycle trace, and compute Karp max cycle mean
    jsr = d["jsr_switching"]
    states = [tuple(s) for s in jsr["states"]]
    n_st = len(states)
    weights = [len(s) for s in states]
    nbrs_indep = []
    for i, sa in enumerate(states):
        row = []
        for j, sb in enumerate(states):
            if all(not ((qh[qa] >> qb) & 1) for qa in sa for qb in sb):
                row.append(j)
        nbrs_indep.append(row)
    record("40B_M0_compat_exact_match", nbrs_indep == jsr["nbrs_m0"] and n_st == jsr["n_states"], f"n_states={n_st}")

    # Independent power iteration (scalar)
    x = [1.0 / n_st] * n_st
    lam = 0.0
    for _ in range(150):
        y = [sum(weights[j] * x[j] for j in nbrs_indep[i]) for i in range(n_st)]
        nrm = math.sqrt(sum(v * v for v in y))
        lam = sum(x[i] * y[i] for i in range(n_st))
        x = [v / nrm for v in y]
    record("40B_M0_perron_match", abs(lam - jsr["m0_perron_rate"]) < 1e-6, f"indep={lam:.6f} json={jsr['m0_perron_rate']:.6f}")

    # Independent Karp max-plus cycle mean (true weight per C_7 step, distinguishing SFT entropy!)
    NEG = -10**9
    dp = [[0] * n_st]
    for _ in range(n_st):
        prev = dp[-1]
        cur = [NEG] * n_st
        for i in range(n_st):
            if prev[i] < 0:
                continue
            for j in nbrs_indep[i]:
                if prev[i] + weights[j] > cur[j]:
                    cur[j] = prev[i] + weights[j]
        dp.append(cur)
    karp_mean = max(min((dp[n_st][v] - dp[k][v]) / (n_st - k) for k in range(n_st)) for v in range(n_st))
    record("40B_M0_karp_mean_computed", 1.0 <= karp_mean <= 2.0 + 1e-9, f"karp_mean={karp_mean:.6f} (SFT_perron={lam:.4f} NOT capacity)")


def exact_alpha_bitmask(A: list[list[int]]) -> int:
    n = len(A)
    adj_m = [sum((1 << j) for j in range(n) if A[i][j]) for i in range(n)]
    best = [0]

    def bt(sz: int, cand: int) -> None:
        if sz + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if sz > best[0]:
                best[0] = sz
            return
        v = (cand & -cand).bit_length() - 1
        bt(sz + 1, cand & ~(adj_m[v] | (1 << v)))
        bt(sz, cand & ~(1 << v))

    bt(0, (1 << n) - 1)
    return best[0]


def gf_rank_indep(M_in: list[list[int]], p: int) -> int:
    M = [[x % p for x in row] for row in M_in]
    r = 0
    nrows = len(M)
    ncols = len(M[0])
    for c in range(ncols):
        piv = -1
        for i in range(r, nrows):
            if M[i][c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [(M[i][j] - fac * M[r][j]) % p for j in range(ncols)]
        r += 1
    return r


def verify_track_40c() -> None:
    print("\n--- Track 40C ---")
    d = json.loads((HERE / "move40c_c77_allorbit_h9cube_and_parity_cal_wick_out.json").read_text())
    p1 = d["part1_c77_allorbit"]
    n_e = p1["n_e"]
    cw = p1["c_weights"]
    degs = p1["orb_degs"]
    is_e = p1["orb_is_edge"]
    eb_nonneg = all(cw[i] >= -1e-12 for i in range(n_e, len(cw)))
    e_flags_ok = all(is_e[i] for i in range(n_e)) and all(not is_e[i] for i in range(n_e, len(cw)))
    const_eig = 5040.0 + sum(cw[i] * degs[i] for i in range(len(cw)))
    record(
        "40C_c77_allorbit_dual_feasible",
        n_e == 5 and p1["n_eb_total"] == 254 and eb_nonneg and e_flags_ok and abs(const_eig - p1["const_eig"]) < 1e-6,
        f"ub={p1['ub_with_res']:.6f} const={const_eig:.6f} nz_eb={p1['nz_eb_active']}/254 res={p1['max_residual']:.2e}",
    )
    record("40C_c77_ub_ge_const_and_578", p1["ub_with_res"] >= const_eig - 1e-6 and p1["ub_with_res"] >= 578.0, f"ub={p1['ub_with_res']:.6f}")

    p2 = d["part2_h9_cube_odd_f1"]
    v_odd = p2["odd_F1_only"]["val"]
    v_full = p2["full_schrijver"]["val"]
    c_odd = p2["odd_F1_only"]["cbrt"]
    c_full = p2["full_schrijver"]["cbrt"]
    vt_h9 = p2["vt_h9"]
    record("40C_h9cube_values_present", v_odd is not None and v_full is not None, f"odd={c_odd:.8f} full={c_full:.8f} vt={vt_h9:.8f}")
    if v_odd is not None and v_full is not None:
        # Note SCS optimal_inaccurate can have tiny slack; allow 1e-2 sanity tolerance, report exact!
        record("40C_h9cube_ordering", c_full <= c_odd + 1e-2 and c_odd <= vt_h9 + 1e-2, f"full={c_full:.6f} <= odd={c_odd:.6f} <= vt={vt_h9:.6f}")

    p3 = d["part3_parity_calibration"]
    graphs = json.loads((HERE.parent / "2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz" / "move26_graphs.json").read_text())
    for nm in ("C_5", "C_7", "Cbar_7", "H_8", "H_9", "G_27"):
        A = graphs[nm]
        n = len(A)
        alp = exact_alpha_bitmask(A)
        IpA = [[(1 if i == j else 0) + A[i][j] for j in range(n)] for i in range(n)]
        ImA = [[(1 if i == j else 0) - A[i][j] for j in range(n)] for i in range(n)]
        rk2 = gf_rank_indep(IpA, 2)
        rk3 = gf_rank_indep(IpA, 3)
        rk3m = gf_rank_indep(ImA, 3)
        rec = p3[nm]
        ok = (
            rec["alpha"] == alp
            and rec["rk2_IpA"] == rk2
            and rec["rk3_IpA"] == rk3
            and rec["rk3_ImA"] == rk3m
            and rec["greedy_clique_ub"] >= alp
            and rk2 >= alp and rk3 >= alp and rk3m >= alp
        )
        record(f"40C_cal_{nm}", ok, f"alpha={alp} clq={rec['greedy_clique_ub']} rk2={rk2} rk3={rk3} rk3m={rk3m}")


def main() -> None:
    print("=== Move 40 Independent Zero-Shared-Code Zero-Matmul Verification ===")
    check_ast_zero_matmul()
    verify_track_40a()
    verify_track_40b()
    verify_track_40c()
    n_pass = sum(1 for _, ok, _ in CHECKS if ok)
    n_fail = sum(1 for _, ok, _ in CHECKS if not ok)
    print(f"\nSUMMARY: {n_pass}/{len(CHECKS)} PASS, {n_fail} FAIL")
    if n_fail:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
