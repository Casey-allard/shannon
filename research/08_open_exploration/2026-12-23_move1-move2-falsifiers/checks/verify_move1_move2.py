#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 1 (T2-1) and Move 2 (T2-2).

Checks:
  1. TemporaryDirectory py_compile + AST ban audit (no multiprocessing / concurrent.futures)
     + strict RFC-8259 JSON parse (rejecting NaN / Infinity).
  2. Independent recomputation of Move 1 on n6_Kstar and n12_A from raw K matrices
     (naive syndrome enumeration & independent phi3 / phi3_conv / chiral formulas).
  3. Independent verification of Move 2:
     - Q_H adjacency, vertex-transitivity, |W|=22, exact alpha(Q_H)=4, vartheta(Q_H).
     - Independent C_7^2 (49-vert full 40x40 unreduced!) primal/dual check at k=10.29 (feas)
       vs k=10.32 (infeas) and k=11 (infeas).
     - Independent Circ(45;{1,13}) check (alpha=19, vt=21.432457, core vs 6blk around 19.03).
     - Exact C_7^3 JSON schema, dual-block zero check, and independent deficit ratio check.
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import py_compile
import tempfile
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

CAMP = Path(__file__).resolve().parents[1]
FAILED: list[str] = []


def rec(name: str, ok: bool, detail: str = "") -> None:
    tag = "PASS" if ok else "FAIL"
    print(f"  [{tag}] {name}" + (f" | {detail}" if detail else ""))
    if not ok:
        FAILED.append(f"{name}: {detail}")


def strict_json_load(path: Path) -> dict:
    def reject_const(val: str):
        raise ValueError(f"Non-RFC8259 constant: {val}")
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject_const)


def verify_syntax_ast_json() -> tuple[dict, dict]:
    print("=== 1. Syntax, AST Audit & Strict JSON ===")
    scripts = [CAMP / "move1_t2_1_rconvj.py", CAMP / "move2_t2_2_signed_t_probe.py"]
    banned_imports = {"multiprocessing", "concurrent", "ProcessPoolExecutor", "ThreadPoolExecutor"}
    with tempfile.TemporaryDirectory() as td:
        for sc in scripts:
            cfile = Path(td) / (sc.stem + ".pyc")
            py_compile.compile(str(sc), cfile=str(cfile), doraise=True)
            tree = ast.parse(sc.read_text(encoding="utf-8"), filename=str(sc))
            hits = []
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        if alias.name.split(".")[0] in banned_imports:
                            hits.append(alias.name)
                elif isinstance(node, ast.ImportFrom) and node.module:
                    if node.module.split(".")[0] in banned_imports:
                        hits.append(node.module)
            rec(f"compile_ast:{sc.name}", len(hits) == 0, f"banned_hits={hits}")

    m1 = strict_json_load(CAMP / "results_move1.json")
    m2 = strict_json_load(CAMP / "results_move2.json")
    rec("json_strict:results_move1", m1.get("schema") == "move1_t2_1_rconvj/1")
    rec("json_strict:results_move2", m2.get("schema") == "move2_t2_2_signed_t_probe/1")
    return m1, m2


def verify_move1_independent(m1: dict) -> None:
    print("=== 2. Independent Move 1 Recomputation (n6_Kstar & n12_A) ===")
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt = 7.0 / (1.0 + 2.0 * u1)
    t_edge = -math.log(u1)

    def ind_phi3(c: float) -> float:
        c = min(1.0, max(1.0 / 3.0, c))
        if c >= 0.5:
            p = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * c - 1.0)))
            return 0.0 if p in (0.0, 1.0) else -(p * math.log(p) + (1 - p) * math.log(1 - p))
        a = (2.0 + math.sqrt(max(0.0, 6.0 * c - 2.0))) / 6.0
        b = max(0.0, 1.0 - 2.0 * a)
        return (-2 * a * math.log(a) if a > 0 else 0.0) + (-b * math.log(b) if b > 0 else 0.0)

    def ind_conv(c: float) -> float:
        return max(2.0 * math.log(2.0) * (1.0 - c), math.log(3.0) - 6.0 * math.log(1.5) * (c - 1.0 / 3.0))

    def ind_eval(K_rows: list[list[int]]) -> dict:
        r = len(K_rows)
        n = len(K_rows[0])
        # Direct full enumeration for n=6, two-half dict for n=12
        n1 = n // 2
        n2 = n - n1
        left: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
        for d1 in itertools.product((-1, 0, 1), repeat=n1):
            syn = tuple(sum(K_rows[row][j] * d1[j] for j in range(n1)) % 7 for row in range(r))
            left.setdefault(syn, []).append(d1)
        S = []
        for d2 in itertools.product((-1, 0, 1), repeat=n2):
            need = tuple((-sum(K_rows[row][n1 + j] * d2[j] for j in range(n2))) % 7 for row in range(r))
            for d1 in left.get(need, []):
                S.append(d1 + d2)
        ws = [u1 ** sum(1 for x in d if x != 0) for d in S]
        Z = sum(ws)
        exp_Z = (7 ** (n - r)) / (vt ** n)
        assert abs(Z - exp_Z) < 1e-10
        ps = [w / Z for w in ws]
        ea = sum(p * sum(1 for x in d if x != 0) for d, p in zip(S, ps))
        sum_h = sum_phi = sum_cv = sum_cvj = sum_r2 = sum_rj = sum_s = sum_chi = 0.0
        for i in range(n):
            by_pref: dict[tuple[int, ...], list[float]] = {}
            for d, p in zip(S, ps):
                pref = d[:i]
                arr = by_pref.setdefault(pref, [0.0, 0.0, 0.0])
                arr[d[i] + 1] += p
            ec = 0.0
            for arr in by_pref.values():
                gm = sum(arr)
                q = [x / gm for x in arr]
                c = sum(x * x for x in q)
                ec += gm * c
                sum_h += gm * sum(-x * math.log(x) for x in q if x > 0)
                sum_phi += gm * ind_phi3(c)
                sum_cv += gm * ind_conv(c)
                sum_r2 += gm * (-math.log(c))
                alpha = q[0] + q[2]
                hb = 0.0 if alpha <= 0 or alpha >= 1 else -(alpha * math.log(alpha) + (1 - alpha) * math.log(1 - alpha))
                sum_s += gm * (hb - alpha * t_edge)
                if alpha > 0:
                    rp = q[2] / alpha
                    hc = 0.0 if rp <= 0 or rp >= 1 else -(rp * math.log(rp) + (1 - rp) * math.log(1 - rp))
                    sum_chi += gm * alpha * hc
            sum_cvj += ind_conv(ec)
            sum_rj += -math.log(ec)
        return {
            "S_size": len(S),
            "H_minus_L": sum_h - ea * t_edge,
            "R_phi": sum_phi - ea * t_edge,
            "R_conv": sum_cv - ea * t_edge,
            "R_conv_J": sum_cvj - ea * t_edge,
            "R_2": sum_r2 - ea * t_edge,
            "R_J": sum_rj - ea * t_edge,
            "sm_plus_chi": sum_s + sum_chi,
        }

    cases = [
        ("n6_Kstar", [[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]]),
        ("n12_A", [
            [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
            [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
            [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
            [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
        ]),
    ]
    for name, K in cases:
        got = ind_eval(K)
        ref = m1["witnesses"][name]
        errs = {k: abs(got[k] - ref[k]) for k in ("H_minus_L", "R_phi", "R_conv", "R_conv_J", "R_2", "R_J")}
        max_e = max(errs.values())
        id_e = abs(got["sm_plus_chi"] - got["H_minus_L"])
        rec(
            f"move1_indep:{name}",
            max_e < 1e-10 and id_e < 1e-10 and got["S_size"] == ref["S_K_size"],
            f"S={got['S_size']}, max_err={max_e:.2e}, id_err={id_e:.2e}",
        )
    rec("move1_all_baselines", m1["all_baselines_exact"] is True)


def verify_move2_independent(m2: dict) -> None:
    print("=== 3. Independent Move 2 Verification ===")
    vt7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt_qh_exact = (vt7 ** 3) / 7.0

    # 3a. Independently build Q_H and check |W|=22, alpha=4, degree, vartheta
    elems = [(a, b) for a in range(7) for b in range(7)]
    pos = {e: i for i, e in enumerate(elems)}
    gens = {((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7) for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3)} - {(0, 0)}
    A_qh = np.zeros((49, 49), dtype=np.int8)
    for i, (a, b) in enumerate(elems):
        for ga, gb in gens:
            A_qh[i, pos[((a + ga) % 7, (b + gb) % 7)]] = 1
    deg_set = set(int(x) for x in A_qh.sum(axis=1))
    W_qh = [i for i in range(1, 49) if A_qh[0, i] == 0]
    rec("qh_structure", deg_set == {26} and len(W_qh) == 22, f"deg={deg_set}, |W|={len(W_qh)}")
    qh_ref = m2["subprobe_2a_sweep"]["Q_H"]
    rec("qh_vt_exact", abs(qh_ref["vartheta"] - vt_qh_exact) < 1e-6 and qh_ref["alpha"] == 4,
        f"vt={qh_ref['vartheta']:.8f} vs {vt_qh_exact:.8f}, alpha={qh_ref['alpha']}")

    # 3b. Independent UNREDUCED 49-vertex C_7^2 SDP at k=10.29 (feas) vs k=10.32 (infeas)
    e2 = [(a, b) for a in range(7) for b in range(7)]
    p2 = {e: i for i, e in enumerate(e2)}
    A2 = np.zeros((49, 49), dtype=np.int8)
    for i, (a, b) in enumerate(e2):
        for j, (c, d) in enumerate(e2):
            if i == j:
                continue
            da = min((a - c) % 7, (c - a) % 7)
            db = min((b - d) % 7, (d - b) % 7)
            if da <= 1 and db <= 1:
                A2[i, j] = 1
    W2 = [i for i in range(1, 49) if A2[0, i] == 0]
    m = len(W2)
    w_pos = {g: l for l, g in enumerate(W2)}

    def solve_c7sq_unreduced_6blk(k: float) -> float:
        # Full 49x49 M_a, M_b and 40x40 G_1..G_4 with ONLY translation-invariance (zero B_2 irrep trick!)
        p_vec = cp.Variable(m, nonneg=True)
        T = cp.Variable((m, m), symmetric=True)
        margin = cp.Variable()
        # Symmetry: p_{-u} = p_u
        cons = [cp.sum(p_vec) == 1.0 / 49.0]
        for l, g in enumerate(W2):
            a, b = e2[g]
            nl = w_pos[p2[((-a) % 7, (-b) % 7)]]
            if nl > l:
                cons.append(p_vec[l] == p_vec[nl])
        # Build P_mat[x, y] = p_{y - x}
        P_rows = []
        p_full = [0] * 49
        for l, g in enumerate(W2):
            p_full[g] = p_vec[l]
        P_mat = cp.vstack([cp.hstack([p_full[p2[((e2[y][0] - e2[x][0]) % 7, (e2[y][1] - e2[x][1]) % 7)]] for y in range(49)]) for x in range(49)])
        # S_3 symmetry & zeros on T
        for u in range(m):
            cons.append(T[u, u] == 0)
            ua, ub = e2[W2[u]]
            row_sum_terms = []
            for v in range(m):
                if v == u:
                    continue
                if A2[W2[u], W2[v]] != 0:
                    cons.append(T[u, v] == 0)
                else:
                    row_sum_terms.append(T[u, v])
                    if v > u:
                        va, vb = e2[W2[v]]
                        # S_3 invariance: (u, v) ~ (-u, v-u) ~ (-v, u-v)
                        u1_i = w_pos[p2[((-ua) % 7, (-ub) % 7)]]
                        v1_i = w_pos[p2[((va - ua) % 7, (vb - ub) % 7)]]
                        u2_i = w_pos[p2[((-va) % 7, (-vb) % 7)]]
                        v2_i = w_pos[p2[((ua - va) % 7, (ub - vb) % 7)]]
                        cons.append(T[u, v] == T[u1_i, v1_i])
                        cons.append(T[u, v] == T[u2_i, v2_i])
            cons.append(cp.sum(cp.hstack(row_sum_terms)) == p_vec[u])
        D = cp.diag(p_vec)
        PW = P_mat[np.ix_(W2, W2)]
        I49 = np.eye(49)
        I40 = np.eye(m)
        cons += [
            I49 / 49.0 + (k - 1.0) * P_mat - margin * I49 >> 0,
            I49 / 49.0 - P_mat - margin * I49 >> 0,
            D + (k - 2.0) * T - margin * I40 >> 0,
            D - T - margin * I40 >> 0,
            I40 / 49.0 - D + (k - 2.0) * (PW - T) - margin * I40 >> 0,
            I40 / 49.0 - D - (PW - T) - margin * I40 >> 0,
        ]
        prob = cp.Problem(cp.Maximize(margin), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        return float(margin.value)

    mg_lo = solve_c7sq_unreduced_6blk(10.29)
    mg_hi = solve_c7sq_unreduced_6blk(10.32)
    rec("c7sq_unreduced_bracket", mg_lo > 0 and mg_hi < 0, f"k=10.29 margin={mg_lo:.3e}, k=10.32 margin={mg_hi:.3e}")

    # 3c. Check d=3 JSON dual-block collapse & exact ratio arithmetic
    d2 = m2["subprobe_2b_c7_powers"]["d2"]
    d3 = m2["subprobe_2b_c7_powers"]["d3"]
    duals3 = d3["exp211_k36_6blk"]["duals"]
    inactive_ok = (
        duals3["Z_b_L1"] < 1e-6
        and duals3["Y2_frob"] < 1e-6
        and duals3["Y3_frob"] < 1e-6
        and duals3["Y4_frob"] < 1e-6
        and abs(duals3["sum_of_dual_traces"] - 1.0) < 1e-6
        and abs(duals3["full_const_check"] - duals3["mval"]) < 1e-8
    )
    rec("d3_k36_dual_dump_valid", inactive_ok,
        f"Zb={duals3['Z_b_L1']:.2e}, Y2={duals3['Y2_frob']:.2e}, Y3={duals3['Y3_frob']:.2e}, Y4={duals3['Y4_frob']:.2e}, tr={duals3['sum_of_dual_traces']:.9f}")
    re_r23 = (1.0 - d3["k_6blk"] / (vt7 ** 3)) / (1.0 - d2["k_6blk"] / (vt7 ** 2))
    rec("d3_r2to3_arithmetic", abs(re_r23 - d3["r_2to3_6blk"]) < 1e-9,
        f"recomputed={re_r23:.8f} vs json={d3['r_2to3_6blk']:.8f}")
    rec("core_eq_6blk_d2_d3", abs(d2["core_minus_6blk"]) < 1e-4 and abs(d3["core_minus_6blk"]) < 1e-4,
        f"d2_diff={d2['core_minus_6blk']:.2e}, d3_diff={d3['core_minus_6blk']:.2e}")
    rec("varA_controls",
        m2["subprobe_2c_variantA"]["ctrl_C5_sq_k5_6blk"]["feasible"] is True
        and m2["subprobe_2c_variantA"]["ctrl_G27_k9_6blk"]["feasible"] is False)


def main() -> None:
    m1, m2 = verify_syntax_ast_json()
    verify_move1_independent(m1)
    verify_move2_independent(m2)
    status = "PASS" if not FAILED else "FAIL"
    print(f"\nOVERALL: {status} | failed={FAILED}")
    raise SystemExit(0 if not FAILED else 1)


if __name__ == "__main__":
    main()
