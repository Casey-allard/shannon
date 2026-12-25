#!/usr/bin/env python3
r"""Independent zero-shared-code, zero-matmul verifier for Move 43 (M43-A/B/C).
Runs single-threaded locally with `python3 -B -W error`.
"""
from __future__ import annotations

import ast
import json
import math
import os
import re
import subprocess
from itertools import combinations_with_replacement, product
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent.parent
EXP = HERE.parent
REPO = EXP.parent.parent

BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")

PASS = 0
FAIL = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global PASS, FAIL
    if ok:
        PASS += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def ast_audit_dir() -> None:
    py_files = sorted(HERE.glob("*.py")) + sorted((HERE / "checks").glob("*.py"))
    total_nodes = 0
    viols = []
    for p in py_files:
        src = p.read_text()
        t = ast.parse(src)
        total_nodes += sum(1 for _ in ast.walk(t))
        for n in ast.walk(t):
            if isinstance(n, ast.MatMult):
                viols.append(f"{p.name}:MatMult@{n.lineno}")
            elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
                viols.append(f"{p.name}:Name({n.id})@{n.lineno}")
            elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
                viols.append(f"{p.name}:Attr({n.attr})@{n.lineno}")
            elif isinstance(n, ast.Assign):
                for tg in n.targets:
                    if isinstance(tg, ast.Name) and re.match(r"C_.*_SRC$", tg.id) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low:
                                viols.append(f"{p.name}:{tg.id}:{tok}@{n.lineno}")
    check("AST zero-matmul (all Move 43 .py + C_*_SRC)", len(viols) == 0,
          f"{len(py_files)} files / {total_nodes} nodes / {len(viols)} viol")


def indep_sup_lp(q: int, n: int, S_pts: list[tuple[int, ...]]) -> float:
    m = q // 2
    pts = list(product(range(q), repeat=n))
    N = len(pts)
    S_set = set(S_pts)
    pidx = {v: i for i, v in enumerate(pts)}
    seen = set()
    cols_vec = []
    for idx, w in enumerate(pts):
        if w == (0,) * n or max(min(c, q - c) for c in w) >= m or idx in seen:
            continue
        nw = pidx[tuple((q - c) % q for c in w)]
        seen.add(idx); seen.add(nw)
        cols_vec.append([math.cos(2.0 * math.pi * (sum(w[j] * v[j] for j in range(n)) % q) / q) for v in pts])
        if nw != idx:
            cols_vec.append([math.sin(2.0 * math.pi * (sum(w[j] * v[j] for j in range(n)) % q) / q) for v in pts])
    rr, cc, vv = [], [], []
    for xi in range(N):
        rr.append(xi); cc.append(0); vv.append(-1.0)
    for ki, vec in enumerate(cols_vec):
        for xi, val in enumerate(vec):
            if abs(val) > 1e-13:
                rr.append(xi); cc.append(1 + ki); vv.append(val)
    rhs = [-1.0 if v in S_set else 0.0 for v in pts]
    c_obj = [1.0] + [0.0] * len(cols_vec)
    res = linprog(c_obj, A_ub=csc_matrix((vv, (rr, cc)), shape=(N, 1 + len(cols_vec))),
                  b_ub=rhs, bounds=[(None, None)] * (1 + len(cols_vec)), method="highs")
    assert res.success
    return float(res.fun)


def indep_bn_p0(q: int, n: int) -> float:
    m = q // 2
    pts = list(product(range(q), repeat=n))
    def cb(v): return tuple(sorted(min(x, q - x) for x in v))
    orbs = sorted(set(combinations_with_replacement(range(m + 1), n)))
    oid = {o: i for i, o in enumerate(orbs)}
    nx = len(orbs)
    pt_o = [oid[cb(v)] for v in pts]
    osz = [0] * nx
    for i in pt_o: osz[i] += 1
    b0 = [i for i, o in enumerate(orbs) if max(o) < m and o != (0,) * n]
    rr, cc, vv, bb = [], [], [], []
    for i in range(nx): rr.append(0); cc.append(i); vv.append(float(osz[i]))
    bb.append(1.0)
    rc = 1
    for wi in b0:
        w = orbs[wi]
        acc = [0.0] * nx
        for pi, v in enumerate(pts):
            ph = sum(w[j] * v[j] for j in range(n)) % q
            acc[pt_o[pi]] += math.cos(2.0 * math.pi * ph / q)
        for i in range(nx):
            if abs(acc[i]) > 1e-13:
                rr.append(rc); cc.append(i); vv.append(acc[i])
        bb.append(0.0); rc += 1
    c_obj = [-1.0] + [0.0] * (nx - 1)
    res = linprog(c_obj, A_eq=csc_matrix((vv, (rr, cc)), shape=(rc, nx)),
                  b_eq=bb, bounds=(0.0, 1.0), method="highs")
    assert res.success
    return -float(res.fun)


def indep_trie_parse(text: str, def_name: str, depth: int) -> list[tuple[int, ...]]:
    m = re.search(rf"def {re.escape(def_name)}\s*:\s*Trie7\s+{depth}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {def_name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = [0]
    def rd():
        t = toks[pos[0]]; pos[0] += 1
        if t == "(":
            v = rd(); assert toks[pos[0]] == ")"; pos[0] += 1; return v
        if t == ".empty": return None
        if t == ".leaf": return "L"
        if t == ".node": return [rd() for _ in range(7)]
        raise ValueError(t)
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "L": pts.append(pre); return
        for i, ch in enumerate(node): walk(ch, pre + (i,))
    walk(rd(), ())
    return pts


def indep_ribet1(words: list[tuple[int, ...]], q: int) -> tuple[float, float]:
    d = len(words[0]); M = len(words)
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    delta = (vt ** d) / M - 1.0
    sl: dict[int, list[tuple[int, ...]]] = {}
    for w in words: sl.setdefault(w[0], []).append(w[1:])
    keys = sorted(sl); nk = len(keys)
    alpha = [len(sl[a]) / M for a in keys]
    coeff = vt / (1.0 + delta)
    max_res = 0.0; max_rb = 0.0
    for i in range(nk):
        row_sum = 0.0
        for j in range(nk):
            s = 0.0
            for y1 in sl[keys[i]]:
                for y2 in sl[keys[j]]:
                    kv = 1.0
                    for r in range(d - 1):
                        df = (y1[r] - y2[r]) % q
                        if df == 0: continue
                        elif df == 1 or df == q - 1: kv *= u1
                        else: kv = 0.0; break
                    s += kv
            row_sum += (s / M) - coeff * alpha[i] * alpha[j]
        rs = abs(row_sum)
        bnd = math.sqrt(max(0.0, coeff * alpha[i] * delta))
        max_res = max(max_res, rs)
        if bnd > 1e-12: max_rb = max(max_rb, rs / bnd)
    return max_res, max_rb


def verify_m43a() -> None:
    d = json.loads((HERE / "m43a_branch_a_dual_cert_out.json").read_text())
    I5 = [(a, (2 * a) % 5) for a in range(5)]
    H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
    t_i5 = indep_sup_lp(5, 2, I5)
    t_h3 = indep_sup_lp(7, 3, H3)
    check("M43-A dual_I5 t*==1.0", abs(t_i5 - 1.0) < 1e-8 and abs(t_i5 - d["part1_dual_multipliers"]["dual_I5"]["max_p_of_S"]) < 1e-8,
          f"indep={t_i5:.12f}")
    check("M43-A dual_H3 t*==1.0", abs(t_h3 - 1.0) < 1e-8 and abs(t_h3 - d["part1_dual_multipliers"]["dual_H3"]["max_p_of_S"]) < 1e-8,
          f"indep={t_h3:.12f}")

    vt7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
    for row in d["part1_dual_multipliers"]["bn_c7"]:
        p0 = indep_bn_p0(7, row["n"])
        check(f"M43-A B_{row['n']} C_7 p(0)==vt_7^-{row['n']}",
              abs(p0 - vt7 ** (-row["n"])) < 1e-9 and abs(p0 - row["p0_max"]) < 1e-9,
              f"indep={p0:.9f}")

    sp = (REPO / "ShannonC7/SmallPowers.lean").read_text()
    I10 = [(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
    I33 = indep_trie_parse(sp, "c7Pow3Trie", 3)
    I108 = indep_trie_parse(sp, "c7Pow4Trie", 4)
    KF_ch = [(a,(2*a)%5,(b+(a*a+a*a*a))%5,(2*(b+(a*a+a*a*a)))%5) for a in range(5) for b in range(5)]
    I3f = [(a,(2*a)%5,(b+a*a)%5,(2*(b+a*a))%5,(c+a*b+b*b)%5,(2*(c+a*b+b*b))%5) for a in range(5) for b in range(5) for c in range(5)]

    for nm, q, ws in [("C5_I5", 5, I5), ("C5_4_KF_chiral", 5, KF_ch), ("C5_6_I3f", 5, I3f)]:
        mr, _ = indep_ribet1(ws, q)
        check(f"M43-A Ribet-1 {nm} exact<=1e-13", mr <= 1e-13 and abs(mr - d["part2_ribet1_a3"][nm]["max_res"]) <= 1e-13,
              f"max_res={mr:.2e}")
    for nm, ws in [("I_10", I10), ("I_33", I33), ("I_108", I108)]:
        mr, mrb = indep_ribet1(ws, 7)
        check(f"M43-A Ribet-1 {nm} res/bnd<=1.0", mrb <= 1.0 and abs(mrb - d["part2_ribet1_a3"][nm]["max_res_over_bnd"]) < 1e-9,
              f"res/bnd={mrb:.6f}")


def verify_m43b() -> None:
    d = json.loads((HERE / "m43b_h9_pow4_oddf1_and_b49_out.json").read_text())
    p1 = d["part1_h9_dual1p"]
    vt = p1["vt_h9"]; vtp = p1["vtp_h9"]
    check("M43-B H_9 vt/vt' match Move 41C", abs(vt - 3.3135386222) < 1e-6 and abs(vtp - 3.3085185183) < 1e-6,
          f"vt={vt:.8f}, vtp={vtp:.8f}")
    check("M43-B H_0[diag+E] > 0 (auto odd-F_1 <= 0)", p1["min_h0_e"] > 0.0 and p1["odd_F1_nonpos_auto"] is True,
          f"min_h0_e={p1['min_h0_e']:.6f}")
    for k in (2, 3, 4):
        pk = p1["powers"][f"k_{k}"]["analytic_inv_k"]
        diag_exp = vt ** k - (vt - vtp) * (vt ** (k - 1))
        rt_exp = diag_exp ** (1.0 / k)
        check(f"M43-B H_9^{k} analytic M_k(1/{k}) formula",
              abs(pk["diag_actual"] - diag_exp) < 1e-6 and abs(pk["root"] - rt_exp) < 1e-7,
              f"rt={pk['root']:.8f}, k*gap={pk['k_times_gap']:.6f}")
    check("M43-B H_9^2 Lanczos converged (res < 1e-10)", p1["powers"]["k_2"]["res"] < 1e-10,
          f"res={p1['powers']['k_2']['res']:.2e}")
    check("M43-B H_9^3 a1=0 Lanczos converged (res < 1e-6)", p1["powers"]["k_3"]["a1_0"]["res"] < 1e-6,
          f"res={p1['powers']['k_3']['a1_0']['res']:.2e}")

    cb = d["part2_b49_tight"]["Cbar_7_2_tight"]
    vt_cbar7 = 1.0 + 1.0 / math.cos(math.pi / 7.0)
    check("M43-B B49 Cbar_7^2 tight width < 1e-6 & < vt(Cbar_7)",
          cb["lb"] < cb["ub"] and cb["width"] < 1e-6 and cb["root_ub"] < vt_cbar7,
          f"[{cb['lb']:.7f}, {cb['ub']:.7f}], root_ub={cb['root_ub']:.7f} < {vt_cbar7:.7f}")


def verify_m43c() -> None:
    sc = json.loads((HERE / "m43c_scorecard_out.json").read_text())
    km = sc["key_metrics"]
    m41a = json.loads((EXP / "2026-12-24_move41-frey-first-strike/m41a_qhp_anatomy_out.json").read_text())
    m41b_rlt = json.loads((EXP / "2026-12-24_move41-frey-first-strike/m41b_rlt3_row_relaxed_out.json").read_text())
    m41b_p23 = json.loads((EXP / "2026-12-24_move41-frey-first-strike/m41b_part23_out.json").read_text())
    m41c_cp = json.loads((EXP / "2026-12-24_move41-frey-first-strike/m41c_cayley_cutplane_out.json").read_text())
    m42a = json.loads((EXP / "2026-12-24_move42-frey-contradiction-sharpening/m42a_tracial_w323_b49_out.json").read_text())
    m42b = json.loads((EXP / "2026-12-24_move42-frey-contradiction-sharpening/m42b_trackm_multifiber_and_karp_out.json").read_text())
    m43a = json.loads((HERE / "m43a_branch_a_dual_cert_out.json").read_text())
    m43b = json.loads((HERE / "m43b_h9_pow4_oddf1_and_b49_out.json").read_text())

    ok = (
        km["m41a_qhp_deg"] == m41a["qh7"]["deg_qhp"]
        and km["m41b_rlt3_c7_4_delta_over_x0"] == m41b_rlt["C_7_4"]["delta_over_x0"]
        and km["m41b_rader_c7_5_full_ratio"] == m41b_p23["part3_rader_l2"]["C7_d5_full"]["ratio_vs_q2d3"]
        and km["m41c_cayley_s7_full_lp_lb"] == m41c_cp["C7_full"]["lp_lb"]
        and km["m42a_b46_p_cross"] == m42a["part2_b46"]["p_cross"]
        and km["m42b_karp_qh_lam"] == m42b["part2_karp"]["Q_H"]["lam_max"]
        and km["m43a_dual_h3_max_p"] == m43a["part1_dual_multipliers"]["dual_H3"]["max_p_of_S"]
        and km["m43b_b49_cbar7_2_tight_ub"] == m43b["part2_b49_tight"]["Cbar_7_2_tight"]["ub"]
    )
    check("M43-C scorecard metrics match Move 41-43 JSONs", ok and sc["n_checks_passed"] == sc["n_checks_total"],
          f"{sc['n_checks_passed']}/{sc['n_checks_total']} internal checks")
    check("M43-C LEAN4_SPECS.md exists", (HERE / "LEAN4_SPECS.md").is_file())
    diff = subprocess.check_output(["git", "diff", "--stat", "ShannonC7/"], cwd=REPO, text=True).strip()
    check("ShannonC7/ untouched (empty git diff)", diff == "")


def main() -> None:
    print("=== Independent Zero-Matmul Verifier: Move 43 ===")
    ast_audit_dir()
    verify_m43a()
    verify_m43b()
    verify_m43c()
    print(f"=== SUMMARY: {PASS} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
