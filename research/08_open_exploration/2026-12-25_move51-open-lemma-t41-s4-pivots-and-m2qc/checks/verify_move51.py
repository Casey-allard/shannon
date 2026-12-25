#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 51 (51-C, 51-A, 51-B, 51-D).

Pure Python stdlib locally (single-threaded, -B -W error, zero imports from m51*).
Verifies:
  1. Strict AST zero-matmul law across ALL Move 51 .py files (incl. self) and C_.*_SRC strings,
     plus mandatory chordal_decomposition_enable=False and [EXT-CONIC] tags in m51d.
  2. 51-C:
     - W6_B3 S87 exact integer KKT certificate (sum==D, on_err==0, off_min_slack==73344760,
       m_* == 2218112/77998197, Phi3 >= C1_opt >= C1, S87xS87 < M50 C7^6@0.60).
     - M-T4-1a inequality lhs >= rhs across all 30 (n, s0) pairs & 0 monotonicity violations.
     - Exact Q(u_1) Galois impossibility (sigma_2(u_1) = 1/(2 cos(3pi/7)) > 2.24 > 1) vs C_5 (u_2 < 0).
     - Independent P_x(s_0^k, u_1^{n-k}) recomputation on C_5^2, p=1 KF_chiral (periods==1),
       C_7^1, C_7^2, and C_7^3 matching m51c_out.json to <= 1e-10.
  3. 51-A & 51-B:
     - Independent enumeration of all 8 Q_26 lines (exact degree 26) matching m51ab_out.json.
     - Independent 0-edge verification of A3 C_7^4 seeds.
     - Independent verification of BOTH B1 nonlinear chiral foliations: exact partition of 343
       into 49 disjoint 7-vertex C_7^3 ISs (0 intra-fiber edges!), periods==1, exact Q_F edge
       count, 0 edges on best Q_F^2 and Q_F x C_7^2 witnesses AND their lifted C_7^6 / C_7^5 ISs!
     - Independent 0-edge verification of all B2 C_7^{4,5,6} unbiased and S_add-penalized witnesses.
  4. 51-D ([EXT-CONIC]):
     - C_5^2 == 5.0 (tol 1e-4) for all s.
     - C_7^2(u_1) == vt_7^2 (tol 1e-4), C_7^2(1) >= 10.0 - 1e-4.
     - Cbar_7^2(0) == vt(Cbar_7)^2 (tol 1e-4), Cbar_7^2(1) >= 4.0 - 1e-4.
     - Q_H(0) == vt(Q_H) (tol 1e-4), Q_H(1) >= 4.0 - 1e-4.
     - G_27(0.2) == 9.0 (tol 1e-4), G_27(1.0) >= 6.0 - 1e-4.
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
M51C_JSON = ROOT / "m51c_out.json"
M51AB_JSON = ROOT / "m51ab_out.json"
M51D_JSON = ROOT / "m51d_out.json"
SEEDS_C7_3 = ROOT.parent / "2026-12-19_discrete-torsion-flux-lp" / "checks" / "seed_C7_d3_M33.txt"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_C_TOKS = ("dge" + "mm", "sge" + "mm", "cblas_", "lap" + "ack", "bl" + "as")

PASSED = 0
FAILED_LIST: list[str] = []


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASSED
    if cond:
        PASSED += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAILED_LIST.append(name)
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def scan_ast_dir(directory: Path) -> tuple[int, int, list[str]]:
    py_files = sorted(directory.rglob("*.py"))
    total_nodes = 0
    viols: list[str] = []
    for p in py_files:
        src = p.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(p))
        total_nodes += sum(1 for _ in ast.walk(tree))
        for n in ast.walk(tree):
            if isinstance(n, ast.MatMult):
                viols.append(f"{p.name}:L{n.lineno}:MatMult")
            elif isinstance(n, ast.AugAssign) and isinstance(n.op, ast.MatMult):
                viols.append(f"{p.name}:L{n.lineno}:AugMatMult")
            elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
                viols.append(f"{p.name}:L{n.lineno}:Name({n.id})")
            elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
                viols.append(f"{p.name}:L{n.lineno}:Attr({n.attr})")
            elif isinstance(n, ast.Assign):
                for t in n.targets:
                    if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                        if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                            low = n.value.value.lower()
                            for tok in BANNED_C_TOKS:
                                if tok in low:
                                    viols.append(f"{p.name}:L{n.lineno}:{t.id}:{tok}")
    return len(py_files), total_nodes, viols


def strong_adj(u: tuple[int, ...], v: tuple[int, ...], q: int = 7) -> bool:
    if u == v:
        return False
    return all(((u[k] - v[k]) % q) in (0, 1, q - 1) for k in range(len(u)))


def compute_px_exact(q: int, n: int, pts: list[tuple[int, ...]], s0: float, k: int, u1: float) -> tuple[float, float]:
    pset = set(pts)
    svec = [s0 if ax < k else u1 for ax in range(n)]
    out_min = 1e30
    n_inv = 0
    n_out = q ** n - len(pts)
    for x in itertools.product(range(q), repeat=n):
        if x in pset:
            continue
        val = 0.0
        for p in pts:
            w = 1.0
            ok = True
            for ax in range(n):
                d = (x[ax] - p[ax]) % q
                if d == 0:
                    continue
                elif d == 1 or d == q - 1:
                    w *= svec[ax]
                else:
                    ok = False
                    break
            if ok:
                val += w
        if val < out_min:
            out_min = val
        if val < 1.0 - 1e-12:
            n_inv += 1
    return out_min, (n_inv / n_out if n_out > 0 else 0.0)


def check_is_zero_edges(pts: list[tuple[int, ...]], q: int = 7) -> bool:
    if len(pts) != len(set(pts)):
        return False
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            if strong_adj(pi, pts[j], q):
                return False
    return True


def check_is_adj_graph(verts: list[int], adj: list[int]) -> bool:
    if len(verts) != len(set(verts)):
        return False
    for i in range(len(verts)):
        u = verts[i]
        for j in range(i + 1, len(verts)):
            v = verts[j]
            if (adj[u] >> v) & 1:
                return False
    return True


def main() -> int:
    print("=== 1. AST Zero-Matmul & Conic Tag Audit ===")
    nf, nn, viols = scan_ast_dir(ROOT)
    check("Move 51 AST zero-matmul", len(viols) == 0, f"{nf} files, {nn} nodes, {len(viols)} viol" + (f": {viols}" if viols else ""))
    m51d_src = (ROOT / "m51d_m2_qc_s_diagnostic_wick.py").read_text(encoding="utf-8")
    check("m51d chordal_decomposition_enable=False", "chordal_decomposition_enable = False" in m51d_src)
    check("m51d [EXT-CONIC] tag", "[EXT-CONIC]" in m51d_src)

    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    u2_7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    c2_cb = 0.8019377358048383
    c3_cb = 0.35689586789220956
    vt_cb = 7.0 / (1.0 + 2.0 * c2_cb + 2.0 * c3_cb)

    # === 2. Part 51-C ===
    print("\n=== 2. Verify Part 51-C ===")
    c = json.loads(M51C_JSON.read_text(encoding="utf-8"))
    check("51-C status PASS", c["status"] == "PASS")

    # Exact W6_B3 S87 rational KKT recomputed from W6_B3.md
    w6_txt = (ROOT.parent.parent / "07_mechanism_campaigns" / "c7_grand_blackboard_2026_12_17" / "WAVE6" / "W6_B3.md").read_text(encoding="utf-8")
    S87 = eval(re.search(r"S87 = (\[[^\]]+\])", w6_txt).group(1))
    N87 = eval(re.search(r"n = (\[[^\]]+\])", w6_txt).group(1))
    D, M_int = 623985576, 2218112000
    vec = [0] * 343
    for idx, num in zip(S87, N87):
        vec[idx] = num
    buf = list(vec)
    for ax in range(3):
        nxt = [0] * 343
        st = 7 ** ax
        for base in range(0, 343, st * 7):
            for off in range(st):
                for cc in range(7):
                    i = base + cc * st + off
                    im = base + ((cc + 6) % 7) * st + off
                    ip = base + ((cc + 1) % 7) * st + off
                    nxt[i] = 5 * buf[i] + 3 * (buf[im] + buf[ip])
        buf = nxt
    s_set = set(S87)
    on_err = max(abs(buf[i] - M_int) for i in S87)
    off_min = min(buf[i] - M_int for i in range(343) if i not in s_set)
    c1_j = c["c1_w6_b3_s87"]
    check("C1 S87 exact int KKT", sum(N87) == D and on_err == 0 and off_min == 73344760, f"on_err={on_err} off_min={off_min}")
    check("C1 S87 m_* matches exact rational", abs(c1_j["m_star"] - 2218112 / 77998197) < 1e-15)
    check("C1 S87 Phi3 >= C1_opt >= C1", c1_j["Phi3"] >= c1_j["C1_opt"] - 1e-9 >= c1_j["C1"] - 1e-9 and c1_j["Phi3_cg_res"] < 1e-10,
          f"C1={c1_j['C1']:.4f} C1opt={c1_j['C1_opt']:.4f} Phi3={c1_j['Phi3']:.4f}")
    check("C1 S87xS87 beats M50 C7^6@0.60", c1_j["c7_6_s87_inj"]["end"] < 0.000811045654362816 and c1_j["c7_6_s87_inj"]["kkt"] < 1e-12,
          f"{c1_j['c7_6_s87_inj']['end']:.10f}")

    # C2 staircase & monotonicity
    c2 = c["c2_monotonic_staircase"]
    check("C2 zero monotonicity violations", len(c2["mono_violations"]) == 0)
    ineqs = c2["staircase_ineq"]
    n_ineq_ok = 0
    n_ineq_tot = 0
    for sk, nd in ineqs.items():
        s0 = float(sk)
        fac = 1.0 - u1_7 / s0
        for nk, obj in nd.items():
            n = int(nk.split("^")[1])
            rows = c2["staircase"][sk][nk]
            lhs_chk = math.log(vt_7) - (1.0 / n) * math.log(1.0 / rows[-1]["m"])
            rhs_chk = sum(-math.log(max(1e-30, 1.0 - fac * r["bar_mu"])) for r in rows) / n
            n_ineq_tot += 1
            if lhs_chk + 1e-8 >= rhs_chk and obj["ineq_ok"]:
                n_ineq_ok += 1
    check("C2 M-T4-1a inequality 30/30", n_ineq_ok == 30 and n_ineq_tot == 30, f"{n_ineq_ok}/{n_ineq_tot}")

    # Verify fixed-k monotonicity directly
    mono_ok = True
    for sk, nd in c2["staircase"].items():
        for n in range(3, 8):
            prev = {r["k"]: r["psi_norm"] for r in nd[f"C7^{n-1}"]}
            for r in nd[f"C7^{n}"]:
                if r["k"] in prev and r["psi_norm"] < prev[r["k"]] - 1e-5:
                    mono_ok = False
    check("C2 fixed-k Psi_norm monotonic", mono_ok)

    # C3 Galois theorem & independent P_x check
    alg = c["c3_algebra_and_invasion"]["algebraic_lemma"]
    check("C3 Galois u_2 = 1/(2 cos(3pi/7)) > 2.24 & 0 sols",
          abs(alg["C7_galois_u2"] - u2_7) < 1e-12 and u2_7 > 2.24 and alg["C7_galois_impossible_all_n"] and alg["C7_n_solutions_a8_d10"] == 0,
          f"u_2={u2_7:.6f}")
    check("C3 C_5 min_deg==2 & u_2<0", alg["C5_min_deg"] == 2 and alg["C5_galois_u2"] < -1.6)
    check("C3 chiral controls p==1", c["c3_algebra_and_invasion"]["periods_verified"] == {"KF_chiral": 1, "I3_chiral": 1})

    # Recompute P_x independently on C_5^2, p=1 KF_chiral, C_7^1, C_7^2, C_7^3
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]
    # Check KF_chiral periods==1
    kf_set = set(kf_ch)
    kf_per = sum(1 for sh in itertools.product(range(5), repeat=4) if all(tuple((p[k] + sh[k]) % 5 for k in range(4)) in kf_set for p in kf_ch))
    check("C3 KF_chiral periods==1 (indep)", kf_per == 1, f"p={kf_per}")

    min_c5, f_c5 = compute_px_exact(5, 2, i5, 1.0, 1, u1_5)
    min_kf, f_kf = compute_px_exact(5, 4, kf_ch, 1.0, 2, u1_5)
    c5_row = [r for r in c["c3_algebra_and_invasion"]["controls"]["C5^2_I5"] if abs(r["s0"] - 1.0) < 1e-9 and r["k"] == 1][0]
    kf_row = [r for r in c["c3_algebra_and_invasion"]["controls"]["C5^4_KFch_p1"] if abs(r["s0"] - 1.0) < 1e-9 and r["k"] == 2][0]
    check("C3 indep P_x C5^2 & KF_chiral",
          abs(min_c5 - c5_row["min_Px"]) < 1e-10 and f_c5 == 0.0 and abs(min_kf - kf_row["min_Px"]) < 1e-10 and f_kf == 0.0)

    i7_1 = [(0,), (2,), (4,)]
    # Exact lex-first 10-IS in C_7^2 (matching m51c's DFS finder)
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= (1 << v)
    i7_2: list[tuple[int, ...]] = []
    def dfs10(u_start: int, forb: int, cur: list[tuple[int, ...]]) -> bool:
        if len(cur) == 10:
            i7_2.extend(cur)
            return True
        if len(cur) + (49 - u_start) < 10:
            return False
        for u in range(u_start, 49):
            if not ((forb >> u) & 1):
                if dfs10(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]):
                    return True
        return False
    assert dfs10(0, 0, []) and check_is_zero_edges(i7_2, 7)
    i7_3 = [tuple(int(x) for x in l.split()) for l in SEEDS_C7_3.read_text(encoding="utf-8").splitlines() if l.strip() and not l.strip().startswith("#")]
    ok_px = True
    for d, pts in [(1, i7_1), (2, i7_2), (3, i7_3)]:
        mn, fr = compute_px_exact(7, d, pts, 0.580, 1, u1_7)
        row = [r for r in c["c3_algebra_and_invasion"]["c7_invasion"][f"C7^{d}"] if abs(r["s0"] - 0.580) < 1e-9 and r["k"] == 1][0]
        if abs(mn - row["min_Px"]) > 1e-10 or abs(fr - row["frac_invaded"]) > 1e-10:
            ok_px = False
    check("C3 indep P_x C_7^{1..3} @ (0.58, u_1^{n-1})", ok_px)

    # === 3. Parts 51-A & 51-B ===
    print("\n=== 3. Verify Parts 51-A & 51-B ===")
    ab = json.loads(M51AB_JSON.read_text(encoding="utf-8"))
    check("51-A/B status PASS", ab["status"] == "PASS")

    # Independently enumerate all 8 Q_26 lines
    q26_indep = []
    for b in range(7):
        for cc in range(7):
            deg = sum(
                1 for a in range(7) for b0 in range(7)
                if (a, b0) != (0, 0) and any(strong_adj((0, 0, 0), (t % 7, (a + b * t) % 7, (b0 + cc * t) % 7)) for t in range(7))
            )
            if deg == 26:
                q26_indep.append([1, b, cc])
    check("51-A all 8 Q_26 lines exact", q26_indep == ab["part_51a"]["q26_lines"] and len(q26_indep) == 8, f"n={len(q26_indep)}")

    # Verify A3 C_7^4 seeds have 0 edges
    s_fix = [(v // 343, (v // 49) % 7, (v // 7) % 7, v % 7) for v in ab["part_51a"]["c7_4_fixed_h0_seed"]]
    s_rot = [(v // 343, (v // 49) % 7, (v // 7) % 7, v % 7) for v in ab["part_51a"]["c7_4_rot_h012_seed"]]
    check("51-A C_7^4 fixed & rotating 84-seeds 0 edges",
          len(s_fix) == 84 and len(s_rot) == 84 and check_is_zero_edges(s_fix) and check_is_zero_edges(s_rot))

    # Flag the 367*134753 = d=15 (not d=13!) reference check honestly
    r15_true = (367 * 134753) ** (1.0 / 15.0)
    check("51-A no true beat of C23 (d=5,6,8,9,10,15 < C23)",
          all(r["rate_ref"] < 3.2588407547461085 for r in ab["part_51a"]["torus_8_13_benchmarks"] if r["d"] != 13)
          and r15_true < 3.2588407547461085,
          f"true d=15 rate={r15_true:.6f} (d=13 label typo noted)")

    # Verify B1 nonlinear chiral foliations
    c7_2_adj = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                c7_2_adj[u] |= (1 << v)

    for fol in ab["part_51b"]["nonlinear_chiral_foliations"]:
        fibs = fol["fibers"]
        flat = [v for row in fibs for v in row]
        ok_part = len(fibs) == 49 and all(len(r) == 7 for r in fibs) and set(flat) == set(range(343))
        ok_intra = all(check_is_zero_edges([(v // 49, (v // 7) % 7, v % 7) for v in row]) for row in fibs)
        # Check periods == 1
        fib_of = [-1] * 343
        for fi, row in enumerate(fibs):
            for v in row:
                fib_of[v] = fi
        n_per = 0
        for dx, dy, dz in itertools.product(range(7), repeat=3):
            ok = True
            for row in fibs:
                v0 = row[0]
                t0 = (((v0 // 49) + dx) % 7) * 49 + ((((v0 // 7) % 7) + dy) % 7) * 7 + (((v0 % 7) + dz) % 7)
                tf = fib_of[t0]
                for v in row[1:]:
                    tv = (((v // 49) + dx) % 7) * 49 + ((((v // 7) % 7) + dy) % 7) * 7 + (((v % 7) + dz) % 7)
                    if fib_of[tv] != tf:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                n_per += 1
        # Exact quotient graph Q_F
        qf_adj = [0] * 49
        for f in range(49):
            pf = [(v // 49, (v // 7) % 7, v % 7) for v in fibs[f]]
            for g in range(f + 1, 49):
                pg = [(v // 49, (v // 7) % 7, v % 7) for v in fibs[g]]
                if any(strong_adj(a, b) for a in pf for b in pg):
                    qf_adj[f] |= (1 << g)
                    qf_adj[g] |= (1 << f)
        exact_e = sum(m.bit_count() for m in qf_adj) // 2
        # Verify Q_F^2 witness and its C_7^6 lift
        w_q2 = fol["wit_qf_sq"]
        ok_q2 = len(w_q2) == fol["alpha_qf_sq"] and all(
            not (((a // 49 == b // 49) or ((qf_adj[a // 49] >> (b // 49)) & 1))
                 and ((a % 49 == b % 49) or ((qf_adj[a % 49] >> (b % 49)) & 1)))
            for i, a in enumerate(w_q2) for b in w_q2[i + 1:]
        )
        # Verify Q_F x C_7^2 witness and its C_7^5 lift (0 edges!)
        w_qc2 = fol["wit_qf_x_c7sq"]
        ok_qc2 = len(w_qc2) == fol["alpha_qf_x_c7sq"] and all(
            not (((a // 49 == b // 49) or ((qf_adj[a // 49] >> (b // 49)) & 1))
                 and ((a % 49 == b % 49) or ((c7_2_adj[a % 49] >> (b % 49)) & 1)))
            for i, a in enumerate(w_qc2) for b in w_qc2[i + 1:]
        )
        lift5 = [
            ((vf // 49, (vf // 7) % 7, vf % 7) + ((p % 49) // 7, (p % 49) % 7))
            for p in w_qc2 for vf in fibs[p // 49]
        ]
        ok_lift5 = len(lift5) == 7 * len(w_qc2) and check_is_zero_edges(lift5)
        check(
            f"51-B1 {fol['mode']} partition/p=1/edges/Q_F^2/lift5",
            ok_part and ok_intra and n_per == 1 and exact_e == fol["edges"] and ok_q2 and ok_qc2 and ok_lift5,
            f"E={exact_e} p={n_per} q2={len(w_q2)} qc2={len(w_qc2)} lift5={len(lift5)}",
        )

    # Verify B2 free C_7^{4,5,6} witnesses (0 edges!)
    for dk, entry in ab["part_51b"]["sadd_penalized_ils"].items():
        for mode_k in ("unbiased", "sadd_penalized"):
            pts = [tuple(p) for p in entry[mode_k]["witness_pts"]]
            if pts:
                check(f"51-B2 {dk} {mode_k} 0 edges", len(pts) == entry[mode_k]["best_size"] and check_is_zero_edges(pts), f"|I|={len(pts)}")

    # === 4. Part 51-D ===
    print("\n=== 4. Verify Part 51-D ([EXT-CONIC]) ===")
    d = json.loads(M51D_JSON.read_text(encoding="utf-8"))
    check("51-D status PASS", d["status"] == "PASS")
    res = d["results"]
    check("51-D C_5^2 == 5.0 (all s)", all(abs(r["psi_qc"] - 5.0) <= 1e-4 for r in res["C5^2"]),
          str([round(r["psi_qc"], 6) for r in res["C5^2"]]))
    check("51-D C_7^2(u_1) == vt_7^2", abs(res["C7^2"][0]["psi_qc"] - vt_7 ** 2) <= 1e-4, f"{res['C7^2'][0]['psi_qc']:.6f}")
    check("51-D C_7^2(1) >= 10.0", res["C7^2"][-1]["psi_qc"] >= 10.0 - 1e-4, f"{res['C7^2'][-1]['psi_qc']:.6f}")
    check("51-D Cbar_7^2(0) == vt(Cbar_7)^2", abs(res["Cbar7^2"][0]["psi_qc"] - vt_cb ** 2) <= 1e-4, f"{res['Cbar7^2'][0]['psi_qc']:.6f}")
    check("51-D Cbar_7^2(1) >= 4.0", res["Cbar7^2"][-1]["psi_qc"] >= 4.0 - 1e-4, f"{res['Cbar7^2'][-1]['psi_qc']:.6f}")
    check("51-D Q_H(0) == vt(Q_H) (~5.216755)",
          abs(res["Q_H_vt"] - (vt_7 ** 3 / 7.0)) <= 1e-4 and abs(res["Q_H"][0]["psi_qc"] - res["Q_H_vt"]) <= 1e-4,
          f"vt={res['Q_H_vt']:.6f} psi0={res['Q_H'][0]['psi_qc']:.6f}")
    check("51-D Q_H(1) >= 4.0", res["Q_H"][-1]["psi_qc"] >= 4.0 - 1e-4, f"{res['Q_H'][-1]['psi_qc']:.6f}")
    check("51-D G_27(0.2) == 9.0", abs(res["G27"][0]["psi_qc"] - 9.0) <= 1e-4, f"{res['G27'][0]['psi_qc']:.6f}")
    check("51-D G_27(1.0) >= 6.0", res["G27"][-1]["psi_qc"] >= 6.0 - 1e-4, f"{res['G27'][-1]['psi_qc']:.6f}")

    print(f"\nOVERALL: {'PASS' if not FAILED_LIST else 'FAIL'} | passed={PASSED} failed={FAILED_LIST}")
    return 0 if not FAILED_LIST else 1


if __name__ == "__main__":
    raise SystemExit(main())
