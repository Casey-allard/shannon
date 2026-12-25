#!/usr/bin/env python3
r"""Move 44B (M44-B, wick 6c — STRICTLY ZERO-MATMUL):
  Exact Integer Projected Fiber-Multiplicity Obstruction S(x) := |{a in Z_q : (a,x) in I_d}|:
    Part 1: Audit C_5 controls (I_5, KF, KF_chiral, I_3(f)) and ALL C_7 witnesses
            (I_10, I_33, I_108, I_367, I_1109, I_1120, I_3686, I_12143 [12,144 rows]):
            - verify independence (0 edges),
            - verify S(x) <= alpha(C_q), S(x)+S(y) <= alpha(C_q) on edges,
            - verify A_2 = {S>=2} is an IS and A_3 = {S==3} is isolated from A_1,
            - exact multiplicity histogram (mu_1, mu_2, mu_3) & per-multiplicity
              Lovasz local ratio r_m = avg_{S(x)=m} (K_{u1}^{ox(d-1)} S)(x) / m (d<=6),
            - k=2 fiber multiplicity S_2(x) (S_2(x)+S_2(y) <= 10, A_{>=6} IS!).
    Part 2: Exact HiGHS LP fiber-multiplicity ceilings on C_7^{2,3} & C_5^{2,3}.
"""
from __future__ import annotations

import ast
import json
import math
import os
import re
import time
from itertools import product
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent.parent
BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}


def ast_check(p: Path) -> None:
    t = ast.parse(p.read_text())
    vs = [n.lineno for n in ast.walk(t) if isinstance(n, ast.MatMult) or (isinstance(n, ast.Name) and n.id in BANNED_IDS) or (isinstance(n, ast.Attribute) and n.attr in BANNED_IDS)]
    assert not vs, f"AST violation: {vs}"


def find_f(rel: str) -> Path:
    loc = HERE / Path(rel).name
    return loc if loc.exists() else REPO / rel


def parse_lean_trie(text: str, def_name: str, depth: int) -> list[tuple[int, ...]]:
    m = re.search(rf"def {re.escape(def_name)}\s*:\s*Trie7\s+{depth}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {def_name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = [0]
    def rd():
        t = toks[pos[0]]; pos[0] += 1
        if t == "(": v = rd(); assert toks[pos[0]] == ")"; pos[0] += 1; return v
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


def parse_txt_words(path: Path, expected_d: int | None = None) -> list[tuple[int, ...]]:
    out = []
    for line in path.read_text().splitlines():
        nums = re.findall(r"\d+", line)
        if not nums:
            continue
        if expected_d is not None and len(nums) != expected_d:
            continue
        out.append(tuple(int(x) for x in nums))
    return out


def is_adj(u: tuple[int, ...], v: tuple[int, ...], q: int) -> bool:
    if u == v: return False
    for a, b in zip(u, v):
        d = (a - b) % q
        if d != 0 and d != 1 and d != q - 1:
            return False
    return True


def check_indep_fast(words: list[tuple[int, ...]], q: int) -> int:
    """Exact edge count in strong power C_q^d via bucketed neighbor lookup (fast even for 12k words!)."""
    d = len(words[0])
    s = set(words)
    if len(words) <= 1500:
        edges = 0
        for i in range(len(words)):
            wi = words[i]
            for j in range(i + 1, len(words)):
                if is_adj(wi, words[j], q):
                    edges += 1
        return edges
    # For large d=7,8: 3^d = 2187/6561 neighbors -> direct hash lookup!
    edges = 0
    for w in words:
        for deltas in product((0, 1, q - 1), repeat=d):
            if not any(deltas): continue
            nb = tuple((w[c] + deltas[c]) % q for c in range(d))
            if nb in s and nb > w:
                edges += 1
    return edges


def check_fiber_graph_edges(S_map: dict[tuple[int, ...], int], q: int, alpha_cap: int) -> tuple[int, int, int]:
    """Return (n_viol_sum, n_edges_A2, n_edges_A3_to_A1)."""
    pts = list(S_map.keys())
    d_sub = len(pts[0])
    viol = 0; e_a2 = 0; e_a3 = 0
    if len(pts) <= 1500:
        for i in range(len(pts)):
            pi = pts[i]; si = S_map[pi]
            for j in range(i + 1, len(pts)):
                pj = pts[j]
                if is_adj(pi, pj, q):
                    sj = S_map[pj]
                    if si + sj > alpha_cap: viol += 1
                    if si >= 2 and sj >= 2: e_a2 += 1
                    if (si == alpha_cap and sj >= 1) or (sj == alpha_cap and si >= 1): e_a3 += 1
    else:
        for pi, si in S_map.items():
            for deltas in product((0, 1, q - 1), repeat=d_sub):
                if not any(deltas): continue
                nb = tuple((pi[c] + deltas[c]) % q for c in range(d_sub))
                if nb in S_map and nb > pi:
                    sj = S_map[nb]
                    if si + sj > alpha_cap: viol += 1
                    if si >= 2 and sj >= 2: e_a2 += 1
                    if (si == alpha_cap and sj >= 1) or (sj == alpha_cap and si >= 1): e_a3 += 1
    return viol, e_a2, e_a3


def apply_K_u1_sparse(S_map: dict[tuple[int, ...], int], q: int) -> dict[int, list[float]]:
    """Compute (K_{u1}^{ox d_sub} S)(x) / S(x) for every x in supp(S), grouped by S(x) = m."""
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    pts = list(S_map.keys())
    d_sub = len(pts[0])
    by_m: dict[int, list[float]] = {}
    if len(pts) <= 1200:
        for x, sx in S_map.items():
            tot = 0.0
            for y, sy in S_map.items():
                kv = 1.0
                for r in range(d_sub):
                    df = (x[r] - y[r]) % q
                    if df == 0: continue
                    elif df == 1 or df == q - 1: kv *= u1
                    else: kv = 0.0; break
                tot += kv * sy
            by_m.setdefault(sx, []).append(tot / sx)
    return by_m


def part1_anatomy() -> dict:
    sp = find_f("ShannonC7/SmallPowers.lean").read_text()
    p6 = find_f("ShannonC7/Pow6Lower.lean").read_text()
    j1120 = json.loads(find_f("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json").read_text())
    arr1120 = j1120.get("points") or j1120.get("witness") or j1120.get("set") or next(v for v in j1120.values() if isinstance(v, list) and len(v) == 1120) if isinstance(j1120, dict) else j1120
    w3686 = parse_txt_words(find_f("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"), 7)
    w12143 = parse_txt_words(find_f("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d8_M12143.txt"), 8)

    sets = [
        ("C5_I5", 5, [(a, (2 * a) % 5) for a in range(5)]),
        ("C5_4_KF", 5, [(a,(2*a)%5,(b+a*a)%5,(2*(b+a*a))%5) for a in range(5) for b in range(5)]),
        ("C5_4_KF_chiral", 5, [(a,(2*a)%5,(b+(a*a+a*a*a))%5,(2*(b+(a*a+a*a*a)))%5) for a in range(5) for b in range(5)]),
        ("C5_6_I3f", 5, [(a,(2*a)%5,(b+a*a)%5,(2*(b+a*a))%5,(c+a*b+b*b)%5,(2*(c+a*b+b*b))%5) for a in range(5) for b in range(5) for c in range(5)]),
        ("I_10", 7, [(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]),
        ("I_33", 7, parse_lean_trie(sp, "c7Pow3Trie", 3)),
        ("I_108", 7, parse_lean_trie(sp, "c7Pow4Trie", 4)),
        ("I_367", 7, [(i,) + w for i in range(7) for w in parse_lean_trie(sp, f"ps367Slice{i}", 4)]),
        ("I_1109", 7, [(i,) + w for i in range(7) for w in parse_lean_trie(p6, f"d6_1109_Slice{i}", 5)]),
        ("I_1120", 7, [tuple(int(x) for x in r) for r in arr1120]),
        ("I_3686", 7, w3686),
        ("I_12143", 7, w12143),
    ]

    out = {}
    for nm, q, words in sets:
        d = len(words[0]); M = len(words)
        alpha1 = 2 if q == 5 else 3
        alpha2 = 5 if q == 5 else 10
        n_edges = check_indep_fast(words, q)
        # k=1 fiber along coordinate 0 (and avg histogram over all coords if d <= 6)
        coords_check = range(d) if d <= 6 else (0,)
        hist_avg = {m: 0.0 for m in range(1, alpha1 + 1)}
        max_S = 0; tot_viol = 0; tot_ea2 = 0; tot_ea3 = 0
        r_by_m: dict[int, list[float]] = {m: [] for m in range(1, alpha1 + 1)}
        coord0_rec = None
        for ax in coords_check:
            S_map: dict[tuple[int, ...], int] = {}
            for w in words:
                key = w[:ax] + w[ax + 1:]
                S_map[key] = S_map.get(key, 0) + 1
            ms = max(S_map.values()); max_S = max(max_S, ms)
            viol, ea2, ea3 = check_fiber_graph_edges(S_map, q, alpha1)
            tot_viol += viol; tot_ea2 += ea2; tot_ea3 += ea3
            cnt = {m: 0 for m in range(1, alpha1 + 1)}
            for val in S_map.values(): cnt[val] = cnt.get(val, 0) + 1
            for m in range(1, alpha1 + 1): hist_avg[m] += cnt.get(m, 0) / len(coords_check)
            if d <= 6:
                rm = apply_K_u1_sparse(S_map, q)
                for m, vals in rm.items():
                    r_by_m.setdefault(m, []).extend(vals)
            if ax == 0:
                coord0_rec = {"n_A1": len(S_map), "counts": cnt, "viol": viol, "e_A2": ea2, "e_A3_A1": ea3}

        # k=2 fiber along coords (0, 1) if d >= 3
        k2_rec = None
        if d >= 3:
            S2_map: dict[tuple[int, ...], int] = {}
            for w in words:
                key = w[2:]
                S2_map[key] = S2_map.get(key, 0) + 1
            max_S2 = max(S2_map.values())
            thr = 3 if q == 5 else 6
            # Check S2(x)+S2(y) <= alpha2 and A_{>=thr} IS
            viol2 = 0; ea_hi = 0
            pts2 = list(S2_map.keys()); ds2 = len(pts2[0])
            if len(pts2) <= 1500:
                for i in range(len(pts2)):
                    pi = pts2[i]; si = S2_map[pi]
                    for j in range(i + 1, len(pts2)):
                        pj = pts2[j]
                        if is_adj(pi, pj, q):
                            sj = S2_map[pj]
                            if si + sj > alpha2: viol2 += 1
                            if si >= thr and sj >= thr: ea_hi += 1
            else:
                for pi, si in S2_map.items():
                    for deltas in product((0, 1, q - 1), repeat=ds2):
                        if not any(deltas): continue
                        nb = tuple((pi[c] + deltas[c]) % q for c in range(ds2))
                        if nb in S2_map and nb > pi:
                            sj = S2_map[nb]
                            if si + sj > alpha2: viol2 += 1
                            if si >= thr and sj >= thr: ea_hi += 1
            k2_rec = {"n_A1": len(S2_map), "max_S2": max_S2, "viol_sum_gt_alpha2": viol2, "e_A_ge_thr": ea_hi, "thr": thr}

        r_means = {str(m): (sum(vs) / len(vs) if vs else None) for m, vs in r_by_m.items()}
        r_maxs = {str(m): (max(vs) if vs else None) for m, vs in r_by_m.items()}
        out[nm] = {
            "q": q, "d": d, "M": M, "n_edges": n_edges, "alpha1": alpha1,
            "max_S": max_S, "tot_viol_sum": tot_viol, "tot_e_A2": tot_ea2, "tot_e_A3_A1": tot_ea3,
            "coord0": coord0_rec, "avg_counts": {str(m): hist_avg[m] for m in range(1, alpha1 + 1)},
            "avg_word_frac": {str(m): (m * hist_avg[m] / M) for m in range(1, alpha1 + 1)},
            "local_ratio_mean": r_means, "local_ratio_max": r_maxs,
            "k2_fiber": k2_rec,
        }
        print(f"  [Fiber {nm:14s}] d={d} M={M:5d} e={n_edges} maxS={max_S} viol={tot_viol} eA2={tot_ea2} eA3={tot_ea3} "
              f"wf={[round(m*hist_avg[m]/M,3) for m in range(1, alpha1+1)]} r_mean={ {k: round(v,4) for k,v in r_means.items() if v is not None} }", flush=True)
    return out


def part2_lp_ceilings() -> dict:
    """Exact HiGHS LP fiber-multiplicity ceilings on C_q^d:
       Variables: S(x) in [0, alpha1], with edge constraint S(x)+S(y) <= alpha1,
       AND clique-sum constraint sum_{x in C} S(x) <= alpha1 for every max clique C (2^d_sub cliques!),
       maximizing sum_x S(x). Also compare against MILP (integer S(x)) on C_5^{2,3} and C_7^{2,3}!
    """
    from scipy.optimize import milp, Bounds, LinearConstraint
    def solve_one(q: int, d: int, integer: bool) -> dict:
        alpha1 = 2 if q == 5 else 3
        ds = d - 1
        pts = list(product(range(q), repeat=ds))
        N = len(pts)
        # All max cliques in C_q^{ds}: shifts of {0,1}^{ds}
        rr, cc, vv, ub = [], [], [], []
        rc = 0
        for shift in pts:
            for bits in product((0, 1), repeat=ds):
                v = tuple((shift[j] + bits[j]) % q for j in range(ds))
                idx = 0
                for x in v: idx = idx * q + x
                rr.append(rc); cc.append(idx); vv.append(1.0)
            ub.append(float(alpha1)); rc += 1
        A = csc_matrix((vv, (rr, cc)), shape=(rc, N))
        c = -np.ones(N)
        if integer:
            res = milp(c, integrality=np.ones(N), bounds=Bounds(0.0, float(alpha1)),
                       constraints=LinearConstraint(A, -np.inf, np.array(ub)))
            val = -float(res.fun) if res.success else None
        else:
            res = linprog(c, A_ub=A, b_ub=np.array(ub), bounds=(0.0, float(alpha1)), method="highs")
            val = -float(res.fun) if res.success else None
        return {"q": q, "d": d, "integer": integer, "val": val, "ratio_vs_vt_d": val / ((q / (1.0 + 1.0 / math.cos(math.pi / q))) ** d) if val else None}

    out = {}
    for q, d in ((5, 2), (5, 3), (7, 2), (7, 3)):
        lp_r = solve_one(q, d, False)
        ilp_r = solve_one(q, d, True)
        out[f"C{q}_{d}"] = {"lp": lp_r, "milp": ilp_r}
        print(f"  [Fiber LP/MILP C_{q}^{d}] LP={lp_r['val']:.4f} MILP={ilp_r['val']:.4f}", flush=True)
    return out


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    p1 = part1_anatomy()
    p2 = part2_lp_ceilings()
    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "part1_anatomy": p1, "part2_lp_ceilings": p2}
    (HERE / "m44b_fiber_multiplicity_obstruction_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 44B complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
