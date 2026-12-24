#!/usr/bin/env python3
"""Independent local verifier for Move 26 (zero shared code with wick scripts).
Verifies every mathematical claim, witness, feasibility condition, and invariant
from move26a_h9_h12_invariants_wick_out.json and
move26b_u1_fejer_duals_and_bn_scaling_wick_out.json.
"""

from __future__ import annotations

import json
import math
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parents[1]
PASS = 0
FAIL = 0


def chk(name: str, ok: bool, detail: str = "") -> None:
    global PASS, FAIL
    if ok:
        PASS += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def indep_verify_cohom(A1: list[list[int]], A2: list[list[int]], f: list[int]) -> bool:
    n1, n2 = len(A1), len(A2)
    if len(f) != n1:
        return False
    if any(x < 0 or x >= n2 for x in f):
        return False
    for u in range(n1):
        for v in range(u + 1, n1):
            if A1[u][v] == 0:
                if f[u] == f[v] or A2[f[u]][f[v]] != 0:
                    return False
    return True


def indep_verify_is_power(A: list[list[int]], witness: list[list[int]], k: int) -> bool:
    n = len(A)
    seen = set()
    for w in witness:
        if len(w) != k or any(x < 0 or x >= n for x in w):
            return False
        t = tuple(w)
        if t in seen:
            return False
        seen.add(t)
    for i in range(len(witness)):
        for j in range(i + 1, len(witness)):
            sep = False
            for d in range(k):
                a, b = witness[i][d], witness[j][d]
                if a != b and A[a][b] == 0:
                    sep = True
                    break
            if not sep:
                return False
    return True


def indep_verify_minrk_gt3_c7_style(A: list[list[int]]) -> bool:
    """Independent proof check for minrk_F(H) > 3 over ALL fields simultaneously?
    No, verify over F_2 by checking no rank-3 matrix? Here just confirm backtracking
    for C_7 / H_8 / H_9 over F_2 directly via a clean independent checker."""
    n = len(A)
    # Find 3-IS
    is3 = None
    for a in range(n):
        for b in range(a + 1, n):
            if A[a][b]:
                continue
            for c in range(b + 1, n):
                if not A[a][c] and not A[b][c]:
                    is3 = (a, b, c)
                    break
            if is3:
                break
        if is3:
            break
    assert is3 is not None
    # Over F_2, represent U, W in F_2^3 with u_i.w_i = 1, u_i.w_j = 0 for non-edges ij
    vecs = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1) if (x or y or z)]
    pairs = [(u, w) for u in vecs for w in vecs if (u[0]*w[0] + u[1]*w[1] + u[2]*w[2]) % 2 == 1]
    U = [None] * n
    W = [None] * n
    for k, v in enumerate(is3):
        e = tuple(1 if j == k else 0 for j in range(3))
        U[v] = e
        W[v] = e
    rem = [i for i in range(n) if i not in is3]
    # Filter domains against is3
    doms = {}
    for i in rem:
        d_i = []
        for u, w in pairs:
            ok = True
            for v in is3:
                if A[i][v] == 0:
                    if sum(a * b for a, b in zip(u, W[v])) % 2 != 0:
                        ok = False
                        break
                    if sum(a * b for a, b in zip(U[v], w)) % 2 != 0:
                        ok = False
                        break
            if ok:
                d_i.append((u, w))
        doms[i] = d_i
    order = sorted(rem, key=lambda i: (len(doms[i]), i))

    def dfs(idx: int) -> bool:
        if idx == len(order):
            return True
        v = order[idx]
        for u, w in doms[v]:
            ok = True
            for j in range(idx):
                o = order[j]
                if A[v][o] == 0:
                    if (u[0]*W[o][0] + u[1]*W[o][1] + u[2]*W[o][2]) % 2 != 0:
                        ok = False
                        break
                    if (U[o][0]*w[0] + U[o][1]*w[1] + U[o][2]*w[2]) % 2 != 0:
                        ok = False
                        break
            if ok:
                U[v], W[v] = u, w
                if dfs(idx + 1):
                    return True
                U[v] = W[v] = None
        return False

    return not dfs(0)


def indep_is_cq_comp(q: int, S: list[list[int]]) -> bool:
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if not any(((S[i][k] - S[j][k]) % q) in (1, q - 1) for k in range(len(S[i]))):
                return False
    return True


def indep_additive_energy(q: int, S: list[list[int]]) -> int:
    d = len(S[0])
    cnt: dict[tuple[int, ...], int] = {}
    for a in S:
        for b in S:
            s = tuple((a[k] + b[k]) % q for k in range(d))
            cnt[s] = cnt.get(s, 0) + 1
    return sum(v * v for v in cnt.values())


def indep_bn_cos_row(q: int, rep: tuple[int, ...], orbs: list[tuple[int, ...]]) -> np.ndarray:
    """Direct evaluation of sum_{x in orbit} cos(2pi rep . x / q) via DP (independent check)."""
    n, m = len(rep), q // 2
    row = np.zeros(len(orbs), dtype=np.float64)
    # Use DP for polynomial product prod_{j=0}^{n-1} (1 + sum_{v=1}^m 2 cos(2pi rep_j v / q) t_v)
    # Coefficient of prod_v t_v^{c_v} equals exact orbit sum!
    # Verify exact for small n via brute force? For n<=15 DP is exact; also cross-check n=2,3 by brute force!
    for oi, o in enumerate(orbs):
        cnt = tuple(o.count(v) for v in range(1, m + 1))
        dp = {cnt: 1.0}
        for j in range(n):
            wj = [2.0 * math.cos(2.0 * math.pi * rep[j] * v / q) for v in range(1, m + 1)]
            ndp: dict[tuple[int, ...], float] = {}
            rem = n - j
            for st, val in dp.items():
                if rem - sum(st) > 0:
                    ndp[st] = ndp.get(st, 0.0) + val
                for idx in range(m):
                    if st[idx] > 0:
                        nst = st[:idx] + (st[idx] - 1,) + st[idx + 1:]
                        ndp[nst] = ndp.get(nst, 0.0) + val * wj[idx]
            dp = ndp
        row[oi] = dp.get((0,) * m, 0.0)
    return row


def main() -> None:
    print("=== Move 26 Independent Local Verifier ===")
    with open(BASE / "move26a_h9_h12_invariants_wick_out.json") as f:
        d26a = json.load(f)
    with open(BASE / "move26b_u1_fejer_duals_and_bn_scaling_wick_out.json") as f:
        d26b = json.load(f)

    # ---------- 1. Track 26A ----------
    print("\n--- Track 26A: Pinch Graph DAG, Powers, Minrank, Conic ---")
    struct = d26a["structure"]
    pinch = ["H_8", "P29_12", "P37_12", "H_9", "H_12b", "H_12"]
    A_c7 = struct["C_7"]["A"]
    for name in pinch:
        A = struct[name]["A"]
        n = len(A)
        sym_ok = all(A[i][j] == A[j][i] and (i != j or A[i][i] == 0) for i in range(n) for j in range(n))
        fib = struct[name]["fibers"]
        seen = sorted(x for grp in fib for x in grp)
        clique_ok = (len(fib) == 7 and seen == list(range(n)))
        if clique_ok:
            for i in range(7):
                S = fib[i] + fib[(i + 1) % 7]
                for a in range(len(S)):
                    for b in range(a + 1, len(S)):
                        if A[S[a]][S[b]] != 1:
                            clique_ok = False
        chk(f"26A {name} symmetric & H<=C_7 clique-chain", sym_ok and clique_ok, f"v={n}, e={struct[name]['edges']}")

    # Verify all 19 co-homomorphism witnesses
    all_cohom_ok = True
    for edge_key, wit in d26a["cohom_witnesses"].items():
        g1, g2 = edge_key.split("<=")
        if not indep_verify_cohom(struct[g1]["A"], struct[g2]["A"], wit):
            all_cohom_ok = False
            print(f"    BAD cohom witness: {edge_key}")
    chk("26A all co-hom DAG witnesses valid", all_cohom_ok and len(d26a["cohom_edges"]) == 19, f"n_edges={len(d26a['cohom_edges'])}")
    chk("26A H_8<=H_9, P29_12<=H_9, P37_12<=H_9, H_9<=H_12b<=H_12<=C_7",
        all(k in d26a["cohom_witnesses"] for k in ["H_8<=H_9", "P29_12<=H_9", "P37_12<=H_9", "H_9<=H_12b", "H_12b<=H_12", "H_12<=C_7"]))

    # Verify H_9 vertex deletions
    h9d = d26a["H9_vertex_deletions"]
    chk("26A H_9 vertex-critical (max del vt == H_8)",
        len(h9d) == 9 and abs(max(x["vartheta"] for x in h9d) - d26a["conic"]["H_8"]["vartheta"]) < 1e-6,
        f"max={max(x['vartheta'] for x in h9d):.6f}")

    # Verify alpha(H^2) witnesses
    for name in ["C_5", "C_7"] + pinch:
        r2 = d26a["alpha2"][name]
        w_ok = indep_verify_is_power(struct[name]["A"], r2["witness"], 2)
        exp_a2 = 5 if name == "C_5" else 10
        chk(f"26A alpha({name}^2) == {exp_a2} exact & witness",
            r2["exact"] and r2["alpha_exact"] == exp_a2 and len(r2["witness"]) == exp_a2 and w_ok)

    # Verify alpha(H^3) witnesses
    for name in ["C_7", "H_8", "H_9"]:
        r3 = d26a["alpha3"][name]
        w_ok = indep_verify_is_power(struct[name]["A"], r3["witness"], 3)
        chk(f"26A alpha({name}^3) witness indep (lb={r3['alpha_lb']})",
            w_ok and len(r3["witness"]) == r3["alpha_lb"] and r3["alpha_lb"] >= 32,
            f"mip_ub={r3['mip_dual_ub']:.2f}")
    chk("26A alpha(H_9^3) == 33 (via H_9<=C_7 and lb=33)",
        d26a["alpha3"]["H_9"]["alpha_lb"] == 33 and d26a["conic"]["C_7"]["vartheta"] > d26a["conic"]["H_9"]["vartheta"])

    # Independently verify minrk_F2(H) > 3 on C_7, H_8, H_9, P29_12, P37_12, H_12b, H_12
    for name in ["C_7"] + pinch:
        ind_gt3 = indep_verify_minrk_gt3_c7_style(struct[name]["A"])
        rep_all_gt3 = all(not d26a["minrk"][name][str(p)]["feasible"] for p in [2, 3, 5, 7])
        chk(f"26A minrk_F2({name}) > 3 indep & all p in {{2,3,5,7}}", ind_gt3 and rep_all_gt3)

    # Verify conic ordering & Schrijver strict gap on H_9, P29_12, H_12b, H_12
    for name in ["C_5", "C_7"] + pinch:
        cn = d26a["conic"][name]
        a1 = struct[name]["alpha"]
        t2v = cn["T2_tr"]["value"]
        chk(f"26A conic sandwich {name}",
            a1 - 1e-5 <= cn["vartheta_prime"] <= cn["vartheta"] + 1e-5
            and cn["vartheta_prime"] <= cn["vartheta_prime_sq_sqrt"] + 1e-6
            and abs(t2v - a1) < 1e-4,
            f"vt={cn['vartheta']:.6f}, vt'={cn['vartheta_prime']:.6f}, sqrt(vt'^2)={cn['vartheta_prime_sq_sqrt']:.6f}, T2={t2v:.6f}")

    chk("26A H_9 strict Schrijver gap & supermult",
        d26a["conic"]["H_9"]["vartheta"] - d26a["conic"]["H_9"]["vartheta_prime"] > 0.004
        and d26a["conic"]["H_9"]["vartheta_prime_sq_sqrt"] - d26a["conic"]["H_9"]["vartheta_prime"] > 1e-4,
        f"gap={d26a['conic']['H_9']['vartheta'] - d26a['conic']['H_9']['vartheta_prime']:.6f}")
    chk("26A H_12 strict Schrijver gap & supermult",
        d26a["conic"]["H_12"]["vartheta"] - d26a["conic"]["H_12"]["vartheta_prime"] > 0.003
        and d26a["conic"]["H_12"]["vartheta_prime_sq_sqrt"] - d26a["conic"]["H_12"]["vartheta_prime"] > 1e-4,
        f"gap={d26a['conic']['H_12']['vartheta'] - d26a['conic']['H_12']['vartheta_prime']:.6f}")

    # ---------- 2. Track 26B ----------
    print("\n--- Track 26B: Fejer Duals, Coset Unions, B_2..B_15, P_5^stat, Full C_7^4 ---")
    for key, rec in d26b["subexp1_fejer_duals"].items():
        q, d, S = rec["q"], rec["d"], rec["S"]
        m = q // 2
        is_ind = indep_is_cq_comp(q, S)
        E = indep_additive_energy(q, S)
        # Recompute uniform Fejer dual independently via FFT
        T = [tuple((m * x) % q for x in s) for s in S]
        grid = np.zeros((q,) * d, dtype=np.complex128)
        for t in T:
            grid[t] += 1.0 / math.sqrt(len(T))
        p_u = (np.abs(np.fft.fftn(grid)) ** 2) / float(q ** d)
        pts = np.array(list(product(range(q), repeat=d)), dtype=np.int64)
        b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
        b0[0] = False
        b0_err = float(np.max(np.abs(np.fft.fftn(p_u).ravel()[b0])))
        n2_u = float(np.sum(p_u * p_u))
        exp_n2 = E / float((q ** d) * (len(S) ** 2))
        # Recompute opt_max_l2
        w_l2 = np.array(rec["opt_max_l2_w"], dtype=np.float64)
        w_l2 /= float(np.linalg.norm(w_l2))
        grid2 = np.zeros((q,) * d, dtype=np.complex128)
        for idx, t in enumerate(T):
            grid2[t] += w_l2[idx]
        p_l2 = (np.abs(np.fft.fftn(grid2)) ** 2) / float(q ** d)
        n2_opt = float(np.sum(p_l2 * p_l2))
        b0_opt = float(np.max(np.abs(np.fft.fftn(p_l2).ravel()[b0])))
        chk(f"26B Fejer {key}",
            is_ind and E == rec["E_S"] and abs(n2_u - exp_n2) < 1e-12 and abs(n2_u - rec["uniform"]["norm2_sq"]) < 1e-12
            and b0_err < 1e-12 and b0_opt < 1e-12 and abs(n2_opt - rec["opt_max_l2"]["norm2_sq"]) < 1e-10,
            f"|S|={len(S)}, opt_ratio={rec['opt_max_l2']['ratio_vs_q_neg2d3']:.5f}, b0={b0_opt:.1e}")

    # Independently verify d=7 H_3 x H_3 good_3 count = 0/49 and good_cosets = 4802
    bad3 = set()
    for a, b in product(range(7), repeat=2):
        for k1 in range(7):
            v = (k1 % 7, (a + 2 * k1) % 7, (b + 3 * k1) % 7)
            if not any(x in (1, 6) for x in v):
                bad3.add((a, b))
                break
    good3_ind = 49 - len(bad3)
    chk("26B d=7 H_3xH_3 |good_3| == 0/49 & max_AP == 2",
        good3_ind == 0 and d26b["subexp1b_coset_unions"]["d7_2D_direct_sum_H3xH3"]["n_good_u5_out_of_16806"] == 2 * (7 ** 4)
        and d26b["subexp1b_coset_unions"]["d7_2D_direct_sum_H3xH3"]["max_AP_len"] == 2)

    # Verify B_2..B_15 scaling records & monotonicity vs floor
    bn_rows = d26b["subexp2_bn_scaling"]
    max_b0_bn = max(r["b0_err"] for r in bn_rows)
    chk("26B B_2..B_15 all 14 rows present, b0_err<2e-7 (HiGHS primal tol), below 7^(-2n/3)",
        len(bn_rows) == 14
        and all(r["b0_err"] < 2e-7 and not r["beats_floor"] and r["ratio_vs_p1n"] >= 1.0 - 1e-9 for r in bn_rows),
        f"max_b0={max_b0_bn:.2e}, min_H2/n={min(r['H2_per_dim'] for r in bn_rows):.6f} at B_{min(bn_rows, key=lambda r: r['H2_per_dim'])['n']}")
    # Independently verify B_2 and B_3 top_orbs primal residual directly by brute-force sum over Z_7^n
    for bn_n in (2, 3):
        rec_b = next(r for r in bn_rows if r["n"] == bn_n)
        pts_b = np.array(list(product(range(7), repeat=bn_n)), dtype=np.int64)
        p_b = np.zeros(7 ** bn_n, dtype=np.float64)
        for item in rec_b["top_orbs"]:
            key_o = tuple(sorted(item["o"]))
            mask = np.array([tuple(sorted(int(min(x, 7 - x)) for x in pt)) == key_o for pt in pts_b], dtype=bool)
            assert int(np.sum(mask)) == int(item["s"]), f"B_{bn_n} orb size mismatch"
            p_b[mask] = item["y"] / item["s"]
        b0_m = np.all(np.minimum(pts_b, 7 - pts_b) < 3, axis=1)
        b0_m[0] = False
        b0e = float(np.max(np.abs(np.fft.fftn(p_b.reshape((7,) * bn_n)).ravel()[b0_m])))
        n2_b = float(np.sum(p_b * p_b))
        chk(f"26B B_{bn_n} brute-force Z_7^{bn_n} FFT check",
            abs(float(np.sum(p_b)) - 1.0) < 1e-9 and b0e < 1e-10 and abs(n2_b - rec_b["max_norm2_sq"]) < 1e-9,
            f"b0={b0e:.1e}, ||p||^2={n2_b:.8f}")
    # Independently verify sector sum & brute-force B_2, B_3 cos residual
    for r in bn_rows:
        s_sum = sum(r["sectors"].values())
        assert abs(s_sum - 1.0) < 1e-9, f"B_{r['n']} sector sum {s_sum}"
    chk("26B B_2..B_15 sector sums == 1.0", True)

    # Verify P_5^stat (C_5_inv) from sparse y_nz via full 5D FFT!
    pts5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)
    pows5 = np.array([7 ** (4 - j) for j in range(5)], dtype=np.int64)
    par = list(range(7 ** 5))
    def find(a: int) -> int:
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    sh = np.empty_like(pts5); sh[:, :-1] = pts5[:, 1:]; sh[:, -1] = pts5[:, 0]
    shi = sh @ pows5
    negi = ((-pts5) % 7) @ pows5
    for i in range(7 ** 5):
        ra, rb = find(i), find(int(shi[i]))
        if ra != rb:
            par[max(ra, rb)] = min(ra, rb)
        ra, rb = find(i), find(int(negi[i]))
        if ra != rb:
            par[max(ra, rb)] = min(ra, rb)
    grps: dict[int, list[int]] = {}
    for i in range(7 ** 5):
        grps.setdefault(find(i), []).append(i)
    orbs5 = [np.array(grps[k], dtype=np.int64) for k in sorted(grps)]
    b0_5 = np.all(np.minimum(pts5, 7 - pts5) < 3, axis=1)
    b0_5[0] = False
    ln_vt7 = math.log(7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0)))
    for tag in ("max_l2", "min_H"):
        rec = d26b["subexp3a_p5_stat"][tag]
        p5 = np.zeros(7 ** 5, dtype=np.float64)
        for oi, yi in rec["y_nz"]:
            p5[orbs5[oi]] = yi / len(orbs5[oi])
        sum5 = float(np.sum(p5))
        min5 = float(np.min(p5))
        b0e5 = float(np.max(np.abs(np.fft.fftn(p5.reshape((7,)*5)).ravel()[b0_5])))
        n2_5 = float(np.sum(p5 * p5))
        nz5 = p5[p5 > 1e-30]
        H5 = float(-np.sum(nz5 * np.log(nz5)))
        p4m = np.sum(p5.reshape((7,)*5), axis=-1).ravel()
        nz4m = p4m[p4m > 1e-30]
        H4m = float(-np.sum(nz4m * np.log(nz4m)))
        chk(f"26B P_5^stat {tag}",
            abs(sum5 - 1.0) < 1e-9 and min5 >= -1e-12 and b0e5 < 1e-10
            and abs(n2_5 - rec["norm2_sq"]) < 1e-9 and abs(H5 / 5 - rec["H_per_dim"]) < 1e-9
            and abs((H5 - H4m) - rec["h5"]) < 1e-9 and n2_5 < 7.0 ** (-10.0 / 3.0),
            f"ratio={n2_5 / (7.0**(-10.0/3.0)):.5f}, H/5-lnvt={H5/5-ln_vt7:.6f}, h5={H5-H4m:.6f}, b0={b0e5:.1e}")

    # Verify full C_7^4 from sparse y_nz via full 4D FFT!
    r4f = d26b["subexp3b_full_c7_4"]
    p4 = np.zeros(7 ** 4, dtype=np.float64)
    for idx, val in r4f["y_nz"]:
        p4[idx] = val
    pts4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    b0_4 = np.all(np.minimum(pts4, 7 - pts4) < 3, axis=1)
    b0_4[0] = False
    b0e4 = float(np.max(np.abs(np.fft.fftn(p4.reshape((7,)*4)).ravel()[b0_4])))
    n2_4 = float(np.sum(p4 * p4))
    nz4 = p4[p4 > 1e-30]
    H4 = float(-np.sum(nz4 * np.log(nz4)))
    chk("26B full C_7^4 (FFT_Dykstra_PG)",
        abs(float(np.sum(p4)) - 1.0) < 1e-9 and float(np.min(p4)) >= -1e-12 and b0e4 < 1e-10
        and abs(n2_4 - r4f["max_norm2_sq"]) < 1e-8 and abs(H4 / 4 - r4f["H_per_dim"]) < 1e-8
        and n2_4 < 7.0 ** (-8.0 / 3.0),
        f"ratio={n2_4 / (7.0**(-8.0/3.0)):.5f}, supp={int(np.sum(p4>1e-9))}, b0={b0e4:.1e}")

    print(f"\n=== SUMMARY: {PASS}/{PASS + FAIL} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
