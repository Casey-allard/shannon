#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 24 (Tracks 24A, 24B, Theorem 24-1).

Zero imports from move24*.py. Single-threaded, -B -W error clean.
"""

from __future__ import annotations

import json
import math
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
VT_7 = 7.0 / VBAR_7
F0_7 = (VT_7 ** 2) / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

CHECKS: list[tuple[bool, str, str]] = []


def check(cond: bool, label: str, detail: str = "") -> None:
    CHECKS.append((bool(cond), label, detail))
    tag = "PASS" if cond else "FAIL"
    print(f"{tag:4s}  {label}" + (f"  [{detail}]" if detail else ""), flush=True)
    if not cond:
        raise AssertionError(f"FAILED: {label} ({detail})")


# ---------------- Track 24A helpers ----------------
def clarabel_posl2(M_list: list[list[int]]) -> float:
    M = np.array(M_list, dtype=np.int64)
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    coords = np.empty((N, r), dtype=np.int64)
    rem = idx
    for j in range(r - 1, -1, -1):
        coords[:, j] = rem % 7
        rem //= 7
    V = (coords @ P) % 7
    W = np.prod(W7[V], axis=1)
    sum_c = float(np.sum(W[1:]))
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    Z_nz = np.where(f0 < 1e-9)[0]
    Z_nz = Z_nz[Z_nz != 0]
    zc = coords[Z_nz]
    zn = ((-zc) % 7) @ pows
    zp_m = Z_nz < zn
    c_idx = np.where((np.arange(N) > 0) & (W > 1e-14))[0]
    cc = coords[c_idx]
    cn = ((-cc) % 7) @ pows
    cp_m = c_idx < cn
    pc = 2.0 * W[c_idx[cp_m]] / sum_c
    C = -sum_c * np.cos((2.0 * math.pi / 7.0) * ((cc[cp_m] @ zc[zp_m].T) % 7))
    mu = cp.Variable(int(np.sum(zp_m)), nonneg=True)
    t = cp.Variable(int(np.sum(cp_m)), nonneg=True)
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(pc, cp.square(t)))), [cp.sum(mu) == 1.0, t >= C @ mu])
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value)


def verify_track_24a() -> None:
    d = json.loads((ROOT / "move24a_routeb_bt_towers_wick_out.json").read_text())
    t_cache: dict[int, np.ndarray] = {}
    all_inst = (
        d["subexp1_bt4_r2min"]["worst_5"]
        + d["subexp1_bt4_r2min"]["best_3"]
        + d["subexp1_bt4_mh5"]["worst_5"]
        + d["subexp1_bt4_mh5"]["best_3"]
        + d["subexp2a_t6_3blk_bstar"]
        + d["subexp2b_bt6_r3min"]["worst_3"]
        + [d["subexp2c_s41_orig_r4"]]
        + d["subexp2c_r8_towers"]
    )
    bad = []
    for inst in all_inst:
        r = inst["r"]
        if r not in t_cache:
            t_cache[r] = np.array([v for v in product((-1, 0, 1), repeat=r) if any(v) and next(x for x in v if x != 0) == 1], dtype=np.int16)
        M = np.array(inst["M"], dtype=np.int64)
        Mb = (t_cache[r] @ M.T) % 7
        ef = bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2))
        F0r = F0_7 ** r
        log_r = math.log(inst["E_pos2"]) / r
        rt_p = ((1.0 + (F0r - 1.0) / math.sqrt(inst["E_pos2"])) / F0r) ** (1.0 / r)
        dir_ok = (inst["rt_Dir_cert"] < 1.0) if r <= 6 else (inst["rt_CS_primal"] < 1.0)
        if not (ef and abs(log_r - inst["log_Epos2_over_r"]) < 1e-10 and abs(rt_p - inst["rt_CS_primal"]) < 1e-9
                and inst["E_pos2"] >= inst["cs_floor"] - 1e-6 and dir_ok):
            bad.append(inst["name"])
    check(not bad, f"M24A edge-free & algebraic consistency ({len(all_inst)}/{len(all_inst)})", f"bad={bad}")

    # Exact CLARABEL replays
    for label, inst in [
        ("BT4_r2min_best", d["subexp1_bt4_r2min"]["worst_5"][0]),
        ("BT4_MH5_best", d["subexp1_bt4_mh5"]["worst_5"][0]),
        ("S41_11_ORIG_r4", d["subexp2c_s41_orig_r4"]),
    ]:
        ev = clarabel_posl2(inst["M"])
        check(abs(ev - inst["E_pos2"]) < 1e-4, f"M24A CLARABEL replay {label}", f"ev={ev:.6f} ref={inst['E_pos2']:.6f}")
    check(d["subexp1_bt4_r2min"]["worst_5"][0]["E_pos2"] <= 1.13365,
          "M24A BT4_r2min_best <= Move 23C best (1.13364)",
          f"{d['subexp1_bt4_r2min']['worst_5'][0]['E_pos2']:.5f}")


# ---------------- Track 24B helpers ----------------
def orb_cos_sum(q: int, rep: tuple[int, ...], orb: tuple[int, ...]) -> float:
    n, m = len(rep), q // 2
    cnt = tuple(orb.count(v) for v in range(1, m + 1))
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
    return dp.get((0,) * m, 0.0)


def check_thm24_1_row(row: dict) -> bool:
    q, n0, k, M0, supp = row["q"], row["n0"], row["k"], row["M0"], row["supp"]
    mp = row["m_rig_joint"]
    if mp is None:
        return False
    n = n0 * mp
    ln_Mm = math.log(0.95) + mp * math.log(M0)
    ln_err3 = math.log(3.0) + 0.5 * (mp * math.log(supp) + math.log(math.log(2.0) + n * mp * math.log(q)))
    rhs = 0.05 - (math.exp(-ln_Mm) if ln_Mm < 50.0 else 0.0)
    if ln_err3 - ln_Mm >= math.log(rhs):
        return False
    ln_delta = math.log(0.05 + math.exp(ln_err3 - ln_Mm)) - ln_Mm
    s_nk = sum(math.comb(n, j) * ((q - 1) ** j) for j in range(1, k + 1))
    l1 = math.exp(math.log(s_nk) + 0.5 * ln_delta)
    return l1 < 1.0 and abs(l1 - row["l1_excess_at_m_rig_joint"]) < 1e-12


def replay_explicit_y(q: int, n: int, group: str, y_list: list[float]) -> tuple[float, float, float, float, float]:
    m = q // 2
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * beta0
    vt = q / vbar
    w1 = np.zeros(q); w1[0] = 1.0; w1[1] = beta0; w1[q - 1] = beta0
    wt = np.fft.fft(w1).real / vbar; wt[m] = 0.0; wt[q - m] = 0.0

    N = q ** n
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    par = list(range(N))

    def find(a: int) -> int:
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                par[rb] = ra
            else:
                par[ra] = rb

    if group == "G_neg":
        g = np.empty_like(pts); g[:, 0] = (-pts[:, n - 1]) % q; g[:, 1:] = pts[:, :n - 1]
        gi = g @ pows
        for i in range(N):
            union(i, int(gi[i]))
    else:
        for k in range(n - 1):
            sw = pts.copy(); sw[:, k], sw[:, k + 1] = pts[:, k + 1], pts[:, k]
            si = sw @ pows
            for i in range(N):
                union(i, int(si[i]))
    grps: dict[int, list[int]] = {}
    for i in range(N):
        grps.setdefault(find(i), []).append(i)
    orbs = [np.array(grps[r], dtype=np.int64) for r in sorted(grps)]
    y = np.array(y_list, dtype=np.float64)
    assert len(y) == len(orbs)
    p = np.zeros(N, dtype=np.float64)
    for oi, o in enumerate(orbs):
        p[o] = max(y[oi], 0.0) / len(o)
    ph = np.fft.fftn(p.reshape((q,) * n)).ravel()
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1); is_b0[0] = False
    merr = float(np.max(np.abs(ph[is_b0])))
    lee = np.minimum(pts, q - pts)
    wm = np.sum(lee == m, axis=1)
    E1 = 0.0
    for xi in np.where(wm == 1)[0]:
        pv = 1.0
        for j in range(n):
            if lee[xi, j] != m:
                pv *= float(wt[pts[xi, j]])
        E1 += pv * float(ph[xi].real ** 2 + ph[xi].imag ** 2)
    lam = (2.0 * beta0 - E1 / n) / vbar
    pos = p > 1e-15
    hgap_n = (float(-np.sum(p[pos] * np.log(p[pos]))) - n * math.log(vt)) / n
    return float(np.min(y)), abs(float(np.sum(y)) - 1.0), merr, lam, hgap_n


def replay_bn_y(item: dict) -> tuple[float, float, float, float, float]:
    q, n = item["q"], item["n"]
    m = q // 2
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * beta0
    vt = q / vbar
    w1 = np.zeros(q); w1[0] = 1.0; w1[1] = beta0; w1[q - 1] = beta0
    wt = np.fft.fft(w1).real / vbar; wt[m] = 0.0; wt[q - m] = 0.0
    orbs = [tuple(o) for o in item["orbs"]]
    sizes = np.array(item["sizes"], dtype=np.float64)
    F = np.array([[orb_cos_sum(q, r, o) for o in orbs] for r in orbs], dtype=np.float64)
    P_mat = F / sizes[None, :]
    results = []
    for key in ("best_min_Lambda", "best_min_H_gap"):
        y = np.array(item[key]["y"], dtype=np.float64)
        ph = P_mat @ y
        is_b0 = np.array([max(o) < m and o != (0,) * n for o in orbs], dtype=bool)
        merr = float(np.max(np.abs(ph[is_b0])))
        E1 = 0.0
        for fi, o in enumerate(orbs):
            if sum(1 for x in o if x == m) == 1:
                pv = 1.0
                for x in o:
                    if x != m:
                        pv *= float(wt[x])
                E1 += sizes[fi] * pv * float(ph[fi] ** 2)
        lam = (2.0 * beta0 - E1 / n) / vbar
        mk = y > 1e-15
        hgap_n = (float(-np.sum(y[mk] * np.log(y[mk] / sizes[mk]))) - n * math.log(vt)) / n
        results.append((float(np.min(y)), abs(float(np.sum(y)) - 1.0), merr, lam, hgap_n))
    return results


def verify_track_24b() -> None:
    d = json.loads((ROOT / "move24b_s1_p2star_sym_and_joint_idel_wick_out.json").read_text())
    # 1. Theorem 24-1
    p1 = d["part1_thm24_1_joint_idel"]
    ok_c7 = all(check_thm24_1_row(r) for r in p1["C7"]) and len(p1["C7"]) == 7
    ok_c5 = all(check_thm24_1_row(r) for r in p1["C5_G1"]) and len(p1["C5_G1"]) == 4
    check(ok_c7 and ok_c5, "M24B Thm 24-1 IDel_k^joint (C7 k=1..7 + C5 G1)", f"C7={len(p1['C7'])} C5={len(p1['C5_G1'])}")

    # 2. Exact closed-form p_2*
    s = VT_7 / 49.0
    p = np.zeros((7, 7), dtype=np.float64)
    for val, pts in [
        (s * (2 * BETA0_7 - 1), [(0, 0), (3, 3), (3, 4), (4, 3), (4, 4)]),
        (s * BETA0_7, [(1, 5), (2, 1), (5, 6), (6, 2)]),
        (s * (1 - BETA0_7 + BETA0_7 ** 2), [(0, 3), (0, 4), (3, 0), (4, 0)]),
        (s * 1.0, [(1, 1), (1, 6), (6, 1), (6, 6)]),
        (s * (1 + BETA0_7 - BETA0_7 ** 2), [(2, 3), (3, 5), (4, 2), (5, 4)]),
    ]:
        for x, y in pts:
            p[x, y] = val
    ph = np.fft.fftn(p)
    b0_err = max(abs(complex(ph[i, j])) for i in range(7) for j in range(7) if (i, j) != (0, 0) and min(i, 7 - i) < 3 and min(j, 7 - j) < 3)
    c4_err = max(abs(float(p[x, y] - p[(-y) % 7, x])) for x in range(7) for y in range(7))
    h_gap_2 = (float(-np.sum(p[p > 1e-15] * np.log(p[p > 1e-15]))) - 2 * math.log(VT_7)) / 2
    check(
        abs(float(np.sum(p)) - 1.0) < 1e-14 and b0_err < 1e-14 and c4_err == 0.0
        and abs(h_gap_2 - d["part2_closed_form_p2star"]["H_gap_per_dim"]) < 1e-12,
        "M24B closed-form p_2* exact (5 values, C_4, B_0=0)",
        f"b0={b0_err:.1e} H/2={h_gap_2:.8f}",
    )

    # 3. Orbit-reduced exact HiGHS_FW replays
    sym = d["part3_sym_u1face"]
    for grp_key in ("G_neg_C7", "G_neg_C5_G1", "S_n_C7"):
        for item in sym[grp_key]:
            for key in ("best_min_Lambda", "best_min_H_gap"):
                ymin, serr, merr, lam, hgn = replay_explicit_y(item["q"], item["n"], item["group"], item[key]["y"])
                check(
                    ymin >= -1e-11 and serr < 1e-9 and merr < 1e-9
                    and abs(lam - item[key]["Lambda_n"]) < 1e-9
                    and abs(hgn - item[key]["H_gap_per_dim"]) < 1e-9,
                    f"M24B {grp_key} n={item['n']} {key}",
                    f"Lam={lam:.6f} H/n={hgn:.6f} merr={merr:.1e}",
                )
    g3_h = [x for x in sym["G_neg_C7"] if x["n"] == 3][0]["best_min_H_gap"]
    h3_exact = math.log(49.0) / 3.0 - math.log(VT_7)
    check(abs(g3_h["H_gap_per_dim"] - h3_exact) < 1e-12 and g3_h["supp_size"] == 49,
          "M24B G_neg C_7^3 min_H == exact H_3 (49 verts)", f"H/3={g3_h['H_gap_per_dim']:.12f}")

    for grp_key in ("B_n_C7", "B_n_C5_G1"):
        for item in sym[grp_key]:
            res = replay_bn_y(item)
            for key, (ymin, serr, merr, lam, hgn) in zip(("best_min_Lambda", "best_min_H_gap"), res):
                check(
                    ymin >= -1e-11 and serr < 1e-9 and merr < 1e-9
                    and abs(lam - item[key]["Lambda_n"]) < 1e-9
                    and abs(hgn - item[key]["H_gap_per_dim"]) < 1e-9,
                    f"M24B {grp_key} n={item['n']} {key}",
                    f"Lam={lam:.6f} H/n={hgn:.6f} merr={merr:.1e}",
                )


def main() -> None:
    print("=== Move 24 Independent Zero-Shared-Code Verification ===")
    verify_track_24a()
    verify_track_24b()
    print(f"\nALL MOVE 24 INDEPENDENT CHECKS PASSED! ({len(CHECKS)}/{len(CHECKS)})")


if __name__ == "__main__":
    main()
