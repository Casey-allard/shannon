#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 23 (Tracks 23A, 23B, 23C).

Zero imports from move23*.py. Single-threaded, -B -W error clean.
"""

from __future__ import annotations

import json
import math
from itertools import combinations_with_replacement, product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
VT_7 = 7.0 / VBAR_7
F0_7 = (VT_7 ** 2) / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

VT_5 = math.sqrt(5.0)

CHECKS: list[tuple[bool, str, str]] = []


def check(cond: bool, label: str, detail: str = "") -> None:
    CHECKS.append((bool(cond), label, detail))
    tag = "PASS" if cond else "FAIL"
    print(f"{tag:4s}  {label}" + (f"  [{detail}]" if detail else ""), flush=True)
    if not cond:
        raise AssertionError(f"FAILED: {label} ({detail})")


# ---------------- Track 23A helpers (independent) ----------------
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


def independent_m_rig_3x(q: int, n: int, k: int, M0: float, supp: int, max_mp: int = 80) -> int | None:
    ln_M0 = math.log(M0)
    ln_supp = math.log(supp)
    ln_q = math.log(q)
    ln_qk1 = math.log(q ** k - 1)
    for mp in range(1, max_mp + 1):
        ln_Mm = math.log(0.95) + mp * ln_M0
        if ln_Mm <= math.log(3.0):
            continue
        ln_err3 = math.log(3.0) + 0.5 * (mp * ln_supp + math.log(math.log(2.0) + n * mp * ln_q))
        rhs = 0.05 - (math.exp(-ln_Mm) if ln_Mm < 50.0 else 0.0)
        if rhs <= 0.0 or (ln_err3 - ln_Mm) >= math.log(rhs):
            continue
        ln_delta = math.log(0.05 + math.exp(ln_err3 - ln_Mm)) - ln_Mm
        if ln_qk1 + 0.5 * ln_delta < -k * ln_q:
            return mp
    return None


def resolve_dunif(q: int, n: int, k: int) -> dict:
    m = q // 2
    orbs = list(combinations_with_replacement(range(m + 1), n))
    no = len(orbs)
    is_edge = np.array([max(o) == 1 for o in orbs], dtype=bool)
    nnz = np.array([sum(1 for c in o if c != 0) for o in orbs], dtype=np.int64)
    is_unif = (nnz >= 1) & (nnz <= k)
    sizes = np.array(
        [(math.factorial(n) // math.prod(math.factorial(o.count(v)) for v in range(m + 1))) * (2 ** int(nnz[i])) for i, o in enumerate(orbs)],
        dtype=float,
    )
    F = np.array([[orb_cos_sum(q, r, o) for o in orbs] for r in orbs], dtype=float)
    rs = np.maximum(np.max(np.abs(F), axis=1), 1.0)
    Fsc = F / rs[:, None]
    bounds = [(1.0, 1.0) if i == 0 else ((0.0, 0.0) if is_edge[i] else (0.0, None)) for i in range(no)]
    res = linprog(-sizes / float(np.max(sizes)), A_ub=-Fsc[~is_unif], b_ub=np.zeros(int(np.sum(~is_unif))),
                  A_eq=Fsc[is_unif], b_eq=np.zeros(int(np.sum(is_unif))), bounds=bounds, method="highs",
                  options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
    vt = (VT_7 if q == 7 else VT_5) ** n
    if not res.success:
        return {"feasible": False, "vt_n": vt}
    a = res.x
    M0 = float(np.dot(sizes, a))
    rhat = (F @ a) / rs
    supp = int(np.sum(sizes[a > 1e-10]))
    return {
        "feasible": True, "M0": M0, "vt_n": vt, "supp": supp,
        "max_unif_rel": float(np.max(np.abs(rhat[is_unif]))),
        "min_rel_hat": float(np.min(rhat)),
        "m_rig": independent_m_rig_3x(q, n, k, M0, supp),
    }


def verify_track_23a() -> None:
    d = json.loads((ROOT / "move23a_allk_dunif_wick_out.json").read_text())
    # 1. Closed-form C_7 (2, 1)
    M = VT_7 ** 2
    hat = np.zeros((7, 7), dtype=np.float64)
    hat[0, 0] = M
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            hat[(s1 * 1) % 7, (s2 * 3) % 7] = M * BETA0_7 / 2.0
            hat[(s1 * 3) % 7, (s2 * 1) % 7] = M * BETA0_7 / 2.0
            hat[(s1 * 2) % 7, (s2 * 3) % 7] = M * (BETA0_7 ** 2) / 2.0
            hat[(s1 * 3) % 7, (s2 * 2) % 7] = M * (BETA0_7 ** 2) / 2.0
    a = np.fft.ifftn(hat).real
    max_edge = max(abs(float(a[x, y])) for x, y in [(0, 1), (0, 6), (1, 0), (6, 0), (1, 1), (1, 6), (6, 1), (6, 6)])
    max_1m = max(max(abs(float(hat[i, 0])), abs(float(hat[0, i]))) for i in range(1, 7))
    check(
        abs(float(a[0, 0]) - 1.0) < 1e-13 and max_edge < 1e-13 and float(np.min(a)) > -1e-13 and max_1m < 1e-15,
        "M23A closed-form C_7 (2,1)",
        f"a0_err={abs(float(a[0,0])-1):.2e} max_edge={max_edge:.2e} min_a={float(np.min(a)):.2e}",
    )

    # 2. Info-theoretic ceiling + m_rig_3x exact replay across ALL rows
    it_ok = True
    mrig_ok = True
    c7_tight = []
    c7_infeas = []
    for row in d["C7"]:
        q, n, k = row["q"], row["n"], row["k"]
        if row["feasible"]:
            if not (q ** k <= VT_7 ** n + 1e-9):
                it_ok = False
            mr = independent_m_rig_3x(q, n, k, row["M0"], row["supp"])
            if mr != row["m_rig_3x"]:
                mrig_ok = False
            if row["is_tight_vt"]:
                c7_tight.append((n, k))
        else:
            c7_infeas.append((n, k))
    for row in d["C5_G1"]:
        if row["feasible"]:
            if not (5 ** row["k"] <= VT_5 ** row["n"] + 1e-9):
                it_ok = False
            mr = independent_m_rig_3x(5, row["n"], row["k"], row["M0"], row["supp"])
            if mr != row["m_rig_3x"]:
                mrig_ok = False
    check(it_ok and mrig_ok, "M23A info-theoretic bound & m_rig_3x (all C7 + C5 rows)", f"n_tight={len(c7_tight)} n_infeas={len(c7_infeas)}")

    # 3. Independent fresh HiGHS DP LP re-solves
    for q, n, k, label in [(7, 9, 5, "C7 (9,5)"), (7, 10, 6, "C7 (10,6)"), (5, 8, 4, "C5 G1 (8,4)")]:
        r = resolve_dunif(q, n, k)
        check(
            r["feasible"] and abs(r["M0"] / r["vt_n"] - 1.0) < 1e-6 and r["max_unif_rel"] < 1e-7
            and r["min_rel_hat"] >= -1e-7 and r["m_rig"] is not None,
            f"M23A fresh HiGHS {label}",
            f"M0/vt={r['M0']/r['vt_n']:.8f} max_u={r['max_unif_rel']:.2e} min_h={r['min_rel_hat']:.2e} m_rig={r['m_rig']}",
        )


# ---------------- Track 23B helpers (independent) ----------------
def replay_u1_point(q: int, n: int, p_list: list[float]) -> dict:
    m = q // 2
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * beta0
    vt = q / vbar
    vt_n = vt ** n
    t_star = 2.0 * beta0 / vbar
    cot = 1.0 / math.tan(math.pi / q)
    sh = (q,) * n
    p = np.array(p_list, dtype=np.float64)
    p_min = float(np.min(p))
    p_sum = float(np.sum(p))
    pc = np.maximum(p, 0.0).reshape(sh)

    # B_0 check
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    ph = np.fft.fftn(pc).ravel()
    marg_err = float(np.max(np.abs(ph[is_b0])))

    # 1D adj kernel
    w1 = np.zeros(q, dtype=np.float64)
    w1[0] = 1.0; w1[1] = beta0; w1[q - 1] = beta0
    w_tilde = np.fft.fft(w1).real / vbar
    w_tilde[m] = 0.0; w_tilde[q - m] = 0.0
    fk = np.fft.fft(w1)

    # Spatial Lambda_n & circle invariant
    lam_sp = 0.0
    max_R2 = 0.0
    max_spread = 0.0
    for i in range(n):
        f_exc = np.ones(sh, dtype=np.complex128)
        for ax in range(n):
            if ax != i:
                s = [1] * n; s[ax] = q
                f_exc *= fk.reshape(s)
        g = vt_n * np.fft.ifftn(np.fft.fftn(pc) * f_exc).real
        ap = beta0 * np.roll(g, -1, axis=i)
        am = beta0 * np.roll(g, +1, axis=i)
        Li = ap + am
        Bi = ap - am
        lam_sp += float(np.sum(pc * Li))
        R2 = (Li - t_star) ** 2 + (cot ** 2) * (Bi ** 2)
        max_R2 = max(max_R2, float(np.max(R2)))
        max_spread = max(max_spread, float(np.max(np.ptp(R2, axis=i))))
    lam_sp /= float(n)

    # Fourier Lambda_n (NO 7^n factor!)
    lee = np.minimum(pts, q - pts)
    wm = np.sum(lee == m, axis=1)
    E1 = 0.0
    for xi in np.where(wm == 1)[0]:
        pv = 1.0
        for j in range(n):
            if lee[xi, j] != m:
                pv *= float(w_tilde[pts[xi, j]])
        E1 += pv * float(ph[xi].real ** 2 + ph[xi].imag ** 2)
    lam_ft = (2.0 * beta0 - E1 / float(n)) / vbar

    # Entropy & chain rule
    pos = pc > 1e-15
    H_gap = float(-np.sum(pc[pos] * np.log(pc[pos]))) - n * math.log(vt)
    sf = [None] * n
    cur = pc
    for i in range(n - 1, -1, -1):
        sf[i] = cur
        if i > 0:
            s = [1] * n; s[i] = q
            cur = np.fft.ifft(np.fft.fft(cur, axis=i) * fk.reshape(s), axis=i).real
    ln2b = math.log(2.0 * beta0)
    rhs = 0.0
    for i in range(n):
        arr = sf[i]
        for pref in product((-1, 0, 1), repeat=i):
            wp = vt_n * (beta0 ** sum(1 for d in pref if d != 0))
            ash = np.roll(arr, tuple(-d for d in pref), axis=tuple(range(i))) if i > 0 else arr
            a0 = ash; ap = beta0 * np.roll(ash, -1, axis=i); am = beta0 * np.roll(ash, +1, axis=i)
            tot = a0 + ap + am
            wt = wp * pc
            mk = (wt > 1e-15) & (tot > 1e-15)
            if not np.any(mk):
                continue
            pr = wt[mk] * tot[mk]
            lam = (ap[mk] + am[mk]) / tot[mk]
            b = (ap[mk] - am[mk]) / tot[mk]
            lc = np.clip(lam, 1e-15, 1.0 - 1e-15)
            h2 = np.where((lam <= 1e-15) | (lam >= 1.0 - 1e-15), 0.0, -(lc * np.log(lc) + (1.0 - lc) * np.log(1.0 - lc)))
            psi = h2 + lam * ln2b
            dkl_term = np.zeros_like(lam)
            ml = lam > 1e-15
            if np.any(ml):
                rat = np.abs(b[ml] / lam[ml])
                u = np.clip(0.5 * (1.0 + b[ml] / lam[ml]), 1e-15, 1.0 - 1e-15)
                dkl = np.where(rat >= 1.0 - 1e-14, math.log(2.0), u * np.log(2.0 * u) + (1.0 - u) * np.log(2.0 * (1.0 - u)))
                dkl_term[ml] = lam[ml] * dkl
            rhs += float(np.sum(pr * (psi - dkl_term)))

    return {
        "p_min": p_min, "sum_err": abs(p_sum - 1.0), "marg_err": marg_err,
        "lam_sp": lam_sp, "lam_ft": lam_ft, "sync_err": abs(lam_sp - lam_ft),
        "H_gap": H_gap, "chain_err": abs(H_gap - rhs),
        "R2_excess": max_R2 - t_star ** 2, "R2_spread": max_spread,
    }


def verify_track_23b() -> None:
    d = json.loads((ROOT / "move23b_fw_u1face_wick_out.json").read_text())
    for grp, rows in [("C7", d["C7"]), ("C5_G1", d["C5_G1"])]:
        for row in rows:
            q, n = row["q"], row["n"]
            for key in ("best_min_Lambda", "best_min_H_gap"):
                r = replay_u1_point(q, n, row[key]["p"])
                check(
                    r["p_min"] >= -1e-9 and r["sum_err"] < 1e-9 and r["marg_err"] < 1e-8
                    and r["sync_err"] < 1e-10 and r["chain_err"] < 1e-9
                    and r["R2_excess"] < 1e-8 and r["R2_spread"] < 1e-8
                    and abs(r["lam_sp"] - row[key]["Lambda_spatial"]) < 1e-9
                    and abs(r["H_gap"] - row[key]["H_minus_nlnvt"]) < 1e-9,
                    f"M23B {grp} n={n} {key}",
                    f"Lam={r['lam_sp']:.6f} H/n={r['H_gap']/n:.6f} marg={r['marg_err']:.1e} ch={r['chain_err']:.1e} R2s={r['R2_spread']:.1e}",
                )
    c5_2 = [r for r in d["C5_G1"] if r["n"] == 2][0]
    check(c5_2["best_min_Lambda"]["Lambda_spatial"] < 1e-9 and c5_2["best_min_H_gap"]["H_minus_nlnvt"] < 1e-9,
          "M23B Gate G1 C_5^2 hits Lambda_2=0, H_gap=0")


# ---------------- Track 23C helpers (independent) ----------------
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


def verify_track_23c() -> None:
    d = json.loads((ROOT / "move23c_routeb_structure_wick_out.json").read_text())
    t_cache: dict[int, np.ndarray] = {}
    all_inst = (
        d["subexp1_direct_sums"]
        + d["subexp2_block_triangular"]
        + d["subexp3_hunt_r4"]
        + d["subexp3_hunt_r5"]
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
        if not (ef and abs(log_r - inst["log_Epos2_over_r"]) < 1e-10 and abs(rt_p - inst["rt_CS_primal"]) < 1e-9
                and inst["E_pos2"] >= inst["cs_floor"] - 1e-6 and inst["rt_Dir_cert"] < 1.0):
            bad.append(inst["name"])
    check(not bad, f"M23C edge-free & algebraic consistency ({len(all_inst)}/{len(all_inst)})", f"bad={bad}")

    # Direct-sum multiplicativity of th_Dir_cert
    ds = {x["name"]: x for x in d["subexp1_direct_sums"]}
    for a, b, ab in [("M_H5_x1", "M_H5_x1", "M_H5_x2"), ("r2min_x1", "r2min_x1", "r2min_x2"), ("M_H5_x1", "r2min_x1", "M_H5_plus_r2min")]:
        tha = (ds[a]["rt_Dir_cert"] ** ds[a]["r"]) * ds[a]["F0_r"]
        thb = (ds[b]["rt_Dir_cert"] ** ds[b]["r"]) * ds[b]["F0_r"]
        thab = (ds[ab]["rt_Dir_cert"] ** ds[ab]["r"]) * ds[ab]["F0_r"]
        check(abs(tha * thb - thab) < 1e-6, f"M23C th_Dir multiplicativity {ab}", f"err={abs(tha*thb-thab):.2e}")

    # Independent CLARABEL replay of M_H5_x2 and r2min_x2
    for nm in ("M_H5_x2", "r2min_x2"):
        ev = clarabel_posl2(ds[nm]["M"])
        check(abs(ev - ds[nm]["E_pos2"]) < 1e-4, f"M23C CLARABEL replay {nm}", f"ev={ev:.6f} ref={ds[nm]['E_pos2']:.6f}")

    # Block-triangular drops strictly below direct sum
    r2_ds = ds["r2min_x2"]["E_pos2"]
    bt4 = [x["E_pos2"] for x in d["subexp2_block_triangular"] if x["r"] == 4]
    check(all(v < r2_ds for v in bt4) and len(bt4) == 6, "M23C BT4 strictly below r2min_x2 (6/6)",
          f"min={min(bt4):.5f} max={max(bt4):.5f} vs ds={r2_ds:.5f}")


def main() -> None:
    print("=== Move 23 Independent Zero-Shared-Code Verification ===")
    verify_track_23a()
    verify_track_23b()
    verify_track_23c()
    print(f"\nALL MOVE 23 INDEPENDENT CHECKS PASSED! ({len(CHECKS)}/{len(CHECKS)})")


if __name__ == "__main__":
    main()
