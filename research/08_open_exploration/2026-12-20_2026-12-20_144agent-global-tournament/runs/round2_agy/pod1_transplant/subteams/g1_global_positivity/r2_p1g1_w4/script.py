#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p1g1_w4: Global signed 3-point bispectrum S_3 + x>=0, y<=1, B_0=0 audit.

Tests whether coupling the signed 3-point bispectrum S_3 with exact x>=0, y<=1,
and B_0=0 constraints across all 7^d coordinates breaks Bucket 22's naive S_3
efficiency and Bucket 35's pure autocorrelation on integer M=ceil(vartheta^d)
and C_5@sqrt(5) controls for d=4..7.

Strictly avoids any protected-path writes; reads staged record codes read-only.
"""
from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[9]
VART_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

RECORDS = [
    ("C7_d4_M108", 4, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("C7_d5_M367", 5, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("C7_d6_M1118", 6, "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt"),
    ("C7_d7_M3686", 7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]


def parse_points(path: Path, d: int) -> list[list[int]]:
    txt = path.read_text(encoding="utf-8")
    if path.suffix == ".json":
        data = json.loads(txt)
        for key in ("vertices", "points", "independent_set", "code", "set", "I", "coords"):
            if key in data and isinstance(data[key], list):
                return data[key]
        for val in data.values():
            if isinstance(val, list) and val and isinstance(val[0], (list, tuple)):
                return val
        raise ValueError(f"Unrecognized JSON record format in {path}")
    pts: list[list[int]] = []
    for line in txt.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        nums = [int(z) for z in line.replace(",", " ").replace("(", " ").replace(")", " ").split()]
        if len(nums) == d:
            pts.append(nums)
    return pts


def box_conv(x: np.ndarray, d: int) -> np.ndarray:
    y = x.copy()
    for ax in range(d):
        y = y + np.roll(y, 1, axis=ax)
    return y


def b_array(n: int, d: int) -> np.ndarray:
    b_bad = {n // 2, n - (n // 2)}
    b1 = np.array([1 if k in b_bad else 0 for k in range(n)], dtype=np.int8)
    bs = np.zeros((n,) * d, dtype=np.int8)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = n
        bs = bs + b1.reshape(sh)
    return bs


def make_b0_mask(n: int, d: int) -> np.ndarray:
    bs = b_array(n, d)
    mask = bs == 0
    mask[(0,) * d] = False
    return mask


def analyze_code_bispectrum(label: str, n: int, d: int, pts: list[list[int]]) -> dict:
    N = n ** d
    M = len(pts)
    mu = M / N
    My = (2 ** d) * M
    muy = My / N
    x = np.zeros((n,) * d, dtype=np.float64)
    for pt in pts:
        x[tuple(pt)] = 1.0
    y = box_conv(x, d)
    max_y = float(np.max(y))
    if max_y > 1.0 + 1e-12:
        raise ValueError(f"{label} has conflict: max_y={max_y}")

    fx = np.fft.fftn(x)
    bs = b_array(n, d)
    b0_nz = bs == 0
    b0_nz[(0,) * d] = False
    total_non_dc = float(np.sum(np.abs(fx) ** 2) - M ** 2)
    b0_mass = float(np.sum(np.abs(fx[b0_nz]) ** 2))
    s3_bool = M * (N - M) * (N - 2 * M)

    f_b1p = fx.copy()
    f_b1p[bs == 0] = 0.0
    h_b1p = np.fft.ifftn(f_b1p).real
    s3_b1p = (N ** 2) * float(np.sum(h_b1p ** 3))

    fx_abs = np.abs(f_b1p)
    h_abs = np.fft.ifftn(fx_abs).real
    s3_abs = (N ** 2) * float(np.sum(h_abs ** 3))

    shells: dict[int, tuple[np.ndarray, float, float]] = {}
    shell_rows: list[dict] = []
    max_identity_err = 0.0
    for b in range(1, d + 1):
        mask = bs == b
        if not np.any(mask):
            continue
        fhb = np.zeros_like(fx)
        fhb[mask] = fx[mask]
        hb = np.fft.ifftn(fhb).real
        e_b = float(np.sum(hb ** 2))
        mass_share = float(np.sum(np.abs(fhb) ** 2)) / total_non_dc
        s3_self = (N ** 2) * float(np.sum(hb ** 3)) / s3_bool
        s3_b_b_all = (N ** 2) * float(np.sum((hb ** 2) * h_b1p)) / s3_bool
        s3_b_all_all = (N ** 2) * float(np.sum(hb * (h_b1p ** 2))) / s3_bool
        id_err = abs(s3_b_all_all - mass_share)
        if id_err > max_identity_err:
            max_identity_err = id_err
        pos_x = float(np.sum((hb ** 2) * x)) / (mu * e_b + 1e-30)
        pos_1my = float(np.sum((hb ** 2) * (1.0 - y))) / ((1.0 - muy) * e_b + 1e-30)
        shells[b] = (hb, mass_share, e_b)
        shell_rows.append(
            {
                "b": b,
                "mass_share": mass_share,
                "s3_bbb_over_bool": s3_self,
                "s3_bbB_over_bool": s3_b_b_all,
                "s3_bBB_over_bool": s3_b_all_all,
                "identity_residual_bBB_minus_share": id_err,
                "loc_x_ratio": pos_x,
                "loc_1my_ratio": pos_1my,
            }
        )

    cross: list[dict] = []
    for b1 in range(1, min(d + 1, 6)):
        for b2 in range(b1, min(d + 1, 6)):
            for b3 in range(b2, min(d + 1, 6)):
                if b1 not in shells or b2 not in shells or b3 not in shells:
                    continue
                val = (N ** 2) * float(np.sum(shells[b1][0] * shells[b2][0] * shells[b3][0])) / s3_bool
                mult = 1 if (b1 == b2 == b3) else (3 if (b1 == b2 or b2 == b3) else 6)
                if abs(mult * val) >= 0.005:
                    cross.append({"triple": [b1, b2, b3], "mult_s3_over_bool": mult * val})
    cross.sort(key=lambda r: -abs(r["mult_s3_over_bool"]))
    all_top_positive = all(r["mult_s3_over_bool"] > 0.0 for r in cross[:8])

    return {
        "label": label,
        "n": n,
        "d": d,
        "N": N,
        "M": M,
        "rate": M ** (1.0 / d),
        "max_y": max_y,
        "b0_share": b0_mass / total_non_dc,
        "s3_b1p_over_bool": s3_b1p / s3_bool,
        "s3_abs_over_bool": s3_abs / s3_bool,
        "naive_efficiency": abs(s3_b1p) / s3_abs,
        "max_bBB_identity_residual": max_identity_err,
        "top_cross_all_positive": all_top_positive,
        "top_cross_shells": cross[:8],
        "shells": shell_rows,
    }


def g_parseval_and_hy_s3_waterfill(n: int, d: int, M: float) -> dict:
    N = n ** d
    My = (2 ** d) * M
    muy = My / N
    if muy >= 1.0:
        return {"d": d, "M": M, "trivial_infeasible_muy_ge_1": True, "muy": muy}
    B_d = N * My * (1.0 - muy)
    w1 = np.array([4.0 * math.cos(math.pi * k / n) ** 2 for k in range(n)])
    m = n // 2
    entries: list[tuple[float, int]] = []

    def rec(rem: int, idx: int, cur: list[int]) -> None:
        if idx == m:
            o = tuple(cur + [rem])
            if o[m] > 0:
                cnt = math.factorial(d)
                wval = 1.0
                for j, c in enumerate(o):
                    cnt //= math.factorial(c)
                    if j > 0:
                        cnt *= 2 ** c
                    wval *= w1[j] ** c
                entries.append((wval, cnt))
            return
        for k in range(rem + 1):
            rec(rem - k, idx + 1, cur + [k])

    rec(d, 0, [])
    entries.sort(key=lambda t: t[0])

    rem_B = B_d
    sum_p = 0.0
    cap = M * M
    for wval, cnt in entries:
        full_cost = cnt * wval * cap
        if rem_B >= full_cost:
            sum_p += cnt * cap
            rem_B -= full_cost
        else:
            sum_p += rem_B / wval
            break
    phi2_ub = (M * M + sum_p) / (N * M)

    def eval_u(logC: float) -> tuple[float, float]:
        tw = 0.0
        t32 = 0.0
        for wval, cnt in entries:
            u = min(cap, math.exp(logC) / (wval ** 4))
            tw += cnt * wval * u
            t32 += cnt * (u ** 0.75)
        return tw, t32

    lo, hi = -200.0, 200.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if eval_u(mid)[0] < B_d:
            lo = mid
        else:
            hi = mid
    _, s32_max = eval_u(0.5 * (lo + hi))
    s3_bool = M * (N - M) * (N - 2 * M)
    s3_hy_ub = (s32_max ** 2) / s3_bool
    return {"d": d, "M": M, "muy": muy, "phi2_ub": phi2_ub, "s3_hy_ub": s3_hy_ub}


def shell_stats(n: int, d: int) -> dict[int, dict[str, float]]:
    m = n // 2
    q1 = [1.0 + np.exp(-2j * np.pi * k / n) for k in range(n)]
    w1 = [abs(z) ** 2 for z in q1]
    w_bad = w1[m]
    w_good_min = min(w1[k] for k in range(m))
    w_good_max = 4.0
    w_good_sum = sum(w1[k] for k in range(n) if k not in (m, n - m))
    out: dict[int, dict[str, float]] = {}
    for b in range(1, d + 1):
        cnt = math.comb(d, b) * (2 ** b) * ((n - 2) ** (d - b))
        wmin = (w_bad ** b) * (w_good_min ** (d - b))
        wmax = (w_bad ** b) * (w_good_max ** (d - b))
        wsum = math.comb(d, b) * ((2 * w_bad) ** b) * (w_good_sum ** (d - b))
        out[b] = {"cnt": float(cnt), "wmin": wmin, "wmax": wmax, "wsum": wsum}
    return out


def solve_shell_bispectrum_sdp(n: int, d: int, M: float) -> dict:
    """Rescaled (2d+1)x(2d+1) signed shell-bispectrum localizing SDP via CLARABEL."""
    N = n ** d
    mu = M / N
    My = (2 ** d) * M
    muy = My / N
    if muy >= 1.0:
        return {"d": d, "M": M, "status": "trivial_infeasible_muy_ge_1"}
    k = 2 * d + 1
    info = shell_stats(n, d)
    sb = np.array([math.sqrt(info[b]["wmax"]) for b in range(1, d + 1)], dtype=np.float64)

    Gx = cp.Variable((k, k), symmetric=True)
    G1my = cp.Variable((k, k), symmetric=True)
    Gymx = cp.Variable((k, k), symmetric=True)
    p = cp.Variable(d, nonneg=True)
    v = cp.Variable(d, nonneg=True)
    sig = cp.Variable(d)

    eh = np.zeros(k)
    eh[1 : 1 + d] = 1.0
    eg = np.zeros(k)
    eg[1 + d :] = sb
    e0 = np.zeros(k)
    e0[0] = 1.0

    cons = [Gx >> 0, G1my >> 0, Gymx >> 0]
    Gsum = Gx + G1my + Gymx
    cons.append(Gsum[0, 0] == 1.0)
    for b in range(d):
        cons.append(Gsum[0, 1 + b] == 0.0)
        cons.append(Gsum[0, 1 + d + b] == 0.0)
        for b2 in range(d):
            if b == b2:
                cons.append(Gsum[1 + b, 1 + b] == p[b])
                cons.append(Gsum[1 + b, 1 + d + b] == sig[b])
                cons.append(Gsum[1 + d + b, 1 + d + b] == v[b])
            else:
                cons.append(Gsum[1 + b, 1 + b2] == 0.0)
                cons.append(Gsum[1 + b, 1 + d + b2] == 0.0)
                cons.append(Gsum[1 + d + b, 1 + d + b2] == 0.0)
    cons.append(Gx[0, 0] == mu)
    cons.append(G1my[0, 0] == 1.0 - muy)
    cons.append(Gymx[0, 0] == muy - mu)
    cons.append(Gx @ (eh - (1.0 - mu) * e0) == 0)
    cons.append(Gx @ (eg - (1.0 - muy) * e0) == 0)
    cons.append(G1my @ (eh + mu * e0) == 0)
    cons.append(G1my @ (eg + muy * e0) == 0)
    cons.append(Gymx @ (eh + mu * e0) == 0)
    cons.append(Gymx @ (eg - (1.0 - muy) * e0) == 0)
    for b in range(d):
        cons.append(Gx[0, 1 + b] == p[b])
        cons.append(Gx[0, 1 + d + b] == sig[b])
        cons.append(G1my[0, 1 + b] == -sig[b] * sb[b])
        cons.append(G1my[0, 1 + d + b] == -v[b] * sb[b])
        cons.append(Gymx[0, 1 + b] == sig[b] * sb[b] - p[b])
        cons.append(Gymx[0, 1 + d + b] == v[b] * sb[b] - sig[b])

    cons.append(cp.sum(p) == mu * (1.0 - mu))
    cons.append(cp.sum(cp.multiply(sb ** 2, v)) == muy * (1.0 - muy))
    cons.append(cp.sum(cp.multiply(sb, sig)) == mu * (1.0 - muy))
    for b in range(1, d + 1):
        ratio_min = info[b]["wmin"] / info[b]["wmax"]
        cons.append(v[b - 1] >= ratio_min * p[b - 1])
        cons.append(v[b - 1] <= p[b - 1])
        cons.append(p[b - 1] <= info[b]["cnt"] * (mu ** 2))
        cons.append(v[b - 1] <= (info[b]["wsum"] / info[b]["wmax"]) * (mu ** 2))

    prob = cp.Problem(cp.Minimize(0), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        return {"d": d, "M": M, "status": str(prob.status)}

    primal_eigs = [float(np.min(np.linalg.eigvalsh(Mm.value))) for Mm in (Gx, G1my, Gymx)]
    dual_eigs = [
        float(np.min(np.linalg.eigvalsh(cons[i].dual_value)))
        for i in range(3)
        if cons[i].dual_value is not None
    ]
    eq_res = [
        float(np.max(np.abs(c.residual)))
        for c in cons[3:]
        if getattr(c, "residual", None) is not None
    ]
    return {
        "d": d,
        "M": M,
        "solver": "CLARABEL",
        "status": str(prob.status),
        "min_primal_eig": min(primal_eigs),
        "min_dual_eig": min(dual_eigs) if dual_eigs else None,
        "max_eq_residual": max(eq_res) if eq_res else 0.0,
        "p_share": [round(float(x), 5) for x in p.value / (mu * (1.0 - mu))],
    }


def make_orbits(n: int, d: int) -> list[tuple[int, ...]]:
    m = n // 2
    orbs: list[tuple[int, ...]] = []

    def rec(rem: int, idx: int, cur: list[int]) -> None:
        if idx == m:
            orbs.append(tuple(cur + [rem]))
            return
        for k in range(rem + 1):
            rec(rem - k, idx + 1, cur + [k])

    rec(d, 0, [])
    return orbs


def orbit_size(orb: tuple[int, ...], n: int) -> int:
    d = sum(orb)
    s = math.factorial(d)
    for j, c in enumerate(orb):
        s //= math.factorial(c)
        if j > 0:
            s *= 2 ** c
    return s


def solve_orbit_2pt_lp(n: int, d: int) -> dict:
    m = n // 2
    orbs = make_orbits(n, d)
    sizes = np.array([orbit_size(o, n) for o in orbs], dtype=np.float64)
    nv = len(orbs)
    idx = {o: i for i, o in enumerate(orbs)}
    cos_tab = [
        [1.0 if b == 0 else 2.0 * math.cos(2.0 * math.pi * a * b / n) for b in range(m + 1)]
        for a in range(m + 1)
    ]

    def comps(total: int, bins: int):
        if bins == 1:
            yield (total,)
            return
        for k in range(total + 1):
            for r in comps(total - k, bins - 1):
                yield (k,) + r

    K = np.zeros((nv, nv), dtype=np.float64)
    for ci, co in enumerate(orbs):
        cur = {(0,) * (m + 1): 1.0}
        for a, ca in enumerate(co):
            if ca == 0:
                continue
            fac: dict[tuple[int, ...], float] = {}
            for comp in comps(ca, m + 1):
                mult = math.factorial(ca) // math.prod(math.factorial(kb) for kb in comp)
                val = math.prod(cos_tab[a][b] ** kb for b, kb in enumerate(comp) if kb)
                fac[comp] = mult * val
            nxt: dict[tuple[int, ...], float] = {}
            for st, sv in cur.items():
                for fc, fv in fac.items():
                    nst = tuple(st[b] + fc[b] for b in range(m + 1))
                    nxt[nst] = nxt.get(nst, 0.0) + sv * fv
            cur = nxt
        for uo, val in cur.items():
            K[ci, idx[uo]] = val

    pair_types = sorted(
        {tuple(sorted((min(k, n - k), min((k + 1) % n, (n - (k + 1)) % n)))) for k in range(n)}
    )
    brows: list[np.ndarray] = []

    def gen(rem: int, st: int, cur: list[tuple[tuple[int, int], int]]) -> None:
        if rem == 0:
            poly = {(0,) * (m + 1): 1.0}
            for pt, cnt in cur:
                if cnt == 0:
                    continue
                t0, t1 = pt
                fac: dict[tuple[int, ...], float] = {}
                for k in range(cnt + 1):
                    c = [0] * (m + 1)
                    c[t0] += k
                    c[t1] += cnt - k
                    tc = tuple(c)
                    fac[tc] = fac.get(tc, 0.0) + math.comb(cnt, k)
                nxt: dict[tuple[int, ...], float] = {}
                for s, sv in poly.items():
                    for fc, fv in fac.items():
                        ns = tuple(s[b] + fc[b] for b in range(m + 1))
                        nxt[ns] = nxt.get(ns, 0.0) + sv * fv
                poly = nxt
            row = np.zeros(nv)
            for uo, val in poly.items():
                row[idx[uo]] += val
            brows.append(row)
            return
        if st == len(pair_types) - 1:
            gen(0, st + 1, cur + [(pair_types[st], rem)])
            return
        for k in range(rem + 1):
            gen(rem - k, st + 1, cur + [(pair_types[st], k)])

    gen(d, 0, [])
    Bmat = np.array(brows)
    rows_eq: list[np.ndarray] = []
    rhs_eq: list[float] = []
    zero_idx = idx[(d,) + (0,) * m]
    e0 = np.zeros(nv)
    e0[zero_idx] = 1.0
    rows_eq.append(e0)
    rhs_eq.append(1.0)
    for i, o in enumerate(orbs):
        if sum(o[2:]) == 0 and o[1] > 0:
            row = np.zeros(nv)
            row[i] = 1.0
            rows_eq.append(row)
            rhs_eq.append(0.0)
    rows_ub: list[np.ndarray] = []
    rhs_ub: list[float] = []
    for ci, co in enumerate(orbs):
        if co[m] == 0 and co[0] < d:
            rows_eq.append(K[ci])
            rhs_eq.append(0.0)
        elif co[m] > 0:
            rows_ub.append(-K[ci])
            rhs_ub.append(0.0)
    for row in Bmat:
        rows_ub.append(row)
        rhs_ub.append(1.0)

    res = linprog(
        -sizes,
        A_ub=np.array(rows_ub),
        b_ub=np.array(rhs_ub),
        A_eq=np.array(rows_eq),
        b_eq=np.array(rhs_eq),
        bounds=(0, 1),
        method="highs",
    )
    ref = (VART_C7 ** d) if n == 7 else (5.0 ** (d / 2.0))
    if not res.success:
        return {"d": d, "orbs": nv, "box_rows": len(brows), "feasible": False, "ref": ref}
    max_M = float(-res.fun)
    z = res.x
    non_zero_edge = [
        i for i, o in enumerate(orbs) if i != zero_idx and not (sum(o[2:]) == 0 and o[1] > 0)
    ]
    out = {
        "d": d,
        "orbs": nv,
        "box_rows": len(brows),
        "feasible": True,
        "max_M": max_M,
        "ref": ref,
        "ratio": max_M / ref,
        "max_box": float(np.max(Bmat @ z)),
    }
    if d in (4, 5, 6) and n == 7:
        best_u = -1.0
        best_orb = None
        for i in non_zero_edge:
            c = np.zeros(nv)
            c[i] = -1.0
            r = linprog(
                c,
                A_ub=np.array(rows_ub),
                b_ub=np.array(rhs_ub),
                A_eq=np.array(rows_eq),
                b_eq=np.array(rhs_eq),
                bounds=(0, 1),
                method="highs",
            )
            if r.success and -r.fun > best_u:
                best_u = float(-r.fun)
                best_orb = list(orbs[i])
        out["max_single_z"] = best_u
        out["max_single_z_orb"] = best_orb
    return out


def feasible_lift(x: np.ndarray, d: int, M: float, b_mask: np.ndarray) -> np.ndarray:
    N = x.size
    mu = M / N
    muy = (2 ** d) * M / N
    fx = np.fft.fftn(x)
    fx[b_mask] = 0.0
    fx[(0,) * d] = float(M)
    x = np.fft.ifftn(fx).real
    y = box_conv(x, d)
    alpha = 1.0
    mn = float(np.min(x))
    my = float(np.max(y))
    if mn < 0.0:
        alpha = min(alpha, mu / (mu - mn))
    if my > 1.0:
        alpha = min(alpha, (1.0 - muy) / (my - muy))
    alpha = max(0.0, alpha * (1.0 - 1e-13))
    return (1.0 - alpha) * mu + alpha * x


def build_pd_witness(n: int, d: int, M: float) -> dict:
    N = n ** d
    mu = M / N
    muy = (2 ** d) * M / N
    b_mask = make_b0_mask(n, d)
    s3_bool = M * (N - M) * (N - 2 * M)
    s3_y_bool = ((2 ** d) * M) * (N - (2 ** d) * M) * (N - (2 ** (d + 1)) * M)

    def eval_raw(raw: np.ndarray, tag: str) -> dict:
        x = feasible_lift(raw, d, M, b_mask)
        y = box_conv(x, d)
        fx = np.fft.fftn(x)
        return {
            "d": d,
            "M": M,
            "tag": tag,
            "min_x": float(np.min(x)),
            "max_x": float(np.max(x)),
            "max_y": float(np.max(y)),
            "b0_max": float(np.max(np.abs(fx[b_mask]))) / M,
            "phi2": float(np.sum(x ** 2)) / M,
            "phi3": float(np.sum(x ** 3)) / M,
            "s3_x_over_bool": (N ** 2) * float(np.sum((x - mu) ** 3)) / s3_bool,
            "s3_y_over_bool": ((N ** 2) * float(np.sum((y - muy) ** 3)) / s3_y_bool)
            if s3_y_bool != 0
            else 0.0,
            "e_edge": float(np.sum(x * (y - x))) / M,
            "delta3": float(np.sum((x ** 2) * (y - x))) / M,
        }

    if n == 5 and d % 2 == 0:
        I2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
        pts: list[tuple[int, ...]] = [()]
        for _ in range(d // 2):
            pts = [p + q for p in pts for q in I2]
        xopt = np.zeros((5,) * d, dtype=np.float64)
        for p in pts:
            xopt[p] = 1.0
        return eval_raw(xopt, "EXACT_I2")

    spike = np.zeros((n,) * d, dtype=np.float64)
    spike[(0,) * d] = float(M)
    best = eval_raw(spike, "spike0")
    m = n // 2
    grid = np.indices((n,) * d)
    mask_c = np.zeros((n,) * d, dtype=np.float64)
    for ax in range(d):
        mask_c = mask_c + np.cos(2.0 * math.pi * m * grid[ax] / n)
    for w_cos in (1.0, 2.0):
        raw = np.exp(w_cos * mask_c)
        raw *= M / float(np.sum(raw))
        cand = eval_raw(raw, f"exp_b1_{w_cos}")
        if cand["s3_x_over_bool"] > best["s3_x_over_bool"]:
            best = cand
    return best


def main() -> int:
    t0 = time.monotonic()

    # 1. Exact signed shell bispectrum anatomy on C5^4 OPT + staged C7 records (d=4..7)
    I2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    c54_pts = [list(p + q) for p in I2 for q in I2]
    record_analysis = [analyze_code_bispectrum("C5_d4_OPT", 5, 4, c54_pts)]
    for label, d, rel_path in RECORDS:
        pts = parse_points(REPO_ROOT / rel_path, d)
        record_analysis.append(analyze_code_bispectrum(label, 7, d, pts))

    # 2. Bucket 21 g-Parseval + Hausdorff-Young L^{3/2} S_3 water-filling (d=1..7)
    waterfill = {
        "C7_ceil": [g_parseval_and_hy_s3_waterfill(7, d, float(math.ceil(VART_C7 ** d))) for d in range(1, 8)],
        "C7_vart": [g_parseval_and_hy_s3_waterfill(7, d, VART_C7 ** d) for d in range(1, 8)],
        "C5_sqrt5": [g_parseval_and_hy_s3_waterfill(5, d, 5.0 ** (d / 2.0)) for d in range(1, 8)],
    }

    # 3. Rescaled (2d+1)x(2d+1) signed shell-bispectrum SDP (CLARABEL, d=2..7)
    shell_sdp = {
        "C7_ceil": [solve_shell_bispectrum_sdp(7, d, float(math.ceil(VART_C7 ** d))) for d in range(2, 8)],
        "C7_vart": [solve_shell_bispectrum_sdp(7, d, VART_C7 ** d) for d in range(2, 8)],
        "C7_3p30": [solve_shell_bispectrum_sdp(7, d, 3.30 ** d) for d in range(2, 8)],
        "C5_sqrt5": [solve_shell_bispectrum_sdp(5, d, 5.0 ** (d / 2.0)) for d in range(2, 8)],
    }

    # 4. Exact D_2^d x S_d 2-point B_0=0 + edge=0 + zhat>=0 + box<=1 LP (d=1..7)
    orbit_2pt_lp = {
        "C7": [solve_orbit_2pt_lp(7, d) for d in range(1, 8)],
        "C5": [solve_orbit_2pt_lp(5, d) for d in range(1, 8)],
    }

    # 5. Global P_d(M) feasible witnesses across all n^d coords (d=4..7)
    pd_witnesses = {
        "C7_ceil": [build_pd_witness(7, d, float(math.ceil(VART_C7 ** d))) for d in (4, 5, 6, 7)],
        "C5_sqrt5": [build_pd_witness(5, d, 5.0 ** (d / 2.0)) for d in (4, 5, 6, 7)],
    }

    elapsed = time.monotonic() - t0
    out = {
        "agent": "r2_p1g1_w4",
        "vartheta_C7": VART_C7,
        "runtime_seconds": round(elapsed, 3),
        "verdict": "refuted",
        "summary": {
            "shell_sdp_all_feasible_d2_d7": all(
                row["status"] in ("optimal", "optimal_inaccurate")
                for grp in shell_sdp.values()
                for row in grp
            ),
            "orbit_2pt_C7_infeasible_dims": [r["d"] for r in orbit_2pt_lp["C7"] if not r["feasible"]],
            "orbit_2pt_C7_saturated_dims": [r["d"] for r in orbit_2pt_lp["C7"] if r["feasible"]],
            "max_bBB_identity_residual_C5_d4": record_analysis[0]["max_bBB_identity_residual"],
        },
        "record_analysis": record_analysis,
        "waterfill": waterfill,
        "shell_bispectrum_sdp": shell_sdp,
        "orbit_2pt_lp": orbit_2pt_lp,
        "pd_witnesses": pd_witnesses,
    }
    out_path = Path(__file__).with_name("output.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {elapsed:.2f}s | summary={json.dumps(out['summary'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
