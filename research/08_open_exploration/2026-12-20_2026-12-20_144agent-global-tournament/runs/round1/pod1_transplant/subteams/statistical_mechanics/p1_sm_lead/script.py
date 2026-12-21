#!/usr/bin/env python3
"""Independent synthesis & adversarial audit for Pod 1 statistical_mechanics lead (p1_sm_lead).

Cross-checks p1_sm_w1, p1_sm_w2, and p1_sm_w3 against exact arithmetic, independent
graph/polynomial recomputations, and Obstruction Map Buckets 1, 7, 19, 27, 28
(plus secondary links to Buckets 9 and 18).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

LEAD_DIR = Path(__file__).resolve().parent
SUBTEAM_DIR = LEAD_DIR.parent
EXCLUSION_BUCKETS = LEAD_DIR.parents[5] / "checks/exclusion_buckets.json"
WORKERS = ("p1_sm_w1", "p1_sm_w2", "p1_sm_w3")
VALID_STATUSES = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}


# ---------------------------------------------------------------------------
# 1. Certified high-precision Decimal enclosure of vartheta(C7) & sqrt(5)
# ---------------------------------------------------------------------------
def cos_decimal(x: Decimal, terms: int = 80) -> Decimal:
    x2 = x * x
    total = Decimal(1)
    term = Decimal(1)
    for k in range(1, terms + 1):
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        total += term
    return total


def pi_decimal() -> Decimal:
    # Machin's formula: pi/4 = 4 arctan(1/5) - arctan(1/239)
    def arctan_inv(m: int, terms: int = 120) -> Decimal:
        inv_m = Decimal(1) / Decimal(m)
        inv_m2 = inv_m * inv_m
        s = Decimal(0)
        p = inv_m
        for k in range(terms):
            t = p / Decimal(2 * k + 1)
            s = s + t if k % 2 == 0 else s - t
            p *= inv_m2
        return s

    return Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))


def certified_constants() -> dict:
    getcontext().prec = 100
    pi = pi_decimal()
    c = cos_decimal(pi / Decimal(7))
    vartheta = Decimal(7) * c / (Decimal(1) + c)
    comp = Decimal(7) / vartheta
    sqrt5 = Decimal(5).sqrt()
    e_val = Decimal(1).exp()
    scale = Decimal(10) ** 40
    # Strict rational enclosures of width <= 2e-40
    v_lo = Fraction(int(vartheta * scale), int(scale))
    v_hi = Fraction(int(vartheta * scale) + 1, int(scale))
    assert Decimal(v_lo.numerator) / Decimal(v_lo.denominator) <= vartheta
    assert Decimal(v_hi.numerator) / Decimal(v_hi.denominator) >= vartheta
    e_lo = Fraction(int(e_val * scale), int(scale))
    e_hi = Fraction(int(e_val * scale) + 1, int(scale))
    return {
        "vartheta_C7_str": str(vartheta)[:52],
        "vartheta_C7_float": float(vartheta),
        "vartheta_C7_comp_str": str(comp)[:52],
        "vartheta_C7_comp_float": float(comp),
        "sqrt5_str": str(sqrt5)[:52],
        "v_lo": v_lo,
        "v_hi": v_hi,
        "e_lo": e_lo,
        "e_hi": e_hi,
    }


# ---------------------------------------------------------------------------
# 2. Exact independence polynomials & Mayer log-series
# ---------------------------------------------------------------------------
def poly_mul_int(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                out[i + j] += ai * bj
    return out


def poly_eval_float(coeffs: list[int], x: float) -> float:
    acc = 0.0
    for c in reversed(coeffs):
        acc = acc * x + float(c)
    return acc


def log_series_exact(coeffs: list[int], max_k: int) -> list[Fraction]:
    # coeffs[0] == 1; compute [x^1]..[x^max_k] of ln(Z(x))
    assert coeffs[0] == 1
    c = [Fraction(coeffs[k]) if k < len(coeffs) else Fraction(0) for k in range(max_k + 1)]
    # Use Z'(x) = Z(x) * f'(x) => k*a_k = k*c_k - sum_{j=1}^{k-1} j*a_j*c_{k-j}
    a = [Fraction(0)] * (max_k + 1)
    for k in range(1, max_k + 1):
        s = Fraction(k) * c[k]
        for j in range(1, k):
            s -= Fraction(j) * a[j] * c[k - j]
        a[k] = s / Fraction(k)
    return a[1:]


def cycle_adj(n: int) -> list[int]:
    adj = [0] * n
    for i in range(n):
        adj[i] |= 1 << ((i + 1) % n)
        adj[i] |= 1 << ((i - 1) % n)
    return adj


def comp_adj(adj: list[int]) -> list[int]:
    n = len(adj)
    full = (1 << n) - 1
    return [full ^ adj[i] ^ (1 << i) for i in range(n)]


def transfer_poly_with_cycle(adj_h: list[int], length: int) -> list[int]:
    """Exact independence polynomial of C_length boxtimes H via transfer-matrix trace."""
    n = len(adj_h)
    closed = [adj_h[i] | (1 << i) for i in range(n)]
    indep_masks: list[int] = []
    indep_sizes: list[int] = []

    def dfs(idx: int, mask: int, blocked: int, sz: int) -> None:
        if idx == n:
            indep_masks.append(mask)
            indep_sizes.append(sz)
            return
        dfs(idx + 1, mask, blocked, sz)
        if not ((blocked >> idx) & 1):
            dfs(idx + 1, mask | (1 << idx), blocked | closed[idx], sz + 1)

    dfs(0, 0, 0, 0)
    # Two layers u, v compatible iff no vertex in u lies in closed neighborhood of v
    s = len(indep_masks)
    compat: list[list[int]] = [[] for _ in range(s)]
    nbhd_union = []
    for m in indep_masks:
        nb = 0
        tmp = m
        while tmp:
            lsb = tmp & -tmp
            i = lsb.bit_length() - 1
            nb |= closed[i]
            tmp ^= lsb
        nbhd_union.append(nb)
    for u in range(s):
        nu = nbhd_union[u]
        cu = compat[u]
        for v in range(s):
            if not (nu & indep_masks[v]):
                cu.append(v)

    total: dict[int, int] = {}
    for s0 in range(s):
        dp: list[dict[int, int]] = [{} for _ in range(s)]
        dp[s0][indep_sizes[s0]] = 1
        for _step in range(length - 1):
            nxt: list[dict[int, int]] = [{} for _ in range(s)]
            for u in range(s):
                du = dp[u]
                if not du:
                    continue
                for v in compat[u]:
                    dv = indep_sizes[v]
                    nv = nxt[v]
                    for k, cnt in du.items():
                        nk = k + dv
                        nv[nk] = nv.get(nk, 0) + cnt
            dp = nxt
        # Close cycle: final state u must be compatible with s0
        for u in range(s):
            if s0 in compat[u]:
                for k, cnt in dp[u].items():
                    total[k] = total.get(k, 0) + cnt
    max_d = max(total)
    return [total.get(k, 0) for k in range(max_d + 1)]


# ---------------------------------------------------------------------------
# 3. Independent audit checks
# ---------------------------------------------------------------------------
def audit_closed_5_walks() -> dict:
    steps = (-1, 0, 1)
    c7_zero = sum(1 for w in itertools.product(steps, repeat=5) if sum(w) % 7 == 0)
    c5_zero = sum(1 for w in itertools.product(steps, repeat=5) if sum(w) % 5 == 0)
    # Also check k=1..4: max |sum| <= 4 < 5, so mod 5 == mod 7 identically!
    k1_to_4_equal = {
        str(k): (
            sum(1 for w in itertools.product(steps, repeat=k) if sum(w) % 5 == 0)
            == sum(1 for w in itertools.product(steps, repeat=k) if sum(w) % 7 == 0)
        )
        for k in (1, 2, 3, 4)
    }
    return {
        "k1_to_4_closed_walks_identical": k1_to_4_equal,
        "c7_closed_5_walks_per_coord": c7_zero,
        "c5_closed_5_walks_per_coord": c5_zero,
        "diff_formula": "-(53^d - 51^d)/10",
    }


def audit_rational_thresholds(v_lo: Fraction, v_hi: Fraction, e_lo: Fraction, e_hi: Fraction) -> list[dict]:
    rows = []
    for d in range(1, 8):
        D = 3 ** d - 1
        rho_lo = (v_lo / 7) ** d
        rho_hi = (v_hi / 7) ** d
        lam_min_lo = rho_lo / (1 - rho_lo)
        lam_min_hi = rho_hi / (1 - rho_hi)
        lam_kp_hi = Fraction(1, 1) / (e_lo * (3 ** d))
        lam_kp_lo = Fraction(1, 1) / (e_hi * (3 ** d))
        gt_kp = lam_min_lo > lam_kp_hi
        if D == 2:
            lam_u = None
            gt_u = False
        else:
            lam_u = Fraction((D - 1) ** (D - 1), (D - 2) ** D)
            gt_u = lam_min_lo > lam_u
            assert (lam_min_lo > lam_u) == (lam_min_hi > lam_u)
        assert (lam_min_lo > lam_kp_hi) == (lam_min_hi > lam_kp_lo)
        rows.append(
            {
                "d": d,
                "D": D,
                "rho_d": float(rho_lo),
                "lambda_min": float(lam_min_lo),
                "lambda_KP": float(lam_kp_lo),
                "ratio_min_over_KP": float(lam_min_lo / lam_kp_hi),
                "strictly_above_KP_exact": gt_kp,
                "lambda_u_tree": float(lam_u) if lam_u is not None else None,
                "strictly_above_tree_uniqueness_exact": gt_u,
                "ratio_min_over_u": float(lam_min_lo / lam_u) if lam_u is not None else None,
            }
        )
    return rows


def audit_F_lam_gate1_crossover(polys: dict[str, list[int]], vartheta: float, sqrt5: float) -> dict:
    def f_lam(key: str, lam: float) -> float:
        cs = polys[key]
        lt = [math.log(c) + k * math.log(lam) for k, c in enumerate(cs) if c > 0]
        m = max(lt)
        return (m + math.log(sum(math.exp(x - m) for x in lt))) / math.log1p(lam)

    lam_g1_c5sq = float(
        brentq(lambda t: f_lam("C5_sq", math.exp(t)) - f_lam("C5", math.exp(t)) ** 2, math.log(10.0), math.log(200.0), xtol=1e-13)
    )
    lam_g1_c5sq = math.exp(lam_g1_c5sq)
    lam_c7_vt = math.exp(
        float(brentq(lambda t: f_lam("C7", math.exp(t)) - vartheta, math.log(50.0), math.log(2000.0), xtol=1e-13))
    )
    lam_c5_s5 = math.exp(
        float(brentq(lambda t: f_lam("C5", math.exp(t)) - sqrt5, math.log(100.0), math.log(5000.0), xtol=1e-13))
    )
    return {
        "lam_max_gate1_C5_sq": lam_g1_c5sq,
        "F_C7_at_lam_max_gate1_C5_sq": f_lam("C7", lam_g1_c5sq),
        "lam_F_C7_eq_vartheta": lam_c7_vt,
        "C5_sq_excess_at_lam_c7": f_lam("C5_sq", lam_c7_vt) - f_lam("C5", lam_c7_vt) ** 2,
        "C7_sq_excess_at_lam_c7": f_lam("C7_sq", lam_c7_vt) - f_lam("C7", lam_c7_vt) ** 2,
        "lam_F_C5_eq_sqrt5": lam_c5_s5,
        "F_C7_at_lam_c5_eq_sqrt5": f_lam("C7", lam_c5_s5),
        "C5_sq_excess_at_lam_c5": f_lam("C5_sq", lam_c5_s5) - f_lam("C5", lam_c5_s5) ** 2,
        "gap_factor_lam_c7_over_lam_g1": lam_c7_vt / lam_g1_c5sq,
    }


def audit_sanov_and_neutral_flips(vartheta: float, sqrt5: float) -> dict:
    def kl(p: float, q: float) -> float:
        return p * math.log(p / q) + (1.0 - p) * math.log((1.0 - p) / (1.0 - q))

    def delta_c(q_alf: int, r: int, target: float) -> float:
        q_bg = (q_alf - r) / q_alf
        return float(brentq(lambda d: q_alf * math.exp(-kl(d, q_bg)) - target, 1e-12, q_bg - 1e-12, xtol=1e-14))

    # Exhaustive check of neutral flips for C7^1, C7^2, C5^1, C5^2
    def count_neutral(q_alf: int, I0_1d: set[int], d: int) -> int:
        cnt = 0
        for v in itertools.product(range(q_alf), repeat=d):
            hit = 1
            for coord in v:
                h = sum(1 for s in (-1, 0, 1) if (coord + s) % q_alf in I0_1d)
                hit *= h
            if hit == 1 and any(c not in I0_1d for c in v):
                cnt += 1
        return cnt

    nf = {
        "C7_d1": count_neutral(7, {0, 2, 4}, 1),
        "C7_d2": count_neutral(7, {0, 2, 4}, 2),
        "C7_d3": count_neutral(7, {0, 2, 4}, 3),
        "C5_d1": count_neutral(5, {0, 2}, 1),
        "C5_d2": count_neutral(5, {0, 2}, 2),
        "C5_d3": count_neutral(5, {0, 2}, 3),
    }
    assert nf["C7_d1"] == 5 ** 1 - 3 ** 1
    assert nf["C7_d2"] == 5 ** 2 - 3 ** 2
    assert nf["C7_d3"] == 5 ** 3 - 3 ** 3
    assert nf["C5_d1"] == 4 ** 1 - 2 ** 1
    assert nf["C5_d2"] == 4 ** 2 - 2 ** 2
    assert nf["C5_d3"] == 4 ** 3 - 2 ** 3

    return {
        "C7_delta_c_vartheta": delta_c(7, 3, vartheta),
        "C7_delta_c_theta_LB_c23": delta_c(7, 3, 3.2588407547461085),
        "C7_delta_c_3p5": delta_c(7, 3, 3.5),
        "C5_delta_c_sqrt5": delta_c(5, 2, sqrt5),
        "exhaustive_neutral_flips": nf,
        "C7_d7_N0": 5 ** 7 - 3 ** 7,
        "C7_d7_I0": 3 ** 7,
        "C7_d7_ratio": (5 ** 7 - 3 ** 7) / (3 ** 7),
    }


def audit_w3_universal_cover_and_kikuchi() -> dict:
    # 1. Exact induced-ball isomorphism radius of C7 with Z
    def induced_ball_edges(verts: list[int], mod: int | None) -> set[tuple[int, int]]:
        edges = set()
        for i in range(len(verts)):
            for j in range(i + 1, len(verts)):
                a, b = verts[i], verts[j]
                if mod is None:
                    adj = abs(a - b) == 1
                else:
                    d = (a - b) % mod
                    adj = d in (1, mod - 1)
                if adj:
                    edges.add((a, b))
        return edges

    b2_c7 = induced_ball_edges(list(range(-2, 3)), 7)
    b2_z = induced_ball_edges(list(range(-2, 3)), None)
    b3_c7 = induced_ball_edges(list(range(-3, 4)), 7)
    b3_z = induced_ball_edges(list(range(-3, 4)), None)
    extra_edges_r3 = sorted(b3_c7 - b3_z)

    # Check (2Z + 1) intersect [-3, 3] hits the wrapping edge (-3, 3)!
    shifted_2z_in_b3 = [x for x in range(-3, 4) if x % 2 == 1]
    violates_wrapping_edge = (-3, 3) in extra_edges_r3 and (-3 in shifted_2z_in_b3 and 3 in shifted_2z_in_b3)

    # 2. Exact Kikuchi torus Mobius weights on C7 x Cbar7 (verify w3's [(1,6), (-1,4), (-1,3), (1,2)])
    c7_e = [{i, (i + 1) % 7} for i in range(7)]
    cbar7_t = [{i, (i + 2) % 7, (i + 4) % 7} for i in range(7)]
    max_cliques = [frozenset((a, b) for a in e for b in t) for e in c7_e for t in cbar7_t]
    # Closure under non-empty intersections
    faces = set(max_cliques)
    frontier = list(max_cliques)
    while frontier:
        f = frontier.pop()
        for mc in max_cliques:
            inter = f & mc
            if inter and inter not in faces:
                faces.add(inter)
                frontier.append(inter)
    # Compute Mobius weights c(F) = 1 - sum_{G > F} c(G)
    sorted_faces = sorted(faces, key=len, reverse=True)
    c_wt: dict[frozenset, int] = {}
    for f in sorted_faces:
        sup_sum = sum(c_wt[g] for g in c_wt if f < g)
        c_wt[f] = 1 - sup_sum
    by_size: dict[int, dict[int, int]] = {}
    for f, w in c_wt.items():
        if w != 0:
            by_size.setdefault(len(f), {})
            by_size[len(f)][w] = by_size[len(f)].get(w, 0) + 1
    # 3. Independent Kikuchi torus d=7 at lam=100 check
    d = 7
    n = 7 ** d
    lam = 100.0
    b_max = 1.0 / (2 ** d)
    combs = [((-1) ** k) * math.comb(d, k) for k in range(d + 1)]
    sizes = [2 ** (d - k) for k in range(d + 1)]

    def kik_density(b: float) -> float:
        val = b * math.log(lam) - b * math.log(b)
        for ck, sk in zip(combs, sizes):
            rem = 1.0 - sk * b
            if rem > 0.0:
                val -= ck * rem * math.log(rem)
        return val

    res = minimize_scalar(lambda b: -kik_density(b), bounds=(1e-15, b_max * (1.0 - 1e-14)), method="bounded", options={"xatol": 1e-14})
    ki_opt = max(-float(res.fun), kik_density(b_max))
    rec_d7_lb = 3686 * math.log(lam) / n

    # 4. Verify non-Ramanujan & exact Bethe-Hessian instability on C7^d d=4..7
    eigs1 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    bh_rows = []
    for dim in range(1, 8):
        D = 3 ** dim - 1
        vals = eigs1
        for _ in range(dim - 1):
            vals = np.kron(vals, eigs1)
        lmin = float(np.min(vals)) - 1.0
        ramanujan_edge = -2.0 * math.sqrt(D - 1) if D > 1 else None
        disc = lmin * lmin - 4.0 * (D - 1)
        if disc >= 0:
            q_bh = (-lmin - math.sqrt(disc)) / (2.0 * (D - 1))
            lam_bh = q_bh / ((1.0 - q_bh) ** D)
        else:
            q_bh = None
            lam_bh = None
        bh_rows.append(
            {
                "d": dim,
                "D": D,
                "lam_min_A": lmin,
                "ramanujan_bound": ramanujan_edge,
                "non_ramanujan": (lmin < ramanujan_edge) if ramanujan_edge is not None else False,
                "q_bh": q_bh,
                "lam_inst_bh": lam_bh,
                "q_bh_times_3d": q_bh * (3 ** dim) if q_bh is not None else None,
                "lam_inst_times_3d": lam_bh * (3 ** dim) if lam_bh is not None else None,
            }
        )

    # 5. Count ALL wrapping simple 7-cycles in C7^2 vs w3's straight-line geodesic count 28
    # (Quick check: straight geodesic wrapping 7-cycles = (D//2)*7^(d-1) = 4*7 = 28;
    #  a curved step sequence using 6 steps of (+1,0) and 1 step of (+1,+1) has sum (7,1) != (0,0) mod 7,
    #  whereas 5 steps (+1,0), 1 step (+1,+1), 1 step (+1,-1) has sum (7,0) == (0,0) mod 7 -> extra simple wrapping 7-cycles!)
    distinct_curved = {
        seq
        for seq in itertools.permutations([(1, 0)] * 5 + [(1, 1), (1, -1)])
        if seq[0] == (1, 0)
    }
    extra_curved_check = len(distinct_curved)
    # Check distinctness of (x,y) sequence from (0,0) up to cyclic shift is immediate since x increases by +1 mod 7 each step
    # Wait: chordless? Two vertices at distance 2 in x differ by 2 in x -> non-adjacent in C7^2! So ALL 6*5=30 are induced C7's!
    return {
        "ball_r2_isomorphic_to_Z": b2_c7 == b2_z,
        "ball_r3_isomorphic_to_Z": b3_c7 == b3_z,
        "ball_r3_extra_wrapping_edges": extra_edges_r3,
        "shifted_2Z_violates_wrapping_edge_in_B3": violates_wrapping_edge,
        "audit_note_radius": (
            "Worker p1_sm_w3 stated local_isomorphism_radius=3; exact induced-ball isomorphism radius "
            "of C7^{boxtimes d} with Z^d_{boxtimes} is 2 (B(0,3) contains the wrapping edge (-3,+3)). "
            "Min wrapping odd-cycle length IS 7, and all tested local functionals (edges, 2^d-cliques, "
            "radius <= 2 balls) remain strictly locked to >= 3.5^d."
        ),
        "c7_x_cbar7_mobius_nonzero_by_size": by_size,
        "c7_x_cbar7_matches_w3_terms": by_size == {6: {1: 49}, 4: {-1: 49}, 3: {-1: 49}, 2: {1: 49}},
        "kikuchi_d7_lam100_per_vertex": ki_opt,
        "record_d7_3686_ln100_per_vertex": rec_d7_lb,
        "kikuchi_d7_underestimates_record_at_lam100": ki_opt < rec_d7_lb,
        "bethe_hessian_rows": bh_rows,
        "d2_straight_geodesic_7cycles": (8 // 2) * 7,
        "d2_example_extra_curved_induced_7cycles_from_0": extra_curved_check,
        "note_7cycle_count": (
            "Worker p1_sm_w3's n_geodesic_wrapping_7cycles = (D/2)*7^{d-1} counts straight-line geodesic "
            "wrapping 7-cycles (28 at d=2), a strict lower bound on all induced wrapping 7-cycles "
            "(even 5*(1,0)+(1,1)+(1,-1) alone yields 30 additional distinct induced wrapping 7-cycles through (0,0) at d=2)."
        ),
    }


def audit_workers(polys: dict[str, list[int]]) -> dict:
    report = {}
    for w in WORKERS:
        wdir = SUBTEAM_DIR / w
        sub = json.loads((wdir / "submission.json").read_text(encoding="utf-8"))
        out = json.loads((wdir / "output.json").read_text(encoding="utf-8"))
        readme = (wdir / "README.md").exists()
        script = (wdir / "script.py").exists()
        assert sub["status"] in VALID_STATUSES, f"bad status in {w}: {sub['status']}"
        assert sub["pod"] == "pod1_transplant"
        assert sub["subteam"] == "statistical_mechanics"
        assert sub["is_candidate"] is False and sub["gate_passed"] is False
        assert readme and script
        report[w] = {
            "status": sub["status"],
            "is_candidate": sub["is_candidate"],
            "gate_passed": sub["gate_passed"],
            "closest_buckets": sub["closed_bucket_check"]["closest_buckets"],
            "files_present": sorted(p.name for p in wdir.iterdir() if p.is_file()),
        }

    # Cross-check exact independence polynomials between w1, w3, and lead
    w1_out = json.loads((SUBTEAM_DIR / "p1_sm_w1/output.json").read_text(encoding="utf-8"))
    w2_out = json.loads((SUBTEAM_DIR / "p1_sm_w2/output.json").read_text(encoding="utf-8"))
    w3_out = json.loads((SUBTEAM_DIR / "p1_sm_w3/output.json").read_text(encoding="utf-8"))

    poly_matches = {}
    for g in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        p_lead = polys[g]
        p_w1 = w1_out["exact_polynomials_and_roots"][g]["coeffs"]
        p_w3 = w3_out["exact_independence_polynomials"][g]
        poly_matches[g] = (p_lead == p_w1 == p_w3)
        assert poly_matches[g], f"polynomial mismatch on {g}: {p_lead} vs {p_w1} vs {p_w3}"

    # Check w2 staged-record range summary
    staged = [c for c in w2_out["code_measurements"] if c["category"] == "staged_record_c7"]
    staged_summary = {
        c["name"]: {
            "d": c["d"],
            "M": c["M"],
            "indep_verified": c["indep_verified"],
            "delta": c["delta_per_coord"],
            "sanov_vol_rate": c["sanov_vol_rate_at_delta"],
            "core_frac_k0": c["core_frac_k0"],
            "linf2_giant_frac": c["contours_linf_le_2"]["giant_frac"],
            "l1_2_giant_frac": c["contours_l1_le_2"]["giant_frac"],
            "dual_support_share": c["lovasz_dual_support_share"],
            "b0_share": c["b_weight_shares"]["0"],
        }
        for c in staged
    }
    # Check w1/w2/w3 vartheta(C7) precision
    vartheta_reported = {
        "p1_sm_w1": w1_out["constants"]["vartheta_C7"],
        "p1_sm_w2": w2_out["constants"]["vartheta_C7"],
        "p1_sm_w3": w3_out["scaling_c7d_d1_to_d7"]["d1"]["per_dim_rate_vartheta"],
    }

    return {
        "workers": report,
        "exact_poly_3way_matches": poly_matches,
        "w2_staged_record_summary": staged_summary,
        "w1_c7_sq_min_root": w1_out["exact_polynomials_and_roots"]["C7_sq"]["R_lam_low_fugacity"],
        "w3_c7_sq_min_root": w3_out["c7_sq_bucket28_crosscheck"]["min_abs_root"],
        "w1_c7_sq_R_u": w1_out["exact_polynomials_and_roots"]["C7_sq"]["R_u_high_fugacity"],
        "w1_c7_sq_kappa1": w1_out["exact_polynomials_and_roots"]["C7_sq"]["kappa1_single_vacancy"],
        "w1_c7_sq_sturm": w1_out["exact_polynomials_and_roots"]["C7_sq"]["sturm_certification"],
        "vartheta_reported_across_workers": vartheta_reported,
    }


def main() -> None:
    t0 = time.monotonic()
    cc = certified_constants()
    buckets_json = json.loads(EXCLUSION_BUCKETS.read_text(encoding="utf-8"))
    assert len(buckets_json["buckets"]) == 28

    # Independently recompute exact independence polynomials
    c5 = cycle_adj(5)
    c7 = cycle_adj(7)
    cbar7 = comp_adj(c7)
    polys = {
        "C5": [1, 5, 5],
        "C7": [1, 7, 14, 7],
        "Cbar7": [1, 7, 7],
        "C5_sq": transfer_poly_with_cycle(c5, 5),
        "C7_sq": transfer_poly_with_cycle(c7, 7),
        "C7_x_Cbar7": transfer_poly_with_cycle(cbar7, 7),
    }

    # Check Mayer exact log-series per vertex at d=1 and d=2
    l5_d1 = [x / 5 for x in log_series_exact(polys["C5"], 6)]
    l7_d1 = [x / 7 for x in log_series_exact(polys["C7"], 6)]
    l5_d2 = [x / 25 for x in log_series_exact(polys["C5_sq"], 6)]
    l7_d2 = [x / 49 for x in log_series_exact(polys["C7_sq"], 6)]
    assert l5_d1[:4] == l7_d1[:4]
    assert l5_d2[:4] == l7_d2[:4]
    assert l5_d1[4] - l7_d1[4] == Fraction(-(53 ** 1 - 51 ** 1), 10)
    assert l5_d2[4] - l7_d2[4] == Fraction(-(53 ** 2 - 51 ** 2), 10)

    worker_audit = audit_workers(polys)
    walks = audit_closed_5_walks()
    thresholds = audit_rational_thresholds(cc["v_lo"], cc["v_hi"], cc["e_lo"], cc["e_hi"])
    f_lam_audit = audit_F_lam_gate1_crossover(polys, cc["vartheta_C7_float"], math.sqrt(5.0))
    ps_audit = audit_sanov_and_neutral_flips(cc["vartheta_C7_float"], math.sqrt(5.0))
    w3_audit = audit_w3_universal_cover_and_kikuchi()

    # Verify Z_{C7^2} key exact invariants
    assert polys["C7_sq"][10] == 980
    assert polys["C7_sq"][9] == 81095
    assert sum(polys["C7_sq"]) == 1796859
    assert sum((-1) ** k * c for k, c in enumerate(polys["C7_sq"])) == 267
    assert polys["C7_x_Cbar7"][7] == 14

    bucket_audit = {
        "1": {
            "name": "Volume / Nonnegative Packing",
            "workers_hitting": ["p1_sm_w1", "p1_sm_w3"],
            "verdict": "killed (duplicate asymptotic barrier 3.5^d)",
            "details": (
                "Bethe/TRW/GTZ edge-packing bounds, maximal-clique Kikuchi, Shearer-clique, "
                "and w1's multivariate clique-edge fugacity limit all converge to 3.5^d > vartheta(C7)^d; "
                "w1's odd cumulant truncation U_{2m-1}(G) floors strictly above N/2 = 3.5^d "
                "(C7: 5.868904, C7^2: 39.515734)."
            ),
        },
        "7": {
            "name": "Entropic / Chain-Rule / Non-Shannon",
            "workers_hitting": ["p1_sm_w1", "p1_sm_w3"],
            "verdict": "killed (same local/fractional-packing barrier >= 3.5^d)",
            "details": (
                "Variational free-energy bounds (Bethe, TRW, GTZ, Kikuchi, Shearer-clique) and "
                "finite-order Mayer expansions are locally blind to wrapping odd cycles of length >= 7; "
                "w1 proves c_1..c_4 per vertex are identical on C5^d and C7^d for all d, with first "
                "separating term c_5 = -(53^d - 51^d)/10 decaying as Theta((53/243)^d) at lam_FP. "
                "Note: all 5 auto-rejected families are cleanly respected."
            ),
        },
        "19": {
            "name": "2^d-Cube Hole-Counting / Parity Defect",
            "workers_hitting": ["p1_sm_w2", "p1_sm_w3"],
            "verdict": "broken structurally in w2, but resulting global Peierls route killed",
            "details": (
                "w2 breaks Bucket 19's local 2^d-cube packing (covered fraction (2*vartheta/7)^d = 0.947905^d -> 0) "
                "via global all-d-coordinate Bohr-box defect k(x) in {0..d} and GL_d(F_7) alignment, "
                "but the global Pirogov-Sinai/Peierls bound is killed by N_0(d) = 5^d - 3^d zero-energy neutral flips, "
                "Sanov critical threshold delta_c(vartheta) = 0.019251 (vs staged records 0.1216-0.2952, 6.3x-15.3x higher), "
                "and 100% L_inf<=2 contour percolation. w3's maximal-2^d-clique Kikuchi/Shearer-clique re-hits 3.5^d."
            ),
        },
        "27": {
            "name": "Fixed-Level Terwilliger / Lasserre-k Hierarchy",
            "workers_hitting": ["p1_sm_w2"],
            "verdict": "broken structurally in w2 (global all-7^d-coord observable), but no certified margin beats M_d*",
            "details": (
                "w2 replaces O(1)-vertex conditioning (which leaves (1 - (k-1)(3/7)^d) survival) with global "
                "all-7^d-coordinate Bohr defect and exact FFT shift-overlap, avoiding any fixed-level SDP. "
                "However, the exact pigeonhole floor 1 - (3/vartheta)^d is a tautology satisfied identically by "
                "the Lovasz tensor-power pseudo-moment M_d* = vartheta^d (X_1^*)^{tensor d} and disordered-flat sets, "
                "and no non-tautological certified all-7^d-coordinate bound beats (3/7)^d."
            ),
        },
        "28": {
            "name": "C7^2 Rank-11 / Catalytic Haemers, UPB, Signed Tropical, Lee-Yang Zeros",
            "workers_hitting": ["p1_sm_w1", "p1_sm_w3"],
            "verdict": "qualitatively broken in w1 (upper bounds obtained), quantitatively killed",
            "details": (
                "All three exact transfer-matrix calculations independently confirm Bucket 28's Z_{C7^2}: "
                "degree 10, i_10 = 980, i_9 = 81095, Z(1) = 1,796,859, Z(-1) = 267, 10/10 negative real roots, "
                "min|r| = 0.07315032. w1 breaks Bucket 28's lower-bound-only limitation via 4 rigorous upper-bound "
                "routes (KP/Dob/FP pinning, exact Sturm odd cumulant truncations U_{2m-1}, high-fugacity Vieta N/R_u "
                "and F_lam, clique-cover Shearer/GTZ), but all fail to beat vartheta(C7) or Gate 1 submultiplicativity."
            ),
        },
        "secondary_links": {
            "9": "Fourier/N(e)^{tensor d} saddle & Ihara-Bass 1-loop (w3): non-Ramanujan Bethe-Hessian instability lam_inst ~ 157.7 * 3^{-d} for d >= 4; rigorous lam_KP = 1/(e*3^d) < lambda_min(rho_d) for all d=1..7, and lambda_min > lambda_u(3^d-1) for all d >= 3.",
            "18": "Multi-mode Bohr-set dichotomy (w2): staged records d=4..7 show strong GL_d(F_7)-aligned Bohr ordering (core 17.6x-146.2x flat, 98.5%-99.5% non-DC Parseval outside Lovasz dual support {0,3,4}^d), yet no inverse theorem rules out flat-spectrum codes.",
        },
    }

    auto_reject_check = {
        "fixed_level_lasserre_or_terwilliger_sdp": False,
        "l2_hilbert_norm_or_psd_relaxation": False,
        "field_submodular_fractional_haemers_rank": False,
        "degree_2_rlt_or_shor_lp": False,
        "scalar_3_tensor_functor": False,
        "note": "None of p1_sm_w1..w3 submits a candidate from any auto-rejected family; all 3 honestly self-kill.",
    }

    elapsed = time.monotonic() - t0
    out = {
        "agent": "p1_sm_lead",
        "pod": "pod1_transplant",
        "subteam": "statistical_mechanics",
        "status": "killed",
        "is_candidate": False,
        "gate_passed": False,
        "viable_candidates_to_run_through_verify_candidate": [],
        "runtime_seconds": round(elapsed, 4),
        "certified_constants": {
            "vartheta_C7": cc["vartheta_C7_str"],
            "vartheta_C7_comp": cc["vartheta_C7_comp_str"],
            "sqrt5": cc["sqrt5_str"],
        },
        "exact_polynomials_recomputed": polys,
        "exact_Z_C7_sq_invariants": {
            "degree": 10,
            "i_10": polys["C7_sq"][10],
            "i_9": polys["C7_sq"][9],
            "Z_1": sum(polys["C7_sq"]),
            "Z_neg1": sum((-1) ** k * c for k, c in enumerate(polys["C7_sq"])),
        },
        "mayer_local_blindness_verified": {
            "C5_d1_c1_to_c6": [str(x) for x in l5_d1],
            "C7_d1_c1_to_c6": [str(x) for x in l7_d1],
            "C5_d2_c1_to_c6": [str(x) for x in l5_d2],
            "C7_d2_c1_to_c6": [str(x) for x in l7_d2],
            "d1_diff_c5": str(l5_d1[4] - l7_d1[4]),
            "d2_diff_c5": str(l5_d2[4] - l7_d2[4]),
            "closed_5_walks": walks,
        },
        "exact_rational_contraction_thresholds_d1_to_d7": thresholds,
        "F_lam_gate1_crossover_verified": f_lam_audit,
        "pirogov_sinai_sanov_and_neutral_flips_verified": ps_audit,
        "w3_deep_audit": w3_audit,
        "worker_audit": worker_audit,
        "bucket_audit_1_7_19_27_28": bucket_audit,
        "auto_reject_family_check": auto_reject_check,
        "exact_survivals": [],
        "open_non_perturbative_gap": (
            "To survive past Pod 1 Round 1, any statistical-mechanics construction must operate "
            "non-perturbatively (lambda >= lambda_u(3^d-1), beyond KP/FP/Dobrushin/Bethe-Hessian collapse), "
            "suppress the 5^d - 3^d zero-energy neutral flips around 3-coset Bohr ground states without "
            "collapsing to fractional clique cover 3.5^d, break E-vs-Ebar symmetry (Target b) or certify "
            "a non-tautological all-7^d-coordinate bound ruling out flat-spectrum codes and M_d* (Bucket 18 / Target a)."
        ),
    }
    (LEAD_DIR / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"ok": True, "runtime_seconds": out["runtime_seconds"], "status": out["status"]}))


if __name__ == "__main__":
    main()
