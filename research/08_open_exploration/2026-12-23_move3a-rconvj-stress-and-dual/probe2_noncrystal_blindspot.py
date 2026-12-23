#!/usr/bin/env python3
"""Move 3a Probe 2: Non-crystal extreme points of P_1..P_3 & multi-coset blind-spot mixtures in P_6, P_12.

Tests R_phi, R_conv, R_conv_J, R_lin^{(2 ln 2)}, R_2, R_J, and H - L on:
  1. Saved R_n maximizers from u1-renyi2-stability (n = 1, 2, 3).
  2. Adversarial LP extreme points of P_2 (200 points) and P_3 (150 points), incl.
     blind-spot objectives biasing +1 over -1 on the final coordinate.
  3. Direct projected gradient / Frank-Wolfe minimization of R_lin, R_conv_J, R_phi
     over P_2 (49 vars) and P_3 (343 vars).
  4. Exact multi-coset non-crystal mixtures p_w(x) = w(K x mod 7) / |K^perp| in P_3, P_6, P_12:
     - First verified to < 1e-12 against full 343-vector brute evaluation on n=3.
     - 2-coset mixtures across e_i, e_i +- e_j, and random shifts s* (lambda sweep).
     - Multi-coset geometric drift chains (3..7 cosets along 0, s*, 2s*, ...).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[2]

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VARTHETA = 7.0 / (1.0 + 2.0 * U1)
LN_INV_U1 = math.log(1.0 / U1)
LN2 = math.log(2.0)
LN3 = math.log(3.0)
SLOPE_RIGHT = 2.0 * LN2
SLOPE_LEFT = 6.0 * math.log(1.5)
RHO_CRIT = LN_INV_U1 / SLOPE_RIGHT


def phi3_scalar(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    if c >= 0.5:
        p = 0.5 * (1.0 + math.sqrt(max(0.0, 2.0 * c - 1.0)))
        return 0.0 if (p <= 0.0 or p >= 1.0) else -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))
    a = (2.0 + math.sqrt(max(0.0, 6.0 * c - 2.0))) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    s = 0.0
    if a > 0.0:
        s -= 2.0 * a * math.log(a)
    if b > 0.0:
        s -= b * math.log(b)
    return s


def phi3_conv_scalar(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    r = SLOPE_RIGHT * (1.0 - c)
    l = LN3 - SLOPE_LEFT * (c - 1.0 / 3.0)
    return r if r >= l else l


def build_W1() -> np.ndarray:
    W = np.eye(7, dtype=np.float64)
    for i in range(7):
        W[i, (i + 1) % 7] = U1
        W[i, (i - 1) % 7] = U1
    return W


def build_Wn(n: int) -> np.ndarray:
    W1 = build_W1()
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def build_Pn_eq(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Exact real linear equality system A_eq p = b_eq defining P_n = Delta cap ker(A_n)."""
    N = 7 ** n
    elems = list(itertools.product(range(7), repeat=n))
    rows = [np.ones(N, dtype=np.float64)]
    rhs = [1.0]
    seen = set()
    for xi in itertools.product((0, 1, 2, 5, 6), repeat=n):
        if not any(xi):
            continue
        neg = tuple((-c) % 7 for c in xi)
        canon = min(xi, neg)
        if canon in seen:
            continue
        seen.add(canon)
        angles = np.array([2.0 * math.pi * sum(xi[j] * e[j] for j in range(n)) / 7.0 for e in elems])
        rows.append(np.cos(angles))
        rhs.append(0.0)
        rows.append(np.sin(angles))
        rhs.append(0.0)
    return np.vstack(rows), np.array(rhs, dtype=np.float64)


def eval_full_pn(p: np.ndarray, n: int, order: list[int], need_all: bool = True) -> dict:
    """Exact brute evaluation of H-L, R_phi, R_conv, R_conv_J, R_lin, R_2, R_J, S, chi on full Z_7^n (n <= 3)."""
    p_clean = np.maximum(0.0, p)
    p_clean = p_clean / p_clean.sum()
    N = 7 ** n
    # Build coordinates (N, n)
    coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
    # Enumerate nonzero active pairs (x, x + d) with d in {-1, 0, 1}^n
    act = np.nonzero(p_clean > 1e-15)[0]
    m = len(act)
    # Compute pair weights directly via shift d in {-1, 0, 1}^n (3^n <= 27!)
    q_x_list = []
    q_d_list = []
    q_w_list = []
    for d in itertools.product((-1, 0, 1), repeat=n):
        dv = np.array(d, dtype=np.int64)
        wt = int(np.count_nonzero(dv))
        u_wt = U1 ** wt
        # Map x -> (x + d) mod 7
        y_coords = (coords[act] + dv) % 7
        # Convert base-7 index
        y_idx = np.zeros(m, dtype=np.int64)
        for j in range(n):
            y_idx = y_idx * 7 + y_coords[:, j]
        pw = p_clean[act] * p_clean[y_idx] * u_wt
        nz = pw > 1e-30
        if np.any(nz):
            q_x_list.append(coords[act][nz])
            q_d_list.append(np.tile(dv, (int(np.sum(nz)), 1)))
            q_w_list.append(pw[nz])
    qx = np.vstack(q_x_list)
    qd = np.vstack(q_d_list)
    qw = np.concatenate(q_w_list)
    Z = float(qw.sum())
    exp_Z = VARTHETA ** (-n)
    assert abs(Z - exp_Z) < 1e-8, f"Full P_{n} energy mismatch: {Z} vs {exp_Z}"
    qw = qw / Z

    mean_a = float(np.dot(qw, np.count_nonzero(qd, axis=1)))
    t_tot = mean_a * LN_INV_U1

    sum_one_minus_ec = 0.0
    sum_conv_j = 0.0
    sum_conv = 0.0
    sum_phi = 0.0
    sum_r2 = 0.0
    sum_rj = 0.0
    sum_h = 0.0
    sum_s = 0.0
    sum_chi = 0.0

    for t in range(n):
        ci_coord = order[t]
        pref_cols = [order[k] for k in range(t)]
        # Group by (qx, qd_{pref})
        # Encode group key as integer: base-7 qx * 3^t + base-3 (qd_pref + 1)
        gkey = np.zeros(len(qw), dtype=np.int64)
        for j in range(n):
            gkey = gkey * 7 + qx[:, j]
        for pc in pref_cols:
            gkey = gkey * 3 + (qd[:, pc] + 1)
        sym = qd[:, ci_coord] + 1  # in {0, 1, 2}
        full_key = gkey * 3 + sym
        uk, inv = np.unique(full_key, return_inverse=True)
        km = np.bincount(inv, weights=qw)
        pg = uk // 3
        up, pinv = np.unique(pg, return_inverse=True)
        gm = np.bincount(pinv, weights=km)
        ps = km / gm[pinv]
        c_i = np.bincount(pinv, weights=ps * ps)
        e_ci = float(np.dot(gm, c_i))

        sum_one_minus_ec += 1.0 - e_ci
        sum_conv_j += phi3_conv_scalar(e_ci)

        if need_all:
            nz = ps > 0.0
            sum_h += float(np.dot(gm[pinv][nz], -ps[nz] * np.log(ps[nz])))
            sum_conv += float(np.dot(gm, np.maximum(SLOPE_RIGHT * (1.0 - c_i), LN3 - SLOPE_LEFT * (c_i - 1.0 / 3.0))))
            sum_r2 += float(np.dot(gm, -np.log(c_i)))
            sum_rj += -math.log(e_ci)
            # phi3
            phi_v = np.array([phi3_scalar(float(c)) for c in c_i])
            sum_phi += float(np.dot(gm, phi_v))
            # S & chi
            syms_u = uk % 3
            p3 = np.zeros((len(up), 3), dtype=np.float64)
            p3[pinv, syms_u] = ps
            alpha = p3[:, 0] + p3[:, 2]
            hb = np.zeros_like(alpha)
            ma = (alpha > 0.0) & (alpha < 1.0)
            am = alpha[ma]
            hb[ma] = -(am * np.log(am) + (1.0 - am) * np.log(1.0 - am))
            sum_s += float(np.dot(gm, hb - alpha * LN_INV_U1))
            mp = alpha > 0.0
            rp = p3[mp, 2] / alpha[mp]
            hc = np.zeros_like(rp)
            mr = (rp > 0.0) & (rp < 1.0)
            rm = rp[mr]
            hc[mr] = -(rm * np.log(rm) + (1.0 - rm) * np.log(1.0 - rm))
            sum_chi += float(np.dot(gm[mp], alpha[mp] * hc))

    out = {
        "E_a": mean_a,
        "R_lin": SLOPE_RIGHT * sum_one_minus_ec - t_tot,
        "R_conv_J": sum_conv_j - t_tot,
        "rho": sum_one_minus_ec / mean_a if mean_a > 0 else float("inf"),
    }
    if need_all:
        out.update({
            "H_minus_L": sum_h - t_tot,
            "R_phi": sum_phi - t_tot,
            "R_conv": sum_conv - t_tot,
            "R_2": sum_r2 - t_tot,
            "R_J": sum_rj - t_tot,
            "sum_S": sum_s,
            "sum_chi": sum_chi,
        })
    return out


def eval_pn_all_orders(p: np.ndarray, n: int) -> dict:
    """Evaluate all n! orders on P_n (n <= 3), return worst R_lin, R_conv_J, R_phi."""
    orders = [list(o) for o in itertools.permutations(range(n))]
    best_lin = None
    best_cj = None
    best_phi = None
    for ord_ in orders:
        r = eval_full_pn(p, n, ord_, need_all=True)
        if best_lin is None or r["R_lin"] < best_lin["R_lin"]:
            best_lin = {"order": ord_, **r}
        if best_cj is None or r["R_conv_J"] < best_cj["R_conv_J"]:
            best_cj = {"order": ord_, **r}
        if best_phi is None or r["R_phi"] < best_phi["R_phi"]:
            best_phi = {"order": ord_, **r}
    return {"min_R_lin": best_lin, "min_R_conv_J": best_cj, "min_R_phi": best_phi}


# ---------------------------------------------------------------------------
# Part 2: Exact multi-coset mixtures p_w(x) = w(K x mod 7) / |K^perp| in P_n
# ---------------------------------------------------------------------------
class CosetMixtureEngine:
    """Exact reduced evaluator for non-crystal coset mixtures on hitting crystal K."""

    def __init__(self, K: np.ndarray) -> None:
        self.K = (K % 7).astype(np.int64)
        self.r, self.n = self.K.shape
        n1 = self.n // 2
        n2 = self.n - n1
        K1 = self.K[:, :n1]
        K2 = self.K[:, n1:]
        left: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
        for d1 in itertools.product((-1, 0, 1), repeat=n1):
            dv = np.array(d1, dtype=np.int64)
            left[tuple(int(v) % 7 for v in (K1 @ dv))].append(d1)
        right: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
        for d2 in itertools.product((-1, 0, 1), repeat=n2):
            dv = np.array(d2, dtype=np.int64)
            right[tuple(int(v) % 7 for v in (K2 @ dv))].append(d2)
        self.left = {s: np.array(v, dtype=np.int8) for s, v in left.items()}
        self.right = [(s, np.array(v, dtype=np.int8)) for s, v in right.items()]
        self.delta_cache: dict[tuple[int, ...], tuple[np.ndarray, np.ndarray]] = {}
        self.expected_Z = (7.0 ** (self.n - self.r)) / (VARTHETA ** self.n)

    def get_delta_d(self, delta: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
        """Return all d in {-1, 0, 1}^n with K d == delta mod 7, and their weights u_1^{||d||_0}."""
        hit = self.delta_cache.get(delta)
        if hit is not None:
            return hit
        chunks = []
        for s2, d2_arr in self.right:
            need = tuple((delta[j] - s2[j]) % 7 for j in range(self.r))
            d1_arr = self.left.get(need)
            if d1_arr is not None:
                m1, m2 = d1_arr.shape[0], d2_arr.shape[0]
                chunks.append(np.hstack([np.repeat(d1_arr, m2, axis=0), np.tile(d2_arr, (m1, 1))]))
        if chunks:
            pts = np.vstack(chunks)
            wt = np.count_nonzero(pts, axis=1)
            ws = np.power(U1, wt.astype(np.float64))
        else:
            pts = np.zeros((0, self.n), dtype=np.int8)
            ws = np.zeros(0, dtype=np.float64)
        self.delta_cache[delta] = (pts, ws)
        return pts, ws

    def evaluate_mixture(self, w_dict: dict[tuple[int, ...], float], order: list[int], need_all: bool = True) -> dict:
        """Exact evaluation of p_w(x) = w(K x mod 7) / |K^perp| for sparse coset law w."""
        # Normalize w
        tot_w = sum(w_dict.values())
        w_norm = {s: float(v) / tot_w for s, v in w_dict.items() if v > 0.0}
        cosets = list(w_norm.keys())
        coset_id = {s: i for i, s in enumerate(cosets)}

        # Build exact (s_id, d, prob) transition table
        s_chunks = []
        d_chunks = []
        p_chunks = []
        for s_idx, s in enumerate(cosets):
            ws_val = w_norm[s]
            z_s = 0.0
            for s2 in cosets:
                delta = tuple((s2[j] - s[j]) % 7 for j in range(self.r))
                pts, uw = self.get_delta_d(delta)
                if len(pts) == 0:
                    continue
                ws2 = w_norm[s2]
                z_s += ws2 * float(uw.sum())
                s_chunks.append(np.full(len(pts), s_idx, dtype=np.int64))
                d_chunks.append(pts)
                p_chunks.append(ws_val * ws2 * uw / self.expected_Z)
            assert abs(z_s - self.expected_Z) < 1e-9 * max(1.0, self.expected_Z), (
                f"Coset Z_s mismatch at s={s}: {z_s} vs {self.expected_Z}"
            )
        qs = np.concatenate(s_chunks)
        qd = np.vstack(d_chunks)
        qp = np.concatenate(p_chunks)
        qp = qp / qp.sum()

        n = self.n
        mean_a = float(np.dot(qp, np.count_nonzero(qd, axis=1)))
        t_tot = mean_a * LN_INV_U1

        sum_one_minus_ec = 0.0
        sum_conv_j = 0.0
        sum_conv = 0.0
        sum_phi = 0.0
        sum_r2 = 0.0
        sum_rj = 0.0
        sum_h = 0.0
        sum_s = 0.0
        sum_chi = 0.0

        # Group initially by coset id s
        group_ids = qs
        shifted = qd[:, order].astype(np.int64) + 1
        for t in range(n):
            sym = shifted[:, t]
            full_key = group_ids * 3 + sym
            uk, inv = np.unique(full_key, return_inverse=True)
            km = np.bincount(inv, weights=qp)
            pg = uk // 3
            up, pinv = np.unique(pg, return_inverse=True)
            gm = np.bincount(pinv, weights=km)
            ps = km / gm[pinv]
            c_i = np.bincount(pinv, weights=ps * ps)
            e_ci = float(np.dot(gm, c_i))

            sum_one_minus_ec += 1.0 - e_ci
            sum_conv_j += phi3_conv_scalar(e_ci)

            if need_all:
                nz = ps > 0.0
                sum_h += float(np.dot(gm[pinv][nz], -ps[nz] * np.log(ps[nz])))
                sum_conv += float(np.dot(gm, np.maximum(SLOPE_RIGHT * (1.0 - c_i), LN3 - SLOPE_LEFT * (c_i - 1.0 / 3.0))))
                sum_r2 += float(np.dot(gm, -np.log(c_i)))
                sum_rj += -math.log(e_ci)
                phi_row = np.empty_like(c_i)
                hi = c_i >= 0.5
                if np.any(hi):
                    p_hi = 0.5 * (1.0 + np.sqrt(np.maximum(0.0, 2.0 * c_i[hi] - 1.0)))
                    hp = np.zeros_like(p_hi)
                    m1 = (p_hi > 0.0) & (p_hi < 1.0)
                    pm = p_hi[m1]
                    hp[m1] = -(pm * np.log(pm) + (1.0 - pm) * np.log(1.0 - pm))
                    phi_row[hi] = hp
                lo = ~hi
                if np.any(lo):
                    a_lo = (2.0 + np.sqrt(np.maximum(0.0, 6.0 * c_i[lo] - 2.0))) / 6.0
                    b_lo = np.maximum(0.0, 1.0 - 2.0 * a_lo)
                    hl = np.zeros_like(a_lo)
                    ma = a_lo > 0.0
                    hl[ma] -= 2.0 * a_lo[ma] * np.log(a_lo[ma])
                    mb = b_lo > 0.0
                    hl[mb] -= b_lo[mb] * np.log(b_lo[mb])
                    phi_row[lo] = hl
                sum_phi += float(np.dot(gm, phi_row))

                syms_u = uk % 3
                p3 = np.zeros((len(up), 3), dtype=np.float64)
                p3[pinv, syms_u] = ps
                alpha = p3[:, 0] + p3[:, 2]
                hb = np.zeros_like(alpha)
                ma = (alpha > 0.0) & (alpha < 1.0)
                am = alpha[ma]
                hb[ma] = -(am * np.log(am) + (1.0 - am) * np.log(1.0 - am))
                sum_s += float(np.dot(gm, hb - alpha * LN_INV_U1))
                mp = alpha > 0.0
                rp = p3[mp, 2] / alpha[mp]
                hc = np.zeros_like(rp)
                mr = (rp > 0.0) & (rp < 1.0)
                rm = rp[mr]
                hc[mr] = -(rm * np.log(rm) + (1.0 - rm) * np.log(1.0 - rm))
                sum_chi += float(np.dot(gm[mp], alpha[mp] * hc))

            if t < n - 1:
                group_ids = inv

        out = {
            "n_transitions": int(len(qp)),
            "E_a": mean_a,
            "R_lin": SLOPE_RIGHT * sum_one_minus_ec - t_tot,
            "R_conv_J": sum_conv_j - t_tot,
            "rho": sum_one_minus_ec / mean_a if mean_a > 0 else float("inf"),
        }
        if need_all:
            out.update({
                "H_minus_L": sum_h - t_tot,
                "R_phi": sum_phi - t_tot,
                "R_conv": sum_conv - t_tot,
                "R_2": sum_r2 - t_tot,
                "R_J": sum_rj - t_tot,
                "sum_S": sum_s,
                "sum_chi": sum_chi,
            })
        return out


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026122302)
    report: dict = {"schema": "move3a_probe2_noncrystal_blindspot/1"}

    # ------------------------------------------------------------------
    # Part 1: Saved R_n maximizers & Adversarial LP extreme points P_1..P_3
    # ------------------------------------------------------------------
    print("=== Part 1: Non-crystal Extreme Points of P_1, P_2, P_3 ===", flush=True)
    saved_path = REPO_ROOT / "research/08_open_exploration/2026-12-18_u1-renyi2-stability/checks/renyi_floor_results.json"
    saved = json.loads(saved_path.read_text(encoding="utf-8"))
    saved_eval = {}
    for n_str in ("1", "2", "3"):
        n = int(n_str)
        entry = saved["results"][n_str]
        p = np.array(entry.get("p") or entry.get("best_p") or [], dtype=np.float64)
        if p.size == 7 ** n:
            W = build_Wn(n)
            err = float(np.max(np.abs(W @ p - VARTHETA ** (-n))))
            res = eval_pn_all_orders(p, n)
            saved_eval[n_str] = {"energy_err": err, **res}
            print(
                f"  [saved P_{n}] err={err:.2e} min_R_lin={res['min_R_lin']['R_lin']:+.6f} "
                f"min_R_conv_J={res['min_R_conv_J']['R_conv_J']:+.6f} min_R_phi={res['min_R_phi']['R_phi']:+.6f}",
                flush=True,
            )
    report["saved_renyi_maximizers"] = saved_eval

    lp_results = {}
    for n, n_samp in [(2, 200), (3, 150)]:
        ts = time.perf_counter()
        N = 7 ** n
        A_eq, b_eq = build_Pn_eq(n)
        # Drop linearly dependent rows via QR/SVD? HiGHS handles full rank cleanly; check rank via SVD once
        u_s, sv, vt = np.linalg.svd(A_eq, full_matrices=False)
        # Or just keep independent rows by pivoted check: actually cos/sin of distinct canonical xi != 0 are orthogonal!
        # Verify row rank == A_eq.shape[0]
        rank = int(np.sum(sv > 1e-10))
        assert rank == A_eq.shape[0], f"Rank mismatch {rank} vs {A_eq.shape[0]}"
        W = build_Wn(n)
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)

        mins = {"R_lin": None, "R_conv_J": None, "R_conv": None, "R_phi": None, "R_2": None, "R_J": None}
        for s_idx in range(n_samp):
            if s_idx < n_samp // 3:
                c_obj = rng.standard_normal(N)
            elif s_idx < 2 * n_samp // 3:
                # Sparse localized objective (concentrate mass on small subset)
                c_obj = np.zeros(N)
                pick = rng.choice(N, size=max(3, N // (5 + int(rng.integers(0, 15)))), replace=False)
                c_obj[pick] = -rng.uniform(0.5, 2.0, size=len(pick))
            else:
                # Blind-spot objective: bias pairs (x, x + e_{n-1}) over (x, x - e_{n-1})
                base = rng.choice(N, size=max(2, N // 8), replace=False)
                c_obj = np.zeros(N)
                for bi in base:
                    c_obj[bi] -= 2.0
                    yc = coords[bi].copy()
                    yc[n - 1] = (yc[n - 1] + 1) % 7
                    yi = 0
                    for j in range(n):
                        yi = yi * 7 + int(yc[j])
                    c_obj[yi] -= 2.0
                    yc2 = coords[bi].copy()
                    yc2[n - 1] = (yc2[n - 1] - 1) % 7
                    yi2 = 0
                    for j in range(n):
                        yi2 = yi2 * 7 + int(yc2[j])
                    c_obj[yi2] += 1.5

            sol = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs", options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
            if not sol.success:
                continue
            p = np.maximum(0.0, sol.x)
            p /= p.sum()
            # Assert exact P_n feasibility
            assert float(np.max(np.abs(W @ p - VARTHETA ** (-n)))) < 1e-8
            # Test default order + reverse (and all orders if promising!)
            r_def = eval_full_pn(p, n, list(range(n)), need_all=True)
            r_rev = eval_full_pn(p, n, list(reversed(range(n))), need_all=True)
            for rr in (r_def, r_rev):
                for m_name in mins:
                    if mins[m_name] is None or rr[m_name] < mins[m_name]["val"]:
                        all_o = eval_pn_all_orders(p, n)
                        # Pick exact worst over all n! orders
                        if m_name in ("R_lin", "R_conv_J", "R_phi"):
                            wrec = all_o[f"min_{m_name}"]
                            mins[m_name] = {"val": wrec[m_name], "sample_idx": s_idx, "support": int(np.sum(p > 1e-12)), "p": p.tolist(), **wrec}
                        else:
                            mins[m_name] = {"val": rr[m_name], "sample_idx": s_idx, "support": int(np.sum(p > 1e-12)), **rr}

        # Frank-Wolfe adversarial descent on P_n from worst samples (starting with default ordering)
        # Note: exact gradient of R_lin wrt p? Use tiny simplex-FW steps via LP over random+coordinate directions
        fw_best = {}
        for target in ("R_lin", "R_conv_J", "R_phi"):
            p_cur = np.array(mins[target]["p"], dtype=np.float64)
            ord_cur = list(mins[target]["order"])
            v_cur = eval_full_pn(p_cur, n, ord_cur, need_all=False)[target] if target != "R_phi" else eval_full_pn(p_cur, n, ord_cur, need_all=True)["R_phi"]
            # Fast coordinate-perturbation / random-vertex line search (always convex combination of P_n!)
            for it in range(25):
                # Sample direction favoring lower target using current vertex + sparse random vertex
                c_rand = rng.standard_normal(N)
                if it % 2 == 0:
                    # Emphasize moving mass onto currently active support with slight tilt
                    c_rand -= 3.0 * (p_cur > 1e-8)
                sol = linprog(c_rand, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs", options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
                if not sol.success:
                    continue
                vtx = np.maximum(0.0, sol.x)
                vtx /= vtx.sum()
                for alpha in (0.05, 0.15, 0.35, 0.7, 1.0):
                    p_try = (1.0 - alpha) * p_cur + alpha * vtx
                    r_t = eval_full_pn(p_try, n, ord_cur, need_all=(target == "R_phi"))
                    vt_val = r_t[target]
                    if vt_val < v_cur - 1e-10:
                        p_cur = p_try
                        v_cur = vt_val
            full_all = eval_pn_all_orders(p_cur, n)
            full_fw = full_all[f"min_{target}"]
            assert float(np.max(np.abs(W @ p_cur - VARTHETA ** (-n)))) < 1e-8
            fw_best[target] = {"val": full_fw[target], "p": p_cur.tolist(), **full_fw}
            # Cross-update tighter metrics so hierarchy min_R_lin <= min_R_conv_J <= min_R_phi holds
            for mt in ("R_lin", "R_conv_J", "R_phi"):
                if mt in fw_best and full_all[f"min_{mt}"][mt] < fw_best[mt]["val"]:
                    rec_m = full_all[f"min_{mt}"]
                    fw_best[mt] = {"val": rec_m[mt], "p": p_cur.tolist(), **rec_m}
                if full_all[f"min_{mt}"][mt] < mins[mt]["val"]:
                    rec_m = full_all[f"min_{mt}"]
                    mins[mt] = {"val": rec_m[mt], "sample_idx": -1, "support": int(np.sum(p_cur > 1e-12)), "p": p_cur.tolist(), **rec_m}

        # Record summary (omit huge p list for non-critical entries, keep p for worst R_phi & R_conv_J & R_lin)
        lp_results[str(n)] = {
            "N": N,
            "n_eqs": int(A_eq.shape[0]),
            "n_samples": n_samp,
            "lp_mins": {k: {kk: vv for kk, vv in v.items() if kk != "p"} for k, v in mins.items()},
            "worst_p_R_lin": fw_best["R_lin"]["p"] if fw_best["R_lin"]["val"] < mins["R_lin"]["val"] else mins["R_lin"]["p"],
            "worst_p_R_conv_J": fw_best["R_conv_J"]["p"] if fw_best["R_conv_J"]["val"] < mins["R_conv_J"]["val"] else mins["R_conv_J"]["p"],
            "worst_p_R_phi": fw_best["R_phi"]["p"] if fw_best["R_phi"]["val"] < mins["R_phi"]["val"] else mins["R_phi"]["p"],
            "fw_mins": {k: {kk: vv for kk, vv in v.items() if kk != "p"} for k, v in fw_best.items()},
            "elapsed_sec": time.perf_counter() - ts,
        }
        print(
            f"  [LP+FW P_{n}] min_R_lin={min(mins['R_lin']['val'], fw_best['R_lin']['val']):+.6f} "
            f"min_R_conv_J={min(mins['R_conv_J']['val'], fw_best['R_conv_J']['val']):+.6f} "
            f"min_R_phi={min(mins['R_phi']['val'], fw_best['R_phi']['val']):+.6f} "
            f"min_R_2={mins['R_2']['val']:+.6f} min_R_J={mins['R_J']['val']:+.6f} ({lp_results[str(n)]['elapsed_sec']:.2f}s)",
            flush=True,
        )
    report["lp_and_fw_Pn"] = lp_results

    # ------------------------------------------------------------------
    # Part 2: Verify exact n=3 coset-mixture identity vs brute 343-vector!
    # ------------------------------------------------------------------
    print("\n=== Part 2: Exact Multi-Coset Blind-Spot Mixtures (P_3, P_6, P_12) ===", flush=True)
    K_3 = np.array([[1, 2, 3]], dtype=np.int64)
    eng3 = CosetMixtureEngine(K_3)
    w_test = {(0,): 0.55, (1,): 0.30, (2,): 0.10, (5,): 0.05}
    # Build explicit 343-vector p_w(x) = w(K x mod 7) / 49
    coords3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    p3_mix = np.zeros(343, dtype=np.float64)
    for i, x in enumerate(coords3):
        s = (int((K_3[0] @ x) % 7),)
        p3_mix[i] = w_test.get(s, 0.0) / 49.0
    W3 = build_Wn(3)
    err_w3 = float(np.max(np.abs(W3 @ p3_mix - VARTHETA ** (-3))))
    assert err_w3 < 1e-12, f"Coset mixture not in P_3: {err_w3}"
    r_cos = eng3.evaluate_mixture(w_test, [0, 1, 2], need_all=True)
    r_br = eval_full_pn(p3_mix, 3, [0, 1, 2], need_all=True)
    cos_err = max(abs(r_cos[k] - r_br[k]) for k in ("H_minus_L", "R_phi", "R_conv", "R_conv_J", "R_lin", "R_2", "R_J", "sum_S", "sum_chi"))
    assert cos_err < 1e-12, f"Coset formula mismatch: {cos_err}"
    print(f"  [n=3 coset identity check] P_3_err={err_w3:.2e} formula_err={cos_err:.2e} PASS", flush=True)
    report["coset_identity_check_n3"] = {"P_3_err": err_w3, "formula_err": cos_err, "ok": True}

    # Sweep 2-coset and multi-coset drift chains on n6_K, n6_Kstar, n12_A, n12_B
    K_6K = np.array([[1, 1, 2, 4, 6, 4], [5, 3, 2, 1, 5, 6]], dtype=np.int64)
    K_6Ks = np.array([[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]], dtype=np.int64)
    K_12A = np.array([
        [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
    ], dtype=np.int64)
    K_12B = K_12A.copy()
    K_12B[3, 7] = 5

    coset_results = {}
    for name, K in [("n6_K", K_6K), ("n6_Kstar", K_6Ks), ("n12_A", K_12A), ("n12_B", K_12B)]:
        ts = time.perf_counter()
        eng = CosetMixtureEngine(K)
        r, n = K.shape
        zero_s = (0,) * r

        # Build shift list: all e_i, e_i +- e_j (subset for n=12), + 20 random shifts
        shifts: list[tuple[str, tuple[int, ...]]] = []
        for i in range(n):
            ei = np.zeros(n, dtype=np.int64)
            ei[i] = 1
            shifts.append((f"e{i}", tuple(int(v) % 7 for v in (K @ ei))))
        for i in range(n):
            for j in range(i + 1, n):
                if n == 12 and (i + j) % 3 != 0:
                    continue
                for sgn, st in [(1, "+"), (-1, "-")]:
                    ev = np.zeros(n, dtype=np.int64)
                    ev[i] = 1
                    ev[j] = sgn
                    shifts.append((f"e{i}{st}e{j}", tuple(int(v) % 7 for v in (K @ ev))))
        for ri in range(15):
            s_rand = tuple(int(v) for v in rng.integers(0, 7, size=r))
            if s_rand != zero_s:
                shifts.append((f"rand{ri}", s_rand))

        best = {"R_lin": None, "R_conv_J": None, "R_conv": None, "R_phi": None, "R_2": None}

        def record(desc: str, w_d: dict[tuple[int, ...], float], ord_: list[int], res: dict) -> None:
            for m_k in best:
                if best[m_k] is None or res[m_k] < best[m_k]["val"]:
                    best[m_k] = {
                        "val": res[m_k],
                        "desc": desc,
                        "order": ord_,
                        "w": {",".join(map(str, k)): v for k, v in w_d.items()},
                        **res,
                    }

        # 2-coset mixtures
        for slabel, s_star in shifts:
            if s_star == zero_s:
                continue
            for lam in (1e-3, 1e-2, 0.05, 0.1, 0.25, 0.5):
                w_d = {zero_s: 1.0 - lam, s_star: lam}
                for ord_ in (list(range(n)), list(reversed(range(n)))):
                    res = eng.evaluate_mixture(w_d, ord_, need_all=True)
                    record(f"2cos:{slabel}:lam={lam}", w_d, ord_, res)

        # Multi-coset geometric drift chains (length L = 3, 5, 7) along e_i and first 5 random shifts
        chain_shifts = [x for x in shifts if x[0].startswith("e") and ("+" not in x[0]) and ("-" not in x[0])] + shifts[-5:]
        for slabel, s_star in chain_shifts:
            if s_star == zero_s:
                continue
            for L in (3, 5, 7):
                for gamma in (0.1, 0.3, 0.6, 1.0):
                    w_d = {}
                    for j in range(L):
                        sj = tuple((j * s_star[c]) % 7 for c in range(r))
                        w_d[sj] = w_d.get(sj, 0.0) + (gamma ** j)
                    tot = sum(w_d.values())
                    w_d = {k: v / tot for k, v in w_d.items()}
                    for ord_ in (list(range(n)), list(reversed(range(n)))):
                        res = eng.evaluate_mixture(w_d, ord_, need_all=True)
                        record(f"chain:{slabel}:L={L}:g={gamma}", w_d, ord_, res)

        # Also swap-minimize the order on the sharpest R_lin, R_conv_J, R_phi mixtures
        for m_k in ("R_lin", "R_conv_J", "R_phi"):
            entry = best[m_k]
            w_d = {tuple(int(x) for x in k.split(",")): float(v) for k, v in entry["w"].items()}
            cur_ord = list(entry["order"])
            cur_v = entry["val"]
            for _ in range(2):
                for i in range(n - 1):
                    cand = list(cur_ord)
                    cand[i], cand[i + 1] = cand[i + 1], cand[i]
                    res = eng.evaluate_mixture(w_d, cand, need_all=(m_k == "R_phi"))
                    if res[m_k] < cur_v - 1e-10:
                        cur_v = res[m_k]
                        cur_ord = cand
            if cur_ord != entry["order"]:
                res_full = eng.evaluate_mixture(w_d, cur_ord, need_all=True)
                record(entry["desc"] + "+swap", w_d, cur_ord, res_full)

        coset_results[name] = {
            "K": K.tolist(),
            "best": best,
            "elapsed_sec": time.perf_counter() - ts,
        }
        print(
            f"  [{name:8s} coset] min_R_lin={best['R_lin']['val']:+.6f} ({best['R_lin']['desc']}) | "
            f"min_R_conv_J={best['R_conv_J']['val']:+.6f} | min_R_conv={best['R_conv']['val']:+.6f} | "
            f"min_R_phi={best['R_phi']['val']:+.6f} | min_R_2={best['R_2']['val']:+.6f} "
            f"({coset_results[name]['elapsed_sec']:.2f}s)",
            flush=True,
        )

    report["coset_mixtures"] = coset_results

    # Global minimums across ALL non-crystal tests
    def g_min(metric: str) -> float:
        vals = []
        for n_s in ("2", "3"):
            vals.append(lp_results[n_s]["lp_mins"][metric]["val"])
            if metric in lp_results[n_s]["fw_mins"]:
                vals.append(lp_results[n_s]["fw_mins"][metric]["val"])
        for cn in coset_results:
            vals.append(coset_results[cn]["best"][metric]["val"])
        return min(vals)

    m_lin = g_min("R_lin")
    m_cj = g_min("R_conv_J")
    m_cv = g_min("R_conv")
    m_phi = g_min("R_phi")
    report["summary"] = {
        "min_R_lin": m_lin,
        "min_R_conv_J": m_cj,
        "min_R_conv": m_cv,
        "min_R_phi": m_phi,
        "R_lin_survives_noncrystal": bool(m_lin > 0.0),
        "R_conv_J_survives_noncrystal": bool(m_cj > 0.0),
        "R_conv_survives_noncrystal": bool(m_cv > 0.0),
        "R_phi_survives_noncrystal": bool(m_phi > 0.0),
        "elapsed_sec": time.perf_counter() - t0,
    }
    out_path = OUT_DIR / "results_probe2.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(
        f"\n[Probe 2] min_R_lin={m_lin:+.6f} min_R_conv_J={m_cj:+.6f} "
        f"min_R_conv={m_cv:+.6f} min_R_phi={m_phi:+.6f} elapsed={report['summary']['elapsed_sec']:.2f}s",
        flush=True,
    )
    print(f"[Probe 2] wrote {out_path}")


if __name__ == "__main__":
    main()
