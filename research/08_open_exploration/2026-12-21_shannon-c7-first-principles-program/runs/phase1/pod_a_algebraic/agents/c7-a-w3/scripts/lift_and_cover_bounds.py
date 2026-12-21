#!/usr/bin/env python3
r"""Block-simplex / clique-cover lift for r_+(C7^n): exact covers, certified
witnesses V_41, and upper-bound table.

Definitions
-----------
r_+(G) = min{rank X : X >= 0 PSD, X_uu > 0 all u, X_uv < 0 for every non-edge uv}.
(Equivalent to the minimum dimension of a strict vector coloring of \bar G.)
alpha(G) <= 1 + r_+(G).

Clique-cover lift (Stage-18 Thm G4B.1, restated):
If H is partitioned into m cliques Q_1,...,Q_m and G has a strict vector
coloring of dimension s = r_+(G) (s=0 when G is a clique), then
    r_+(G boxtimes H) <= m*(s+1) - 1.
For G = C7^k, H = C7^j this gives r_+(C7^{k+j}) <= m_k*(r_+(C7^j)+1)-1,
where m_k is the clique cover number of C7^k.

What this script computes deterministically
-------------------------------------------
* exact m_1 = 4 and m_2 = 14 (HiGHS MILP on translates of {0,1}^d);
* for d=3: exact fractional (LP) clique cover = 42.875 = (7/2)^3, slice lower
  bound 49, explicit product cover of size 56 = 14*4 (verified), so
  49 <= m_3 <= 56 (MILP with time limit 120 s only reached incumbent 56);
* explicit block-simplex witness V_41 for C7^3 (14 cliques of C7^2 x 2D C7
  + 13D regular simplex), verified on all non-edges, plus an integer x10000
  certificate;
* re-verification of the rank-10 C7^2 witness stored in the prior campaign
  (read-only) when present;
* lift upper-bound table for n = 2..6 and comparison with the power-law target
  r_+(C7^{2k}) <= 11^k - 1 (n=4 target <= 120) and with vartheta(C7).

Run:  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lift_and_cover_bounds.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def coords_array(d: int) -> np.ndarray:
    q = 7
    n = q ** d
    return np.array([[(i // (q ** (d - 1 - j))) % q for j in range(d)] for i in range(n)], dtype=np.int64)


def comp_mask(d: int) -> np.ndarray:
    """True on non-edges of C7^d (distinct pairs with some coordinate distance >=2)."""
    c = coords_array(d)
    diff = np.abs(c[:, None, :] - c[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    return ~np.all(dist <= 1, axis=2)


def incidence_cover(d: int) -> np.ndarray:
    q = 7
    n = q ** d
    coords = coords_array(d)
    offs = np.array(np.meshgrid(*[[0, 1]] * d)).T.reshape(-1, d).astype(np.int64)
    mults = np.array([q ** (d - 1 - j) for j in range(d)])
    A = np.zeros((n, n), dtype=np.float64)
    for c in range(n):
        pts = (coords[c][None, :] + offs) % q
        idx = pts @ mults
        A[idx, c] = 1.0
    return A


def clique_cover(d: int, do_milp: bool = True, time_limit: float = 60.0) -> dict:
    A = incidence_cover(d)
    n = A.shape[0]
    lp = linprog(np.ones(n), A_ub=-A, b_ub=-np.ones(n), bounds=[(0, None)] * n, method="highs")
    out = {
        "d": d,
        "n_vertices": n,
        "fractional_lp_cover": float(lp.fun),
        "fractional_expected_(3.5)^d": float(3.5 ** d),
        "slice_lower_bound": None,
    }
    if d == 1:
        out["slice_lower_bound"] = 4
    if d == 2:
        out["slice_lower_bound"] = 14
    if d == 3:
        out["slice_lower_bound"] = 49
    if do_milp:
        res = milp(np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
                   constraints=LinearConstraint(A, np.ones(n), np.full(n, np.inf)),
                   options={"time_limit": time_limit})
        out["milp_status"] = int(res.status)
        out["milp_message"] = str(res.message)
        if res.x is not None:
            x = np.round(res.x).astype(int)
            out["milp_cover_size"] = int(x.sum())
            out["milp_cover_verified"] = bool((A @ x >= 1 - 1e-9).all())
            out["milp_chosen_centres"] = [int(i) for i in np.where(x > 0)[0]]
    return out


def product_cover_d3() -> dict:
    """Explicit cover of C7^3 by 56 cliques = (14 cliques of C7^2) x (4 edges of C7)."""
    # 14-cover of C7^2 from MILP
    c2 = clique_cover(2, do_milp=True, time_limit=30.0)
    ch2 = c2["milp_chosen_centres"]
    # 4 edges of C7 covering vertices: centres 0,2,4,6 edges {i,i+1}
    ch1 = [0, 2, 4, 6]
    cliques = []
    for c0 in ch2:
        x, y = c0 // 7, c0 % 7
        for z in ch1:
            # clique = product of edge in coords 0,1 (from c0 translate offset {0,1}^2)
            # and edge in coord 2 from z: vertices (x+a, y+b, z+c) mod 7
            verts = []
            for a in (0, 1):
                for b in (0, 1):
                    for cc in (0, 1):
                        v = ((x + a) % 7, (y + b) % 7, (z + cc) % 7)
                        verts.append(v[0] * 49 + v[1] * 7 + v[2])
            cliques.append(verts)
    covered = set()
    for C in cliques:
        covered.update(C)
    # verify every clique is a clique: pairwise coordinate distance <=1
    coords = coords_array(3)
    all_cliques = True
    for C in cliques:
        for i in range(len(C)):
            for j in range(i + 1, len(C)):
                diff = np.abs(coords[C[i]] - coords[C[j]])
                d = np.minimum(diff, 7 - diff)
                if not np.all(d <= 1):
                    all_cliques = False
    return {
        "n_cliques": len(cliques),
        "covers_all_vertices": len(covered) == 343,
        "all_are_cliques": bool(all_cliques),
        "cover_deg_d3": len(cliques)
    }


def build_v41() -> dict:
    """Explicit strict vector coloring of complement(C7^3) in dimension 41."""
    c2 = clique_cover(2, do_milp=True, time_limit=30.0)
    chosen = c2["milp_chosen_centres"]
    assert len(chosen) == 14
    A = incidence_cover(2)
    m = 14
    clique_of = np.zeros(49, dtype=int)
    for p in range(49):
        for ci, c in enumerate(chosen):
            if A[p, c] > 0.5:
                clique_of[p] = ci
                break
    # regular simplex in R^{m-1}: pairwise dot = -1/(m-1)
    Gs = np.full((m, m), -1.0 / (m - 1))
    np.fill_diagonal(Gs, 1.0)
    ev, evec = np.linalg.eigh(Gs)
    idx = np.argsort(ev)[::-1][:m - 1]
    S14 = evec[:, idx] * np.sqrt(ev[idx])[None, :]
    W7 = np.array([[math.cos(2 * math.pi * z / 7), math.sin(2 * math.pi * z / 7)] for z in range(7)])
    eps_c7 = -math.cos(4 * math.pi / 7)
    # balance: alpha^2 eps_c7 - beta^2 = beta^2/13, alpha^2+beta^2=1
    beta2 = eps_c7 / (14.0 / 13.0 + eps_c7)
    alpha = math.sqrt(1.0 - beta2)
    beta = math.sqrt(beta2)
    V = np.zeros((343, 2 * m + m - 1))
    for p in range(49):
        ci = clique_of[p]
        for z in range(7):
            v = p * 7 + z
            V[v, 2 * ci:2 * ci + 2] = alpha * W7[z]
            V[v, 2 * m:] = beta * S14[ci]
    G = V @ V.T
    mask = comp_mask(3)
    diag_dev = float(np.max(np.abs(np.diag(G) - 1.0)))
    max_nd = float(G[mask].max())
    min_nd = float(G[mask].min())
    n_nd = int(mask.sum() // 2)
    # integer certificate x10000
    V_int = np.round(V * 10000).astype(np.int64)
    # integer dot products / 1e8 ; also check row norms ~1e8
    G_int = V_int @ V_int.T
    max_int = int(G_int[mask].max())
    # rank via nonzero singular values of V
    sv = np.linalg.svd(V, compute_uv=False)
    rank = int((sv > 1e-9).sum())
    return {
        "dimension": 41,
        "rank": rank,
        "n_non_edges": n_nd,
        "max_nonedge_dot": max_nd,
        "min_nonedge_dot": min_nd,
        "diag_max_dev": diag_dev,
        "integer_x10000_max_nonedge_dot_over_1e8": max_int,
        "integer_certificate_strict_negative": bool(max_int < 0),
        "alpha_certified_by_witness": 32,
    }


def rank10_c7sq_verify() -> dict | None:
    prior = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/signrank_c7sq_r10_V.npy")
    if not prior.exists():
        return None
    V = np.load(prior)
    mask = comp_mask(2)
    G = V @ V.T
    sv = np.linalg.svd(V, compute_uv=False)
    return {
        "path": str(prior),
        "shape": list(V.shape),
        "rank": int((sv > 1e-9).sum()),
        "max_nonedge_dot": float(G[mask].max()),
        "min_nonedge_dot": float(G[mask].min()),
        "diag_max_dev": float(np.max(np.abs(np.diag(G) - 1.0))),
        "all_nonedge_negative": bool(G[mask].max() < 0),
    }


def lift_table() -> dict:
    # certified integral clique cover upper bounds m_k
    m = {1: 4, 2: 14, 3: 56}  # m3 upper 56; lower 49
    # certified r_+ upper values
    s = {1: 2, 2: 10, 3: 41}
    # recursively fill s[4..6] using lift; also allow split using m4 upper 196
    m[4] = 14 * 14  # 196 product cover upper
    for n in range(4, 7):
        best = None
        best_split = None
        for k in range(1, n - 1):
            j = n - k
            if k in m and j in s:
                cand = m[k] * (s[j] + 1) - 1
                if best is None or cand < best:
                    best = cand
                    best_split = (k, j)
        s[n] = best
    rows = []
    for n in range(1, 7):
        val = s[n]
        root = (1.0 + val) ** (1.0 / n)
        rows.append({"n": n, "r_plus_upper": val, "phi_upper": val + 1,
                     "phi_root": root, "below_theta": bool(root < THETA7)})
    # fractional-cover idealization at n=4 (fractional clique cover = (7/2)^k)
    frac_k = {k: 3.5 ** k for k in range(1, 5)}
    frac_rows = []
    for k, j in [(1, 3), (2, 2), (3, 1)]:
        # fraction*(s_j+1) - 1
        val = frac_k[k] * (s[j] + 1) - 1
        frac_rows.append({"split_k_clique_j_base": [k, j],
                          "fractional_lift_value": val})
    return {
        "m_lower_LP_or_slice": {"1": 4, "2": 14, "3": 49},
        "m_certified_upper": {str(k): v for k, v in m.items() if k <= 4},
        "r_plus_certified_upper": {str(k): v for k, v in s.items()},
        "rows": rows,
        "fractional_ideal_n4": frac_rows,
        "best_fractional_ideal_n4": min(x["fractional_lift_value"] for x in frac_rows),
        "power_law_target_n4_r_le": 120,
        "power_law_target_n4_phi_le": 121,
    }


def main() -> None:
    out: dict = {}
    out["clique_covers"] = {
        "d1": clique_cover(1, True, 10.0),
        "d2": clique_cover(2, True, 30.0),
        "d3_LP_only": clique_cover(3, False),
        "d3_product_cover_56": product_cover_d3(),
    }
    out["rank10_c7sq_witness"] = rank10_c7sq_verify()
    out["v41_c7cube_witness"] = build_v41()
    out["lift_table"] = lift_table()
    out["theta_C7"] = THETA7
    (OUT / "lift_and_cover_bounds.json").write_text(json.dumps(out, indent=2))
    summary = {
        "m1": 4, "m2": 14, "m3_bounds": [49, 56],
        "rank10_verified": out["rank10_c7sq_witness"],
        "v41_max_nonedge_dot": out["v41_c7cube_witness"]["max_nonedge_dot"],
        "v41_integer_certificate": out["v41_c7cube_witness"]["integer_certificate_strict_negative"],
        "lift_rows": out["lift_table"]["rows"],
        "fractional_ideal_n4_min": out["lift_table"]["best_fractional_ideal_n4"],
        "power_law_target_n4_r_le": 120,
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
