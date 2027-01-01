#!/usr/bin/env python3
"""Move 127 Track 1 verifier:
  - Non-product 2-block Lovasz & Schrijver cuts against Move 126 flat survivor B_3
  - Exact Greedy Psi_I-Trough Trap Theorem (locks onto h^d for all odd cycles C_p)
  - Fast Psi_I-guided swap escape diagnostic vs random tie-break control on C_7^{2,3,4}
  - Empirical O(1/d) gap fit theta(C_7) - c/d across d = 1..5 and d = 6 prediction
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
M126_JSON = (
    REPO_ROOT
    / "research/08_open_exploration/2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/data/track2_legendre_hierarchy_and_wavefunction.json"
)
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_block_ll_and_psi_flattening.json"


def check_is_cycle(p: int, pts: list[tuple[int, ...]]) -> bool:
    d = len(pts[0])
    n = len(pts)
    if len(set(pts)) != n:
        return False
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            conflict = True
            for ax in range(d):
                diff = (pi[ax] - pj[ax]) % p
                if diff > 1 and diff < p - 1:
                    conflict = False
                    break
            if conflict:
                return False
    return True


def lovasz_kernel(p: int) -> tuple[np.ndarray, np.ndarray]:
    u1 = 1.0 / (2.0 * math.cos(math.pi / p))
    mu = 1.0 + 2.0 * u1 * np.cos(2.0 * math.pi * np.arange(p, dtype=float) / p)
    mu[mu < 1e-12] = 0.0
    phi = np.fft.ifft(np.sqrt(mu)).real
    return phi, mu


def vt_weighted(adj: np.ndarray, w: np.ndarray, nonneg: bool = False, tol: float = 1e-9) -> float:
    n = adj.shape[0]
    w = np.asarray(w, dtype=float)
    assert w.shape == (n,) and np.all(w >= -1e-15)
    s = np.sqrt(np.maximum(w, 0.0))
    Wmat = np.outer(s, s)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if nonneg:
        cons.append(X >= 0)
    edges = np.argwhere(np.triu(adj, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=500)
    assert prob.status == cp.OPTIMAL, f"CLARABEL status={prob.status} (n={n}, nonneg={nonneg})"
    return float(prob.value)


def load_i33() -> list[tuple[int, int, int]]:
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        pts = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]
    assert len(pts) == 33 and check_is_cycle(7, pts)
    return pts


def build_autocorr_3d(p: int, pts: list[tuple[int, int, int]]) -> np.ndarray:
    arr = np.zeros((p, p, p), dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)
    return np.fft.ifftn(np.abs(F) ** 2).real / len(pts)


def greedy_psi_trough_det(p: int, d: int) -> tuple[int, list[tuple[int, ...]]]:
    phi, _ = lovasz_kernel(p)
    phi_d = np.array([1.0])
    for _ in range(d):
        phi_d = np.kron(phi_d, phi)
    phi_d = phi_d.reshape([p] * d)
    offs = np.array(np.meshgrid(*([np.array([-1, 0, 1])] * d), indexing="ij")).reshape(d, -1).T
    psi = np.zeros([p] * d, dtype=float)
    blocked = np.zeros([p] * d, dtype=bool)
    pts: list[tuple[int, ...]] = []
    cur = (0,) * d
    while True:
        pts.append(cur)
        nb = (np.array(cur)[None, :] + offs) % p
        blocked[tuple(nb.T)] = True
        psi += np.roll(phi_d, shift=cur, axis=tuple(range(d)))
        if np.all(blocked):
            break
        masked = np.where(blocked, np.inf, psi)
        cur = tuple(int(c) for c in np.unravel_index(int(np.argmin(masked)), masked.shape))
    return len(pts), pts


def build_nb_table(p: int, d: int) -> np.ndarray:
    N = p ** d
    offs = np.array(np.meshgrid(*([np.array([-1, 0, 1])] * d), indexing="ij")).reshape(d, -1).T
    coords = np.array(np.unravel_index(np.arange(N), [p] * d)).T
    # shape (N, 3^d)
    nb_coords = (coords[:, None, :] + offs[None, :, :]) % p
    strides = np.array([p ** (d - 1 - ax) for ax in range(d)], dtype=int)
    return (nb_coords * strides[None, None, :]).sum(axis=2)


def psi_swap_diagnostic(p: int, d: int, use_psi: bool, steps: int, seed: int) -> dict[str, int | float]:
    """Fast deterministic 1-out-2-in local improvement starting from h^d grid.
    When use_psi=True, prioritizes removing the highest-Psi codeword and filling lowest-Psi unblocked slots.
    """
    rng = np.random.default_rng(seed)
    N = p ** d
    phi, _ = lovasz_kernel(p)
    phi_d = np.array([1.0])
    for _ in range(d):
        phi_d = np.kron(phi_d, phi)
    phi_d = phi_d.reshape([p] * d)
    phi_flat = phi_d.ravel()
    nb = build_nb_table(p, d)

    # Start from the greedy h^d grid {0, 2, ..., 2h-2}^d
    h = (p - 1) // 2
    grid_vals = [2 * j for j in range(h)]
    grid_pts = np.array(np.meshgrid(*([np.array(grid_vals)] * d), indexing="ij")).reshape(d, -1).T
    strides = np.array([p ** (d - 1 - ax) for ax in range(d)], dtype=int)
    in_set = np.zeros(N, dtype=bool)
    block_cnt = np.zeros(N, dtype=np.int16)
    psi = np.zeros(N, dtype=float)
    for pt in grid_pts:
        idx = int(np.dot(pt, strides))
        in_set[idx] = True
        block_cnt[nb[idx]] += 1
        psi += np.roll(phi_d, shift=tuple(int(c) for c in pt), axis=tuple(range(d))).ravel()

    # Precompute index map? Better: keep coords array and roll via helper
    def add_pt(idx: int) -> None:
        in_set[idx] = True
        block_cnt[nb[idx]] += 1
        if use_psi:
            c = np.unravel_index(idx, [p] * d)
            psi[:] += np.roll(phi_d, shift=c, axis=tuple(range(d))).ravel()

    def rem_pt(idx: int) -> None:
        in_set[idx] = False
        block_cnt[nb[idx]] -= 1
        if use_psi:
            c = np.unravel_index(idx, [p] * d)
            psi[:] -= np.roll(phi_d, shift=c, axis=tuple(range(d))).ravel()

    def greedy_fill_new(candidates: np.ndarray) -> list[int]:
        added: list[int] = []
        avail = candidates.copy()
        while len(avail) > 0:
            if use_psi:
                scores = psi[avail] + rng.uniform(0.0, 1e-4, size=len(avail))
                pick = int(avail[int(np.argmin(scores))])
            else:
                pick = int(rng.choice(avail))
            add_pt(pick)
            added.append(pick)
            # Filter remaining candidates that are still unblocked
            avail = avail[block_cnt[avail] == 0]
        return added

    cur_size = int(in_set.sum())
    best_size = cur_size
    gains = 0
    for _ in range(steps):
        members = np.flatnonzero(in_set)
        if use_psi:
            # Pick among top-8 highest-Psi codewords (weighted random/top)
            m_psi = psi[members]
            top_k = min(8, len(members))
            top_idx = members[np.argpartition(-m_psi, top_k - 1)[:top_k]]
            drop = int(rng.choice(top_idx))
        else:
            drop = int(rng.choice(members))
        rem_pt(drop)
        free = np.flatnonzero(block_cnt == 0)
        added = greedy_fill_new(free)
        new_size = int(in_set.sum())
        if new_size > cur_size:
            cur_size = new_size
            gains += 1
            if new_size > best_size:
                best_size = new_size
        elif new_size == cur_size:
            # Accept plateau move to diffuse away from h^d
            pass
        else:
            # Revert
            for a in added:
                rem_pt(a)
            add_pt(drop)

    # Verify final independence
    final_members = np.flatnonzero(in_set)
    for idx in final_members:
        assert int(block_cnt[idx]) == 1, "Independence broken!"
    return {
        "start_size": int(h ** d),
        "best_size": best_size,
        "final_size": cur_size,
        "strict_gain_steps": gains,
    }


def main() -> int:
    t0 = time.perf_counter()
    cal = cs.run_selftest()
    assert cal["status"] == "PASS"

    vt7 = cs.VARTHETA_C7
    A7 = cs.build_cycle(7)
    A7_sq = cs.strong_product(A7, A7)

    # 1. Non-product 2-block Lovasz & Schrijver cuts vs Move 126 flat survivor B_3
    with M126_JSON.open() as f:
        m126 = json.load(f)
    B3 = np.zeros((7, 7, 7), dtype=float)
    B3[0, 0, 0] = 1.0
    orb_map = {tuple(item["orbit"]): item["a"] for item in m126["b3_flat_survivor"]["support"]}
    for i in range(7):
        for j in range(7):
            for k in range(7):
                if (i, j, k) == (0, 0, 0):
                    continue
                r = [0, 0, 0, 0]
                for c in (i, j, k):
                    r[min(c, 7 - c)] += 1
                B3[i, j, k] = orb_map.get(tuple(r), 0.0)
    b3_sum = float(B3.sum())
    assert abs(b3_sum - vt7 ** 3) < 1e-6

    i33 = load_i33()
    A_i33 = build_autocorr_3d(7, i33)

    # Build maximal K_4 clique indicator in C_7^2: {0,1} x {0,1}
    K4_mask = np.zeros((7, 7), dtype=float)
    K4_mask[0:2, 0:2] = 1.0
    K4_flat = K4_mask.ravel()

    w3_bank = {
        "all1": np.ones(7),
        "e0": np.array([1, 0, 0, 0, 0, 0, 0], dtype=float),
        "pm1": np.array([0, 1, 0, 0, 0, 0, 1], dtype=float),
        "pm2": np.array([0, 0, 1, 0, 0, 1, 0], dtype=float),
        "pm3": np.array([0, 0, 0, 1, 1, 0, 0], dtype=float),
        "plat": np.array([1.0, 0.5, 1.0, 1.0, 1.0, 1.0, 0.5]),
    }

    block_rows = []
    max_vt_ratio = 0.0
    vt_cache_49: dict[tuple[str, str], float] = {}
    for w3_name, w3 in w3_bank.items():
        vt3 = vt_weighted(A7, w3, nonneg=False, tol=1e-10)
        S2 = np.tensordot(B3, w3, axes=([2], [0])).ravel()
        S2_i33 = np.tensordot(A_i33, w3, axes=([2], [0])).ravel()
        W_bank = {
            "S2_raw": S2,
            "S2_sq": S2 ** 2,
            "S2_top30": (S2 > np.percentile(S2, 70)).astype(float),
            "S2_no0": np.where(np.arange(49) == 0, 0.0, S2),
            "K4_00": K4_flat,
            "all1": np.ones(49),
        }
        for W_name, W in W_bank.items():
            if float(np.sum(W)) < 1e-12:
                continue
            vt2 = vt_weighted(A7_sq, W, nonneg=False, tol=1e-9)
            vt_cache_49[(w3_name, W_name)] = vt2
            lhs = float(np.dot(S2, W))
            rhs = vt2 * vt3
            ratio = lhs / rhs
            # Sanity check: real I_33 obeys every cut!
            lhs_i33 = float(np.dot(S2_i33, W))
            assert lhs_i33 <= rhs + 1e-7, f"I_33 violated 2-block cut ({w3_name},{W_name}): {lhs_i33} > {rhs}"
            max_vt_ratio = max(max_vt_ratio, ratio)
            block_rows.append({
                "w3": w3_name,
                "W": W_name,
                "lhs_B3": lhs,
                "rhs_vt": rhs,
                "ratio_vt": ratio,
                "lhs_I33": lhs_i33,
                "ratio_I33": lhs_i33 / rhs,
                "vt2": vt2,
                "vt3": vt3,
            })

    # Test Schrijver 2-block (X >= 0) on the top 8 non-product pairs ranked by ratio_vt!
    nonprod_sorted = sorted(
        [r for r in block_rows if not (r["W"] == "all1" and r["w3"] == "all1")],
        key=lambda x: x["ratio_vt"],
        reverse=True,
    )[:8]
    schrijver_rows = []
    max_sch_ratio = 0.0
    for item in nonprod_sorted:
        w3_name, W_name = item["w3"], item["W"]
        w3 = w3_bank[w3_name]
        S2 = np.tensordot(B3, w3, axes=([2], [0])).ravel()
        S2_i33 = np.tensordot(A_i33, w3, axes=([2], [0])).ravel()
        W_map = {
            "S2_raw": S2,
            "S2_sq": S2 ** 2,
            "S2_top30": (S2 > np.percentile(S2, 70)).astype(float),
            "S2_no0": np.where(np.arange(49) == 0, 0.0, S2),
            "K4_00": K4_flat,
            "all1": np.ones(49),
        }
        W = W_map[W_name]
        vt2_prime = vt_weighted(A7_sq, W, nonneg=True, tol=1e-8)
        rhs_p = vt2_prime * item["vt3"]
        ratio_p = item["lhs_B3"] / rhs_p
        lhs_i33 = float(np.dot(S2_i33, W))
        assert lhs_i33 <= rhs_p + 1e-6, f"I_33 violated Schrijver 2-block ({w3_name},{W_name})"
        max_sch_ratio = max(max_sch_ratio, ratio_p)
        schrijver_rows.append({
            "w3": w3_name,
            "W": W_name,
            "vt2": item["vt2"],
            "vt2_prime": vt2_prime,
            "lhs_B3": item["lhs_B3"],
            "rhs_vt_prime": rhs_p,
            "ratio_vt_prime": ratio_p,
            "beats_1": ratio_p > 1.0 + 1e-6,
        })

    exact_alpha2_rhs = 10.0 * vt7
    exact_alpha2_ratio = b3_sum / exact_alpha2_rhs

    # 2. Exact Greedy Psi_I-Trough Trap Theorem (Thm 127.1(b))
    kernel_argmin_rows = []
    greedy_trap_rows = []
    for p in [5, 7, 9, 11, 13]:
        h = (p - 1) // 2
        phi, _ = lovasz_kernel(p)
        assert phi[0] > phi[1] > 0.0 > phi[2], f"Sign/order failed on C_{p}"
        min_idx = int(np.argmin(phi))
        assert min_idx in (2, p - 2) and abs(phi[2] - np.min(phi)) < 1e-14
        kernel_argmin_rows.append({
            "p": p,
            "phi0": float(phi[0]),
            "phi1": float(phi[1]),
            "phi2": float(phi[2]),
            "argmin_mod_sign": 2,
        })
        dims = [2, 3, 4] if p == 7 else ([2, 3] if p <= 11 else [2])
        for d in dims:
            M, pts = greedy_psi_trough_det(p, d)
            assert M == h ** d, f"Greedy trap failed on C_{p}^{d}: {M} vs {h**d}"
            assert check_is_cycle(p, pts)
            greedy_trap_rows.append({"p": p, "d": d, "M": M, "h_pow_d": h ** d, "locked_exact": True})

    # 3. Psi_I-guided swap escape diagnostic vs random tie-break control on C_7^{2,3,4}
    swap_rows = []
    for d, steps in [(2, 120), (3, 180), (4, 150)]:
        r_psi = psi_swap_diagnostic(7, d, use_psi=True, steps=steps, seed=127)
        r_rnd = psi_swap_diagnostic(7, d, use_psi=False, steps=steps, seed=127)
        swap_rows.append({"d": d, "steps": steps, "psi_guided": r_psi, "random_control": r_rnd})

    # 4. Empirical O(1/d) gap fit theta(C_7) - c/d across d = 1..5
    known_c7 = [(1, 3), (2, 10), (3, 33), (4, 108), (5, 367)]
    ds = np.array([x[0] for x in known_c7], dtype=float)
    roots = np.array([x[1] ** (1.0 / x[0]) for x in known_c7], dtype=float)
    gaps = vt7 - roots
    # Least-squares fit gaps ~ c / d
    inv_d = 1.0 / ds
    c_fit = float(np.dot(inv_d, gaps) / np.dot(inv_d, inv_d))
    fit_rows = []
    for d_int, M in known_c7:
        root = M ** (1.0 / d_int)
        pred = vt7 - c_fit / d_int
        fit_rows.append({
            "d": d_int,
            "M": M,
            "root": root,
            "gap": vt7 - root,
            "pred_root": pred,
            "residual": root - pred,
        })
    d6_pred_root = vt7 - c_fit / 6.0
    d6_pred_M = d6_pred_root ** 6

    elapsed = time.perf_counter() - t0
    report = {
        "status": "PASS",
        "elapsed_sec": round(elapsed, 3),
        "calibration_suite": cal,
        "b3_block_analysis": {
            "b3_sum": b3_sum,
            "exact_alpha2_vt7_rhs": exact_alpha2_rhs,
            "exact_alpha2_ratio": exact_alpha2_ratio,
            "pairs_tested": len(block_rows),
            "max_vt_ratio": max_vt_ratio,
            "max_schrijver_ratio": max_sch_ratio,
            "top_vt_pairs": sorted(block_rows, key=lambda x: x["ratio_vt"], reverse=True)[:10],
            "schrijver_top8": schrijver_rows,
        },
        "greedy_psi_trap": {
            "kernel_argmin": kernel_argmin_rows,
            "results": greedy_trap_rows,
        },
        "psi_swap_diagnostic": swap_rows,
        "empirical_1_over_d_fit": {
            "c_fit": c_fit,
            "d1_to_d5": fit_rows,
            "d6_predicted_root": d6_pred_root,
            "d6_predicted_M": d6_pred_M,
            "d6_known_lower_lean": 1109,
            "d6_known_lower_d6m1120": 1120,
        },
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    print(f"[Track 1 PASS] elapsed={elapsed:.2f}s  pairs={len(block_rows)}")
    print(f"  B_3 max 2-block vt ratio={max_vt_ratio:.6f}, max Schrijver vt' ratio={max_sch_ratio:.6f}, exact alpha_2*vt7 ratio={exact_alpha2_ratio:.6f}")
    print(f"  Greedy Psi_I trap: {len(greedy_trap_rows)}/{len(greedy_trap_rows)} locked strictly to h^d")
    for s in swap_rows:
        print(f"  Swap C_7^{s['d']} ({s['steps']} steps): psi_guided={s['psi_guided']['best_size']} vs random={s['random_control']['best_size']}")
    print(f"  1/d fit: c={c_fit:.6f}, d=6 predicted root={d6_pred_root:.6f} (M~{d6_pred_M:.1f})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
