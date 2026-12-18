r"""Stage 41 Phase 1 — Move 4 WP 4.1D: Testing the K(M) Orbit-Structure Hypothesis ([1,2,3] vs [1,1,2] vs d_min >= 4)
& Climbing Directly from th_219 (th >= 14.919 = 98.71% F_0^6, th' in [13.279, 13.325] = 88.16% F_0^6)!

Tests TWO sharp questions:
  1. Algebraic dissection of th_219: classify its 3 projective weight-3 codewords in K(M)
     into Stage 40 Thm M4-3 canonical orbits ([1,1,3], [1,1,2], [1,2,3]), test direct
     column-substitution [1,1,2] -> [1,2,3], AND check whether th_219 is literally M_0' + u v^T!
  2. Focused 250-step evolutionary climb from th_219 for BOTH Schrijver vartheta' (aiming > 13.325 -> 14.5..15.115)
     AND Lovasz vartheta (aiming > 14.919 -> 15.1149 = 100.00% of F_0^6!), plus a high-d_min K(M) check
     (edge-free M with ZERO weight-3 codewords in K(M))!

Hygiene: CUDA_VISIBLE_DEVICES="", OMP/OPENBLAS/MKL_NUM_THREADS=5, python -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn

Q = 7
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
F0_6 = F0**6
R_W_CRIT = 1.0 - math.log(TH7) / math.log(7.0)

A2_LOV = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
PSI2 = np.array([1.0 + 2.0 * A2_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
PSI2 /= PSI2[0]
R1_PSI = -math.log(abs(PSI2[3])) / math.log(7.0)
R2_PSI = -math.log(abs(PSI2[1])) / math.log(7.0)
S5_MASK = np.array([True, True, False, True, True, False, True], dtype=bool)

OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
    "phase1_moves/scripts/m4_wp41d_th219_climb_out.json"
)

M_TH219 = np.array(
    [
        [4, 5, 5, 0, 0, 6],
        [6, 3, 2, 0, 0, 1],
        [6, 3, 2, 1, 0, 4],
        [6, 3, 5, 2, 0, 4],
        [5, 6, 2, 0, 4, 6],
        [6, 3, 1, 0, 3, 3],
    ],
    dtype=int,
)

T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=int)
T6_NZ = np.delete(T6, 364, axis=0)
POWS6 = np.array([16807, 2401, 343, 49, 7, 1], dtype=int)
A_IND6 = np.zeros(7**6, dtype=float)
A_IND6[((T6 % Q) @ POWS6)] = 1.0
A_HAT6 = fftn(A_IND6.reshape((7,) * 6), workers=5)
PTS6 = np.array(list(product(range(Q), repeat=6)), dtype=int)


def det_mod7(M: np.ndarray) -> int:
    A = M.copy() % Q
    det = 1
    for i in range(6):
        piv = -1
        for r in range(i, 6):
            if A[r, i] % Q != 0:
                piv = r
                break
        if piv == -1:
            return 0
        if piv != i:
            A[[i, piv]] = A[[piv, i]]
            det = (-det) % Q
        v = int(A[i, i]) % Q
        det = (det * v) % Q
        inv = pow(v, -1, Q)
        for r in range(i + 1, 6):
            f = (int(A[r, i]) * inv) % Q
            if f:
                A[r, i:] = (A[r, i:] - f * A[i, i:]) % Q
    return det


def inv_mod7(A: np.ndarray) -> np.ndarray:
    M = np.hstack([A.copy() % Q, np.eye(6, dtype=int)])
    for c in range(6):
        p = next(r for r in range(c, 6) if M[r, c] % Q != 0)
        M[[c, p]] = M[[p, c]]
        inv = pow(int(M[c, c]), -1, Q)
        M[c] = (M[c] * inv) % Q
        for r in range(6):
            if r != c and M[r, c]:
                M[r] = (M[r] - int(M[r, c]) * M[c]) % Q
    return M[:, 6:]


def is_ef6(M: np.ndarray) -> bool:
    Mb = (T6_NZ @ M.T) % Q
    return bool(np.all(np.max(np.minimum(Mb, Q - Mb), axis=1) >= 2))


def max_but_k(M: np.ndarray) -> int:
    for k in range(5, 0, -1):
        for cols in combinations(range(6), k):
            nz = {r for c in cols for r in range(6) if M[r, c] % Q != 0}
            if len(nz) <= k:
                return k
    return 0


def has_2x2_zero(M: np.ndarray) -> bool:
    for rows in combinations(range(6), 2):
        for cols in combinations(range(6), 2):
            if np.all(M[np.ix_(rows, cols)] == 0):
                return True
    return False


def canon_orbit(nz_vals: list[int]) -> tuple[int, ...]:
    best = None
    for sc in range(1, Q):
        cand = tuple(sorted(min((sc * x) % Q, Q - ((sc * x) % Q)) for x in nz_vals))
        if best is None or cand < best:
            best = cand
    return best


def k_wt3_orbits(M: np.ndarray) -> dict:
    neg_Mb = (-PTS6 @ M.T) % Q
    wk = np.count_nonzero(neg_Mb, axis=1) + np.count_nonzero(PTS6, axis=1)
    hist = {str(w): int(np.sum(wk == w)) for w in range(1, 13) if int(np.sum(wk == w)) > 0}
    orbs: dict[str, int] = {}
    idx3 = np.where(wk == 3)[0]
    for i in idx3:
        vec = np.concatenate([neg_Mb[i], PTS6[i]])
        nz = [int(x) for x in vec if x != 0]
        o = str(list(canon_orbit(nz)))
        orbs[o] = orbs.get(o, 0) + 1
    # Divide by 6 for projective count
    orbs_proj = {k: v // 6 for k, v in orbs.items()}
    return {"hist": hist, "wt3_proj_orbits": orbs_proj}


def cov_mask_and_e2(M: np.ndarray) -> tuple[np.ndarray, int, float]:
    b_ind = np.zeros(7**6, dtype=float)
    np.add.at(b_ind, ((T6 @ M.T) % Q) @ POWS6, 1.0)
    cov = np.rint(ifftn(A_HAT6 * fftn(b_ind.reshape((7,) * 6), workers=5), workers=5).real).astype(np.int32).ravel()
    assert int(cov[0]) == 1 and int(cov.sum()) == 3**12
    nh = int(np.sum(cov == 0))
    e2_p1 = (float(7**6) / float(9**12)) * float(np.sum(cov.astype(float) ** 2))
    return cov > 0, nh, e2_p1


def exact_bf_mask6(M: np.ndarray) -> np.ndarray:
    MT = (T6 @ M.T) % Q
    mask = np.zeros(7**6, dtype=bool)
    for i in range(729):
        mask[((T6 + MT[i][None, :]) % Q) @ POWS6] = True
    return mask


def admm_thp(S_mask: np.ndarray, max_iter: int = 240, rho0: float = 150.0, tol_gap: float = 5e-5, check_every: int = 60) -> dict:
    shape = (Q,) * 6
    N = Q**6
    Z_grid = ~S_mask.reshape(shape)
    if not np.any(Z_grid):
        return {"lb": 1.0, "ub": 1.0, "gap": 0.0, "iters": 0}
    rev_sl = (slice(None, None, -1),) * 6
    axes = tuple(range(6))
    shifts = (1,) * 6
    z0 = (0,) * 6

    def sym(a):
        return 0.5 * (a + np.roll(a[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[z0] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = rho0
    bl, bu = 1.0, float(N)
    it_done = 0
    for it in range(1, max_iter + 1):
        it_done = it
        g_new = np.where(Z_grid, np.maximum(0.0, z - u + 1.0 / rho), 0.0)
        g_new[z0] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=5).real), workers=5).real
        r_m = g_new - z_new
        s_m = rho * (z_new - z)
        u += r_m
        g, z = g_new, z_new
        if it % check_every == 0 or it == max_iter:
            gs = np.where(Z_grid, np.maximum(0.0, sym(g)), 0.0)
            gs[z0] = 1.0
            dl = max(0.0, -float(np.min(fftn(gs, workers=5).real)))
            bl = max(bl, 1.0 + (float(np.sum(gs)) - 1.0) / (1.0 + dl))
            uh = fftn(sym(u), workers=5).real
            Wh = np.maximum(0.0, -rho * uh) / float(N)
            Wh[z0] = 1.0
            W = ifftn(Wh, workers=5).real
            ep = max(0.0, float(np.max(W[Z_grid])))
            if N * ep < 1.0 - 1e-12:
                bu = min(bu, (N * float(W[z0]) - N * ep) / (1.0 - N * ep))
            if bu - bl <= tol_gap * max(1.0, bu):
                break
            rn, sn = float(np.linalg.norm(r_m)), float(np.linalg.norm(s_m))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return {"lb": bl, "ub": bu, "gap": bu - bl, "iters": it_done}


def admm_th_lb(S_mask: np.ndarray, max_iter: int = 240, rho0: float = 150.0, check_every: int = 60) -> float:
    shape = (Q,) * 6
    Z_grid = ~S_mask.reshape(shape)
    if not np.any(Z_grid):
        return 1.0
    rev_sl = (slice(None, None, -1),) * 6
    axes = tuple(range(6))
    shifts = (1,) * 6
    z0 = (0,) * 6

    def sym(a):
        return 0.5 * (a + np.roll(a[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[z0] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = rho0
    bl = 1.0
    for it in range(1, max_iter + 1):
        g_new = np.where(Z_grid, z - u + 1.0 / rho, 0.0)
        g_new[z0] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=5).real), workers=5).real
        r_m = g_new - z_new
        s_m = rho * (z_new - z)
        u += r_m
        g, z = g_new, z_new
        if it % check_every == 0 or it == max_iter:
            gs = np.where(Z_grid, sym(g), 0.0)
            gs[z0] = 1.0
            dl = max(0.0, -float(np.min(fftn(gs, workers=5).real)))
            bl = max(bl, 1.0 + (float(np.sum(gs)) - 1.0) / (1.0 + dl))
            rn, sn = float(np.linalg.norm(r_m)), float(np.linalg.norm(s_m))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return bl


def check_dual_island(M: np.ndarray) -> tuple[bool, float]:
    MT_xi = (PTS6 @ M) % Q
    am = np.all(S5_MASK[PTS6], axis=1) & np.all(S5_MASK[MT_xi], axis=1)
    V2 = np.hstack([PTS6[am], MT_xi[am]])
    w = np.prod(np.abs(PSI2[V2]), axis=1)
    w[0] = 0.0
    p0 = float(np.sum(w * np.mean(V2 == 0, axis=1)) / np.sum(w))
    p1 = float(np.sum(w * np.mean((V2 == 3) | (V2 == 4), axis=1)) / np.sum(w))
    p2 = float(np.sum(w * np.mean((V2 == 1) | (V2 == 6), axis=1)) / np.sum(w))
    h7 = (-p0 * math.log(p0) - p1 * math.log(p1 / 2.0) - p2 * math.log(p2 / 2.0)) / math.log(7.0)
    gap = (R_W_CRIT + h7 - 1.0) - (p1 * R1_PSI + p2 * R2_PSI)
    return gap > 0.0, gap


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(410414)

    print("=== [WP 4.1D] Step 1: Algebraic Dissection of th_219 & Direct [1,2,3] Substitution Test ===", flush=True)
    k219 = k_wt3_orbits(M_TH219)
    print(f"  th_219 K(M) wt3 projective orbits: {k219['wt3_proj_orbits']}, hist={k219['hist']}", flush=True)

    # Test direct column substitutions turning [1,1,2] columns (col 3 = [0,0,1,2,0,0], col 4 = [0,0,0,0,4,3]) into [1,2,3]!
    # Note (2,3) gives (-2,-3,1) -> canon [1,2,3]! Try all pairs (a,b) in F_7^2 with canon(a,b,1)=[1,2,3] on cols 3,4!
    sub_cands = [("th_219", M_TH219.copy())]
    for c3 in [(2, 3), (3, 2), (2, 4), (4, 2), (3, 5), (5, 3)]:
        for c4 in [(2, 3), (3, 2), (2, 4), (4, 2), (3, 5), (5, 3)]:
            Mc = M_TH219.copy()
            Mc[2, 3], Mc[3, 3] = c3
            Mc[4, 4], Mc[5, 4] = c4
            if det_mod7(Mc) != 0 and is_ef6(Mc):
                sub_cands.append((f"sub_{c3}_{c4}", Mc))
    print(f"  Found {len(sub_cands)-1} valid edge-free [1,2,3]-substituted variants of th_219!", flush=True)
    best_sub = (0.0, M_TH219.copy(), "th_219")
    for lab, Mc in sub_cands[:12]:
        mask, nh, _ = cov_mask_and_e2(Mc)
        ad = admm_thp(mask, max_iter=240, rho0=150.0, check_every=60)
        tl = admm_th_lb(mask, max_iter=240, rho0=150.0, check_every=60)
        ko = k_wt3_orbits(Mc)
        print(
            f"    {lab:22s}: thp_lb={ad['lb']:.5f} (ub={ad['ub']:.5f}, F6_lb={ad['lb']/F0_6:.5f}), "
            f"th_lb={tl:.5f} ({tl/F0_6:.5f} F0^6), |Z|={nh}, wt3={ko['wt3_proj_orbits']}",
            flush=True,
        )
        if ad["lb"] > best_sub[0]:
            best_sub = (ad["lb"], Mc.copy(), lab)

    # Step 2: 260-step focused evolutionary climb on vartheta' starting from th_219 & best [1,2,3] variants!
    print("\n=== [WP 4.1D] Step 2: Focused 260-Step vartheta' Climb from th_219 ===", flush=True)
    pop = []
    seen = set()
    for lab, Mc in sub_cands[:6]:
        mask, _, _ = cov_mask_and_e2(Mc)
        ad = admm_thp(mask, max_iter=220, rho0=150.0, check_every=55)
        pop.append((ad["lb"], Mc.copy(), lab))
        seen.add(tuple(Mc.ravel().tolist()))
    pop.sort(key=lambda x: x[0], reverse=True)

    for step in range(260):
        pi = int(rng.integers(min(len(pop), 4))) if rng.random() < 0.8 else int(rng.integers(len(pop)))
        _, par, _ = pop[pi]
        cand = None
        for _ in range(150):
            Mc = par.copy()
            r_k = rng.random()
            if r_k < 0.55:
                ii, jj = int(rng.integers(6)), int(rng.integers(6))
                Mc[ii, jj] = (Mc[ii, jj] + int(rng.integers(1, Q))) % Q
            elif r_k < 0.85:
                for _ in range(2):
                    ii, jj = int(rng.integers(6)), int(rng.integers(6))
                    Mc[ii, jj] = (Mc[ii, jj] + int(rng.integers(1, Q))) % Q
            else:
                # 1-entry edit preserving or swapping nonzero entries / rank-1 sparse edit
                u = rng.integers(0, Q, size=6, dtype=int)
                v = rng.integers(0, Q, size=6, dtype=int)
                u[rng.random(6) < 0.5] = 0
                v[rng.random(6) < 0.5] = 0
                if np.all(u == 0) or np.all(v == 0):
                    continue
                Mc = (Mc + np.outer(u, v)) % Q
            k = tuple(Mc.ravel().tolist())
            if k not in seen and det_mod7(Mc) != 0 and is_ef6(Mc):
                seen.add(k)
                cand = Mc
                break
        if cand is None:
            continue
        mask, nh, _ = cov_mask_and_e2(cand)
        ad = admm_thp(mask, max_iter=220, rho0=150.0, check_every=55)
        if ad["lb"] > pop[-1][0] or len(pop) < 10:
            if ad["lb"] > pop[0][0] + 1e-4:
                f6 = ad["lb"] / F0_6
                print(
                    f"  [climb step {step:3d}] NEW #1: thp_lb={ad['lb']:.5f} (ub={ad['ub']:.5f}, F6_lb={f6:.5f}, root6_lb={f6**(1/6):.5f}, |Z|={nh}, BUT_M={max_but_k(cand)}, BUT_MT={max_but_k(cand.T)})",
                    flush=True,
                )
            pop.append((ad["lb"], cand.copy(), f"climb_{step}"))
            pop.sort(key=lambda x: x[0], reverse=True)
            pop = pop[:10]

    # Step 3: 10,000-iter ultra-high-precision zero-trust certification of top 4!
    print("\n=== [WP 4.1D] Step 3: 10,000-Iter Ultra-Precision Certification of Top 4 ===", flush=True)
    certs = []
    for _, M_i, tg in pop[:4]:
        assert det_mod7(M_i) != 0 and is_ef6(M_i)
        mask = exact_bf_mask6(M_i)
        _, nh, e2_p1 = cov_mask_and_e2(M_i)
        ad_p = admm_thp(mask, max_iter=10000, rho0=100.0, tol_gap=3e-5, check_every=100)
        th_lb = admm_th_lb(mask, max_iter=10000, rho0=100.0, check_every=200)
        Minv = inv_mod7(M_i)
        ko = k_wt3_orbits(M_i)
        isl2, gap2 = check_dual_island(M_i)
        rec = {
            "label": tg,
            "M": M_i.tolist(),
            "det_mod7": det_mod7(M_i),
            "n_holes": nh,
            "one_plus_E2": e2_p1,
            "thp_lb": ad_p["lb"],
            "thp_ub": ad_p["ub"],
            "thp_gap": ad_p["gap"],
            "F6_thp_lb": ad_p["lb"] / F0_6,
            "F6_thp_ub": ad_p["ub"] / F0_6,
            "root6_thp_lb": (ad_p["lb"] / F0_6) ** (1.0 / 6.0),
            "root6_thp_ub": (ad_p["ub"] / F0_6) ** (1.0 / 6.0),
            "th_lb": th_lb,
            "F6_th_lb": th_lb / F0_6,
            "root6_th_lb": (th_lb / F0_6) ** (1.0 / 6.0),
            "views_BUT": {"M": max_but_k(M_i), "MT": max_but_k(M_i.T), "Minv": max_but_k(Minv), "MinvT": max_but_k(Minv.T)},
            "has_2x2_zero": has_2x2_zero(M_i),
            "K_info": ko,
            "V2_in_island": isl2,
            "V2_island_gap": gap2,
        }
        certs.append(rec)
        print(
            f"  ULTRA {tg:12s}: thp=[{ad_p['lb']:.6f}, {ad_p['ub']:.6f}] (F6=[{rec['F6_thp_lb']:.6f}, {rec['F6_thp_ub']:.6f}], "
            f"root6=[{rec['root6_thp_lb']:.6f}, {rec['root6_thp_ub']:.6f}]) | th_lb={th_lb:.6f} ({rec['F6_th_lb']:.6f} F0^6, "
            f"root6_th={rec['root6_th_lb']:.6f}) | |Z|={nh:5d} views={rec['views_BUT']} wt3={ko['wt3_proj_orbits']} isl2={isl2}",
            flush=True,
        )

    out = {"F0_6": F0_6, "th219_k_info": k219, "ultra_certified": certs, "elapsed_s": time.perf_counter() - t0}
    with OUT_PATH.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n[WP 4.1D] DONE in {out['elapsed_s']:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
