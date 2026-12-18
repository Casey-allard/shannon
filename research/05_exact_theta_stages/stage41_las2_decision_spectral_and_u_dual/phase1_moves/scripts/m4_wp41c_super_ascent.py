r"""Stage 41 Phase 1 — Move 4 WP 4.1C: Focused Super-Ascent Testing Whether:
  (1) Schrijver vartheta'(G(M)) at r = 6 breaks strictly past vbar * F_0^4 = 12.898394
      (F6 > 0.853356, root6 > 0.973913), seeded from BOTH trkB_225 (12.898) and trkC1_212 (th >= 13.659);
  (2) Lovasz vartheta(G(M)) at r = 6 climbs past trkC1_212's 13.65882 (0.90367 F_0^6, root6 = 0.98325)
      toward 14.5..15.1149 = F_0^6!
  (3) Tight 6,000-iter dual+primal certification of trkC1_212, trkB_225, trkB_396, trkC2_187,
      plus exact check of whether trkB_225/396 admits a hidden block-UT permutation (P M Q or M^T)!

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
BUT_CEIL = VBAR7 * (F0**4)  # 12.89839389...
R_W_CRIT = 1.0 - math.log(TH7) / math.log(7.0)

A2_LOV = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
PSI2 = np.array([1.0 + 2.0 * A2_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
PSI2 /= PSI2[0]
R1_PSI = -math.log(abs(PSI2[3])) / math.log(7.0)
R2_PSI = -math.log(abs(PSI2[1])) / math.log(7.0)
S5_MASK = np.array([True, True, False, True, True, False, True], dtype=bool)

WP41B_IN = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
    "phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json"
)
OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
    "phase1_moves/scripts/m4_wp41c_super_ascent_out.json"
)

T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=int)
T6_NZ = np.delete(T6, 364, axis=0)
POWS6 = np.array([16807, 2401, 343, 49, 7, 1], dtype=int)
A_IND6 = np.zeros(7**6, dtype=float)
A_IND6[((T6 % Q) @ POWS6)] = 1.0
A_HAT6 = fftn(A_IND6.reshape((7,) * 6), workers=5)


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


def has_2x2_zero(M: np.ndarray) -> bool:
    for rows in combinations(range(6), 2):
        for cols in combinations(range(6), 2):
            if np.all(M[np.ix_(rows, cols)] == 0):
                return True
    return False


def max_but_k(M: np.ndarray) -> int:
    for k in range(5, 0, -1):
        for cols in combinations(range(6), k):
            nz = {r for c in cols for r in range(6) if M[r, c] % Q != 0}
            if len(nz) <= k:
                return k
    return 0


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


def admm_thp(S_mask: np.ndarray, max_iter: int = 240, rho0: float = 250.0, tol_gap: float = 1e-4, check_every: int = 40) -> dict:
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


def admm_th_lb(S_mask: np.ndarray, max_iter: int = 240, rho0: float = 250.0, check_every: int = 40) -> float:
    """Rigorous primal LB on Lovasz vartheta(Cay(F_7^6, S \\ {0})) (g free real on Z)."""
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
    pts = np.array(list(product(range(Q), repeat=6)), dtype=int)
    MT_xi = (pts @ M) % Q
    am = np.all(S5_MASK[pts], axis=1) & np.all(S5_MASK[MT_xi], axis=1)
    V2 = np.hstack([pts[am], MT_xi[am]])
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
    rng = np.random.default_rng(410413)
    with WP41B_IN.open("r", encoding="utf-8") as f:
        wp41b = json.load(f)

    by_lab = {c["label"]: np.array(c["M"], dtype=int) for c in wp41b["certified_r6_champions"]}
    M_212 = by_lab["trkC1_212"]
    M_240 = by_lab["trkC1_240"]
    M_225 = by_lab["trkB_225"]
    M_396 = by_lab["trkB_396"]
    M_187 = by_lab["trkC2_187"]

    # 1. Inspect hidden BUT on M, M^T, M^{-1}, M^{-T} for trkB_225, trkB_396, trkC1_212!
    print("=== [WP 4.1C] Step 1: 4-View BUT Symmetry Check & High-Precision Certification of Key Seeds ===", flush=True)
    seed_audit = {}
    for lab, M in [("trkB_225", M_225), ("trkB_396", M_396), ("trkC1_212", M_212), ("trkC2_187", M_187)]:
        Minv = inv_mod7(M)
        views = {
            "BUT_M": max_but_k(M),
            "BUT_MT": max_but_k(M.T),
            "BUT_Minv": max_but_k(Minv),
            "BUT_MinvT": max_but_k(Minv.T),
        }
        mask = exact_bf_mask6(M)
        ad_p = admm_thp(mask, max_iter=5000, rho0=250.0, tol_gap=5e-5, check_every=50)
        th_lb = admm_th_lb(mask, max_iter=2500, rho0=250.0, check_every=50)
        seed_audit[lab] = {
            "views": views,
            "thp_lb": ad_p["lb"],
            "thp_ub": ad_p["ub"],
            "F6_thp_lb": ad_p["lb"] / F0_6,
            "F6_thp_ub": ad_p["ub"] / F0_6,
            "th_lb": th_lb,
            "F6_th_lb": th_lb / F0_6,
            "th_root6_lb": (th_lb / F0_6) ** (1.0 / 6.0),
        }
        print(
            f"  {lab:10s}: views={views}, thp=[{ad_p['lb']:.5f}, {ad_p['ub']:.5f}] (F6=[{ad_p['lb']/F0_6:.5f}, {ad_p['ub']/F0_6:.5f}]), "
            f"th_lb={th_lb:.5f} (F6_th={th_lb/F0_6:.5f}, root6_th={(th_lb/F0_6)**(1/6):.5f})",
            flush=True,
        )

    # 2. Focused Ascent for BOTH Schrijver vartheta' (aiming > 12.8984!) AND Lovasz vartheta (aiming > 13.66 -> 15.115!)
    print("\n=== [WP 4.1C] Step 2: Dual-Objective Ascent (Breaking 12.8984 for vartheta' & Climbing vartheta > 13.66!) ===", flush=True)
    # Pool 1: Maximize vartheta' seeded from trkC1_212, trkC1_240, trkB_225, trkC2_187 (including non-BUT mutations!)
    pop_p = []
    seen_p = set()
    for lab, M in [("trkC1_212", M_212), ("trkC1_240", M_240), ("trkB_225", M_225), ("trkC2_187", M_187)]:
        mask, nh, _ = cov_mask_and_e2(M)
        ad = admm_thp(mask, max_iter=200, rho0=250.0, tol_gap=2e-3, check_every=50)
        pop_p.append((ad["lb"], M.copy(), lab))
        seen_p.add(tuple(M.ravel().tolist()))
    pop_p.sort(key=lambda x: x[0], reverse=True)

    for step in range(320):
        # 50% from top of pop_p, 50% specifically from high-theta trkC1_212 lineage (indices 1..end)
        pi = int(rng.integers(min(len(pop_p), 5))) if rng.random() < 0.7 else int(rng.integers(len(pop_p)))
        _, par, _ = pop_p[pi]
        cand = None
        for _ in range(120):
            M_c = par.copy()
            r_k = rng.random()
            if r_k < 0.40:
                ii, jj = int(rng.integers(6)), int(rng.integers(6))
                M_c[ii, jj] = (M_c[ii, jj] + int(rng.integers(1, Q))) % Q
            elif r_k < 0.75:
                for _ in range(2):
                    ii, jj = int(rng.integers(6)), int(rng.integers(6))
                    M_c[ii, jj] = (M_c[ii, jj] + int(rng.integers(1, Q))) % Q
            else:
                # 1-column or rank-1 shear mutation (can escape local BUT ridge!)
                u = rng.integers(0, Q, size=6, dtype=int)
                v = rng.integers(0, Q, size=6, dtype=int)
                if rng.random() < 0.5:
                    u[rng.random(6) < 0.5] = 0
                    v[rng.random(6) < 0.5] = 0
                if np.all(u == 0) or np.all(v == 0):
                    continue
                M_c = (M_c + np.outer(u, v)) % Q
            k = tuple(M_c.ravel().tolist())
            if k not in seen_p and det_mod7(M_c) != 0 and is_ef6(M_c):
                seen_p.add(k)
                cand = M_c
                break
        if cand is None:
            continue
        mask, nh, _ = cov_mask_and_e2(cand)
        ad = admm_thp(mask, max_iter=200, rho0=250.0, tol_gap=2e-3, check_every=50)
        if ad["lb"] > pop_p[-1][0] or len(pop_p) < 12:
            if ad["lb"] > pop_p[0][0] + 1e-4:
                f6 = ad["lb"] / F0_6
                print(
                    f"  [thp step {step:3d}] NEW #1: lb={ad['lb']:.5f} (ub={ad['ub']:.5f}, F6={f6:.5f}, root6={f6**(1/6):.5f}, "
                    f"|Z|={nh}, BUT_M={max_but_k(cand)}, BUT_MT={max_but_k(cand.T)})",
                    flush=True,
                )
            pop_p.append((ad["lb"], cand.copy(), f"thp_{step}"))
            pop_p.sort(key=lambda x: x[0], reverse=True)
            pop_p = pop_p[:12]

    # Pool 2: Maximize Lovasz vartheta(G(M)) directly from trkC1_212 (already >= 13.66 = 0.9037 F_0^6!)
    print("\n=== [WP 4.1C] Step 3: Direct Lovasz vartheta(G(M)) Ascent from trkC1_212 (250 evals) ===", flush=True)
    pop_t = [(seed_audit["trkC1_212"]["th_lb"], M_212.copy(), "trkC1_212")]
    seen_t = {tuple(M_212.ravel().tolist())}
    for step in range(250):
        pi = int(rng.integers(min(len(pop_t), 4)))
        _, par, _ = pop_t[pi]
        cand = None
        for _ in range(120):
            M_c = par.copy()
            if rng.random() < 0.55:
                ii, jj = int(rng.integers(6)), int(rng.integers(6))
                M_c[ii, jj] = (M_c[ii, jj] + int(rng.integers(1, Q))) % Q
            else:
                for _ in range(2):
                    ii, jj = int(rng.integers(6)), int(rng.integers(6))
                    M_c[ii, jj] = (M_c[ii, jj] + int(rng.integers(1, Q))) % Q
            k = tuple(M_c.ravel().tolist())
            if k not in seen_t and det_mod7(M_c) != 0 and is_ef6(M_c):
                seen_t.add(k)
                cand = M_c
                break
        if cand is None:
            continue
        mask, nh, _ = cov_mask_and_e2(cand)
        tlb = admm_th_lb(mask, max_iter=220, rho0=250.0, check_every=55)
        if tlb > pop_t[-1][0] or len(pop_t) < 8:
            if tlb > pop_t[0][0] + 1e-3:
                f6t = tlb / F0_6
                print(
                    f"  [th  step {step:3d}] NEW #1: th_lb={tlb:.5f} (F6_th={f6t:.5f}, root6_th={f6t**(1/6):.5f}, "
                    f"|Z|={nh}, BUT_M={max_but_k(cand)}, BUT_MT={max_but_k(cand.T)}, z2x2={has_2x2_zero(cand)})",
                    flush=True,
                )
            pop_t.append((tlb, cand.copy(), f"th_{step}"))
            pop_t.sort(key=lambda x: x[0], reverse=True)
            pop_t = pop_t[:8]

    # Full certification of top 4 from pop_p and top 4 from pop_t!
    print("\n=== [WP 4.1C] Step 4: Full Zero-Trust Certification of Super-Ascent Champions ===", flush=True)
    certs = []
    c_seen = set()
    for src, pool in [("thp_ascent", pop_p[:4]), ("th_ascent", pop_t[:4])]:
        for _, M_i, tg in pool:
            k = tuple(M_i.ravel().tolist())
            if k in c_seen:
                continue
            c_seen.add(k)
            assert det_mod7(M_i) != 0 and is_ef6(M_i)
            mask = exact_bf_mask6(M_i)
            _, nh, e2_p1 = cov_mask_and_e2(M_i)
            ad_p = admm_thp(mask, max_iter=5000, rho0=250.0, tol_gap=5e-5, check_every=50)
            th_lb = admm_th_lb(mask, max_iter=3000, rho0=250.0, check_every=50)
            Minv = inv_mod7(M_i)
            isl2, gap2 = check_dual_island(M_i)
            rec = {
                "label": tg,
                "source": src,
                "M": M_i.tolist(),
                "n_holes": nh,
                "one_plus_E2": e2_p1,
                "thp_lb": ad_p["lb"],
                "thp_ub": ad_p["ub"],
                "F6_thp_lb": ad_p["lb"] / F0_6,
                "F6_thp_ub": ad_p["ub"] / F0_6,
                "root6_thp_lb": (ad_p["lb"] / F0_6) ** (1.0 / 6.0),
                "root6_thp_ub": (ad_p["ub"] / F0_6) ** (1.0 / 6.0),
                "th_lb": th_lb,
                "F6_th_lb": th_lb / F0_6,
                "root6_th_lb": (th_lb / F0_6) ** (1.0 / 6.0),
                "beats_BUT_128984_thp": ad_p["lb"] > BUT_CEIL + 1e-4,
                "beats_S41_11_thp": ad_p["lb"] / F0_6 > 0.85084,
                "views_BUT": {
                    "M": max_but_k(M_i),
                    "MT": max_but_k(M_i.T),
                    "Minv": max_but_k(Minv),
                    "MinvT": max_but_k(Minv.T),
                },
                "has_2x2_zero": has_2x2_zero(M_i),
                "V2_in_island": isl2,
                "V2_island_gap": gap2,
            }
            certs.append(rec)
            print(
                f"  CERT {tg:12s} ({src:10s}): thp=[{ad_p['lb']:.5f}, {ad_p['ub']:.5f}] "
                f"(F6=[{rec['F6_thp_lb']:.5f}, {rec['F6_thp_ub']:.5f}], root6=[{rec['root6_thp_lb']:.5f}, {rec['root6_thp_ub']:.5f}]) | "
                f"th_lb={th_lb:.5f} (F6_th={rec['F6_th_lb']:.5f}, root6_th={rec['root6_th_lb']:.5f}) | "
                f"|Z|={nh:5d} views={rec['views_BUT']} isl2={isl2}",
                flush=True,
            )

    out = {
        "constants": {"F0_6": F0_6, "BUT_vbar_F0_4": BUT_CEIL, "BUT_F6": BUT_CEIL / F0_6, "BUT_root6": (BUT_CEIL / F0_6) ** (1.0 / 6.0)},
        "seed_audit": seed_audit,
        "certified_champions": certs,
        "elapsed_s": time.perf_counter() - t0,
    }
    with OUT_PATH.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n[WP 4.1C] DONE in {out['elapsed_s']:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
