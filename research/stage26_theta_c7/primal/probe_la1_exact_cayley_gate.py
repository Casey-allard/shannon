"""
Stage 26 Cycle 1 — Frontier L-A1 Exact Minute-5 Kill Gate:
Exact Delsarte LP theta(Cay(Z_M, F)) + SA-Optimized Non-Bipartite Half-Cube-Free Superlattices
for d = 5, 6, 7.

Asymptotic Litmus Test:
If this succeeds, it finds a genuinely non-bipartite over-packed superlattice Gamma = Z_M * alpha
in (R/3.5Z)^d whose exact Cayley Lovasz theta(Cay(Z_M, F)) > 3.2588400662^d AND whose
non-convex hole-avoiding multi-lobe window W subset Z_M achieves |W| > 3.2588400662^d
(breaking Stage 25's convex Brunn-Minkowski 2^m obstruction and single-lattice ceilings).
"""
import math
import time
import numpy as np
from scipy.optimize import linprog

CERT_LB = 3.258840066218353


def conflict_set(M, g):
    d = len(g)
    ks = np.arange(1, M // 2 + 1, dtype=np.int64)
    # Vectorized mod check
    max7r = np.zeros(len(ks), dtype=np.int64)
    for gj in g:
        r = (ks * gj) % M
        r = np.minimum(r, M - r)
        v = 7 * r
        max7r = np.maximum(max7r, v)
    B_pos = ks[max7r < 2 * M]
    n_hc = int(np.sum(max7r < M))
    r_min = float(np.min(max7r)) / (2.0 * M)
    return B_pos, n_hc, r_min


def exact_delsarte_theta(M, B_pos):
    """Exact Lovasz theta of circulant Cay(Z_M, +-B_pos) via Delsarte cosine LP (HiGHS)."""
    half = M // 2
    nvars = half + 1
    c = np.zeros(nvars)
    c[0] = -1.0  # maximize u_0
    nrows = 1 + len(B_pos)
    A_eq = np.ones((nrows, nvars), dtype=np.float64)
    b_eq = np.zeros(nrows, dtype=np.float64)
    b_eq[0] = float(M)
    rs = np.arange(1, half + 1, dtype=np.float64)
    for idx, b in enumerate(B_pos):
        A_eq[idx + 1, 1:] = np.cos(2.0 * math.pi * float(b) * rs / float(M))
    res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if res.success:
        return float(-res.fun)
    return -1.0


def hoffman_bound(M, B_pos):
    if len(B_pos) == 0:
        return float(M), 0.0, 0.0
    a = np.zeros(M, dtype=np.float64)
    for b in B_pos:
        a[int(b)] = 1.0
        a[M - int(b)] = 1.0
    eigs = np.fft.rfft(a).real
    lam_max = float(eigs[0])
    lam_min = float(np.min(eigs[1:]))
    if lam_min >= 0:
        return float(M), lam_max, lam_min
    return float(M) / (1.0 - lam_max / lam_min), lam_max, lam_min


def sa_optimize_superlattice(d, M, n_steps=400, seed=42):
    """
    Directly optimize generator g in Z_M^d (with g[0]=1) via SA to MAXIMIZE Hoffman UB
    subject to halfcube=0 and low clique/triangle count, then check EXACT Delsarte LP theta!
    """
    rng = np.random.default_rng(seed)
    ks = np.arange(1, M // 2 + 1, dtype=np.int64)
    # Random warm-start: pick best of 800 random half-cube-free candidates (or lowest half-cube)
    best_g = None
    best_sc = -1e18
    for _ in range(1500):
        g = [1] + [int(x) for x in rng.integers(1, M, size=d - 1)]
        B_pos, n_hc, r_min = conflict_set(M, g)
        if n_hc > 0:
            sc = -1000.0 * n_hc - len(B_pos)
        else:
            hb, lmax, lmin = hoffman_bound(M, B_pos)
            # Penalize huge degree slightly to encourage clean sparse non-bipartite structure
            sc = hb
        if sc > best_sc:
            best_sc = sc
            best_g = g

    cur_g = list(best_g)
    cur_sc = best_sc
    for step in range(n_steps):
        cand = list(cur_g)
        j = int(rng.integers(1, d))
        if rng.random() < 0.5:
            cand[j] = int((cand[j] + rng.integers(-15, 16)) % M)
        else:
            cand[j] = int(rng.integers(1, M))
        if cand[j] == 0:
            cand[j] = 1
        B_pos, n_hc, r_min = conflict_set(M, cand)
        if n_hc > 0:
            sc = -1000.0 * n_hc - len(B_pos)
        else:
            hb, _, _ = hoffman_bound(M, B_pos)
            sc = hb
        T = 40.0 * math.exp(-3.5 * step / n_steps)
        if sc >= cur_sc or math.exp((sc - cur_sc) / max(T, 0.1)) > rng.random():
            cur_g = cand
            cur_sc = sc
            if sc > best_sc:
                best_sc = sc
                best_g = list(cand)
    B_pos, n_hc, r_min = conflict_set(M, best_g)
    hb, lmax, lmin = hoffman_bound(M, B_pos)
    th = exact_delsarte_theta(M, B_pos)
    return best_g, B_pos, n_hc, r_min, hb, th


def main():
    print("=== Stage 26 Cycle 1 — Frontier L-A1 Exact Delsarte LP Gate ===", flush=True)
    # 1. First check the two high-Hoffman superlattices from probe_la_rotating_phase_and_bohr.cpp!
    prev_cands = [
        (5, 1201, [1, 670, 624, 417, 96]),
        (6, 3803, [1, 2833, 1162, 522, 3169, 637]),
    ]
    print("\n--- Exact Delsarte LP on Previous High-Hoffman Half-Cube-Free Candidates ---", flush=True)
    for d, M, g in prev_cands:
        gate = CERT_LB ** d
        B_pos, n_hc, r_min = conflict_set(M, g)
        hb, _, _ = hoffman_bound(M, B_pos)
        th = exact_delsarte_theta(M, B_pos)
        print(f"  d={d}, M={M}, deg={2*len(B_pos)}, hc={n_hc}, r_min={r_min:.4f} | "
              f"Hoffman={hb:.2f} ({hb**(1/d):.5f}) | EXACT Delsarte theta={th:.4f} (rate={th**(1/d):.6f}) "
              f"vs Gate {gate:.2f} ({'PASS' if th > gate else 'FAIL'})", flush=True)

    # 2. SA-optimize non-bipartite prime superlattices directly for Hoffman -> check EXACT Delsarte LP!
    print("\n--- SA-Optimized Non-Bipartite Prime Superlattices (d=5, 6) ---", flush=True)
    configs = [
        (5, [751, 911, 1103, 1499]),
        (6, [2411, 2903, 3511, 4201]),
    ]
    for d, Ms in configs:
        gate = CERT_LB ** d
        print(f"\n[d={d}] Gate = {gate:.2f} (3.258840^{d})", flush=True)
        for M in Ms:
            t0 = time.time()
            g, B_pos, n_hc, r_min, hb, th = sa_optimize_superlattice(d, M, n_steps=300, seed=2600 + d * 100 + M)
            print(f"  M={M:4d} ({time.time()-t0:.1f}s): hc={n_hc}, deg={2*len(B_pos):3d}, r_min={r_min:.4f} | "
                  f"Hoffman={hb:7.2f} ({hb**(1/d):.5f}) | EXACT theta={th:7.3f} (rate={th**(1/d):.6f}) "
                  f"[{'*** PASS ***' if th > gate else 'FAIL'}] | g={g}", flush=True)

    # 3. Also test NON-CYCLIC (rank-2 / rank-3 over-packed lattices!) AND exact B_pos from
    #    a slightly shrunk optimal lattice? Wait: for d=5, what is exact Delsarte theta of
    #    the famous det=382 negacyclic lattice scaled by 2x (M = 764, or prime M = 761 / 769)
    #    or 3x (M = 1147) with exact half-cube-free property?!
    #    (Checking whether algebraic superlattices beat random SA!)
    print("\n--- Algebraic Over-Packed Prime Superlattices Near Multiples of 368/1198 ---", flush=True)
    # Test negacyclic roots g = [1, r, r^2, ..., r^{d-1}] mod M (where r^d = -1 mod M)!
    for d, M_lo, M_hi in [(5, 740, 1500), (6, 2400, 4800)]:
        gate = CERT_LB ** d
        best_th = 0.0
        best_info = None
        checked = 0
        for M in range(M_lo, M_hi):
            # Check primality quickly
            if M % 2 == 0 or M % 3 == 0:
                continue
            is_p = True
            for p in range(5, int(M ** 0.5) + 1, 2):
                if M % p == 0:
                    is_p = False
                    break
            if not is_p:
                continue
            # Check if (M - 1) is divisible by 2*d (so primitive 2d-th roots of unity exist mod M!)
            if (M - 1) % (2 * d) != 0:
                continue
            # Find all r with r^d == M - 1 mod M
            for r in range(2, M):
                if pow(r, d, M) == M - 1:
                    g = [pow(r, j, M) for j in range(d)]
                    B_pos, n_hc, r_min = conflict_set(M, g)
                    if n_hc > 0:
                        continue
                    checked += 1
                    hb, _, _ = hoffman_bound(M, B_pos)
                    if hb > best_th * 0.95 or hb > gate:
                        th = exact_delsarte_theta(M, B_pos)
                        if th > best_th:
                            best_th = th
                            best_info = (M, g, len(B_pos), r_min, hb, th)
        if best_info:
            M, g, nb, r_min, hb, th = best_info
            print(f"  d={d} Negacyclic Half-Cube-Free ({checked} checked): best M={M}, deg={2*nb}, r_min={r_min:.4f} | "
                  f"Hoffman={hb:.2f} | EXACT theta={th:.4f} (rate={th**(1/d):.6f}) vs Gate {gate:.2f} [{'*** PASS ***' if th > gate else 'FAIL'}]", flush=True)
        else:
            print(f"  d={d} Negacyclic Half-Cube-Free: 0 candidates in [{M_lo},{M_hi}]", flush=True)


if __name__ == "__main__":
    main()
