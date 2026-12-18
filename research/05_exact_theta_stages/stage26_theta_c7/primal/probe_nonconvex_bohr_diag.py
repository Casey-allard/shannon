"""
Stage 26 Cycle 1 — Frontier L-A Diagnostic:
Non-Convex Multi-Lobe / Spectral Bohr Windows vs Stage 25 Convex-Window Brunn-Minkowski Penalty.

Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor
3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward by showing that replacing
convex 1-interval Bohr windows with non-convex multi-lobe / spectral acceptance windows W
breaks Stage 25's Brunn-Minkowski 2^m obstruction on over-packed continuous-torus
superlattices in (R/3.5Z)^d (escaping both convex doubling and single-lattice periodicity).
"""
import json
import math
import numpy as np
from scipy.optimize import linprog

CERT_LB = 3.258840066218353
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def get_conflict_set(M, g):
    """Exact conflict set B = {k in 1..M-1 : max_j dist_{R/3.5Z}(3.5*k*g_j/M) < 1}."""
    # Condition: for all j, min((k*g_j)%M, M - (k*g_j)%M) * 3.5 < M
    # i.e. 7 * min_mod < 2 * M
    thresh = 2 * M
    B = []
    d = len(g)
    for k in range(1, M):
        ok = True
        for gj in g:
            r = (k * gj) % M
            if r > M - r:
                r = M - r
            if 7 * r >= thresh:
                ok = False
                break
        if ok:
            B.append(k)
    return B


def circulant_analysis(d, M, g, convex_size):
    B = get_conflict_set(M, g)
    B_pos = [b for b in B if 2 * b < M]
    deg = len(B)
    # Exact eigenvalues of Cay(Z_M, B) via FFT
    a = np.zeros(M, dtype=np.float64)
    for b in B:
        a[b] = 1.0
    eigs = np.fft.rfft(a).real
    lam_max = eigs[0]
    lam_min = np.min(eigs[1:])
    best_freq = int(np.argmin(eigs[1:]) + 1)
    hoffman = M / (1.0 - lam_max / lam_min) if lam_min < 0 else float("inf")

    # Exact Delsarte LP for Lovasz theta of Cay(Z_M, B) (for M <= 15000)
    theta_exact = None
    if M <= 15000:
        # For circulant Cay(Z_M, B), Lovasz theta = max sum_{x} f(x) s.t. f(0)=1, f(b)=0 for b in B,
        # f(x)=f(-x), and DFT(f) >= 0.
        # Equivalently in frequency domain (dual): min c_0 s.t. F(0)=1, F(b) <= 0 for b in B?
        # Standard Delsarte-Lovasz primal:
        # variables: p_r >= 0 for r = 0..M//2 (Fourier weights of f, where f(x) = sum_r p_r cos(2pi r x / M))
        # wait: f(0) = sum_r p_r = 1 (normalize), then sum_x f(x) = M * p_0?
        # Wait: let g(x) = sum_{r=0}^{M-1} q_r e^{2pi i r x / M} with q_r = q_{M-r} >= 0, g(0) = 1, g(b) = 0 for b in B.
        # Actually Lovasz theta for Cayley graph on Z_M:
        # theta = min_c { c_0 : c_r >= 0, sum_r c_r = 1? }
        # Better: standard primal SDP reduces to LP on circulant:
        # max sum_{x=0}^{M-1} f(x) = M * hat_f(0) subject to:
        # f(0) = 1, f(b) = 0 for all b in B, and hat_f(r) >= 0 for all r.
        # Wait: in terms of y_r = M * hat_f(r) >= 0 (with y_r = y_{M-r}):
        # f(x) = (1/M) sum_{r=0}^{M-1} y_r cos(2pi r x / M).
        # Let u_0 = y_0, u_r = 2 y_r for 1 <= r <= (M-1)//2 (M odd).
        # Then f(x) = (1/M) * (u_0 + sum_{r=1}^{(M-1)//2} u_r cos(2pi r x / M)).
        # Constraints:
        #   f(0) = 1  => u_0 + sum u_r = M
        #   f(b) = 0 for all b in B_pos => u_0 + sum u_r cos(2pi r b / M) = 0
        #   u_r >= 0
        # Objective: maximize u_0!
        # Wait: for general Lovasz theta of Cayley graph, f(b) = 0 for edges b in B,
        # f(x) is UNCONSTRAINED on non-edges x not in B union {0}!
        # That's EXACTLY Lovasz theta!
        half = (M - 1) // 2
        nvars = half + 1
        c = np.zeros(nvars)
        c[0] = -1.0  # maximize u_0
        nrows = 1 + len(B_pos)
        A_eq = np.ones((nrows, nvars), dtype=np.float64)
        b_eq = np.zeros(nrows, dtype=np.float64)
        b_eq[0] = float(M)
        rs = np.arange(1, half + 1, dtype=np.float64)
        for idx, b in enumerate(B_pos):
            A_eq[idx + 1, 1:] = np.cos(2.0 * math.pi * b * rs / M)
        res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        if res.success:
            theta_exact = -res.fun

    # Check best multi-lobe 1-frequency Bohr window:
    # For each frequency w in 1..M//2, map k -> (w*k)%M in Z_M.
    # A multi-lobe window of k-intervals (or single threshold cos(2pi w k/M) > tau, or periodic mod P):
    # First check: single-cos threshold W(w, L) = {k : (w*k)%M < L} (note: in Z_M,
    # a 1-interval in w*k mod M IS a multi-lobe set in k when w > 1, wait: that's literally
    # 1D Meyer with multiplier c1 = w! Because c1*k mod M < W1!)
    # Check ALSO 2-lobe and greedy independent set directly on Cay(Z_M, B)!
    # Greedy / spectral-ordered MIS on Cay(Z_M, B)
    best_indep = 0
    best_method = ""

    # 1. Exact spectral ordering from best_freq (and top 5 most negative eigenvalues)
    neg_freqs = np.argsort(eigs[1:])[:5] + 1
    adj = [set((k + b) % M for b in B) for k in range(M)] if M <= 40000 else None

    if adj is not None:
        for wf in neg_freqs:
            # Order by cos(2pi wf k / M) descending (classic spectral rounding!)
            scores = np.cos(2.0 * math.pi * wf * np.arange(M) / M)
            order = np.argsort(-scores)
            used = bytearray(M)
            cnt = 0
            for u in order:
                u = int(u)
                if not used[u]:
                    cnt += 1
                    used[u] = 1
                    for v in adj[u]:
                        used[v] = 1
            if cnt > best_indep:
                best_indep = cnt
                best_method = f"spectral_cos(w={int(wf)})"

        # 2. Multi-frequency Fourier combo (top-3 negative eigenspace)
        if len(neg_freqs) >= 2:
            scores = sum(
                (-eigs[wf]) * np.cos(2.0 * math.pi * wf * np.arange(M) / M)
                for wf in neg_freqs[:3]
                if eigs[wf] < 0
            )
            order = np.argsort(-scores)
            used = bytearray(M)
            cnt = 0
            for u in order:
                u = int(u)
                if not used[u]:
                    cnt += 1
                    used[u] = 1
                    for v in adj[u]:
                        used[v] = 1
            if cnt > best_indep:
                best_indep = cnt
                best_method = "spectral_top3_combo"

        # 3. Also check shortest odd cycle / clique number of Cay(Z_M, B)
        # Check triangles: b1 + b2 == b3 mod M
        B_set = set(B)
        triangles = 0
        for b1 in B:
            for b2 in B:
                if (b1 + b2) % M in B_set:
                    triangles += 1
        triangles //= 6

        # 4. Exact small-cycle / greedy-1-2-swap local search for M <= 10000
        if M <= 10000:
            # Start from best spectral ordering and do (1,2)-swaps!
            wf = int(neg_freqs[0])
            scores = np.cos(2.0 * math.pi * wf * np.arange(M) / M)
            order = np.argsort(-scores)
            in_S = bytearray(M)
            conflict_cnt = [0] * M
            S_size = 0
            for u in order:
                u = int(u)
                if conflict_cnt[u] == 0:
                    in_S[u] = 1
                    S_size += 1
                    for v in adj[u]:
                        conflict_cnt[v] += 1
            # Improve via (1,2)-swaps
            improved = True
            while improved:
                improved = False
                for u in range(M):
                    if not in_S[u]:
                        continue
                    # Find neighbors of u with conflict_cnt == 1 (only blocked by u)
                    cands = [v for v in adj[u] if conflict_cnt[v] == 1]
                    if len(cands) >= 2:
                        # Check if any pair in cands is non-adjacent
                        found = None
                        for i in range(len(cands)):
                            ci = cands[i]
                            for j in range(i + 1, len(cands)):
                                cj = cands[j]
                                if cj not in adj[ci]:
                                    found = (ci, cj)
                                    break
                            if found:
                                break
                        if found:
                            # Remove u, add ci, cj
                            in_S[u] = 0
                            S_size -= 1
                            for w in adj[u]:
                                conflict_cnt[w] -= 1
                            for c_add in found:
                                in_S[c_add] = 1
                                S_size += 1
                                for w in adj[c_add]:
                                    conflict_cnt[w] += 1
                            improved = True
                            break
            if S_size > best_indep:
                best_indep = S_size
                best_method = "spectral+1_2_swap"
    else:
        triangles = -1

    gate = math.ceil(CERT_LB ** d)
    print(f"\n=== d={d}, M={M}, |B+|={len(B_pos)} (deg={deg}), Gate={gate} (3.25884^{d}={CERT_LB**d:.2f}) ===", flush=True)
    print(f"  B_pos[:12] = {B_pos[:12]}", flush=True)
    print(f"  Triangles per vertex = {triangles}", flush=True)
    print(f"  lam_max={lam_max:.4f}, lam_min={lam_min:.4f} (at w={best_freq})", flush=True)
    print(f"  Hoffman UB  = {hoffman:.4f} (rate = {hoffman**(1/d):.6f})", flush=True)
    if theta_exact is not None:
        print(f"  EXACT theta = {theta_exact:.4f} (rate = {theta_exact**(1/d):.6f})  vs Gate {gate} ({'PASS' if theta_exact >= gate else 'FAIL'})", flush=True)
    print(f"  Stage25 Convex 1D Meyer = {convex_size} (rate = {convex_size**(1/d):.6f})", flush=True)
    print(f"  Non-convex Multi-lobe   = {best_indep} [{best_method}] (rate = {best_indep**(1/d):.6f}, gain = {best_indep/convex_size:.3f}x)", flush=True)
    return {
        "d": d, "M": M, "deg": deg, "B_pos": B_pos, "triangles": triangles,
        "hoffman": hoffman, "theta_exact": theta_exact,
        "convex": convex_size, "nonconvex": best_indep, "method": best_method,
        "gate": gate,
    }


def main():
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c9_strike9c2_meyer_quasicrystal_out.json") as f:
        data = json.load(f)
    results = []
    for entry in data["dimensions"]:
        if entry["M"] > 40000:
            continue
        res = circulant_analysis(entry["d"], entry["M"], entry["g"], entry["size_1d_meyer"])
        results.append(res)

    # Verify independent set on d=6 if promising!
    print("\nSummary complete.", flush=True)


if __name__ == "__main__":
    main()
