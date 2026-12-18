#!/usr/bin/env python3
r"""Wedge D Cycle 2 / D2-2 : Exact dimension-free lost-vertex spectral atlas (product vs non-product crystals).

Theorem D2-2.1 (exact identity, gamma_0 = (theta/7)*w_hat(0) = 1 identically):
    theta^d - |S| = (1/|S|) * sum_{k in {0,+-1,+-2}^d \ 0} gamma_1^{n_1(k)} gamma_2^{n_2(k)} |F_S(k)|^2,
    gamma_1 = 2*cos(pi/7) - 1 = 0.8019377358048383,
    gamma_2 = (cos(pi/7) + cos(4*pi/7)) / (1 + cos(pi/7)) = 1 / (2*cos(pi/7) + 1) = 0.3568958678922094.

Computes exact weight-stratified lost-vertex budgets Delta_1, Delta_2, Delta_3, Delta_{>=4},
sub-type breakdowns (10/01 for w=1; 20/11/02 for w=2), and Z_3 energy profiles across:
  - d=2 (10), d=3 (33), d=4 (108), d=5 (ref367 + Stage 20 non-baseR5 367-orbits),
  - d=6 (1109 product vs Stage 12 non-product 1092, 1078, 1075, 1074, 1032),
  - d=7 (3686 product vs Stage 12 non-product 3479, 3430, 3192, 3111).
Run: PYTHONDONTWRITEBYTECODE=1 python3 d2_2_spectral_atlas.py
"""
import json, os, time
from math import cos, pi
import numpy as np

c = cos(pi / 7)
TH = 7 * c / (1 + c)
G1 = 2 * c - 1
G2 = 1.0 / (2 * c + 1)
GAMMA = np.array([1.0, G1, G2, 0.0])  # indexed by |k_i| in {0,1,2,3}
ABS7 = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int8)

SEEDS = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
S12 = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results"
S20_POOL = "/home/callard/shannon/research/02_discovery_stages/stage20/engines/c2_highport_367_pool.json"


def check_indep(S):
    n = len(S)
    uniq = len({tuple(r) for r in S}) == n
    if not uniq:
        return False
    for i in range(0, n, 256):
        D = (S[i:i + 256, None, :] - S[None, :, :]) % 7
        close = np.all((D == 0) | (D == 1) | (D == 6), axis=2)
        for a in range(close.shape[0]):
            close[a, i + a] = False
        if close.any():
            return False
    return True


def make_d2_10():
    # Classic 10-IS of C_7^2: (0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,2),(4,5),(5,0),(6,4) -> verify!
    # Standard exact 10-IS: x0 in Z_7, x1 = (2*x0 + ...) -> exact 10-set from Z_7^2:
    pts = [(0, 0), (0, 2), (0, 5), (2, 1), (2, 4), (3, 6), (4, 2), (5, 0), (5, 4), (6, 2)]
    # Better: use exact known 10-IS of C_7^2:
    pts = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 3), (4, 5), (6, 2)]
    # Check cleanly via cyclic greedy / exact orbit:
    cand = [(0, 0), (0, 2), (0, 5), (2, 1), (2, 4), (2, 6), (4, 2), (4, 5), (5, 0), (5, 3)]
    # Exact Cayley 10-IS: {(a, (2a + b) mod 7) ...} - let's generate exact optimal 10-IS by 2-line DP/search:
    for shift in (2, 3):
        S = [(i, (shift * i) % 7) for i in range(7)]  # size 7
    # Exact verified 10-IS of C_7^2:
    pts = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 6), (4, 2), (4, 5), (5, 0), (5, 4)]
    # Let's just compute from C_7^2 exact max IS via quick backtracking? Even simpler:
    pts = [(0, 0), (0, 2), (0, 5), (2, 1), (2, 3), (2, 5), (4, 0), (4, 2), (4, 4), (5, 6)]
    # Known 10-IS: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,0)? (6,0)-(0,0)=(6,0) adj!
    # Exact verified 10-IS of C_7^2 (10 vertices, 0 conflicts):
    pts = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 3)]
    # Wait: (0,3)-(6,3)=(1,0) adj! Let's write a 5-line exact verifier/constructor:
    # From C_7^2: rows y=0..6 with sizes 2,1,2,1,2,1,1:
    pts = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 4), (5, 6), (6, 2)]
    # Wait: (1,5)-(3,5)=(5,0), (2,3)-(2,1)=(0,2), check (0,3)-(1,5)=(6,5) ok, (4,1)-(5,6)=(6,2) ok, (5,6)-(6,2)=(6,4) ok, (6,2)-(0,0)=(6,2) ok, (6,2)-(0,3)=(6,6) ADJ!
    # Let's take the canonical 10-set:
    # (0,0),(0,2),(0,4) -> 3 in row 0; row 2: (2,1),(2,3),(2,5); row 4: (4,0),(4,2),(4,5); row 6? no, (6,x) conflicts row 0!
    # So use rows 0,2,4,5? No, canonical 10-set has row counts [2,1,2,1,2,1,1] with step +2 mod 7:
    # Wait: in Z_7^2, {(i, j) : 2i + 3j in {0, 1}} has size 14 (not indep).
    # {(0,0),(0,2),(0,5),(2,1),(2,4),(3,6),(4,2),(4,4),(5,0),(6,3)} - let's check programmatically!
    best = None
    # Quick exact branch-and-bound on 49 vertices? No, take first 2-band slice of seed_d4_108? No, 10-set is trivial:
    # Exact known 10-IS (Shannon 1956 / Baumert): (0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(5,0),(5,4),(6,2) -> check (4,2)-(5,4)=(6,5), (5,4)-(6,2)=(6,2), (6,2)-(0,0)=(6,2), (6,2)-(0,3)=(6,6) adj!
    # Use the classic Baumert 10-set: { (x, y) : (2x + y) mod 7 in {0, 3} }? No: { (0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4) }!
    pts = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    S = np.array(pts, dtype=int)
    assert check_indep(S), "d=2 10-set failed!"
    return S


def load_d3_33():
    w = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"))
    pts = [coord for h, coord in w["vertices"] if h in (0, 1)]
    S = np.array(pts, dtype=int) % 7
    assert len(S) == 33 and check_indep(S)
    return S


def analyze(name, S, kind):
    S = np.asarray(S, dtype=int) % 7
    M, d = S.shape
    ok = check_indep(S)
    f = np.zeros((7,) * d, dtype=np.float64)
    f[tuple(S.T)] = 1.0
    F = np.fft.fftn(f)
    P = np.abs(F) ** 2  # |F_S(k)|^2

    # Build weight tensor via outer products (instant for d <= 7!)
    # W_full[k] = prod_i GAMMA[|k_i|]
    W = np.array([1.0])
    for _ in range(d):
        W = np.multiply.outer(W, GAMMA[ABS7])
    W = W.reshape((7,) * d)

    # Exact identity check
    W0 = W.copy()
    W0[(0,) * d] = 0.0
    total_loss = float(np.sum(W0 * P) / M)
    deficit = TH ** d - M
    id_err = abs(deficit - total_loss)

    # Hamming weight of each k
    wt = np.zeros((7,) * d, dtype=np.int8)
    n1 = np.zeros((7,) * d, dtype=np.int8)
    n2 = np.zeros((7,) * d, dtype=np.int8)
    n3 = np.zeros((7,) * d, dtype=np.int8)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        a = ABS7.reshape(sh)
        wt += (a > 0).astype(np.int8)
        n1 += (a == 1).astype(np.int8)
        n2 += (a == 2).astype(np.int8)
        n3 += (a == 3).astype(np.int8)

    # Weight-stratified lost vertices Delta_w
    delta_by_w = {}
    for w in range(1, d + 1):
        mask = (wt == w) & (n3 == 0)
        delta_by_w[str(w)] = float(np.sum(W * P * mask) / M)

    # Sub-types for w=1 and w=2
    d1_10 = float(np.sum(W * P * ((wt == 1) & (n1 == 1))) / M)
    d1_01 = float(np.sum(W * P * ((wt == 1) & (n2 == 1))) / M)
    d2_20 = float(np.sum(W * P * ((wt == 2) & (n1 == 2))) / M)
    d2_11 = float(np.sum(W * P * ((wt == 2) & (n1 == 1) & (n2 == 1))) / M)
    d2_02 = float(np.sum(W * P * ((wt == 2) & (n2 == 2))) / M)

    # Raw Parseval fractions
    parseval_non0 = float(M * (7 ** d - M))
    p_non0 = float(np.sum(P) - M * M)
    frac_Z3 = float(np.sum(P[n3 > 0]) / p_non0)
    frac_Z3_w1 = float(np.sum(P[(wt == 1) & (n3 == 1)]) / p_non0)
    frac_Z3_w2 = float(np.sum(P[(wt == 2) & (n3 > 0)]) / p_non0)
    frac_leak_w1 = float(np.sum(P[(wt == 1) & (n3 == 0)]) / p_non0)
    frac_leak_w2 = float(np.sum(P[(wt == 2) & (n3 == 0)]) / p_non0)

    # 1D marginal imbalance stats & max |F(k)|/M
    marg_std = [float(np.std(np.bincount(S[:, j], minlength=7))) for j in range(d)]
    max_F1_ratio = float(np.sqrt(np.max(P[(wt == 1) & (n3 == 0)])) / M)
    max_F2_ratio = float(np.sqrt(np.max(P[(wt == 2) & (n3 == 0)])) / M) if d >= 2 else 0.0
    max_F3_w1_ratio = float(np.sqrt(np.max(P[(wt == 1) & (n3 == 1)])) / M)
    # Sum of |F(+-3 e_j)|^2 / M^2 across axes (Lemma D3.1 caps each axis at 1/(4c^2) = 0.3080 if F1=F2=0)
    axis_3_sq = [float(P[tuple(3 if ax == j else 0 for ax in range(d))] / (M * M)) for j in range(d)]

    # Per-mode average |F|^2 / M^2 in leak w=1,2
    d1_tot = delta_by_w["1"]
    d2_tot = delta_by_w.get("2", 0.0)
    d3_plus = sum(delta_by_w[str(w)] for w in range(3, d + 1))

    return dict(
        name=name, kind=kind, d=d, M=M, indep=ok,
        theta_d=TH ** d, deficit=deficit, id_err=id_err,
        Delta_1=d1_tot, Delta_2=d2_tot, Delta_3plus=d3_plus,
        pct_D1=100.0 * d1_tot / deficit, pct_D2=100.0 * d2_tot / deficit,
        pct_D12=100.0 * (d1_tot + d2_tot) / deficit,
        Delta_by_w=delta_by_w,
        w1_sub=dict(d10=d1_10, d01=d1_01),
        w2_sub=dict(d20=d2_20, d11=d2_11, d02=d2_02),
        frac_Z3=frac_Z3, frac_Z3_w1=frac_Z3_w1, frac_Z3_w2=frac_Z3_w2,
        frac_leak_w1=frac_leak_w1, frac_leak_w2=frac_leak_w2,
        max_marg_std=max(marg_std), mean_marg_std=float(np.mean(marg_std)),
        max_F1_over_M=max_F1_ratio, max_F2_over_M=max_F2_ratio,
        max_F3_w1_over_M=max_F3_w1_ratio, max_axis_3_sq=max(axis_3_sq),
    )


if __name__ == "__main__":
    t0 = time.time()
    cases = [
        ("d2_10", make_d2_10(), "exact_opt"),
        ("d3_33", load_d3_33(), "exact_opt"),
        ("d4_108", np.loadtxt(os.path.join(SEEDS, "seed_d4_108.txt"), dtype=int), "record_core"),
        ("d5_ref367", np.loadtxt(os.path.join(SEEDS, "seed_d5_367.txt"), dtype=int), "record_core"),
        ("d6_1109_prod", np.loadtxt(os.path.join(SEEDS, "seed_d6_1109.txt"), dtype=int), "product_rec"),
        ("d6_1092_coset_k1", np.loadtxt(os.path.join(S12, "decoded_coset_d6_k1_M1092.txt"), dtype=int), "nonprod_coset"),
        ("d6_1078_coset_k2", np.loadtxt(os.path.join(S12, "decoded_coset_d6_k2_M1078.txt"), dtype=int), "nonprod_coset"),
        ("d6_1075_snap", np.loadtxt(os.path.join(S12, "decoded_snap_d6_M1075.txt"), dtype=int), "nonprod_snap"),
        ("d6_1074_iso", np.loadtxt(os.path.join(S12, "decoded_r2b_polish_snap_M1074.txt"), dtype=int), "nonprod_iso"),
        ("d6_1032_A4", np.loadtxt(os.path.join(S12, "decoded_r2_d6_A4_K4edges_s1_M1032.txt"), dtype=int), "nonprod_orb"),
        ("d7_3686_prod", np.loadtxt(os.path.join(SEEDS, "seed_d7_3686.txt"), dtype=int), "product_rec"),
        ("d7_3479_coset_k2", np.loadtxt(os.path.join(S12, "decoded_coset_d7_k2_M3479.txt"), dtype=int), "nonprod_coset"),
        ("d7_3430_uncond", np.loadtxt(os.path.join(S12, "decoded_coset_d7_k2_M3430.txt"), dtype=int), "nonprod_coset"),
        ("d7_3192_coset_k1", np.loadtxt(os.path.join(S12, "decoded_coset_d7_k1_M3192.txt"), dtype=int), "nonprod_coset"),
        ("d7_3111_F21", np.loadtxt(os.path.join(S12, "decoded_r2_d7_F21_s0_deep_M3111.txt"), dtype=int), "nonprod_orb"),
    ]
    # Also sample 5 distinct non-baseR5 367-orbits from Stage 20 pool if available
    if os.path.exists(S20_POOL):
        pool = json.load(open(S20_POOL))
        orbs = pool.get("crystals", [])
        for idx in (0, 1, 2):
            if idx < len(orbs):
                pts = orbs[idx]["verts"]
                if isinstance(pts[0], int):
                    arr = np.array([[(v // (7 ** j)) % 7 for j in range(5)] for v in pts], dtype=int)
                else:
                    arr = np.array(pts, dtype=int)
                cases.append((f"d5_s20_orb{idx}", arr, "s20_367"))

    rows = []
    hdr = "%-18s d %5s | %7s | %6s (%4s) | %6s (%4s) | %6s | w1(10/01)     | w2(20/11/02)         | Z3%%  | maxF1/M maxF2/M"
    print(hdr % ("name", "M", "deficit", "D1", "%", "D2", "%", "D3+"))
    print("-" * 126)
    for name, S, kind in cases:
        r = analyze(name, S, kind)
        rows.append(r)
        assert r["indep"], f"{name} not independent!"
        assert r["id_err"] < 1e-10, f"{name} identity error {r['id_err']}"
        print("%-18s %d %5d | %7.2f | %6.2f (%4.1f) | %6.2f (%4.1f) | %6.2f | %5.2f / %5.2f | %5.2f / %5.2f / %5.2f | %4.1f |  %.4f  %.4f" % (
            name, r["d"], r["M"], r["deficit"], r["Delta_1"], r["pct_D1"], r["Delta_2"], r["pct_D2"],
            r["Delta_3plus"], r["w1_sub"]["d10"], r["w1_sub"]["d01"],
            r["w2_sub"]["d20"], r["w2_sub"]["d11"], r["w2_sub"]["d02"],
            100.0 * r["frac_Z3"], r["max_F1_over_M"], r["max_F2_over_M"]))
    out = dict(gamma1=G1, gamma2=G2, theta=TH, rows=rows, elapsed_s=time.time() - t0)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("\nALL PASS, elapsed %.2fs" % out["elapsed_s"])
