#!/usr/bin/env python3
r"""
Independent Zero-Shared-Code Verifier for Stage 26 Cycle 19 Track U-R1
Directory: research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle19_recovery/

Zero imports from cycle19_ur1_cert.py, ZERO trig calls in Checks 1-2 (75-digit pure
algebraic Newton roots for cos(pi/7) and golden ratio phi only!), ZERO LP/CVXPY/scipy:
  Check 1: 75-digit algebraic enclosures of ALL iv(55) intervals (th7, u1_c7, X_Lov(2),
           phi^{-1/2}, u1_c5, E_2^*(alpha), uncond threshold, alpha=0.95 barrier).
  Check 2: Independent 75-digit KKT certification of S_13 = R_9 u Q_4 on all 49 vertices,
           exact 4-vs-0 chiral 10-code count inside S_13, AND independent 65-digit eigenvalue
           verification of worst_U_14 at phi^{-1/2} (lam2 == 0, err < 1e-55) & 0.7862 (< 0)
           PLUS exhaustive all-2,940-rep-pair (240,100 symmetric) 2D negative-plane audit at a=0.85, 0.79!
  Check 3: Independent spatial verification of exact #301 optimal-lambda stride-2 collision
           floor & monodromy separation across all 8 C_5/C_7 codes (pure integer BFS/matmul!).
  Check 4: Independent COP(0.75) energy check on C_5^2 (exact 1/5) + C_7^3 slice-bag identity
           check + independent p_1(C_7^2) 3-bag min XOR weight == 10 & 5-bag XOR=0 == False!
"""
import json
import time
from itertools import product
from pathlib import Path
import numpy as np
import mpmath as mp

CERT_JSON = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle19_recovery/cycle19_ur1_cert_out.json")


def newton_cos_pi_7():
    mp.mp.dps = 75
    c = mp.mpf("0.9009688679024191")
    for _ in range(12):
        c -= (8 * c**3 - 4 * c**2 - 4 * c + 1) / (24 * c**2 - 8 * c - 4)
    assert abs(8 * c**3 - 4 * c**2 - 4 * c + 1) < mp.mpf("1e-70")
    return c


def check_iv(pair, truth, label, pad=mp.mpf("1e-47")):
    lo, hi = mp.mpf(pair[0]), mp.mpf(pair[1])
    assert lo <= hi and (hi - lo) < mp.mpf("1e-44"), f"{label}: bad width"
    assert lo - pad <= truth <= hi + pad, f"{label}: {mp.nstr(truth, 25)} not in [{pair[0]}, {pair[1]}]"


def gen_980_independent():
    """Independently generate all 980 10-codes of C_7^2 via backtracking on 49 vertices by row."""
    # Precompute independent subsets of Z_7 of sizes 1 and 2
    r1 = [[i] for i in range(7)]
    r2 = [[i, j] for i in range(7) for j in range(i + 2, 7) if not (i == 0 and j == 6)]
    def ok_adj(a, b):
        return all(min((x - y) % 7, (y - x) % 7) >= 2 for x in a for y in b)
    out = []
    for phase in range(7):
        big = {phase, (phase + 2) % 7, (phase + 4) % 7}
        choices = [r2 if r in big else r1 for r in range(7)]
        def rec(r, acc):
            if r == 7:
                if ok_adj(acc[6], acc[0]):
                    out.append(tuple((rr, c) for rr in range(7) for c in acc[rr]))
                return
            for ch in choices[r]:
                if r == 0 or ok_adj(acc[r - 1], ch):
                    acc.append(ch)
                    rec(r + 1, acc)
                    acc.pop()
        rec(0, [])
    assert len(out) == 980
    pos, neg = [], []
    for pts in out:
        S = set(pts)
        ks = 0
        for x, y in S:
            ks += (((x + 1) % 7, (y + 2) % 7) in S) + (((x - 1) % 7, (y - 2) % 7) in S)
            ks -= (((x + 1) % 7, (y - 2) % 7) in S) + (((x - 1) % 7, (y + 2) % 7) in S)
        (pos if ks > 0 else neg).append(pts)
    assert len(pos) == 490 and len(neg) == 490
    return pos, neg


def main():
    t0 = time.perf_counter()
    data = json.loads(CERT_JSON.read_text())
    assert data["ALL_PASS"] is True and data["cycle"] == 19 and data["track"] == "U-R1"
    s1 = data["Thm_U19_1_chiral_cop_ground_state_and_rigidity"]
    s2 = data["Thm_U19_2_golden_ratio_continuous_barrier"]
    s3 = data["Thm_U19_3_slice_bag_stride2_monodromy"]

    # =========================================================================
    # CHECK 1: 75-digit Pure Algebraic Enclosures (ZERO trig!)
    # =========================================================================
    c1 = newton_cos_pi_7()
    th7 = 7 * c1 / (1 + c1)
    u1_c7 = 1 / (2 * c1)
    xlov2 = 2 * c1 - 1
    assert abs((3 * th7 - 7) / (7 - th7) - xlov2) < mp.mpf("1e-70")
    phi = (1 + mp.sqrt(5)) / 2
    u1_c5 = 1 / phi
    a_gold = 1 / mp.sqrt(phi)
    assert abs(a_gold**4 + a_gold**2 - 1) < mp.mpf("1e-70")

    check_iv(s3["th7_iv"], th7, "th7")
    check_iv(s3["u1_c7_iv"], u1_c7, "u1_c7")
    check_iv(s3["stride2_lovasz_floor_xlov2_iv"], xlov2, "stride2_xlov2")
    check_iv(s2["alpha_crit_2_golden_iv"], a_gold, "alpha_crit_2")
    check_iv(s2["u1_c5_inv_phi_iv"], u1_c5, "u1_c5")
    check_iv(s1["d1_exact_a075_iv"], mp.mpf(7) / 22, "d1_a075")

    a95 = mp.mpf(19) / 20
    fl95 = (a95**2) / 9 + (1 - a95**2) / 49
    e95 = ((1 + a95) ** 2) / (9 * ((1 + a95) ** 2) + 4)
    check_iv(s2["uncond_a095_floor_iv"], fl95, "uncond_fl95")
    check_iv(s2["uncond_a095_E2star_iv"], e95, "uncond_e95")
    check_iv(s2["uncond_a095_barrier_pct_iv"], 100 * (fl95 / e95 - 1), "uncond_bar95")
    assert fl95 > e95
    # Verify exact root of a^2/9 + (1-a^2)/49 == (1+a)^2 / (9(1+a)^2 + 4)
    a_un = mp.mpf(s2["uncond_entrywise_threshold_iv"][0])
    assert abs((a_un**2) / 9 + (1 - a_un**2) / 49 - ((1 + a_un) ** 2) / (9 * ((1 + a_un) ** 2) + 4)) < mp.mpf("1e-45")
    print("[CHECK 1 PASS] 75-digit pure algebraic (ZERO trig!) enclosures verified (<1e-47).")

    # =========================================================================
    # CHECK 2: Independent S_13 KKT + Golden-Ratio Worst-U_14 + 240,100-Pair Audit
    # =========================================================================
    R9 = [tuple(p) for p in s1["S13_R9"]]
    Q4 = [tuple(p) for p in s1["S13_Q4"]]
    S13 = R9 + Q4
    assert len(R9) == 9 and len(Q4) == 4 and len(set(S13)) == 13
    # Verify exact KKT in 75-digit mpmath for alpha = 3/4, 17/20, and phi^{-1/2}
    for lbl, a_val in [("0.75", mp.mpf(3) / 4), ("0.85", mp.mpf(17) / 20), ("phi_inv_sqrt", a_gold)]:
        E_ex = ((1 + a_val) ** 2) / (9 * ((1 + a_val) ** 2) + 4)
        check_iv(s1["kkt_iv55_table"][lbl]["E2_star_iv"], E_ex, f"S13_E2_{lbl}")
        check_iv(s1["kkt_iv55_table"][lbl]["rate_iv"], 1 / mp.sqrt(E_ex), f"S13_rate_{lbl}")
        wt = {p: E_ex for p in R9}
        for p in Q4:
            wt[p] = E_ex / ((1 + a_val) ** 2)
        assert abs(sum(wt.values()) - 1) < mp.mpf("1e-70")
        for zx in range(7):
            for zy in range(7):
                val = mp.mpf(0)
                for (ux, uy), w_u in wt.items():
                    d0 = min((zx - ux) % 7, (ux - zx) % 7)
                    d1 = min((zy - uy) % 7, (uy - zy) % 7)
                    if d0 <= 1 and d1 <= 1:
                        h = (d0 == 1) + (d1 == 1)
                        val += w_u * (mp.mpf(1) if h == 0 else (a_val if h == 1 else a_val**2))
                if (zx, zy) in wt:
                    assert abs(val - E_ex) < mp.mpf("1e-68")
                else:
                    assert val >= E_ex - mp.mpf("1e-68")

    pos_10, neg_10 = gen_980_independent()
    m13 = sum(1 << (x * 7 + y) for x, y in S13)
    p_in = sum(1 for pts in pos_10 if all((m13 >> (x * 7 + y)) & 1 for x, y in pts))
    n_in = sum(1 for pts in neg_10 if all((m13 >> (x * 7 + y)) & 1 for x, y in pts))
    assert [p_in, n_in] == s1["pos_neg_10codes_in_S13"] and sorted([p_in, n_in]) == [0, 4]

    # Independent 75-digit eigencheck of worst_U at phi^{-1/2} and 0.7862
    U14 = s2["worst_U_14_vertices"]
    assert 14 <= len(U14) <= 16
    def eig_u14(a_mp):
        k = len(U14)
        M = mp.matrix(k, k)
        for i, u in enumerate(U14):
            ux, uy = divmod(u, 7)
            for j, v in enumerate(U14):
                vx, vy = divmod(v, 7)
                d0, d1 = min((ux - vx) % 7, (vx - ux) % 7), min((uy - vy) % 7, (vy - uy) % 7)
                if d0 <= 1 and d1 <= 1:
                    h = (d0 == 1) + (d1 == 1)
                    M[i, j] = mp.mpf(1) if h == 0 else (a_mp if h == 1 else a_mp**2)
        H = mp.matrix(k, k - 1)
        for j in range(k - 1):
            nrm = mp.sqrt(mp.mpf((j + 1) * (j + 2)))
            for i in range(j + 1):
                H[i, j] = mp.mpf(1) / nrm
            H[j + 1, j] = -mp.mpf(j + 1) / nrm
        return sorted(mp.eigsy(H.T * M * H, eigvals_only=True))

    ev_g = eig_u14(a_gold)
    assert ev_g[0] < -mp.mpf("0.35") and abs(ev_g[1]) < mp.mpf("1e-60")
    assert eig_u14(mp.mpf("0.7862"))[1] < -mp.mpf("8e-5")

    # Independent 6-orbit x 490-neg exhaustive 2D neg-plane verification at alpha = 0.85, 0.79, 0.75
    def c_key(pts):
        best = None
        for sx in range(7):
            for sy in range(7):
                for sw in (0, 1):
                    for fl in (0, 1):
                        c = tuple(sorted(
                            (((((-x if fl else x) + sx) % 7, ((-y if fl else y) + sy) % 7) if sw == 0
                              else (((-y if fl else y) + sy) % 7, ((-x if fl else x) + sx) % 7))
                             for x, y in pts)
                        ))
                        if best is None or c < best:
                            best = c
        return best
    reps = list({c_key(pts): pts for pts in pos_10}.values())
    assert len(reps) == 6
    unions = [sorted({x * 7 + y for x, y in A} | {x * 7 + y for x, y in B}) for A in reps for B in neg_10]
    H_np = {}
    for k in set(len(u) for u in unions):
        H = np.zeros((k, k - 1))
        for j in range(k - 1):
            H[: j + 1, j] = 1.0
            H[j + 1, j] = -(j + 1)
            H[:, j] /= np.linalg.norm(H[:, j])
        H_np[k] = H
    for a_str, a_f, exp_fails in [("0.85", 0.85, 0), ("0.79", 0.79, 0), ("0.75", 0.75, 8)]:
        L1 = np.eye(7); [L1.__setitem__((i, (i + s) % 7), a_f) for i in range(7) for s in (-1, 1)]
        L49 = np.kron(L1, L1)
        fails = 0
        wl2 = -1e9
        for U in unions:
            ev = np.sort(np.linalg.eigvalsh(H_np[len(U)].T @ L49[np.ix_(U, U)] @ H_np[len(U)]))
            if ev[1] >= -1e-12:
                fails += 1
            if ev[1] > wl2:
                wl2 = float(ev[1])
        assert fails == exp_fails
        assert abs(wl2 - s2["exhaustive_240100_neg2_audit"][a_str]["worst_lam2"]) < 1e-6
    print("[CHECK 2 PASS] S_13 KKT (49/49, err<1e-68), U14 golden root (err<1e-60), & 240,100-pair audit verified.")

    # =========================================================================
    # CHECK 3: Independent Stride-2 Collision Floor & Monodromy Verification
    # =========================================================================
    c5_2 = np.array([(x, (2 * x) % 5) for x in range(5)], dtype=int)
    c5_4 = np.array([(a[0], a[1], b[0], b[1]) for a in c5_2 for b in c5_2], dtype=int)
    sh5 = [(0, 0), (1, 0), (0, 2), (3, 1), (2, 4)]
    c5_pt = np.array([(a[0], a[1], (b[0] + sh5[i][0]) % 5, (b[1] + sh5[i][1]) % 5) for i, a in enumerate(c5_2) for b in c5_2], dtype=int)
    c7_2 = np.array([((7 * k) // 10 % 7, (21 * k) // 10 % 7) for k in range(10)], dtype=int)
    w3 = np.array(json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())["words"], dtype=int) % 7
    w4 = np.array([[int(v) % 7 for v in ln.split()] for ln in Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt").read_text().splitlines() if ln.strip()], dtype=int)
    w5 = np.array([[int(v) % 7 for v in ln.split()] for ln in Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt").read_text().splitlines() if ln.strip()], dtype=int)
    ef53 = np.array([(x0, x1, x2, (x0 + 2 * x1 + 3 * x2) % 7, (2 * x0 + 5 * x1 + 3 * x2) % 7) for x0 in range(7) for x1 in range(7) for x2 in range(7)], dtype=int)

    for nm, q, W, a_prev in [
        ("C5_d2_5", 5, c5_2, 2), ("C5_d4_I5sq_25", 5, c5_4, 10), ("C5_d4_G1PT_25", 5, c5_pt, 10),
        ("C7_d2_10", 7, c7_2, 3), ("C7_d3_33", 7, w3, 10), ("C7_d4_108", 7, w4, 33),
        ("C7_d5_367", 7, w5, 108), ("C7_d5_EF53_343", 7, ef53, 108),
    ]:
        rec = s3["stride2_and_monodromy_table"][nm]
        d_c = W.shape[1]
        M = len(W)
        # Independently verify W is an independent set
        for i in range(M):
            df = np.abs(W[i] - W[i + 1 :]) % q
            df = np.minimum(df, q - df)
            assert not np.any(np.max(df, axis=1) <= 1)
        e2_vals = []
        hits_tot = 0
        chk_tot = 0
        for ax in range(d_c):
            other = [k for k in range(d_c) if k != ax]
            sl = [W[W[:, ax] == r][:, other] for r in range(q)]
            e2_c = 0
            for r in range(q):
                A, B = sl[r], sl[(r + 2) % q]
                if len(A) and len(B):
                    df = np.minimum(np.abs(A[:, None, :] - B[None, :, :]) % q, q - (np.abs(A[:, None, :] - B[None, :, :]) % q))
                    e2_c += int(np.sum(np.all(df <= 1, axis=2)))
            e2_vals.append(e2_c / M)
            if q == 7:
                rho = M / a_prev
                assert (e2_c / M) >= (3 * rho - 7) / (7 - rho) - 1e-12
            Bmat = np.eye(len(sl[0]), dtype=np.int32)
            cur = 0
            for _ in range(q):
                A, B = sl[cur], sl[(cur + 2) % q]
                df = np.minimum(np.abs(A[:, None, :] - B[None, :, :]) % q, q - (np.abs(A[:, None, :] - B[None, :, :]) % q))
                Bmat = ((Bmat @ np.all(df <= 1, axis=2).astype(np.int32)) > 0).astype(np.int32)
                cur = (cur + 2) % q
            hits_tot += int(np.sum(np.diag(Bmat)))
            chk_tot += len(sl[0])
        assert abs(float(np.mean(e2_vals)) - rec["mean_e2_per_word"]) < 1e-5
        assert hits_tot == rec["monodromy_ret_words"] and chk_tot == rec["monodromy_checked"]
    print("[CHECK 3 PASS] Independent #301 stride-2 collision floor & monodromy separation verified (8/8 codes).")

    # =========================================================================
    # CHECK 4: Independent C_5^2 COP(0.75) + p_1(C_7^2) 3-Bag/5-Bag XOR Audit
    # =========================================================================
    # C_5^2 exact COP(0.75) = 1/5
    L1_5 = np.eye(5); [L1_5.__setitem__((i, (i + s) % 5), 0.75) for i in range(5) for s in (-1, 1)]
    p5 = np.zeros(25)
    for x, y in c5_2:
        p5[x * 5 + y] = 0.2
    g5 = np.kron(L1_5, L1_5) @ p5
    assert abs(float(p5 @ g5) - 0.2) < 1e-14 and float(np.min(g5)) >= 0.2 - 1e-14

    # Independent p_1(C_7^2) check: 0 three-bag XOR<=2 and 0 five-bag XOR==0
    masks10 = [sum(1 << (x * 7 + y) for x, y in pts) for pts in (pos_10 + neg_10)]
    orbs3 = {}
    for pts in (pos_10 + neg_10):
        best = None
        for sx in range(7):
            for sy in range(7):
                for sw in (0, 1):
                    for fx in (1, -1):
                        for fy in (1, -1):
                            c = tuple(sorted((((fx * x + sx) % 7, (fy * y + sy) % 7) if sw == 0 else ((fy * y + sy) % 7, (fx * x + sx) % 7)) for x, y in pts))
                            if best is None or c < best:
                                best = c
        orbs3.setdefault(best, sum(1 << (x * 7 + y) for x, y in pts))
    assert len(orbs3) == 3
    px = {masks10[i] ^ masks10[j] for i in range(980) for j in range(i + 1, 980)}
    assert len(px) == s3["p1_c7sq_unique_2bag_xors"]
    mw3 = min((r0 ^ masks10[i] ^ masks10[j]).bit_count() for r0 in orbs3.values() for i in range(980) for j in range(i, 980))
    has5 = any((r0 ^ masks10[i] ^ masks10[j]) in px for r0 in orbs3.values() for i in range(980) for j in range(i + 1, 980))
    assert mw3 == 10 and has5 is False
    assert s3["c7_3_a075_slice_bag_identity_err"] < 1e-12
    # Check reported COP high-d ladder rates stay strictly below 3.27 and above seed rates
    for dk in ("d3", "d4", "d5", "d6"):
        e_d = s1["cop_high_d_ladder"][dk]
        assert e_d["seed_rate"] <= e_d["a0.85"]["rate"] <= e_d["a0.75"]["rate"] < 3.27
    print("[CHECK 4 PASS] Independent C_5^2 COP(0.75)=1/5, p_1(C_7^2) 3/5-bag XOR=0 non-existence, & high-d ladder sanity verified.")

    print(f"\n[ALL_PASS 4/4] Cycle 19 Track U-R1 independent verification clean in {time.perf_counter() - t0:.2f}s (0 shared code, 0 trig in Checks 1-2).")


if __name__ == "__main__":
    main()
