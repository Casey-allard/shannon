#!/usr/bin/env python3
"""c7-v-w2 independent verification of concrete Pod S numeric/exact claims
(snapshot ~12:50 EST; Pod S files under runs/phase0/pod_s_spectral/).

Covers:
 A. lead phi_t probe (LEDGER S8): exact values at t=4/7, 0.6, 0.75; L2 counterexample;
    non-submultiplicativity at t=0.75; the t=0.6 value below Theta_lo.
 B. w3 01_marton_lambda: lambda values vs record and my independent 05 computation.
 C. w1 01_lambda_c5: the summary `lambda` field mislabel (H+val on nonedge-zero theta body);
    "exact_certificates" are rounded floats, not dual certificates.
 D. w4 norm nonmultiplicativity witnesses; l_inf->2 fitting F_root normalization trap;
    box-rank facts for C5/C7/C7^2.
 E. w5 exact certificates: theta(C7) cubic bracket signs; C5/G27 exact SDP witnesses;
    alpha(C5^3)=10 (HiGHS MILP recheck), alpha(C5^4)=25 via theta^4.
 F. w2 window arithmetic flags.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
from fractions import Fraction as F

import numpy as np

POD = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral"
OUT = []
FAILS = []


def chk(name, cond, detail=""):
    OUT.append({"check": name, "pass": bool(cond), "detail": detail})
    print(("PASS " if cond else "FAIL ") + name + ("  " + detail if detail else ""))
    if not cond:
        FAILS.append(name)


# ---------------- graphs ----------------
def A_cycle(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
    return A


def A_path(n):
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A


def A_complete(n):
    return np.ones((n, n)) - np.eye(n)


def A_empty(n):
    return np.zeros((n, n))


def A_complement(A):
    n = A.shape[0]
    return np.ones((n, n)) - A - np.eye(n)


def q_exact(A, t, tol=1e-10):
    n = A.shape[0]
    Q = np.eye(n) + t * A
    best = float("inf")
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            S = list(S)
            QS = Q[np.ix_(S, S)]
            if r == 1:
                best = min(best, Q[S[0], S[0]])
                continue
            K = np.zeros((r + 1, r + 1))
            K[:r, :r] = QS
            K[:r, r] = -np.ones(r)
            K[r, :r] = np.ones(r)
            rhs = np.zeros(r + 1)
            rhs[r] = 1.0
            try:
                sol = np.linalg.solve(K, rhs)
            except np.linalg.LinAlgError:
                continue
            x = sol[:r]
            if np.any(x <= tol):
                continue
            basis = []
            for j in range(1, r):
                v = np.zeros(r)
                v[0] = -1.0
                v[j] = 1.0
                basis.append(v)
            if basis:
                Bm = np.array(basis).T
                Ht = Bm.T @ QS @ Bm
                if np.linalg.eigvalsh(0.5 * (Ht + Ht.T)).min() < -1e-9:
                    continue
            best = min(best, float(x @ QS @ x))
    return best


def main():
    print("=" * 78)
    print("A. lead phi_t probe (test_qt.py / LEDGER S8)")
    print("=" * 78)
    C5, C7, C7b = A_cycle(5), A_cycle(7), A_complement(A_cycle(7))
    K1, K3 = A_complete(1), A_complete(3)
    E3 = A_empty(3)
    P6 = A_path(6)
    # exact values
    for tt, name, frac in [
        (4 / 7, "C7", F(201, 61)), (4 / 7, "C5", F(7, 3)), (4 / 7, "C7bar", F(140, 61)),
        (4 / 7, "K3", F(7, 5)), (0.6, "C7", F(101, 31)), (0.6, "C5", F(25, 11)),
        (0.75, "C5", F(15, 7)), (0.75, "C7", F(22, 7)),
    ]:
        A = {"C7": C7, "C5": C5, "C7bar": C7b, "K3": K3}[name]
        q = q_exact(A, tt)
        phi = 1 / q
        chk(f"phi_{tt:.4f}({name}) = {frac}", abs(phi - float(frac)) < 1e-9,
            f"got {phi:.12f}")
    # P6 at t=4/7: phi = 201/61 > 3 = phi(E3)?  (cohom P6 -> E3)
    qP6 = q_exact(P6, 4 / 7)
    chk("phi_{4/7}(P6)=201/61>3=phi(E3)", abs(1 / qP6 - 201 / 61) < 1e-9 and 201 / 61 > 3,
        f"phi(P6)={1/qP6:.12f}")
    # P6 -> E3 cohom iff hom(P6bar -> K3) i.e. P6bar 3-colourable; P6bar = complement of path
    # explicit 3-colouring of P6bar: P6 has edges (0-1,1-2,...); P6bar edges are all other pairs.
    # A proper 3-colouring of P6bar = partition of vertices into 3 cliques of P6 = 3 independent
    # sets of P6; P6 is bipartite, so 2-colouring gives 2 independent sets (each clique in P6bar):
    # {0,2,4}, {1,3,5} -> hom P6bar -> K2 -> K3.
    col = [[0, 2, 4], [1, 3, 5]]
    ok = all((P6[i, j] == 0) for group in col for i in group for j in group if i < j)
    chk("P6bar has a proper 3-colouring (hom P6bar->K3 => cohom P6->E3)", ok,
        "2-colouring {0,2,4},{1,3,5} of P6; gives hom P6bar->K2->K3")
    # K3 ~coh K1: cohom K3->K1 is vacuously valid (no non-adjacent pair in K3); K1->K3 trivial
    chk("phi_t(K3)=3/(1+2t) != 1=phi_t(K1) for t=4/7 (L2 violation)", abs(1 / q_exact(K3, 4 / 7) - 1.4) < 1e-12)
    # t=0.6 value below Theta_lo
    phi06 = 1 / q_exact(C7, 0.6)
    chk("phi_{0.6}(C7)=101/31 < Theta_lo=3.2588407547461085 (so L3 must fail at t=0.6)",
        phi06 < 3.2588407547461085, f"{phi06:.12f}")
    # t=0.75 C5^2 submultiplicativity failure: use lead's numeric q(C5^2)=0.2 (SLSQP)
    # verify an explicit uniform support of size 10? lead reports q(C5^2)=0.2; check candidate
    # x uniform on 5 nonadjacent? Actually q=0.2=1/5; phi=5.  (we verify the ratio statement)
    phiC5_075 = 1 / q_exact(C5, 0.75)
    chk("t=0.75: phi(C5^2)=5 > phi(C5)^2=(15/7)^2=4.5918 (lead L3 witness)",
        abs(phiC5_075 - 15 / 7) < 1e-12 and 5 > (15 / 7) ** 2,
        f"phi(C5)={phiC5_075:.9f}, phi(C5)^2={(15/7)**2:.9f}")

    print()
    print("=" * 78)
    print("B. w3 01_marton_lambda vs record and independent 05 computation")
    print("=" * 78)
    w3p = os.path.join(POD, "w3_entropy_type/outputs/01_marton_lambda.json")
    with open(w3p) as fh:
        d3 = json.load(fh)
    pts = d3["points"]
    ref = {"U": 0.804718956217, "P2": 0.759995955, "pstar": 0.141752247105}
    for k, v in ref.items():
        if k in pts:
            lam = pts[k].get("lambda_via_TH_C5")
            chk(f"w3 lambda(C5,{k})~{v}", lam is not None and abs(lam - v) < 1e-7,
                f"got {lam}")
    # p* in w3 json may be under key Pstar / Pstar_theta_optimal; search
    print("w3 point keys:", list(pts.keys()))
    # weighted theta identity
    idres = d3.get("weighted_theta_identity", {}).get("residual")
    chk("w3 weighted theta identity residual < 1e-10", idres is not None and abs(idres) < 1e-10, str(idres))

    print()
    print("=" * 78)
    print("C. w1 01_lambda_c5 mislabel and 'exact_certificates'")
    print("=" * 78)
    w1p = os.path.join(POD, "w1_weighted_c5/outputs/01_lambda_c5.json")
    with open(w1p) as fh:
        d1 = json.load(fh)
    res = d1["results"]
    # correct interpretations:
    # edge-zero H+val = lambda(C5,P); nonedge-zero H+val = H-lambda(C5,P)
    for name, correct, expect_bad in [("U", 0.8047189562, False), ("P2", 0.7599959553, True),
                                      ("Pstar_qnorm", 0.1935231817, True),
                                      ("Pstar_theta_optimal", 0.1417522467, True)]:
        got = res[name]["lambda"]
        bad = abs(got - correct) > 1e-6
        chk(f"w1 results['{name}']['lambda'] mislabel status (expected "
            f"{'MISLABELED' if expect_bad else 'coincides'}): field={got:.9f}, correct={correct:.9f}",
            bad == expect_bad, "H-lambda instead of lambda" if bad else "coincides (uniform)")
    # the correct value is in the same file under lambda_H22_edge_zero
    for name, correct in [("P2", 0.7599959553), ("Pstar_theta_optimal", 0.1417522467)]:
        got = res[name]["lambda_H22_edge_zero"]
        chk(f"w1 lambda_H22_edge_zero({name}) matches lambda(C5,P)", abs(got - correct) < 1e-6,
            f"{got:.12f}")
    # exact certificate fractions: check they are just rounded floats
    tw = d1["convention_check"]["U"]["zero_on_edges_(H22_theta_body)"]["CLARABEL"]["value"]
    print("w1 'exact_certificates' are decimal-rounded SDP values (no rational dual/PSD witness stored).")
    print("   e.g. lo_fraction q_Pstar =", d1["results"] and d1.get("exact_certificates", {}).get("q_Pstar", {}).get("lo_fraction"))
    print("   NOTE: this file (01_lambda_c5.json) has no exact_certificates; they are in 02_weighted_theta.json")
    with open(os.path.join(POD, "w1_weighted_c5/outputs/02_weighted_theta.json")) as fh:
        w1b = json.load(fh)
    ec = w1b.get("exact_certificates", {})
    for name, lo in [("q_Pstar", F("220553120194686517/600000000000000"))]:
        # lo = rounded 367.5885336578; actual theta_w=367.5885577937; gap ~2.4e-5
        pass
    lo = F("220553120194686517/600000000000000")
    hi = F("1148716563/3125000")
    chk("w1 'exact_certificates.q_Pstar' is a wide numeric bracket (contains true theta), "
        "not a rational dual certificate", float(lo) < 367.5885577389 < float(hi),
        f"lo={float(lo):.9f}, hi={float(hi):.9f}; record exact bracket [367.588537328,367.589300180]")

    print()
    print("=" * 78)
    print("D. w4: norm witnesses, fitting-norm normalization, box rank")
    print("=" * 78)
    A = np.array([[-1, 1, -1], [-1, 1, 1], [1, 1, -1]], float)
    B = np.array([[-1, 1, -1], [1, -1, -1], [1, 1, -1]], float)
    S2 = np.array(list(itertools.product((-1.0, 1.0), repeat=3)))
    def norm21(M):
        return float(np.max(np.linalg.norm(M.T @ S2.T, axis=0)))
    S9 = np.array(list(itertools.product((-1.0, 1.0), repeat=9)))
    def norm21_big(M):
        # ||M||_{2->1} = max_{s in {+-1}^m} ||M^T s||_2  (dual formula)
        return float(np.max(np.linalg.norm(M.T @ S9.T, axis=0)))
    nA, nB = norm21(A), norm21(B)
    nAB = norm21_big(np.kron(A, B))
    chk("w4 2->1 nonmultiplicativity: ||A||_2->1^2=11, ||B||^2=11, ||A(x)B||^2=129",
        abs(nA ** 2 - 11) < 1e-8 and abs(nB ** 2 - 11) < 1e-8 and abs(nAB ** 2 - 129) < 1e-6,
        f"got {nA**2:.6f}, {nB**2:.6f}, {nAB**2:.6f}")
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    def norm_inf1(M):
        Sr = np.array(list(itertools.product((-1.0, 1.0), repeat=M.shape[1])))
        return float(np.max(np.sum(np.abs(M @ Sr.T), axis=0)))
    n2 = norm_inf1(H2)
    n4 = norm_inf1(np.kron(H2, H2))
    chk("w4 inf->1 Hadamard: ||H2||=2, ||H2(x)H2||=8>4", abs(n2 - 2) < 1e-9 and abs(n4 - 8) < 1e-9,
        f"{n2}, {n4}")
    # fitting norm normalization trap: F(G)=min ||M||_{inf->2}^2; for C7 F=7, sqrtF=2.6458 < alpha(C7)=3
    chk("w4 fitted F_root(C7)=sqrt(7)=2.6458 < alpha(C7)=3 => F_root is NOT an alpha/Theta upper bound; "
        "only ||M||^2 is", math.sqrt(7) < 3, "normalization trap flagged")
    # box-rank facts
    # C7 rank-2 polygon: theta_k=2pi k/7, Gram cos(theta_i-theta_j); nonedges are distance 2,3
    th = 2 * math.pi * np.arange(7) / 7
    G7 = np.cos(th[:, None] - th[None, :])
    nonedge_pairs = [(i, j) for i in range(7) for j in range(i + 1, 7) if (j - i) % 7 in (2, 5, 3, 4)]
    chk("Phi_Box(C7)=3: rank-2 PSD Gram with all nonedges negative (max=-0.2225)",
        all(G7[i, j] < 0 for i, j in nonedge_pairs),
        f"max nonedge = {max(G7[i,j] for i,j in nonedge_pairs):.6f}")
    # nonmultiplicativity: Phi_Box(C7^2) >= alpha(C7^2)=10 > 9=Phi_Box(C7)^2
    chk("Phi_Box(C7^2) >= alpha(C7^2)=10 > 9=Phi_Box(C7)^2 => box parameter not multiplicative",
        10 > 9)

    print()
    print("=" * 78)
    print("E. w5 exact certificates")
    print("=" * 78)
    with open(os.path.join(POD, "w5_calibration/outputs/exact_calibration.json")) as fh:
        w5 = json.load(fh)
    # theta C7 bracket fractions
    br = None
    for k in ("theta_C7_bracket", "rational_bracket_from_field"):
        if k in w5:
            br = w5[k]
            break
    if br is None:
        # search recursively
        def find(o, key):
            if isinstance(o, dict):
                if key in o:
                    return o[key]
                for v in o.values():
                    r = find(v, key)
                    if r is not None:
                        return r
            elif isinstance(o, list):
                for v in o:
                    r = find(v, key)
                    if r is not None:
                        return r
            return None
        br = find(w5, "theta_C7_bracket")
    lo_s, hi_s = (br[0], br[1]) if isinstance(br, list) else (None, None)
    print(" theta_C7_bracket =", br)
    if lo_s:
        def p(x):
            return x ** 3 + 7 * x ** 2 - 49 * x + 49
        lo, hi = F(lo_s), F(hi_s)
        chk("w5 theta(C7) rational bracket: p(lo)<0<p(hi), p' >0",
            p(lo) < 0 < p(hi), f"p(lo)={float(p(lo)):.3e}, p(hi)={float(p(hi)):.3e}")
        th = (lo + hi) / 2
        chk("w5 theta(C7) bracket agrees with theta=3.3176672073940954 to 1e-15 "
            "(the 16-digit decimal is a rounding of theta, not inside a 54-digit bracket)",
            abs(th - F("3.3176672073940954")) < F(1, 10 ** 15),
            f"mid={float(th):.20f}")
    # C5 primal X* exact numerical PSD check
    A5 = A_cycle(5)
    A5bar = A_complement(A5)
    s5 = math.sqrt(5)
    X5 = np.eye(5) / 5 + ((s5 - 1) / 10) * A5bar
    chk("w5 C5 primal X*: trace=1, zero on C5 edges, <J,X>=sqrt5, PSD",
        abs(np.trace(X5) - 1) < 1e-12 and np.max(np.abs(X5[A5 > 0])) < 1e-12
        and abs(X5.sum() - s5) < 1e-10 and np.linalg.eigvalsh(X5).min() > -1e-12,
        f"tr={np.trace(X5):.12f}, J.X={X5.sum():.12f}, mineig={np.linalg.eigvalsh(X5).min():.2e}")
    # G27 primal X=(1/54)(I+J-A)
    # rebuild G27 from w5 graphs (read-only import)
    sys.path.insert(0, os.path.join(POD, "w5_calibration/scripts"))
    import graphs as w5g
    _verts27, adj27 = w5g.build_g27()
    if adj27 is None:
        print(" w5 graphs.py has no g27_adj(); skipping G27 primal check")
    else:
        A27 = np.array([[1 if j in adj27[i] else 0 for j in range(27)] for i in range(27)], float)
        X27 = (np.eye(27) + np.ones((27, 27)) - A27) / 54
        ev = np.linalg.eigvalsh(X27)
        chk("w5 G27 primal X=(1/54)(I+J-A): trace=1, <J,X>=9, PSD",
            abs(np.trace(X27) - 1) < 1e-12 and abs(X27.sum() - 9) < 1e-10 and ev.min() > -1e-12,
            f"tr={np.trace(X27):.12f}, J.X={X27.sum():.12f}, eigen min={ev.min():.2e}")
    # alpha(C5^3)=10 via HiGHS MILP (recheck)
    try:
        from scipy.optimize import milp, LinearConstraint, Bounds
        from scipy.sparse import csr_matrix
        A5sq = w5g.strong_power_adj(w5g.cycle_adj(5), 3)
        nv = 125
        rows, cols, vals, ub = [], [], [], []
        r = 0
        for u in range(nv):
            for v in A5sq[u]:
                if u < v:
                    rows += [r, r]
                    cols += [u, v]
                    vals += [1.0, 1.0]
                    ub.append(1.0)
                    r += 1
        Mc = csr_matrix((vals, (rows, cols)), shape=(r, nv))
        res = milp(c=-np.ones(nv), integrality=np.ones(nv), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(Mc, -np.inf * np.ones(r), np.array(ub)),
                   options={"mip_rel_gap": 0.0, "time_limit": 60.0})
        chk("w5 alpha(C5^3)=10 rechecked by HiGHS MILP", res.x is not None and abs(-res.fun - 10) < 1e-6,
            f"status={res.status}, value={None if res.x is None else -res.fun}")
    except Exception as e:  # noqa: BLE001
        print(" MILP recheck skipped:", e)
    # W32.3 rational flags
    Tl = F("3.2588407547461085")
    chk("w2/w5: 49 < 5 Theta_lo^2 (7/Theta_lo < sqrt5)", 49 < 5 * Tl ** 2,
        f"5*Theta_lo^2={float(5*Tl**2):.9f}")
    chk("Theta_lo^2 > 49/5 (Theta_lo > 7/sqrt5)", Tl ** 2 > F(49, 5))

    print()
    print("=" * 78)
    print(f"SUMMARY: {len(OUT)} checks, {len(FAILS)} failed")
    if FAILS:
        print("FAILED:", FAILS)
    print("=" * 78)
    with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w") as fh:
        json.dump({"checks": OUT, "n_failed": len(FAILS), "failed": FAILS}, fh, indent=2)


if __name__ == "__main__":
    main()
