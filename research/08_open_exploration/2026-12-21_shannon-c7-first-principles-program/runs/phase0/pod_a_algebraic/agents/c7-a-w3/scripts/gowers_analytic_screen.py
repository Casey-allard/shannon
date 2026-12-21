#!/usr/bin/env python3
"""Gowers / analytic-rank screen for C5, C7 and their squares.

What is computed (all deterministic, exact linear-algebra/LP except where marked):

1. Delsarte / U^2 LP.  For G = Cay((Z/q)^d, S) (S={0,+-1}^d\\{0}) let
   w_xi = |hat 1_A(xi)|^2 >= 0 for an independent set A.  Then
       (1/N) sum_xi w_xi = |A|,    sum_xi w_xi chi_xi(h) = 0  (h in S\\{0}),
   which is precisely the U^2 (autocorrelation) information.  We solve this LP
   exactly (HiGHS) and recover the Delsarte bound, which equals vartheta(C_q)^d.
   Hence the entire U^2 / analytic-rank level-2 information collapses to theta.

2. Higher-order Gowers U^k statistics of indicators of maximum independent sets.
   U^2 is spectral; U^3 is not.  We compute U^2 and U^3 norms of 1_A for maximum
   independent sets (C7: {0,2,4}; C5: {0,2}; C7^2: an exact MILP 10-code),
   count 3-APs inside independent sets, and compare with random sets of the
   same density.  Conclusion: independence does not force small U^k (k>=3);
   independent sets can be additively structured (e.g. {0,2,4} is a 3-AP), so
   there is no inverse-theorem-style normalization from the independence law.

3. Analytic rank AR(T) = -log_q |bias(T)|, bias(T)=E_{x,y,z} exp(2*pi*i*T(x,y,z)/q)
   (Gowers-Wolf; Lovett: subrank/diagonal size <= AR(T)/AR(I_1)).
   For the natural closed-clique fitting tensor T_1(i,j,k)=1[pairwise equal or
   adjacent] on C_q, the x-expectation is 0 unless v(y,z)=0, where
       v_i(y,z) = sum_{j,k} T_1(i,j,k) y_j z_k,
   so bias(T_1) = E_{y,z}[v(y,z)=0] = (1/q^m) E_y [q^{nullity M(y)}] with
   M(y)_{ik}=sum_j T_1(i,j,k) y_j (q=5: exact enumeration; q=7: Monte-Carlo
   estimate with fixed seed, reported as numerical only).  We also compute the
   exact constant AR(I_1) = -log_q |1-(1-1/q)^2|.

Run:  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gowers_analytic_screen.py
"""
from __future__ import annotations

import json
import math
import random
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


# ----------------------------------------------------------------------------
# graphs
# ----------------------------------------------------------------------------
def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def max_independent_set(A: np.ndarray) -> tuple[int, list[int]]:
    n = A.shape[0]
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                r = np.zeros(n)
                r[i] = 1.0
                r[j] = 1.0
                rows.append(r)
    res = milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
               constraints=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows))))
    assert res.success, res.message
    x = np.round(res.x).astype(int)
    return int(x.sum()), [i for i in range(n) if x[i] == 1]


# ----------------------------------------------------------------------------
# Delsarte / U^2 LP
# ----------------------------------------------------------------------------
def group_add(a: int, b: int, q: int, d: int) -> int:
    out = 0
    for _ in range(d):
        out = out * q + ((a % q + b % q) % q)
        a //= q
        b //= q
    return out


def coords(x: int, q: int, d: int) -> list[int]:
    c = []
    for _ in range(d):
        c.append(x % q)
        x //= q
    return list(reversed(c))


def delsarte_lp(q: int, d: int) -> dict:
    """Delsarte LP in the form: variables v_xi = |hat 1_A(xi)|^2 / |A| >= 0;
    c(h)=(1/N)sum v_xi chi_xi(h)^*; c(0)=1; c(h)=0 on S\\{0}; maximize v_0.
    Then alpha(G) <= v_0 (Delsarte)."""
    N = q ** d
    S = []
    for idx in range(N):
        cc = coords(idx, q, d)
        if all(v in (0, 1, q - 1) for v in cc) and idx != 0:
            S.append(cc)
    Aeq = []
    beq = []
    xis = [coords(x, q, d) for x in range(N)]
    for h in S:
        row_c = np.zeros(N)
        row_s = np.zeros(N)
        for xidx, xi in enumerate(xis):
            phase = 2.0 * math.pi * sum(xi[t] * h[t] for t in range(d)) / q
            row_c[xidx] = math.cos(phase) / N
            row_s[xidx] = math.sin(phase) / N
        Aeq.append(row_c)
        beq.append(0.0)
        Aeq.append(row_s)
        beq.append(0.0)
    # c(0) = (1/N) sum_xi v_xi = 1
    row0 = np.ones(N) / N
    Aeq.append(row0)
    beq.append(1.0)
    c = np.zeros(N)
    c[0] = -1.0  # maximize v_0
    res = linprog(c, A_eq=np.array(Aeq), b_eq=np.array(beq),
                  bounds=[(0, None)] * N, method="highs")
    assert res.success, res.message
    return {
        "q": q, "d": d, "N": N, "n_S": len(S),
        "delsarte_bound_alpha": float(res.x[0]),
        "v0": float(res.x[0]),
    }


# ----------------------------------------------------------------------------
# Gowers U^2 and U^3 of a 0/1 indicator on a finite abelian group (Z/q)^d
# ----------------------------------------------------------------------------
def gowers_norms(ind: list[int], q: int, d: int) -> dict:
    N = q ** d
    f = np.zeros(N, dtype=float)
    for v in ind:
        f[v] = 1.0
    F = np.fft.fft(f)
    w = np.abs(F) ** 2
    # U^2^4 = (1/N^2) sum_xi |hat f(xi)|^4
    u2_4 = float(np.sum(w ** 2) / (N ** 2))
    u2 = u2_4 ** 0.25

    def gadd(a: int, b: int) -> int:
        ac = coords(a, q, d)
        bc = coords(b, q, d)
        out = 0
        for t in range(d):
            out = out * q + ((ac[t] + bc[t]) % q)
        return out

    Tlist = [np.array([gadd(x, h) for x in range(N)], dtype=np.int64) for h in range(N)]
    total = 0.0
    for h1 in range(N):
        t1 = Tlist[h1]
        for h2 in range(N):
            t2 = Tlist[h2]
            t12 = Tlist[gadd(h1, h2)]
            for h3 in range(N):
                t3 = Tlist[h3]
                t13 = Tlist[gadd(h1, h3)]
                t23 = Tlist[gadd(h2, h3)]
                t123 = Tlist[gadd(gadd(h1, h2), h3)]
                vals = f * f[t1] * f[t2] * f[t3] * f[t12] * f[t13] * f[t23] * f[t123]
                total += float(vals.sum())
    u3_8 = total / (N ** 4)
    u3 = u3_8 ** (1.0 / 8.0) if u3_8 > 0 else 0.0
    rho = len(ind) / N
    return {"N": N, "density": rho, "U2": u2,
            "U2_norm_over_L2": u2 / math.sqrt(rho),
            "U3": u3, "U3_norm_over_L2": u3 / math.sqrt(rho) if u3 > 0 else 0.0}


def count_3AP(ind: list[int], q: int, d: int) -> int:
    """Ordered triples (x,y,z) in A^3 with x+z = 2y coordinatewise (mod q)."""
    A = set(ind)
    cnt = 0
    for y in ind:
        yc = coords(y, q, d)
        for x in ind:
            xc = coords(x, q, d)
            zc = [(2 * yc[t] - xc[t]) % q for t in range(d)]
            z = 0
            for v in zc:
                z = z * q + v
            if z in A:
                cnt += 1
    return cnt


# ----------------------------------------------------------------------------
# analytic rank of the closed-clique fitting tensor
# ----------------------------------------------------------------------------
def analytic_rank_I1(q: int) -> dict:
    # bias(I_1) = (q^3-(q-1)^3 -(q-1)^2)/q^3 = (2q-1)/q^2
    bias = (2 * q - 1) / (q * q)
    ar = -math.log(bias) / math.log(q)
    formula = -math.log(1 - (1 - 1 / q) ** 2) / math.log(q)
    return {"q": q, "bias": bias, "AR_I1": ar, "closed_form": formula}


def ar_closed_clique_C5_exact() -> dict:
    q, d = 5, 1
    N = q
    A = build_cycle(q)
    T = np.zeros((q, q, q), dtype=np.int64)
    for i in range(q):
        for j in range(q):
            for k in range(q):
                ij = (i == j) or A[i, j]
                jk = (j == k) or A[j, k]
                ik = (i == k) or A[i, k]
                T[i, j, k] = 1 if (ij and jk and ik) else 0
    # bias = (1/q^q) sum_y q^{nullity M(y)}; enumerate all y in F_5^5 exactly
    total = 0
    ar_I1 = analytic_rank_I1(q)["AR_I1"]
    for yint in range(q ** q):
        yv = []
        z = yint
        for _ in range(q):
            yv.append(z % q)
            z //= q
        yv = np.array(yv, dtype=np.int64)
        M = np.einsum("j,ijk->ik", yv, T) % q
        # rank over F_q by exact Gaussian elimination
        Mm = M.copy()
        rank = 0
        for col in range(q):
            piv = -1
            for row in range(rank, q):
                if Mm[row, col] % q:
                    piv = row
                    break
            if piv < 0:
                continue
            Mm[[rank, piv]] = Mm[[piv, rank]]
            inv = pow(int(Mm[rank, col]) % q, -1, q)
            Mm[rank] = (Mm[rank] * inv) % q
            for row in range(q):
                if row != rank and Mm[row, col] % q:
                    Mm[row] = (Mm[row] - Mm[row, col] * Mm[rank]) % q
            rank += 1
        total += q ** (q - rank)
    bias = total / q ** (2 * q)
    ar = -math.log(bias) / math.log(q)
    return {"q": q, "exact_bias": bias, "AR_T1": ar, "AR_I1": ar_I1,
            "lovett_ratio_AR_over_AR_I1": ar / ar_I1, "alpha_C5": 2}


def ar_closed_clique_C7_sample(n_samples: int = 200000, seed: int = 20261221) -> dict:
    q = 7
    A = build_cycle(q)
    T = np.zeros((q, q, q), dtype=np.int64)
    for i in range(q):
        for j in range(q):
            for k in range(q):
                ij = (i == j) or A[i, j]
                jk = (j == k) or A[j, k]
                ik = (i == k) or A[i, k]
                T[i, j, k] = 1 if (ij and jk and ik) else 0
    rng = np.random.default_rng(seed)
    Y = rng.integers(0, q, size=(n_samples, q), dtype=np.int64)
    # M_n[i,k] = sum_j T[i,j,k] Y[n,j]
    M = np.einsum("nj,ijk->nik", Y, T, optimize=True) % q  # (n,q,q)
    # compute rank of each qxq matrix mod q, batched in chunks with python elimination
    def ranks_mod_batch(Mb: np.ndarray) -> np.ndarray:
        # Mb shape (n,q,q), values in 0..q-1. Exact vectorized elimination over rows? use loop over n
        out = np.zeros(Mb.shape[0], dtype=np.int64)
        for n in range(Mb.shape[0]):
            m = Mb[n].copy()
            r = 0
            for col in range(q):
                piv = -1
                for row in range(r, q):
                    if m[row, col] % q:
                        piv = row
                        break
                if piv < 0:
                    continue
                if piv != r:
                    m[[r, piv]] = m[[piv, r]]
                inv = pow(int(m[r, col]) % q, -1, q)
                m[r] = (m[r] * inv) % q
                for row in range(q):
                    if row != r and m[row, col] % q:
                        m[row] = (m[row] - m[row, col] * m[r]) % q
                r += 1
            out[n] = r
        return out
    ranks = np.concatenate([ranks_mod_batch(M[i:i + 5000]) for i in range(0, n_samples, 5000)])
    vals = q ** (q - ranks)
    mean = float(vals.mean())
    se = float(vals.std(ddof=1) / math.sqrt(n_samples))
    bias_est = mean / q ** q
    ar_est = -math.log(bias_est) / math.log(q)
    ar_I1 = analytic_rank_I1(q)["AR_I1"]
    # delta-method SE for AR: d/dbias (-ln bias/ln q) = -1/(bias ln q)
    ar_se = se / (q ** q) / (bias_est * math.log(q))
    return {
        "q": q, "n_samples": n_samples, "seed": seed,
        "mean_q_nullity": mean, "se_mean": se,
        "bias_est": bias_est, "AR_T1_est": ar_est, "AR_T1_est_se": ar_se,
        "AR_I1": ar_I1,
        "rank_histogram": {str(int(r)): int((ranks == r).sum()) for r in sorted(set(ranks.tolist()))},
        "status": "numerical Monte-Carlo estimate only",
    }


def main() -> None:
    out: dict = {}
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A25 = strong_product(A5, A5)
    A49 = strong_product(A7, A7)

    # 1. Delsarte / U^2 LP
    dl = {}
    for name, q, d in [("C5", 5, 1), ("C7", 7, 1), ("C5^2", 5, 2), ("C7^2", 7, 2)]:
        dl[name] = delsarte_lp(q, d)
    out["delsarte_U2_LP"] = dl

    # 2. maximum independent sets and Gowers statistics
    a5, I5 = max_independent_set(A5)
    a7, I7 = max_independent_set(A7)
    a25, I25 = max_independent_set(A25)
    a49, I49 = max_independent_set(A49)
    out["max_independent_sets"] = {
        "C5": {"alpha": a5, "set": I5},
        "C7": {"alpha": a7, "set": I7},
        "C5^2": {"alpha": a25, "set": I25},
        "C7^2": {"alpha": a49, "set": I49},
    }
    gn = {}
    for name, I, q, d, rng_seed in [
        ("C5", I5, 5, 1, 1), ("C7", I7, 7, 1, 2),
        ("C5^2", I25, 5, 2, 3), ("C7^2", I49, 7, 2, 4),
    ]:
        gn[name] = gowers_norms(I, q, d)
        gn[name]["n_ordered_3AP"] = count_3AP(I, q, d)
        # random control with same size
        rng = random.Random(rng_seed)
        rnd = rng.sample(range(q ** d), len(I))
        gn[name]["random_same_size"] = gowers_norms(rnd, q, d)
        gn[name]["random_n_ordered_3AP"] = count_3AP(rnd, q, d)
    out["gowers_stats"] = gn

    # 3. analytic rank
    out["analytic_rank_identity"] = {"C5": analytic_rank_I1(5), "C7": analytic_rank_I1(7)}
    out["analytic_rank_closed_clique_C5_exact"] = ar_closed_clique_C5_exact()
    out["analytic_rank_closed_clique_C7_sample"] = ar_closed_clique_C7_sample()

    # 4. theta anchors
    out["theta_anchors"] = {
        "vartheta_C5": math.sqrt(5.0),
        "vartheta_C7": 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)),
    }
    out["theta_anchors"]["vartheta_C7_sq"] = out["theta_anchors"]["vartheta_C7"] ** 2

    summary = {
        "delsarte_bounds": {k: v["delsarte_bound_alpha"] for k, v in dl.items()},
        "vartheta_anchors": out["theta_anchors"],
        "gowers": {k: {"U2": v["U2"], "U3": v["U3"], "density": v["density"],
                       "3AP": v["n_ordered_3AP"],
                       "random_U3": v["random_same_size"]["U3"],
                       "random_3AP": v["random_n_ordered_3AP"]} for k, v in gn.items()},
        "AR_T1_C5_exact": out["analytic_rank_closed_clique_C5_exact"],
        "AR_T1_C7_est": out["analytic_rank_closed_clique_C7_sample"],
    }
    out["summary"] = summary
    (OUT / "gowers_analytic_screen.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
