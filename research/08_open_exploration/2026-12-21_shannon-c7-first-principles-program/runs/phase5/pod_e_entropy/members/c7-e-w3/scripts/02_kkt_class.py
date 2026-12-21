#!/usr/bin/env python3
"""Phase 5 (c7-e-w3): KKT class (Wp=m on supp, >=m off supp) in the window.

Part A: exhaustive n=1 support enumeration (all 127 nonempty supports) at several
s values in [u1,1], with exact rational verification at s=3/5.
Part B: n=2,n=3 first-order KKT scan at s=3/5 WITHOUT any second-order filter
(uses read-only phase-0 w1 optimizer helpers), recording tangent curvature and
TRMI/RENYI(3/2)/RENYI-LP ratios.
Outputs outputs/02_kkt_class.json.
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog  # noqa: F401 (not used here; kept out)

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
W1S = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/scripts"
sys.path.insert(0, str(W1S))
from entropy_lib import tensor_W, features
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def mat(s):
    M = np.zeros((Q, Q))
    for i in range(Q):
        M[i, i] = 1.0
        M[i, (i + 1) % Q] = s
        M[i, (i - 1) % Q] = s
    return M


def stats_from_p(p, s, n, W=None, Wt=None, qx=None, Lam=None, m=None, H=None, nd=None):
    if W is None:
        W = tensor_W(s, n)
    if m is None:
        m = float(p @ (W @ p))
    if H is None:
        H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    L = -math.log(m)
    if nd is None:
        nd = H - L
    Delta = nd / n
    # Lambda, qx via features is expensive; caller may pass
    if qx is None or Lam is None:
        f = features(p, s, n)
        qx = f["qx"]
        Lam = f["Lambda"]
        Iq = f["Iq"]
    else:
        Iq = n * Lam * math.log(s) - math.log(m)
    if Wt is None:
        Wt = tensor_W(s ** 1.5, n)
    E15 = float(p @ (Wt @ p))
    D15 = 2.0 * math.log(E15 / (m ** 1.5))
    eta = 1.0 - qx
    if n == 1:
        F = qx + eta * math.sqrt(s)
    elif eta > 1e-300:
        mu = n * Lam / eta
        theta = min(1.0, max(0.0, (mu - 1.0) / (n - 1.0)))
        F = qx + eta * ((1.0 - theta) * math.sqrt(s) + theta * s ** (n / 2.0))
    else:
        F = 1.0
    B = L + 2.0 * math.log(F) if F > 0 else float("inf")
    return dict(m=m, H=H, L=L, nDelta=nd, Delta=Delta, Iq=Iq, qx=qx, Lambda=Lam,
                TRMI_ratio=nd / Iq if Iq > 0 else None,
                D15=D15, RENYI15_ratio=(8.0 * nd / D15) if D15 > 0 else None,
                F_n=F, B_LP=B, LP_margin=8.0 * nd - B)


# ---------------- Part A: exhaustive n=1 KKT supports ----------------
def n1_scan(s):
    W = mat(s)
    rows = []
    for mask in range(1, 1 << Q):
        supp = [i for i in range(Q) if (mask >> i) & 1]
        k = len(supp)
        WS = W[np.ix_(supp, supp)]
        A = np.zeros((k + 1, k + 1))
        b = np.zeros(k + 1)
        A[:k, :k] = WS
        A[:k, k] = -1.0
        A[k, :k] = 1.0
        b[k] = 1.0
        try:
            sol = np.linalg.solve(A, b)
        except np.linalg.LinAlgError:
            continue
        pS = sol[:k]
        m = sol[k]
        if np.min(pS) < -1e-10 or m <= 0:
            continue
        p = np.zeros(Q)
        p[supp] = pS
        g = W @ p
        if np.min(g - m) < -1e-9:
            continue
        # local curvature on tangent space
        U = np.linalg.svd(np.ones((1, k)))[2][1:].T
        eig_tan = float(np.linalg.eigvalsh(U.T @ WS @ U).min()) if k > 1 else float("inf")
        st = stats_from_p(p, s, 1, W=W)
        st.update(mask=mask, support=supp, support_size=k, eig_tan_min=eig_tan,
                  second_order_local=bool(eig_tan >= -1e-9))
        rows.append(st)
    rows.sort(key=lambda r: r["TRMI_ratio"])
    return dict(s=s, n_KKT=len(rows), n_second_order=sum(1 for r in rows if r["second_order_local"]),
                min_TRMI_ratio=min(r["TRMI_ratio"] for r in rows),
                min_RENYI15_ratio=min(r["RENYI15_ratio"] for r in rows),
                min_LP_margin=min(r["LP_margin"] for r in rows),
                n_TRMI_violations=sum(1 for r in rows if r["Delta"] < r["Iq"] / (8.0)) if False else sum(1 for r in rows if r["TRMI_ratio"] < 0.125),
                n_RENYI_violations=sum(1 for r in rows if r["RENYI15_ratio"] < 1.0),
                n_LP_violations=sum(1 for r in rows if r["LP_margin"] < 0),
                rows=rows)


n1 = []
for s in [U1, 0.56, 0.58, 0.6, 0.7, 1.0]:
    rec = n1_scan(s)
    n1.append(rec)
    print("n=1 s=%.4f KKT=%d secondorder=%d minTRMI=%.5f minRENYI=%.5f minLPmargin=%.4f viol=%d/%d/%d" % (
        s, rec["n_KKT"], rec["n_second_order"], rec["min_TRMI_ratio"], rec["min_RENYI15_ratio"],
        rec["min_LP_margin"], rec["n_TRMI_violations"], rec["n_RENYI_violations"], rec["n_LP_violations"]), flush=True)

# exact rational KKT verification at s=3/5
def exact_rat_scan(s_num=3, s_den=5):
    sF = Fraction(s_num, s_den)
    WF = [[Fraction(0)] * Q for _ in range(Q)]
    for i in range(Q):
        WF[i][i] = Fraction(1)
        WF[i][(i + 1) % Q] = sF
        WF[i][(i - 1) % Q] = sF
    valid = []
    for mask in range(1, 1 << Q):
        supp = [i for i in range(Q) if (mask >> i) & 1]
        k = len(supp)
        # solve (k+1)x(k+1) rational system
        A = [[WF[supp[i]][supp[j]] for j in range(k)] + [Fraction(-1)] for i in range(k)]
        A.append([Fraction(1)] * k + [Fraction(0)])
        b = [Fraction(0)] * k + [Fraction(1)]
        # gaussian elimination
        ok = True
        for col in range(k + 1):
            piv = None
            for rr in range(col, k + 1):
                if A[rr][col] != 0:
                    piv = rr
                    break
            if piv is None:
                ok = False
                break
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
            pv = A[col][col]
            A[col] = [x / pv for x in A[col]]
            b[col] = b[col] / pv
            for rr in range(k + 1):
                if rr != col and A[rr][col] != 0:
                    fac = A[rr][col]
                    A[rr] = [A[rr][j] - fac * A[col][j] for j in range(k + 1)]
                    b[rr] = b[rr] - fac * b[col]
        if not ok:
            continue
        pS = b[:k]
        m = b[k]
        if m <= 0 or any(x <= 0 for x in pS):
            continue
        p = [Fraction(0)] * Q
        for i, v in zip(supp, pS):
            p[i] = v
        g = [sum(WF[i][j] * p[j] for j in range(Q)) for i in range(Q)]
        if any(g[i] < m for i in range(Q)):
            continue
        valid.append(dict(mask=mask, support=supp, m=str(m), p=[str(x) for x in p]))
    return valid


rational_n1 = exact_rat_scan()
print("exact rational n=1 s=3/5 KKT supports:", len(rational_n1))

# ---------------- Part B: n=2,n=3 first-order KKT scan (no SOSC filter) ----------------
def kkt_scan(n, s, nrand, nsparse, seed, iters=4000):
    rng = np.random.default_rng(seed)
    W = tensor_W(s, n)
    Wt = tensor_W(s ** 1.5, n)
    N = 7 ** n
    starts = [rng.dirichlet(np.ones(N)) for _ in range(nrand)]
    for _ in range(nsparse):
        k = int(rng.integers(5, min(N, 250)))
        idx = rng.choice(N, size=k, replace=False)
        v = np.zeros(N)
        v[idx] = rng.dirichlet(np.ones(k))
        starts.append(v)
    res = {}
    for p0 in starts:
        p, _ = projected_gradient(W, p0, iters=iters)
        Sp, pf, m, on, sl, ok, log = polish_kkt(W, p)
        if not ok or on > 1e-8 or sl < -1e-8:
            continue
        lam = tangent_hessian_min(W, pf, Sp)
        key = tuple(Sp)
        if key not in res or m < res[key]["m"]:
            res[key] = dict(m=float(m), p=pf, S=Sp, eig_tan=float(lam[0]), eig_tan2=float(lam[1]))
    rows = []
    for d in res.values():
        st = stats_from_p(d["p"], s, n, W=W, Wt=Wt)
        st.update(support_size=len(d["S"]), eig_tan_min=d["eig_tan"],
                  second_order_local=bool(d["eig_tan"] >= -1e-7))
        rows.append(st)
    rows.sort(key=lambda r: r["TRMI_ratio"])
    return dict(n=n, s=s, n_distinct_KKT=len(rows),
                n_second_order=sum(1 for r in rows if r["second_order_local"]),
                n_saddles=sum(1 for r in rows if not r["second_order_local"]),
                min_TRMI_ratio=min(r["TRMI_ratio"] for r in rows),
                min_TRMI_ratio_saddles=min([r["TRMI_ratio"] for r in rows if not r["second_order_local"]] or [float("nan")]),
                min_RENYI15_ratio=min(r["RENYI15_ratio"] for r in rows),
                min_LP_margin=min(r["LP_margin"] for r in rows),
                n_TRMI_violations=sum(1 for r in rows if r["TRMI_ratio"] < 0.125),
                n_RENYI_violations=sum(1 for r in rows if r["RENYI15_ratio"] < 1.0),
                n_LP_violations=sum(1 for r in rows if r["LP_margin"] < 0),
                rows=rows)


kkt = []
for n, s, nr, ns, seed in [(2, 0.6, 100, 160, 101), (3, 0.6, 25, 45, 202)]:
    t0 = time.time()
    rec = kkt_scan(n, s, nr, ns, seed)
    rec["wall_seconds"] = round(time.time() - t0, 2)
    kkt.append(rec)
    print("n=%d KKT=%d secondorder=%d saddles=%d minTRMI=%.6f (saddles %.6f) minRENYI=%.6f minLPmargin=%.6f viol=%d/%d/%d wall=%.1fs" % (
        n, rec["n_distinct_KKT"], rec["n_second_order"], rec["n_saddles"],
        rec["min_TRMI_ratio"], rec["min_TRMI_ratio_saddles"], rec["min_RENYI15_ratio"],
        rec["min_LP_margin"], rec["n_TRMI_violations"], rec["n_RENYI_violations"],
        rec["n_LP_violations"], rec["wall_seconds"]), flush=True)

out = dict(n1=n1, n1_exact_rational_s3over5=rational_n1, kkt_n2_n3=kkt)
with open(OUT / "02_kkt_class.json", "w") as f:
    json.dump(out, f, indent=1)
