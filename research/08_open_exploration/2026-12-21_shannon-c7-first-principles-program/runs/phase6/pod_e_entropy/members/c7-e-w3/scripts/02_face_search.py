#!/usr/bin/env python3
"""Phase 6 (c7-e-w3): s=u1 face ker R_n cap Delta search and structure checks.

At s=u1, W_{u1}=vartheta^{-1}J+R, R>=0, R_n=W_{u1}^{ox n}-vartheta^{-n}J^{ox n}>=0,
and the face is ker R_n cap Delta; every point is a global minimiser at u1.
Fourier characterization: allowed modes are (0,...,0) and all modes with at least
one coordinate frequency +-3 (i.e. 3 or 4); all other Fourier coefficients vanish.
Sufficient floor: Delta_n >= ln(vartheta)/8 = 0.1499077359 (or q_x<=vartheta^{-n/8}).

The script:
  * checks the Fourier kernel characterization and residuals for known face points;
  * samples boundary face points from random kernel directions for n=2,3;
  * computes LP vertices of the n=2 face (random linear objectives) and their
    entropies/collisions;
  * reports min Delta, max q_x, min TRMI ratio and no counterexample if none.
Outputs outputs/02_face_search.json.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 * (1.0 / (2.0 * math.cos(math.pi / 7.0)) + 0.0)  # placeholder replaced below
TH = 7.0 / (1.0 + 2.0 * U1)


def mat(off):
    M = np.zeros((Q, Q))
    for i in range(Q):
        M[i, i] = 1.0
        M[i, (i + 1) % Q] = off
        M[i, (i - 1) % Q] = off
    return M


def tensor_W(n, s):
    W = np.array([[1.0]])
    M = mat(s)
    for _ in range(n):
        W = np.kron(W, M)
    return W


def a_matrix(n):
    A1 = mat(1.0) - np.eye(Q)
    A = np.zeros((Q ** n, Q ** n))
    for ax in range(n):
        term = np.array([[1.0]])
        for j in range(n):
            term = np.kron(term, A1 if j == ax else np.ones((Q, Q)))
        A += term
    return A


def face_stats(p, n, A=None, W=None):
    s = U1
    if W is None:
        W = tensor_W(n, s)
    if A is None:
        A = a_matrix(n)
    m = TH ** (-n)
    H = float(-np.sum(p[p > 1e-300] * np.log(p[p > 1e-300])))
    L = n * math.log(TH)
    nd = H - L
    Delta = nd / n
    qx = float(np.sum(p * p) / m)
    Qq = (p[:, None] * p[None, :] * W) / m
    Ea = float(np.sum(Qq * A))
    Lam = Ea / n
    Iq = n * Lam * math.log(s) - math.log(m)
    # RENYI(3/2)
    Wt = tensor_W(n, s ** 1.5)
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
    B = L + 2.0 * math.log(F)
    return dict(H=H, L=L, nDelta=nd, Delta=Delta, qx=qx, Lambda=Lam, Iq=Iq,
                TRMI_ratio=nd / Iq if Iq > 0 else None,
                D15=D15, RENYI15_ratio=8 * nd / D15,
                LP_margin=8 * nd - B,
                qx_threshold=TH ** (-n / 8.0),
                Delta_threshold=math.log(TH) / 8.0,
                Delta_ok=bool(Delta >= math.log(TH) / 8.0),
                qx_ok=bool(qx <= TH ** (-n / 8.0)))


# known face points p1,p2,p3
su = U1
den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
row = [r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]
p2 = np.array(row["p"], dtype=float); p2 /= p2.sum()
p3 = np.kron(p1, p2); p3 /= p3.sum()

# Fourier characterization check
def fourier_forbidden_max(p, n):
    F = np.fft.fftn(p.reshape((7,) * n))
    bad = 0.0
    for idx in np.ndindex((7,) * n):
        allowed = all(k == 0 for k in idx) or any(k in (3, 4) for k in idx)
        if not allowed:
            bad = max(bad, abs(F[idx]) / (7 ** n))
    return float(bad)


known = []
for nm, p, n in [("n1_vertex", p1, 1), ("n2_phase0_u1", p2, 2), ("n3_p1xp2", p3, 3)]:
    st = face_stats(p, n)
    W = tensor_W(n, U1)
    Rn = W - np.ones((7 ** n, 7 ** n)) / TH ** n
    resid = float(np.max(np.abs(Rn @ p)))
    st.update(name=nm, n=n, support_size=int(np.sum(p > 1e-12)), max_Rn_p=resid,
              max_abs_Wp_minus_m1=float(np.max(np.abs(W @ p - TH ** (-n)))),
              fourier_forbidden_max=fourier_forbidden_max(p, n))
    known.append(st)
    print("known", nm, "resid", "%.1e" % resid, "forbiddenF", "%.1e" % st["fourier_forbidden_max"],
          "Delta %.6f" % st["Delta"], "qx %.5f" % st["qx"], "TRMI %.5f" % st["TRMI_ratio"],
          "RENYI %.4f" % st["RENYI15_ratio"], "LPmargin %.4f" % st["LP_margin"])

# random boundary face samples via kernel of R_n
def kernel_and_R(n):
    W = tensor_W(n, U1)
    N = 7 ** n
    Rn = W - np.ones((N, N)) / TH ** n
    ev, evec = np.linalg.eigh(Rn)
    ker = evec[:, np.abs(ev) < 1e-8]
    return Rn, ker


def random_face_samples(n, nsamp, seed, reg=0.9):
    rng = np.random.default_rng(seed)
    Rn, ker = kernel_and_R(n)
    A = a_matrix(n)
    W = tensor_W(n, U1)
    p0 = np.ones(7 ** n) / 7 ** n
    stats = []
    for _ in range(nsamp):
        q = ker @ rng.normal(size=ker.shape[1])
        q = q - q.mean()
        neg = q < 0
        eps = np.min(p0[neg] / (-q[neg])) if np.any(neg) else 1.0
        eps *= reg
        p = p0 + eps * q
        if np.min(p) < -1e-11:
            continue
        p = np.clip(p, 0, None); p /= p.sum()
        st = face_stats(p, n, A=A, W=W)
        st["support_size"] = int(np.sum(p > 1e-10))
        stats.append(st)
    return stats


random_samples = {}
for n, nsamp, seed in [(2, 300, 7), (3, 80, 11)]:
    stats = random_face_samples(n, nsamp, seed)
    random_samples[str(n)] = dict(n=n, nsamp=nsamp, n_kept=len(stats),
                                  min_Delta=min(s["Delta"] for s in stats),
                                  max_qx=max(s["qx"] for s in stats),
                                  max_TRMI_ratio=max(s["TRMI_ratio"] for s in stats),
                                  min_TRMI_ratio=min(s["TRMI_ratio"] for s in stats),
                                  min_RENYI15_ratio=min(s["RENYI15_ratio"] for s in stats),
                                  min_LP_margin=min(s["LP_margin"] for s in stats),
                                  all_Delta_ok=all(s["Delta_ok"] for s in stats),
                                  all_qx_ok=all(s["qx_ok"] for s in stats))
    print("random face n=%d kept=%d minDelta=%.5f maxqx=%.5f minTRMI=%.5f" % (
        n, len(stats), random_samples[str(n)]["min_Delta"], random_samples[str(n)]["max_qx"],
        random_samples[str(n)]["min_TRMI_ratio"]))

# n=2 face LP vertices by random linear objectives
def n2_vertices(nobj=300, seed=1):
    rng = np.random.default_rng(seed)
    Rn, ker = kernel_and_R(2)  # ker dim25
    # p=B z, sum p=1; maximize g^T p
    B = ker
    oneB = B.sum(axis=0)
    A = a_matrix(2)
    W = tensor_W(2, U1)
    verts = {}
    for _ in range(nobj):
        g = rng.normal(size=49)
        res = linprog(c=-(g @ B), A_ub=-B, b_ub=np.zeros(49),
                      A_eq=oneB[None, :], b_eq=[1.0],
                      bounds=[(None, None)] * B.shape[1], method="highs")
        if not res.success:
            continue
        p = B @ res.x
        p[np.abs(p) < 1e-9] = 0.0
        key = tuple(np.round(p, 7))
        if key in verts:
            continue
        st = face_stats(p, 2, A=A, W=W)
        st["support_size"] = int(np.sum(p > 1e-9))
        st["max_atom"] = float(p.max())
        verts[key] = st
    arr = sorted(verts.values(), key=lambda s: s["Delta"])
    return dict(nobj=nobj, n_distinct_vertices=len(verts),
                min_Delta=arr[0]["Delta"] if arr else None,
                max_qx=max(s["qx"] for s in verts.values()),
                min_TRMI_ratio=min(s["TRMI_ratio"] for s in verts.values()),
                all_Delta_ok=all(s["Delta_ok"] for s in verts.values()),
                all_qx_ok=all(s["qx_ok"] for s in verts.values()),
                lowest_5=[dict(Delta=s["Delta"], qx=s["qx"], TRMI_ratio=s["TRMI_ratio"],
                               support_size=s["support_size"], max_atom=s["max_atom"])
                          for s in arr[:5]])


lp_vertices = n2_vertices()
print("n=2 LP vertices", lp_vertices["n_distinct_vertices"], "minDelta", lp_vertices["min_Delta"],
      "maxqx", lp_vertices["max_qx"], "allDeltaOk", lp_vertices["all_Delta_ok"], "allqxOk", lp_vertices["all_qx_ok"])

out = dict(constants=dict(u1=U1, vartheta=TH, ln_theta=math.log(TH),
                           Delta_threshold=math.log(TH) / 8.0,
                           qx_threshold_n1=TH ** (-1 / 8.0), qx_threshold_n2=TH ** (-2 / 8.0),
                           qx_threshold_n3=TH ** (-3 / 8.0)),
           known_face_points=known, random_samples=random_samples, lp_vertices_n2=lp_vertices)
with open(OUT / "02_face_search.json", "w") as f:
    json.dump(out, f, indent=1)
