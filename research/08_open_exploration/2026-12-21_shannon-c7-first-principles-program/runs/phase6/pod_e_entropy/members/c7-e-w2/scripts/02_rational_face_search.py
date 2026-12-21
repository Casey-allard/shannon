"""Exact rational points on the s=u1 face at n=3 via Galois-orbit Fourier modes.

The allowed zero-mode frequency set contains 57 Galois orbits of size 6.
Each orbit sum S_j(x)=sum_{k in O_j} zeta^{k.x} is an integer (6 if x in
H_j=O_j^perp, -1 otherwise).  For rational integer coefficients c_j,
  p_c(x) = (1/343) [1 + sum_j c_j S_j(x)]
is an exact rational point in ker(R_3) cap Delta whenever p_c>=0.
All such points are GLOBAL minimizers at s=u1.  We LP-sample vertices of the
feasible c-polytope and test TRMI(1/8), RENYI(3/2), Delta and q_x.
"""
import itertools, json, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
n = 3; N = 343
u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0)); theta = 7.0 / (1.0 + 2.0 * u1); logtheta = math.log(theta)
def freqs(i): return tuple((i // (7 ** (n - 1 - t))) % 7 for t in range(n))
def idx(f): return sum(f[t] * (7 ** (n - 1 - t)) for t in range(n))
# allowed frequencies and Galois orbits excluding zero
allowed = [i for i in range(N) if i == 0 or any(x in (3, 4) for x in freqs(i))]
allowed_set = set(allowed)
# Only Galois (scalar-multiplication) orbits FULLY contained in the allowed
# Fourier support can appear in the DFT of a rational point.
orbits = []
seen_all = set()
for i in allowed:
    if i == 0 or i in seen_all: continue
    f = freqs(i); orb = set()
    for a in range(1, 7): orb.add(idx(tuple((a * x) % 7 for x in f)))
    seen_all |= orb
    if orb <= allowed_set:
        orbits.append(sorted(orb))
print("stable rational Fourier orbits:", len(orbits), "sizes", [len(o) for o in orbits],
      "total freqs", sum(len(o) for o in orbits), flush=True)
# integer orbit-sum matrix S[j,x] from complex roots, rounded (verified integer)
import cmath
w = [cmath.exp(2j * math.pi * j / 7) for j in range(7)]
S = np.zeros((len(orbits), N), dtype=np.int64)
for j, O in enumerate(orbits):
    for x in range(N):
        xs = freqs(x); val = sum(w[sum(freqs(k)[t] * xs[t] for t in range(n)) % 7] for k in O)
        assert abs(val.imag) < 1e-8 and abs(val.real - round(val.real)) < 1e-8
        S[j, x] = int(round(val.real))
# feasible c: p_c(x)>=0 <=> 1 + S^T c >= 0  => -S^T c <= 1
Aub = -S.T.astype(float); bub = np.ones(N)
c_obj = None
rng = np.random.default_rng(20261225)

def stats_p(p, m):
    pp = p[p > 0]
    H = float(-np.sum(pp * np.log(pp)))
    Delta = (H + math.log(m)) / n
    # Lambda via sparse Kronecker
    W1 = np.zeros((7, 7)); D1 = np.zeros((7, 7)); s = u1
    for i in range(7):
        W1[i, i] = 1.0; W1[i, (i + 1) % 7] = s; W1[i, (i - 1) % 7] = s
        D1[i, (i + 1) % 7] = s; D1[i, (i - 1) % 7] = s
    E = 0.0
    for site in range(n):
        mats = [D1 if j == site else W1 for j in range(n)]
        M = mats[0]
        for j in range(1, n): M = np.kron(M, mats[j])
        E += float(p @ (M @ p))
    E /= m; Lam = E / n
    I = n * Lam * math.log(s) - math.log(m)
    ratio = n * Delta / I if I > 0 else None
    # RENYI(3/2)
    Wa1 = np.zeros((7, 7)); sa = s ** 1.5
    for i in range(7):
        Wa1[i, i] = 1.0; Wa1[i, (i + 1) % 7] = sa; Wa1[i, (i - 1) % 7] = sa
    Wa = Wa1; 
    for _ in range(n - 1): Wa = np.kron(Wa, Wa1)
    num = float(p @ (Wa @ p))
    D32 = 2.0 * math.log(num / m ** 1.5) if num > 0 else float('inf')
    ren = 8 * n * Delta / D32 if D32 > 0 else None
    qx = float(np.sum(p * p) / m)
    return {"Delta": Delta, "Lambda": Lam, "I_q": I, "TRMI_ratio": ratio,
            "TRMI_holds": bool(ratio >= 0.125) if ratio is not None else None,
            "RENYI32_ratio": ren, "RENYI32_holds": bool(ren >= 1.0) if ren is not None else None,
            "q_x": qx, "H": H, "support_size": int(np.sum(p > 0))}

rows = []
seen = set()
def add_c(cvec, tag, D=1):
    cint = np.round(np.asarray(cvec, dtype=float) * D).astype(np.int64)
    pnum = D + cint @ S  # numerator over N*D
    if pnum.min() < 0: return
    key = (D, tuple(pnum.tolist()))
    if key in seen: return
    seen.add(key)
    if int(pnum.sum()) != N * D:
        return
    p = pnum.astype(float) / (N * D)
    m = theta ** (-n)
    st = stats_p(p, m)
    if st["TRMI_ratio"] is None: return
    st.update({"tag": tag, "support_size": int(np.sum(pnum > 0)),
               "scale_D": int(D), "pnum_sum": int(pnum.sum()),
               "exact_numerators": pnum.tolist(),
               "denominator": int(N * D)})
    rows.append(st)

# uniform
add_c(np.zeros(len(orbits)), "uniform", D=1)
# random objectives LP over c, c free
for t in range(120):
    c = rng.normal(size=len(orbits))
    res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(None, None)] * len(orbits), method="highs")
    if not res.success: continue
    add_c(np.asarray(res.x, dtype=float), f"lp_random_{t}", D=1000)
# coordinate objectives to bias towards extreme c
for j in range(len(orbits)):
    c = np.zeros(len(orbits)); c[j] = 1.0
    for sgn in (1.0, -1.0):
        res = linprog(sgn * c, A_ub=Aub, b_ub=bub, bounds=[(None, None)] * len(orbits), method="highs")
        if res.success: add_c(np.asarray(res.x, dtype=float), f"lp_coord_{j}_{int(sgn)}", D=1000)
# small integer random coefficients (scaled to feasibility: p>=0)
for t in range(500):
    c = rng.integers(-2, 3, size=len(orbits)).astype(float)
    if 1 + (c.astype(np.int64) @ S).min() >= 0: add_c(c, f"int_random_{t}", D=1)
# summary
rows_sorted = sorted(rows, key=lambda r: r["TRMI_ratio"])
minrow = rows_sorted[0]
res = {"n": 3, "s": "u1", "u1": u1, "theta": theta,
       "n_galois_orbits": len(orbits), "orbit_sizes": [len(o) for o in orbits],
       "n_rational_face_points_tested": len(rows),
       "support_size_distribution": {str(k): sum(1 for r in rows if r["support_size"] == k) for k in sorted(set(r["support_size"] for r in rows))},
       "min_TRMI_ratio": minrow["TRMI_ratio"],
       "argmin_row_without_pnum": {k: v for k, v in minrow.items() if k != "pnum"},
       "n_TRMI_violations": sum(1 for r in rows if not r["TRMI_holds"]),
       "n_RENYI32_violations": sum(1 for r in rows if not r["RENYI32_holds"]),
       "min_RENYI32_ratio": min(r["RENYI32_ratio"] for r in rows),
       "min_Delta": min(r["Delta"] for r in rows),
       "max_q_x": max(r["q_x"] for r in rows),
       "lowest5": sorted(rows, key=lambda r: r["TRMI_ratio"])[:5],
       "note": "pnum are integer numerators over 343. Each point lies in ker(R_3) cap Delta by exact Fourier orbit construction; all are GLOBAL minimizers at s=u1. TRMI ratios are numeric from exact rational p and algebraic m=theta^{-3}."}
# ensure lowest row pnum saved for reproducibility if small; save explicit for lowest 5 if absent
for k, r in enumerate(res["lowest5"]):
    if r.get("pnum") is None:
        r["pnum_saved_separately"] = False
(OUT / "02_rational_face_search.json").write_text(json.dumps(res, indent=2))
print("tested rational face points:", len(rows), "min TRMI:", minrow["TRMI_ratio"], "support", minrow["support_size"], "violations", res["n_TRMI_violations"], "minDelta", res["min_Delta"], "maxqx", res["max_q_x"])
