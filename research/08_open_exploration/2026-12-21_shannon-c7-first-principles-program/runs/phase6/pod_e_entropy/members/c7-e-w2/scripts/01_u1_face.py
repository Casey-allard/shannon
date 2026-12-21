"""Phase 6 (2)/(3): s=u1 face ker(R_n) cap Delta characterization and sampling.

Fourier characterization: W_{u1} has zero modes k in {3,4} per coordinate;
R_n=W_{u1}^{tensor n}-theta^{-n}J_N has kernel = all-zero frequency plus all
frequency tuples with at least one coordinate in {3,4}.  We verify the nullity
matches 7^n-5^n+1, prove the only RATIONAL point in the face is uniform
(Galois stability of the Fourier support), and sample LP vertices of the face
for n=2,3, recording TRMI/RENYI(3/2)/Delta/q_x.
"""
import itertools, json, math, sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u1)
logtheta = math.log(theta)

def W1(s):
    W = np.zeros((7, 7))
    for i in range(7):
        W[i, i] = 1.0; W[i, (i + 1) % 7] = s; W[i, (i - 1) % 7] = s
    return W

def Wn(n, s):
    W = W1(s); out = W
    for _ in range(n - 1): out = np.kron(out, W)
    return out

def stats_float(p, W, s, n, m=None):
    if m is None: m = float(p @ (W @ p))
    pp = p[p > 1e-13]
    H = float(-np.sum(pp * np.log(pp)))
    Delta = (H + math.log(m)) / n
    W1f = W1(s); D1 = np.zeros((7, 7))
    for i in range(7): D1[i, (i + 1) % 7] = s; D1[i, (i - 1) % 7] = s
    E = 0.0
    for site in range(n):
        mats = [D1 if j == site else W1f for j in range(n)]
        M = mats[0]
        for j in range(1, n): M = np.kron(M, mats[j])
        E += float(p @ (M @ p))
    E /= m; Lam = E / n
    I = n * Lam * math.log(s) - math.log(m) if m > 0 else float('nan')
    ratio = (n * Delta / I) if I > 0 else None
    sa = s ** 1.5; Wa = Wn(n, sa)
    num = float(p @ (Wa @ p))
    D32 = 2.0 * math.log(num / (m ** 1.5)) if num > 0 else float('inf')
    ren = (8 * n * Delta / D32) if D32 > 0 else None
    qx = float(np.sum(p * p) / m) if m > 0 else None
    return {"m": m, "H": H, "Delta": Delta, "Lambda": Lam, "I_q": I,
            "TRMI_ratio": ratio, "TRMI_holds": bool(ratio >= 0.125) if ratio is not None else None,
            "RENYI32_ratio": ren, "RENYI32_holds": bool(ren >= 1.0) if ren is not None else None,
            "q_x": qx, "Delta_ge_logtheta_over_8": bool(Delta >= logtheta / 8.0),
            "q_x_le_theta_minus_n_over_8": bool(qx <= theta ** (-n / 8.0)) if qx is not None else None,
            "support_size": int(np.sum(p > 1e-10))}

out = {"u1": u1, "theta": theta, "logtheta": logtheta, "zero_mode_theory": {}, "faces": {}}
# Verify Fourier zero-mode characterization
for n in [1, 2, 3]:
    Wnu = Wn(n, u1); N = 7 ** n
    JN = np.ones((N, N))
    Rn = Wnu - (theta ** (-n)) * JN
    # Fourier: diagonalize by DFT. choose allowed frequency mask: allzero or any coord in {3,4}
    allowed = []
    for idx in range(N):
        freqs = [(idx // (7 ** (n - 1 - t))) % 7 for t in range(n)]
        if idx == 0 or any(f in (3, 4) for f in freqs):
            allowed.append(idx)
    # nullity of Rn
    sv = np.linalg.svd(Rn, compute_uv=False)
    nullity = int(np.sum(sv < 1e-8))
    # Galois-stable nonzero allowed frequencies?
    units = [1, 2, 3, 4, 5, 6]
    stable_nonzero = []
    for idx in allowed:
        if idx == 0: continue
        freqs = [(idx // (7 ** (n - 1 - t))) % 7 for t in range(n)]
        orbit = set()
        for a in units:
            newf = tuple((a * f) % 7 for f in freqs)
            nidx = sum(newf[t] * (7 ** (n - 1 - t)) for t in range(n))
            orbit.add(nidx)
        if all(k in allowed for k in orbit): stable_nonzero.append(idx)
    out["zero_mode_theory"][str(n)] = {"N": N, "allowed_frequencies": len(allowed),
                                       "expected_nullity_7n_minus_5n_plus_1": 7 ** n - 5 ** n + 1,
                                       "numeric_nullity_Rn": nullity,
                                       "galois_stable_nonzero_allowed_freqs": len(stable_nonzero),
                                       "rational_face_point_claim": ("uniform is the only rational point in ker R_n cap Delta" if len(stable_nonzero) == 0 else "check")}
    print("n=%d allowed=%d expected_null=%d numeric_null=%d stable_nonzero=%d" %
          (n, len(allowed), 7 ** n - 5 ** n + 1, nullity, len(stable_nonzero)), flush=True)

# LP-sampled vertices for n=2,3
rng = np.random.default_rng(20261224)
for n, ncoords, nrandom in [(2, 49, 60), (3, 60, 40)]:
    W = Wn(n, u1); N = 7 ** n
    Aeq = np.vstack([W, np.ones((1, N))])
    beq = np.concatenate([np.full(N, theta ** (-n)), [1.0]])
    rows = []
    seen = set()
    def add_result(c):
        res = linprog(c, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * N, method="highs")
        if not res.success: return
        p = np.maximum(res.x, 0.0); p /= p.sum()
        resnorm = float(np.max(np.abs(W @ p - theta ** (-n))))
        if resnorm > 1e-7: return
        key = tuple(np.where(p > 1e-8)[0].tolist())
        # also dedupe values approximately
        valkey = tuple(np.round(p[p > 1e-8], 5).tolist())
        k = (key, valkey)
        if k in seen: return
        seen.add(k)
        st = stats_float(p, W, u1, n, m=theta ** (-n))
        st["residual_inf"] = resnorm
        rows.append(st)
    # coordinate directions (minimize p_i -> bias to small support)
    for i in range(min(ncoords, N)):
        c = np.zeros(N); c[i] = 1.0
        add_result(c)
    for _ in range(nrandom):
        add_result(rng.normal(size=N))
    mins = min(rows, key=lambda r: r["TRMI_ratio"]) if rows else None
    out["faces"][str(n)] = {
        "n": n, "n_vertices_sampled": len(rows),
        "min_TRMI_ratio": mins["TRMI_ratio"] if mins else None,
        "argmin_TRMI": mins,
        "n_TRMI_violations": sum(1 for r in rows if not r["TRMI_holds"]),
        "n_RENYI32_violations": sum(1 for r in rows if not r["RENYI32_holds"]),
        "min_RENYI32_ratio": min((r["RENYI32_ratio"] for r in rows), default=None),
        "min_Delta": min((r["Delta"] for r in rows), default=None),
        "min_Delta_ge_logtheta_over_8": all(r["Delta_ge_logtheta_over_8"] for r in rows),
        "max_q_x": max((r["q_x"] for r in rows), default=None),
        "max_q_x_le_theta_minus_n_over_8": all(r["q_x_le_theta_minus_n_over_8"] for r in rows),
        "support_size_distribution": {str(k): sum(1 for r in rows if r["support_size"] == k) for k in sorted(set(r["support_size"] for r in rows))},
        "examples_lowest3": sorted(rows, key=lambda r: r["TRMI_ratio"])[:3] if rows else []}
    print("n=%d face vertices=%d minTRMI=%s viol=%d minDelta=%.6f" %
          (n, len(rows), out["faces"][str(n)]["min_TRMI_ratio"], out["faces"][str(n)]["n_TRMI_violations"], out["faces"][str(n)]["min_Delta"]), flush=True)
# overall summary
allr = [out["faces"][str(n)]["min_TRMI_ratio"] for n in [2,3] if out["faces"][str(n)]["min_TRMI_ratio"] is not None]
out["summary"] = {"min_TRMI_ratio_sampled_face": min(allr) if allr else None,
                  "any_face_violation": any(out["faces"][str(n)]["n_TRMI_violations"] > 0 for n in [2,3]),
                  "note": "LP vertices sampled numerically at algebraic u1; uniform is the only rational face point by Galois support stability."}
(OUT / "01_u1_face.json").write_text(json.dumps(out, indent=2))
print("wrote", OUT / "01_u1_face.json")
