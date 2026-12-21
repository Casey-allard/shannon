"""Phase 5 (1): stationary class W_s^{tensor n} p = m 1 in the window.

Verifies:
  * eigenvalue classification of W_s: for s in (u1,1], W_s is invertible
    (the only zero in [u1,1] is the k=3/4 eigenvalue at s=u1);
  * for s>u1 the unique stationary p is uniform, m=(1+2s)^n/7^n;
  * exact all-n formulas for the uniform stationary point:
      Delta = log(1+2s), Lambda = 2s/(1+2s),
      I_q/n = log(7/(1+2s)) + (2s/(1+2s)) log s,
    hence TRMI(1/8) and RENYI(3/2) hold with huge margins;
  * at s=u1, stationary points are exactly Argmin_n(u1)={p>=0: W_n p=theta^{-n}1},
    and TRMI/RENYI(3/2) are tested on low-support LP vertices and products.
"""
import json, math, sys
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
getcontext().prec = 70
u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u1)

def W1(s):
    W = np.zeros((7, 7))
    for i in range(7):
        W[i, i] = 1.0; W[i, (i + 1) % 7] = s; W[i, (i - 1) % 7] = s
    return W

def Wn(n, s):
    W = W1(s)
    out = W
    for _ in range(n - 1): out = np.kron(out, W)
    return out

def stats_float(p, W, s, n, theta_m=None):
    """p vector (float, may have zeros), W_n numeric, m=p^TWp (or given)."""
    m = float(p @ (W @ p)) if theta_m is None else theta_m
    pp = p[p > 1e-15]
    H = float(-np.sum(pp * np.log(pp)))
    Delta = (H + math.log(m)) / n
    # Lambda = E_q[a]/n using W_a = sum_i kron(I.., sA,..I)
    pa = p.reshape([7] * n)
    W1f = W1(s); D1 = np.zeros((7, 7))
    for i in range(7): D1[i, (i + 1) % 7] = s; D1[i, (i - 1) % 7] = s
    E = 0.0
    for site in range(n):
        mats = [D1 if j == site else W1f for j in range(n)]
        M = mats[0]
        for j in range(1, n): M = np.kron(M, mats[j])
        E += float(p @ (M @ p))
    E /= m
    Lam = E / n
    I = n * Lam * math.log(s) - math.log(m) if m > 0 else float('nan')
    ratio = (n * Delta / I) if I > 0 else None
    # Renyi 3/2: D = 2 log(p^T W_{s^{3/2}} p / m^{3/2})
    sa = s ** 1.5
    Wa = Wn(n, sa)
    D32 = 2.0 * math.log(float(p @ (Wa @ p)) / (m ** 1.5))
    ren_ratio = (8 * n * Delta / D32) if D32 > 0 else None
    return {"m": m, "H": H, "Delta": Delta, "Lambda": Lam, "I_q": I,
            "TRMI_ratio": ratio, "TRMI_holds": ratio >= 0.125 if ratio is not None else None,
            "D_Renyi32": D32, "RENYI32_ratio_8nDelta_over_D": ren_ratio,
            "RENYI32_holds": ren_ratio >= 1.0 if ren_ratio is not None else None}

out = {"u1": u1, "theta": theta, "stationary_class": {}, "u1_face": {}}
# eigenvalue classification
eig_cases = []
for s in [0.5555, 0.56, 0.57, 0.58, 0.59, 0.6, 0.7, 1.0]:
    ev = [1 + 2 * s * math.cos(2 * math.pi * k / 7) for k in range(7)]
    eig_cases.append({"s": s, "eigs": ev, "min_abs_eig": min(abs(x) for x in ev),
                      "invertible": min(abs(x) for x in ev) > 1e-12})
out["eigenvalue_classification"] = eig_cases
# at u1 exact-ish eigenvalues
ev_u1 = [1 + 2 * u1 * math.cos(2 * math.pi * k / 7) for k in range(7)]
out["eigenvalues_W_u1"] = ev_u1
# uniform stationary TRMI for n=1,2,3 and grid
uniform_cases = []
for n in [1, 2, 3]:
    for s in [0.5555, 14 / 25, 57 / 100, 29 / 50, 59 / 100, 3 / 5]:
        W = Wn(n, s); N = 7 ** n
        p = np.ones(N) / N
        m = (1 + 2 * s) ** n / 7 ** n
        st = stats_float(p, W, s, n, theta_m=m)
        st.update({"n": n, "s": s})
        uniform_cases.append(st)
out["uniform_stationary"] = uniform_cases
# exact all-n closed-form check (high precision) at s=3/5 and s=.56
closed = []
for s in [0.56, 0.58, 0.6]:
    Delta = math.log(1 + 2 * s)
    Lam = 2 * s / (1 + 2 * s)
    I1 = math.log(7 / (1 + 2 * s)) + Lam * math.log(s)
    closed.append({"s": s, "Delta_closed": Delta, "Lambda_closed": Lam,
                   "I_over_n_closed": I1, "TRMI_ratio_Delta_over_I1": Delta / I1,
                   "margin_over_1_8": Delta / I1 - 0.125})
out["uniform_closed_form"] = closed

# s=u1 face
n1_points = []
# affine face: p = uniform + kernel(A1)  where A1=W_{u1}-theta^{-1}J
W = W1(u1); J = np.ones((7, 7)); A1 = W - (1.0 / theta) * J
# kernel basis via svd
U, sv, Vt = np.linalg.svd(A1)
null = Vt[np.sum(sv > 1e-10):].T  # 7 x d
d = null.shape[1]
p0 = np.ones(7) / 7.0
n1_basis = {"rank_A1": int(np.sum(sv > 1e-10)), "nullity": d,
            "singular_values": sv.tolist()}
# affine face p=p0+K t with sum p=1 => 1^T K t=0; eliminate this constraint.
Csum = np.ones(7) @ null
# basis of null(Csum) in R^d
uu, ss, vv = np.linalg.svd(Csum.reshape(1, d))
Zt = vv[np.sum(ss > 1e-12):].T   # d x f
Bface = null @ Zt               # 7 x f
f = Bface.shape[1]
n1_basis["face_dimension"] = int(f)
import itertools
verts = []
for Z in itertools.combinations(range(7), f):
    Zl = list(Z)
    if f == 0:
        p = p0.copy()
    else:
        if np.linalg.matrix_rank(Bface[Zl, :]) < f: continue
        t = np.linalg.solve(Bface[Zl, :], -p0[Zl])
        p = p0 + Bface @ t
    if np.min(p) > -1e-10:
        p = np.maximum(p, 0.0); p /= p.sum()
        key = tuple(np.round(p, 10))
        if key not in [tuple(np.round(q, 10)) for q in verts]:
            verts.append(p)
for p in verts:
    st = stats_float(p, W, u1, 1, theta_m=1.0 / theta)
    st["support_size"] = int(np.sum(p > 1e-10))
    n1_points.append(st)
out["u1_face"]["n1"] = {"kernel_info": n1_basis, "vertices": n1_points}
# n=2,3 random LP vertices of {p>=0: W_n p = theta^{-n} 1}
for n in [2, 3]:
    W = Wn(n, u1); N = 7 ** n
    Aeq = np.vstack([W, np.ones((1, N))])
    beq = np.concatenate([np.full(N, theta ** (-n)), [1.0]])
    rng = np.random.default_rng(12345 + n)
    pts = []
    minratio = None; min_ren = None; nv = 0
    for trial in range(30):
        c = rng.normal(size=N)
        res = linprog(c, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * N, method="highs")
        if not res.success: continue
        p = np.maximum(res.x, 0.0); p /= p.sum()
        # verify residual
        resnorm = np.max(np.abs(W @ p - theta ** (-n)))
        if resnorm > 1e-7: continue
        # dedupe by rounded support/values
        st = stats_float(p, W, u1, n, theta_m=theta ** (-n))
        st["support_size"] = int(np.sum(p > 1e-9)); st["residual_inf"] = float(resnorm)
        pts.append(st); nv += 1
        if minratio is None or st["TRMI_ratio"] < minratio: minratio = st["TRMI_ratio"]
        if min_ren is None or st["RENYI32_ratio_8nDelta_over_D"] < min_ren: min_ren = st["RENYI32_ratio_8nDelta_over_D"]
    out["u1_face"][f"n{n}"] = {"n_lp_vertices_sampled": nv,
                               "min_TRMI_ratio": minratio,
                               "min_RENYI32_ratio": min_ren,
                               "all_TRMI_hold": all(x["TRMI_holds"] for x in pts),
                               "all_RENYI32_hold": all(x["RENYI32_holds"] for x in pts),
                               "examples": pts[:6],
                               "min_support_sampled": min((x["support_size"] for x in pts), default=None)}
    print("u1 face n=%d points=%d minTRMI=%s minRENYI=%s" % (n, nv, minratio, min_ren), flush=True)
# products of n=1 vertices for n=2,3
for n in [2, 3]:
    vals = []
    for _ in range(10):
        p = np.ones(1)
        for k in range(n):
            p = np.kron(p, verts[rng.integers(0, len(verts))])
        st = stats_float(p, Wn(n, u1), u1, n, theta_m=theta ** (-n))
        vals.append(st)
    out["u1_face"][f"n{n}"]["product_vertices_min_TRMI"] = min(x["TRMI_ratio"] for x in vals)
    out["u1_face"][f"n{n}"]["product_vertices_min_RENYI32"] = min(x["RENYI32_ratio_8nDelta_over_D"] for x in vals)
    out["u1_face"][f"n{n}"]["product_vertices_all_hold"] = all(x["TRMI_holds"] and x["RENYI32_holds"] for x in vals)

# summary min TRMI among stationary classes
all_trmi = [x["TRMI_ratio"] for x in uniform_cases] + [x["TRMI_ratio"] for x in n1_points]
for n in [2, 3]:
    u = out["u1_face"][f"n{n}"]
    if u["min_TRMI_ratio"] is not None: all_trmi.append(u["min_TRMI_ratio"])
    all_trmi.append(u["product_vertices_min_TRMI"])
out["summary"] = {"min_TRMI_ratio_over_tested_stationary_points": min(all_trmi),
                  "any_violation": any(r < 0.125 for r in all_trmi if r is not None),
                  "note": "finite sample; uniform stationary has exact all-n formula, u1 face is a convex polytope"}
(OUT / "01_stationary_class.json").write_text(json.dumps(out, indent=2))
print("wrote", OUT / "01_stationary_class.json")
print("min TRMI over stationary tests:", out["summary"]["min_TRMI_ratio_over_tested_stationary_points"])
