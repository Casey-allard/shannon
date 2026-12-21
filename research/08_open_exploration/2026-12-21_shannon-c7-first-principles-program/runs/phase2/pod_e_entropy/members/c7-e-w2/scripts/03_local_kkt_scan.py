"""Independent local-KKT/SOSC scan for TRMI(1/8) inside the window.

Fresh FISTA + active-set polish at n=2 (s=14/25,29/50,3/5) and n=3
(s=14/25,29/50,3/5).  For every distinct polished KKT point we check:
  * positive weights, off-support slack >= -tol;
  * tangent second-order curvature lam_min(W_SS|_T)>0 (strict local / SOSC);
  * TRMI ratio n*Delta/I_q and whether TRMI(1/8) holds.
Lab/local data only: a local-KKT violation is NOT a global counterexample.
"""
import itertools, json, math, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)

def W1_f(s):
    rows = []; cols = []; data = []
    for i in range(7):
        rows += [i, i, i]; cols += [i, (i + 1) % 7, (i - 1) % 7]; data += [1.0, s, s]
    return sp.csr_matrix((data, (rows, cols)), shape=(7, 7))

def Wn(n, s):
    W = W1_f(s); out = W
    for _ in range(n - 1): out = sp.kron(out, W, format="csr")
    return out

def proj(v):
    u = np.sort(v)[::-1]; c = np.cumsum(u); ind = np.arange(1, len(v) + 1)
    cond = u - (c - 1.0) / ind > 0; rho = ind[cond][-1]; theta = (c[cond][-1] - 1.0) / rho
    return np.maximum(v - theta, 0.0)

def fista(W, p0, iters=1200, tol=1e-15):
    N = W.shape[0]; L = float(np.max(np.asarray(W.sum(axis=1)).ravel())); step = 1.0 / L
    p = proj(p0); y = p.copy(); t = 1.0; f = float(p @ (W @ p))
    for k in range(iters):
        pn = proj(y - step * (W @ y)); fn = float(pn @ (W @ pn))
        if fn > f + 1e-16:
            y = p.copy(); t = 1.0; pn = proj(p - step * (W @ p)); fn = float(pn @ (W @ pn))
            if fn > f: break
        tn = 0.5 * (1 + math.sqrt(1 + 4 * t * t)); y = proj(pn + ((t - 1) / tn) * (pn - p)); t = tn
        if abs(f - fn) <= tol * max(1.0, abs(f)) and k > 50: p = pn; f = fn; break
        p = pn; f = fn
    return p, f

def polish(W, p, tol=1e-9, max_rounds=100, drop_tol=1e-11):
    N = W.shape[0]; p = np.asarray(p, float)
    supp = set(np.where(p > max(drop_tol, 1e-10))[0].tolist())
    if not supp: supp = {int(np.argmin(W.diagonal()))}
    for rnd in range(max_rounds):
        Sl = sorted(supp); k = len(Sl); Wss = W[np.ix_(Sl, Sl)].toarray()
        A = np.zeros((k + 1, k + 1)); b = np.zeros(k + 1)
        A[:k, :k] = Wss; A[:k, k] = -1.0; A[k, :k] = 1.0; b[k] = 1.0
        try: sol = np.linalg.solve(A, b)
        except np.linalg.LinAlgError: sol = np.linalg.lstsq(A, b, rcond=None)[0]
        ps = sol[:k]; m = float(sol[k])
        if ps.min() <= 0:
            supp.discard(Sl[int(np.argmin(ps))]); continue
        pf = np.zeros(N); pf[Sl] = ps; Wp = W @ pf
        on = float(np.max(np.abs(Wp[Sl] - m)))
        outside = [i for i in range(N) if i not in supp]
        slacks = Wp[outside] - m if outside else np.array([np.inf])
        mins = float(slacks.min()) if outside else float("inf")
        if mins < -tol:
            supp.add(outside[int(np.argmin(slacks))]); continue
        return Sl, pf, m, on, mins, True, rnd + 1
    return sorted(supp), p, float(p @ (W @ p)), float("nan"), float("-inf"), False, max_rounds

def trmi_stats(W, Sl, pf, m, s, n):
    k = len(Sl); Wss = W[np.ix_(Sl, Sl)].toarray()
    B = np.zeros((k, k - 1))
    for j in range(k - 1):
        B[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
        B[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
    lam_tan = float(np.linalg.eigvalsh(B.T @ Wss @ B).min())
    # E_q[a] = sum_{x,y} p_x p_y W_xy a(x,y); compute from tensor structure via sparse matrices
    # build W_a matrix with entries a*s^a using kron of (s d/ds W1)... easier: a = sum over coords adjacent indicator.
    # For numeric p, compute Wp and derivative-like using W1 derivatives.
    # Use explicit site-by-site recursion: represent W_a as sum_i kron(I..., sA,...,I).
    pa = pf.reshape([7] * n)
    E = 0.0
    # E = p^T (sum_i W1^{otimes(i-1)} otimes (s A) otimes W1^{otimes(n-i)}) p
    W1 = W1_f(s).toarray(); D1 = np.zeros((7, 7))
    for i in range(7): D1[i, (i + 1) % 7] = s; D1[i, (i - 1) % 7] = s
    # helper kron over sites
    for site in range(n):
        mats = [D1 if j == site else W1 for j in range(n)]
        M = mats[0]
        for j in range(1, n): M = np.kron(M, mats[j])
        E += float(pf @ (M @ pf))
    E /= m
    pp = pf[pf > 1e-15]
    H = float(-np.sum(pp * np.log(pp)))
    Delta = (H + math.log(m)) / n
    Lam = E / n
    I = n * Lam * math.log(s) - math.log(m)
    ratio = n * Delta / I if I > 0 else None
    return {"support_size": k, "m": m, "lam_min_W_tangent": lam_tan,
            "SOSC_strict": lam_tan > 1e-10, "Delta": Delta, "Lambda": Lam, "I_q": I,
            "TRMI_ratio_Delta_over_I_over_n": ratio,
            "TRMI_holds": (ratio is not None and ratio >= 0.125),
            "TRMI_margin": (ratio - 0.125) if ratio is not None else None}

rng = np.random.default_rng(20261222)
out = {"s_cases": {}, "note": "local KKT+SOSC candidates only; not global counterexamples"}
for n, nstarts, iters in [(2, 24, 800), (3, 12, 700)]:
    W = Wn(n, 0.6); N = 7 ** n
    for sstr, sval in [("14/25", 0.56), ("29/50", 0.58), ("3/5", 0.6)]:
        W = Wn(n, sval)
        seen = {}
        t0 = time.time()
        for st in range(nstarts):
            if st == 0: p0 = np.ones(N) / N
            elif st % 4 == 0:
                p0 = np.zeros(N); idx = rng.choice(N, size=max(20, N // 4), replace=False)
                p0[idx] = rng.dirichlet(np.ones(len(idx)))
            else: p0 = rng.dirichlet(np.ones(N) * float(rng.uniform(0.2, 1.0)))
            p, f = fista(W, p0, iters=iters)
            Sl, pf, m, on, off, conv, rounds = polish(W, p)
            if not conv: continue
            key = tuple(Sl)
            if key in seen: continue
            if not (on < 1e-7 and off > -1e-7): continue
            stt = trmi_stats(W, Sl, pf, m, sval, n)
            if not stt["SOSC_strict"]: continue
            seen[key] = stt
        vals = list(seen.values())
        if vals:
            best = min(vals, key=lambda r: r["TRMI_ratio_Delta_over_I_over_n"])
            nviol = sum(1 for r in vals if not r["TRMI_holds"])
            summary = {"n": n, "s": sstr, "n_distinct_strict_KKT": len(vals),
                       "n_TRMI_violations": nviol, "min_ratio": best["TRMI_ratio_Delta_over_I_over_n"],
                       "min_ratio_support_size": best["support_size"],
                       "max_ratio": max(r["TRMI_ratio_Delta_over_I_over_n"] for r in vals),
                       "wall_seconds": time.time() - t0,
                       "best_candidate": best}
        else:
            summary = {"n": n, "s": sstr, "n_distinct_strict_KKT": 0, "n_TRMI_violations": 0,
                       "wall_seconds": time.time() - t0}
        out["s_cases"][f"n{n}_s{sstr}"] = summary
        print("n=%d s=%s strictKKT=%d TRMIviol=%d minratio=%s time=%.1fs"
              % (n, sstr, summary["n_distinct_strict_KKT"], summary["n_TRMI_violations"],
                 summary.get("min_ratio"), summary["wall_seconds"]), flush=True)
with open(OUT / "03_local_kkt_scan.json", "w") as f:
    json.dump(out, f, indent=2)
print("wrote", OUT / "03_local_kkt_scan.json")
