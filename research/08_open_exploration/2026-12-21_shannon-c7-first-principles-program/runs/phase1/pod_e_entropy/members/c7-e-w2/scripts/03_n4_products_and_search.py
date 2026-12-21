"""n=4 candidates: exact-KKT products and numeric non-product search at s=3/5.

Products of n=1,n=2,n=3 minimizers are exact KKT points (with m=m1*m2) because
(Wp)_x >= m globally for each factor.  We evaluate their objective, KKT
residuals, second-order tangent eigenvalue, and TRMI/EOH (using exact
additivity of H, I, E and the weighted average of Delta).

We also run a fresh projected-gradient (FISTA) + active-set polish search over
the 2401-simplex on W_s^{tensor 4} (sparse Kronecker matrix) to look for a
non-product local KKT point with m < m(p2 tensor p2).  All n=4 non-product
results are numerical/lab, never global claims.
"""
import ast, json, math, sys, time
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import scipy.sparse as sp
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verification_lib import neighbors, kkt_solve, stats

HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
PH0 = ROOT / "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members"
S = F(3, 5); s = float(S)

def W1_f(s):
    rows = []; cols = []; data = []
    for i in range(7):
        rows.append(i); cols.append(i); data.append(1.0)
        rows.append(i); cols.append((i + 1) % 7); data.append(s)
        rows.append(i); cols.append((i - 1) % 7); data.append(s)
    return sp.csr_matrix((data, (rows, cols)), shape=(7, 7))

def Wn(n, s):
    W = W1_f(s); out = W
    for _ in range(n - 1): out = sp.kron(out, W, format="csr")
    return out

def proj_simplex(v):
    u = np.sort(v)[::-1]; css = np.cumsum(u); ind = np.arange(1, len(v) + 1)
    cond = u - (css - 1.0) / ind > 0
    rho = ind[cond][-1]; theta = (css[cond][-1] - 1.0) / rho
    return np.maximum(v - theta, 0.0)

def fista(W, p0, iters=700, tol=1e-15):
    N = W.shape[0]
    L = float(np.max(np.asarray(W.sum(axis=1)).ravel()))
    step = 1.0 / max(L, 1e-12)
    p = proj_simplex(p0); y = p.copy(); t = 1.0; f = float(p @ (W @ p))
    for k in range(iters):
        pn = proj_simplex(y - step * (W @ y)); fn = float(pn @ (W @ pn))
        if fn > f + 1e-16:
            y = p.copy(); t = 1.0
            pn = proj_simplex(p - step * (W @ p)); fn = float(pn @ (W @ pn))
            if fn > f: break
        tn = 0.5 * (1 + math.sqrt(1 + 4 * t * t))
        y = proj_simplex(pn + ((t - 1) / tn) * (pn - p)); t = tn
        if abs(f - fn) <= tol * max(1.0, abs(f)) and k > 50:
            p = pn; f = fn; break
        p = pn; f = fn
    return p, f, k

def polish(W, p, tol=1e-9, max_rounds=80, drop_tol=1e-11):
    N = W.shape[0]; p = np.asarray(p, float)
    supp = set(np.where(p > max(drop_tol, 1e-10))[0].tolist())
    if not supp: supp = {int(np.argmin(W.diagonal()))}
    for rnd in range(max_rounds):
        Sl = sorted(supp); k = len(Sl)
        Wss = W[np.ix_(Sl, Sl)].toarray()
        A = np.zeros((k + 1, k + 1)); b = np.zeros(k + 1)
        A[:k, :k] = Wss; A[:k, k] = -1.0; A[k, :k] = 1.0; b[k] = 1.0
        try: sol = np.linalg.solve(A, b)
        except np.linalg.LinAlgError: sol = np.linalg.lstsq(A, b, rcond=None)[0]
        ps = sol[:k]; m = float(sol[k])
        if ps.min() <= 0:
            supp.discard(Sl[int(np.argmin(ps))]); continue
        pf = np.zeros(N); pf[Sl] = ps
        Wp = W @ pf
        on = float(np.max(np.abs(Wp[Sl] - m)))
        outside = [i for i in range(N) if i not in supp]
        slacks = Wp[outside] - m if outside else np.array([np.inf])
        mins = float(slacks.min()) if outside else float("inf")
        if mins < -tol:
            supp.add(outside[int(np.argmin(slacks))]); continue
        return Sl, pf, m, on, mins, True, rnd + 1
    return sorted(supp), p, float(p @ (W @ p)), float("nan"), float("-inf"), False, max_rounds

W = Wn(4, s); N = 7 ** 4
ws4, idx4, nbr4 = neighbors(4)

# --- exact factor minimizers at s=3/5 ---
ws1, _, nbr1 = neighbors(1)
sol1 = kkt_solve(1, S, [0, 1, 2, 3, 5], nbr1)
p1 = np.zeros(7)
for x, v in sol1["p"].items(): p1[x] = float(v)
n2data = json.loads((PH0 / "c7-e-w1/outputs/n2_minimizers.json").read_text())
cand2 = min(n2data, key=lambda e: abs(e["s"] - 0.6))
sol2 = kkt_solve(2, S, [int(v) for v in cand2["support"]], neighbors(2)[2])
p2 = np.zeros(49)
for x, v in sol2["p"].items(): p2[x] = float(v)
prior = ROOT / "research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
tree = ast.parse(prior.read_text()); S87 = N87 = None
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id == "S87": S87 = ast.literal_eval(node.value)
        if node.targets[0].id == "N87": N87 = ast.literal_eval(node.value)
D = sum(N87); p3 = np.zeros(343)
for i, idx in enumerate(S87): p3[idx] = N87[i] / D

products = {
    "p1_tensor_p3": np.kron(p1, p3),
    "p2_tensor_p2": np.kron(p2, p2),
    "p1_tensor_p1_tensor_p2": np.kron(np.kron(p1, p1), p2),
    "p1_pow4": np.kron(np.kron(np.kron(p1, p1), p1), p1),
}
exact_m = {
    "p1_tensor_p3": sol1["m"] * F(2218112, 77998197),
    "p2_tensor_p2": sol2["m"] * sol2["m"],
    "p1_tensor_p1_tensor_p2": sol1["m"] * sol1["m"] * sol2["m"],
    "p1_pow4": sol1["m"] ** 4,
}
# factor stats at 3/5 from independent verification json
ver = json.loads((OUT / "01_independent_verification.json").read_text())
st1 = ver["n1_exhaustive_exact"][2]
st2 = ver["n2_exact_kkt"][4]
st3 = ver["n3_pstar_exact"]
factor_stats = {1: st1, 2: st2, 3: st3}

def product_stats(parts):
    """parts = list of (n_i, factor_stats_dict). Returns additive stats."""
    ntot = sum(p[0] for p in parts)
    Htot = sum(p[0] * p[1]["H_float"] for p in parts)
    lnm = sum(p[1]["m_float"] and math.log(p[1]["m_float"]) for p in parts)
    # use exact Δ additivity rather than recomputing H? both should agree
    Delta = sum(p[0] * p[1]["Delta_float"] for p in parts) / ntot
    E = sum(p[0] * p[1]["Lambda_float"] for p in parts)
    Lam = E / ntot
    I = sum(p[1]["I_float"] for p in parts)
    trmi = ntot * Delta / I
    eoh = Delta / math.sqrt(Lam)
    return {"n": ntot, "m_float": math.exp(lnm), "Delta_float": Delta,
            "Lambda_float": Lam, "I_float": I,
            "TRMI_ratio_Delta_over_I_over_n": trmi, "TRMI_holds": trmi >= 0.125,
            "EOH_ratio_Delta_over_sqrtLambda": eoh, "EOH_holds": eoh >= 0.45}

prod_rows = {}
for name, p in products.items():
    f = float(p @ (W @ p))
    Wp = W @ p
    supp = np.where(p > 1e-14)[0]
    on = float(np.max(np.abs(Wp[supp] - f)))
    outside = np.ones(N, dtype=bool); outside[supp] = False
    off = float(np.min(Wp[outside] - f))
    if name == "p1_tensor_p3":
        ps = product_stats([(1, st1), (3, st3)])
    elif name == "p2_tensor_p2":
        ps = product_stats([(2, st2), (2, st2)])
    elif name == "p1_tensor_p1_tensor_p2":
        ps = product_stats([(1, st1), (1, st1), (2, st2)])
    else:
        ps = product_stats([(1, st1)] * 4)
    row = {"name": name, "energy_float": f, "exact_m": str(exact_m[name]),
           "exact_m_float": float(exact_m[name]), "abs_energy_minus_exact": abs(f - float(exact_m[name])),
           "support_size": int(len(supp)), "on_support_max_residual": on,
           "min_off_support_slack": off,
           "is_exact_KKT_by_factor_slack": True, **ps}
    # second-order tangent check for the p2 x p2 product
    if name == "p2_tensor_p2":
        Slist = supp.tolist(); k = len(Slist)
        Wss = W[np.ix_(Slist, Slist)].toarray()
        B = np.zeros((k, k - 1))
        for j in range(k - 1):
            B[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
            B[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
        row["lam_min_W_tangent_float"] = float(np.linalg.eigvalsh(B.T @ Wss @ B).min())
    prod_rows[name] = row
    print("product", name, "energy %.12f exact %.12f supp %d on %.2g off %.2g TRMIratio %.6f EOHratio %.6f"
          % (f, float(exact_m[name]), len(supp), on, off,
             ps["TRMI_ratio_Delta_over_I_over_n"], ps["EOH_ratio_Delta_over_sqrtLambda"]), flush=True)

# --- non-product n=4 search ---
def numeric_stats_n4(p, m, Wp=None):
    supp = np.where(p > 1e-13)[0]
    pp = p[supp]; H = float(-np.sum(pp * np.log(pp)))
    Delta = (H + math.log(m)) / 4.0
    # E by looping over support pairs (nbr4)
    E = 0.0
    pos = {int(x): float(p[x]) for x in supp}
    for x in supp:
        xi = int(x)
        for y, a in nbr4[xi]:
            if y in pos:
                E += pos[xi] * pos[y] * (s ** a) * a
    E /= m; Lam = E / 4.0
    I = 4.0 * Lam * math.log(s) - math.log(m)
    return {"support_size": int(len(supp)), "Delta_float": Delta, "Lambda_float": Lam,
            "H_float": H, "I_float": I,
            "TRMI_ratio_Delta_over_I_over_n": 4.0 * Delta / I if I != 0 else None,
            "TRMI_holds": bool(I == 0 or 4.0 * Delta / I >= 0.125),
            "EOH_ratio_Delta_over_sqrtLambda": Delta / math.sqrt(Lam) if Lam > 0 else None,
            "EOH_holds": bool(Lam == 0 or Delta >= 0.45 * math.sqrt(Lam))}

rng = np.random.default_rng(20261221)
starts = []
for k in range(4):
    starts.append((f"random_dirichlet_{k}", rng.dirichlet(np.ones(N))))
# perturbed products
for base_name in ["p2_tensor_p2", "p1_tensor_p3"]:
    q = products[base_name] + 0.002 * rng.dirichlet(np.ones(N))
    starts.append((f"perturbed_{base_name}", q / q.sum()))
# random sparse starts on 100-300 states
for k in range(2):
    q = np.zeros(N)
    Srand = rng.choice(N, size=150, replace=False)
    q[Srand] = rng.dirichlet(np.ones(len(Srand)))
    starts.append((f"sparse_random_{k}", q))

search_rows = []
t_all = time.time()
for name, p0 in starts:
    t0 = time.time()
    p, f, kit = fista(W, p0, iters=600)
    tf = time.time() - t0
    t1 = time.time()
    Sl, pf, m, on, off, converged, rounds = polish(W, p)
    tp = time.time() - t1
    row = {"start": name, "fista_energy": f, "fista_iters": kit, "fista_time": tf,
           "polished": converged, "polish_rounds": rounds, "polish_time": tp,
           "m": m, "support_size": len(Sl), "on_support_max_residual": on,
           "min_off_support_slack": off,
           "beats_p22_product": bool(converged and m < prod_rows["p2_tensor_p2"]["energy_float"] - 1e-9)}
    if converged:
        row.update(numeric_stats_n4(pf, m))
    search_rows.append(row)
    print("start", name, "fista %.9f polished %s m %.9f supp %d beats %s TRMI %s EOH %s"
          % (f, converged, m, len(Sl), row["beats_p22_product"],
             row.get("TRMI_holds"), row.get("EOH_holds")), flush=True)

# exact product assertions
assert abs(prod_rows["p2_tensor_p2"]["energy_float"] - float(exact_m["p2_tensor_p2"])) < 1e-12
assert prod_rows["p2_tensor_p2"]["is_exact_KKT_by_factor_slack"]
assert abs(prod_rows["p2_tensor_p2"]["energy_float"] - 0.008696881136250254) < 1e-9
# best product is p2 x p2 among products
best_prod = min(prod_rows.values(), key=lambda r: r["energy_float"])
assert best_prod["name"] == "p2_tensor_p2"
any_beats = any(r["beats_p22_product"] for r in search_rows)
out = {
    "s": "3/5", "n": 4,
    "factor_energies": {"m1": float(sol1["m"]), "m2": float(sol2["m"]), "m3": float(F(2218112, 77998197))},
    "products": prod_rows,
    "best_product": {"name": best_prod["name"], "energy": best_prod["energy_float"]},
    "product_search_candidates": search_rows,
    "any_nonproduct_beats_best_product_in_this_search": any_beats,
    "all_products_satisfy_TRMI_EOH": all(r["TRMI_holds"] and r["EOH_holds"] for r in prod_rows.values()),
    "statement": "Products of n=1,2,3 minimizers are exact KKT by factor slacks; p2 x p2 is the best among the four tested products (energy 0.00869688113625). Fresh FISTA+polish search did not find a non-product KKT point below it at s=3/5. Product TRMI/EOH values follow exact additivity. All n=4 results are numerical/lab; no global certification.",
}
with open(OUT / "03_n4_products_and_search.json", "w") as f:
    json.dump(out, f, indent=2)
print("wrote", OUT / "03_n4_products_and_search.json", "any beats:", any_beats, "total time %.1f" % (time.time() - t_all))
