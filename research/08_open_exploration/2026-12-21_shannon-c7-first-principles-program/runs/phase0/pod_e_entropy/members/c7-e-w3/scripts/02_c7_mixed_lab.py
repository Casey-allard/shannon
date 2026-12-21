#!/usr/bin/env python3
"""Track M (c7-e-w3): independent beta=1 mixed Lovasz-Motzkin laboratory, C7.

M_{d,k} = L_{u1}^{ox(d-k)} ox Q_{C7}^{ox k},  L=I+u1 A(C7), Q=I+A(C7),
Psi_{d,k} = 1 / min_{p in Delta} p^T M_{d,k} p.

Every computed "Psi" below is 1/(p^T M p) for an explicit feasible probability
vector p, hence a RIGOROUS LOWER BOUND on the true Psi_{d,k} (an upper bound on
the minimum energy).  It is laboratory data, never a Theta bound.

Warm starts are the read-only Step-22 spectral_architect seeds
(results/w3_best_{d}_{k}.npy), plus our own tensor-product seeds and random
perturbations.  The energy evaluation and polish are independent code.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_c7_mixed_lab.py
"""
import json
import math
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VART = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def circ(off):
    M = np.zeros((Q, Q))
    for i in range(Q):
        M[i, i] = 1.0
        M[i, (i + 1) % Q] = off
        M[i, (i - 1) % Q] = off
    return M


L = circ(U1)
W = circ(1.0)


def apply_mixed(p, d, k):
    """M_{d,k} p by tensor contractions; axis order: d-k L axes, then k W axes."""
    X = p.reshape((Q,) * d)
    for ax in range(d):
        M = L if ax < d - k else W
        X = np.tensordot(M, X, axes=([1], [ax]))
        X = np.moveaxis(X, 0, ax)
    return X.reshape(-1)


def energy(p, d, k):
    return float(p @ apply_mixed(p, d, k))


def polish(p, d, k, iters=3000, tol=1e-15):
    p = np.maximum(np.asarray(p, dtype=float), 0.0)
    p = p / p.sum()
    for it in range(iters):
        g = apply_mixed(p, d, k)
        E = float(p @ g)
        gmin = float(g.min())
        if E - gmin < tol:
            break
        sh = max(0.0, -gmin + 1e-13)
        p = p * (E + sh) / (g + sh)
        p = p / p.sum()
        if it % 25 == 0:
            j = int(np.argmin(g))
            num = E - g[j]
            den = E - 2.0 * g[j] + 1.0
            if num > 0 and den > 0:
                t = min(1.0, num / den)
                p = (1.0 - t) * p
                p[j] += t
    g = apply_mixed(p, d, k)
    E = float(p @ g)
    return p, 1.0 / E, E, E - float(g.min())


def tensor_seed(p1, d1, k1, p2, d2, k2):
    a = p1.reshape((Q,) * d1)
    b = p2.reshape((Q,) * d2)
    c = np.tensordot(a, b, axes=0)  # axes: L1 W1 L2 W2
    l1, w1, l2, w2 = d1 - k1, k1, d2 - k2, k2
    order = list(range(l1)) + list(range(d1, d1 + l2)) + list(range(l1, d1)) + list(range(d1 + l2, d1 + d2))
    c = np.transpose(c, order)
    return c.reshape(-1).copy()


# certified lower records alpha(C7^k) (alpha_k >= these; exact for k<=4)
ALPHA_LB = {0: 1, 1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1109}
PRIOR = ("research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/"
         "spectral_architect/results")
REPO = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"


def prior_path(d, k):
    return os.path.join(REPO, PRIOR, f"w3_best_{d}_{k}.npy")


t_start = time.time()
best = {}   # (d,k) -> dict(p, psi, E, kkt, source)
cells = [(d, k) for d in range(1, 7) for k in range(0, d + 1)]

# --- Stage 1: prior warm starts (read-only), independently polished ---
for d, k in cells:
    f = prior_path(d, k)
    if os.path.exists(f):
        p0 = np.load(f)
        p, psi, E, kkt = polish(p0, d, k, iters=2500)
        best[(d, k)] = dict(p=p, psi=psi, E=E, kkt=kkt, source="prior w3_best + own polish")
        print(f"stage1 ({d},{k}) psi={psi:.9f} kkt={kkt:.1e} [{time.time()-t_start:.1f}s]", flush=True)

# fill missing cells: k=0 is exact at uniform p (Psi_{d,0}=vartheta^d)
for d, k in cells:
    if (d, k) in best:
        continue
    if k == 0:
        p0 = np.ones(Q ** d) / (Q ** d)
        p, psi, E, kkt = polish(p0, d, k, iters=10)
        best[(d, k)] = dict(p=p, psi=psi, E=E, kkt=kkt, source="uniform (exact k=0)")
        print(f"fill ({d},{k}) psi={psi:.9f}", flush=True)
    elif k == d:
        # pure W_1: uniform on the best independent set found from prior or optimizer not available
        raise RuntimeError(f"missing independent-set seed for ({d},{k})")

# --- Stage 2: supermultiplicative tensor seeds from all splits (two passes) ---
for rnd in range(2):
    for d, k in cells:
        if k == 0 or k == d:
            continue
        changed = False
        for d1 in range(1, d):
            for k1 in range(0, min(k, d1) + 1):
                d2, k2 = d - d1, k - k1
                if k2 < 0 or k2 > d2:
                    continue
                if (d1, k1) not in best or (d2, k2) not in best:
                    continue
                p_t = tensor_seed(best[(d1, k1)]["p"], d1, k1, best[(d2, k2)]["p"], d2, k2)
                psi_t = 1.0 / energy(p_t, d, k)
                if psi_t > best[(d, k)]["psi"] * (1 + 1e-12):
                    p, psi, E, kkt = polish(p_t, d, k, iters=1500)
                    if psi > best[(d, k)]["psi"] + 1e-10:
                        best[(d, k)] = dict(p=p, psi=psi, E=E, kkt=kkt,
                                            source=f"tensor ({d1},{k1})x({d2},{k2})")
                        changed = True
        if changed:
            print(f"stage2 rnd{rnd} ({d},{k}) psi={best[(d,k)]['psi']:.9f} src={best[(d,k)]['source']}", flush=True)

# --- Stage 3: perturbation / basin-hopping around the best states, small cells ---
rng = np.random.default_rng(20261221)
for d in range(2, 6):
    for k in range(1, d):
        base = best[(d, k)]["p"]
        n_trials = 24 if d <= 3 else (10 if d == 4 else 3)
        for tr in range(n_trials):
            if tr % 2 == 0:
                p0 = np.abs(base * (1.0 + 0.5 * rng.normal(size=base.size)))
            else:
                p0 = base * (1.0 + 0.9 * rng.normal(size=base.size))
                p0 = np.abs(p0)
            p, psi, E, kkt = polish(p0, d, k, iters=1200)
            if psi > best[(d, k)]["psi"] + 1e-9:
                best[(d, k)] = dict(p=p, psi=psi, E=E, kkt=kkt,
                                    source=f"perturb basin-hop trial {tr}")
                print(f"stage3 ({d},{k}) -> psi={psi:.9f} [{time.time()-t_start:.1f}s]", flush=True)

# for d=6 only a few perturbations of the best states
for k in range(1, 6):
    base = best[(6, k)]["p"]
    for tr in range(2):
        p0 = np.abs(base * (1.0 + 0.35 * rng.normal(size=base.size)))
        p, psi, E, kkt = polish(p0, 6, k, iters=500)
        if psi > best[(6, k)]["psi"] + 1e-8:
            best[(6, k)] = dict(p=p, psi=psi, E=E, kkt=kkt,
                                source=f"perturb basin-hop trial {tr}")
            print(f"stage3 (6,{k}) -> psi={psi:.9f} [{time.time()-t_start:.1f}s]", flush=True)

# ---------------------------------------------------------------------------
# Summary table with rigorous upper bounds and affine diagnostics
# ---------------------------------------------------------------------------
rows = []
for d, k in cells:
    b = best[(d, k)]
    psi = b["psi"]
    theta = k / d
    logpsi = math.log(psi)
    # rigorous recorded non-DNN upper bounds (see README; U21-2a for r=d-k=1,
    # U21-2b for (2,1), U22-1 for (4,3))
    ub = VART ** d
    ub_note = "trivial Psi<=vartheta^d"
    if k == 1 and d - k == 1:  # (2,1)
        ub = min(ub, 10.434195979101121)
        ub_note = "U21-2b 10.4341959791"
    if (d, k) == (4, 3):
        ub = min(ub, 3811.0 / 33.0)
        ub_note = "U22-1 3811/33"
    if d - k == 1 and k >= 1:  # K2-cover r=1 recorded
        ub = min(ub, 3.5 * ALPHA_LB[k])
        ub_note = f"K2-cover r=1 {3.5*ALPHA_LB[k]:.6f}"
    prod_lb = (VART ** (d - k)) * ALPHA_LB[k]
    eps = logpsi - ((d - k) * math.log(VART) + math.log(ALPHA_LB[k]))
    rows.append(dict(
        d=d, k=k, theta=theta,
        psi_lower=psi, energy=b["E"], kkt_gap=b["kkt"],
        support=int((b["p"] > 1e-8).sum()),
        source=b["source"],
        psi_upper_recorded=ub, upper_note=ub_note,
        product_lower_bound=prod_lb,
        surplus_eps=eps, surplus_per_d=eps / d,
        logpsi_over_d=logpsi / d,
        vart_root_pow=VART ** (d - k) * (ALPHA_LB[k] ** (d / max(k, 1))) ** 0,  # placeholder removed below
    ))
    rows[-1].pop("vart_root_pow")

# discrete convexity diagnostics on the lower-bound proxies
conv = {}
for d in range(2, 7):
    sl = []
    for k in range(d):
        a = math.log(best[(d, k)]["psi"])
        c = math.log(best[(d, k + 1)]["psi"])
        sl.append(c - a)
    second = [sl[i + 1] - sl[i] for i in range(len(sl) - 1)]
    conv[str(d)] = dict(
        slopes=sl, second_differences=second,
        convex=(min(second) >= -1e-9) if second else True,
        values=[best[(d, k)]["psi"] for k in range(d + 1)],
    )

# threshold from convexity at d=6 endpoint
psi65 = best[(6, 5)]["psi"]
alpha6_needed_triv = psi65 ** 2 / (VART ** 6)
alpha6_needed_k2 = psi65 ** 2 / 1323.0

result = dict(
    constants=dict(u1=U1, vartheta=VART, vartheta2=VART ** 2, vartheta6=VART ** 6,
                   alpha_lb=ALPHA_LB, three_half=3.5),
    rows=rows,
    convexity_proxy=conv,
    convexity_d6_alpha6_threshold=dict(
        psi65_lower=psi65,
        alpha6_needed_trivial_ub=alpha6_needed_triv,
        alpha6_needed_k2_ub=alpha6_needed_k2,
        record_alpha6_lower=1109,
    ),
    elapsed_s=time.time() - t_start,
    honesty=("Rows are 1/(p^T M p) for feasible p: lower bounds on Psi, upper bounds on min energy. "
             "Only recorded non-DNN inequalities give upper bounds on Psi; exact squeezes only where they meet."),
)
# also dump best vectors for reproducibility (d<=5 only large; d=6 too, total ~1.5MB)
np.savez_compressed(os.path.join(OUT, "02_c7_best_vectors.npz"),
                    **{f"p_{d}_{k}": best[(d, k)]["p"] for d, k in cells})
with open(os.path.join(OUT, "02_c7_mixed_lab.json"), "w") as f:
    json.dump(result, f, indent=1)

print("\n d  k  theta   psi_lower      upper(rec)      surplus/d   kkt      supp")
for r in rows:
    print(f"{r['d']:2d} {r['k']:2d} {r['theta']:.3f}  {r['psi_lower']:.9f}  {r['psi_upper_recorded']:.6f}  "
          f"{r['surplus_per_d']:.5f}  {r['kkt_gap']:.1e}  {r['support']}")
print("\ndiscrete convexity (log lower-bound proxies):")
for d in range(2, 7):
    print(d, "slopes", [round(x, 5) for x in conv[str(d)]["slopes"]],
          "2nd", [round(x, 5) for x in conv[str(d)]["second_differences"]],
          "convex", conv[str(d)]["convex"])
print("alpha6 forced by (L) at d=6: >=", alpha6_needed_triv, "(trivial UB),", alpha6_needed_k2, "(K2 UB)")
print("elapsed", result["elapsed_s"])
