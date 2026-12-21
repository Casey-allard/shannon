#!/usr/bin/env python3
"""w5 Phase-11 audit of Gibbs/CE identities at u1 and CE RHS samples."""
from __future__ import annotations
import itertools, json, math, os, sys
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P = 7; B = [0, 1, 2, 5, 6]
TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
U1 = 1 / (2 * math.cos(math.pi / 7))
W1 = np.eye(7) + U1 * np.array([[1 if (i - j) % 7 in (1, 6) else 0 for j in range(7)] for i in range(7)])


def Wmat(n):
    W = np.array([[1.0]])
    for _ in range(n):
        W = np.kron(W, W1)
    return W


def hbin(x):
    if x <= 1e-15 or x >= 1 - 1e-15:
        return 0.0
    return -x * math.log(x) - (1 - x) * math.log(1 - x)


def eval_p(p, n, W=None, name=""):
    p = np.asarray(p, float); N = 7 ** n
    if W is None:
        W = Wmat(n)
    m = TH ** (-n); t = p / m
    Wt = W @ t
    K = t[None, :] * W  # rows x
    # q marginals & Ea
    q = p[:, None] * K
    qx = q.sum(1); qy = q.sum(0)
    # adjacency count a(x,y): coordinatewise number of unequal adjacent coords where W>0
    states = list(itertools.product(range(7), repeat=n))
    # q nonzero only if W>0; E[a] = sum q_xy * a_xy
    nz = np.argwhere(q > 1e-18)
    Ea = 0.0
    for x, y in nz:
        if W[x, y] > 0:
            a = sum(1 for j in range(n) if states[x][j] != states[y][j])
            Ea += q[x, y] * a
    Lam = Ea / n
    H = -sum(x * math.log(x) for x in p if x > 1e-15)
    L = n * math.log(TH)
    HYX = 0.0
    for x in range(N):
        if p[x] > 1e-15:
            HYX += -p[x] * sum(k * math.log(k) for k in K[x] if k > 1e-15)
    nLam = n * Lam * math.log(1 / U1)
    CE = m * sum(t[i] * hbin(t[i]) for i in range(N) if t[i] > 0) - nLam
    rec = {
        "name": name, "n": n, "sum_p": float(p.sum()), "min_p": float(p.min()),
        "sum_t": float(t.sum()), "theta_n": TH ** n,
        "max_abs_Wt_minus_1": float(np.max(np.abs(Wt - 1))),
        "max_rowsum_K_minus_1": float(np.max(np.abs(K.sum(1) - 1))),
        "max_qX_minus_p": float(np.max(np.abs(qx - p))), "max_qY_minus_p": float(np.max(np.abs(qy - p))),
        "H": H, "L": L, "H_minus_L": H - L,
        "m_sum_t_neg_ln_t": float(m * sum(t[i] * (-math.log(t[i])) for i in range(N) if t[i] > 0)),
        "H_Y_given_X": HYX,
        "Lambda": Lam, "nLambda_ln_1_u1": nLam,
        "H_minus_L_plus_nLam": H - L + nLam,
        "identity_HYX_eq_HminusL_plus_nLam": bool(abs(HYX - (H - L + nLam)) < 1e-9),
        "CE_RHS": CE,
        "CE_RHS_positive": bool(CE > 0),
        "HminusL_ge_CE_RHS": bool((H - L) >= CE - 1e-9),
        "HminusL_exact": H - L,
        "note": "h(t)=-t ln t-(1-t)ln(1-t) binary entropy; CE RHS=m sum_x t_x h(t_x)-n Lambda ln(1/u1).",
    }
    return rec


def build_constraints(n):
    states = list(itertools.product(range(P), repeat=n)); N = len(states)
    rows = []; seen = set()
    for f in itertools.product(B, repeat=n):
        if all(v == 0 for v in f) or f in seen:
            continue
        neg = tuple((-v) % P for v in f); seen.add(f); seen.add(neg)
        rc = np.zeros(N); rs = np.zeros(N)
        for i, x in enumerate(states):
            dot = sum(f[j] * x[j] for j in range(n)) % P
            rc[i] = math.cos(2 * math.pi * dot / P); rs[i] = math.sin(2 * math.pi * dot / P)
        rows.append(rc); rows.append(rs)
    return np.array(rows), states


def main():
    out = {"checks": {}, "discrepancies": []}
    # n=3 hyperplane
    Hset = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]
    pH = np.zeros(343)
    for x in Hset:
        pH[x[0] * 49 + x[1] * 7 + x[2]] = 1 / 49
    out["checks"]["hyperplane_n3"] = eval_p(pH, 3, name="hyperplane_H")
    # n=1 vertex p1
    p1 = np.array([(1 + 2 * U1 * math.cos(2 * math.pi * 3 * x / 7)) / 7 for x in range(7)])
    out["checks"]["n1_vertex"] = eval_p(p1, 1, name="p1_vertex")
    # n=2 candidates
    leadp = os.path.join(CAMPAIGN, "runs", "phase8", "pod_s_spectral", "lead", "outputs", "n2_extreme_best.npy")
    if os.path.exists(leadp):
        out["checks"]["lead_n2"] = eval_p(np.load(leadp), 2, name="lead_n2_extreme")
    w2p = os.path.join(CAMPAIGN, "runs", "phase8", "pod_s_spectral", "w2_entropy_search", "outputs", "03_collision_n2.json")
    if os.path.exists(w2p):
        w2 = json.load(open(w2p))
        out["checks"]["w2_n2_collision"] = eval_p(np.array(w2["best_collision_p"]), 2, name="w2_best_collision")
        out["checks"]["w2_n2_minH"] = eval_p(np.array(w2["best_entropy_p"]), 2, name="w2_minH")
    # random LP vertices n2 (30 samples)
    C2, _ = build_constraints(2)
    Aeq = np.vstack([np.ones((1, 49)), C2]); beq = np.zeros(Aeq.shape[0]); beq[0] = 1.0
    rng = np.random.default_rng(20261223)
    W2 = Wmat(2)
    samples = []
    for it in range(30):
        c = rng.normal(size=49)
        res = linprog(c, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * 49, method="highs")
        if not res.success:
            continue
        rec = eval_p(res.x, 2, W=W2, name=f"LP{it}")
        samples.append(rec)
    if samples:
        out["checks"]["random_LP_n2"] = {
            "num": len(samples),
            "min_CE_RHS": min(r["CE_RHS"] for r in samples),
            "max_CE_RHS": max(r["CE_RHS"] for r in samples),
            "all_CE_positive": all(r["CE_RHS"] > 0 for r in samples),
            "all_HminusL_ge_CE": all(r["HminusL_ge_CE_RHS"] for r in samples),
            "target_strong_n2": 0.0980115451234841 * 2,
            "target_weak_n2": 0.0749539 * 2,
            "CE_minus_strong": min(r["CE_RHS"] for r in samples) - 0.0980115451234841 * 2,
            "CE_minus_weak": min(r["CE_RHS"] for r in samples) - 0.0749539 * 2,
            "note": "CE RHS alone is weaker than strong/weak H-L targets; all sample CE positive.",
        }
    # n3 other candidates: lead sparse, cosets random, product
    lp3 = os.path.join(CAMPAIGN, "runs", "phase9", "pod_s_spectral", "lead", "outputs", "n3_best_sparse.npy")
    if os.path.exists(lp3):
        out["checks"]["lead_n3_sparse"] = eval_p(np.load(lp3), 3, name="lead_n3_sparse")
    coset_idx = {}
    for x in itertools.product(range(7), repeat=3):
        coset_idx.setdefault((x[0] + 2 * x[1] + 3 * x[2]) % 7, []).append(x[0] * 49 + x[1] * 7 + x[2])
    rngd = np.random.default_rng(20261223)
    cs = []
    for it in range(8):
        w = rngd.dirichlet(np.ones(7)); p = np.zeros(343)
        for c in range(7):
            for ind in coset_idx[c]:
                p[ind] = w[c] / 49
        cs.append(eval_p(p, 3, name=f"coset{it}"))
    out["checks"]["coset_mixtures_n3"] = {
        "num": len(cs), "min_CE_RHS": min(r["CE_RHS"] for r in cs),
        "all_CE_positive": all(r["CE_RHS"] > 0 for r in cs),
        "min_H_minus_L": min(r["H_minus_L"] for r in cs),
        "note": "8 Dirichlet coset mixtures; CE RHS positive.",
    }
    # target values
    out["targets"] = {
        "strong_per_n": 0.0980115451234841, "weak_per_n": 0.0749539,
        "HminusL_hyperplane_n3": out["checks"]["hyperplane_n3"]["H_minus_L"],
        "CE_hyperplane_n3": out["checks"]["hyperplane_n3"]["CE_RHS"],
        "CE_hyperplane_n3_phase6_reference": 0.11745586,
    }
    out["pass"] = out["checks"]["hyperplane_n3"]["identity_HYX_eq_HminusL_plus_nLam"] and out["checks"]["hyperplane_n3"]["CE_RHS_positive"]
    with open(os.path.join(OUT_ROOT, "ce_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-11 Gibbs/CE audit")
    print("=" * 78)
    for k in ("hyperplane_n3", "n1_vertex", "lead_n2", "w2_n2_collision", "w2_n2_minH", "lead_n3_sparse"):
        r = out["checks"].get(k)
        if r:
            print(k, "H-L", round(r["H_minus_L"], 9), "CE", round(r["CE_RHS"], 9),
                  "HYX id", r["identity_HYX_eq_HminusL_plus_nLam"], "Wt", r["max_abs_Wt_minus_1"])
    if "random_LP_n2" in out["checks"]:
        print("random LP n2:", out["checks"]["random_LP_n2"])
    if "coset_mixtures_n3" in out["checks"]:
        print("cosets n3:", out["checks"]["coset_mixtures_n3"])
    print("targets:", out["targets"])
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
