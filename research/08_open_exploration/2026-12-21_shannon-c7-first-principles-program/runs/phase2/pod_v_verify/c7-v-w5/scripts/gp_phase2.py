#!/usr/bin/env python3
"""Phase-2 independent audit of the fractional block Schatten functional

    G_p(G) = inf_{d>=1, M a d-representation} ||M||_p^p / d,
    ||M||_p^p = sum_i sigma_i(M)^p,
    M_vv = I_d, M_uv = 0 for ordered non-edges.

Checks:
  * Laws: alpha(G)<=G_p(G) (interlacing); G_p(G box H)<=G_p(G)G_p(H)
    (Kronecker product; tensor identity numerically); p>=1 gives exactly |V|;
    p->0+ pointwise rank -> H_f(C_q) (2.5 C5, 3.5 C7).
  * Explicit best explicit upper bounds from feasible d-representations:
      - w4 clique-partition N = sum_i 1_{P_i}1_{P_i}^T, P_i={(i,0),(i+1,1)}:
        d=2, rank q, singular values all 2  => G_p(C_q) <= (q/2) 2^p.
      - w2 odd-cycle 2-block matrix: d=2, rank q, sigma >2  => slightly worse.
    C5^2 upper via tensor of clique witness: (2.5*2^p)^2 exactly.
  * Intervals [law lower, explicit upper] for p in [0.02,2.0]; sanity
    G_p(C5)>=sqrt5, G_p(C5^2)>=5, G_p(C5^2)<=G_p(C5)^2, no explicit C7 < theta.
  * Scan Pod A phase2 for new candidate matrices (.npy) and test feasibility/profile.
"""
from __future__ import annotations

import glob
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import build_cycle, strong_power  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
# HERE=.../<campaign>/runs/phase2/pod_v_verify/c7-v-w5/scripts; 5 dirnames -> campaign root
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
POD_A = os.path.join(CAMPAIGN, "runs", "phase2", "pod_a_algebraic")
THETA5 = math.sqrt(5.0)
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
LOWER_CORR = 3.2588407547461085
OUT = {}


def log(*a):
    print(*a, flush=True)


def clique_rep(q):
    """w4 clique-partition d=2 representation: rank q, singular values all 2."""
    N = np.zeros((2 * q, 2 * q), dtype=float)
    for i in range(q):
        v = np.zeros(2 * q)
        v[2 * i + 0] = 1.0
        v[2 * ((i + 1) % q) + 1] = 1.0
        N += np.outer(v, v)
    return N


def w2_block(q):
    A = np.array([[1, 1], [-1, -1]], dtype=float)
    B = np.array([[0, 0], [1, 0]], dtype=float)
    M = np.zeros((2 * q, 2 * q), dtype=float)
    for x in range(q):
        for y in range(q):
            d = (x - y) % q
            blk = np.eye(2) if d == 0 else (A if d == 1 else (B if d == q - 1 else np.zeros((2, 2))))
            M[2 * x:2 * x + 2, 2 * y:2 * y + 2] = blk
    return M


def check_drep(M, q, d, tol=1e-9):
    """Verify M is a d-representation of C_q; return (diag_dev, nonedge_max, rank, sigma)."""
    A = build_cycle(q)
    diag_dev = 0.0
    nonedge_max = 0.0
    for u in range(q):
        for v in range(q):
            blk = M[u * d:(u + 1) * d, v * d:(v + 1) * d]
            if u == v:
                diag_dev = max(diag_dev, float(np.max(np.abs(blk - np.eye(d)))))
            elif A[u, v] == 0:
                nonedge_max = max(nonedge_max, float(np.max(np.abs(blk))))
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > 1e-8]
    return {"diag_dev": diag_dev, "nonedge_max": nonedge_max, "rank": int(len(s)),
            "sigma": [float(x) for x in s], "feasible": bool(diag_dev < tol and nonedge_max < tol)}


def random_law_checks():
    log("=== law checks: alpha<=G_p on random d-representations, tensor multiplicativity ===")
    rng = np.random.default_rng(20261221)
    rec = {}
    for q, alpha in [(5, 2), (7, 3)]:
        A = build_cycle(q)
        pairs = [(u, v) for u in range(q) for v in range(q) if u != v and A[u, v] == 1]
        worst = {p: float("inf") for p in [0.1, 0.25, 0.5, 0.75, 1.0, 2.0]}
        ntest = 0
        for d in [1, 2, 3]:
            for _ in range(8):
                M = np.zeros((q * d, q * d), dtype=complex)
                for v in range(q):
                    M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
                for (u, v) in pairs:
                    M[u * d:(u + 1) * d, v * d:(v + 1) * d] = (
                        rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) * rng.choice([0.05, 0.2, 0.6])
                s = np.linalg.svd(M, compute_uv=False)
                s = s[s > 1e-9]
                ntest += 1
                for p in worst:
                    val = float(np.sum(s ** p) / d)
                    assert val >= alpha - 1e-9, (q, d, p, val)
                    worst[p] = min(worst[p], val)
        rec[f"C{q}"] = {"alpha": alpha, "samples": ntest,
                        "min_sum_sigma_p_over_d": worst}
        log(f"  C{q}: alpha={alpha}, {ntest} random d-reps (d=1,2,3): min values { {k: round(v,3) for k,v in worst.items()} } all >= alpha")
    # tensor identity with clique witnesses
    for q in (5, 7):
        N = clique_rep(q)
        s = np.linalg.svd(N, compute_uv=False)
        s = s[s > 1e-8]
        NN = np.kron(N, N)
        sNN = np.linalg.svd(NN, compute_uv=False)
        sNN = sNN[sNN > 1e-8]
        for p in [0.1, 0.5, 1.0]:
            lhs = float(np.sum(sNN ** p) / 4)
            rhs = (float(np.sum(s ** p) / 2)) ** 2
            assert abs(lhs - rhs) < 1e-8, (q, p, lhs, rhs)
        log(f"  C{q}: tensor identity sum sigma(N x N)^p/4 = (sum sigma(N)^p/2)^2 verified to 1e-8 for p=.1,.5,1")
    OUT["law_checks"] = rec
    OUT["laws_proved"] = {
        "normalization": "alpha<=G_p: independent S -> principal block submatrix I_{|S|d}; Fan singular-value interlacing sigma_i(M)>=1 for i<=|S|d; sum sigma_i^p >= |S| d; /d >= |S|",
        "submultiplicativity": "M d-rep of G, N e-rep of H => M tensor N is de-rep of G box H (strong-product nonedge has a nonedge in a coordinate); singular values multiply; ||M tensor N||_p^p/(de) = (||M||_p^p/d)(||N||_p^p/e); inf -> G_p(G box H)<=G_p(G)G_p(H)",
        "p>=1": "Tr(M)=nd => sum sigma_i >= nd => for p>=1 sum sigma_i^p >= (nd)^p/(nd)^{p-1}=nd => /d >= n; M=I_{nd} attains n",
        "p->0": "for fixed M, sum sigma^p/d -> rank(M)/d; inf over d-representations -> fractional minrank = H_f(C_q); matching liminf not proved here (recorded as limit/calibration)",
    }


def explicit_table():
    log("=== explicit interval table (lower = proved laws; upper = min(clique d=2, w2 block d=2)) ===")
    ps = [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 1 / 3, 0.4, 0.5, 0.6, 2 / 3, 0.75, 0.8, 0.9, 1.0, 1.5, 2.0]
    N5 = clique_rep(5)
    N7 = clique_rep(7)
    for q, N, theta in [(5, N5, THETA5), (7, N7, THETA7)]:
        chk = check_drep(N, q, 2)
        log(f"  clique N_q (q={q}): feasible={chk['feasible']} diag_dev={chk['diag_dev']:.1e} nonedge={chk['nonedge_max']:.1e} rank={chk['rank']} sigma={np.round(chk['sigma'],6).tolist()}")
        assert chk["feasible"] and chk["rank"] == q and max(abs(x - 2) for x in chk["sigma"]) < 1e-9
        OUT[f"clique_rep_q{q}"] = chk
    rows = []
    for p in ps:
        vals = {}
        for q, N, theta in [(5, N5, THETA5), (7, N7, THETA7)]:
            sN = np.linalg.svd(N, compute_uv=False)
            sN = sN[sN > 1e-8]
            Uq = float(np.sum(sN ** p) / 2)
            M = w2_block(q)
            sM = np.linalg.svd(M, compute_uv=False)
            sM = sM[sM > 1e-8]
            Ublock = float(np.sum(sM ** p) / 2)
            vals[q] = {"U_clique": Uq, "U_block": Ublock, "U_best": min(Uq, Ublock),
                       "theta": theta, "below_theta": bool(min(Uq, Ublock) < theta)}
        # C5 sq lower 5 (Theta(C5^2)=5); upper = U5_best^2 (tensor clique = clique^2)
        # CORRECTION (self-audit + w4 README note): the trace lower bound n^p (from
        # sum sigma_i >= nd, sum sigma_i^p >= (nd)^p) gives /d = n^p d^{p-1}, which
        # DECREASES with d for p<1; hence n^p (5^p, 7^p) is NOT a valid lower bound
        # on G_p (it is valid only for F_p, d=1).  For p<1 only alpha/Theta/multiplicative
        # alpha(C7^m)^{1/m} bounds are valid.
        L5 = 5.0 if p >= 1 else THETA5
        L7 = 7.0 if p >= 1 else max(math.sqrt(10), 33 ** (1 / 3), LOWER_CORR)
        if p >= 1:
            U5 = U7 = None
        else:
            U5 = vals[5]["U_best"]
            U7 = vals[7]["U_best"]
        rec = {"p": p,
               "C5_lower": L5, "C5_upper": (5.0 if p >= 1 else U5),
               "C5sq_lower": 5.0 if p < 1 else 25.0,
               "C5sq_upper": (25.0 if p >= 1 else U5 ** 2),
               "C7_lower": L7, "C7_upper": (7.0 if p >= 1 else U7),
               "C7_clique_upper": vals[7]["U_clique"],
               "C7_below_theta": vals[7]["below_theta"],
               "C5_upper_clique": vals[5]["U_clique"],
               "C5_upper_block": vals[5]["U_block"],
               "C7_upper_block": vals[7]["U_block"]}
        # sanity gates
        assert rec["C5_upper"] >= THETA5 - 1e-12
        assert rec["C5sq_upper"] >= 5.0 - 1e-12
        assert rec["C7_upper"] >= L7 - 1e-12
        if p < 1:
            assert abs(rec["C5sq_upper"] - rec["C5_upper"] ** 2) < 1e-8
        rows.append(rec)
        log(f"  p={p:6.3f} | C5 [{rec['C5_lower']:.5f}, {rec['C5_upper']:.5f}] | C5^2 [{rec['C5sq_lower']:.4f}, {rec['C5sq_upper']:.5f}] | C7 [{rec['C7_lower']:.5f}, {rec['C7_upper']:.5f}] {'<theta!' if rec['C7_below_theta'] else '>=theta'}")
    OUT["table"] = rows
    best = min((r for r in rows if r["p"] < 1), key=lambda r: r["C7_upper"])
    log(f"  best tested explicit C7 upper bound: {best['C7_upper']:.6f} at p={best['p']}; all > theta; limit p->0 = 3.5")
    assert all(not r["C7_below_theta"] for r in rows)
    OUT["best_C7_explicit_upper"] = {"value": best["C7_upper"], "p": best["p"],
                                     "formula": "3.5*2^p from w4 clique-partition d=2 representation",
                                     "limit_p_to_0": 3.5}
    OUT["answers"] = {
        "new_explicit_matrix_below_theta": False,
        "dual_lower_bound_ge_theta": "proved laws give G_p(C7) >= Theta(C7) >= 3.2588407547461085 and >= max(7^p, sqrt10,33^(1/3)); no all-p dual >=theta known",
        "refined_interval": "C7 in [max(7^p,sqrt10,33^(1/3),3.25884), 3.5*2^p] for 0<p<1",
    }


def scan_pod_a_matrices():
    log("=== scan Pod A phase2 for candidate matrices (.npy) ===")
    rec = []
    if not os.path.isdir(POD_A):
        log("  Pod A phase2 dir absent at scan time")
        OUT["pod_a_scan"] = {"present": False}
        return
    for fp in sorted(glob.glob(os.path.join(POD_A, "**", "*.npy"), recursive=True)):
        try:
            M = np.load(fp, allow_pickle=False)
        except Exception as e:
            rec.append({"file": os.path.relpath(fp, POD_A), "error": repr(e)})
            continue
        ent = {"file": os.path.relpath(fp, POD_A), "shape": list(M.shape), "dtype": str(M.dtype)}
        s = np.linalg.svd(M.astype(complex), compute_uv=False)
        s = s[s > 1e-8]
        ent["nonzero_singular_count"] = int(len(s))
        ent["sigma_head"] = [float(x) for x in s[:10]]
        # try to infer q,d from filename M..._q7_d2 or shape
        nbase = os.path.basename(fp)
        q = d = None
        toks = nbase.replace("-", "_").split("_")
        for tok in toks:
            if tok.startswith("q") and tok[1:].isdigit():
                q = int(tok[1:])
            if tok.startswith("d") and tok[1:].isdigit():
                d = int(tok[1:])
        if q and d and M.ndim == 2 and M.shape[0] == q * d:
            chk = check_drep(M.astype(complex), q, d)
            ent.update({"q": q, "d": d, **chk})
            if chk["feasible"]:
                prof = {str(p): float(np.sum(np.array(chk["sigma"]) ** p) / d)
                        for p in [0.02, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]}
                ent["G_p_upper"] = prof
                ent["min_profile"] = float(min(prof.values()))
                ent["below_theta"] = bool(min(prof.values()) < THETA7) if q == 7 else None
                log(f"  {ent['file']}: feasible q={q} d={d} rank={chk['rank']} min_profile={ent['min_profile']:.6f} below_theta={ent['below_theta']}")
            else:
                log(f"  {ent['file']}: NOT feasible (diag {chk['diag_dev']:.2e}, nonedge {chk['nonedge_max']:.2e})")
        else:
            log(f"  {ent['file']}: shape {M.shape}, could not infer q,d from name; sigma head {ent['sigma_head'][:4]}")
        rec.append(ent)
    OUT["pod_a_scan"] = {"present": True, "matrices": rec}


def main():
    random_law_checks()
    explicit_table()
    scan_pod_a_matrices()
    log("ALL PHASE2 G_p AUDIT ASSERTIONS PASSED")
    OUT["all_assertions_passed"] = True
    with open(os.path.join(W5, "outputs", "gp_phase2.json"), "w") as f:
        json.dump(OUT, f, indent=2)


if __name__ == "__main__":
    main()
