#!/usr/bin/env python3
"""Spectral / HS-Gram analysis at m=11, and the exact LP reduction of the
S_m x Aut(C7^2)-invariant Hilbert-Schmidt Gram relaxation.

The W03 HS-Gram variables P (same-message block), Q (different-message block)
are Aut-invariant 49x49 matrices in the 10-dim commutative Bose-Mesner
algebra.  In its Fourier basis they are diagonal, so the whole 20-variable SDP
is exactly a small LP.  We solve it with scipy/HiGHS (no SCS, no floats-only
claim of an exact code).  All statements here are numerical diagnostics
unless explicitly labelled 'proven'.
"""
import os, sys, json, itertools, time
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common_struct as cs
from common_struct import clean

OUT = cs.OUT
LOG = []

def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s); print(s, flush=True)

def build_fourier():
    OM = cs.ORB_MATS
    rng = np.random.default_rng(20261221)
    H = sum(rng.normal() * OM[k] for k in range(10))
    H = 0.5 * (H + H.T)
    ev, U = np.linalg.eigh(H)
    E = np.array([np.diag(U.T @ OM[k] @ U) for k in range(10)])
    # check simultaneous diagonalisation
    off_res = max(float(np.max(np.abs(U.T @ OM[k] @ U - np.diag(E[k])))) for k in range(10))
    # deterministic cluster of eigenvalues by value
    order = np.argsort(ev)
    groups = []
    for idx in order:
        if not groups or abs(ev[idx] - ev[groups[-1][0]]) > 1e-7:
            groups.append([idx])
        else:
            groups[-1].append(idx)
    Egroup = np.zeros((10, len(groups)))
    for c, idx in enumerate(groups):
        for k in range(10):
            vals = E[k, idx]
            assert float(np.max(np.abs(vals - vals.mean()))) < 1e-7
            Egroup[k, c] = float(vals.mean())
    mult = np.array([len(g) for g in groups], dtype=int)
    rowc = np.array([int(round(OM[k].sum(axis=1)[0])) for k in range(10)], dtype=float)
    return Egroup, mult, rowc, off_res

EGROUP, MULT, ROWC, OFF_RES = build_fourier()
CONFK = [k for k, o in enumerate(cs.ORBITS) if o in cs.CONF_ORBITS]

def solve_lp(m, cvec=None, extra_eq=None, extra_ub=None):
    """Variables x=(p0..p9,q0..q9).  min cvec.x over HS-Gram feasible set."""
    if cvec is None:
        cvec = np.zeros(20)
    A = []; b = []
    for c in range(10):
        # P-Q PSD: sum (pk-qk) E[k,c] >= 0  ->  -sum <=0
        row = np.zeros(20); row[:10] = -EGROUP[:, c]; row[10:] = EGROUP[:, c]
        A.append(row); b.append(0.0)
    for c in range(10):
        # P+(m-1)Q PSD
        row = np.zeros(20); row[:10] = -EGROUP[:, c]; row[10:] = -(m - 1) * EGROUP[:, c]
        A.append(row); b.append(0.0)
    # row sum zero: sum (p-q)*rowc = 0
    Aeq = [np.concatenate([ROWC, -ROWC])]
    beq = [0.0]
    # trace P = 49 p0 = 1
    tr = np.zeros(20); tr[0] = 49.0
    Aeq.append(tr); beq.append(1.0)
    if extra_eq:
        for row, rhs in extra_eq:
            Aeq.append(np.asarray(row, dtype=float)); beq.append(float(rhs))
    bounds = [(0.0, None)] * 20
    for k in CONFK:
        bounds[10 + k] = (0.0, 0.0)
    res = linprog(cvec, A_ub=np.array(A), b_ub=np.array(b),
                  A_eq=np.array(Aeq), b_eq=np.array(beq),
                  bounds=bounds, method="highs")
    return res

def x_to_matrices(x, m):
    p = x[:10]; q = x[10:]
    mu_pq = EGROUP.T @ (p - q)       # eigenvalues of P-Q on character orbits
    mu_pq = np.maximum(mu_pq, 0.0)
    mu_n = EGROUP.T @ (p + (m - 1) * q)
    mu_n = np.maximum(mu_n, 0.0)
    # reconstruct P,Q matrices from orbit coefficients
    Pmat = sum(p[k] * cs.ORB_MATS[k] for k in range(10))
    Qmat = sum(q[k] * cs.ORB_MATS[k] for k in range(10))
    return p, q, mu_pq, mu_n, Pmat, Qmat

def rank_from_eigs(mu, mult, tol=1e-9):
    return int(np.sum(mult[mu > tol]))

def main():
    out = {"script": "04_hsgram_spectral.py", "agent": "qd-p2-w16",
           "status": "numerical_LP_and_diagnostics_not_code",
           "fourier_reduction": {
               "char_orbit_multiplicities": [int(x) for x in MULT],
               "offdiag_diagonalisation_residual": OFF_RES,
               "Egroup_rows_orbit_algebra": [[float(v) for v in row] for row in EGROUP],
               "orbit_labels": [str(list(o)) for o in cs.ORBITS],
               "orbit_row_counts": [int(x) for x in ROWC],
               "variables": "p_0..p_9 (P on 10 orbits), q_0..q_9 (Q); q=0 on confusable orbits",
               "trace_normalisation": "49*p0 = Tr(P) = 1",
           }}
    # --- feasibility m=9..12 ---
    feas = {}
    for m in (9, 10, 11, 12, 13):
        t0 = time.time()
        r = solve_lp(m)
        feas[str(m)] = {"status": int(r.status), "message": str(r.message),
                        "feasible": bool(r.status == 0),
                        "runtime_sec": round(time.time() - t0, 4)}
        P("HS-Gram LP m=%d: status=%d feasible=%s" % (m, r.status, r.status == 0))
    out["feasibility"] = feas
    m = 11
    # --- extreme spectral ranges of each Fourier eigenvalue at m=11 ---
    r0 = solve_lp(m, np.zeros(20))
    assert r0.status == 0, r0.message
    x0 = r0.x
    p0, q0, mu_pq0, mu_n0, Pm0, Qm0 = x_to_matrices(x0, m)
    spec = {"baseline_point": {
        "p_orbits": [float(v) for v in p0], "q_orbits": [float(v) for v in q0],
        "eigs_P_minus_Q_by_char_orbit": [float(v) for v in mu_pq0],
        "eigs_P_plus_10Q_by_char_orbit": [float(v) for v in mu_n0],
        "rank_P_minus_Q": rank_from_eigs(mu_pq0, MULT),
        "rank_P_plus_10Q": rank_from_eigs(mu_n0, MULT),
        "rank_G_avg": (m - 1) * rank_from_eigs(mu_pq0, MULT) + rank_from_eigs(mu_n0, MULT),
        "trace_P": float(np.trace(Pm0).real), "trace_Q": float(np.trace(Qm0).real),
        "min_eig_P_minus_Q": float(np.linalg.eigvalsh(Pm0 - Qm0).min()),
        "min_eig_P_plus_10Q": float(np.linalg.eigvalsh(Pm0 + 10 * Qm0).min()),
    }}
    # min/max each eigenvalue via LP
    ranges = {"P_minus_Q": [], "N": []}
    for c in range(10):
        er = np.zeros(20); er[:10] = EGROUP[:, c]; er[10:] = -EGROUP[:, c]
        rmin = solve_lp(m, er); rmax = solve_lp(m, -er)
        ranges["P_minus_Q"].append({
            "char_orbit": c, "multiplicity": int(MULT[c]),
            "min": float(rmin.fun) if rmin.status == 0 else None,
            "max": float(-rmax.fun) if rmax.status == 0 else None,
            "forced_positive": bool(rmin.status == 0 and rmin.fun > 1e-9),
            "can_be_zero": bool(rmin.status == 0 and rmax.status == 0 and rmin.fun <= 0 <= -rmax.fun),
        })
        er2 = np.zeros(20); er2[:10] = EGROUP[:, c]; er2[10:] = (m - 1) * EGROUP[:, c]
        rmin2 = solve_lp(m, er2); rmax2 = solve_lp(m, -er2)
        ranges["N"].append({
            "char_orbit": c, "multiplicity": int(MULT[c]),
            "min": float(rmin2.fun) if rmin2.status == 0 else None,
            "max": float(-rmax2.fun) if rmax2.status == 0 else None,
            "forced_positive": bool(rmin2.status == 0 and rmin2.fun > 1e-9),
            "can_be_zero": bool(rmin2.status == 0 and rmax2.status == 0 and rmin2.fun <= 0 <= -rmax2.fun),
        })
    spec["eigenvalue_ranges"] = ranges
    forced_pq = sum(r["multiplicity"] for r in ranges["P_minus_Q"] if r["forced_positive"])
    spec["forced_positive_rank_P_minus_Q"] = int(forced_pq)
    P("P-Q forced-positive eigenvalues count (with multiplicity): %d / 49; zero trivial char forced by row sum" % forced_pq)
    P("P-Q min eigen by orbit:", [round(r["min"], 6) for r in ranges["P_minus_Q"]])
    P("N min eigen by orbit:", [round((r["min"] if r["min"] is not None else 0), 6) for r in ranges["N"]])
    # --- rank N minimisation over orbit-character zero patterns (exhaustive 2^10 subsets) ---
    bestN = None
    for mask in range(1, 1 << 10):
        z_orbs = [c for c in range(10) if (mask >> c) & 1]
        eqs = []
        for c in z_orbs:
            er = np.zeros(20); er[:10] = EGROUP[:, c]; er[10:] = (m - 1) * EGROUP[:, c]
            eqs.append((er, 0.0))
        rr = solve_lp(m, np.zeros(20), extra_eq=eqs)
        if rr.status == 0:
            # rank bound: assume those zero; other eigenvalues may also be zero -> actual rank <= 49 - sum(mult[z])
            # numeric check using returned point
            p, q, mu_pq, mu_n, _, _ = x_to_matrices(rr.x, m)
            zmult = int(MULT[z_orbs].sum())
            rk_num = rank_from_eigs(mu_n, MULT, tol=1e-8)
            cand = (zmult, rk_num, z_orbs)
            if bestN is None or cand[0] > bestN[0]:
                bestN = cand
    if bestN is not None:
        spec["rank_N_minimisation"] = {
            "max_zero_multiplicity_forced": int(bestN[0]),
            "min_rank_N_upper_bound_from_zero_pattern": int(bestN[1]),
            "zero_char_orbits": [int(c) for c in bestN[2]],
            "note": "LP found a feasible point; rank evaluated numerically on it",
        }
        P("rank(N) minimisation: max zero multiplicity %d -> rank(N) <= %d (numeric rank of LP point %d)" % (
            bestN[0], 49 - bestN[0], bestN[1]))
    # --- random linear objectives: rank statistics of symmetric Gram ---
    rng = np.random.default_rng(20261221)
    ranks = []
    for _ in range(400):
        cvec = rng.normal(size=20)
        rr = solve_lp(m, cvec)
        if rr.status != 0:
            continue
        p, q, mu_pq, mu_n, _, _ = x_to_matrices(rr.x, m)
        r1 = rank_from_eigs(mu_pq, MULT, tol=1e-9)
        r2 = rank_from_eigs(mu_n, MULT, tol=1e-9)
        ranks.append((r1, r2, (m - 1) * r1 + r2))
    ranks = np.array(ranks)
    spec["random_linear_objectives"] = {
        "n_solved": int(len(ranks)),
        "rank_P_minus_Q_unique": sorted(set(int(x) for x in ranks[:, 0])),
        "rank_P_plus_10Q_unique": sorted(set(int(x) for x in ranks[:, 1])),
        "rank_G_avg_min": int(ranks[:, 2].min()),
        "rank_G_avg_max": int(ranks[:, 2].max()),
        "rank_G_avg_values": {str(int(v)): int(np.sum(ranks[:, 2] == v)) for v in sorted(set(ranks[:, 2]))},
    }
    P("random 400 LP objectives: rank(P-Q) values %s ; rank(N) values %s ; rank G_avg %d..%d" % (
        spec["random_linear_objectives"]["rank_P_minus_Q_unique"],
        spec["random_linear_objectives"]["rank_P_plus_10Q_unique"],
        spec["random_linear_objectives"]["rank_G_avg_min"],
        spec["random_linear_objectives"]["rank_G_avg_max"]))
    out["m11_spectral"] = spec
    # --- dimension table with honest interpretation ---
    dim_table = []
    for d in range(7, 12):
        # interpretation A: matrix side r=d (local Hilbert dim d); vec-space dim d^2
        # interpretation B: prior GNS convention r=d^2 (local matrix side d^2); vec dim d^4
        dim_table.append({
            "d": d,
            "matrix_side_r_if_d_is_local_dim": d,
            "gram_rank_bound_d2": d * d,
            "matrix_side_r_if_d_is_GNS_degree": d * d,
            "gram_rank_bound_d4": d ** 4,
        })
    out["dimension_table"] = {
        "rows": dim_table,
        "symmetric_sector_rank_floor_G_avg": int(spec["random_linear_objectives"]["rank_G_avg_min"]) if "random_linear_objectives" in spec else None,
        "note": ("The S_m x Aut invariant LP sector has rank(G_avg) >= 489 > d^2 for d<=22, "
                 "but S_m averaging of a message-asymmetric ensemble can increase Gram rank. "
                 "Therefore this is NOT a valid exclusion of general ensembles at d=7..11; "
                 "it only excludes the fully message-symmetric HS-Gram ansatz. "
                 "The HS-Gram relaxation itself is dimension-free and feasible at m=11."),
    }
    # --- empirical raw Gram ranks of prior near-candidates (from inventory) ---
    inv_path = os.path.join(OUT, "support_inventory.json")
    if os.path.exists(inv_path):
        with open(inv_path) as f:
            inv = json.load(f)
        raw = {}
        for nm, rec in inv.get("candidates", {}).items():
            hg = rec.get("hs_gram_raw", {})
            raw[nm] = {"r": rec["r"], "r_squared": rec["r"] ** 2,
                       "rank_rel1e-6": hg.get("rank_rel1e-6"),
                       "rank_rel1e-9": hg.get("rank_rel1e-9"),
                       "rank_rel1e-12": hg.get("rank_rel1e-12"),
                       "trace": hg.get("trace"), "trace_G2": hg.get("trace_G2"),
                       "max_eig": hg.get("max_eig")}
        out["raw_gram_ranks_prior_near_candidates"] = raw
    with open(os.path.join(OUT, "hsgram_spectral.json"), "w") as f:
        json.dump(clean(out), f, indent=1)
    with open(os.path.join(OUT, "hsgram_spectral.log"), "w") as f:
        f.write("\n".join(LOG) + "\n")
    P("wrote hsgram_spectral.json")

if __name__ == "__main__":
    main()
