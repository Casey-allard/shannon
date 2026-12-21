#!/usr/bin/env python3
"""Commutant / generated-algebra structure of the near-candidates and of the
Lovasz-theta optimal orthogonal representation on C7 strong C7."""
import os, sys, json, time, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common_struct as cs
from common_struct import clean, qstats

OUT = cs.OUT
NV = cs.NV
LOG = []

def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s); print(s, flush=True)

def rref_rank(flat, tol=1e-8):
    """Rank of rows of complex matrix flat (ngens x n) via SVD."""
    s = np.linalg.svd(flat, compute_uv=False)
    if s.size == 0:
        return 0
    return int(np.sum(s > tol * s[0]))

def commutant_dim_graph(gens, r, rng, max_tries=30):
    """If a generic Hermitian combination has simple spectrum, the commutant
    of {gens} consists of matrices diagonal in its eigenbasis.  In that basis
    X=U diag(x) U^H commutes with B iff x_p = x_q whenever B'_{pq}!=0.
    Commutant dimension = number of connected components of the union graph."""
    ng = gens.shape[0]
    best_gap = -1.0
    best = None
    for attempt in range(max_tries):
        coeff = rng.normal(size=ng)
        H = np.tensordot(coeff, gens, axes=(0, 0))
        H = cs.herm(H)
        ev, U = np.linalg.eigh(H)
        evs = np.sort(ev)
        gaps = np.diff(evs)
        scale = max(1.0, float(np.max(np.abs(evs))))
        mingap = float(gaps.min()) if gaps.size else 1.0
        if mingap > best_gap:
            best_gap = mingap
            best = (ev, U)
        if mingap > 1e-7 * scale:
            break
    ev, U = best
    # transformed generators
    Uh = U.conj().T
    Bp = np.einsum('ab,gbc,cd->gad', Uh, gens, U, optimize=True)
    # relative threshold for nonzero off-diagonal
    gmax = float(np.max(np.abs(Bp)))
    tol = 1e-9 * max(gmax, 1e-300)
    # union-find on r nodes
    parent = list(range(r))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: parent[rb] = ra
    # aggregate: any generator with magnitude > tol connects p,q
    adj = np.max(np.abs(Bp), axis=0)  # (r,r)
    for p in range(r):
        for q in range(p + 1, r):
            if adj[p, q] > tol:
                union(p, q)
    comps = {}
    for p in range(r):
        comps.setdefault(find(p), []).append(p)
    dims = sorted([len(v) for v in comps.values()], reverse=True)
    degree = (adj > tol).sum(axis=0) - (np.diag(adj) > tol)
    return {
        "commutant_dim": len(dims),
        "eigenbasis_blocks": dims,
        "generic_H_min_eigenvalue_gap": float(best_gap),
        "generic_H_gap_relative": float(best_gap / max(1.0, float(np.max(np.abs(ev))))),
        "Bp_max_abs": gmax,
        "connect_threshold": tol,
        "min_degree_in_connectivity_graph": int(degree.min()),
    }

def analyze_candidate_algebra(name, rho, betas):
    t0 = time.time()
    r = rho.shape[0]
    b = cs.herm(betas)
    m, nv, _, _ = b.shape
    gens = b.reshape(m * nv, r, r)
    # include identity? commutant unaffected by scalar identity; span includes I separately
    I = np.eye(r, dtype=np.complex128)[None]
    gensI = np.concatenate([I, gens], axis=0)
    flat = gensI.reshape(gensI.shape[0], r * r)
    # complex linear span of generators (not the full algebra unless products close)
    span_dim = rref_rank(flat, tol=1e-8)
    rng = np.random.default_rng(20261221 + r)
    cdim = commutant_dim_graph(gens, r, rng)
    # commutators on sampled pairs (normalised Frobenius)
    ng = gens.shape[0]
    fro = np.sqrt(np.sum(np.abs(gens) ** 2, axis=(1, 2)))
    idx1 = rng.integers(0, ng, size=3000)
    idx2 = rng.integers(0, ng, size=3000)
    comm_rel = []
    comm_abs = []
    for a_i, b_i in zip(idx1.tolist(), idx2.tolist()):
        if a_i == b_i:
            continue
        C = gens[a_i] @ gens[b_i] - gens[b_i] @ gens[a_i]
        nc = float(np.sqrt(np.sum(np.abs(C) ** 2)))
        comm_abs.append(nc)
        denom = fro[a_i] * fro[b_i]
        comm_rel.append(nc / denom if denom > 0 else 0.0)
    comm_rel = np.array(comm_rel); comm_abs = np.array(comm_abs)
    out = {
        "name": name, "r": r, "n_generators": int(ng),
        "generator_span_complex_dim": int(span_dim),
        "full_matrix_algebra_dim_r2": int(r * r),
        "generator_span_fraction_of_M_r": float(span_dim / (r * r)),
        "commutant": cdim,
        "algebra_is_full_M_r_follows_from_commutant_dim_1": bool(cdim["commutant_dim"] == 1),
        "commutator_sample": {
            "n_pairs": int(len(comm_rel)),
            "relative_fro_max": float(comm_rel.max()),
            "relative_fro_median": float(np.median(comm_rel)),
            "relative_fro_mean": float(comm_rel.mean()),
            "count_rel_gt_1e-6": int(np.sum(comm_rel > 1e-6)),
            "abs_fro_max": float(comm_abs.max()),
            "abs_fro_median": float(np.median(comm_abs)),
        },
        "elapsed_sec": round(time.time() - t0, 3),
    }
    return out

def theta_representation():
    import cvxpy as cp
    OUTD = {}
    NVl = cs.NV
    Edges = cs.EDGES
    t0 = time.time()
    X = cp.Variable((NVl, NVl), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for u, v in Edges:
        cons.append(X[u, v] == 0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    pr.solve(solver=cp.CLARABEL)
    Xv = np.asarray(X.value, dtype=float)
    Xv = 0.5 * (Xv + Xv.T)
    OUTD["solver"] = "CLARABEL"
    OUTD["status"] = str(pr.status)
    OUTD["value"] = float(pr.value)
    OUTD["runtime_sec"] = round(time.time() - t0, 2)
    OUTD["min_eig_X"] = float(np.linalg.eigvalsh(Xv).min())
    OUTD["max_edge_abs"] = float(max(abs(Xv[u, v]) for u, v in Edges))
    OUTD["trace_X"] = float(np.trace(Xv))
    ev = np.linalg.eigvalsh(Xv)[::-1]
    OUTD["eigenvalues_full"] = [float(x) for x in ev]
    # cluster eigenvalues
    clusters = []
    for x in ev:
        if not clusters or abs(x - clusters[-1]["value"]) > 1e-8:
            clusters.append({"value": float(x), "multiplicity": 1})
        else:
            clusters[-1]["multiplicity"] += 1
            clusters[-1]["value"] = 0.5 * (clusters[-1]["value"] + float(x))
    OUTD["eigenvalue_clusters"] = clusters
    OUTD["rank_at_tol_1e-8"] = int(np.sum(ev > 1e-8))
    nz = [c for c in clusters if c["value"] > 1e-8]
    OUTD["algebra_generated_by_X"] = {
        "kind": "single symmetric matrix X_opt, diagonalised by Fourier/orbital algebra",
        "complex_dim_equals_number_distinct_eigenvalues": len(set(round(c["value"], 10) for c in clusters)),
        "n_distinct_eigenvalues": len(clusters),
        "abelian": True,
        "commutant_dim": int(sum(c["multiplicity"] ** 2 for c in clusters)),
        "commutant_blocks_multiplicities": [c["multiplicity"] for c in clusters],
    }
    # average X onto Aut-invariant orbital algebra (least squares)
    basis = cs.ORB_MATS.reshape(10, NVl * NVl).T  # (2401,10) real
    coef, *_ = np.linalg.lstsq(basis, Xv.reshape(-1), rcond=None)
    Xorb = (basis @ coef).reshape(NVl, NVl)
    OUTD["orbital_projection"] = {
        "orbital_values": {str(list(o)): float(coef[k]) for k, o in enumerate(cs.ORBITS)},
        "max_abs_deviation_X_from_orbital_algebra": float(np.max(np.abs(Xv - Xorb))),
        "entrywise_min": float(coef.min()),
        "entrywise_nonnegative": bool(coef.min() >= -1e-9),
    }
    # orbital (Bose-Mesner) algebra closure
    rng = np.random.default_rng(20261221)
    max_closure_res = 0.0
    max_comm = 0.0
    for _ in range(5):
        c1 = rng.normal(size=10); c2 = rng.normal(size=10)
        A1 = sum(c1[k] * cs.ORB_MATS[k] for k in range(10))
        A2 = sum(c2[k] * cs.ORB_MATS[k] for k in range(10))
        Z = A1 @ A2
        cc, *_ = np.linalg.lstsq(basis, Z.reshape(-1), rcond=None)
        max_closure_res = max(max_closure_res, float(np.max(np.abs(Z - (basis @ cc).reshape(NVl, NVl)))))
        max_comm = max(max_comm, float(np.max(np.abs(A1 @ A2 - A2 @ A1))))
    OUTD["orbital_algebra"] = {
        "dimension": 10,
        "associative_closure_max_residual": max_closure_res,
        "max_commutator_norm": max_comm,
        "commutative": bool(max_comm < 1e-10),
        "commutant_dim": 10,
        "note": "10-dim commutative Bose-Mesner/Hecke algebra; equals its own commutant in M_49",
    }
    # factor X_opt as Gram of an orthogonal representation V (rows v_u)
    w, U = np.linalg.eigh(Xv)
    keep = w > 1e-7
    V = U[:, keep] * np.sqrt(w[keep])[None, :]
    OUTD["orthogonal_representation"] = {
        "n_vertices": NVl, "dimension_rank": int(keep.sum()),
        "norm_sq_per_vertex": qstats(np.sum(V * V, axis=1)),
        "max_edge_inner_product": float(max(abs(V[u] @ V[v]) for u, v in Edges)),
        "max_edge_inner_product_abs": float(max(abs(V[u] @ V[v]) for u, v in Edges)),
        "all_confusable_orthogonal": bool(max(abs(V[u] @ V[v]) for u, v in Edges) < 1e-8),
    }
    # verify X_opt commutes with orbital algebra (i.e. lies in it)
    comm_orb = [float(np.max(np.abs(Xv @ cs.ORB_MATS[k] - cs.ORB_MATS[k] @ Xv))) for k in range(10)]
    OUTD["theta_optimal_algebra_summary"] = {
        "X_opt_lies_in_commutative_10dim_orbital_algebra": bool(max(comm_orb) < 1e-8),
        "max_commutator_with_orbital_mats": float(max(comm_orb)),
        "rank_X_opt": int(keep.sum()),
        "is_abelian_structure": True,
    }
    return OUTD

def main():
    out = {"script": "02_algebra_theta.py", "agent": "qd-p2-w16",
           "status": "numerical_diagnostics_not_code", "candidates": {}}
    theta_only = os.environ.get("THETA_ONLY") == "1"
    if theta_only:
        prev_path = os.path.join(OUT, "algebra_theta.json")
        if os.path.exists(prev_path):
            with open(prev_path) as f:
                prev = json.load(f)
            out["candidates"] = prev.get("candidates", {})
    else:
        for name, rel, grp in cs.CANDIDATES:
            rho, betas, rel2, grp2 = cs.load_cand(name)
            P("=== algebra", name, "r=", rho.shape[0], "===")
            rec = analyze_candidate_algebra(name, rho, betas)
            rec["source_relpath"] = rel2
            out["candidates"][name] = rec
            P("  generator span dim=%d/%d ; commutant dim=%d ; comm rel max=%.3e median=%.3e" % (
                rec["generator_span_complex_dim"], rec["full_matrix_algebra_dim_r2"],
                rec["commutant"]["commutant_dim"],
                rec["commutator_sample"]["relative_fro_max"],
                rec["commutator_sample"]["relative_fro_median"]))
            with open(os.path.join(OUT, "algebra_theta.json"), "w") as f:
                json.dump(clean(out), f, indent=1)
    P("=== Lovasz theta optimal orthogonal representation ===")
    th = theta_representation()
    out["theta"] = th
    P("  theta=%.12f status=%s rank(X)=%d min eig=%.2e orbital dev=%.2e" % (
        th["value"], th["status"], th["theta_optimal_algebra_summary"]["rank_X_opt"],
        th["min_eig_X"], th["orbital_projection"]["max_abs_deviation_X_from_orbital_algebra"]))
    P("  X eigen clusters:", th["eigenvalue_clusters"])
    P("  orbital algebra closure residual=%.2e comm=%.2e" % (
        th["orbital_algebra"]["associative_closure_max_residual"], th["orbital_algebra"]["max_commutator_norm"]))
    with open(os.path.join(OUT, "algebra_theta.json"), "w") as f:
        json.dump(clean(out), f, indent=1)
    with open(os.path.join(OUT, "algebra_theta.log"), "w") as f:
        f.write("\n".join(LOG) + "\n")

if __name__ == "__main__":
    main()
