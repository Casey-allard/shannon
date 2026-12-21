#!/usr/bin/env python3
"""Lightweight read-only constraint checks supporting the qd-p2-w22 synthesis.

All results are written under this agent's own outputs/ directory.  No prior
artifact is modified.  CPU only.  Run with:

  CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/verify_constraints.py

What is checked:
  1. theta(C7) closed form, theta^2, integer floors.
  2. Graph facts for C7 strong-square: 49 vertices, 196 edges, 441 ordered
     confusable pairs, degree 8, 49 maximal 2x2 cliques, each vertex in 4.
  3. Exact defect arithmetic D = 49 - 4m for m=10,11,12 and the Hales 10-code
     strip counts [3,3,3,3,3,2,3] and S_a = 7 - 2 Tr V_{P_a}.
  4. The 20-variable Aut(C7^2)-invariant Hilbert-Schmidt Gram relaxation of
     lq-p4l-w03 (round 1, prior campaign): feasibility at m=10,11 and
     infeasibility at m=12 (CLARABEL only).
  5. Optionally theta(G[U]) for the 40-vertex induced subgraph
     U = V \\ N[(0,0)] (should be 9.74768... < 10, the full-rank-effect no-go).

This script is an independent re-implementation written only from the
mathematical description in the prior campaign reports; it does not import
any prior script.
"""
from __future__ import annotations

import json
import math
import os
import platform
import sys
import time
from datetime import datetime, timezone

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT_DIR = os.path.dirname(HERE)
OUT = os.path.join(AGENT_DIR, "outputs")
os.makedirs(OUT, exist_ok=True)


def cdist(a: int, b: int) -> int:
    d = abs((a - b) % 7)
    return min(d, 7 - d)


def confusable(u, v) -> bool:
    return cdist(u[0], v[0]) <= 1 and cdist(u[1], v[1]) <= 1


VERT = [(i, j) for i in range(7) for j in range(7)]
NV = 49
M = np.array([[1 if confusable(VERT[u], VERT[v]) else 0 for v in range(NV)]
              for u in range(NV)], dtype=np.int64)


def orb_of(u: int, v: int):
    a = cdist(VERT[u][0], VERT[v][0])
    b = cdist(VERT[u][1], VERT[v][1])
    return tuple(sorted((a, b)))


ORBITS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
CONF_ORBITS = {(0, 0), (0, 1), (1, 1)}
ORB_INDEX = {o: k for k, o in enumerate(ORBITS)}
PAIR_ORB = np.zeros((NV, NV), dtype=int)
for u in range(NV):
    for v in range(NV):
        PAIR_ORB[u, v] = ORB_INDEX[orb_of(u, v)]


def mat_from_orbits(vals):
    return np.array([[vals[PAIR_ORB[u, v]] for v in range(NV)] for u in range(NV)],
                    dtype=float)


def graph_facts():
    deg = M.sum(axis=1) - 1
    n_edges = int((M.sum() - NV) // 2)
    # 49 cyclic maximal 2x2 cliques
    cliques = []
    for a in range(7):
        for b in range(7):
            cliques.append({((a + da) % 7, (b + db) % 7) for da in (0, 1) for db in (0, 1)})
    # each vertex belongs to exactly 4 cliques
    membership = []
    for u in VERT:
        membership.append(sum(1 for Q in cliques if u in Q))
    return {
        "vertices": NV,
        "edges": n_edges,
        "degree_set": sorted(set(deg.tolist())),
        "closed_neighborhood_size_set": sorted(set((M.sum(axis=1)).tolist())),
        "ordered_confusable_pairs_incl_diagonal": int(M.sum()),
        "n_cyclic_2x2_cliques": len(cliques),
        "vertex_clique_membership_set": sorted(set(membership)),
        "orbit_sizes": [int((PAIR_ORB == k).sum()) for k in range(10)],
        "confusable_orbits": sorted(CONF_ORBITS),
        "mask_agrees_with_orbits": bool(
            all(bool(M[u, v]) == (ORBITS[PAIR_ORB[u, v]] in CONF_ORBITS)
                for u in range(NV) for v in range(NV))
        ),
    }


def hales_checks():
    hales = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
    idx = [VERT.index(u) for u in hales]
    conflict = []
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            if M[idx[a], idx[b]]:
                conflict.append((hales[a], hales[b]))
    # P_a = rows {a, a+1} (mod 7) for a=0..6
    masses = []
    for a in range(7):
        rows = {a, (a + 1) % 7}
        masses.append(sum(1 for (x, y) in hales if x in rows))
    S = [7 - 2 * t for t in masses]
    return {
        "hales_points": [list(u) for u in hales],
        "is_independent": len(conflict) == 0,
        "conflicts": conflict,
        "strip_masses_TrVP": masses,
        "S_a": S,
        "D_sum_S": sum(S),
        "D_identity_49_minus_4m": 49 - 4 * 10,
        "matches_prior_reported_masses_3333323": masses == [3, 3, 3, 3, 3, 2, 3],
        "matches_prior_reported_S_1111131": S == [1, 1, 1, 1, 1, 3, 1],
    }


def hsgram_sdp(m: int, solver_name: str = "CLARABEL"):
    """Aut-invariant HS-Gram relaxation (20 scalar variables).

    Variables P_k, Q_k for the 10 D4-difference orbits.  Constraints:
      A - B >= 0, A + (m-1) B >= 0, A/B enter P/Q PSD cone,
      Q_orbit = 0 on confusable orbits, P,Q >= 0 entrywise,
      (A-B) 1 = 0, Tr A = 1.
    Here A = Pmat (same-message Gram), B = Qmat (different-message Gram).

    Note: the prior probe_hsgram_norm.py variable named ``trP`` actually summed
    P[k] over all 49x49 pairs (total entry sum = 1), not the trace.  The
    relaxation cone is homogeneous, so normalising by the total entry sum or by
    the true trace is equivalent for feasibility; we use the true trace here.
    """
    import cvxpy as cp

    p = cp.Variable(10, name="P")
    q = cp.Variable(10, name="Q")
    basis = [cp.Constant(mat_from_orbits(np.eye(10)[k])) for k in range(10)]
    Pmat = sum(p[k] * basis[k] for k in range(10))
    Qmat = sum(q[k] * basis[k] for k in range(10))
    cons = [Pmat - Qmat >> 0, Pmat + (m - 1) * Qmat >> 0]
    for k, o in enumerate(ORBITS):
        if o in CONF_ORBITS:
            cons.append(q[k] == 0)
    cons += [p >= 0, q >= 0]
    cons.append((Pmat - Qmat) @ np.ones(NV) == 0)
    # True trace of P = sum_u P_uu = 49 * p_(0,0) because P is constant on
    # D4-difference orbits and only the (0,0) orbit hits the diagonal.
    trace_p = 49.0 * p[ORB_INDEX[(0, 0)]]
    cons.append(trace_p == 1)
    prob = cp.Problem(cp.Minimize(0), cons)
    t0 = time.time()
    rec = {"m": m, "solver": solver_name, "objective": "feasibility, Tr(P)=1"}
    try:
        prob.solve(solver=getattr(cp, solver_name), verbose=False)
        rec["status"] = str(prob.status)
        rec["solve_seconds"] = round(time.time() - t0, 3)
    except Exception as e:  # record honestly, never hide a solver failure
        rec["status"] = "EXCEPTION:" + type(e).__name__
        rec["error"] = str(e)
        rec["solve_seconds"] = round(time.time() - t0, 3)
        return rec
    if p.value is not None and q.value is not None:
        pv = np.asarray(p.value, dtype=float).ravel()
        qv = np.asarray(q.value, dtype=float).ravel()
        Pm = mat_from_orbits(pv)
        Qm = mat_from_orbits(qv)
        rec["P_orbits"] = [float(x) for x in pv]
        rec["Q_orbits"] = [float(x) for x in qv]
        rec["min_eig_P_minus_Q"] = float(np.linalg.eigvalsh(Pm - Qm)[0])
        rec["min_eig_P_plus_m1_Q"] = float(np.linalg.eigvalsh(Pm + (m - 1) * Qm)[0])
        rec["trace_P"] = float(np.trace(Pm))
        rec["max_rowsum_abs_P_minus_Q"] = float(np.max(np.abs((Pm - Qm).sum(axis=1))))
        rec["min_P_orbit"] = float(np.min(pv))
        rec["min_Q_orbit"] = float(np.min(qv))
        rec["Q_confusable_orbit_max_abs"] = float(max(abs(qv[k]) for k, o in enumerate(ORBITS)
                                                      if o in CONF_ORBITS))
    return rec


def theta_GU(solver_name: str = "CLARABEL"):
    """Lovasz theta of G[U], U = V \\ N[(0,0)] (|U|=40) via the primal SDP."""
    import cvxpy as cp

    center = VERT.index((0, 0))
    keep = [v for v in range(NV) if not M[center, v]]
    n = len(keep)
    A = M[np.ix_(keep, keep)].astype(float) - np.eye(n)
    X = cp.Variable((n, n), symmetric=True)
    J = np.ones((n, n))
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] > 0:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t0 = time.time()
    rec = {"n_vertices_U": n, "n_edges_U": int(A.sum() // 2), "solver": solver_name}
    try:
        prob.solve(solver=getattr(cp, solver_name), verbose=False)
        rec["status"] = str(prob.status)
        rec["theta_value"] = None if prob.value is None else float(prob.value)
        rec["solve_seconds"] = round(time.time() - t0, 3)
    except Exception as e:
        rec["status"] = "EXCEPTION:" + type(e).__name__
        rec["error"] = str(e)
        rec["solve_seconds"] = round(time.time() - t0, 3)
    return rec


def main():
    out = {
        "agent": "qd-p2-w22",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "closed_form": {},
        "graph": {},
        "hales_strip": {},
        "defect_arithmetic": {},
        "hsgram": [],
    }
    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    out["closed_form"] = {
        "theta_C7": theta,
        "theta_C7_sq": theta * theta,
        "theta_C7_sqrt2_equals_theta_sq_residual": abs(theta ** 2 - (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) ** 2),
        "floor_theta_C7": math.floor(theta),
        "floor_theta_C7_sq": math.floor(theta * theta),
        "alpha_C7": 3,
        "alpha_C7_sq": 10,
        "note": "Beigi alpha*<=theta gives alpha*(C7)<=3 and alpha*(C7^2)<=11; classical alpha(C7^2)=10.",
    }
    out["graph"] = graph_facts()
    out["hales_strip"] = hales_checks()
    out["defect_arithmetic"] = {
        "D_m": {str(m): 49 - 4 * m for m in (9, 10, 11, 12, 13)},
        "D_mod_4": {str(m): (49 - 4 * m) % 4 for m in (9, 10, 11, 12)},
        "D_for_m11": 49 - 4 * 11,
        "theta_gap_for_m11": float(theta * theta - 11.0),
    }
    try:
        import cvxpy as cp
        out["cvxpy"] = cp.__version__
        out["installed_solvers"] = list(cp.installed_solvers())
        for m in (10, 11, 12):
            rec = hsgram_sdp(m, "CLARABEL")
            out["hsgram"].append(rec)
            print("HSGram m=%d status=%s t=%.2fs" % (m, rec.get("status"), rec.get("solve_seconds", -1)))
            if "min_eig_P_minus_Q" in rec:
                print("   min eig P-Q=%.3e  P+(m-1)Q=%.3e" % (rec["min_eig_P_minus_Q"], rec["min_eig_P_plus_m1_Q"]))
        out["theta_GU"] = theta_GU("CLARABEL")
        print("theta(G[U]) status=%s value=%s" % (out["theta_GU"].get("status"), out["theta_GU"].get("theta_value")))
    except Exception as e:
        out["sdp_setup_error"] = type(e).__name__ + ": " + str(e)
        print("SDP setup error:", out["sdp_setup_error"])

    path = os.path.join(OUT, "constraints_verification.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print("wrote", path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
