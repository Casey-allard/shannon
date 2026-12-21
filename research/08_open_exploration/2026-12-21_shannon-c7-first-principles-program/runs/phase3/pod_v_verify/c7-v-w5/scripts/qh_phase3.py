#!/usr/bin/env python3
"""Phase-3 independent audit of Q_H = C7^3/H, H=<(1,b,c)>, bc=+-1 mod 7.

Independent construction: pi(x,y,z)=(y-bx, z-cx) mod 7 has kernel H.
S_H = {pi(d): d in {0,+-1}^3 minus {0}} (distinct images).  Q_H = Cay(Z7^2, S_H).
Checks: all 8 graphs (one GL(2,7) orbit), |S|=26, 637 edges, 26-regular,
spectrum, alpha(Q)=4 (MILP) and count of all independent 4-sets, theta(Q) SDP
= theta(C7)^3/7 = -35+98y-42y^2.  Compares S_(1,2,3) to Pod L phase2 qh_basic.
"""
from __future__ import annotations
import itertools, json, math, os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
POD_L2 = os.path.join(CAMPAIGN, "runs", "phase2", "pod_l_lower")
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
LINES = [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5) if (b * c) % 7 in (1, 6)]
D3 = [x for x in itertools.product((6, 0, 1), repeat=3) if any(x)]
OUT = {}


def log(*a):
    print(*a, flush=True)


def pi(x, B):
    return ((x[1] - x[0] * B[1]) % 7, (x[2] - x[0] * B[2]) % 7)


def build(B):
    S = sorted({pi(d, B) for d in D3})
    S0 = set(S) | {(0, 0)}
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    A = np.zeros((49, 49), dtype=bool)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            if ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7) in S0:
                A[i, j] = True
    return S, S0, verts, A


def alpha_and_count(A):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    rows = []; lo = []; hi = []
    for (i, j) in edges:
        r = np.zeros(n); r[i] = 1; r[j] = 1; rows.append(r); lo.append(-np.inf); hi.append(1.0)
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=[LinearConstraint(np.array(rows), np.array(lo), np.array(hi))],
               options={"time_limit": 60.0})
    alpha = int(round(-res.fun))
    # count all independent 4-sets by brute force (independent of MILP)
    cnt4 = 0; cnt3 = 0
    for comb in itertools.combinations(range(n), 4):
        if not any(A[a, b] for a, b in itertools.combinations(comb, 2)):
            cnt4 += 1
    for comb in itertools.combinations(range(n), 3):
        if not any(A[a, b] for a, b in itertools.combinations(comb, 2)):
            cnt3 += 1
    return alpha, cnt4, cnt3, res.status


def theta_sdp(A):
    try:
        import cvxpy as cp
    except Exception as e:
        return {"error": repr(e)}
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [cp.trace(X) == 1, X >> 0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    out = {}
    for solver in ["CLARABEL", "SCS"]:
        try:
            prob.solve(solver=solver, verbose=False)
            out[solver] = {"status": prob.status, "value": float(prob.value)}
            break
        except Exception as e:
            out[solver] = {"error": repr(e)}
    return out


def main():
    y = 2 * math.cos(math.pi / 7)
    thetaQ_formula = -35 + 98 * y - 42 * y ** 2
    thetaQ_ratio = THETA7 ** 3 / 7
    log(f"theta(C7)={THETA7:.15f}; theta(C7)^3/7={thetaQ_ratio:.15f}; -35+98y-42y^2={thetaQ_formula:.15f}; diff={abs(thetaQ_ratio-thetaQ_formula):.2e}")
    OUT["theta_formula"] = {"theta7": THETA7, "thetaQ_ratio": thetaQ_ratio, "thetaQ_poly": thetaQ_formula, "diff": abs(thetaQ_ratio - thetaQ_formula)}
    graphs = {}
    for B in LINES:
        S, S0, verts, A = build(B)
        graphs[B] = {"S": S, "S0": S0, "A": A}
        deg = sorted(set(A.sum(1).tolist()))
        edges = int(A.sum() // 2)
        # BFS connectivity
        seen = {0}; frontier = [0]
        while frontier:
            nf = []
            for u in frontier:
                for v in np.flatnonzero(A[u]):
                    if int(v) not in seen:
                        seen.add(int(v)); nf.append(int(v))
            frontier = nf
        connected = len(seen) == 49
        log(f"H={B}: |S|={len(S)} edges={edges} degrees={deg} connected={connected}")
        assert len(S) == 26 and edges == 637 and deg == [26] and not A.diagonal().any()
        assert len(S0) == 27
    # spectrum and isomorphism invariants for (1,2,3)
    B0 = (1, 2, 3)
    A0 = graphs[B0]["A"]; S0 = graphs[B0]["S"]
    ev = np.linalg.eigvalsh(A0.astype(float)); ev = np.round(ev, 9)
    uniq, counts = np.unique(ev, return_counts=True)
    log("spectrum (value,mult): " + ", ".join(f"{v}:{c}" for v, c in zip(uniq, counts)))
    OUT["spectrum"] = [[float(v), int(c)] for v, c in zip(uniq, counts)]
    # compare S with Pod L phase2 qh_basic
    try:
        with open(os.path.join(POD_L2, "members", "c7-l-w1", "outputs", "qh_basic.json")) as f:
            qb = json.load(f)
        # qh_basic.json is a list of 8 invariant dicts (no raw S list)
        item = None
        for it in qb:
            if str(it.get("H", "")).replace(" ", "") == str(B0):
                item = it
        log(f"Pod L phase2 qh_basic entry for {B0}: {item}")
        OUT["compare_phase2_qh_basic"] = {"entry": item}
    except Exception as e:
        log("phase2 qh_basic compare failed:", repr(e))
    # all 8 in one GL(2,7) orbit: search for invertible M mapping S_B -> S_B0
    def gl(M, x):
        a, b, c, d = M
        return ((a * x[0] + b * x[1]) % 7, (c * x[0] + d * x[1]) % 7)
    GL = [(a, b, c, d) for a, b, c, d in itertools.product(range(7), repeat=4) if (a * d - b * c) % 7 != 0]
    target = set(S0)
    iso = {}
    for B in LINES:
        S = graphs[B]["S"]
        found = None
        for M in GL:
            if {gl(M, x) for x in S} == target:
                found = M; break
        iso[str(B)] = found
        log(f"isomorphic to (1,2,3)? H={B}: {'YES M='+str(found) if found else 'no M found'}")
    OUT["isomorphism_GL"] = iso
    assert all(v is not None for v in iso.values())
    # alpha(Q), independent set counts
    alpha, cnt4, cnt3, st = alpha_and_count(A0)
    log(f"alpha(Q) MILP={alpha} status={st}; independent 3-sets={cnt3}; independent 4-sets={cnt4}")
    assert alpha == 4
    OUT["alpha_Q"] = {"alpha": alpha, "ind4": cnt4, "ind3": cnt3, "milp_status": int(st)}
    # theta SDP
    th = theta_sdp(A0)
    log(f"theta(Q) SDP={th}; formula={thetaQ_ratio:.12f}")
    OUT["theta_sdp"] = th
    # 26-set / 8-set sanity: max clique via alpha complement not needed
    # check vertex transitivity by translation: S symmetric and S0-S? Cayley always vertex-transitive
    log("S symmetric:", sorted((-a % 7, -b % 7) for a, b in S0) == S)
    # write S list
    OUT["S_123"] = [list(x) for x in S0]
    with open(os.path.join(W5, "outputs", "qh_phase3.json"), "w") as f:
        json.dump(OUT, f, indent=1)
    log("QH PHASE3 BASIC AUDIT DONE")


if __name__ == "__main__":
    main()
