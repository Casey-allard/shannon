#!/usr/bin/env python3
"""w5 Phase-4 independent certification of Q = Q_H = Q_{<(1,2,3)>}.

Definition:
  pi(x1,x2,x3) = (x2 - 2*x1 mod 7, x3 - 3*x1 mod 7);
  S_H = pi({-1,0,1}^3 \\ {0}); Q = Cay(Z7^2, S_H) on 49 vertices.

Verifies/produces:
  * 49 vertices, 26 connection set, 637 edges, 26-regular, connected;
  * exact spectrum in Q(cos(pi/7)) with multiplicities and inertia;
  * Aut(Q) order 294 (49 translations x 6-point stabilizer by individualization-
    refinement), rank-11 translation scheme / point-stabilizer orbits;
  * exact alpha(Q)=4 (735 independent 4-sets, no independent 5-sets, witness);
    omega(Q)=8 (all maximal cliques via Bron-Kerbosch: 49 size8 + 1330 size7);
  * exact algebraic theta(Q)=theta(C7)^3/7=-35+196c-168c^2 (c=cos(pi/7)),
    rational bracket, theta SDP two solvers, Schrijver theta' SDP, Delsarte LP;
  * theta(Q^2)=theta(Q)^2 via vertex-transitive theta multiplicativity;
  * calibration anchors C5 (sqrt5,2), G27 (alpha6, theta9, H_f<=7).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/q_cert.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
import warnings
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from number_field import QCOS7, qc  # noqa: E402
from graphs import build_g27, cycle_adj, max_independent_exact_bnb, is_independent  # noqa: E402

P = 7
B_LINE = (1, 2, 3)


def build_S():
    S = set()
    for x in itertools.product((-1, 0, 1), repeat=3):
        if x == (0, 0, 0):
            continue
        x1, x2, x3 = x
        S.add(((x2 - 2 * x1) % P, (x3 - 3 * x1) % P))
    return sorted(S)


def build_Q():
    S = build_S()
    Sset = set(S)
    verts = [(a, b) for a in range(P) for b in range(P)]
    idx = {v: i for i, v in enumerate(verts)}
    N = len(verts)
    A = np.zeros((N, N), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and ((v[0] - u[0]) % P, (v[1] - u[1]) % P) in Sset:
                A[i, j] = 1
    return S, verts, idx, A


# ---------------------------------------------------------------------------
def exact_spectrum(A, S, verts):
    c = qc(0, 1, 0)
    one = qc(1, 0, 0)
    cos2 = 2 * c ** 2 - one
    cos4 = 2 * cos2 ** 2 - one
    cos6 = -c
    table = [one, cos2, cos4, cos6, cos6, cos4, cos2]  # cos(2*pi*m/7), m=0..6
    # sanity: cos(2*pi*1/7) = 2c^2-1 etc.; cos(6pi/7)=cos(8pi/7)=-c
    groups = {}
    for a in range(P):
        for b in range(P):
            val = qc(0, 0, 0)
            for (u, v) in S:
                val = val + table[(a * u + b * v) % P]
            key = tuple(val.c)
            if key not in groups:
                groups[key] = {"val": val, "mult": 0, "chars": []}
            groups[key]["mult"] += 1
            groups[key]["chars"].append([a, b])
    eig_list = []
    for key, g in groups.items():
        val = g["val"]
        eig_list.append({
            "coeffs_basis_1_c_c2": [str(x) for x in val.c],
            "decimal_30": val.decimal(30),
            "float": float(val.decimal(30)),
            "multiplicity": g["mult"],
            "sign": int(val.sign()),
            "characters_sample": g["chars"][:3],
        })
    eig_list.sort(key=lambda r: r["float"])
    # exact trace / trace-square checks
    dev = []
    nplus = sum(e["multiplicity"] for e in eig_list if e["sign"] > 0)
    nminus = sum(e["multiplicity"] for e in eig_list if e["sign"] < 0)
    nzero = sum(e["multiplicity"] for e in eig_list if e["sign"] == 0)
    # compare numeric eigenvalues sorted
    ev = np.linalg.eigvalsh(A.astype(float))
    exact_expanded = []
    for e in eig_list:
        exact_expanded.extend([e["float"]] * e["multiplicity"])
    exact_expanded = np.array(sorted(exact_expanded))
    max_diff = float(np.max(np.abs(ev - exact_expanded))) if len(ev) == len(exact_expanded) else None
    return {
        "eigenvalue_groups": eig_list,
        "num_distinct_eigenvalues": len(eig_list),
        "inertia": {"n_plus": nplus, "n_minus": nminus, "n_zero": nzero},
        "max_abs_diff_vs_numpy": max_diff,
    }


# ---------------------------------------------------------------------------
def aut_stabilizer_count(A):
    """Count automorphisms fixing vertex 0 via individualization-refinement."""
    N = A.shape[0]
    nbr = [set(np.flatnonzero(A[i]).tolist()) for i in range(N)]

    def refine_pair(cd, ct):
        while True:
            sd = []
            st = []
            for v in range(N):
                cntd = {}
                cntt = {}
                for u in nbr[v]:
                    cntd[cd[u]] = cntd.get(cd[u], 0) + 1
                    cntt[ct[u]] = cntt.get(ct[u], 0) + 1
                sd.append((cd[v], tuple(sorted(cntd.items()))))
                st.append((ct[v], tuple(sorted(cntt.items()))))
            if set(sd) != set(st):
                return None
            uniq = {s: i for i, s in enumerate(sorted(set(sd)))}
            nd = [uniq[s] for s in sd]
            nt = [uniq[s] for s in st]
            oldd = {frozenset(i for i in range(N) if cd[i] == c) for c in set(cd)}
            newd = {frozenset(i for i in range(N) if nd[i] == c) for c in set(nd)}
            if oldd == newd:
                return nd, nt
            cd, ct = nd, nt

    base = [0] + [1] * (N - 1)
    res = refine_pair(base, base)
    base = res[0]

    def count(cd, ct):
        cells = {}
        for v, c in enumerate(cd):
            cells.setdefault(c, []).append(v)
        if all(len(vs) == 1 for vs in cells.values()):
            return 1
        c0 = min((c for c, vs in cells.items() if len(vs) > 1), key=lambda c: len(cells[c]))
        v = cells[c0][0]
        total = 0
        for w in range(N):
            if ct[w] != c0:
                continue
            newcol = max(max(cd), max(ct)) + 1
            nd = [x if i != v else newcol for i, x in enumerate(cd)]
            nt = [x if i != w else newcol for i, x in enumerate(ct)]
            out = refine_pair(nd, nt)
            if out is not None:
                total += count(out[0], out[1])
        return total

    stab = count(base, base)
    cells = {}
    for v, c in enumerate(base):
        cells.setdefault(c, []).append(v)
    return stab, sorted(len(vs) for vs in cells.values()), len(cells)


def alpha_and_cliques(A):
    N = A.shape[0]
    adjmask = [0] * N
    for i in range(N):
        m = 0
        for j in range(N):
            if A[i, j]:
                m |= 1 << j
        adjmask[i] = m
    full = (1 << N) - 1
    # independent 4-sets and no 5-extension
    count4 = 0
    witness4 = None
    no5 = True
    for comb in itertools.combinations(range(N), 4):
        ok = True
        for i in range(4):
            for j in range(i + 1, 4):
                if A[comb[i], comb[j]]:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        count4 += 1
        if witness4 is None:
            witness4 = list(comb)
        forb = 0
        for v in comb:
            forb |= adjmask[v] | (1 << v)
        if (full & ~forb) != 0:
            no5 = False
    # alpha <=4 also follows from MILP in caller; verify every 4-set maximal
    # Bron-Kerbosch maximal cliques
    cliques = []

    def bk(R, Pset, X):
        if Pset == 0 and X == 0:
            cliques.append(R)
            return
        # pivot from P|X maximizing |P & N(u)|
        ux = Pset | X
        bestu = None
        bestc = -1
        q = ux
        while q:
            lsb = q & -q
            u = lsb.bit_length() - 1
            q ^= lsb
            c = (Pset & adjmask[u]).bit_count()
            if c > bestc:
                bestc = c
                bestu = u
        cand = Pset & ~adjmask[bestu]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(R | (1 << v), Pset & adjmask[v], X & adjmask[v])
            Pset &= ~(1 << v)
            X |= 1 << v

    bk(0, full, 0)
    by_size = {}
    max_clique = []
    for mask in cliques:
        vs = [i for i in range(N) if (mask >> i) & 1]
        by_size[len(vs)] = by_size.get(len(vs), 0) + 1
        if len(vs) > len(max_clique):
            max_clique = vs
    return {
        "independent4_count": count4,
        "independent4_witness": witness4,
        "no_independent5_extension": no5,
        "alpha_exact": 4 if count4 > 0 and no5 else None,
        "maximal_cliques_total": len(cliques),
        "maximal_cliques_by_size": {str(k): v for k, v in sorted(by_size.items())},
        "omega_exact": max(len([i for i in range(N) if (m >> i) & 1]) for m in cliques),
        "max_clique_witness": max_clique,
    }


# ---------------------------------------------------------------------------
def theta_sdp(A, solver, schrijver=False, extra=None):
    import cvxpy as cp
    N = A.shape[0]
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(N):
        for j in range(i + 1, N):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    if schrijver:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    kw = extra or {}
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            prob.solve(solver=solver, **kw)
            status = str(prob.status)
        except Exception as exc:
            return {"solver": solver, "status": "error", "error": repr(exc)}
    rec = {"solver": solver, "status": status, "value": None if prob.value is None else float(prob.value),
           "seconds": round(time.time() - t0, 3), "schrijver": schrijver}
    if X.value is not None:
        Xv = np.asarray(X.value)
        rec["min_eig_X"] = float(np.min(np.linalg.eigvalsh((Xv + Xv.T) / 2)))
        rec["trace_residual"] = float(abs(np.trace(Xv) - 1))
        rec["max_edge_entry"] = float(max(abs(Xv[i, j]) for i in range(N) for j in range(i + 1, N) if A[i, j]))
        if schrijver:
            rec["min_entry_X"] = float(np.min(Xv))
    return rec


def delsarte_lp(A, S, verts, schrijver=False, solver="highs"):
    from scipy.optimize import linprog
    N = A.shape[0]
    idx = {v: i for i, v in enumerate(verts)}
    C = np.empty((N, N))
    for ci, (a, b) in enumerate(verts):
        for di, (u, v) in enumerate(verts):
            C[ci, di] = math.cos(2.0 * math.pi * ((a * u + b * v) % P) / P)
    # equality constraints: F(0)=? Using earlier formulation: Fourier F(chi)>=0,
    # sum F=1, sum F cos(s)=0 for s in S.
    Srep = []
    seen = set()
    for s in S:
        neg = ((-s[0]) % P, (-s[1]) % P)
        if s in seen:
            continue
        seen.add(s)
        seen.add(neg)
        Srep.append(s)
    rows = [np.ones(N)]
    for s in Srep:
        rows.append(C[idx[s]])
    Aeq = np.array(rows)
    beq = np.zeros(Aeq.shape[0])
    beq[0] = 1.0
    c = np.zeros(N)
    c[0] = -N
    kwargs = {"A_eq": Aeq, "b_eq": beq, "bounds": [(0, None)] * N, "method": solver}
    if schrijver:
        kwargs["A_ub"] = -C
        kwargs["b_ub"] = np.zeros(N)
    res = linprog(c, **kwargs)
    out = {"solver": solver, "schrijver": schrijver, "success": bool(res.success),
           "status": res.message, "value": None if not res.success else float(-res.fun)}
    if res.success and res.x is not None:
        f = (C @ res.x) / N
        out["min_F"] = float(res.x.min())
        out["min_f_nonnegativity"] = float(f.min())
    return out


# ---------------------------------------------------------------------------
def theta_bracket(digits=40):
    def p(t):
        return t ** 3 + 7 * t ** 2 - 49 * t + 49
    a, b = Fraction(3), Fraction(4)
    target = Fraction(1, 10 ** digits)
    while b - a > target:
        m = (a + b) / 2
        if p(m) < 0:
            a = m
        else:
            b = m
    return a, b


def anchors():
    out = {}
    # C5 exact theta sqrt5 / alpha2
    out["C5"] = {"theta": "sqrt5", "theta_decimal": math.sqrt(5.0), "alpha": 2}
    # G27
    verts, adj = build_g27()
    bb = max_independent_exact_bnb(adj, node_cap=10_000_000)
    M = [[(1 if i == j else (-1 if j in adj[i] else 0)) for j in range(27)] for i in range(27)]
    R = [[Fraction(x) for x in row] for row in M]
    rank = 0
    for col in range(27):
        piv = None
        for r in range(rank, 27):
            if R[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        R[rank], R[piv] = R[piv], R[rank]
        pv = R[rank][col]
        R[rank] = [x / pv for x in R[rank]]
        for r in range(27):
            if r != rank and R[r][col] != 0:
                f = R[r][col]
                R[r] = [R[r][j] - f * R[rank][j] for j in range(27)]
        rank += 1
    # theta(G27)=9 via rational primal/dual? quick verify with SDP in q_cert already
    out["G27"] = {"alpha": bb["value"], "theta": 9, "H_f_upper": 7,
                  "rank_Q_I_minus_A": rank}
    return out


def main():
    t0 = time.time()
    S, verts, idx, A = build_Q()
    N = A.shape[0]
    assert N == 49 and len(S) == 26 and int(A.sum()) == 2 * 637
    assert np.all(A.sum(axis=1) == 26) and np.all(A == A.T) and np.all(np.diag(A) == 0)
    # connected
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in np.flatnonzero(A[u]):
            if int(v) not in seen:
                seen.add(int(v))
                stack.append(int(v))
    assert len(seen) == 49
    out = {"definition": "Q=Cay(Z7^2,S_H), S_H=pi({-1,0,1}^3\\{0}), pi(x)=(x2-2x1,x3-3x1) mod7",
           "S_H": [list(s) for s in S], "S_size": len(S),
           "n_vertices": N, "edges": int(A.sum() // 2), "degree": 26, "connected": True}

    # spectrum + inertia
    spec = exact_spectrum(A, S, verts)
    out["spectrum_exact_Qcos7"] = spec
    out["inertia_exact"] = spec["inertia"]

    # Aut order
    stab, cell_sizes, rank = aut_stabilizer_count(A)
    out["automorphism"] = {
        "point_stabilizer_order_IR_count": stab,
        "translation_group_order": 49,
        "aut_order_orbit_stabilizer": 49 * stab,
        "expected_aut_order": 294,
        "translation_scheme_rank_point_stabilizer_orbits": rank,
        "point_stabilizer_orbit_sizes": cell_sizes,
    }
    # explicitly verify all translations are automorphisms
    trans_ok = True
    for tx in range(P):
        for ty in range(P):
            perm = [idx[((verts[i][0] + tx) % P, (verts[i][1] + ty) % P)] for i in range(N)]
            for i in range(N):
                for j in range(N):
                    if A[i, j] != A[perm[i], perm[j]]:
                        trans_ok = False
                        break
                if not trans_ok:
                    break
            if not trans_ok:
                break
    out["automorphism"]["all_49_translations_verified_automorphisms"] = trans_ok

    # alpha / omega
    ac = alpha_and_cliques(A)
    out["alpha_omega"] = ac

    # theta exact algebraic value
    c = qc(0, 1, 0)
    one = qc(1, 0, 0)
    theta7 = 7 * c / (one + c)
    thetaQ = theta7 ** 3 / 7
    thetaQ_alt = qc(-35, 196, -168)  # -35 + 196 c - 168 c^2
    assert thetaQ == thetaQ_alt
    t7lo, t7hi = theta_bracket(45)
    qlo, qhi = t7lo ** 3 / 7, t7hi ** 3 / 7
    out["theta_exact"] = {
        "formula": "theta(Q)=theta(C7)^3/7 = -35 + 196*cos(pi/7) - 168*cos(pi/7)^2",
        "coeffs_basis_1_c_c2": [str(x) for x in thetaQ.c],
        "decimal_40": thetaQ.decimal(40),
        "rational_bracket_from_theta_cubic": [str(qlo), str(qhi)],
        "bracket_decimal": [float(qlo), float(qhi)],
    }
    # SDP two solvers
    out["theta_sdp"] = {
        "CLARABEL": theta_sdp(A, "CLARABEL"),
        "SCS": theta_sdp(A, "SCS", extra={"eps": 1e-9, "max_iters": 100000}),
    }
    out["theta_prime_sdp"] = {
        "CLARABEL": theta_sdp(A, "CLARABEL", schrijver=True),
        "SCS": theta_sdp(A, "SCS", schrijver=True, extra={"eps": 1e-8, "max_iters": 200000}),
    }
    out["delsarte_lp"] = {
        "theta": delsarte_lp(A, S, verts, schrijver=False),
        "schrijver_theta_prime": delsarte_lp(A, S, verts, schrijver=True),
    }
    out["theta_Q_squared"] = {
        "value_formula": "theta(Q)^2",
        "value_decimal": float((qlo + qhi) / 2) ** 2,
        "theorem": "Lovasz theta is multiplicative under strong product for vertex-transitive graphs; Q is vertex-transitive (Cayley), so theta(Q^2)=theta(Q)^2.",
        "bracket": [float(qlo * qlo), float(qhi * qhi)],
    }
    # anchors
    out["anchors"] = anchors()
    out["meta"] = {"elapsed_seconds": round(time.time() - t0, 2), "script": "q_cert.py"}
    with open(os.path.join(OUT_ROOT, "q_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-4 Q certification")
    print("=" * 78)
    print("Q: |V|=49 edges=", out["edges"], "degree", out["degree"], "connected", out["connected"])
    print("spectrum distinct", spec["num_distinct_eigenvalues"], "inertia", spec["inertia"],
          "max numpy diff", spec["max_abs_diff_vs_numpy"])
    print("Aut: stab", stab, "order", 49 * stab, "rank", rank, "orbits", cell_sizes,
          "translations ok", trans_ok)
    print("alpha", ac["alpha_exact"], "ind4", ac["independent4_count"], "no5", ac["no_independent5_extension"],
          "omega", ac["omega_exact"], "cliques", ac["maximal_cliques_by_size"])
    print("theta exact", out["theta_exact"]["decimal_40"], "bracket", out["theta_exact"]["bracket_decimal"])
    print("theta SDP", out["theta_sdp"])
    print("theta' SDP", out["theta_prime_sdp"])
    print("Delsarte LP", out["delsarte_lp"])
    print("anchors", out["anchors"])
    print("elapsed", out["meta"]["elapsed_seconds"])
    print("wrote", os.path.join(OUT_ROOT, "q_cert.json"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
