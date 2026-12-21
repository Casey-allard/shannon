#!/usr/bin/env python3
"""Round-2 seed analysis: optimal strip-local trace on subspace arrangements
coming from the Round-1 extremal structures of qd-p1-w19 (d=4 sum dim V=13)
and qd-p1-w20 (d=7 cyclic projections with sum P_b eigenvalue 22/7 > 3).

For a fixed arrangement of ranges R_i^b (given by orthonormal bases V_{i,b}),
the best PSD effects supported in R_i^b are obtained independently per message:

   max sum_b Tr X_{i,b}   s.t.  X_{i,b} = V_{i,b} A_{i,b} V_{i,b}^T >= 0,
                                 sum_b X_{i,b} <= I_d.

Total optimal trace = sum_i opt_i, and T = total/d.  This is the exact
(subspace-restricted) optimum for the given arrangement.
"""
import json, sys, warnings
from pathlib import Path
import numpy as np
import cvxpy as cp

warnings.simplefilter("ignore")
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
ROOT = HERE.parents[5]  # campaign root
R1 = ROOT / "runs/round1/pod1_quantum_upper/agents"


def w19_arrangement():
    d = json.load(open(R1 / "qd-p1-w19/outputs/d4_sum13_real_construction.json"))
    V = np.array(d["vectors_columns"], dtype=float)  # 4 x 14
    slots = d["active_slots"]
    m = 7
    ranges = {(i, b): [] for i in range(m) for b in range(7)}
    for k, s in enumerate(slots):
        i, b = int(s["message"]), int(s["column"])
        ranges[(i, b)].append(V[:, k:k + 1])
    # orthonormalize (rank-1 lines)
    out = {}
    for key, ls in ranges.items():
        if not ls:
            out[key] = np.zeros((4, 0))
        else:
            M = np.hstack(ls)
            Q, _ = np.linalg.qr(M)
            out[key] = Q
    return 4, m, out


def w20_lines():
    w = np.array([4, 15, -5, 15, 0, 5, 10], float)
    w = w / np.linalg.norm(w)
    U = np.roll(np.eye(7), 1, axis=0)
    return [np.linalg.matrix_power(U, b) @ w for b in range(7)]


def orth_complement(M, d, tol=1e-9):
    if M.shape[1] == 0:
        return np.eye(d)
    Q, s, _ = np.linalg.svd(M, full_matrices=True)
    r = int(np.sum(s > tol))
    return Q[:, r:]


def span_basis(vecs, tol=1e-9):
    if not vecs:
        return np.zeros((len(vecs[0]) if vecs else 0, 0))
    Q, s, _ = np.linalg.svd(np.stack(vecs, axis=1), full_matrices=False)
    r = int(np.sum(s > tol))
    return Q[:, :r]


def intersect_basis(A, B, d, tol=1e-9):
    """basis of col(A) ∩ col(B) via nullspace of [A, -B]."""
    if A.shape[1] == 0 or B.shape[1] == 0:
        return np.zeros((d, 0))
    M = np.hstack([A, -B])
    U, s, Vt = np.linalg.svd(M, full_matrices=True)
    r = int(np.sum(s > tol))
    N = Vt[r:].T  # nullspace of M
    X = A @ N[:A.shape[1], :]
    if X.shape[1] == 0:
        return np.zeros((d, 0))
    Q, ss, _ = np.linalg.svd(X, full_matrices=False)
    return Q[:, :int(np.sum(ss > tol))]


def max_trace_sdp(Vlist, d, verbose=False):
    """Vlist: list of (d,r) bases; maximize sum Tr(V_b A_b V_b^T)."""
    As, cons = [], []
    for k, V in enumerate(Vlist):
        r = V.shape[1]
        if r == 0:
            A = cp.Variable((0, 0), PSD=True)
            As.append((A, V))
            continue
        A = cp.Variable((r, r), symmetric=True)
        cons.append(A >> 0)
        As.append((A, V))
    S = np.zeros((d, d))
    for A, V in As:
        if V.shape[1] > 0:
            S = S + V @ A @ V.T
    cons.append(S << np.eye(d))
    obj = cp.Maximize(sum(cp.trace(A) for A, V in As if V.shape[1] > 0))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL)
    return prob.value, prob.status


def opt_arrangement(d, ranges, tag=""):
    """ranges: dict (i,b)->(d,r) basis; returns per-message optimal traces."""
    msgs = sorted(set(i for (i, b) in ranges))
    per = {}
    total = 0.0
    for i in msgs:
        Vlist = [ranges.get((i, b), np.zeros((d, 0))) for b in range(7)]
        val, status = max_trace_sdp(Vlist, d)
        val = 0.0 if val is None else float(val)
        per[i] = val
        total += val
    # check cross-message orthogonality of given spans (should be tiny)
    maxcross = 0.0
    keys = sorted(ranges)
    for (i, b) in keys:
        A = ranges[(i, b)]
        if A.shape[1] == 0:
            continue
        for (j, bp) in keys:
            if j == i or not (min((b - bp) % 7, (bp - b) % 7) <= 1):
                continue
            B = ranges[(j, bp)]
            if B.shape[1] == 0:
                continue
            maxcross = max(maxcross, float(np.linalg.norm(A.T @ B)))
    return {"d": d, "tag": tag, "total_trace": total, "T": total / d,
            "num_messages": len(msgs), "per_message": per,
            "max_cross_span_inner": maxcross}


def main():
    res = {}

    # ---------------- w19 d=4 seed ----------------
    d, m, r19 = w19_arrangement()
    res["w19_d4"] = opt_arrangement(d, r19, "w19_d4_lines")

    # w19 d=4 extended: allow each line slot to be replaced by its ambient
    # line only; here also try direct-sum embeddings for d=5,6,7,8.
    # Embedding: w19 on first 4 coordinates (7 messages) + for each extra
    # coordinate one 3-message classical block on columns 0,2,4 (up to m=11).
    for dd in (5, 6, 7, 8):
        ranges = {}
        for (i, b), Q in r19.items():
            Qb = np.vstack([Q, np.zeros((dd - 4, Q.shape[1]))])
            ranges[(i, b)] = Qb
        # add classical messages (extra coords) up to 11 messages
        nxt = 7
        for c in range(4, dd):
            for col in (0, 2, 4):
                if nxt >= 11:
                    break
                v = np.zeros((dd, 1)); v[c, 0] = 1.0
                ranges[(nxt, col)] = v
                nxt += 1
            if nxt >= 11:
                break
        res[f"w19_embed_d{dd}"] = opt_arrangement(dd, ranges, "w19_embed")

    # ---------------- w20 d=7 seed ----------------
    W = w20_lines()
    d7 = 7
    ranges = {}
    for i in range(7):
        for b in range(7):
            ranges[(i, b)] = W[b][:, None] if b == i else np.zeros((7, 0))
    res["w20_d7_base"] = opt_arrangement(7, ranges, "w20_7_lines")

    # capacities of complements
    dims = {}
    for b in range(7):
        Cb = orth_complement(np.stack([W[(b - 1) % 7], W[b], W[(b + 1) % 7]], axis=1), 7)
        dims[b] = Cb.shape[1]
    res["w20_complement_dims"] = dims

    # w20 + 3 extra messages at columns 0,2,4 supported on C_b (11 total -> 10)
    for tag, cols in (("w20_plus_C024", (0, 2, 4)), ("w20_plus_C135", (1, 3, 5))):
        ranges = {k: v for k, v in ranges.items()}
        nxt = 7
        for b in cols:
            Cb = orth_complement(np.stack([W[(b - 1) % 7], W[b], W[(b + 1) % 7]], axis=1), 7)
            ranges[(nxt, b)] = Cb
            nxt += 1
        # add an 11th message: at each possible column, support = complement of
        # all original lines and previously added extras in its 3-column window
        for bc in range(7):
            vecs = []
            for (i, b), Q in ranges.items():
                if b in ((bc - 1) % 7, bc, (bc + 1) % 7) and i != 0:
                    # all messages except the new one
                    pass
            # build orthogonal complement of ranges of all OTHER messages in window
            Ms = []
            for (i, b), Q in ranges.items():
                if b in ((bc - 1) % 7, bc, (bc + 1) % 7) and Q.shape[1] > 0:
                    Ms.append(Q)
            M = np.hstack(Ms) if Ms else np.zeros((7, 0))
            Sb = orth_complement(M, 7)
            if Sb.shape[1] > 0:
                ranges[(10, bc)] = Sb
                rr = opt_arrangement(7, ranges, f"{tag}_plus_col{bc}")
                res[f"{tag}_plus11_col{bc}"] = rr
                del ranges[(10, bc)]

    with open(OUT / "seed_analysis.json", "w") as f:
        json.dump(res, f, indent=2)
    for k, v in res.items():
        if isinstance(v, dict) and "T" in v:
            print(f"{k}: total_trace={v['total_trace']:.6f} T={v['T']:.6f} "
                  f"m={v['num_messages']} cross={v['max_cross_span_inner']:.2e}", flush=True)
        else:
            print(k, v, flush=True)


if __name__ == "__main__":
    main()
