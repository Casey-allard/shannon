#!/usr/bin/env python3
"""Build strip-local PSD-effect seeds for Round-2 global search.

Seeds:
  - classical (3 messages with I_d on columns 0,2,4)
  - equality projections d=4..8 from round1 equality_projections.npz
  - w19 extremal subspace arrangement (d=4, and direct-sum embeddings d=5..8)
    with per-message SDP-optimal PSD effects supported on its ranges
  - w20 d=7 cyclic-projection arrangement: originals P_b on columns b plus
    extra messages on the 4-dimensional complements C_b at columns 0,2,4
    (11th message zero); T = 19/7 = 2.714285...
  - random rank-1 / rank-2 / full-rank effects (projected into C later).
"""
import json, sys, warnings
from pathlib import Path
import numpy as np
import cvxpy as cp

warnings.simplefilter("ignore")
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
ROOT = HERE.parents[5]
R1 = ROOT / "runs/round1/pod1_quantum_upper/agents"


# ---------- helpers (same geometry as seed_analysis.py) ----------
def w19_arrangement():
    d = json.load(open(R1 / "qd-p1-w19/outputs/d4_sum13_real_construction.json"))
    V = np.array(d["vectors_columns"], dtype=float)
    slots = d["active_slots"]
    ranges = {}
    for i in range(7):
        for b in range(7):
            ranges[(i, b)] = []
    for k, s in enumerate(slots):
        ranges[(int(s["message"]), int(s["column"]))].append(V[:, k:k + 1])
    out = {}
    for key, ls in ranges.items():
        if not ls:
            out[key] = np.zeros((4, 0))
        else:
            M = np.hstack(ls)
            Q, _ = np.linalg.qr(M)
            out[key] = Q
    return out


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


def solve_per_message(Vlist, d):
    """Return optimal X_b = V_b A_b V_b^T for one message (list of 7 bases)."""
    As, cons = [], []
    for V in Vlist:
        r = V.shape[1]
        if r == 0:
            As.append((None, V)); continue
        A = cp.Variable((r, r), symmetric=True)
        cons.append(A >> 0)
        As.append((A, V))
    if not any(A is not None for A, V in As):
        return np.zeros((7, d, d)), 0.0
    S = 0
    for A, V in As:
        if A is not None:
            S = S + V @ A @ V.T
    cons.append(S << np.eye(d))
    obj = cp.Maximize(sum(cp.trace(A) for A, V in As if A is not None))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL)
    if prob.value is None:
        raise RuntimeError("SDP failed: " + str(prob.status))
    X = np.zeros((7, d, d))
    for b, (A, V) in enumerate(As):
        if A is not None:
            val = A.value
            if val is not None:
                X[b] = V @ val @ V.T
    return X, float(prob.value)


def build_arrangement_seed(d, ranges, m=11):
    X = np.zeros((m, 7, d, d))
    total = 0.0
    msgs = sorted(set(i for (i, b) in ranges))
    for i in msgs:
        Vlist = [ranges.get((i, b), np.zeros((d, 0))) for b in range(7)]
        Xi, val = solve_per_message(Vlist, d)
        X[i] = Xi
        total += val
    return X, total


def main():
    seeds = {}
    meta = {}

    # 1. classical d=4..8
    for d in (4, 5, 6, 7, 8):
        X = np.zeros((11, 7, d, d))
        for i, b in enumerate((0, 2, 4)):
            X[i, b] = np.eye(d)
        seeds[f"classical_d{d}"] = X
        meta[f"classical_d{d}"] = {"d": d, "T": 3.0, "total_trace": 3.0 * d}

    # 2. equality projections d=4..8
    z = np.load(ROOT / "runs/round1/pod1_quantum_upper/agents/qd-p1-w21/outputs/equality_projections.npz")
    for key in z.files:
        P = z[key]
        d = P.shape[1]
        X = np.zeros((11, 7, d, d))
        for b in range(7):
            X[b, b] = 0.5 * (P[b] + P[b].T)
        seeds[f"eqproj_{key}"] = X
        meta[f"eqproj_{key}"] = {"d": int(d), "T": 3.0, "total_trace": 3.0 * d,
                                 "source": "round1 equality_projections.npz"}

    # 3. w19 seed d=4 and direct-sum embeddings d=5..8 (up to m=11)
    r19 = w19_arrangement()
    for dd in (4, 5, 6, 7, 8):
        ranges = {}
        for (i, b), Q in r19.items():
            ranges[(i, b)] = np.vstack([Q, np.zeros((dd - 4, Q.shape[1]))])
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
        X, total = build_arrangement_seed(dd, ranges, m=11)
        seeds[f"w19_d{dd}"] = X
        meta[f"w19_d{dd}"] = {"d": dd, "T": total / dd, "total_trace": total,
                              "msg": "w19 ranges + SDP-optimal PSD effects"}
        print(f"w19_d{dd}: total={total:.8f} T={total/dd:.8f}", flush=True)

    # 4. w20 d=7
    W = w20_lines()
    ranges = {}
    for i in range(7):
        for b in range(7):
            ranges[(i, b)] = W[b][:, None] if b == i else np.zeros((7, 0))
    X, total = build_arrangement_seed(7, ranges, m=11)
    seeds["w20_base_d7"] = X
    meta["w20_base_d7"] = {"d": 7, "T": total / 7, "total_trace": total}

    ranges2 = dict(ranges)
    for k, b in enumerate((0, 2, 4)):
        Cb = orth_complement(np.stack([W[(b - 1) % 7], W[b], W[(b + 1) % 7]], axis=1), 7)
        ranges2[(7 + k, b)] = Cb
    X, total = build_arrangement_seed(7, ranges2, m=11)
    seeds["w20_C024_d7"] = X
    meta["w20_C024_d7"] = {"d": 7, "T": total / 7, "total_trace": total,
                           "msg": "7 originals + 3 complement messages (T=19/7)"}
    print(f"w20_C024_d7: total={total:.8f} T={total/7:.8f}", flush=True)

    ranges3 = dict(ranges)
    for k, b in enumerate((1, 3, 5)):
        Cb = orth_complement(np.stack([W[(b - 1) % 7], W[b], W[(b + 1) % 7]], axis=1), 7)
        ranges3[(7 + k, b)] = Cb
    X, total = build_arrangement_seed(7, ranges3, m=11)
    seeds["w20_C135_d7"] = X
    meta["w20_C135_d7"] = {"d": 7, "T": total / 7, "total_trace": total}
    print(f"w20_C135_d7: total={total:.8f} T={total/7:.8f}", flush=True)

    # save
    np.savez(OUT / "seeds_r2.npz", **seeds)
    with open(OUT / "seeds_r2_meta.json", "w") as f:
        json.dump(meta, f, indent=2)
    print("saved", len(seeds), "seeds")


if __name__ == "__main__":
    main()
