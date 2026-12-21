#!/usr/bin/env python3
"""Twisted-phase global Belief/Warning Propagation + decimation on the d=11 c=1 shell.

The c=1 shell of the pure-product code S0 = S5 x S6 (411,040 points) consists of
all points whose closed C7-neighbourhood contains exactly one point of S0.
It factorizes exactly as

    Shell = X x Y,   X = {x in Z7^5 : c5(x)=1} (374 points),
                     Y = {y in Z7^6 : c6(y)=1} (1358 points),

and the conflict graph on Shell is the strong product G_X \boxtimes G_Y.
G_X has only 9 edges, G_Y only 344; hence the problem is tractable (19,012
vertices after the isolated X-fibres are factored out, exact alpha = 7840 by
HiGHS).  This is the global d=11 factor graph on the shell, with at-most-one
edge factors (= independent set), NOT a local search.

We run damped edge-factor BP for the hard-core model with activity lambda>0
plus a phase-tilted directional field

    unary_v = eps * Re( chi_{k0}(x_v) ) = eps * cos(2 pi (k0 . x_v mod 7)/7),

with k0 in Z7^11 (k0=0 is the Bragg lock-in reference, k0!=0 the twisted
sector).  Decimation: compute beliefs, fix a non-conflicting batch of the
highest-belief vertices, delete their closed neighbourhoods, RE-RUN BP from
scratch on the remaining induced graph, repeat.  Warning Propagation (boolean
zero-temperature messages) is run on the same graph as a diagnostic and for a
WP-only decimation variant.  Every output set is checked exactly against all
edges of the graph and, for the full shell, against the exact product bound.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import core  # noqa: E402


# ----------------------------------------------------------------- graph tools
def blocker_grid(S: np.ndarray, d: int):
    g = np.zeros((7,) * d, dtype=np.int32)
    np.add.at(g, tuple(S[:, i] for i in range(d)), 1)
    a = g.copy()
    for ax in range(d):
        a = a + np.roll(a, 1, axis=ax) + np.roll(a, -1, axis=ax)
    return a


def closed_adj(P: np.ndarray):
    D = np.abs(P[:, None, :].astype(np.int16) - P[None, :, :].astype(np.int16))
    D = np.minimum(D, 7 - D)
    return (D <= 1).all(axis=2)


def build_shell_graph():
    S5 = core.load_seed(5)
    S6 = core.load_seed(6)
    c5 = blocker_grid(S5, 5)
    c6 = blocker_grid(S6, 6)
    X = np.argwhere(c5 == 1)       # (374,5)
    Y = np.argwhere(c6 == 1)       # (1358,6)
    AX = closed_adj(X); np.fill_diagonal(AX, False)
    AY = closed_adj(Y); np.fill_diagonal(AY, False)
    degX = AX.sum(1)
    nz = np.flatnonzero(degX > 0)  # 14 non-isolated X vertices
    XA = AX[np.ix_(nz, nz)].astype(int)
    # strong product on XA x GY
    k = len(nz); nY = len(Y); N = k * nY
    rows, cols = [], []
    ai, aj = np.nonzero(np.triu(AY, 1))
    for fi in range(k):
        rows.append(fi * nY + ai)
        cols.append(fi * nY + aj)
    xe, ye = np.nonzero(np.triu(XA, 1))
    closedAY = AY.copy(); np.fill_diagonal(closedAY, True)
    for i, i2 in zip(xe, ye):
        bi, bj = np.nonzero(closedAY)  # ordered pairs j' in closedN(j)
        rows.append(i * nY + bi)
        cols.append(i2 * nY + bj)
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    u = np.minimum(rows, cols); v = np.maximum(rows, cols)
    mask = u != v
    edges = np.unique(np.stack([u[mask], v[mask]], axis=1), axis=0).astype(np.int64)
    # vertex coordinates in Z7^11 for every product vertex
    coords = np.zeros((N, 11), dtype=np.int64)
    coords[:, :5] = X[nz][np.repeat(np.arange(k), nY)]
    coords[:, 5:] = Y[np.tile(np.arange(nY), k)]
    return {
        "S5": S5, "S6": S6, "X": X, "Y": Y, "AX": AX, "AY": AY,
        "nz": nz, "k": k, "nY": nY, "N": N, "edges": edges, "coords": coords,
    }


def csr_from_edges(N, edges):
    u = edges[:, 0]; v = edges[:, 1]
    src = np.concatenate([u, v]); dst = np.concatenate([v, u])
    key0 = src * N + dst
    order = np.argsort(key0, kind="stable")
    src = src[order]; dst = dst[order]
    key = src * N + dst
    indptr = np.zeros(N + 1, dtype=np.int64)
    np.add.at(indptr, src + 1, 1)
    np.cumsum(indptr, out=indptr)
    # for each directed e find reverse (dst,src)
    rkey = dst * N + src
    rev = np.searchsorted(key, rkey)
    assert np.array_equal(key[rev], rkey)
    return src, dst, indptr, dst, rev


# ----------------------------------------------------------------- BP and WP
def softplus(x):
    return np.logaddexp(0.0, x)


def run_bp(src, dst, rev, n, unary, loglam=0.0, iters=120, damp=0.5, tol=1e-11):
    """Damped sum-product BP on at-most-one edge factors (hard-core model).

    a[e] = log m_{src->dst}(1)/m(0).  Belief b_v = loglam+unary[v]-sum softplus(a)."""
    m = len(src)
    a = np.zeros(m)
    if m == 0:
        p = 1.0 / (1.0 + np.exp(-(loglam + unary)))
        return a, p, 0.0, 0
    res = np.inf
    for it in range(iters):
        sp = softplus(a)
        tot = np.zeros(n)
        np.add.at(tot, dst, sp)
        a_new = loglam + unary[src] - (tot[src] - sp[rev])
        diff = float(np.max(np.abs(a_new - a)))
        res = diff
        a = (1.0 - damp) * a + damp * a_new
        if diff < tol:
            break
    sp = softplus(a)
    tot = np.zeros(n)
    np.add.at(tot, dst, sp)
    b = loglam + unary - tot
    p = 1.0 / (1.0 + np.exp(-np.clip(b, -50, 50)))
    return a, p, res, it + 1


def run_wp(src, dst, rev, n, iters=100):
    """Boolean Warning Propagation on the at-most-one edge factors.

    w[e]=1 means src warns dst that src wants to be occupied if dst is absent:
        w_{v->u} = 1  iff  no w in N(v)\\{u} has w_{w->v}=1.
    Returns last warning array and unsat count (both directions 1)."""
    m = len(src)
    w = np.zeros(m, dtype=np.int8)
    if m == 0:
        return w, 0, 0
    for it in range(iters):
        inc = np.zeros(n, dtype=np.int32)
        np.add.at(inc, dst, w)
        other = inc[src] - w[rev]
        w_new = (other == 0).astype(np.int8)
        if np.array_equal(w_new, w):
            w = w_new
            break
        w = w_new
    inc = np.zeros(n, dtype=np.int32)
    np.add.at(inc, dst, w)
    unsat = int((inc > 0).sum())  # vertices receiving at least one warning
    return w, unsat, it + 1


def phase_field(coords, k0, eps, phi=0.0):
    if eps == 0.0:
        return np.zeros(coords.shape[0])
    k0 = np.asarray(k0, dtype=np.int64) % 7
    th = 2.0 * np.pi * ((coords @ k0) % 7) / 7.0 + phi
    return eps * np.cos(th)


def decimate(N, edges, unary, method="bp", loglam=0.0, bp_iters=80,
             batch_frac=0.25, seed=0, tie_rank=None):
    """BP/WP decimation with re-runs. Returns selected vertex indices."""
    rng = np.random.default_rng(seed)
    if tie_rank is None:
        tie_rank = rng.random(N)
    # adjacency lists for deletion
    adj = [[] for _ in range(N)]
    for u, v in edges:
        adj[int(u)].append(int(v)); adj[int(v)].append(int(u))
    active = np.ones(N, dtype=bool)
    selected = []
    rounds = 0
    history = []
    while active.any():
        rounds += 1
        act = np.flatnonzero(active)
        sub_edges = edges[active[edges[:, 0]] & active[edges[:, 1]]]
        # remap active vertices to 0..na-1
        remap = np.full(N, -1, dtype=np.int64)
        remap[act] = np.arange(len(act))
        se = remap[sub_edges]
        na = len(act)
        src, dst, indptr, _dst2, rev = csr_from_edges(na, se)
        un = unary[act]
        if method == "bp":
            a, p, res, iters = run_bp(src, dst, rev, na, un, loglam=loglam,
                                      iters=bp_iters, damp=0.5)
            score = np.log(np.clip(p, 1e-300, 1 - 1e-16)) - np.log(np.clip(1 - p, 1e-300, 1))
            w, unsat, wit = run_wp(src, dst, rev, na)
            # WP-adjusted score: vertices with no incoming warning get a bonus
            inc = np.zeros(na, dtype=np.int32); np.add.at(inc, dst, w)
            score = score + 0.01 * (inc == 0)
        elif method == "wp":
            w, unsat, wit = run_wp(src, dst, rev, na)
            inc = np.zeros(na, dtype=np.int32); np.add.at(inc, dst, w)
            # free vertices (no incoming warning) selected first; tie by unary
            score = 1e6 * (inc == 0) + un + 1e-6 * tie_rank[act]
            iters, res = 0, 0.0
        else:
            raise ValueError(method)
        # choose batch greedily by descending score
        order = np.lexsort((-tie_rank[act], -score))
        target = max(1, int(np.ceil(batch_frac * na)))
        chosen_local = []
        blocked = np.zeros(na, dtype=bool)
        # neighbor lists on subgraph
        for li in order:
            if blocked[li]:
                continue
            chosen_local.append(int(li))
            blocked[li] = True
            for pos in range(indptr[li], indptr[li + 1]):
                blocked[dst[pos]] = True
            if len(chosen_local) >= target:
                break
        chosen = act[np.asarray(chosen_local, dtype=np.int64)]
        selected.extend(int(v) for v in chosen)
        # deactivate chosen and all their neighbours
        for v in chosen:
            active[v] = False
            for wv in adj[v]:
                active[wv] = False
        history.append({"round": rounds, "active": int(na), "chosen": int(len(chosen)),
                        "bp_iters": int(iters), "bp_res": float(res)})
        if rounds > 10000:
            break
    return np.asarray(selected, dtype=np.int64), history


def exact_independent(N, edges, selected):
    sel = np.zeros(N, dtype=bool)
    sel[selected] = True
    assert len(np.unique(selected)) == len(selected)
    return not bool((sel[edges[:, 0]] & sel[edges[:, 1]]).any())


def main():
    t0 = time.time()
    G = build_shell_graph()
    N, edges, coords = G["N"], G["edges"], G["coords"]
    print(f"shell-small graph N={N} edges={len(edges)}", flush=True)
    out = {"graph": {"N": int(N), "edges": int(len(edges)),
                     "X_size": int(len(G["X"])), "Y_size": int(len(G["Y"])),
                     "k_nonisolated_X": int(G["k"]),
                     "exact_shell_alpha": 360 * 1120 + 7840,
                     "exact_product_M": 411040},
           "runs": []}
    kconfigs = {
        "k0_bragg": [0] * 11,
        "k0_e1": [1] + [0] * 10,
        "k0_all1": [1] * 11,
        "k0_geom": [1, 2, 3, 4, 5, 6, 1, 2, 3, 4, 5],
        "k0_rand1": [3, 1, 4, 0, 2, 6, 5, 1, 0, 3, 2],
    }
    for method in ("bp", "wp"):
        for name, k0 in kconfigs.items():
            eps_list = (0.0,) if name == "k0_bragg" else (0.1,)
            for eps in eps_list:
                if name == "k0_bragg" and method == "wp":
                    eps = 0.0
                unary = phase_field(coords, k0, eps)
                t1 = time.time()
                sel, hist = decimate(N, edges, unary, method=method,
                                     loglam=0.0, bp_iters=50, batch_frac=0.35,
                                     seed=17)
                ok = exact_independent(N, edges, sel)
                rec = {"method": method, "k0": name, "eps": eps,
                       "selected": int(len(sel)), "exact_independent": bool(ok),
                       "rounds": len(hist), "elapsed_s": round(time.time() - t1, 3),
                       "history_tail": hist[-3:]}
                out["runs"].append(rec)
                print(f"{method} {name} eps={eps}: |S|={len(sel)} indep={ok} "
                      f"rounds={len(hist)} {rec['elapsed_s']}s", flush=True)
    # from-scratch: random greedy on the same graph, no product seed
    rng = np.random.default_rng(123)
    sel_rand, _ = decimate(N, edges, np.zeros(N), method="bp", loglam=0.0,
                           bp_iters=60, batch_frac=0.5, seed=123)
    out["from_scratch"] = {"selected": int(len(sel_rand)),
                           "exact_independent": bool(exact_independent(N, edges, sel_rand)),
                           "note": "BP+decimation on the same factor graph with zero unary field (no seed)"}
    # also: random-order greedy reference
    order = rng.permutation(N)
    blocked = np.zeros(N, dtype=bool); greedy = []
    adj = [[] for _ in range(N)]
    for u, v in edges:
        adj[int(u)].append(int(v)); adj[int(v)].append(int(u))
    for v in order:
        if not blocked[v]:
            greedy.append(int(v)); blocked[v] = True
            for w in adj[v]:
                blocked[w] = True
    out["random_greedy"] = {"selected": len(greedy),
                            "exact_independent": bool(exact_independent(N, edges, np.array(greedy)))}
    best = max(r["selected"] for r in out["runs"] if r["exact_independent"])
    out["summary"] = {"best_bp_wp_shell_small": int(best),
                      "shell_small_exact_alpha": 7840,
                      "full_shell_alpha": 411040,
                      "beats_pure_product_shell": bool(360 * 1120 + best > 411040),
                      "elapsed_s": round(time.time() - t0, 2)}
    outp = HERE.parent / "outputs" / "bp_twisted_decimation_results.json"
    with open(outp, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote", outp)
    print(out["summary"])


if __name__ == "__main__":
    main()
