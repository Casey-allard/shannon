"""Seat B: decisive char-0 test of Avenue 1 (OR-power minrank) at small n.

Question: is there a REAL fitting matrix of C7bar^{*n} (= complement of C7^{boxtimes n}) with rank < thetabar^n?
Fitting: M_xx != 0 and M_xy = 0 whenever x != y are ADJACENT in C7^{boxtimes n} (difference in {0,+-1}^n minus 0).
Because minrank of OR-powers is submultiplicative, one n with minrank_R < thetabar^n kills Avenue 1 over R.
Thresholds: thetabar^2 = 4.452 (so rank 4), thetabar^3 = 9.393 (so rank 9).

Method: alternating minimisation over M = U V^T (U, V in R^{N x r}, not symmetric), each row update is the exact
minimiser of sum_{j in N(i)} (u_i.v_j)^2 subject to u_i.v_i = 1 (closed form, relative ridge 1e-11), with a diagonal gauge
rebalancing (u_i <- u_i * s_i, v_i <- v_i / s_i keeps u_i.v_i) so ||u_i|| = ||v_i||.
Calibration: C7bar (n=1) r=3 must succeed, r=2 fail; n=2: r=5 must succeed (repo: minrk = 5), r=4 fail.
A run counts as EXACT only if the relative residual -> < 1e-20 with bounded norms (no blow-up = no border degeneration).
"""
import itertools
import json
import sys
import time
import numpy as np

def neighbours(n):
    pts = list(itertools.product(range(7), repeat=n))
    index = {p: i for i, p in enumerate(pts)}
    deltas = [d for d in itertools.product((-1, 0, 1), repeat=n) if any(d)]
    nb = [[index[tuple((p[k] + d[k]) % 7 for k in range(n))] for d in deltas] for p in pts]
    return np.array(nb), len(pts)

def run(n, r, seed, iters=4000):
    rng = np.random.default_rng(seed)
    nb, N = neighbours(n)
    U = rng.standard_normal((N, r)); V = rng.standard_normal((N, r))
    hist = []
    for it in range(iters):
        for X, Y in ((U, V), (V, U)):
            Yn = Y[nb]                                   # N x deg x r
            K = np.einsum("ndr,nds->nrs", Yn, Yn)
            tr = np.einsum("nrr->n", K) / r
            K = K + (1e-11 * tr + 1e-300)[:, None, None] * np.eye(r)
            y = Y                                        # need x_i . y_i = 1
            sol = np.linalg.solve(K, y[:, :, None])[:, :, 0]
            denom = np.einsum("nr,nr->n", y, sol)
            X[:] = sol / denom[:, None]
        # gauge rebalance
        s = np.sqrt(np.linalg.norm(V, axis=1) / np.linalg.norm(U, axis=1))
        U *= s[:, None]; V /= s[:, None]
        if it % 50 == 0 or it == iters - 1:
            off = np.einsum("nr,ndr->nd", U, V[nb])
            res = float((off ** 2).sum())
            scale = float(np.max(np.linalg.norm(U, axis=1) * np.linalg.norm(V, axis=1)))
            hist.append((it, res, scale))
            if res < 1e-26:
                break
    off = np.einsum("nr,ndr->nd", U, V[nb])
    res = float((off ** 2).sum())
    scale = float(np.max(np.linalg.norm(U, axis=1) * np.linalg.norm(V, axis=1)))
    return {"n": n, "r": r, "seed": seed, "final_residual": res, "max_|u||v|": scale, "iters": hist[-1][0],
            "trace": hist[::max(1, len(hist) // 8)]}

if __name__ == "__main__":
    plan = [(1, 2), (1, 3), (2, 4), (2, 5), (3, 8), (3, 9), (3, 10), (3, 11)]
    if len(sys.argv) > 1:
        plan = [tuple(map(int, a.split(","))) for a in sys.argv[1:]]
    out = []
    for n, r in plan:
        for seed in range(6):
            t = time.time()
            rec = run(n, r, seed)
            rec["sec"] = round(time.time() - t, 1)
            out.append(rec)
            print(n, r, seed, f"res={rec['final_residual']:.3e}", f"scale={rec['max_|u||v|']:.3e}", f"it={rec['iters']}", rec["sec"], "s", flush=True)
    with open(__file__.replace(".py", ".json"), "w") as fh:
        json.dump(out, fh, indent=1)
