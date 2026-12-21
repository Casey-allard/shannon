#!/usr/bin/env python3
"""Search for 7 subspaces V_b of R^d (or C^d) with V_b orthogonal to V_{b+1}
(cyclic, b in Z7), ranks r_b, sum r_b > 3d.  Such a family gives a
strip-local configuration with Tr V_P = (1/d) sum_b Tr P_b > 3 (H=I_d),
putting one message per column with C_i^b = P_b if i=b else 0 (and
A_i^{0,b}=P_b, A_i^{1,b}=0).  Purely exploratory; numerical tolerances quoted.
"""
import json, itertools, sys, time
import numpy as np

def project_orth(A):
    Q, _ = np.linalg.qr(A)
    return Q

def penalty(Xs):
    tot = 0.0
    for b in range(7):
        X, Y = Xs[b], Xs[(b+1) % 7]
        M = X.T @ Y
        tot += float(np.sum(M*M))
    return tot

def optimize(ranks, d, rng, iters=3000, complex_=False, restarts=3):
    best = None
    for trial in range(restarts):
        Xs = []
        for r in ranks:
            if complex_:
                A = rng.normal(size=(d, r)) + 1j*rng.normal(size=(d, r))
            else:
                A = rng.normal(size=(d, r))
            Xs.append(project_orth(A))
        # Riemannian gradient descent on sum ||X_b^T X_{b+1}||_F^2
        # gradient wrt X_b: X_{b+1} X_{b+1}^T X_b + X_{b-1} X_{b-1}^T X_b  (times 2)
        step = 0.25
        prev = penalty(Xs)
        for it in range(iters):
            grads = []
            for b in range(7):
                Xp, Xn = Xs[(b-1) % 7], Xs[(b+1) % 7]
                G = Xp @ (Xp.conj().T @ Xs[b]) + Xn @ (Xn.conj().T @ Xs[b])
                # project to tangent space: G - X_b (sym part of X_b^H G)
                G = G - Xs[b] @ ((Xs[b].conj().T @ G))
                grads.append(G)
            # backtracking line search
            accepted = False
            for _ in range(12):
                new = []
                for b in range(7):
                    Y = Xs[b] - step*grads[b]
                    new.append(project_orth(Y))
                p = penalty(new)
                if p < prev - 1e-15:
                    Xs, prev = new, p
                    accepted = True
                    break
                step *= 0.5
            if not accepted:
                step *= 0.5
                if step < 1e-12:
                    break
            if prev < 1e-24:
                break
        if best is None or prev < best[0]:
            best = (prev, [X.copy() for X in Xs], step, trial)
    return best

def main():
    rng = np.random.default_rng(20261221)
    out = {"note": __doc__, "trials": []}
    # candidate rank patterns with sum > 3d and adjacent sums <= d
    tested = []
    for d in range(3, 10):
        pats = set()
        # symmetric/random systematic patterns
        for ranks in itertools.product(range(1, d+1), repeat=7):
            if sum(ranks) <= 3*d:
                continue
            if any(ranks[b] + ranks[(b+1) % 7] > d for b in range(7)):
                continue
            # keep a manageable canonical subset: sorted by multiset + rotate canonical
            key = min(tuple(ranks[i:]+ranks[:i]) for i in range(7)) if False else None
            pats.add(tuple(ranks))
            if len(pats) > 40:
                break
        # if too many, keep the ones maximizing sum and balanced
        pats = sorted(pats, key=lambda r: (-sum(r), max(r)-min(r)))[:24]
        for ranks in pats:
            t0 = time.time()
            best = optimize(list(ranks), d, rng, iters=1200, restarts=2)
            rec = {"d": d, "ranks": list(ranks), "sum_ranks": int(sum(ranks)),
                   "threshold_3d": 3*d, "best_penalty": best[0], "trial": best[3],
                   "feasible_tol_1e-20": bool(best[0] < 1e-20),
                   "elapsed_s": round(time.time()-t0, 2)}
            out["trials"].append(rec)
            print(rec, flush=True)
            if best[0] < 1e-20:
                # save matrices in a compact way: Gram projectors
                Xs = best[1]
                out["feasible_example"] = {
                    "d": d, "ranks": list(ranks),
                    "X": [np.round(X.real, 15).tolist() for X in Xs],
                    "penalty": best[0],
                }
                with open("outputs/strip_projection_probe.json", "w") as f:
                    json.dump(out, f)
                print("FOUND FEASIBLE", d, ranks, flush=True)
                return 0
    with open("outputs/strip_projection_probe.json", "w") as f:
        json.dump(out, f)
    print("no feasible projection family found in tested set", flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main())
