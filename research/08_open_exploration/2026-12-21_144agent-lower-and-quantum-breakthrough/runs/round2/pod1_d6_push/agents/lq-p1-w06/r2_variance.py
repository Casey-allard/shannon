#!/usr/bin/env python3
"""Round-2 variance-guided relocation / void insertion from M=1120 (lq-p1-w06).

Maintains I and Phi_I incrementally; Metropolis on E=sum_z Phi_I(z)^2
(equivalently Var(Phi_I) at fixed M) with exact single relocations p->z (z a
tight point uniquely covered by p) and pair relocations {p,q}->{x,y} with
x,y in V_{p,q} (tight points of p/q or Phi=2 points covered exactly by p,q).
After every accepted move the whole 117649 grid is checked for Phi=0; any
insertable point is inserted greedily, a WITNESS_FORMAT witness is written,
verified by our two-method verifier and by the shared Pod-6 verifier, and the
run continues from the larger set.

Usage: r2_variance.py trials rng_seed [T0] [T1] [cycle] [start_json]
Writes output_r2_variance_<seed>.json.
"""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

import r2_common as C
import r2_witness_io as WIO

HERE = os.path.dirname(os.path.abspath(__file__))
D = C.D
N = C.N
POW7 = C.POW7
OFFS = None  # lazily from st


def decode(f):
    return np.array(C.decode_flat(f), dtype=np.int64)


def neigh(f, offs):
    cs = decode(f)
    return ((cs[None, :] + offs) % 7) @ POW7


def eval_delta(phi, rem_arrs, add_arrs):
    allidx = np.concatenate(rem_arrs + add_arrs)
    u = np.unique(allidx)
    changes = np.zeros(len(u), dtype=np.int64)
    for arr in rem_arrs:
        pos = np.searchsorted(u, arr)
        changes[pos] -= 1
    for arr in add_arrs:
        pos = np.searchsorted(u, arr)
        changes[pos] += 1
    old = phi[u].astype(np.int64)
    return int(np.sum((old + changes) ** 2 - old ** 2))


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    rng_seed = int(sys.argv[2]) if len(sys.argv) > 2 else 7001
    T0 = float(sys.argv[3]) if len(sys.argv) > 3 else 2500.0
    T1 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.1
    cycle = int(sys.argv[5]) if len(sys.argv) > 5 else max(500, trials // 10)
    start_json = sys.argv[6] if len(sys.argv) > 6 else C.START_JSON
    rng = np.random.default_rng(rng_seed)
    pts, w = C.load_points_json(start_json)
    st = C.build(pts)
    offs = st["offs"]
    cur = [int(x) for x in st["seed_flat"]]
    phi = st["phi"].astype(np.int16).copy()
    M = len(cur)
    M_start = M
    E = int(np.sum(phi.astype(np.int64) ** 2))
    E_start = E
    mean = Fraction(M * 3 ** D, N)
    var_start = Fraction(E, N) - mean * mean
    print("start M=%d E=%d Var=%.9f rng_seed=%d trials=%d T0=%g T1=%g cycle=%d"
          % (M, E, float(var_start), rng_seed, trials, T0, T1, cycle), flush=True)
    n_single = n_pair = n_acc_single = n_acc_pair = 0
    best_E = E
    events = []
    t0 = time.time()
    for step in range(trials):
        frac = (step % cycle) / float(cycle)
        T = T0 * (T1 / T0) ** frac
        u = rng.random()
        accepted = False
        if u < 0.72:
            n_single += 1
            i = int(rng.integers(M))
            p = cur[i]
            Ap = neigh(p, offs)
            cand = Ap[(phi[Ap] == 1) & (Ap != p)]
            if len(cand) == 0:
                continue
            z = int(cand[int(rng.integers(len(cand)))])
            Add = neigh(z, offs)
            delta = eval_delta(phi, [Ap], [Add])
            if delta <= 0 or rng.random() < np.exp(-delta / T):
                phi[Ap] -= 1
                phi[Add] += 1
                cur[i] = z
                E += delta
                accepted = True
                n_acc_single += 1
        else:
            n_pair += 1
            ij = rng.choice(M, size=2, replace=False)
            i, j = int(ij[0]), int(ij[1])
            p, q = cur[i], cur[j]
            Ap = neigh(p, offs)
            Aq = neigh(q, offs)
            Tp = Ap[(phi[Ap] == 1) & (Ap != p)]
            Tq = Aq[(phi[Aq] == 1) & (Aq != q)]
            inter = np.intersect1d(Ap, Aq, assume_unique=True)
            Dpq = inter[(phi[inter] == 2) & (inter != p) & (inter != q)]
            V = np.unique(np.concatenate(([p, q], Tp, Tq, Dpq)))
            if len(V) <= 2:
                continue
            picked = None
            for _ in range(12):
                x = int(V[int(rng.integers(len(V)))])
                y = int(V[int(rng.integers(len(V)))])
                if x == y:
                    continue
                if (x == p and y == q) or (x == q and y == p):
                    continue
                Bx = neigh(x, offs)
                if np.any(Bx == y):
                    continue
                picked = (x, y, Bx)
                break
            if picked is None:
                continue
            x, y, Bx = picked
            By = neigh(y, offs)
            delta = eval_delta(phi, [Ap, Aq], [Bx, By])
            if delta <= 0 or rng.random() < np.exp(-delta / T):
                phi[Ap] -= 1
                phi[Aq] -= 1
                phi[Bx] += 1
                phi[By] += 1
                cur[i] = x
                cur[j] = y
                E += delta
                accepted = True
                n_acc_pair += 1
        if not accepted:
            continue
        if E < best_E:
            best_E = E
        zeros = np.flatnonzero(phi == 0)
        if len(zeros) > 0:
            inserted = []
            while len(zeros) > 0:
                z0 = int(zeros[0])
                Az = neigh(z0, offs)
                phi[Az] += 1
                cur.append(z0)
                M += 1
                inserted.append(C.decode_flat(z0))
                zeros = np.flatnonzero(phi == 0)
            E = int(np.sum(phi.astype(np.int64) ** 2))
            new_pts = [C.decode_flat(f) for f in cur]
            path, sha = WIO.write_witness(
                new_pts,
                method="Lovasz-field variance-guided relocation + exact void insertion (Metropolis on sum Phi^2), start M=%d" % M_start,
                extra_notes="Void insertion at trial step %d, inserted %s." % (step, inserted),
            )
            fin = WIO.finalize_witness(path)
            events.append({"step": step, "new_M": M, "witness": path, "sha256": sha,
                           "inserted": inserted, "own_ok": fin["own_verifier_ok"],
                           "shared_ok": fin["shared_verifier_ok"]})
            print("*** VOID INSERTION step=%d new_M=%d witness=%s sha=%s own_ok=%s shared_ok=%s"
                  % (step, M, path, sha, fin["own_verifier_ok"], fin["shared_verifier_ok"]), flush=True)
    elapsed = time.time() - t0
    mean_f = Fraction(M * 3 ** D, N)
    var_final = Fraction(E, N) - mean_f * mean_f
    out = {
        "rng_seed": rng_seed, "trials": trials, "T0": T0, "T1": T1, "cycle": cycle,
        "M_start": M_start, "M_final": M, "E_start": E_start, "E_final": E, "best_E": best_E,
        "Var_start": float(var_start), "Var_final": float(var_final),
        "Var_start_exact": str(var_start), "Var_final_exact": str(var_final),
        "n_single": n_single, "n_pair": n_pair,
        "n_acc_single": n_acc_single, "n_acc_pair": n_acc_pair,
        "min_phi_final": int(phi.min()), "events": events, "elapsed_s": elapsed,
    }
    p = os.path.join(HERE, "output_r2_variance_%d.json" % rng_seed)
    with open(p, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("done M=%d E_final=%d Var_final=%.9f min_phi=%d elapsed=%.1fs out=%s"
          % (M, E, float(var_final), int(phi.min()), elapsed, p), flush=True)


if __name__ == "__main__":
    main()
