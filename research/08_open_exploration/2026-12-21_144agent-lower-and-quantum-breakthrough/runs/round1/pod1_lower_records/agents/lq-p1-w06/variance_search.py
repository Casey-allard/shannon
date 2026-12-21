#!/usr/bin/env python3
"""Lovasz-field variance minimization / void-insertion search on d=6 Z_7^6.

Maintains I and Phi_I(z) = |I cap (z + {-1,0,1}^6)| incrementally.  Moves:
  * single relocation p -> z, where z is a tight point (Phi(z)=1) uniquely
    covered by p in the current set;
  * pair relocation {p,q} -> {x,y}, where x,y are compatible points whose
    current coverer set is contained in {p,q} (tight points of p/q or
    Phi=2 points with coverers exactly {p,q}).
Acceptance is Metropolis on E = sum_z Phi_I(z)^2 (equivalently Var(Phi_I),
since sum_z Phi_I(z) = M*3^6 is fixed at fixed M): this is the advertised
variance-minimization walk.  After every accepted move the whole grid is
checked exactly for insertable points (Phi=0); if any exist they are inserted
greedily, producing a strictly larger 0-conflict set, and a witness JSON is
written immediately.

Usage: variance_search.py [trials] [rng_seed] [T0] [T1] [cycle]
Writes output_variance_<rng_seed>.json and (if a gain occurs) witness_d6_M*.json.
"""
import json
import os
import sys
import time

import numpy as np

import lns_phase1 as L

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
N = 7 ** D
POW7 = L.POW7

_vals = np.array([6, 0, 1], dtype=np.int64)
_meshes = np.meshgrid(*([_vals] * D), indexing="ij")
OFFS = np.stack([m.ravel() for m in _meshes], axis=1)  # (729,6) values in {6,0,1}


def decode(f):
    cs = np.empty(D, dtype=np.int64)
    v = int(f)
    for i in range(D - 1, -1, -1):
        cs[i] = v % 7
        v //= 7
    return cs


def flat_to_coord(f):
    return [int(x) for x in decode(f)]


def neigh(f):
    cs = decode(f)
    return ((cs[None, :] + OFFS) % 7) @ POW7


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


def write_witness(cur, M, rng_seed, event):
    pts = sorted(flat_to_coord(f) for f in cur)
    path = os.path.join(HERE, "witness_d6_M%d.json" % M)
    if os.path.exists(path):
        path = os.path.join(HERE, "witness_d6_M%d_var%d.json" % (M, rng_seed))
    w = {
        "witness_id": "pod1-d6-M%d-lqp1w06-%s" % (M, event),
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": M,
        "points": pts,
        "source": {
            "pod": "pod1_lower_records",
            "agent": "lq-p1-w06",
            "method": "Lovasz-field Phi_I variance minimization (Metropolis relocate/swap) + exact void insertion",
        },
        "notes": (
            "M=%d. Intermediate integer record only (seed was 1118); does NOT beat the certified "
            "baseline Theta(C7)>=3.2588407547461085 unless M>=1198. Explicit integer points in Z_7^6."
            % M
        ),
    }
    with open(path, "w") as f:
        json.dump(w, f, indent=1)
    return path


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    rng_seed = int(sys.argv[2]) if len(sys.argv) > 2 else 777
    T0 = float(sys.argv[3]) if len(sys.argv) > 3 else 2000.0
    T1 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.1
    cycle = int(sys.argv[5]) if len(sys.argv) > 5 else max(500, trials // 10)
    rng = np.random.default_rng(rng_seed)
    st = L.build()
    cur = [int(x) for x in st["seed_flat"]]
    phi = st["phi"].astype(np.int16).copy()
    M = len(cur)
    E = int(np.sum(phi.astype(np.int64) ** 2))
    E_start = E
    print("start M=%d E=%d rng_seed=%d trials=%d T0=%g T1=%g cycle=%d"
          % (M, E, rng_seed, trials, T0, T1, cycle), flush=True)
    n_single = n_pair = n_acc_single = n_acc_pair = 0
    min_phi_seen = int(phi.min())
    events = []
    best_E = E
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
            Ap = neigh(p)
            cand = Ap[(phi[Ap] == 1) & (Ap != p)]
            if len(cand) == 0:
                continue
            z = int(cand[int(rng.integers(len(cand)))])
            Add = neigh(z)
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
            Ap = neigh(p)
            Aq = neigh(q)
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
                Bx = neigh(x)
                if np.any(Bx == y):
                    continue
                picked = (x, y, Bx)
                break
            if picked is None:
                continue
            x, y, Bx = picked
            By = neigh(y)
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
        # exact zero check over the whole grid
        zeros = np.flatnonzero(phi == 0)
        if len(zeros) > 0:
            # greedy insertion of all currently insertable points
            inserted = []
            while len(zeros) > 0:
                z0 = int(zeros[0])
                assert phi[z0] == 0
                Az = neigh(z0)
                phi[Az] += 1
                cur.append(z0)
                M += 1
                inserted.append(flat_to_coord(z0))
                zeros = np.flatnonzero(phi == 0)
            # recompute E after insertions
            E = int(np.sum(phi.astype(np.int64) ** 2))
            path = write_witness(cur, M, rng_seed, "variance_void_insert")
            events.append({"step": step, "new_M": M, "witness": path,
                           "inserted": inserted, "E_after": E})
            print("*** VOID INSERTION step=%d new_M=%d inserted=%s witness=%s"
                  % (step, M, inserted, path), flush=True)
    elapsed = time.time() - t0
    min_phi_seen = int(phi.min())
    out = {
        "rng_seed": rng_seed, "trials": trials, "T0": T0, "T1": T1, "cycle": cycle,
        "M_final": M, "E_start": E_start, "E_final": E, "best_E": best_E,
        "n_single": n_single, "n_pair": n_pair,
        "n_acc_single": n_acc_single, "n_acc_pair": n_acc_pair,
        "min_phi_final": min_phi_seen, "events": events, "elapsed_s": elapsed,
    }
    p = os.path.join(HERE, "output_variance_%d.json" % rng_seed)
    with open(p, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("done M=%d E_final=%d best_E=%d min_phi=%d elapsed=%.1fs out=%s"
          % (M, E, best_E, min_phi_seen, elapsed, p), flush=True)


if __name__ == "__main__":
    main()
