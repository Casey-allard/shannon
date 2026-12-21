#!/usr/bin/env python3
"""Round-2 plateau/tabu relocation search from M=1120 (lq-p1-w06).

State: current independent set I (list of flat indices) and Phi_I maintained
incrementally.  Each iteration samples a batch of size-preserving moves:
  * single relocation p -> z (z a tight point uniquely covered by p);
  * pair relocation {p,q} -> {x,y} with x,y in V_{p,q}.
A move is admissible if its added vertices are not tabu (removed vertices are
made tabu for a random tenure).  Among admissible candidates the one with the
smallest delta E = delta sum_z Phi(z)^2 is applied (tabu search, allowing
uphill moves to escape plateaus).  If any candidate move would create a Phi=0
point (aspiration) it is applied immediately; after every applied move the
whole grid is checked for Phi=0, insertable points are inserted greedily, the
resulting witness is written + verified two ways + shared verifier, and the
search continues from the larger set.

Usage: r2_tabu.py iterations rng_seed [batch] [tenure] [start_json]
Writes output_r2_tabu_<seed>.json.
"""
import json
import os
import sys
import time

import numpy as np

import r2_common as C
import r2_witness_io as WIO

HERE = os.path.dirname(os.path.abspath(__file__))
D = C.D
N = C.N
POW7 = C.POW7


def neigh(f, offs):
    cs = np.array(C.decode_flat(f), dtype=np.int64)
    return ((cs[None, :] + offs) % 7) @ POW7


def eval_delta_zero(phi, rem_arrs, add_arrs):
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
    new = old + changes
    delta = int(np.sum(new * new - old * old))
    zero = bool(np.any(new == 0))
    return delta, zero


def main():
    iterations = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
    rng_seed = int(sys.argv[2]) if len(sys.argv) > 2 else 73001
    batch = int(sys.argv[3]) if len(sys.argv) > 3 else 24
    base_tenure = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    start_json = sys.argv[5] if len(sys.argv) > 5 else C.START_JSON
    rng = np.random.default_rng(rng_seed)
    pts, w = C.load_points_json(start_json)
    st = C.build(pts)
    offs = st["offs"]
    cur = [int(x) for x in st["seed_flat"]]
    phi = st["phi"].astype(np.int16).copy()
    M = len(cur)
    M_start = M
    E = int(np.sum(phi.astype(np.int64) ** 2))
    best_E = E
    tabu = {}
    n_single = n_pair = n_acc = 0
    events = []
    t0 = time.time()
    for it in range(iterations):
        cands = []
        for _ in range(batch):
            if rng.random() < 0.72:
                i = int(rng.integers(M))
                p = cur[i]
                Ap = neigh(p, offs)
                cand = Ap[(phi[Ap] == 1) & (Ap != p)]
                if len(cand) == 0:
                    continue
                z = int(cand[int(rng.integers(len(cand)))])
                if tabu.get(z, -1) > it:
                    continue
                Az = neigh(z, offs)
                delta, zero = eval_delta_zero(phi, [Ap], [Az])
                cands.append((0 if zero else 1, 0 if zero else delta, delta, zero, "s",
                              (i, p, z, Ap, Az, None, None, None)))
            else:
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
                    if tabu.get(x, -1) > it or tabu.get(y, -1) > it:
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
                delta, zero = eval_delta_zero(phi, [Ap, Aq], [Bx, By])
                cands.append((0 if zero else 1, 0 if zero else delta, delta, zero, "p",
                              (i, j, p, q, x, y, Ap, Aq, Bx, By)))
        if not cands:
            continue
        cands.sort(key=lambda c: (c[0], c[1]))
        chosen = cands[0]
        if chosen[4] == "s":
            n_single += 1
            i, p, z, Ap, Az, _, _, _ = chosen[5]
            phi[Ap] -= 1
            phi[Az] += 1
            cur[i] = z
            tabu[p] = it + base_tenure + int(rng.integers(0, 6))
        else:
            n_pair += 1
            i, j, p, q, x, y, Ap, Aq, Bx, By = chosen[5]
            phi[Ap] -= 1
            phi[Aq] -= 1
            phi[Bx] += 1
            phi[By] += 1
            cur[i] = x
            cur[j] = y
            tabu[p] = it + base_tenure + int(rng.integers(0, 6))
            tabu[q] = it + base_tenure + int(rng.integers(0, 6))
        E += chosen[2]
        n_acc += 1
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
                method="plateau/tabu relocation (single+pair moves, tabu tenure) + exact void insertion; start M=%d" % M_start,
                extra_notes="Void insertion at tabu iteration %d, inserted %s." % (it, inserted),
            )
            fin = WIO.finalize_witness(path)
            events.append({"iteration": it, "new_M": M, "witness": path, "sha256": sha,
                           "inserted": inserted, "own_ok": fin["own_verifier_ok"],
                           "shared_ok": fin["shared_verifier_ok"]})
            print("*** VOID INSERTION iter=%d new_M=%d witness=%s sha=%s own_ok=%s shared_ok=%s"
                  % (it, M, path, sha, fin["own_verifier_ok"], fin["shared_verifier_ok"]), flush=True)
        if (it + 1) % 200 == 0:
            print("iter %d elapsed %.1fs M=%d E=%d best_E=%d n_acc=%d"
                  % (it + 1, time.time() - t0, M, E, best_E, n_acc), flush=True)
    elapsed = time.time() - t0
    out = {"rng_seed": rng_seed, "iterations": iterations, "batch": batch,
           "tenure": base_tenure, "M_start": M_start, "M_final": M,
           "E_final": E, "best_E": best_E, "n_single_applied": n_single,
           "n_pair_applied": n_pair, "n_acc": n_acc, "min_phi_final": int(phi.min()),
           "events": events, "elapsed_s": elapsed}
    p = os.path.join(HERE, "output_r2_tabu_%d.json" % rng_seed)
    with open(p, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("done M=%d E=%d min_phi=%d elapsed=%.1fs out=%s" % (M, E, int(phi.min()), elapsed, p), flush=True)


if __name__ == "__main__":
    main()
