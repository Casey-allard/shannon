#!/usr/bin/env python3
"""Round-2 (b): LP/theta upper bound on P_d = number of centres r in a code I
for which r+d is a private neighbour (d in B0\\{0}).

For r,r' in R_d (r != r'):
  r'-r not in B0              (I independent)
  r'-r not in d+B0            (r' not in N[r+d], because r+d private of r)
  r'-r not in -d+B0           (symmetrically)
so R_d is an independent set in the Cayley graph on Z7^5 with symmetric
forbidden difference set F_d = (B0 union (d+B0) union (-d+B0)) \\ {0}.
Its Lovasz theta is computed by the Delsarte/Fourier LP reduced by the
automorphism group of F_d.  d ranges over the 242 nonzero vectors of B0;
by signed-coordinate permutation symmetry only the support size k in
{1..5} matters.  Finally P = sum_d |R_d| <= sum_k C(5,k) 2^k theta_k.

The reduced LP: variables f_t on point orbits t, f(0)=1, f_t=0 for
t in F_d, and (T f)_s >= 0 on character orbits s; objective sum |O_t| f_t.
Solved numerically with HiGHS (float64).  Bounds are labelled numerical.
"""
from __future__ import annotations
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE / 'outputs'
D = 5
ALLPTS = np.array(list(itertools.product(range(7), repeat=D)), dtype=np.int64)
# base-7 index
IDX = np.zeros(len(ALLPTS), dtype=np.int64)
for c in range(D):
    IDX = IDX * 7 + ALLPTS[:, c]
POS = np.empty(7 ** D, dtype=np.int64)
POS[IDX] = np.arange(len(ALLPTS))


def group_elements(k):
    """Return list of permutations pi of coordinates (tuple) and sign vectors
    (tuple of +/-1) generating the F_d automorphism group for a direction
    with support size k: permutations in S_k x S_{5-k}; sign flips of the
    non-support coordinates; global negation."""
    out = []
    for perm_s in itertools.permutations(range(k)):
        for perm_c in itertools.permutations(range(k, D)):
            perm = perm_s + perm_c
            for signs_c in itertools.product((1, -1), repeat=D - k):
                for glob in (1, -1):
                    signs = tuple(glob for _ in range(k)) + tuple(glob * s for s in signs_c)
                    out.append((perm, signs))
    return out


def orbits(k):
    """Point orbits under the group; returns list of arrays of point indices
    (into ALLPTS) and orbit id per point."""
    elems = group_elements(k)
    oid = -np.ones(len(ALLPTS), dtype=np.int64)
    orb_sets = []
    # map coordinates -> index
    for i in range(len(ALLPTS)):
        if oid[i] != -1:
            continue
        base = ALLPTS[i]
        pts = set()
        for perm, signs in elems:
            v = base[list(perm)] * np.array(signs)
            v %= 7
            idx = np.ravel_multi_index(tuple(v), (7,) * D)
            pts.add(int(idx))
        o = len(orb_sets)
        arr = np.array(sorted(pts), dtype=np.int64)
        orb_sets.append(arr)
        for j in arr:
            oid[POS[j]] = o
    return orb_sets, oid


def solve_for_k(k):
    t0 = time.time()
    orb_sets, oid = orbits(k)
    no = len(orb_sets)
    sizes = np.array([len(a) for a in orb_sets], dtype=float)
    # forbidden difference set F (as absolute coordinate differences mod 7)
    dvec = np.array([1] * k + [0] * (D - k), dtype=np.int64)
    B0 = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
    Fset = set()
    for z in B0:
        for sgn in (0, 1, -1):
            w = tuple(int((z[i] + sgn * dvec[i]) % 7) for i in range(D))
            Fset.add(w)
    Fset = {w for w in Fset if any(w)}
    F_idx = set()
    for w in Fset:
        idx = 0
        for c in range(D):
            idx = idx * 7 + w[c]
        F_idx.add(idx)
    # representative character per orbit (dual group identified with Z7^5)
    # orbit reps are first elements of orb_sets (indices into ALLPTS)
    reps = [int(a[0]) for a in orb_sets]
    reps_pts = ALLPTS[reps]  # (no,5)
    # exact orbit transform T[s,t] = sum_{x in orb_t} cos(2pi chi_s.x/7)
    # compute via dot products mod 7; vectorise per character rep
    T = np.zeros((no, no), dtype=np.float64)
    # precompute for all points their orbit ids; cos table
    cos_tab = np.cos(2 * np.pi * np.arange(7) / 7)
    for si, rep_idx in enumerate(reps):
        chi = ALLPTS[rep_idx]
        dots = (ALLPTS @ chi) % 7
        vals = cos_tab[dots]
        # sum by orbit
        sums = np.bincount(oid, weights=vals, minlength=no)
        T[si, :] = sums
    # edge/orbit ids containing forbidden points
    forb_orbits = set(int(oid[POS[j]]) for j in F_idx)
    zero_idx = int(oid[0])
    # variables f_t on orbits
    c = -sizes
    A_ub = -T
    b_ub = np.zeros(no)
    bounds = [(None, None)] * no
    bounds[zero_idx] = (1.0, 1.0)
    for o in forb_orbits:
        if o != zero_idx:
            bounds[o] = (0.0, 0.0)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method='highs')
    val = float(-res.fun) if res.success else None
    return {
        "k": k, "n_orbits": no, "success": bool(res.success),
        "theta_bound": val,
        "theta_floor": int(math.floor(val)) if val is not None else None,
        "seconds": time.time() - t0,
    }


def main():
    OUT.mkdir(exist_ok=True)
    res = {}
    counts = {k: math.comb(5, k) * 2 ** k for k in range(1, 6)}
    for k in range(1, 6):
        r = solve_for_k(k)
        r["n_directions"] = counts[k]
        res[str(k)] = r
        print(r, flush=True)
    total = sum(counts[k] * res[str(k)]["theta_bound"] for k in range(1, 6))
    out = {"direction_type_theta_bounds": res, "direction_counts": counts,
           "total_private_neighbours_P_upper_numerical": total,
           "P_upper_int": int(math.floor(total + 1e-7)),
           "note": "numerical HiGHS LP upper bounds; P=#outside private neighbours; #private pairs <=P"}
    (OUT / 'direction_theta_bound.json').write_text(json.dumps(out, indent=1))
    print("total P upper (numerical)", total)


if __name__ == '__main__':
    main()
