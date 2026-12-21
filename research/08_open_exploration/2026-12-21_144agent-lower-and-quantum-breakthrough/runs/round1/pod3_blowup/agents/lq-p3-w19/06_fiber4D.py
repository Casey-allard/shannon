#!/usr/bin/env python3
"""Step 6: exhaustive exact release of every coordinate 4D fiber (fix one coord).

For each coordinate j in {0..4} and value c in {0..6}, the 4D fiber X = {x_j=c}
has 7^4=2401 cells.  Delete seed points in X (52-ish) and find exact alpha of
allowed vertices {v in X : N_I(v) subseteq I cap X}.  A gain would give
M=368.  Exact alpha via branch-and-bound (complement graph + greedy coloring
bound) and cross-checked with SciPy/HiGHS MILP.

Outputs: results_fiber4D.json
"""
import itertools
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D
OFFSETS = list(itertools.product((-1, 0, 1), repeat=D))


def encode(pt):
    idx = 0
    for x in pt:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def load_seed():
    pts = []
    for line in SEED.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in line.split()))
    return pts


def conflicts(p, q):
    for a, b in zip(p, q):
        d = abs(a - b) % 7
        if 2 <= d <= 5:
            return False
    return True


def max_indep_bnb(pts):
    n = len(pts)
    if n == 0:
        return 0, []
    adjc = [0] * n
    for i in range(n):
        pi = pts[i]
        m = 0
        for j in range(n):
            if i == j:
                continue
            ok = False
            for a, b in zip(pi, pts[j]):
                d = abs(a - b) % 7
                if 2 <= d <= 5:
                    ok = True
                    break
            if ok:
                m |= 1 << j
        adjc[i] = m
    best_size = 0
    best_mask = 0

    def expand(Rsize, Rmask, P):
        nonlocal best_size, best_mask
        if P == 0:
            if Rsize > best_size:
                best_size = Rsize
                best_mask = Rmask
            return
        order = []
        bounds = []
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(color)
                uncolored &= ~b
                avail &= ~b & ~adjc[v]
        for i in range(len(order) - 1, -1, -1):
            if Rsize + bounds[i] <= best_size:
                return
            v = order[i]
            bv = 1 << v
            newP = P & adjc[v]
            if newP:
                expand(Rsize + 1, Rmask | bv, newP)
            else:
                if Rsize + 1 > best_size:
                    best_size = Rsize + 1
                    best_mask = Rmask | bv
            P &= ~bv

    expand(0, 0, (1 << n) - 1)
    chosen = [pts[i] for i in range(n) if (best_mask >> i) & 1]
    return best_size, chosen


def milp_alpha(pts):
    n = len(pts)
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            if conflicts(pts[i], pts[j]):
                edges.append((i, j))
    if n == 0:
        return 0, [], {"status": 0, "message": "empty"}
    if edges:
        rows = []
        cols = []
        for e_i, (i, j) in enumerate(edges):
            rows.extend([e_i, e_i])
            cols.extend([i, j])
        A = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(edges), n)).tocsr()
        cons = LinearConstraint(A, -np.inf, np.ones(len(edges)))
    else:
        cons = None
    c = -np.ones(n)
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons, options={"disp": False})
    if res.x is None:
        return None, None, {"status": res.status, "message": res.message}
    chosen = [pts[i] for i in range(n) if res.x[i] > 0.5]
    info = {"status": int(res.status), "message": str(res.message),
            "fun": float(res.fun), "num_edges": len(edges)}
    return len(chosen), chosen, info


def main():
    t0 = time.time()
    seed = load_seed()
    M = len(seed)
    seed_index = {encode(p): i for i, p in enumerate(seed)}
    sig = [0] * N
    for i, p in enumerate(seed):
        bit = 1 << i
        for off in OFFSETS:
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            sig[encode(q)] |= bit

    rows = []
    max_gain = -10
    any_gain = False
    for j in range(D):
        for c in range(7):
            idxs = []
            for vals in itertools.product(range(7), repeat=D - 1):
                p = []
                it = iter(vals)
                for k in range(D):
                    p.append(c if k == j else next(it))
                idxs.append(encode(tuple(p)))
            sm = 0
            rem = []
            for ix in idxs:
                if ix in seed_index:
                    rem.append(ix)
                    sm |= 1 << seed_index[ix]
            ao = [ix for ix in idxs if ix not in seed_index and (sig[ix] & ~sm) == 0]
            allowed = rem + ao
            pts = [decode(ix) for ix in allowed]
            t1 = time.time()
            al, chosen = max_indep_bnb(pts)
            tb = time.time() - t1
            al2, chosen2, minfo = milp_alpha(pts)
            gain = al - len(rem)
            gain2 = al2 - len(rem) if al2 is not None else None
            # verify chosen independent and allowed conflicts subset removed
            chosen_idx = [encode(p) for p in chosen]
            assert len(chosen_idx) == al and len(set(chosen_idx)) == al
            for a in range(al):
                for b in range(a + 1, al):
                    assert not conflicts(chosen[a], chosen[b])
            removed_set = set(rem)
            for ix in chosen_idx:
                assert (sig[ix] & ~sum(1 << seed_index[r] for r in rem)) == 0 or ix in removed_set
            if al2 is not None:
                assert al2 == al, (j, c, al, al2)
            if gain > max_gain:
                max_gain = gain
            if gain > 0:
                any_gain = True
            rows.append({
                "j": j, "c": c, "n_seed_removed": len(rem), "n_allowed_out": len(ao),
                "n_allowed_total": len(allowed), "alpha_bnb": al, "alpha_milp": al2,
                "gain": gain, "milp_status": minfo.get("status"),
                "milp_num_edges": minfo.get("num_edges"),
                "bnb_seconds": round(tb, 4),
                "chosen": [list(p) for p in chosen] if gain > 0 else None,
            })
            print(f"j={j} c={c} rem={len(rem)} allowed_out={len(ao)} alpha={al} milp={al2} gain={gain} bnb_t={tb:.3f}s",
                  flush=True)
    out = {"d": D, "seed_M": M, "num_fibers": len(rows), "max_gain": max_gain,
           "any_gain_gt0": any_gain, "rows": rows,
           "elapsed_s": round(time.time() - t0, 3)}
    (HERE / "results_fiber4D.json").write_text(json.dumps(out, indent=2) + "\n")
    print("SUMMARY", {"num_fibers": len(rows), "max_gain": max_gain, "any_gain_gt0": any_gain,
                      "elapsed_s": out["elapsed_s"]}, flush=True)


if __name__ == "__main__":
    main()
