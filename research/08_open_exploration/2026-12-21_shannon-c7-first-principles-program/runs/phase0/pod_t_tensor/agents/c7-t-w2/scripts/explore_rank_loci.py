"""Explore low-flattening-rank loci for C7-fitting 3-tensors over F_2,F_3,F_5.

A normalized d=3 fitting tensor is encoded by six arrays over v in Z7:
  alpha[v] = T(v+1,v,v), beta[v] = T(v,v+1,v), gamma[v] = T(v,v,v+1),
  alphap[v]= T(v,v+1,v+1), betap[v]= T(v+1,v,v+1), gammap[v]=T(v+1,v+1,v).
Mode-1 flattening columns in F^7:
  D_b = e_b + alpha_b e_{b+1} + alphap_{b-1} e_{b-1}
  E1_v = gamma_v e_v + betap_v e_{v+1}
  E2_v = beta_v e_v + gammap_v e_{v+1}
"""
import sys, os, json, itertools, time, random
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_exact as L
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")

def mode1_columns(a, b, c, ap, bp, cp, p):
    """Return list of 21 column vectors (length 7) mod p for mode-1 flattening."""
    cols = []
    # diagonal columns D_b
    for v in range(7):
        col = [0] * 7
        col[v] = (col[v] + 1) % p
        col[(v + 1) % 7] = (col[(v + 1) % 7] + a[v]) % p
        col[(v - 1) % 7] = (col[(v - 1) % 7] + ap[(v - 1) % 7]) % p
        cols.append(col)
    for v in range(7):
        col = [0] * 7
        col[v] = (col[v] + c[v]) % p
        col[(v + 1) % 7] = (col[(v + 1) % 7] + bp[v]) % p
        cols.append(col)
    for v in range(7):
        col = [0] * 7
        col[v] = (col[v] + b[v]) % p
        col[(v + 1) % 7] = (col[(v + 1) % 7] + cp[v]) % p
        cols.append(col)
    return cols

def rank_cols_mod(cols, p):
    # transpose to 7 x n rows = coordinates
    n = len(cols)
    A = [[cols[j][i] % p for j in range(n)] for i in range(7)]
    return L.rank_mod_p(A, p)

def rank_tuple_mod(a, b, c, ap, bp, cp, p):
    r1 = rank_cols_mod(mode1_columns(a, b, c, ap, bp, cp, p), p)
    # mode 2: swap coords 1,2 -> alpha<->beta, alphap<->betap
    r2 = rank_cols_mod(mode1_columns(b, a, c, bp, ap, cp, p), p)
    # mode 3: swap coords 1,3 -> alpha<->gamma, alphap<->gammap
    r3 = rank_cols_mod(mode1_columns(c, b, a, cp, bp, ap, p), p)
    return (r1, r2, r3)

def tensor_from_arrays(a, b, c, ap, bp, cp):
    def fn(t):
        ss = set(t)
        if len(ss) == 1:
            return 1
        x, y = tuple(ss)
        if (x + 1) % 7 == y:
            v = x
        else:
            v = y
        # count how many entries are v+1
        cnt_hi = t.count((v + 1) % 7)
        if cnt_hi == 1:
            i = [k for k in range(3) if t[k] == (v + 1) % 7][0]
            return [a[v], b[v], c[v]][i]
        else:
            # two v+1, one v: missing position of v
            i = [k for k in range(3) if t[k] == v][0]
            # ap = T(v, v+1, v+1) missing pos0; bp=T(v+1,v,v+1) missing1; cp missing2
            return [ap[v], bp[v], cp[v]][i]
    return L.tensor_from_fn(fn, 3)

def arrays_from_tensor(T):
    w = lambda v: (v + 1) % 7
    a = [int(T[(w(v), v, v)]) for v in range(7)]
    b = [int(T[(v, w(v), v)]) for v in range(7)]
    c = [int(T[(v, v, w(v))]) for v in range(7)]
    ap = [int(T[(v, w(v), w(v))]) for v in range(7)]
    bp = [int(T[(w(v), v, w(v))]) for v in range(7)]
    cp = [int(T[(w(v), w(v), v)]) for v in range(7)]
    return a, b, c, ap, bp, cp

def run_symmetric_exhaustive(p):
    """Symmetric tensors: a=b=c=A, ap=bp=cp=B; enumerate F_p^14."""
    dist = {}
    examples = {}
    if p > 3:
        return None
    rng = range(p)
    total = 0
    for A in itertools.product(rng, repeat=7):
        for B in itertools.product(rng, repeat=7):
            rt = rank_tuple_mod(list(A), list(A), list(A), list(B), list(B), list(B), p)
            total += 1
            dist[rt] = dist.get(rt, 0) + 1
            if rt not in examples:
                examples[rt] = (A, B)
    return {"p": p, "total": total,
            "distribution": {"-".join(map(str, k)): v for k, v in sorted(dist.items())},
            "examples": {"-".join(map(str, k)): {"A": list(v[0]), "B": list(v[1])}
                         for k, v in examples.items()}}

def run_rotation_exhaustive(p):
    """Rotation-invariant tensors: all six arrays constant; enumerate F_p^6."""
    dist = {}
    examples = {}
    total = 0
    for vals in itertools.product(range(p), repeat=6):
        a = [vals[0]] * 7; b = [vals[1]] * 7; c = [vals[2]] * 7
        ap = [vals[3]] * 7; bp = [vals[4]] * 7; cp = [vals[5]] * 7
        rt = rank_tuple_mod(a, b, c, ap, bp, cp, p)
        total += 1
        dist[rt] = dist.get(rt, 0) + 1
        if rt not in examples:
            examples[rt] = vals
    return {"p": p, "total": total,
            "distribution": {"-".join(map(str, k)): v for k, v in sorted(dist.items())},
            "examples": {"-".join(map(str, k)): list(v) for k, v in examples.items()}}

def run_random(p, count, seed=0):
    rng = random.Random(seed)
    dist = {}
    examples = {}
    for _ in range(count):
        arr = [[rng.randrange(p) for _ in range(7)] for _ in range(6)]
        rt = rank_tuple_mod(arr[0], arr[1], arr[2], arr[3], arr[4], arr[5], p)
        dist[rt] = dist.get(rt, 0) + 1
        if rt not in examples:
            examples[rt] = arr
    return {"p": p, "count": count,
            "distribution": {"-".join(map(str, k)): v for k, v in sorted(dist.items())},
            "examples": {"-".join(map(str, k)): v for k, v in examples.items()}}

def main():
    out = {}
    t0 = time.time()
    out["symmetric_F2"] = run_symmetric_exhaustive(2)
    print("symmetric F2 done", round(time.time() - t0, 2), flush=True)
    # random symmetric over F3,F5 (exhaustive F3^14 is 4.78M, done separately/optimised later)
    for p in [3, 5, 7]:
        rng = random.Random(100 + p)
        dist = {}
        examples = {}
        for _ in range(1500):
            A = [rng.randrange(p) for _ in range(7)]
            B = [rng.randrange(p) for _ in range(7)]
            rt = rank_tuple_mod(A, A, A, B, B, B, p)
            dist[rt] = dist.get(rt, 0) + 1
            examples.setdefault(rt, (A, B))
        out[f"random_symmetric_F{p}"] = {
            "p": p, "count": 1500,
            "distribution": {"-".join(map(str, k)): v for k, v in sorted(dist.items())},
            "examples": {"-".join(map(str, k)): {"A": v[0], "B": v[1]} for k, v in examples.items()}}
    for p in [2, 3, 5]:
        out[f"rotation_F{p}"] = run_rotation_exhaustive(p)
        print(f"rotation F{p} done", round(time.time() - t0, 2), flush=True)
    for p in [2, 3, 5, 7]:
        out[f"random_F{p}"] = run_random(p, 2000, seed=42 + p)
        print(f"random F{p} done", round(time.time() - t0, 2), flush=True)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "explore_rank_loci.json"), "w") as f:
        json.dump(out, f, indent=1)
    for k, v in out.items():
        print("===", k)
        print(" ", v["distribution"])

if __name__ == "__main__":
    main()
