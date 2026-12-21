"""P3-star fitting 3-tensors on C7: support, named tensors, circulant families,
exact flattening ranks over Q and F_p, entropy diagnostics, random sampling.
"""
import sys, os, json, itertools, time, random
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib_exact as L
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
N = 7

def adj_closed(a, b):
    return a == b or (a - b) % N in (1, N - 1)

def p3_allowed():
    """P3-star support with centre = mode 1: u1 ~ u2 and u1 ~ u3."""
    out = []
    for a in range(N):
        for b in range(N):
            if not adj_closed(a, b):
                continue
            for c in range(N):
                if adj_closed(a, c):
                    out.append((a, b, c))
    return out

P3_SUPPORT = p3_allowed()
# relative offsets (b-a, c-a) in {-1,0,1}^2
OFFSETS = [(da, db) for da in (-1, 0, 1) for db in (-1, 0, 1)]

def p3_from_offsets(vals, diag=1):
    """vals: dict/list 3x3 for offsets; diag fixed at (0,0)."""
    def fn(t):
        a, b, c = t
        return vals[(b - a) % N][(c - a) % N]
    return fn

def p3_tensor_from_fn(fn):
    import numpy as np
    T = np.zeros((N, N, N), dtype=object)
    for t in P3_SUPPORT:
        T[t] = fn(t)
    return T

def p3_tensor_clique_extras(theta):
    """T_clique (all 49 ones) + theta on the 14 extra star triples."""
    def fn(t):
        vs = set(t)
        if len(vs) == 1:
            return 1
        if len(vs) == 2:
            return 1
        # 3 distinct vertices: P3 support iff leaves are both neighbours of centre
        return theta
    return p3_tensor_from_fn(fn)

def p3_tensor_extras_only(lam=1):
    """diagonal 1, 14 extra star triples lam, all clique off-diagonals 0."""
    def fn(t):
        vs = set(t)
        if len(vs) == 1:
            return 1
        if len(vs) == 2:
            return 0
        return lam
    return p3_tensor_from_fn(fn)

def p3_tensor_allones():
    return p3_tensor_from_fn(lambda t: 1)

def cyclic_tensor(coeffs):
    """coeffs: 3x3 array of values for offsets (b-a, c-a) in {-1,0,1}; coeffs[1][1]
    is the diagonal value (should be nonzero)."""
    def fn(t):
        a, b, c = t
        da = (b - a) % N
        dc = (c - a) % N
        # map to -1,0,1
        da = da if da <= 1 else -1
        dc = dc if dc <= 1 else -1
        return coeffs[da + 1][dc + 1]
    return p3_tensor_from_fn(fn)

def flatten_rank_mod(T, S, p):
    M = L.flatten(T, S, 3)
    return L.rank_mod_p(M, p)

def rank_tuple_mod(T, p):
    return tuple(flatten_rank_mod(T, (i,), p) for i in range(3))

def rank_tuple_all(T, primes=L.PRIMES):
    out = {}
    for S in [(0,), (1,), (2,)]:
        M = L.flatten(T, S, 3)
        out[L.cut_name(S, 3)] = L.rank_all_fields(M, primes)
    return out

def p3_validate(T):
    ok_diag = all(T[(v, v, v)] != 0 for v in range(N))
    ok_zero = True
    bad = []
    for t in itertools.product(range(N), repeat=3):
        a, b, c = t
        if not (adj_closed(a, b) and adj_closed(a, c)):
            if T[t] != 0:
                ok_zero = False
                bad.append(t)
    return ok_diag and ok_zero, bad[:5]

def entropy_tuple(T):
    out = {}
    Tf = np.asarray(T, dtype=float)
    for S in [(0,), (1,), (2,)]:
        M = np.array(L.flatten(Tf, S, 3), dtype=float)
        rho = M @ M.T
        tr = np.trace(rho)
        w = np.linalg.eigvalsh((rho + rho.T) / (2 * tr))
        w = np.maximum(w, 0.0)
        w = w[w > 1e-14]
        w = w / w.sum()
        out[L.cut_name(S, 3)] = float(-np.sum(w * np.log2(w)))
    return out

# fast cyclic rank over F_p using precomputed flattening structure
def cyclic_rank_tuple(c, p):
    # build tensor (small) for clarity; acceptable for exhaustive p<=3
    T = cyclic_tensor(c)
    return rank_tuple_mod(T, p)

def main():
    t0 = time.time()
    out = {}
    # named tensors
    named = {
        "P3_allones": p3_tensor_allones(),
        "P3_extras_only": p3_tensor_extras_only(1),
        "T_clique_extras0": p3_tensor_clique_extras(0),
        "T_clique_extras1": p3_tensor_clique_extras(1),
        "T_clique_extras-1": p3_tensor_clique_extras(-1),
        "T_edge_sum": L.tensor_edge_sum(3),
        "T_cover": L.tensor_clique_cover(3, singleton=6),
        "diag": L.tensor_diag(3),
    }
    for name, T in named.items():
        ok, bad = p3_validate(T)
        rs = rank_tuple_all(T)
        ent = entropy_tuple(T)
        out[name] = {"fit": ok, "bad": bad, "flattening": rs, "entropy": ent}
        print("===", name, "fit", ok)
        for k, v in rs.items():
            print("  ", k, v)
        print("   entropy", {k: round(v, 6) for k, v in ent.items()}, flush=True)
    print("named done", round(time.time() - t0, 2), flush=True)

    # cyclic rotation-invariant ansatz: 9 values (f[da][db]), diagonal f[1][1]=1
    # exhaustive for p=2,3 over 8 off-diagonal values
    cyc = {}
    for p in (2, 3):
        dist = {}
        examples = {}
        for bits in itertools.product(range(p), repeat=8):
            c = [[0, 0, 0], [0, 1 % p, 0], [0, 0, 0]]
            it = iter(bits)
            for i in range(3):
                for j in range(3):
                    if i == 1 and j == 1:
                        continue
                    c[i][j] = next(it)
            T = cyclic_tensor(c)
            rt = rank_tuple_mod(T, p)
            dist[rt] = dist.get(rt, 0) + 1
            examples.setdefault(rt, c)
        cyc[f"cyclic_F{p}"] = {
            "p": p, "total": p ** 8,
            "distribution": {"-".join(map(str, k)): v for k, v in sorted(dist.items())},
            "examples": {"-".join(map(str, k)): v for k, v in examples.items()},
        }
        print(f"cyclic F{p} done", round(time.time() - t0, 2), flush=True)
    out["cyclic"] = cyc

    # dihedral (reflection) invariant: c(a,b)=c(-a,-b); 4 offdiag params
    for p in (2, 3, 5, 7):
        dist = {}
        examples = {}
        reps = [(1, 0), (0, 1), (1, 1), (1, -1)]
        for vals in itertools.product(range(p), repeat=4):
            c = [[0, 0, 0], [0, 1 % p, 0], [0, 0, 0]]
            for (a, b), val in zip(reps, vals):
                c[a + 1][b + 1] = val
                c[-a + 1][-b + 1] = val
            T = cyclic_tensor(c)
            rt = rank_tuple_mod(T, p)
            dist[rt] = dist.get(rt, 0) + 1
            examples.setdefault(rt, c)
        out[f"dihedral_F{p}"] = {
            "p": p, "total": p ** 4,
            "distribution": {"-".join(map(str, k)): v for k, v in sorted(dist.items())},
            "examples": {"-".join(map(str, k)): v for k, v in examples.items()},
        }
        print(f"dihedral F{p} done", round(time.time() - t0, 2), flush=True)

    # random full P3-fitting tensors over F_p
    for p in (2, 3, 5, 7):
        rng = random.Random(700 + p)
        dist = {}
        examples = {}
        for _ in range(1500):
            def fn(t, rng=rng, p=p):
                if t[0] == t[1] == t[2]:
                    return 1
                return rng.randrange(p)
            T = p3_tensor_from_fn(fn)
            rt = rank_tuple_mod(T, p)
            dist[rt] = dist.get(rt, 0) + 1
            examples.setdefault(rt, None)
        out[f"random_F{p}"] = {
            "p": p, "count": 1500,
            "distribution": {"-".join(map(str, k)): v for k, v in sorted(dist.items())},
        }
        print(f"random F{p} done", round(time.time() - t0, 2), flush=True)

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "p3_explore.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)

if __name__ == "__main__":
    main()
