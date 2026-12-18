#!/usr/bin/env python3
"""
opus-ub-prover: exact F_2 minrk decision for C_7^{box d} via WLOG-I normalization (own encoding).
  d=2: calibration (r=13 must be UNSAT, r=14 SAT, matching exp6a1).
  d=3: direct-hit question minrk_{F_2}(C_7^{box 3}) <= 36  (=> Theta(C_7) <= 36^{1/3} = 3.3019 < vartheta).
       All-fields support pattern only gives >= 35 (opus_audit_minrk.log), so r = 35, 36 need real arithmetic.
Writes DIMACS and runs /usr/bin/cadical (1 thread each) with a wall-clock limit.
Usage: python run_f2_minrk.py d r time_limit_sec
"""
import itertools, subprocess, sys, time, json
from pathlib import Path
OUT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk")


def adj(x, y, n=7):
    return x != y and all(min((a - b) % n, (b - a) % n) <= 1 for a, b in zip(x, y))


def main():
    d, r, tl = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    aud = json.load(open(OUT / "opus_audit_minrk.json"))
    if d == 2:
        I = [tuple(v) for v in aud["d2"][0]["I"]]
    else:
        I = [tuple(v) for v in aud["d3"]["I"]]
    V = list(itertools.product(range(7), repeat=d))
    k = len(I)
    for a, b in itertools.combinations(I, 2):
        assert not adj(a, b)
    Iset = set(I)
    Z = [z for z in V if z not in Iset]
    T = {z: [t for t in range(k) if adj(z, I[t])] + list(range(k, r)) for z in Z}
    nv = [0]
    cls = []

    def new():
        nv[0] += 1
        return nv[0]

    u = {(z, t): new() for z in Z for t in T[z]}
    v = {(z, t): new() for z in Z for t in T[z]}

    def AND(x, y):
        w = new()
        cls.extend([[-w, x], [-w, y], [w, -x, -y]])
        return w

    def XOR(xs, rhs):
        if not xs:
            if rhs:
                cls.append([])
            return
        cur = xs[0]
        for nx in xs[1:]:
            w = new()
            cls.extend([[-w, cur, nx], [-w, -cur, -nx], [w, -cur, nx], [w, cur, -nx]])
            cur = w
        cls.append([cur] if rhs else [-cur])

    for z in Z:
        XOR([AND(u[z, t], v[z, t]) for t in T[z]], 1)
    for z1 in Z:
        s1 = set(T[z1])
        for z2 in Z:
            if z1 == z2 or adj(z1, z2):
                continue
            com = [t for t in T[z2] if t in s1]
            if com:
                XOR([AND(u[z1, t], v[z2, t]) for t in com], 0)
    # light symmetry breaking on extra columns (valid: column permutations of the extra block):
    # order extra columns by the first row (in Z order) where U is nonzero -- implemented as
    # "column e+1 may be nonzero at row i only if column e is nonzero at some row <= i".
    E = list(range(k, r))
    for ei in range(len(E) - 1):
        e, f = E[ei], E[ei + 1]
        pref = []  # pref[i] = OR_{j<=i} u[Z[j], e]
        prev = None
        for z in Z:
            p = new()
            if prev is None:
                cls.extend([[-p, u[z, e]], [p, -u[z, e]]])
            else:
                cls.extend([[-p, prev, u[z, e]], [p, -prev], [p, -u[z, e]]])
            cls.append([-u[z, f], p])
            prev = p
    cnf = OUT / f"f2_minrk_d{d}_r{r}.cnf"
    with cnf.open("w") as fp:
        fp.write(f"p cnf {nv[0]} {len(cls)}\n")
        for c in cls:
            fp.write(" ".join(map(str, c)) + " 0\n")
    log = OUT / f"f2_minrk_d{d}_r{r}.log"
    with log.open("w") as fp:
        fp.write(f"d={d} r={r} k={k} vars={nv[0]} clauses={len(cls)} start={time.ctime()}\n")
        fp.flush()
        t0 = time.time()
        p = subprocess.run(["/usr/bin/cadical", "-q", "-t", str(tl), str(cnf)], capture_output=True, text=True)
        status = [l for l in p.stdout.splitlines() if l.startswith("s ")]
        fp.write(f"result={status} rc={p.returncode} time={time.time()-t0:.1f}s end={time.ctime()}\n")
        if status and "SATISFIABLE" == status[0][2:]:
            model = set(int(x) for l in p.stdout.splitlines() if l.startswith("v ") for x in l[2:].split())
            # rebuild and verify witness over F_2
            import numpy as np
            idx = {x: i for i, x in enumerate(V)}
            U = np.zeros((len(V), r), dtype=np.int64)
            W = np.zeros((len(V), r), dtype=np.int64)
            for t, x in enumerate(I):
                U[idx[x], t] = W[idx[x], t] = 1
            for z in Z:
                for t in T[z]:
                    U[idx[z], t] = 1 if u[z, t] in model else 0
                    W[idx[z], t] = 1 if v[z, t] in model else 0
            M = (U @ W.T) % 2
            bad = sum(1 for i in range(len(V)) for j in range(len(V))
                      if (i == j and M[i, j] == 0) or (i != j and not adj(V[i], V[j]) and M[i, j]))
            fp.write(f"WITNESS fitting violations={bad}\n")
            np.save(OUT / f"f2_minrk_d{d}_r{r}_witness.npy", np.stack([U, W]))
    print(open(log).read())


if __name__ == "__main__":
    main()
