#!/usr/bin/env python3
"""
opus-ub-prover: exact F_3 minrk decision for C_7^{box d} via WLOG-I normalization (CNF, mod-3 counters).
F_3 element x encoded by (nz, sg): x = 0 if !nz; +1 if nz & !sg; -1 if nz & sg.
Product term p = u*v: nz_p = nz_u & nz_v, sg_p = sg_u xor sg_v (only meaningful when nz_p).
Sum constraint: sum of terms == rhs (mod 3) via a 3-state counter chain (one-hot states).
WLOG: rows scaled so M_zz = 1 (diag rhs = 1).  Extra-column permutation symmetry broken by first-nonzero order.
Usage: python run_f3_minrk.py d r time_limit_sec
"""
import itertools, subprocess, sys, time, json
from pathlib import Path
OUT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk")


def adj(x, y, n=7):
    return x != y and all(min((a - b) % n, (b - a) % n) <= 1 for a, b in zip(x, y))


def main():
    d, r, tl = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    aud = json.load(open(OUT / "opus_audit_minrk.json"))
    I = [tuple(v) for v in (aud["d2"][0]["I"] if d == 2 else aud["d3"]["I"])]
    V = list(itertools.product(range(7), repeat=d))
    k = len(I)
    Iset = set(I)
    Z = [z for z in V if z not in Iset]
    T = {z: [t for t in range(k) if adj(z, I[t])] + list(range(k, r)) for z in Z}
    nv = [0]
    cls = []

    def new():
        nv[0] += 1
        return nv[0]

    U = {(z, t): (new(), new()) for z in Z for t in T[z]}  # (nz, sg)
    W = {(z, t): (new(), new()) for z in Z for t in T[z]}

    def prod(x, y):
        (nx, sx), (ny, sy) = x, y
        n_ = new(); s_ = new()
        cls.extend([[-n_, nx], [-n_, ny], [n_, -nx, -ny]])
        cls.extend([[-s_, sx, sy], [-s_, -sx, -sy], [s_, -sx, sy], [s_, sx, -sy]])
        return n_, s_

    def sum_mod3(terms, rhs):
        # one-hot counter state (st0, st1, st2), starting in state 0
        st = [new(), new(), new()]
        cls.extend([[st[0]], [-st[1]], [-st[2]]])
        for (n_, s_) in terms:
            ns = [new(), new(), new()]
            cls.append(ns)  # at least one
            for i in range(3):
                for j in range(i + 1, 3):
                    cls.append([-ns[i], -ns[j]])
            for i in range(3):
                # term zero: stay
                cls.append([-st[i], n_, ns[i]])
                # term +1: i -> i+1
                cls.append([-st[i], -n_, s_, ns[(i + 1) % 3]])
                # term -1: i -> i-1
                cls.append([-st[i], -n_, -s_, ns[(i - 1) % 3]])
            st = ns
        cls.append([st[rhs % 3]])

    for z in Z:
        sum_mod3([prod(U[z, t], W[z, t]) for t in T[z]], 1)
    for z1 in Z:
        s1 = set(T[z1])
        for z2 in Z:
            if z1 == z2 or adj(z1, z2):
                continue
            com = [t for t in T[z2] if t in s1]
            if len(com) == 1:
                t = com[0]
                cls.append([-U[z1, t][0], -W[z2, t][0]])
            elif com:
                sum_mod3([prod(U[z1, t], W[z2, t]) for t in com], 0)
    E = list(range(k, r))
    for ei in range(len(E) - 1):
        e, f = E[ei], E[ei + 1]
        prev = None
        for z in Z:
            p = new()
            ue = U[z, e][0]
            if prev is None:
                cls.extend([[-p, ue], [p, -ue]])
            else:
                cls.extend([[-p, prev, ue], [p, -prev], [p, -ue]])
            cls.append([-U[z, f][0], p])
            prev = p
    cnf = OUT / f"f3_minrk_d{d}_r{r}.cnf"
    with cnf.open("w") as fp:
        fp.write(f"p cnf {nv[0]} {len(cls)}\n")
        for c in cls:
            fp.write(" ".join(map(str, c)) + " 0\n")
    log = OUT / f"f3_minrk_d{d}_r{r}.log"
    with log.open("w") as fp:
        fp.write(f"F3 d={d} r={r} k={k} vars={nv[0]} clauses={len(cls)} start={time.ctime()}\n")
        fp.flush()
        t0 = time.time()
        p = subprocess.run(["/usr/bin/cadical", "-q", "-t", str(tl), str(cnf)], capture_output=True, text=True)
        status = [l for l in p.stdout.splitlines() if l.startswith("s ")]
        fp.write(f"result={status} rc={p.returncode} time={time.time()-t0:.1f}s end={time.ctime()}\n")
        if status and status[0][2:] == "SATISFIABLE":
            import numpy as np
            model = set(int(x) for l in p.stdout.splitlines() if l.startswith("v ") for x in l[2:].split())
            val = lambda pr: 0 if pr[0] not in model else (2 if pr[1] in model else 1)
            idx = {x: i for i, x in enumerate(V)}
            Um = np.zeros((len(V), r), dtype=np.int64); Wm = np.zeros((len(V), r), dtype=np.int64)
            for t, x in enumerate(I):
                Um[idx[x], t] = Wm[idx[x], t] = 1
            for z in Z:
                for t in T[z]:
                    Um[idx[z], t] = val(U[z, t]); Wm[idx[z], t] = val(W[z, t])
            M = (Um @ Wm.T) % 3
            bad = sum(1 for i in range(len(V)) for j in range(len(V))
                      if (i == j and M[i, j] == 0) or (i != j and not adj(V[i], V[j]) and M[i, j]))
            fp.write(f"WITNESS fitting violations={bad}\n")
            np.save(OUT / f"f3_minrk_d{d}_r{r}_witness.npy", np.stack([Um, Wm]))
    print(open(log).read())


if __name__ == "__main__":
    main()
