"""Seat U item 2: P_K = C5[K,1,1,1,K] in the Poisson limit (zone length T*K, K -> infinity).

Pattern graph G(T): all self-feasible patterns (all-interleavings relation = finite-m relation once
m >= l1 + l2), weight T^l / l!.  Certified
    theta(G(T)) <= theta(G(T)[levels <= L])  +  min_{s>=1} exp(c s T) / s^(L+1),   c = 4 - 2*sqrt(2)
(the second term is the K -> infinity limit of the tilted Chernoff/quotient bound
 theta(C5[K,s,s,s,K])^(TK) / (K^(TK) s^(L+1)), using theta(C5[K,s,s,s,K]) - K -> s*(4-2 sqrt 2)).
Optionally levels in MERGE are clique-merged by label word (Lemma R2; can only raise theta).
usage: u_poisson.py T L [outprefix]      (env MERGE=5,6 ; ADMM_TMAX)
Prints c_U(T) = (1/T) log theta(G(T)) (upper bound) and the corner value of theta, 4 - 2 sqrt 2.
"""
import sys, os, math, json, time
from fractions import Fraction
import numpy as np
import mpmath as mp
from u_patterns import base, build, dominate, name
from u_theta import theta_admm2, certify_ub

mp.mp.dps = 40


def log(s):
    print(s, flush=True)


def main():
    T = Fraction(sys.argv[1]); L = int(sys.argv[2])
    outp = sys.argv[3] if len(sys.argv) > 3 else f"cert_PK_T{float(T)}_L{L}"
    B = base("Pstar", weights=[2, 1, 1, 1, 2])      # only the adjacency is used
    os.environ.setdefault("STOPFILE", "STOP_" + os.path.basename(outp))
    mrel = 2 * L + 2                                  # every arrangement realisable
    t0 = time.time()
    pats, _w, A, cnt = build(B, mrel, L)
    wts = [T ** l / math.factorial(l) for l, p in pats]
    keep = dominate(wts, A)
    groups = [[int(i)] for i in keep]
    mlev = [int(x) for x in os.environ.get("MERGE", "").split(",") if x]
    if mlev:
        gd, rest = {}, []
        for i in keep:
            l, p = pats[i]
            if l in mlev:
                gd.setdefault((l, tuple(int(v) for v in p[:l])), []).append(int(i))
            else:
                rest.append([int(i)])
        groups = rest + list(gd.values())
        ng = len(groups)
        Ag = np.zeros((ng, ng), bool)
        for a in range(ng):
            for b in range(a + 1, ng):
                Ag[a, b] = Ag[b, a] = bool(A[np.ix_(groups[a], groups[b])].all())
        wg = [max(wts[i] for i in S) for S in groups]
        k2 = list(range(ng))      # no re-domination after merging (keeps the verifier's check simple)
        groups = [groups[i] for i in k2]; Ar = Ag[np.ix_(k2, k2)]; wr = [wg[i] for i in k2]
    else:
        Ar = A[np.ix_(keep, keep)]; wr = [wts[i] for i in keep]
    n = len(wr)
    wn = np.array([float(x) for x in wr])          # max weight is level 0 = 1
    log(f"[PK Poisson T={T} L={L} merge={mlev}] levels={cnt} n={len(pats)} -> {n} ({time.time()-t0:.1f}s)")
    ub_est, X, Y, st = theta_admm2(wn, Ar, alpha=0.5, tol=float(os.environ.get("ADMM_TOL", "3e-8")), log=log,
                                   every=1000, tmax=float(os.environ.get("ADMM_TMAX", "20000")))
    ub, lmax = certify_ub(wn, Ar, Y)
    Xs = np.where(Ar, 0.0, X); Xs = (Xs + Xs.T) / 2
    sh = max(0.0, -float(np.linalg.eigvalsh(Xs)[0])) * (1 + 1e-9)
    r = np.sqrt(wn)
    lb = (np.sum(np.outer(r, r) * Xs) + sh * np.sum(wn)) / (np.trace(Xs) + n * sh)
    c = 4 - 2 * mp.sqrt(2)
    Tm = mp.mpf(T.numerator) / T.denominator
    s = max(mp.mpf(1), (L + 1) / (c * Tm))
    tail = mp.e ** (c * s * Tm) / s ** (L + 1)
    UB = mp.mpf(ub) + tail
    cU = mp.log(UB) / Tm
    cL = mp.log(mp.mpf(lb)) / Tm
    log(f"RESULT PK T={T} L={L}: theta(G(T)[<=L]) in [{lb:.12f}, {ub:.12f}], tail <= {mp.nstr(tail, 6)}")
    log(f"RESULT PK T={T} L={L}: c_U(T) = (1/T) log theta(G(T)) <= {mp.nstr(cU, 12)} ;"
        f" levels<=L alone >= {mp.nstr(cL, 12)} ; corner theta 4-2sqrt2 = {mp.nstr(c, 12)}")
    np.savez_compressed(outp + ".npz", A=Ar, wts=np.array([str(x) for x in wr]), Y=Y, X=X,
                        names=np.array([" ; ".join(name(B, pats[i][1], pats[i][0]) for i in S) for S in groups]))
    with open(outp + ".json", "w") as fh:
        json.dump(dict(T=str(T), L=L, merge=mlev, n=n, levels=cnt, theta_low_ub=ub, theta_low_lb=lb,
                       tail=mp.nstr(tail, 20), tail_s=mp.nstr(s, 20), cU=mp.nstr(cU, 20), c_low_lb=mp.nstr(cL, 20),
                       corner_theta=mp.nstr(c, 20)), fh, indent=1)


if __name__ == "__main__":
    main()
