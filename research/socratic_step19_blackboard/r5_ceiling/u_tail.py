"""Level-graded quotient tail (Seat U, Proposition U3').

For a zone split into blocks a_1 + ... + a_k = m, iterating Theorem U2's quotient (Lemma Q into
G_{a_1} ⊠ ... ⊠ G_{a_k}; a level-l pattern splits into pieces whose levels add up to l) and subadditivity
over the vertex partition by level vectors gives
    theta(G_m[levels > L])  <=  sum_{l_1+...+l_k > L}  prod_i t_{a_i}(l_i),
    t_a(l) := theta_w(G_a[level l])   (exact small SDPs, certified).
usage: u_tail.py BASE a_max            -> writes tail_<BASE>.json with certified t_a(l), a = 1..a_max
       u_tail.py BASE eval m L          -> best block split and the tail value
"""
import sys, json, math, itertools, warnings
from fractions import Fraction
import numpy as np
import mpmath as mp
from u_patterns import base, build, dominate
from u_theta import theta_cvx, theta_admm2, certify_ub

mp.mp.dps = 50
warnings.simplefilter("ignore")


def level_thetas(bn, a):
    B = base(bn)
    pats, wts, A, cnt = build(B, a, a)
    out = {}
    for l in range(a + 1):
        idx = [i for i, (ll, p) in enumerate(pats) if ll == l]
        Al = A[np.ix_(idx, idx)]; wl = [wts[i] for i in idx]
        keep = dominate(wl, Al); Ar = Al[np.ix_(keep, keep)]; wr = [wl[i] for i in keep]
        wm = max(wr); wn = np.array([float(Fraction(x, wm)) for x in wr])
        if len(wn) <= 110:
            _, _, X, Y = theta_cvx(wn, Ar)
        else:
            _, X, Y, _ = theta_admm2(wn, Ar, tol=1e-7, tmax=2400)
        ub, lmax = certify_ub(wn, Ar, Y)
        out[l] = dict(n=len(wn), ub=mp.nstr(mp.mpf(ub) * wm, 30), wmax=str(wm))
        print(f"{bn} a={a} level {l}: n={len(wn)} theta <= {mp.nstr(mp.mpf(ub) * wm, 15)}", flush=True)
    return out


def tail(T, blocks, L):
    poly = [mp.mpf(1)]
    for a in blocks:
        t = [mp.mpf(T[str(a)][str(l)]["ub"]) for l in range(a + 1)]
        new = [mp.mpf(0)] * (len(poly) + a)
        for i, c in enumerate(poly):
            for l, tl in enumerate(t):
                new[i + l] += c * tl
        poly = new
    return sum(poly[L + 1:]), sum(poly)


def best_split(T, m, L):
    sizes = sorted(int(k) for k in T)
    best = None
    def rec(rem, cur):
        nonlocal best
        if rem == 0:
            tl, tot = tail(T, cur, L)
            if best is None or tl < best[0]:
                best = (tl, list(cur), tot)
            return
        for a in sizes:
            if a <= rem and (not cur or a <= cur[-1]):
                rec(rem - a, cur + [a])
    rec(m, [])
    return best


if __name__ == "__main__":
    bn = sys.argv[1]
    if sys.argv[2] == "eval":
        T = json.load(open(f"tail_{bn}.json"))
        m, L = int(sys.argv[3]), int(sys.argv[4])
        tl, bl, tot = best_split(T, m, L)
        print(f"{bn} m={m} L={L}: tail <= {mp.nstr(tl, 12)} with blocks {bl} (block product of all levels {mp.nstr(tot, 12)})")
    else:
        amax = int(sys.argv[2])
        T = {}
        for a in range(1, amax + 1):
            T[str(a)] = {str(l): v for l, v in level_thetas(bn, a).items()}
            json.dump(T, open(f"tail_{bn}.json", "w"), indent=1)
