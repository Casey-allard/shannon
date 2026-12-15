"""Seat U driver: certified zone-uniform ceiling  theta_w(G_m)  for one zone length m.

usage: u_ceiling.py BASE m L [solvers=admm,clarabel,scs] [outprefix]
  BASE in {Pstar, H6};  levels 0..min(L,m) are solved exactly (after exact theta-preserving
  domination), levels > L are bounded by the tilted-weight Chernoff bound
      theta(G[levels>L]) <= min_{s>=1} theta_w(base with lights*s)^m / s^(L+1)
  (quotient lemma + multiplicativity; see r5_ceiling.md).  Prints certified UB and the rate.
"""
import sys, os, json, math, time
from fractions import Fraction
import numpy as np
import mpmath as mp
from u_patterns import base, build, dominate, name
from u_theta import theta_cvx, theta_admm, theta_admm2, theta_smooth, certify_ub, primal_lb

mp.mp.dps = 40
TARGET_C23 = mp.mpf("3.2588407547461085") ** 5      # 367.549380...


def log(s):
    print(s, flush=True)


def base_graph(B, tilt):
    k = len(B["let"])
    A = B["conf"].copy(); np.fill_diagonal(A, False)
    w = [B["w"][i] * (tilt if i in B["light"] else 1) for i in range(k)]
    return A, w


def base_theta_cert(B, s):
    A, w = base_graph(B, s)
    pv, dv, X, Y = theta_cvx(np.array(w, float), A, "CLARABEL")
    ub, lmax = certify_ub(np.array(w, float), A, Y)
    return ub, pv, Y


def tail_bound(B, m, L):
    if L >= m:
        return mp.mpf(0), None
    best = None
    for s in np.exp(np.linspace(0, math.log(400.0), 60)):
        A, w = base_graph(B, s)
        pv, dv, X, Y = theta_cvx(np.array(w, float), A, "CLARABEL")
        val = m * math.log(dv) - (L + 1) * math.log(s)
        if best is None or val < best[0]:
            best = (val, s)
    s = float(best[1])
    ub, pv, Y = base_theta_cert(B, s)
    tb = mp.mpf(ub) ** m / mp.mpf(s) ** (L + 1)
    return tb, dict(s=s, theta_tilt_ub=ub, theta_tilt_primal=pv, Y=Y.tolist())


def main():
    bn, m, L = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    solvers = (sys.argv[4] if len(sys.argv) > 4 else "admm,clarabel").split(",")
    outp = sys.argv[5] if len(sys.argv) > 5 else f"cert_{bn}_m{m}_L{L}"
    B = base(bn)
    os.environ.setdefault("STOPFILE", "STOP_" + os.path.basename(outp))
    t0 = time.time()
    pats, wts, A, cnt = build(B, m, L)
    keep = dominate(wts, A)
    groups = [[int(i)] for i in keep]
    mlev = [int(x) for x in os.environ.get("MERGE", "").split(",") if x]
    if mlev:
        # clique-merge (Lemma R2): same level, same key => adjacent (tie arrangement), merged vertex
        # adjacent to x iff x adjacent to ALL members; weight = max.  theta can only go UP.
        mkey = os.environ.get("MERGE_KEY", "lam")
        gd, rest = {}, []
        for i in keep:
            l, p = pats[i]
            if l in mlev and l <= m:
                key = (l, tuple(int(v) for v in p[:l]))
                if mkey == "lam_ends":
                    key = key + (int(p[l]), int(p[2 * l]))
                gd.setdefault(key, []).append(int(i))
            else:
                rest.append([int(i)])
        groups = rest + list(gd.values())
        ng = len(groups)
        Ag = np.zeros((ng, ng), bool)
        for a in range(ng):
            Sa = groups[a]
            for b in range(a + 1, ng):
                Ag[a, b] = Ag[b, a] = bool(A[np.ix_(Sa, groups[b])].all())
        wg = [max(wts[i] for i in S) for S in groups]
        k2 = list(range(ng))      # no re-domination after merging (keeps the verifier's check simple)
        groups = [groups[i] for i in k2]
        Ar = Ag[np.ix_(k2, k2)]
        wr = [wg[i] for i in k2]
        log(f"  merged levels {mlev} by {mkey}: {len(keep)} -> {ng} -> {len(groups)} after re-domination")
    else:
        Ar = A[np.ix_(keep, keep)]
        wr = [wts[i] for i in keep]
    wmax = max(wr)
    wn = np.array([float(Fraction(x, wmax)) for x in wr])
    n = len(wr)
    log(f"[{bn} m={m} L={L}] levels={cnt} n={len(wts)} -> {n} after domination ({time.time()-t0:.1f}s)")
    res = {}
    for sv in solvers:
        t1 = time.time()
        if sv == "admm":
            ubest, X, Y = theta_admm(wn, Ar, maxit=200000, tol=2e-10, log=log, every=500,
                                     tmax=float(os.environ.get("ADMM_TMAX", "20000")))
            pv = None
        elif sv == "admm2":
            ubest, X, Y, _st = theta_admm2(wn, Ar, alpha=0.5, tol=float(os.environ.get("ADMM_TOL", "3e-8")), log=log,
                                           every=1000, tmax=float(os.environ.get("ADMM_TMAX", "20000")))
            pv = None
        elif sv == "smooth":
            Y0 = res["admm"]["Y"] if "admm" in res else None
            lm_, X, Y = theta_smooth(wn, Ar, Y0=Y0, log=log)
            pv = None
        else:
            if sv == "clarabel" and n > 140:
                log(f"  skip clarabel (n={n})"); continue
            pv, dv, X, Y = theta_cvx(wn, Ar, sv.upper(), eps=float(os.environ.get("SCS_EPS", "1e-9")))
        ub, lmax = certify_ub(wn, Ar, Y)
        lb = primal_lb(wn, Ar, X)
        res[sv] = dict(ub=ub, lb=lb, lmax=lmax, solver_primal=pv, Y=Y, X=X, t=time.time() - t1)
        log(f"  {sv}: theta_norm in [{lb:.13f}, {ub:.13f}] (lmax {lmax:.13f}) {time.time()-t1:.1f}s")
    bestsv = min(res, key=lambda k: res[k]["ub"])
    ubn = res[bestsv]["ub"]
    lbn = max(r["lb"] for r in res.values())
    tb, tinfo = tail_bound(B, m, L)
    UB = mp.mpf(ubn) * wmax + tb
    LB = mp.mpf(lbn) * wmax
    rate_ub = UB ** (mp.mpf(1) / m)
    rate_lb_low = LB ** (mp.mpf(1) / m)
    rel_tail = tb / UB if UB > 0 else 0
    log(f"RESULT {bn} m={m} L={L}: theta(G_m) <= {mp.nstr(UB, 20)}  tail={mp.nstr(tb, 6)} (rel {mp.nstr(rel_tail, 3)})")
    log(f"RESULT {bn} m={m} L={L}: ceiling rate <= {mp.nstr(rate_ub, 15)} ; theta(G_m[<=L])^(1/m) >= {mp.nstr(rate_lb_low, 15)} ;"
        f" target {mp.nstr(TARGET_C23, 12)} ; {'BELOW' if rate_ub < TARGET_C23 else 'ABOVE'}")
    np.savez_compressed(outp + ".npz", A=Ar, wts=np.array([str(x) for x in wr]),
                        names=np.array([" ; ".join(name(B, pats[i][1], pats[i][0]) for i in S) for S in groups]),
                        Y=res[bestsv]["Y"], X=res[bestsv]["X"])
    summ = dict(base=bn, weights=B["w"], m=m, L=L, merge_levels=mlev, merge_key=os.environ.get("MERGE_KEY", "lam") if mlev else None, levels=cnt, n_all=len(wts), n_reduced=n,
                wmax=str(wmax), solvers={k: dict(ub_norm=v["ub"], lb_norm=v["lb"], solver_primal=v["solver_primal"],
                                                 seconds=v["t"]) for k, v in res.items()},
                best_solver=bestsv, theta_low_ub=mp.nstr(mp.mpf(ubn) * wmax, 25), tail_ub=mp.nstr(tb, 25),
                tail=None if tinfo is None else {k: v for k, v in tinfo.items() if k != "Y"},
                tail_Y=None if tinfo is None else tinfo["Y"],
                theta_ub=mp.nstr(UB, 25), rate_ub=mp.nstr(rate_ub, 18), theta_low_lb=mp.nstr(LB, 25),
                rate_low_lb=mp.nstr(rate_lb_low, 18), target=mp.nstr(TARGET_C23, 18),
                below_target=bool(rate_ub < TARGET_C23))
    with open(outp + ".json", "w") as fh:
        json.dump(summ, fh, indent=1)


if __name__ == "__main__":
    main()
