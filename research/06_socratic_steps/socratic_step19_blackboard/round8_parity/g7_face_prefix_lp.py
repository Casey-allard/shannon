"""Seat gamma, check 7: the 'face prefix' polytope F_n.
F_n = B_n-invariant translation-invariant level-1 optimal pair functions of C7^n whose spectrum is supported on
      {0} u Z*_n (>=2 nonzero coords, one of them +-3)  [support forced on an exact Las2 ghost by Lemma gamma-4]
      and with X(D) >= 0 on non-edges [forced at level 2: y2 = E[(x_u x_v)^2] >= 0].
Variables: rho(class of k) >= 0 for k-classes in Z*_n; rho(0) = theta^n/7^n. Constraints: X(D) = 0 on edge classes.
For every non-edge class D we compute min and max over F_n of  r(D) = X(D) / (flat ghost value p (1 - eta_n(D))).
Compared with: real codes and the Las2 optimum (g2_y2_vs_flat.json; their own y1). HiGHS via scipy; numpy."""
import itertools, json, pathlib, sys, numpy as np
from scipy.optimize import linprog
c1 = np.cos(np.pi / 7); th = 7 * c1 / (1 + c1); r1 = th / 7
eta1 = {0: 1.0, 1: 1.0, 2: 1 - (c1 + np.cos(2 * np.pi / 7)) / c1, 3: 1 - (c1 - np.cos(3 * np.pi / 7)) / c1}
cosv = np.cos(2 * np.pi * np.arange(7) / 7)
def orbit_sum(kt, Dt):
    """sum over the B_n-orbit of frequency type kt of cos(2 pi k.D/7), for D any representative of type Dt."""
    n = len(kt); tot = 0.0; seen = set()
    for perm in set(itertools.permutations(kt)):
        # signs: sum over sign choices of prod cos-type terms = prod over coords of (sum over signs of e^{i k d}) real part
        val = 1.0
        for k, d in zip(perm, Dt):
            val *= (1.0 if k == 0 else 2.0) * cosv[(k * d) % 7]
        tot += val
    return tot
dat = json.loads(pathlib.Path("g2_y2_vs_flat.json").read_text()) if pathlib.Path("g2_y2_vs_flat.json").exists() else {}
for n in (2, 3, 4):
    types = sorted(set(tuple(sorted(t)) for t in itertools.product(range(4), repeat=n)))
    Zs = [t for t in types if sum(1 for x in t if x) >= 2 and 3 in t]
    edges = [t for t in types if max(t) == 1]
    nonedges = [t for t in types if max(t) >= 2]
    rho0 = th ** n / 7 ** n
    M = {Dt: np.array([orbit_sum(kt, Dt) for kt in Zs]) for Dt in edges + nonedges}
    A_eq = np.array([M[Dt] for Dt in edges]); b_eq = -rho0 * np.ones(len(edges))
    A_ub = -np.array([M[Dt] for Dt in nonedges]); b_ub = rho0 * np.ones(len(nonedges))
    # normalisation sum rho = 1 (trace one): check it is implied
    cnt = np.array([orbit_sum(kt, (0,) * n) for kt in Zs])
    res0 = linprog(np.zeros(len(Zs)), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    print(f"\nn={n}: {len(Zs)} face frequency classes, {len(edges)} edge classes, {len(nonedges)} non-edge classes; F_n feasible: {res0.status == 0}")
    if res0.status != 0: continue
    tr = [linprog(s * cnt, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs").fun * s for s in (1, -1)]
    print(f"   trace sum rho over F_n: rho0 + [{tr[0]:.6f}, {tr[1]:.6f}] = [{rho0+tr[0]:.6f}, {rho0+tr[1]:.6f}]  (must be 1)")
    rows = {tuple(r[0]): r for r in dat.get(str(n), {}).get("rows", [])}
    print("   type D        k_ne   min r    max r    | codes   Las2   (flat = 1)")
    for Dt in sorted(nonedges, key=lambda t: (sum(1 for x in t if x >= 2), t)):
        f = r1 ** n * (1 - np.prod([eta1[x] for x in Dt]))
        lo = linprog(M[Dt], A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        hi = linprog(-M[Dt], A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        lo_v = (rho0 + lo.fun) / f; hi_v = (rho0 - hi.fun) / f
        extra = f"| {rows[Dt][4]:6.3f} {rows[Dt][5]:6.3f}" + ("   OUTSIDE" if not (lo_v - 0.02 <= rows[Dt][5] <= hi_v + 0.02) else "") if Dt in rows else ""
        print(f"   {str(Dt):14s} {sum(1 for x in Dt if x >= 2)}    {max(lo_v,0):7.4f}  {hi_v:7.4f}  {extra}")
