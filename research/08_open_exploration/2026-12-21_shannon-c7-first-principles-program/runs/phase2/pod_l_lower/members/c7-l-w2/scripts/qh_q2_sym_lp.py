#!/usr/bin/env python3
r"""Symmetry-reduced Fourier LP for Q_H^2 (strong square).

Aut(Q_H) contains translations Z7^2 and a linear group L of order 6
(matrices preserving S_H).  Aut(Q_H^2) contains (L x L) semidirect S2,
order 72, acting on characters of Z7^4.  The theta and Schrijver theta' LPs
have optimal solutions invariant under this group, so Fourier variables
F(chi) may be taken constant on its 66 character orbits.

Solves:
  max N F(0)  s.t. F(chi)>=0, sum_chi F(chi)=1,
       sum_chi F(chi) cos(2pi <chi,s>/7)=0  for s in S2 (mod +-),
       and (Schrijver) sum_chi F(chi) cos(2pi <chi,x>/7) >= 0 for all x.
"""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qh_fourier_lp import build_S_H

P = 7


def linear_aut_group(S):
    S = set(S)
    mats = []
    for a, b, c, d in itertools.product(range(P), repeat=4):
        if (a * d - b * c) % P == 0:
            continue
        ok = True
        for (x, y) in S:
            if ((a * x + b * y) % P, (c * x + d * y) % P) not in S:
                ok = False; break
        if ok:
            mats.append((a, b, c, d))
    return mats


def inv_mat(g):
    a, b, c, d = g
    det = (a * d - b * c) % P
    inv = pow(det, -1, P)
    return (d * inv % P, (-b) * inv % P, (-c) * inv % P, a * inv % P)


def act_mat(g, v):
    a, b, c, d = g
    return ((a * v[0] + b * v[1]) % P, (c * v[0] + d * v[1]) % P)


def orbits_of(elements, gens):
    """gens: list of functions element->element"""
    seen = set()
    orbits = []
    for e in elements:
        if e in seen:
            continue
        stack = [e]; seen.add(e); orb = []
        while stack:
            u = stack.pop(); orb.append(u)
            for f in gens:
                w = f(u)
                if w not in seen:
                    seen.add(w); stack.append(w)
        orbits.append(orb)
    return orbits


def main():
    S, _ = build_S_H(); S = S - {(0, 0)}
    mats = linear_aut_group(S)
    print("linear aut group size", len(mats), flush=True)
    G2 = [(a, b, c, d) for a in range(7) for b in range(7)
          for c in range(7) for d in range(7)]
    verts = [(a, b, c, d) for a in range(7) for b in range(7)
             for c in range(7) for d in range(7)]
    # vertices action: (g1,g2,swap)
    def make_vertex_gens():
        gens = []
        for g in mats:
            for factor in (0, 1):
                def f(v, g=g, factor=factor):
                    if factor == 0:
                        a = act_mat(g, (v[0], v[1])); return (a[0], a[1], v[2], v[3])
                    else:
                        a = act_mat(g, (v[2], v[3])); return (v[0], v[1], a[0], a[1])
                gens.append(f)
        gens.append(lambda v: (v[2], v[3], v[0], v[1]))
        return gens
    vgens = make_vertex_gens()
    vorbs = orbits_of(verts, vgens)
    print("vertex orbits", len(vorbs), "sizes", sorted(len(o) for o in vorbs)[:10], flush=True)
    # character action: contragredient on each factor + swap
    def make_char_gens():
        gens = []
        for g in mats:
            gi0 = inv_mat(g)
            # contragredient action on characters is chi -> (g^{-1})^T chi
            gi = (gi0[0], gi0[2], gi0[1], gi0[3])
            for factor in (0, 1):
                def f(v, gi=gi, factor=factor):
                    if factor == 0:
                        a = act_mat(gi, (v[0], v[1])); return (a[0], a[1], v[2], v[3])
                    else:
                        a = act_mat(gi, (v[2], v[3])); return (v[0], v[1], a[0], a[1])
                gens.append(f)
        gens.append(lambda v: (v[2], v[3], v[0], v[1]))
        return gens
    corbs = orbits_of(verts, make_char_gens())
    print("char orbits", len(corbs), flush=True)
    # map each char to orbit index and orbit representative data
    char_orbit_idx = {}
    for oi, orb in enumerate(corbs):
        for ch in orb:
            char_orbit_idx[ch] = oi
    corb_sizes = np.array([len(o) for o in corbs], dtype=float)
    # S2
    T = list(S) + [(0, 0)]
    S2 = set()
    for a in T:
        for b in T:
            if a == (0, 0) and b == (0, 0):
                continue
            S2.add((a[0], a[1], b[0], b[1]))
    assert len(S2) == 728
    # reps of S2 mod +-
    reps = []; seen = set()
    for s in S2:
        neg = tuple((-x) % 7 for x in s)
        if s in seen:
            continue
        seen.add(s); seen.add(neg); reps.append(s)
    N = 2401
    # build reduced matrices using orbit representatives
    # Edge row for s: coeff over orbit o = sum_{chi in o} cos(2pi chi.s/7)
    def cos_dot(a, b):
        return np.cos(2 * np.pi * (sum(a[i] * b[i] for i in range(4)) % 7) / 7)
    t0 = time.time()
    edge_rows = np.zeros((len(reps), len(corbs)))
    for ii, s in enumerate(reps):
        for oi, orb in enumerate(corbs):
            edge_rows[ii, oi] = sum(cos_dot(ch, s) for ch in orb)
    print("edge rows", time.time() - t0, flush=True)
    # vertex orbit reps
    vreps = [o[0] for o in vorbs]
    f_rows = np.zeros((len(vorbs), len(corbs)))
    for ii, x in enumerate(vreps):
        for oi, orb in enumerate(corbs):
            f_rows[ii, oi] = sum(cos_dot(ch, x) for ch in orb)
    print("f rows", time.time() - t0, flush=True)
    zero_idx = char_orbit_idx[(0, 0, 0, 0)]
    out = {"num_char_orbits": len(corbs), "num_vertex_orbits": len(vorbs),
           "S2_size": len(S2), "N": N}
    # equality: sum sizes F =1 ; edge rows F=0
    Aeq = np.vstack([corb_sizes[None, :], edge_rows])
    beq = np.zeros(Aeq.shape[0]); beq[0] = 1.0
    c = np.zeros(len(corbs)); c[zero_idx] = -N
    # theta (no f>=0)
    res = linprog(c, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(corbs), method="highs")
    out["theta"] = {"status": int(res.status), "message": str(res.message),
                    "value": -res.fun if res.success else None}
    print("theta", out["theta"], flush=True)
    # theta' adds f(x)>=0 -> -f_rows F <=0  (f(x)=1/N sum ...; N>0)
    A_ub = -f_rows; b_ub = np.zeros(len(vorbs))
    res2 = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=Aeq, b_eq=beq,
                   bounds=[(0, None)] * len(corbs), method="highs")
    out["theta_prime"] = {"status": int(res2.status), "message": str(res2.message),
                          "value": -res2.fun if res2.success else None}
    print("theta_prime", out["theta_prime"], flush=True)
    if res2.success:
        f = (f_rows @ res2.x) / N
        out["min_f"] = float(f.min()); out["max_f"] = float(f.max())
        out["min_F"] = float(res2.x.min())
    out["theta_Q_squared_ref"] = 5.216754752740535 ** 2
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh:
            json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
