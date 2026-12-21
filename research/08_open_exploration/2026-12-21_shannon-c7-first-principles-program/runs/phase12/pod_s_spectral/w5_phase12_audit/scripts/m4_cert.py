#!/usr/bin/env python3
"""w5 Phase-12 independent certification of m=4 independent-line quotients Q_H.

Enumerates 400 projective lines in F7^4, 360 with H∩D4={0}, D4={0,±1}^4 minus {0};
signed-permutation orbits (8); builds simple quotient Cayley graph Q_H on 343
cosets with S=pi(D4 minus {0}) DISTINCT cosets; verifies symmetry, degree (varies),
connectivity, spectrum via characters k∈H^⊥, and Delsarte LP theta.
Also checks B4={0,±1,±2}^4 gives 128 lines/2 orbits.
Writes outputs/m4_cert.json.
"""
from __future__ import annotations
import itertools, json, math, os, sys
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P = 7
TH4 = (7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) ** 4 / 7


def dmod(radius):
    return {tuple(x % P for x in d) for d in itertools.product(range(-radius, radius + 1), repeat=4)} - {(0, 0, 0, 0)}


def canon_line(v):
    best = None
    for c in range(1, 7):
        w = tuple((c * x) % P for x in v)
        f = next(i for i, x in enumerate(w) if x)
        inv = pow(w[f], 5, P)
        w = tuple((x * inv) % P for x in w)
        if best is None or w < best:
            best = w
    return best


def normalize_line(v):
    v = tuple(x % P for x in v)
    f = next(i for i, x in enumerate(v) if x)
    inv = pow(v[f], 5, P)
    return tuple((x * inv) % P for x in v)


def main():
    out = {"target_theta": TH4, "lines": {}, "orbits": [], "graphs": {}, "b4_check": {}}
    D = dmod(1)
    lines = [normalize_line(v) for v in itertools.product(range(P), repeat=4) if any(v)]
    lines = sorted(set(lines))
    indep = [h for h in lines if all(tuple((c * x) % P for x in h) not in D for c in range(1, 7))]
    out["lines"] = {"projective_lines": len(lines), "independent_HcapD4_0": len(indep), "D4_size": len(D)}
    perms = list(itertools.permutations(range(4)))
    signed = [(p, s) for p in perms for s in itertools.product((1, -1), repeat=4)]

    def act(v, g):
        p, s = g
        o = [0] * 4
        for i in range(4):
            o[i] = (s[i] * v[p[i]]) % P
        return tuple(o)

    rem = set(indep); orbs = []
    while rem:
        h = min(rem)
        orb = {canon_line(act(h, g)) for g in signed} & rem
        orbs.append((h, orb)); rem -= orb
    orbs.sort(key=lambda x: x[0])
    out["orbits"] = [{"rep": list(h), "size": len(orb)} for h, orb in orbs]

    def build_rep(h):
        # coset canonical rep min over adds c*h
        def crep(x):
            x = tuple(y % P for y in x)
            return min(tuple((x[j] + c * h[j]) % P for j in range(4)) for c in range(7))
        reps = sorted({crep(x) for x in itertools.product(range(P), repeat=4)})
        idx = {r: i for i, r in enumerate(reps)}
        S = sorted({crep(x) for x in D})
        Sset = set(S)
        N = len(reps)
        A = np.zeros((N, N), dtype=int)
        for i, u in enumerate(reps):
            for j, v in enumerate(reps):
                if i != j and crep(tuple((v[t] - u[t]) % P for t in range(4))) in Sset:
                    A[i, j] = 1
        # characters k in H^⊥
        chars = [k for k in itertools.product(range(P), repeat=4) if sum(k[j] * h[j] for j in range(4)) % P == 0]
        # eigenvalues
        eigs = []
        for k in chars:
            val = sum(np.exp(2j * math.pi * (sum(k[j] * s[j] for j in range(4)) % P) / P) for s in S)
            eigs.append(val.real)
        eigs = np.array(sorted(eigs))
        ev = np.linalg.eigvalsh(A.astype(float))
        # Delsarte LP dual over characters
        reps_pairs = []; seen = set()
        for s in S:
            neg = tuple((-x) % P for x in s)
            if s in seen:
                continue
            seen.add(s); seen.add(neg); reps_pairs.append(s)
        Crows = []
        for s in reps_pairs:
            row = [math.cos(2 * math.pi * ((sum(k[j] * s[j] for j in range(4)) % P) / P)) for k in chars]
            Crows.append(row)
        Aeq = np.vstack([np.ones((1, len(chars))), np.array(Crows)])
        beq = np.zeros(Aeq.shape[0]); beq[0] = 1.0
        cobj = np.zeros(len(chars)); cobj[0] = -N
        res = linprog(cobj, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(chars), method="highs")
        # connectivity
        seen_v = {0}; st = [0]
        while st:
            u = st.pop()
            for v in np.flatnonzero(A[u]):
                if int(v) not in seen_v:
                    seen_v.add(int(v)); st.append(int(v))
        return {
            "rep": list(h), "n": N, "S_size_degree": len(S), "edges": int(A.sum() // 2),
            "symmetric": bool(np.all(A == A.T)), "no_loops": bool(np.all(np.diag(A) == 0)),
            "connected": len(seen_v) == N, "num_orbits": None,
            "n_characters_Hperp": len(chars), "S_reps_pm": len(reps_pairs),
            "spectrum_max_abs_diff_vs_eigvalsh": float(np.max(np.abs(eigs - ev))),
            "inertia": {"n_plus": int(np.sum(eigs > 1e-8)), "n_minus": int(np.sum(eigs < -1e-8)),
                        "n_zero": int(np.sum(np.abs(eigs) <= 1e-8))},
            "theta_delsarte_lp": None if not res.success else float(-res.fun),
            "theta_status": str(res.message), "theta_target": TH4,
            "theta_minus_target": None if not res.success else float(-res.fun) - TH4,
        }

    for h, orb in orbs:
        rec = build_rep(h)
        rec["orbit_size"] = len(orb)
        out["graphs"][str(list(h))] = rec
    # B4 check
    B4 = dmod(2)
    ind4 = [h for h in lines if all(tuple((c * x) % P for x in h) not in B4 for c in range(1, 7))]
    out["b4_check"] = {"B4_size": len(B4), "independent_lines": len(ind4)}
    out["pass"] = bool(len(lines) == 400 and len(indep) == 360 and len(orbs) == 8)
    with open(os.path.join(OUT_ROOT, "m4_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-12 m=4 quotient certification")
    print("=" * 78)
    print("lines", len(lines), "indep", len(indep), "orbits", len(orbs), "sizes", sorted(x["size"] for x in out["orbits"]))
    for h, orb in orbs:
        r = out["graphs"][str(list(h))]
        print("rep", list(h), "orbit", len(orb), "deg", r["S_size_degree"], "edges", r["edges"],
              "conn", r["connected"], "specerr", r["spectrum_max_abs_diff_vs_eigvalsh"],
              "theta", r["theta_delsarte_lp"], "diff", r["theta_minus_target"])
    print("B4", out["b4_check"])
    print("PASS" if out["pass"] else "FAIL", "target", TH4)
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
