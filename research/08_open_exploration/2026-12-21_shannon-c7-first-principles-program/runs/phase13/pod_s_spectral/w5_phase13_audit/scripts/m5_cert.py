#!/usr/bin/env python3
"""w5 Phase-13 independent certification of m=5 independent-line quotients Q_H."""
from __future__ import annotations
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
P = 7; M = 5
TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
TARGET = TH ** 5 / 7
D5 = {tuple(x % P for x in d) for d in itertools.product((-1, 0, 1), repeat=M)} - {(0,) * M}


def normalize(v):
    v = tuple(x % P for x in v)
    f = next(i for i, x in enumerate(v) if x)
    inv = pow(v[f], 5, P)
    return tuple((x * inv) % P for x in v)


def canon(v):
    best = None
    for c in range(1, P):
        w = tuple((c * x) % P for x in v)
        f = next(i for i, x in enumerate(w) if x)
        inv = pow(w[f], 5, P)
        w = tuple((x * inv) % P for x in w)
        if best is None or w < best:
            best = w
    return best


def main():
    t0 = time.time()
    out = {"target_theta": TARGET, "theta_C7": TH, "orbits": [], "graphs": {}}
    lines = sorted({normalize(v) for v in itertools.product(range(P), repeat=M) if any(v)})
    admissible = [h for h in lines if all(tuple((c * x) % P for x in h) not in D5 for c in range(1, P))]
    out["lines"] = {"projective_lines": len(lines), "bad": len(lines) - len(admissible),
                    "admissible": len(admissible), "D5_size": len(D5)}
    # generators: adjacent swaps + sign flips
    gens = []
    for i in range(M - 1):
        p = list(range(M)); p[i], p[i + 1] = p[i + 1], p[i]
        gens.append((p, [1] * M))
    for i in range(M):
        s = [1] * M; s[i] = -1
        gens.append((list(range(M)), s))

    def act(v, g):
        p, s = g
        return tuple((s[i] * v[p[i]]) % P for i in range(M))

    rem = set(admissible); orbs = []
    while rem:
        h = min(rem); seen = {h}; stack = [h]
        while stack:
            v = stack.pop()
            for g in gens:
                w = canon(act(v, g))
                if w in rem and w not in seen:
                    seen.add(w); stack.append(w)
        orbs.append((h, seen)); rem -= seen
    orbs.sort(key=lambda x: x[0])
    out["orbits"] = [{"rep": list(h), "size": len(o)} for h, o in orbs]
    print("lines", len(lines), "admissible", len(admissible), "orbits", len(orbs),
          [len(o) for _, o in orbs], "enum sec", round(time.time() - t0, 1), flush=True)

    def build(h):
        def crep(x):
            x = tuple(y % P for y in x)
            return min(tuple((x[j] + c * h[j]) % P for j in range(M)) for c in range(P))
        reps = sorted({crep(x) for x in itertools.product(range(P), repeat=M)})
        idx = {r: i for i, r in enumerate(reps)}
        S = sorted({crep(x) for x in D5})
        Sset = set(S); N = len(reps)
        zero = crep((0,) * M)
        # BFS connectivity, no loop
        seen = {zero}; stack = [zero]
        while stack:
            u = stack.pop()
            for s in S:
                v = crep(tuple((u[j] + s[j]) % P for j in range(M)))
                if v not in seen:
                    seen.add(v); stack.append(v)
        chars = [k for k in itertools.product(range(P), repeat=M)
                 if sum(k[j] * h[j] for j in range(M)) % P == 0]
        eigs = []
        for k in chars:
            val = sum(np.exp(2j * math.pi * (sum(k[j] * s[j] for j in range(M)) % P) / P) for s in S)
            eigs.append(val.real)
        eigs = np.array(sorted(eigs))
        # Delsarte LP over chars
        Sreps = []; se = set()
        for s in S:
            neg = tuple((-x) % P for x in s)
            if s in se:
                continue
            se.add(s); se.add(neg); Sreps.append(s)
        rows = []; dots = []
        # precompute dot mod7 between chars and Sreps
        for s in Sreps:
            row = [math.cos(2 * math.pi * ((sum(k[j] * s[j] for j in range(M)) % P) / P)) for k in chars]
            rows.append(row)
        Aeq = np.vstack([np.ones((1, len(chars))), np.array(rows)])
        beq = np.zeros(Aeq.shape[0]); beq[0] = 1.0
        cobj = np.zeros(len(chars)); cobj[0] = -N
        res = linprog(cobj, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * len(chars), method="highs")
        return {"rep": list(h), "N": N, "degree": len(S), "edges": N * len(S) // 2,
                "S_no_zero": (0,) * M not in Sset, "connected": len(seen) == N,
                "n_chars": len(chars), "S_reps_pm": len(Sreps),
                "spectrum_imag_max": float(max(abs(np.imag(sum(np.exp(2j * math.pi * (sum(k[j] * s[j] for j in range(M)) % P) / P) for s in S))) for k in chars)),
                "spectrum_trace_residual": float(abs(eigs.sum() - N * (1 if False else 0))),
                "spectrum_sum_sq_minus_Ndeg": float(np.sum(eigs * eigs) - N * len(S)),
                "eigen_min": float(eigs.min()), "eigen_max": float(eigs.max()),
                "inertia": {"n_plus": int(np.sum(eigs > 1e-7)), "n_minus": int(np.sum(eigs < -1e-7)),
                            "n_zero": int(np.sum(np.abs(eigs) <= 1e-7))},
                "theta_delsarte_lp": None if not res.success else float(-res.fun),
                "theta_status": str(res.message),
                "theta_minus_target": None if not res.success else float(-res.fun) - TARGET}

    for ii, (h, orb) in enumerate(orbs):
        rec = build(h); rec["orbit_size"] = len(orb)
        out["graphs"][str(list(h))] = rec
        print("rep", list(h), "size", len(orb), "deg", rec["degree"], "conn", rec["connected"],
              "theta", rec["theta_delsarte_lp"], "diff", rec["theta_minus_target"],
              "sec", round(time.time() - t0, 1), flush=True)
    out["pass"] = bool(len(lines) == 2801 and len(admissible) == 2680 and len(orbs) == 14)
    with open(os.path.join(OUT_ROOT, "m5_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("PASS" if out["pass"] else "FAIL", "total sec", round(time.time() - t0, 1), flush=True)
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
