#!/usr/bin/env python3
r"""Fourier/LP bounds for Q_H and its strong powers.

Q_H = Cayley graph on Z7^2 with connection set S_H = pi({-1,0,1}^3) \ {0},
pi: F7^3 -> F7^2 with kernel H=< (1,2,3) >.

For a Cayley graph on G=Z7^d, translation-invariant feasible SDP matrices are
circulant X_{g,h}=f(g-h) with Fourier transform F(chi)>=0.  Theta and
Schrijver theta' become LP over F(chi):

  max |G| F(0)
  s.t. F(chi)>=0, sum_chi F(chi)=1,
       sum_chi F(chi) cos(2pi <chi,s>/7)=0 for s in S (mod +-),
  (Schrijver adds)  f(x)=(1/|G|)sum_chi F(chi)cos(2pi <chi,x>/7) >= 0 for all x.
"""
import argparse, itertools, json, math, os, time
import numpy as np
from scipy.optimize import linprog


def build_S_H(a=(1, 2, 3)):
    P = 7
    orth = [v for v in itertools.product(range(P), repeat=3)
            if (v[0] * a[0] + v[1] * a[1] + v[2] * a[2]) % P == 0 and any(v)]
    b1 = orth[0]
    b2 = next(v for v in orth
              if any((v[i] * b1[j] - v[j] * b1[i]) % P
                     for i in range(3) for j in range(3)))
    S = set()
    for b in itertools.product(range(-1, 2), repeat=3):
        S.add(((b1[0] * b[0] + b1[1] * b[1] + b1[2] * b[2]) % P,
               (b2[0] * b[0] + b2[1] * b[1] + b2[2] * b[2]) % P))
    return S, (b1, b2)


def vectors(d, P=7):
    return list(itertools.product(range(P), repeat=d))


def solve_cayley(d, S, schrijver=False, complement=False, verbose=True):
    P = 7
    N = P ** d
    verts = vectors(d, P)
    idx = {v: i for i, v in enumerate(verts)}
    # connection set
    T = set(S)
    if complement:
        T = set(verts) - {(0,) * d} - T
    reps = []
    seen = set()
    for s in T:
        neg = tuple((-x) % P for x in s)
        if s in seen:
            continue
        seen.add(s); seen.add(neg); reps.append(s)
    if verbose:
        print(f"d={d} N={N} |S|={len(T)} reps={len(reps)} schrijver={schrijver} comp={complement}", flush=True)
    # character table C[chi,x] = cos(2pi chi.x/7) = C[x,chi]
    t0 = time.time()
    C = np.empty((N, N), dtype=np.float64)
    # compute in chunks to save memory/time
    for i, chi in enumerate(verts):
        # dot with all x: vectorize over list
        dots = np.array([(sum(chi[k] * x[k] for k in range(d))) % P for x in verts], dtype=np.int16)
        C[i] = np.cos(2.0 * np.pi * dots / P)
    if verbose:
        print(f"  C built {time.time()-t0:.1f}s", flush=True)
    # equality rows: s=0 gives all ones; plus reps
    rows = [np.ones(N)]
    for s in reps:
        # sum_chi F(chi) cos(2pi chi.s/7) = row corresponding to character s? C[chi_index=s] has entries x->cos(s.x)
        rows.append(C[idx[s]])
    Aeq = np.array(rows)
    beq = np.zeros(Aeq.shape[0]); beq[0] = 1.0
    # objective: maximize N F(0) -> minimize -N F0
    c = np.zeros(N); c[0] = -N
    A_ub = None; b_ub = None
    if schrijver:
        # f(x)=1/N sum_chi F(chi) C[chi,x] = (C^T F)/N = (C F)/N (C symmetric)
        # need f>=0 -> -C F <=0
        A_ub = -C; b_ub = np.zeros(N)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * N, method="highs",
                  options={"presolve": True})
    val = -res.fun if res.success else None
    out = {"d": d, "N": N, "degree": len(T), "schrijver": schrijver,
           "complement": complement, "status": int(res.status),
           "message": str(res.message), "value": val,
           "seconds": time.time() - t0}
    if res.x is not None:
        f = (C @ res.x) / N
        out["min_f"] = float(f.min())
        out["min_F"] = float(res.x.min())
        out["max_f"] = float(f.max())
    if verbose:
        print("  ", {k: out[k] for k in out if k not in ("message",)}, flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="all",
                    choices=["Q1theta", "Q1theta_prime", "Q1complement", "Q2theta", "Q2theta_prime", "all"])
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    S, forms = build_S_H()
    S = S - {(0, 0)}
    results = {"forms_orthogonal_to_H": [list(map(int, x)) for x in forms],
               "S_size": len(S),
               "theta_reference": 5.216754752740535}
    if args.case in ("Q1theta", "all"):
        results["Q1_theta"] = solve_cayley(2, S, schrijver=False)
    if args.case in ("Q1theta_prime", "all"):
        results["Q1_theta_prime"] = solve_cayley(2, S, schrijver=True)
    if args.case in ("Q1complement", "all"):
        results["Q1_complement_theta"] = solve_cayley(2, S, schrijver=False, complement=True)
    if args.case in ("Q2theta", "Q2theta_prime", "all"):
        T = list(S) + [(0, 0)]
        S2 = set()
        for a in T:
            for b in T:
                if a == (0, 0) and b == (0, 0):
                    continue
                S2.add((a[0], a[1], b[0], b[1]))
        # S2 should be symmetric: check
        assert all(((-s[0]) % 7, (-s[1]) % 7, (-s[2]) % 7, (-s[3]) % 7) in S2 for s in S2)
        results["Q2_S_size"] = len(S2)
        if args.case in ("Q2theta", "all"):
            results["Q2_theta"] = solve_cayley(4, S2, schrijver=False)
        if args.case in ("Q2theta_prime", "all"):
            results["Q2_theta_prime"] = solve_cayley(4, S2, schrijver=True)
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(results, fh, indent=1)
    print(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
