"""Translation-invariant H0 ansatz inside K1 (valid but possibly weaker than full K1).

H0[u,v]=sigma(v-u), sigma symmetric and point-group invariant.  PSD of H0 is
equivalent (Fourier on Z7^n) to nonnegativity of eigenvalues lambda(a)=FFT(sigma)(a);
because sigma is point-group invariant it suffices to check orbit representatives.
The remaining K1 coefficient inequalities are linear in sigma and m, so this
ansatz is a small LP.  It yields a valid certified lower bound (any PSD H0 is a
valid K1 certificate), possibly below full K1.
"""
import itertools, json, sys
from pathlib import Path
import numpy as np
import cvxpy as cp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from k1_lib import orbit_maps, build_k1_constraints, state_tuples, _ADD, build_add, build_neg
OUT = HERE.parent / "outputs"

def solve(n, s=0.6):
    N = 7 ** n
    maps = orbit_maps(n); Kh = maps["Kh"]; orb = maps["orb_pair"]
    perms = maps["perms"]
    # difference orbit map on V (nonzero and zero)
    bestd = np.full(N, N, dtype=np.int64)
    for p in perms: np.minimum(bestd, p, out=bestd)
    dkeys = np.unique(bestd); dmap = {int(k): i for i, k in enumerate(dkeys)}
    d_orb = np.searchsorted(dkeys, bestd)
    Ksig = len(dkeys)
    # representative pair for each unordered-pair orbit
    pair_rep = {}
    orbflat = orb.reshape(-1)
    for idx, k in enumerate(orbflat):
        k = int(k)
        if k not in pair_rep:
            pair_rep[k] = (idx // N, idx % N)
    # map h orbit -> sigma orbit of v-u
    build_add(n); build_neg(n) if n not in __import__("k1_lib")._NEG else None
    add = __import__("k1_lib")._ADD[n]; neg = __import__("k1_lib")._NEG[n]
    h_to_sig = []
    for k in range(Kh):
        u, v = pair_rep[k]
        d = int(add[v, neg[u]])
        h_to_sig.append(int(d_orb[d]))
    # Build K1 constraints A,b in h variables and substitute h_k = sigma[h_to_sig[k]]
    A, b = build_k1_constraints(n, s, maps)
    # dedupe rows
    seen = {}; keep = []
    for i in range(A.shape[0]):
        key = (tuple(np.round(A[i], 12)), round(float(b[i]), 12))
        if key not in seen: seen[key] = i; keep.append(i)
    A = A[keep]; b = b[keep]
    Asig = np.zeros((A.shape[0], Ksig + 1))  # columns: m, sigma_0..sigma_{Ksig-1}
    Asig[:, 0] = A[:, 0]
    for k in range(Kh):
        Asig[:, 1 + h_to_sig[k]] += A[:, 1 + k]
    # Fourier eigenvalues of each sigma orbit basis function f_j(d)=1 if d_orb[d]==j
    ws = state_tuples(n)
    idx = {w: i for i, w in enumerate(ws)}
    # Fourier transform over Z7^n: lambda(a)=sum_d sigma(d) exp(2pi i a.d/7)
    # enumerate a representatives (orbits under point group on characters = same d_orb on a)
    F = np.zeros((Ksig, Ksig))
    for j in range(Ksig):
        arr = np.zeros(N, dtype=complex)
        for d in range(N):
            if int(d_orb[d]) == j: arr[d] = 1.0
        # multidimensional DFT via numpy fftn reshape 7,...,7
        lam = np.real(np.fft.fftn(arr.reshape([7] * n))).reshape(-1)
        # For each a orbit representative (use first a with d_orb[a]=i)
        for i in range(Ksig):
            a = next(x for x in range(N) if int(d_orb[x]) == i)
            F[i, j] = float(lam[a])
    # variables m, sigma; constraints Asig @ x + b >=0; F sigma >=0; sigma diagonal (d=0) >=0? PSD lambda condition covers
    mvar = cp.Variable(); sig = cp.Variable(Ksig); x = cp.hstack([mvar, sig])
    cons = [Asig @ x + b >= 0, F @ sig >= -1e-12]
    pr = cp.Problem(cp.Maximize(mvar), cons)
    val = pr.solve(solver=cp.CLARABEL)
    return {"n": n, "s": s, "N": N, "Ksig": Ksig, "Kh_full": Kh,
            "unique_K1_constraints": int(A.shape[0]), "m_ansatz": float(val),
            "status": pr.status,
            "sigma": [float(v) for v in np.asarray(sig.value).reshape(-1)],
            "min_F_eig": float(np.min(F @ np.asarray(sig.value).reshape(-1)))}

out = {}
for n in [2, 3]:
    r = solve(n, 0.6)
    out[str(n)] = r
    print("n=%d Ksig=%d m_ansatz=%.9f status=%s min_F=%.2e"
          % (n, r["Ksig"], r["m_ansatz"], r["status"], r["min_F_eig"]), flush=True)
(OUT / "06_k1_translation_ansatz.json").write_text(json.dumps(out, indent=2))
print("wrote", OUT / "06_k1_translation_ansatz.json")
