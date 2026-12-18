"""Joint optimisation of the tensor-stable routing bound (r12 §8).
Convex core: minimise ||V||_2 over loop mixtures w (simplex) subject to lambda_min(sym V on 1-perp) >= -B1.
Then evaluate the exact bound (1 - max(b1, b2, b3, ||V||^4))/2 at the optimum (b_k = -lambda_min sym V^{(x)k}).
Clearing the threshold 0.3647 needs beta < 0.2706. Usage: v_r12_joint.py [n_orbits] [B1]"""
import sys, numpy as np, cvxpy as cp
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_gluing_census')
from check_routing import loop_permutations, raw_bags
path = '/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'
orbits = {int(f[0]): [int(w, 16) for w in f[3:]] for line in open(path).read().splitlines() if line and not line.startswith('#') for f in [line.split()]}
NO = int(sys.argv[1]) if len(sys.argv) > 1 else 3; B1 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.2706
A = 10; U = np.linalg.qr(np.hstack([np.ones((A, 1)), np.random.default_rng(0).standard_normal((A, A - 1))]))[0][:, 1:]
def exact(V):
    nrm = np.linalg.norm(V, 2); W = np.kron(V, V); V3 = np.kron(W, V)
    b = [-np.linalg.eigvalsh((M + M.T) / 2).min() for M in (V, W, V3)]
    return (1 - max(*b, nrm ** 4)) / 2, nrm, b
rows = []
for oid in sorted(orbits)[:NO]:
    for axis in range(3):
        bags = raw_bags(orbits[oid], axis)
        for s in range(7):
            P = np.array(sorted(loop_permutations(bags[s:] + bags[:s])))
            M = np.zeros((len(P), A * A)); M[np.arange(len(P))[:, None], np.arange(A) * A + P] = 1   # flattened permutation matrices
            w = cp.Variable(len(P), nonneg=True); t = cp.Variable()
            V = cp.reshape(M.T @ w, (A, A), order='C') - 1.0 / A
            S = U.T @ (V + V.T) / 2 @ U
            cons = [cp.sum(w) == 1, S + B1 * np.eye(A - 1) >> 0, cp.bmat([[t * np.eye(A), V], [V.T, t * np.eye(A)]]) >> 0]
            prob = cp.Problem(cp.Minimize(t), cons)
            try: prob.solve(solver=cp.CLARABEL)
            except Exception: prob.status = 'error'
            if prob.status not in ('optimal', 'optimal_inaccurate'):
                rows.append((oid, axis, s, np.nan, np.nan, np.nan)); continue
            Vv = (M.T @ w.value).reshape(A, A) - 1.0 / A
            g, nrm, b = exact(Vv); rows.append((oid, axis, s, t.value, g, b[1]))
r = np.array(rows, dtype=float); feas = ~np.isnan(r[:, 3])
print(f"B1={B1}: atlases {len(r)}, single-copy constraint feasible on {feas.sum()}")
if feas.any():
    print(f"  min ||V|| achievable: best {np.nanmin(r[:,3]):.4f}, median {np.nanmedian(r[:,3]):.4f}  (provable clearance needs <= 0.5202)")
    print(f"  exact tensor-stable bound at that mixture: max {np.nanmax(r[:,4]):.4f}, median {np.nanmedian(r[:,4]):.4f}, > 0.3647: {(r[feas,4] > 0.3647).sum()}")
    i = int(np.nanargmax(r[:, 4])); print(f"  best atlas {tuple(int(x) for x in r[i,:3])}: ||V|| {r[i,3]:.4f}, pair term b2 {r[i,5]:.4f}")

# ---- stage 2: local descent on the true worst term beta(w) = max(b1, b2, b3, ||V||^4), mirror descent on the simplex.
# Gradient of each term w.r.t. w_l reduces to sum_i G[i, P_l[i]] for a 10x10 matrix G built from the extremal vector:
#   b1: G = -x x^T;  b2 (X=10x10): -(<X[a],(X V^T)[a']> + <X[:,b],(V X)[:,b']>);  b3: three analogous axis contractions;
#   ||V||^4: 4||V||^3 u v^T.
def terms(Vv):
    x1 = np.linalg.eigh((Vv + Vv.T) / 2); W = np.kron(Vv, Vv); x2 = np.linalg.eigh((W + W.T) / 2)
    V3 = np.kron(W, Vv); x3 = np.linalg.eigh((V3 + V3.T) / 2); sv = np.linalg.svd(Vv)
    vals = [-x1[0][0], -x2[0][0], -x3[0][0], sv[1][0] ** 4]
    return vals, (x1[1][:, 0], x2[1][:, 0].reshape(A, A), x3[1][:, 0].reshape(A, A, A), sv[0][:, 0], sv[2][0], sv[1][0])
def grad_G(k, Vv, ext):
    x, X, T, u, v, s = ext
    if k == 0: return -np.outer(x, x)
    if k == 1: return -(X @ (X @ Vv.T).T + (X.T @ (Vv @ X)))
    if k == 2:
        TV = np.einsum('abc,eb,fc->aef', T, Vv, Vv); g = np.einsum('abc,ebc->ae', T, TV)
        TB = np.einsum('abc,ea,fc->ebf', T, Vv, Vv); g += np.einsum('abc,aec->be', T, TB)
        TC = np.einsum('abc,ea,fb->efc', T, Vv, Vv); g += np.einsum('abc,abe->ce', T, TC)
        return -g
    return 4 * s ** 3 * np.outer(u, v)
if len(sys.argv) > 3 and sys.argv[3] == 'descent':
    order = np.argsort(-np.nan_to_num(r[:, 4], nan=-1))[:5]; results = []
    for i in order:
        oid, axis, s = (int(z) for z in r[i, :3]); bags = raw_bags(orbits[oid], axis)
        P = np.array(sorted(loop_permutations(bags[s:] + bags[:s]))); L = len(P)
        Mflat = np.zeros((L, A * A)); Mflat[np.arange(L)[:, None], np.arange(A) * A + P] = 1
        # restart from the stage-1 min-norm mixture for this atlas
        w = cp.Variable(L, nonneg=True); t = cp.Variable(); Vc = cp.reshape(Mflat.T @ w, (A, A), order='C') - 1.0 / A
        cp.Problem(cp.Minimize(t), [cp.sum(w) == 1, U.T @ (Vc + Vc.T) / 2 @ U + B1 * np.eye(A - 1) >> 0,
                   cp.bmat([[t * np.eye(A), Vc], [Vc.T, t * np.eye(A)]]) >> 0]).solve(solver=cp.CLARABEL)
        wv = np.clip(w.value, 1e-12, None); wv /= wv.sum(); best = None; eta = 2.0
        for it in range(250):
            Vv = (Mflat.T @ wv).reshape(A, A) - 1.0 / A
            vals, ext = terms(Vv); k = int(np.argmax(vals)); beta = vals[k]
            if best is None or beta < best[0]: best = (beta, vals)
            G = grad_G(k, Vv, ext); g = G[np.arange(A)[None, :], P].sum(1)
            wv = wv * np.exp(-eta * (g - g.min())); wv /= wv.sum(); eta *= 0.99
        results.append(((oid, axis, s), (1 - best[0]) / 2, best[1]))
        print(f"atlas {(oid, axis, s)}: best tensor-stable bound {(1-best[0])/2:.4f}  terms b1 {best[1][0]:.4f} b2 {best[1][1]:.4f} b3 {best[1][2]:.4f} |V|^4 {best[1][3]:.4f}", flush=True)
    print(f"DESCENT max bound over top-5 atlases: {max(z[1] for z in results):.4f}  (threshold 0.3647)")
