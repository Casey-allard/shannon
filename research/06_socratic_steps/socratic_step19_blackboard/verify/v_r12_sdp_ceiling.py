import sys, numpy as np, cvxpy as cp
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_gluing_census')
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/verify')
from check_routing import loop_permutations, raw_bags
path = '/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'
orbits = {int(f[0]): [int(w, 16) for w in f[3:]] for line in open(path).read().splitlines() if line and not line.startswith('#') for f in [line.split()]}
A = 10; U = np.linalg.qr(np.hstack([np.ones((A,1)), np.random.default_rng(0).standard_normal((A,A-1))]))[0][:,1:]  # basis of 1-perp
ceil = []; full = []; parts = []; sharp = []
for oid in sorted(orbits)[:3]:
    for axis in range(3):
        bags = raw_bags(orbits[oid], axis)
        for s in range(7):
            P = sorted(loop_permutations(bags[s:] + bags[:s]))
            Ms = [np.eye(A)[list(p)] for p in P]          # row i has 1 at column p[i]
            w = cp.Variable(len(P), nonneg=True); t = cp.Variable()
            K = sum(w[l] * Ms[l] for l in range(len(P)))
            S = U.T @ ((K + K.T) / 2) @ U
            prob = cp.Problem(cp.Maximize(t), [cp.sum(w) == 1, (S + S.T)/2 - t * np.eye(A-1) >> 0])
            prob.solve(solver=cp.CLARABEL)
            ceil.append((1 + t.value) / 2)              # (1 - beta1)/2 with beta1 = -lambda_min
            Kv = sum(w.value[l] * Ms[l] for l in range(len(P))); V = Kv - 1.0/A
            nrm = np.linalg.norm(V, 2); W = np.kron(V, V)
            b1 = -np.linalg.eigvalsh((V+V.T)/2).min(); b2 = -np.linalg.eigvalsh((W+W.T)/2).min()
            V3 = np.kron(W, V); b3 = -np.linalg.eigvalsh((V3+V3.T)/2).min()
            sharp.append((1 - max(b1, b2, b3, nrm**4))/2 if nrm < 1 else 0.0)
            beta = max(b1, b2, nrm**3); full.append((1-beta)/2 if nrm < 1 else 0.0); parts.append((b1, b2, nrm))
c = np.array(ceil); f = np.array(full); pa = np.array(parts)
i = int(np.argmax(f)); sh = np.array(sharp)
print(f"SHARPER bound (exact k=1,2,3; tail ||V||^4): max {sh.max():.4f}, median {np.median(sh):.4f}, > 0.3647: {(sh > 0.3647).sum()}")
print(f"full tensor-stable bound at the SDP-optimal mixture: max {f.max():.4f}, median {np.median(f):.4f}, > 0.3647: {(f > 0.3647).sum()}")
print(f"  at best atlas: beta1 {pa[i,0]:.4f}, beta2 (V(x)V) {pa[i,1]:.4f}, ||V|| {pa[i,2]:.4f} (||V||^3 {pa[i,2]**3:.4f})")
print(f"  which term binds (counts over 63): beta1 {(np.argmax(np.c_[pa[:,0],pa[:,1],pa[:,2]**3],1)==0).sum()}, beta2 {(np.argmax(np.c_[pa[:,0],pa[:,1],pa[:,2]**3],1)==1).sum()}, norm^3 {(np.argmax(np.c_[pa[:,0],pa[:,1],pa[:,2]**3],1)==2).sum()}")
print(f"atlases {len(c)}: SDP ceiling of the k=1 spectral bound over ALL loop mixtures: max {c.max():.4f}, median {np.median(c):.4f}, > 0.3647: {(c > 0.3647).sum()}")
