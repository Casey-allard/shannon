import sys, numpy as np
sys.argv = ['x', '0']
exec(open('/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/verify/v_r12_joint.py').read().split("rows = []")[0])
exec("def terms" + open('/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/verify/v_r12_joint.py').read().split("def terms")[1].split("if len(sys.argv) > 3")[0])
oid, axis, s = 0, 2, 0
bags = raw_bags(orbits[oid], axis); P = np.array(sorted(loop_permutations(bags[s:] + bags[:s]))); L = len(P)
Mflat = np.zeros((L, A * A)); Mflat[np.arange(L)[:, None], np.arange(A) * A + P] = 1
rng = np.random.default_rng(1); out = []
for start in range(4):
    wv = np.full(L, 1.0 / L) if start == 0 else rng.dirichlet(np.full(L, 0.3)); best = 1.0; eta = 2.0
    for it in range(1000):
        Vv = (Mflat.T @ wv).reshape(A, A) - 1.0 / A
        vals, ext = terms(Vv); k = int(np.argmax(vals)); best = min(best, vals[k])
        g = grad_G(k, Vv, ext)[np.arange(A)[None, :], P].sum(1)
        wv = wv * np.exp(-eta * (g - g.min())); wv /= wv.sum(); eta = max(eta * 0.995, 0.02)
    out.append((1 - best) / 2); print(f"start {start}: best bound {(1-best)/2:.4f}", flush=True)
print(f"REFINED max {max(out):.4f} (threshold 0.3647)")
