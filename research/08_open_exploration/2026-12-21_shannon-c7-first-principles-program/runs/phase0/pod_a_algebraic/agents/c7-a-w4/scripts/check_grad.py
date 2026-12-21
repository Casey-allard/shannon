import numpy as np
import importlib.util, sys, os
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("sgo", os.path.join(here, "schatten_grad_opt.py"))
sgo = importlib.util.module_from_spec(spec); spec.loader.exec_module(sgo)
A = sgo.cycle_adj(5)
pairs = sgo.allowed_pairs(A)
rng = np.random.default_rng(0)
x = rng.normal(size=len(pairs) * 2 * 4)
v, g = sgo.obj_grad(x, A, 2, pairs, 0.3, eps=1e-7)
h = 1e-6
g2 = np.zeros_like(x)
for i in range(len(x)):
    xp = x.copy(); xp[i] += h
    xm = x.copy(); xm[i] -= h
    g2[i] = (sgo.obj_grad(xp, A, 2, pairs, 0.3, eps=1e-7)[0] - sgo.obj_grad(xm, A, 2, pairs, 0.3, eps=1e-7)[0]) / (2 * h)
print("val", v, "max grad err", np.max(np.abs(g - g2)), "scale", np.max(np.abs(g)))
