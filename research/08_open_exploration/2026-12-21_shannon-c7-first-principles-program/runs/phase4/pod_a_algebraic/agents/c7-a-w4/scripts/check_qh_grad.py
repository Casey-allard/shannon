import numpy as np, os, importlib.util
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("qh", os.path.join(here, "qh_gp_blockcirculant.py"))
q = importlib.util.module_from_spec(spec); spec.loader.exec_module(q)
rng = np.random.default_rng(0)
d = 2; p = 0.3
nv = len(q.SHIFTS) * 2 * d * d
x = rng.normal(size=nv) * 0.5
v, g = q.obj_grad(x, d, p)
h = 1e-6
g2 = np.zeros_like(x)
for i in range(len(x)):
    xp = x.copy(); xp[i] += h
    xm = x.copy(); xm[i] -= h
    g2[i] = (q.obj_grad(xp, d, p)[0] - q.obj_grad(xm, d, p)[0]) / (2 * h)
print("val", v, "max grad err", np.max(np.abs(g - g2)), "scale", np.max(np.abs(g)))
