import numpy as np
import importlib.util, os
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("bc", os.path.join(here, "gp_blockcirculant.py"))
bc = importlib.util.module_from_spec(spec); spec.loader.exec_module(bc)
rng = np.random.default_rng(3)
d = 2; p = 0.3
x = rng.normal(size=4 * d * d)
v, g = bc.obj_grad(x, d, p)
h = 1e-6
g2 = np.zeros_like(x)
for i in range(len(x)):
    xp = x.copy(); xp[i] += h
    xm = x.copy(); xm[i] -= h
    g2[i] = (bc.obj_grad(xp, d, p)[0] - bc.obj_grad(xm, d, p)[0]) / (2 * h)
print("val", v, "max grad err", np.max(np.abs(g - g2)), "scale", np.max(np.abs(g)))
