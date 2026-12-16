"""Seat Delta d6b. Claim: the optimal face of Gmix (14 vertices) is a single point (random-functional
span over the delta-optimal face scales like sqrt(delta)); its marginal is therefore forced in Gmix^2."""
import sys, numpy as np
sys.path.insert(0, ".")
from d2_gadgets import bicirculant, face_range
A = bicirculant({1, 6}, {2, 5}, {0})
th = 5.98434209596333596772
rng = np.random.default_rng(13)
fs = [rng.standard_normal(14) for _ in range(3)]
for delta in (1e-5, 1e-7, 1e-9):
    print(f"delta={delta:.0e}: spans {['%.2e' % face_range(A, th, f, delta)[0] for f in fs]}", flush=True)
