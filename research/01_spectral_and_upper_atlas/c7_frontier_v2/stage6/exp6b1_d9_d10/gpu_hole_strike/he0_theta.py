#!/usr/bin/env python3
"""HE0 = C_7 [x] K4 exactly (K4 = C_7^4 induced on the e0-projection of ref367).
theta multiplicative => theta(HE0) = theta(C_7) * theta(K4); cap alpha(HE0 x HE0) <= theta(HE0)^2."""
import os, sys, json, time, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from c7lib import *
from hole_theta import lovasz_theta, log

d = json.load(open(sys.argv[1]))
P = np.array(d["points"]) % 7
proj = np.unique(P[:, 1:], axis=0)
full = np.array([[t, *q] for t in range(7) for q in proj])
same = len(np.unique(enc(full))) == len(np.unique(enc(P))) and set(enc(full).tolist()) == set(enc(P).tolist())
dd = np.abs(proj[:, None, :] - proj[None, :, :]); dd = np.minimum(dd, 7 - dd)
A = np.all(dd <= 1, axis=2)
t0 = time.time()
th4 = lovasz_theta(A)
thC7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
th = thC7 * th4
log(json.dumps(dict(core=os.path.basename(sys.argv[1]), is_C7xK4=bool(same), nK4=len(proj), theta_K4=th4,
                    theta_core=th, cap_HxH=th * th, kills_135092=bool(th * th < 135092), secs=round(time.time() - t0, 1))))
