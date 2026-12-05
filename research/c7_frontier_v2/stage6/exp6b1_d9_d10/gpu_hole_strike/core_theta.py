#!/usr/bin/env python3
"""Lovasz theta of a 5D core (json points) -> rigorous cap alpha(H x H) <= theta(H)^2."""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(__file__))
from c7lib import *
from hole_theta import lovasz_theta, log

d = json.load(open(sys.argv[1]))
H = np.unique(enc(np.array(d["points"])))
A = adj_matrix(H)
t0 = time.time()
th = lovasz_theta(A)
log(json.dumps(dict(core=os.path.basename(sys.argv[1]), n=len(H), theta=th, cap_HxH=th * th,
                    kills_135092=bool(th * th < 135092), secs=round(time.time() - t0, 1))))
