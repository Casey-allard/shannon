#!/usr/bin/env python3
"""Killed Species-2 candidate: uniform downward shift phi_eps(G)=vartheta(G)-eps.

Values of the Hilbert-space (flat) Lovasz spectral point vartheta on the 14 gate
graphs, then a uniform contraction eps=0.01.  Kept as a kill record: every eps>0
violates phi(Kbar_m) >= m (validity) and the v5 known-lower-bound anchors
P3,C4,P6,C9,Pet,C7,C7^2,C5^2 and complement duality.
"""
import json
import math

EPS = 0.01
theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
theta9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
base = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "P3": 2.0,          # P3 is bipartite/perfect: theta = alpha = 2
    "C4": 2.0,          # C4 is bipartite/perfect: theta = alpha = 2
    "P6": 3.0,          # P6 is bipartite/perfect: theta = alpha = 3
    "C9": theta9,       # 9 cos(pi/9)/(1+cos(pi/9)) = 4.36008958...
    "Pet": 4.0,         # Lovasz theta of the Petersen graph
    "C5": math.sqrt(5.0),
    "C7": theta7,
    "Cbar7": 7.0 / theta7,
    "C5_sq": 5.0,
    "C7_sq": theta7 ** 2,
    "C7_x_Cbar7": 7.0,
}
values = {k: v - EPS for k, v in base.items()}
print(json.dumps({"species": "species2", "candidate_id": "POD1F-LEAD-THETASHIFT", "values": values}))
