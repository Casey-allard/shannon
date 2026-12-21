#!/usr/bin/env python3
"""Kill-record evaluator: the Euclidean/'flat' Vrana point is Lovasz theta.

theta(Kbar_m)=m, theta(C5)=sqrt(5), theta(C_n)=n cos(pi/n)/(1+cos(pi/n)),
theta(Cbar7)=7/theta(C7), theta(G x H)=theta(G)theta(H).  Exact identities:
theta(C5)^2=5 and theta(C7)*theta(Cbar7)=7 exactly in Q(rho), rho=2cos(pi/7).
Outputs the four Species-2 values required by the shared gate.
"""
import json
import math

n = 7
c = math.cos(math.pi / n)
vartheta = n * c / (1.0 + c)
vartheta_bar = 7.0 / vartheta
sqrt5 = math.sqrt(5.0)


def theta_cycle(k):
    ck = math.cos(math.pi / k)
    return k * ck / (1.0 + ck)


vals = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    # P3, C4, P6 are perfect graphs, so theta equals alpha on them.
    "P3": 2.0,
    "C4": 2.0,
    "P6": 3.0,
    "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
    "Pet": 4.0,
    "C5": sqrt5,
    "C7": vartheta,
    "Cbar7": vartheta_bar,
    "C5_sq": 5.0,
    "C7_sq": vartheta * vartheta,
    "C7_x_Cbar7": 7.0,
}
print(json.dumps({"species": "species2", "candidate_id": "pod1a_addcomb_flat_theta_kill", "values": vals}, indent=2, sort_keys=True))
