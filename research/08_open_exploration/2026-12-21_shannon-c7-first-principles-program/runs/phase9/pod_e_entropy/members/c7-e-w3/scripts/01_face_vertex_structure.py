#!/usr/bin/env python3
"""Phase 9 (c7-e-w3): u1-face vertex/support/box-character structure checks.

Face P_n: p in Delta, Fourier transform vanishes on B^n\\{0}, B={0,+-1,+-2}^n,
and hat p(0)=1.  Equivalently p in ker R_n; Fourier support in A_allowed.
A vertex has support T<=|B^n|=5^n with independent box characters and a unique
positive solution.

We verify:
  * box-character kernel K_B(x,y)=prod_i phi(x_i-y_i), phi=1+2cos+2cos,
    values [5,1.80194,-1.24698,0.44504,...], and identity <p,K_B p>=1 on face;
  * support/entropy data: p1 T=5=5, p2 T=21<25, H T=49<125; random n=2 LP
    vertices T=22..25, entropy >=2.9036, norm <=.0607 <7^{-4/3};
  * direction correction: entropy is NOT lower bounded by ln T; it is
    H(p)<=ln T for every distribution on support T, with strict inequality for
    nonuniform weights.  p1: H=1.52764<ln5=1.60944; p2: H=2.84653<ln21=3.04452.
    A support lower bound T>=7^{2n/3} therefore cannot by itself imply
    H>=ln T>=(2/3)n ln7.
  * even T>=49 and cap p_x<=m=theta^{-3} does not force H>=floor: with 36 atoms
    at m, one at the remainder, and 12 atoms ->0+, H_min~3.607<3.89182.
Outputs outputs/01_face_vertex_structure.json.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
FLOOR = (2.0 / 3.0) * math.log(7.0)

# phi values and box kernel
phi = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * x / 7.0) + 2.0 * math.cos(4.0 * math.pi * x / 7.0)
                for x in range(7)])
phi_expected = np.array([5.0, 1.801937735804838, -1.246979603717467, 0.4450418679126288,
                         0.4450418679126288, -1.246979603717467, 1.801937735804838])
assert np.max(np.abs(phi - phi_expected)) < 1e-12


def mat(s):
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = s
        M[i, (i - 1) % 7] = s
    return M


def tensor_W(n, s=U1):
    W = np.array([[1.0]])
    M = mat(s)
    for _ in range(n):
        W = np.kron(W, M)
    return W


def kb_identity(p, n):
    """<p,K_B p> = sum p_x p_y prod_i phi(x_i-y_i) should equal 1."""
    nz = np.where(np.abs(p) > 1e-14)[0]
    coords = np.array(np.unravel_index(nz, (7,) * n)).T
    total = 0.0
    for a in range(len(nz)):
        for b in range(len(nz)):
            d = coords[a] - coords[b]
            prod = 1.0
            for i in range(n):
                prod *= phi[int(d[i] % 7)]
            total += p[nz[a]] * p[nz[b]] * prod
    return float(total)


# known points
su = U1
den = 5.0 - su - su * su
aa = 1.0 / den; bb = (1.0 - su) / den; cc = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [aa, bb, bb, aa, cc]
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
row = [r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]
p2 = np.array(row["p"], dtype=float); p2 /= p2.sum()
Hset = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hset] = 1.0 / 49.0


def stat(name, p, n):
    nz = p[p > 1e-12]
    H = float(-np.sum(nz * np.log(nz)))
    norm2 = float(np.sum(nz * nz))
    return dict(name=name, n=n, support=int(len(nz)), H=H, log_support=math.log(len(nz)),
                H_minus_logT=H - math.log(len(nz)), norm2=norm2,
                min_weight=float(nz.min()), max_weight=float(nz.max()),
                kB_identity=kb_identity(p, n),
                support_floor_7_2n3=7.0 ** (2.0 * n / 3.0),
                entropy_floor=FLOOR * n,
                H_ge_floor=bool(H >= FLOOR * n - 1e-12),
                norm2_le_7_2n3=bool(norm2 <= 7.0 ** (-2.0 * n / 3.0) + 1e-15))


known = [stat("p1_n1", p1, 1), stat("p2_n2", p2, 2), stat("H_n3", pH, 3)]
for r in known:
    print(r["name"], "T", r["support"], "H", r["H"], "lnT", r["log_support"],
          "H-lnT", r["H_minus_logT"], "KB", r["kB_identity"], "norm2_ok", r["norm2_le_7_2n3"])

# n=2 random LP vertices of the face
def n2_vertices(nobj=80, seed=10):
    W = tensor_W(2, U1)
    R = W - np.ones((49, 49)) / TH ** 2
    ev, evec = np.linalg.eigh(R)
    B = evec[:, np.abs(ev) < 1e-8]
    oneB = B.sum(axis=0)
    rng = np.random.default_rng(seed)
    out = []
    seen = set()
    for _ in range(nobj):
        g = rng.normal(size=49)
        res = linprog(c=-(g @ B), A_ub=-B, b_ub=np.zeros(49), A_eq=oneB[None, :], b_eq=[1.0],
                      bounds=[(None, None)] * B.shape[1], method="highs")
        if not res.success:
            continue
        p = B @ res.x
        p[np.abs(p) < 1e-8] = 0.0
        key = tuple(np.round(p, 7))
        if key in seen:
            continue
        seen.add(key)
        nz = p[p > 1e-9]
        out.append(dict(support=int(len(nz)), H=float(-np.sum(nz * np.log(nz))),
                        norm2=float(np.sum(nz * nz)), max_weight=float(nz.max()),
                        min_weight=float(nz.min())))
    return out


verts2 = n2_vertices()
n2_summary = dict(nsampled=len(verts2),
                  support_min=min(v["support"] for v in verts2),
                  support_max=max(v["support"] for v in verts2),
                  H_min=min(v["H"] for v in verts2), H_max=max(v["H"] for v in verts2),
                  norm2_max=max(v["norm2"] for v in verts2),
                  support_floor_7_4over3=7.0 ** (4.0 / 3.0),
                  floor=2.0 * FLOOR,
                  norm_bound=7.0 ** (-4.0 / 3.0))
print("n2 LP vertices sampled", n2_summary)

# cap-defect lower entropy example for n=3,T=49,cap m=theta^-3
m3 = TH ** -3
qcap = int(math.floor(1.0 / m3))
rrem = 1.0 - qcap * m3
H_cap = -(qcap * m3 * math.log(m3) + rrem * math.log(rrem))
cap_example = dict(n=3, T=49, m=m3, q_at_cap=qcap, remainder=rrem,
                   H_cap_min=H_cap, floor=3 * FLOOR,
                   H_below_floor=bool(H_cap < 3 * FLOOR))
print("cap-defect example:", cap_example)

out = dict(phi_values=[float(x) for x in phi],
           box_identity="<p,K_B p>=sum_{k in B^n}|hat p(k)|^2=1 for p in face",
           known=known, n2_lp_vertices=n2_summary,
           support_entropy_direction="H(p)<=ln T for any distribution of support T; support lower bound T>=7^{2n/3} does NOT imply H>=ln T",
           cap_defect_example=cap_example,
           n1_ln5=math.log(5), n2_ln21=math.log(21),
           n1_H=known[0]["H"], n2_H=known[1]["H"])
with open(OUT / "01_face_vertex_structure.json", "w") as f:
    json.dump(out, f, indent=1)
