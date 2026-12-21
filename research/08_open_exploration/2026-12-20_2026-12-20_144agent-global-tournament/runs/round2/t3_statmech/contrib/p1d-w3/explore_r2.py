#!/usr/bin/env python3
"""Round-2 T-3 exploration: signed/cancelling graph functionals on the 14 v6 gate graphs."""
from __future__ import annotations

import itertools
import math
import numpy as np

KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")

POLYS = {
    "Kbar_2": [1, 2, 1], "Kbar_3": [1, 3, 3, 1], "Kbar_4": [1, 4, 6, 4, 1],
    "P3": [1, 3, 1], "C4": [1, 4, 2], "P6": [1, 6, 10, 4],
    "C9": [1, 9, 27, 30, 9], "Pet": [1, 10, 30, 30, 5],
    "C5": [1, 5, 5], "C7": [1, 7, 14, 7], "Cbar7": [1, 7, 7],
    "C5_sq": [1, 25, 200, 600, 575, 10],
    "C7_sq": [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980],
    "C7_x_Cbar7": [1, 49, 833, 6027, 19257, 25823, 11515, 14],
}

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA7B = 7.0 / THETA7
SQRT5 = math.sqrt(5.0)
ALPHA = {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "P3": 2, "C4": 2, "P6": 3,
         "C9": 4, "Pet": 4, "C5": 2, "C7": 3, "Cbar7": 2, "C5_sq": 5,
         "C7_sq": 10, "C7_x_Cbar7": 7}


def graph_adj(name):
    if name.startswith("Kbar_"):
        m = int(name.split("_")[1])
        return np.zeros((m, m), dtype=float)
    cyc = lambda n: np.array([[1.0 if (i - j) % n in (1, n - 1) else 0.0 for j in range(n)] for i in range(n)])
    path = lambda n: np.array([[1.0 if abs(i - j) == 1 else 0.0 for j in range(n)] for i in range(n)])
    if name == "P3":
        return path(3)
    if name == "P6":
        return path(6)
    if name == "C4":
        return cyc(4)
    if name == "C5":
        return cyc(5)
    if name == "C7":
        return cyc(7)
    if name == "C9":
        return cyc(9)
    if name == "Cbar7":
        return 1.0 - np.eye(7) - cyc(7)
    if name == "Pet":
        A = np.zeros((10, 10))
        for i in range(5):
            A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1
            A[i, i + 5] = A[i + 5, i] = 1
            a, b = 5 + i, 5 + ((i + 2) % 5)
            A[a, b] = A[b, a] = 1
        return A
    raise ValueError(name)


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(n), B + np.eye(m)) - np.eye(n * m)


ADJ = {}
for k in KEYS:
    if k in ("C5_sq",):
        ADJ[k] = strong(graph_adj("C5"), graph_adj("C5"))
    elif k == "C7_sq":
        ADJ[k] = strong(graph_adj("C7"), graph_adj("C7"))
    elif k == "C7_x_Cbar7":
        ADJ[k] = strong(graph_adj("C7"), graph_adj("Cbar7"))
    else:
        ADJ[k] = graph_adj(k)

SPEC = {k: np.linalg.eigvalsh(ADJ[k]) for k in KEYS}
DEG = {k: (np.sum(ADJ[k], axis=1) if len(ADJ[k]) else np.zeros(0)) for k in KEYS}

for k in KEYS:
    print(k, "n", len(SPEC[k]), "deg uniq", sorted(set(np.round(DEG[k], 6))) if len(DEG[k]) else [], "spec min/max", round(SPEC[k].min(), 5), round(SPEC[k].max(), 5))


def gate_report(v):
    fails = []
    anchors = (("C5_sq", 5.0), ("C7", 3.258840066218353), ("C7_sq", 10.0), ("C7_x_Cbar7", 7.0),
               ("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0))
    for key, lb in anchors:
        if not (v[key] >= lb - 1e-14):
            fails.append(f"gate0.lb.{key}")
    if not (v["Cbar7"] <= v["C5"] + 1e-12):
        fails.append("gate0.mono.Cbar7_le_C5")
    if not (v["C5"] <= v["C7"] + 1e-12):
        fails.append("gate0.mono.C5_le_C7")
    for lo, hi in (("P3", "Kbar_2"), ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")):
        if not (v[lo] <= v[hi] + 1e-12):
            fails.append(f"gate0.mono.{lo}_le_{hi}")
    for m in (2, 3, 4):
        if not (v[f"Kbar_{m}"] >= m - 1e-12):
            fails.append(f"gate1.validity.Kbar_{m}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        if not (v[lhs] <= v[a] * v[b] + 1e-12):
            fails.append(f"gate1.submult.{lhs}")
    if not (v["C5"] >= SQRT5 - 1e-12):
        fails.append("gate2.C5")
    if not (v["C7"] < THETA7 - 1e-9 * max(1.0, abs(THETA7))):
        fails.append("gate3.C7")
    if not (v["Cbar7"] > THETA7B + 1e-9 * max(1.0, abs(THETA7B))):
        fails.append("gate3.Cbar7")
    if not (v["C7"] * v["Cbar7"] >= 7.0 - 1e-9):
        fails.append("duality")
    return fails


def F_HC_variants():
    print("\n\n########## Family A: signed independence polynomial at complex z ##########")


def ind_val(poly, z):
    out = 0j
    for c in reversed(poly):
        out = out * z + c
    return out


def family_complex():
    best = []
    for r in [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0]:
        for th in np.linspace(0, 2 * math.pi, 48, endpoint=False):
            z = r * complex(math.cos(th), math.sin(th))
            denom = math.log(abs(1 + z))
            if abs(denom) < 1e-9:
                continue
            v = {}
            ok = True
            for k in KEYS:
                val = ind_val(POLYS[k], z)
                if abs(val) < 1e-300:
                    ok = False
                    break
                v[k] = math.log(abs(val)) / denom
            if not ok:
                continue
            fails = gate_report(v)
            if len(fails) <= 2:
                best.append((len(fails), fails, r, th, v["C7"], v["Cbar7"], v["C5"]))
    best.sort(key=lambda x: x[0])
    print("complex fugacity: candidates with <=2 fails:", len(best))
    for row in best[:15]:
        print("  fails", row[0], row[1], "r=%.3f th=%.3f" % (row[2], row[3]), "C7=%.4f Cbar7=%.4f C5=%.4f" % (row[4], row[5], row[6]))
    return best


def family_negreal():
    print("\n########## Family B: negative real fugacity z=-t, phi=ln|I(-t)|/ln|1-t| ##########")
    best = []
    for t in np.linspace(0.001, 0.999, 400):
        z = -t
        denom = math.log(abs(1 - t))
        v = {}
        ok = True
        for k in KEYS:
            val = ind_val(POLYS[k], z)
            if abs(val) < 1e-12:
                ok = False
                break
            v[k] = math.log(abs(val)) / denom
        if not ok:
            continue
        fails = gate_report(v)
        if len(fails) <= 2:
            best.append((len(fails), fails, t, v["C7"], v["Cbar7"], v["C5"]))
    best.sort(key=lambda x: x[0])
    print("negative fugacity: candidates with <=2 fails:", len(best))
    for row in best[:10]:
        print("  fails", row[0], row[1], "t=%.4f" % row[2], "C7=%.4f Cbar7=%.4f C5=%.4f" % (row[3], row[4], row[5]))
    # print some sample values
    for t in (0.1, 0.2, 0.3, 0.35, 0.4, 0.45):
        z = -t
        v = {}
        ok = True
        for k in KEYS:
            val = ind_val(POLYS[k], z)
            if abs(val) < 1e-9:
                ok = False
                break
            v[k] = math.log(abs(val)) / math.log(abs(1 - t))
        if ok:
            print("   t=%.2f C5=%.4f C7=%.4f Cbar7=%.4f fails=%s" % (t, v["C5"], v["C7"], v["Cbar7"], gate_report(v)))
        else:
            print("   t=%.2f zero of some I_G" % t)


def family_det_mass():
    print("\n########## Family C: fermionic Gaussian determinant ln|det(xI - s A)| / ln|x| ##########")
    best = []
    # phi(x,s) = ln|prod_i (x - s lam_i)| / ln|x|, x>1.  Kbar_m = m.
    for s in [1.0, -1.0, 0.5, -0.5, 2.0, -2.0, 1.5, -1.5]:
        lams = list(np.linspace(1.001, 20.0, 2000))
        for x in lams:
            v = {}
            ok = True
            for k in KEYS:
                prod = np.prod(x - s * SPEC[k])
                if abs(prod) < 1e-300:
                    ok = False
                    break
                v[k] = math.log(abs(prod)) / math.log(x)
            if not ok:
                continue
            fails = gate_report(v)
            if len(fails) <= 2:
                best.append((len(fails), fails, s, x, v["C7"], v["Cbar7"], v["C5"]))
    best.sort(key=lambda r: r[0])
    print("det mass family: candidates with <=2 fails:", len(best))
    for row in best[:15]:
        print("  fails", row[0], row[1], "s=%.3f x=%.4f" % (row[2], row[3]), "C7=%.4f Cbar7=%.4f C5=%.4f" % (row[4], row[5], row[6]))


def family_ihara():
    print("\n########## Family D: generalized Ihara/graph-zeta determinant ##########")
    # phi(u,t)= ln|det(I - u A + u^2(D - t I))| / ln|1 - u^2 t| ; Kbar_m -> m
    best = []
    for t in [0.25, 0.5, 1.0, 1.5, 2.0, 3.0]:
        umax = 0.99 / math.sqrt(t)
        for u in np.linspace(0.01, umax, 600):
            denom = math.log(abs(1 - u * u * t))
            if abs(denom) < 1e-8:
                continue
            v = {}
            ok = True
            for k in KEYS:
                d = DEG[k]
                n = len(d)
                if n == 0 or np.allclose(d, d[0]):
                    gap = 1.0 + u * u * (d[0] - t) if n else 1.0
                    vals = gap - u * SPEC[k] if n else np.array([])
                    if np.any(np.abs(vals) < 1e-300):
                        ok = False
                        break
                    logdet = float(np.sum(np.log(np.abs(vals))))
                else:
                    M = np.eye(n) - u * ADJ[k] + u * u * np.diag(d - t)
                    sign, logdet = np.linalg.slogdet(M)
                    if sign == 0:
                        ok = False
                        break
                v[k] = logdet / denom
            if not ok:
                continue
            fails = gate_report(v)
            if len(fails) <= 2:
                best.append((len(fails), fails, t, u, v["C7"], v["Cbar7"], v["C5"]))
    best.sort(key=lambda r: r[0])
    print("ihara family: candidates with <=2 fails:", len(best))
    for row in best[:15]:
        print("  fails", row[0], row[1], "t=%.2f u=%.4f" % (row[2], row[3]), "C7=%.4f Cbar7=%.4f C5=%.4f" % (row[4], row[5], row[6]))


def family_vertex_det():
    print("\n########## Family E: vertex count + fermionic determinant correction ##########")
    # phi(G)= n + alpha * ln|det(I + s A)| ; Kbar_m -> m
    best = []
    for s in [-0.9, -0.7, -0.5, -0.3, -0.2, 0.2, 0.5, 0.8]:
        for alpha in np.linspace(-2.0, 2.0, 801):
            if abs(alpha) < 1e-9:
                continue
            v = {}
            ok = True
            for k in KEYS:
                prod = np.prod(1 + s * SPEC[k])
                if abs(prod) < 1e-300:
                    ok = False
                    break
                v[k] = len(SPEC[k]) + alpha * math.log(abs(prod))
            if not ok:
                continue
            fails = gate_report(v)
            if len(fails) <= 2:
                best.append((len(fails), fails, s, alpha, v["C7"], v["Cbar7"], v["C5"]))
    best.sort(key=lambda r: r[0])
    print("vertex+det family: candidates with <=2 fails:", len(best))
    for row in best[:15]:
        print("  fails", row[0], row[1], "s=%.2f alpha=%.4f" % (row[2], row[3]), "C7=%.4f Cbar7=%.4f C5=%.4f" % (row[4], row[5], row[6]))


if __name__ == "__main__":
    family_negreal()
    family_complex()
    family_det_mass()
    family_ihara()
    family_vertex_det()
