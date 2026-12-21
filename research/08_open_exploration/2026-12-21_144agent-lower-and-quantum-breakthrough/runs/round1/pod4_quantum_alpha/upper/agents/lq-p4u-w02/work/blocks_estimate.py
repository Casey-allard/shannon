#!/usr/bin/env python3
"""Aut(C7^2) character table, multiplicities on P_V, P_V(x)P_V, and degree-4 block sizes."""
import itertools, json
from collections import defaultdict
import numpy as np

# D14 elements (k in Z7 rotation, j in {0,1} reflection)
def d14_mul(a, b):
    # (r^k s^j)(r^l s^m)
    k, j = a; l, m = b
    if j == 0:
        return ((k + l) % 7, m)
    else:
        # s r^l = r^{-l} s
        return ((k - l) % 7, 1 - m if False else (1 + m) % 2)
# check: represent element as (k,j) meaning r^k s^j
def d14_mul2(a, b):
    k, j = a; l, m = b
    # r^k s^j r^l s^m = r^{k + (-1)^j l} s^{j+m}
    return ((k + ((-1) ** j) * l) % 7, (j + m) % 2)

# Aut element: (g1, g2, sw) acting on (x,y): if sw==0: (g1(x), g2(y)); if sw==1: (g1(y), g2(x))
def d14_act(g, x):
    k, j = g
    if j == 0:
        return (k + x) % 7
    else:
        return (k - x) % 7

def aut_act(el, v):
    g1, g2, sw = el
    x, y = v
    if sw == 0:
        return (d14_act(g1, x), d14_act(g2, y))
    else:
        return (d14_act(g1, y), d14_act(g2, x))

D14 = [(k, j) for k in range(7) for j in range(2)]
AUT = [(g1, g2, sw) for g1 in D14 for g2 in D14 for sw in (0, 1)]
assert len(AUT) == 392

# D14 irreps: A1, A2, E_m (m=1,2,3)
def d14_char(name, g):
    k, j = g
    if name == "A1":
        return 1.0
    if name == "A2":
        return (-1.0) ** j
    m = int(name[1])
    if j == 0:
        return 2.0 * np.cos(2 * np.pi * m * k / 7)
    return 0.0

def d14_mat(name, g):
    k, j = g
    if name == "A1":
        return np.array([[1.0]])
    if name == "A2":
        return np.array([[(-1.0) ** j]])
    m = int(name[1])
    th = 2 * np.pi * m * k / 7
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    if j == 0:
        return R
    S = np.array([[1.0, 0.0], [0.0, -1.0]])
    # r^k s: R(k) S
    return R @ S

# irreps of Aut
class Irrep:
    def __init__(self, name, dim, charfn, matfn=None):
        self.name = name; self.dim = dim; self.charfn = charfn; self.matfn = matfn
    def char(self, el):
        return self.charfn(el)

def aut_char_diag(rho, sign):
    def f(el):
        g1, g2, sw = el
        if sw == 0:
            return d14_char(rho, g1) * d14_char(rho, g2)
        # swap element: (g1,g2,s) character = sign * Tr(E(g1)E(g2)) = sign*chi(g1g2)
        prod = d14_mul2(g1, g2) if False else None
        # compute trace(E(g1) E(g2)) directly via matrices
        A = d14_mat(rho, g1); B = d14_mat(rho, g2)
        return sign * float(np.trace(A @ B))
    return f

def aut_char_1d(rho, sign):
    # rho in A1,A2 ; N character: chi_rho(g1) chi_rho(g2); swap multiplied by sign
    def f(el):
        g1, g2, sw = el
        v = d14_char(rho, g1) * d14_char(rho, g2)
        if sw == 1:
            v *= sign
        return float(v)
    return f

def aut_char_cross(rho, sig):
    def f(el):
        g1, g2, sw = el
        if sw == 1:
            return 0.0
        return float(d14_char(rho, g1) * d14_char(sig, g2) + d14_char(sig, g1) * d14_char(rho, g2))
    return f

IRREPS = []
for rho in ("A1", "A2"):
    for s in (1, -1):
        IRREPS.append(Irrep(f"{rho}_{'p' if s>0 else 'm'}", 1, aut_char_1d(rho, s)))
for m in (1, 2, 3):
    for s in (1, -1):
        IRREPS.append(Irrep(f"E{m}_{'p' if s>0 else 'm'}", 4, aut_char_diag(f"E{m}", s)))
# cross pairs
base_irreps = ["A1", "A2", "E1", "E2", "E3"]
for a, b in itertools.combinations(base_irreps, 2):
    dim = 2 * (1 if a.startswith("A") else 2) * (1 if b.startswith("A") else 2)
    IRREPS.append(Irrep(f"{a}x{b}", dim, aut_char_cross(a, b)))
print("num irreps", len(IRREPS), "sum dim^2", sum(I.dim ** 2 for I in IRREPS), "group", len(AUT))
assert sum(I.dim ** 2 for I in IRREPS) == len(AUT)

# orthogonality check
for I in IRREPS:
    for J in IRREPS:
        s = sum(I.char(g) * J.char(g) for g in AUT) / len(AUT)
        expect = 1.0 if I is J else 0.0
        assert abs(s - expect) < 1e-8, (I.name, J.name, s)

# vertices
VERTS = [(x, y) for x in range(7) for y in range(7)]
VIDX = {v: i for i, v in enumerate(VERTS)}

def perm_vertices(el):
    return [VIDX[aut_act(el, v)] for v in VERTS]

PERMS_V = [perm_vertices(g) for g in AUT]

def fix_count_vertices(el):
    return sum(1 for i, v in enumerate(VERTS) if VIDX[aut_act(el, v)] == i)

FIXV = np.array([fix_count_vertices(g) for g in AUT], dtype=float)
CHARS = np.array([[I.char(g) for g in AUT] for I in IRREPS], dtype=float)

m_V = CHARS @ FIXV / len(AUT)
print("\nAut irreps on P_V (dim 49):")
for I, m in zip(IRREPS, m_V):
    if abs(m) > 1e-8:
        print(f"  {I.name:8s} dim {I.dim} mult {m:.3f}")
print("dim sum", sum(I.dim * m for I, m in zip(IRREPS, m_V)))

# fix counts on ordered vertex pairs
FIXP = FIXV ** 2
m_PP = CHARS @ FIXP / len(AUT)
print("\nAut irreps on P_V(x)P_V (dim 2401):")
for I, m in zip(IRREPS, m_PP):
    print(f"  {I.name:8s} dim {I.dim} mult {m:.3f}")
print("dim sum", sum(I.dim * m for I, m in zip(IRREPS, m_PP)))

# block sizes for M_2 at m=10,11
print("\nM_2 irrep block sizes (d_mu * m_mu = full isotypic; m_mu = rank-extracted block):")
for m in (10, 11):
    # S_m irreps: triv, std, (m-2,2), (m-2,1,1)
    # len0: triv x trivial
    # len1: triv,std x P_V
    # len2: triv(1),std(2),(m-2,2)(1),(m-2,1,1)(1) x P_VxP_V
    mults = {"triv": m_V, "std": m_V, "(m-2,2)": np.zeros(len(IRREPS)), "(m-2,1,1)": np.zeros(len(IRREPS))}
    # message multiplicities per length
    ml = {
        "triv": {"len0": 1, "len1": 1, "len2": 1},
        "std": {"len0": 0, "len1": 1, "len2": 2},
        "(m-2,2)": {"len0": 0, "len1": 0, "len2": 1},
        "(m-2,1,1)": {"len0": 0, "len1": 0, "len2": 1},
    }
    print(f"\n m={m}")
    tot = 0
    maxblk = 0
    for lam in mults:
        row = []
        for J, mu, m2 in zip(IRREPS, m_V, m_PP):
            s = ml[lam]["len0"] * (1 if (lam == "triv" and J.name == "A1_p") else 0)
            s += ml[lam]["len1"] * (1 if abs(mu) > 1e-8 else 0) * int(round(mu))
            s += ml[lam]["len2"] * int(round(m2))
            if s:
                row.append((J.name, s))
                maxblk = max(maxblk, s)
                tot += J.dim * s
        print(f"  lambda={lam}: sum dim*dim_sector={sum(J.dim*s for J,s in [ (next(I for I in IRREPS if I.name==nm), ss) for nm,ss in row])}, blocks={row}")
    print("  total dimension check (should equal 1+m*49+m^2*2401 =", 1 + m * 49 + m * m * 2401, "):", tot, "max block", maxblk)
    print("  num (lambda,mu) blocks:", sum(1 for lam in mults for J,mu,m2 in zip(IRREPS,m_V,m_PP) if (ml[lam]['len0']*(1 if (lam=='triv' and J.name=='A1_p') else 0)+ml[lam]['len1']*(1 if abs(mu)>1e-8 else 0)*int(round(mu))+ml[lam]['len2']*int(round(m2)))>0))
