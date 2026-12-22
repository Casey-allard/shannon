#!/usr/bin/env python3
"""Independent evaluator for u1 linear-code R_phi crystals and I_q.

Definitions (natural logs):
  u1 = 1/(2 cos(pi/7)), theta = 7/(1+2 u1), ln(1/u1) = ln(2 cos(pi/7)).
  K <= F7^n (rows), rank r.  D = { d in {0,+1,-1}^n : K d^T = 0 in F7 }.
  Weight w_d = u1^{wt(d)},  Z = sum_{d in D} w_d.
  P_D(d) = w_d / Z.
  Trie at depth i (0..n-1): group D by prefix (d_0..d_{i-1}); conditional
    q_i(z | prefix) = sum_{d prefix+ z} w_d / sum_{d prefix} w_d.
    C_i = sum_z q_i(z)^2,  H_i = -sum_z q_i(z) ln q_i(z),
    phi(C) = min{ H(q) : q in Delta_7, sum q_j^2 = C }.
  EC_i = E_PD[C_i|prefix], EL_i = E_PD[-ln C_i], EH_i = E_PD[H_i],
  EPH_i = E_PD[phi(C_i)], Ea = E_PD[wt(d)].
  target = Ea * ln(1/u1).
  R2 = sum EL - target; R_phi = sum EPH - target;
  R_J = sum(-ln EC) - target; R_full = -ln(sum P_D^2) - target;
  HminusL = sum EH - target = ln Z  (exact identity: EH - target = ln Z).
  I_q = 2 H(p) - H(q_joint), where p = uniform on H = K^perp (|H|=7^{n-r}),
    q_joint(x,x+d) = |H|^{-1} P_D(d).  Hence
        I_q = (n-r) ln 7 - H(P_D) = (n-r) ln 7 - HminusL - target
            = n ln theta - target   (using Z = |H| theta^{-n}).
The script checks the two I_q formulas and the ln Z identity.
"""

from __future__ import annotations

import itertools
import math
from functools import lru_cache

import numpy as np

u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u1)
LN7 = math.log(7.0)
LN1U = math.log(1.0 / u1)
LNTHETA = math.log(theta)


def rank_mod7(K):
    M = [[int(x) % 7 for x in row] for row in K]
    R, C = len(M), len(M[0])
    rr = 0
    for c in range(C):
        p = next((i for i in range(rr, R) if M[i][c]), None)
        if p is None:
            continue
        M[rr], M[p] = M[p], M[rr]
        iv = pow(M[rr][c], -1, 7)
        M[rr] = [(x * iv) % 7 for x in M[rr]]
        for i in range(R):
            if i != rr and M[i][c]:
                f = M[i][c]
                M[i] = [(M[i][k] - f * M[rr][k]) % 7 for k in range(C)]
        rr += 1
        if rr == R:
            break
    return rr


@lru_cache(maxsize=None)
def _phi_cached(Ckey):
    C = Ckey
    if C >= 1.0 - 1e-15:
        return 0.0
    if C <= 1.0 / 7.0 + 1e-15:
        return LN7
    best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-13:
            best = min(best, math.log(m) if m > 1 else 0.0)
        for k in range(1, m):
            l = m - k
            val = m * C - 1.0
            if val < -1e-14:
                continue
            if val < 0:
                val = 0.0
            d = math.sqrt(val / (k * l))
            a = (1.0 - k * d) / m
            b = a + d
            if a < -1e-12 or b <= 0:
                continue
            if a < 0:
                a = 0.0
            H = 0.0
            if b > 0:
                H -= k * b * math.log(b)
            if a > 0:
                H -= l * a * math.log(a)
            if H < best:
                best = H
    if best == float("inf"):
        best = -math.log(C) if C > 0 else 0.0
    return best


def phi(C):
    # exact two-level enumeration (cache only on rounded C, as in earlier
    # Phase-46 independent verifier; rounding error <=1e-12 in C).
    return _phi_cached(round(float(C), 12))


def build_D(K, n):
    """Return list of (tuple d in {-1,0,1}^n, weight u1^wt) with K d = 0 mod 7."""
    Kmod = [[int(x) % 7 for x in row] for row in K]
    r = len(Kmod)
    if n <= 8:
        out = []
        for d in itertools.product((-1, 0, 1), repeat=n):
            ok = True
            for row in Kmod:
                s = 0
                for a, b in zip(row, d):
                    s += a * b
                if s % 7 != 0:
                    ok = False
                    break
            if ok:
                wt = sum(1 for x in d if x != 0)
                out.append((d, float(u1 ** wt)))
        return out
    n1 = n // 2
    n2 = n - n1
    L = np.array(list(itertools.product((-1, 0, 1), repeat=n1)), dtype=np.int8)
    R = np.array(list(itertools.product((-1, 0, 1), repeat=n2)), dtype=np.int8)
    Lmod = np.where(L == -1, 6, L).astype(np.int64)
    Rmod = np.where(R == -1, 6, R).astype(np.int64)
    KL = np.array([row[:n1] for row in Kmod], dtype=np.int64)
    KR = np.array([row[n1:] for row in Kmod], dtype=np.int64)
    Lsyn = (Lmod @ KL.T) % 7
    Rsyn = (Rmod @ KR.T) % 7
    pow7 = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    Lcode = Lsyn @ pow7
    Rcode = Rsyn @ pow7
    Lneg = (-Lsyn) % 7
    Lkey = Lneg @ pow7
    wtL = (L != 0).sum(axis=1).astype(np.int64)
    wtR = (R != 0).sum(axis=1).astype(np.int64)
    order = np.argsort(Rcode, kind="stable")
    sorted_codes = Rcode[order]
    lo = np.searchsorted(sorted_codes, Lkey, side="left")
    hi = np.searchsorted(sorted_codes, Lkey, side="right")
    out = []
    for i in np.nonzero(hi > lo)[0]:
        li = tuple(int(x) for x in L[i])
        Lw = int(wtL[i])
        for jj in range(int(lo[i]), int(hi[i])):
            j = int(order[jj])
            d = li + tuple(int(x) for x in R[j])
            wt = Lw + int(wtR[j])
            out.append((d, float(u1 ** wt)))
    return out


def trie_eval(K, n, D=None, check_identity=True):
    """Exact sequential trie evaluation on D for crystal K (u1 weights)."""
    r = rank_mod7(K)
    if D is None:
        D = build_D(K, n)
    Z = sum(w for _, w in D)
    EC = np.zeros(n)
    EL = np.zeros(n)
    EH = np.zeros(n)
    EP = np.zeros(n)
    nodes = [0] * n

    def rec(items, depth, den):
        groups = {}
        for d, w in items:
            z = d[depth]
            g = groups.get(z)
            if g is None:
                groups[z] = [w, [(d, w)]]
            else:
                g[0] += w
                g[1].append((d, w))
        mass = den / Z
        C = 0.0
        H = 0.0
        for z, (v, _) in groups.items():
            q = v / den
            C += q * q
            if q > 0:
                H -= q * math.log(q)
        nodes[depth] += len(groups)
        EC[depth] += mass * C
        EL[depth] += mass * (-math.log(C))
        EH[depth] += mass * H
        EP[depth] += mass * phi(C)
        if depth == n - 1:
            return
        for z, (v, sub) in groups.items():
            if len(sub) == 1:
                # deterministic tail: remaining conditional entropies/collisions
                # are all zero / one; recurse to record nodes and contributions.
                rec(sub, depth + 1, v)
            else:
                rec(sub, depth + 1, v)

    rec(D, 0, Z)
    Ea = sum(w * sum(1 for x in d if x != 0) for d, w in D) / Z
    target = Ea * LN1U
    Cfull = sum((w / Z) ** 2 for _, w in D)
    R2 = float(EL.sum() - target)
    Rphi = float(EP.sum() - target)
    RJ = float(np.sum(-np.log(EC)) - target)
    Rfull = float(-math.log(Cfull) - target)
    HminusL = float(EH.sum() - target)
    HPD = float(EH.sum())
    Iq_from_H = (n - r) * LN7 - HPD
    Iq_from_theta = n * LNTHETA - target
    out = {
        "n": n,
        "rank": r,
        "D": len(D),
        "Z": float(Z),
        "Ea": float(Ea),
        "target": float(target),
        "C_full": float(Cfull),
        "R2": R2,
        "R_phi": Rphi,
        "R_J": RJ,
        "R_full": Rfull,
        "HminusL": HminusL,
        "H_PD": HPD,
        "I_q": float(Iq_from_H),
        "I_q_theta_formula": float(Iq_from_theta),
        "I_q_identity_residual": float(Iq_from_H - Iq_from_theta),
        "lnZ_minus_nDelta": float(math.log(Z) - ((n - r) * LN7 - n * LNTHETA)),
        "HminusL_minus_lnZ": float(HminusL - math.log(Z)),
        "EC": [float(x) for x in EC],
        "EH_levels": [float(x) for x in EH],
        "EL_levels": [float(x) for x in EL],
        "Ephi_levels": [float(x) for x in EP],
        "nodes": nodes,
    }
    if check_identity:
        out["identity_ok"] = bool(
            abs(out["I_q_identity_residual"]) < 1e-9
            and abs(out["HminusL_minus_lnZ"]) < 1e-9
            and abs(out["lnZ_minus_nDelta"]) < 1e-9
        )
    return out
