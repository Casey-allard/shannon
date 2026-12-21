#!/usr/bin/env python3
"""Symmetry orbits and second/higher-order classification of n=2 KKT candidates."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
CAMPAIGN = Path(__file__).resolve().parents[6]
SRC = CAMPAIGN / "runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"


def M_of(s):
    W = np.eye(7) + s * (np.roll(np.eye(7), 1, axis=1) + np.roll(np.eye(7), -1, axis=1))
    return np.kron(W, W)


def transform(S, k1, k2, r1, r2, sw):
    def d(x, k, r):
        xx = (-x if r else x) % 7
        return (xx + k) % 7
    T = []
    for v in S:
        x, y = divmod(v, 7)
        xx = d(x, k1, r1); yy = d(y, k2, r2)
        if sw:
            xx, yy = yy, xx
        T.append(xx * 7 + yy)
    return frozenset(T)


def orbit(S):
    orb = set()
    for k1 in range(7):
        for k2 in range(7):
            for r1 in (0, 1):
                for r2 in (0, 1):
                    for sw in (0, 1):
                        orb.add(transform(S, k1, k2, r1, r2, sw))
    return orb


def find_stabilizer(S):
    S = frozenset(S)
    stab = []
    for k1 in range(7):
        for k2 in range(7):
            for r1 in (0, 1):
                for r2 in (0, 1):
                    for sw in (0, 1):
                        if transform(S, k1, k2, r1, r2, sw) == S:
                            stab.append((k1, k2, r1, r2, sw))
    return stab


def main():
    data = json.loads(SRC.read_text())
    rows = {}
    for sf, s in [(0.56, 0.56), (0.58, 0.58), (0.6, 0.6)]:
        row = min(data, key=lambda r: abs(r["s"] - s))
        p = np.array(row["p"], dtype=float)
        S = frozenset(int(i) for i in np.where(p > 1e-10)[0])
        orb = orbit(S)
        stab = find_stabilizer(S)
        # canonical representative
        canon = min(tuple(sorted(T)) for T in orb)
        # tangent Hessian nullspace and higher order along zero modes
        supp = sorted(S)
        M = M_of(s)
        H = M[np.ix_(supp, supp)]
        m = len(supp)
        ones = np.ones(m) / math.sqrt(m)
        Q = np.eye(m) - np.outer(ones, ones)
        ev, V = np.linalg.eigh(Q @ H @ Q)
        ev_sorted = np.sort(ev)
        # ev includes one zero for ones direction and one more if tangent zero
        zero_modes = []
        for idx in range(m):
            if abs(ev[idx]) < 1e-8 and abs(ev[idx] - 0) < 1e-8:
                # skip the all-ones direction (which is in kernel of Q)
                vec = V[:, idx]
                if np.linalg.norm(Q @ vec) > 1e-6:
                    zero_modes.append(vec)
        # Actually eigenvectors of QH Q include ones with eigenvalue0; filter those in range(Q)
        modes = []
        for idx in range(m):
            vec = V[:, idx]
            if np.linalg.norm(Q @ vec) > 0.5:
                modes.append((ev[idx], vec))
        modes.sort(key=lambda z: z[0])
        # polynomial along null eigenvector(s)
        p_exact = np.array([p[i] for i in supp], dtype=float)
        higher = []
        for lam, vec in modes:
            if abs(lam) < 1e-7:
                # evaluate f(p + t*vec) for small t, normalized? sum vec=0 so simplex stays
                ts = [1e-4, -1e-4, 1e-3, -1e-3]
                vals = []
                for t in ts:
                    q = p_exact + t * vec
                    vals.append((t, float(q @ H @ q) - float(p_exact @ H @ p_exact)))
                # cubic/quartic fit using +/- pairs: odd part coefficient
                odd = (vals[0][1] - vals[1][1]) / 2.0
                even = (vals[0][1] + vals[1][1]) / 2.0
                higher.append({"lambda": float(lam), "cubic_proxy": float(odd / (1e-4 ** 3)),
                               "quadratic_proxy": float(even / (1e-4 ** 2)),
                               "values": vals})
        rows[str(s)] = {
            "support_size": len(S),
            "orbit_size": len(orb),
            "stabilizer_size": len(stab),
            "stabilizer_elements": [list(x) for x in stab],
            "canonical_support": list(canon),
            "tangent_eigenvalues_min5": [float(x) for x in sorted([ev[i] for i in range(m) if np.linalg.norm(Q @ V[:, i]) > 0.5])[:5]],
            "higher_order_zero_modes": higher,
        }
        print("s", s, {k: rows[str(s)][k] for k in
              ("support_size", "orbit_size", "stabilizer_size", "tangent_eigenvalues_min5")}, flush=True)
    # orbit membership comparisons
    keys = list(rows.keys())
    same = {}
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            seti = frozenset(rows[keys[i]]["canonical_support"])
            setj = frozenset(rows[keys[j]]["canonical_support"])
            same[f"{keys[i]}_vs_{keys[j]}"] = bool(seti == setj)
    rows["orbit_equality"] = same
    (OUT / "03_support_orbits_classification.json").write_text(json.dumps(rows, indent=2))
    print("orbit equality", same, flush=True)
    print("wrote", OUT / "03_support_orbits_classification.json")


if __name__ == "__main__":
    main()
