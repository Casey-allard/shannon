"""Second, independent exact computation of M1(4, C5) (and M1(2), M1(3) as calibration).
Different decomposition from enum_cover_c5.py: split coordinates {1,2} | {3,4}.
  cov = sum_{(p3,p4)} c12[A3(p3) ∩ A4(p4)],  c12[X] = |∪_{a in X} tau1(a) x tau2(a)|,
so cov = <c12, m34> with m34[X] = #{(p3,p4): A3(p3) ∩ A4(p4) = X}. Maximise over distinct vectors.
Maps are regenerated here from scratch (maximal maps Z5 -> Ind(C7) with consecutive unions independent).
"""
import itertools, json, sys
import numpy as np
E = {(x, (x + 1) % 7) for x in range(7)} | {((x + 1) % 7, x) for x in range(7)}
def ind(S): return not any((x, y) in E for x in S for y in S)
IND = [frozenset(S) for k in range(4) for S in itertools.combinations(range(7), k) if ind(S)]
def valid(t): return all(ind(t[a] | t[(a + 1) % 5]) for a in range(5))
maps = []
def rec(pref):
    if len(pref) == 5:
        if valid(pref): maps.append(tuple(pref))
        return
    for S in IND:
        if pref and not ind(pref[-1] | S): continue
        rec(pref + [S])
rec([])
def is_max(t):
    for a in range(5):
        for x in range(7):
            if x in t[a]: continue
            u = list(t); u[a] = t[a] | {x}
            if valid(u): return False
    return True
MX = [t for t in maps if is_max(t)]
def Asets(t):  # bitmask over positions for each value i
    return [sum(1 << a for a in range(5) if i in t[a]) for i in range(7)]
AS = [Asets(t) for t in MX]
# c12 vectors (pairs of maps): 32-vector of union sizes
def c_pair(t1, t2):
    out = np.zeros(32, dtype=np.int64)
    boxes = [set(itertools.product(t1[a], t2[a])) for a in range(5)]
    for X in range(32):
        U = set()
        for a in range(5):
            if X >> a & 1: U |= boxes[a]
        out[X] = len(U)
    return out
def m_pair(A3, A4):
    out = np.zeros(32, dtype=np.int64)
    for x in A3:
        for y in A4:
            out[x & y] += 1
    return out
mode = sys.argv[1]
print(json.dumps({"maps": len(maps), "maximal": len(MX)}), flush=True)
if mode == "n2":   # M1(2) = max over (t1,t2) of c12[full]
    print(json.dumps({"n": 2, "M1": int(max(c_pair(a, b)[31] for a in MX for b in MX))}), flush=True)
elif mode == "n3":  # cov = sum_{p3} c12[A3(p3)]
    C = np.unique(np.array([c_pair(a, b) for a in MX for b in MX]), axis=0)
    best = 0
    for A3 in AS:
        best = max(best, int((C[:, A3]).sum(axis=1).max()))
    print(json.dumps({"n": 3, "distinct_c12": len(C), "M1": best}), flush=True)
elif mode == "n4":
    C = np.unique(np.array([c_pair(a, b) for a in MX for b in MX]), axis=0)
    M = np.unique(np.array([m_pair(a, b) for a in AS for b in AS]), axis=0)
    print(json.dumps({"distinct_c12": len(C), "distinct_m34": len(M)}), flush=True)
    best = 0
    for i in range(0, len(C), 2000):
        best = max(best, int((C[i:i + 2000] @ M.T).max()))
    print(json.dumps({"n": 4, "M1": best}), flush=True)
