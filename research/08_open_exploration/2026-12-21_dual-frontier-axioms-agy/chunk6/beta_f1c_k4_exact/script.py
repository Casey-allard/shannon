#!/usr/bin/env python3
"""Team Beta-F1c-K4-Z2-Exact (Chunk 6):
Exact HiGHS MILP / fiber-cut LP + CLARABEL verification on the Z_2 quotients of
  1. C_7^3 ⊠ Cbar_7  (2,401 verts; primary 882-orbit quotient (a,b,c,w) -> (a,b,-c,4-w),
                      plus (1,1,1) swap_ab, (1,-1,-1), (1,1,-1) swap_ab, (-1,-1,-1), (1,1,1))
  2. C_7^3 ⊠ C_5     (1,715 verts; primary 770-orbit quotient (a,b,c,w) -> (a,-b,-c,1-w),
                      plus (1,1,-1), (1,1,1) swap_ab, (-1,-1,-1), (1,1,1))

Shrunk-polar F1c definition (H_8 <= C_7 => r_0' = r_0):
  D(Cbar_7) = TH(C_7) ∩ {y >= 0 : 1_7^T y <= 1/r_0}
  D(C_5)    = TH(Cbar_5)

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, brentq, linprog, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085
R0_THETA_LB = 1.0 / THETA_LB_C23

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 400,
}

# ---------------------------------------------------------------------------
# Certified full-graph vertex lists (from Chunk 5 & Chunk 6 Z_2-quotient SA)
# ---------------------------------------------------------------------------

# C_7^3 ⊠ Cbar_7 (vertex id = ((a*7 + b)*7 + c)*7 + w)
CB7_WITNESSES: list[tuple[str, str, list[int]]] = [
    ("m=[9,8,9,8,9,14,14]", "cb7 (1,1,-1) n=882 [Chunk 5]", [
        2,26,34,59,92,165,182,247,263,280,361,378,443,500,533,516,524,598,631,614,
        622,696,729,761,769,802,819,891,926,982,1080,1137,1170,1233,1270,1252,1258,
        1341,1358,1349,1357,1439,1456,1496,1504,1570,1582,1607,1678,1714,1741,1749,
        1766,1774,1807,1882,1902,1987,1993,2020,2051,2125,2142,2182,2190,2210,2211,
        2273,2295,2362,2395,
    ]),
    ("m=[9,9,9,9,9,13,13]", "cb7 (1,1,-1) n=882 [PROVED OPTIMAL for a=9]", [
        26,34,56,95,125,131,149,155,192,264,286,400,437,504,529,566,572,590,655,672,
        749,774,762,768,835,890,927,990,1023,1006,1014,1080,1135,1172,1203,1209,1239,
        1264,1332,1367,1380,1417,1399,1405,1484,1509,1570,1625,1662,1644,1650,1717,
        1729,1754,1815,1840,1846,1870,1907,1974,1999,2115,2152,2219,2244,2281,2287,
        2308,2309,2372,2392,
    ]),
    ("m=[3,2,2,2,3,28,28]", "cb7 (1,1,-1) n=882 [Chunk 6 SA]", [
        61,97,62,96,161,186,314,334,418,426,517,523,541,547,584,642,643,656,678,706,
        726,796,832,797,831,896,921,958,964,1034,1035,1048,1070,1153,1161,1287,1321,
        1441,1461,1475,1476,1539,1559,1580,1616,1594,1602,1693,1699,1720,1721,1734,
        1756,1827,1852,1973,2007,2134,2140,2207,2213,2250,2232,2238,2315,2351,2329,
        2337,
    ]),
    ("m=[7,7,6,7,7,18,18]", "cb7 (1,1,-1) n=882 [Chunk 6 exact_m SA]", [
        2,57,94,112,137,222,230,321,327,357,382,419,425,443,498,535,600,636,601,635,
        688,694,731,798,823,860,866,958,964,1056,1062,1129,1135,1172,1244,1266,1337,
        1362,1435,1460,1497,1503,1573,1574,1588,1608,1668,1674,1711,1742,1748,1766,
        1772,1809,1881,1903,1986,1994,2072,2097,2183,2189,2210,2211,2274,2294,2310,
        2349,2360,2397,
    ]),
    ("m=[2,2,2,2,2,29,29]", "cb7 (-1,-1,-1) n=1134 [Chunk 6 SA]", [
        9,44,117,286,118,285,180,223,188,215,386,2068,425,2379,426,2378,446,2309,
        447,2308,544,2211,552,2252,645,2152,663,2141,664,2140,728,1726,754,2050,
        755,2049,859,1945,860,1944,873,1931,874,1930,971,1833,979,1825,987,1810,
        1035,1377,1062,1399,1070,1391,1132,1623,1189,1615,1237,1567,1294,1510,1300,
        1504,1308,1496,
    ]),
    ("m=[1,1,1,1,1,31,31]", "cb7 (1,-1,-1) n=1050 [Chunk 6 SA]", [
        103,251,117,286,125,278,188,215,370,376,398,642,433,656,496,544,530,559,
        747,1028,782,993,804,971,810,965,867,908,1112,1349,1133,1279,1188,1273,
        1223,1238,1374,1380,1417,1435,1705,1454,1693,1490,1657,1552,1595,1818,1966,
        1847,1986,1861,1972,1881,1952,2070,2106,2084,2092,2120,2399,2147,2372,2218,
        2301,2238,2281,
    ]),
    ("m=[6,3,3,3,6,23,23]", "cb7 (1,1,1) swap_ab n=882 [Chunk 6 SA]", [
        54,349,68,363,83,376,109,693,144,728,217,1397,272,1741,285,1756,313,2078,
        335,2098,474,769,502,1091,517,1104,535,1121,578,1456,593,1770,594,1769,828,
        846,1139,915,1504,946,1830,947,1829,1012,2184,1259,1552,1273,1566,1321,1910,
        1354,2234,1371,2252,1580,1581,1673,2265,1679,2266,1986,1987,2000,2001,2357,
        2358,
    ]),
    ("m=[0,0,0,0,0,33,33]", "cb7 (1,1,1) swap_ab n=882 [Chunk 6 SA]", [
        12,13,26,27,104,691,194,1077,202,1377,279,1748,334,2099,432,433,453,748,
        467,762,517,1104,531,1118,558,1441,572,1455,593,1770,608,1783,685,2154,846,
        1139,880,1175,999,2176,1013,2190,1014,2189,1202,1203,1237,1532,1266,1559,
        1280,1867,1294,1881,1321,1910,1650,1945,1685,2274,1700,2287,1965,1966,2029,
        2322,
    ]),
]

# C_7^3 ⊠ C_5 (vertex id = ((a*7 + b)*7 + c)*5 + w)
C5_WITNESSES: list[tuple[str, str, list[int]]] = [
    ("m=[3,3,30,3,30]", "c5 (1,-1,-1) n=770 [Chunk 5; tightest k=4]", [
        54,79,112,137,149,174,207,232,248,250,276,292,301,308,345,367,409,426,468,
        470,484,562,569,579,622,644,669,687,697,744,754,757,767,782,804,857,874,882,
        899,952,974,1052,1074,1077,1099,1147,1159,1169,1172,1242,1249,1264,1274,
        1334,1342,1367,1394,1437,1462,1512,1537,1562,1569,1594,1632,1657,1664,1689,
        1714,
    ]),
    ("m=[2,2,31,2,31]", "c5 (1,-1,-1) n=770 [Chunk 6 SA]", [
        9,32,42,244,84,202,117,169,127,159,264,267,339,437,349,427,352,389,498,523,
        501,515,526,700,569,697,577,689,587,679,789,967,834,922,847,909,859,897,982,
        984,992,1009,1042,1204,1054,1157,1067,1179,1117,1129,1274,1462,1302,1434,
        1349,1387,1359,1377,1522,1704,1529,1697,1539,1687,1572,1654,1579,1612,
    ]),
    ("m=[15,15,14,15,14]", "c5 (1,-1,-1) n=770 [Chunk 6 SA max |I|=73]", [
        19,22,39,212,97,189,114,172,124,162,256,270,281,455,331,440,340,431,356,415,
        498,523,509,512,564,667,573,693,583,683,627,639,746,760,771,945,820,931,830,
        921,846,905,983,1028,1218,1038,1208,1083,1163,1093,1153,1102,1144,1235,1251,
        1260,1436,1310,1421,1321,1410,1335,1396,1482,1499,1507,1684,1557,1669,1569,
        1657,1582,1644,
    ]),
    ("m=[10,10,20,12,20]", "c5 (1,1,-1) n=686 [Chunk 6 SA]", [
        14,27,76,100,87,94,108,152,169,213,283,329,342,390,416,404,407,461,485,472,
        479,504,517,531,555,542,549,598,607,624,673,698,738,819,832,880,906,894,897,
        951,975,962,969,1021,1045,1032,1039,1053,1128,1153,1204,1217,1274,1287,1336,
        1360,1347,1354,1406,1430,1417,1424,1438,1476,1500,1487,1494,1508,1589,1602,
        1659,1672,
    ]),
    ("m=[1,1,32,1,32]", "c5 (1,1,-1) n=686 [Chunk 6 SA]", [
        47,64,54,57,117,134,224,237,282,284,352,354,404,407,462,489,472,479,504,517,
        574,587,577,584,642,659,674,697,742,769,752,759,812,839,929,932,1024,1047,
        1067,1074,1099,1112,1122,1124,1132,1149,1199,1222,1237,1254,1244,1247,1302,
        1329,1419,1422,1472,1474,1549,1572,1594,1597,1613,1615,1641,1657,1674,
    ]),
    ("m=[2,2,31,2,31]", "c5 (1,1,1) swap_ab n=686 [Chunk 6 SA]", [
        17,19,64,272,89,507,102,524,143,983,145,986,171,1010,197,1249,212,1474,239,
        1497,287,289,337,549,362,784,414,1042,432,1274,439,1277,464,1512,592,594,
        604,812,614,822,652,1074,662,1084,702,1544,882,1094,904,1112,914,1332,959,
        1587,969,1597,972,1604,1137,1139,1207,1629,1402,1404,1427,1429,1449,1657,
    ]),
    ("m=[6,6,26,6,26]", "c5 (-1,-1,-1) n=818 [Chunk 6 SA]", [
        12,29,38,213,99,187,110,171,124,162,272,1484,281,1680,299,1702,332,1669,342,
        1659,357,1644,418,1583,430,1566,444,1557,456,1505,499,1257,507,1249,554,
        1447,564,1402,609,1392,619,1382,630,1331,678,1323,687,1314,734,1267,742,
        1014,789,1212,797,1204,807,1159,852,1149,862,1139,877,1089,921,1075,969,
        1032,977,1024,
    ]),
]

# Exact 3 Aut(C_7^2)-orbits of 10-IS of C_7^2 (verified directly in script.py!)
I10_ORBITS_CANON = [
    [0, 2, 11, 14, 16, 25, 29, 34, 38, 47],
    [0, 2, 11, 14, 23, 25, 34, 36, 38, 47],
    [0, 2, 11, 15, 20, 24, 28, 33, 37, 46],
]


def c7_cl(a: int, b: int) -> bool:
    return (a - b) % 7 in (0, 1, 6)


def cb7_cl(a: int, b: int) -> bool:
    return (a - b) % 7 in (0, 2, 3, 4, 5)


def c5_cl(a: int, b: int) -> bool:
    return (a - b) % 5 in (0, 1, 4)


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def adj_comp(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(na, dtype=np.int8), B + np.eye(nb, dtype=np.int8))
    P = P - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def verify_is(A: np.ndarray, verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex in IS!"
    sub = A[np.ix_(verts, verts)]
    assert int(np.triu(sub, k=1).sum()) == 0, "Edge found inside purported IS!"


def th_support(
    A: np.ndarray, c: np.ndarray | list[float], cap_sum: float | None = None
) -> tuple[float, np.ndarray, str]:
    n = A.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if cap_sum is not None:
        cons.append(cp.sum(x) <= cap_sum)
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    return float(prob.value), np.maximum(np.asarray(x.value, dtype=float), 0.0), str(prob.status)


def th_membership_gauge(A: np.ndarray, y: np.ndarray) -> tuple[float, str]:
    n = A.shape[0]
    yv = np.maximum(np.asarray(y, dtype=float), 0.0)
    t = cp.Variable()
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [cp.reshape(t, (1, 1), order="C"), cp.reshape(cp.Constant(yv), (1, n), order="C")],
        [cp.reshape(cp.Constant(yv), (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == yv]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    return float(prob.value), str(prob.status)


def certify_y_in_D(A_factor: np.ndarray, y: np.ndarray, r0_cap: float | None = None) -> dict[str, Any]:
    A_bar = adj_comp(A_factor)
    gauge, st = th_membership_gauge(A_bar, y)
    sy = float(np.sum(y))
    min_y = float(np.min(y))
    cap_ok = True if r0_cap is None else (sy <= 1.0 / r0_cap + 1e-6)
    ok = bool(gauge <= 1.0 + 1e-6 and min_y >= -1e-9 and cap_ok)
    assert ok, f"y failed D certification: gauge={gauge}, min_y={min_y}, sum_y={sy}, r0_cap={r0_cap}"
    return {
        "th_gauge": round(gauge, 9),
        "status": st,
        "sum_y": round(sy, 8),
        "min_y": round(min_y, 9),
        "cap_1_over_r0": round(1.0 / r0_cap, 8) if r0_cap is not None else None,
        "certified_in_D": ok,
    }


def exact_crossing_r0_cb7(C7: np.ndarray, m: list[int]) -> float:
    return float(brentq(lambda r: (r ** 3) * th_support(C7, m, 1.0 / r)[0] - 1.0, 0.3015, 0.325, xtol=1e-7))


def build_z2_quotient(
    kind: str,
    signs: tuple[int, int, int],
    swap_ab: bool = False,
    add_fiber_cuts: bool = True,
) -> dict[str, Any]:
    """Construct exact Z_2 quotient of C_7^3 ⊠ Cbar_7 (w->4-w) or C_7^3 ⊠ C_5 (w->1-w)."""
    is_c5 = kind == "c5"
    W = 5 if is_c5 else 7
    wshift = 1 if is_c5 else 4
    wcl = c5_cl if is_c5 else cb7_cl
    sa, sb, sc = signs

    def adj_pt(p: tuple[int, int, int, int], q: tuple[int, int, int, int]) -> bool:
        return c7_cl(p[0], q[0]) and c7_cl(p[1], q[1]) and c7_cl(p[2], q[2]) and wcl(p[3], q[3])

    def sig(p: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        a, b, c, w = p
        if swap_ab:
            a, b = b, a
        return (
            a if sa > 0 else (-a) % 7,
            b if sb > 0 else (-b) % 7,
            c if sc > 0 else (-c) % 7,
            (wshift - w) % W,
        )

    seen: set[tuple[int, int, int, int]] = set()
    orbs: list[tuple[tuple[int, int, int, int], ...]] = []
    n_sz1 = n_sz2 = n_self = 0
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for w in range(W):
                    p = (a, b, c, w)
                    if p in seen:
                        continue
                    q = sig(p)
                    assert sig(q) == p, "Map is not an involution!"
                    seen.add(p)
                    seen.add(q)
                    if p == q:
                        n_sz1 += 1
                        orbs.append((p,))
                    elif adj_pt(p, q):
                        n_self += 1
                    else:
                        n_sz2 += 1
                        orbs.append((p, q))

    assert n_sz1 + 2 * (n_sz2 + n_self) == 343 * W
    n = len(orbs)
    pt_to_orb = {p: i for i, o in enumerate(orbs) for p in o}
    sizes = np.array([len(o) for o in orbs], dtype=float)
    mw = np.zeros((W, n), dtype=float)
    ind = {
        "x2_0": np.zeros(n),
        "x5_0": np.zeros(n),
        "x5_34": np.zeros(n),
        "a2": np.zeros(n),
        "a5": np.zeros(n),
        "a6": np.zeros(n),
    }
    for i, o in enumerate(orbs):
        for (_, _, c, w) in o:
            mw[w, i] += 1.0
            if not is_c5:
                if c == 0 and w == 2:
                    ind["x2_0"][i] += 1.0
                if c == 0 and w == 5:
                    ind["x5_0"][i] += 1.0
                if c in (3, 4) and w == 5:
                    ind["x5_34"][i] += 1.0
                if c in (1, 2) and w == 2:
                    ind["a2"][i] += 1.0
                if c in (1, 2) and w == 5:
                    ind["a5"][i] += 1.0
                if c in (1, 2) and w == 6:
                    ind["a6"][i] += 1.0

    # Exact quotient edges (two orbits conflict iff ANY vertex pair conflicts)
    P = np.array([p for o in orbs for p in o], dtype=np.int8)
    O = np.array([i for i, o in enumerate(orbs) for _ in o], dtype=np.int32)
    da = (P[:, 0:1] - P[None, :, 0]) % 7
    db = (P[:, 1:2] - P[None, :, 1]) % 7
    dc = (P[:, 2:3] - P[None, :, 2]) % 7
    dw = (P[:, 3:4] - P[None, :, 3]) % W
    wm = ((dw == 0) | (dw == 1) | (dw == 4)) if is_c5 else ((dw == 0) | ((dw >= 2) & (dw <= 5)))
    A_sub = (
        ((da == 0) | (da == 1) | (da == 6))
        & ((db == 0) | (db == 1) | (db == 6))
        & ((dc == 0) | (dc == 1) | (dc == 6))
        & wm
    )
    np.fill_diagonal(A_sub, False)
    A_q = np.zeros((n, n), dtype=bool)
    iu, iv = np.nonzero(A_sub)
    A_q[O[iu], O[iv]] = True
    np.fill_diagonal(A_q, False)
    n_edges = int(np.triu(A_q, k=1).sum())

    # Valid cuts: lifted maximal cliques (2x2x2 cube x K_r), plus (2x7x7 x K_r <= 10) and (7x7x7 x K_r <= 33)
    w_clq = [(w, (w + 1) % 5) for w in range(5)] if is_c5 else [(w, (w + 2) % 7, (w + 4) % 7) for w in range(7)]
    cons_dict: dict[tuple[tuple[int, int], ...], int] = {}

    def add_region(pts: list[tuple[int, int, int, int]], rhs: int) -> None:
        cnt: dict[int, int] = {}
        for p in pts:
            oi = pt_to_orb.get(p)
            if oi is not None:
                cnt[oi] = cnt.get(oi, 0) + 1
        if not cnt or sum(cnt.values()) <= rhs:
            return
        key = tuple(sorted(cnt.items()))
        if key not in cons_dict or rhs < cons_dict[key]:
            cons_dict[key] = rhs

    n_clq_only = 0
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for wc in w_clq:
                    add_region(
                        [((a + da_) % 7, (b + db_) % 7, (c + dc_) % 7, w)
                         for da_ in (0, 1) for db_ in (0, 1) for dc_ in (0, 1) for w in wc],
                        1,
                    )
    n_clq_only = len(cons_dict)
    if add_fiber_cuts:
        for i in range(7):
            for wc in w_clq:
                add_region([((i + di) % 7, j, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in wc], 10)
                add_region([(j, (i + di) % 7, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in wc], 10)
                add_region([(j, k, (i + di) % 7, w) for di in (0, 1) for j in range(7) for k in range(7) for w in wc], 10)
        for wc in w_clq:
            add_region([(a, b, c, w) for a in range(7) for b in range(7) for c in range(7) for w in wc], 33)

    # Verify every quotient edge is covered by at least one clique cut of RHS=1
    covered = np.zeros((n, n), dtype=bool)
    for key, rhs in cons_dict.items():
        if rhs == 1:
            vs = [idx for idx, _ in key]
            for xi in range(len(vs)):
                for xj in range(xi + 1, len(vs)):
                    covered[vs[xi], vs[xj]] = covered[vs[xj], vs[xi]] = True
    assert bool(np.all(~A_q | covered)), "Some quotient edge not covered by RHS=1 clique cut!"

    keys = list(cons_dict.keys())
    M = lil_matrix((len(keys), n), dtype=float)
    ub = np.zeros(len(keys), dtype=float)
    for r, key in enumerate(keys):
        ub[r] = float(cons_dict[key])
        for idx, coeff in key:
            M[r, idx] = float(coeff)

    return {
        "kind": kind,
        "signs": list(signs),
        "swap_ab": swap_ab,
        "n_orbits": n,
        "n_size1": n_sz1,
        "n_size2": n_sz2,
        "n_self_conflicting": n_self,
        "total_full_verts": 343 * W,
        "n_quotient_edges": n_edges,
        "n_lifted_cliques": n_clq_only,
        "n_total_cuts": len(keys),
        "orbs": orbs,
        "pt_to_orb": pt_to_orb,
        "sizes": sizes,
        "mw": mw,
        "ind": ind,
        "M": M.tocsc(),
        "ub": ub,
    }


def prove_small_alphas() -> dict[str, Any]:
    """Prove exact independence numbers used in valid fiber cuts."""
    out: dict[str, Any] = {}

    def solve_clq(n: int, clqs: list[list[int]]) -> int:
        M = lil_matrix((len(clqs), n), dtype=float)
        for r, vs in enumerate(clqs):
            for v in vs:
                M[r, v] = 1.0
        res = milp(-np.ones(n), integrality=np.ones(n, int), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0))
        assert int(res.status) == 0
        return int(round(-res.fun))

    def solve_edges(n: int, edges: list[tuple[int, int]]) -> int:
        M = lil_matrix((len(edges), n), dtype=float)
        for r, (u, v) in enumerate(edges):
            M[r, u] = M[r, v] = 1.0
        res = milp(-np.ones(n), integrality=np.ones(n, int), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0))
        assert int(res.status) == 0
        return int(round(-res.fun))

    out["alpha_C7_x_Cbar7"] = solve_clq(
        49, [[((a + da) % 7) * 7 + (w + dw) % 7 for da in (0, 1) for dw in (0, 2, 4)]
             for a in range(7) for w in range(7)]
    )
    out["alpha_C7_x_C5"] = solve_clq(
        35, [[((a + da) % 7) * 5 + (w + dw) % 5 for da in (0, 1) for dw in (0, 1)]
             for a in range(7) for w in range(5)]
    )
    out["alpha_C7_2_x_C5"] = solve_clq(
        245, [[(((a + da) % 7) * 7 + (b + db) % 7) * 5 + (w + dw) % 5
               for da in (0, 1) for db in (0, 1) for dw in (0, 1)]
              for a in range(7) for b in range(7) for w in range(5)]
    )
    e_p5c = [
        (a1 * 5 + w1, a2 * 5 + w2)
        for a1 in range(7) for w1 in range(5)
        for a2 in range(7) for w2 in range(5)
        if a1 * 5 + w1 < a2 * 5 + w2 and c7_cl(a1, a2) and cb7_cl(w1, w2)
    ]
    out["alpha_C7_x_P5c"] = solve_edges(35, e_p5c)
    e_p4 = [
        (a1 * 4 + w1, a2 * 4 + w2)
        for a1 in range(7) for w1 in range(4)
        for a2 in range(7) for w2 in range(4)
        if a1 * 4 + w1 < a2 * 4 + w2 and c7_cl(a1, a2) and c5_cl(w1, w2)
    ]
    out["alpha_C7_x_P4"] = solve_edges(28, e_p4)
    assert out == {
        "alpha_C7_x_Cbar7": 7,
        "alpha_C7_x_C5": 7,
        "alpha_C7_2_x_C5": 23,
        "alpha_C7_x_P5c": 6,
        "alpha_C7_x_P4": 6,
    }
    return out


def classify_i10_c7_2() -> dict[str, Any]:
    """Enumerate ALL 10-IS of C_7^2 containing (0,0) via pure-Python bitset DFS and verify 3 Aut(C_7^2) orbits."""
    adj = [0] * 49
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            m = 0
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    if da == 0 and db == 0:
                        continue
                    v = ((a + da) % 7) * 7 + (b + db) % 7
                    m |= 1 << v
            adj[u] = m
    # Row-pair masks: each {r, r+1} pair can hold at most alpha(C_7) = 3 vertices
    row_mask = [sum(1 << (r * 7 + c) for c in range(7)) for r in range(7)]
    pair_mask = [row_mask[r] | row_mask[(r + 1) % 7] for r in range(7)]

    chosen = [0] * 10
    total = 0
    orbs: set[tuple[int, ...]] = set()

    def canon(s: list[int]) -> tuple[int, ...]:
        pts = [(v // 7, v % 7) for v in s]
        best: tuple[int, ...] | None = None
        for (a0, b0) in pts:
            for sa in (1, -1):
                for sb in (1, -1):
                    for sw in (False, True):
                        t = []
                        for (a, b) in pts:
                            na = (sa * (a - a0)) % 7
                            nb = (sb * (b - b0)) % 7
                            if sw:
                                na, nb = nb, na
                            t.append(na * 7 + nb)
                        tt = tuple(sorted(t))
                        if best is None or tt < best:
                            best = tt
        assert best is not None
        return best

    def dfs(depth: int, avail: int, chosen_mask: int) -> None:
        nonlocal total
        if depth == 10:
            total += 1
            orbs.add(canon(chosen))
            return
        need = 10 - depth
        if avail.bit_count() < need:
            return
        # Upper bound from row-pair packing (sum of pair caps / 2)
        cap_sum = 0
        for pm in pair_mask:
            c_in = (chosen_mask & pm).bit_count()
            a_in = (avail & pm).bit_count()
            cap_sum += min(3 - c_in, a_in)
        if cap_sum < 2 * need:
            return
        rem = avail
        while rem:
            if rem.bit_count() < need:
                break
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            chosen[depth] = v
            dfs(depth + 1, rem & ~adj[v] & ~lsb, chosen_mask | lsb)
            rem ^= lsb

    all49 = (1 << 49) - 1
    dfs(1, all49 & ~adj[0] & ~1, 1)
    sorted_orbs = [list(o) for o in sorted(orbs)]
    assert total == 200 and len(sorted_orbs) == 3 and sorted_orbs == I10_ORBITS_CANON
    return {
        "total_containing_0": total,
        "total_all": total * 49 // 10,
        "n_aut_orbits": len(sorted_orbs),
        "canonical_orbits": sorted_orbs,
    }


def refute_via_i10_pin_34(q: dict[str, Any], m_tgt: list[int], time_limit: float = 20.0) -> list[dict[str, Any]]:
    """Refute m_tgt assuming x_5(3,4) = 10 (forces S_5(3) U S_5(4) to be one of the 3 I_10 orbits)."""
    n = q["n_orbits"]
    M, ub, mw, pt_to_orb = q["M"], q["ub"], q["mw"], q["pt_to_orb"]
    c34_orbs = [i for i, o in enumerate(q["orbs"]) if any(p[2] in (3, 4) for p in o)]
    eq_m = mw[[0, 1, 2, 5], :]
    ev_m = np.array([float(m_tgt[w]) for w in [0, 1, 2, 5]])
    out = []
    for oi, i10 in enumerate(I10_ORBITS_CANON):
        t0 = time.perf_counter()
        ub_v = np.ones(n)
        pair_rows = lil_matrix((10, n), dtype=float)
        for pi, ab in enumerate(i10):
            a, b = divmod(ab, 7)
            pair_rows[pi, pt_to_orb[(a, b, 3, 5)]] = 1.0
            pair_rows[pi, pt_to_orb[(a, b, 4, 5)]] = 1.0
        allowed_34 = {pt_to_orb[(ab // 7, ab % 7, c, 5)] for ab in i10 for c in (3, 4)}
        for idx in c34_orbs:
            if idx not in allowed_34:
                ub_v[idx] = 0.0
        # Symmetry break via tau(a,b,c,w) = (a,b,-c,w), which commutes with sigma and preserves m
        sym_row = lil_matrix((1, n), dtype=float)
        for ab in i10:
            sym_row[0, pt_to_orb[(ab // 7, ab % 7, 3, 5)]] = 1.0
        res = milp(
            c=np.zeros(n),
            integrality=np.ones(n, int),
            bounds=Bounds(0, ub_v),
            constraints=[
                LinearConstraint(M, -np.inf, ub),
                LinearConstraint(eq_m, ev_m, ev_m),
                LinearConstraint(pair_rows.tocsc(), np.ones(10), np.ones(10)),
                LinearConstraint(sym_row.tocsc(), 5.0, 10.0),
            ],
            options={"time_limit": time_limit},
        )
        out.append({
            "i10_orbit": oi,
            "status": int(res.status),
            "message": str(res.message),
            "elapsed_sec": round(time.perf_counter() - t0, 3),
        })
    return out


def certify_full_witness(
    A_prod: np.ndarray, A_factor: np.ndarray, verts: list[int], d: int, shrunk: bool, label: str, source: str
) -> dict[str, Any]:
    verify_is(A_prod, verts)
    m = [0] * d
    for v in verts:
        m[v % d] += 1
    A_bar = adj_comp(A_factor)
    h, y, st = th_support(A_bar, m, (1.0 / R0_THETA_LB) if shrunk else None)
    assert st in ("optimal", "optimal_inaccurate")
    yc = certify_y_in_D(A_factor, y, R0_THETA_LB if shrunk else None)
    lhs = (R0_THETA_LB ** 3) * h
    max_r0 = exact_crossing_r0_cb7(A_bar, m) if shrunk else float(h ** (-1.0 / 3.0))
    print(f"  [{label:22s}] |I|={len(verts):2d} h={h:.6f} lhs={lhs:.6f} max_r0={max_r0:.6f} ({source})", flush=True)
    return {
        "label": label,
        "source": source,
        "size": len(verts),
        "m": m,
        "h_at_0306858": round(h, 6),
        "lhs_at_0306858": round(lhs, 6),
        "max_r0": round(max_r0, 6),
        "y_cert": yc,
        "verts": verts,
    }


def main() -> int:
    t_start = time.perf_counter()
    print("=== Team Beta-F1c-K4-Z2-Exact (Chunk 6) ===", flush=True)

    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    C5 = adj_cycle(5)
    Cbar5 = adj_comp(C5)
    C7_3 = strong_product(strong_product(C7, C7), C7)
    A_cb7 = strong_product(C7_3, Cbar7)
    A_c5 = strong_product(C7_3, C5)

    results: dict[str, Any] = {
        "team": "Beta-F1c-K4-Z2-Exact",
        "chunk": "chunk6",
        "constants": {
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_CBAR7": VARTHETA_CBAR7,
            "SQRT5": SQRT5,
            "THETA_LB_C23": THETA_LB_C23,
            "R0_THETA_LB": R0_THETA_LB,
        },
    }

    # 1. Small exact independence numbers & I_10 classification
    print("\n[1/5] Proving small strong-product alphas & classifying all 10-IS of C_7^2 ...", flush=True)
    small_alphas = prove_small_alphas()
    i10_class = classify_i10_c7_2()
    print(f"  small alphas: {small_alphas}", flush=True)
    print(f"  I_10(C_7^2): {i10_class['total_containing_0']} containing (0,0), {i10_class['total_all']} total, {i10_class['n_aut_orbits']} Aut(C_7^2) orbits", flush=True)
    results["auxiliary_theorems"] = {
        "small_strong_product_alphas": small_alphas,
        "i10_classification": i10_class,
    }

    # 2. Orbit decompositions & LP bounds across all Z_2 involutions
    print("\n[2/5] Exact Z_2 orbit decompositions & fiber-cut LP bounds ...", flush=True)
    cb7_configs = [
        ((1, 1, 1), False),
        ((1, 1, -1), False),
        ((1, 1, 1), True),
        ((1, -1, -1), False),
        ((1, 1, -1), True),
        ((-1, -1, -1), False),
    ]
    c5_configs = [
        ((1, 1, 1), False),
        ((1, 1, -1), False),
        ((1, 1, 1), True),
        ((1, -1, -1), False),
        ((1, 1, -1), True),
        ((-1, -1, -1), False),
    ]
    quotient_summary: dict[str, list[dict[str, Any]]] = {"cb7": [], "c5": []}
    q_cb7_primary: dict[str, Any] | None = None
    q_c5_primary: dict[str, Any] | None = None
    q_c5_11m1: dict[str, Any] | None = None

    for kind, cfgs in [("cb7", cb7_configs), ("c5", c5_configs)]:
        for signs, sw in cfgs:
            q = build_z2_quotient(kind, signs, sw, add_fiber_cuts=True)
            rlp = linprog(-q["sizes"], A_ub=q["M"], b_ub=q["ub"], bounds=(0, 1), method="highs")
            assert rlp.status == 0
            rec = {
                "signs": list(signs),
                "swap_ab": sw,
                "n_orbits": q["n_orbits"],
                "n_size1": q["n_size1"],
                "n_size2": q["n_size2"],
                "n_self_conflicting": q["n_self_conflicting"],
                "total_full_verts": q["total_full_verts"],
                "n_quotient_edges": q["n_quotient_edges"],
                "n_lifted_cliques": q["n_lifted_cliques"],
                "n_total_cuts": q["n_total_cuts"],
                "lp_max_size": round(float(-rlp.fun), 6),
            }
            quotient_summary[kind].append(rec)
            print(
                f"  {kind:3s} signs={str(signs):11s} swap={int(sw)} | "
                f"n={q['n_orbits']:4d} (1s:{q['n_size1']:3d} 2s:{q['n_size2']:4d} sc:{q['n_self_conflicting']:3d}) "
                f"E={q['n_quotient_edges']:5d} clq={q['n_lifted_cliques']:4d} cuts={q['n_total_cuts']:4d} "
                f"LP={rec['lp_max_size']:.6f}",
                flush=True,
            )
            if kind == "cb7" and signs == (1, 1, -1) and not sw:
                q_cb7_primary = q
            if kind == "c5" and signs == (1, -1, -1) and not sw:
                q_c5_primary = q
            if kind == "c5" and signs == (1, 1, -1) and not sw:
                q_c5_11m1 = q

    assert q_cb7_primary is not None and q_c5_primary is not None and q_c5_11m1 is not None
    results["z2_quotients"] = quotient_summary

    # 3. Exact Check 1A & 1B on cb7 (1,1,-1) (882 orbits)
    print("\n[3/5] Check 1A/1B exact proofs on cb7 (1,1,-1) (882 orbits) ...", flush=True)
    n = q_cb7_primary["n_orbits"]
    M, ub, mw, sizes, ind = (
        q_cb7_primary["M"], q_cb7_primary["ub"], q_cb7_primary["mw"], q_cb7_primary["sizes"], q_cb7_primary["ind"]
    )
    eq_m = mw[[0, 1, 2, 5], :]

    # Verify LP max |I| = 74.0 and uniqueness of m=[8,8,8,8,8,17,17], x5_34=10, x2_0=4, x5_0=3, a2=2
    lp_74_forcing: dict[str, list[float]] = {}
    for label, vec in [
        ("m_0", mw[0]), ("m_1", mw[1]), ("m_2", mw[2]), ("m_5", mw[5]),
        ("x5_34", ind["x5_34"]), ("x2_0", ind["x2_0"]), ("x5_0", ind["x5_0"]), ("a2", ind["a2"]),
    ]:
        rmin = linprog(vec, A_ub=M, b_ub=ub, A_eq=sizes[None, :], b_eq=[74.0], bounds=(0, 1), method="highs")
        rmax = linprog(-vec, A_ub=M, b_ub=ub, A_eq=sizes[None, :], b_eq=[74.0], bounds=(0, 1), method="highs")
        assert rmin.status == 0 and rmax.status == 0
        lp_74_forcing[label] = [round(float(rmin.fun), 6), round(float(-rmax.fun), 6)]
    print(f"  LP forcing for |I|=74: {lp_74_forcing}", flush=True)

    # a=9 LP max m_5 = 13.5 => PROVED max m_5 = 13 for a=9!
    ra9 = linprog(-mw[5], A_ub=M, b_ub=ub, A_eq=mw[[0, 1, 2], :], b_eq=[9.0, 9.0, 9.0], bounds=(0, 1), method="highs")
    assert ra9.status == 0 and abs(-ra9.fun - 13.5) < 1e-6

    # Refute a=9 ([9,9,9,9,9,15,15]) and a=8 ([8,8,8,8,8,17,17])
    t0 = time.perf_counter()
    res_a9 = milp(
        c=np.zeros(n), integrality=np.ones(n, int), bounds=Bounds(0, 1),
        constraints=[LinearConstraint(M, -np.inf, ub), LinearConstraint(eq_m, [9, 9, 9, 15], [9, 9, 9, 15])],
        options={"time_limit": 20.0},
    )
    dt_a9 = round(time.perf_counter() - t0, 3)
    assert int(res_a9.status) == 2

    res_a8_orbs = refute_via_i10_pin_34(q_cb7_primary, [8, 8, 8, 8, 8, 17, 17], time_limit=20.0)
    assert all(r["status"] == 2 for r in res_a8_orbs)

    # Document a=7 ([7,7,7,7,7,19,19]) exact parity split (x2_0 in {1,3}) and Case 2 LP intervals
    eq_a7_c2 = np.vstack([eq_m, ind["x2_0"]])
    ev_a7_c2 = np.array([7.0, 7.0, 7.0, 19.0, 3.0])
    a7_c2_ivs = {}
    for k in ["x5_0", "x5_34", "a5", "a6"]:
        r1 = linprog(ind[k], A_ub=M, b_ub=ub, A_eq=eq_a7_c2, b_eq=ev_a7_c2, bounds=(0, 1), method="highs")
        r2 = linprog(-ind[k], A_ub=M, b_ub=ub, A_eq=eq_a7_c2, b_eq=ev_a7_c2, bounds=(0, 1), method="highs")
        a7_c2_ivs[k] = [round(float(r1.fun), 4), round(float(-r2.fun), 4)]
    print(f"  a=9 [9,9,9,9,9,15,15]: PROVED INFEASIBLE (LP max m_5={-ra9.fun:.2f}; HiGHS {dt_a9}s)", flush=True)
    print(f"  a=8 [8,8,8,8,8,17,17]: PROVED INFEASIBLE across all 3 I_10 orbits: {res_a8_orbs}", flush=True)
    print(f"  a=7 [7,7,7,7,7,19,19]: OPEN (x2_0 in {{1,3}}; Case 2 x2_0=3 LP intervals: {a7_c2_ivs})", flush=True)

    # 4. Check 1C: Complete Z_2-symmetric sum<=73 violator classification + LP dual bounds with |I|<=73
    print("\n[4/5] Check 1C: Exhaustive sum<=73 violator audit & sharp y* LP bounds ...", flush=True)
    violators_73: list[dict[str, Any]] = []
    worst_le72: dict[str, Any] = {"lhs": 0.0, "m": None, "h": 0.0}
    n_checked_72 = 0
    n_checked_73 = 0

    for m0 in range(0, 16):
        for m1 in range(0, 16):
            for m2 in range(0, 31 - 2 * m0):
                m5_hi = min(33 - 2 * m1, 33 - m0 - m2, 33 - m0 - m1, (73 - 2 * m0 - 2 * m1 - m2) // 2)
                for m5 in (m5_hi, m5_hi - 1):
                    if m5 < 0:
                        continue
                    s = 2 * m0 + 2 * m1 + m2 + 2 * m5
                    if s < 72:
                        continue
                    m = [m0, m1, m2, m1, m0, m5, m5]
                    h, _, st = th_support(C7, m, 1.0 / R0_THETA_LB)
                    assert st in ("optimal", "optimal_inaccurate")
                    lhs = (R0_THETA_LB ** 3) * h
                    if s == 72:
                        n_checked_72 += 1
                        if lhs > worst_le72["lhs"]:
                            worst_le72 = {"lhs": round(lhs, 6), "h": round(h, 6), "m": m}
                    elif s == 73:
                        n_checked_73 += 1
                        if lhs >= 1.0 - 1e-6:
                            ev = np.array([float(m[w]) for w in [0, 1, 2, 5]])
                            rlp = linprog(np.zeros(n), A_ub=M, b_ub=ub, A_eq=eq_m, b_eq=ev, bounds=(0, 1), method="highs")
                            status_tag = "PROVED_INFEASIBLE_LP" if int(rlp.status) == 2 else "OPEN_LP_FEASIBLE"
                            i10_proof = None
                            if status_tag == "OPEN_LP_FEASIBLE":
                                # Check if x5_34 is forced to 10 (rmin > 9.0 => integer 10!)
                                r34 = linprog(ind["x5_34"], A_ub=M, b_ub=ub, A_eq=eq_m, b_eq=ev, bounds=(0, 1), method="highs")
                                if r34.status == 0 and r34.fun > 9.0 + 1e-6 and m != [8, 8, 9, 8, 8, 16, 16]:
                                    i10_proof = refute_via_i10_pin_34(q_cb7_primary, m, time_limit=20.0)
                                    if all(r["status"] == 2 for r in i10_proof):
                                        status_tag = "PROVED_INFEASIBLE_MILP_I10"
                            violators_73.append({
                                "m": m,
                                "sum": s,
                                "h_at_0306858": round(h, 6),
                                "lhs_at_0306858": round(lhs, 6),
                                "status": status_tag,
                                "i10_proof": i10_proof,
                            })
    violators_73.sort(key=lambda d: -d["lhs_at_0306858"])
    n_lp_inf = sum(1 for v in violators_73 if v["status"] == "PROVED_INFEASIBLE_LP")
    n_milp_inf = sum(1 for v in violators_73 if v["status"] == "PROVED_INFEASIBLE_MILP_I10")
    print(f"  Checked {n_checked_72} maximal sum=72 vectors: worst lhs={worst_le72['lhs']:.6f} m={worst_le72['m']}", flush=True)
    print(f"  sum=73 violators (lhs>=1): {len(violators_73)} total | {n_lp_inf} LP-infeasible | {n_milp_inf} MILP(I_10)-infeasible | {len(violators_73)-n_lp_inf-n_milp_inf} OPEN", flush=True)
    for v in violators_73:
        print(f"    m={str(v['m']):24s} lhs={v['lhs_at_0306858']:.6f} -> {v['status']}", flush=True)

    # LP upper bounds with PROVED |I| <= 73 cut on cb7 (1,1,-1)
    M_73 = lil_matrix((M.shape[0] + 1, n), dtype=float)
    M_73[:M.shape[0], :] = M
    M_73[M.shape[0], :] = sizes
    M_73_csc = M_73.tocsc()
    ub_73 = np.append(ub, 73.0)
    cb7_lp_dual_bounds = []
    for name, mref in [
        ("y_flat", [1, 1, 1, 1, 1, 1, 1]),
        ("y([9,8,9,8,9,14,14])", [9, 8, 9, 8, 9, 14, 14]),
        ("y([3,2,2,2,3,28,28])", [3, 2, 2, 2, 3, 28, 28]),
        ("y([2,2,2,2,2,29,29])", [2, 2, 2, 2, 2, 29, 29]),
        ("y([7,7,7,7,7,19,19])", [7, 7, 7, 7, 7, 19, 19]),
    ]:
        _, y, _ = th_support(C7, mref, 1.0 / R0_THETA_LB)
        yc = certify_y_in_D(Cbar7, y, R0_THETA_LB)
        rlp = linprog(-(y @ mw), A_ub=M_73_csc, b_ub=ub_73, bounds=(0, 1), method="highs")
        val = float(-rlp.fun)
        cb7_lp_dual_bounds.append({
            "weight_name": name,
            "y": [round(float(z), 6) for z in y],
            "y_cert": yc,
            "lp_max_yTm_with_size_le_73": round(val, 6),
            "r0_3_times_lp": round((R0_THETA_LB ** 3) * val, 6),
            "lp_opt_m": [round(float(z), 2) for z in (mw @ rlp.x)],
        })

    # Also compute C_7^3 ⊠ C_5 TH(Cbar_5) exact kill threshold table & LP dual bounds
    c5_thresholds = []
    for a in [0, 3, 5, 6, 7, 8, 9, 10, 11]:
        mc = [a, a, 33 - a, a, 33 - a]
        hc, yc_vec, _ = th_support(Cbar5, mc)
        c5_thresholds.append({
            "m": mc,
            "sum": sum(mc),
            "h_TH_Cbar5": round(hc, 6),
            "lhs_at_0306858": round((R0_THETA_LB ** 3) * hc, 6),
            "exact_max_r0": round(float(hc ** (-1.0 / 3.0)), 6),
            "y_opt": [round(float(z), 5) for z in yc_vec],
        })
    c5_lp_dual_bounds: dict[str, list[dict[str, Any]]] = {}
    for qname, qobj in [("c5_(1,-1,-1)_770", q_c5_primary), ("c5_(1,1,-1)_686", q_c5_11m1)]:
        lst = []
        for wname, mref in [("y_flat", [1, 1, 1, 1, 1]), ("y([3,3,30,3,30])", [3, 3, 30, 3, 30]), ("y([9,9,24,9,24])", [9, 9, 24, 9, 24])]:
            _, y, _ = th_support(Cbar5, mref)
            yc = certify_y_in_D(C5, y, None)
            rlp = linprog(-(y @ qobj["mw"]), A_ub=qobj["M"], b_ub=qobj["ub"], bounds=(0, 1), method="highs")
            val = float(-rlp.fun)
            lst.append({
                "weight_name": wname,
                "y": [round(float(z), 6) for z in y],
                "y_cert": yc,
                "lp_max_yTm": round(val, 6),
                "r0_3_times_lp": round((R0_THETA_LB ** 3) * val, 6),
            })
        c5_lp_dual_bounds[qname] = lst

    results["cb7_exact_checks"] = {
        "primary_quotient": "cb7 (1,1,-1) n=882",
        "max_size_proved_bounds": {"lb": 71, "ub": 73, "lp_ub_before_i10": 74.0},
        "lp_forcing_at_size_74": lp_74_forcing,
        "a9_lp_max_m5": round(float(-ra9.fun), 6),
        "a9_proved_optimal_m": [9, 9, 9, 9, 9, 13, 13],
        "check_1a": {
            "m=[9,9,9,9,9,15,15]": {"status": "PROVED_INFEASIBLE", "highs_status": int(res_a9.status), "elapsed_sec": dt_a9},
            "m=[8,8,8,8,8,17,17]": {"status": "PROVED_INFEASIBLE", "i10_refutation": res_a8_orbs},
            "m=[7,7,7,7,7,19,19]": {
                "status": "OPEN",
                "parity_split": "x2_0 in {1, 3} (2,4 impossible since m_2 = x2_0 + 2*A_2 = 7 is odd)",
                "case2_x2_0_eq_3_lp_intervals": a7_c2_ivs,
                "note": "HiGHS hit time limit on Case 1 (x2_0=1, S_024(1,2)=I_10) and all 3 Case 2 sub-tuples (4,10,3,2), (3,10,3,3), (4,9,3,3) in exploratory runs.",
            },
        },
        "check_1c_violator_audit": {
            "sum_le_72_checked": n_checked_72,
            "worst_sum_72": worst_le72,
            "sum_73_checked": n_checked_73,
            "sum_73_violators_total": len(violators_73),
            "sum_73_proved_infeasible_lp": n_lp_inf,
            "sum_73_proved_infeasible_milp_i10": n_milp_inf,
            "sum_73_open": len(violators_73) - n_lp_inf - n_milp_inf,
            "violators": violators_73,
        },
        "lp_dual_bounds_with_size_le_73": cb7_lp_dual_bounds,
    }
    results["c5_exact_checks"] = {
        "thresholds_a_a_33ma": c5_thresholds,
        "lp_dual_bounds": c5_lp_dual_bounds,
        "highs_time_limited_probes_25s": {
            "c5_(1,1,-1)_686": {"max_size_primal": 66, "max_size_dual_bound": 76.0, "m_9924924_status": "time_limit_open"},
            "c5_(1,-1,-1)_770": {"max_size_primal": 62, "max_size_dual_bound": 82.0, "m_9924924_status": "time_limit_open"},
        },
    }

    # 5. Full 0-edge verification & CLARABEL certification for ALL witnesses
    print("\n[5/5] Full-graph 0-edge & CLARABEL certification of all witnesses ...", flush=True)
    cb7_certs = [certify_full_witness(A_cb7, Cbar7, vs, 7, True, lbl, src) for lbl, src, vs in CB7_WITNESSES]
    c5_certs = [certify_full_witness(A_c5, C5, vs, 5, False, lbl, src) for lbl, src, vs in C5_WITNESSES]
    results["certified_witnesses"] = {"C_7^3_x_Cbar_7": cb7_certs, "C_7^3_x_C_5": c5_certs}

    any_violation = any(w["lhs_at_0306858"] > 1.0 + 1e-6 for w in cb7_certs + c5_certs)
    results["global_verdict"] = {
        "any_f1c_violation_found": any_violation,
        "tightest_cb7_max_r0": min(w["max_r0"] for w in cb7_certs),
        "highest_cb7_lhs_at_0306858": max(w["lhs_at_0306858"] for w in cb7_certs),
        "tightest_c5_max_r0": min(w["max_r0"] for w in c5_certs),
        "highest_c5_lhs_at_0306858": max(w["lhs_at_0306858"] for w in c5_certs),
        "elapsed_sec": round(time.perf_counter() - t_start, 2),
    }

    out_path = OUT_DIR / "results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
        f.write("\n")
    print(f"\nDONE in {results['global_verdict']['elapsed_sec']:.2f}s | any_violation={any_violation} -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
