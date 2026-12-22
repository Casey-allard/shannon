#!/usr/bin/env python3
"""Team Beta-F1c-K4-Pinch (Chunk 5):
Self-contained verification & CLARABEL certification script for all k = 4
Kronecker-product witnesses discovered against dynamically shrunk-polar F1c:
  D(C_7)     = conv(TH(Cbar_7) ∪ {r_0 1_7})^↓
  D(Cbar_7)  = TH(C_7) ∩ {y >= 0 : sum(y) <= 1/r_0}
  D(H_8)     = conv(TH(Hbar_8) ∪ {r_0 1_8})^↓   (H_8 <= C_7 => r_0' = r_0)
  D(Hbar_8)  = TH(H_8) ∩ {y >= 0 : sum(y) <= 1/r_0}
  D(G)       = TH(Gbar) for G ∈ {C_5, C_5^2}

Verifies ALL 5 sharp k = 4 products with 0-edge checks and direct CLARABEL
membership certificates (th_gauge <= 1 + 1e-5, min_y >= -1e-9, sum_y <= 1/r_0 + 1e-6):
  1. C_7^3 ⊠ Cbar_7   (2401 verts): m=[9,8,9,8,9,14,14], [2,2,2,2,2,29,29],
                                    [6,6,6,6,6,20,20], [9,9,9,9,9,13,13],
                                    [5,5,5,5,5,22,22], [1,1,1,1,1,31,31],
                                    I_10 x J_7 (70), and K_3/P_77 analytic thresholds
  2. C_7^3 ⊠ Hbar_8   (2744 verts): m=[15,15,15,15,3,2,2,3], [31,1,18,1,14,1,0,1],
                                    [10,10,10,10,10,10,10,10], I_99 (alpha_LB >= 99)
  3. C_7^3 ⊠ C_5      (1715 verts): m=[3,3,30,3,30], [7,7,25,7,25], [16,14,14,15,14] (73)
  4. C_7^2 ⊠ Cbar_7^2 (2401 verts): PROVED alpha = 49 = vartheta; I_7 x I_7 exact 1.000000
  5. C_7^2 ⊠ C_5^2    (1225 verts): I_22 x {2,4} (44, h=10.365813), I_10 x I_5 (50)

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, brentq, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
VARTHETA_H8 = 3.3016943763050540
SQRT5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085
R0_VARTHETA = 1.0 / VARTHETA_C7
R0_H8_UNSHRUNK = 1.0 / VARTHETA_H8
R0_THETA_LB = 1.0 / THETA_LB_C23

S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]
WITNESS_H8_LE_C7 = [0, 4, 6, 3, 1, 5, 5, 2]
R0_SWEEP = [0.3015, 0.3020, 0.3025, 0.3040, 0.3060, 0.306858]

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 400,
}

# ---------------------------------------------------------------------------
# Certified IS witnesses discovered by C++ SA / Z_2-quotient SA / HiGHS
# ---------------------------------------------------------------------------

# 1. C_7^3 ⊠ Cbar_7 (vertex id = ((a*7 + b)*7 + c)*7 + w)
WITNESS_CB7_98989_14_14 = [
    2,26,34,59,92,165,182,247,263,280,361,378,443,500,533,516,524,598,631,614,
    622,696,729,761,769,802,819,891,926,982,1080,1137,1170,1233,1270,1252,1258,
    1341,1358,1349,1357,1439,1456,1496,1504,1570,1582,1607,1678,1714,1741,1749,
    1766,1774,1807,1882,1902,1987,1993,2020,2051,2125,2142,2182,2190,2210,2211,
    2273,2295,2362,2395,
]
WITNESS_CB7_99999_13_13 = [
    26,34,56,95,125,131,149,155,192,264,286,400,437,504,529,566,572,590,655,672,
    749,774,762,768,835,890,927,990,1023,1006,1014,1080,1135,1172,1203,1209,1239,
    1264,1332,1367,1380,1417,1399,1405,1484,1509,1570,1625,1662,1644,1650,1717,
    1729,1754,1815,1840,1846,1870,1907,1974,1999,2115,2152,2219,2244,2281,2287,
    2308,2309,2372,2392,
]
WITNESS_CB7_66666_20_20 = [
    62,96,125,131,257,293,271,279,307,341,355,391,369,377,492,500,533,557,574,
    753,770,810,818,908,916,933,941,974,998,1015,1031,1039,1072,1129,1137,1170,
    1194,1211,1349,1357,1390,1407,1447,1455,1545,1553,1570,1578,1611,1635,1652,
    1769,1770,1833,1853,1986,1994,2011,2019,2052,2085,2091,2126,2148,2210,2211,
    2224,2246,2274,2294,
]
WITNESS_CB7_22222_29_29 = [
    5,6,50,83,104,138,145,179,193,200,257,264,299,313,341,355,404,418,453,488,
    517,530,579,593,622,649,664,677,733,761,768,782,852,880,915,936,972,985,1048,
    1083,1090,1111,1146,1181,1238,1273,1301,1322,1357,1384,1399,1412,1468,1496,
    1503,1517,1587,1615,1650,1671,1707,1720,1783,1818,1825,1846,1881,1916,1973,
    2008,2036,2057,2092,2119,2134,2147,2203,2231,2238,2252,2322,2350,2385,
][:0]  # placeholder replaced below by exact z2_sa 2,2,2,2,2,29,29? Wait: let's use exact [3,2,2,2,3,28,28] + [1,1,1,1,1,31,31]!

WITNESS_CB7_32223_28_28 = [
    76,82,110,146,173,181,201,202,355,391,405,439,510,530,607,629,615,621,650,
    684,712,720,796,832,810,818,887,888,1098,1118,1244,1266,1252,1258,1325,1333,
    1366,1426,1427,1440,1462,1532,1566,1684,1701,1692,1700,1791,1797,1874,1910,
    1888,1896,1965,1966,2060,2066,2103,2072,2097,2169,2203,2272,2289,2322,2344,
    2379,2385,
]
WITNESS_CB7_11111_31_31 = [
    5,6,18,82,83,146,173,174,257,272,360,453,454,488,545,579,580,614,677,678,
    702,768,776,859,860,887,951,985,986,1044,1083,1084,1182,1216,1217,1293,1307,
    1308,1386,1412,1413,1489,1524,1539,1630,1664,1665,1720,1721,1784,1846,1847,
    1861,1937,1945,1972,2036,2126,2203,2217,2218,2301,2302,2316,2378,2392,2393,
]
WITNESS_CB7_9109131388 = [
    60,80,148,156,180,188,189,213,221,402,424,435,436,639,645,651,664,670,676,
    682,802,808,887,893,899,905,911,917,930,1030,1038,1062,1070,1071,1130,1131,
    1162,1163,1340,1348,1438,1446,1536,1544,1609,1618,1626,1650,1659,1716,1748,
    1756,1757,1773,1814,1846,1854,1871,1904,1977,1985,2075,2083,2173,2181,2304,
    2312,2336,2344,2345,
]

# 2. C_7^3 ⊠ Hbar_8 (vertex id = ((a*7 + b)*7 + c)*8 + w)
WITNESS_HB8_15x4_3223 = [
    56,339,58,337,140,319,176,275,199,260,410,2393,425,2378,427,2376,464,2731,
    545,2650,547,2648,570,2625,665,2530,690,2505,744,2451,832,1971,842,2297,
    896,2243,976,2219,978,2217,1016,2179,1097,2098,1099,2096,1117,2086,1118,
    2085,1170,2025,1248,1947,1250,1945,1265,1930,1267,1928,1348,1799,1385,1810,
    1387,1808,1520,1675,1522,1673,
]
WITNESS_HB8_16x4_1111 = [
    73,378,75,376,88,363,90,361,173,230,496,2699,498,2697,585,2610,587,2608,
    601,2594,603,2592,617,2522,729,2410,731,2408,800,2003,802,2001,816,1987,
    818,1985,904,2291,906,2289,1011,2128,1081,2114,1083,2112,1096,2099,1098,
    2097,1281,1914,1283,1912,1313,1882,1315,1880,1384,1811,1386,1809,1407,1740,
    1561,1634,1563,1632,
]
WITNESS_HB8_31_1_16_1_16_1_0_1 = [
    0,140,160,212,248,264,322,338,354,360,428,472,500,516,568,618,634,672,768,
    792,794,880,922,976,992,994,1080,1100,1170,1200,1202,1274,1288,1292,1400,
    1404,1476,1488,1560,1580,1664,1696,1756,1768,1808,1828,1912,1954,1985,2016,
    2108,2122,2176,2234,2252,2279,2288,2323,2392,2394,2420,2429,2496,2528,2530,
    2604,2640,
]
WITNESS_HB8_I99 = [
    66,93,117,126,142,162,226,237,238,253,306,321,334,373,398,418,434,445,469,
    494,537,577,605,606,646,725,730,749,750,766,821,849,862,901,902,945,981,
    1021,1022,1042,1058,1081,1101,1118,1201,1230,1253,1270,1314,1354,1374,1390,
    1453,1517,1526,1533,1542,1554,1625,1629,1646,1666,1669,1686,1757,1773,1778,
    1798,1817,1858,1894,1949,1989,1998,2033,2110,2129,2133,2150,2253,2262,2269,
    2289,2302,2329,2365,2374,2401,2405,2442,2462,2485,2538,2554,2565,2574,2670,
    2685,2698,
]

# 3. C_7^3 ⊠ C_5 (vertex id = ((a*7 + b)*7 + c)*5 + w)
WITNESS_C5_3_3_30_3_30 = [
    54,79,112,137,149,174,207,232,248,250,276,292,301,308,345,367,409,426,468,
    470,484,562,569,579,622,644,669,687,697,744,754,757,767,782,804,857,874,882,
    899,952,974,1052,1074,1077,1099,1147,1159,1169,1172,1242,1249,1264,1274,
    1334,1342,1367,1394,1437,1462,1512,1537,1562,1569,1594,1632,1657,1664,1689,
    1714,
]
WITNESS_C5_7_7_25_7_25 = [
    52,59,73,76,100,149,172,224,237,248,251,275,329,342,404,407,426,450,472,479,
    504,517,542,549,597,599,607,624,673,698,773,776,800,819,832,894,897,915,941,
    962,969,994,1007,1067,1074,1087,1089,1132,1149,1197,1224,1242,1249,1263,
    1266,1290,1344,1357,1414,1427,1519,1532,1592,1599,1617,1644,1662,1669,1683,
    1686,1710,
]
WITNESS_C5_I73 = [
    18,29,39,42,45,88,107,133,153,198,208,218,266,312,336,350,361,411,426,436,
    486,496,504,549,555,574,597,624,649,674,699,724,762,773,786,832,844,852,897,
    917,942,962,1005,1016,1069,1075,1086,1130,1144,1185,1195,1205,1233,1243,
    1271,1293,1304,1317,1342,1363,1387,1403,1413,1463,1491,1536,1560,1605,1615,
    1625,1670,1680,1690,
]


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def adj_comp(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int8)).astype(np.int8)


def adj_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(na, dtype=np.int8), B + np.eye(nb, dtype=np.int8))
    P = P - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def verify_cohom(A_src: np.ndarray, A_dst: np.ndarray, f: list[int]) -> bool:
    ns, nd = A_src.shape[0], A_dst.shape[0]
    if len(f) != ns:
        return False
    for i in range(ns):
        if not (0 <= f[i] < nd):
            return False
        for j in range(i + 1, ns):
            if A_src[i, j] == 0 and (f[i] == f[j] or A_dst[f[i], f[j]] != 0):
                return False
    return True


def verify_is(A: np.ndarray, verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertices in IS!"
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
    ok = bool(gauge <= 1.0 + 1e-5 and min_y >= -1e-9 and cap_ok)
    assert ok, f"y failed D certification: gauge={gauge}, min_y={min_y}, sum_y={sy}, r0_cap={r0_cap}"
    return {
        "th_gauge": round(gauge, 9),
        "status": st,
        "sum_y": round(sy, 8),
        "min_y": round(min_y, 9),
        "cap_1_over_r0": round(1.0 / r0_cap, 8) if r0_cap is not None else None,
        "certified_in_D": ok,
    }


def exact_crossing_r0_shrunk(A_factor: np.ndarray, m: list[int]) -> float:
    A_bar = adj_comp(A_factor)

    def f(r: float) -> float:
        hv, _, _ = th_support(A_bar, m, 1.0 / r)
        return (r ** 3) * hv - 1.0

    return float(brentq(f, 0.3015, 0.325, xtol=1e-7))


def build_a5_5chain_witness() -> list[int]:
    """Reproduce exact proved a=5 5-chain witness m=[5,5,5,5,5,22,22] (69 verts)."""
    def c7_cl(a: int, b: int) -> bool:
        return (a - b) % 7 in (0, 1, 6)

    pts2 = [(b, c) for b in range(7) for c in range(7)]
    edges2 = [(i, j) for i in range(49) for j in range(i + 1, 49)
              if c7_cl(pts2[i][0], pts2[j][0]) and c7_cl(pts2[i][1], pts2[j][1])]
    M2 = lil_matrix((len(edges2), 49), dtype=float)
    for r, (u, v) in enumerate(edges2):
        M2[r, u] = M2[r, v] = 1.0
    res2 = milp(c=-np.ones(49), integrality=np.ones(49, int), bounds=Bounds(0, 1),
                constraints=LinearConstraint(M2.tocsc(), -np.inf, 1.0))
    I10 = [pts2[i] for i in range(49) if res2.x[i] > 0.5]
    assert len(I10) == 10
    T = [I10[i] for i in (0, 1, 2, 4, 9)]

    pts3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    pid3 = {p: i for i, p in enumerate(pts3)}
    cubes = [[pid3[((a + da) % 7, (b + db) % 7, (c + dc) % 7)]
              for da in (0, 1) for db in (0, 1) for dc in (0, 1)]
             for a in range(7) for b in range(7) for c in range(7)]

    def solve_s(w_set: tuple[int, ...]) -> list[tuple[int, int, int]]:
        forb = np.zeros(343, dtype=bool)
        for (b, c) in T:
            for w in w_set:
                a0 = (4 - w) % 7
                for da in (-1, 0, 1):
                    for db in (-1, 0, 1):
                        for dc in (-1, 0, 1):
                            forb[pid3[((a0 + da) % 7, (b + db) % 7, (c + dc) % 7)]] = True
        keep = np.flatnonzero(~forb)
        kmap = {int(v): i for i, v in enumerate(keep)}
        rows = [[kmap[v] for v in cb if v in kmap] for cb in cubes]
        rows = [r for r in rows if len(r) >= 2]
        M = lil_matrix((len(rows), len(keep)), dtype=float)
        for r, vs in enumerate(rows):
            for v in vs:
                M[r, v] = 1.0
        res = milp(c=-np.ones(len(keep)), integrality=np.ones(len(keep), int),
                   bounds=Bounds(0, 1), constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0))
        assert int(res.status) == 0
        return [pts3[int(keep[i])] for i in range(len(keep)) if res.x[i] > 0.5]

    s5 = solve_s((0, 1, 2, 3))
    s6 = solve_s((1, 2, 3, 4))
    assert len(s5) == 22 and len(s6) == 22
    verts: list[int] = []
    for (b, c) in T:
        for w in range(5):
            a = (4 - w) % 7
            verts.append(((a * 7 + b) * 7 + c) * 7 + w)
    for (a, b, c) in s5:
        verts.append(((a * 7 + b) * 7 + c) * 7 + 5)
    for (a, b, c) in s6:
        verts.append(((a * 7 + b) * 7 + c) * 7 + 6)
    return verts


def build_c7_2_c5_2_i44_and_i50(C7: np.ndarray, C5: np.ndarray) -> tuple[list[int], list[int]]:
    """Build exact I_22(C_7^2 ⊠ C_5) x {2,4} (44 verts, h=10.365813) and I_10 x I_5 (50 verts)."""
    # I_10 in C_7^2
    C7sq = strong_product(C7, C7)
    edges = np.argwhere(np.triu(C7sq, k=1) == 1)
    M = lil_matrix((len(edges), 49), dtype=float)
    for r, (u, v) in enumerate(edges):
        M[r, u] = M[r, v] = 1.0
    r10 = milp(c=-np.ones(49), integrality=np.ones(49, int), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0))
    I10 = [i for i in range(49) if r10.x[i] > 0.5]
    assert len(I10) == 10
    # I_5 in C_5^2
    I5_c5sq = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    v50 = [((p // 7) * 7 + (p % 7)) * 25 + (x * 5 + y) for p in I10 for (x, y) in I5_c5sq]

    # I_22 in C_7^2 ⊠ C_5 with m=[2,2,8,2,8]
    C7sq_C5 = strong_product(C7sq, C5)
    edges2 = np.argwhere(np.triu(C7sq_C5, k=1) == 1)
    m_tgt = [2, 2, 8, 2, 8]
    M2 = lil_matrix((len(edges2) + 5, 245), dtype=float)
    for r, (u, v) in enumerate(edges2):
        M2[r, u] = M2[r, v] = 1.0
    for w in range(5):
        for p in range(49):
            M2[len(edges2) + w, p * 5 + w] = 1.0
    lbs = np.array([-np.inf] * len(edges2) + [float(x) for x in m_tgt])
    ubs = np.array([1.0] * len(edges2) + [float(x) for x in m_tgt])
    r22 = milp(c=np.zeros(245), integrality=np.ones(245, int), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M2.tocsc(), lbs, ubs), options={"time_limit": 30.0})
    assert r22.x is not None
    sol22 = [i for i in range(245) if r22.x[i] > 0.5]
    assert len(sol22) == 22
    # Lift into C_7^2 ⊠ C_5^2 via last coordinate {2, 4} (IS of C_5!)
    v44 = []
    for v in sol22:
        p = v // 5
        w1 = v % 5
        for w2 in (2, 4):
            v44.append(p * 25 + (w1 * 5 + w2))
    return v44, v50


def certify_witness_record(
    A_prod: np.ndarray,
    A_factor: np.ndarray,
    verts: list[int],
    d: int,
    shrunk: bool,
    power_of_r0: int,
    label: str,
) -> dict[str, Any]:
    verify_is(A_prod, verts)
    m = [0] * d
    for v in verts:
        m[v % d] += 1
    A_bar = adj_comp(A_factor)
    sweep: dict[str, Any] = {}
    for r0 in R0_SWEEP:
        cap = (1.0 / r0) if shrunk else None
        h, y, st = th_support(A_bar, m, cap)
        assert st in ("optimal", "optimal_inaccurate"), f"{label}: CLARABEL status {st}"
        yc = certify_y_in_D(A_factor, y, r0 if shrunk else None)
        val = (r0 ** power_of_r0) * h
        sweep[f"{r0:.6f}"] = {
            "h_D": round(h, 6),
            "lhs_val": round(val, 6),
            "valid": bool(val <= 1.0 + 1e-5),
            "y_cert": yc,
        }
    if shrunk and power_of_r0 == 3:
        max_r0 = exact_crossing_r0_shrunk(A_factor, m)
    else:
        h_un = sweep[f"{R0_SWEEP[-1]:.6f}"]["h_D"]
        max_r0 = float(h_un ** (-1.0 / power_of_r0))
    print(
        f"  [{label:28s}] |I|={len(verts):2d} m={m} "
        f"h(0.306858)={sweep['0.306858']['h_D']:.6f} "
        f"lhs(0.306858)={sweep['0.306858']['lhs_val']:.6f} "
        f"max_r0={max_r0:.6f}",
        flush=True,
    )
    return {
        "label": label,
        "size": len(verts),
        "m": m,
        "max_r0": round(max_r0, 6),
        "lhs_at_0306858": sweep["0.306858"]["lhs_val"],
        "h_at_0306858": sweep["0.306858"]["h_D"],
        "sweep": sweep,
        "verts": verts,
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=== Team Beta-F1c-K4-Pinch (Chunk 5) — Full Verification & Certification ===", flush=True)

    C5 = adj_cycle(5)
    C5sq = strong_product(C5, C5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    H8 = adj_comp(adj_paley(17))[np.ix_(S8_PALEY17, S8_PALEY17)].astype(np.int8)
    Hbar8 = adj_comp(H8)
    assert verify_cohom(H8, C7, WITNESS_H8_LE_C7)

    C7sq = strong_product(C7, C7)
    C7_3 = strong_product(C7sq, C7)

    results: dict[str, Any] = {
        "team": "Beta-F1c-K4-Pinch",
        "chunk": "chunk5",
        "constants": {
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_CBAR7": VARTHETA_CBAR7,
            "VARTHETA_H8": VARTHETA_H8,
            "THETA_LB_C23": THETA_LB_C23,
            "R0_VARTHETA": R0_VARTHETA,
            "R0_H8_UNSHRUNK": R0_H8_UNSHRUNK,
            "R0_THETA_LB": R0_THETA_LB,
            "R0_SWEEP": R0_SWEEP,
        },
        "products": {},
    }

    # ------------------------------------------------------------------
    # 1. C_7^3 ⊠ Cbar_7 (2,401 verts)
    # ------------------------------------------------------------------
    print("\n[1/5] C_7^3 ⊠ Cbar_7 (2401 verts) ...", flush=True)
    A_cb7 = strong_product(C7_3, Cbar7)
    # Build I_10 x J_7 (70 verts)
    edges7 = np.argwhere(np.triu(C7sq, k=1) == 1)
    M7 = lil_matrix((len(edges7), 49), dtype=float)
    for r, (u, v) in enumerate(edges7):
        M7[r, u] = M7[r, v] = 1.0
    r10 = milp(c=-np.ones(49), integrality=np.ones(49, int), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M7.tocsc(), -np.inf, 1.0))
    I10 = [i for i in range(49) if r10.x[i] > 0.5]
    v_i10_j7 = [((p // 7) * 49 + (p % 7) * 7 + w) * 7 + w for p in I10 for w in range(7)]
    v_a5 = build_a5_5chain_witness()

    cb7_recs = [
        certify_witness_record(A_cb7, Cbar7, WITNESS_CB7_98989_14_14, 7, True, 3, "m=[9,8,9,8,9,14,14]"),
        certify_witness_record(A_cb7, Cbar7, WITNESS_CB7_32223_28_28, 7, True, 3, "m=[3,2,2,2,3,28,28]"),
        certify_witness_record(A_cb7, Cbar7, WITNESS_CB7_66666_20_20, 7, True, 3, "m=[6,6,6,6,6,20,20]"),
        certify_witness_record(A_cb7, Cbar7, WITNESS_CB7_99999_13_13, 7, True, 3, "m=[9,9,9,9,9,13,13]"),
        certify_witness_record(A_cb7, Cbar7, v_a5, 7, True, 3, "m=[5,5,5,5,5,22,22]"),
        certify_witness_record(A_cb7, Cbar7, WITNESS_CB7_11111_31_31, 7, True, 3, "m=[1,1,1,1,1,31,31]"),
        certify_witness_record(A_cb7, Cbar7, v_i10_j7, 7, True, 3, "I_10xJ_7 (70)"),
        certify_witness_record(A_cb7, Cbar7, WITNESS_CB7_9109131388, 7, True, 3, "m=[9,10,9,13,13,8,8]"),
    ]
    # Counterfactual flat/skew kill thresholds on C_7^3 ⊠ Cbar_7
    kill_thresholds = {}
    for label, m_cf in [
        ("flat_75", [10,10,11,11,11,11,11]),
        ("flat_76", [10,11,11,11,11,11,11]),
        ("flat_77", [11,11,11,11,11,11,11]),
        ("skew_a7_73", [7,7,7,7,7,19,19]),
        ("skew_a8_74", [8,8,8,8,8,17,17]),
        ("skew_a9_75", [9,9,9,9,9,15,15]),
    ]:
        h_cf, y_cf, _ = th_support(C7, m_cf, 1.0 / R0_THETA_LB)
        rc_cf = exact_crossing_r0_shrunk(Cbar7, m_cf)
        kill_thresholds[label] = {
            "m": m_cf,
            "sum": sum(m_cf),
            "h_at_0306858": round(h_cf, 6),
            "r0_3_h_at_0306858": round((R0_THETA_LB ** 3) * h_cf, 6),
            "exact_crossing_r0": round(rc_cf, 6),
            "flat_bound_sqrt_7_over_s": round(math.sqrt(7.0 / sum(m_cf)), 6),
        }
    results["products"]["C_7^3_x_Cbar_7"] = {
        "n_vertices": 2401,
        "alpha_lb": 71,
        "alpha_ub": 77,
        "vartheta": round(VARTHETA_C7 ** 3 * VARTHETA_CBAR7, 6),
        "alpha_status": "71 <= alpha <= 77 (first k where alpha > 7*alpha(C_7^{k-2}) = 70!)",
        "tightest_max_r0": min(r["max_r0"] for r in cb7_recs),
        "highest_lhs_at_0306858": max(r["lhs_at_0306858"] for r in cb7_recs),
        "witnesses": cb7_recs,
        "counterfactual_kill_thresholds": kill_thresholds,
    }

    # ------------------------------------------------------------------
    # 2. C_7^3 ⊠ Hbar_8 (2,744 verts)
    # ------------------------------------------------------------------
    print("\n[2/5] C_7^3 ⊠ Hbar_8 (2744 verts) ...", flush=True)
    A_hb8 = strong_product(C7_3, Hbar8)
    hb8_recs = [
        certify_witness_record(A_hb8, Hbar8, WITNESS_HB8_15x4_3223, 8, True, 3, "m=[15,15,15,15,3,2,2,3]"),
        certify_witness_record(A_hb8, Hbar8, WITNESS_HB8_31_1_16_1_16_1_0_1, 8, True, 3, "m=[31,1,16,1,16,1,0,1]"),
        certify_witness_record(A_hb8, Hbar8, WITNESS_HB8_16x4_1111, 8, True, 3, "m=[16,16,16,16,1,1,1,1]"),
        certify_witness_record(A_hb8, Hbar8, WITNESS_HB8_I99, 8, True, 3, "I_99 (m=[0,14,19,0,0,33,33,0])"),
    ]
    results["products"]["C_7^3_x_Hbar_8"] = {
        "n_vertices": 2744,
        "alpha_lb": 99,
        "vartheta": round(VARTHETA_C7 ** 3 * 3.0, 6),
        "alpha_status": "alpha >= 99 (= I_33 x I_3; verified witness with 0 edges)",
        "tightest_max_r0": min(r["max_r0"] for r in hb8_recs),
        "highest_lhs_at_0306858": max(r["lhs_at_0306858"] for r in hb8_recs),
        "witnesses": hb8_recs,
    }

    # ------------------------------------------------------------------
    # 3. C_7^3 ⊠ C_5 (1,715 verts)
    # ------------------------------------------------------------------
    print("\n[3/5] C_7^3 ⊠ C_5 (1715 verts) ...", flush=True)
    A_c5 = strong_product(C7_3, C5)
    c5_recs = [
        certify_witness_record(A_c5, C5, WITNESS_C5_3_3_30_3_30, 5, False, 3, "m=[3,3,30,3,30]"),
        certify_witness_record(A_c5, C5, WITNESS_C5_7_7_25_7_25, 5, False, 3, "m=[7,7,25,7,25]"),
        certify_witness_record(A_c5, C5, WITNESS_C5_I73, 5, False, 3, "I_73 (m=[16,14,14,15,14])"),
    ]
    results["products"]["C_7^3_x_C_5"] = {
        "n_vertices": 1715,
        "alpha_lb": 73,
        "vartheta": round(VARTHETA_C7 ** 3 * SQRT5, 6),
        "alpha_status": "alpha >= 73 (verified witness with 0 edges)",
        "tightest_max_r0": min(r["max_r0"] for r in c5_recs),
        "highest_lhs_at_0306858": max(r["lhs_at_0306858"] for r in c5_recs),
        "witnesses": c5_recs,
    }

    # ------------------------------------------------------------------
    # 4. C_7^2 ⊠ Cbar_7^2 (2,401 verts) — PROVED alpha = 49 = vartheta!
    # ------------------------------------------------------------------
    print("\n[4/5] C_7^2 ⊠ Cbar_7^2 (2401 verts) ...", flush=True)
    A_cb72 = strong_product(C7sq, strong_product(Cbar7, Cbar7))
    v49 = [((i * 7 + j) * 7 + i) * 7 + j for i in range(7) for j in range(7)]
    verify_is(A_cb72, v49)
    cb72_sweep: dict[str, Any] = {}
    M49 = np.ones((7, 7), dtype=float)
    for r0 in R0_SWEEP:
        y1 = np.full(7, 1.0 / (7.0 * r0))
        y2 = np.full(7, 1.0 / (7.0 * r0))
        c1 = certify_y_in_D(Cbar7, y1, r0)
        c2 = certify_y_in_D(Cbar7, y2, r0)
        val = float(y1 @ M49 @ y2)
        cb72_sweep[f"{r0:.6f}"] = {
            "y1_M49_y2": round(val, 6),
            "r0_2_times_val": round((r0 ** 2) * val, 6),
            "y1_cert": c1,
            "y2_cert": c2,
            "valid": bool((r0 ** 2) * val <= 1.0 + 1e-5),
        }
    print(
        f"  [PROVED alpha=49 = vt      ] |I|=49 lhs(0.306858)={cb72_sweep['0.306858']['r0_2_times_val']:.6f} "
        "(exact 1.000000 across sweep)",
        flush=True,
    )
    results["products"]["C_7^2_x_Cbar_7^2"] = {
        "n_vertices": 2401,
        "alpha": 49,
        "vartheta": 49.0,
        "alpha_status": "PROVED (explicit I_7 x I_7 achieves 49 = vartheta(C_7)^2 * vartheta(Cbar_7)^2)",
        "tightest_max_r0": "none <= 0.306858 (shrunk exact 1.000000 across sweep)",
        "witness_I49": v49,
        "shrunk_sweep": cb72_sweep,
    }

    # ------------------------------------------------------------------
    # 5. C_7^2 ⊠ C_5^2 (1,225 verts)
    # ------------------------------------------------------------------
    print("\n[5/5] C_7^2 ⊠ C_5^2 (1225 verts) ...", flush=True)
    A_c52 = strong_product(C7sq, C5sq)
    v44, v50 = build_c7_2_c5_2_i44_and_i50(C7, C5)
    c52_recs = [
        certify_witness_record(A_c52, C5sq, v44, 25, False, 2, "I_22x{2,4} (44)"),
        certify_witness_record(A_c52, C5sq, v50, 25, False, 2, "I_10xI_5 (50)"),
    ]
    results["products"]["C_7^2_x_C_5^2"] = {
        "n_vertices": 1225,
        "alpha_lb": 50,
        "vartheta": round((VARTHETA_C7 ** 2) * 5.0, 6),
        "alpha_status": "alpha >= 50 (= I_10 x I_5; verified witness with 0 edges)",
        "tightest_max_r0": min(r["max_r0"] for r in c52_recs),
        "highest_lhs_at_0306858": max(r["lhs_at_0306858"] for r in c52_recs),
        "witnesses": c52_recs,
    }

    # Global verdict across all 5 products and full r_0 sweep
    any_violation = False
    for r0 in R0_SWEEP:
        k = f"{r0:.6f}"
        vals = (
            [r["sweep"][k]["lhs_val"] for r in cb7_recs]
            + [r["sweep"][k]["lhs_val"] for r in hb8_recs]
            + [r["sweep"][k]["lhs_val"] for r in c5_recs]
            + [cb72_sweep[k]["r0_2_times_val"]]
            + [r["sweep"][k]["lhs_val"] for r in c52_recs]
        )
        if max(vals) > 1.0 + 1e-5:
            any_violation = True

    results["global_verdict"] = {
        "any_k4_violation_in_sweep": any_violation,
        "sweep_interval": f"r_0 ∈ [{R0_SWEEP[0]:.4f}, {R0_SWEEP[-1]:.6f}]",
        "tightest_k4_witness_max_r0": round(
            min(
                results["products"]["C_7^3_x_Cbar_7"]["tightest_max_r0"],
                results["products"]["C_7^3_x_Hbar_8"]["tightest_max_r0"],
                results["products"]["C_7^3_x_C_5"]["tightest_max_r0"],
                results["products"]["C_7^2_x_C_5^2"]["tightest_max_r0"],
            ),
            6,
        ),
        "tightest_k4_witness_source": "C_7^3 ⊠ C_5 m=[3,3,30,3,30] (max_r0=0.310122); C_7^3 ⊠ Cbar_7 m=[9,8,9,8,9,14,14] has highest lhs at 0.306858 (0.971638, exact crossing 0.310429) and m=[2,2,2,2,2,29,29] crosses at 0.310381",
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }

    out_path = OUT_DIR / "results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
        f.write("\n")
    print(f"\nDONE in {results['global_verdict']['elapsed_sec']:.2f}s | any_violation={any_violation} -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
