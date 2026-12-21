"""Fast exact-arithmetic MIS heuristics on induced subgraphs of C7^5.
Neighbour counts via separable cyclic box sums (numpy int32). No floats.
"""
import numpy as np

def box_sum(arr):
    c = arr.reshape((7, 7, 7, 7, 7)).astype(np.int32, copy=True)
    for ax in range(5):
        c = c + np.roll(c, 1, axis=ax) + np.roll(c, -1, axis=ax)
    return c.reshape(-1)

def idx_of(pt):
    r = 0
    for v in pt: r = r*7 + v
    return r

def pts_of_allowed(mask_int):
    """Return boolean array (16807,) of allowed cells, from Python int bitmask."""
    a = np.zeros(16807, dtype=bool)
    m = mask_int
    while m:
        b = m & -m
        a[b.bit_length()-1] = True
        m ^= b
    return a

OFF5 = [(dx,dy,dz,dw,dv) for dx in (-1,0,1) for dy in (-1,0,1) for dz in (-1,0,1) for dw in (-1,0,1) for dv in (-1,0,1)]

def unique_neighbor(v, S):
    """v encoded; return encoded unique S-neighbour in closed box of v (assuming c[v]==1 and v not in S)."""
    coords = []
    t = v
    for _ in range(5):
        coords.append(t % 7); t //= 7
    coords = coords[::-1]
    for off in OFF5:
        z = (((((coords[0]+off[0])%7)*7 + (coords[1]+off[1])%7)*7 + (coords[2]+off[2])%7)*7 + (coords[3]+off[3])%7)*7 + (coords[4]+off[4])%7
        if S[z]:
            return z
    return -1
