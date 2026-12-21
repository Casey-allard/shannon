"""Exact small helpers for Z7^d bitmask work (d=5 mainly). No floating point."""
import itertools

OFF5 = list(itertools.product((-1, 0, 1), repeat=5))

def enc(x):
    r = 0
    for v in x:
        r = r * 7 + v
    return r

def dec(i):
    out = [0]*5
    for k in range(4, -1, -1):
        out[k] = i % 7
        i //= 7
    return tuple(out)

def conf5(a, b):
    return all(min((a[i]-b[i]) % 7, (b[i]-a[i]) % 7) <= 1 for i in range(5))

def conf_pts(a, b):
    d = len(a)
    return all(min((a[i]-b[i]) % 7, (b[i]-a[i]) % 7) <= 1 for i in range(d))

def independent(pts):
    pts = list(pts)
    for i in range(len(pts)):
        for j in range(i+1, len(pts)):
            if conf_pts(pts[i], pts[j]):
                return False
    return True

def cross_independent(A, B):
    for a in A:
        for b in B:
            if conf_pts(a, b):
                return False
    return True

def decode_seed_point(x):
    return tuple(x)
