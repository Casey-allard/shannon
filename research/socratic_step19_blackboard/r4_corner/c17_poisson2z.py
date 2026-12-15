"""Poisson-limit corner constant of a fixed 2-zone code file, optimised over zone length T."""
import sys, math
from scipy.optimize import minimize_scalar
def lev(p): return sum(1 for _ in p.split("|")[1::2])
fn, L = sys.argv[1], int(sys.argv[2])
with open(fn) as fh:
    rows = [[z.strip() for z in l.split("||")] for l in fh if l.strip()]
core = [r for r in rows if lev(r[0]) <= L and lev(r[1]) <= L]
S = sorted(set(r[1] for r in rows if lev(r[0]) > L and lev(r[1]) <= L))
def c(T):
    p = lambda l: T ** l / math.factorial(l)
    tail = math.exp(T) - sum(p(l) for l in range(L + 1))
    F = sum(p(lev(a)) * p(lev(b)) for a, b in core) + 2 * tail * sum(p(lev(s)) for s in S) + tail ** 2
    return math.log(F) / (2 * T)
r = minimize_scalar(lambda T: -c(T), bounds=(0.05, 4), method="bounded", options={"xatol": 1e-9})
print(f"{fn}: core={len(core)} S={len(S)}  c_max={-r.fun:.6f} at zone T={r.x:.4f}  (c at 0.6: {c(0.6):.6f})")
