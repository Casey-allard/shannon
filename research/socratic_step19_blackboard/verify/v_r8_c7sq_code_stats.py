"""Fibre-count statistics of the uniform mixture over ALL maximum independent sets (size 10) of C7 x C7.
Compare with the Las2 optimum's statistics (r8 s7.5): E[z]=1.4304, within=0.8648, ratios 0.908/1.052/0.979."""
import itertools
q = 7
V = [(i, h) for i in range(q) for h in range(q)]
def cyc(a, b): return min((a - b) % q, (b - a) % q)
def adj(u, v): return u != v and cyc(u[0], v[0]) <= 1 and cyc(u[1], v[1]) <= 1
idx = {v: k for k, v in enumerate(V)}
nbr = [sum(1 << idx[w] for w in V if adj(v, w) or w == v) for v in V]
sols = []
def rec(start, chosen, banned):
    if len(chosen) == 10: sols.append(tuple(chosen)); return
    if len(chosen) + (len(V) - start) < 10: return
    for k in range(start, len(V)):
        if banned >> k & 1: continue
        # bound: remaining free vertices
        rec(k + 1, chosen + [k], banned | nbr[k])
rec(0, [], 0)
print("number of maximum independent sets (size 10):", len(sols))
n = len(sols)
z = [[sum(1 for k in s if V[k][1] == h) for h in range(q)] for s in sols]
Ez = sum(c[0] for c in z) / n
within = sum(c[0] * (c[0] - 1) for c in z) / n
print(f"E[z]={Ez:.6f}  E[z(z-1)] within fibre={within:.6f}")
for d in (1, 2, 3):
    m = sum(c[0] * c[d] for c in z) / n
    print(f"fibre distance {d}: E[z_0 z_d]={m:.6f}  ratio={m / Ez**2:.6f}")
