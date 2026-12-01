#!/usr/bin/env python3
"""Independent red-team exhaustive check of Proposition W7.3 (C_7^c -> C_7^m min m=4)."""
import itertools

def d7(a, b):
    x = (a - b) % 7
    return min(x, 7 - x)

# C_7^c is isomorphic to C_7(1,2): edges at dist 1,2; non-edges at dist 3 ({t, t+3})
max_sep = 0
best_maps = []
for f1, f2, f3, f4, f5, f6 in itertools.product(range(7), repeat=6):
    f = (0, f1, f2, f3, f4, f5, f6)
    ok = True
    for t in range(7):
        if d7(f[t], f[(t + 1) % 7]) > 1 or d7(f[t], f[(t + 2) % 7]) > 1:
            ok = False
            break
    if not ok:
        continue
    sep = sum(1 for t in range(7) if d7(f[t], f[(t + 3) % 7]) >= 2)
    if sep > max_sep:
        max_sep = sep
        best_maps = [f]
    elif sep == max_sep:
        best_maps.append(f)

print(f"Exhaustive check over 7^6=117649 maps: max non-edges separated by 1 coord = {max_sep}")
print(f"Number of attaining maps (with f(0)=0): {len(best_maps)}")
print(f"Sample attaining maps: {best_maps[:6]}")

# Verify explicit 4-coord embedding with peaks at t = 0, 1, 2, 3
base = [0, 1, 1, 2, 1, 1, 0]  # peak at t=3
coords = [[base[(t - (p - 3)) % 7] for t in range(7)] for p in (0, 1, 2, 3)]
pts = [tuple(coords[c][t] for c in range(4)) for t in range(7)]
for u in range(7):
    for v in range(u + 1, 7):
        adj_c7c = (d7(u, v) in (1, 2))
        adj_prod = all(d7(pts[u][c], pts[v][c]) <= 1 for c in range(4))
        assert adj_c7c == adj_prod, f"Mismatch at ({u},{v}): {adj_c7c} vs {adj_prod}"
print("Explicit 4-coord induced embedding C_7^c -> C_7^4 VERIFIED EXACT!")
