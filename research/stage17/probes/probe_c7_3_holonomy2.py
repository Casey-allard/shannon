import itertools
from collections import defaultdict, deque

def c7_adj(u, v):
    d = abs(u - v)
    return min(d, 7 - d) <= 1

is_c7 = {k: [] for k in range(4)}
for mask in range(1 << 7):
    pts = [i for i in range(7) if (mask >> i) & 1]
    if all(not c7_adj(pts[i], pts[j]) for i in range(len(pts)) for j in range(i+1, len(pts))):
        is_c7[len(pts)].append(mask)

all_is_masks = set().union(*is_c7.values())
pop = {m: bin(m).count("1") for m in all_is_masks}
compat = defaultdict(list)
for m1 in all_is_masks:
    for m2 in all_is_masks:
        if (m1 & m2) == 0 and (m1 | m2) in all_is_masks:
            compat[m1].append(m2)

indep10 = []
for m0 in is_c7[1] + is_c7[2]:
    stack = [(m0, [m0], pop[m0])]
    while stack:
        curr, path, total = stack.pop()
        d = len(path)
        if d == 7:
            if total == 10 and m0 in compat[curr]:
                indep10.append(tuple(path))
            continue
        rem = 7 - d
        if total + ((rem + 1) // 2) * 3 < 10:
            continue
        for nxt in compat[curr]:
            nt = total + pop[nxt]
            if nt <= 10:
                stack.append((nxt, path + [nxt], nt))

five_adj = defaultdict(set)
for S in indep10:
    pts = tuple(sorted((x, y) for y in range(7) for x in range(7) if (S[y] >> x) & 1))
    ptset = set(pts)
    for comb in itertools.combinations(pts, 5):
        if pts[0] in comb:
            comp = tuple(sorted(ptset - set(comb)))
            five_adj[comb].add(comp)
            five_adj[comp].add(comb)

visited = set()
nonbip_comps = []
for v in five_adj:
    if v in visited:
        continue
    comp = []
    q = deque([v])
    visited.add(v)
    color = {v: 0}
    is_bip = True
    while q:
        u = q.popleft()
        comp.append(u)
        for w in five_adj[u]:
            if w not in visited:
                visited.add(w)
                color[w] = 1 - color[u]
                q.append(w)
            elif color[w] == color[u]:
                is_bip = False
    if not is_bip:
        nonbip_comps.append(comp)

def shift_pts(pts, dx, dy):
    return tuple(sorted(((x + dx) % 7, (y + dy) % 7) for x, y in pts))

for ci, C in enumerate(nonbip_comps):
    print(f"\n=== Non-bipartite component #{ci}, size={len(C)} ===")
    # Check shortest odd cycle directly in C using BFS from a few vertices (since Z_7^2 acts on C)
    orb_rep = {}
    orb_shift = {}
    for u in C:
        best = None
        best_s = None
        for dx in range(7):
            for dy in range(7):
                su = shift_pts(u, dx, dy)
                if best is None or su < best:
                    best = su
                    best_s = (dx, dy)
        orb_rep[u] = best
        orb_shift[u] = best_s
    reps = sorted(set(orb_rep.values()))
    r2i = {r: i for i, r in enumerate(reps)}
    print(f"  Z_7^2 orbits: {len(reps)}, size/49 = {len(C)/49}")
    # Inspect one orbit rep's actual coordinates!
    print(f"  Sample rep 0: {reps[0]}")
    # Check x-projection and y-projection sizes of all reps
    x_projs = set(len(set(x for x, y in r)) for r in reps)
    y_projs = set(len(set(y for x, y in r)) for r in reps)
    print(f"  Distinct x-coords per vertex: {x_projs}, y-coords: {y_projs}")
    # Check exact shortest odd cycle in C via BFS over (rep, parity, hx, hy)
    q_edges = defaultdict(list)
    for r in reps:
        for w in five_adj[r]:
            rw = orb_rep[w]
            sw = orb_shift[w]
            disp = ((-sw[0]) % 7, (-sw[1]) % 7)
            q_edges[r2i[r]].append((r2i[rw], disp))

    # Find shortest odd cycle with hol=(0,0) in C
    min_odd_00 = 999
    odd_by_len = defaultdict(set)
    for start in range(len(reps)):
        dist = {(start, 0, 0, 0): 0}
        q = deque([(start, 0, 0, 0)])
        while q:
            u, par, hx, hy = q.popleft()
            d = dist[(u, par, hx, hy)]
            if d >= min(min_odd_00, 23):
                continue
            for v, (dx, dy) in q_edges[u]:
                npar = 1 - par
                nhx = (hx + dx) % 7
                nhy = (hy + dy) % 7
                nd = d + 1
                if v == start and npar == 1:
                    if nd <= 11:
                        odd_by_len[nd].add((nhx, nhy))
                    if nhx == 0 and nhy == 0 and nd < min_odd_00:
                        min_odd_00 = nd
                st = (v, npar, nhx, nhy)
                if st not in dist:
                    dist[st] = nd
                    q.append(st)
    print(f"  Exact shortest odd closed walk in C (hol=(0,0)): {min_odd_00}")
    for L in sorted(odd_by_len):
        if L <= 9:
            print(f"    len={L} holonomies ({len(odd_by_len[L])}): {sorted(odd_by_len[L])}")

    # Inspect the smallest nonbip component (size 245 = 5 * 49) in full!
    if len(reps) <= 25:
        print("  ALL quotient reps & edges:")
        for i, r in enumerate(reps):
            sum_x = sum(x for x, y in r) % 7
            sum_y = sum(y for x, y in r) % 7
            ed = q_edges[i]
            print(f"    v{i} pts={r} sum=({sum_x},{sum_y}) edges={ed}")
