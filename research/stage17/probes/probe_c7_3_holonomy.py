import itertools
from collections import defaultdict, deque

def c7_adj(u, v):
    d = abs(u - v)
    return min(d, 7 - d) <= 1

def c7_2_adj(p, q):
    return c7_adj(p[0], q[0]) and c7_adj(p[1], q[1])

# Enumerate all size-10 independent sets of C_7^2 via backtracking on rows
# First, all independent sets of C_7 of size 1, 2, 3
is_c7 = {k: [] for k in range(4)}
for mask in range(1 << 7):
    pts = [i for i in range(7) if (mask >> i) & 1]
    ok = True
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if c7_adj(pts[i], pts[j]):
                ok = False
                break
        if not ok:
            break
    if ok:
        is_c7[len(pts)].append(mask)

# Compatibility between adjacent rows: mask1 & mask2 == 0 and mask1 | mask2 is an indep set of C_7
all_is_masks = set()
for k in range(4):
    all_is_masks.update(is_c7[k])

compat = defaultdict(list)
for k1 in [0, 1, 2, 3]:
    for m1 in is_c7[k1]:
        for k2 in [0, 1, 2, 3]:
            for m2 in is_c7[k2]:
                if (m1 & m2) == 0 and (m1 | m2) in all_is_masks:
                    compat[m1].append(m2)

# Find all 7-cycles of masks with total popcount = 10
pop = {m: bin(m).count("1") for m in all_is_masks}
indep10 = []

for m0 in is_c7[0] + is_c7[1] + is_c7[2] + is_c7[3]:
    stack = [(m0, [m0], pop[m0])]
    while stack:
        curr, path, total = stack.pop()
        d = len(path)
        if d == 7:
            if total == 10 and m0 in compat[curr]:
                indep10.append(tuple(path))
            continue
        rem = 7 - d
        # Max remaining sum: adjacent pairs <= 3, so rem vertices can add at most ((rem + 1)//2)*3
        if total + ((rem + 1) // 2) * 3 < 10:
            continue
        for nxt in compat[curr]:
            nt = total + pop[nxt]
            if nt <= 10:
                stack.append((nxt, path + [nxt], nt))

print(f"Total size-10 indep sets of C_7^2: {len(indep10)}")

# Orbits under Z_7^2 translation and dihedral D_7 x D_7 x Z_2
def shift_set(S, dx, dy):
    res = [0] * 7
    for y in range(7):
        m = S[y]
        nm = 0
        for x in range(7):
            if (m >> x) & 1:
                nm |= 1 << ((x + dx) % 7)
        res[(y + dy) % 7] = nm
    return tuple(res)

seen = set()
orbits = []
for S in indep10:
    if S in seen:
        continue
    orb = set()
    for dx in range(7):
        for dy in range(7):
            orb.add(shift_set(S, dx, dy))
    seen.update(orb)
    orbits.append((S, len(orb)))

print(f"Number of Z_7^2 translation orbits of size-10 IS in C_7^2: {len(orbits)}")
for idx, (S, sz) in enumerate(orbits):
    pts = [(x, y) for y in range(7) for x in range(7) if (S[y] >> x) & 1]
    if idx < 10:
        print(f"  Orbit {idx}: size={sz}, pts={pts}")

# Now build five_adj: vertices = 5-subsets of size-10 IS, edges = complementary 5-subsets in a size-10 IS
five_adj = defaultdict(set)
for S in indep10:
    pts = tuple(sorted((x, y) for y in range(7) for x in range(7) if (S[y] >> x) & 1))
    ptset = set(pts)
    for comb in itertools.combinations(pts, 5):
        if pts[0] in comb:
            comp = tuple(sorted(ptset - set(comb)))
            five_adj[comb].add(comp)
            five_adj[comp].add(comb)

print(f"five_adj vertices: {len(five_adj)}, edges: {sum(len(v) for v in five_adj.values()) // 2}")

# Connected components and bipartiteness / shortest odd cycle
visited = set()
comps = []
for v in five_adj:
    if v in visited:
        continue
    comp = []
    q = deque([v])
    visited.add(v)
    while q:
        u = q.popleft()
        comp.append(u)
        for w in five_adj[u]:
            if w not in visited:
                visited.add(w)
                q.append(w)
    comps.append(comp)

print(f"Number of connected components: {len(comps)}")
comp_summary = defaultdict(int)
nonbip_comps = []
for comp in comps:
    # BFS bipartiteness and min odd cycle from one vertex (or sample)
    color = {comp[0]: 0}
    q = deque([comp[0]])
    is_bip = True
    while q:
        u = q.popleft()
        for w in five_adj[u]:
            if w not in color:
                color[w] = 1 - color[u]
                q.append(w)
            elif color[w] == color[u]:
                is_bip = False
    comp_summary[(len(comp), is_bip)] += 1
    if not is_bip:
        nonbip_comps.append(comp)

print("Component summary (size, is_bipartite): count =", dict(comp_summary))

# Analyze one non-bipartite component in detail!
if nonbip_comps:
    C = nonbip_comps[0]
    print(f"\nAnalyzing non-bipartite component of size {len(C)}:")
    # Check degree distribution
    degs = defaultdict(int)
    for u in C:
        degs[len(five_adj[u])] += 1
    print("  Degree dist:", dict(degs))
    # Check Z_7^2 action on this component!
    Cset = set(C)
    def shift_pts(pts, dx, dy):
        return tuple(sorted(((x + dx) % 7, (y + dy) % 7) for x, y in pts))
    # Find which translations preserve C
    stab_trans = []
    for dx in range(7):
        for dy in range(7):
            if shift_pts(C[0], dx, dy) in Cset:
                stab_trans.append((dx, dy))
    print(f"  Translations preserving component ({len(stab_trans)}): {stab_trans}")
    # Shortest odd cycle in C and its net Z_7^2 displacement if we quotient by Z_7^2!
    # Wait: let's look at the quotient graph C / Z_7^2!
    # Map each vertex in C to its canonical Z_7^2 orbit rep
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
                    best_s = (dx, dy) # shift_pts(u, dx, dy) == best
        orb_rep[u] = best
        orb_shift[u] = best_s
    reps = sorted(set(orb_rep.values()))
    print(f"  Number of Z_7^2 orbits in this component: {len(reps)}")
    # Quotient graph edges labeled by Z_7^2 holonomy!
    # If u -> v is an edge, u = shift(rep(u), -su), v = shift(rep(v), -sv)
    # Wait: shift(u, su) = rep(u) => u = rep(u) - su
    # Relative shift from u to v: when rep(u) is at 0, u is at -su, so shifting by +su puts u at rep(u) and v at rep(v) + (su - sv)!
    q_edges = defaultdict(list)
    for r in reps:
        for w in five_adj[r]:
            rw = orb_rep[w]
            sw = orb_shift[w]
            # shift(w, sw) = rw => w = rw - sw
            disp = ((-sw[0]) % 7, (-sw[1]) % 7)
            q_edges[r].append((rw, disp))
    print("  Quotient graph vertices & transitions (target_idx, displacement mod 7):")
    r2i = {r: i for i, r in enumerate(reps)}
    for i, r in enumerate(reps):
        ed = [(r2i[rw], disp) for rw, disp in q_edges[r]]
        print(f"    v{i} (deg {len(ed)}): {ed}")
    # Check bipartiteness of quotient graph and odd cycles in quotient graph!
    qcolor = {0: 0}
    qq = deque([0])
    qbip = True
    while qq:
        u = qq.popleft()
        for rw, disp in q_edges[reps[u]]:
            v = r2i[rw]
            if v not in qcolor:
                qcolor[v] = 1 - qcolor[u]
                qq.append(v)
            elif qcolor[v] == qcolor[u]:
                qbip = False
    print(f"  Quotient graph bipartite? {qbip}")
    # Find shortest odd cycle in quotient graph and its holonomy in Z_7^2!
    # BFS over (v, parity) from each vertex
    min_q_odd = 999
    odd_holonomies = set()
    for start in range(len(reps)):
        # BFS tracking (v, parity, dist, disp_x, disp_y) up to dist 9
        dist_seen = {}
        q = deque([(start, 0, 0, 0, 0)])
        dist_seen[(start, 0, 0, 0)] = 0
        while q:
            u, par, d, hx, hy = q.popleft()
            if d >= 9:
                continue
            for rw, (dx, dy) in q_edges[reps[u]]:
                v = r2i[rw]
                npar = 1 - par
                nhx = (hx + dx) % 7
                nhy = (hy + dy) % 7
                nd = d + 1
                if v == start and npar == 1:
                    if nd < min_q_odd:
                        min_q_odd = nd
                    if nd <= 7:
                        odd_holonomies.add((nd, nhx, nhy))
                state = (v, npar, nhx, nhy)
                if state not in dist_seen:
                    dist_seen[state] = nd
                    q.append((v, npar, nd, nhx, nhy))
    print(f"  Shortest odd closed walk in quotient graph: {min_q_odd}")
    print(f"  All (odd_len <= 7, holonomy_x, holonomy_y) in quotient graph:")
    for item in sorted(odd_holonomies):
        print(f"    len={item[0]}, hol=({item[1]}, {item[2]})")
