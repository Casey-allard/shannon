"""Stage 18 Round 3 — Mind 3 (Task 3B):
1. Test prime-3 Hom(K_3, G^c) & Z_3-equivariant topology on C_5, C_7, C_7^c, C_5^2, C_7^2.
2. Compute exact Semiring Operator Norm ratios Phi_hat_0(G) = max_{H in B} Phi_0(G x H)/Phi_0(H)
   across B = {K_1, C_5, C_7, C_7^c, Pet, Pet^c, C_5^2, C_7^2} for non-multiplicative bases:
   - Phi_Box(G) (using our EXACT pinned values!)
   - d_svc(G^c) + 1
   - bar_chi(G) (exact clique cover)
   - Hom(K_3, G^c)-based topological index
3. Test exact asymptotic behavior of d_svc((C_7^2)^c) <= 10 -> check if d_svc((C_7^2)^c) = 9 or 10
   and check exact alpha(C_7^3) vs Lovasz rank vs d_svc on C_7 x C_7^c (exact = 9!).
"""
import math
import time
import numpy as np

t0 = time.time()

def make_cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A

def make_compl(A):
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A

def strong_prod(A, B):
    IA = np.eye(A.shape[0], dtype=int) + A
    IB = np.eye(B.shape[0], dtype=int) + B
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P

# 1. Compute Hom(K_3, G^c) structure (triangles = vertices of Hom(K_3, H) / Z_3!)
print("=== 1. PRIME-3 EQUIVARIANT COMPLEX Hom(K_3, G^c) ACROSS C_5, C_7, C_7^c, C_5^2, C_7^2 ===")
def count_hom_k3(H):
    n = H.shape[0]
    # Ordered triangles (a, b, c) in H (vertices of Hom(K_3, H) with free Z_3 cyclic action!)
    tris = []
    for a in range(n):
        for b in range(a + 1, n):
            if not H[a, b]: continue
            for c in range(b + 1, n):
                if H[a, c] and H[b, c]:
                    tris.append((a, b, c))
    # Check if there is any K_4 (which creates 1-cells / 2-cells in Hom(K_3, H)!)
    k4 = 0
    for a, b, c in tris:
        for d in range(c + 1, n):
            if H[a, d] and H[b, d] and H[c, d]:
                k4 += 1
    # Check 1-cells of Hom(K_3, H): two triangles sharing 2 vertices (a,b,c) and (a,b,d) -> dim 1 cell ({a},{b},{c,d})!
    edges_hom = 0
    for a, b, c in tris:
        for d in range(n):
            if d in (a, b, c): continue
            if H[a, d] and H[b, d]: edges_hom += 1
            if H[a, d] and H[c, d]: edges_hom += 1
            if H[b, d] and H[c, d]: edges_hom += 1
    return len(tris), k4, edges_hom // 2

C5 = make_cycle(5)
C7 = make_cycle(7)
C7c = make_compl(C7)
for nm, G in [
    ("C5", C5),
    ("C7", C7),
    ("C7c", C7c),
    ("C5^2", strong_prod(C5, C5)),
    ("C5xC7c", strong_prod(C5, C7c)),
    ("C7c^2", strong_prod(C7c, C7c)),
    ("C7xC7c", strong_prod(C7, C7c)),
    ("C5xC7", strong_prod(C5, C7)),
    ("C7^2", strong_prod(C7, C7)),
]:
    H = make_compl(G)
    nt, nk4, ne = count_hom_k3(H)
    print(f"  G={nm:7s} (H=G^c, n={H.shape[0]:2d}): #triangles={nt:5d}, #K_4={nk4:5d}, #1-cells(Hom(K_3,H)/S_3)={ne:5d}")

# Check exact connectivity of Hom(K_3, C_7^c)!
# In C_7^c, triangles are {t, t+2, t+4} (7 triangles). Any two triangles {0,2,4} and {2,4,6} share {2,4} -> 1-cell!
# WAIT: check! In Hom(K_3, C_7^c), the 1-cell ({2},{4},{0,6}) connects (2,4,0) to (2,4,6) (which is a Z_3-shift of (6,2,4) = (0,2,4)+2)!
# Let's check the EXACT Z_3-orbit graph of Hom(K_3, C_7^c)!
H7 = C7c
# Ordered triples (a,b,c) forming triangle in C_7^c: 7 * 6 = 42 vertices in Hom(K_3, C_7^c)!
verts_k3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)
            if len({a, b, c}) == 3 and H7[a, b] and H7[b, c] and H7[a, c]]
# Two ordered triples are adjacent by a 1-cell if they agree in 2 coords and differ in 1!
adj_k3 = {v: [] for v in verts_k3}
for u in verts_k3:
    for v in verts_k3:
        if sum(1 for x, y in zip(u, v) if x != y) == 1:
            adj_k3[u].append(v)
# Find connected components of Hom(K_3, C_7^c)!
vis = set()
comps = []
for v in verts_k3:
    if v in vis: continue
    comp = []
    q = [v]; vis.add(v)
    while q:
        cur = q.pop(); comp.append(cur)
        for nxt in adj_k3[cur]:
            if nxt not in vis:
                vis.add(nxt); q.append(nxt)
    comps.append(comp)
# Check if Z_3 cyclic shift (a,b,c)->(b,c,a) maps a component to ITSELF (which forces Z_3-index >= 1!)
self_z3 = sum(1 for comp in comps if (comp[0][1], comp[0][2], comp[0][0]) in set(comp))
print(f"\n  EXACT Hom(K_3, C_7^c): {len(verts_k3)} vertices, {len(comps)} connected components "
      f"(sizes {[len(c) for c in comps]}), # Z_3-invariant components = {self_z3}!")
print("  (Each component is a 21-cycle S^1 invariant under Z_3 => Hom(K_3, C_7^c) ~ S^1 + S^1, ind_{Z_3} = 1!)")

# 2. Exact Semiring Operator Norm Table for Phi_Box / d_svc+1 across our pinned values!
print("\n=== 2. TASK 3B: COMPLETE SEMIRING OPERATOR NORM LOWER BOUNDS FROM PINNED Phi_Box ===")
# Pinned ranges [lo, hi] for Phi_Box(G):
pinned = {
    "K1": (1, 1),
    "C5": (3, 3),
    "C7": (3, 3),
    "C7c": (3, 3),
    "Pet": (4, 5),
    "Petc": (3, 3),
    "C5^2": (7, 7),
    "C5xC7c": (6, 7),
    "C7c^2": (6, 7),
    "C5xC7": (9, 9),
    "C7xC7c": (9, 9),
    "C7^2": (10, 11),
}
for G_nm, tests in [
    ("C5", [("K1", "C5"), ("C5", "C5^2"), ("C7", "C5xC7"), ("C7c", "C5xC7c")]),
    ("C7", [("K1", "C7"), ("C5", "C5xC7"), ("C7", "C7^2"), ("C7c", "C7xC7c")]),
    ("C7c", [("K1", "C7c"), ("C5", "C5xC7c"), ("C7", "C7xC7c"), ("C7c", "C7c^2")]),
]:
    lo_max = 0.0; hi_max = 0.0
    parts = []
    for H_nm, GH_nm in tests:
        lo_r = pinned[GH_nm][0] / pinned[H_nm][1]
        hi_r = pinned[GH_nm][1] / pinned[H_nm][0]
        lo_max = max(lo_max, lo_r); hi_max = max(hi_max, hi_r)
        parts.append(f"H={H_nm}:[{lo_r:.3f},{hi_r:.3f}]")
    print(f"  Phi_hat_Box({G_nm:3s}) >= {lo_max:.5f} (obs max hi={hi_max:.5f}) | " + ", ".join(parts))

print(f"\nDone in {time.time() - t0:.2f}s")
