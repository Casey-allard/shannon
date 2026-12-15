# Track H: Haemers / minrank on the uncompressed baseR5 vertex set (G₇₁₀ = 32K₁ ⊔ G₆₇₈)

Scripts are `h1_structure.py`, `h2_anchor_matching.py`, `h3_domination.py` and `h4_port_anatomy.py`. Data come from Step 18 (read-only).

## H-facts (computed and exact)

1. **Partition.** G₆₇₈ = S₁ ∪ S₂ ∪ P.
   - S₁ and S₂ are disjoint maximum independent sets, |S₁| = |S₂| = 335 = α(G₆₇₈).
   - The bipartite graph B between S₁ and S₂ has 1,970 edges and a perfect matching.
   - P consists of 8 ports, pairwise non-adjacent.
2. **Every port is anchored.** Each port p has exactly one neighbour a(p) on one side:
   - 4 ports are anchored in S₁ and 4 in S₂;
   - the 8 anchors are distinct;
   - the other side meets N(p) in 5–6 vertices.
3. **No common neighbours.** For every port, N(a(p)) ∩ N(p) = ∅. Hence **G₆₇₈ is triangle-free**: its cliques are edges and singletons.
4. **χ̄(G₆₇₈) = 339** (exact clique-cover CP-SAT, OPT = bound). χ̄_f = 339 as well, because G₆₇₈ has a perfect matching of size 339.
5. **No domination.** There is no pair u ≠ v with N[u] ⊆ N[v] in G₇₁₀ or in g3frame. G_bridge900 loses 50 dominated vertices, its α stays 367, and it remains non-bipartite.

## Theorem H1 (Port-Anchor Rigidity) [PROVED]

**Setting.** G = S₁ ∪ S₂ ∪ P, where S₁ and S₂ are disjoint independent sets with |S₁| = |S₂| = α(G) = s. Every port p ∈ P has a unique neighbour a(p) on some side, and N(p) ∩ N(a(p)) = ∅.

**Claim.** For every field F, minrk_F(G) = s implies that the pruned bipartite pattern B′ has a perfect matching. B′ is defined by:
- deleting from the anchor's row or column every edge to a vertex outside N(p);
- deleting the edge (a, b) whenever a and b are anchors of ports on opposite sides.

For G₆₇₈ the anchor rows and columns of B′ are empty, so minrk_F(G₆₇₈) ≥ 336 for every field F.

**Proof.**
1. Let M = UVᵀ fit G with rank s.
2. M restricted to S₁×S₁ is an invertible diagonal matrix, so {u_i : i ∈ S₁} is a basis. Choose coordinates with U_{S₁} = Id and V_{S₁} = D.
3. Then the rows of U_{S₂} have their support in the B-pattern. Since M restricted to S₂×S₂ = U_{S₂}V_{S₂}ᵀ is invertible diagonal, U_{S₂} is invertible.
4. Take a port p anchored at a ∈ S₁. The zero constraints on S₁ \ N(p) force u_p ∈ span{e_a} and v_p ∈ span{e_a}.
5. The zero constraints on S₂ \ N(p) then force (U_{S₂})_{x,a} = 0 for every x ∉ N(p).
6. Ports anchored in S₂ are handled the same way, using the dual basis {u_b}.
7. Cross-anchor zeros come from the condition ⟨u_p, v_q⟩ = 0 between non-adjacent ports p and q.
8. An invertible matrix supported on B′ᵀ needs a perfect matching in B′. ∎

**Consequence.** Over every field, the Haemers bound gives Θ(G₇₁₀) ≤ 32 + minrk ≥ 368. Haemers can never certify Θ(G₇₁₀) = 367, and since minrk is an integer it can never get below the C23 threshold 367.5485.

## Status of the capacity question for this vertex set

Θ(G₆₇₈) ∈ [335, ϑ(G₆₇₈) ≈ 336.54]. The C23 threshold is Θ(G₆₇₈) > 335.5485.

| Bound | Value | Decides? |
|---|---|---|
| ϑ | 336.54 | no |
| minrk_F | ≥ 336, every field | no |
| χ̄_f | 339 | no |
| Domination reduction | does not apply | no |
| Fractional Haemers H_f^F | unknown | open: the only remaining spectral point that could certify ≤ 335.5485 and so close avenue P1 over this set |

**Lower-bound side.** α(G₇₁₀²) ≥ 134,753 = 367² + 8², which is S2a with b = 8 ports. Exact pentagon-vs-singleton packing gives no gain.

**Open.** G₆₇₈ is a concrete 678-vertex triangle-free "Shannon laboratory" graph. Every standard upper bound lies above the C23 threshold. The best known construction, S2a, gives Θ(G₇₁₀) ≥ 134,753^{1/2} = 367.087, i.e. Θ(G₆₇₈) ≥ 335.087. That is above α but below the 335.5485 needed. Deciding Θ(G₆₇₈) ≷ 335.5485 is a well-posed finite-graph problem whose "above" answer would move the C₇ corridor.

## H-fact 6: the ϑ-excess is global, not local [NUMERIC, CLARABEL]

Port-to-port graph distances in G₆₇₈ range from 2 to 5.

Every ball of radius r around a port, for r = 2 and r = 3, has ϑ equal to α:

| Radius | Ball sizes | ϑ = α values | Sum of local excesses |
|---|---|---|---|
| 2 | 16–37 | 12–29 | 0 |
| 3 | 70–132 | 47–96 | ≤ 2e-6 |

Yet ϑ(G₆₇₈) − α = 1.54. So the excess comes only from long-range structure, namely odd cycles that close through the bipartite core across several ports. Local pentagons through a port (length 5) carry none of it.

This explains why the local gadget seal (opus_lb, |K| ≤ 4), the R3 disjoint-union lemma and the pentagon-packing CP-SAT all find zero gain. Any real capacity above α must come from long-odd-cycle-type (C_{2k+1}-like) structure at the global scale.

For comparison:
- α(C_{2k+1}²) = ⌊k(2k+1)/2⌋, so a long odd cycle already gains about +1/4 per coordinate at the square.
- The known gain here is S2a's +b² = 64 at the square, i.e. Θ(G₇₁₀) ≥ √134,753 ≈ 367.087.
