# Pod L — PHASE 4 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-66`. Earlier ledgers remain valid.

| id | claim | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P4-01 | row-fibre relaxation | 1379 maximal cliques (49 size8+1330 size7); integers m_x∈[0,4], Σ_{x∈C}m_x≤4; LP24.5, integer max23 | PodV c7-v-w5; lead/w3/w4/w5 reproduced | — | **EXACT ILP** |
| P4-02 | all size-23 optima 0/1 | transitivity: m_0≥2 ⇒ max22 (m_0≥3→19, m_0≥4→16); w3 binary z optimum0 | lead MILP; w3 | — | **EXACT** |
| P4-03 | support orbit | all 0/1 size-23 supports = one Aut(Q) orbit size147 (stabilizer2; 69 contain0); 147 no-good cuts + binary sum23 + clique constraints infeasible | lead verify_support_orbit; w3; w1 78 supports all in orbit | — | **EXACT computer-assisted** |
| P4-04 | no 23-set lift | 0/1 lift ⇔ graph hom Q[S0]→complement(Q) (H=23 vertices,128 edges,degrees(12^8,11^10,10^5),204 triangles,101 K4s); AC+MRV backtracking INFEASIBLE (lead C++/Python1128 nodes, w3 23 nodes, w1 24 nodes) | lead/w3/w1 | — | **EXACT exhaustive CSP** |
| P4-05 | **21≤α(Q²)≤22** | lower21 verified Phase-3 21-set; upper22 from P4-01..04; α(G′)∈[20,21]; exact open {21,22} | this report | no22-set found | **RIGOROUS interval** |
| P4-06 | finite defect | δ₂≥1−22/27.21453015=0.1916083108; φ₂≥0.00421115351 | w3 | finite only | **PROVED finite** |
| P4-07 | G′ theta | order-72 isotypic bases: 27 irreps(12×1d+15×2d),1672 cols, max|BᴴB−I|=6.36e−14, Σd·m=1672,Σm²=42816; 6759 edge orbits; barrier stalled y≈1915; no value | w2 | θ(G′) unsolved; 20≤α(G′)≤θ(G′)≤27.21453 | **BASES exact; SDP open** |
| P4-08 | multiplicative upper <θ(Q) | none: θ,θ′,Delsarte LP=θ(Q); fractional Haemers √21≤Θ(Q)≤H_f≤H≤6.125; no d/s<5.21675 | w2/w5 | open | **NEGATIVE search** |
| P4-09 | 22/23/22-set search | no22-set (w5 26 supports min-conflicts/FC; w1/w5 ILS; support MILP timeout); exact remains {21,22} | w1/w5 | — | **HONEST NEGATIVE** |
| P4-10 | conditional | Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7); contrapositive Θ(C7)<θ ⇒ Θ(Q)<θ(Q); converse not established | Phase3/4 | open | **PROVED one-way** |
| P4-11 | audit/retraction | Phase3 lead invalid exact_alpha_q2_milp retracted; w1 qh_rowlp lp_bound corrected to LP24.5/ILP23 | PodV; w1 | — | **RETRACTED/CORRECTED** |

## Summary
- **New rigorous:** `21≤α(Q²)≤22` (upper22 via row-fibre integrality +
  unique Aut orbit147 + no homomorphism Q[S0]→complement(Q); lead/w3/w1
  independent). Finite defect bounds improved.
- **Open:** exact α(Q²)∈{21,22}; θ(G′) SDP; Θ(Q)=θ(Q); fractional Haemers
  <θ(Q); theta-rate family; uniform defect gap.
- **Bottom line:** no finite-only Θ claim; one-way conditional retained.
