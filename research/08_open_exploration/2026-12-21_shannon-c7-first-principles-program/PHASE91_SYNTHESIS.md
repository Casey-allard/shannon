# Phase 91 synthesis — n27 holds; higher additive families recorded

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; no lower n27; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-91 ledger: **29 entries, 0 solution claims**.

## n27 record holds

Direct structural search around n27 = n18 D2069 ⊕ n9 Kopt D47
(`R_phi=1.2391139908767391443…`, rank9, D97243,
piv [0,1,2,3,5,9,18,20,22], hitting 40,353,606 nonzero words) found no
lower n27 and no R_phi≤0.  Pod E w2’s exhaustive single-column W-mixing
checked 3,078 states with 0 below baseline; Pod E w3 verified the exact
product-order decomposition and all 4,686,825 interleavings neutral
(R_phi additive); Pod E w5 baseline 112/112 PASS; Pod S no lower.
No automatic propagation: n30/n48/n51/n54 stay unchanged; n48 also
equals n27new ⊕ n21.

## Newly recorded n57/n60 additive minima (not improvements)

- **n57 = n21² ⊕ n15**, rank19, D33,562,592,483,
  **`R_phi=2.5812805763872247363…`**, R2 `1.632193462456797342…`.
- **n60 = n21² ⊕ n18**, rank20, D123,341,037,029,
  **`R_phi=2.7139443239962665828…`**, R2 `1.728166370898354896…`.

Both were newly recorded explicit additive minima, equal to the old/no-C
DP values within rounding; neither is a strict improvement over a prior
explicit record.  A different candidate n30⊕n27 is worse.

## Higher periodic additive families

The new n27 and n9 factors generate two periodic families:

- **n = 27 + 21k, k=2..10**: n69, n90, n111, n132, n153, n174, n195,
  n216, n237, decomposition n27new ⊕ k·n21, rank 9+7k,
  D = 97243×7721^k.  Each improves the old/no-C DP minimum by
  `.004631223632738…`.  Examples: n69 `3.132909611212978…`,
  n90 `4.079807421381097…`, n237 `10.70809209255793…`.
- **n = 9 + 21k, k=3..10**: n72, n93, n114, n135, n156, n177, n198,
  n219, decomposition n9 Kopt ⊕ k·n21, rank 3+7k,
  D = 47×7721^k.  Each improves the old/no-C DP minimum by
  `.009106814717142…`.  Examples: n72 `3.259658717721069…`,
  n93 `4.206556527889188…`, n219 `9.887943388897903…`.

These are newly recorded explicit additive improvements over prior/no-C
DP minima, verified via block-diagonal rank/D/hist and additive metric
identities; huge D sets were not enumerated.  No R_phi≤0 and no negative
R2; R_phi remains the sole live positive entropy relaxation.
