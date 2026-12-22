# Phase 36 synthesis — n=21 7D hitting-plane scan: n9 remains minimum

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-36 ledger: 29 entries, **0 solution claims**.

## n=21 7D hitting planes

`K≤𝔽7^21`, dim7, hitting `{3,4}`, gives exact P21 `u1` face points
(`K⊥` size `7^14=678,223,072,849`; true gap
`14ln7−21lnθ=2.058242447593`).  No R2/R_phi≤0 and no drop below n9.

- **R2 min `+.050201623218`** at `n12bestR2⊕n9bestR2`
  (equivalently `n9best+2×n6bestR2`): R_J `−.015467806`, R_phi
  `1.171275675`, R_full `.099518007`.
- **R_phi min `+1.011856245252`** at `2×n9 R_phi-min ⊕ line`:
  R2 `.604154186`, R_J `.486510357`, R_full `−.013037674`.
- Direct sums are tensor-additive; K*³⊕line gives R2 `.173492535`,
  R_phi `1.137074398`.

The Pod S shear searches found best shear R2 `.121268174` and best
shear R_phi `1.053952246`, both above their n21 direct minima and far
above n9.  R_J/R_full can be negative at some n21 points; only those
relaxations fail.

Coverage: Pod E 18 planes plus 9 triangular shears, Pod S 926 shears over
five K18 keys and 363 more over three keys, exact MITM10+11 D-trie
(D sizes 3993–9591).  Nonexhaustive, float64, no global/all-n proof.

The n9 shear remains the tightest tested point:
R2 `.006290758767`, R_phi `.429682791149`.
