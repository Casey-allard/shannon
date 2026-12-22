# Phase 94 synthesis — new n30 .1.365633219567 and propagated records

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; new finite structural records; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V corrected live Phase-94 ledger: **31 entries, 0 solution claims**.

## New n30 record

Writing `K30 = [[U, K21],[K9, 0]]` (B-first), with U supported only in
column 5 and `U[:,5]=−t*`, `t*=(0,0,3,0,0,6,0)`, gives a rank10 code
using the nonminimal n21 coset ±t*:

- **`R_phi=1.365633219567450054111526131447831309342704772765…`**
  (D355543, rank10, piv [0,2,4,5,9,10,11,12,13,20]),
  `R2=.75686409883016351135…` positive,
  `RJ=.50649238214025995803…`,
  `Rfull=−.69079841438736540525…`,
  Ea `10.739889757539909231`, target `6.324319468218125692`,
  Cfull `.00357596197959834984`, Z `18.92239902041132303`.

Cosets have sizes 7721, 7517, 7517 (D = 11×7721 + 36×7517 = 355543).
Full direct hitting scan over all 282,475,248 nonzero words is bad0;
factor proof also uses. It beats old n30 `1.365863097384830…` by
**Δ=0.0002298778173801327775…**.  Mixed tradeoffs: R2/RJ rise, Rfull
is more negative, Ea/target higher, Cfull lower — not Pareto-all.

## Propagated records

Adding the new n30 to independent factors lowers records by Δ:

- **n48 = new n30 ⊕ n18**, rank16, D735,618,467,
  **`R_phi=2.185781923227478219969…`** (old 2.186011801045);
- **n51 = new n30 ⊕ n21**, rank17, D2,745,147,503,
  **`R_phi=2.312531029735569262596…`** (old 2.312760907553);
- all n=30+21k and n=48+21k chains: 26 improved lengths up to n300
  (30,48,51,69,72,…,300), each lower by Δ.  This includes new n240
  `10.834611321248642139…`; n72 `3.259428839903688471…`,
  n93 `4.206326650071807680…` and analogously through n300.

No other thresholds reached: new n30² `2.731266439` > n60
`2.713944324`; n30+n45 etc. worse.  n57, n60, n42, n45, n54, n33,
n36, n39, n27, n21, n18, n9, periodic-A entries not containing new n30
hold.  Huge propagation D sets use exact additive D/rank/Z/Cfull
identities and hitting product theorem, not full enumeration.
No R_phi≤0 and no negative R2; R_phi remains the sole live positive
entropy relaxation.
