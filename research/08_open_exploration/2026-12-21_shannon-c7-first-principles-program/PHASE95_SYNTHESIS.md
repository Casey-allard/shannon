# Phase 95 synthesis — F2 coset mixing gives new n33 and n54 records

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; new finite structural records; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-95 ledger: **24 entries, 0 solution claims**.

## New n33 record

Full n12 coset spectra (7^4=2401) were combined via F2 mixing with n21:
`K33=[[U,K12],[K21,0]]` (B-first), U row3 col10 = 2 only:

- rank11, piv [0,1,2,3,4,7,10,11,21,22,23], D1,158,705,
  hitting all 1,977,326,742 nonzero words by the triangular factor proof;
- **`R_phi=1.504221318887649889550562208096387966389204024887…`**,
  `R2=.94956326453227204588…` (positive), `RJ=.67973163054629114716…`,
  `Rfull=−.74449204965667855107…`, Ea `11.805426540549665240`,
  target `6.951774234796168127`, Cfull `.00201470562686937221`,
  Z `25.390649823684996567`.

It beats the prior n33 `1.505986090457734414…` by
**Δ=0.0017647715700845245966…**.  This is a genuine n33 strict lowering:
the n12 coset at ±[0,0,0,2] is below the zero coset.  Mixed tradeoffs:
R2/RJ are higher, Rfull more negative, Cfull lower, Z same.

## Propagated n54 record

`n54_new = n33_new ⊕ n21`: rank18, D8,946,361,305, hitting all
7^18−1 nonzero words by the product theorem:

- **`R_phi=2.451119129055769098034642111953035353281603711665…`**,
  `R2=1.55314227172896354848…` positive, `RJ=1.09590049783817042578…`,
  `Rfull=−1.21266736879534650205…`, Ea `19.300677047400778459`,
  target `11.365446979097065400`, Cfull `.00003896761621222710`,
  Z `198.864449963118386648`.

It improves n54 `2.452883900625853623` by the same Δ.

## No lower other records

Full coset spectra show n18 (7^6) and n15 (7^5) have unique minimum at
the zero coset, so F2 n18×n9 cannot beat n27 and n15×n9 cannot beat n24.
n12×n9 best `.97668` > n21 `.94690`; general n21×n9 did not beat the
Phase-94 n30.  n30/n48/n51 and periodic-B records hold; new n33+21k
extensions lower by Δ but no other current record threshold is met.
No R_phi≤0 and no negative R2; R_phi remains the sole live positive
entropy relaxation.
