# A41-1 3-body bispectrum and the C7^5 3-point SDP frontier

| Field | Value |
| :--- | :--- |
| Status | closed (bispectrum completed; d=5 SDP census completed, no d=5 dual value obtained) |
| Started | 2026-12-19 |
| Question | Does the certified A41-1 C7^4 moment vector carry the champion 3-AP excess, and can its structure lift to a C7^5 3-point Terwilliger/Schrijver SDP bound? |
| Builds on | `2026-12-19_a41-1-c7pow4-unconditional/` (`ff84da89`), Stage-41 Las2 moment machinery, Cycle-6/Cycle-23/Cycle-32 full S3-3-point SDP |
| Assumption it breaks | Tests whether a certificate of the Las2 cone fixes the third-order additive invariants of a real code — and whether the d=4 block structure reaches d=5 |

## 1. 3-body bispectrum diagnostic (completed)

Let \(y_S\) be the Lasserre-2 moment of an independent subset \(S\).  For a linear
relation \(z=z(x,y)\), the implied ordered triple count is
\[
  C_\triangle(y)=\sum_{x,y\in \mathbb F_7^4} y_{\{x,y,z(x,y)\}},
\]
with \(y_{\{x,x,x\}}=y_{\{x\}}=y_0\).  The two relations are
\[
 \text{Fano-Galois: }x+2y+4z=0,\qquad
 \text{3-AP: }x+y=2z.
\]
Because \(y\) is indexed by \(B_4\ltimes\mathbb Z_7^4\) orbits of independent sets, a
triple must be looked up in the correct orbit.  The campaign verifier translates
one vertex of a triple to 0, writes the other two vertices as a shifted pair
state, and conjugates the shift by `triu_to_g`; it checks that the three root
choices agree (699/699 valid random triples for each sign).  The earlier naive
lookup (without that conjugation) is wrong and was discarded.

### Real champion calibration (independent raw set enumeration)

| d | M | Fano count | Fano/(M³/7^d) | 3-AP count | 3-AP/(M³/7^d) |
|---:|---:|---:|---:|---:|---:|
| 4 | 108 | 468 | 0.89200 | 772 | **1.47143** |
| 5 | 367 | 2,992 | 1.01731 | 4,487 | 1.52563 |
| 6 | 1,109 | 11,918 | 1.02801 | 17,991 | 1.55185 |
| 7 | 3,686 | 68,894 | 1.13293 | 104,994 | **1.72657** |

These reproduce the quoted growing 3-AP excess 1.47→1.73 (diagonal triples included,
as in \(M^3/7^d\)).  The Fano ratio is **not** zero on the real d=4 champion; it is
0.892, and rises above 1 for d=5–7.  I could not find a stored definition of the
phrase “vanish at the Lovász wall” or of \(S_2\) in the repository, so I report the
unambiguous triple counts and do not assert the \(S_2\) step-share number.

### A41-1 implied counts

| vector | M=N y₀ | baseline M³/7⁴ | Fano count | Fano ratio | 3-AP count | 3-AP ratio |
|---|---:|---:|---:|---:|---:|---:|
| `C7_4_pos` | 114.63027707743028 | 627.3441700526344 | 659.0467304509642 | **1.050535** | 876.5665037708206 | **1.397266** |
| `C7_4_sgn` | 114.9550852129364 | 632.6920873445591 | 653.1505762820323 | **1.032336** | 890.6333908845497 | **1.407689** |

**Answer to the first question:** the A41-1 fake moment does **not** cheat to 1.00×.
It carries a 1.3973× (pos) / 1.4077× (sgn) 3-AP excess, about 95% of the d=4
champion's 1.4714× raw ratio (or 84% of the centered excess 0.4714). It does not
match the champion exactly and it does not reproduce the champion's Fano deficit:
its Fano ratio is 1.05, slightly above baseline rather than 0.892. Thus the SDP
moment has a real third-order signal, but it is not a copy of the real champion
bispectrum.

Receipt: `checks/3body_bispectra.json`; verifier:
`checks/verify_3body_bispectra.py`.

## 2. C7^5 3-point SDP: structural census, no dual value

The prior symmetry-reduced 3-point SDP (Cycle 6 `solve_3pt_irrep`, same value as
Cycle-23 Terwilliger theta3 on C7²) was reproduced from its stored results for
C7² and C7³: **10.2592833673** and **35.1273084265**.  The d=5 target has:

- **56** B5 vertex orbits; **50** free non-neighbour vertex-orbit variables.
- **18,972** independent-triple orbits (`n_porb`).  The same orbit enumeration
  reproduces the stored Cycle-6 values exactly: 35 (d=2), 406 (d=3), 3130 (d=4).
  The d=5 number 18,972 is new.
- **19,023** primal variables (`n_z=1+50+18972`).
- A full B5-isotypic block census of the S3-3-point representation:
  - w=0: 56,336,300,216,100,16
  - w=1: 105,405,120,135,3
  - w=2: 120,60,240,120,24,12
  - w=3: 100,160,10,60,96,6
  - w=4: 60,180,48,36
  - w=5: 21,96,75,36,15
  giving **32 blocks**, sum of dimensions 3367, maximum block 405, sum of squared
  block dimensions **666,303**.

Consequently the direct dense coefficient tensor used by the Cycle-6 solver
(`sum_block_dim² × n_z`) would have **12,675,081,969 entries** (~101 GB in float64)
for each of the two moment-basis arrays.  Even the one-copy-per-irrep reduction
would still be about 2.26 billion dense entries.  I implemented the orbit/block
census and validated the orbit counts against Cycle 6, but I did **not** build
those dense tensors, did not solve the full d=5 3-point SDP, and therefore have
**no new C7^5 dual upper bound**.  No claim is made below 378 or below 401.9426585;
those thresholds were not tested by a completed SDP.

The only rigorous d=5 3-point numbers carried forward are the known
supermultiplicative lower bound from Cycle 6,
\[
  3\text{-pt}(C_7^{\boxtimes5}) \ge 10.2592833673\cdot35.1273084265
  = 360.3810110772
\]
and the general Lovász upper scale \(\vartheta_7^5=401.9426585011\), which is not
a computed 3-point dual value.  A d=3 block-subset ablation (`checks/c7pow5_structure.json`) shows where the gain sits: w0-only gives 36.51514, w0+w1 36.12525, w0+w2 36.46643, w0+w1+w2 **35.16836**, while the full six-sector value is 35.12731. Even w0+w1+w2 would still need 561,348 squared block dimensions (~10.68B dense entries per matrix at d5), so no partial-block d5 solve was attempted.

Likewise I did not obtain a valid d=5 lift of the A41-1 pos moment: the
natural product/extension ansatz gives only the product floor \(114.63\cdot3\)
and does not determine which 3-point block fails.  In particular, I cannot
honestly state that the d=4 `k=(0,0,0,3)` eigenblock is the obstruction at d=5.

Receipt: `checks/c7pow5_structure.json`.

## Files

- `checks/verify_3body_bispectra.py`, `checks/3body_bispectra.json` — triple counts and champion calibration
- `checks/c7pow5_structure.json` — d=5 orbit and block dimensions, coefficient-size estimate
- `README.md`, `checks/README.md`

## Status of the two requested tests

1. **3-body bispectrum on A41-1:** completed.  It carries a large positive 3-AP
   excess (1.40×), not a 1.00× cheat, but only about 95% of the d=4 real champion
   ratio; its Fano ratio is near 1.05 instead of the champion's 0.892.
2. **C7^5 3-point SDP / lift:** structural census completed and validated; full
   d=5 dual bound and lift not completed.  This is a concrete scale obstruction
   for this solver architecture, not evidence that the SDP is above θ.
