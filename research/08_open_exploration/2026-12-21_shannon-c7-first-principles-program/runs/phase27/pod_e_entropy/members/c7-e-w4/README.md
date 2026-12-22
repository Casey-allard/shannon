# c7-e-w4 — Phase 27: verify n6 hitting-plane crystal; n9 direct-sum hitting-plane scan; R_full/R_J negatives

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 27; same roster) |
| Target | verify n6 K6 hitting-plane crystal; exact subgroup-sum R_full; scan n9 3D hitting planes (K6⊕line, line³), R_full/R_J/R2/R_phi; seek negatives; report coverage/cost |
| Status | **n6 K6 verified exactly: hitting, K⊥ size2401, m=θ^{-6}, E=2.012287189, C_full=.3264058684, R_full=−.0653470008 (negative); actual H−L=.58806927 positive.** Lead also reports w2 found n6 K* with **R_J=−.02039812** (different crystal; not recomputed here) — kill R_J positivity at that face point if confirmed. Our n9 direct-sum scans (8×K6⊕line, 5×line³) all hitting, K⊥ size117649, m=θ^{-9}; **R_full positive** (.01590421 for K6⊕line; .24375363 for line³); R_J/R2/R_phi via additivity positive (no n9 negative found). EOH out of scope; corridor unchanged. |

## 1. n6 K6 verification (exact subgroup sums)

K=span `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`; enumeration of all 48 nonzero
codewords: **all hit {3,4}**, K∩D6={0}; K⊥ size 2401 (nullspace dim4).
Uniform p on K⊥: subgroup-sum formulas
`m=(1/K)Σ_{z∈K⊥}W(z)`, `E=(1/(Km))Σ a(z)W(z)`,
`C_full=(Σ W_{u1²}(z))/(K²m²)` with K=2401.
Verified: `m=.0007498995262=θ^{-6}` (ratio .9999999999999991),
`E=2.0122871889893563`, `target=E ln(1/u1)=1.184960677649`,
`C_full=.3264058684183343`, `R_full=−lnC_full−target=−.0653470008181463`.
Matches lead E/C_full/R_full. Actual entropy `H=ln2401=7.7836405962`,
`L6=6lnθ=7.1955713255`, so **H−L=.5880692707>0** (the brief's 4.47989 is
not this difference). Lead values R_J=.105648767, R2=.190253473,
R_phi≈.32882 remain positive; R_full is the only negative bound and is not a
lower bound on H−L direction? R_full≤H−L is valid and satisfied (negative ≤
positive); its negativity only kills R_full relaxation. `scripts/01_hitting_n6_n9.py`.

## 2. n9 direct-sum hitting-plane scan (exact R_full, partial coverage)

Allowed n3 lines (8 projective lines hitting {3,4}): `(1,2,3),(1,2,4),
(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`. Each line K3 gives
K3⊥ size49, K3-plane uniform has R_full=.0812512111 (all 8), R_J=.0812512111,
R2=.0812512111, R_phi=.1524906630 (H-type values). n6 K6⊥ size2401 has
R_full=−.0653470008 and lead R_J=.105648767, R2=.190253473, R_phi≈.32882.

Evaluated n9 K (dim3, hit-check true for all 342 nonzero codewords):
| construction | K⊥ | m/θ^-9 | E | C_full | R_full | R_J additive | R2 additive | R_phi additive |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| K6⊕line (all 8 allowed lines) | 117649 | 1.0 | 2.776535152 | .191876770 | **+.015904210** | .186899978 | .271504684 | .481310663 |
| line⊕line⊕line (5 combos) | 117649 | 1.0 | 2.292743889 | .203139010 | **+.24375363** | .243753633 | .243753633 | .457471989 |

(`C_full` line³ = exp(-target-Rfull)=.203139? check; target=E ln(1/u1)=
2.292743889*.588?=1.350?; exact in JSON). All 13 n9 constructions are
global u1 face points (m=θ^-9 to 1e−15), hitting true. **No negative
R_full/R_J/R2/R_phi among n9 direct sums.** R_J/R2/R_phi n9 values use tensor
additivity from n6 lead values and H line values (not independently
chain-evaluated at n9; R_full exact subgroup sum).
Coverage/cost: 8 K6⊕line +5 line³ tested (~117649 subgroup elements each;
about 30 s total). **Not exhaustive over all 3D hitting planes K≤F7^9**;
non-block 3D hitting planes not classified/searched; exhaustive subgroup
search would need a hitting-plane orbit enumeration (unknown count).
**Lead update: w2 found a different n6 hitting-plane crystal K\* with
R_J=−.02039812**; if confirmed this is a face/global point with negative R_J
(and hence kills R_J positivity route at n6, not necessarily R2/Rphi/TRMI).
Not independently recomputed here; n6 K6 lead has positive R_J .105648767.

## 3. Status / missing

n6 K6 exact verification succeeds; negatives: R_full(K6)=−.065347; lead w2
reports R_J(K*)=−.020398. n9 direct-sum crystals positive for all four bounds;
full n9 hitting-plane classification and non-product evaluations open; R_J/R2/
R_phi n9 additive values rely on lead n6 numbers. No proof of any bound;
no unconditional Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_hitting_n6_n9.py` → `outputs/hitting_n6_n9.json`, `.log`
Read-only inputs: phase14/17 H values, phase-27 lead values, prior briefs.
Only this member dir written; no pycache; no git.
