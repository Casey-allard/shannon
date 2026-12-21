# c7-e-w4 — Phase 25: first-coordinate slices, face membership, slicing induction residuals

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 25; same roster) |
| Target | Test whether slices p_a of u1 global minimizers lie in face P_{n−1}; slice energy/KKT residual; slice R_J/R2 and slicing/entropy-chain decompositions; search counterexample to slice-face/amortized induction |
| Status | **Slice-face claim FALSE for non-product/tight points.** Product/uniform faces slice to faces exactly: p1²→p1, p1³→p1², p1⊗p2→p2, uniform n3→uniform n2 (energy residual0; naive induction gap ~1e−15). But **p2, H, H×H, S62/S65/p* (s=.6), Hdef, S20 have non-face slices**: energy/KKT residual >0 and/or slice not in P_{n−1}. At H every slice is a 7-state affine-line uniform with energy `.142857` vs `θ^{-2}=.090852`, residual `.052`, slice R_J=0; naive induction gap `−.300025`. No amortized positive potential found; no counterexample to R_J positivity itself. EOH out of scope; corridor unchanged. |

## 1. Slice definition and face test

For `p` on `V_n`, first-coordinate slice `p_a(z)=p(0? coordinate a,z)`,
`w_a=Σ_z p(a,z)`, normalized `p_a=slice/w_a`. At u1 test face membership of
`p_a∈P_{n−1}` by energy
`e_a=p_a^TW_{u1}^{⊗(n−1)}p_a` vs `θ^{-(n−1)}` and residual
`max|W_{u1}^{⊗(n−1)}p_a−θ^{-(n−1)}1|`; at s=.6 same reference θ^{-(n−1)}
is only a diagnostic (no P_{n−1} face there). `scripts/01_slices.py`,
`outputs/slices.json` (all seven slices per candidate).

### u1 candidates
| candidate | slice support sizes | slice energy range | face residual max | slices face? | naive induction gap |
|---|---:|---:|---:|---|---:|
| p1² n2 | 5 (5 slices) | θ^{-1}=.301417 | 0 | **yes** (all p1) | −1.1e−16 |
| p1³ n3 | 25 (5 slices) | θ^{-2}=.090852 | 0 | **yes** (all p1²) | −2.4e−15 |
| p1⊗p2 n3 | 21 (5 slices) | .090852 | 0 | **yes** (all p2) | +5e−16 |
| uniform n3 | 49 (7 slices) | .090852 | 0 | **yes** (uniform n2) | −1.9e−14 |
| **p2 n2** | 3,2,4,4,2,3,3 | .44792–.67994 | **.288–.423** | **no (all 7)** | **−.073006** |
| **H n3** | 7 (all 7) | **.142857** | **.052** | **no (all 7; line uniforms)** | **−.300025** |
| **H×H n6** | 343 (all 7) | **.003912** vs θ^-5=.002488 | .0014 | **no (all 7)** | not computed |
| S62 s=.6 | 8–12 | .13479–.26090 | .0909–.2061 | no (diagnostic) | −.104051 |
| S65-orig s=.6 | 7–11 | .13441–.23634 | .0909–.183 | no | −.103813 |
| p* s=.6 | 6–18 | .13551–.31893 | .0909–.2369 | no | −.032707 |
| Hdef s=.6 | 7 (all) | .142857 | .052 | no | −.308208 |
| S20 s=.6 | 2–4 | .45886–.800 | .3014–.4986 | no | −.052540 |

**H slices:** for every a∈F7, slice is uniform on the 7-point affine line
`{(x1,x2):2x1+3x2=−a}` in V2; support7, energy `.142857`=`1/7`, not θ^-2,
residual .052; each slice R_J=0. p2 slices: supports 2–4, energies
.448–.680 vs θ^-1 .3014, nonface; some slices R_J≈0 (deterministic rows),
others positive .041–.400. H×H first-coordinate slices have support343 and
energy .003912 > θ^-5 .002488.

## 2. Slice R_J/R2/B2 and induction residuals

For n≤3 slices we computed slice R_J/R2/B2; product/uniform slices give the
expected additive values (p1³ slices R_J=.410000 each; p1⊗p2 slices .234697;
p2 slices .18573,.0,.04148,.04148,.0,.18573,.39992; H slices R_J=0; S62 slice
R_J range .07385–.27473; S65 .06064–.26163; p* .01064–.32947; S20
0–.44096; Hdef slices R_J=0). All slice R_J≥0 numerically; no negative slice.

Total vs weighted slice / first-level residual (n≤3):
| candidate | total R_J | weighted Σw_a R_J(p_a) | first-level R_J | naive gap R_J−(first+slice) | target residual* |
|---|---:|---:|---:|---:|---:|
| p1² | .40999981 | .20499990 | .20499990 | −1e−16 | 0 |
| p1³ | .61499971 | .40999981 | .20499990 | −2e−15 | 0 |
| p1⊗p2 | .43969643 | .23469653 | .20499990 | +5e−16 | ~0 |
| uniform n3 | 2.11079823 | 1.40719882 | .70359941 | −2e−14 | ~0 |
| p2 | .23469653 | .12048187 | .18722102 | **−.07300636** | +.035827 |
| H | .08125121 | ~0 | .38127591 | **−.30002470** | +.30002470 |
| S62 | .21074461 | .13487019 | .17992580 | −.10405138 | +.076366 |
| S65 | .23244166 | .14683077 | .18942344 | −.10381254 | +.073607 |
| p* | .25273391 | .16757671 | .11786453 | −.03270733 | +.020202 |
| Hdef | .16662106 | ~0 | .47482870 | −.30820764 | +.308208 |
| S20 | .19338871 | .10315199 | .14277716 | −.05254044 | +.020645 |

\*`target_residual = target_n − (E_q[a_1]ln(1/s)+Σw_a target_{n−1}(p_a))`;
it is nonzero when slices are nonface because slice energy shares differ.
Thus the naive slicing induction `R_J(p) ≥ first-level term + Σ w_a R_J(p_a)`
is **false** at every non-product/non-face candidate above; it holds only for
products and uniform. The deficit is largest at H/Hdef (−.30), where slices
are zero-gap line uniforms; a valid amortized potential must compensate this
deficit via the nonface slice energy excess/KKT slack (e.g. H slice excess
energy .052 per slice, weighted .052, still far below .300 deficit), so no
simple positive correction was found.

## 3. Status / missing lemma

Slicing/induction route as stated fails: slices of global minimizers at u1
need not lie in P_{n−1} (H is the tightest point and every slice is a
non-face affine-line uniform; p2, H×H, s=.6 candidates also nonface). Entropy
chain identities and entropy R2/R_phi decomposition can still be exact in
H(Y|X) but do not produce a positive slice induction gap; target residual is
nonzero and naive gap negative at H/S62/S65/p*/p2/Hdef/S20. No counterexample
to R_J>0/true weak floors was found (all slice R_J≥0, all totals positive);
no amortized potential proved. No unconditional Θ claim; EOH out of scope;
corridor unchanged.

## 4. Artifacts

* `scripts/01_slices.py` → `outputs/slices.json`, `outputs/slices.log`
Read-only inputs: phase-0 n2/n3, phase-5 supports, phase-6 product arrays,
phase-7/22 values, prior briefs. Only this member dir written; no pycache; no git.
