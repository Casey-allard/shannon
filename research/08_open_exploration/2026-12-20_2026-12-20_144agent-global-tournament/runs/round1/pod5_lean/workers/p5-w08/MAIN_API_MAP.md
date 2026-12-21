# `ShannonC7.Main` public API map (p5-w08)

Source: `ShannonC7/Main.lean` (612 lines, 52 imports, 40 `theorem` declarations, 2 `def` declarations).
All names live in namespace `ShannonC7`. Full machine-readable statements are in
`inventory.json` (`modules[0].key_theorems` and `modules[0].key_definitions`).
`Main.lean` contains no `sorry`, `admit`, `native_decide`, `partial`, or custom axiom.

## Exact numeric constants referenced by the public sandwich

| Object | Exact value | Source / note |
| :--- | :--- | :--- |
| Canonical `C₇` lower bound (Wave26Lower, `d = 340`) | `3258840066218353 / 1000000000000000 = 3.258840066218353` | `c7_lower_num_w26`, `c7_lower_den_w26` |
| Exact Lovász upper bound | `7*cos(π/7)/(1 + cos(π/7)) ≈ 3.3176672073940954` | `lovaszThetaC7` |
| Rational Lovász enclosure | `3317667207395 / 10^12 = 3.317667207395` | `c7_upper_rational` |
| Complement upper bound | `1 + sec(π/7) = 1 + (cos(π/7))⁻¹ ≈ 2.109916264174742` | `c7_compl_upper_lovasz` |
| Complement lower bound (baseline, `d = 140`) | `2036699207167477 / 10^15 = 2.036699207167477` | `c7_compl_lower_num`, `c7_compl_lower_den` |
| Complement lower bound (Stage20 upgrade) | `2056599295491104 / 10^15 = 2.056599295491104` | `c7_compl_lower_num_s20`, `c7_compl_lower_den_s20` |
| Bohman–Holzman comparison | `17^(1/4) ≈ 2.0305431848689306` | in `c7_compl_sandwich_gt_bh` |

Strict lower-bound ladder (all denominators `10^15`):

| Rung | Rational lower bound | Witness `d` |
| :--- | :--- | ---: |
| FrontierLower | `3258822357711717 / 10^15` | 220 |
| PortfolioLower | `3258827798879807 / 10^15` | 220 |
| TandonLower (`m1`) | `3258835618853760 / 10^15` | 620 |
| ParityPeakLower | `3258838085571675 / 10^15` | 660 |
| W2BLower | `3258838151461088 / 10^15` | 660 |
| S3bJ45Lower | `3258838602444507 / 10^15` | 330 |
| Wave18Lower | `3258838605574037 / 10^15` | 330 |
| Wave20Lower | `3258838605588745 / 10^15` | 330 |
| Wave21Lower | `3258838752429883 / 10^15` | 330 |
| Wave22Lower | `3258838754499826 / 10^15` | 330 |
| Wave23Lower | `3258838754551849 / 10^15` | 330 |
| Wave24Lower | `3258839177505738 / 10^15` | 330 |
| Wave25Lower | `3258839180620259 / 10^15` | 330 |
| Wave26Lower | `3258840066218353 / 10^15` | 340 |

## Exported theorems (40)

| # | Theorem | Statement (abbreviated) | Key exact content |
| ---: | :--- | :--- | :--- |
| 1 | `c7_shannonCapacity_tendsto` | `Tendsto (fun d => α(C₇^⊠d)^(1/d)) atTop (𝓝 (Θ(C₇)))` | Fekete limit for `SimpleGraph.cycleGraph 7` |
| 2 | `c7_shannonCapacity_sandwich` | `c7_lower_num_w26/c7_lower_den_w26 ≤ Θ(C₇) ≤ lovaszThetaC7` | `3.258840066218353 ≤ Θ(C₇) ≤ ϑ(C₇)` |
| 3 | `c7_lower_hierarchy` | Frontier < Portfolio < Tandon `m1` | three rungs |
| 4 | `c7_lower_hierarchy_extended` | rungs 3 plus ParityPeak | four rungs |
| 5 | `c7_lower_hierarchy_w2b` | rungs 4 plus W2B | five rungs |
| 6 | `c7_lower_hierarchy_s3b` | rungs 5 plus S3b | six rungs |
| 7 | `c7_lower_hierarchy_w18` | rungs 6 plus Wave18 | seven rungs |
| 8 | `c7_lower_hierarchy_w20` | rungs 7 plus Wave20 | eight rungs |
| 9 | `c7_lower_hierarchy_w21` | rungs 8 plus Wave21 | nine rungs |
| 10 | `c7_lower_hierarchy_w22` | rungs 9 plus Wave22 | ten rungs |
| 11 | `c7_lower_hierarchy_w23` | rungs 10 plus Wave23 | eleven rungs |
| 12 | `c7_lower_hierarchy_w24` | rungs 11 plus Wave24 | twelve rungs |
| 13 | `c7_lower_hierarchy_w25` | rungs 12 plus Wave25 | thirteen rungs |
| 14 | `c7_lower_hierarchy_w26` | rungs 13 plus Wave26 | full strict ladder to `3.258840066218353` |
| 15 | `c7_compl_sandwich` | `c7_compl_lower_num/c7_compl_lower_den ≤ Θ(C₇ᶜ) ≤ 1 + (cos(π/7))⁻¹` | baseline `2.036699207167477 ≤ Θ(C₇ᶜ) ≤ 2.109916264174742` |
| 16 | `c7_compl_sandwich_gt_bh` | `17^(1/4) < Θ(C₇ᶜ) ≤ 1 + (cos(π/7))⁻¹` | strictly beats Bohman–Holzman |
| 17 | `c7_pow4_sandwich` | `108 ≤ α(C₇^⊠4) ≤ 114` | exact finite sandwich |
| 18 | `c7_pow5_sandwich` | `367 ≤ α(C₇^⊠5) ≤ 399` | exact finite sandwich |
| 19 | `c7_pow6_lower` | `1109 ≤ α(C₇^⊠6)` | `Pow6Lower` |
| 20 | `c7_pow8_lower` | `12119 ≤ α(C₇^⊠8)` | baseline |
| 21 | `c7_pow9_lower` | `39652 ≤ α(C₇^⊠9)` | baseline |
| 22 | `c7_pow8_lower_s21` | `12143 ≤ α(C₇^⊠8)` | `Stage21Records` upgrade |
| 23 | `c7_pow9_lower_s21` | `39676 ≤ α(C₇^⊠9)` | `Stage21Records` upgrade |
| 24 | `c7_pow9_lower_s21c2` | `39684 ≤ α(C₇^⊠9)` | `Stage21C2Records` upgrade |
| 25 | `c7_pow10_lower` | `134753 ≤ α(C₇^⊠10)` | `Pow20Lower` |
| 26 | `c7_pow15_lower` | `49496279 ≤ α(C₇^⊠15)` | `Pow15to19Lower` |
| 27 | `c7_pow16_lower` | `150928469 ≤ α(C₇^⊠16)` | `Pow15to19Lower` |
| 28 | `c7_pow17_lower` | `499837158 ≤ α(C₇^⊠17)` | `Pow15to19Lower` |
| 29 | `c7_pow18_lower` | `1638223423 ≤ α(C₇^⊠18)` | baseline |
| 30 | `c7_pow18_lower_s21c2` | `1643048719 ≤ α(C₇^⊠18)` | `Stage21C2Records` upgrade |
| 31 | `c7_pow19_lower` | `5352795852 ≤ α(C₇^⊠19)` | baseline |
| 32 | `c7_pow19_lower_s21c2` | `5359696580 ≤ α(C₇^⊠19)` | `Stage21C2Records` upgrade |
| 33 | `c7_pow20_lower` | `18184254657 ≤ α(C₇^⊠20)` | baseline |
| 34 | `c7_pow20_lower_w26` | `18184849857 ≤ α(C₇^⊠20)` | Wave26 upgrade |
| 35 | `c7_pow2_prod_c5_lower` | `23 ≤ α(C₇^⊠2 ⊠ C₅)` | catalytic record |
| 36 | `c7_compl_sandwich_s20` | `2056599295491104/10^15 ≤ Θ(C₇ᶜ) ≤ 1 + (cos(π/7))⁻¹` | Stage20 complement sandwich |
| 37 | `c7_compl_lower_s20_strict_improvement` | `2036699207167477/10^15 < 2056599295491104/10^15` | strict improvement |
| 38 | `c7_pow3_prod_c5_lower` | `74 ≤ α(C₇^⊠3 ⊠ C₅)` | catalytic record |
| 39 | `c5_prod_c7_pow4_lower` | `236 ≤ α(C₅ ⊠ C₇^⊠4)` | catalytic record |
| 40 | `c7_compl_linear_vs_nonlinear_gap` | `Θ_lin(C₇ᶜ) = 7^(1/3) ∧ Θ_lin(C₇ᶜ) < Θ(C₇ᶜ)` | linear-vs-nonlinear separation |

## Open-problem definitions (2)

| Def | Formal statement | Meaning |
| :--- | :--- | :--- |
| `OpenQuestion_StrictGap : Prop` | `shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7` | Is `Θ(C₇) < ϑ(C₇)`? |
| `OpenQuestion_ExactValue : Prop` | `∃ c : ℝ, shannonCapacity (SimpleGraph.cycleGraph 7) = c` | Determine the exact real value of `Θ(C₇)`. |

## Notes for downstream workers

- `Main.lean` is a pure export/integration layer. All `c7_lower_*` and `c7_compl_lower_*`
  numerals are defined in their imported source modules (listed in `inventory.json`).
- Related results deliberately not restated as `Main` theorems include `alpha_c7_pow1 = 3`,
  `alpha_c7_pow2 = 10`, `alpha_c7_pow3 = 33`, `c7_upper_rational`,
  `c7_lovasz_unattainable`, `ComplementDuality` exports, `MinrankLower`, and the
  `StructuralBounds` exports; see `ShannonC7/Tests/MainTests.lean` and
  `ShannonC7/Tests/UpperTests.lean` for their public contract checks.
