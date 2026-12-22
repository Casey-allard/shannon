# c7-e-w3 — Phase 81 independent verification, order theory, n33/n36 order probes
**Member:** c7-e-w3. **Scope:** independent verification of n27 = n21(D7721) ⊕ n6(D11) identity; D27 structure/order theory; exact factor-order DP; candidate orders for n33 = n21 ⊕ n12(D153) and n36 = n21 ⊕ n15(D563). **Verdict:** no order R_phi improvement; no new record; corridor unchanged.

## 1. n27 independent verification (49/49 checks PASS)

| item | result |
|---|---|
| K27 rank / pivots | 9 / `[0,1,2,3,4,7,11,21,22]` (block diag K21 rank7 piv `[0,1,2,3,4,7,11]`, K6 rank2 piv `[0,1]`) |
| hitting bad | 0, direct brute over all 7^9−1 = **40,353,606** nonzero coefficient vectors |
| hitting bad (factors) | K21 0/823,542; K6 0/48; K12 0/2,400; K15 0/16,806 |
| D27 size | **84,931** = 84,931 MITM (3^13+3^14 matching, 1035 common keys) = 7721×11 product = exact set equality |
| D21 / D6 / D12 / D15 | 7,721 (MITM 3^10+3^11) / 11 / 153 / 563 (brute force) |
| weight histogram | D27 histogram = convolution of D21 and D6 histograms |

Exact Decimal (prec 80–100) identity-order values for n27 (additive n21⊕n6):
```
R_phi  = 1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917
R2     = 0.775533797146254565780901799336248914699350159111301496315864
R_J    = 0.562059886741943421220725959134254589643908866810064641105708
R_full = -0.420004208060121296643377001113907276698270065522888301230499
Ea     = 9.265642064456991529096644506390586835436768994174343447091092
target = 5.456190130131173705210753305680260322508057333095943597249842
C_full = 0.006498486846214765926674729140607751192995249099249514131310
Z      = 14.101930717569079967861182528317256896675509078388899772150276
```

All brief float values agree: Rphi `1.2437452145094772` (correctly rounded float64), R2 `0.7755337971462546`, RJ `0.5620598867419434`, Rfull `-0.4200042080601213`, H−L `2.64631171833407`, Ea `9.265642064456992`, target `5.456190130131174`, Cfull `0.006498486846214766`, Z `14.10193071756908`.

**Precision note on the brief's 79-digit Rphi string.** The exact value continues `...06068025168781020069665759...`; the brief's 79-digit string `...06068025087` is the 79-digit `products/n27/Rphi` field of PHASE79_RESULTS.json computed at ~80-digit working precision. It matches our exact value through 76 decimal places; its final 3 digits differ by `8.18e-78`. Our value agrees with the Phase79 w1/w2 109-digit record to 91 decimal places. The float `1.2437452145094772` is correct.

## 2. Order theory (D27 = D21 × D6)

For every 27-coordinate order pi, Rphi27(pi)=Rphi21(pi|21)+Rphi6(pi|6) (and R2, RJ, Rfull likewise); proof in script docstring. Interleaving is neutral; only each factor's relative internal order matters.

Proof sketch: for product law p(a,b)=pA(a)pB(b), conditional on a prefix the next coordinate's law is the factor's own conditional law at its induced depth (the other factor's revealed coordinates are independent and irrelevant). Hence each level's conditional collision probability C_i is a factor C at the induced internal depth; expectations factorize, so all four functionals split additively over the induced factor relative orders (R_full is global).

Numerically checked on the actual full D27 (84,931 rows): 15 orders (identity, block swap, 5 random interleavings, n6-reversed interleaving, n21-swapped interleaving, 6 fully random permutations). Max |direct − factor sum|: Rphi 6.45e-13, R2 5.25e-13, RJ 1.38e-12, Rfull 5.39e-13 (float64 summation noise; all < 1e-9 with exact Decimal factor sums).

## 3. Exact factor-order DP (all n! orders via Boolean-lattice shortest path)

Cost of reading coordinate j after set S depends only on S; DP states 2^n. Independent of peers.

| factor | D | identity exact R_phi | exact global min R_phi order | min value | ties |
|---|---:|---|---|---|
| n6 | 11 | `0.29684740434135802405932432586705...` | `[0, 5, 4, 3, 2, 1]` | `0.29684740434135802405932432586705...` | identity is a global min; alternative DP order exact tie |
| n12 | 153 | `0.55908828028961520566307259018894...` | `[0, 1, 8, 3, 4, 11, 10, 9, 7, 6, 5, 2]` | `0.55908828028961520566307259018894...` | identity is a global min; alternative DP order exact tie, R_J differs |
| n15 | 563 | `0.68748495605098631939137398114887...` | `[0, 1, 2, 3, 4, 5, 6, 14, 13, 12, 11, 10, 9, 8, 7]` | `0.68748495605098631939137398114887...` | identity is a global min; alternative DP order exact tie |

Exact tie details (computed with Decimal80): n12 alternative `[0,1,8,3,4,11,10,9,7,6,5,2]` gives exactly the same R_phi and R2 but R_J +0.0008256786524118736; n15 alternative `[0,1,2,3,4,5,6,14,13,12,11,10,9,8,7]` gives exactly the same R_phi, R2 and R_J. Our own exhaustive 720-order float check of n6 found the global min at identity (10 distinct R_phi values); peer w1 relay additionally reports 96 exact ties in Decimal.

## 4. Fresh C++ search (independent evaluator, validated vs numpy ≤1.7e-12 on Rphi/R2/RJ)

Exhaustive single-move families from identity (adjacent swaps, all transpositions, all insertions, all reversals, adjacent block swaps of lengths 1–2) plus 8-chain SA/ILS and greedy polish:

| factor | evals | identity Rphi (C++) | best Rphi (C++) | best−identity | exact Decimal check of best |
|---|---:|---|---|---|---|
| n6 | 3136 | 0.296847404341358 | 0.296847404341358 | +0.00e+00 | identity; exact DP global min |
| n12 | 12523 | 0.559088280289612 | 0.559088280289612 | +0.00e+00 | identity; exact DP global min |
| n15 | 20811 | 0.687484956050992 | 0.687484956050992 | +0.00e+00 | identity; exact DP global min |
| n21 | 41576 | 0.946897810168276 | 0.946897810168232 | -4.44e-14 | R_phi diff exactly 0 (Decimal80); R2 +0.0001097786344185, RJ +0.0000959246775476 |

No family has any order beating identity by >1e-12 in the C++ float evaluator. n21 best SA order `[0, 1, 2, 3, 4, 5, 6, 7, 18, 10, 17, 16, 14, 19, 8, 11, 9, 12, 13, 15, 20]` is an exact R_phi tie (0 to 45 decimals) with R2/RJ slightly worse. The n21 positions 9↔11 swap is also an exact R_phi tie (R2 −0.0003564489868809, RJ +0.0015883446340).

## 5. n33 and n36 full-D candidate orders

Identity exact additive R_phi: n33 `1.505986090457734414147152494045588291185117068930102772737903635198563773703331...`, n36 `1.634382766219105527875453885005520847588193785310099771034507216778707139955540...`.

**n33** (D=1181313, full direct − factor additive max |ΔRphi| = 6.69e-13; strict improvements: none; ties within 1e-9: ['identity', 'block_swap_B_then_A', 'alternating_A_B', 'chunks_4', 'random_interleave_seed1', 'random_interleave_seed2', 'B_DP_alt_order', 'A_swap_9_11']):

| candidate | additive Rphi | ΔRphi vs identity | ΔR2 | ΔRJ | full direct Rphi |
|---|---:|---:|---:|---:|---:|
| identity | 1.505986090457754 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.505986090457204 |
| block_swap_B_then_A | 1.505986090457754 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.505986090457496 |
| alternating_A_B | 1.505986090457754 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.505986090457245 |
| chunks_4 | 1.505986090457754 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.505986090457217 |
| random_interleave_seed1 | 1.505986090457754 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.505986090457599 |
| random_interleave_seed2 | 1.505986090457754 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.505986090457503 |
| B_DP_alt_order | 1.505986090457754 | +0.000e+00 | +0.000e+00 | +8.257e-04 | 1.505986090457213 |
| B_swap_0_1 | 1.505986888354051 | +7.979e-07 | -1.014e-05 | -1.175e-05 | 1.505986888353522 |
| A_swap_0_1 | 1.536782274077614 | +3.080e-02 | -9.863e-04 | -9.169e-04 | 1.536782274077662 |
| A_swap_9_11 | 1.505986090457754 | +0.000e+00 | -3.564e-04 | +1.588e-03 | 1.505986090457204 |
| A_swap_3_14 | 1.557468559187789 | +5.148e-02 | +1.858e-02 | +2.579e-02 | 1.557468559187120 |

**n36** (D=4346923, full direct − factor additive max |ΔRphi| = 4.50e-11; strict improvements: none; ties within 1e-9: ['identity', 'block_swap_B_then_A', 'alternating_A_B', 'chunks_5', 'random_interleave_seed1', 'B_DP_alt_order', 'A_swap_9_11']):

| candidate | additive Rphi | ΔRphi vs identity | ΔR2 | ΔRJ | full direct Rphi |
|---|---:|---:|---:|---:|---:|
| identity | 1.634382766219129 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.634382766253670 |
| block_swap_B_then_A | 1.634382766219129 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.634382766264133 |
| alternating_A_B | 1.634382766219129 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.634382766253032 |
| chunks_5 | 1.634382766219129 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.634382766253469 |
| random_interleave_seed1 | 1.634382766219129 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.634382766253691 |
| B_DP_alt_order | 1.634382766219129 | +0.000e+00 | +0.000e+00 | +0.000e+00 | 1.634382766253670 |
| B_swap_0_1 | 1.654230084771427 | +1.985e-02 | -5.537e-04 | -5.267e-04 | 1.654230084805978 |
| A_swap_0_1 | 1.665178949838988 | +3.080e-02 | -9.863e-04 | -9.169e-04 | 1.665178949869429 |
| A_swap_9_11 | 1.634382766219129 | +0.000e+00 | -3.564e-04 | +1.588e-03 | 1.634382766253670 |

**Conclusion for n33/n36:** interleavings and block swaps are exactly neutral; the only neutral internal moves are the exact ties (n12/n15 DP-alt orders, n21 swap 9↔11). All genuinely different internal orders worsen R_phi. Since n12/n15 have exact global R_phi-optimal identity orders and the n21 relative order is the only remaining degree of freedom (fresh 41,576-eval search: no improvement), no order R_phi improvement was found for n33/n36 either.

## 6. Files

- scripts/00_lib.py — independent library (algebra, kernels, MITM, trie float64/Decimal)
- scripts/01_verify_n27.py → outputs/01_verify_n27.json
- scripts/02_order_dp.py → outputs/02_order_dp.json
- scripts/02b_exact_ties.py → outputs/02b_exact_ties.json
- scripts/03_order_search.cpp, 03_run_order_search.py → outputs/03_cpp_validation.json, outputs/03_search_n6/n12/n15/n21.json
- scripts/04_order_theory.py → outputs/04_order_theory.json
- scripts/05_candidate_orders.py → outputs/05_candidate_orders.json
- scripts/06_finalize.py → outputs/00_summary.json, submission.json, README.md

All JSON outputs validated (including repaired C++ key `better_than_identity_1e-12`). No all-n/global proof, no unconditional Theta claim, no R_phi ≤ 0, corridor unchanged.
