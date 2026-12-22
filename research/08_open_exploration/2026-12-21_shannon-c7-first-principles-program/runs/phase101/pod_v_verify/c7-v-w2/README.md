# c7-v-w2 - Phase 101 FINAL/current: independent rank1 p_+ search, no counterexample; rigorous bound OPEN; Fourier theorem inapplicable to D_B
**Status:** PARTIAL/OPEN, honest. Independent coordinate-ascent/ILS search found no linear functional ℓ on W=span_F7(D_B) with p_+=P_B(ℓ(y)=±1)>p*=.5260475418008435; best found p_+ below p* by ≥.02676. **Search is heuristic only, NOT a proof over all functionals.** No actual outer-F2 candidate/gain found. Rigorous D_B-specific p_+≤p* or G_A bound remains open.

## Independent search results (`outputs/phase101_rank1_hillclimb_own.json`)
Verified D_B sizes/Z: n21 7721/Z=7.832192218161072; n24new 22755/Z=10.509473441956604; n30new 355543/Z=18.92239902041133; W basis dims13/14/19; pair weights q=2u^wt/Z; distributions p0..p6.

| B | best p_+ found | gap p*−p_+ | p0 | p±1 | p±2 | p±3 | G21 | G12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| n21 | 0.4968534945908336 | 0.0291940472100098 | 0.3754683315153711 | 0.4968534946 | 0 | 0 | +0.000295794901190 | +0.001764771570085 |
| n24new | 0.4984566348240828 | 0.0275909069767607 | 0.3431045741918644 | 0.4984566348 | 0.0632865452 | 0 | -0.004699871858088 | -0.004275135361907 |
| n30new | 0.4992834214894599 | 0.0267641203113835 | 0.3519438751264844 | 0.4992834215 | 0.04440022655 | 0.05152505517 | -0.007276284436087 | -0.007390093372391 |

- n21 best t=e10; n24new best t=e0+e11; n30new best t=-e5+e16 in our W basis (`best_t` saved).
- n30new p_+ .499283 is above the PodE root recorded search max .480326 but still below p* by >.0267; no p_+>p* found in any peer report.
- Only coordinate-like maps have positive small G; n24/n30 higher p_+ comes with p±2/p±3 losses making G21/G12 negative. No p_+>p* and no G>δ_A p* threshold; no outer F2 candidate constructed.
- n21/n24 coordinates and distributions match peer independent searches; n30 direct distribution recorded.

## Fourier/analytic audit
- PodE w3 `01_fourier_certificate`/Lee-subspace theorem uses `u^{Lee weight}` on a **full F7-linear subspace W** (or full F7^n) and normalizes over |W|/7^n. Our measure is supported only on signed-ternary rows `D_B={y∈{-1,0,1}^n:K_B y=0 mod7}`, with weight `u^{Hamming wt(y)}/Z_B`; sizes 7721/22755/355543 vs |W|=7^13/7^14/7^19. W strict dims13/14/19 inside kerK_B dims14/16/20. So full-subspace Fourier theorem does **not** bound P_B(ℓ(y)=±1); it is withdrawn/inapplicable and must not be cited as Phase101 proof.
- PodE w1 FFT support values miss the r=0 constant factor (add (2/7)qsum before comparison); not usable as p_+ proof. Our direct evaluation checks coordinate against direct column weights.
- Correct verified constants: Z=1+2Σpairs u^wt =7.83219221816107049…/10.50947344195660018…/18.92239902041132303…; pair weights sum (Z−1)/Z.
- No rigorous D_B-specific BnB/ILP p_+≤p* or G_A bound completed; only search negative evidence. Remaining rigorous gap: exhaustive BnB/ILP over t∈F7^d with D_B pair weights d13/14/19. No counterexample p_+>p*; no proof p_+≤p*.

## Scope/caveats
Recurrence-only, NOT −ln α/capacity/Θ; finite only; no Θ/global proof; Rφ sole live positive unproved; R2 dead finite; α(C7⁴)=108 never upper authority108–112 Lean114; n2 OPEN; corridor unchanged.
