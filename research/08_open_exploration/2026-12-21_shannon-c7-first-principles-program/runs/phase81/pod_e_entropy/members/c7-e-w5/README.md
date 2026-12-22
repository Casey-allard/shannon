# c7-pod-e / p81-w5 — independent PTC audit, Phase 81 (FINAL)

**Scope (write):** only `runs/phase81/pod_e_entropy/members/c7-e-w5/`.
**Tree:** tree-6be26c8968d658d3 · **Parent:** c7-pod-e · **Status:** FINAL — baseline PASS; decomposition independently verified; **no genuine R_phi improvement in audited w1/w2/w3 candidates; no R_phi≤0; no R2≤0; no structural FAIL**.

## 1. n27 baseline — independent audit PASS

K27 = blockdiag(K21 D7721, K6 best), identity block order, as pinned in PHASE81_BRIEF.

| check | result |
|---|---|
| RREF / rank / pivots | rank **9**, pivots `[0,1,2,3,4,7,11,21,22]`, K is RREF |
| hitting | exhaustive 7^9 = 40,353,607 words: **bad 0 / 40,353,606** nonzero |
| D = ker(K)∩{-1,0,1}^27 | **D = 84,931** = 7,721 × 11 |
| D construction | full-n27 MITM split 13/14 (84,931) **lex-equal** to independently verified D21×D6 block product; D digest `5c4b29b00b200967097cba4a052baa4b4766083327926c6b4c68bc8e80f03f92`; D valid (syndrome 0, box, unique); weight histogram = convolution |
| D21 / D6 | D21=7721 (six MITM splits equal, nullspace-enum equal, dense F7^7 DP histogram equal); D6=11 (three MITM splits equal, direct brute equal) |
| float64 PTC | Rφ=1.2437452145095085, R2=0.7755337971463732, RJ=0.5620598867423778, Rfull=−0.4200042080598836, Ea=9.26564206445666, target=5.456190130130977, Cfull=0.006498486846214496, Z=14.101930717569084 |
| Decimal120 PTC | see exact strings below; corroborated by independent additive D21+D6 prec-160 computation to <1e-117 |
| recursive evaluator | pure-Python recursive PTC agrees with float trie ≤1e-11 on all residuals / per-level EC,EH |
| brief claims | all float claims agree ≤4.4e-13; brief Decimal80 agrees first 76 decimals (abs diff 8.178e-78 = limited-precision tail); our exact value validated by two code paths |

Exact Decimal120 values (`outputs/ptc_phase81_baseline_n27_audit.json`):

- `R_phi  = 1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728050875831087117973651`
- `R2     = 0.77553379714625456578090179933624891469935015911130149631586361782870429016069777133111392046005282675746507887089838804`
- `R_J    = 0.56205988674194342122072595913425458964390886681006464110570784460061874510555638496226658169015517762802235834695099691`
- `R_full = -0.42000420806012129664337700111390727669827006552288830123049916207327385002811983927727589134775602426869920526624234587`
- `HminusL= 2.64631171833406971959682797434251889050124322589738696644200062401175755826095375112766666679296544750936578748001383613`
- `Ea     = 9.26564206445699152909664450639058683543676899417434344709109241797540857127235945437901361843490982221538143543938951572`
- `target = 5.45619013013117370521075330568026032250805733309594359724984196490217074970456834292909826670921337544512588344860597897`
- `C_full = 0.00649848684621476592667472914060775119299524909924951413130990264026597730749886009096529483104385446669446924751218890388`
- `Z      = 14.1019307175690799678611825283172568966755090783888997721502758402324149149061947324511406023203199120327447637854813567`

**Baseline verdict: PASS.** Rφ > 0, R2 > 0.

## 2. Decomposition independently confirmed

For D = D21 × D6 and any 27-coordinate order π:
`Rphi27(π) = Rphi21(π|21) + Rphi6(π|6)`; R2, RJ, Rfull, HminusL, Ea, target additive; Cfull and Z multiplicative; **interleavings neutral**.
Proof: prefix classes factor as (class21, class6) of product mass; each next-coordinate conditional collision depends only on the active block's prefix and its internal order, so level cost splits and sums split.

Independent evidence: (i) w3 `04_order_theory.json` 15 orders (identity, block swap, interleavings, random full perms) all full-D27 float vs factor-sum within 1e-9 (max ~6.45e-13); (ii) own trie27 vs own trie21+trie6 on 11 w1 top orders agree ~1e-14 (float noise); (iii) own D27 Decimal120 matches additive D21+D6 Decimal120 to ≤2.4e-118 (Rφ) and ≤8e-118 (all metrics); (iv) relayed w1 statement reproduced.

Exhaustive 720 n6 internal orders exact (`outputs/ptc_phase81_n6_exact_720.json`): **96 ties to identity, 0 strictly lower, 624 worse**; identity exact `Rphi6 = 0.296847404341358024059324325867059632574546522483747689393278185496598201281619514343103099073503409`; next distinct worse order `[1,0,2,3,4,5]` at `0.312163109445988250382023188412035005831731701884121384792629201406235448244184748011982377089177545`.
⇒ Any strict n27 improvement must come from an n21 order with `Rphi21 < 0.94689781016811920848…` (identity value). None found in audited peer candidates.

## 3. Peer candidate audit (poll, all outputs available up to finalization)

- **w1 exhaustive** (`exhaustive_n27c_all.json`, `exhaustive_n27d_basic.json`, `exhaustive_n21.json`): 63,180 / 10,530 / 22,995 evals; reported below-margin 0. Top20 exact audit (`outputs/ptc_phase81_w1_top20_exact_n21_audit.json`): 16 unique n21 projections, **all exact TIE** to baseline at Decimal100 (0 lower, 0 higher); all have n6 identity.
- **w2 wave1** (`outputs/search/w1*.jsonl`, 95 unique n21 orders): reported negative deltas down to −4.44e-14 are float64 rounding noise. Top 6 distinct negative-delta orders exact-audited (`outputs/ptc_phase81_w2_wave1_top_exact_audit.json`): **all TIE (delta 0 to all 100 digits)**, none lower.
- **w3**: `01_verify_n27.json` 49/49 checks PASS; `02_order_dp.json` n6/n12 DP optima tie identity; `03_search_n6/n12/n15.json` best = identity, 0 better than identity at 1e-12; `04_order_theory.json` all 15 decomposition tests within 1e-9; `03_search_n21.json` was unparseable at final poll time (visible head reports identity/best ≈0.946898, no lower claim; not exactly audited).
- **Sidebar provenance note:** pod_s Phase81 w2's `K27_identity_rows` is built from a different `n21_D7721` RREF matrix in `phase79/pod_s_spectral/w1_n27_n33/outputs/01_n27_n33_build.json` (different D set; same rank7/bad0/7721/weight histogram). Its own exact n21 Rφ equals the brief baseline n21 Rφ at Decimal120 to 1e-119 (rounding floor; numerical TIE), so it is **not a new best**; noted only as a cross-pod provenance discrepancy. pod_s w2's float baseline 1.2437452145139 differs due to its phi(C) 11-decimal rounding.

**Counts:** 84 peer output files inventoried; **0 strictly better candidates**, **0 with Rφ≤0**, **0 with R2≤0**, **0 structural FAIL**.

## 4. Scripts (own implementation; no w1/w2/w3 search code)
- `scripts/audit_lib.py` — own F7 RREF/hitting/MITM/nullspace/DP/trie/Decimal library (own prior phases).
- `scripts/crosscheck.py` — separate pure-Python recursive PTC evaluator.
- `scripts/audit_fast_p81.py` — branching-node-optimized exact Decimal trie (validated against naive to ≤1e-98 at prec=100).
- `scripts/p81_lib.py` — pinned n27 K/claims.
- `scripts/01_audit_baseline_n27.py` — full baseline audit.
- `scripts/02_factor_decimal_crosscheck.py` — additive/multiplicative D21×D6 Decimal120/160 crosscheck.
- `scripts/04_n6_exact_720.py` — exhaustive exact n6 internal orders.
- `scripts/05_exact_n21_candidates.py` — exact audit w1 top20 n21 projections.
- `scripts/06_audit_w2_top.py` — exact audit w2 negative-delta n21 orders.
- `scripts/07_finalize.py` — compiles final report.
- `scripts/sidebar_k79_check.py` — sidebar comparison of phase79 pod_s K21 variant.

## 5. Key outputs
- `outputs/ptc_phase81_baseline_n27_audit.json`, `outputs/01_baseline_audit.log`
- `outputs/ptc_phase81_factor_decimal_crosscheck.json`, `outputs/02_factor_decimal_crosscheck.log`
- `outputs/ptc_phase81_n6_exact_720.json`, `outputs/04_n6_exact_720.log`
- `outputs/ptc_phase81_w1_top20_exact_n21_audit.json`, `outputs/05_exact_n21_candidates.log`
- `outputs/ptc_phase81_w2_wave1_top_exact_audit.json`, `outputs/06_audit_w2_top.log`
- `outputs/ptc_phase81_sidebar_pod_s_k79_n21_check.json`, `outputs/sidebar_k79_check.log`
- `outputs/ptc_phase81_final_report.json`, `outputs/ptc_phase81_final_report.txt`
- `outputs/D27_baseline.npy` (materialized D27, local scratch artifact)

## 6. Verdict and caveats
**Verdict: PASS** — baseline n27 PASS; decomposition verified; n6 exhaustive exact minimum = identity; all audited w1/w2/w3 top/negative-delta candidates are exact ties; **no genuine new best**. Finite-n order audit only; stochastic/local searches are not global proofs; certified corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged.
