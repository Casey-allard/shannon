# c7-v-w5 (Phase 81) — **SNAPSHOT EVIDENCE ONLY: NO genuine lower n27 Rphi below CURRENT `1.2437452145094772` at 03:44:46; PodS root complete no lower; no Rφ≤0/no new order record; PodE incomplete → no negative proof.**

Independently materialized **D27 = D21×D6 = 84,931×27** (`scripts/audit_p81_n27_orders.py` → `outputs/independent_phase81_n27_orders.json`): D21 full-kernel MITM=7721, D6=11, Cartesian84931; **all84931 rows satisfy (D27@K27.T)%7=0**; **rank9,RREF piv `[0,1,2,3,4,7,11,21,22]`; hist `{0:1,3:4,4:8,5:16,6:26,7:60,8:108,9:232,10:446,11:692,12:1170,13:1838,14:2906,15:4522,16:5964,17:7298,18:9058,19:11076,20:12500,21:11774,22:8508,23:4524,24:1704,25:428,26:64,27:4}` sum84931**; Z14.101930717569086,Ea9.265642064456992,target5.456190130131173,Cfull.006498486846214761,Rfull−.42000420806011984,H−L2.6463117183340703 invariant all audited orders.

## Independent full-trie candidate order audit

| candidate order | Rφ | R₂ | R_J | classification |
|---|---:|---:|---:|---|
| identity `[0..26]` | **1.24374521450944** | .7755337971460694 | .5620598867433984 | baseline |
| n6_first `[21..26,0..20]` | 1.243745214509345 | .7755337971462266 | .5620598867514932 | exact interleave tie (rounding) |
| direct random interleave `[0,21,1,2,...,26,16..20]` | 1.2437452145093442 | .7755337971461502 | .5620598867528441 | exact interleave tie (rounding) |
| block9_11swap_n6last | 1.243745214509441 | **.7751773481591879** | **.563648231377563** | Rφ tie; secondary R₂ better/R_J worse — **not record** |
| best_R2_order_blockn6last | **1.338426564741379** | .5165361907807116 | .3375200602700117 | secondary R₂/R_J at much worse Rφ — **not record** |

- All rank9,D84931,hist same sum, Z/Ea/target/Cfull/Rfull identical; Rfull permutation-invariant confirmed.
- **Interleaving invariance:** n6_first and random interleave only interleave/reverse independent factor blocks while preserving internal order of n21 and n6. For product law q21×q6, each coordinate's conditional law given prior coordinates depends only on prior coordinates of its own block; hence conditional collision/entropy and Rφ/R₂/R_J are mathematically invariant under factor interleaving (EC entries only reordered). Observed differences≤1e−13 are float accumulation rounding, **not new lower**; w2 factorized maxdiff0.0; w4 note exact projection.
- **block9_11swap** reverses internal n21 positions9..11: Rφ tie within1e−15; **R₂ lower baseline by −.000356448987; R_J higher by +.001588344634**. Genuine secondary R₂/R_J tradeoff, **NOT Rφ record**. w2 direct deltas match.
- **bestR2 order** Rφ worse baseline by +.094681350232, R₂/R_J lower; secondary tradeoff only.
- Baseline brief Decimal80 `1.2437452145094772325434` vs our identity `1.24374521450944` diff3.7e−14; w1 p36 `.5094783`; w4 safe `.5074195`; w5 full `.509409`; w2 direct `.5139458` offset4.5e−12; all rounding.

## n33/n36 candidate order samples — no lower

- **n33:** PodS w3 29 evals,57.43s on full D1,181,313; base/best `1.5059860904577365` (R₂.937645374176,R_J.667963434745); interleave0/1 ties; block9_11 Rφ tie, R₂`.937288925189` lower, R_J`.669551779378` higher secondary only; random perms ≥`2.198271534525` worse; SA samples worse/ties; no lower. Our Phase79 full D additive baseline `1.5059860904577462`/R₂`.9376453741756441`/R_J`.6679634347429166` agrees rounding.
- **n36:** PodS w3 partial frozen after base+2 factor-preserving interleavings; base `1.634382766219`, R₂1.02861445526,R_J.724132708867; interleave0/1 ties; base_expected `1.6343827662191055`; no random/swap/SA n36 samples; no lower. Our Phase79 full D4,346,923 additive baseline `1.6343827662191206`/R₂1.0286144552600938/R_J.7241327088650547` rounding.

## Root/Pod status and other searches

- **PodS root `PHASE81_RESULTS.md` 03:44:27 complete:** NO genuine Rφ below n27 `1.2437452145094772`; block identity best. w1 all351 single swaps none lower (swap[9,10] rounding tie only); steepest-swap hillclimb identity iter0; w1 partial SA200/400 iters no improvement. w2 n6 all720 min `.2968474043464955` identity/tie, max `.478948`, n21 internal410 unique best `.9468978101682062` tie rounding; interleavings maxdiff0; global random interleavings worse≥`1.401676`. w4 tested626/567 distinct projected orders best identity; **transient `genuine_below_baseline:true` self-corrected to false/`rounding_artifact_only:true` (best perm identity)**; no new lower. w3 n33/n36 as above. w5 audit.
- **PodE:** w5 baseline n27 audit present03:44:19; w1/w2 scripts/decimal_stats/ordereval C++/dylib in progress; **no new candidate outputs at snapshot**; root E absent our poll. Searches partial/incomplete → **evidence only, NOT negative proof; final state required.**

## Stale/rounding/overflow/D audit

- Uses CURRENT n21 D7721 K (not old D7633 `.9606797`/`.9644766` nor D7015 `.9515559`), current n6best D11, current n12D153/n15D563. D27=84931=7721×11 exact; no stale factors/wrong product/wrong length; Phase79 identity records vs Phase81 permuted representations same D/rank/other metrics.
- Order applied K'=K[:,order],D'=D[:,order]; all84931 kernel check passes per audited order; rank unchanged9,D84931,hist same set/sum,Z/Ea/target/Cfull exact same,Rfull identical. Wrong application would break kernel/hitting/hist; none observed.
- Python ints/np int64 small values; no int64 overflow. Hitting nonzero total7⁹−1=40,353,606 bad0 by direct-sum factor theorem (n21 brute823542bad0,n6 brute48bad0); not enumerated; D full Cartesian MITM factor sets exact, no D-slicing/shrunken transport/Phase78 fake shears. n21/n24 current other-length records unchanged; no new n21/n24 propagation.
- Rounding flagged≤~1e−13 order differences (w2 baseline offset4.5e−12); secondary R₂/RJ differences genuine beyond rounding but not Rφ records; no false lower. No Rφ≤0/no negative-R₂ counterexample/no proof/Θ; Rφ sole live relaxation all-n unproved; R₂ positivity refuted Phase46/47 remains independent; corridor unchanged; α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(Q_H²)=21; θ open; **n2 global OPEN**; no Pod T; no pycache/npy from me.

## Records

n27 current identity `1.2437452145094772` D84931 rank9; n33 `1.5059860904577344` D1,181,313 rank11; n36 `1.6343827662191055` D4,346,923 rank12; n21 CURRENT D7721 `.9468978101681209–.3643` D7721 rank7; n24 CURRENT `1.0993884731214152–.121775` D23163 rank8; n18 `.8201487036600299` D2069; n15 `.6874849560509868` D563; n12 `.5590882802896155` D153; n9 `.429682791149` lower absolute; Phase79 n39..n48 unchanged; all positive. **No new order record; n27/n33/n36 identity held. Entry count 9. No complete proof; no corridor movement.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p81_n27_orders.py`,
`scripts/verify_lib_ref.py`, `outputs/independent_phase81_n27_orders.json`,
`outputs/verify_p81_n27_orders_output.txt`,
`outputs/independent_phase81_lattice_reference.json`,
`outputs/prior_art_phase81.txt`, `outputs/final_sha256.txt`.
Pinned env; only in-scope writes; no git/installs/pycache/npy from me.
