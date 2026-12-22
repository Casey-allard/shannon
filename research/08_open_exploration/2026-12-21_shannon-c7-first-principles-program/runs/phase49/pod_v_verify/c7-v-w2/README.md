# c7-v-w2 — Phase 49 audit: six Rφ minimizers/tries verified; exact four-pattern finite closure FALSE (30 canonical/up to60 assigned patterns); coarse four support shapes close only trivially from offsets⊆{−1,0,1}; no KKT finite closure proof; triple largest share not uniformly>90%; w5 PASS3 report exists; no drop/no Rφ≤0/no Θ

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-217; tree-6be26c8968d658d3). **Status:** FINAL. Audited Pod E phase49 w1–w5 outputs/READMEs/report. Pod A absent.

## Bottom line
**No complete proof/counterexample for Θ(C7); corridor unchanged `3.2588407547461085≤Θ≤3.3176672073940954`; no unconditional Θ.** Phase49 is finite-type closure/extraction, not optimization: **no Rφ≤0, no drop below baseline, no Rφ counterexample, no Θ counterexample.** **Exact finite four-pattern/four-probability-state closure is FALSE** (30 canonical fine states globally; w5 up to60 assigned-coordinate patterns in n12; not four). **Coarse four support shapes close empirically but trivially/automatically** because row offsets lie in `{−1,0,1}`: any nonempty support size1–3 has one of four reflection orbits (singleton, adjacent pair ±1, gap2 pair ±2, triple). Support-shape closure is **not** finite probability/Markov/KKT closure; no KKT/reduced-cost proof that optimizers lie in a finite graph. Rφ remains positive/sole live relaxation; positivity unproved.

**Six current Rφ minimizers and trie values verified (w1 output, w2 exact reconstruction, w5 independent):**
| n | Rφ | R2 | D | trie rows |
| :--- | ---: | ---: | ---: | ---: |
| n6 | `.296847404341358` | `.17195478994956` | 11 | 46 |
| n9 C1 | `.429682791149131` | `.261451487651` | 41 | 243 |
| n9best | `.516431574789` (not Rφ min) | `.006290758767` | 39 | 185 |
| n12 | `.5692533082091198` | `.341589235681` | 141 | 1090 |
| n15 6+9 | `.726530195490489` | `.433406277601` | 451 | 2719 |
| n18 9+9 | `.859365582298` | `.522902975303` | 1681 | 10206 |
| n21 9+9+line | `1.011856245252` | `.604154186392` | 5043 | 21973 |

w1 n6 Rφ-min rows [[1,0,3,4,6,2],[0,1,0,3,2,0]],D11,Ea1.7703915576,target1.0425173858,Rφ .296847404341358,R2 .17195478994956,RJ .14589101945,Rfull .048171111,H−L .58806927074. w1/w5 n18 Rφ `.859365582298`; w2 summary `.859365582277862` differs 2e−11 tiny. w4 evaluated only n6 K/K*,n9C1,n9best,n12 WitnessA D171,n15 K*+n9best (not all true minimizers); root correctly uses w2 six.

**Fine probability-pattern states:** w2 canonical/sorted patterns n6 5,n9 13,n12 28,n15 16,n18 13,n21 14; **global union30 (support1:1,support2:6,support3:23),75 observed transitions**; **four-pattern closure FALSE (n9 alone13,n12 28;30≫4)**. w5 distinct assigned-coordinate patterns n6 9,n9C1 25,n12 60,n15 29,n18 25,n21 27 (triple up to38 in n12); w4 subset6,6,14,11,25,16. Granularity/rounding differs (canonical30 vs assigned up to60) but both show not four; no finite closed pattern states. w2 `closure_observed True` only says every observed transition lands inside the union of observed30 states—**tautological observed-union closure, not predictive four-state closure**.

**Coarse four support shapes:** singleton, adjacent pair(gap±1), gap2 pair(gap±2), triple; w5 closure True,new_shapes[],nonclosing[]; w4 counts n6K40/2/2/4,n6K*35/0/4/3,n9C1 218/4/6/15,n9best156/12/8/9,n12WitnessA994/32/34/52,n15 1751/132/92/102; w5 transition graph union triple→{triple1402,singleton7162,adjacent398,gap2 602},singleton→{singleton23050,gap2 8,triple1779,adjacent6},adjacent→{singleton812,adjacent2,gap2 2},gap2→{singleton1226,adjacent2,gap2 4}. **Automatic/trivial:** offsets d_i⊆{−1,0,1}; any nonempty support of size1–3 is one of the four reflection orbits. No other support/outgoing shape; probability patterns vary, transitions from a shape lead multiple shapes/patterns; support closure does not imply finite probability/Markov/KKT closure.

**w3 theory:** support vs probability closure; reachability; KKT stationarity/boundary + reduced-cost inequalities for omitted symbols/states are needed to prove finite closure; support closure compatible with KKT but not implied; no proof all optimizers confined finite graph; per-type contributions need refining by level/C/probability; no finite closure theorem/drop/no Θ.

**Per-type φ contributions:** singleton φ=0 but large mass; triple is largest share but **NOT uniformly >90%** (root sentence overstated): w4 shares n6K1.278938/(+pairs.234843)=84.5%, n6K*88.4%, n9C1 92.2%, n9best78.9%, n12WitnessA88.7%, n15 82.5%. w5 shape totals n6 tripleEphi1.232611,singleton0,adjacent .106754,gap2 remainder; similar. Rφ=ΣEφ−target; target differs per crystal; no below claim from per-type.

**w5 report PASS3/3 exists — root docs wrong:** w5 report outputs/ptc_phase49_report.txt/json mtime21:43:26 before root21:43:28, status PASS, checks minimizers.values_and_tries, support_shape_closure, audit.phase49_member_claims; independent node counts 46/243/185/1090/2719/10206/21973, values, closure True automatic, assigned pattern counts, conclusion exact probability patterns not finite closed. **Root PHASE49_RESULTS says w5 audit missing/no audit delivered—FALSE; w5 README/submission pending, report exists—fix root.** w1 output rphi_trie_extract.json valid21:43:02 but README/submission missing; w2/w3/w4 docs present.

**Root/docs residual:** root mostly honest/correct (30 canonical fine states/75 transitions, four-pattern closure false, coarse support closure true, per-type triples, no drop/no Rφ≤0/no all-n proof). Flag: w5 report exists; “>90%” overgeneralized; canonical30 vs assigned up to60 granularity; w2 observed-union closure tautological; w4 subset not all minimizers; w1/w5 docs pending. R2 positivity already refuted; Rφ positive sole live relaxation/unproved; true H−L positive; conditional only; no unconditional Θ; α(C7⁴)=108 never upper.

## Receipts
`scripts/make_submission_p49.py`→`submission.json` (10 entries: VALID×1, VALID_FRAGMENT×7, CONDITIONAL×1, PRIOR_ART×1; 5 doc issues); carried scripts. `outputs/phase49_poll.log`, `outputs/pod_e_snapshot_final.json`.
