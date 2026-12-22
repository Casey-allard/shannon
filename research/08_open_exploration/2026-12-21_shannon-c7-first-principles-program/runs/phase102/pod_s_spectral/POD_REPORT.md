# Pod S — POD_REPORT Phase 102

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase102 |
| Phase | 102 — independently attempt n24new/n30new rank1 P1/full-gain bound using factor decomposition or BnB; prove or find counterexample. No arbitrary caps; **recurrence-only, not Θ overclaim.** |
| Write scope | `runs/phase102/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-102 complete with **positive rigorous n24new rank1 full-gain no-go** via complete bad-mass enumeration; **n30new remains open** (factor n21×n9 failed verification/invalid; direct best below p*, cost above target; no rigorous bound/no counterexample). w3 late saved honest partial MILP/BnB formulation, no proof. w5 final **pass:true,audit_complete:true**. |

## 1. Weights and factor structure
Full p_y=u^wt/Z: n24new D22755,L24,Z **10.509473441956604**,span14; n30new D355543,L30,Z **18.92239902041133**,span19. p*=.5260475418008436; target21γ=R0−δp* `.946584634992052` (w1 JSON .9465846349920455 float/exact Decimal .946584634992051885745…);R0=.9468978101681138,Rmin=.946302473908208,δ=.000595336259905821;lineR scalar [R0,Rmin,Rhigh1.0258501554,Rhigher1.0709741718,Rhigher,Rhigh,Rmin]; penalty_min=.07895234525637385; Pbadmax=δ(1−p*)/penalty_min=.003573815102277495.
- **n24 factor verified (w1):** F2 A=n21×B=n3; first3 y=0 rows7721,Zsum7.832192218161073 (coset0 D21); y=±(-1,-1,1)/(1,1,-1) rows7517 each,Zsum1.338640611897765 each (±t*); block probs .74525067896 vs .12737466052 each; total Z=Z21+2u³Z21=10.509473441956604.
- **n30 factor attempted and INVALID (w2):** A=n21×B=n9. Nested vs direct P1 checks differed .329699 vs .299533(diff.03017),.282582 vs .276788(.00579),.309714 vs .281619(.02810); direct Dnew shows many x-syndromes/y-counts inconsistent with simple factor orientation. All general-b factor search results invalid/discarded. Only direct all30 coordinate computations valid.

## 2. Rigorous n24new rank1 full-gain no-go (w1)
Any v with bad-symbol mass Bbad>Pbadmax has full cost>Effstar by penalty_min×Bbad (necessary bad≤Pbadmax). Complete enumeration `02_forced_rank1_enum.json` (1483 bytes final valid):
- 23 rows wt≤5 have individual mass>Pbadmax ⇒ must map into {0,±1}; first8 basis rows wt≤5 values6,561→surv8 3,213 survive all low-row constraints.
- 4 wt6 basis rows: at most1 bad possible; 513 patterns checking all26 wt6 rows→surv12 30,165 survivors.
- All30,165×49 wt7 extensions: weight7 budget prune→8,431 fully tested; 41 total qualified bad≤Pbadmax.
- Among qualified: max P1 .4968534945908412; **min full cost .9466020152669392 > Effstar .9465846349920455 by +1.738027489e−5**. `rigorous_no_rank1_full_gain_improvement:true`,runtime5.81s. basis_idx14 weights[3,4,4,4,4,5,5,5,6,6,6,6,7,7].
- **Exact Decimal (03_exact_decimal.json):** Z exact; coord j13 P1 .49685349459083358648…,cost .94660201526692934921…,Effstar .94658463499205188574…,diff .000017380274877463; Pstar−P1 .029194047210010013….
- **Search:** all24 coords best e13 P1 .4968534945908412; all1656 weight2 best (e0+e13) P1 .49845663482408953 (exact .49845663482408279) below p* by .027590907; exact weight2 cost .95159768 worse; random200+SA6000 no higher. Global P1max over7^14 not proven; no rigorous global P1 upper claimed/no counterexample.
- **Conclusion:** no rank1 linear F2 map outer A=n21,B=n24new beats gamma; rigorous complete no arbitrary cap.

## 3. n30new partial/search
w2 docs real partial: direct all30 coordinates best P1 `.5101904411334428` at j22; π=[.48980956,.25509522,0,0,0,0,.25509522]; full cost `.9465940752990498`>target by≈9.44e−6; effective p `.5101904411332793<p*`; no beat gamma. Factor invalid/discarded; 250 random targeted nested evaluator invalid not used; no rigorous P1max≤p* bound/no counterexample.
w4 independent full-cost search: n24 best full-cost coordinate j13 cost .9466020152669323>target by1.738e−5,P1 .4968534945908391; P1-best .498456634824088 cost .951597682 far above; n30 best full-cost coordinate j22 cost .9465940752991431>target by9.44e−6,P1 .510190441133538; no below-target v; SA/ILS+known seeds not exhaustive BnB; no rigorous upper bound/no counterexample.
w3 late partial docs: verified exact D/Z/rank/bestcost gaps; scipy1.18.1+highspy available; exact MILP formulation derived approx68k variables/constraints n24,~1.78M n30 but NOT solved; no independent full BnB certificate; reference Phase101 w1 partial BnB n24 nodes3,145,728,pruned2,696,331,leaves0,completeFalse;n30 nodes300,001,pruned257,131,leaves0,completeFalse; not relied on. outputs/01_attack.json states PARTIAL no rigorous P1 upper bound/counterexample.

## 4. Audit/open
w5 final **pass:true,audit_complete:true**: w1 complete rigorous n24new rank1 full-gain no-go (final 02 valid; earlier31B transient fixed); w2 docs real factor invalid/discarded; w4 search docs real; w3 late partial MILP/BnB no proof; no rigorous n30new bound/no counterexample; recurrence-only; no Θ overclaim; no finite-only Θ; corridor unchanged. w1,w2,w4,w5 real docs; w3 late partial real docs; w5 snapshot said w3 no files earlier root reconciled.

**Open:** n24new rank1 linear full-gain no-improvement **rigorously proven**; global P1max exact open (best .498456634824 belowp*). **n30new rank1 P1/full-gain bound open:** factor n21×n9 invalid; direct best P1 .51019044<p*, cost>target; no rigorous BnB/factor proof/no counterexample. No arbitrary caps; recurrence-only not Θ(C7); no global/all-n/exact cert; corridor unchanged.

Files: PHASE102_RESULTS.md,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,README.md,lead/,w1_n24_factor_bound/,w2_n30_factor_bound/,w3_bnb_exact_p1/,w4_independent_fullgain/,w5_phase102_audit/.
