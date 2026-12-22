# w5_phase83_audit — Phase 83 n27 structural/gauge audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-310** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase83/pod_s_spectral/w5_phase83_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n27 baseline recorded from Phase81 full D rebuild verification; no Phase83 worker outputs at audit time.

## CURRENT n27 baseline (Phase81 w5 full D rebuild verified)
K rows = Phase79 w1 `01_n27_n33_build.json` n27_new K_rows.
- **rank9, D84931, Z14.101930717569086, hitting theorem total nonzero40,353,606 bad0.**
- **Rφ=1.243745214509409 (target .5094772, p36 .5094783), R2=.7755337971460818, RJ=.5620598867437261, Rfull=−.42000420806011896**, Ea9.26564206445699,target5.456190130131172,Cfull.00649848684621476. Matches target ~1e−13. EC in verification/baselines.

Targets: genuine n27 Rφ<1.2437452145094772 or ≤0; distinguish rounding; **rowGL/sign/order gauge ties are exact invariants not new lower**; secondary R2/RJ tradeoffs; **full-kernel MITM/direct D rebuild always; no D-slicing**.

## Pending
No Phase83 w1/w2/w4 structural/gauge candidates or w3 theory/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w4/w2 baseline partial; w1/w3 running)
- **w4 partial JSON:** baseline full MITM D84931,rank9,Rφ=1.243745214507718,R2=.7755337971436109,RJ=.5620598867410482,Rfull=−.42000420806011984,E=9.265642064456992,target=5.456190130131173,Cfull=.00649848684621476;eval_order10,mutation_attempts0,accepted0,checkpoints[],partial true,wall30.84s;best baseline identity,no lower; README pending/save asked.
- **w2 baseline:** D84931,rank9,Rφ=1.2437452145138996,R2=.7755337971436118,FULL hit True bad0,sec7.3; candidates still running/wrap asked.
- **w1 seed/SA running,asked save; w3 running/asked save.** No genuine Rφ<1.2437452145094772/no Rφ≤0; semi-audit; no finite-only Θ claim.

## Current SEMI-AUDIT (w1/w3/w2 partial; w4 baseline only)
- **w1 partial states:** main proposals3,rank9=3,screen_pass3,full_bitmask3,hit_reject2,hit_pass1,D_rebuilds1,stats1,10.94s,chain0 step2 11.79s complete=false,best Rφ=1.2437452145072143,D84931; b proposals1,rank9=1,hit_pass1,D rebuilds1,stats1,9.96s,chain0 step0 10.0s complete=false,best same. Evaluated main Rφ=1.308510722,D86735,10.94s; b Rφ=1.290169644,D107291,9.96s — both worse; baseline best. (best raw diff rounding only; no genuine lower.) Docs asked.
- **w3 partial `01_n27_gauge.json`:** pivots[0,1,2,3,4,7,11,21,24],free[5,6,8,9,10,12,13,14,15,16,17,18,19,20,22,23,25,26],degrees162,MI over ln7:3→3,6→5,9→6,12→7,15→6,18→3,21→0,24→1,sign_stab4,orbit33554432,margin1.191346924111219,Iq26.923880834530397,ratio21.647424665789714. RowGL1 hitpass Rφ=1.2437452145094792,R2=.7755337971462568 tie; sign1 tie1.2437452145094783; perm2 1.932927282,1.6631302 higher; nonzero scalings4 all hitfail; replace_n6 6 trials,1 hitpass Rφ=1.6368792565394177,R2=1.1027608984159443 worse,5 fail; replace_n21 6 all fail; shears5 trials3 hitpass best1.3805841469147735,R2=.8187235568537732 worse,2 fail; partial true frozen during shear5; D fields valid structural not captured; docs asked.
- **w2:** baseline fullhit7.3s + PASS1 col_random j=25 Rφ=1.62573886,D108283 worse; docs/outputs asked. **w4 baseline only partial.**
- No genuine Rφ<1.2437452145094772/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 frozen docs SAVED — final partial details
README/submission/submission.json/scripts/outputs/logs saved. Seed full-kernel MITM13+14 D84931,Z14.101930717569086,Rφ safe1.2437452145072143 (p36 baseline1.2437452145094783); **exact bitmask full hitting all7⁹=40,353,607 bad_all_incl_zero1,bad_nonzero0**. Frozen partial total4 proposals (main3,b1),2 hit-reject,2 hitting-valid structural candidates with D changed and Rφ higher: main D86735,Rφ1.3085107221326338; b D107291,Rφ1.290169643569202. **NO lower than baseline1.2437452145094772; NO Rφ≤0.** States complete=false; all hitting-valid candidates full MITM D; no D-slicing. Semi-audit; no finite-only Θ claim.
