# Pod S — POD_REPORT Phase 101

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase101 |
| Phase | 101 — independently attack exact P1max(B)=max_{ℓ∈W*}P_B(ℓ(y)=±1) and full gain bound for B=n21,n24new,n30new; prove P1max≤p* or find actual counterexample; rational/ILP/BnB. **Recurrence-only, not Θ overclaim.** |
| Write scope | `runs/phase101/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-101 complete: no counterexample P1>p* found; best found P1 all below p*; full costs all above target/gamma. **Exact rational/ILP/BnB proof of global P1max≤p* NOT closed**—results are exhaustive sparse-support + dense SA search evidence only. w5 final **pass:true,audit_complete:true**; w1 second forced enumeration still running/no output at wrap. |

## 1. Exact weights/setup
Correct full `p_y=u^wt(y)/Z` including unique zero row and both nonzero pair members: n21 D7721,L21,Z **7.832192218161073**; n24new D22755,L24,Z **10.509473441956604**,span14; n30new D355543,L30,Z **18.92239902041133**,span19. p*=.5260475418008436; gamma=.04507545880914533 rounded/exact baseline .045075458809145327895…; target21gamma=R0−δp*=.946584634992052; R0=.9468978101681138,Rmin=.946302473908208,δ=.000595336259905821,c=.05588606702368182,c/δ93.8731. P1max≤p* necessary but not sufficient; full scalar cost Σπ_c R21(c t*); full gain bound E≥R0−δQ+cO, beat gamma needs O<Bmax=.00499564577779 and Q>p*+93.87O.

## 2. Best found P1 and searches
- **n21:** w1 `01_search_P1.json`: best P1 **.4968534945908336** at coordinate e10 (JSON float .49685349459082273) vs p* margin −.02919404721; full cost .946602015266923 > target (rate .045076286441282046>gamma by8.276e−7). Exhaustive coords21 + weight2 1260 + random dense300 +6×1200 SA; weight2 best .492015581008857 at[4,10,1]. w3 independent 84,314 evals matches .4968534945908336,cost .9466020152669229,rate .04507628644>gamma. w4 independent .4968534945908337 coord10 evals1753. w1 `02_forced_rank1_enum.py` was still running/no JSON at wrap; cannot claim its proof.
- **n24new:** w2/w3/w4 best P1 **.49845663482408276** at non-coordinate support2 pattern (RREF v coords [1,...,1 at index11]; ambient/SA), margin−.02759090698. π=[.43825682,.24922832,.03164327,0,0,.03164327,.24922832]; full cost **.9515976820262012 > R0**, effective gain/δ −7.8945 strongly negative; rate .0453141753346>gamma by2.387e−4. w2 exhaustive supports≤1,≤2 and all C(24,3)=2024 support-3 triples + dense SA3000 no higher; w3 evals61,368; w4 evals1753. ±2 mass .031643 each (total .0632865) makes full cost substantially worse despite P1 close to coordinate.
- **n30new:** best known P1 **.5101904411334426** at coordinate e22, margin−.01585710067 (w2/w4/Phase100; w3 ambient direct scan confirms). π=[.48980956,.25509522,0,0,0,0,.25509522], full cost .946594075299050 > target by9.44e−6; effective p .5101904411332793<p*; rate .045075908347574>gamma by4.495e−7. w2 exhaustive supports≤1 and all support≤2 pairs +600 random triples +SA300 no higher; w4 independent matches evals683. **w3 RREF-coordinate SA best .49916469578031647 is BELOW known .5101904411334426** due RREF seeds missing ambient e22; ambient rerun confirms known best; underperform not counterexample.
- **w2 Z diagnostic warning:** console printed Z421596.5/14420859.4 from wrong diagnostic expression p[0]; corrected full Z recomputed u^wt gives 10.509473441956604/18.92239902041133 and was not used in any P1/full calculation. P1 values match Phase100/w4/w3. Docs corrected.

## 3. Full gain/cost bound validation
No tested best candidate beats gamma full cost: n21 cost>target; n24 cost>R0; n30 cost>target. Full gain inequality includes ±2,±3 penalties in O bad mass; P1>p* alone not sufficient (n24 illustrates). No candidate/ℓ with P1>p* or full cost<target found. No rank1 F2 map validation triggered because no candidate beats.

## 4. Audit/open
w5 final **pass:true,audit_complete:true**: no exact rational/ILP/BnB proof closed; only exhaustive sparse supports/random SA; best P1 all belowp*; w3 n30 underperforms known best not counterexample; w2 Z diagnostic corrected/not used; full costs no beat; w1 docs real/fallback but second enum pending; no counterexample; recurrence-only; no Θ overclaim; no finite-only Θ; corridor unchanged.

**Open:** exact P1max≤p* over all W* for n21/n24new/n30new remains unproven; best found margins below p*; sparse-support exhaustive and independent SA all negative; dense arbitrary functionals/rational ILP/BnB proof still needed. No counterexample/no full-cost beat; recurrence-only parameter not Θ(C7) bound; no global/all-n/exact cert; corridor unchanged.

Files: PHASE101_RESULTS.md,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,README.md,lead/,w1_p1_exact_n21/,w2_p1_exact_n24_n30/,w3_counterexample_p1/,w4_ilp_bnb_gain/,w5_phase101_audit/.
