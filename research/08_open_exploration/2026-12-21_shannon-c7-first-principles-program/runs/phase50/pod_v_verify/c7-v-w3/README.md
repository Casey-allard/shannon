# c7-v-w3 — Phase-50 independent adversarial audit: NO new n12 Rphi minimum beyond D141 .5692533082091198 and NO Rphi below n9 .429682791149 or Rphi≤0. Independent D141 rank4/hit2400 bad0/D141; perm Rphi .5692533082091198,R2 .3415892356811647; identity .573899143626. w1 screen2405/2400 unique top n9 .429682791149131,next random .449338067295>n9; w1 two-base×343 shears bestRphi .582173454103/.601828730249>record. w4 independent8 bases×8 lines×343=21952 shears wall75.37s bestRphi .5821734541027817>record/n9,bestR2 .049675300895,Rphi .656772267922,below-record/Rphi≤0 flags False. w2 local no improvement; w3 MI3ln7/gaps positive/200 perms no lower/negative-h tails dominated; no global. w5 updated semi-audit pass true but stale/incomplete. No Rphi≤0/no below n9/no Θ counterexample/proof; corridor unchanged.

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-220`.
**Write scope:** `runs/phase50/pod_v_verify/c7-v-w3/` only (phase0–49 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. NO new n12 Rphi min beyond D141 `.5692533082091198`, NO Rphi below n9 `.429682791149`, NO Rphi≤0.** Phase50 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT; Pod S root PHASE50_RESULTS absent audit close; Pod E not audited.

## Independent D141 verification
K [[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]: rank4,hit all2400 bad0,D141,Z3.241831803464918. identity order Rphi .5738991436263476,R2 .3485998723510422,RJ.27220247948394594,Rfull−.047301849339272284,Ea3.812281431596304,target2.2449099777066657,Cfull.11106850250167995. perm[0,1,8,4,5,3,6,7,2,9,10,11] Rphi .5692533082091198,R2 .3415892356811647,RJ.26834323051312214,Rfull−.047301849339272284; matches w2 .5692533081966/w3 .569253308209 to1.25e−11 float. Record unchanged; no candidate below.

## w1 screen+two-base all343 shears — valid sampled no record
01 screen2405 bases/2400 unique,16.92s; top Rphi base n9bestRphi .429682791149131 at C1 K [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]; next random .449338067295(R2 .253206001038,D9 33)>n9; all top40≥n9 seed; no screened below n9.
02 two bases known_C1_n9bestRphi,Rphi_min_r84 each all343 shears,9.08s: known_C1 bestRphi .5821734541027817 s[0,0,0],D123,R2 .342702698740,RJ.283880784226,Rfull.034106768568,Ea3.665535821365,target2.158496975282,Cfull.111625725111; minR2 .278329658040 s[1,4,5],Rphi .668320757086. Rphi_min_r84 bestRphi .6018287302486593 s[0,0,0],D99,R2 .334457212127; minR2 .207823275086 s[3,6,2],Rphi .658578637799. Both minRphi>record .5692533082091198 and >n9; reference matches prior. Only2 bases×343 shears not broad all2400×343; no new record.

## w4 independent21952 shears — valid sampled no record/below n9
8 bases×8 lines3([1,2,3],[1,2,4],[1,3,2],[1,3,5],[1,4,2],[1,4,5],[1,5,3],[1,5,4])×343=21952 evaluated,wall75.37s; each base2744 tested; bases n9_Rphibest,n9_baseR2,n6bestR2_plus_line,n6orbit5_plus_line,n6star_plus_line,n6lead_plus_line,n6Rphimin_plus_line,shear_1_2_plus_line. bestRphi global .5821734541027817 at n9_Rphibest K9 [[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],s[0,0,0],line[1,2,3],D123,R2 .3427026987401347,RJ.2838807842263207,Rfull.03410676856809536. bestR2 .04967530089528 at n9_baseR2 s[0,1,3],line[1,2,3],D151,Rphi .656772267922. per-base bestRphi .582173454103/.61675664636/.624269454536/.624269454536/.625041982814/.625667454901/.593694808683/.629585777993 all>record and >n9; flags below_n12_Rphi_record False,Rphi_le0 False; R2 min positive. Coverage selected8 bases/8 lines only,not all2400/all1360/order optimization for each shear; no exhaustive global claim.

## w2 D141 local — valid no improvement
start/phase47 D141 order Rphi .5692533081966134(canonical .5692533082091198 diff1.25e−11),R2 .3415892356811727,D141,rank4,hitting2400; sign flip col0 invariant diff0. all288 edits rankok288,104 hitting valid,bestRphi ties start no lower;bestR2 .3279016816290796,D125,Rphi .647266196618168; greedy no improving edit;66 swaps after greedy bestRphi ties start/identity,R2 None tie;0.7s; flags no_Rphi_below_target/no_Rphi_nonpositive True; prior D149 .60225,D171 .595788>.569253. Underlying n9 shear scan/new SLSQP D149/D171 not run. Valid local no improvement.

## w3 structure/order theory — valid no global bound
D141 K/perm[0,1,8,4,5,3,6,7,2,9,10,11],D141,Z3.241831803464918; identity Rphi .5738991436263476,R2 .3485998723510422; perm record .5692533082091198,R2 .3415892356811647; rankK4 first9=4 last3=3 ⇒ MI=3ln7; gaps Rphi−R2 identity .225299271275,perm .227664072528 strict positive. Negative-h deterministic tail levels exist but positive levels dominate weighted sum Rphi positive. 200 random perms minRphi .593746462179/R2 .34804618557>record,minR2 .255109459276/Rphi .67911223937(no new negative R2; prior D149 −.09815 lower),maxRphi .922275/R2 .612024; identity→perm lowers Rphi .004646/R2 .007011; D141 non-block/non-shear/non-product; 200 perms limited,12! not exhausted; no all-n lower bound/Rphi≤0; Rphi≥R2 valid.

## w5 updated semi-audit — pass true but stale/incomplete
Updated pass TRUE,audit_complete TRUE,type semi-audit; discrepancies w2 baseline .5692533081966 differs canonical .5692533082091198 by1.25e−11 rounding noise not improvement; w4 pending/not audited at wrap; w1 n12 shear/local pending at wrap; semi-audit no full independent D-trie/shear/edit recompute. w5 pass based on summaries and stale re w4/w1 later shear outputs; did not independently recompute all21952 shears. Our receipt independently verifies D141 record and reads w1/w4 best; w5 not final independent PASS for broad scan.

## Root/Θ
PodS root PHASE50_RESULTS absent audit close; PodE not audited; PodL absent; NO new n12 Rphi min beyond D141 .5692533082091198; NO Rphi below n9 .429682791149; NO Rphi≤0; NO Θ counterexample/proof/asymptotic claim; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114).

## Deliverables
- `submission.json` —6 candidates,4 errata.
- `submission.md` — full report.
- `scripts/` — audit_p50_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p50_receipts.{json,out}, phase50_pods_poll.log.

**Bottom line:** Phase50 Pod S broad n12 Rphi shear/local: D141 record .5692533082091198 stands (independently rank4/hit0/D141,R2 .3415892356811647; identity .573899143626). NO new n12 Rphi min, NO Rphi below n9 .429682791149, NO Rphi≤0. w1 screen2405/2400 unique top n9 .429682791149131,next random .449338067295>n9; w1 two-base343 shears bestRphi .582173454103/.601828730249>record. w4 independent8 bases×8 lines×343=21952 shears wall75.37s bestRphi .5821734541027817>record/n9,bestR2 .049675300895,Rphi .656772267922,flags False; per-base .582173–.629586. w2 local no improvement; w3 structure MI3ln7/gaps .225299/.227664/200 perms no lower/no global; w5 semi-audit pass true but stale/incomplete. No Θ counterexample/proof; corridor unchanged.
