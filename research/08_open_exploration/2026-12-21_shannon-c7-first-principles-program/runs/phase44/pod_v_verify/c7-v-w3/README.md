# c7-v-w3 — Phase-44 independent adversarial audit: VALID n12 non-product shear witness R2 .040428933615 < 2a .043910864451 independently reproduced (K9/K12 hitting bad0,rank4,D149); semigroup NOT lower bound; w3 product/MI valid; w2 n15 no drop; w4 n21 lower flag rounding artifact; w5 semi-audit stale; no R2/Rphi≤0/no below n9 minima/no Θ counterexample; no Θ(C7) proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-202`.
**Write scope:** `runs/phase44/pod_v_verify/c7-v-w3/` only (phase0–43 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase44 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE44_RESULTS absent last check—worker outputs only. Pod E not audited.

## Verified finite-n12 non-product witness BEATS semigroup 2a — not Θ counterexample
w1 K9bestgap rows [[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]] rank3/hit all342 nonzero bad0. K12 rows [[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]], s=[4,2,2],phi_i=(s_i,0,0),L=(1,2,3). My independent enumeration: rank4, all2400 nonzero bad0. Direct D12 enumeration3^12: D149,Z3.2418318034649185,Ea3.84309280552469,target2.263053643645233,Cfull.1110230222668,R2=.04042893361482491,Rphi=.6619989804046229,RJ=−.00323473552371434,Rfull=−.0650359522784276; matches w1 summary/02_verify_witness. R2<2a=.04391086445084058 by .00348193083518 (7.93%)—VALID finite-n12 non-product/shear violation of semigroup prediction as minimum. BUT Rphi .661999>n9 .429682791149,R2 .040429>n9 .006290758767; both positive; NO R2/Rphi≤0, NOT below n9 minima, NOT Θ counterexample; finite-n only. w1 README/submission.md fallback STALE says no below semigroup; authoritative later summary.json beat_found True/submission.json/02_verify_witness; cite updated. Other w1 scans: n9bestR2 .049675300895,n9bestRphi .278329658,orbit6 .352755895,orbit5 .174836668; n9bestgap bestRphi .609059909 s[2,3,3]. Validation Kstar⊕Kstar order-min .0439108644508,D121; block order .06149421595; factorization only original6+6 direct sum.

## w3 product theory valid; semigroup NOT lower bound
MI(A;B)=(rankK_A+rankK_B−dimK)ln7 for uniform Kperp; product iff I=0 iff K=K_A⊕K_B; n3H,n6Kstar,n9best indecomposable all bipartitions MI coeff1,2,2; natural products n12/n15/n18/n21 MI0,D121/429/1521/4719; R2/Rphi/RJ/Rfull additive; semigroup predictions2a .04391086445,a+b .028246190992,2b .012581517534,2a+b .050201623217; known DIRECT minima products match exactly. w3 explicitly no subadditivity/lower bound/non-product may beat; w1 confirms n12 beat, so semigroup is product-construction identity NOT lower bound/global optimum. n9 b entangled shear of K6base+L (.04403495 base/.12528616 H product/a+h .10320664), not product; b=.00629 stronger entangled atom. w3 "direct minima are tensor products" valid only for direct products.

## w2 n15 valid sampled no drop
Direct Kstar⊕K9best D429 R2=.028246190992527342(=a+b),Rphi=.8438536249769721,RJ−.032391485443,Rfull.051346895947. All2401 rank1 shears: bestR2 .122611039928597 at s[2,5,0,0],D429,Rphi.8445785984; bestRphi .806262393603 at s[6,4,0,5],D513,R2.21320866211. Direct order singles105+base bestR2 baseline; bestRphi .796292650071 at R2 .245204613428. Witnesses rank5 hitting bad0 all16806; no drop below a+b/no R2/Rphi≤0; no_drop_below_semigroup True,no_nonpositive True.

## w4 n18/n21 no-drop; n21 lower flag rounding artifact
n18 baseline n12best²⊕n6=3a R2 .065866296676264,D1331; 341 twists all no improvement; best=baseline,lower false,negative false. Baseline not known n18 2b .012581517534; known2b lower. n21 tested5=baseline+4 random; best=baseline .05020162321795407 meta baseline; random R2 .845899798–.994600950 high. Reported lower_direct_n21 TRUE is ROUNDING ARTIFACT: best<literal rounded .050201623218 by4.59e−14, but baseline above predicted2a+b using a,b by+8.51e−13 and best=baseline; no non-product/drop/negative; do not cite flag as improvement.

## w5 semi-audit stale; Θ
w5 updated pass TRUE,audit_complete TRUE semi-audit; discrepancies no independent rank/D/hitting/R2 recompute,n21 twist pending at its run. w1 check only early best shear .0496753>2a misses n9bestgap witness (w5 before w1 summary). My independent enumeration reproduces witness; w5 pass not validation. Pod S root absent last check; Pod E not audited; Pod L absent. Valid witness R2 .040429/Rphi .661999 positive far above n9 minima; no R2/Rphi≤0/no below n9/no Θ counterexample; no all-n/Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p44_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p44_receipts.{json,out}, phase44_pods_poll.log.

**Bottom line:** VALID n12 non-product shear witness R2 .040428933615 <2a .043910864451 (indep K12 rank4/hitting2400 bad0,D149; positive R2/Rphi far above n9 minima). Refutes semigroup as lower bound at n12 only; NOT Θ counterexample/no R2/Rphi≤0/no below n9. w3 product identities valid; w2 n15 2401 shears no drop; w4 n18 baseline3a no improvement vs2b; w4 n21 lower flag rounding artifact; w5 semi-audit stale. PodS root/PodL absent; PodE not audited; no complete Θ(C7) proof; corridor unchanged.
