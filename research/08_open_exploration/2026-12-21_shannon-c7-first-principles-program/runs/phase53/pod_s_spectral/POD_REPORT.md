# Pod S — POD_REPORT (Phase 53)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-228` |
| Phase | 53 — n21 extensions/shears from n18 records; local orders; Rphi |
| Write scope | `runs/phase53/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-53 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**No Rphi below n12 D141 record .5692533082091198 and no Rphi≤0 counterexample; no n21 point below n18 best .8593655822778619.** Best n21 candidate is additive product **D141⊕n9bestRphi: Rphi .9989360993582488, D5781, R2 .6030407233324804, Rfull−.094446291859558, per-symbol .047568385684** (lower per-symbol than n18best .047742532, higher absolute). Sampled n21 shears from D141-based n18 records (w2 97/66 evals) did not improve s0 additive baselines; w4 completed only s0 baselines (zero nonzero shears before code bug); w1 no output. Full117649 effective n21 shears open.

## w3 structure/theory: n21 additive and shear family
n21 18+3: K21=[K18_i|φ_i]i1..6+[0¹⁸|L3], L3=(1,2,3), D3∩L⊥={0,±v}, v=(1,1,6),u³; effective s=v·φ∈K18*=F7⁶, **117649 shears**. D21(s)={(d18,0):d18∈D18}∪{(d18,+v):f=−s}∪{(d18,−v):f=s}, f=d18·K18 rows. s0 product MI(18|3)=0; nonzero s first18 rank6,last3 rank2,k7 ⇒ MI=ln7.
| product | Rphi | R2 | Rfull | D | per-symbol |
|---|---:|---:|---:|---:|---:|
| **D141⊕n9bestRphi** | **.9989360993582488** | .6030407233324804 | −.094446291859558 | **5781** | **.047568385684** |
| n18best⊕H3 | 1.0118562452315119 | .604154186391654 | −.013037673952462817 | 5043 | .048183630725 |
| D141⊕K6min⊕H3 | 1.0185913754967721 | .5947952367196532 | .08212047282792719 | 4653 | .048504351214 |
| n18split⊕H3 | 1.0267252970700724 | .5853428689466532 | .19645178392668639 | 3807 | .048891680813 |
Group factorization: n9bestRphi² D9all groups343,counts39–64,f0=41; count(sA,sB)=product; D18base1681; D21=1681+2·countA·countB, min4723,max9873,s0=5043. D141⊗K6min D18base1551=141·11,s0 D4653,generic larger. Per-symbol Rphi n9bestRphi .047742532,D141 .047437776,n18best .047742532,n18D141 .048116706,n18split .048568591. **Gains needed:** beat n18 overall .859365582278: from D141⊕n9bestRphi need .139570517081 (13.97%) (per-symbol <.04092217 vs .04756839); from n18best⊕H3 .152490662954 (15.07%); from D141+K6min⊕H3 .159225793219 (15.63%). Beat D141 absolute .569253308209: from best additive need .429682791149 (43.01%); from n18best⊕H3 .442602937 (43.74%); per-level <.027107 vs .04757. Observed n18 shear gain s5=2 only .008134 (0.93%); 14–15%/43% drops far larger; no theorem impossible. Docs present.

## w2 n21 sampled shears from D141-based n18 records
- **D141⊕K6min⊕H3:** K21 rows=(K18_i|s_i e1)i1..6+(0_18|L3), s∈F7⁶. **s0: D4653,Rphi1.0185913755017753,R2 .5947952367195848,RJ .4954854610518762,Rfull .08212047282792811,Ea6.346920952313383,target3.7374644105426595,Cfull.021936905378639963**; equals additive .866100712543+.152490662954 within~5e−15. **97 evals (12.8s:37 sparse support≤1+60 random s+hill single-coordinate checks): no shear lowered Rphi; best stays s0.** No n21 below additive1.0185914/no<.569253/no≤0.
- D141⊕K6star⊕H3: D4653,Rphi1.049938549618259,R2.4535875547449728,RJ.3291963216421192,Rfull.08212047282792811;66 evals best s0 unchanged.
- D141⊕K6bestR2⊕H3: D4653,Rphi1.049166021341,R2.444795878995,RJ.338025526258,Rfull.08212047282792811;66 evals best s0.
- D141⊕two_lines baseline D3807,Rphi1.026725297061,R2.585342868947; samples still running at wrap; n9phi² not started before wrap.
- Witness `02_witness.json`: full7×21 rows primary s0 = D141 K12 rows1–4+K6min rows5–6+L3 row7; **rank7,hitting all823542 nonzero/0bad,D4653.** Coverage primary97,others66; not exhaustive117649; no local order/permutation; no general twists beyond s_i e1; docs/README/submission present.

## w4 independent n21 evaluator (partial; bug)
Implemented block-syndrome evaluator; **only s0 baselines for two bases completed before third-base block-lookup bug aborted script; ZERO nonzero n21 shears completed.** Partial output `01_n21_shears_partial.json`. n9phi²⊕line s0: D5043,Rphi1.011856245251924,R2.6041541863916176,RJ.4865103573636671,Rfull−.013037673952462026,E6.566823679618614,target3.866956903557718,Cfull.02119649948424905 (matches w3). D141⊕K6min⊕line s0: D4653,Rphi1.0185913755041502,R2.5947952367193841,RJ.49548546105156444,Rfull.08212047282792811 (matches w2). No nonzero shear completed; no n21 below .998936/.859365; no Rphi≤0. Bug unpatched at wrap; docs present.

## w1 n21 broad parallel scan (3354/117649; docs present)
From n18 best n9bestRphi²: D18=41²=1681; D9 syndrome kernel preimage41, counts39–64; factored D21=1681+2·c(sA)·c(sB), sampled D4723–9873. **Evaluated3354 unique s∈F7⁶ in114.32s on8 forked CPUs: s0,30 coordinate directions,all729 {0,±1}⁶,block-diagonal families(~1372),1100 random+500 sparse random. Full117649 not completed.** **Best sampled s0 baseline: D5043,Rphi1.011856245252067,R2.604154186391844,RJ.486510357364016,Rfull−.013037673952462,Ea6.566823679618614,target3.866956903557718,Cfull.021196499484249; matches additive n18best×H3 within~2e−11.** Best sampled R2 .539781145691350 at s=[0,0,0,1,4,5],D5945,Rphi1.098003548235195 (higher). No sampled shear lower than s0; none below n21 best .998936099358/n18 .859365582278/n12 .569253308209; no Rphi≤0. Best K21 witness s0 product n9bestRphi²⊗H3 rank7; all7^7=823543 coeffs checked:823542 nonzero,hitting_bad0,D5043. Coverage3354/117649; no local orders/perms/L variants; README/submission/outputs present.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true** updated with w1 completed broad scan: w2 docs/witness present primary rank7/hitting823542 bad0; w4 baseline-only zero nonzero shears; w3 additive best .998936099,D5781; w1 broad3354/117649 audited; partial coverage flagged; no n21 candidate below n18 best .859365582278, n12 .5692533082091198, or Rphi≤0; semi-audit only no full independent D-trie recompute. w1/w2/w3/w4 docs present. w1 evaluated3354/117649 shears best s0 baseline1.011856245252067 no lower; rank7/hitting823542 bad0. **Open:** no Rphi below .5692533082091198/no Rphi≤0; no n21 point below n18 best .859365582278; best n21 additive .998936099358,D5781; w2 sampled97/66 evals no improve; w4 zero nonzero shears bug; w1 evaluated3354/117649 only; full117649 n21 shears untested; no local orders/general twists; no structural lower bound; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged.

Files: PHASE53_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n21_from_bestn18/ (INCOMPLETE),
w2_n21_D141_family/, w3_structure/, w4_independent_n21/, w5_phase53_audit/.
