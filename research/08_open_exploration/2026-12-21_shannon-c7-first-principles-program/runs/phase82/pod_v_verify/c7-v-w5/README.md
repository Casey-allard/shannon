# c7-v-w5 (Phase 82) — **SNAPSHOT EVIDENCE ONLY: NO strict lower n24 Rphi below exact additive Decimal100 baseline `1.0993884731217695325` at 04:01:57; no Rφ≤0/no proof/Θ; PodE w1/w2 incomplete → no negative proof.**

## 1. Independently full-audited current n24 baseline D23163

`scripts/audit_p82_n24.py` → `outputs/independent_phase82_n24_candidates.json`; brief K24 = K21(D7721)⊕line(1,2,3):

- **rank8,RREF piv `[0,1,2,3,4,7,11,21]`, brute ALL5,764,800 nonzero hitting bad0, full-kernel MITM D23163, hist sum23163** `{0:1,3:4,4:6,5:12,6:24,7:56,8:88,9:180,10:346,11:500,12:826,13:1214,14:1702,15:2466,16:2868,17:2974,18:3258,19:3100,20:2144,21:1022,22:312,23:56,24:4}`.
- My direct float: **Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.01136990094457184,Rphi1.0993884731217882,R2.684830218285378,RJ.4974200783795286,Rfull−.3869241080500121,H−L2.352277082963618.**
- Brief exact additive Decimal100 **Rphi1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983465607** (~1.0993884731217695325), float range1.0993884731214152–.121775; brief Decimal R2.6848302182853445,RJ.4974200783805323,Rfull−.3869241080500150,H−L2.3522770829636175,Ea8.2594984699623137,target4.8637097913066149,Cfull.011369900944571849,Z10.509473441956600. Brief vs my direct float diffs≤1.1e−12 rounding; **exact Decimal additive is authoritative for strict comparisons**.

## 2. w2 best structural D-changing candidate — valid, NOT record

Pod S w2 `col_shear j=5 +=6*k=22`: K row7 col5 set 5 (`row7=[0,0,0,0,0,5,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]`).

- Independent: **rank8,piv `[0,1,2,3,4,5,7,11]`, brute ALL5764800 bad0, full-kernel MITM D28865, hist sum28865** `{0:1,3:4,4:6,5:8,6:22,7:54,8:82,9:176,10:314,11:492,12:890,13:1398,14:1998,15:2824,16:3842,17:4698,18:4778,19:3836,20:2262,21:910,22:234,23:34,24:2}`.
- Metrics: Z10.509473441956604,Ea8.626146807498943,target5.079615286746621,Cfull.01124279718581794,**Rphi1.1102741140899672**,R2.6977633777676191,RJ.47425991061814177,Rfull−.5915876812177432,H−L2.352277082963618. w2 reported Rphi1.1102741140906307,R2.6977633777668579,RJ.4742599106190122,D28865 diff≤8.7e−13 rounding.
- **Rphi strictly ABOVE exact baseline by +.0108856409682 → NOT lower/not record.** D genuinely changes 23163→28865 (new structural code; piv changed; not gauge). Valid tradeoff: R_J lower/better by −.0231601677614; Rfull more negative/better by −.2046635731677; Cfull lower/better; Z same. But R2,Rphi,Ea,target worse. No Rφ≤0/no negative R2.

## 3. Gauge-equivalent ties — not new records

- w2 rowGL(8,7) D23163 diff_Rphi 0.0; col sign flips D23163 diff_Rphi−1.776e−15; both rank8 tie. w3 rowGL3 valid trials Rphi1.0993884731217696–.7713,D23163; sign flips2 valid ties. w4 baseline perm identity. Same D/hist/metrics within rounding; gauge orbits not new codes/records.
- Non-gauge w3 probes: random full permutations worse1.61938,1.53747; nonzero scalings invalid; replace line block best valid Rphi1.3354708092134278/R2.779676546650748; replace n21 cols best1.535272132974093/R2 1.0175671909060524; column shears5 valid best Rphi1.1073038510491964/R2.6473581832137469 — all worse. w1 `rank_reject5`, `hit_reject53`; w2 structural valid candidates all ≥1.110274 worse.

## 4. No strict lower at snapshot — evidence only

- **w1 random-gauge structural SA (three partial states frozen):** total proposals120,rank_reject5,rank8_evaluated115,hit_reject53,hit_pass62,full_hitting_checks115,hit_tuples_checked662,952,115,D_builds62,stats_evals62,sec188.9. Best all chains baseline **Rphi1.0993884731213397(safe)/.1217918(p36),R2.6848302182847448,RJ.4974200783804106,D23163,rank8,hit all5764800 bad0**; `no_lower_found True`,`Rphi_le0_found False`; chain0 baseline, later restarted chains worse1.48249/1.55159 but globalbest baseline.
- **w2 column ILS:** baseline evaluator Rphi1.0993884731206993,D23163;99 candidates full-hitting evaluated,rank8_pass99,hitting_pass15 (col_shear12,col_random2,block_last3=1),seconds88.3; best structural D28865 Rphi1.110274 worse; **LOWER COUNT0,any_genuine_lower False**.
- **w3 gauge theory:** baseline D23163 rank8,Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376; gauge ties; replacements/shears worse; Iq23.91857551061478,margin1.0472665328937918 ratio21.756254586421782 finite only. w5 early audit PASS baseline at its early time (no w1/w2/w4 candidates yet) superseded by later outputs.
- **w4 independent gauge search complete:** wall145.03s,150 mutation attempts,65 accepted,40 eval_order,checkpoint it25 best1.0993884731213397; best D23163,rank8,`best_hitbad_5764800=0`,**`genuine_below_baseline False`,delta0**; note full-kernel MITM12+12 D rebuild/full hitting/no D-slicing.
- **PodE:** w5 baseline n24 audit present04:01:52; w1 n24lib.py/w2 n24_search_lib.py scripts progressing; **no candidate outputs at snapshot; roots S/E absent our poll04:01:57.** Searches partial/incomplete → **evidence only, NOT negative proof; final state required.**

## 5. Rounding/stale/overflow/transport audit

- Active target CURRENT D23163=K21 D7721⊕line; **not old D22759/old n24 1.1169961080014525**. No stale old factors/D in audited candidate. w2 candidate genuinely D28865,rank8/hitbad0 new structural code.
- Rounding: brief Decimal Rphi vs my direct float diff~1.9e−14; R2 diff3.35e−14; RJ diff−1.0e−12; Rfull diff2.9e−15; other metrics ≤1e−15. w1 safe/p36, w2 evaluator, w3/w4 all baseline within rounding. Candidate Rphi worse by +.0108856, far beyond rounding. No false lower.
- Full-kernel MITM12+12 D rebuild + independent brute ALL5764800 for baseline and w2 candidate; D/hist sums exact; **no D-slicing/shrunken transport/Phase78 fake shears**; Python ints safe, no int64 overflow. Rejected rank/hitting failures not treated as records; no negative Rphi≤0/no negative R₂ at records/no proof/Θ; Rφ sole live relaxation all-n unproved; R₂ positivity refuted Phase46/47 remains; corridor unchanged; α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(Q_H²)=21; θ open; **n2 global OPEN**; no Pod T; no pycache/npy from me (PodE worker own pycache in its scripts scope noted).

## Records

**n24 CURRENT D23163 exact additive Decimal100 Rphi1.0993884731217695325,float range1.0993884731214152–.121775,rank8,piv[0,1,2,3,4,7,11,21],hit5764800bad0 — unchanged.** w2 D28865 Rphi1.110274 worse not record. n21 CURRENT D7721 `.9468978101681209–.3643`; n27 `1.2437452145094772` D84931; n33 `1.5059860904577344` D1,181,313; n36 `1.6343827662191055` D4,346,923; n39 `1.7670465138281628`; n42 `1.8937956203362614`; n45 `2.0462862832899127`; n48best `2.1906430246776196` D655,752,251; n18 `.8201487036600299` D2069; n15 `.6874849560509868` D563; n12 `.5590882802896155` D153; n9 `.429682791149` lower absolute; all positive. Phase79-81 records/orders unchanged; no new n24 lower → no new propagation. **Entry count 9. No complete proof; no corridor movement.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p82_n24.py`,
`scripts/verify_lib_ref.py`, `outputs/independent_phase82_n24_candidates.json`,
`outputs/verify_p82_n24_candidates_output.txt`,
`outputs/independent_phase82_lattice_reference.json`,
`outputs/prior_art_phase82.txt`, `outputs/final_sha256.txt`.
Pinned env; only in-scope writes; no git/installs/pycache/npy from me.
