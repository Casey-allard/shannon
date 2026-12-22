# PHASE100_VERIFICATION — Pod V FINAL AUDIT: literal ambient H_B bound FALSE; corrected restricted hyperplane certificate proven; effective rank≤1 gap OPEN; no actual rate counterexample

**Campaign:**2026-12-21_shannon-c7-first-principles-program · Phase100 · Goal round98 · Pod V lead c7-pod-v. Writes runs/phase100/pod_v_verify only.

## 0. HEADLINE

- **Literal ambient claim `H_B=max_{a∉rowspace(K_B)}P_B(a·y=0)≤H_thr` is FALSE for all three B.** Exact support-annihilator counterexamples give H_B=1. These are degenerate on D_B support and are **not** actual rate/map counterexamples.
- **Corrected restricted bound is proven and stronger late-w4 packing certifies H_W below both thresholds:**for every ℓ nonzero on W=span(D_B),w2 forced/residual outside>Bmax=.004995645777792601;w4 verified disjoint spanning bases yield H_W≤.9144892994126577(n21),.9154978649200198(n24new),.9314986586132632(n30new),below H_thr21≈.98946 and H_thr12≈.931824. Restricted only—not literal ambient H.
- **No-go proven for the hyperplane case U(W)⊄span(t*) with outer A=n21:**choose β(t*)=0 with a=βU nonzero on W;O>Bmax implies gain drop<δp*,so cannot beat γ21. Outer A=n12 is impossible even ideally.
- **OPEN gap:**U(W)⊆span(t*) i.e. effective rank≤1 scalar maps ℓ:W→F7. Ambient rank≥2 or rank(U|_V)≥2 does not exclude this. P1max searches below p* are search-only,not proof.
- **No actual map/rate/p>p* counterexample,no improved record,no candidate K/RREF/rank/D/hit/Decimal found.** Baselineγ21,p* unchanged. Recurrence-only,NOT−lnα/capacity/Θ.

## 1. Literal H_B is false: support-annihilator witnesses

D_B code support spans W=span_F7(D_B) strictly smaller than V=ker K_B:

|B|rank K_B|dim V|rank W=span D_B|deficiency|witness a|
|---|---:|---:|---:|---:|---|
|n21|7|14|13|1|`[0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]`|
|n24new|8|16|14|2|`[6,1,0,…,0]` length24|
|n30new|10|20|19|1|`[0,0,0,0,0,1,0,0,0,0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]`|

For each witness:support dot a=0 on every D_B row, a∉rowspace(K_B),rank(K_B∪{a})>rankK_B,so P_B(a·y=0)=1>H_thr. PodV w1 and w5 independently verified D unique/kernelzero/witness. PodS w4 `.90908101997` is max over nonzero residual functionals on W;it omits annihilator(W). Any theorem must require ℓ nonzero on W,or separately handle U(W)⊆span(t*).

These witnesses are degenerate on D_B:they do not produce actual rank-2 action on the support or a rate gain. They refute only the unqualified ambient bound.

## 2. Rigorous restricted hyperplane bounds

Direct gain budget is sharper than H_thr:δ=.000595336259903839,μ=.05588606702368182,p*=.5260475418008435,

\[B_{\max}=rac{\delta(1-p^*)}{\delta+\mu}=0.004995645777792601,\qquad H_{m crit}=1-B_{\max}=0.9950043542222073.\]

Every nonzero functional ℓ on W has outside mass **O>Bmax**,proven by exact forced-low-weight-row/residual enumeration certificates:

- **n21** D=7,721,W rank13:weights0,3,4,5,6 forced robustly;forced rank11;residual dim2;all48 nonzero residual functionals enumerated;minimum outside `.09091898002647505>Bmax`. w2 independent Decimal certificate.
- **n24new** D=22,755,W rank14:weights0,3,4,5,6 forced;residual dim2;48 enumerated;minimum outside `.09091898002647505>Bmax`. w2 independent.
- **n30new** D=355,543,W rank19:weights0,3,4,5 forced;weight6 group30 may miss at most3;branching146;w1 evaluates348,342 nonzero/projective58,057 functionals with48 nonzero/8 projective surviving weight7 budget;observed minimum outside `.09091898002647508>Bmax`. w2 independent branch enumeration finds zero survivors outside≤Bmax,`rigorous_forced_and_branch:True`. PodS w1/w4 independent certificates agree on146 branches/min value.

**Stronger late w4 independent certificate:**verified disjoint spanning-basis packing over the full restricted W gives m_B=lower bound P(a·y≠0) and H_W upper bounds: n21 420 bases/5460 rows,m_B=.0855107005873423,H_W≤.9144892994126577;n24new1336 bases/18704 rows,m_B=.0845021350799801,H_W≤.9154978649200198;n30new3983 bases/75677 rows,m_B=.0685013413867368,H_W≤.9314986586132632. Every basis rows F7-independent full rank=dimW,all rows globally disjoint,recomputed pair masses match certificate to≤6.5e−15. These are below **both** outer thresholds n21≈.98946 and n12≈.931824 (n30 margin .0003256). Direct gain upper δ_A−(δ_A+μ_A)m_B all six negative:outer n21 Bn21/n24/n30 −.0042344281/−.0041774629/−.0032737156;outer n12 −.0009031364/−.0008505911/−.0000169639. This strengthens the forced-residual outside>Bmax proof;it still applies only to a nonzero on W,NOT literal ambient H or U(W)⊆span(t*).

## 3. Proven hyperplane no-go fragment

For outer A=n21,if **U(W)⊄span(t*)**,there exists β∈F7^{rA} with β(t*)=0 and a=β∘U nonzero on W (separate span(t*) from an image vector not in it). Let O=Pr(a·y≠0). Whenever a·y≠0,Uy∉span(t*),so target lies outside {0,±t*} and its loss≥μ;also Pr(Uy∈±t*)≤1−O. Therefore

\[R_0-	ext{cost}\le \delta(1-O)-\mu O<\delta p^*\]

whenever O>Bmax. The certificate proves this for every nonzero a on W,so the entire hyperplane case is ruled out for any U with U(W)⊄span(t*). Outer A=n12 cannot beat γ21 even ideally:Rmin12/12=.04629469875>γ21.

**INDEPENDENT LEAD AUDIT OF w4 CERTIFICATE (new,closes w5 late-audit gap):**`lead/scripts/audit_w4_disjoint_cert.py` (pinned env exit0) independently parsed the three certificate binaries and raw D arrays **without reusing w4 verifier code or any PodE c21 DFS/normalization**. It recomputed:all indices in range,rows globally distinct(5460/18704/75677),every basis F7 rank=13/14/19 with zero bad;weights/hist/Z match authoritative;minpair stored vs recomputed maxdiff1.14e−16/6.04e−16/6.50e−15;sums m_B=.08551070058734231/.08450213507998011/.06850134138673679,H_W upper .9144892994126577/.9154978649200198/.9314986586132632;raw D24new/D30new match references mod7 diff0,D21 weight hist/Z match authoritative K21 MITM construction. Independent gain arithmetic all6 strictly negative. Result `lead/outputs/independent_w4_cert_recompute.json` sha256`03a4d441136df7682e350d293afda213e6cc16c3cce6e32c5ab439f2b108c292`. **Reasoning checked:**each spanning basis detects any a nonzero on W in at least one row;basis row sets disjoint ⇒ detection events disjoint ⇒ P(a·y≠0)≥Σ_bases min_row pair mass=m_B. **Verdict:w4 disjoint-basis certificate VALID,independent of invalid PodE c21 DFS.** w5’s own final predates w4 final and did not audit it;this lead recomputation closes that evidence gap (not attributed to w5). Restricted nonzero-on-W only.

**This is conditional on U(W)⊄span(t*)**;it is not a theorem for all ambient rank≥2 maps.

## 4. Open gap: effective rank≤1 / U(W)⊆span(t*)

Block rank K_new=rA+rB regardless of U;dim U(W)≤1 does not bound ambient rank U or necessarily rank(U|_V),because W can be a strict subspace and U may act on a complement. If U(W)⊆span(t*),then on the actual D_B support Uy=ℓ(y)t* for one scalar functional ℓ:W→F7. The outside-nonzero bound does not exclude ℓ=±1 because those are good cosets. One needs a rigorous bound on P(ℓ=±1) or expected gain,including losses at ±2/±3 values.

Current P1max=Pr(v·y∈±1) best search values:

|B|best P1|p*|gap|
|---|---:|---:|---:|
|n21|.4968534945908336|.5260475418008436|.02919|
|n24new|.49845663482408276|.5260475418008436|.02759|
|n30new|.5101904411334426|.5260475418008436|.01586|

All below p*,but these are stochastic/finite search evidence (n30 only369 evaluations),not an exhaustive proof for arbitrary ℓ. Random/hillclimb rank≥2 U samples all negative. No actual U,ℓ,candidate or rate counterexample was verified. This gap remains OPEN.

PodS root headline should be read with this effective-rank qualification;PodV audit does not endorse an unrestricted ambient-rank≥2 no-go.

## 5. Worker finals / ledger

**Live ledger:19 counted entries,0 solution claims.** Classes `{'VALID_FRAGMENT': 12, 'OPEN': 3, 'PRIOR_ART': 1, 'OVERCLAIM': 1, 'PROVED_FRAGMENT': 1, 'OTHER': 1}`. Lead6(5 original+independent w4 certificate recomputation)+w1 raw0 narrative/receipts+w2 final4+w3 actual0(reported relay9 files absent poll)+w4 final5+w5 final4 =19 counted.

- **c7-v-w1**:raw_count=0,live=0,submission_sha256=4b46a08fd99ac44b451212a3a8ce7a8dfbc5ed45d7a1da4461f35af7feaa7147,README_sha256=af198805d317aec3a960ef57869cca8aedbab1e7151d8f26f8346efef0c4f99f. FINAL raw0 narrative/receipts. submission48,550bytes sha2564b46a08fd99ac44b451212a3a8ce7a8dfbc5ed45d7a1da4461f35af7feaa7147;READMEaf198805d317aec3a960ef57869cca8aedbab1e7151d8f26f8346efef0c4f99f;191files/entries186hashed0mismatch,manifest32097ba8…,selftest/claimauditPASS. Independently finds literal ambient H_B=1 support-annihilator witnesses all3B; validates restricted nonzero-W outside>Bmax certificates n21/n24/n30;correctly scopes hyperplane proof to U(W)⊄span(t*),flags effective rank≤1 gap;finite P1 searches only.
- **c7-v-w2**:raw_count=4,live=4,submission_sha256=08cdeba9961690fded767471bc66e1c06fbb79d8e23ed6a78a7c4b9c993ae90f,README_sha256=bbce1e53a0cfedbf293e63dbd81e26a80b062be4ed077947549399e6334fad3e. No Phase100 submission persisted our poll(count0). Substantive independent certificate `outputs/phase100_hyperplane_certificate_own.json` exists/audited:Decimal Bmax.0049956457777766,forced-weight/residual enumeration n21 resdim2/48 minoutside.09091898;n24 same;n30branch146/zero candidates outside≤Bmax,r rigorous true all3. Also finite P1max searches best belowp*,search-only.
- **c7-v-w3**:raw_count=0,live=0,submission_sha256=None,README_sha256=None. Reported FINAL theory/relay9 entries hash2c55039b…/README771b55d8…but files absent shared poll,counted0. Independent linear algebra caught ambient rank gap/block rank invariant and confirms restricted proof only if U(W) not⊆span(t*);relay no actual independent receipt.
- **c7-v-w4**:raw_count=5,live=5,submission_sha256=17125e1f907188a98f7a933f80fa9ad5d5e6a6104b548246fa269c5802f0263f,README_sha256=b99c58abfbd1395b228ed060c5e3642289c2a03a539899f8b0aa12fb484f4697. FINAL actual5 entries S100-01..04+ALL100-01 (persisted late). submission sha25617125e1f907188a98f7a933f80fa9ad5d5e6a6104b548246fa269c5802f0263f;READMEb99c58abfbd1395b228ed060c5e3642289c2a03a539899f8b0aa12fb484f4697. Independent verified disjoint spanning-basis packing over W: n21 420 bases m_B.0855107005873423,H≤.9144892994126577;n24new1336 bases m_B.0845021350799801,H≤.9154978649200198;n30new3983 bases m_B.0685013413867368,H≤.9314986586132632. Every basis full rank=dimW,rows globally disjoint,pair masses recomputed≤6.5e−15. Restricted H below both Hthr;direct six no-gain gain bounds allnegative. Correctly scopes nonzero-on-W,explicit effective rank≤1 gap;no actual candidate.
- **c7-v-w5**:raw_count=4,live=4,submission_sha256=6e6ddc98adcf572f04c435824e10982dcf4efda4649252fd11c5b26773a033e6,README_sha256=4eaa690b475e230152fb154df3c45cdd2c5cc4578c4bc8a2f9c9c2b9330fb053. FINAL actual4 entries (predates w4 late final;w5 itself did not audit w4 late disjoint certificate—lead independent recomputation above closes that gap). submission13,630bytes sha2566e6ddc98adcf572f04c435824e10982dcf4efda4649252fd11c5b26773a033e6;README4eaa690b475e230152fb154df3c45cdd2c5cc4578c4bc8a2f9c9c2b9330fb053. Independent audit confirms D unique/kernelzero,span ranks13/14/19,witness a dotD0/nonrowspace/P0=1;restricted nonzero-W certificate strong enough via direct gain budget;explicit open effective rank≤1 gap;honest no rate counterexample.

## 6. Open status

Baselineγ21=.045075458809145327895…,p*=.5260475418008435153 unchanged;no verified rate improvement/new record/no actual map counterexample. Recurrence-only NOT−lnα/capacity/Θ;finite no global proof/noTheta. Rφ positive sole live positive relaxation unproved;R₂ positivity dead finite;corridor unchanged `3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954`;α(C7⁴)=108 never upper authority108–112 Lean114;n2 OPEN.