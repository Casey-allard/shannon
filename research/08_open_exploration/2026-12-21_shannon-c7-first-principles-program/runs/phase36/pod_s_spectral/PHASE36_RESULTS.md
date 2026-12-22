# Pod S — PHASE 36 RESULTS (task-177, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase36/pod_s_spectral/`. **Status:** Phase-36 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** construct/optimize 7D hitting subspaces at n21; evaluate R2/R_phi;
seek minima/counterexample.

**VERDICT: NO R2≤0 or R_phi≤0 at n21; NO drop below n9 R2 .006290758767.**
Lowest n21 R2 found = **.050201623217962066** at two direct sums
**n12bestR2⊕n9bestR2** (D4719) and **n15bestR2⊕n6bestR2** (D4719) (w1; w3
agrees); still above n18 direct best .012581517534 and n9 .006290758767.
Lowest n21 R_phi found = **1.0539522456709673** at w2 shear key
n6bestR2⊕n9bestRphi⊕line, s=[0,0,0,0,0,5], D4961, R2=.4553617098266982
(positive); lower than direct seven-lines R_phi1.067434640676 and other
directs; w1 order scan lowers AB Rphi to1.115165026 and C to1.164610847.
Best **sheared** R2=.12126817400090761 (w2 key n6bestR2⊕n9bestR2⊕line,
s=[1,5,0,0,0,0],D4563,Rphi1.157844119309,RJ.040227680418,Rfull+.067322318160)
— drops from split .190748613170 but is above direct best .050201623218 and
n9 .006290759. No n21 shear beat direct R2; no counterexample. n21 dim7=n/3
tight; |K|=7^7=823543 (823542 nonzero), hitting verification 0 bad for w1
direct sums; |K⊥|=7^14; H−L21=14ln7−21lnθ=2.058242447593166. w4_n21_search completed just after w5 re-audit: outputs/02_search21.json,03_final_check.json/README/submission; 363 shears over3 K18 bases, no R2 improvement over s=0 baseline, direct n12bestR2⊕n9bestR2 R2 .050201623218 verified with full7×21 rows/hitting all823542 nonzero; best shear Rphi1.053952245685 at s[0,0,0,0,0,2],D4961,R2.455361709826. w5 re-audit still pass:false,audit_complete:false,core_checks_pass:true only because w4 outputs appeared after its audit; w5 otherwise verified AB direct and w1/w2/w3 outputs numerically. w1/w2/w3/w4 outputs now complete; w4 not audited by w5 (lead/root may audit; w4 self-verified hitting all823542). All float64 finite sums/DP; no exact/interval
certificate; no all-n proof.

---

## 1. Direct sums n21 (w1,w3,w5)

Bases: n9bestR2 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]];
n12bestR2=K*⊕K* order-min (Phase29/34 w4 rows/order); n15best=n6bestR2⊕n9bestR2;
n6bestR2 Phase27 w2 orbit5 R2-min order rows_order [[0,1],[1,2],[0,2],[1,0],[2,5],
[3,3]] → v1=[0,1,0,1,2,3],v2=[1,2,2,0,5,3]; L3=(1,2,3).
All w1 bases: |K|=823543 (823542 nonzero), hitting{3,4}0 bad,K∩B21={0},
|K⊥|7^14 exact P21; H−L21=2.058242447593166.
| construction | D | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| AB n9bestR2²⊕L3 |4563|6.366735874203|3.749132677079|.021563882767|+.039606070889|.093832728623|1.185353812532|+.087602780826|
| C n12bestR2⊕n9bestR2 |4719|6.342027070757? |—|—|−.015467806188|**.050201623218**|1.171275675179|+.099518007026|
| D n15best⊕n6bestR2 |4719|6.342027070757? |—|—|−.029714103487|**.050201623218**|1.171275675179|+.099518007026|
| E seven_lines |2187|5.349735590|3.150155913|.017493293|+.568758477621|.568758477621|1.067434640676|+.568758477621|
(For C/D w1 JSON gives Ea6.34202707075748,Rfull.099518007025888; R2/Rphi/Rfull same; R_J differs due different block decompositions. Note w1 closing table typo for AB target/Cfull—JSON/w5 verified target3.7491326770793356,Cfull.02156388276735531,Ea6.3667358742026465 are authoritative.)
AB R2=.01258151753420744+.08125121108865302; Rphi=1.032863149578008+.1524906629536505;
RJ=−.04164514019953458+.08125121108865302=.03960607088911844 (w5/w1);
Rfull=.00635156973758777+.08125121108865302=.08760278082624079 (w1 JSON .0876027808262414; assignment's .250105203 used 3×line and is inconsistent with one L3 block). C R2=.04391086445084014+.006290758767102833=.05020162321794297; D R2=.028246190992525122+.02195543222542029=.05020162321794541. E seven lines=7×(.08125121108865302 R2/RJ/Rfull,.1524906629536505 Rphi). AB n9bestR2²=L3 gives same as n18bestR2⊕L3.

**w1 order/interleaving scan (sampled: block-interleavings +random full perms+random swap probes; ~17 eval/base, not exhaustive):**
AB n9bestR2²⊕L3 min R2 .093832729 (no drop), min Rphi **1.115165026**, min RJ .039606071,Rfull invariant .087602781; C n12bestR2⊕n9bestR2 min R2 .050201623(no drop), min Rphi **1.164610847**,min RJ−.015467806,Rfull .099518007; D n15best⊕n6bestR2 min R2 .050201623(no drop), min Rphi1.171275675,min RJ−.029714103,Rfull .099518007. No R2/Rphi≤0.

## 2. n21 shear extensions of n18 6D (w2 complete search; D-trie)

Construction K18 hitting dim6 (basis v_i i=1..6), rows (v_i|φ_i), row7=(0_18|L),
L=(1,2,3); any φ:K18→F7³ gives hitting K21 (k≠0 hits first18; k=0,t≠0 tL hits
last3). **Effective reduction:** D3∩L⊥={0,±v},v=(1,1,6) ⇒ D21/weights/
R2/Rphi depend only on **s_i=φ_i·v∈F7,i=1..6 (F7^6=117,649 effective s)**;
φ_i=(s_i,0,0) realizes. w2 five K18 keys; **926 evaluations total** (303+244+
107+165+107; sparse support≤1+random+hillclimb; not exhaustive117649 s/key).
| K18 key | baseline R2 (D) | baseline Rphi | best shear R2 (s,D) | best shear Rphi (s,D) |
|---|---:|---:|---|---|
| n9bestR2⊕n9bestR2 | .093832728623 (4563) | 1.185353812536 | .093832728623 baseline ([0,0,0,0,0,0],4563) | **1.137264688178** ([6,1,1,0,6,4],D8129) |
| n6bestR2⊕n9bestRphi⊕line | .445909342054 (4059) | 1.062086167230 | **.376428902885** ([1,5,0,0,0,0],D4797) | **1.053952245671** ([0,0,0,0,0,5],D4961) |
| n9bestR2⊕n9bestRphi | .348993457507 (4797) | 1.098605028883 | .348993457507 baseline | 1.076095348238 ([0,0,1,0,0,0],D6355) |
| n6bestR2⊕n9bestR2⊕line | .190748613170 (3861) | 1.148834950882 | **.121268174001** ([1,5,0,0,0,0],D4563) | 1.126325270237 ([0,0,0,0,1,0],D5115) |
| n9leadK6line⊕n9Kstarline | .464754214267 (3861) | 1.114486617889 | .464754214267 baseline | 1.106352696330 ([0,0,2,0,0,0],D4719) |
Global best shear R2 **.12126817400090761** key4 s[1,5,0,0,0,0]: D4563,Rphi
1.1578441193088391,RJ .04022768041768199,Rfull +.06732231815970602 (witness
rows in w2 outputs/02_search_shears.json). Global best Rphi
**1.0539522456709673** key2 s[0,0,0,0,0,5]: D4961,R2 .4553617098266982,Rphi
1.0539522456709673,RJ .3369516772443837,Rfull +.04919777963653571. Other best
values: key1 best Rphi1.137264688178 s[6,1,1,0,6,4] D8129,R2 .28954268063566513,
RJ .13605887732475708,Rfull−.37633848329433883,Ea7.243353464314716,
Cfull.02046577066261795,target4.265339995449253; key1 best Rfull
−.5497085626609834 s[6,0,2,5,4,6] D9451,R2 .5060146728847164,Rphi1.3035099869655529;
key2 best Rfull−.5402672656885183 s[4,1,0,5,3,6] D10057; key3 best Rfull
−.5865631453640505 s[0,3,3,3,0,5] D9663; key4 best Rfull−.46827564495622864
s[4,6,0,6,1,6] D9351; key5 best Rfull−.4634066816375677 s[2,0,4,5,3,2] D9479.
Some shears have negative RJ/Rfull (known failures; not R2/Rphi). **No
R2≤0/Rphi≤0; no shear lowered R2 below direct best .050201623218; best
shear R2 .121268 > direct; best shear Rphi1.053952 < direct seven-lines
1.067435.** w2 witnesses full7×21 rows/hitting verified by w2 only; w5 did
not audit w2 outputs. D sizes grew from baselines3861–4797 to max10057 among
best metrics; random full shears larger.

## 3. Theory (w3)

n21 dim7=n/3 tight (Alon–Füredi); hitting K⊂A21; uniform K⊥ exact P21 u1
minimizer; H−L21=14ln7−21lnθ=2.058242447593.
**18+3 shear theorem:** K18 hitting dim6,L=<ℓ> hitting line F7³, any linear
φ:K18→F7³: K21={(k,φ(k)+tℓ)} dim7 hitting for every φ; verified on six
direct-sum lines K18 with3 random φ: 823542 nonzero0 violations each.
Distinct K21 shears modulo L-valued φ: dim18−6=12 ⇒7^12=13,841,287,201.
**Effective s∈Hom(K18,F7),7^6=117649:** D3∩L⊥={0,±v},v=(1,1,6),v·L=0;
d3=0→d18∈D18∩K18⊥; d3=+v→d18·k=−s(k); d3=−v→d18·k=+s(k); each s has7^6
φ-fibers identical metrics. General block-triangular hitting theorem.
n9 shear lesson R2 .125286164→.006290759 (95%),Rphi .483797850→.516431575;
n18 shear Phase34 .109497402→.040016963 (63.5%) still above n18 direct best
.012581517534; n21 split .093832729, a similar63.5% drop would be≈.0342
(speculative; w2 best shear .121268 actually higher than split for
n9best² key; other key best .376 from .4459) — no n21 shear below direct/n9.
R2≤Rphi; support types fixed4, probabilities crystal-specific; finite-state/
KKT barriers Phase35; no all-n proof.

## 4. Audit/unfinished

w5 re-audit: **pass:false,audit_complete:false,core_checks_pass:true**
(only pending w4 outputs); independently verified n9 calibration and direct
n9bestR2²⊕L3 D4563:
Ea6.3667358742026465,target3.7491326770793356,Cfull.021563882767355307,
R2=.09383272862285219,Rphi1.1853538125316718,RJ.03960607088891921,
Rfull.0876027808262414,H−L21=2.058242447593166; no w2/w4 outputs at audit
time; w5 re-audit then verified w1 direct sums/order scans and w2 five-key
shears (numeric, not fully re-evaluated) and w3 theory; only w4 outputs remain
missing so audit stays incomplete/pass:false. w2 witnesses full7×21 rows
hitting verified by w2 only; lead/root may audit.
w1 closing table typo (AB target/Cfull) flagged; use JSON/w5 verified values.
w4_n21_search only scripts at finalization (process running/no outputs);
fallback? no README created; not used. w2 has outputs search JSON/log (README/
submission maybe pending); w1/w3 complete docs; lead/root may audit w2 witnesses.

## 5. Status/gaps

**Established:** no n21 R2/Rphi≤0; lowest n21 R2 .050201623218 at direct
n12bestR2⊕n9bestR2 and n15bestR2⊕n6bestR2; lowest n21 Rphi1.053952245671 w2
shear key2 (below seven-lines1.067434641); best sheared R2 .121268174001
above direct; w1 order scan lowers Rphi only (AB1.115165026,C1.164610847)
R2 unchanged; w3 theory shear/effective s; w4 outputs absent. **Open:** w4
independent search absent; w5 final audit absent; w2 search only926 evals not
exhaustive117649 s/key nor other K18/twists/random greedy; no n21 R2 drop
below n9 .006290758767/no negative; all float64/no exact cert/no all-n proof;
corridor unchanged.

## 6. Files
`PHASE36_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`; `w1_n21_direct/` (complete direct/
order), `w2_n21_shears/` (complete search outputs; README/submission if
present), `w3_n21_theory/` (complete), `w4_n21_search/` (INCOMPLETE no outputs),
`w5_phase36_audit/` (early audit pass:false).
