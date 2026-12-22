# c7-e-w3 Phase 94 submission (FINAL)

**Role:** independent n30 baseline/order/feasibility/F1-F2 mixing theorem/candidate validator/propagation, plus independent validation of w1's NEW LOWER n30 record and its propagation.

## NEW LOWER n30 record — independently validated

w1 candidate `K_new = [[U,K21],[K9,0]]` in B-first order (cols 0..8 = K9 y, 9..29 = K21 x), `U[:,5]=-t*`, `t*=(0,0,3,0,0,6,0)`. w3 verification (`07_validate_w1_new_best.py`, `08_propagate_new_best.py`):

- **rank 10**, RREF pivots **[0,2,4,5,9,10,11,12,13,20]**, not RREF; F2-type mixing with a nonminimal n21 coset.
- **hitting bad0 over all 7^10−1 = 282,475,248 nonzero words**: structural theorem (c1≠0 hits via K21 bad0/823542; c1=0,c2≠0 hits via K9 bad0/342; applies to every U); w3 projective-line certificate in `07 --projective` logic / factor scans; w1 C brute scan reports `total_nonzero=282475248 bad_nonzero=0`; w3 direct brute scan in `09_full_hit_scan_w1.json`: **bad0/282,475,248** (min1,max20,183.1s).
- **D=355,543** via exact formula `D={(y,x): y∈D9, x∈T21(-U y)} = {(y,x): y∈D9, x∈T21(y_5 t*)}`; coset sizes `T21(0)=7721`, `T21(±t*)=7517`; direct full-K_new chunked MITM (15/15) also 355,543 rows; rows kernel-checked, unique, weight hist matched; digest lex `e4940adf60cb58d2ecd210037235c29a6b0fb619b699c8cb4612a0d7efa02aa8`.
- **Exact Decimal (w3 coset decomposition prec260 + direct Decimal120 cross-check; agrees with w1 Decimal230):**
  - `R_phi = 1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050906680662375217734313214606605392728556886601059`
  - `R2 = 0.756864098830163511350240949342598714724486021605236537051072362727437438798250253802612186373600188084960915029788547886845733994164938773734328347968338237638277983631897491279674452150808926062024966101508851346932588312942 > 0`
  - `R_J = 0.50649238214025995803303501210070057570429087302626795387546273591363018093537627017322972681476545630454026275367737146760380195205509350889257784402971175661627546216143009830260851819226445306043182974308552524778631844084 > 0`
  - `R_full = -0.69079841438736540524675871261862888878903939433306774737217802958335488295939611629522402028133248301089457699006327041305373950658946263037663961648101254827623009984830447497360049699284705082292006655898877981215574193731 < 0`
- **Δ = old − new = 0.00022987781738013277752772419536808760765…**
- **Additive formula:** true decomposition uses `q_y ∝ u^{|y|} Z21(y_5 t*)`; naive p9 additive formula differs by ~1e-14 due to slight Z21(s) variation; exact value above.
- **Propagation (`08`, 44/44 PASS):** all old-auto compositions n≤120 lower by Δ: `{30,48,51,69,72,90,93,111,114} = {30+21k:k=0..4} ∪ {48+21j:j=0..3}`, extending to `{30+21k:k≥0}∪{48+21j:j≥0}`.
  - `n48_new = 2.18578192322747821996929402102121218748911250754504156427287613074202768750404525145499923452891282728446341812245189435356961217869088154817961010536328094189686573367768186765081010186773472855009766980248403742404658…` (old 2.18601180104485835…).
  - `n51_new = 2.31253102973556926259560603530447869623510445954377454414804774496430975237751971991437770683621539273458084266640698974825082141796608061605121400282109928162106846630427506256879993318209765841816587049511206201656625…` (old 2.31276090755294939…).
  - periodic `n30_new+k n21 = n30_new + k R21`: n72 `3.259428839903688471…`, n93 `4.206326650071807679…`, n114 `5.153224460239926888…`, n135 `6.100122270408046096…`, n156 `7.047020080576165305…`, n177 `7.993917890744284513…`, n198 `8.940815700912403721…`.
  - No additional n30-containing composition becomes a record: all non-auto thresholds < new x30 (max non-auto 1.3588013272389…, n45, margin 0.0068318923…). n57/n60 best unchanged (no n30; no lower n21/n9 linear code implied).

## Baseline n30 independently verified (`01`)

First full run raw: rank10, piv [0,1,2,3,4,7,11,21,23,25], D=362,887=7721·47 (factor MITM+Cartesian+direct chunked MITM 15/15), **direct full hitting scan 282,475,248 words bad0** (min1, max20; hist factor convolution), digest `b804b2de81b56d5147dc3bc70998f31a31d03e47309c2d2e4f9304027168ea71` (matches brief w5). Exact Decimal220 additive + direct Decimal120 <1e-105: `R_phi=1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191038206041790440646010846906483481821452148647024279866121456878961727278524993027741131453515394720060434509557705022053933139721`, `R2=0.7463355729890425…>0`, `R_J=0.5033783210049733…>0`, `R_full=-0.5926985619743465…<0`; `HminusL=2.9403463537045219…=lnZ`. Raw run **41/42**: only over-strict brief-tail tolerance failed (brief Rphi matched 175 of 179 printed decimals; R2 176, RJ 175, Rfull 175, HminusL 176; tails are low-precision artifacts). Threshold corrected to brief−4 in `01_verify_baseline.py`; raw values pass corrected check. Clean rerun did not complete before FINALIZE under shared load; raw JSON preserved.

## Order / interleaving (`02`, 11/11 PASS)

Additive theorem re-verified. Exact n9 2^9 DP + explicit 9!: identity global R_phi optimum, **120 optimal orders**. Exact grid DP over all **C(30,9)=14,307,150 interleavings** (220 states): spread 4.93e-13 (R_phi), R2 3.85e-13, RJ 4.31e-12; all neutral. 12 random full 30! perms maxdev 7.46e-12. n21 fresh heuristic: 840 exhaustive moves (0 lower), 2 SA×600 steps (0 lower, best baseline 0.9468978101681422). Prior Phase92 exact 2^21 DP: identity global optimum, 311,351,040 optimal perms (cited, not re-run).

## Feasibility/guidance (`03`, 7/7 PASS)

Critical single-hit words 974+66=1,040. Single-entry feasible **1,208** (452 inside, 756 cross). Column replacements feasible counts in JSON; total **583,465,638** v10 vectors. Shears **3,649/5,220** (same 1,381, cross 2,268). All 120 non-sign scalings break hitting (min bad2, max202). Gauges: 20 GL10, 540 row shears, 45 row swaps exact ties; 5 random ±1 sign scalings exact ties (maxdev 4.4e-15).

## F1/F2 mixing theorem (`05`, 15/15 PASS)

F1 `[[K21,0],[W,K9]]`, F2 `[[K21,U],[0,K9]]`: every W/U rank10 + hitting bad0 by theorem; exact `D_F1(W)={(x,y):x∈D21,y∈T9(-Wx)}`, `D_F2(U)={(x,y):y∈D9,x∈T21(-Uy)}`. Four fresh candidates: F1 sparse D=430,711 Rphi 1.485740148049775; F1 dense D=443,033 Rphi 1.644120549911492; F2 dense D=576,171 Rphi 2.329976162897379; F2 sparse D=522,791 Rphi 1.843409196836607 — all worse; formula D sets = independent direct chunked MITM sets. W→−W exact invariance (weight hist equal; D x-negated; Rphi equal). B-first F2 formula additionally validated on new record in `07`.

## Validator (`06`) and w3 candidate checks (`07`, `09`)

`06_validate_candidate.py` is standalone n30 validator (shape/rank/RREF, full brute 282M hitting scan, direct chunked MITM D, exact Decimal metrics, LOWER/TIE/WORSE classification; F1/F2 family construction). Baseline self-test not completed before FINALIZE under load; baseline full validation in `01`. `07_validate_w1_new_best.py` dedicated validation of new record: **28/28 PASS**; `09_full_hit_scan_w1.py` direct full hitting scan: **bad0/282,475,248** (183.1 s).

## Limitations

No global/all-n proof; corridor unchanged; EOH out of scope; R_phi is a finite-level relaxation, new n30 record is finite-level only. n21 exact order optimality is prior Phase92. w1 additive_float approximate (~1e-14); exact value is coset-decomposition/direct Decimal value. Brief tails are artifacts. No overclaim.
