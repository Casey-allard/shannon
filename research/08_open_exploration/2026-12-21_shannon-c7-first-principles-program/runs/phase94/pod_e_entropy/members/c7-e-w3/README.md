# Phase 94 — c7-e-w3: independent n30 baseline, order/feasibility, F1/F2 mixing theorem, validator, propagation, and validation of the NEW LOWER n30 record

**Status: FINAL (persisted at FINALIZE).** Finite / exact-at-stated-scope verification only: **no global proof, no all-n proof, no unconditional Θ(C7); corridor unchanged.**
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 0. FINALIZE HEADLINE — NEW LOWER n30 record (w1 candidate) independently validated; propagation updated

w1 (c7-e-w1) found `K_new = [[U, K21], [K9, 0]]` in **B-first** column order (columns 0..8 = K9 y-coordinates, 9..29 = K21 x-coordinates), `U (7x9)`, `U[:,5] = -t*`, `t* = (0,0,3,0,0,6,0)`, `U[:,5] = (0,0,4,0,0,1,0)`. This is an **F2-type mixing** in B-first order with a nonminimal n21 syndrome coset `T21(±t*)` satisfying `R_phi21(±t*) < R_phi21(0)`.

Independently verified by w3 (`07_validate_w1_new_best.py`, `08_propagate_new_best.py`; script outputs in `outputs/`):

- **Structure/rank:** 10×30, rank **10**, RREF pivots **[0,2,4,5,9,10,11,12,13,20]**, not RREF itself; top 7 rows `[U|K21]`, bottom 3 rows `[K9|0]`, `U[:,5]=(0,0,4,0,0,1,0)`.
- **Hitting:** structural theorem: `c=(c1∈F7^7,c2∈F7^3)`, `cK=(c1U+c2K9, c1K21)`; `c1≠0` hits via K21 (823,542 words bad0), `c1=0,c2≠0` hits via K9 (342 words bad0) ⇒ **bad 0 over all 7^10−1 = 282,475,248 nonzero coefficient vectors**, for every `U`. Independent exact projective-line certificate: all 47,079,208 projective lines meet all three ± value classes (⇒ bad0; method sanity-checked on K9 and a broken K9). w1's independent C brute scan also reports `total_nonzero=282475248 bad_nonzero=0`. w3 full brute `09_full_hit_scan_w1.py`: **bad 0 / 282,475,248 nonzero words** (min1, max20, 183.1 s) in `outputs/09_full_hit_scan_w1.json`.
- **Exact D:** `D = {(y,x): K9 y=0, K21 x=-U y} = {(y,x): y∈D9, x∈T21(y_5 t*)}`. Coset sizes: `|T21(0)|=7721`, `|T21(+t*)|=|T21(-t*)|=7517`; `|D| = 355,543` (equals formula sum). Rows in kernel, unique; direct full-K_new chunked MITM (split 15/15) gives **355,543** rows (same set by count+subset+kernel argument; weight histogram matched). D lex digest `e4940adf60cb58d2ecd210037235c29a6b0fb619b699c8cb4612a0d7efa02aa8`. Matches w1 `D_size=355543, D_unique=355543, kernel_ok=true`.
- **Exact Decimal (independent w3 coset decomposition at prec260, cross-checked against direct Decimal120 over all 355,543 rows; matches w1 Decimal230):**
  - `R_phi = 1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050906680662375217734313214606605392728556886601059` (exact at precision; w1 token agrees)
  - `R2 = 0.756864098830163511350240949342598714724486021605236537051072362727437438798250253802612186373600188084960915029788547886845733994164938773734328347968338237638277983631897491279674452150808926062024966101508851346932588312942 > 0`
  - `R_J = 0.50649238214025995803303501210070057570429087302626795387546273591363018093537627017322972681476545630454026275367737146760380195205509350889257784402971175661627546216143009830260851819226445306043182974308552524778631844084 > 0`
  - `R_full = −0.69079841438736540524675871261862888878903939433306774737217802958335488295939611629522402028133248301089457699006327041305373950658946263037663961648101254827623009984830447497360049699284705082292006655898877981215574193731 < 0`
  - `Ea = 10.739889757539909231…`, `target = 6.324319468218125691…`; coset `R_phi21(0)=0.9468978101681192…`; `R_phi21(±t*)=0.946302473908…` (w3 float).
  - **Δ = old n30 − new n30 = 0.00022987781738013277752772419536808760765…** (w3 exact; w1 matches).
- **Additive formula correction (theory):** the exact decomposition is with group weights `q_y ∝ u^{|y|} Z21(y_5 t*)`, not `p9(y)`: `R_phi = PrefixEphi(q) + Σ_s Q_s R_phi21(s) − E_q|y| ln(1/u)`. Because `Z21(0), Z21(+t*), Z21(−t*)` differ slightly, the naive `p9` additive formula differs from the true value by ~1e-14 (w1's `additive_float 1.3656332195674619` vs exact `1.36563321956745005`); the **exact** value is the direct/coset-decomposition value above. `|T21(0)|=7721`, `|T21(±t*)|=7517`.

### Propagation of the new record (`08_propagate_new_best.json`, 44/44 checks PASS)

With `R_phi = R21 + R9 + (n21 additions)`:

| n | new R_phi |
|---|---|
| 30 | `1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050906680662375217734313214606605392728556886601059` |
| **48** | **`2.185781923227478219969294021021212187489112507545041564272876130742027687504045251454999234528912827284463418122451894353569612178690881548179610105363280941896865733677681867650810101867734728550097669802484037424046580…`** (old 2.18601180104485835…; lowered by Δ) |
| **51** | **`2.312531029735569262595606035304478696235104459543774544148047744964309752377519719914377706836215392734580842666406989748250821417966080616051214002821099281621068466304275062568799933182097658418165870495112062016566250…`** (old 2.31276090755294939…; lowered by Δ) |
| 72 | `3.259428839903688471079685939161126083127504146322054571469667968716772157898417083673281574338629264968205524334987269462141147519381658151075271335379929136796002486831173054628533059740443139493199594924170196747563634…` |
| 93 | `4.206326650071807679563765843017773470019903833100334598791288192469234563419314447432185441841043137201830206003567549176031473620797235686099328667938758991970936507358071046688266186298788620568233319353228331478561018…` |
| 114 | `5.153224460239926888047845746874420856912303519878614626112908416221696968940211811191089309343457009435454887672147828889921799722212813221123386000497588847145870527884969038747999312857134101643267043782286466209558402…` |
| 135 | `6.100122270408046096531925650731068243804703206656894653434528639974159374461109174949993176845870881669079569340728108603812125823628390756147443333056418702320804548411867030807732439415479582718300768211344600940555786…` |
| 156 | `7.047020080576165305016005554587715630697102893435174680756148863726621779982006538708897044348284753902704251009308388317702451925043968291171500665615248557495738568938765022867465565973825063793334492640402735671553170…` |
| 177 | `7.993917890744284513500085458444363017589502580213454708077769087479084185502903902467800911850698626136328932677888668031592778026459545826195557998174078412670672589465663014927198692532170544868368217069460870402550554…` |
| 198 | `8.940815700912403721984165362301010404481902266991734735399389311231546591023801266226704779353112498369953614346468947745483104127875123361219615330732908267845606609992561006986931819090516025943401941498519005133547938…` |

- **Formulas:** `R_phi(n48_new) = R_phi(n30_new) + R18`; `R_phi(n51_new) = R_phi(n30_new) + R21`; `R_phi(n30_new + k n21) = R_phi(n30_new) + k R21` for all k≥0; `R_phi(n48_new + 21j) = R_phi(n30_new)+R18+j R21`.
- **All old-auto compositions n≤120 lower by exactly Δ:** `{30,48,51,69,72,90,93,111,114}` = `{30+21k:k=0..4} ∪ {48+21j:j=0..3}`; extended families `{30+21k:k≥0} ∪ {48+21j:j≥0}`.
- **No additional n30-containing composition becomes a record:** every non-auto threshold from `04` is below `x_new`; max non-auto threshold is `1.3588013272389024…` (n=45, margin `0.0068318923…`); new x30 = `1.36563321956745…`. n57 best remains `n21²⊕n15` and n60 best remains `n21²⊕n18`, independent of n30. No lower n21/n9 linear-code record follows (the nonminimal coset is not a linear code).
- **Caveat:** w3 `08` exact strings for n48/n51 are accurate to the ~220-digit factor precision; w1's `07_propagation.json` gives the same values to 230 digits (tokens agree through printed prefix). Δ exact from 08/w1.

## 1. Baseline n30 independently verified (`01_verify_baseline.py`)

Full first run (preserved at `outputs/01_verify_baseline_full_run_raw.json`, 242.1 s under load): **41/42 checks passed**; the only failure was an over-strict tolerance on the brief's tail artifacts (brief's `R_phi` matched exact for **175 of 179** printed decimals; threshold was `brief−3=176`). Threshold corrected to `brief−4` in `01_verify_baseline.py`; checks pass on the same raw values. A clean full rerun was started at FINALIZE under heavy shared load; if its output is present it supersedes, otherwise use raw+recheck.

- Parsed `K21` and `KORDER` directly from `PHASE94_BRIEF.md`; `K30 = blockdiag(K21, K_ORDER)`; matches pins.
- **Rank/RREF:** rank **10**, canonical RREF, pivots **[0,1,2,3,4,7,11,21,23,25]**; K21 rank7 piv [0,1,2,3,4,7,11]; K9 rank3 piv [0,2,4]; nullspace dim20.
- **Hitting:** full direct scan of all **7^10−1 = 282,475,248** nonzero coefficient vectors: **bad 0**, hit_min 1, hit_max **20**, hist = factor convolution; factor bad0: n21 823,542 words, n9 342 words; single-hit words **974 + 66 = 1,040**.
- **D = 362,887 = 7721·47** via factor MITM (7721, 47; two implementations) + Cartesian + direct full-K30 chunked MITM split **15/15** (13.95 s first run; later 29–87 s under load) set equality; weight histogram = factor convolution; digest lex **`b804b2de81b56d5147dc3bc70998f31a31d03e47309c2d2e4f9304027168ea71`** — matches brief w5 digest; rows sha `c73d558dc32c0ec1b66f9b18c828700afcda0caecb29d2b19b57527256415906`; weight sum 7,622,318; hist in `outputs/01_verify_baseline_full_run_raw.json`.
- **Exact Decimal220 additive** (direct Decimal120 over all 362,887 rows agrees <1e-105; factor Decimals match stored tokens <1e-160):
  - `R_phi = 1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191038206041790440646010846906483481821452148647024279866121456878961727278524993027741131453515394720060434509557705022053933139721`
  - `R2 = 0.746335572989042513169435238568212367739624194858772343942669315895855672245570107048741421008687051940960967875203844490855054324551538472158334131055819846091532655064110919459802956303987139331821003779452052747655265`
  - `R_J = 0.503378321004973356868495754358976924319767727131055797158512064270603582121180267901211640520177568745848602339995917924971508464715904443356556812100820068091457346758283636029131328577970557368259469606994692876433546`
  - `R_full = −0.592698561974346499724740051782294652579008356238127199418820797688153517267509779278730421837749587430231756829378803817717224502969569726763642017531885009210577197271974998119044379014472734557037882285352695671424146`
  - `HminusL = 2.940346353704521910663142193713909878334714695441541073824445137790841731401059723475185185325517163899295319422237517175632494372370401505512014155404887985393669390804288298139401993130755259129042548447822986925148119`; `Ea=10.538390093780313335…`; `target=6.205663851156547749…`; `Z=18.922399020411323030…`; `C_full=0.003650229308252954868…`; identities `HminusL=lnZ`, positivity/ordering pass.
- **Brief tail artifacts (honest):** brief long tokens have ~179 printed decimals; matched exact decimals: Rphi **175**, R2 **176**, RJ **175**, Rfull **175**, HminusL **176**; exact values continue as above (e.g. Rphi brief `…113145?` vs exact `…1131453515…`; abs diff 2.14e-176). Brief tails must not be quoted as exact digits.
- Float trie nodes by level: `[3,9,27,81,243,729,1053,1521,4563,7137,7527,7721,7721,7721,7721,7721,7721,7721,7721,7721,7721,23163,69489,177583,316561,362887,362887,362887,362887,362887]`.

## 2. Order / interleaving neutral analysis (`02_order_interleaving.py`, 11/11 PASS, 262.3 s)

Theorem (prior art Phase81; numerically re-verified): for `K=blockdiag(K1,K2)`, any coordinate permutation π satisfies `R_phi(π)=R_phi1(π|1)+R_phi2(π|2)`; R2/RJ/Rfull additive; Rfull order-independent.

- **Exact n9 factor order DP** over 512 Boolean-lattice states (2,304 transitions) + explicit all `9!=362,880` orders: identity is global R_phi optimum, **120 optimal orders**, opt total cost `2.2109563940723604`; explicit count equals DP count.
- **Exact interleaving grid DP** over all `C(30,9)=14,307,150` interleavings of fixed natural internal orders, **220 states** (32.0 s): R_phi min `7.571526948546191`, max `7.571526948546684`, **spread 4.93e-13**; R2 spread 3.85e-13; RJ spread 4.31e-12; state-cost vs factor-level max dev 3.49e-12 / 3.32e-12. All interleavings neutral.
- **12 random full 30! permutations** (seed 940031+77): max deviation across R_phi/R2/RJ/Rfull decomposition **7.46e-12**; reversed block order neutral.
- **n21 factor heuristic** (fresh seeds 940031,940033): exhaustive insertion moves 420 (**0 lower, 128 ties**), transpositions 210 (0 lower, 57 ties), segment reversals 210 (0 lower, 57 ties) → 840 exhaustive moves, total 2,042 trie evals; 2 SA chains ×600 steps (seeds 940031,940033): **0 strictly lower** (best = baseline 0.9468978101681422).
- **Prior exact n21 global result (not re-run here):** Phase92 w2 full 2^21 DP: identity global R_phi optimum up to ties, **311,351,040 optimal coordinate permutations**; Phase92 w5 audited. Combined with exact n9 DP, interleaving neutrality, and additivity: identity/n30 natural order is a global R_phi optimum; all `311,351,040 × 120 × C(30,9)` optimal-order combinations tie (prior n21 exact DP cited, not independently re-run in Phase94 w3). No order lowers n30 R_phi.

## 3. Feasibility / guidance on n30 (`03_feasibility_guidance.py`, 7/7 PASS, 53.8 s)

- **Critical single-hit words:** n21 **974**, n9 **66**, n30 total **1,040**; embedded uniqueness/histogram pass. By-column n21 `[22,6,24,4,116,4,4,46,48,180,44,2,202,92,6,94,2,2,48,6,22]`, n9 `[12,14,4,16,2,2,6,4,6]`.
- **Single-entry edits** `K[i,j]:=v`: **1,208 feasible** (452 inside-block, 756 cross-block; cross-block entries 63 = 7·9+3·21 all 6 values feasible). Allowed values per (i,j) in output JSON.
- **Single-column replacements:** feasible top-7 counts per column (j<21) `{0:2058,1:33614,2:588,3:67228,4:4,5:67228,6:67228,7:98,8:28,9:4,10:392,11:235298,12:2,13:28,14:33614,15:14,16:235298,17:235298,18:686,19:33614,20:2058}`; bottom-3 counts per column (j≥21) `{0:2,1:2,2:28,3:2,4:98,5:98,6:14,7:28,8:14}`. Total feasible v10 vectors = **583,465,638** (=1,014,380·7³ + 286·7⁷).
- **Shears** `K[:,j]+=sK[:,k]` (s∈1..6): **3,649 / 5,220 feasible** (same-block 1,381; cross-block 2,268).
- **Non-sign scalar column scalings** (s∈{2,3,4,5}, 120 candidates): **all break hitting** (min bad 2, max bad 202).
- **Gauges:** 20 random GL(10,7) row mixes, all 540 row shears, all 45 row swaps preserve RREF/rowspace → exact D/hitting/metric ties; 5 random ±1 column sign scalings are exact relabel ties (maxdev 4.44e-15). No candidate claimed from guidance; structural search is w1/w2 scope.

## 4. F1/F2 mixing theorem and exact D formulas (`05_mixing_F1F2.py`, 15/15 PASS, 249.7 s)

Definitions: K21 (7×21, D7721), K9=K_ORDER (3×9, D47), T9={0,±1}^9, T21={0,±1}^21.

- **F1:** `K'(W)=[[K21,0],[W,K9]]`, `W∈F7^{3×21}`: for every W rank 10 and hitting bad0 over all 282,475,248; proof by `c=(c1,c2)`, `cK'=(c1K21+c2W, c2K9)`; c2≠0 hits via K9, c2=0,c1≠0 hits via K21. Exact `D_F1(W)={(x,y): x∈D21, y∈T9(−W x)}`, `|D|=Σ_{x∈D21}|T9(−Wx)|`.
- **F2:** `K'(U)=[[K21,U],[0,K9]]`, `U∈F7^{7×9}`: for every U rank 10 and hitting bad0; exact `D_F2(U)={(x,y): y∈D9, x∈T21(−U y)}`, `|D|=Σ_{y∈D9}|T21(−Uy)|`.
- **B-first F2 (the w1 candidate form):** `K'(U)=[[U,K21],[K9,0]]` (y∈n9 first, x∈n21 last): `D={(y,x): y∈D9, x∈T21(−U y)}`; same proof with c1∈F7^7 top rows, c2∈F7^3 bottom. For `U[:,5]=−t*`: `−Uy=y_5 t*`, giving cosets 0, ±t* (sizes 7721, 7517, 7517) and `|D|=355,543`; validated in `07`.
- **Direct formula-vs-independent-MITM checks (fresh n30 candidates, seeds 940101/940103/940105/940107):**
  - F1 sparse single column (W col9=[3,3,5]): D=430,711, R_phi 1.485740148049775 (worse);
  - F1 dense random: D=443,033, R_phi 1.644120549911492 (worse);
  - F2 dense random: D=576,171, R_phi 2.329976162897379 (worse);
  - F2 sparse single column: D=522,791, R_phi 1.843409196836607 (worse).
  For all four: rank 10, formula size = direct full-K30 chunked MITM size, D row sets equal, rows kernel-checked; full brute 282M hitting scan was run in `01` on baseline; mixing candidates rely on the rank/hitting theorem + MITM D equality (direct scan skipped for time; full brute scan of the new record is in `09`).
- **Sign convention:** `D_F1(−W)={(−x,y):(x,y)∈D_F1(W)}` (sign relabel of block1) ⇒ R_phi/R2/RJ/Rfull exactly invariant under W→−W; verified with W_sparse ±: weight hist equal, Rphi 1.485740148049775 vs 1.4857401480497714 (float), D sets x-negated. w2's old F1 evaluator using `K9 y=+W x` searches the same value spectrum; a recorded W sign flips for stated matrix, values unaffected.

## 5. Candidate validator (`06_validate_candidate.py`) and w3 independent candidate validation (`07`, `09`)

- `06_validate_candidate.py`: generic n30 validator for any 10×30 K or F1/F2 dict: shape/entries, GF(7) rank/RREF pivots, **full direct brute hitting scan of all 282,475,248 nonzero c**, direct chunked full-K30 MITM D (split 15/15), exact Decimal R_phi/R2/R_J/R_full at requested precision, classification `LOWER_N30`/`TIE`/`WORSE`/`INVALID_STRUCTURE`/`NONPOSITIVE_RPHI` against exact baseline. Baseline self-test was started but full 282M+Decimal run did not complete before FINALIZE under shared load; baseline full validation is in `01` (same algorithms).
- `07_validate_w1_new_best.py`: dedicated independent validation of w1 candidate: reads candidate rows as data only (no w1 code imported); structure/rank/RREF; factor full hitting scans + theorem + exact projective-line hitting certificate; independent T21 (10,11) MITM cosets; exact D assembly/kernel/uniqueness/direct MITM; exact Decimal coset decomposition at prec260 + direct Decimal120 cross-check; verifies coset `R_phi21(±t*)=0.946302473908… < R_phi21(0)`; compares with w1 floats; quantifies naive additive formula difference. Outputs `07_validate_w1_new_best.json`: **28/28 checks PASS** (99.3 s; direct Decimal120 over all 355,543 rows 51.2 s agrees with exact coset decomposition; exact tokens match w1 Decimal230 through all compared digits).
- `09_full_hit_scan_w1.py`: direct full 282,475,248 brute hitting scan of new record: **bad 0**, min1, max20, 183.1 s in `09_full_hit_scan_w1.json`.

## 6. Baseline propagation (`04_propagation.py`, 46/46 PASS, 9.1 s) and new-best propagation (`08`, 44/44 PASS)

Fresh factors: n9 rank3 D47 bad0; n18 rank6 D2069 bad0; n15 rank5 D563 bad0; n21 rank7 D7721 bad0; fresh Decimal220 match stored factor tokens <1e-170. Baseline values: n30 `1.365863097384830186889…`; **n48 = n21⊕n27 = n21⊕n18⊕n9 = n30⊕n18**: rank16, D=750,813,203, R_phi `2.186011801044858352746821745216580275096763376144…`; **n51 = n30⊕n21 = n21²⊕n9**: rank17, D=2,801,850,527, R_phi `2.312760907552949395373133759499846783842755328143…` (both match Phase89 refs <1e-150); **periodic B** `n30+k n21 = n9+(k+1)n21`; n57 best `n21²⊕n15` = `2.581280576387224736…`, n60 best `n21²⊕n18` = `2.713944323996266582…` (match PodV AUTH57/AUTH60 <1e-160, independent of n30). Baseline thresholds for any lower n30 are in `04_propagation.json`; auto-improved baseline list `{30,48,51,69,72,90,93,111,114}` = `{30+21k}∪{48+21j}` within n≤120; non-auto thresholds max `1.3588013272389…` (n45) etc. If the improvement came from lower n21/n9 factor: linear sensitivities in `04`; here candidate does not lower any linear factor code, so 08 applies only n30 propagation. Full new-record propagation table is in section 0 and `08_propagate_new_best.json`.

## 7. Honest limitations

- Finite / exact-at-stated-scope computation only; **no global/all-n proof, no unconditional Θ(C7)**; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`; EOH out of scope.
- New n30 record is a **finite-level R_phi record** from w1's candidate; it does not prove Θ(C7) lower bound beyond finite-level; R_phi remains a relaxation not a proven entropy bound.
- `01` clean full rerun did not complete before FINALIZE under shared machine load; the raw first full run (all computations) is preserved and the only failed check was the brief-tail tolerance (corrected); values are independently confirmed by direct Decimal120 and factor additivity.
- n21 exact order optimality is prior Phase92 (not re-run in Phase94 w3); w3 re-ran exact n9 DP and exact all-interleavings DP plus fresh n21 heuristic.
- `07` direct Decimal120 cross-check: 28/28 checks PASS; exact coset decomposition matches direct Decimal120 <1e-100 and w1 Decimal230. `09` full brute: bad0/282,475,248 (183.1 s). `07 --projective` optional projective scan was not run (theorem + 09 brute suffice).
- w1's `additive_float` is approximate (~1e-14 off) because `Z21(s)` varies by syndrome; exact value is the coset-decomposition/direct Decimal value quoted.

## Files

- `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py`, `mitm30_lib.py`, `baseline_data_94.py`, `01_verify_baseline.py`, `02_order_interleaving.py`, `03_feasibility_guidance.py`, `04_propagation.py`, `05_mixing_F1F2.py`, `06_validate_candidate.py`, `07_validate_w1_new_best.py`, `08_propagate_new_best.py`, `09_full_hit_scan_w1.py`.
- `outputs/`: `01_verify_baseline.json` (raw first full run preserved as `01_verify_baseline_full_run_raw.json`; rerun if present), `02_order_interleaving.json`, `03_feasibility_guidance.json`, `04_propagation.json`, `05_mixing_F1F2.json`, `06_validate_*.json` (if completed), `07_validate_w1_new_best.json`, `08_propagate_new_best.json`, `09_full_hit_scan_w1.json` (if completed), candidates `candidate_F1_*.json`, `candidate_F2_*.json`, `candidate_F2B_w1_new_best_rows.json`, logs.
- `submission.json`, `submission.md`, `README.md`.
