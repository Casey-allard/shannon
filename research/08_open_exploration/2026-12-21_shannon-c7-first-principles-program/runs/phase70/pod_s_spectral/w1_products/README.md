# Phase 70 / Pod S / worker `c7-s-w1` — NEW n21/n24 records from n18new(D2069)

**Write scope:** only `runs/phase70/pod_s_spectral/w1_products/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line — two new additive records

Using the current Phase69 n18new record (D2069, Rphi=.8201487036600299) we independently verified the factor and built/validated block-diagonal products:
- **n21 = n18new(D2069) ⊕ L3**: **R_phi=.9726393666137012**, **D=6207**, rank7, hitting all823542 nonzero **bad0**, Z=7.832192218161072. **NEW n21 record**, improves previous `.9843323603923553` by **.011692993778654**.
- **n24 = n18new(D2069) ⊕ K6min**: **R_phi=1.1169961080013922**, **D=22759**, rank8, hitting all5764800 nonzero **bad0**, Z=10.509473441956604. **NEW n24 record**, improves previous `1.1171677472001136` by **.000171639198721**.
- Lead predictions n21 `.9726393666136804` and n24 `1.1169961080013877` match direct stats within ~2e−14; additive sums match direct within ~9e−13.

## 1. Factor n18new independent verification

K18 RREF rows identity (pivots[0,1,2,3,5,9]) as given; independent split9+9 MITM D rebuild + p36.stats:
- **D=2069, rank6, hitting all117648 nonzero bad0, Z=5.836946568352741**
- **R_phi=.8201487036600317** (given .6600299; diff1.8e−15); R2=.5210083565049737; R_J=.3715502260713266; R_full=−.3661345472349438; E[a]=6.359843424194516; target=3.7450739710074656; C_full=.03408358381113028. Matches given values.
Other factors independently: K6min D11,Rphi.2968474043413578; n9C1 D41,.429682791149131; L3 D3,.1524906629536505 (all stats in JSON).

## 2. n21 witness/validation

Full K21 rows = block diagonal [K18new | 0_3] (6 rows) + [0_18 | 1,2,3] (row7); full list in `01_n21_n24_from_n18new.json`.
- rank7; hitting all7^7=823543 coefficient tuples exact via factor hit flags: nonzero823542 **bad0**; D=2069×3=**6207**; Z=5.836946568352741×1.3418303776543588=**7.832192218161072**.
- Direct product D stats: **R_phi=.9726393666137012**; R2=.6022595675936255; R_J=.45280143715970844; R_full=−.2848833361462906; E[a]=7.1240913873057155; target=4.195111018013183; C_full=.02003593872238951; additive diffs: Rphi1.91e−14,R2 −1.1e−15,RJ −2.71e−13,Rfull6.1e−16,Ea−8.9e−16,target−8.9e−16.

## 3. n24 witness/validation

Full K24 rows = block diagonal [K18new | 0_6] (6 rows) + [0_18 | K6min rows (2)]; full list in JSON.
- rank8; hitting all7^8=5764801 tuples exact via factor flags: nonzero5764800 **bad0**; D=2069×11=**22759**; Z=5.836946568352741×1.8005087623960394=**10.509473441956604**.
- Direct product D stats: **R_phi=1.1169961080013922**; R2=.6929631464545283; R_J=.517441245522277; R_full=−.317963436156397; E[a]=8.130234981800394; target=4.7875913568377415; C_full=.011451575952486567; additive diffs: Rphi2.66e−15,R2 −8.4e−15,RJ8.87e−13,Rfull0,Ea0,target−8.9e−16.

## 4. Comparison table / other additive variants

| product | n | D | R_phi | R2 | R_J | R_full | E[a] | target | C_full | status |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **n21 n18new⊕L3** |21|**6207**|**.972639366614**|.602259567594|.452801437160|−.284883336146|7.124091387306|4.195111018013|.020035938722| **NEW n21 record** (prev .984332360392) |
| **n24 n18new⊕K6min** |24|**22759**|**1.116996108001**|.692963146455|.517441245522|−.317963436156|8.130234981800|4.787591356838|.011451575952| **NEW n24 record** (prev 1.117167747200) |
| n21 prev n15final⊕K6min |21|6193|.984332360392|.596990238013|.453854861024|−.226803863979|6.999032923942|4.121468765404|.020350192627| superseded |
| n24 prev n15final⊕n9C1 |24|23083|1.117167747200|.686486935715|.510593414714|−.322119417578|8.129929224590|4.787411307850|.011501338141| superseded by tiny .000171639 |
| n24 n18new⊕2L3 |24|18621|1.125130029567|.683510778682|.534052648249|−.203632125058|7.888339350417|4.645148065019|.011778070132| higher |
| n27 n18new⊕n9C1 |27|84829|1.249831494809|.782459844156|.574179799209|−.413278989756|9.261131282448|5.453533899283|.006472098308| **worse than current n27 1.246573236341** |
| n30 n18new⊕n12new |30|316557|1.379236983950|.855074723484|.623344793524|−.510539227525|10.388880307645|6.117623128906|.003671760978| **worse than current n30 n15final²1.374969912102** |
| n30 n18new⊕2K6min |30|250349|1.413843512343|.864917936404|.663332264971|−.269792325078|9.900626539406|5.830108742668|.003847558770| worse |
| n27 current n15final⊕n12new |27|86139|1.246573236341|.759101815042|.559758409027|−.419379655348|9.257678249787|5.451500537473|.006524957220| current best n27 |
| n30 current n15final² |30|316969|1.374969912102|.850070896127|.615927683150|−.549949950116|10.457282732672|6.157902759148|.003668571943| current best n30 |

- **Any better additive?** n21/n24 are new records; n27/n30 n18new-based variants are worse than current n27/n30 (so no improvement there). All 8 hitting lines L equal: D3, rank1, Z1.3418303776543588, Rphi=.1524906629536505.
- Timings: 18.48 s total for factor D MITM, product direct stats, hitting all tuples, alternatives.

## 5. Caveats

Numeric double; ranks/hitting exact mod7; additivity diffs floating rounding. No R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_n21_n24_from_n18new.py` (18.48s): factor D rebuild/stats, K21/K24 construction, rank/hitting all tuples, direct D product stats, additivity, comparisons, lines.
- `outputs/01_n21_n24_from_n18new.json` (full K21/K24 rows, EC, metrics, diffs, candidates), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
