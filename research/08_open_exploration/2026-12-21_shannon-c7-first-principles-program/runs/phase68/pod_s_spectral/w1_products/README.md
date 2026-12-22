# Phase 68 / Pod S / worker `c7-s-w1` — CORRECTED final products from verified n15 D563 `.687484956051`

**Write scope:** only `runs/phase68/pod_s_spectral/w1_products/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## CORRECTION / bottom line

Earlier Phase68 outputs used a stale intermediate n15 D451 (`Rphi .700007271217`) and are **superseded/renamed** `STALE_D451_*` (not current). This corrected run uses the **final verified Phase67 n15 record: D=563, Rphi=.6874849560509886** (recomputed .6874849560509886 vs canonical .6874849560509868), R2=.4250354480634133, target=3.0789513795739736, Z=4.349988393135243.

Using final n15 D563 gives **three NEW additive records**:
- **n21 = n15final(D563) ⊕ K6min**: **R_phi=.9843323603923553**, **D=6193**, rank7, hitting all823542 nonzero **bad0**, Z=7.832192218161072. **New n21 record**, improves previous `.9887710714387665` by **.004438711046411**.
- **n24 = n15final(D563) ⊕ n9C1**: **R_phi=1.1171677472001136**, **D=23083**, rank8, hitting all5764800 nonzero **bad0**, Z=10.509473441956604. **New n24 record**, improves previous `1.1181765605792329` by **.001008813379119**.
- **n18 = n15final(D563) ⊕ L3**: **R_phi=.8399756190046421**, **D=1689**, rank6, hitting all117648 nonzero **bad0**, Z=5.836946568352742. **New n18 record**, improves previous `.852497934170271` by **.012522315165629** (and Phase66 .854436835857 by .014461216853).
- Also improved additive references: n27 n15final⊕n12new **1.246573236340605** (prior 1.261034453); n30 n15final² **1.374969912101977** (prior 1.403892346).
- Lead predictions n21 `.9843323603923446`, n24 `1.1171677472001178` match direct stats to ≤1.1e−14 (n18 lead earlier .852497 from D451 is also superseded by .839975619 from final D563).

## 1. Final witnesses and direct validations

Full K15 final factor (canonical ordered RREF):
```
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
 [0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
 [0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]
```
Direct split7+8 D rebuild: D=563, Z=4.349988393135243, Rphi=.6874849560509886, R2=.4250354480634133, R_J=.30796384157477, R_full=−.27497497505775, E[a]=5.228641366336081, target=3.078951379573974, C_full=.0605687373390242.

**n21 full K21 rows** (block diagonal K15final|0_6 + last two [0_15|K6min rows]):
```
[K15final rows | 0,0,0,0,0,0] (5 rows)
[0_15 | 0,0,0,1,2,3]
[0_15 | 3,1,2,0,0,1]
```
- rank7, hitting product factor flags exact over all7^7 tuples: nonzero823542 **bad0**; D=563×11=**6193**; Z=4.349988393135243×1.8005087623960394=**7.832192218161072**.
- Direct D product stats: **R_phi=.9843323603923553**; R2=.5969902380129799; R_J=.45385486102438133; R_full=−.22680386397920405; E[a]=6.999032923941961; target=4.12146876540425; C_full=.020350192627265378.
- Additivity diffs: Rphi8.9e−15; R2 3.6e−15; RJ −4.54e−13; Rfull−4.4e−16; Ea8.9e−16; target0.

**n24 full K24 rows** (block diagonal K15final|0_9 + last three [0_15|K9C1 rows]):
```
[K15final rows | 0×9] (5 rows)
[0_15 | 6,4,4,4,2,1,3,6,0]
[0_15 | 6,6,1,4,2,2,0,3,4]
[0_15 | 0,0,0,0,0,0,1,2,3]
```
- rank8, hitting all7^8 tuples nonzero5764800 **bad0**; D=563×41=**23083**; Z=4.349988393135243×2.4159773526158603=**10.509473441956604**.
- Direct product stats: **R_phi=1.1171677472001136**; R2=.6864869357149157; R_J=.5105934147136226; R_full=−.32211941757830775; E[a]=8.129929224589787; target=4.787411307849974; C_full=.01150133814127166.
- Additivity diffs: Rphi −6.0e−15; R2 2.1e−14; RJ 1.18e−12; Rfull2.2e−16; Ea0; target0.

**n18 full K18 rows** (K15final|0_3 first5 + [0_15|1,2,3]):
```
[K15final rows | 0,0,0] (5 rows)
[0_15 | 1,2,3]
```
- rank6, hitting all117648 nonzero bad0; D=563×3=**1689**; Z=5.836946568352742.
- Direct product stats: **R_phi=.8399756190046421**; R2=.5062866591520692; R_J=.3892150526633893; R_full=−.19372376396909674; E[a]=5.992889329447281; target=3.5289884265796907; C_full=.035605161609234846; additive diffs≤3.43e−14.

Full K rows are stored in `02_final_n15D563_products.json`.

## 2. Comparison / other additive variants (final D563)

| product | n | D | R_phi | R2 | R_J | R_full | E[a] | target | C_full | status |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **n18 n15final⊕L3** |18|**1689**|**.839975619005**|.506286659152|.389215052663|−.193723763969|5.992889329447|3.528988426580|.035605161609| **NEW n18 record** (prev .852497934170) |
| **n21 n15final⊕K6min** |21|**6193**|**.984332360392**|.596990238013|.453854861024|−.226803863979|6.999032923942|4.121468765404|.020350192627| **NEW n21 record** (prev .988771071439) |
| **n24 n15final⊕n9C1** |24|**23083**|**1.117167747200**|.686486935715|.510593414714|−.322119417578|8.129929224590|4.787411307850|.011501338141| **NEW n24 record** (prev 1.118176560579) |
| n21 n15final⊕2L3 |21|5067|.992466281958|.587537870241|.470466263752|−.112472552880|6.757137292558|3.979025473585|.020930393944| higher than new n21 .984332 |
| n27 n15final⊕n12new |27|86139|1.246573236341|.759101815042|.559758409027|−.419379655348|9.257678249787|5.451500537473|.006524957220| improves prior1.261034453193 |
| n30 n15final² |30|316969|1.374969912102|.850070896127|.615927683150|−.549949950116|10.457282732672|6.157902759148|.003668571943| improves prior1.403892345807 |
| n30 n12new²⊕K6min |30|257499|1.415023964921|.840087523907|.649480154355|−.240638249502|9.828465324508|5.787615701628|.003899225045| higher |
| n21 current old n12new⊕n9C1 |21|6273|.988771071439|.595517854630|.454424140590|−.191549122811|6.930324741705|4.081009086175|.020456390256| superseded by new n21 .984332 |
| n24 current old n12new² |24|23409|1.118176560579|.668132733958|.503589134905|−.288809360580|8.058073766902|4.745098315798|.011605351452| superseded by new n24 1.117168 |

- All 8 hitting lines L in F7³ equal: D=3, rank1, Z=1.3418303776543588, Rphi=.1524906629536505.
- **Any better additive?** n18/n21/n24 final products are all new records; n27/n30 improve additive references; n21+2L3 is worse than new n21; no other lower combination found in tested factors.

## 3. Caveats / stale files

- Old `outputs/STALE_D451_01_n21_n24_products.json` and `scripts/STALE_D451_01_n21_n24_products.py` contain the superseded intermediate D451 numbers (D4961/D18491; Rphi .996855/1.129690) — **not current**. Current results: `outputs/02_final_n15D563_products.json`, `scripts/01_final_n15D563_products.py`.
- Numeric double; ranks/hitting exact mod7; additivity diffs floating rounding; no R_phi≤0; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n15_lib.py`, `01_final_n15D563_products.py`; stale `STALE_D451_*` retained only for audit trail.
- `outputs/02_final_n15D563_products.json`, `summary.json` (updated); `outputs/STALE_D451_01_n21_n24_products.json` (stale).
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
