# c7-pod-v — Phase 67 lead submission

**Answer: TWO FINAL GENUINE NEW RECORDS after PodE w1 330s deep search and propagation. n15 final `.6874849560509868` checkpoint (own exact `.6874849560509926`,w1 `.9926`,w5 `.9904`,w4 `.9881`,w2 `.986`), D563, rank5, ordered witness K_ordered=raw key[:,order], RREF pivots[0,1,2,5,9], hit16806 nonzero bad0, R2 `.425035448063412–4222` positive, RJ `.307963841574763–796`, Rfull `−.274974975057750–500`, Ea5.228641366336081,target3.0789513795739736,Cfull.0605687373390242,Z4.349988393135242,HminusL1.470173176852261. n18 final propagated own `.8399756190046568` (w1/w5 `.6443`,w2 `.629`,w4 `.6388`,rootE `.6381`), D1689, rank6, pivots[0,1,2,5,9,15], hit117648 nonzero bad0, Z5.836946568352741,HminusL1.764207812222713, R2 `.506286659152067–1025` positive, RJ `.389215052663367–443`, Rfull `−.193723763969097`, Ea5.992889329447282,target3.528988426579691,Cfull.03560516160923487.** Both still **POSITIVE far above n9 `.429682791149`** (margins `.257802164902` n15 and `.410292827856` n18); R2 positive; NO Rφ≤0/no below n9/no negative R2 at final records/no counterexample/proof/Θ; corridor unchanged `3.2588407547461085≤Θ(C₇)≤ϑ(C₇)=3.3176672073940954`; **NO complete proof**. Finite stochastic/order/additive only—no global n15/n18 optimum proof.

## Final n15 witness and order convention

Checkpoint `02_checkpoint.json` `best.key` raw rows:
```
[[1,0,3,0,4,0,1,0,2,1,0,0,0,0,0],
 [0,1,2,0,0,0,3,0,0,1,0,0,0,0,6],
 [0,0,0,1,0,0,0,0,0,0,2,0,5,3,0],
 [0,0,0,0,0,1,0,0,0,4,0,0,0,0,5],
 [0,0,0,0,0,0,0,1,5,0,0,5,3,0,0]]
```
`order = [0,1,3,2,4,7,10,6,11,14,8,12,9,13,5]`; **score uses K_ordered = key[:,order]:**
```
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
 [0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
 [0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]
```
- Ordered K: **rank5, RREF pivots[0,1,2,5,9]**, hit all16806 nonzero bad0, MITM D563, weight hist `{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2}` sum563, Z4.349988393135242, Ea5.228641366336081,target3.0789513795739736,Cfull.0605687373390242, own Rφ `.6874849560509926` (rootE/checkpoint .6874849560509868; workers range .986–.9926), R2 `.4250354480634222` positive, RJ `.3079638415747956`, Rfull `−.2749749750577499`.
- **Raw key unpermuted is RREF pivots[0,1,3,5,7] and scores `.6878960755280237`—wrong/not reported.** RootE's “K RREF rows+order pi” and w5 pivots[0,1,3,5,7] refer raw key; reported record requires key[:,order].
- Intermediate PodE `.6961319706810656–722`,D547, RREF pivots **[0,1,2,4,5]** not[0..4], hit16806bad0,R2 `.4334166257727201` positive,RJ`.3130796530894431`,Rfull`−.2629466397340425`,Ea5.207219027850389,target3.0663365655117802,Cfull.06060427003425714; valid superseded.

## Final n18 witness (propagated ordered n15 padded3 zeros + line [0^15|1,2,3])

```
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0,0,0,0],
 [0,1,0,2,0,0,0,3,0,6,0,0,1,0,0,0,0,0],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,5,0,0,4,0,1,0,0,0],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```
- **rank6, pivots[0,1,2,5,9,15]**, brute all117648 nonzero hitting bad0, independent MITM **D1689**, weight hist `{0:1,3:4,4:4,5:10,6:16,7:36,8:64,9:94,10:154,11:188,12:246,13:262,14:220,15:214,16:132,17:40,18:4}` sum1689, Z5.836946568352741, HminusL1.764207812222713, Ea5.992889329447282,target3.528988426579691,Cfull.03560516160923487.
- Own direct Rφ `.8399756190046568`, R2 `.5062866591521025` positive, RJ `.38921505266344303`, Rfull `−.19372376396909763`; additive own `.839975619004643/.5062866591520752/.389215052663448/−.19372376396909735`. Workers w1/w5 `.6443`,w2 `.629`,w4 arithmetic `.6388`,rootE `.6381`; range `.839975619004629–6568` e−14 rounding.

## Improvements and full valid superseded chain

- **Final n15 beats Phase65 `.7019461729036891` D539 by `.0144612168527` (~2.06%)**, ordered intermediate `.70000653209564` by `.0125215760447` (~1.789%), PodE intermediate `.696131970681066` D547 by `.0086470146301`.
- **Final n18 beats Phase66 `.854436835857356` D1617 by `.0144612168527` (~1.69%)**, ordered D1353 `.852497195049294` by `.01252157604465`, intermediate D1641 `.848622633634716` by `.0086470146301`.

| n15 stage | Rφ | D | rank/pivots | R2 positive | note |
|---|---:|---:|---|---:|---|
| Phase65 baseline | `.7019461729036891` | 539 | 5,piv[0,1,2,4,5] | `.429171462759` | retired |
| identity-order PodS deep | `.700007271216616–625` | 451 | 5,piv[0,1,2,3,4] | `.425740147162` | valid superseded |
| ordered perm[1,2,0,3..14] | `.700006532095640–649` | 451 | 5,piv[0,1,2,3,4] | `.425731694752` | valid superseded, beats identity7.3912e−7 |
| PodE shear/order intermediate | `.696131970681066–722` | 547 | 5,piv[0,1,2,4,5] | `.433416625773` | valid superseded |
| **FINAL PodE w1** | **`.6874849560509868–9926`** | **563** | **5,piv[0,1,2,5,9]** | **`.425035448063`** | **current record** |

| n18 stage | Rφ | D | rank/pivots | R2 positive | note |
|---|---:|---:|---|---:|---|
| Phase66 baseline | `.854436835857356` | 1617 | 6,piv[0,1,2,4,5,15] | `.510422673847` | retired |
| identity propagation | `.852497934170263–834` | 1353 | 6,piv[0,1,2,3,4,15] | `.506991358251` | valid superseded |
| ordered propagation | `.852497195049294–3065` | 1353 | 6,piv[0,1,2,3,4,15] | `.506982905841` | valid superseded |
| propagation from .696 | `.848622633634716–7231` | 1641 | 6,piv[0,1,2,4,5,15] | `.514667836861` | valid superseded |
| **FINAL propagation from .687** | **`.839975619004629–6568`** | **1689** | **6,piv[0,1,2,5,9,15]** | **`.506286659152`** | **current record** |

Intermediates are all valid lower records at their times; superseded by final. Rounding e−14–15 vs genuine gains7.39e−7/.00387456/.008647/.01252158/.01446121≫noise. Both final n15/n18 positive; R2 at n15 `.425035` positive lower prior but >0, n18 `.506287` positive lower prior but >0—not negative/not Rφ≤0.

## PodE w1 final search state/root

- Process ended. `02_deep_search_results.json`/checkpoint/log final best `.6874849560509868`,D563,rank5,bad0/16806,improved True, **proposals162289,evals71453,chains103,wall332.41s**, cum332.414; archive top3 best ties incl final|single; final polish singlebelow24/shearbelow45/swapbelow41, best_after same no lower.
- History baseline→initial shear order-polish intermediate `.6961319706810656` D547→col shear `.6875782742880445` D563→chain_best_orderp **`.6874849560509868` D563**. Pilot earlier also hit `.69613`; its transient results file deleted during main restart, final full330s state/results retain history/final. No further lower through end.
- **PodE root appeared23:59:43 final**, accurate two records: n15 `.6874849560509868` D563 rank5 bad0/16806,w5 PASS exact Decimal `.68748495605098631939`; n18 w2 lift block_diag(K15[:,order],line) `.8399756190046381` D1689 rank6 bad0/117648,w5 PASS. Root stores K RREF rows+order pi;raw key must be permuted for score. PodE w2 README/submission updated lift; w5 PASS; w3 greedy/baseline only reaches .696/.848 intermediate superseded; w4 no files.

## Staleness/artifacts/counts

- **PodV w3 last docs/final stop at intermediate `.6961319706810727` D547 and propagated `.8486226336347364` D1641 as current—valid but now superseded by final `.6874849560509868/.8399756190046381`.** Its independent intermediate values and pivot correction valid; lead report uses final. w2 final9 at final `.687/.839`;w4 final7 at final;w5 final11 at final with hashes README`32b608…`,submission.json`9dc2…`,independent_phase67_pode_w1_687.json`74966…`.
- **PodS root** late addendum reports ordered n18 `.8524971950493065` but misses ordered n15 factor `.70000653209564` as current—both superseded by PodE final; must cite final `.6874849560509868/.8399756190046381`.
- Earlier PodS state/ordered records D451/D1353 and PodE intermediates D547/D1641 are valid historical only; PodS root headline identity/PodE pilot values not current.
- PodE w2 fast φ values lower6–7e−12 are rounding not records; PodS w2 interleave maxdiff `.231` artifact because assumed block interleaving invalid for nonproduct D451; PodS w3 probe R_J accidentally=R2 ignore. PodE final checkpoint after stop confirms best unchanged.
- **Ledger: 41 counted candidate entries, 0 solution claims** =5 lead+9 w2+9 w3 candidates(+5 errata not counted)+7 w4+11 w5; w1 final audits in `P67-W1-REPRO`. Classes `VALID_FRAGMENT=32, OPEN=2, CONDITIONAL=1, PRIOR_ART=2, OTHER=1, OVERCLAIM=2, PROVED_FRAGMENT=1`. **w1 final265 files manifest `688de48451c74dd6029bb8fa4c8439a5fc424fc38c06c11883142acd2b367fc6` (254 hashed files; submission.json61572 bytes)**;w2 9,w3 9+5errata,w4 7,w5 11. All five PodV dirs complete/JSON validated;PodsE/S/V only;no PodV pycache;no npy from us.

**Status:** FINAL n15 `.6874849560509868` D563 rank5 and n18 `.8399756190046381–6568` D1689 rank6; both positive,R2 positive,above n9 `.429682791149` by `.257802164902/.410292827856`. Old n15 `.7019461729036891`,old n18 `.854436835857356`,ordered `.70000653209564/.852497195049294`,intermediates `.696131970681066/.848622633634716` all superseded/retired. Other records unchanged: newest n12 `.5590882802896151`;n15 final `.6874849560509868`;n18 final `.8399756190046381`;n21 `.98877107143875`;n24 best D153²`.1.11817656057923`;n9 `.429682791149` lowest absolute. Rφ actual positive sole live positive relaxation unproved uniformly;R2 positivity dead finite;HminusL positive. No global n15/n18 optimum proof/no all-n positivity/noΘ proof/counterexample;corridor unchanged; **NO complete proof.**

