# c7-v-w2 — Phase 79 additive lattice refresh: **all eight products from CURRENT n21 D7721 independently exact, all positive** — n24 D23163 Rφ`1.099388473121878`; n27 D84931 Rφ`1.243745214509586` (improves confirmed old `1.246573236341` by `.002828021831414`); n33 D1181313 Rφ`1.505986090457839`; n36 D4346923 Rφ`1.634382766219214`; n39 D15974749 Rφ`1.767046513828262`; n42 D59613841 Rφ`1.893795620336455`; n45 D178841523 Rφ`2.046286283290105`; n48 D536524569 Rφ`2.198776946243756`; no Rφ≤0/no negative R2/no Θ; **HminusL correction: n21 H−L=`3.081577762550216` (Ea−target), not prior boilerplate `2.058242447593` (n18 value)**; old n39/n42/n45/n48 records not recovered snapshot; n30 excluded not record; PodE/PodS snapshot only brief

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; solve-phase79, no new task). **Status:** FINAL at snapshot03:13:39. Independently verified all additive factors K/metrics/D sets and computed exact Cartesian/additive products; audited old-lattice comparisons available.

## Bottom line
**No complete proof/counterexample for Theta(C7); corridor unchanged; no unconditional Theta.** **All eight additive products from CURRENT n21 D7721 are valid exact Cartesian D products with additive metrics; all Rφ and R2 are positive; no Rφ≤0/no negative R2 at any factor/product/no Θ.** Independent receipt `outputs/4600_additive_lattice.txt` (script `scripts/4600_additive_lattice.py`, generic rank_mod/D_build/evalD analytic-φ): factor D sets D21=7721,D6=11,D12=153,D15=563,D18=2069,Dline=3; product D counts exact products; rank/n add; Rφ/R2/RJ/Rfull/Ea/target/HminusL additive; Cfull/Z multiply; hitting all nonzero follows product theorem since each factor hits all nonzero (contiguous block diag factors current K; no shrunken transport/D-subset bug).

## Product table (Rφ,R2,RJ,Rfull,Ea,target,Cfull,HminusL,Z,D,rank)
| product/factors | D | rank | Rφ | R2 | RJ | Rfull | Ea | target | Cfull | HminusL | Z |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| n24=n21⊕line | 23163 | 8 | 1.099388473121878 | .684830218285457 | .49742007837882 | −.386924108050014 | 8.259498469962313 | 4.863709791306615 | .011369900944572 | 3.395788678655698 | 10.509473441956604 |
| n27=n21⊕n6 | 84931 | 9 | 1.243745214509586 | .775533797146367 | .562059886740231 | −.42000420806012 | 9.265642064456992 | 5.456190130131173 | .00649848684621476 | 3.80945193432582 | 14.101930717569 |
| n33=n21⊕n12 | 1181313 | 11 | 1.505986090457839 | .93764537417577 | .667963434742795 | −.61257999942887 | 11.524287390302002 | 6.786221902199703 | .00208363377401789 | 4.738065488102299 | 25.390649823685 |
| n36=n21⊕n15 | 4346923 | 12 | 1.634382766219214 | 1.028614455260215 | .724132708864944 | −.743150294196417 | 12.723891873187196 | 7.492624123874871 | .00117149586500823 | 5.231267749312325 | 34.069945241805 |
| n39=n21⊕n18 | 15974749 | 13 | 1.767046513828262 | 1.124587363701808 | .787719093361529 | −.834309866373611 | 13.85509393104563 | 8.158746715308363 | .00065923080542203 | 5.696347215737267 | 45.716087490474 |
| n42=n21⊕n21 | 59613841 | 14 | 1.893795620336455 | 1.207158014393608 | .832337734580333 | −.936350638277333 | 14.990501013702227 | 8.827345488601793 | .00037409721905782 | 6.163155525100434 | 61.343234942223 |
| n45=n21⊕n24 | 178841523 | 15 | 2.046286283290105 | 1.288409225482261 | .913588945668987 | −.855099427188681 | 15.754748976813426 | 9.277382535607513 | .00021991199630866 | 6.477366441205914 | 82.31221610906299 |
| n48=n24⊕n24 | 536524569 | 16 | 2.198776946243756 | 1.369660436570914 | .99484015675764 | −.773848216100028 | 16.518996939924627 | 9.72741958261323 | .00012927464748938 | 6.791577357311397 | 110.4490320271912 |

n24 `1.099388473121878` matches brief range `1.0993884731214152–.121775` within ~1e−13 rounding; D23163 current. n45/n48 discovered factors n21⊕n24 / n24² (n21²⊕line, n21²⊕line²). **Rφ/R2/RJ/Rfull/Ea/target/HminusL all additive (each factor addition shifts same direction; n6 Rfull +.048171111078547 so products n27 include positive shift; Rfull n24 −.3869, n27−.4200,n33−.6126,n36−.7432,n39−.830? actual −.8343,n42−.9364,n45−.8551 more negative improves in n45, n48−.7738; no per-product tradeoff—just sums).** Cfull/Z multiply; all positive Rφ/R2; no Rφ≤0/no negative R2 at any factor/product/no Θ; finite additive products no global/all-n proof.

## Factor audit & correction (receipt4600)
- **n21 D7721 CURRENT:** rank7,D7721,Z7.832192218161073,Ea7.495250506851113,target4.413672744300897,Cfull.019341592981392,Eneg5.0172517514977,Ephi5.360570554469124,R2 `.603579007196804`,Rφ `.946897810168227`,RJ `.416168867290167`,Rfull `−.468175319138667`,**HminusL `3.081577762550216`**.
- **HminusL correction:** true H−L = Ea−target. n21 H−L is **`3.081577762550216`**, not prior boilerplate `2.058242447593` (that was n18 H−L carried forward in earlier docs). This does **not** change Rφ/R2/RJ/Rfull/Ea/target/Cfull/D/Z/rank/hit/records; factors/products H−L additive as tabulated.
- n6best rank2,D11,Z1.800508762396,Ea1.770391557605878,target1.042517385830276,Cfull.335985089359851,R2 `.171954789949563`,Rφ `.296847404341359`,RJ `.145891019450065`,Rfull `+.048171111078547`,H−L `.727874171776`.
- n12D153 rank4,D153,Z3.241831803465,Ea4.029036883450888,target2.372549157898807,Cfull.107728136768389,R2 `.334066366978966`,Rφ `.559088280289612`,RJ `.251794567452628`,Rfull `−.144404680290203`,H−L `1.656487725552`.
- n15D563 rank5,D563,Z4.349988393135,Ea5.228641366336082,target3.078951379573974,Cfull.060568737339024,R2 `.425035448063412`,Rφ `.687484956050986`,RJ `.307963841574777`,Rfull `−.274974975057751`,H−L `2.149689986762`.
- n18D2069 rank6,D2069,Z5.836946568353,Ea6.359843424194516,target3.745073971007466,Cfull.03408358381113,R2 `.521008356505004`,Rφ `.820148703660034`,RJ `.371550226071362`,Rfull `−.366134547234944`,H−L `2.614769453187`.
- line(1,2,3) rank1,D3,Z1.341830377654,Ea.7642479631112,target.450037047005718,Cfull.587847182779136,Eneg.531288258094371,Ephi.602527709959368,R2/RJ/Rfull `.081251211088653`,Rφ `.152490662953651`,H−L `.314210916105`.
- All factors CURRENT/correct: n21 D7721 not stale D7633/.959411/ordered D7317/.967705; n18 D2069 not D1689; n15 D563 not old; n12 D153 not D6218; n6best D11. No D-subset/shear transport issue: factor D sets exact via generic full-kernel D_build; products exact Cartesian counts; metrics additive.

## Old-lattice comparisons (available snapshot)
- **n27 improves confirmed old current `1.246573236341` by `.002828021831414`** (brief confirmed).
- n33 new `1.505986090457839` vs brief old lattice string `~1.507633660?` improves `~.00164757` **if exact**; n36 new `1.634382766219214` vs brief old `~1.640297407?` improves `~.00591464` **if exact**. Exact old n33/n36 records not recovered from PodE/PodS snapshot (only brief)—approximate flagged.
- n39 new `1.767046513828262`, n42 new `1.893795620336455`; **exact old n39/n42 records not recovered snapshot**, so no exact historical improvement claim.
- n45 `2.046286283290105` = n21⊕n24 and n48 `2.198776946243756` = n24² discovered factors; **old current n45/n48 records not found snapshot**, no old-vs-new numeric claim.
- **n30 = n21⊕n9 is worse than current n15² — excluded, NOT a record/must not be mislabeled.**
- All products use current D7721/n24 D23163 factors; no stale n21 D7633/.959411/ordered D7317.

## PodE/PodS snapshot
03:13:39 only `PHASE79_BRIEF.md` under PodE; PodS directories created but no files/outputs/root `PHASE79_RESULTS` at snapshot; no worker candidate/claim/old lattice outputs to audit; early partial absence not negative evidence. Our independent receipt4600 stands; old n39/n42/n45/n48 not recovered flagged; no proof/no Θ.

**Claim hygiene:** products exact/additive; all Rφ/R2 positive; no Rφ≤0/no negative R2/no below n9 at n24? n24 Rφ1.099>n9 but n24 fixed record; factors positive; no Rφ or Theta counterexample/no proof; finite additive products no global/all-n proof; Rφ sole live/unproved; R2 positivity already refuted elsewhere; HminusL corrected true values; conditional only; no unconditional Θ; α(C7⁴)=108 never upper; corridor unchanged.

## Receipts
`scripts/4600_additive_lattice.py` → `outputs/4600_additive_lattice.txt`; `submission.json` (7 entries; 5 doc issues); `submission.md`; `outputs/phase79_poll.log`.


## ADDITIONAL n48b PRIMARY LOWER-Rφ candidate (lead correction)
**n48b = n21 D7721 ⊕ n21 D7721 ⊕ n6best = n21⊕n27** independently exact additive/Cartesian from verified factors: **D `655752251` = 7721²×11**, rank16, hitting all nonzero product theorem; **Rφ `2.190643024677813`** (lead corrected2.1906430246776196 diff~2e−13 rounding) — lower than n48=n24² `2.198776946243757` by **`.008133921565944`**, so **primary lower-Rφ n48 candidate**; n48 original remains lower-D D536524569. R2 **`1.379112804343171`** positive HIGHER n48 `1.369660436570914` by +`.009452367772257` (R2 regression upward, not negative R2/not R2 improvement); RJ **`.978228754030399`** LOWER n48 `.994840156757639` by −`.01661140272724` improves; Rfull **`−.888179527198787`** MORE NEGATIVE n48 `−.773848216100027` by −`.11433131109876` improves; Ea `16.760892571308104` higher n48 `16.518996939924627`; target `9.86986287443207` higher `9.727419582613226`; Cfull `0.00012569108757441754`, Z `110.449032027189`, HminusL `6.891029696876034` higher n48 `6.7915773573114`; D larger. All Rφ/R2 positive/no Rφ≤0/no negative R2/no Θ; finite additive product no global proof.
