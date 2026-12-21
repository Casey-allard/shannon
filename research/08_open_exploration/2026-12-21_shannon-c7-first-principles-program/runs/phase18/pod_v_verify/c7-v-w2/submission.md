# c7-v-w2 — Phase 18 submission: R_full valid on H−L; no negative/below-H; no uniform proof; w5 witness normalization error

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-125; tree-6be26c8968d658d3). **Target:** `runs/phase18/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 5 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** `R_full=−ln C_full−target` is a **valid lower bound on H−L** (full-row conditional Rényi-2+Jensen); independent receipt211 values match. `R_full` and `R2` not ordered in general. Direct optimization/search finds **no R_J≤0 or R_full≤0 and no point below H `.0812512111`**; all local/finite/nonexhaustive; H global minimizer over P3/P6 open; n6 non-product only limited R_full mixtures. **No uniform proof R_J/R_full≥cn; no certified counterexample; conditional only.** w5 abstract non-ordering witness invalid (unnormalized q; raw R_full=4.4394>ln8 impossible; normalized gives R_full=.692998<R2=.732832 satisfies); non-ordering true via valid normalized example; root JSON cites invalid values—fix.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P18-RFULL-VALID-LOWER-BOUND | R_full≤H−L valid via full-row Rényi-2+Jensen; values verified; not ordered R2 in general | **VALID** |
| P18-OPTIMIZATION-NO-NEGATIVE-NEGATIVE-COVERAGE | w2 98 P3 points/slopes, w1 multistart, w4 192 rows/LP/products, w3 rays all ≥H; no negative; local/nonexhaustive | **VALID_FRAGMENT** |
| P18-TENSOR-ADDITIVITY-VALID | R_J,R_full,R2,Rφ additive; C_full multiplicative; H×H=2H etc | **VALID_FRAGMENT** |
| P18-W5-ABSTRACT-WITNESS-NORMALIZATION-ERROR | w5 witness q sum .0236022 not1; raw R_full4.4394>ln8 impossible; normalized R_full .692998<R2 .732832; nonordering true via valid MC example | **REFUTED** witness; conclusion true |
| P18-UNIFORM-PROOF-MISSING-CONDITIONAL | no uniform R_J/R_full/R2/Rφ≥cn; H global P3/P6 open; n6 limited; conditional only | **CONDITIONAL/OPEN** |
| P18-ROOT-DOCS-AUDIT-WITNESS | roots honest main; JSON cites invalid w5 witness; w5 PASS check invalid normalization; fix | **VALID_FRAGMENT** + doc error |
| P18-PRIOR-NO-SOLUTION-THETA | prior R_J/R_full/Rφ/R2/CE/Fourier/alpha/108 retraction/K1 unchanged; no Θ proof | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt211: Rfull p1 .2049999034; p2 .2609146756 (C_full .612973524595; Rfull−R2 −.0505540705); p1² .4099998068; p1³ .6149997102; p1⊗p2 .4659145790 (C_full .435050164065); H u1 .0812512111; H .6 .1666210574; uniform n1/2/3 .7035994108/1.4071988216/2.1107982324; H×H .1625024222=2H. Rfull≤gap true all pilot; gaps p1 .328376,p2 .448010,p1⊗p2 .776386,H .294035; Rfull≤R2 all structured tested empirical; no theorem; both valid bounds. w3 phase17 retraction correct.
- Search: w2 P3 dim218,98 pts min both H .0812512111 any≤0 false; slopes R_J1.81757–2.19117,R_full1.08918–1.22579; SLSQP Rfull .0812512120,RJ .0812612356; Powell Rfull=H; interior gradient norm9.1577 best Rfull .08173124>H minp1.18e−6. w1 n1 best .2049999034, n2 .2346965315/.2609146756,n3 H; w4 192 rows min both H no negative, n2 LP min R_J .29334439/Rfull .26174244, n3 min .48759280/.45416616; n4 products etc; n6 Rfull-only mixtures around H×H all≥base; w3 rays min t=0; w5 PASS6/6. All local finite nonexhaustive; H global face open; n6 nonproduct only Rfull mixtures; no R_J n6 nonproduct.
- w5 witness: q sum Z=.023602247134202697; raw R_full4.4394116019>ln8 2.0794415417 impossible; raw R2 .01729649131. Normalized: Cfull .5000744718,Rfull .6929982480,R2 .7328323958,diff−.0398341478 satisfies Rfull<R2. Valid MC normalized q2 sum .99999999: Rfull1.0161355544>R2.9399645877≤ln4=1.386294; receipt212. Root JSON cites Rfull4.4394>R2 .0173; w5 report/README & check must normalize/replace; nonordering true via valid q2.
- Conditional only: R_J≥cn⇒R2≥cn⇒H−L≥cn; R_full≥cn⇒H−L≥cn; ⇒TRMI(c/lnθ)>0⇒conditional Θ<θ; H c=.027083737⇒β=.022583; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Prior: phase17 R_J valid positive tested min H .08125121 unproved; R_full now valid on H−L; phase16 E Z identity false p2 actual .6174995 vs cand .6129735 actual Rrep positive tested unproved; phase15 support refuted global H×H EL2.1969648>HYX1.4881434; phase14 Rφ/R2 valid positive tested; CE/Fourier refuted; finite m4 alpha closures; α(C7⁴)=108 never upper (only108≤α≤112 Lean114). Root honest main; fix witness JSON/w5; no other overclaim.

Deliverables: README.md, submission.json, submission.md, scripts/220+carried, outputs211/212 receipts,poll log,pod_e snapshot. All runs pinned.
