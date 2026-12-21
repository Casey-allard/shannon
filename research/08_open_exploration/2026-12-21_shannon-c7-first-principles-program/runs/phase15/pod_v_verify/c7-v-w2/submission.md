# c7-v-w2 — Phase 15 submission: support-size bound REFUTED at global H×H; Sgap empirical only

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-116; tree-6be26c8968d658d3). **Target:** `runs/phase15/pod_e_entropy/`. **Machine-readable:** `submission.json` (6 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged.** The Phase-15 support-size lower bound `H(Y|X)≥E[L(a)]` (L=log C(n,a)+a ln2) is **REFUTED**, not merely unproved: actual global minimizer **H×H n=6 u1** has `E[L]=2.1969647949 > H(Y|X)=1.4881433648` (excess .7088214301); `Sgap=1.29689070 > actual gap .58806927`, so Sgap is NOT a lower bound. General counterexample X constant,a uniform{0,1,2},Y deterministic: H(Y|X)=ln3=1.098612<E L=1.425555. Root initially overclaimed; corrected LEDGER/BLOCKER/POD_REPORT/RESULTS now retract and call Sgap empirical only, honest; root should cite actual H×H refutation; w1 README/submission remain stale claiming proved. True entropy gap/TRMI not refuted; valid Phase14 Rφ/R2 positive tested but unproved uniform; no certified-global true-gap counterexample; conditional only; no unconditional Θ.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P15-SUPPORT-BOUND-HYX-GE-EL-REFUTED | support-size lower bound H(Y|X)≥E[L(a)] / H−L≥Sgap | **REFUTED** at global H×H n6 and generally; Sgap>gap there |
| P15-EMPIRICAL-SGAP-VALUES-DIAGNOSTIC | Sgap positive tested values/κμ algebra; not bounds | **VALID_FRAGMENT** empirical only |
| P15-EMPIRICAL-LAMBDA-MU-NO-LOWER-BOUND | min known Λ=.129620369 at p*; no uniform Λ≥Λ0 proof; uniform Λ wouldn't fix Sgap step | **VALID_FRAGMENT** empirical/open |
| P15-VALID-BOUNDS-REMAIN-PHASE14-RPHI-R2 | only valid lower bounds H−L≥Rφ≥R2; positive tested min .15249066/.08125121; unproved uniform | **PRIOR_ART** |
| P15-ROOT-DOCS-CORRECTED-STALE-W1 | root corrected honest but omits global H×H citation; w1 README/submission stale; w5 p1^4 typo | **VALID_FRAGMENT** corrected root + residual doc issues |
| P15-PRIOR-NO-SOLUTION-THETA | no complete Θ proof; prior conditional/CE/Fourier/alpha108 retraction unchanged | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt172: n=3 X const,a uniform{0,1,2},Y deterministic. L0=0,L1=ln6=1.791759469228,L2=ln12=2.484906649788; EL=1.425555373005; H(Y|X)=ln3=1.098612288668; H(Y|X,a)=0≤EL; EL−H=.326943084337. Support size gives upper bound entropy ≤ln N, not lower; H(Y|X)≥H(Y|X,a) no EL lower bound.
- Receipt173: H×H n6 u1 global; q_a {0:.5553985744947124,3:.37970420893644097,6:.06489721656884674}; μ1.5284959262224,Λ.254749321037; L3=ln160=5.075173815,L6=4.158883083; EL=2.196964794873605; H(Y|X)=2*.7440716823761693=1.4881433647523385; excess .708821430121; Sgap1.29689070 vs gap .58806927. w5 independently REFUTED; support_bound_violations_among_candidates ['HxH_n6_u1']; w3 nonstationary n2 HYX .426553265<EL .433939842.
- Receipt171 empirical: p1 Sgap .0244143935 (EL.1622748911,target.1378604976,μ=Λ.2341131806); p2 .1938273555 (EL.4223462137); p1² .2973971874;p1³ .6642005707;p1⊗p2 .5569739992;H u1 .0796992739 (EL.5297363209,target.4500370470,μ.7642479631);H .6 .1650061017;uniform n1 .0548586442,n2 .4553503134,n3 .9862990081. w1/w2/w4: S62 .3436117718,S65 original .3587244095,S65-search .35282904,p* .3832282313,S20 .1888444863. All diagnostics only; no bound. κ=.10428457479826563; Sgap≥κμ algebra about Sgap only; equality a∈{0,n},s=u1; invalid transfer to H−L (H×H).
- Empirical Λ: p* .12962036898 min; S20 .1499043771; S62 .1682364756; S65 .1751984408; p2² .1940341058; p1 .2341131806; H u1 .2547493210; Hdef .301676; uniform u1 .5260475418; no Λ→0 tested; no uniform lower bound proved; s=1 codes Λ=0 outside window; even uniform Λ would only bound diagnostic Sgap, invalid EL step remains.
- Valid remaining Phase14: chain H−L=ΣEH(q_i)−target; H(q_i)≥φ(C_i)≥−lnC_i ⇒ H−L≥Rφ≥R2; tested min Rφ .152490663 H u1(c=.05083022),R2 .08125121(c₂=.02708374); H×H Rφ .30498132; S62 .40748063,S65 .43965000,p* .48309750; unproved uniform; 1−C fails H −.037884; pointwise impossible C_i can1. Conditional only Rφ≥cn⇒nΔ≥cn⇒Δ≥c⇒TRMI(c/lnθ)>0⇒conditional Θ<θ; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root audit: initial PHASE15_RESULTS claimed support bound valid; after Pod V audit LEDGER X1 invalid/retracted, E1 empirical only, BLOCKER/POD_REPORT corrected; root honest after correction but doesn't cite H×H global actual counterexample. w1 README/submission stale (still "Support bound proved/verified"); must retract/supersede. w5 report typo says p1^4 violation; p1⁴ EL1.63245<HYX1.86495 passes; only H×H among tested violates. w3 corrected; w5 PASS6/6; w2 80/w4 23/w1 27 empirical diagnostics; no other pod entropy claims; α(C7^4)=108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/150,180+carried, outputs171–173 receipts,poll log,pod_e snapshot. All runs pinned.
