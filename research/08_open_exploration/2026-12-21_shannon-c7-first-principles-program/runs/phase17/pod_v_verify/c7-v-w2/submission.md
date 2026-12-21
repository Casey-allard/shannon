# c7-v-w2 — Phase 17 submission: R_J valid Jensen bound positive tested; no induction proof; R_full counterexample sign error

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-122; tree-6be26c8968d658d3). **Target:** `runs/phase17/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** New `R_J=Σ−ln(E C_i)−nΛln(1/s)` is a **valid Jensen lower bound** `R_J≤R2≤Rφ≤H−L`; independently verified pilot; all tested `R_J>0`, min H u1 `.0812512111` (c=.027083737). **No uniform inductive/coordinate-chain proof, no potential/KKT inequality, no certified counterexample**; positivity empirical only. Per-coordinate deltas negative (H [+.381276,−.150012,−.150012]; H×H/Hdef/S62/S65); prefix sums positive empirically w4 only; slicing induction invalid. **R_full candidate unproved/not valid; root/w3 arbitrary-joint “counterexample to R_full≤R2” is sign-reversed**: E[lnZ]=−.368706, lnC=−.312658 ⇒ R2−Rfull=+.056048>0, example satisfies, not refutes; w3 JSON fails:true wrong. R_full≤R2 remains unproved with no known counterexample.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P17-RJ-VALID-JENSEN-BOUND | R_J=Σ−ln(EC_i)−target≤R2 valid; pilot verified; R_J/Rrep not ordered | **VALID** |
| P17-RJ-POSITIVE-TESTED-NEGATIVE-COVERAGE | all tested R_J/R2/Rφ/Rrep positive (w2 53,w1 32,w4 22,w5 19); min H .0812512111; tensor additive; no negative | **VALID_FRAGMENT** empirical only |
| P17-PER-LEVEL-OBSTRUCTION-NO-INDUCTION | per-coordinate delta negative H/S62/S65; prefix positive empirical only; KKT valid; slicing induction invalid; no potential; no n6 nonproduct optimization | **VALID_FRAGMENT** obstructions; no proof |
| P17-RFULL-CANDIDATE-SIGN-ERROR | R_full unproved candidate; w3 arbitrary-joint “counterexample” sign reversed: R2−R_full=+.056048>0 satisfies; per-x Jensen fails p2 11/21,S20 6/20 | **REFUTED** counterexample claim; candidate remains unproved |
| P17-NO-INDUCTION-PROOF-CONDITIONAL | no uniform R_J/R2/Rφ≥cn proof; conditional only | **CONDITIONAL/OPEN** |
| P17-ROOT-DOC-AUDIT-SIGN-RFULL | root honest R_J/no proof; repeats R_full sign error; w5 audits w1–w3 only; no n6 nonproduct optimization | **VALID_FRAGMENT** + doc error |
| P17-PRIOR-NO-SOLUTION-THETA | phase16 E Z identity false; phase15 support refuted; phase14 Rφ/R2; CE/Fourier/alpha; K1; no Θ proof | **PRIOR_ART** |

## 2. Receipts/exact facts
- My receipt201: p1 R_J .2049999034 (EC .7097372833; R2 .2639630262); p2 .2346965315 (EC .7397222878,.8506666526; Rrep .25355816,R2 .31146875); p1² .4099998068; p1³ .6149997102; p1⊗p2 .4396964349; H u1 .0812512111 (EC .5878471828,1,1; R2=Rrep; min c=.0270837370); H .6 .1666210574; uniform n1/2/3 .7035994108/1.4071988216/2.1107982324; H×H .1625024222=2H. R_J vs Rrep p2 .234697<.253558, p* .252734>.228225; both≤R2. R2−R_J p2 .0767722,p1 .0589631,p* .0910672,H≈0.
- Negative coverage: w2 53 any_R_J_le_0=False all hierarchy true; w4 22 all positive min H; w1 23+9=32 positive; w5 PASS5/5 (w1–w3; w4 not audited by w5). S62 .2107446097,S65 .2324416641,p* .2527339106,S20 .1933887094,BranchA .2085046718; p2² .4693930629,p1²⊗p2 .6446963383,S20² .3867774237,p1⁴ .8199996136,p1⁵1.024999518,p1⁶1.229999420,p2³ .704089594,H³ .243753633,H⁴ .325004844,H⊗p1 .286251111,H⊗p2 .315947743. R_J additive; H^m m*.0812512111; uniform n*.7035994108.
- Per-coordinate delta: H [+.3812759091,−.1500123490,−.1500123490], H×H repeat; Hdef .6 [+.4748287,−.1541038,−.1541038]; S62 third−.0083780; S65 third−.0127856; p* all pos; p2 [.1872210,.0474755]; S20 [.142777,.050612]. w4 prefix all positive 22 rows (H [.381276,.231264,.081251]; S62 [.179926,.219123,.210745]; S65 [.189423,.245227,.232442]; min prefix H .08125121); KKT valid residual≤3e−16; no potential/induction proof; slicing invalid marginal not global minimizer; H grouped levels2+3 −.3000247.
- R_full: values p1 .20499990,p2 .26091468,p1⊗p2 .46591458,p2² .52182935,H .08125121,uniform linear,S62 .24157123,S65 .25948500,p* .23834819,S20 .21028498,p1⁴ .81999961,H² .16250242,p1⁵1.02499952,p2³ .78274403; per-x Jensen fails p2 11/21 x (x4 .9101<.9889,x17 .9986<1.0234,x44 .7876<.8483,x48 1.4846<1.5259), S20 6/20; aggregate held w1 32 rows+3000 random structured p but unproved. **Counterexample sign error:** q1(.9,.05,.05),c2(.9,.5,.5),C1=.815; E lnZ=−.368706347889,lnC=−.312658058522; R2−Rfull=.368706−.312658=+.056048289367>0 ⇒ R_full<R2 satisfies; to refute need E lnZ−lnC_full>0; JSON E_lnZ is E[lnZ], fails:true sign-flipped. Remove counterexample claim root/w3; candidate unproved/no known counterexample.
- Conditional only: R_J≥cn⇒R2≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; c=.027083737 β=.022583; Rφ c=.05083022 β=.04239; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 OPEN.
- Root honest main; fix R_full sign claim/wording; w5 scope w1–w3; no n6 nonproduct optimization; prior phase16 E Z identity false actual Rrep positive tested; phase15 support bound refuted global H×H; phase14 Rφ/R2 valid positive tested; CE/Fourier refuted; finite alpha closures; α(C7^4)=108 never upper (only108≤α≤112 Lean114).

Deliverables: README.md, submission.json, submission.md, scripts/210+carried, outputs/201 receipt,poll log,pod_e snapshot. All runs pinned.
