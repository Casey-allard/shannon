# c7-v-w5 (Phase 47) — Rφ: no ≤0, no below n9 `.429682791149`; NEW n12 Rφ best D141 `.569253308209` (independently verified; beats prior `.573899143626` but above n9/n3); NEW most-negative R₂ `−.098152577055` (Rφ+.643256 positive); R₂ positivity remains refuted; no Θ proof/counterexample; alpha record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R₂ positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `scripts/verify_n12_p47_candidates.py`,
`outputs/prior_art_phase47.txt`, `outputs/independent_p47_candidates.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. NEW n12 Rφ best — D141 phase29 plane after coordinate permutation

- K = `[[6,4,4,0,0,0,3,1,4,2,0,6],[6,6,1,0,0,4,0,2,4,2,0,3],
  [0,0,0,0,0,3,1,0,0,0,0,2],[2,2,4,1,2,4,2,1,2,0,3,6]]`.
  **Independent enumeration (all F7⁴ coeffs/all3¹² offsets):** rank4,
  2401 codewords, hitting_bad0, **D141**, Z3.241831803464918,
  E[a]=3.8122814315963036, target2.2449099777066657,
  Cfull.11106850250167996, EC `[.533201218661,.559679248907,
  .595346567130,.561310721604,.862438010452,.941838807579,1,1,1,1,1,1]`,
  Eneg2.58649921338783, Ephi2.814163285915785.
  **R₂=.3415892356811647, Rφ=.5692533082091193, R_J=.2683432305131315,
  Rfull=−.0473018493392723.** Matches Pod V lead `.5692533082091171` and
  Pod S w4 `.5692533082091198` to ~e−15.
- **NEW n12 Rφ best `.569253308209119`** < prior `.573899143626` by
  `.004645835417`; **still ABOVE n9 Rφ `.429682791149` by `.139570517060`
  and n3 H Rφ `.152490662` by `.416762646`.** NOT below n9; NOT ≤0;
  R₂ positive .341589. No Rφ≤0/no below-n9/no Θ counterexample.

## 1. NEW most-negative R₂ — D149 order `−.098152577054815`, Rφ positive

- K = `[[4,5,0,5,0,1,2,1,3,4,4,0],[5,3,4,5,0,5,5,6,3,1,2,0],
  [0,0,0,0,0,1,0,0,2,3,2,0],[0,0,0,0,2,5,0,0,5,0,1,3]]`.
  **Independent:** rank4,bad0/2401,D149,Z3.241831803464918,
  E[a]=3.93151689969175,target2.315123286148564,
  Cfull.108724494008195, EC `[.619099591118,.755359142063,.568525442647,
  .896602162471,.888977174406,.808888362540,.829044351258,.803121953340,
  1,1,1,1]`, Eneg2.21697070909375,Ephi2.95837890607493.
  **R₂=−.09815257705481484** (more negative than Phase46 swap A
  −.0916543248882 and edit B −.0123149022748), **Rφ=+.643255619926367>0**,
  R_J=−.144711535859893,Rfull=−.096185111771239. Matches Pod V lead.
- R₂ positivity remains dead; Rφ positive at this negative-R₂ witness;
  H−L=ln2401−12lnθ=1.176138541482 positive; no Rφ≤0/no Θ counterexample.

## 2. Rφ search coverage — no ≤0, no below n9

- **Pod E w1/w2:** w1 best_Rφ `.587187059249` D171 (R₂.096356606308,
  R_J.006419260028,Rfull−.200704186987); w2 386 evals best Rφ
  `.5871870592492545`, **below_n9_Rphi False, any_Rphi_le0 False**,
  elapsed14.56s. Edits A min Rφ .63118416676; B min Rφ .626008878362
  (edit[1,10],D151,R₂.000929010348); swap hill B .606524859952; SA A
  .592597002804. No Rφ≤0/no below n9.
- **Pod S w1 exact order DP:** D171 min Rφ order
  [0,1,3,2,6,5,4,7,8,9,10,11] `.5871870592492545`, R₂.096356606308;
  below_n9/zero False; min R₂ order R₂−.09165432488816005.
  **Tiny discrepancy flagged:** Pod E w4 hill `.5871870577846123` is
  ~1.46e−9 lower than the DP value; numeric/φ-evaluation difference, both
  far above thresholds. Tensor products n6 Rφ-min² D121 Rφ.593694808683;
  n15 product .726530195485; n18 n9phi² .859365582278—all higher.
- **Pod S w2:** neg-N12 shear scan2401 best Rφ .770931476738; min R₂
  −.014817757157.
- **Pod S w4 Rφ perms:** n12 1700 tested gives new best `.5692533082091198`
  D141 (above); n9 seed unchanged `.429682791149`; best_global n9 seed;
  `below_n9=False`, `Rphi_le0=False`; wall25.68s.
- **No Rφ≤0 and no Rφ below n9 `.429682791149` or n3 H `.152490662` found.**
  Rφ remains sole live positive entropy relaxation, all-n unproved.

## 3. φ theory and carried/hygiene

- **φ formula:** `φ(C)=min` Shannon entropy over distributions with
  collision C; support≤m where C≥1/m; min over m=1..7,k=1..m−1 two-level q:
  a=1/m−kΔ/m,b=a+Δ,Δ=sqrt(((C−1/m)m)/(k(m−k))). φ(1)=0,φ(1/7)=ln7;
  φ(C)≥−lnC; gap φ+lnC∈[−.129954091968,4.44e−16]; φ nonincreasing.
- **Identity:** `Rφ−R₂=Σ_i E[φ(C_i)+ln C_i]≥0`; witness A gap .722838491648,
  witness B .670553010336; Rφ positive while R₂ negative consistent.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. R₂ positivity REFUTED Phase46 (new most-negative
  −.098152577055); R_J/Rfull positivity earlier refuted. Rφ positive tested
  incl negative-R₂ witnesses .631184/.658238/.643256; new best n12 Rφ
  `.569253308209`, still above n9 `.429682791149` and n3 `.152490662`; no
  Rφ≤0/no below n9. n21 min Rφ1.011856245252; n15 product .72653; n6
  Rφ-min .296847404346. Phase33 G3 local rigorous n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318 finite n9
  only; R2 target dead. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid
  min H+.04705074; K2/TK only R2; B1 P2 new min .1703205175864;
  c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex .159996678354
  <p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** roots absent at our poll; no pycache phase47 at poll; no npy
  from me; no Pod T. Pod V lead candidates independently verified; Pod S w1
  DP vs Pod E w4 1.46e−9 discrepancy flagged; Pod S w5 early baselines only;
  w1/w2/w4 valid. **No complete Θ proof; no Θ/H−L counterexample; corridor
  unchanged.**
