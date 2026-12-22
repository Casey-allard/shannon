# c7-v-w5 (Phase 34) — n18 P18 hitting crystals; no drop below n9 (n18 min R₂ .0125815=2×n9, Rφ .9735156); no R₂/Rφ≤0; H−L 1.7642078; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase34.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. n18 6D hitting crystals — positive R₂/Rφ, no drop below n9

- **Geometry/P18 membership:** 6D `K≤F7^18` hitting `{3,4}` has size
  `7^6=117649` (117648 nonzero), K⊥ size **7¹²=13,841,287,201**; uniform p on
  K⊥ is exact P18 u1 minimizer (`W^{⊗18}p=θ^{-18}1`). MITM split9+9:
  19683 halves each, syndromes in F7^6 matched, total **39366 offsets** vs
  3¹⁸=387,420,489. **H−L=12ln7−18lnθ=1.7642078122227147>0**.
- **Direct sums additive (verified Pod E w1/w3/w4, Pod V w4, Pod S w5):**
  - `n9best+n9best`: D1521, Z=5.836946568353, E[a]=5.602487911091,
    target=3.299095630074, Cfull=.036682803625, Rfull=+.006351569738,
    R_J=−.041645140200, **R₂=.012581517534, Rφ=1.032863149578**.
    Matches `2×R₂(n9)=.012581517534`, `2×Rφ=.1.032863149578`,
    `2×H−L=.1.764207812223` ≤1e−14. Pod V w4 audit and Pod S w5 agree.
  - `K*³`: D1331, R₂=.092241323925, Rφ=.984583735363, R_J=−.061194359879,
    Rfull=.144513333236.
  - `K6³`: D2197, R₂=.570760419079, Rφ=.986460146626,
    Rfull=−.196041002454.
  - `K6+K6+K*`: D1573, R₂=.251747688976, Rφ=.985209205784.
  - `n15(K*+n9)+line`: D1287, R₂=.118289077831, Rφ=.997116816147.
  All positive R₂/Rφ; no drop below n9.
- **Pod E w2 48 n18 hitting planes:** `any_R2≤0=False`, `any_Rφ≤0=False`.
  - **min R₂=.012581517534206998** at n9best+n9best.
  - **min Rφ=.9845837354183056** at `n6kstar^3` (D1331,
    E[a]=5.311174672818, Rfull=.144513333236, R_J=−.061194359879,
    R₂=.092241323925).
  - **min Rfull=−.9153307374491972** at `shear_n6lead3_3` (Hcube3035,
    E[a]=7.388551505745, Cfull=.032208948702, R_J=.415281874854,
    R₂=.779457161779, Rφ=1.214490181399). Hcube range1287–3035.
- **Pod E w4 independent direct/perms:** n18 direct values agree; 40
  permutations give **min R₂=.012581517534206554, min Rφ=.973515619140342**
  (lower than w2 min Rφ .98458; both positive). Direct values
  Rφ=1.032863149494; K6³ etc positive.
- **Combined n18 tested minima: R₂ +.012581517534, Rφ +.973515619140, both
  positive.** **n18 R₂ is higher than n9 `.006290758767`** (approx 2×n9;
  no further drop); n18 Rφ higher than n9 `.429682791`. No R₂/Rφ≤0.
  Coverage nonexhaustive (48 w2 planes + w4 direct/perms); Pod S w4 n18
  search script pending/no output at poll; float64 no interval/rational
  certificate; no uniform proof; no Θ.

## 1. Theory and negative relaxations

- 6D K hitting ↔ PG(5,7) `(7^6−1)/6=19608` points /117648 nonzero vectors
  covered by the three magnitude classes; K∩{0,±1,±2}¹⁸={0}, K⊂A18; uniform
  K⊥ exact P18 minimizer, H(p)=12ln7, L=18lnθ, H−L=1.764207812223>0.
- **Negative R_J/Rfull only relaxations:** R_J negative at n9best pair
  `−.041645140200` (Rfull +.006351570, R₂ .012581518, Rφ 1.032863150);
  Rfull negative min `−.915330737449` at shear_n6lead3_3 (R_J .415281875,
  R₂ .779457162, Rφ 1.214490181); K6³ Rfull `−.196041002454`
  (R_J .316946301, R₂ .570760419, Rφ .986460147); K6+K6+K* Rfull
  `−.082522891`. At all negative points R₂/Rφ positive and H−L positive;
  only those lower-bound relaxations fail; no counterexample to R₂/Rφ/Θ.

## 2. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P18; R₂/Rφ positive tested incl n18;
  Phase33 G3 local n9 rigorous interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318, not
  uniform/all-n. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2.
- **Hygiene:** root E19:53:45 present; root S absent at poll. Pod S w5 early
  `pass false` (core n9/n18 direct sums verified; pending w1/w2/w4); Pod S w4
  n18 search only scripts at poll. Pod E w4 perms min Rφ `.973515619140`
  lower than w2 `.984583735418` both positive; w2 summary doesn't include
  w4 perms. No R₂/Rφ≤0; no drop below n9; nonexhaustive; no exact cert;
  binary npys prior flagged; no npy from me; no pycache. **No complete
  proof; no corridor movement.**
