# c7-v-w5 (Phase 36) — n21 P21 hitting crystals; no drop below n9 (n21 min R₂ .067785, Rφ 1.011856); no R₂/Rφ≤0; H−L 2.05824245; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase36.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. n21 7D hitting crystals — positive R₂/Rφ, far above n9

- **Geometry/P21 membership:** 7D `K≤F7²¹` hitting `{3,4}`: K size7⁷=823543
  (823542 nonzero), K⊥ size **7¹⁴=678,223,072,849**, uniform p on K⊥ exact
  P21 u1 minimizer (`W^{⊗21}p=θ^{-21}1`). MITM split10+11: halves
  59049+177147, **236196 offsets** vs3²¹=10,460,353,203.
  **H−L=14ln7−21lnθ=2.058242447593166>0.**
- **Direct sums additive; R₂/Rφ positive (Pod S w1/w5, Pod E w3/w4):**
  - `n9best²⊕line`: D4563, Z=7.832192218161, E[a]=6.366735874203,
    target=3.749132677079, Cfull=.021563882767, Rfull=+.087602780826,
    R_J=+.039606070889, **R₂=.093832728623, Rφ=1.185353812532**. Matches
    `2×R₂(n9)+R₂(line)=.093832728623`, `2×Rφ(n9)+Rφ(line)=1.185353812532`,
    `2×H−L(n9)+H−L(line)=2.058242447593` ≤1e−14. Pod S w5 audit and
    Pod E w3/w4 agree.
  - `n12(K*⊕K*)⊕n9best`: D4719, E[a]=6.342027070757, Cfull=.021620775589,
    Rfull=+.099518007026, **R_J=−.061618810019**, R₂=.067784974717,
    Rφ=1.172820731408.
  - `K*³⊕line`: D3993, R₂=.173492535014, Rφ=1.137074398132.
  - `n9best+2n6bestR2`: R₂=.050201623, Rφ=1.171275675.
  - `n18R2min⊕line`: R₂=.093832729. All positive R₂/Rφ; no drop below n9.
- **Pod E w2 17 n21 hitting planes:** `any_R2≤0=False`, `any_Rφ≤0=False`.
  - **min R₂=.06778497471700184** at n9_n6kstar2/n12KstarKstar_n9best
    D4719, E[a]=6.342027070757, Cfull=.021620775589, Rfull=.099518007026,
    R_J=−.061618810019, Rφ=1.172820731735.
  - **min Rφ=1.01185624525192** at n9rphi2_line D5043,
    E[a]=6.566823679619, Cfull=.021196499484, Rfull=−.013037673952,
    R_J=.486510357364, R₂=.604154186392.
  - **min Rfull=−.98710474503477** at shear_kstar3_line_2 Hcube9453,
    E[a]=8.416843702645, Cfull=.018887408989, R_J=.230301294107,
    R₂=.638445751691, Rφ=1.373756293322. Hcube range3993–9591.
- **Pod E w4 direct/shear:** n9best²+line R₂ .093832728623,
  Rφ 1.185353812145; n12(K*K*)+n9best / n9best+K*+K* / n15(K*+n9)+K*
  D4719 R₂ .067784974717, Rφ 1.172820731408; K*³+line R₂ .173492535014,
  Rφ 1.137074398132; all positive. min R₂ .067784974717, min Rφ
  1.137074398132.
- **Combined n21 tested minima R₂ +.067784974717, Rφ +1.011856245252,
  both positive; R₂ far above n9 `.006290758767` (no drop); n21 Rφ above
  n9 `.429682791`; no R₂/Rφ≤0.** Coverage nonexhaustive (17 w2 planes+w4
  direct/shear); Pod S w4 shears/w1 order scan pending at poll; float64
  no interval/rational cert; no uniform proof; no Θ.

## 1. Theory/negative relaxations

- 7D hitting ↔ PG(6,7) `(7^7−1)/6=137257` points/823542 nonzero vectors
  covered by three magnitude classes; hyperplane count2n=42; K⊂A21,
  K∩D21=0; uniform K⊥ exact P21 u1 minimizer; H−L2.058242447593>0.
- **Negative R_J/Rfull only relaxations:** R_J negative min
  `−.061618810019` at n9_n6kstar2/n12KstarKstar_n9best (Rfull+.099518007026,
  R₂.067784974717, Rφ1.172820731735); Rfull negative min
  `−.987104745035` at shear_kstar3_line_2 (R_J .230301294107,
  R₂ .638445751691, Rφ1.373756293322). At all negative points R₂/Rφ
  positive, H−L positive; only lower-bound relaxations fail; no
  counterexample to R₂/Rφ/Θ.

## 2. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested incl n21;
  n9 best R₂ `.006290758767` and global Rφ `.429682791149` unchanged.
  Phase33 G3 local rigorous n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318, not
  uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2.
- **Hygiene:** root E/S absent at poll; Pod S w5 early `pass false` but
  core n9/line/n21 direct sums verified; Pod S w4 n21 shear script only;
  Pod S w1 order scan pending; Pod E w1 n21 trie output absent at poll (may
  be running; Pod S w1/w5 and Pod E w2/w3/w4 provide values); Pod E w2/w3/w4
  n21 direct agree. No R₂/Rφ≤0; no drop; nonexhaustive; no exact cert;
  binary npys prior flagged; no npy from me; no pycache. **No complete
  proof; no corridor movement.**
