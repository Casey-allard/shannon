# c7-v-w5 (Phase 31) — H-periodic coset simplex: vertices tied baseline, no pairwise mixture lowers R2/Rφ; envelope fails positive c; w5 G artifact; alpha record

**No complete proof or R2/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase31.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. H-periodic coset simplex — all vertices tied, no pairwise lowering

- **Setup/K:** n9 best-R2 K rows `[[4,5,0,2,5,1,1,0,0],
  [5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`; H=K⊥ size117649; 343 cosets
  indexed by syndrome Kx. `p_q(x)=q(Kx)/|H|` has Fourier support⊂K⊂A9 ⇒
  `W^{⊗9}p_q=θ^{-9}1` ⇒ **p_q is an exact P9 u1 minimizer for every
  q∈Δ343**. D9 box size19683; per-syndrome weight
  `W(t)=Σ_{Kd=t}W_d=Z0=2.41597735261586=|H|θ^{-9}` **constant all343
  t**; offset counts per syndrome39–65.
- **Correct row law (w3/w1 correction):** at X-syndrome s,
  `P(Y=x+d|s)=q(s+Kd)W_d/Z0`; X syndrome has distribution q(s). Expected
  collision at level i is `Σ_s q(s)·(row-trie value at s)`. The single trie
  with leaf weights `q(Kd)W_d/Z0` is valid only at s=0, for uniform q, or
  translation-invariant q; general mixtures need the average of per-s tries.
- **All 343 vertices tied baseline:** q=δ_s are translates of H ⇒
  **R2=.006290758767102833, Rφ=.516431574789006, R_J=−.020822570099733,
  Rfull=.003175784868794**. w1 corrected `quotient_trie.json` has
  R2_min=max=.006290758767, Rφ_min=max=.516431574789; identical across all
  s; earlier w1 vertex range R2 .00629–.645/Rφ .4845–.8451 was a single-trie
  bug. Uniform q=1/343 gives uniform F7^9: **R2=Rφ=R_J=Rfull
  =6.332394697064 = 9×.70359941**, H−L=6.719834353277, far larger.
  Mixture example g49,t=.5 corrected R2=.9549758168,Rφ=1.3614231077;
  earlier buggy single result 1.06413/1.39110 wrong.
- **Pod E w2 all342 pairwise mixtures** q=(1−t)δ0+tδg, t grid21+Brent,
  **19494 evaluations:** `any_R2≤0=False`, `any_Rφ≤0=False`. **All minima at
  t=0 vertex baseline** R2=.006290758767, Rφ=.516431574789, R_J=
  −.020822570100, Rfull=.003175785. Maxima: R2=1.001204752 at g=(3,5,6),
  t=.5; Rφ=1.361423108 at g=(1,0,0), t=.5. No interior mixture lowers below
  vertex. Pairwise Rφ min `.516431575` > global n9 min `.429682791` (other
  plane). **Full 343-simplex optimizer w4 output absent/pending at poll**
  (earlier script syntax error); no full-simplex counterexample/evidence.
  No R2≤0/Rφ≤0 found; no concavity proof; no uniform c/Θ.

## 1. Collision/log-collision variance envelope — fails positive c; w5 G artifact

- `Y_i=−ln C_i∈[0,L]`, L=ln7=1.9459101490553. Baseline EC
  `[.650216816902,.819798773254,.610892988374,.818746807189,1,
  .735823056298,1,1,1]`; `μ=E[Y]=[.430449407248,.201015804015,
  .510114940819,.200706920045,0,.313551501677,0,0,0]`; **var(Y)=
  [0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0]**.
  (This is not Var(C_i); w4 reports Var(C)=[0,.00291124,.017149738,
  .000967942,0,.008539103,...].)
- **Sharp bounded-variable gap envelope:**
  `G(μ,v)=μ+ln[p_a e^{-a}+p_L e^{-L}]`, `a=μ−v/(L−μ)`,
  `p_L=v/((L−μ)²+v)`, `p_a=1−p_L`; equivalently
  `ln[(d²e^{v/d}+v e^{-d})/(d²+v)]`, d=L−μ. G≥0, sharp two-point
  extremizer {a,L}, and G≤actual Jensen gap E[−lnC]−(−lnEC).
- **Correct G values:** `[0,.001449770685000,.009806298212570,
  .000440203380366,0,.003922265174203,0,0,0]`;
  **ΣG=.0156185374521389**. My independent level1
  `G=.0014497706850001024` matches w2/w3. Actual Jensen gaps
  `[0,.002319436706,.017281463891,.000726528389,0,.006785899881,0,0,0]`;
  sum `.0271133288668353 = R2−R_J`. sum_mu=1.655838573803912,
  target=1.649547815036809, R2=.006290758767103, R_J=−.020822570099732.
- **Tests:** `ΣG≥−R_J` **FAILS** margin `ΣG+R_J=−.005204032647593`;
  `ΣG≥−R_J+R2` **FAILS** margin `−.011494791414696`;
  **c_env=(ΣG+R_J)/9=−.000578225849733 NEGATIVE**. Envelope certifies no
  positive c n lower bound at baseline.
- **Pod S w5 audit G values are WRONG:** it reports G
  `[.002123825677,.016489193508,.000643562377,.005839606572]`,
  ΣG=.0250961881338, and claims ΣG≥−R_J passes with +.004273618. These G
  values are inconsistent with the formula (independent/w2/w3 give
  .00144977 etc); its positive lower bound RJ+ΣG=.004273618 is an artifact.
  w5 itself flags w1_Yidist EC>1 outputs erroneous; not used.

## 2. Flattening gaps does not lower R2

- Pod S w4: baseline gap sum .027113328867; **best gap shear gives
  .017078442202** (reduction .010035), A=33, E=2.534639521,
  target=1.492554433, EC `[.665230240,.835271315,.617637758,1,1,1,
  .587847183,1,1]`; but **R2 rises to .125286163881**, R_J=.108207721679,
  Rφ=.483797849567. Lower gap does not lower R2.
- Searches:162 single edits/41 hitting no R2 improvement;5000 permutations+
  3000 gap swaps;1000 random shear+2500 shear gap SA;2500 full gap SA; no
  R2 lower than baseline .006290758767. Known Rφ permutation
  `.464045191` (R2 .261294197) not global n9 `.429682791` other K. No
  R2/Rφ≤0; no new lower.

## 3. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P15; R2/Rφ positive tested incl n15;
  envelope does not certify positive c; actual H−L positive. H u1 Rφ
  .15249066,R2=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK only R2;
  B1 P2 new min .1703205175864; c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex .159996678354<p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** Pod E w1 single-trie/vertex bug corrected (all343 vertices
  tied baseline); Pod S w5 G sum false artifact; w4 Var(C)≠var(Y); Pod E w4
  full-simplex optimizer log empty/earlier syntax error; w2 pairwise only;
  root E/S absent at poll; no Pod T; binary npys prior flagged; no npy from
  me; no pycache. **No complete proof; no corridor movement.**
