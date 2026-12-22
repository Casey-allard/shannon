# c7-v-w5 (Phase 35) — Grassmannian search no drop below n9 minima; support-type envelope exact only via crystal-specific tautology; no R₂/Rφ≤0; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase35.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Grassmannian search: no lower R₂/Rφ, no counterexample

- **Baselines unchanged:** n9 best R₂ `.006290758767102833`, global tested
  Rφ min `.429682791149149`.
- **Pod E w1 RREF/hillclimb:** baseline D39 R₂=.0062907587671035,
  Rφ=.516431574789007; 535 raw unique neighbors, 179 feasible (`free_entry`
  72/19, `pivot_free_swap`18/18, `col_swap`36/36, `shear`274/76,
  `generator_replace`135/30); best R₂ neighbor equal baseline
  `.006290758767103499` (pivot-free); hillclimb steps0.
- **Pod E w2:** 22 seeds, 1075 evaluations, 4 hillclimbs +4 SA (160 steps).
  best R₂ `.006290758767103277` n9best; best Rφ `.429682791149131`
  n9Rphimin; no lower and no negative.
- **Pod S w3 geometry/local:** 84 pivot sets, 756 edges, all degrees18.
  From n9best R₂: 84 single-entry feasible29, best R₂ `.135765961` (worse),
  best Rφ `.499167697`; pivot-free18 best R₂ equal baseline
  `.006290758767103055` [6,4], best Rφ `.483032509` [6,3]. From n9 Rφ-min:
  base R₂ .261451488, Rφ .429682791; single-entry43 best R₂ .254781834,
  Rφ unchanged .429682791149; pivot-free best R₂ .187479226 [1,3], best Rφ
  unchanged .429682791149. No R₂ below baseline; no Rφ below global min.
- **Pod E w4 final:** 3000 proposed, 2535 hittingfail, 465 evaluated.
  best R₂ `.006290758767102167` vs start `.006290758767102389` — difference
  **2.2e−16 roundoff**, not a real drop; `below_baseline_R2` only start name.
  best Rφ `.429683371984` is its n9Rphimin start; `below_global_Rphi=[]`,
  negative lists empty. **w4 Rφ values are offset ~5.8e−7** from
  authoritative w2 `.429682791149149` (w4 base .429683371984); flag; no
  lower claimed. From n9best Rφ base .516431574747, best .444148282237 >
  global. w4 initial ValueError matmul crash fixed.
- **Combined:** no tested neighbor/hillclimb/SA/search yields R₂ below
  authoritative `.006290758767` or Rφ below `.429682791149`; no R₂/Rφ≤0.
  Nonexhaustive; no local/global optimality proof; no Θ.

## 1. Support-type extraction — exact only by crystal-specific tautology

- **Four centered support types** (mod translation/reflection):
  contiguous_triple size3 (count9, mass3.81165412653436), adjacent_pair
  size2 (count12, mass .616243729185), gap2_pair distance2 size2 (count8,
  mass .371690064521), singleton size1 (count156, mass4.200412079760);
  total185 nodes, mass9 across levels. Prefix-state counts
  `[1,3,7,11,23,23,39,39,39]`; unique C values per level
  `[1,2,3,3,1,3,1,1,1]`; max support3; levels4,6,7,8 deterministic1.
- **Envelopes:** barG_size sum `.027110716433222` residual2.6124e−6,
  RJ+ `.006288146333`; **barG_type sum `.027113328866836095`, residual
  3.33e−16, RJ+barG_type=.006290758767103888 = actual R₂ .006290758767103055
  to8.3e−16** (w4 independent barG_type .027113328866835373). Causes: at
  baseline **every support-subset-mod-negation actual type has conditional
  variance0 and a single C value at every level**, so the type envelope
  recovers each node's actual distribution/gap essentially tautologically.
  It uses crystal-specific actual support-pattern labels/masses; **numeric
  baseline certificate only, not distribution-free/all-n proof**, no
  interval/rational cert. c_type .000698973196345 ≈ c0 .000698973196345.
- **Finite-state/KKT obstruction:** support type alone insufficient (same
  type can C=1 or1/3); need normalized probability vector/subtree weight
  polynomials. Finite per fixed n (u1 algebraic root, subtree integer polys
  degree≤suffix, coeff sum≤#D≤3^m; crude≤(3^m+1)^{m+1}); coefficients
  unbounded across n,m ⇒ no uniform finite automaton. Products multiply
  state pairs; n18 shears 7^10 variants; known supports5..7^12; KKT strata
  up to2^{7^n}; active zeros don't fix conditional probabilities/C_i. No
  uniform finite-state/KKT/all-n R₂ positivity proof; no Θ.

## 2. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P18; R₂/Rφ positive tested incl n18;
  n9 minima unchanged; type envelope crystal-specific numeric baseline;
  Phase33 G3 rigorous local n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318 (local,
  not uniform). H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2.
- **Hygiene:** Pod E w4 initial crash fixed; tiny R₂ roundoff flagged; w4
  Rφ scale offset5.8e−7 flagged; type envelope crystal-specific tautology
  flagged; Pod S w2 README absent at poll but summary/output present; no
  lower R₂/Rφ; roots E/S absent at poll; no Pod T; binary npys prior
  flagged; no npy from me; no pycache. **No complete proof; no corridor
  movement.**
