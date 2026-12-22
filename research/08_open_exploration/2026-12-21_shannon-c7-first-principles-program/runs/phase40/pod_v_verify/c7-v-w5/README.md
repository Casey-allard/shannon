# c7-v-w5 (Phase 40) — verified general G=[I7|C14] D9533 R₂1.0823179/Rφ1.5945807; local/perm improvements still far above n21/n9 minima; no R₂/Rφ≤0; no proof/Θ; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase40.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Genuine general 7D hitting G=[I7|C14] verified

- **Object:** G 7×21 from Pod S w1 late Phase39
  `runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json`; rank7 pivots0..6;
  **systematic bad universe `5^7−1=78124`**; auto-covered745418; all823542
  nonzero hit `{3,4}`, bad0. Correction to my Phase39 audit: its early poll
  had no general K; Pod S w1 delivered G afterward and synthesis39 verified
  it.
- **Pod V w4 and Pod E w5 independent harness agree:** D=**9533**,
  Z=7.832192218161072, m=1.1548106414694087e−11=θ⁻²¹,
  E[a]=**8.33428293566067**, target=**4.9077475666482435**,
  Cfull=**.018688330382716643**;
  **R₂=1.0823178600287804, Rφ=1.594580738672727, R_J=.7866850631939615,
  Rfull=−.9278915730253372**. Pod E w2 seed/w4 original agree within
  ~1e−10; Pod V rounded expected values match. H−L=2.058242447593>0.
- Rfull negative is an allowed relaxation only; R₂/Rφ far above best n21
  direct minima R₂ `.050201623218` / Rφ `1.011856245252` and n9 minima
  `.006290758767/.429682791149`. No R₂/Rφ≤0; no drop.

## 1. Local search around G — improvements over G but still far above n21/n9

- **Pod E w2 12 planes:** single-entry total196/hitting94/evaluated8,
  colperms2, generator attempts40/hitting1. D range9277–9567.
  **min R₂ `.917220074911179` at colperm_0; min Rφ `1.5648695686282537` at
  colperm_0**; any R₂≤0/Rφ≤0 False, below_n9 both False. Better than G
  base1.0823/1.5946 but still far above n21 direct minima `.0502/1.01186`
  and n9 `.00629/.42968`. No negative/no drop near n9.
- **Pod E w4 edits (9 trials,3 hitting,4 evaluated,11.48s):**
  original D9533 R₂1.0823178600285015 Rφ1.5945807760445758
  Rfull−.927891573025351; edit3 D9147 R₂1.112490326567 Rφ1.614406239343
  Rfull−.899575877850 (worse both); edit4 D9563 R₂1.083359165326
  Rφ1.604817859441 (worse both); edit9 D9237 R₂1.099140879977
  Rφ1.584913430889 (φ lower, R₂ higher). min R₂=original, min Rφ=edit9;
  negative/below-n9 lists empty; limited C14 edits only, no perms/shears.
- **Pod S w2 perm/sign:** baseline D9533 R₂1.0823178600289118
  Rφ1.5945807386885908 R_J.7866850631950673 Rfull−.9278915730253501; sign
  flip identical within8.9e−16. Pod S w4 alt_greedy pending; Pod E w1
  local_search_G.py script only at poll.
- **No R₂/Rφ≤0 and no drop toward n9/n21 direct minima; search limited; no
  local/global optimality proof; no Θ.**

## 2. Systematic covering counts/theory

- G rank7; C 7×14 nonzero49/98; bad universe78124=5⁷−1; total823542;
  auto-covered745418; uncovered0. Cover counts over bad vectors min1/max12/
  mean4.322282525216322, hist `{1:1678,2:7528,3:15696,4:19488,5:16700,
  6:10030,7:4658,8:1662,9:542,10:124,11:16,12:2}`. Per-column bad coverage
  `[31250,31250,18750,31250,23750,22500,22000,22500,22750,22350,22350,
  22300,22350,22324]`. Row nonzeros `[5,14,11,7,3,7,9]`; col nonzeros C
  `[1,1,2,1,3,3,4,3,4,5,5,5,5,7]`.
- Syst. identity first7 auto-covers vectors with some `k_i∈{3,4}` (745418);
  remaining bad have first7 coords in `{0,1,2,5,6}` (5⁷−1=78124); C14 must
  hit them. General G D9533 > n21 direct D4719; edits/order change
  D/trie/target; no obstruction theorem; no evidence lower; no proof.

## 3. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested incl
  general G. n21 best R₂ `.050201623218`, Rφ `1.011856245252`; n9 best R₂
  `.006290758767`, global Rφ `.429682791149` unchanged. Phase33 G3 local
  rigorous n9 interval `R_J+G3∈[.006262318627346,.006262716117766]>0`,
  c3≥.00069581318, not uniform. General G Rfull−.927891573025 negative
  allowed relaxation, R_J .786685063194, R₂/Rφ positive. H u1 Rφ .15249066,
  R₂=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK only R2; B1 P2
  new min .1703205175864; c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267, Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex .159996678354<p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** roots E/S absent at poll; my Phase39 early "no general K"
  superseded by late Pod S w1 G verified synthesis39; Pod V w4
  `audit_general_G.out` only shows ResourceWarning traceback from unclosed
  file (no values visible in .out); Pod V R₂/Rφ from synthesis39 and Pod E
  w5 independent harness agree; Pod E w5 PASS covers baseline verification/
  inventory, not optimizer certificate. Pod E w1 local pending; Pod S w4
  alt_greedy pending; Pod S w5 baselines early only. No pycache phase40 at
  poll; no npy from me; no Pod T; binary npys prior flagged. **No complete
  proof; no corridor movement.**
