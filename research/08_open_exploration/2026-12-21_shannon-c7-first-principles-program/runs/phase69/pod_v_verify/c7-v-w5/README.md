# c7-v-w5 (Phase 69) — FINAL UPDATED: **GENUINE NEW LOWER n18 `.8201487036600299`** (my independent `.8201487036600326`), **D2069, rank6, pivots `[0,1,2,3,5,9]`, hit117648 bad0**; R₂ `.5210083565049728` positive, R_J `.3715502260713177`, Rfull−`.3661345472349433`, E[a]6.359843424194515, target3.7450739710074648, Cfull.03408358381113029, H−L1.7642078122227134. Beats final Phase67 n18 `.8399756190046381` by `.01982691534461`; beats intermediates `.826431` D2101, `.823466` D2069, `.820161` D2069 independently verified and now superseded. Still above n9 `.429682791149` by `.390465912511`; R₂ positive (higher than old final n18 R₂.506287; positive only). PodE w2 live search completed compute roles w0–w3 at wall359.4–359.6s, best same; all states/best_known updated. n15 D563 `.6874849560509868` unchanged; Phase68 n21 `.98433236039235` D6193/n24 `1.11716774720009` D23083 unchanged. Early baseline-only snapshot superseded. Stale PodS w1 old-D539 seed flagged/self-corrected; no int64 overflow our audits. Entry count **9**. No Θ proof/counterexample; finite stochastic/additive searches not global/all-n; Rφ sole live relaxation unproved; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/patch_new_n18_records.py`,
`scripts/verify_final_baselines_phase69.py`, `scripts/verify_pode_w2_new_lower.py`,
`scripts/verify_pode_w2_current.py`, `scripts/verify_prev_826431.py`,
`outputs/prior_art_phase69.txt`, `outputs/independent_phase69_final_baselines.json`,
`outputs/independent_phase69_pode_w2_new_lower.json`,
`outputs/independent_phase69_pode_w2_current.json`,
`outputs/independent_phase69_prev_826431.json`, `outputs/final_sha256.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. CURRENT LOWEST n18 `.8201487036600299` D2069 — independent full audit

Witness K from PodE w2 final `best_known.json` / w8,w9 states (final
w0–w3 states also same after00:21:21):
```
[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
 [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],
 [0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],
 [0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
```
identity order. My `scripts/verify_pode_w2_current.py` (rerun on final
best_known/w8/w9) → `outputs/independent_phase69_pode_w2_current.json`:

- **rank_F7=6, RREF pivots[0,1,2,3,5,9]; brute all117648 nonzero F7⁶
  codewords hitting_bad=0; independent MITM D=2069.**
- weight_hist `{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,
  12:274,13:412,14:414,15:262,16:104,17:24,18:2}`; Z5.836946568352741,
  E[a]6.359843424194515,target3.7450739710074648,
  Cfull.03408358381113029,Rfull−.3661345472349433,H−L1.7642078122227134.
- **My exact: Rφ `.8201487036600326`, R₂ `.5210083565049728`,
  R_J `.3715502260713177`.** Reported `.8201487036600299` diff2.7e−15
  rounding.
- **Beats final Phase67 n18 `.8399756190046381` by `.01982691534461`
  (~2.360%); beats prior `.8201612758671692` by `.00001257220714`; beats
  `.8234663952427321` by `.00331769158270`; beats `.8264314925980574` by
  `.00628278893803`.** R₂ positive `.5210083565049728` (higher than old final
  n18 R₂ `.506287`; not a near-zero R₂ improvement—positive only); still
  **ABOVE n9 `.429682791149` by `.390465912511`**; no Rφ≤0/no negative R₂/no
  below n9/no proof/Θ.
- **PodE w2 final snapshot00:21:36:** compute roles w0–w3 `complete=True` at
  wall359.4–359.6s; proposals w0 10144 valid3478,w3 11576 valid2996; all
  best `.8201487036600299` D2069. w8 order worker `complete=False` at wall
  360.9s but best same; w9 and final best_known same. All states updated to
  final best.

## 1. Previous live n18 witnesses — independently verified, superseded

- **`.8264314925980574` D2101:** earlier w1/w8 witness K from lead provided;
  my `scripts/verify_prev_826431.py` → `outputs/independent_phase69_prev_826431.json`:
  rank6,pivots[0,1,2,3,4,11],brute117648bad0,MITM D2101,hist
  `{0:1,3:2,4:8,5:4,6:22,7:32,8:48,9:124,10:146,11:186,12:302,13:450,
  14:412,15:238,16:96,17:26,18:4}`; **Rφ `.82643149259806`,
  R₂ `.4783759167995938`, R_J `.3526262654257084`, Rfull−`.354096595657976`**,
  E[a]6.315685960657599,target3.71907129196529,Cfull.03456289067570329.
  Valid; superseded.
- **`.8234663952427321` D2069:** from w0/w3/w8 intermediate states; my
  `scripts/verify_pode_w2_new_lower.py` →
  `outputs/independent_phase69_pode_w2_new_lower.json`: rank6,pivots
  [0,1,2,4,7,9],brute117648bad0,MITM D2069,hist same final,
  **Rφ `.8234663952427348`, R₂ `.531362468084176`, R_J `.3746740039181753`,
  Rfull−`.3661345472349433`**; valid, superseded.
- **`.8201612758671692` D2069:** w2/w3/w8/w9 intermediate; same receipt:
  rank6,pivots[0,1,2,3,5,9],brute117648bad0,MITM D2069,hist same final,
  **Rφ `.820161275867171`, R₂ `.5210033463093375`, R_J `.37158423649839323`,
  Rfull−`.3661345472349433`**; valid, superseded.
- Earlier live intermediates `.835256882426/.832375946687` D2099,
  `.826775006193` D2101, `.822680755808` D2091 were reported valid by
  PodE/lead; all superseded by `.8201487036600299` D2069.

## 2. Baselines, n15, and Phase68 records

- **Final n15 D563 canonical RREF unchanged:** independent audit
  `outputs/independent_phase69_final_baselines.json`: rank5,pivots
  [0,1,2,5,9],brute16806bad0,D563,hist
  `{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2}`,
  my Rφ`.6874849560509904`,R₂.4250354480634151,R_J.30796384157476275;
  pinned `.6874849560509868`. Pod S root’s earlier ordered-witness rows are
  non-RREF same rowspace/code; Pod E w1 pilot raw key/order baseline same.
  Pod E w1 deep checkpoints (01a/01b) best `.6874849560509868` D563, only
  baseline history; Pod S w1 corrected final-seeded partial deep anneal best
  `.6874849560509926` D563 baseline; Pod S w4 1040 evals baseline rounding;
  **no n15 lower at snapshot**.
- **Final Phase67 n18 D1689 `.8399756190046381`** (my `.8399756190046443`)
  remains valid canonical baseline/historical but **superseded as n18 record**
  by new `.8201487036600299` D2069.
- **Phase68 records unchanged:** n21 `.9843323603923553` D6193 rank7,piv
  [0,1,2,5,9,15,16],hit823542bad0,R₂.5969902380129808; n24
  `1.1171677472000914` D23083 rank8,piv[0,1,2,5,9,15,16,21],hit5764800bad0,
  R₂.6864869357149237. n12 `.5590882802896169`; n9 `.429682791149` lower
  absolute; all positive. Stale old-D451 products `.996854675558` D4961/
  `1.129690062366` D18491 invalid as records.

## 3. Audit notes

- Early Phase69 snapshot00:16:03–04 (baseline-only) was correct then but
  **superseded** by PodE w2 live lowers; final records above.
- Pod S w1 initial Phase69 logs seeded stale old D539/D451/D445 (no final
  D563), globalbest old `.701946173` D539; stopped/renamed `STALE_D539_*`,
  restarted `deep_final` with final D563 seed. Initial logs not evidence on
  final record.
- Phase68 w3 initial n24 int64 overflow value invalid/retracted; our
  int64-safe independent audits no overflow. Raw key/order/pivot basis
  differences checked; no hidden lower.
- No Rφ≤0/no negative R₂ at new records/no counterexample/proof/Θ; finite
  stochastic/additive searches not global/all-n proof; Rφ sole live positive
  relaxation all-n unproved; R₂ positivity refuted Phase46/47 most-negative
  −.098152577055 D149. α(C7⁴) authority only `108≤α≤112` (Lean114), never
  upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open;
  corridor unchanged. c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex `.159996678354`; p2 min sampled P2 R_J/B₂; no Pod T/no pycache/npy
  from me. **No complete proof; no corridor movement.**
