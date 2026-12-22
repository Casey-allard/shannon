# c7-v-w5 (Phase 67) — FINAL UPDATED: **CURRENT LOWEST n15 PodE w1 `.6874849560509868`** (my `.6874849560509904`, w4 `.6874849560509881`, lead own `.6874849560509926`), **D563, rank5, pivots `[0,1,2,5,9]`, hit16806 bad0**; R₂ `.4250354480634151`, R_J `.30796384157476275`, Rfull−`.2749749750577508`. **CURRENT LOWEST n18 = n15⊕line `.8399756190046443`** (lead own `.8399756190046568`), **D1689, rank6, pivots `[0,1,2,5,9,15]`, hit117648 bad0**; R₂ `.5062866591520669`, R_J `.38921505266336665`, Rfull−`.19372376396909718`, H−L `1.7642078122227134`. Both beat prior ordered `.7000065320956401`/`.8524971950492941` by `.012521576045`; still above n9 `.429682791149`; positive/no Rφ≤0/no negative R₂. Intermediate PodE w1 n15 `.6961319706810656` D547 actual pivots `[0,1,2,4,5]` (not `[0..4]`) and n18 `.8486226336347209` D1641 valid/superseded. **PodE w1 deep search still running at poll23:56:29/23:57:02 (chain47/48, evals33328, wall148.3s) → final state required; any later lower supersedes.** Entry count **11**. No Θ proof/counterexample; Rφ sole live relaxation unproved; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/patch_ordered_n15.py`,
`scripts/patch_pode_w1_687.py`, `scripts/verify_pode_w1_new_lower.py`,
`scripts/verify_pode_w1_687.py`, `scripts/verify_phase67_candidates.py`,
`scripts/verify_phase67_n18_propagation.py`, `scripts/verify_n15_ordered_w4.py`,
`scripts/verify_n18_ordered_w4.py`, `outputs/prior_art_phase67.txt`,
`outputs/independent_phase67_pode_w1_new_lower.json`,
`outputs/independent_phase67_pode_w1_687.json`,
`outputs/independent_phase67_candidates.json`,
`outputs/independent_phase67_n18_propagation.json`,
`outputs/independent_phase67_n18_ordered.json`,
`outputs/independent_phase67_n15_ordered.json`, `outputs/final_sha256.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. CURRENT LOWEST n15 `.6874849560509868` D563 — PodE w1 deep

Actual ordered witness from PodE w1 `outputs/02_checkpoint.json` best:
`key[:,order]` with order `[0,1,3,2,4,7,10,6,11,14,8,12,9,13,5]`:
```
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
 [0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
 [0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]
```
My `scripts/verify_pode_w1_687.py` → `outputs/independent_phase67_pode_w1_687.json`:

- **rank_F7=5; RREF pivots `[0,1,2,5,9]` (NOT `[0..4]`); vectorized brute
  all16806 nonzero F7⁵ codewords hitting_bad=0; independent MITM D=563.**
- weight_hist `{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,
  12:106,13:66,14:20,15:2}`; Z4.349988393135242,E[a]5.228641366336082,
  target3.078951379573974,Cfull.06056873733902423,
  Rfull−.2749749750577508,H−L1.470173176852261.
- **My exact: Rφ`.6874849560509904`, R₂`.4250354480634151`,
  R_J`.30796384157476275`.** w4 `.6874849560509881`,
  R₂.42503544806341464,RJ.30796384157477474; lead own `.6874849560509926`,
  R₂.4250354480634222,RJ.3079638415747956; diffs≤3.6e−15 rounding.
- **Beats prior ordered n15 `.7000065320956401/.7000065320956397` by
  `.01252157604465` (~1.789%); beats identity `.7000072712166161` by
  `.0125223151256`.** R₂ positive `.4250354480634151`; still **ABOVE n9
  `.429682791149` by `.257802164902`**; no Rφ≤0/no negative R₂/no proof/Θ.
- **PodE w1 deep still RUNNING at poll23:57:02:** chain47/48, evals33328,
  proposals75910, wall148.3s, restart48, best `.6874849560509868` D563.
  **Final state required; later lower supersedes.**

## 1. PodE w1 intermediate `.6961319706810656` D547 — valid, superseded

Witness K `[[1,0,0,1,0,0,1,2,0,5,0,6,0,3,4],[0,1,0,6,0,0,6,1,0,2,0,3,0,5,3],
[0,0,1,4,0,0,3,3,2,4,0,2,0,1,2],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]` (identity order).

My `scripts/verify_pode_w1_new_lower.py` →
`outputs/independent_phase67_pode_w1_new_lower.json`: rank5; **RREF pivots
`[0,1,2,4,5]` (lead/root `[0..4]` typo)**; brute16806 bad0; MITM D547; hist
`{0:1,3:2,4:4,5:10,6:14,7:22,8:52,9:68,10:88,11:116,12:86,13:58,14:22,15:4}`;
my Rφ`.6961319706810660`,R₂`.4334166257727099`,RJ`.31307965308941466`,
Rfull−.26294663973404386; lead `.6961319706810656/.0722`,R₂.4334166257727201,
RJ.3130796530894431; rounding≤3e−14. Beat ordered `.7000065320956401` by
`.0038745614145745`; now superseded by `.687` candidate. Its propagated n18
rank6,pivots`[0,1,2,4,5,15]`,brute117648bad0,MITM D1641,
Rφ`.8486226336347209`,R₂.5146678368613649,RJ.39433086417802476,
Rfull−.18169542864539023; valid, now superseded.

## 2. CURRENT LOWEST n18 `.8399756190046443` D1689 — propagation

K18 = K15_ordered (PodE `.687` witness) padded3 zeros + `[0^15|1,2,3]`.
Independent audit in `outputs/independent_phase67_pode_w1_687.json`:

- **rank_F7=6; RREF pivots `[0,1,2,5,9,15]`; brute all117648 nonzero F7⁶
  codewords hitting_bad=0; independent MITM D=1689 (=563×3).**
- weight_hist `{0:1,3:4,4:4,5:10,6:16,7:36,8:64,9:94,10:154,11:188,12:246,
  13:262,14:220,15:214,16:132,17:40,18:4}`.
- **Direct exact trie: Z5.836946568352741,E[a]5.992889329447282,
  target3.528988426579691,Cfull.03560516160923485,
  Rφ`.8399756190046443`, R₂`.5062866591520669`,
  R_J`.38921505266336665`,Rfull−`.19372376396909718`,H−L`1.7642078122227134`.**
- Additive expected `.8399756190046408/.506286659152068/
  .3892150526634158/−.1937237639690978`; diffs≤4.9e−14. Lead own n18
  `.8399756190046568`,R₂.5062866591521025,RJ.38921505266344303,
  Rfull−.19372376396909763,D1689,rank6,hit117648bad0; matches rounding.
- **Beats prior `.8486226336347209` by `.008647014630076`; beats ordered n18
  `.8524971950492941` by `.01252157604465`; beats old Phase66 `.85443683585734`
  by `.0144612168527`.** R₂ positive `.5062866591520669`; still **ABOVE n9
  `.429682791149` by `.410292827856`**; no Rφ≤0/no negative R₂/no proof/Θ.

## 3. Superseded earlier Phase67 records (historical)

- w4 ordered n15 `.7000065320956401` (D451,rank5,piv[0,1,2,3,4]) and ordered
  n18 `.8524971950492941` (D1353,rank6,piv[0,1,2,3,4,15]) valid, now
  superseded by PodE w1 `.687` n15 and `.8399756` n18.
- Identity n15 D451 `.7000072712166161` (final identity states b/c
  `.7000072712166232/.6241`), identity n18 D1353 `.8524979341702701`
  superseded; old D539 `.7019461729036891`/old D1617 `.85443683585734`
  superseded.
- Old-baseline finite negatives (Pod S w2 edits/orders, w4 old evolution840
  and old n18 order2500 evals) valid only for old D539/D1617; w2 lacked new K
  rows; Pod E w1/w2 baseline checks only at early poll. **All earlier no-lower
  statements superseded by PodE w1 `.696` then `.687` lowers.**
- State/rounding audit: at23:50:32 states old `.701946` while logs improved
  `.700007` at23:50:45/49; states b/c updated23:51:04; main stayed old. Now
  PodE w1 checkpoint `.6874849560509868` D563; lead own/w4 confirm with
  rounding≤3.6e−15. D451/D563/D1353/D1641/D1689 all independent MITM exact;
  rounding≤4.9e−14≪genuine lower margins `.00387456/.00864701/.01252158`;
  no coarse DP artifact.

## 4. Records/carried/hygiene

- **Current lowest:** n15 PodE w1 `.6874849560509868` (my `.6874849560509904`)
  D563 rank5,piv[0,1,2,5,9]; n18 propagated `.8399756190046443`
  (lead `.8399756190046568`) D1689 rank6,piv[0,1,2,5,9,15]. Both positive
  above n9 `.429682791149`; R₂ positive `.425035/.506287`.
- Other records: n12 `.5590882802896169`; n9 `.429682791149` lower absolute;
  n21 `.9887710714387479`; n24 D153²`1.1181765605792338`; n36 separate
  `1.70887367171468` NOT n24; positive.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; Rφ
  sole live relaxation all-n unproved. α(C7⁴) authority only `108≤α≤112`
  (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted;
  Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂; no Pod T.
- **Hygiene:** no pycache phase67 at poll; no npy from me; no Pod T. Pivot
  errors for PodE witness corrected: `.696` candidate `[0,1,2,4,5]`, `.687`
  candidate `[0,1,2,5,9]`. Hashes in `outputs/final_sha256.txt`. **No complete
  proof; no corridor movement; PodE w1 deep search still running at poll →
  final state required.**
