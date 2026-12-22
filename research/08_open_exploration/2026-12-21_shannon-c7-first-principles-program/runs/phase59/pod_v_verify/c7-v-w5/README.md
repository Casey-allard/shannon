# c7-v-w5 (Phase 59) — **COMPLETE FULL n21 Base1 shear scan verified**: w1 C++ 58825 canonical rows = all117649 via s~−s; independent CSV audit exact coverage; min Rφ **1.0118562452516464** at s0 (D5043, R₂.604154186391364), max1.469554; min R₂ `.539781145690677`; **zero below n21 additive record `.998936099358` / n18 `.859365582298` / n9 `.429682791149` / Rφ≤0 / R₂≤0**. No new lower/counterexample/proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `scripts/audit_w1_csv.py`,
`scripts/indep_n21_recompute.py`, `outputs/prior_art_phase59.txt`,
`outputs/w1_csv_audit.txt`, `outputs/independent_n21_recompute.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Complete coverage — w1 C++ CSV + my independent audit

- Pod E w1 `outputs/cpp_chunks/chunk_0..7.csv`: rows7353×7+7354=**58825
  canonical**, `runner.log ALL_DONE fail=0`, wall~100s; final
  `n21_shear_scan.json status complete_full_scan canonical_count58825,
  full_shear_count117649`.
- My independent `scripts/audit_w1_csv.py`: **rows58825, unique_s58825,
  missing_canon0, extra0, s0 present; symmetry orbit completion
  full_orbit_count=117649, missing_full=0.** Thus all117649 shears covered
  via exact s~−s symmetry.

## 1. Full family results

- D_min **4723** s[3,5,0,3,5,0]; D_max **9873** s[0,0,3,0,0,3];
  D_distinct **268**.
- **Rφ min `1.0118562452516464` at s0**, D5043, R₂.604154186391364,
  R_J.48651035736396064, Rfull−.01303767395266231.
- Rφ max `1.4695540215336331` at s[1,1,0,1,2,2], D7825, R₂1.01796461784,
  R_J.745941326932, Rfull−.487936848103.
- R₂ min `.5397811456906769` at s[1,2,5,0,0,0], D5945, Rφ1.09800354823459,
  R_J.402254925118, Rfull−.175628283895.
- R₂ max `1.088406851537826` at s[2,3,5,3,1,6], D9361, Rφ1.46009002734.
- Histogram Rφ: [1.0,1.1):21,[1.1,1.2):3714,[1.2,1.3):23268,
  [1.3,1.5):31822; below1.0/above1.5=0.
- **Counts: below n18 `.859365582298` =0; below n9 `.429682791149` =0;
  Rφ≤0=0; R₂≤0=0; below baseline=0; my CSV below additive n21 record
  `.9989360993582488` =0.**
- Full shear min1.0118562452516464 > n21 additive absolute record
  `.9989360993582488` by `.012920145894`; >n18 `.859365582298`; >n9
  `.429682791149`. **No new lower Rφ/counterexample/proof/Θ.**

## 2. Independent full-trie recompute

D21(s)=D18zero×0 ∪ {K18d18=−s}×V ∪ {K18d18=s}×−V from D9 syndrome groups,
full21-level exact φ trie:
- s0 D5043,R₂.6041541863916136,Rφ.1.011856245251919,R_J.4865103573637297,
  Rfull−.0130376739524625.
- s[3,5,1,0,0,0] D6027,R₂/Rφ1.0597842130476653,R_J.4627347829158088,
  Rfull−.1988252945362827.
- s[1,2,5,0,0,0] D5945,R₂.5397811456910517,Rφ1.0980035482350017,
  R_J.4022549251176297,Rfull−.1756282838946026.
- s[0,0,0,2,0,0] D5043,R₂.5655549689772901,Rφ1.0655737916568793,
  R_J.4546225392812726,Rfull−.049424489842552.
- s[1,1,0,1,2,2] D7825,R₂1.0179646178402777,Rφ1.4695540215342602,
  R_J.7459413269315904,Rfull−.487936848102658.
All match w1 CSV/JSON within≤4e−13; C++ baseline vs Python exact ≤2.7e−13
(φ cache rounded12 decimals); full accuracy~1e−12.

## 3. Independent w2 completion and other workers

- **Pod E w2** independent Python canonical full scan `outputs/scan.log`:
  **chunks236/236, rows58825, time431.0s**, bestRφ1.0118562452519053,
  bestR₂.5397811456910526; checkpoint_rows.json6.27MB. Final aggregate
  JSON pending immediate poll; log/checkpoint direct evidence completion;
  minima same as w1/our recompute within4e−13.
- Pod S w1 partial3063/117649; Pod S w2 partial171; Pod S root partial;
  Pod E w4 partial/coarse audit not relied on. Lead closing confirms full
  complete; computation stopped.

## 4. Carried/hygiene

- **Records unchanged:** n21 absolute Rφ `.9989360993582488` additive
  D141opt⊕n9C1 (rank7/hit823542,D5781,R₂.6030407233324804,
  R_J.470972803650,Rfull−.094446291859558); n18 `.859365582298`; n15
  `.721743971163`; n12 `.569253308209`; n9 `.429682791149`; n6
  `.296847404346`; n3H `.152490662954`; all positive.
- R₂ positivity refuted Phase46/47 (most-negative −.098152577055 D149);
  Rφ sole live positive relaxation, all-n unproved. Phase54 finite G/b*
  margins conditional numeric; Phase58 negative curvature singular no
  lower. Corridor unchanged; α(C7⁴) authority only `108≤α≤112` (Lean114),
  never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7)
  open; c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex
  `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** no pycache phase59 at poll; no npy from me; no Pod T.
  Temp C++ binary removed by w1 (not by me); C++ φ cache12 decimals
  flagged accuracy~1e−12; w2 aggregate pending flagged; lead closing
  confirms full scan complete. **No complete proof; no corridor movement.**
