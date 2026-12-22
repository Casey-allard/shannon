# c7-e-w1 — Phase 52: full F7^5=16807 n18 shear scan from K15 D141⊕line record

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 52 (`task-224`) |
| Target | Locate/verify K15 D141⊕line record and F7^5 shear construction to n18; efficient exact full16807 scan (rank6/hitting117648/D-trie/Rphi/R2/RJ/Rfull); verify s=0 product Rphi `.874234634117`,D1269; seek below n18 `.859365582298` or n9 `.429682791149` or≤0; report best s/D/values/hist/coverage/timing |
| Status | **FULL exact16807 scan completed** (wall101.71s, total script112.67s). K15 verified D423,Rphi `.721743971162774`; s=0 n18 product verified D1269,Rphi **`.874234634116429`**, R2 `.504091657858472`, RJ `.430845652690393`, Rfull `.115200572838033`, rank6/hitting. **Best shear Rphi `.866100712550482` at s=(0,0,0,0,5), D1551, R2 `.513544025630727`, RJ `.414234249963`, Rfull `.000869261739`** — improves the product baseline by `.008133922` but remains ABOVE current n18 record `.859365582298` by `.006735130`; no shear below n18 record or n9, no Rphi≤0/R2≤0. Best shear R2 `.459848604920512` at s=(2,2,0,0,0),D1287,Rphi `.924333534345`. D range1209–2463. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase51.md](README_phase51.md), [README_phase50.md](README_phase50.md).
Natural logs.

---

## 0. Construction and verification

- **K15 record rows** (Phase51, verified here): D423, rank5,
  Rphi **`.721743971162774`**, R2 `.422840446769818`, RJ
  `.349594441602`, Rfull `.033949361749380`.
- **F7^5 shear extension to n18** (rank5→rank6): let L=(1,2,3),
  v=(1,1,6)∈L⊥ box, w=3^{-1}v=(5,5,2), w·v=1. For
  s=(s_0,...,s_4)∈F7^5:
  ```
  K18(s) rows i=0..4: [ K15_row_i | s_i * w ]
  row 6:               [   0_15   |   L    ]
  ```
  7^5=**16807** shears. D18 depends only on s:
  - d15 with K15 d15=0 and d3'=0;
  - d15 syndrome `−s` with d3'=v;
  - d15 syndrome `+s` with d3'=−v.
  Here d15 ranges in `{0,±1}^15`; D15 syndrome grouping was done
  efficiently via K15=K12p⊕L3, with K12p the first12 columns of K15
  (verified D141, Rphi `.569253308209119`) and D12 box531441 offsets
  grouped into2401 syndromes. This avoids enumerating 3^15 offsets and
  exactly reproduces D sizes and D-trie values.
- **s=0 product K15⊕L3:** D **1269**, **R2 `.504091657858472`**,
  **Rphi `.874234634116429`**, RJ `.430845652690393`, Rfull
  `.115200572838033`; baseline verified both by `trie21.trie_eval` and by
  independent optimized prefix DP (agreement ≤1e−13). This matches target
  `Rphi .874234634117`,D1269.
- **rank6/hitting all117648 nonzero n18 coefficient words for all shears:**
  structural proof: for coefficient (a∈F7^5,t∈F7):
  - t=0,a≠0: first15 coordinates are a·K15, hit because K15 is hitting;
  - a=0,t≠0: last3 coordinates are t·L, and every nonzero multiple of
    L=(1,2,3) has a coordinate in{3,4};
  - a≠0 (any t): first15 coordinates a·K15 hit.
  So every nonzero (a,t) hits; rank6 because K15 rows are independent on
  first15 and last row `[0|L]` is independent. Brute `hits_34` check on
  baseline +8 random shears (117648 words each) returned all true.

---

## 1. Full scan results (all16807 shears)

Optimized exact prefix-DP over D18(s) with cached φ values; every shear
evaluated R2,Rphi,RJ,Rfull and D size. Full scan wall **101.71 s**;
total script **112.67 s** (includes D12 grouping, baseline/trie21 checks,
brute hitting samples). All16807 rows saved in
`outputs/n18_shear_scan.json` (columns s0..s4,D,R2,R_phi,R_J,R_full).

- **Count:** 16807/16807, no skipped/failed.
- **D range:** **1209–2463** (baseline1269; best-Rphi1551).
- **Rphi range:** **`.866100712550482` – `1.28800550394957`**.
- **R2 range:** **`.459848604920512` – `.931682926029269`**.
- **Best Rphi: s=(0,0,0,0,5)** (also s=(0,0,0,0,2) same value):
  - **D1551**, **Rphi `.866100712550482`**, **R2 `.513544025630727`**,
    **RJ `.4142342499631866`**, **Rfull `.000869261739274485`**.
  - This improves s=0 product `.874234634116` by `.008133921566` but is
    **above current n18 record `.859365582298`** by `.006735130252`.
- **Second/bottom rows:** s=(0,0,0,0,0) product `.874234634116`,D1269,R2
  `.504091657858`; s=(0,0,0,0,3)/(0,0,0,0,4) `.896763019855`,D1551.
- **Best R2: s=(2,2,0,0,0)**, D1287, **R2 `.459848604920512`**, Rphi
  `.924333534344918`, RJ `.385102025307104`, Rfull `.048114763230082`.
- **Histogram Rphi** (bins left incl,right excl):
  `[.85,.87):2`, `[.87,.90):3`, `[.90,1.00):438`, `[1.00,1.10):5902`,
  `[1.10,1.20):7828`, `[1.20,1.30):2634`; none below.85 or≥1.30.
- **Counts vs targets:** Rphi below n18 record `.859365582298`: **0**;
  below n9 `.429682791149`: **0**; Rphi≤0: **0**; R2≤0: **0**.
  No shear improves the current global n18 record; the product baseline
  itself is above it; best shear is an intermediate product-family value.
- **Coverage/timing:** exact full F7^5 scan, 16807 shears; total wall
  `112.67 s`. No approximate minima; no histogram interpolation.

---

## 2. Artifacts / reproduction

- `scripts/n18_shear_scan.py`: explicit K15/F7^5 shear construction,
  efficient K15=K12p⊕L3 syndrome grouping, optimized exact prefix DP
  (int64 prefix codes; cached exact φ(C)), full16807 scan, structural
  rank/hitting proof notes plus brute hitting samples, trie21 baseline
  verification.
- `outputs/n18_shear_scan.json`: K15, K12p, K18(s=0) product values,
  baseline check, hitting samples, full16807 rows (s0..s4,D,R2,R_phi,R_J,
  R_full), best values, D range/hist data and timing.
- Uses copied `trie21.py`, `phi_collision.py`, `entropy_lib.py`.
  No pycache/network/installs/git; writes only this member directory.

**Not done:** order variants/local search on best shear; other hitting
lines; n18 twists beyond this F7^5 family; proof. No below-n18-record or
below-n9 Rphi; no Rphi≤0/R2≤0; no unconditional Theta claim; EOH out of
scope.

---

## 3. Handoff to lead

- K15 verified D423,Rphi `.721743971162774`; s=0 n18 product D1269,
  Rphi `.874234634116429`, R2 `.504091657858472`, RJ `.430845652690393`,
  Rfull `.115200572838033`; rank6/hitting proof all shears; brute samples
  baseline+8 pass.
- **Full16807 exact scan done (101.71s scan /112.67s total).** Best Rphi
  **`.866100712550482` at s=(0,0,0,0,5)** (also ...2),D1551,R2
  `.513544025630727`,RJ `.414234249963`,Rfull `.000869261739`; improves
  product baseline by `.008133922` but **does not beat n18 record
  `.859365582298`** (above by `.006735130`). Best R2
  `.459848604920512` at s=(2,2,0,0,0),D1287,Rphi `.924333534345`.
- D range1209–2463; Rphi range `.866100713–1.288005504`; R2 range
  `.459848605–.931682926`; histogram above. Zero rows below n18/n9 or
  nonpositive. No proof; no unconditional Theta claim.
