# c7-e-w3 Phase 96 submission — FINAL

**Role:** independent verification (formula/weights/additivity, Phase95
baseline, validator, rank-1 bounds, nested-F2 candidates, propagation DP
closure).  **Finite R_phi certificates only; corridor unchanged; no global
Theta(C7) claim.**

## Evidence summary

- `01` PASS **133/133** (~101 s): factor ranks/hitting (n3..n21 direct
  exhaustive scans bad0; n24 direct 5,764,800 bad0; n27/n30new by product/F2
  factor theorem), D tables `3,11,47,153,563,2069,7721,23163,97243,355543`,
  fresh full n12/n21 FFT spectra (only ±t12 / ±t* below baseline), exact
  Decimal coset values, and the eight Phase95 records (ranks 8,11,12,13,14,
  15,16,17; D=22,755 / 1,158,705 / 4,262,875 / 15,665,893 / 58,460,833 /
  175,382,499 / 736,296,971 / 2,698,013,711; exact R_phi tokens match w5
  Decimal230 to <1e-215).
- `02` PASS **222/222**: brute-force exact tests of the general F2 mixture
  with multi-column / rank>1 U (rank-2 K6 tests), hitting A => constant Z_A
  and p_B weights; non-hitting A p_B formula fails (2.68e-2) while general q
  formula stays exact; D formula/weight histograms and U=0 additive/product
  identities exact.  R_phi/R2/Ea/target/HminusL mixture; R_J/R_full are not
  linear mixtures under mixing.
- `03`: exhaustive rank-1 over all linear functionals for d_B<=7
  (B=n3,n6,n9,n12): optimal gain equals best single-coordinate gain in all
  eight tested (A,B) pairs; exact ternary-functionals enumeration also for
  d_B<=11; heuristic coordinate ascent for larger B finds no improvement over
  the best coordinate (not a proof).  Universal bound
  `G <= delta_A(1-p_B(0))`; remaining bounds n36..n51 1.7e-4..2.6e-4,
  n33 <=1.334e-3, n24 exact 0.
- `04`: exact validator supports `{n,A,B,U}`, rank-1 `{n,A,B,ell}`, explicit
  `{K}`; recursive F2 hitting certificate; exact D size/materialization,
  Decimal mixture all metrics, direct trie cross-check and LOWER/TIE/WORSE.
  Self-test **PASS 76/76** (wall 141 s): all eight records TIE; n24 D=22,755
  materialized with all-metric Decimal match; n33 D=1,158,705 materialized
  with float-trie match; U=0 n24 direct sum WORSE with D=23,163.
- `05` PASS **450/450**: exact nested-F2 verification.  Record coordinate
  pnz arrays match w1 float to <=2.23e-16 with identical best j
  (13,31,28,31,34,37,40,43); full Phase95 record stats match w5 tokens
  <1e-215 (own R_J included; see caveat); all 16 nested pairs computed; the
  improving pairs/lengths match w1's 9 improvements / 8 lengths.  Verified
  nested candidates:

  | n | A' | B' length | j | rank | D | exact R_phi prefix |
  |---|---|---|---|---|---|---|
  |45|n21|24|13|15|172,312,299|2.045838826880699631948027401740906350403|
  |54|n12|42|34|18|8,791,677,369|2.450731391890805354186050257887718166639|
  |57|n21|36|28|19|32,345,284,499|2.580683479524308776860044500710527529232|
  |60|n21|39|31|20|118,867,596,917|2.713337323670910870524617888311295502137|
  |63|n21|42|34|21|443,581,757,513|2.840086430179001913150929902594562010883|
  |66|n21|45|37|22|1,330,745,272,539|2.992577093132652237185050083587285172783|
  |69|n21|48|40|23|5,586,777,055,099|3.132302610887621848929591840097847512195|
  |72|n21|51|43|24|20,466,715,513,399|3.258812999753183054984822557285600641652|

  All K matrices rank/hitting certified recursively; D sizes match w5.
  **Caveat:** w5's Phase96 nested audit R_J is a linear mixture
  `R_J(B')+sum q R_J(A'(t))`, not the exact trie R_J (average x-level
  collision expectations before `-ln`).  Own R_J matches direct n24 Decimal
  trie; R_phi,R2,R_full,Ea,target,Z,C_full,pnz,D all match w5 <1e-210, only
  R_J differs (~1e-2).  Do not use w5's nested R_J column.
- `06` PASS **301/301**: exact Decimal DP reproduces Phase95 `new_DP_records`
  for all n<=300; adding the eight nested blocks improves **84 lengths**:
  `{45} U {3k: 54<=3k<=300}` (n48,n51 unchanged).  Exact Phase96 tokens in
  `outputs/06_phase96_tokens.json`; e.g. n45..n72 values in
  `outputs/05_nested_candidates.json` / `06` JSON; n300 new
  `13.545823009217146309514180146945122024635085659573…` (delta
  −6.54131751560183e-4).  All-copy thresholds for further lowering each
  nested block (full table in `06` JSON):

  | nested L | any-drop lowers | smallest positive required drop (n) |
  |---|---|---|
  |45|5 lengths: 45,108,171,234,297|1.54105229759938e-5 (87)|
  |54|12 lengths: 54,75,96,...,285|5.85115273497356e-3 (111)|
  |57|4: 57,120,183,246|1.00813110982743e-6 (225)|
  |60|22 lengths (JSON)|8.99857276489432e-7 (111)|
  |63|71 lengths (JSON)|8.99857276489432e-7 (114)|
  |66|4: 66,129,192,255|1.51661507999250e-4 (108)|
  |69|1: 69|2.38717642529837e-4 (90)|
  |72|22 lengths (JSON)|6.83295596583768e-3 (129)|

  Threshold vs rank-1 bounds: no further rank-1 improvement for B with
  d<=7 is exact; for larger B heuristic finds none, but rigorous bounds
  (1.7e-4..2.6e-4) are larger than some smallest positive thresholds, so
  bounds alone do not prove no source improvement can ever cross a threshold.
- `07` PASS **98/98**: own nested verification vs w5 Phase96 nested audit
  (`R_phi,R2,R_full,Ea,target,Z,C_full,pnz,D,rank,pivots` + Phase95 rebuild);
  R_J discrepancy documented above.

## Files

`README.md`, `submission.json`, `submission.md`,
`scripts/{01..07,lib96,own_lib,hit_lib,mitm30_lib}.py`, and `outputs/` JSON+
logs for every step.  No peer code imported; writes only under this member.
