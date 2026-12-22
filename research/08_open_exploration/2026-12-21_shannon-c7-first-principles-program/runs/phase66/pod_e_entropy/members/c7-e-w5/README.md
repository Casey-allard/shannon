# c7-e-w5 — Phase 66 independent PTC audit: n18new = n15new ⊕ line PASS (new n18 additive record); n21/n24 no new record; n18new² is n36 not n24

**Member:** `c7-e-w5` (Pod E `pod_e_entropy`), Phase 66, timeline `tree-6be26c8968d658d3`.
**Final status: PASS** — **819/819** independent checks pass (`outputs/ptc_phase66_report.json/.txt`; 37 n15/n18 checks + 190 combo checks + 592 cross-check/w3 checks).
**Write scope:** only `runs/phase66/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. Finite additive constructions only; no all-n proof, no Θ(C7) claim; EOH out of scope.

## Bottom line

| Claim | Independent verdict |
|---|---|
| n15new baseline (Phase-65 record) | **PASS** — rank 5, pivots `[0,1,2,4,5]`, hitting bad 0/16806, D **539** (MITM and direct 3^15 agree), Rφ `.7019461729036851` |
| **n18new = n15new ⊕ line(1,2,3)** | **PASS — NEW n18 additive Rφ record.** rank 6, pivots `[0,1,2,4,5,15]`, hitting bad 0/117648 (brute), D **1617** = 539×3 (MITM = exact cartesian D15×Dline). Rφ **.8544368358573444** direct / **.8544368358573355** additive (brief prediction .8544368358573396) |
| vs previous n18 record .8559356846309742 (D153⊕K6min) | **Beats it** by **.00149884877364** (old recomputed .8559356846309862 direct / .8559356846309780 additive; brief .8559356846309742) |
| new n21 combos vs old n21 record .9887710714387481 | **No new n21 record.** Old D153⊕C1 .9887710714387494 additive (.9887710714388813 direct) remains lowest; A .9987935772450436 (+.0100225058), B 1.0069274988109861 (+.0181564274) |
| new n24 combos vs old n24 D153² 1.1181765605792 | **No new n24 record.** D153² 1.118176560579239 additive (1.1181765605790623 direct) remains lowest; A 1.151284240198694 (+.0331076796), B 1.131628964052815 (+.0134524035), extra D 1.1594181617646366 (+.0412416012) |
| brief "n18new² under n24 options" | **CORRECTED: dimension 36, not 24.** rank 12, D 1617²=2614689, Rφ 1.70887367171467 additive. It is `n18new ⊕ n18new` (n36) and is excluded from n24 comparisons |
| sibling w1/w2/w3 claims | Audited after they completed: **590/590 checks pass**, 0 failures; all agree on the verdicts above |

Rφ stays **positive** everywhere (no Rφ≤0; no negative R2 in these constructions). These are finite additive constructions, not global optima.

## Method (written from scratch; no prior pod code imported)

`scripts/ptc_lib.py`: F7 RREF/rank; exhaustive hitting by enumerating all `7^rank` rowspace words in chunks and testing for a coordinate in `{3,4}`; D = `K^⊥ ∩ {-1,0,1}^n` by exact meet-in-the-middle syndrome matching (split ⌊n/2⌋/⌈n/2⌉), plus direct brute enumeration of all `3^n` box vectors for n ≤ 12 and for n15new (3^15 = 14,348,907); exact cartesian-product set checks for block-diagonal products; sequential prefix-trie statistics with `p(d) ∝ u1^wt(d)`, `u1 = 1/(2cos(π/7))`; `φ(C)` = exact two-valued-extremizer minimum over m ≤ 7 atoms (clamped C∈[1/7,1]).

Definitions: `target = E[wt]·ln(1/u1)`, `Rφ = Σ_i E[φ(C_i)] − target`, `R2 = Σ_i E[−ln C_i] − target`, `R_J = −Σ_i ln(E[C_i]) − target`, `R_full = −ln(Σ_d p_d²) − target`, `H−L = H(p) − target = ln Z` (verified). Values are for the contiguous block coordinate order given in the brief (factor 1 coords, then factor 2, …). `Rfull` may be negative; only Rφ is the live positivity target.

## 1. n15new baseline — verified (`outputs/ptc_phase66_n15_n18_audit.json`)

- rank **5**, pivots `[0,1,2,4,5]`; hitting **bad 0 / 16,806** nonzero (16,807 total, zero excluded), brute force.
- D = **539**; MITM (7+8) and direct enumeration of all 3^15 box vectors agree exactly (identical sorted sets).
- Rφ `.7019461729036851` (brief `.7019461729036891`, Δ −4.0e-15), R2 `.42917146275873286`, R_J `.31821269425233556`, R_full `−.1876798872364418`, H−L `1.4701731768522608` (= ln Z), Ea `5.02670794485529`, target `2.9600403388104235`, C_full `.06251426854509566`, Z `4.349988393135242`.
- line(1,2,3) factor: rank 1, bad 0/6, D = 3, Rφ `.1524906629536505`, R2 `.08125121108865302`, RJ `.08125121108865235`, Rfull `.08125121108865258`, H−L `.2940346353704521`.
- All brief n15 values confirmed to ≤5e-15 (float accumulation order only).

## 2. n18new = n15new ⊕ line — NEW n18 ADDITIVE RECORD (`outputs/ptc_phase66_n15_n18_audit.json`)

Construction `K18 = blockdiag(K15new, [1,2,3])` = rows `[n15new rows | 0^3]` + `[0^15 | 1,2,3]`.

- rank **6**, pivots `[0,1,2,4,5,15]` (= 5+1; RREF as constructed).
- hitting **bad 0 / 117,648** nonzero (117,649 total), exhaustive brute force.
- D = **1617** = 539×3 by MITM (9+9), and the MITM set equals the exact cartesian product `D15 × Dline` (1617 rows, same digest `a7c135952b2bda3a9e73bd2540d29d205fa666a89997712b094abd22bdf59930`).
- **PTC values (direct full-D trie | additive factor sum | brief prediction):**

| quantity | direct full-D trie | additive = n15new + line | brief predicted |
|---|---:|---:|---:|
| **Rφ** | **.8544368358573444** | **.8544368358573355** | .8544368358573396 |
| R2 | .510422673847398 | .5104226738473858 | .510422673847386 |
| R_J | .3994639053409772 | .3994639053409879 | .399463905340992 |
| R_full | −.10642867614778817 | −.10642867614778923 | −.106428676147787 |
| H−L | 1.7642078122227125 | 1.764207812222713 | 1.764207812222712 |

Ea `5.790955907966493`, target `3.4100773858161424`, C_full `.03674883664773277`, Z `5.83694656835274`.
Additivity checks pass: Rφ/R2/RJ/Rfull/H−L/Ea/target additive; C_full and Z multiplicative; EC levels concatenate (max diff 6e-15); weight histogram is the factor convolution. Direct trie vs additive agrees within 1.1e-14.

- **New n18 record:** old n18 = D153 ⊕ K6_Rphimin, independently recomputed: rank 6, pivots `[0,1,2,3,12,15]` (with brief K6min), D **1683** = 153×11, bad 0/117,648 brute, Rφ **.8559356846309862** direct / **.8559356846309780** additive (brief .8559356846309742). Delta new−old = **−0.00149884877364** (improvement `.00149884877364`, brief-consistent). This is the new finite **n18 additive Rφ minimum**; still positive and far above n9 `.429682791149`.

## 3. Additive combos n21/n24/n36 (`outputs/ptc_phase66_combos_audit.json`)

Every factor was independently re-audited: line(1,2,3) rank1 D3; K6_Rphimin rank2 D11 (Rφ .2968474043413585); n9 C1 rank3 D41 (Rφ .4296827911491299); n12 D153 rank4 D153 (Rφ .5590882802896195); n15new rank5 D539. All factor values match the brief/phase63 records within 1e-14.

Every product below was built as a block-diagonal matrix and audited: **rank** = sum of factor ranks (RREF pivots = concatenated shifted factor pivots); **hitting** brute for all ranks ≤ 8 (bad 0 over all 7^rank−1 nonzero words; 117,648 / 823,542 / 5,764,800 words); **D** by MITM and set-equal to the exact cartesian product of factor D sets (size = product); **additivity** of Rφ/R2/RJ/Rfull/H−L/Ea/target and multiplicativity of C_full/Z, EC concatenation, weight-histogram convolution all verified. (n36 rank 12 is audited via the exact product theorem, not brute force.)

| object | dim | rank | D | pivots | Rφ direct | Rφ additive |
|---|---:|---:|---:|---|---:|---:|
| n18 new: n15new⊕line | 18 | 6 | 1617 | [0,1,2,4,5,15] | .8544368358573444 | .8544368358573355 |
| n18 old: D153⊕K6min | 18 | 6 | 1683 | [0,1,2,3,12,15] | .8559356846309862 | .8559356846309780 |
| n21 A: n15new⊕K6min | 21 | 7 | 5929 | [0,1,2,4,5,15,18] | .998793577245146 | .9987935772450436 |
| n21 B: n15new⊕line⊕line (=n18new⊕line) | 21 | 7 | 4851 | [0,1,2,4,5,15,18] | 1.0069274988110632 | 1.0069274988109861 |
| **n21 old: D153⊕n9C1** | 21 | 7 | 6273 | [0,1,2,3,12,13,18] | .9887710714388813 | **.9887710714387494** |
| n24 A: n15new⊕line⊕K6min (=n18new⊕K6min) | 24 | 8 | 17787 | [0,1,2,4,5,15,18,21] | 1.1512842401986187 | 1.151284240198694 |
| n24 B: n15new⊕n9C1 | 24 | 8 | 22099 | [0,1,2,4,5,15,16,21] | 1.1316289640526929 | 1.131628964052815 |
| n24 D (extra): n15new⊕line³ | 24 | 8 | 14553 | [0,1,2,4,5,15,18,21] | 1.1594181617645907 | 1.1594181617646366 |
| **n24 old: D153²** | 24 | 8 | 23409 | [0,1,2,3,12,13,14,15] | 1.1181765605790623 | **1.118176560579239** |
| n36: n18new² (NOT n24) | 36 | 12 | 2614689 | [0,1,2,4,5,15,18,19,20,22,23,33] | — | 1.7088736717146888 |

Full precision values (direct | additive):

- **n21 A** (n15new⊕K6min, D 539×11=5929): rank7, pivots [0,1,2,4,5,15,18], bad0/823542 brute. Rφ `.998793577245146` | `.9987935772450436`; R2 `.601126252708446` | `.6011262527082963`; RJ `.4641037137022108` | `.4641037137023998`; Rfull `−.13950877615788793` | `−.13950877615789503`; H−L `2.058242447593175` | `2.058242447593165`. Brief ≈`.998793577245`, R2 ≈`.601126252708`: matches.
- **n21 B** (n15new⊕line⊕line, D 539×3²=4851): rank7, pivots [0,1,2,4,5,15,18], bad0/823542 brute. Rφ `1.0069274988110632` | `1.0069274988109861`; R2 `.591673884936132` | `.5916738849360389`; RJ `.480715116429558` | `.48071511642964027`; Rfull `−.025177465059130544` | `−.02517746505913665`; H−L `2.0582424475931735` | `2.058242447593165`. Brief ≈`1.006927498811`: matches.
- **n21 old** (D153⊕n9C1, D 153×41=6273): rank7, pivots [0,1,2,3,12,13,18], bad0/823542 brute. Rφ `.9887710714388813` | `.9887710714387494`; R2 `.5955178546306152` | `.5955178546304518`; RJ `.45442414058998004` | `.45442414059030667`; Rfull `−.19154912281075243` | `−.1915491228107613`; H−L `2.0582424475931784` | `2.058242447593166`. Brief `.9887710714387481`; w3 Decimal `.988771071438745245` (our additive matches to 4e-15). **Old n21 record remains lowest; neither new combo beats it** (deltas vs brief old: A +.0100225058063, B +.0181564273722).
- **n24 A** (n15new⊕line⊕K6min, D 539×3×11=17787): rank8, pivots [0,1,2,4,5,15,18,21], bad0/5764800 brute. Rφ `1.1512842401986187` | `1.151284240198694`; R2 `.6823774637968123` | `.6823774637969493`; RJ `.5453549247914324` | `.5453549247910521`; Rfull `−.05825756506915525` | `−.058257565069242456`; H−L `2.3522770829637` | `2.3522770829636173`. Brief ≈`1.151284240199`: matches.
- **n24 B** (n15new⊕n9C1, D 539×41=22099): rank8, pivots [0,1,2,4,5,15,16,21], bad0/5764800 brute. Rφ `1.1316289640526929` | `1.131628964052815`; R2 `.6906229504100265` | `.6906229504102135`; RJ `.5208422673907025` | `.5208422673900064`; Rfull `−.23482432975689527` | `−.23482432975699918`; H−L `2.3522770829637185` | `2.3522770829636177`. Brief ≈`1.131628964053`: matches.
- **n24 D** (n15new⊕line³, D 539×27=14553): rank8, pivots [0,1,2,4,5,15,18,21], bad0/5764800 brute. Rφ `1.1594181617645907` | `1.1594181617646366`; R2 `.6729250960245796` | `.672925096024692`; RJ `.5619663275184017` | `.5619663275182927`; Rfull `.0560737460295746` | `.056073746029515925`; H−L `2.352277082963676` | `2.3522770829636173`.
- **n24 old D153²** (D 153²=23409): rank8, pivots [0,1,2,3,12,13,14,15], bad0/5764800 brute. Rφ `1.1181765605790623` | `1.118176560579239`; R2 `.6681327339576972` | `.6681327339579424`; RJ `.5035891349062673` | `.5035891349052717`; Rfull `−.28880936058031903` | `−.28880936058040785`; H−L `2.3522770829637007` | `2.352277082963618`. Brief `1.1181765605792`: matches. **Lowest among all tested additive n24 combos — D153² remains best n24 candidate.**

Direct full-D trie over D up to 23,409 carries float64 accumulation-order noise ≤~2e-13 relative to the additive factor sum; the additive sums agree with the brief and with w3's Decimal re-evaluation to ~1e-14. Both are reported above; no verdict depends on that noise (margins ≥0.0015).

### Dimension correction: n18new² is n36, not n24

The brief's third "n24 option" `n18new² (rank12, D1617²=2614689, Rφ~1.708873671715)` is **not an n24 object**: `n18new` has length 18, so its square has length **36**. Audited structurally as `n36 = n18new ⊕ n18new`: rank **12** (RREF pivots `[0,1,2,4,5,15,18,19,20,22,23,33]`), D = 1617² = **2,614,689** exactly (`D18 × D18`), hitting by the block-product theorem (both factors hit; any nonzero pair has a nonzero block, which hits `{3,4}`; 7^12−1 = 13,841,287,200 nonzero words — not brute forced). Additive values: Rφ `1.7088736717146888` (using our direct n18new stats; 2× brief-rounded = `1.7088736717146792`; brief rounded `1.708873671715`), R2 `1.020845347694796`, RJ `.7989278106819544`, Rfull `−.21285735229557634`, H−L `3.528415624445425`. This numeric value is correct as an n36 product and does not change the n24 conclusion.

## 4. Corrections / clarifications

1. **C1 (dimension):** brief lists `n18new²` under n24 options; it is dimension 36. Excluded from n24 comparisons; n24 verdict (D153² lowest) unchanged.
2. **C2 (k6min representative):** w1/w2/w3 use `k6min = [[1,0,3,4,6,2],[0,1,0,3,2,0]]` (RREF, pivots `[0,1]`) instead of the brief/phase63 matrix `K6_Rphimin = [[0,0,0,1,2,3],[3,1,2,0,0,1]]` (RREF pivots `[0,3]`). The two rowspaces differ, but their D sets are related by a **signed column permutation**: `D(peer)[i,j] = signs[j]·D(brief)[i, perm[j]]` with `signs = (1,1,1,1,1,−1)`, `perm = (0,3,2,5,4,1)`; weight histograms equal `{0:1,3:2,4:2,5:4,6:2}` and all scalar metrics agree within 2.3e-16 (EC levels max diff 1.1e-16). So the peers use a legitimate monomial representative; products and record claims are unaffected. Only pivot column labels of k6min-containing blocks shift (e.g. n18old pivots `[0,1,2,3,12,15]` with brief matrix vs `[0,1,2,3,12,13]` with the peer representative).
3. **C3 (float noise):** differences between direct-trie old-record recomputations and brief-rounded values are ≤~1.4e-13 (float summation order; w3's Decimal confirms the additive values). Not new records.
4. **C4 (extra combo):** an additional additive n24 combo `n15new⊕line³` (rank8, D14553) gives Rφ 1.15941816176464 additive, above D153²; it does not change the n24 conclusion.

## 5. Sibling outputs audited (`outputs/ptc_phase66_peers_audit.json`)

Polled w1/w2/w3 outputs under `members/c7-e-w1`, `c7-e-w2`, `c7-e-w3` (all completed before final snapshot):

- **w1** (`01_phase66_w1_products.json`, `02_n18new_direct_D.json`): all factor/product/verdict claims match our independent values. Its direct enumeration of all **3^18 = 387,420,489** box vectors independently found **D = 1617**; its D set exactly equals our MITM/cartesian D set and weight histogram matches. w1's top-level n36 product value differs from its own additive prediction by up to 1.74e-11 (it summed a synthetic 36-level array); its `additive_prediction` matches ours to 2.3e-14.
- **w2** (`01_verify_factors.json`, `02_n18new.json`, `03_combos.json`, `04_final_summary.json`): all factor/product/verdict claims match; all combo reports (including n=36 flag for `n24_C_n18new_sq`) checked. Its README summary row lists C(1.7089…) inside the n24 row without repeating the n=36 flag, but its combos JSON correctly gives `n: 36`; no mathematical overclaim.
- **w3** (`01_phase66_verification.json`, `02_summary.json`, log): 24/24 assertions True; its `metrics_double` for factors/products match ours; its **Decimal** re-evaluations (50 digits) for n15new (`Rφ .7019461729036831534…`) and n18new (`Rφ .8544368358573334774…`) agree with our float64 values to ~1e-14 and confirm the new n18 record; it also flags n36 and agrees no new n21/n24 record.
- Totals: **590 peer claim comparisons, 0 disagreements**; max |delta| = 1.742e-11 (w1's synthetic n36 level-array sum), ≤7.96e-13 for every other peer value. All four independent evaluators (w1, w2, w3, w5) agree on: n18new is a new additive n18 Rφ record; neither new n21 combo beats the old n21 record; no new n24 combo beats D153²; `n18new²` is n36.

## 6. Reproduce

```
cd scripts
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -u -B -W error 01_audit_n15_n18.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -u -B -W error 02_audit_combos.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -u -B -W error 03_audit_peers.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -u -B -W error 04_final_report.py
```
(01 ~3.3 s, 02 ~11.8 s, 03 <0.1 s, 04 <0.1 s on CPU; numpy 2.5.4, Python 3.15.0; notes: 03 reads w1/w2/w3 outputs as they existed at snapshot, all present.)

## Artifacts

- `scripts/ptc_lib.py`, `scripts/01_audit_n15_n18.py`, `scripts/02_audit_combos.py`, `scripts/03_audit_peers.py`, `scripts/04_final_report.py`
- `outputs/ptc_phase66_n15_n18_audit.json` (37 checks), `outputs/ptc_phase66_combos_audit.json` (190 checks), `outputs/ptc_phase66_peers_audit.json` (592 checks), `outputs/ptc_phase66_report.json`, `outputs/ptc_phase66_report.txt` (+ logs)
- `submission.json`
