# c7-pod-e/p75-w1 — Phase 75: n24 = n21 D7633 ⊕ line(1,2,3), full exact verification

**Member:** `c7-pod-e/p75-w1` (parent `c7-pod-e`; Phase75 Pod E entropy). **Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. **Phase:** 75 (goal round 74). Finite exact verification of one explicit record; corridor unchanged; no unconditional Theta claim; EOH out of scope.

**Status: PASS — 139/139 checks across four scripts, `all_pass=True`.**
- `outputs/00_selftest.json`: 25/25 (cross-library constants, phi, RREF, line factor)
- `outputs/01_baseline_n21_D7633_verification.json`: 43/43 (baseline n21 D7633)
- `outputs/02_product_n24_verification.json`: 43/43 (product n24)
- `outputs/03_record_comparison.json`: 28/28 (old n24 record recomputation + exact deltas)

## Headline

Constructed **K24 = block_diag(K21_D7633, line(1,2,3))** (7 n21 rows padded `[+0,0,0]`, plus row `[0^21,1,2,3]`): **rank 8**, **pivots `[0,1,2,3,4,5,13,21]`**, canonical RREF, **hitting bad 0 / 5,764,800 nonzero** rowspace words, **D = 7633·3 = 22,899**.

| metric | new n24 (n21 D7633 ⊕ line) Decimal80 | float render (TL_np) | old n24 (D2069 ⊕ K6min) float (TL_np) | exact new − old (Decimal80) | verdict |
| :--- | ---: | ---: | ---: | ---: | :--- |
| **R_phi** | `1.1131703946954543636752323218165418627416761785127515261138910580845466376871153` | `1.113170394695536` | `1.1169961080014525` | **−0.0038257133059318262418598936238986479792780787505432107258357369422319042420391** | **IMPROVES (new n24 R_phi record)** |
| R2 | `0.7010905112051838968643374865917004170899948021018680329330903761471192922567997` | `0.701090511205309` | `0.6929631464546269` | `+0.0081273647506489428722947266814862902855738630859854918109036933265836438591259` | regresses |
| R_J | `0.5174854656296632695537475951141670233924578411729300162634895675222531019418818` | `0.5174854656298775` | `0.5174412455217761` | `+0.0000442201080228683465249864977531542132826682342041456682206712769519033672570` | regresses (tiny) |
| R_full | `-0.4128922790457310533522163993131885936111385392900835697516336156733456156305811` | `-0.41289227904561` | `-0.31796343615631706` | `−0.0949288428893329368266862232024669263293584296787781355220730643472125412000062` | **IMPROVES** |
| Ea | `8.3037339471284523716398783075062042570995358784398179300548397484599814463106129` | `8.303733947128265` | `8.130234981800264` | `+0.1734989653280594093077326107241752582551442288799955149999350789838291815019492` | higher |
| target | `4.8897584096577785792506590005937240401024761694496010288484568561635864185867512` | `4.889758409657667` | `4.787591356837665` | `+0.1021670528200363887442380594693924483289605580433857218121574359738833626919857` | higher |
| C_full | `0.011368986302899902262966184244586916138987533965407812105822662893045668402270650` | `0.011368986302899795` | `0.011451575952486526` | `−0.000082589649586673887405360746852377715330910471887966546983417175009407561158271` | lower |
| Z | `10.509473441956600183053041368687689075358434600677376043761264458343889234476178` | `10.509473441956604` | `10.509473441956604` | exact equal | identical |
| H−L = ln Z | `2.3522770829636175285305137549711279026677717563532328590595561102326733851211435` | `2.352277082963618` | `2.352277082963618` | exact equal | identical |

Old n24 `R_phi` renders: brief float `1.1169961080014525` (recomputed TL_np exactly) and decimal render `1.1169961080013862` (float of Decimal70 string). New `R_phi` float renders across independent paths: TL_np/AL_float `1.113170394695536`, TL_ref `1.1131703946951923`, XCHECK `1.1131703946954632`; authoritative Decimal80 value above. Relative R_phi improvement `0.003425001464666767...`. **Verdict: new R_phi and R_full records (and lower C_full), but NOT Pareto-dominant: R2 and R_J regress; Z/H−L are exactly identical; D grows 22,759 → 22,899 (+140).**

## Baseline n21 D7633 (PHASE75_BRIEF line 7) — verified 43/43

- Canonical RREF rank 7, pivots `[0,1,2,3,4,5,13]`, pivot identity block; NL/AL/TL RREF implementations agree.
- **Hitting:** staged bad 0; four independent exact brutes over all **823,542** nonzero coefficient vectors (`NL.full_hitting_bad_brute`, own chunked int16 brute, `AL.hitting_brute`, `TL.brute_hitcheck`) all **bad 0** (zero word is the only non-hitting vector, as expected).
- **D = 7,633** (lex digest `a1ab4832741982fb0668f1be7a0f8241f3f0832b232e050d660db4616bfa934f`):
  - `NL.buildD` 10+11 MITM: 7633 rows, symbols `{0,1,6}` (signed `{-1,0,1}`), all in kernel, distinct, weights match, zero row present;
  - independent free-variable nullspace enumeration over **3^14 = 4,782,969** assignments: identical lex set, histogram, digest;
  - `AL.build_D_mitm` at splits `[10,11,9,12]`: all 7633 and lex-equal;
  - independent full-syndrome **DP over F_7^7**: exact weight histogram matches MITM and sums to 7633 (2.6 s).
- **Stats (full D prefix trie) five paths** (`NL.stats_from_D`, `TL.trie_stats_np`, `TL.trie_stats_ref`, `AL.trie_float`, pure-Python `XCHECK` recursive): max pair diff `1.79e-12`; per-level EP/EL/EC max diff `3.84e-13`; H−L=lnZ identity max diff `5.77e-15`.
- Brief float match: `NL_fast` equals every PHASE75_BRIEF float **exactly** (all abs diffs 0.0): `R_phi 0.9606797317418057`, `R2 0.6198393001165323`, `R_J 0.43623425454101294`, `R_full -0.4941434901343822`, `Ea 7.539485984017253`, `target 4.43972136265206`, `C_full 0.01934003706397179`, `Z 7.832192218161073`; all other paths agree within 1e-10 (float64 summation order).
- **Decimal80** trie: `R_phi = 0.9606797317418040396411121408238187008414296847184380401800204474696411078559477`, matching the brief/w2 70-decimal reference (`...4474696411`) to `7.9e-72`; all nine Decimal80 metrics match w2's reference strings to `<1e-58` (actual ~1e-71). Decimal70 `R_phi = ...447470162` vs w5's `...447470052` (1.1e-67 difference from row-order rounding at prec 70; consistent with Decimal80).
- Weight histogram: `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,20:40,21:2}`.

### line(1,2,3) factor (also verified in selftest 25/25)

- rank 1, pivots `[0]`, D = 3: `{(0,0,0),(1,1,-1),(-1,-1,1)}` (brute over 3^3, MITM, nullspace enum, DP all agree); hitting bad 0 / 6 nonzero words (NL/AL/TL); stats across all paths max pair diff `8.9e-16`, matching brief floats: `R_phi 0.1524906629536505`, `R2 0.08125121108865302`, `R_J 0.08125121108865302`, `R_full 0.08125121108865302`, `H−L 0.2940346353704522`, `Z 1.341830377654359`.

## Product n24 = n21 D7633 ⊕ line(1,2,3) — verified 43/43

- **Rank/RREF:** shape 8×24, canonical RREF, rank 8, pivots `[0,1,2,3,4,5,13,21]`, pivot identity block; NL/AL/TL agree. Rows are exactly the 7 n21 rows padded with `[0,0,0]` plus `[0^21,1,2,3]`.
- **Hitting brute over all 7^8−1 = 5,764,800 nonzero coefficient vectors: bad 0** in three independent implementations (own chunked int16 brute, `AL.hitting_brute`, `TL.brute_hitcheck`: total words 5,764,801 incl. zero; bad including zero = 1, nonzero bad = 0, hit = 5,764,800). Structural argument recorded: each factor rowspace is hitting with bad 0, so any nonzero product codeword `(aK21, bL)` has a nonzero factor word hitting `{3,4}` mod 7.
- **D = 22,899** (lex digest `df34f17fb9c79a2e8379bd80ad3fc698634ba1766bbd5e250088be6773e4ebcd`), three exact routes:
  1. **Cartesian product** of D(n21 D7633) (7633) × D(line) (3) = 22,899 rows; all in kernel, `{-1,0,1}`, distinct, zero word present; row weights = factor weight sums; histogram equals convolution of factor histograms.
  2. **MITM** (`AL.build_D_mitm` on K24) at splits `[12,11,13,10]`: all 22,899 rows and lex-equal to the Cartesian product (same digest).
  3. **DP** over the full syndrome group F_7^8 on K24: exact weight histogram equals MITM, size 22,899 (12.8 s); factorized DP (F_7^7 DP on K21 convolved with line DP) also equals it.
- **Full product-D prefix-trie stats** on the materialized 22,899×24 D, four paths (`TL.trie_stats_np`, `TL.trie_stats_ref`, `AL.trie_float`, pure-Python `XCHECK` recursive): max pair diff `1.60e-12`; values above. Weight histogram: `{0:1,3:4,4:6,5:14,6:18,7:50,8:104,9:172,10:330,11:514,12:858,13:1306,14:1762,15:2464,16:2932,17:3038,18:3126,19:2846,20:1964,21:958,22:348,23:80,24:4}`.
- **Additivity** verified against independently evaluated factor tries:
  - `R_phi, R2, R_J, R_full, Ea, target` additive; `Z, C_full` multiplicative; `H−L = ln Z` additive; per-level `EP/EL/EC` concat (lengths 21+3 = 24) matches product levels.
  - Float max |product − additive prediction| = `1.31e-12`; per-level concatenation max diff = `6.04e-13`; factor-path agreement `1.48e-12` (n21), `4.4e-16` (line).
- **Decimal80** (full product trie at prec 80, plus factor tries): product Decimal80 equals additive factor identities for all nine metrics to `<8.5e-76`; `H−L = ln Z` holds to `2.6e-76`; product Decimal80 vs float paths agree to `<1.3e-12` (float summation order).
- **Brief expected float checks:** all four paths match the brief's expected product floats within `5e-12` (max `1.39e-12`, XCHECK R_J; TL_np max `2.12e-13`). Expected additive predictions from actual factor floats: `R_phi 1.1131703946954553`, `R2 0.7010905112051853`, `R_J 0.517485465629665...`, `R_full −0.412892279045729...`, `H−L 2.3522770829636175`, `Ea 8.303733947128...`, `target 4.889758409657...`, `C_full 0.011368986302899...`, `Z 10.50947344195660`; the exact Decimal80 renders above are authoritative.

### Record trade-offs (new vs old n24)

- Old n24 record recomputed from its canonical factor rows `n18 D2069 ⊕ K6min`: rank 8, pivots `[0,1,2,3,5,9,18,19]`, **D = 22,759**, hitting brute bad 0 / 5,764,800 (own + AL), D via factor nullspace enumeration + Cartesian product + MITM split-12 cross-check, stats paths agree `3.4e-13`, exact match to PHASE70/72 brief floats (`R_phi 1.1169961080014525`, etc.) and Decimal70 reference strings (`<4.3e-66`).
- **Improvement:** `R_phi` old → new = `1.1169961080013861899... → 1.1131703946954543637...`, exact improvement `0.00382571330593182624...` (≈ `3.8257e-3`, relative `3.4250e-3`). `R_full` improves by `0.09492884288933294`; `C_full` decreases by `8.25896495867e-5`.
- **Costs/regressions:** `R2` increases by `0.00812736475064894`; `R_J` increases by `4.42201080229e-5`; `Ea` increases by `0.17349896532806`; `target` increases by `0.10216705282004`; D increases by 140 words (22,759 → 22,899); pivots change. Not Pareto-dominant.
- **Structural note:** the new and old n24 weight histograms are **not equal**, yet **Z and H−L = ln Z are exactly equal**: the integer weight-difference polynomial `Σ_w h_w t^w` has coefficients `[0,0,0,0,0,-2,-4,0,-4,-4,14,30,64,42,140,478,416,-102,-424,-366,-168,-34,40,24]` and reduces to `[0,0,0]` modulo `m(t)=t^3−2t^2−t+1` (the minimal polynomial of `u=1/(2cos(π/7))`). In contrast, the `C_full` numerator difference polynomial `Σ_w h_w t^{2w}` reduces to `[-36782227629211916, 20412596339119940, 82648915262132260] ≠ 0`, so `C_full` genuinely differs. Decimal80 residual equality is only row-order rounding (`7.5e-77` for Z, `8.2e-77` for H−L).

## Files

- `README.md` (this file), `submission.json` (concise machine-readable submission), `outputs/SUMMARY.json`.
- `scripts/`:
  - reused read-only provenance copies: `tensor_lib.py` (Phase66/70/74 TL), `n21_lib.py` (Phase74 w1 NL), `audit_lib.py` & `crosscheck.py` (Phase74 w5 AL/XCHECK), `p75_lib.py` (brief rows, exact enumeration, int16 brute, helpers);
  - `00_selftest.py` → `outputs/00_selftest.json`;
  - `01_verify_baseline_n21.py` → `outputs/01_baseline_n21_D7633_verification.json` (+ `.log`);
  - `02_verify_product_n24.py` → `outputs/02_product_n24_verification.json` (+ `.log`);
  - `03_compare_old_n24.py` → `outputs/03_record_comparison.json` (+ `.log`);
  - `04_write_submission.py` → `submission.json` + `outputs/SUMMARY.json`;
  - `run_all.sh` runs the whole pipeline with the pinned Python.

Reproduce (from this member directory):
```
bash scripts/run_all.sh
```
Approximate wall times on this machine: selftest 0.2 s; baseline 28 s (inc. Decimal80+70); product 48 s (inc. full F_7^8 DP 12.8 s and Decimal80 tries); comparison 17 s.

## Caveats

- Exact verification of this explicit block_diag record only; finite record search/verification is **not** a proof of global optimality and gives no all-n statement. The Theta(C7) corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged; no unconditional Theta claim; EOH out of scope.
- Float64 stats differ between independent summation orders by up to ~1e-12; Decimal80 values are authoritative for exact comparisons and all deltas above are Decimal80 except where labelled float.
- The new n24 improves R_phi and R_full (lower) and lowers C_full, but regresses R2 and R_J; report it as an R_phi/R_full record with those trade-offs, not as a Pareto improvement over the old record.
