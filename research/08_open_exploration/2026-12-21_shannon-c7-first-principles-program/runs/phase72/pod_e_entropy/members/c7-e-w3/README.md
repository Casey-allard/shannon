# Phase 72 / Pod E / `c7-e-w3` — n21 D6207 and n24 D22759 baseline verification, theory/order/neighborhood guidance

**Scope:** write only under `runs/phase72/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Role:** w3 baseline/theory verification and guidance only. **w3 claims no new record**; w1/w2 construct
and validate candidates, w5 owns the PTC audit. **All 291 checks pass** (`01`: 203, `02`: 88).
Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`; EOH out of scope.

## 0. Reproduction

```bash
cd runs/phase72/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh          # 01 (~11 s) + 02 (~4 min) + 03 build
```

- `scripts/own_lib.py` — this member's from-scratch library (own GF(7) RREF/rank/nullspace,
  brute hitting, MITM, float trie, Decimal trie, phi(C)); copied from this member's own
  Phase-71 directory. **No w1/w2/w5 evaluator imported.**
- `scripts/factors.py` — brief-pinned n18 D2069 rows, `line(1,2,3)`, `K6min` rows, brief floats,
  and this member's Phase-70 predicted Decimal-80 values (cross-check only).
- `scripts/hit_lib.py` — chunked full nonzero-codeword scan, single-hit critical-word extraction,
  exact single-entry survivor predictor, and direct all-scalings bad-count enumeration.
- `scripts/mitm_lib.py` — second, independent vectorized MITM D implementation + Cartesian products.
- `scripts/neighbor_lib.py` — exact syndrome-coset D assembly for single-entry edits
  (`K' d = Kd + delta*d_j*e_i`), validated against `own_lib.mitm_D` on samples including crossing edits.
- `scripts/01_verify_baselines.py` → `outputs/01_verify_baselines.json` (203 checks, ~10.5 s).
- `scripts/02_guidance.py` → `outputs/02_guidance.json` (88 checks, ~3.8 min): symmetries,
  hitting fragility, order landscape, trie levels, exact single-entry neighborhood for all survivors.
- `scripts/03_build_submission.py` → `outputs/00_summary.json`, `submission.json`.
- `scripts/00_explore.py`/`outputs/00_explore.log` — exploratory timings and survivor counts (not in `run_all.sh`).

## 1. Baselines — independently verified directly from the full generator matrices

Rows were parsed from `PHASE72_BRIEF.md` itself (`n18 D2069` rows, `line(1,2,3)`, `K6min` rows),
compared with hard-coded factors, and the block-diagonal products were rebuilt. Verified:

| | **n21 = n18(D2069) ⊕ line(1,2,3)** | **n24 = n18(D2069) ⊕ K6min** |
|---|---:|---:|
| canonical RREF / rank | yes / **7** | yes / **8** |
| pivots | `[0,1,2,3,5,9,18]` | `[0,1,2,3,5,9,18,19]` |
| nullspace dim | 14 | 16 |
| hitting brute over all nonzero codewords | **bad 0 / 823,542** | **bad 0 / 5,764,800** |
| hit min / max / mean | 1 / 13 / 6.000007286 | 1 / 16 / 6.857144047 |
| **D = K^⊥ ∩ {0,±1}^n** | **6207** | **22759** |
| D MITM splits equal (2 impls) | (10,11),(11,10),(9,12),(12,9) | (12,12),(11,13),(13,11) |
| D == Cartesian product of factor D sets | yes (`2069*3`) | yes (`2069*11`) |
| D weight hist == factor convolution | yes | yes |

D rows verified kernel-exact, zero present, negation-closed, duplicates-free; weight histograms:
n21 `{0:1,3:4,4:4,5:12,6:20,7:46,8:92,9:132,10:228,11:320,12:474,13:716,14:782,15:810,16:928,17:852,18:526,19:208,20:48,21:4}`;
n24 `{0:1,3:4,4:6,5:16,6:22,7:50,8:108,9:176,10:316,11:484,12:794,13:1264,14:1622,15:1986,16:2516,17:3140,18:3550,19:3212,20:2132,21:992,22:308,23:56,24:4}`.
n21 also passed the independent projective-line cross-check (`137,257` lines, formula matches brute per line).

### Exact Decimal-80 metrics (direct full-D trie; not the additive shortcut)

| quantity | **n21 D6207** | **n24 D22759** |
|---|---:|---:|
| **R_phi** | `0.9726393666136784898918880705661040400466542285738605333803192201450858704785166` | `1.1169961080013861899170922154404405107209542572632947368397267950267785419291671` |
| **R2** | `0.6022595675936248730562075824781154110713849648874741654780928178389348966917242` | `0.6929631464545349539920427599102141268044209390158825411221866828205356483976909` |
| R_J | `0.4528014371602292408465809211443849957601731047386431652967722127742483196060558` | `0.5174412455216404012072226086164138691791751729387258705952688962453011985747230` |
| R_full | `-0.2848833361462917886262801693798027548604161130449313862722168329327313130700731` | `-0.3179634361563981165255301761107216672817801096113054342295605513261330744306445` |
| HminusL | `2.0582424475931653374641995355997369148343002868090787516771115964535892119807300` | `2.3522770829636175285305137549711279026677717563532328590595561102326733851209203` |
| E_a | `7.1240913873057151476309229205116322495193340163904324549005981238351880550601712` | `8.1302349818003929623321456967820289988443916495598224150549046694761522648085846` |
| target | `4.1951110180131833706647072688832963657213285098064316389595103528252045207470864` | `4.7875913568377421905064209411243315917735156114062153070362994201897030558947188` |
| Z | `7.8321922181610704917367472792121015118711990762991682449564678554771099401463653` | `10.509473441956600183053041368687689075358434600677376043761264458343889234476122` |
| C_full | `0.020035938722389522726554406092674810642348544803829356139342735614746557653383817` | `0.011451575952486576150371544991439293854318444437295778652806080068055075963430253` |

- **Brief agreement:** brief floats match direct float-trie values to max `1.2e-14` (n21) / `9.0e-14` (n24).
- **Convergence:** Decimal-80 vs Decimal-100 differences are `< 1e-70` for every metric.
- **Additive exactness:** direct Decimal-80 vs factor-sum/product prediction residuals are
  `<= 1.0e-75` (n21) / `<= 2.3e-76` (n24) (rounding only); float interleavings (6 random block
  interleavings per baseline) agree to `< 1e-10`. Direct Decimal-80 also matches this member's
  Phase-70 predicted values to `< 1e-75`.
- **Proven inequalities all hold:** `R_phi >= R2 >= R_J`, `R_phi <= HminusL = ln Z`,
  `R_phi,R2,R_J,R_full >= -target`, `R_full <= ln|D| - target`, `R_phi <= n ln7 - target`.
- **Positivity:** both R_phi are strictly positive and far above n9 `.429682791149`
  (n21 margin `.542956575465`; n24 margin `.687313316852`). No `R_phi <= 0`.

## 2. Exact symmetries and hitting fragility

- **Row operations** `GL(r,7)` are exact gauge (2 random 30-step elementary-row trials per baseline):
  RREF/rowspace unchanged, D set unchanged, all metrics unchanged (`max diff < 1e-12`).
- **Column sign flips** are exact gauge: all n single-coordinate flips pass (D relabels `d_j -> -d_j`,
  all trie metrics invariant, hitting target `{3,4}={±3}` invariant; MITM set equality checked on
  samples per baseline, plus direct brute hitting for one flip). 3 random multi-coordinate sign
  patterns per baseline also pass.
- **Non-sign column scalings** break hitting at the baseline: all `4n` candidates (`s in {2,3,4,5}`)
  have `bad > 0`. Exact bad count equals the single-hit count at that coordinate. Ranges:
  n21 bad `2 .. 94`, n24 bad `2 .. 94`; survivors `0/84` and `0/96`.
- **Hitting fragility:** n21 `482` single-hit words (of 823,542; `6,818` two-hit), n24 `498`
  (`14,452` two-hit). n21 per-coordinate single-hit counts `[22,6,4,48,4,24,4,92,48,2,94,2,6,6,22,2,44,46,2,2,2]`;
  n24 `[22,6,4,48,4,24,4,92,48,2,94,2,6,6,22,2,44,46,6,2,4,2,2,6]`.
  Total hits per coordinate are uniform: `235,298` (n21, `2*7^6`), `1,647,086` (n24, `2*7^7`),
  matching the exact linear-code expectation.

## 3. Coordinate-order landscape and trie levels

| | **n21** | **n24** |
|---|---:|---:|
| natural R_phi (float) | `0.9726393666136941` | `1.116996108001472` |
| reversed | 1.429335 | 1.753098 |
| cyclic rotations (min / max) | natural / 1.505625 (shift 14) | shift 6 at `1.1169961080014703` (float tie within `1.7e-15`) / 1.649982 (shift 17) |
| adjacent swaps (count / improving) | 20 / **0** (swap(9,10) is a float tie; worst swap(0,1)=+0.030796) | 23 / **0** (swap(9,10) float tie; worst swap(19,20)=+0.038293) |
| random permutations (min / mean / max) | 80: 1.154201 / 1.385228 / 1.634107 | 60: 1.323018 / 1.602805 / 1.914351 |
| greedy-forward order | 1.151364 | 1.311037 |
| orders evaluated / strictly beating natural | 124 / **0** | 110 / **0** |

- One random coordinate permutation per baseline preserves rank and hitting (brute bad 0); order is
  **not** a metric symmetry (column permutation changes R_phi), so treat order as a polish on new bases.
- **Trie levels:** n21 first injective level (0-based) is **18** — `nodes` has `2069,2069,6207,6207`
  around the transition; n24 first injective level is **20** — `nodes` has `6207,18621,22759,22759`
  around the transition. After those levels all remaining Ephi/EL/EH levels are 0; sums satisfy
  `sum(Ephi) = R_phi + target` and `sum(EL) = R2 + target` (checked).

## 4. Exact single-entry RREF-edit neighborhood

Every `(i,j,new value)` differing from `K_ij` (882 candidates n21, 1152 n24) was tested.
**All candidates keep rank** (verified by direct RREF): 882/882, 1152/1152.

| | **n21** | **n24** |
|---|---:|---:|
| hitting survivors | **531 / 882** | **768 / 1152** |
| regions (A=n18 rows/cols; B=extra block) AA / AB / BA / BB | 312 / 108 / 108 / 3 | 312 / 216 / 216 / 24 |
| R_phi range (float) | 0.972639366613675 .. 1.3018104857053827 | 1.1169961080013833 .. 1.6273056656985743 |
| R_phi mean / median | 1.074721162 / 1.051330176 | 1.240763705 / 1.213063726 |
| **strictly improving R_phi vs baseline** | **0** | **0** |
| equal within 1e-10 / sign-gauge / non-gauge | 18 / 18 / **0** | 22 / 22 / **0** |
| **best nontrivial neighbor** | `(i=4,j=9,v=5)`: D 6207, R_phi `0.978766758240404`, R2 `0.6116202778625499`, R_J `0.4663781434063606`, R_full `-0.33258867111382234` | `(i=4,j=9,v=5)`: D 22759, R_phi `1.1231234996281123`, R2 `0.7023238567234609`, R_J `0.5310179517677724`, R_full `-0.36566877112392815` |
| D range / mean | 4983 .. 8487 / 6684.19774 | 18271 .. 31879 / 24574.97656 |
| Pearson corr(D, R_phi) | **-0.0278** (weak/negative) | **+0.2015** (weak) |

- The baseline is a **strict single-entry RREF local optimum** for R_phi at natural order.
  Equal-metric neighbors are exactly the sign-gauge echoes (single-entry sign flips of columns
  with one nonzero entry; 18 / 22 of them), confirmed by set equality `D2 = {d*s}`.
- **Decimal-80 recheck** of the top-3 neighbors plus best nontrivial: all gauge deltas are
  `0 ± 7e-79` (rounding); best nontrivial delta is `+0.0061273916267287863259` on R_phi.
- **Trade-offs (not Pareto wins):** some single-entry neighbors improve one residual while
  regressing R_phi: n21 48 neighbors improve R2 (best R2 `0.446220110795889` at `(2,9,2)`,
  R_phi `1.049475`), 478 improve R_full (best R_full `-0.632518`, R_phi `1.295567`);
  n24 75 improve R2 (best R2 `0.536924` at `(2,9,2)`, R_phi `1.193832`), 694 improve R_full
  (best R_full `-0.850658`, R_phi `1.627306`). **Do not screen by R2 or R_full alone.**
- Exactness of neighbor D: factor-block additive decomposition for internal edits
  (`AA`,`BB`) and exact coset assembly for crossing edits (`AB`,`BA`); every region was
  cross-validated set-for-set against direct `own_lib.mitm_D` on samples (8/8 per baseline),
  and the hitting survivor predictor was validated against direct brute hitting on 4 survivor +
  4 non-survivor candidates per baseline. All 1299 survivor records are in `02_guidance.json`.

## 5. Concrete guidance for w1/w2 searches

1. **Do not spend moves on row operations or ±1 column sign flips** (exact gauge echoes, no new
   D or metrics); **do not apply non-±1 single-column scalings without repair** — all break hitting
   (exact single-hit witness at every coordinate).
2. **Natural order is already a strong local optimum** for both products: 0/124 (n21), 0/110 (n24)
   sampled orders strictly beat it; random orders are ~19-45% worse in R_phi. Order polish is only
   worthwhile on newly found bases, not on these records.
3. **Hitting repair should target the single-hit words** (482 / 498 words; coordinates 7,10,3,8,17,
   16,5,0,14 most critical; for n21 coords 18-20 have 2 each, for n24 coords 18-23 have 2-6 each).
   Single-entry edits are dominated by hitting failures (398/882 n21, 384/1152 n24).
4. The single-entry RREF neighborhood is a strict plateau: escape requires multi-entry edits,
   row replacement/addition, column shears + repair, crossover/lifts or restarts. Product-block
   internal edits and non-product crossing edits are both covered here; crossing edits are not
   better in this Hamming-1 scan.
5. **Do not rank by |D| alone** (corr(D,R_phi) = -0.028 n21, +0.201 n24; D ranges widely with worse
   R_phi) and do not optimize R2/R_full alone (lower R2/R_full trades much worse R_phi at Hamming 1).
   Use exact Decimal-80 R_phi/R2 for final candidates.
6. R_phi remains positive everywhere; **no R_phi <= 0**, no global/all-n proof, no improved Theta
   bound claimed; w3 claims no new record.

## 6. Honest limits / no overclaim

- w3 verified the baselines and bounded guidance only; w1/w2 own construction/validation of n21/n24
  candidates and deep search; w5 owns the PTC audit.
- The single-entry scan is a Hamming-1 RREF neighborhood at fixed natural order and fixed hitting
  target `{3,4}`; it does not rule out multi-entry, row-replacement, column-shear, lift, crossover,
  wide-kick or restart improvements.
- Float trie values are ~1e-14 noisy; authoritative numbers are Decimal-80. Brief floats are
  rounded; some equal-looking orders/neighbors are float ties, not improvements.
- Finite witnesses only. Certified corridor unchanged:
  `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`; no unconditional
  Theta claim; EOH out of scope. Old n21/n24 records were not recomputed by w3 in Phase72.
