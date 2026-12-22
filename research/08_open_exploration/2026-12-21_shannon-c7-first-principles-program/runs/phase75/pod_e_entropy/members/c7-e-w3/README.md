# Phase 75 / Pod E / `c7-e-w3` — n21 D7633 verification, tensor theory, predicted n24 vs old record

**Scope:** write only under `runs/phase75/pod_e_entropy/members/c7-e-w3/`. Pinned
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
w3 is baseline/theory only: **no new record is claimed by w3** (w1 constructs and fully
verifies n24, w2 independently validates, w5 owns the PTC audit). **All 149 checks pass**
(`01`: 54, `02`: 95). Corridor unchanged; EOH out of scope.

## 0. Reproduction

```bash
cd runs/phase75/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh          # 01 (~13 s) + 02 (~21 s) + 03 build
```

- `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — this member's
  own from-scratch libraries (copied from this member's own Phase 74 directory; two
  independent D implementations, float trie, Decimal-80/100 trie, phi(C), brute hitting).
- `scripts/baseline75.py` — pinned brief rows, brief/Phase-70 recorded values.
- `scripts/01_verify_baseline.py` → `outputs/01_verify_baseline.json` (54 checks).
- `scripts/02_theory_predictions.py` → `outputs/02_theory_predictions.json` (95 checks).
- `scripts/03_build_submission.py` → `submission.json`, `outputs/00_summary.json`.

## 1. n21 D7633 baseline — independently verified from PHASE75_BRIEF.md line 7 (54/54)

Rows parse exactly equal to the pinned RREF rows. **Canonical RREF, rank 7, pivots
`[0,1,2,3,4,5,13]`, nullspace dim 14.**

- **Hitting:** brute over all `7^7−1 = 823,542` nonzero codewords gives **bad 0**;
  `hit_min=1`, `hit_max=14`; the independent chunked enumeration agrees word-histogram
  exactly; per-coordinate hits all `235,298`; exact hit sum `4,941,258`; projective-line
  reformulation over `137,257` lines matches brute per line; codeword weight min 3.
  Hit histogram: `{1:734, 2:9450, 3:43548, 4:107198, 5:169080, 6:184864, 7:151582,
  8:93248, 9:43512, 10:15518, 11:4032, 12:684, 13:90, 14:2}`.
- **D = 7,633:** own MITM gives 7,633 rows; second MITM at splits `10/11`, `11/10`,
  `9/12` all give the same set and weights; exact syndrome-DP count histogram matches;
  kernel-exact, contains zero, negation-closed, no duplicates. Every `d` in
  `{0,±1}^21` with `K d = 0 mod 7` is in the MITM set (and its count is DP-exact).
  Weight histogram: `{0:1, 3:2, 4:6, 5:14, 6:14, 7:38, 8:76, 9:144, 10:254, 11:362,
  12:570, 13:798, 14:1038, 15:1324, 16:1336, 17:962, 18:478, 19:174, 20:40, 21:2}`.

**Decimal-80 trie metrics (authoritative; Decimal-80 vs Decimal-100 max abs diff
`1.82e-76`):**

| quantity | Decimal-80 |
|---|---:|
| **R_phi** | `0.9606797317418040396411121408238187008414296847184380401800204474696411078558741` |
| **R2** | `0.6198393001165309146252258950263103994918347046065920806508915757226134002081244` |
| **R_J** | `0.4362342545410102873146360035487770057942977436776540639812907670977472098924289` |
| **R_full** | `−0.4941434901343840355913279908785786112092986367853595220338324160978515076794401` |
| H−L | `2.0582424475931653374641995355997369148343002868090787516771115964535892119807218` |
| E_a | `7.5394859840172518765722973219789553722748551852453427413943034897255732738244621` |
| target | `4.4397213626520609674507742424610699848855249197773574402287370330021884733108436` |
| Z | `7.8321922181610704917367472792121015118711990762991682449564678554771099401463729` |
| C_full | `0.019340037063971806653165655947790457015552859294920187209244336804087581814295443` |

- **Brief agreement:** all printed brief floats agree with own float trie within
  `4.44e-14` (own float R_phi `0.9606797317418287`; the brief's printed
  `0.9606797317418057` is the same value up to float summation order). The brief's
  Decimal-80 R_phi string matches the exact value in **all 70 printed decimal digits**
  (abs diff `7.86e-72`). The brief's w5 Decimal-70 string agrees through the first
  **64** decimal digits; its 65th+ digits differ at rounding level (abs diff
  `4.11e-67`). The Decimal-80/100 own value is authoritative.
- **Proven margins (all true):** `R_phi > 0`, `R2 > 0`,
  `R_phi ≥ R2 ≥ R_J`, `R_phi ≤ H−L = ln Z`, each gap metric `≥ −target`,
  `R_full ≤ ln 7633 − target`, `R_phi ≤ 21 ln 7 − target`, and `R_phi > n9`
  (`0.429682791149`) by `0.53099694…`.

## 2. Line factor and tensor-product theory

**Line L=(1,2,3)** is independently verified: rank 1, pivot `[0]`, `D = 3` with
weight histogram `{0:1, 3:2}`, hitting **bad 0 / 6** nonzero codewords (each hit
exactly once). Exact Decimal-80: `R_phi = 0.152490662953650324034120180993…`,
`R2 = R_J = R_full = 0.0812512110886529822391…`,
`H−L = 0.294034635370452191066…`, `Ea = 0.764247963111200495068…`,
`target = 0.450037047005717611800…`, `Z = 1.341830377654358904333…`,
`C_full = 0.587847182779136148737…`. Brief line floats agree within `8.88e-16`.

Theory (exact for contiguous block-diagonal `K = K1 ⊕ K2`; stated and tested):

1. **Rank / pivots:** `rank(K1⊕K2) = rank K1 + rank K2`; factor pivots shift by the
   block offset. Verified for n24: `8 = 7+1`, pivots
   `[0,1,2,3,4,5,13] ∪ (21+[0]) = [0,1,2,3,4,5,13,21]`, and K24 is already canonical RREF.
2. **D product:** constraints decouple, so `D(K1⊕K2) = D(K1) × D(K2)` exactly as sets.
   Verified: `|D24| = 7633·3 = 22899`; direct MITM set equals the Cartesian product;
   weight histogram equals the additive convolution of factor histograms; DP count
   histogram equals the convolution of the n21 (r=7) exact DP and the line DP.
3. **Hitting additivity:** a product word `(c1,c2)` is bad iff both blocks are bad
   (zero included), so `bad_nonzero(product) = (bad1+1)(bad2+1)−1`. With bad1=bad2=0
   the product is hitting; verified by brute over all `7^8−1 = 5,764,800` words.
4. **Metric additivity:** with product weights `p(d1,d2)=p1(d1)p2(d2)` (`Z=Z1Z2`), any
   coordinate order that keeps each block's internal order gives at every trie level
   a conditional collision belonging to exactly one factor with that factor's value.
   Hence **R_phi, R2, R_J, R_full, H−L=ln Z, E_a, target are additive**, while
   **Z and C_full are multiplicative**; R_full additivity follows from
   `C_full = C1·C2`. Verified on the full product-D trie (below).
5. **Proven chain only:** `H−L = ln Z ≥ R_phi ≥ R2 ≥ R_J` plus box bounds hold;
   R_full has no universal ordering below R2/RJ.

## 3. n24 = n21 D7633 ⊕ line(1,2,3) — predicted tensor product verified

Constructed by block_diag: 7 n21 rows padded with `[0,0,0]` plus
`[0^21,1,2,3]`; equals explicit 8×24 matrix in `submission.json`/JSON.

- **rank 8**, pivots `[0,1,2,3,4,5,13,21]`, canonical RREF.
- **D = 22,899** (`7633×3`): direct own MITM gives 22,899 rows and equals the
  Cartesian product `D7633 × D3` as a set; kernel-exact, zero present, no duplicates,
  negation-closed; weight histogram (23 weights) equals the convolution and sums to
  22,899; second MITM split `12/12` gives the same set and weights; DP convolution
  matches the MITM histogram exactly.
- **Hitting brute over all `7^8−1 = 5,764,800` nonzero codewords: bad 0**;
  `hit_min=1`, `hit_max=15`; mean `6.85714404662781` equals the uniform sanity value
  `24·(2/7)·7^8/(7^8−1)`; every coordinate has `1,647,086 = 2·7^7` hits; the product
  formula predicts `(0+1)(0+1)−1 = 0` bad nonzero words.

**n24 full product-D metrics:**

| quantity | Decimal-80 (full product trie) | float trie |
|---|---:|---:|
| **R_phi** | `1.113170394695454363675232321816541862741676178512751526113891058084547` | 1.113170394695512 |
| **R2** | `0.7010905112051838968643374865917004170899948021018680329330903761471193` | 0.7010905112052699 |
| **R_J** | `0.5174854656296632695537475951141670233924578411729300162634895675222531` | 0.5174854656297647 |
| **R_full** | `−0.4128922790457310533522163993131885936111385392900835697516336156733456` | −0.4128922790456615 |
| H−L | `2.352277082963617528530513754971127902667771756353232859059556110232673` | 2.352277082963683 |
| E_a | `8.303733947128452371639878307506204257099535878439817930054839748459981` | 8.303733947128338 |
| target | `4.889758409657778579250659000593724040102476169449601028848456856163586` | 4.88975840965771 |
| Z | `10.50947344195660018305304136868768907535843460067737604376126445834389` | 10.509473441956603 |
| C_full | `0.01136898630289990226296618424458691613898753396540781210582266289304567` | 0.011368986302899894 |

- **Additivity:** direct n24 Decimal-80 minus factor sums/products has max residual
  `7.73e-76` (all `<1e-70`); float max residual `1.44e-13`. Six random block
  interleavings (internal factor order kept) all reproduce all metrics, max abs diff
  `9.06e-14`.
- **Predicted brief values:** R2, R_J, R_full, H−L, E_a, target, Z agree with the
  brief predicted floats to ≤`1.12e-13` (R_phi ≤`7.2e-13`; float summation noise).
  The exact R_phi `1.11317039469545436…` lies `4.54e-13` above the brief's rounded
  upper endpoint `1.113170394695`; it agrees to 12 decimal places (brief range is
  approximate).
- **Brief `C_full` approximation discrepancy:** the brief prints
  `≈ 0.01136835`, but the exact product
  `0.01934003706397179 × 0.5878471827791362` is `0.0113689863028999…`; the printed
  approximation is off by `6.363e-7`. The exact multiplicative prediction and the
  direct n24 product-D trie agree to `4.97e-79`. This is auxiliary only (C_full is not
  an objective); exact C_full is the value in the table.

## 4. Comparison with the old n24 record D22759 (rank 8)

The old record (`n18 D2069 ⊕ K6min`, Phase-70 w3 `n24_new`, D=22,759, rank 8,
pivots `[0,1,2,3,5,9,18,19]`) was **independently recomputed from its factors in this
member's own library**: D MITM = Cartesian = 22,759; brute hitting bad 0 / 5,764,800
(`hit_min=1`, `hit_max=16`); Decimal-80 metrics match the Phase-70 w3 receipt to
`0e-79` (Z `0e-78`, C_full `0e-81`).

| quantity | old n24 Decimal-80 | new − old (Decimal-80) | better |
|---|---:|---:|---|
| **R_phi** | `1.1169961080013861899170922154404405107209542572632947368397267950267785419291671` | **−0.003825713305931826241859893623898647979278** | **new** |
| **R2** | `0.6929631464545349539920427599102141268044209390158825411221866828205356483976909` | +0.008127364750648942872294726681486290285574 | old (new regresses) |
| **R_J** | `0.5174412455216404012072226086164138691791751729387258705952688962453011985747230` | +0.00004422010802286834652498649775315421328267 | old (new regresses) |
| **R_full** | `−0.3179634361563981165255301761107216672817801096113054342295605513261330744306445` | **−0.09492884288933293682668622320246692632936** | **new** |
| H−L | `2.3522770829636175285305137549711279026677717563532328590595561102326733851209203` | −2.64e-77 (Decimal-80 roundoff; **tie**) | tie |
| Z | `10.509473441956600183053041368687689075358434600677376043761264458343889234476122` | −1.5e-77 (Decimal-80 roundoff; **tie**) | tie |
| E_a | `8.1302349818003929623321456967820289988443916495598224150549046694761522648085846` | +0.1734989653280594093077… | aux |
| target | `4.7875913568377421905064209411243315917735156114062153070362994201897030558947188` | +0.1021670528200363887442… | aux |
| C_full | `0.011451575952486576150371544991439293854318444437295778652806080068055075963430253` | −0.0000825896495866738874… | aux |

- **R_phi improves by `0.003825713305931826…`**, matching the brief's
  `~0.003825713306`. **R_full improves by `0.09492884288933`** (more negative).
- **R2 regresses by `+0.008127364750648943`** (matches brief `+.00813`), and **R_J
  regresses by `+0.000044220108022868`**. So the new n24 is an **R_phi/R_full record,
  NOT Pareto all**; report trade-offs honestly.
- **Z and H−L=ln Z are exactly the same as the old record** to Decimal-80 roundoff
  (abs diffs above: `1.5e-77` and `2.64e-77`), while C_full differs (decreases by
  `8.26e-5`).

## 5. Honest limits / no overclaim

- Finite n21 witness verification and finite n24 product prediction/verification only;
  **no global optimum claim, no all-n proof, no improved Theta(C7) bound**.
- w3 verified the baseline and independently computed/validated the tensor prediction;
  w1 owns construction + full verification, w2 independent validation, w5 PTC audit.
- R_phi remains **positive** (`n21 ≈ 0.96068`, `n24 ≈ 1.11317`), far above n9
  (`0.42968`); no R_phi ≤ 0, no EOH claim (EOH out of scope).
- Float64 trie metrics vary by ~`1e-13` with summation order; Decimal-80 (converged
  against Decimal-100) is authoritative.
- The printed brief `C_full ≈ 0.01136835` is an inaccurate approximation; the exact
  product `.0113689863028999` is verified by two independent computations (factor
  product and direct trie). The brief's w5 Decimal-70 R_phi string differs only in
  trailing digits (~`4.11e-67`) from the exact value.
- Certified corridor unchanged:
  `3.2588407547461085 ≤ Theta(C7) ≤ vartheta(C7) = 3.3176672073940954`.
