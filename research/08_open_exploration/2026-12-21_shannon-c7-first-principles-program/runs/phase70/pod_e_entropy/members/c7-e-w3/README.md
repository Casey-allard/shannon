# Phase 70 / Pod E / `c7-e-w3` — n18 D2069 baseline verification, additive theory, n21/n24 predictions vs old records

**Scope:** write only under `runs/phase70/pod_e_entropy/members/c7-e-w3/`. Pinned
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
w3 is baseline/theory only: **no new record is claimed by w3** (w1/w2 construct and validate;
w5 owns the PTC audit). **All 207 checks pass** (`01`: 66, `02`: 141). Corridor unchanged;
EOH out of scope.

## 0. Reproduction

```bash
cd runs/phase70/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh          # 01 (~3.5 s) + 02 (~13 s) + 03 build
```

- `scripts/own_lib.py` — this member's from-scratch library (own GF(7) RREF/rank/nullspace,
  brute hitting, projective-line check, MITM/DP D, float trie, Decimal-80 trie, phi(C);
  copied from this member's own Phase-67/69 directory; no w1/w2/w5 evaluator imported).
- `scripts/factors.py` — brief rows/recorded values (n18 D2069, old n18 D1689, line,
  K6min, n15 D563, n9C1).
- `scripts/01_verify_n18_D2069.py` → `outputs/01_verify_n18_D2069.json` (66 checks).
- `scripts/02_theory_and_predictions.py` → `outputs/02_theory_and_predictions.json` (141 checks).
- `scripts/03_build_submission.py` → `submission.json`, `outputs/00_summary.json`.

## 1. n18 D2069 baseline — independently verified from the brief rows (66/66)

Rows equal `phase69/.../c7-e-w2/outputs/best_known.json` `K` exactly. RREF is canonical,
**rank 6, pivots `[0,1,2,3,5,9]`**, nullspace dim 12. **Hitting: bad = 0 over all
7^6−1 = 117,648 nonzero codewords** (hit min 1, max 12, mean 5.1429); the independent
projective-line reformulation over all 19,608 lines agrees with brute per line.
**D = 2069**: MITM with splits (9,9) and (8,10),(10,8),(7,11),(11,7) all give the same set
(2069 rows, kernel-exact, no duplicates, negation closed, contains 0); syndrome-DP
histogram equals MITM weight histogram exactly. Weight histogram:
`{0:1, 3:2, 4:4, 5:12, 6:16, 7:38, 8:68, 9:100, 10:152, 11:184, 12:274, 13:412, 14:414, 15:262, 16:104, 17:24, 18:2}`.

**Decimal-80 trie (authoritative) and float:**

| quantity | Decimal-80 | float |
|---|---:|---:|
| **R_phi** | `0.8201487036600281658577678895733808781464077347795470474464486095301803406474230` | 0.8201487036600259 |
| **R2** | `0.5210083565049718908170959909127253934732248673921982131958940174144290046432103` | 0.5210083565049679 |
| R_J | `0.3715502260715762586074693295789949781620130072433672130145734123497424275573480` | 0.3715502260715553 |
| R_full | `-0.3661345472349447708653917609451927724585762105402073385544156333572372051186066` | -0.36613454723494465 |
| H−L | `1.7642078122227131463978853162283459270008288172649246442946670826745050388406354` | 1.7642078122227112 |
| E_a | `6.3598434241945146525633419349843833646946533231959572662400618651007798825736363` | 6.359843424194523 |
| target | `3.7450739710074657588648225107506423105043772601341880503397905296638065754709527` | 3.7450739710074696 |
| Z | `5.8369465683527393646256860332998231192781845732712857282308320985744078024533549` | 5.836946568352741 |
| C_full | `0.034083583811130305802495881495572896094354735412475807791047727290238115105520264` | 0.03408358381113017 |

- **Brief agreement.** All brief float values match own float trie within 2.5e−14
  (R_phi 4.0e−15, R2 5.8e−15, R_J 2.4e−14); authoritative Decimal-80 vs float ≤2.1e−14.
  R_phi Decimal-80 is converged: prec 80 vs prec 100 differ by <1e−77. The brief's
  "Decimal70" string agrees through 66 decimals; its last ~3 digits differ by 8.97e−68
  (brief 70-digit rounding) — recorded honestly, not a discrepancy in the value.
- **Proven bounds/margins (all true):** `R_phi ≥ R2 ≥ R_J` (margins .299140 / .149458),
  `R_phi ≤ H−L = ln Z` (.944059), `R_phi,R2,R_J,R_full ≥ −target`, `R_full ≤ ln|D|−target`,
  `R_phi ≤ 18 ln7 − target`, `R_phi > 0` above n9 `.429682791149` by .390466.
- **vs old n18 D1689**: new R_phi is better by **+0.0198269153446084775677** (2.3604%);
  R2 regresses (+0.014721697), R_J improves (−0.017664827), R_full improves (−0.172410783).
  *Exact Z/H−L equality:* D2069 and D1689 weight histograms differ, yet Z is a polynomial
  in u = 1/(2 cos π/7) with integer coefficients; the histogram-difference polynomial
  reduces to (0,0,0) modulo u³−2u²−u+1, so **Z (hence H−L = ln Z) is exactly equal**
  (`5.83694656835273936…`), while E_a/target/C_full differ. This also explains why the
  brief's H−L and Z match the old n18 record.

## 2. Additive-product theory (exact for contiguous block-diagonal K1⊕K2)

1. **Rank:** `rank(K1⊕K2)=rank K1+rank K2`; pivots shift by the block offset. Verified:
   n21 rank 6+1=7, n24 rank 6+2=8; old n21 5+2=7, old n24 5+3=8.
2. **D product:** `D(K1⊕K2) = D(K1) × D(K2)` as sets (constraints decouple per block).
   Verified as set equality against MITM for all four products; sizes 2069·3=6207,
   2069·11=22759, 563·11=6193, 563·41=23083; weight histograms equal additive convolutions.
3. **Hitting additive:** a product word (c1,c2) is bad iff both blocks have no coordinate
   in {±3} (zero counts bad), so `bad_nonzero = (bad1+1)(bad2+1)−1`. With bad1=bad2=0
   the product is hitting. Verified by brute over **all** nonzero codewords: new n21
   **bad 0/823,542**, new n24 **bad 0/5,764,800** (mean hits matches
   `n·(2/7)·7^r/(7^r−1)`); old n21 **0/823,542**, old n24 **0/5,764,800** likewise.
4. **Metric additivity:** with `p(d1,d2)=p1(d1)p2(d2)` (Z=Z1·Z2), at every trie level the
   conditional collision C_i belongs to exactly one factor and has the factor's value,
   for any interleaving of the two blocks (internal factor order preserved). Hence
   **R_phi, R2, R_J, H−L=ln Z, E_a, target are additive; Z and C_full are multiplicative**
   (R_full additive because C_full=C1·C2). Verified: Decimal-80 direct-product minus
   additive residuals ≤ 2.1e−76 (n21) / 1.1e−75 (n24), rounding only; float vs additive
   ≤ 1.1e−13; 6 random block interleavings per product all equal additive value
   (max diff 4.6e−14 / 1.1e−13, float).
5. **Chain warning:** only `H−L = ln Z ≥ R_phi ≥ R2 ≥ R_J` and box bounds are proven;
   R_full is not universally below R2/R_J. Numerically at these products
   `R_phi > R2 > R_J > R_full`.

## 3. Predicted products from the verified n18 D2069 baseline

| | **n21 = n18(D2069) ⊕ line(1,2,3)** | **n24 = n18(D2069) ⊕ K6min** |
|---|---:|---:|
| rank / pivots | **7** / `[0,1,2,3,5,9,18]` | **8** / `[0,1,2,3,5,9,18,19]` |
| D (MITM = Cartesian) | **6207** | **22759** |
| hitting brute | **bad 0 / 823542** | **bad 0 / 5764800** |
| **R_phi Decimal-80** | `0.9726393666136784898918880705661040400466542285738605333803192201450858704785166` | `1.1169961080013861899170922154404405107209542572632947368397267950267785419291671` |
| R_phi float | 0.9726393666136941 | 1.116996108001472 |
| R2 Decimal-80 | `0.6022595675936248730562075824781154110713849648874741654780928178389348966917242` | `0.6929631464545349539920427599102141268044209390158825411221866828205356483976909` |
| R2 float | 0.60225956759363 | 0.6929631464546437 |
| R_J float | 0.45280143716019605 | 0.5174412455217086 |
| R_full float | −0.28488333614628614 | −0.3179634361563073 |
| H−L float | 2.0582424475931775 | 2.352277082963708 |
| E_a float | 7.124091387305702 | 8.130234981800246 |
| target float | 4.195111018013175 | 4.7875913568376545 |
| Z float | 7.832192218161072 | 10.509473441956601 |
| C_full float | 0.02003593872238958 | 0.01145157595248654 |

Brief predicted floats agree: max diff 3.6e−14 (n21) / 1.1e−13 (n24) — float noise; the
Decimal-80 values above are authoritative (e.g. brief .9726393666136804 vs exact
.9726393666136784899; brief 1.1169961080013882 vs exact 1.1169961080013861899).

## 4. Old records recomputed with the same library, and honest comparison

Old n21 = n15 D563 ⊕ K6min (D 6193, rank 7); old n24 = n15 D563 ⊕ n9C1 (D 23083,
rank 8). Factors verified independently (n15 D563 rank5/D563; n9C1 rank3/D41; K6min
rank2/D11; line rank1/D3; all bad 0).

| quantity | n21 old (Decimal-80) | n21 new − old | better | n24 old (Decimal-80) | n24 new − old | better |
|---|---:|---:|---|---:|---:|---|
| **R_phi** | `0.984332360392344343450698…` | **−0.0116929937786658535588** | **new** | `1.117167747200116358854206…` | **−0.0001716391987301689371** | **new** |
| **R2** | `0.596990238012977400435…` | +0.0052693295806474726209 | old (new regresses) | `0.686486935714895463932…` | +0.0064762107396394900605 | old (new regresses) |
| **R_J** | `0.453854861024856625908…` | −0.0010534238646273850618 | new | `0.510593414712460736572…` | +0.0068478308091796646357 | old (new regresses) |
| **R_full** | `−0.226803863979204703519…` | −0.058079472167087085108 | new | `−0.322119417578309539593…` | +0.004155981421911423068 | old (new regresses) |
| H−L | `2.058242447593165337464…` | +1.36e−77 (exact same Z) | tie | `2.352277082963617528531…` | +2.07e−77 (exact same Z) | tie |
| E_a | 6.999032923941959… | +0.125058463363756 | aux | 8.129929224589788… | +0.000305757210605 | aux |
| target | 4.121468765404251… | +0.073642252608933 | aux | 4.787411307849975… | +0.000180048987767 | aux |
| Z | `7.832192218161070491737…` | +5.4e−78 | exact tie | `10.509473441956600183053…` | −1.4e−77 | exact tie |
| C_full | 0.02035019262726538598… | −0.000314253904875863 | aux | 0.01150133814127167059… | −0.000049762188785094 | aux |

- **New n21 improves R_phi by 0.0116929937787** (per-symbol .0463162 vs .0468730) and is
  below both the old n21 record and prior absolute D153×C1 `.9887710714387765`.
  It also improves R_J and R_full, but **regresses R2** by +0.00526933.
- **New n24 improves R_phi by 0.0001716391987** (per-symbol .0465415 vs .0465487) and is
  below both the old n24 record and prior D153² `1.1181765605792329`. It **improves only
  R_phi**; R2 (+0.006476), R_J (+0.006848) and R_full (+0.004156) all regress.
- Old-record float values from the brief (.9843323603923544 / 1.1171677472001766) match
  our recomputed floats to 2.7e−15 / 3.6e−15; the exact Decimal sums above are the
  authoritative old values. Brief-recorded new−old ΔR_phi (−.011692993778674 /
  −.0001716391987885) agrees with ours to ~1e−14 / ~6e−14.
- **Z identity new vs old:** because Z is multiplicative and Z(n18 D2069)=Z(n18 D1689)
  exactly, both new products have **exactly the same Z and H−L=ln Z** as the old same-n
  records (verified to ≤2.1e−77 Decimal-80); C_full differs.

## 5. Honest limits / no overclaim

- w3 verified the baseline and computed additive predictions; w1/w2 own construction
  and independent validation of the n21/n24 witnesses, w5 owns the PTC audit.
- These are finite witnesses with **R_phi still positive** (n21 ≈ .97264, n24 ≈ 1.116996,
  far above n9 ≈ .42968); **no R_phi ≤ 0**, no global optimum, no all-n statement, no
  improved Θ(C7) bound; certified corridor unchanged:
  `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. EOH out of scope.
- Direction convention: R_phi,R2,R_J,R_full are gap quantities (lower is better);
  E_a,target,Z,C_full are auxiliary.
- K6min note: the brief's RREF rows `[[1,0,3,4,6,2],[0,1,0,3,2,0]]` and Phase-68's
  published rows `[[0,0,0,1,2,3],[3,1,2,0,0,1]]` are **different codes** (not row-equivalent,
  not column-permutation+sign-gauge equivalent) with the same weight enumerator and
  identical Decimal-80 metrics (`R_phi .2968474043413580240593…`). The brief's RREF rows
  are used as pinned.
- Brute hitting for n24 was chunked over 5,764,800 words; the projective-line cross-check
  was run only for the n18 baseline (it agrees with brute there).
