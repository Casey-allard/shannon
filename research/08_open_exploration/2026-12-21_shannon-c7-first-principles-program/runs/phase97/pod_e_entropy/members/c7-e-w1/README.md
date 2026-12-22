# Phase97 c7-e-w1 — closure extension to N=10000, pmax/Rphi asymptotics, alternate cosets and multi-column/rank1 tests on nested records

Role: w1 of `pod_e_entropy`. All writes are confined to `members/c7-e-w1/`.
Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No global Theta(C7) claim; EOH out of scope.

## 1. Headline

1. **Exact additive + recursive-F2 Pareto closure extended from N=300 to N=10000**
   (every multiple of 3 through **9999**), with an optimized additive frontier merge
   (`Fa (+) Fb` is dominated by `{sa + Fb[0]} U {Fa[0] + sb}` because both frontiers are
   sorted by increasing `(R, pmax)`).  It reproduces Phase96 at N<=300 exactly
   (`max_dR=0.0`, `max_dpmax=0.0`, 0 frontier-size mismatches), takes 14.5 s to N=10000,
   and has `max_frontier=13`, mean frontier `1.1653`; the frontier has size 1 for every
   n>=282 under the Phase96 pmax rounding, and reaches `pmax=p*` (double precision) by
   n~210.

2. **Strict new lower records for n>300: all 3233 multiples of 3 in [303,9999].**
   Every one is strictly lower than both additive baselines extended to N=10000:
   * base-atom additive DP (`n3..n21`): delta in `[0.0042905082, 0.1502938974]`,
     max at n=9987;
   * additive closure of all Phase96 best records n<=300: delta in
     `[8.3297358687e-5, 0.0109816401]`, min at n=303, max at n=9903.

   First values (300-digit exact replay, 09 output):
   * n=303: `R_phi = 13.67124412141821671816385512870893526746565916930109660291749522882495815702899...`
     rank 101, recipe `n9 + 14*(A=n21)`.
   * n=306: `R_phi = 13.80973748138431641962300934134445931435839561211956491514530972857712944640825...`
     rank 102, recipe `n21 + 13*(A=n21) + 1*(A=n12)` (order optimized, n12 last).
   * n=309: `13.93969948005785185043524314025245420874321211818936397930674330581656267778181...`
     rank 103, recipe `n15 + 14*(A=n21)`.
   * n=312: `14.07235319534651877877322921629551082954937793819199572383413183903533636672112...`
     rank 104, recipe `n18 + 14*(A=n21)`.
   * n=315: `14.19910230185460982139954123057877733829536989019072870370930345325761843159459...`
     rank 105, recipe `n21 + 14*(A=n21)`.
   * n=318: `14.35144130330026089564468873616058182961702294229774422340036144130283146092957...`
     rank 106, recipe `n3 + 15*(A=n21)`.
   * n=321: `14.49131848256322975717820316808206283960733389277911481845597887598014961776636...`
     rank 107, recipe additive `n9 + [n18 + 14*(A=n21)]`.
   * n=360: `16.24461057328436466835326065305990065816665096879594902420342853287896203056140...`
     rank 120; n=600: `27.06192237127304277797850922971634093357945383394835185838377644671312278525415...`
     rank 200; n=1200: `54.10799597296644010021994887438932763644906279122512771184602164336385760544840...`
     rank 400; n=3000: `135.2351864743291601618306504919696879987626179660245176080035322355941383334428...`
     rank 1000; n=9996: `450.5746190331905291746262608640358457130079082851791934457383930593990864026288...`
     rank 3332; n=9999: `450.7269580346361802488714083696176502043295613372862089654294510474442994319637...`
     rank 3333.

   All 3233 exact Decimal values, pmax, rank and compressed construction recipes are in
   `outputs/09_highprec_records.json` (300-digit tokens) and
   `outputs/03_exact_records.json` (Phase96 120-digit-token convention, 210-digit context).
   `outputs/02_extend_closure.json` has float DP rows, both additive baselines, deltas and
   milestone recipes for the full closure.

3. **Exact replay agrees with independent codes.**
   * 03/04/09 exact replay reproduces the 84 Phase96 exact values bit-for-bit
     (`max |dR_phi| = 0`, `max |dpmax| = 3.3e-209`).
   * High-precision 09 replay (Phase96 w3 300-digit factor/coset tokens, fresh exact q/pmax
     at context 300) agrees with the independent `pod_v_verify/c7-v-w2` exact DP
     `exact_closure_eps10000.json` over all 3233 records:
     `max |dR_phi| = 2.60e-175`, `max |dpmax| = 7.72e-180`, 0 rank mismatches (pod_v
     strings carry ~180 digits).
   * Recipe replay (04) verifies `R_phi, R_2, rank, pmax` for 53 milestones/random records:
     max `|dR_phi| = 1e-208`, max `|dR_2| = 1e-207`, max `|dpmax| = 0`.
   * 03 (120-digit-token convention) and 09 differ only beyond ~1e-116, i.e. by the
     precision of the older Phase95 tokens; both are exact Decimal replays of the same
     order-optimized recipes.

4. **pmax fixed point / Rphi(n)/n asymptotics.**
   * The two primary maps `H_n21`, `H_n12` share the fixed point
     `p* = 0.5260475418008435153238273859896598040768669968576175172599212397134607949558099360410617960977417861212143994875138469084347603506549491425521770699435968759379089837345402076276017303842860879901880393485828...`
     (exact roots `q0/(1+q0-q1)`: n21 at k=13, n12 at k=10; the two exact Decimal
     evaluations agree to 208 digits, diff 3e-210 = context rounding at prec 210).
     Every alternate coset map c=1..6 has the same fixed point p*; c=0 has the lower
     fixed point `max_k q0[k]` (0.4968534945908336 for n21, 0.45388848535858334 for n12).
   * `rho21 = (R21(0) - delta21 p*)/21 = 0.0450754588091453278950621047272676807100671097336...`
   * `rho12 = (R12(0) - delta12 p*)/12 = 0.0464349845434798700080441366510306147906549274857...`
   * additive atom rate `R21/21 = 0.045090371912767581356384757326507...`; so the n21 F2
     tower strictly beats the best additive atom rate asymptotically.
   * Observed `min_{n<=9999} R(n)/n = 0.04507549210015911` at n=9996, approaching rho21.
   * Finite-length optimal towers converge monotonically (no limit cycle) to the single
     fixed point p*. Geometrically, `H_21` locally contracts with slope
     `q1[13]-q0[13] = 0.1133326` and `H_12` with slope `q1[10]-q0[10] = 0.1371721`.
   * Tail offsets `C_r = lim (R(n)-n*rho21)` for n ≡ r (mod 21), with limiting optimal recipes
     (09 exact; 04 section tail_offsets):
     - r=0, n=9996, C0=`0.0003327769738315356`, `[[21, n21*475]]`
     - r=3, n=9999, C3=`0.017445401992046625`, `[[3, n21*476]]`
     - r=6, n=9981, C6=`0.022096204827579503`, `[[9,[]],[18,n21*474]]` (atom n9 plus n18 chain)
     - r=9, n=9984, C9=`0.013380102247182371`, `[[9, n21*475]]`
     - r=12, n=9987, C12=`0.01664708578584604`, `[[21, n21*474, n12*1]]`
     - r=15, n=9990, C15=`0.011382708031945533`, `[[15, n21*475]]`
     - r=18, n=9993, C18=`0.008810046893176477`, `[[18, n21*475]]`
     The n12 step in residue 12 is placed last (largest p, delta12 > delta21); a swap
     identity verifies all n21 steps precede n12 steps in exact-optimal recipes.
     The best asymptotic block composition is seed n21 + repeated `A=n21` F2 steps (for
     residue 0); finite-length residues use the cheapest base configuration in their class.

5. **Alternate A cosets / multi-column / rank>=2 / rank1 functionals on nested records:
   all tested variants are NEGATIVE; no lower candidate found, closure unchanged.**
   * Full spectra n9/n12/n15/n18/n21 (`05_alt_cosets_spectra.json`): only n12 and n21 have
     cosets below R(0), precisely ±t_A (`n12`: delta 0.0035518952554371985, loss_min
     0.04854721834766851; `n21`: delta 0.000595336259905821, loss_min 0.05588606702368182).
     n9/n15/n18 have NO coset below R(0).  Alternate scalar cosets c*t_A for c=±2,±3 etc.
     have positive loss (n21: c=±2 loss 0.0789523453, c=±3 loss 0.124076...; n12: c=±2
     loss 0.0955274, c=±3 loss 0.1203379), so pure coordinate maps into them have strictly
     negative gain; only c=±1 can be positive.
   * Nested sources tested: 39 records — n45,54,57,60,63,66,69,72,75,78,81,84,87,90,93,
     96,99,102,105,108,114,120,135,150,165,180,189,210,240,270,300 and tail 303,306,315,
     360,600,1200,3000,9999.  Each is represented as additive product of pure chains via
     its compressed recipe and evaluated with a structured transfer-matrix evaluator
     (`lib97eval.py`): blocks are seed atom / A cosets, state `(coordinate value in
     {-1,0,1}, partial sum in F7)` (21 states; 147 for two functionals), additive chains
     convolved over F7 (or F7^2).
   * Coordinate scan: max coordinate pnz equals the recurrence pmax to <=1.32e-14 everywhere
     (brute force n<=315; analytic for tail).  All scalar multiples c=1..6 of every
     coordinate were tested: no improvement over the c=±1 single-column gain; c=2..5 are
     negative alternate-coset maps.
   * Sparse 2-coordinate functionals (e_i ± e_j): 29,574 tests over the 8 first-level
     nested records n45..n72; zero improvements (max gain <= 0; the 0 values are trivial
     functionals in the annihilator of span(D_B), rank-reducing to zero gain, not
     improvements).
   * SA/ILS over general rank1 functionals on 12 sources
     (n45,54,57,60,63,66,69,72,90,120,189,300; 5 starts x 600 coordinate proposals each):
     best gain equals the coordinate baseline to within 1.95e-18 (float noise); no
     improvement; relaxed `S(a) = P(±1) - (loss_min/delta) P(bad)` never exceeds pmax.
   * Rank>=2 / multi-column U: for each nested source and outer A in {n21,n12}, let
     `u` be the smallest-loss coset vector outside span(t_A) (n21 code 39, loss 0.0558860670;
     n12 code 35, loss 0.0485472183).  We evaluated rank-2 maps with target plane
     `span(t_A, u)` directly for ell1 = best coordinate (all nonzero scalars 2..6 too) and
     ell2 in {all coordinate*scalars, all scalar multiples of the searched min-P(nonzero)
     functional, 20 random sparse functionals}: 11 sources x 2 outer A, all genuine rank-2
     pairs strictly negative: best genuine gain n21 in [-0.01412974, -0.01005099],
     n12 in [-0.01792395, -0.00803594], while coordinate baseline is +3.1e-4 / +1.87e-3.
     Every genuine rank-2 candidate is worse than the single-column baseline; 0 beats.
     Searched minimum P(a.y != 0) over nontrivial functionals (excluding annihilator)
     ranged over [0.09091898, 0.25474932]; hyperplane bound
     `gain <= delta - (delta+loss_out)*L_search` is negative for every source/outer A
     (n21 bound in [-0.01379, -0.00454], n12 similarly negative).  This is search-based
     negative evidence for nested B: no global lower bound on L_true over all nested
     functionals is claimed (Phase96 w1 had exhaustive rank1/relaxed bounds for the small
     original sources; w2 had disjoint-basis bounds for original sources only).
   * No lower candidate was found; no propagation/closure update is needed.

## 2. Exact formulas

* F2 single-column update with hitting A in {n21,n12}:
  `R' = R_B + R_A(0) - delta_A * pmax_B`,
  `pmax' = max(pmax_B, max_k [(1-pmax_B) q_{A,0}[k] + pmax_B q_{A,t}[k]])`,
  where `q_{A,c}[k]` is the conditional nonzero probability of coordinate k in coset
  `c*t_A` (exact Decimal values in 03; sizes n21 cosets 0:7721, ±t:7517; n12 0:153, ±t:149).
* Additive product: `R=R1+R2`, `pmax=max(pmax1,pmax2)`; `R2` additive (checked); rank and
  D sizes combine multiplicatively/additively as below.
* Construction is always a valid `K_new = [[U, K_A],[K_B,0]]` with a single-coordinate
  U; additive products are block products.  Rank per chain:
  `rank = rank(seed) + 7*#(A=n21) + 4*#(A=n12)`; for additive products sum over chains.
  Seed ranks are n3:1, n6:2, n9:3, n12:4, n15:5, n18:6, n21:7, and each F2 step adds
  `n_A/3` (7 for n21, 4 for n12); hence **rank = n/3 for every record** in the closure
  (observed n303:101, n306:102, n600:200, n9996:3332, n9999:3333).
* D (support rows): additive product `|D|=|D_a|*|D_b|`; F2 step
  `|D_new| = n0*sz0 + (n_+ + n_-)*szt`, where `sz0, szt` are coset sizes above and
  `(n0,n_+,n_-)` count rows of the source D_B whose selected best coordinate equals
  `0,+1,-1`.  For example, milestone D sizes: n303 has 56 digits
  (`9790478630685153812496668698216846558344...`), n600 111 digits, n1200 222 digits,
  n3000 555 digits, n9999 1849 digits.  Full exact integers for milestones are in
  `outputs/03_exact_records.json` under `records[n]["D_size"]`; exact recursion is defined
  above and implemented in `03_exact_records.py` (`eval_chain_exact/replay_recipe`).
* R2 exact values for every new record (300-digit tokens) are in 09; they follow
  `R2' = R2_B + R2_A(0) - (R2_A(0)-R2_A(t))*pmax_B` and additive sums across chains.

## 3. Files

Scripts (`scripts/`):
- `lib96.py` — copied Phase96 w1 library (data/spectra/cosets/exact helpers).
- `lib97eval.py` — structured transfer-matrix evaluator for scalar/two linear functionals
  on closure towers (chain blocks, coset tables, caches, additive convolutions).
- `01_asymptotics.py` — q vectors, scalar coset tables, H_A maps/fixed points, rates.
- `02_extend_closure.py` — optimized Pareto DP to N=10000 (fast additive merge), additive
  baselines, frontier statistics, milestone recipes; replicates Phase96 N<=300.
- `03_exact_records.py` — exact replay of all 3233 records at the Phase96 convention
  (120-digit tokens, context 210), order-optimized recipes, rank/R2/D/pmax, milestones;
  writes `03_exact_records.json`.
- `04_tail_asymptotics.py` — exact p*, rho, seed offsets, tail C_r offsets, recipe replay
  verification.
- `05_alt_cosets_spectra.py` — full spectra n9,n12,n15,n18,n21 analysis, alternate coset
  losses, rank2 bound thresholds.
- `06_nested_scan.py` — nested-source coordinate/alt-coset/sparse-pair/SA rank1 scans.
- `07_rank2_nested.py` — rank>=2 joint-distribution tests and empirical L search.
- `09_highprec_records.py` — 300-digit-token exact replay of all 3233 new records and
  cross-check against pod_v w2.

Outputs (`outputs/`):
- `01_asymptotics.json` (+log)
- `02_extend_closure.json` (+log) — full closure rows, baselines, recipes.
- `03_exact_records.json` (+log) — all new records (Phase96-token precision), ranks, D
  sizes for milestones, recipes, R2, pmax; Phase96 84-check.
- `04_tail_asymptotics.json` (+log)
- `05_alt_cosets_spectra.json` (+log)
- `06_nested_scan.json` (+log)
- `07_rank2_nested.json` (+log)
- `09_highprec_records.json` (+log) — 300-digit exact values all 3233, pod_v cross-check.
- `10_summary.json` — consolidated structured summary (same content as submission.json).
- `05_alt_cosets_spectra.log`, `06_nested_scan_coord.log` etc.

## 4. Verification / scope honesty

* All 3233 new records are valid construction recipes (additive block products of
  seed atoms wrapped by single-column F2 mixes with A=n21/n12) with exact Decimal R_phi
  and R2 and integer rank; D is defined recursively and exact for all milestone records.
* The closure is exact over the stated recurrence (additive + single-column hitting F2);
  strict improvement statements versus additive baselines are robust (deltas >> float
  error; exact replay spot-verified).  No claim is made that multi-column U is
  mathematically impossible on nested sources beyond the search evidence above; for
  original small sources the Phase96 exhaustive bounds already exclude them.
* Exact token precision: 03 uses Phase95/96 120-digit tokens (matches the Phase96 official
  exact strings bit-for-bit); 09 upgrades to 300-digit Phase96 w3 tokens and matches
  independent pod_v w2 to 1e-175.  Values beyond ~1e-116 differ between 03 and 09 purely
  because of token precision.
* No global Theta(C7) theorem, no corridor change, EOH out of scope.
