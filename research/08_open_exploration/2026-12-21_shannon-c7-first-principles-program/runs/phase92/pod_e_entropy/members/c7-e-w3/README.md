# Phase 92 / Pod E / `c7-e-w3` — theory, prefix-cost validity, bounds, propagation

**Writes only under** `runs/phase92/pod_e_entropy/members/c7-e-w3/`.
Pinned Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`,
`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`.

## 1. Headline / honest status

* **n21 D7721 baseline independently verified** (D size, kernel, weight
  histogram, exact Decimal metrics). Exact Decimal (prec 220 = prec 320):
  `R_phi = 0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413872233624681668580279713890326101415577535024057332558829855174934020526897992059733126558345481075033724429058134730997394...`
* **Brief's 149-digit R_phi token agrees through fractional digit 145**; its
  last four digits (`2584`) are a low-precision artifact. phase78's Decimal-80
  tail also has ~14 unreliable digits. Float64 forward sums carry ~2e-14
  rounding (e.g. `0.9468978101681422`), so use Decimal for exact pins.
* **Prefix-set cost decomposition proved and checked** for R_phi, R2, R_J on
  11 full n21 orders (table vs direct trie max absdiff `2.53e-13`) and
  exhaustively on n6 (all 720 orders), exactly by subset DP on n9, n12.
* **No new n21 R_phi record found by w3** and **no R_phi <= 0 / negative
  R2** claim. Order search / small exact tests only. The independent
  closed-lattice exact DP by p92-w2 (see §5) reports global optimum equal to
  the baseline to within float rounding (`-8.9e-16` total; min non-tight edge
  slack `8.0e-5`), i.e. **baseline remains optimal under that float DP**.
* **Alert (already fixed by w1)**: w1's first `04_cost_dp.cpp` `phi_val` and
  `05_validate_prefix.py` `phi_fast` used a wrong C in `(1/3,1/2)` branch;
  see §4. w1's `fast_eval.hpp` was and is correct.
* Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
  No all-n proof, no unconditional Theta, EOH out of scope.

## 2. Baseline verification (`scripts/01_verify_baseline.py`, 30/30 PASS)

* K21 is RREF rank 7, pivots `[0,1,2,3,4,7,11]`; brute hitting over all
  `7^7-1 = 823542` nonzero coefficient words: **bad 0**.
* `D = K^perp cap {0,+-1}^21` rebuilt by two independent MITM splits
  (`10|11` and `9|12`): identical **7721 rows**, kernel-exact, distinct,
  negation-closed, contains 0. Row int8 SHA-256
  `18d83e41eb02f91062d59b090a6034424b466f180d9aea2c6946c89f7b20c180`.
* Weight histogram `{0:1, 3:2, 4:6, 5:12, 6:20, 7:44, 8:64, 9:140, 10:258,
  11:372, 12:546, 13:698, 14:958, 15:1374, 16:1472, 17:1058, 18:510,
  19:156, 20:28, 21:2}`, independently reproduced by exact syndrome DP over
  F7^7.
* Exact Decimal (prec 220, identical to prec 320 for all printed 219
  fractional digits):
  * `R_phi = 0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413872233624681668580279713890326101415577535024057332558829855174934020526897992059733126558345481075033724429058134730997394`
  * `R2    = 0.603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819884783450405069394177049120890652401046710926172941021194778827992405864180120953602989403788807588740852923773349223604623`
  * `R_J   = 0.416168867291879278620972680096835698626746701114705983525012360705059974089204410358131860141841512615980933332068772762121229753973194409184893929176460367664539513832577619875280047736860583637389884943196717407137195`
  * `R_full= -0.468175319138667950983238585948378381875066166451790205555354244104377980715856634858976709813070256143701370993905393948357038908944087792451686781934363829745970043512811714496384262727652352203267898517797611969141595`
  * `Z = 7.83219221816107049...`, `Ea = 7.49525050685111321...`,
    `target = 4.41367274430089727...`, `C_full = 0.0193415929813917436...`
* Float64 sequential trie (own evaluator): R_phi `0.9468978101681422`,
  R2 `0.6035790071966955`, R_J `0.4161688672918125`,
  R_full `-0.4681753191386564`; level node counts
  `[3,9,27,81,243,729,1053,1521,4563,7137,7527,7721,...,7721]`
  (after coordinate 11 the map is injective; tail 9 coordinates cost 0).
* R_phi >= R2 >= R_J >= 0 and R_full < 0 verified in Decimal; R_full,
  C_full, Z, Ea, target are order-independent.

## 3. Prefix-set cost decomposition — theorem, proof, tests

Let `D ⊂ {-1,0,1}^n`, `p(d)=u^{wt(d)}/Z`, `u=1/(2cos(pi/7))`,
`target = E_p[wt] ln(1/u)`.  For an order `pi=(j_1,...,j_n)` and
`S_{i-1}={j_1,...,j_{i-1}}`, the **atoms/blocks** of `S` are the equivalence
classes of rows equal on `S`.  For a block `B` let `gm=sum_{d∈B}p(d)` and
`cm_c=sum_{d∈B,d_j=c}p(d)`, `q_c=cm_c/gm`, `C_B=sum_c q_c^2`.  Define

```
cost_phi(S,j) = sum_B gm * phi(C_B)
cost_R2(S,j)  = sum_B gm * (-ln C_B)
cost_RJ(S,j)  = -ln( sum_B gm * C_B )
```

Then for every order

```
R_phi(pi) = sum_i cost_phi(S_{i-1},j_i) - target
R2(pi)    = sum_i cost_R2(S_{i-1},j_i)  - target
R_J(pi)   = sum_i cost_RJ(S_{i-1},j_i)  - target .
```

**Proof.** The sequential trie prefix state after reading `S` *is* exactly
the partition of `D` into `S`-atoms (values on `S` only; internal order of
`S` irrelevant). Given an atom `B`, the conditional law of `d_j` is
`(cm_c/gm)_{c∈{-1,0,1}}`, so `C_B` depends only on `B` and `j`. The level
expectation is linear in the atom masses: `sum_B gm * h(C_B)` for the level
functional `h` (`phi`, `-ln`, 0 for RJ's inside average). Hence each level
cost depends only on `(S,j)`, not on the ordering inside `S` nor on later
coordinates. `target`, `Z`, `Ea`, `C_full`, `R_full` are functionals of `p`
alone.  `phi(C)` is the minimum Shannon entropy over 7-symbol laws with
collision `C`; here `C_B ∈ [1/3,1]` (ternary alphabet), the extremiser is
two-valued with support `m∈{2,3}` and on `[1/3,1/2)` the active branch is
`m=3,k=2` (two large `b=(1+s)/3`, one small `a=(1-2s)/3`,
`s=sqrt((3C-1)/2)`), while for `C>=1/2` it is `m=2` with
`a,b=(1∓sqrt(2C-1))/2`.

**Verification** (`scripts/03_decomposition_and_small_exact.py`, 10/10 PASS):

* n21 D7721, 11 orders (identity, reverse, prefix/tail swaps, rotation, 6
  fresh random): sum of prefix costs vs direct full-trie evaluator max
  absdiff `2.53e-13`; per-level max diff `2.52e-13`; R_full invariant.
* Same prefix set `S` with two different internal orders gives identical
  next-level cost table vs direct trie (`Ephi=0.5990485989716426` at S of size 5).
* **n6 (K6, D=11)**: all `6! =720` orders enumerated; optimum R_phi
  `.29684740434135826` equals subset-DP optimum and **96** optimal orders
  match; R2/RJ optima also match DP.
* **n9 (K9 representative, D=41)**: exact `2^9` subset DP; identity is R_phi
  optimum `.42702612995651856`, **756** optimal orders. (This K9 is the
  phase88 baseline representative, not the later `.418965...` record.)
* **n12 (K12, D=153)**: exact `2^12` subset DP reproduces optimum
  `.5590882802896195` (float; phase86 Decimal `.55908828028961520566...`),
  **25920** optimal R_phi orders, identity optimal; R2/RJ optima differ
  (`.063735921568680`, `.020686273604856`, 1920 orders each), confirming
  identity is not R2/RJ optimal.

## 4. Exact DP, cost-table sanity, bounds, optimizations

**Recurrence.** Let `V(empty)=0` and for `T != empty`
`V(T)=min_{j∈T} [ V(T\{j}) + cost(T\{j}, j) ]`.  Then
`min_{pi∈S_n} R_phi(pi) = V({1..n}) - target`; exact because maximal chains
of the Boolean lattice are in bijection with coordinate permutations.
`n·2^{n-1}=22,020,096` transitions for n=21; `2^21=2,097,152` states.

**Per-transition hierarchy (admissible bounds).**
For every block `C_B∈[1/3,1]` and `phi(C) >= -ln C >= 0`, and by Jensen
`sum_B gm(-ln C_B) >= -ln(sum_B gm C_B)`. Hence
`cost_phi(S,j) >= cost_R2(S,j) >= cost_RJ(S,j) >= 0`; summing (and for the
global hierarchy):
`R_phi(pi) >= R2(pi) >= R_J(pi) >= 0`, and `R_phi(pi) <= n ln 3 - target`
(also `R_phi <= ln Z`).  Checked on 200 random (S,j): 0 violations; grid
`min(phi(C)+ln C)=-2.2e-16`; both global hierarchy checks pass.  Partial path
cost is an admissible lower bound for branch-and-bound (monotone nonnegative
increments), and once `S` is injective all remaining costs are exactly 0.

**Injectivity structure** (`scripts/02_injective_masks.py`): using all
29,803,060 row pairs (100,303 distinct agreement masks), exact downward SOS:
`2,002,367` non-injective masks (95.48% of 2^21; by popcount: ... k=18:164,
k=19:8, k>=20:0), max agreement popcount **19**, so every 20-coordinate
projection is injective.  This alone saves only ~5% states / ~3% transitions.

**Closure-lattice compression (w2's key optimization, independently verified
in `scripts/05_closure_lattice.py`).**  For prefix `S`, let
`Cl(S)={j: P_{S u {j}}=P_S}` (coordinates constant on every S-atom).  Adding
such a `j` costs 0 and refines no block; `Cl` is extensive, idempotent and
monotone, so saturating every order to closed sets preserves
R_phi/R2/R_J/R_full.  Computing `Cl(S)` independently via pair agreement
masks and downward SOS gives exactly **108,506 closed states** (matches
w2's `states_closed=108506`), extensive/idempotent true, `Cl(full)=full`,
`Cl(root)=0`; closed-state popcount distribution
`{0:1,1:18,2:153,3:803,4:2872,5:7333,6:13702,7:19034,8:20028,9:16621,10:11728,11:7671,12:4501,13:2334,14:1025,15:438,16:158,17:62,18:15,19:8,21:1}`.
Labeled `(S,j)` edges over closed states = **1,391,517** (matches w2), with
967,334 distinct closure targets.  `scripts/00_phi_branch_alert.py` also
shows why `C in (1/3,1/2)` needs the correct branch (below).

**Cost-table workload**: sampled estimate of
`sum_S (# rows in non-singleton blocks)*(n-|S|)` is `~1.3e11` row-j updates;
this is why a direct 2^21 Python/C++ table is heavy while the closure
lattice (108,506 states) is the practical exact route.

**Precision caveat for any exact DP**: float64 cost totals carry ~1e-13
summation noise (our table-vs-trie diff up to 2.5e-13).  w2's reported global
optimum total differs from identity by `-8.9e-16` (noise), and its minimum
non-tight edge slack is `8.0e-5`; thus non-tie orders are strictly worse, but
the optimal/tie class (w2 counts 311,351,040 orders within 1e-11) should be
read as float-tie precision.  Exact rational/interval confirmation of the
optimal class is a remaining nice-to-have; no order with strictly lower R_phi
is found.

**Phi-branch alert** (`scripts/00_phi_branch_alert.py`): w1's original
`04_cost_dp.cpp` and `05_validate_prefix.py` used `a=(1-s)/3` twice and
`b=(1+2s)/3` (m=3,k=1) on `C in (1/3,1/2)`, but the true minimum is
m=3,k=2 (two large, one small). At C=0.4: wrong `1.005213191`, true
`0.980132210`; max error `0.17425` on `[1/3,1]`. Under the wrong branch
baseline identity R_phi becomes `1.0064859429` instead of `0.9468978101681422`.
w1's `fast_eval.hpp` (full m=2..3 k-loop) is correct (max diff `7.8e-16`);
w1 acknowledged and fixed both (message 06:44) and recompiled; also fixed
the `R_J` accumulation bug in `05_validate_prefix.py`.  Do not use cost-table
or DP outputs produced by the pre-fix binary.

## 5. Independent order search / small checks / w2 status

* w3 sampled 11 full n21 orders (identity/reverse/swaps/rotation/6 random):
  only identity/tail/prefix swaps tie R_phi (tail swaps add zero cost); all
  other sampled orders are strictly worse (`1.2174 .. 1.6058`).
* w1's near-tie candidate
  `[0,1,2,3,4,5,6,7,8,9,11,15,13,12,19,20,10,16,14,18,17]` independently
  evaluated: R_phi `0.9468978101681431` (= identity + `8.9e-16` float tie),
  R2 `0.603222558209814` (better than identity `.603579007196696` by
  `-3.56e-4`), R_J `0.417757211925762` (worse than `.416168867291812`);
  R2/RJ trade-off, not a new R_phi.
* p92-w2's independent complete exact DP (`members/c7-e-w2/outputs/dp_closed_result.json`)
  on the closure lattice: `states_closed=108506`, `edges=1391517`,
  `opt_total=5.3605705544690299`, identity total `5.3605705544690307`,
  `dpopt_minus_identity_total=-8.88e-16`, min non-tight slack `8.0e-5`,
  full `2^21` DP agrees; optimal order
  `[0,1,2,3,4,5,6,7,8,9,12,13,15,18,10,11,14,16,17,19,20]`, 311,351,040
  orders within 1e-11.  This is consistent with "baseline is global R_phi
  optimum up to float tie"; w1's full DP was still running at finalization.
* No `R_phi <= 0`, no negative R2/RJ; no all-n or Theta claim.

## 6. Propagation of a lower n21 value (`scripts/04_bounds_propagation.py`)

If a new n21 value is `R21' = R21 - Delta`, `Delta>0`, then for every tensor
product with pinned factor `B`:
`R_phi(n21^k (+) B) = k R21 + R_phi(B) - k*Delta`.

Pinned current records and multipliers (factor constants inferred by
subtraction from the brief's records; consistency checks pass):

| family | pinned current R_phi | n21 copies c | new value | factor R_phi (inferred) |
|---|---|---|---|---|
| n30 = n21 (+) n9 | 1.3658630973848301868890538556431993969503 | 1 | current - Delta | R9 = .41896528721671097840... |
| n48 = n21 (+) n27 | 2.1860118010448583527468217452165802750968 | 1 | current - Delta | R27 = 1.23911399087673914426... |
| n51 = n21^2 (+) n9 | 2.312760907552949395373133759499846783842755 | 2 | current - 2 Delta | R9 = .41896528721671097840... |
| n57 = n21^2 (+) n15 | 2.581280576387224736359533788862168234480593 | 2 | current - 2 Delta | R15 = .68748495605098631939... |
| n60 = n21^2 (+) n18 | 2.713944323996266582825927697286675651931207 | 2 | current - 2 Delta | R18 = .82014870366002816586... |
| n42 = n21^2 | 2 R21 = 1.893795620336238416968159807712... | 2 | current - 2 Delta | 0 |
| n39 = n21 (+) n18 | 1.76704651382814737... | 1 | current - Delta | R18 |
| n36 = n21 (+) n15 | 1.6343827662191055... | 1 | current - Delta | R15 |
| n33 = n21 (+) n12 | 1.505986090457734414... | 1 | current - Delta | R12 = .55908828028961520566... |

Periodic families: for all `k>=1` and bases `B in {empty, n9, n12, n15,
n18, n27, ...}`, `R_phi(n21^k (+) B)=k R21+R_phi(B)`, lowering by `k*Delta`;
`n21^k` itself lowers by `k*Delta`.  Any `Delta>0` strictly lowers every
listed record (all coefficients positive).  Thresholds for n21 itself to fall
below current factor records:
`Delta > R21 - R9 = .52793252295140823008...`,
`> R21 - R12 = .38780952987850400282...`,
`> R21 - R15 = .25941285411713288909...`,
`> R21 - R18 = .12674910650809104263...`;
(R27 and all product records are already above R21, so thresholds negative).
For a product with multiplicity `c` to fall below target `T`, need
`Delta > (current - T)/c`; full table in `outputs/04_bounds_propagation.json`.

**Not claimed:** no new n21 record from w3; no exact rational optimality
proof of the float DP; no claim on all-n Theta; factor pins for the large
products are from the brief (not independently recomputed here).

## 7. Files

Scripts: `lib92.py` (fresh GF7/MITM/DP-hist/phi/trie/Decimal/cost library),
`00_phi_branch_alert.py`, `01_verify_baseline.py`, `01b_decimal_convergence.py`,
`02_injective_masks.py`, `03_decomposition_and_small_exact.py`,
`04_bounds_propagation.py`, `05_closure_lattice.py`.
Outputs: `01_verify_baseline.json`, `01b_decimal_convergence.json`,
`00_phi_branch_alert.json`, `02_injective_masks.json`,
`03_decomposition_and_small_exact.json`, `04_bounds_propagation.json`,
`05_closure_lattice.json` (+ `.log`s), `noninjective_masks_bool.npy`,
`agreement_masks_unique.npy`, `closure_bits.npy`.
`submission.json` summarises the same.
