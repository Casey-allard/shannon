# lq-p3-w17 — Exact root/threshold certificate engine and asymptotic lift ledger

Pod 3 (`pod3_blowup`) worker `lq-p3-w17`, shared task `task-24`, tree
`tree-cf3b9aaf4be9b9c1`. All writes are confined to this agent directory;
temporary public-paper downloads were made only in `/tmp`.

**Status:** `computer-assisted (exact arithmetic)`. No new witness beating the
certified baseline was constructed; this work supplies the exact comparison
engine, the exact dimension thresholds for `d = 1..24`, the lift/product
ledger, and an exact-arithmetic audit of the recursive constructions from the
public literature.

## Files

| file | purpose |
| :--- | :--- |
| `rootcert.py` | Pure-integer certified root interval engine, exact baseline comparison, exact algebraic `vartheta(C7)` comparison (auxiliary), self-test. |
| `lift_ledger.py` | Seed/JSON witness loader, exact rate ranking, arbitrary-product optimizer + exact verification, recorded-transformation evaluator, threshold generator. Writes `root_ledger.json`, `thresholds.json`. |
| `recursive_rate.py` | Public-literature recursive constructions as rate transformations (Itty, Gao, BPZ multi-gadget, Tandon Theorem 2), rule admissibility checks, required-gain tables, squaring fixed-point analysis. Writes `recursive_rates.json`. |
| `root_ledger.json` | Machine-readable lift ledger on the five campaign seeds (all exact decisions). |
| `thresholds.json` | Exact `M_min(d) = floor(B^d)+1` for `d=1..24` with certified root intervals. |
| `recursive_rates.json` | Machine-readable literature audit and required gains. |
| `rootcert_selftest.log`, `ledger_run.log`, `recursive_run.log` | Captured exact outputs. |

Pinned environment used for every run:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
```

## 1. `rootcert.py` — exact root/threshold engine

Baseline (audited `d=700` checkpoint):
`B = 32588407547461085 / 10^16 = 3.2588407547461085` (exact rational).

* `root_interval(M, d, k=30)` returns `(lo, hi)` as `Fraction`s with
  `lo**d <= M <= hi**d` and `hi - lo <= 10**(-k)`. It computes
  `a = floor(M**(1/d) * 10**k)` by integer binary search on the exact predicate
  `a**d <= M * 10**(k*d)`; `lo = a/10**k`, `hi = (a+1)/10**k` (collapsed to a
  point when the root is exact at that precision). No float is used.
* `compare_to_baseline(M, d)` returns the exact boolean
  `M * 10**(16*d) > 32588407547461085**d` (i.e. `M**(1/d) > B`).
  `compare_to_baseline_sign` gives `+1/0/-1`.
* `compare_to_vartheta(M, d)` (auxiliary algebraic reference) is exact:
  `vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7))` is the unique root `> 7/3` of the
  integer cubic `q(t) = t**3 + 7 t**2 - 49 t + 49`. Rational bisection on
  `q(a/10**m)` isolates it, and the comparison of `M**(1/d)` with
  `vartheta(C7)` is decided by exact integer inequalities
  `M*10**(m*d) <= a**d` or `>= (a+1)**d`, refining `m` until decided
  (terminates because `vartheta**d` is irrational for every `d >= 1`).
* `floor_vartheta_power(d)` reproduces the published exact floor list
  `[3, 11, 36, 121, 401, 1333, 4424]` for `d=1..7` (obstruction map §6 E3).
* Self-test passes: `rootcert selftest: PASS` (exact roots, interval
  containment, binary-search bracket, all thresholds, `vartheta` consistency).

## 2. Exact baseline thresholds `M_min(d)` for `d=1..24`

`M_min(d) = floor(B**d) + 1 = floor(32588407547461085**d / 10**(16*d)) + 1`.
Each row was checked by exact integers:
`(M_min-1)*10**(16d) <= C**d < M_min*10**(16d)`; the root column is the
certified `[lo, hi]` interval (width `<=1e-30`) displayed truncated to 24
decimal digits (full 36-digit endpoints and exact numerators/denominators are
in `thresholds.json`).

| d | M_min | root(M_min) | aux M_min to beat vartheta |
|---:|---:|---:|---:|
| 1 | 4 | 4.000000000000000000000000 | 4 |
| 2 | 11 | 3.316624790355399849114932 | 12 |
| 3 | 35 | 3.2710663101885897282248... | 37 |
| 4 | 113 | 3.2603904386951341640997... | 122 |
| 5 | 368 | 3.2596394386926580409057... | 402 |
| 6 | 1198 | 3.2589382857393588384983... | 1334 |
| 7 | 3904 | 3.2589134740212454500340... | 4425 |
| 8 | 12721 | 3.2588558948146452546943... | 14678 |
| 9 | 41455 | 3.2588479827293429767699... | 48697 |
| 10 | 135093 | 3.2588418480155854330885... | 161558 |
| 11 | 440246 | 3.2588413623067455555951... | 535996 |
| 12 | 1434689 | 3.2588408182183769764385... | 1778255 |
| 13 | 4675422 | 3.2588407605994023013057... | 5899656 |
| 14 | 15236456 | 3.2588407638595636286221... | 19573095 |
| 15 | 49653182 | 3.2588407555043719065340... | 64937013 |
| 16 | 161811813 | 3.2588407553255363384916... | 215439396 |
| 17 | 527318930 | 3.2588407549992624643544... | 714756219 |
| 18 | 1718448418 | 3.2588407547920714665780... | 2371323267 |
| 19 | 5600149739 | 3.2588407547741127592816... | 7867261439 |
| 20 | 18249996200 | 3.2588407547536596403495... | 26100955286 |
| 21 | 59473831388 | 3.2588407547467205120357... | 86594283434 |
| 22 | 193815745568 | 3.2588407547466065456566... | 287291014497 |
| 23 | 631614650567 | 3.2588407547462482083314... | 953135977775 |
| 24 | 2058331564561 | 3.2588407547461459499859... | 3162187977652 |

The `d=1` baseline threshold `M=4` is already above `vartheta(C7)=3.317667`;
all listed `M_min(d)` are exact. The last column is auxiliary
(`floor(vartheta^d)+1`), not a claim about `Theta(C7)`.

## 3. Lift ledger (`root_ledger.json`)

### 3.1 Seeds (exact inputs)

Each seed was re-read from `seeds/`, structurally checked, hashed, and
independently verified zero-conflict with numpy `int16` pairwise broadcasting
(boolean, exact `int16` cyclic distances). All five pass:
`d4: 5,778`; `d5: 67,161`; `d6: 624,403`; `d7: 6,791,455`;
`d8: 73,720,153` unordered pairs checked.

| witness | d | M | certified rate interval (first 24 digits) | beats B? | sha256 |
| :--- | ---: | ---: | :--- | :---: | :--- |
| `seed-d4-M108` | 4 | 108 | 3.2237097954706257586600... | False | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` |
| `seed-d5-M367` | 5 | 367 | 3.2578659667835159504124... | False | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` |
| `seed-d6-M1118` | 6 | 1118 | 3.2216149645731530163796... | False | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` |
| `seed-d7-M3686` | 7 | 3686 | 3.2322720320894334686875... | False | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` |
| `seed-d8-M12143` | 8 | 12143 | 3.2399682127669967946448... | False | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` |

All seeds are below `B` and below `vartheta(C7)`. Best single witness:
`seed-d5-M367`, certified rate
`[3.257865966783515950412479668655, 3.257865966783515950412479668656]`
(exact `367^(1/5)`), strictly below `B` by exact comparison
(`367*10^80 < 32588407547461085^5`).

### 3.2 Products / weighted geometric means

Model: finite Cartesian products have `D = sum_i k_i d_i` and
`N = prod_i M_i^(k_i)` (block lemma). Then

`N^(1/D) = prod_i (M_i^(1/d_i))^(k_i d_i / D)`

is a weighted geometric mean of factor rates with weights
`w_i = k_i d_i / D`, `sum_i w_i = 1`. For `R = max_i M_i^(1/d_i)`:
`prod_i r_i^(w_i) <= prod_i R^(w_i) = R`. Equivalently, for the best factor
`(d*, M*)`: `M_i^(d*) <= M*^(d_i)` for all `i` implies
`N^(d*) = prod_i (M_i^(d*))^(k_i) <= prod_i (M*^(d_i))^(k_i) = M*^D`.
**Products can never exceed the best factor rate**; equality occurs only when
every factor with `k_i > 0` has maximal rate.

Exact verification (`--max-product-copies 10`): all `3,002` multiplicity
vectors with total copies `1..10` over the five seeds satisfy
`N^(d*) <= M*^D`; `10` equalities (exactly the pure powers of the best factor
`seed-d5-M367`, `k=1..10`), `2,992` strict inequalities. Deterministic random
check: `120` products with total copies up to `34`, all strict. No product,
weighted geometric mean, or repetition of seeds beats `B`.

### 3.3 Recorded transformations

`lift_ledger.py` evaluates every applicable recorded transformation:
`identity` (5), `embed_trivial_coordinate` (5), `strong_power_1/2/3` (15),
`cartesian_product` (15): `40` evaluated results, `0` beating `B`; the best
transformed value equals the best single witness. The ledger also records the
public-literature transformations (with formulas and provenance) in its
catalogue: Gao binary profile product, heterogeneous Gao profile product,
Itty two-copy lift, BPZ family rule. Gao products require a verified
`gao_profile`; none of the seeds carries one, so `gao_products_evaluated = 0`
(literature gadget arithmetic is instead audited in `recursive_rate.py`).

### 3.4 Pluggable Round-2 inputs

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  lift_ledger.py --json /path/to/witness1.json /path/to/witness2.json
```

Accepts a single witness object, a JSON list, or `{"witnesses": [...]}`;
supports `discrete_z7`, `continuous_torus`, and `compact_generator` (uses
`claimed_M`), and optional `gao_profile` for Gao-product evaluation. The
ledger re-ranks witnesses by exact rate, re-runs the product verification and
transformation evaluation, and reports the best certified lower bound plus any
witness that beats `B` exactly.

## 4. Recursive constructions as rate transformations (public literature)

**Provenance warning.** Definitions, profiles, combining rules and base
constructions are transcribed from the public paper
R. Tandon, *Strengthening Recursive Constructions for Zero-Error Shannon
Capacity*, [arXiv:2608.30273v1](https://arxiv.org/abs/2608.30273) (31 Aug 2026;
HTML fetched to `/tmp`), with Itty et al. `134753` in `d=10` from
[arXiv:2607.21517](https://arxiv.org/abs/2607.21517). These public literature
objects are **NOT independently verified here from explicit coordinates**.
What is exact here is the integer arithmetic applied to the paper's stated
profiles/rules, and the exact root comparisons. By contrast, seed checks in
§3 are exact on campaign seed files.

### 4.1 Formulas implemented

* **Itty two-copy lift** `(d, a)` with `t` removed words:
  `(D, N) = (2d, (a-t)^2 + 2 t a) = (2d, a^2 + t^2)`; `a=367, t=8` gives
  `134753 = 367^2 + 8^2` (`d=10`).
* **Gao binary product** (Lemma 1, eq. (22)) on profile `(a,t,s,o,h,v)`:
  `a12=(a1-t1)(a2-t2)+t1*s2+s1*t2`, `t12=t1*o2+o1*t2`, `s12=s1*s2`,
  `o12=o1*o2+(h1+v1)(h2+v2)`, `h12=h1*o2+o1*v2`, `v12=v1*o2+o1*h2`.
* **Heterogeneous Gao product** (Theorem 1, eq. (39)): same `a12,t12`, and
  `s12=j0*o2+jH*h2+jV*v2`, `o12=o0*o2+qH*h2+qV*v2`,
  `h12=h0*o2+(jV-qV)*v2`, `v12=v0*o2+(jH-qH)*h2`.
* **BPZ seven-family rule** (Proposition 1): each output family is the sum
  over allowed label tuples of products of input cardinalities; rules
  `S_2a(20), S_3a(58), S_3b(45)` and terminal code `K_4a(49)` were
  transcribed from Appendix A. An independent combinatorial check against the
  paper's label-separation relation confirms all four are admissible
  (`bpz_rule_checks.all_admissible = true`, word counts match).

### 4.2 Reproduced numbers (exact integer arithmetic on paper data)

| construction | D | exact code size supplied/derived | certified rate interval (first 32 digits) | published decimal | consistent? | beats B? | beats vartheta? |
| :--- | ---: | :--- | :--- | :--- | :---: | :---: | :---: |
| Itty et al. `134753` | 10 | `134753` | 3.25802073729324535952785870... | `3.25802073...` | yes | **False** | False |
| Gao binary recursion | 200 | `a_200` (103 digits, derived) | 3.258789153908691016196765... | `3.258789153908691016...` | yes | **False** | False |
| BPZ base profile recursion | 200 | `a_200` (103 digits, derived) | 3.258805369885465572582975... | `3.258805369885...` | yes | **False** | False |
| BPZ multi-gadget recursion | 500 | `M_bpz` (257 digits, derived) | 3.258827985920007034526478... | `3.258827985920007034526478965794221...` | yes | **False** | False |
| Tandon Theorem 2 | 500 | `M_star` (257 digits, paper eq. 106) | 3.258832620353266309121539... | `3.2588326203532663091215390518104754376053875943219...` | yes | **False** | False |

The exact integer sizes `a_200` (both trees) and `M_bpz` are in
`recursive_rates.json`. The derived `a_200` values reproduce the published
decimals; `M_bpz` reproduces `3.258827985920007034526478965794221...`; the
root interval of the paper's explicit `M_star` reproduces
`3.2588326203532663091215390518104...`. **Key finding: every listed public
literature bound is still BELOW the campaign baseline
`B = 3.2588407547461085`** (the audited `d=700` checkpoint), by exact integer
comparison.

### 4.3 Required gains to beat `B` (exact arithmetic)

For each published construction, `deficit = M_min(D) - M`,
`size factor = M_min(D)/M`, and the required root-rate multiplier is `B/r`
(interval from certified root bounds).

| construction | D | deficit (words) | size factor to B | required rate multiplier |
| :--- | ---: | ---: | ---: | ---: |
| Itty `134753` | 10 | 340 | 1.002523134920929404 | 1.000251691907137585 |
| Gao `d=200` | 200 | `12958876104357787372...` | 1.003171866487233003 | 1.000015834359015093 |
| BPZ base `d=200` | 200 | `88908443760100166646...` | 1.002173994063687932 | 1.000010858230739987 |
| BPZ multi `d=500` | 500 | `66558388975800160270...` | 1.001961029709501624 | 1.000003918226477934 |
| Tandon `d=500` | 500 | `42416128456226142053...` | 1.001248830764791510 | 1.000002496106363790 |

Equivalently, in size terms at fixed dimension, Tandon's `M_star` is short of
`M_min(500)` by a factor `1.00124883...` (about `0.125%` more words). Full
deficit integers and exact fractions are in `recursive_rates.json`.

### 4.4 Which seed parameters would beat `B`?

For seed `(d,a)` the following are necessary arithmetic thresholds for the
stated size formulas (they do not assert that the required private pairs or
auxiliary sets exist):

| seed | d | a | M_min(d) | deficit | required rate multiplier | Itty `t_min` (`a^2+t^2 >= M_min(2d)`) | Gao `s_min` at `t=8` | unconstrained min `s` (argmin `t`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| d4 | 4 | 108 | 113 | 5 | 1.010897680468894071 | 33 | 171 | 60 (t=106) |
| d5 | 5 | 367 | 368 | 1 | 1.000299210579112607 | 21 | 389 | 185 (t=366) |
| d6 | 6 | 1118 | 1198 | 80 | 1.011555009081567171 | 430 | 12662 | 643 (t=1116) |
| d7 | 7 | 3686 | 3904 | 218 | 1.008219828774591180 | 1285 | 106799 | 2068 (t=3684) |
| d8 | 8 | 12143 | 12721 | 578 | 1.005824915783045347 | 3790 | 909600 | 6664 (t=12141) |

The `d=5, a=367` seed is only one word short of the single-copy baseline
threshold (`368`), needs `t_min = 21` for an Itty two-copy lift (published
gadget has `t=8`), and needs `s_min = 389` auxiliary words at `t=8` for a
single Gao product (base gadgets have `s=367`, from `367-8` private pairs and
`o+h+v=367`). Required exact fractions `B^d/a` and root-rate intervals for each
seed are in `recursive_rates.json`.

### 4.5 Fixed-point rate of homogeneous squaring

Starting from the Gao/BPZ base profiles and repeatedly applying `Gao(G,G)`
(`d` doubles each step), the exact integer iterates give:

| k | d | Gao base rate | BPZ base rate |
|---:|---:|---:|---:|
| 0 | 5 | 3.257865966783515950 | 3.257865966783515950 |
| 1 | 10 | 3.258020737293245360 | 3.258020737293245360 |
| 2 | 20 | 3.258251329307169462 | 3.258252785687515956 |
| 3 | 40 | 3.258515472797530824 | 3.258521469106114396 |
| 4 | 80 | 3.258710602356931174 | 3.258722962271357343 |
| 5 | 160 | 3.258784805780650104 | 3.258800700819712183 |
| 6 | 320 | 3.258780470098655617 | 3.258796520631599459 |
| 7 | 640 | 3.258742971638563817 | 3.258757729730051577 |

All finite depths `k=0..7` are certified and below `B` (exact integer
comparison). Normalized auxiliary ratios `t/a, s/a, o/a, h/a, v/a` converge to
`0` under squaring, so the per-doubling boost tends to `1` and the rate
sequence decreases after `k≈5`; continuing the exact integer profile iterates
to `k=13, d=40960` and evaluating `a_k^(1/d_k)` with 60-digit Decimal logs
(numerical, labelled) gives estimated limits `3.2586163199...` (Gao base) and
`3.2586275368...` (BPZ base), both below `B` and below the optimized
non-uniform 200-dimensional trees of §4.2. These are numerical extrapolations,
not all-depth certificates.

## 5. Limitations and non-claims

* No new finite witness beating `B` was produced; the best certified lower
  bound from the seed ledger is the existing seed rate `367^(1/5)`.
* Public literature gadget validity is not independently verified here;
  only the arithmetic of the stated profiles/rules and the exact roots are
  checked. Literature decimal rates are not treated as certified records.
* `t_min`, `s_min` are arithmetic thresholds for the quoted size formulas;
  they do not assert existence of private-pair/auxiliary structures.
* `vartheta(C7)` comparisons are auxiliary algebraic reference values.
* No closed bucket 1–37 upper-bound proposal is revived; no git operations,
  no subagents, no installs, no GPU, no writes outside this agent directory.
