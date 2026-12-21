# p6-w11 — d=1..7 local-conditioning decay baseline kill script

- **Agent:** `p6-w11` (Pod 6, red-team)
- **Assignment:** d=1..7 local-conditioning decay baseline `b_d = (3/7)^d`
- **Status:** `computer-assisted (exact arithmetic)` — gate/baseline audit, **not** a mathematical candidate
- **Isolation:** worked only from the master obstruction map, `COMMON_BRIEF.md`, `checks/`, `templates/`, and existing repository prior art; no Pod 1–5 output was read.

## Deliverables

| File | Purpose |
|---|---|
| `kill_local_decay.py` | Importable + CLI module: exact rational baselines, `audit_species1(values)`, boundary probe cases, human-readable table printer. |
| `script.py` | Deterministic selftest driver: 255 assertions, 26 audit cases, 25 black-box shared-verifier boundary candidates. |
| `output.json` | Exact captured stdout of `python3 -B -W error script.py` (pure JSON, 287,399 bytes, deterministic, 6.4 s). |
| `README.md` | This document. |
| `submission.json` | Machine-readable submission per `templates/SUBMISSION_TEMPLATE.json`. |

Reproduce from the repository root:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
D="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w11"
python3 -B -W error "$D/kill_local_decay.py"          # tables + all probe audits (text)
python3 -B -W error "$D/kill_local_decay.py" --json   # machine-readable baselines + audits
python3 -B -W error "$D/script.py" > "$D/output.json"  # full selftest + verifier black-box runs
python3 -B -W error "$D/script.py" --text             # same run rendered as tables
```

## 1. Provenance of the local-conditioning decay `(3/7)^d`

The baseline is not an arbitrary convention. It is the leading rate of the fixed-level local-conditioning
statement recorded in **Bucket 27** (Fixed-Level Terwilliger / Lasserre-$k$ Hierarchy) of
`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`:

> "**Asymptotic Fixed-Level Kill:** Conditioning on $k-1=O(1)$ vertices deletes at most $(k-1)3^d$ of $7^d$ vertices. By vertex-transitivity, $\vartheta(\overline{N}(0)) \ge (1-(3/7)^d)\vartheta(C_7)^d$ (giving `9.985, 34.643, 118.065` at $d=2,3,4$), so for **every** fixed level $k$, $\vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d \ge 1 - O(k(3/7)^d) \to 1$, locking $\lim_{d\to\infty}\vartheta_k(C_7^{\boxtimes d})^{1/d} = \vartheta(C_7) = 3.317667$."

Derivation sketch:

1. In $C_7^{\boxtimes d}$ each closed neighbourhood $N[v]$ has size $3^d$ (in each coordinate: the same
   vertex or one of its two cycle neighbours), so $|N[v]|/|V| = 3^d/7^d = (3/7)^d$.
2. Conditioning on $k-1$ vertices deletes at most $(k-1)3^d$ of the $7^d$ vertices. The residual
   non-neighbour set has size at least $7^d-(k-1)3^d = 7^d(1-(k-1)(3/7)^d)$.
3. By vertex-transitivity, averaging an optimal symmetric theta/Lasserre primal over the residual
   graph gives $\vartheta(\text{residual}) \ge (1-O(k(3/7)^d))\,\vartheta(C_7)^d$; hence the fixed-level
   hierarchy ratio satisfies $\vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d \ge 1-O(k(3/7)^d)\to 1$.
   The unit ($k=1$) coefficient is exactly $b_d=(3/7)^d$.
4. The map's illustrative numbers `9.985, 34.643, 118.065` are
   $1+(1-(3/7)^d)\vartheta(C_7)^d$ at $d=2,3,4$ (verified numerically: $8.9852373053\ldots$,
   $33.6427449360\ldots$, $117.0650096777\ldots$ plus the $+1$ of the $1+\vartheta(\overline N(0))$
   localization form).

Sharper prior art in the repository: `research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/spectrum/gen8_proposal.md`,
**Theorem S29(c)** proves for a vertex-transitive graph on $N$ vertices of degree $d$
$$
\frac{1+\vartheta'(G[\overline N(0)])}{\vartheta'(G)} \ge 1-\frac{d+1}{N-d-1}+\frac{1}{\vartheta'(G)},
$$
and more generally conditioning on an independent set $S_k$ of size $k$ deletes at most $k(d+1)$
vertices. On $C_7^{\boxtimes n}$, $(d+1)/N=(3/7)^n$, recovering the same asymptotic rate
$1-O(k(3/7)^n)$. `research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild2/gen21_wild2_report.md`
also records $k+\vartheta'(C_7^{\boxtimes n}[C(S)])\ge (1-k(3/7)^n)\vartheta(C_7)^n$.

The same number `(3/7)^d` also occurs in **Bucket 12** as the vacuous $L^4$ Cauchy–Schwarz lower bound
$\sum_{\chi\ne0}|\hat x|^4\ge(3/7)^d<1$. That is a different mechanism; the Species-1 gate's
"local-conditioning decay" provenance is Bucket 27 as stated in `COMMON_BRIEF.md` §A.2.

**Why the gate uses the k=1 coefficient.** Beating $(3/7)^d$ at $d=5,6,7$ is a necessary numerical
filter against a margin that is just the unit local-conditioning decay. It is *not* a proof of a
global-in-$d$ statement (`COMMON_BRIEF.md` §A.2: "The numerical comparison is necessary, not
sufficient"). A margin $c(3/7)^d$ with any constant $c>1$ passes the formal gate, and a fixed-level
$k\ge2$ local bound can carry a larger coefficient. Pod 6 must still audit the margin's definition,
derivation, and global coupling over all $7^d$ coordinates.

## 2. Exact baselines `b_d = (3/7)^d`, d = 1..7

Computed with `fractions.Fraction(3,7) ** d`; decimal strings use `decimal.Decimal` with
`localcontext().prec = 60` from the exact numerator/denominator.

| d | exact rational | Decimal (prec = 60) |
|---:|---|---|
| 1 | 3/7 | 0.428571428571428571428571428571428571428571428571428571428571 |
| 2 | 9/49 | 0.183673469387755102040816326530612244897959183673469387755102 |
| 3 | 27/343 | 0.0787172011661807580174927113702623906705539358600583090379009 |
| 4 | 81/2401 | 0.0337359433569346105789254477301124531445231153685964181591004 |
| 5 | 243/16807 | 0.0144582614386862616766823347414767656333670494436841792110430 |
| 6 | 729/117649 | 0.00619639775943696929000671488920432812858587833300750537616129 |
| 7 | 2187/823543 | 0.00265559903975870112428859209537328348367966214271750230406913 |

No binary64 float equals `(3/7)^d` exactly for any $d=1..7$, because $7^d$ is not a power of two.
The correctly rounded float `float(Fraction(3,7)**d)` rounds **above** the rational at $d=2,3,4$ and
**below** it at $d=1,5,6,7$:

| d | nearest binary64 `float(b_d)` | shared-verifier baseline `(3.0/7.0)**d` | ulp gap | nearest vs exact | verifier < exact |
|---:|---|---|---:|---|---|
| 1 | 0.42857142857142855 | 0.42857142857142855 | 0 | below | True |
| 2 | 0.1836734693877551 | 0.18367346938775508 | -1 | above | True |
| 3 | 0.07871720116618076 | 0.07871720116618075 | -1 | above | True |
| 4 | 0.03373594335693461 | 0.033735943356934604 | -1 | above | True |
| 5 | 0.014458261438686261 | 0.014458261438686257 | -2 | below | True |
| 6 | 0.006196397759436969 | 0.0061963977594369675 | -2 | below | True |
| 7 | 0.002655599039758701 | 0.0026555990397587 | -2 | below | True |

(`ulp gap` = signed offset of the verifier float from the nearest binary64, in ulps of the nearest
float; `verifier < exact` compares `Fraction.from_float((3.0/7.0)**d)` with the exact rational.)

## 3. Key finding: the shared float gate is weaker than the exact strict inequality

`checks/verify_candidate.py` builds the baseline as `(3.0 / 7.0) ** d` in binary64 and tests
`value > baseline`. These shared-verifier baselines are **strictly below the exact rational
`(3/7)^d` at every d = 1..7** (rounding 3/7 first and then exponentiating loses a further ulp at
d = 5,6,7). Therefore the formal "strictly beat $(3/7)^d$" test is not exact: there are values
strictly below the mathematical baseline that the shared verifier accepts.

Smallest witnesses at the required dimensions (all confirmed by running the shared verifier as a
subprocess on synthetic Species-1 candidates):

| d | accepted value | hex | exact baseline | exact excess | verifier's reported excess |
|---:|---|---|---|---:|---:|
| 5 | 0.01445826143868626 (`nextafter(gate_b,+inf)`) | `0x1.d9c4b004a1653p-7` | 243/16807 = 0.01445826143868626167668233... | -2.4535e-18 | +1.7347e-18 |
| 6 | 0.006196397759436968 (`nextafter(gate_b,+inf)`) | `0x1.96164dbad37b5p-8` | 729/117649 = 0.00619639775943696929000671... | -9.2759e-19 | +8.6736e-19 |
| 7 | 0.0026555990397587005 (`nextafter(gate_b,+inf)`) | `0x1.5c131e0dd9d76p-9` | 2187/823543 = 0.00265559903975870112428859... | -6.4536e-19 | +4.3368e-19 |

A single complete candidate that passes the shared verifier while failing the exact gate at all
three required dimensions is the **nearest-binary64 baseline** table:

```
values = {"d4": 0.03373594335693461, "d5": 0.014458261438686261,
          "d6": 0.006196397759436969, "d7": 0.002655599039758701}
```

- Shared verifier: exit 0, `passed: true`, `failed_checks: []` (run `all_nearest_binary64_baselines`).
- Exact audit: `d4` passes (float rounds above exact), but `d5`, `d6`, `d7` are strictly **below**
  their exact baselines (excess `-7.1878e-19`, `-6.0233e-20`, `-2.1168e-19`) and fail.
  Flags: `LOCAL_DECAY_ONLY` (at d=5,6,7) and `scaled_local_decay` (ratios $c_d\approx1$ constant
  within 1%).

Equality boundaries:

- **Values equal to the shared verifier's own baseline floats** `(3.0/7.0)**d` at d=5,6,7 (also
  d=4): both the shared verifier and the exact audit reject the required dimensions (`excess=0` in
  the verifier; these floats are also below the exact rational). Agreement: fail.
- **Exact rational equality** `values = Fraction(3,7)**d` (audit-only input, not representable as
  binary64): exact strict comparison correctly fails at all d=4..7 (`ratio_decimal = "1"`,
  `excess_decimal = "0"`). Its binary64 image `float(b_d)` is the nearest-float candidate above and
  would pass the shared float gate at d=5,6,7.
- **d=4 equality / below-baseline:** the shared verifier passes (it only appends
  `advisory.d4_above_local_decay` with `passed: true`), and `audit_species1` passes the gate while
  reporting the advisory flag `SUB_BASELINE_AT_D4`; d=4 is explicitly not a required beat.
  Agreement on the formal gate outcome: pass.

## 4. `audit_species1(values)` semantics

`values` is a dict using the shared verifier's dimension-key aliases in its lookup order
(`d4`, `d=4`, `"4"`, `dimension_4`, `d_4`; likewise for 5,6,7). Values may be `float`, `int`, or
exact `Fraction` (the last is for audit-only boundary tests). For each `d = 4,5,6,7` the result
contains:

- `value`, `value_hex`, `value_exact_rational` (for Fraction inputs);
- `baseline`: `rational`, `decimal` (prec 60), `exact_float` (= correctly rounded binary64
  `float(Fraction(3,7)**d)`), `verifier_float` (= `(3.0/7.0)**d`), corresponding repr/hex fields,
  `verifier_float_below_exact`, `nearest_float_above_exact`, `nearest_float_below_exact`;
- `strict_pass`: **exact** `Fraction.from_float(value) > Fraction(3,7)**d` (Fraction inputs compared
  directly). For the nearest-float at d=2,3,4 this is `True` because the float genuinely rounds
  above the rational; for d=5,6,7 the nearest float is below and it is `False`.
- `verifier_float_pass` / `gate_pass_verifier_float_model`: mirror of the shared verifier's binary64
  predicate `value > (3.0/7.0)**d` (used for agreement checks; 25/25 matches).
- `ratio` (float, if finite) and `ratio_decimal` (60-digit string from the exact rational ratio
  `value / b_d`), `excess` (float, if finite) and `excess_decimal` (60-digit string from exact
  `value - b_d`). The Decimal strings preserve the sign and magnitude of sub-ulp boundary excesses
  where the float ratio rounds to `1.0`. For `sys.float_info.max` the ratio overflows binary64 and
  is reported as `ratio: null` with `ratio_decimal` still present.

Global fields: `flags`, `LOCAL_DECAY_ONLY`, `NONPOSITIVE`, `SUB_BASELINE_AT_D4`,
`scaled_local_decay`, `scaled_local_decay_fit`, `missing_dimensions`, `nonfinite_dimensions`,
`invalid_dimensions`, `all_required_present_finite`, `gate_pass_strict`,
`gate_pass_verifier_float_model`, `strict_vs_verifier_float_disagreement_dims`,
`required_strict_vs_verifier_float_disagreement_dims`.

Flags:

- `LOCAL_DECAY_ONLY` — exact `value <= b_d` at any required dimension d = 5,6,7.
- `NONPOSITIVE` — `value <= 0` at any d = 4..7 (negative, zero, and `-0.0` inputs);
  these cases also carry `LOCAL_DECAY_ONLY` at d=5,6,7.
- `SUB_BASELINE_AT_D4` — **advisory** `value <= b_4` at d=4; does not fail the formal gate.
- `scaled_local_decay` — the three positive ratios `c_d = value_d / b_d` at d = 5,6,7 are constant
  within 1% relative range: `(max c_d - min c_d) / mean c_d <= 0.01`, computed exactly with
  `Fraction`. This flags values that "beat" the baseline only by a positive multiple `c*(3/7)^d`;
  `c_d = 1` (equality) also triggers it.
- `MISSING_D*` — dimension key absent (e.g. `MISSING_D7`); `all_required_present_finite=False` and
  both gate models fail, matching the shared verifier's `output.values_finite_d4_d5_d6_d7` failure.
- `NONFINITE_D*` — `±Infinity`/`NaN` value; matches the shared verifier's finite-values failure.
- `INVALID_TYPE_D*` — non-numeric value (e.g. string/bool).

`gate_pass_strict` is `True` iff all of d=4..7 are present, finite, and d=5,6,7 all pass the exact
strict comparison. The d=4 value never fails the gate, only the advisory flag fires.

`scaled_local_decay_fit` reports `c_by_dim`, `c_decimal_by_dim`, `c_mean`, `c_min`, `c_max`,
`relative_range`, `relative_range_decimal`, `tolerance_relative = 0.01`, and the boolean criterion.

## 5. Selftests and shared-verifier black-box results

`script.py` asserts:

- exact rational identities `b_d = 3^d/7^d`, Decimal(prec=60) round-trip recomputation, no exact
  binary64 equality, verifier-float-below-exact at all d=1..7, and the expected ulp offsets
  `0,-1,-1,-1,-2,-2,-2` and nearest-float sides `below, above, above, above, below, below, below`;
- the full audit flag matrix for 25 JSON-representable probe cases plus the exact-rational
  (Fraction) equality case;
- 25 synthetic Species-1 candidates run through `checks/verify_candidate.py` as a **black-box
  subprocess** (never imported), with the evaluator, manifest and gate result written only in a
  temporary directory that is cleaned up.

Result: **255/255 selftest assertions pass**; shared verifier float-model agreement is **25/25**.

| Boundary class | Shared verifier | Exact audit `gate_pass_strict` | Agreement |
|---|---|---|---|
| equality with verifier baseline at d=5 only / d=6 only / d=7 only / all three | fail (`species1.beats_local_decay.d*`) | fail | agree (fail) |
| equality with verifier baseline at d=4 only (and d=4 below baseline) | **pass**, advisory check appended | pass, `SUB_BASELINE_AT_D4` advisory | agree (pass) |
| all verifier baselines (d=4..7 equality) | fail at d=5,6,7 | fail | agree (fail) |
| nearest binary64 baselines (d=4..7) | **pass** | fail at d=5,6,7 | **disagree (false accept)** |
| nextafter above verifier baseline (all d) | **pass** | fail at d=5,6,7 | **disagree (false accept)** |
| nextafter below verifier baseline (all d) | fail at d=5,6,7 | fail | agree (fail) |
| nextafter above nearest binary64 (all d) | pass | pass | agree (pass) |
| nextafter below nearest binary64 (all d) | **pass** | fail at d=5,6,7 | **disagree (false accept)** |
| single-dimension d=5 = nextafter above verifier baseline / nearest float | **pass** | fail at d=5 | **disagree (false accept)** |
| d=7 missing | fail `output.values_finite_d4_d5_d6_d7` | fail, `MISSING_D7` | agree (fail) |
| d=7 = +Infinity | fail `output.values_finite_d4_d5_d6_d7` | fail, `NONFINITE_D7` | agree (fail) |
| negative only at d=5 | fail d=5 beat check | fail, `NONPOSITIVE` + `LOCAL_DECAY_ONLY` | agree (fail) |
| all negative / all zero | fail d=5,6,7 beat checks | fail, `NONPOSITIVE` + `LOCAL_DECAY_ONLY` | agree (fail) |
| huge finite 1e300 / max binary64 | pass | pass (overflow-safe ratio reporting) | agree (pass) |
| scaled decay c=1.5, and near-constant ratios within 1% | **pass** | pass strict, but flagged `scaled_local_decay` | agree on formal gate; audit warns |
| varying ratios 1.2, 1.5, 2.0 (relative range ~51%) | pass | pass, no scaled flag | agree (pass) |
| positive safe pass (all 0.1) | pass | pass, no flags | agree (pass) |

Agreement summary from `output.json`: **20 strict agreements, 5 strict disagreements; all 5
disagreements are false accepts** by the shared verifier (`all_nearest_binary64_baselines`,
`all_nextafter_above_verifier_baseline`, `all_nextafter_below_nearest_binary64`,
`minimal_nearest_float_witness_d5_only`, `minimal_sub_baseline_witness_d5_only`). Every
disagreement is at d=5,6,7 (or d=5 alone); the differences are 1–3 ulps around the exact baseline.

## 6. What is killed / established, and what is not

Killed / established (exact arithmetic and black-box reproduction):

1. **The shared float gate is not an exact strict-inequality test at `(3/7)^d`.** At d=1..7 the
   verifier's binary64 baseline `(3.0/7.0)**d` is strictly below the exact rational `(3/7)^d`;
   at d=5,6,7 it is 2 ulps below the correctly rounded float. Values strictly below the exact
   baseline at d=5,6,7 pass `checks/verify_candidate.py`. This is a real false-accept window, not a
   hypothetical: the all-nearest-binary64 candidate passes with `passed: true`.
2. **Equality with the verifier's baseline floats at d=5,6,7 fails as required** (and also fails
   exactly); **d=4 equality is advisory only** and both tools pass it. Agreement is recorded on
   both boundary classes the assignment requested.
3. **The gate cannot distinguish a scaled local decay `c*(3/7)^d` from a genuine improvement.**
   `c=1.5` (and ratios 1.500/1.505/1.510, within the 1% tolerance) pass the shared verifier while
   `audit_species1` flags `scaled_local_decay`. The fit uses exact rational ratios.
4. **Missing d=7, non-finite values, negative values, zero values** are all rejected by the shared
   verifier with the expected check IDs and flagged by the audit; **huge finite values** (1e300 and
   max binary64) pass both, with ratio overflow handled safely.
5. **All five shared-verifier/ exact-audit disagreements are false accepts at ulp scale**; there
   is no case in the 25-case matrix where the verifier wrongly rejects a value the exact audit
   accepts.

Not claimed:

- No candidate and no $\Theta(C_7)$ bound is produced; `is_candidate: false`, `gate_passed: false`.
- Passing the Species-1 gate (exactly or by float) remains necessary, not sufficient. This script
  does not audit whether any candidate's margin is global in all $7^d$ coordinates; that remains
  Pod 6's adversarial audit of the candidate definition/derivation.
- The float-baseline defect is a defect of the numerical comparison only; it does not affect the
  mathematical obstruction map.

Closed-bucket check: closest Buckets **27** (fixed-level Terwilliger / Lasserre-$k$ local
conditioning decay, the provenance of the baseline) and **12** (same `(3/7)^d` as the vacuous $L^4$
low-order Cauchy–Schwarz bound). This is an exact-arithmetic gate/baseline audit; it proposes no
upper-bound engine and relies on none of the five auto-rejected closed families.
