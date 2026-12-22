# Phase 33 / Pod S / worker `c7-s-w1` — exact Q(u1) field + rigorous rational intervals for n9 baseline moments

**Write scope:** only `runs/phase33/pod_s_spectral/w1_exact_field/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Implemented exact cubic-field arithmetic `Q[u]/(u^3−2u^2−u+1)` and rigorous `Fraction` interval arithmetic with certified `ln` (atanh Taylor + explicit rational tail) and `exp` (Taylor + explicit remainder). Verified u1 root isolation, enumerated D=39, expressed all C_i atoms and probabilities as exact field elements, and produced certified rational enclosures for `EC_i, μ_i, E[Y_i^2], E[Y_i^3], var_i, κ3_i`. Known baseline values verified (centers match to ~5e−13 except EC vs 10-digit rounded reference 7.4e−11). All denominators certified nonzero. No finite-only Θ claim.

## 1. u1 and interval infrastructure

- Minpoly `u^3−2u^2−u+1=0`; positive root u1=1/(2cos(π/7)) isolated in rational interval width **7.89e−33** (`u1_interval` exact bisection endpoints). Certificate: p(lo)>0, p(hi)<0, p′(x)=3x²−4x−1<0 on [lo,hi] (strict monotonic, unique root).
- `Iv` arithmetic over `fractions.Fraction` supports +,−,*,/, powers with rational endpoints; `ln_iv` uses `ln x=2 atanh z`, `z=(x−1)/(x+1)`, |z|<1, N=90 with certified tail `2 q^{2N+3}/((2N+3)(1−q²))`; `exp_iv` uses Taylor with explicit remainder upper bound. All denominator checks performed with interval positivity before division.
- Field `F` represents `a+b u+c u²` with Fraction coefficients reduced mod minpoly; inversion by exact 3×3 Gaussian solve; hashable exact equality.

## 2. D, exact atoms/EC, and enclosure results

D=K⊥∩{0,±1}^9 size **39**; row weights `u1^{wt(d)}`; exact Z field saved; Z interval positive. For each level i atoms `(x,prefix)` were grouped symbolically by integer weight counts; C=(Σ_s w_s²)/(Σ_s w_s)² and probability=(occ/m)·total/Z evaluated exactly in Q(u1). Support sizes `[1,2,3,3,1,3,1,1,1]`; exact C_field/prob_field strings for every atom are in `outputs/01_exact_moments.json` (and compact `summary.json`).

`EC_i` is an exact field element (sum prob*C); `μ_i`, raw `E[Y²],E[Y³]`, `var`, `κ3` are enclosed via rigorous interval ln of C atoms:

| i | exact EC interval center | μ center | var center | κ3 center | EC width | μ width | var width | κ3 width |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | .650216816902 | .430449407248 | 0 | 0 | 1.0e−23 | 1.6e−23 | 2.7e−23 | 5.2e−23 |
| 1 | .819798773254 | .201015804015 | .004798711299 | .000480695426 | 3.5e−28 | 1.1e−28 | 7.7e−29 | 7.1e−29 |
| 2 | .610892988374 | .510114940819 | .029922283090 | −.012927569734 | 1.0e−28 | 7.7e−29 | 1.3e−28 | 2.9e−28 |
| 3 | .818746807189 | .200706920045 | .001457489052 | .000012313453 | 4.6e−28 | 1.1e−28 | 6.7e−29 | 5.9e−29 |
| 4 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 5 | .735823056298 | .313551501677 | .012613253965 | −.002744899079 | 4.9e−28 | 2.5e−28 | 2.6e−28 | 3.7e−28 |
| 6–8 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

Intervals in JSON were outward-rounded to 35 decimal places; exact rational computation used full Fractions. Sum intervals: `Σμ` center 1.6558385738039123; `R_J` center −.0208225700997335; `R2` center .006290758767103; widths ~1e−27 (sums output in JSON).

**Known validation:** all known truncated values contained/matched within tolerance (EC 10-digit reference diff 7.37e−11; μ/var/κ3 centers differ ≤5.28e−13 from known 12-digit values); zero/nonzero structural values exact (`i4,6–8` zero width). All atom C intervals strictly positive and probabilities nonnegative; probs field-sum exactly 1; Z interval positive; denominators nonzero certified.

## 3. Scope / limits

- Support-class masses are the exact atom probabilities saved; separate barG conditional-moment tables not computed (optional "if feasible").
- Intervals are rigorous outward enclosures for the stated u1 interval; mixed numeric/log evaluation is enclosed via certified series only; no rational reconstruction of logs.
- No finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_exact_moments.py` — interval/ln/exp classes, F field, root isolation, symbolic atom aggregation, intervals (~116 s).
- `outputs/01_exact_moments.json` (full exact fields + intervals + atoms), `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
