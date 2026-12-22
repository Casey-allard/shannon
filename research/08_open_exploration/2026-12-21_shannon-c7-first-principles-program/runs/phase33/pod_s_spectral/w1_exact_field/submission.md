# Phase 33 submission — `c7-s-w1`: exact Q(u1) field + rational interval moments

**Scope:** Phase 33, Pod S, task-168. Write scope only this directory.
**Verdict:** exact cubic field/interval infrastructure implemented; u1 certified root interval width7.9e−33; D39; exact field-element atoms/probs/C_i and EC_i; rigorous rational enclosures for EC,μ,E[Y²],E[Y³],var,κ3 saved; known baseline validated; denominators nonzero certified. No finite-only Θ claim.

## 1. Infrastructure

- u1 root of `u^3−2u^2−u+1`, isolated with exact bisection width **7.89e−33**; certificate p(lo)>0>p(hi), p′<0 throughout (unique decreasing root). u1=1/(2cosπ/7) matches.
- `Iv` Fraction interval arithmetic; `ln_iv` atanh series N=90 with explicit tail `2q^{2N+3}/((2N+3)(1−q²))`; `exp_iv` Taylor with explicit remainder; field F=Q[u]/(minpoly) with exact Gaussian inversion.
- D=39; Z exact field, Z interval positive; C atom structures by integer weight counts; probabilities field-sum exactly1; all C intervals positive.

## 2. Exact atoms and intervals

Support sizes `[1,2,3,3,1,3,1,1,1]`; all C_field/prob_field exact expressions in `01_exact_moments.json`. EC_i exact field elements; intervals:

| i | EC center | μ center | var center | κ3 center | widths EC/μ/var/κ3 |
| ---: | ---: | ---: | ---: | ---: | :--- |
| 0 | .650216816902 | .430449407248 | 0 | 0 | 1.0e−23/1.6e−23/2.7e−23/5.2e−23 |
| 1 | .819798773254 | .201015804015 | .004798711299 | .000480695426 | 3.5e−28/1.1e−28/7.7e−29/7.1e−29 |
| 2 | .610892988374 | .510114940819 | .029922283090 | −.012927569734 | 1.0e−28/7.7e−29/1.3e−28/2.9e−28 |
| 3 | .818746807189 | .200706920045 | .001457489052 | .000012313453 | 4.6e−28/1.1e−28/6.7e−29/5.9e−29 |
| 4 | 1 | 0 | 0 | 0 | exact 0 |
| 5 | .735823056298 | .313551501677 | .012613253965 | −.002744899079 | 4.9e−28/2.5e−28/2.6e−28/3.7e−28 |
| 6–8 | 1 | 0 | 0 | 0 | exact 0 |

Known validation: EC vs 10-digit reference max diff7.37e−11; μ/var/κ3 centers ≤5.28e−13 vs known. Sum Σμ=1.6558385738039123; RJ=−.0208225700997335; R2=.006290758767103. Outward-rounded rational endpoints (35 decimals) in JSON; full Fractions used internally. barG support-class conditional tables not computed (optional).

## 3. Files

`scripts/01_exact_moments.py` (~116 s); outputs `01_exact_moments.json` (20K), `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
