# Addendum — C1 evaluated at the lowest-m Wave-6 point p* (2026-12-18)

**Scope.** New diagnostic after onboarding. It does not claim global optimality of p* and does not move the corridor.

## Result

At `n=3, s=3/5`, using the exact 87-state rational point p* published in `WAVE6/W6_B3.md` §2.1 (`m_* = 2218112/77998197 = 0.028437990688425785…`), exact rational arithmetic gives

- `E = 0.38886110693151615`
- `Vh = 0.16715342477206113`
- `Var_q(a) = 0.4467794713062849`
- `Var_q(r) = 0.32725023691107874`
- `Theta = 0.27638848516935355`
- `C1 = 0.3959177195645597 = 898666619600243979412743700309941 / 2269831773603414973980768808730624 > 0`.

Full float diagnostics: `C1 − C1(B) = 0.0114910974`, so p* (which has lower m than B) also has a larger C1.

## Why this is the immediate branch test

The Wave-6 local KKT point with `C1<0` has `m=0.02873621562958997`; p* has `m=0.028437990688425785`, so that point cannot be in `Argmin m_3(3/5)`. The current lowest-m feasible point p* itself has `C1>0` and `Theta>0`. Thus the cheap branch question is answered at this `(n,s)`: the known `C1<0` point is not on the global-minimizing branch, and the lowest-m record does not refute `C1_alln`. What remains is whether p* (or another lower point) is the true global minimizer; that is open.

## Reproduce

```
cd research/08_open_exploration/2026-12-18_founding_lab
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/c1_at_pstar.py
```

The script embeds the support/weights from W6_B3 and uses `fractions.Fraction` throughout; it asserts `pᵀWp = 2218112/77998197`, `C1>0`, and `Theta>0`. No numerical tolerance is used for the signs.
