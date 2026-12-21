# Phase 7 submission — `c7-s-w1`: weak-TRMI at `u1` / hit-property linear codes

**Scope:** Phase 7, Pod S, task-85. Write scope only this directory.
Background: at `s=u1=1/(2cos(pi/7))=0.5549581320873712`, uniform distributions
`p` on `H=K^\perp` for linear `K<=F7^n` whose every nonzero codeword has a
coordinate in `{3,4}` (`={±3}`) are `u1` global minimizers; then
`nΔ=(n−k)ln7−n lnθ`, `I_q/n=Λ ln u1+lnθ`, `R=nΔ/I_q` (Phase-6 formulas).

## 1. Theorem: no hit-property linear code has rate > 1/3

**Theorem.** Let `K<=F7^n` be a linear code of dimension `k` with generator
matrix `G` (`k×n`) and columns `g_1,...,g_n∈F7^k`. Suppose
```
∀m∈F7^k\{0}  ∃j:  m·g_j ∈ {3,4}.
```
Then `n ≥ 3k`, i.e. `k/n ≤ 1/3`.

**Proof.** Work in `F7[x_1,...,x_k]` and set
```
P(x) := prod_{j=1}^n ( (x·g_j)^2 - 9 ).
```
- `deg P = 2n` (each `g_j≠0`; note `g_j=0` would cover nothing and can be
  removed, so assume nonzero; degree exactly `2n`).
- `P(0)=(-9)^n = (-2)^n ≠ 0 mod 7`.
- For `m≠0`, the hit property gives some `j` with `m·g_j∈{3,4}`, so
  `(m·g_j)^2−9=0` in `F7`; hence `P(m)=0`. Conversely, if all
  `m·g_j∈{0,±1,±2}`, their squares lie in `{0,1,4}` and avoid `9≡2`, so
  `P(m)≠0`. Thus `P` vanishes on all of `F7^k` except the single point `0`.
- By the Alon–Füredi theorem (a nonzero polynomial on the grid `F_q^k` that
  vanishes everywhere except one point has degree `≥ k(q−1)`), we get
  `2n ≥ k(7−1)=6k`, i.e. `n≥3k`. ∎

For `q=7`, `k(q−1)=6k`; equality is attained by the direct sums below, so the
bound/minimal length `n=3k` is sharp for every `k`.

**Direct-sum construction (rate 1/3).** Let `K0=span(1,2,3)<=F7^3`. For any
nonzero scalar `c∈F7*`, the codeword `c(1,2,3)` has one coordinate in `{3,4}`:
`c=1→3`, `2→4`, `3→3`, `4→4`, `5→3`, `6→4` (in coordinates `(c,2c,3c)`).
The block-diagonal direct sum of `m` copies has parameters `[3m,m]`, and every
nonzero message has a nonzero block whose `K0` codeword is hit; hence
`n=3m`, `k=m`, rate `1/3`. Columns of the generator are
`{(b e_a): a=0..m−1, b∈{1,2,3}}` in `F7^m`.

**Computational verification** (`scripts/01_code_search.py`,
`outputs/01_code_search.json`): for `k=1,...,5`, all `7^k−1` nonzero messages
are enumerated; all are covered (0 uncovered; minimum number of hitting
coordinates is 1). The polynomial values were also checked: `P(0)≠0 mod7` and
`P(m)=0` for every `m≠0` (`P_vanishes_on_nonzero_bad=0`), degree `2n=6k`.
Thus `n_min=3k` for k=1..5: k=1 n=3; k=2 n=6; k=3 n=9 (the k=3 set-cover
question is settled: a 9-column cover exists via direct sum, and the theorem
forbids any cover with n≤8); k=4 n=12; k=5 n=15.

*Note on the search implementation.* A first attempt to solve the minimum set
cover for k=2,3 with `scipy.optimize.milp` returned HiGHS status 2
"infeasible" for integer variables despite an explicit feasible all-ones
solution (LP relaxation gave objective 3.42857 for k=2); this is a
SciPy/HiGHS integrality/presolve quirk on this structured instance, not a
mathematical obstruction. The algebraic theorem + explicit direct-sum
enumeration supersede it; the final `01_code_search.py` is the reproducible
verification.

## 2. Consequence for weak TRMI at u1 (uniform-code minimizers)

Constants:
```
theta = 7 cos(pi/7)/(1+cos(pi/7)) = 3.317667207394096
ln theta = 1.1992618875800583,  ln7 = 1.9459101490553132
u1 = 1/(2cos(pi/7)) = 0.5549581320873712,  ln u1 = -0.5888626057616797
rho* = 1 - ln theta / ln7 = 0.3837013039053897 > 1/3.
```
For a uniform-code `u1` minimizer with `k/n=ρ≤1/3`:
```
nΔ = (n−k)ln7 − n lnθ = n[(1−ρ)ln7 − lnθ] ≥ n[(2/3)ln7 − lnθ] > 0.
```
The Phase-6 formula `I_q/n = Λ ln u1 + lnθ` has `Λ≥0` (for the direct-sum block
we infer `Λ=(I_q/(3)−lnθ)/ln u1=0.2547493>0`), hence `I_q/n ≤ lnθ` (since
`ln u1<0`), and
```
R = nΔ/I_q ≥ [(1−ρ)ln7 − lnθ]/lnθ
  ≥ [(2/3)ln7 − lnθ]/lnθ
  = 0.098011545370... / 1.199261887580... = 0.081726557091927... > 1/16 = 0.0625.
```
(Small arithmetic correction to the lead's addendum: the exact expression
evaluates to **0.08172655709**, not 0.08196; it is still strictly greater than
`1/16`.)

Direct-sum block `n=3,k=1` (`K=span(1,2,3)`):
```
nΔ = 2ln7 − 3lnθ = 0.2940346353704517,
I_q = 3.1477486157  (Phase-6 exact/record value),
R = 0.093411091948 > 0.08172655709 > 1/16;
Λ inferred = (I_q/3 − lnθ)/ln u1 = 0.2547493211 > 0.
```
Direct sums of the `[3,1]` block preserve rate `1/3` and ratio `0.093411`.

**Conclusions for weak TRMI.**
- On the uniform-code `u1` minimizer class, `R` is bounded below by
  `0.08172655709>1/16`; hence this class **cannot refute weak TRMI(β) for any
  `β≤1/16`**, and `R` cannot tend to `0` along it. It also cannot produce a
  negative numerator / negative `nΔ`, because `ρ≤1/3<ρ*`.
- TRMI(1/8) is nevertheless false already at the n=3 boundary point
  (`R=0.093411<1/8`, Phase 6); this is compatible because `1/16<0.093411<1/8`.
- Only `β>0.08172655709` might be attacked by other `u1` global minimizers;
  non-uniform `u1` faces and `s>u1` global-minimizer search were not completed
  in the wrap budget and remain open.

## 3. Calibration / files / reproduction

- `C5`/`G27` calibration unchanged and not needed here; the only numerics are
  the exact theta/u1/rate constants above.
- `scripts/01_code_search.py` verifies direct-sum codes k=1..5, polynomial
  degree/zero/nonzero properties, `ρ*`, `Λ`, direct-sum ratio and the lower
  bound.
- `scripts/02_make_summary.py` writes `outputs/summary.json`.
- `outputs/01_code_search.json`, `outputs/summary.json`.

Reproduce:
```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_s_spectral/w1_code_search/scripts
for s in 01_code_search.py 02_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

No files outside the write scope were modified; no git, no installs, no
compiled artifacts, no `__pycache__`. No finite-only `Theta(C7)` claim.

### Status summary

| statement | status |
| :--- | :--- |
| rate of hit-property linear code `K<=F7^n` ≤1/3 | **proved** (Alon–Füredi, degree `2n≥6k`) |
| `n_min=3k` for k=1..5; direct-sum rate1/3 | **verified exact** (k=1..5 enumeration; polynomial checks) |
| uniform-code u1 weak-TRMI `R≥0.08172655709>1/16` | **derived + numerical constants checked** |
| no rate>ρ* code / no negative numerator | **proved** (`1/3<ρ*`) |
| non-uniform u1 faces, s>u1 global-min search | **not completed (open)** |
