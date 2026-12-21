# Phase 6 submission — `c7-s-w1`: rigorous rational/interval certificate for `rho_2(Q_H)<4.0987803`

**Scope:** Phase 6, Pod S, task-80. Write scope only this directory. Q_H is the
49-vertex normal Cayley graph on Z7^2 of Phases 2–5; `rho_2` is the level-2
Lasserre / degree-4 SOS independence bound (Phase-1 definition).

**Theorem (computer-assisted exact rational/interval).**
```
rho_2(Q_H) <= U := 6750619937254401339278936914885698946979039
                 / 1661534994731144841129758825350430720000000
             = 4.062881587604917...  <  4.0987803.
```
**Corollary.** Since `alpha(Q_H^2)>=21` (explicit 21-set, independently verified
in Phase 5 with 0 conflicts), any H3 constant `C` satisfies
```
C >= 21/U^2 = 57974669313040735814451949243127013800589315366231247063365203479914086400000000000000
             / 45570869537256617474936505525012259545677920679611752711857670147371070537744305363521
      = 1.272187033114287... > 5/4.
```
In particular **H3 with `C<=5/4` is FALSE**:
`21 <= rho_2(Q_H^2) <= (5/4) rho_2(Q_H)^2 <= (5/4) U^2 = 20.6337584936238... < 21`.

H3 with some larger finite `C` remains open. This is a finite-level/Q-bound; no
`Theta(C7)` claim.

---

## 1. Dual formulation and weak-duality bound

Phase 4 reduced `rho_2(Q_H)` (49 vertices, basis 589 = 13+48*12) by translation
invariance and Fourier transform on Z7^2 to the SDP
```
max c.x   s.t.  F_b(x) := Rc_b + sum_v x_v C_{b,v} >= 0, b=1..25,
x in R^55 (translation-orbit moments mu_U for independent |U|=1..4),
c_v = 49 for the singleton orbit, 0 otherwise.
```
The 25 real symmetric blocks are one 13x13 (trivial character, with the fixed
empty orbit and rational entries) and twenty-four 24x24 blocks (conjugate pairs
of nonzero characters, entries in the real cyclotomic trig span
`{1,cos1,cos2,cos3,sin1,sin2,sin3}`).

Dual:
```
min D(Z) := sum_b tr(Z_b Rc_b)
s.t. Z_b >= 0,   S_v + c_v = 0 for all v,   S_v := sum_b tr(Z_b C_{b,v}).
```
For any rational symmetric `Z_b>=0`, define residuals `r_v := c_v + S_v`.
For any primal feasible `x` (so `F_b(x)>=0`):
```
c.x = D(Z) - sum_b tr(Z_b F_b(x)) + sum_v x_v r_v
    <= D(Z) + sum_v |x_v| |r_v|.
```
For every feasible moment, `|mu_U|<=1` for all independent `|U|<=4`:
- singleton: `M_{v,v}=mu_v`, `M_{empty,v}=mu_v`, `M_{empty,empty}=1` ⇒
  `0<=mu_v<=1`;
- pair: `M_{uv,uv}=mu_{uv}`, `M_{empty,uv}=mu_{uv}`, PSD Cauchy–Schwarz ⇒
  `0<=mu_{uv}<=1`;
- triple/quad: `M_{S,T}=mu_U` with `S,T` basis elements of size<=2, diagonals
  `mu_S,mu_T in [0,1]` ⇒ `|mu_U|<=1`.
The same bounds hold for the 55 translation-orbit variables. Therefore, if
intervals enclose `D(Z) in [D_lo,D_hi]` and `r_v in [r_lo,r_hi]`, then
```
rho_2(Q_H) <= D_hi + sum_v max(|r_lo|,|r_hi|) =: U.
```

## 2. Exact rational certificate construction

### 2.1 Rational dual blocks and exact LDL^T PSD

`scripts/01_extract_dual.py` reruns the Phase-4 Fourier-block SDP with CLARABEL
(`primal=3.99999998948`, `optimal_inaccurate`, 14.7 s) and saves the numerical
dual blocks (`outputs/dual_blocks.json`) **only as a starting point**.

`scripts/02_certify.py`:
- symmetrizes each numerical `Z_b` and rounds to an integer matrix `Zint_b`
  with common denominator `D=100000`: `Zint_b[i,j]=round((Z_ij+Z_ji)/2*D)`;
- adds `eps_num=10` to each diagonal entry, i.e. `eps=10/D=1e-4`; the rational
  dual matrix is `Z_b = Zint_b / D`;
- proves exact positive definiteness over Q by rational `LDL^T` (Fraction
  arithmetic): all 25 blocks have all pivots `>0`; the smallest pivot
  (floating value of the exact Fraction, in the scaled integer matrix) is
  `10.162315...`. The exact pivot fractions and all `Zint_b` matrices are stored
  in `outputs/certificate.json`.

The positive diagonal shift is needed because raw CLARABEL dual blocks have
minimum eigenvalues around `-7e-7` (solver tolerance); after rational rounding
and shift every block is strictly PD over Q, and the bound remains well below
the target.

### 2.2 Exact rational trig enclosures

To avoid any floating point in the proof path:
- `c_k=cos(2πk/7)`, k=1,2,3, are the three real roots of
  `p(x)=8x^3+4x^2-4x-1`. Starting from sign-changing rational brackets
  `c1 in [0.62,0.63]`, `c2 in [-0.23,-0.22]`, `c3 in [-0.91,-0.90]`, we perform
  120 rational bisection steps; the resulting exact Fraction intervals have
  width `7.52e-39`.
- `sin(2πk/7)=sqrt(1-c_k^2)>0` for k=1,2,3. From the exact `c_k` intervals we
  get intervals for `1-c_k^2`, and rational bisection returns Fractions `L^k,U^k`
  with `L^2 <= a_lo <= a_hi <= U^2` (120 steps each).
- All six rational interval endpoints are stored in `certificate.json` under
  `trig_enclosures`; basis order is
  `[1, cos1, cos2, cos3, sin1, sin2, sin3]`.
- `scripts/03_verify_certificate.py` re-checks the polynomial sign change at each
  cos bracket and the squared sine bounds.

### 2.3 Symbolic Fourier weights and interval evaluation

Using the same `Z7^2`-translation orbit structure as Phase 4 (55
independent-set orbits: 1 singleton, 11 pairs, 28 triples, 15 quadruples;
basis 13+48*12=589), `02_certify.py` rebuilds the block entries as **integer**
linear combinations of the 7 trig basis elements:
- trivial 13x13 block: all entries rational constants (including the normalized
  empty orbit: `Rc_00=1`, `Rc_0,k=7 mu_k`); `D_lo=D_hi=40001/10000=4.0001`.
- each pair character `a=(a0,a1)` and term `t=(t0,t1)`: angle
  `m=(a0*t0+a1*t1) mod 7`; `m` maps to one of the cos basis elements and
  `±sin_k`; the realification `[[U,-V],[V,U]]` contributes
  `Zc = Z[j,k]+Z[j+d,k+d]` to cosine weights and
  `Zs = Z[j+d,k]-Z[j,k+d]` to sine weights.
- The resulting stored integer weight arrays `Wc` (7 integers) and `Wv`
  (55x7 integers) are scaled by `D`: actual rational coefficients are `W/D`.
  The exact residual intervals `r_v` and `D(Z)` are computed by Fraction interval
  arithmetic from the trig enclosures.

`02_certify.py` obtains the exact rational numbers
```
D(Z) = 40001/10000 = 4.0001
sum_v max(|r_lo|,|r_hi|) = 0.062781587604917...  (exact fraction in certificate)
U = D(Z) + sum_v max(|r_lo|,|r_hi|)
  = 6750619937254401339278936914885698946979039 /
    1661534994731144841129758825350430720000000
  = 4.062881587604917...
```
(some residual intervals are slightly negative or positive, around ±0.005; the
absolute-endpoint bounds are summed; interval widths from trig are ~1e-40 and
negligible).

### 2.4 Exact verification

`scripts/03_verify_certificate.py` reads `outputs/certificate.json` and:
1. re-verifies symmetry and exact rational `LDL^T` positive definiteness of all
   25 stored `Zint_b` blocks directly from scratch;
2. re-verifies the root/sine interval enclosures in exact Fraction arithmetic;
3. recomputes `D_hi`, all residual intervals, and `U` from the stored weights and
   intervals, checks they equal the stored values;
4. checks exactly `U < 40987803/10000000` and `(5/4)U^2 < 21` and
   `21/U^2 > 5/4`.

`outputs/03_verify_certificate.json`: `ALL_PASS: true`; recomputed
`recomputed_U_hi` equals stored `U_hi`; `five_fourths_U_squared_lt_21: true`;
`C_lower_gt_5_over_4: true`.

## 3. Exact contradiction for H3 with C<=5/4

From Phase 5 / `outputs/02_verify_q2_c_lower.json` (independent
`02_verify_q2_and_c_lower.py`): the recorded 21-point set in `Q_H^2` has **0
conflicts**, so `alpha(Q_H^2)>=21`, hence `rho_2(Q_H^2)>=21`.

If H3 held with constant `C=5/4`:
```
rho_2(Q_H^2) <= (5/4) rho_2(Q_H)^2 <= (5/4) U^2
             = 20.6337584936238... < 21,
```
contradiction. The same holds for every `C<=5/4`. Therefore:

**Corollary (rigorous).**
```
H3 with C <= 5/4 is FALSE.
Any H3 constant C satisfies  C >= 21/U^2 = 1.272187033114287... > 5/4.
```
(The sharper `C>=21/16=1.3125` follows if one takes `rho_2(Q_H)=4`; the
numerical Phase-5 value `1.3082` used the numerical `rho_2(Q)<=4.0065661`.
The rigorous bound here uses only the exact certificate `U`.)

H3 with some larger finite `C` remains open. This refutes only the small-C
conditional route; it is not a `Theta(C7)` bound.

## 4. Calibration / sanity checks

- `rho_2(C5)=2`, `theta(C5)=sqrt5`, `alpha(C5)=2`; `rho_2(C5^2)=5` gives exact
  ratio `5/4=1.25>1`.
- `G27`: `alpha=6`, `rho_2=6`, `theta=9`, fractional-Haemers upper `7`.
- Phase-4 `rho_2(Q_H)` numerical values: CLARABEL `3.9999999895`, SCS
  `4.0000001627`; dual residual bound `4.00657`. The present exact certificate
  upper bound `4.0628816` is weaker than the numerical `4.00657` but still
  `<4.0987803` and fully rigorous; the lower bound `rho_2(Q_H)>=4` remains
  exact from `alpha(Q_H)=4`.

## 5. Files / reproduce

- `scripts/01_extract_dual.py` — CLARABEL dual block extraction.
- `scripts/02_certify.py` — rational rounding, exact LDL, trig intervals,
  symbolic weights, rigorous U and exact corollary.
- `scripts/03_verify_certificate.py` — independent exact verifier.
- `scripts/04_make_summary.py` — summary.
- `outputs/dual_blocks.json`, `certificate.json`, `02_corollary.json`,
  `03_verify_certificate.json`, `summary.json`.

Reproduce from `scripts/`:
```bash
for s in 01_extract_dual.py 02_certify.py 03_verify_certificate.py 04_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

No files outside the write scope were modified; no git, no installs, no
compiled artifacts, no `__pycache__`. No finite-only C7 claim.
