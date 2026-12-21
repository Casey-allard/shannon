# Seat 10 — Alternative upper-bound certificates beyond theta, and the structure of a degree-4 dual certificate

Agent `lq-p4u-w10`, pod `pod4_upper`, seat 10, campaign tree `tree-cf3b9aaf4be9b9c1`.

## Bottom line

**No alternative route to `alpha*(C7⊠²) ≤ 10` was found.** The best upper bound
certified in this seat is still `alpha*(C7⊠²) ≤ floor(theta(C7)²) = 11`
(CLARABEL SDP `theta' = 11.006915829…`, exact closed form
`theta(C7)² = 11.006915699018…`). Everything that is not the genuine
degree-4 noncommutative moment SDP collapses numerically or is proved
insufficient:

| route | value / outcome | reaches 10? |
|:---|:---|:---|
| Lovász `theta`, Schrijver `theta'`, `theta+` on `C7⊠²` | `11.006915699…` → floor 11 | no |
| Delsarte / Fourier-orbit LP on `C7⊠²` | equals `theta` (`11.006915699…`) | no |
| degree-2 moment SDP (level 1) | threshold `theta² = 11.00692`; m=11 feasible | no |
| clique-trace constraints `d(Q)≥0` | `d(Q)=D/49=5/49>0` at m=11, slack | no |
| scalar/fractional clique (trace) LP | allows `m ≤ 49/4 = 12.25`; m=12 feasible, m=13 infeasible | no |
| strip `C7[K2]` theta | `3.317667207… > 3` | no |
| pairwise-trace strip expectation LP | `7/2 = 3.5 > 3` | no |

The **strip-defect reformulation is exact**: `S_a = D/7 = 7 − 2 Tr V_{P_a}`,
`D = 49 − 4m ≡ 1 (mod 4)`, so proving `Tr V_{P_a} ≤ 3` for every row-pair is
literally equivalent to `D ≥ 7` hence `D ≥ 9`, `m ≤ 10`. However every
theta-level or pairwise-trace relaxation on the strip gives a constant `> 3`
(strip theta `3.317667`, pairwise LP `3.5`). The standalone strip graph has
exact `alpha = 3` (verified by exhaustive enumeration: 56 maximum independent
sets) and `alpha*(strip) ≤ floor(theta(strip)) = 3`, but the trace-mass
inequality `Tr V_{P_a} ≤ 3` is not reached by these local relaxations.

A **degree-4 NPA dual certificate** must contain (details below): an invariant
PSD moment-matrix dual `X` on words of length ≤2 (size `242551`, **174277**
real invariant parameters at m=11), an invariant PSD site-localizer dual `Y`
on words of length ≤1 (size `540`, **1666** real invariant parameters in ten
blocks of orders `[21,10,6,3,12,6,12,6,24,12]`), free affine multipliers for
the row-sum/tracial/normalisation identities, and — in the minimal
clique-localizer lift — PSD duals for the squared clique localizers
`L_{A_i(Q)^2}, L_{B_i(Q)^2}, L_{H^2}` and the `2×2` cross block `K_i(Q)`.
The certificate is the SOS/Farkas identity

```
D − 9 = <X, M^(2)(x)> + <Y, L_{a0}(x)> + Σ_e ν_e (E_e x − b_e) + Σ_j μ_j g_j(x)
```

with `X,Y ⪰ 0`, `μ_j ≥ 0`; at m=11 the constant term is `D−9 = 5−9 = −4 < 0`
(contradiction), at m=10 it is `0`. The required PSD margin is exact
nonnegativity; numerically with block minimum eigenvalues `ε` and residuals
`δ` one needs `ε·T_block + δ·‖ν‖ < 4`. A raw `S_m×Aut`-invariant dual is **not**
low-dimensional (≥175 943 parameters before multipliers); a low-dimensional
analytic ansatz is plausible only in a strongly restricted subfamily of the
small (`≤24`) localizer blocks.

Status of all SDP results here: **numerical** (CLARABEL 0.11.1; no exact
rational PSD certificate is claimed).

## Files

- `alt_bounds.py` — the complete runnable computation (CPU only, ~13 s).
- `outputs/alt_bounds.json` — full numerical output with all residuals,
  eigenvalues, multipliers, certificate identities and counts.
- `README.md` (this file), `submission.json`.

Run:

```bash
cd .../upper/agents/lq-p4u-w10
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error alt_bounds.py
```

## A. theta / Schrijver theta' / Delsarte on `C7⊠²`

Graph `G = C7 ⊠ C7` on `Z7²`, 49 vertices, degree 8. Vertex-difference orbits
under `Aut(C7²)` (order 392): 10 orbits
`(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)` with sizes
`[1,4,4,4,4,8,8,4,8,4]`; edge orbits `(0,1),(1,1)`; closed-neighbourhood orbits
`(0,0),(0,1),(1,1)`. An invariant matrix is `X = Σ_k g_k E_k`.

Lovász theta SDP (maximise `⟨J,X⟩` s.t. `X⪰0`, `Tr X=1`, `X=0` on edges) is an
LP in the Fourier-orbit variables. HiGHS gives

```
theta(C7⊠²) = 11.006915699018135
theta(C7)²  = 11.006915699018139   (exact closed form (7cos(π/7)/(1+cos(π/7)))²)
difference  = -3.6e-15
```

CLARABEL SDP certificates (49×49, 10 orbit variables):

- **theta'** (`X≥0` entrywise added; equals theta by Bucket 10 and numerically):
  status `optimal`, primal `11.006915829155902`, dual `11.006915826864224`,
  duality gap `2.29e-9`, min eig(`X`) `-3.19e-10`, min eig of dual PSD `Y`
  `+2.73e-9`, max edge entry `1.58e-14`, trace residual `1.1e-16`,
  nonneg-multiplier min `+1.17e-7`, KKT residual `7.0e-7`.
- **plain theta**: CLARABEL `optimal_inaccurate` at `11.007172503…`
  (min eig `X` `-9.65e-7`); recorded only as a diagnostic. The exact value is
  the LP/closed form above.

`θ'=θ` also matched by the HiGHS LP (`margin_vs_theta = -1.8e-15`).

## B. Strip-defect reduction (lead's reformulation)

Let `P_a` be rows `a,a+1`, `Q_{a,b}` its seven 2×2 squares. With `Tr H=1`:

```
d(Q) = Tr(H − V_Q),          V_Q = Σ_i A_i(Q)
S_a  = Σ_b d(Q_{a,b}) = 7 − 2 Tr V_{P_a}
D    = Σ_a S_a = Σ_Q d(Q) = 49 − 4m,     D ≡ 1 (mod 4)
```

Exact verification for `m=0..12` (all checks True in the JSON): `D=49−4m`,
`S_a=D/7`, `Tr V_{P_a}=2m/7` after `Aut`-averaging, `D≡1 mod4`,
`S_a≥1 ⟺ m≤10`. At m=11: `D=5`, `S_a=5/7`, `Tr V_P=22/7`; at m=10:
`D=9`, `S_a=9/7`, `Tr V_P=20/7`. Hence `Tr V_{P_a}≤3` for every row-pair is
equivalent to `m≤10` (the `D≡1 mod 4` step turns `D≥7` into `D≥9`).

Strip graph `C7[K2]` (7 columns × 2 rows; same column and adjacent columns
complete bipartite): 14 vertices, 35 edges, degree 5.

- `alpha(C7[K2]) = 3` exactly (brute force over all 2¹⁴ subsets; 56 maximum
  independent sets; upper proof: at most one vertex per column, chosen columns
  independent in `C7`).
- CLARABEL `theta(strip)`: status `optimal`, `3.317667208017922`, dual
  `3.317667207457605`, gap `5.6e-10`, min eig `X` `-2.07e-11`, min eig dual
  `+4.64e-10`. `theta'(strip) = 3.31766721367…`. So `theta(strip)=theta(C7)`
  to solver precision, floor 3: `alpha*(strip) ≤ 3` by integrality — but the
  inequality `theta(strip) > 3` means a theta-level bound on the strip mass
  gives only `Tr V_P ≤ 3.3177` (hence `D ≥ 0.36 → D≥1`), **not** the needed
  `Tr V_P ≤ 3`.
- Pairwise-trace expectation relaxation: from `P_b P_{b+1}=0` and the old L0
  support-projection argument one gets `x_b+x_{b+1}≤1` for `x_b=Tr P_b`;
  HiGHS LP value `Σ_b x_b = 7/2 = 3.5` (`x_b=1/2`, dual weights `1/2`).
  Strictly `>3`; does not suffice.

Guardrails (as in w06): `tau(HX)=tau(X)` is invalid in general; only
`Tr H=1`, `τ(1)=1` are used. `Σ_i A_i(Q) ≤ H` is false for non-uniform `H`;
only the trace bound `Tr V_Q ≤ Tr H` is valid.

## C. Scalar / trace LP (fractional clique relaxation)

With uniform fractional code `p_i^u=1/49`: per-message sum 1, and each 2×2
clique mass `4m/49 ≤ 1` gives `m ≤ 49/4 = 12.25`. Explicit points: m=11
mass `44/49`, `d(Q)=5/49`, `D=5`; m=12 mass `48/49`, `d(Q)=1/49`, `D=1`;
m=13 infeasible (`52/49>1`). Full LP over all `p_i^u` confirms m=12 feasible
(HiGHS status 0), m=13 infeasible (status 2). Summing the 49 clique
inequalities gives `4m ≤ 49` since each `(i,u)` lies in exactly 4 squares.
So any trace-only proof is impossible: the scalar relaxation even admits
`m=12`, `D=1`.

## D. What a degree-4 NPA dual certificate must contain

### Word spaces and group invariants (m=11, exact integer arithmetic)

- sites: `mN = 539`; `W1 = span{1} ∪ {A_a}`, dim `540`.
- words of length 2: same-message `m·49² = 26411`, distinct-message
  non-confusable `m(m−1)·49·40 = 215600`, total `242011`;
  `W2` (moment-matrix basis) dim `1+539+242011 = 242551 = 1+49m+49m(40m+9)`.
- `S_m×Aut(C7²)`-invariant Hermitian matrices on `W2`: dim **174277**
  (Burnside; equal to the commutant dim and the number of orbits on
  `W2×W2`); orbits on the `W2` basis: 19.
- `S_{m−1}×D4`-invariant Hermitian matrices on `W1` (site-localizer blocks):
  dim **1666** = sum of squares of the ten block orders
  `[21,10,6,3,12,6,12,6,24,12]` (trivial S₁₀-sector `δ_{ρA1}+2c_ρ`:
  `21,6,12,12,24`; standard-sector `c_ρ`: `10,3,6,6,12`, with
  `c=(10,3,6,6,12)` on `A1,A2,B1,B2,E`); orbits on `W1` basis: 21.
- `S_{m−1}×D4`-invariant Hermitian matrices on `W2` (would be needed for a
  degree-5 localizer): dim **28 758 969**; orbits: 1448.
- primal moment slot orbits (degree 1..4, cross-checked from w02):
  `1, 17, 371, 33784`; total degree ≤4 `34174` slots. (My independent
  non-cyclic reduced-word Burnside counts are `1, 17, 1259, 150483`; the
  difference at degrees 3,4 is the tracial/cyclic quotient + real-orbit
  counting.)

### Dual variables / operator matrices

1. **Moment-matrix dual `X`**: Hermitian PSD on `W2`, `S_m×Aut`-invariant;
   **174277 real parameters** at m=11. Dual to
   `M^(2)(x) = [τ(w†v)]_{|w|,|v|≤2} ⪰ 0`, the only PSD block containing
   genuine degree-4 moments. Must be PSD; its coefficients cancel the
   degree-2,3,4 moment variables together with the affine multipliers.
2. **Site-localizer dual `Y`**: Hermitian PSD on `W1`, invariant under the
   stabilizer `S_{m−1}×D4` of a representative site; ten blocks of orders
   `[21,10,6,3,12,6,12,6,24,12]`, **1666 real parameters**. Dual to
   `L_{a0}[w,w']=τ(w† A_{a0} w') ⪰ 0` (one orbit covers all sites).
3. **Affine multipliers `ν`**: for `τ(1)=1`, the row-sum identities
   `Σ_u A_i^u = H` (they make all degree-≤4 moments with different message
   placement consistent), traciality/cyclic identifications; plus nonnegative
   multipliers `μ` for the scalar inequalities `p≥0`, `Np≤1`, `a_d,b_d≥0`,
   `a_d,b_d≤S`, `a_d≤S`.
4. **Minimal degree-4 clique-localizer lift** (w06; instead of the full `M^(2)`):
   PSD duals for each squared localizer on `W1`, invariant under
   `S_{m−1}×D4`:
   - `L_{A_i(Q)^2}`: ten blocks, 1666 real params;
   - `L_{B_i(Q)^2}`, `B=H−A_i(Q)`: ten blocks, 1666;
   - `L_{H^2}`: ten blocks, 1666;
   - `K_i(Q) = [[L_{H^2},L_{HA}],[L_{AH},L_{A^2}]]`: `2×2` block matrix of
     invariant blocks on `W1⊕W1`, at most `4×1666 = 6664` real params.
   Total if all four are used: `13 322` real params. Validity notes:
   `L_{R_Q}` is **not** valid (`R_Q` may be indefinite, even though
   `V_Q≤H` is false only for non-uniform `H`); `L_{R_Q^2}` is valid since
   `R_Q^2⪰0`; all squared clique localizers are compressions of the full
   `M^(2)` on `{A_i(Q)w}`, so they cannot beat the full degree-4 NPA SDP.

### Required PSD margin, identity, and Gap Lemma relation

The certificate is an exact SOS/Farkas identity (valid for all moment data
satisfying the affine identities):

```
D − 9 = 49 − 4m − 9
      = <X, M^(2)(x)> + <Y, L_{a0}(x)> + Σ_e ν_e (E_e x − b_e) + Σ_j μ_j g_j(x)
```

with `X,Y ⪰ 0`, `μ_j ≥ 0`, `E_e x = b_e` the row-sum/tracial/normalisation
identities. For any true protocol `x`, the RHS is `≥ 0`. At `m=11`,
`D = 49 − 44 = 5`, so LHS `= −4 < 0`: contradiction. At `m=10`, `D=9`,
LHS `=0`, and the classical Hales code attains it; complementary slackness
then forces `⟨X,M^(2)(x_Hales)⟩=0`, `⟨Y,L(x_Hales)⟩=0` (and `μ_j g_j=0`).

- **Margin**: exact arithmetic requires `X,Y⪰0` exactly, multipliers exact
  and all stationarity residuals zero. Floating point: with minimum block
  eigenvalues `ε` and residuals `δ`, a certified bound needs
  `ε·T_block + δ·‖ν‖ < 4` (the sign gap is exactly 4 in `D`). The raw
  CLARABEL tolerance `~1e-9` is numerically far inside this, but is not a
  proof; interval/rational reconstruction is required. This seat has not
  produced such a certificate (the full degree-4 SDP is seats 2/4).
- **Relation to Gap Lemma**: theta-level gives only `D≥5` (since
  `theta²=11.0069<12`). The task is to upgrade `D=5` at m=11 to `D≥9`:
  four extra units, equivalently `S_a=D/7` from `5/7` to `≥1`, i.e.
  `Tr V_{P_a} ≤ 3`. The only place the extra noncommutative info enters is
  the degree-4 moment matrix / squared clique localizers `L_{A_i(Q)^2}`,
  `L_{B_i(Q)^2}`, `L_{R_Q^2}` encoding `R_Q^2⪰0` (which survives indefinite
  `R_Q`). Degree-3 site localizers are sums over sites and carry no new
  clique coupling (old campaign).

### Low-dimensional analytic ansatz: verdict

An unrestricted `S_m×Aut`-invariant degree-4 dual is **not** low-dimensional:
`X` alone has **174 277** real parameters on a 242 551-dimensional space,
`Y` adds 1666 (before affine multipliers). Symmetry does reduce every
localizer block to ten small Hermitian blocks (max order 24, 1666 real
parameters per localizer type), and the minimal clique lift to four such
structured localizer forms (13 322 parameters). So an analytic ansatz is
plausible **only inside a strongly restricted subfamily** — e.g. each of the
ten blocks set to a scalar multiple of a few fixed matrices, or supported on
the low-rank face forced by complementary slackness at the m=10 Hales point.
A ten-scalar-per-localizer ansatz is a reasonable first trial; a full orbit
parametrisation is not realistically low-dimensional.

## E. Honest claim ledger

| claim | status |
|:---|:---|
| `alpha*(C7⊠²) ≤ 10` by any route tested here | **not proved** |
| `alpha*(C7⊠²) ≤ 11` via `theta'` | numerical CLARABEL `11.006915829…`; exact `theta` closed form `11.006915699…`; floor 11 |
| `theta' = theta` on `C7⊠²` | numerical (SDP + LP, diff `1.8e-15`) + Bucket 10 prior |
| strip identity `S_a=D/7`, `D=49−4m≡1 mod4` | exact algebra, verified `m=0..12` |
| `Tr V_{P_a}≤3 ⇒ alpha*≤10` | exact (with `D≡1 mod4`) |
| `theta(C7[K2])=3.317667207…>3`, `theta'` same | CLARABEL optimal; numerical |
| `alpha(C7[K2])=3` | exact exhaustive enumeration (56 max sets) |
| pairwise-trace strip LP value `7/2` | exact LP/dual (`x_b=1/2`) |
| scalar trace LP allows `m=12` / bound `12.25` | exact LP (HiGHS m=12 feasible, m=13 infeasible) |
| degree-4 dual variable dimensions `174277`, `1666`, blocks `[21,10,6,3,12,6,12,6,24,12]` | exact Burnside / representation count |
| any exact rational degree-4 certificate | **not produced here** |

`closed_bucket_check`: this seat re-derives and records closed theta/Delsarte/
trace-level obstructions (Buckets 3, 10, 25–27, 37) as calibration and does
not re-propose them; its only new structural content is the exact
degree-4 dual variable/orbit accounting, the strip-defect relaxation audit
(`theta(strip)=3.3177`, pairwise LP `3.5`), and proof that all non-degree-4
routes tested fail to reach 10.
