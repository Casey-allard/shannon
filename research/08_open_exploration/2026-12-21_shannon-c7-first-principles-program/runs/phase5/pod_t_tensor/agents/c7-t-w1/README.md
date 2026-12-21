# c7-t-w1 — Phase 5: remaining-hard-candidate rank push + exact-rational Krawczyk64 audit of E77_17

Worker `c7-t-w1` (Pod T Phase 5, task-76, lead `c7-pod-t`). Writes only in
`runs/phase5/pod_t_tensor/agents/c7-t-w1/`.
Status: **exact-rational audit ACCEPT of w3's E77_17 Krawczyk64** (full 64 equations,
independently confirmed); bounded general non-symmetric rank push over the remaining hard
candidates (best max ranks below); our own E77_2 rank-64 numeric point found (moot for
sealing because w2 has an exact A=B block certificate; our own exact Krawczyk attempt on
it failed due to severe ill-conditioning of the chosen square subsystem). No new
`Q=3`/`Q~<theta`/`H<theta`; no corridor move.

Deliverables: `scripts/search_remaining.py`, `scripts/krawczyk_own.py`,
`scripts/audit_krawczyk_w3_p5.py`, `scripts/krawczyk_general.py`,
`scripts/audit_krawczyk_w3.py`; outputs below.

---

## 1. Exact-rational Fraction Krawczyk64 audit of E77_17 (ACCEPT)

Input: `runs/phase5/pod_t_tensor/agents/c7-t-w3/outputs/p5_krawczyk64_certificates.json`
entry `E77_17_rank(7,7,7)_sz32` (w4 phase-2 `escape77_milp.json` index 17; support 32
off-diagonal + 7 diagonals; persisted `xstar_maps_flat_float_84`, `free_vars` (64),
`fixed_vars` (20); w3 radius `1.0320104604636456e-08`, w3 float margin
`7.71392660858794e-09`).

Exact audit (`scripts/audit_krawczyk_w3_p5.py`, output
`outputs/audit_krawczyk_w3_E77_17.json`):
- centers `xc = Fraction(float(xstar))` (exact binary rationals); `max |G(xc)|∞ =
  8.104906601611015e-13`;
- exact full 64×84 maps-only Jacobian at `xc` has rank **64** modulo both `1000003` and
  `1000033` (all 64 equation rows covered, no symmetry reduction);
- 64×64 square subsystem on w3's free variables (20 fixed at exact rational centers);
- rational preconditioner `Y` = inverse of exact 64×64 Jacobian at `xc`, floats rounded
  with `limit_denominator(10^7)`, rank 64 mod both primes;
- **exact `fractions.Fraction` interval Krawczyk inclusion `K(X) ⊂ int(X)` on all 64
  equations** at radius `r = 1290013075579557/125000000000000000000000 ≈ 1.0320104604636456e-08`.
  Minimum exact margin `7.714887109662142e-09` (all rows), matching w3 within float
  rounding.
- **Verdict: ACCEPT.** Hence a real maps triple `(A,B,C)` exists with
  `(A⊗B⊗C)T = D4`; `Q_C(T) ≥ 4` and `H(T) ≥ 4 > θ(C7)=3.3176672073940954` for every
  admissible `(M1)-(M3)` `H`. This agrees with the Pod V exact-rational acceptance
  reported by the lead (Pod V margin ~2.1839e-7 with its own center/preconditioner
  choices).

---

## 2. Bounded general non-symmetric rank push (remaining hard candidates)

Setup (`scripts/search_remaining.py`): for each hard all-ones tensor `T = diag + O`,
search general maps `A,B,C ∈ R^{4×7}` (84 variables, no `A=B` or symmetry restriction)
for `(A⊗B⊗C)T = D4` by `scipy.optimize.least_squares` (`trf`, analytic Jacobian,
`max_nfev=200`, `ftol=xtol=gtol=1e-13`): 8 independent random starts (scale 1.0) plus 5
Gaussian perturbations of the best solution (scales 0.05, 0.15, 0.3, 0.5, 1.0) to explore
the solution variety (multi-start + perturbation/homotopy). Rank = float SVD rank of the
64×84 maps-only Jacobian (threshold `1e-7·σ_max`) at converged solutions
(`residual < 1e-9`). **Diagnostics only; not a mathematical certificate.**

Results (bounded run; stopped after the lead's final call during E77_24):

| candidate | group | our max numeric maps-only rank | best residual | prior Phase-4 (w3) max rank | improvement/notes |
|---|---|---:|---:|---:|---|
| E77_0 | 77 | **61** | 6.77e-15 | 56 | +5 |
| E77_2 | 77 | **64** (perturb 0.05) | 5.05e-14 | 60 | rank-64 numeric point found; w2 exact A=B block certificate covers Q≥4; our own Krawczyk attempt failed (ill-conditioned square subsystem, cond ~4.36e17); moot |
| E77_6 | 77 | 59 | 2.86e-15 | 58 | +1 |
| E77_7 | 77 | 60 | 6.87e-15 | 60 | same |
| E77_10 | 77 | 59 | 2.76e-15 | 56 | +3 |
| E77_11 | 77 | 60 | 5.66e-15 | 60 | same |
| E77_13 | 77 | 59 | 1.60e-14 | 59 | same |
| E77_16 | 77 | 59 | 1.05e-14 | 58 | +1 |
| E77_17 | 77 | 61 | 5.75e-15 | 61 | exact seal via w3 Krawczyk + our exact audit (above) |
| E77_24 | 77 | 58 (partial first converged run; not completed) | 1.05e-14 | 56 | bounded run stopped here |
| E77_28 | 77 | not reached in bounded run | — | 56 | prior |
| P3rec9 | P3 | not reached in bounded run | — | 56 | prior; w2/w5 exact block certificate reported by lead |
| F567 O34 | O34 | **59** (Phase-4 w1 general search, 22 starts) | ~1.4e-14 | 58 | w5 also 59; no rank-64 |
| coordblock_p3_23_ones | new hard | not reached in bounded run | — | — | w2 exact block certificate reported by lead |

Full per-run data: `outputs/search_remaining.json` and `.log` (records seeds/restarts,
residuals, numeric ranks, singular-value tails; `best_x` saved for rank-64 hits). The
bounded run was stopped after the lead's final call; unlisted pairs (E77_28, P3rec9, F567,
coordblock) retain Phase-4 numbers (see Phase-4 w1/w3 records).
The lead's remaining unsealed set after w2 exact certificates and E77_17 is
`E77_0,6,10,11,13,16,24,28, F567 O34`; none of these reached rank 64 in the bounded push
(our improvements are recorded above; no new full-rank point).

### 2.1 E77_2 own rank-64 point — audit attempt (honest)
`scripts/krawczyk_own.py E77_2` loaded our numeric rank-64 point from
`search_remaining.json`, refined it (`residual 9.58e-15`), found exact full Jacobian rank
64 mod both primes at the rational centers, selected a 64×64 square subsystem via modular
pivots, and attempted exact Fraction interval Krawczyk. **It failed**: the selected
square subsystem has `cond ≈ 4.36e17`; the rational preconditioner (limit denominator
`10^7`/`10^9`) gives no shrinking interval inclusion for radii `1e-10..1e-3`
(`outputs/krawczyk_own_E77_2.json`, verdict REJECT for this choice of subsystem). This is
not a refutation of `Q(E77_2)≥4`: E77_2 is already sealed by w2's exact `A=B` block
certificate (Pod-V audited per lead); a different square subsystem / higher-precision
center could also yield a Krawczyk pass but was not needed.

---

## 3. Status / limitations
- **New exact result this phase:** independent exact-rational Fraction-interval audit of
  E77_17 Krawczyk64 — **ACCEPT**, all 64 equations, min exact margin
  `7.714887109662142e-09` at radius `~1.032e-8`; `Q_C(E77_17)≥4`, all admissible
  `H≥4>θ`.
- **Numeric diagnostics:** general-map max numeric ranks table above; no full-rank point
  for the lead's remaining nine candidates in the bounded run; F567 O34 remains max 59
  (numeric-only).
- **Arithmetic-geometry / criteria:** unchanged from previous phases; no new evaluable
  spectral point in the window; all known additive functionals ≥3.5/≥4; only `Q~` on
  sparse special tensors remains conceptually open.
- **Calibration:** C5=√5, G27 rank 7<9, K2/edgeless, C7 corridor unchanged.

## 4. Files
- `scripts/audit_krawczyk_w3_p5.py`, `scripts/audit_krawczyk_w3.py`,
  `scripts/krawczyk_general.py`, `scripts/krawczyk_own.py`, `scripts/search_remaining.py`
- `outputs/audit_krawczyk_w3_E77_17.{json,log}`
- `outputs/search_remaining.{json,log}`
- `outputs/krawczyk_own_E77_2.{json,log}`
