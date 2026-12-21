# c7-t-w1 — Phase 4: exact-rational Krawczyk64 audits (E77_9, E77_20) and general-map search for O34 F567

Worker `c7-t-w1` (Pod T Phase 4, task-69, lead `c7-pod-t`). All writes confined to
`runs/phase4/pod_t_tensor/agents/c7-t-w1/`.
Status: **two independent exact-rational Krawczyk64 audits ACCEPT** (w3's E77_9 and E77_20
general full-rank real solutions); no rank-64 general solution found for O34_allones F567
(max numeric maps-only rank 59); no new `Q=3`/`Q~<theta`/`H<theta` object. No corridor move.

Files:
- `scripts/audit_krawczyk_w3.py` → `outputs/audit_krawczyk_w3_E77_9.{json,log}`,
  `outputs/audit_krawczyk_w3_E77_20.{json,log}`: exact Fraction interval audit.
- `scripts/search_general_o34.py` (+ `search_general_o34_f567.py`): general 84-variable
  non-symmetric numeric searches for O34_allones; `outputs/numeric_summary.json`,
  `outputs/numeric_general_o34.log`, `outputs/f567quick.log`,
  `outputs/f567_general_second_batch.json`, `outputs/f567_second_batch.log`.
- `scripts/krawczyk_general.py`: generic exact-rational Krawczyk64 implementation
  (full 64×64 square subsystem, 20 fixed variables).

All computations use pinned Python
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

---

## 1. Exact-rational audit of w3's general Krawczyk64 certificates

### 1.1 Method (audit)
For candidate `E77_k` (w4 `escape77_milp.json` support index `k`, all-ones on its support
plus all 7 diagonals; sound 77-support fitting tensor over Q):

1. Reproduce w3's numeric real solution `x*` deterministically: `w3p4_lib.find_D4_numeric`
   with `seed=31+17·attempt`, `restarts=8`, `max_nfev=300`, attempts 0,1,2; first point
   with residual `<1e-11` and numeric maps-only rank 64 is accepted (same loop as
   `c7-t-w3/scripts/p4_krawczyk_general.py`).
2. Use the exact rational centers `xc = Fraction(float(v))` (exact binary rationals).
   Compute the full 64×84 maps-only Jacobian at `xc` over `Q`; rank modulo `1000003`
   and `1000033` is 64/64 for both candidates (so the full row space is covered: all 64
   entries of the `4×4×4` target, not a symmetry-reduced 40-row subsystem).
3. Use w3's free/fixed partition (64 free variables, 20 fixed at their exact rational
   centers `xc`) to form the square 64×64 subsystem `G(y)=0` with variables the 64 free
   map entries. Build a rational preconditioner `Y` from the inverse of the exact
   64×64 Jacobian at `xc` (floats rounded via `Fraction.limit_denominator(10^7)`; checked
   nonsingular by exact modular rank 64 modulo both primes).
4. Run the Krawczyk operator with **exact `fractions.Fraction` interval arithmetic**
   (all products/sums/intervals exact; no float interval arithmetic):
   `K(X) = y_c − Y·G(y_c) + (I − Y·J(X))(X − y_c)` for the box
   `X = y_c + [−r,r]^64`, with `J(X)` an exact interval enclosure of the Jacobian over
   the box and fixed variables kept at exact rational constants. If `K(X) ⊂ int(X)`
   componentwise, the Krawczyk/interval Newton theorem gives existence of a real root
   of all 64 square equations in `X`. Because the remaining 20 variables are fixed,
   this gives a real maps triple `(A,B,C)` with `(A⊗B⊗C)T = D4` (exact target, no scalar),
   hence `Q_C(T) ≥ 4` (all 64 rows covered).
5. All 64 equations are checked individually; reported exact margins are the minimum
   over rows of `min(K_i lower − X_i lower, X_i upper − K_i upper)`.

### 1.2 Results (both ACCEPT)

| candidate | w3 record | reproduced xstar | exact rank of full 64×84 Jacobian at xc, mod p1/p2 | rational `Y` rank | radius `r` | exact Krawczyk inclusion on 64 rows | min exact margin | max K-width |
|---|---|---|---:|---:|---:|---|---:|---:|
| `E77_9_rank(7,7,7)_sz33` | `p4_krawczyk_general.json` | seed 31 (attempt 0), res `7.69e-15`, rank 64 | 64 / 64 | 64 / 64 | `10^-10` | **True** | `9.556791400835072e-11` | `3.60e-16` |
| `E77_20_rank(7,7,6)_sz34` | same file | seed 65 (attempt 2), res `6.26e-16`, rank 64 | 64 / 64 | 64 / 64 | `10^-10` | **True** | `9.98935078879464e-11` | (see json) |

Exact outputs: `outputs/audit_krawczyk_w3_E77_9.json`,
`outputs/audit_krawczyk_w3_E77_20.json`. Both used exact centers = dyadic floats of the
reproduced numeric solution; `|G(y_c)|∞ ≈ 2.8e-14` (E77_9). The exact rational intervals
confirm w3's outward-rounded-float Krawczyk claims with no float rounding in the
interval arithmetic.

**Verdict: ACCEPT** for both E77_9 and E77_20:
- `T = diagonal + all-ones on O(E77_9)` (support size 33) has `Q(T) ≥ 4` over C by a
  full 64-row exact-rational Krawczyk certificate; every admissible `(M1)-(M3)` `H`
  gives `H(T) ≥ Q~(T) ≥ Q(T) ≥ 4 > theta(C7)=3.3176672073940954`.
- Same for `E77_20` (support size 34, ranks `(7,7,6)`).
- The lead reports Pod V `c7-v-w1` independently accepted E77_9; this audit is
  independent and also covers E77_20.

### 1.3 Scope / limitations of the audit
- The Krawczyk certificate proves existence of a **real** (generally algebraic, not
  necessarily rational) solution `(A,B,C)` inside the exact rational box. It is a
  computer-assisted exact real-existence proof (as accepted by Pod V for F357/F367).
  It is not an explicit rational-maps certificate.
- The grid seed/reproduction follows w3's deterministic routine; the exact audit uses
  the rational centers of the reproduced floats; the box inclusion is exact.

---

## 2. General non-symmetric map search for O34_allones F567

Fixed tensor `T` = 7 diagonals + w2 O34 support of family F567 (41 entries). Variables
are all 84 entries of general maps `A,B,C ∈ R^{4×7}` (no `A=B` symmetry restriction),
64 equations `(A⊗B⊗C)T = D4`. Residual and maps-only Jacobian rank are numeric
diagnostics (`scipy.optimize.least_squares`, `trf`).

| family | seeds/restarts | max numeric maps-only rank | best residual at max | note |
|---|---|---:|---|---|
| O34 F357 | 2 seeds × 4 restarts | 62 | ~2.9e-15 | all 8 runs converged; Phase-2 repaired 40×40 symmetric Krawczyk already accepted F357 |
| O34 F367 | 2 seeds × 4 restarts | 61 | ~1.2e-15 | all 8 runs converged; Phase-2 accepted F367 |
| O34 F567 | 10 + 12 random starts | **59** | ~1.4e-14 | no rank-64 general solution found; w5 also got 59, w3 screen got 58 (symmetric ansatz max 39; Phase-2 symmetric numeric only) |

F567 consolidated data: `outputs/numeric_summary.json` (plus raw logs/JSON
`outputs/f567quick.log`, `outputs/f567_general_second_batch.json`). Singular values at
best F567 solutions show a cluster of tiny values `~1e-8…1e-16`; no rank-64 point was
extracted and no exact rational/Krawczyk certificate was produced for F567 O34.
`O34_allones_567` therefore remains numeric-only at the general-map level too (best
observed numeric rank 59 < 64; w3 screen 58 / w5 59).

No new exact rational map reconstruction for F567 O34: rational rounding of numeric maps
does not give exact zero (not persued because no rank-64 point exists for the square
Krawczyk setup). F567 O34 `Q≥4` remains unproved by this worker (Phase-2 symmetric
Krawczyk had no rank-40 point; standard repaired route does not cover it).

---

## 3. Arithmetic-geometry / carried checks
Unchanged from Phase 0–2 w1 audits: cut flattening ranks `≥4` for every sound C7 tensor;
Gaussian cut-integral functional monotone, log-additive, normalised on `D_I(q)`,
non-additive on sums, `I(T;x) ≥ 2Δ(x)`, hence `Φ_cut ≥ 4 > θ` on every sound
tensor/placement; directional chains and two-cluster collapses `≥4`; movement/convexity
envelope `U` `≥4` but supermultiplicative (not a capacity functional). Ordinary compatible
geometric systems are degeneration-monotone, so `φ(T) ≥ Q~(T) ≥ Θ(C7)`. `sup P` is the
wrong direction/unevaluable; scored exterior powers, entropy-filter and valuation attempts
give no new evaluable point. No new `H(T)` in `(3.2588407547, 3.3176672074)` was found.
The new accepted Krawczyk certificates seal two more hard 77-support tensors at `Q≥4`
(hence all admissible `H ≥ 4`).

---

## 4. Honest status
- **Proved/computer-assisted exact (new):** E77_9 and E77_20 (w4 phase-2 hard 77-support
  sparse escape candidates) have `Q(T) ≥ 4` over C via independent exact-rational
  Fraction-interval Krawczyk64 audits on full 64-row square subsystems; all 64 equations
  covered; 20 fixed variables; exact inclusion at radius `1e-10`.
- **Open:** `O34_allones F567` (numeric-only; max general numeric maps-only rank 59);
  remaining hard sparse candidates without rank-64 points; exact `Q(T)=3` witness;
  `Q~<theta`; any new evaluable spectral point.


---

## 5. Follow-up addendum: exact-rational audit of E77_8 and E77_30

Following the lead's request, we audited the two additional Krawczyk64 PASS entries in
`runs/phase4/pod_t_tensor/agents/c7-t-w3/outputs/p4_krawczyk64_certificates.json`
(persisted `xstar_maps_flat_float_84`, free/fixed variable lists) with the same
exact-rational `Fraction` interval method (`scripts/audit_krawczyk_w3_batch.py`, outputs
`outputs/audit_krawczyk_w3_E77_8.json`, `outputs/audit_krawczyk_w3_E77_30.json`):

| candidate | exact rank full 64x84 J at xc mod p1/p2 | rational Y rank | r | exact Krawczyk inclusion all 64 rows | min exact margin (this audit) | w3 float margin |
|---|---:|---:|---:|---|---:|---:|
| `E77_8_rank(7,7,6)_sz34` | 64 / 64 | 64 / 64 | 1e-10 | **True** | `9.984913894735075e-11` | `9.877486328857543e-11` |
| `E77_30_rank(7,7,6)_sz34` | 64 / 64 | 64 / 64 | 1e-10 | **True** | `9.991614683053245e-11` | `9.95370175171928e-11` |

Both **ACCEPT**: full 64-equation, 64x64 square subsystems (20 fixed variables; exact
rational dyadic centers from the persisted double-precision xstar), exact Fraction
interval Krawczyk inclusion at radius `1e-10`, all rows covered. Hence `Q_C(T) ≥ 4` for
both `E77_8` and `E77_30`; every admissible `(M1)-(M3)` `H` gives `H(T) ≥ 4 > θ(C7)`.
The small differences between exact margins and w3's float margins are due to our
rational preconditioner (`limit_denominator(10^7)`) and exact arithmetic; inclusion holds
robustly. So four hard E77 candidates are now independently exact-rational audited:
E77_9, E77_20, E77_8, E77_30.
