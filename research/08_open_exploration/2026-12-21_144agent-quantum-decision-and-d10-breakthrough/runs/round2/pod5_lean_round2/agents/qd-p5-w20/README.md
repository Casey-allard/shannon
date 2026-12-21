# qd-p5-w20 — Round 2: `Q(zeta_7)` Hermitian Gram / trace / positivity readiness (Lean 4.32.2)

**Pod 5, Round 2 — task-45 (same roster).**  Standalone `Init`/`Init.Omega`
module `qd-p5-w20.lean`: the Round-1 exact `Q(zeta_7)` arithmetic core
(unchanged statements/definitions) extended with a 7-dimensional vector/matrix
layer over `Q(zeta_7)` providing the exact positivity, trace and orthogonality
obligations needed to kernel-certify a cyclotomic rank-one POVM / Hermitian
Gram matrix certificate over the real subfield.

**Honest scope:** no new exact m=11 POVM, no rational Farkas certificate, no
corridor movement, and no new claim about `alpha*(C7^2)`.  Pod 2's Round-1
exact cell (`runs/round1/pod2_quantum_lower/agents/qd-p2-w17`) was read for
conventions only; its Python exact Weyl/stabilizer audits were **not**
re-proved in this module.  This module is the reusable Lean readiness layer
that can be instantiated immediately when an exact survivor appears.

## What is new in Round 2 (40 new public declarations)

`Vec7 := Fin 7 -> QC7`, `Mat7 := Fin 7 -> Fin 7 -> QC7`, `fin7_cases`,
`sum7` (7-term sum), `dot7 u v = sum_i conj(u i) * v i`, `outer u` (rank-one
operator `u u^H`), `conjTranspose`, `Herm A := conjTranspose A = A`,
`mmul`, `trace`, `hsInner A B = sum_{i,j} conj(A i j) * B i j` (Hilbert-Schmidt
inner product = `Tr(A^H B)`), `qform c M = c^H M c`.

Proved obligations:

* **Inner product / Gram matrices**
  - `dot7_conj : conj (dot7 u v) = dot7 v u`; `dot7_self_real`, `dot7_self_sqSum`.
  - `outer_hermitian : Herm (outer u)` (every rank-one effect is Hermitian).
  - `hsInner_conj : conj (hsInner A B) = hsInner B A`;
    `hsInner_self_real`, `hsInner_self_sqSum : SqSum (hsInner A A)`
    (every Hermitian Gram/HS form is a sum of real squares, hence nonnegative
    in every real embedding).
  - `hsInner_eq_trace_mmul : hsInner A B = trace (mmul (conjTranspose A) B)`.
* **Trace formulas**
  - `trace_conjTranspose : conj (trace A) = trace (conjTranspose A)`;
    `trace_hermitian_real : Herm A -> Real (trace A)`;
    `trace_add`, `trace_scale`, `trace_outer : trace (outer u) = dot7 u u`.
* **Rank-one effect / Gram quadratic forms**
  - `hsInner_outer_outer : hsInner (outer u) (outer v) = norm (dot7 u v)`
    (so `Tr(E_u E_v) = |<u,v>|^2`; orthogonality reduces to `dot7 u v = 0`).
  - `qform_outer : qform c (outer w) = norm (dot7 c w)`;
    `qform_outer_sqSum : SqSum (qform c (outer w))` (every rank-one effect is
    PSD in the sum-of-squares sense over the real subfield).
  - Sum-of-squares closure/helpers: `sqSum_zero`, `sqSum_sum7`, `sum7_add`,
    `sum7_zero`, `sum7_conj`, `sum7_scale`, `sum7_neg`, `neg_add`,
    `sum7_mul_right`, `mul_sum7`, `sum7_mul_sum7`, `sum7_congr`.

All other Round-1 declarations (canonical 6-coefficient `QC7` arithmetic,
degree<=12 `Raw13/reduce13` reduction, ring laws, conjugation ring involution,
real subfield `Real`/`real_iff`, `SqSum`/`norm_sqSum`, kernel `decide`
identities `zeta_pow7`, `phi7_eq_zero`, `conj_zeta`, `sqrtNeg7_sq`) are carried
over unchanged in the same file (`namespace Pod5.QC7`).

## How a future exact POVM instantiates this

For vectors `w_a : Vec7` (`a : Fin 11`) over `Q(zeta_7)`:

* Hermitian rank-one effects `E_a = outer (w a)` — `outer_hermitian`.
* PSD of each effect — `qform_outer_sqSum` (any `c : Vec7`, `c^H E_a c` is a
  `SqSum`, i.e. a sum of squares of conjugation-fixed elements).
* Completeness `sum_a E_a = I_7` — a concrete `Mat7` identity to be checked in
  the kernel (with `Rat` unfolded, closed identities are `decide`-checkable;
  `fin7_cases`/`ext` give pointwise reduction).
* Orthogonality on confusable pairs — `hsInner_outer_outer` reduces
  `Tr(E_a E_b) = 0` to `dot7 (w a) (w b) = 0`; `hsInner_eq_trace_mmul` links it
  to matrix multiplication/trace.

**Convention note.** `dot7 u v = sum_i conj(u i) * v i` is conjugate-linear
in `u` and linear in `v`; `outer u i j = u i * conj(u j)`; `hsInner A B =
sum conj(A i j) B i j = Tr(A^H B)`; `qform c M = sum conj(c i) M i j c j`.

## Evidence

* Compile: `/opt/homebrew/bin/lean qd-p5-w20.lean > compile.log 2>&1; echo $? > exit_code.txt`
  -> exit code **0**, no errors/warnings, Lean 4.32.2 (commit
  `f3b06c705e6c85f5314019d5d3baab0fec5b580c`).
* `compile.log` / `axioms.log`: 139 `#print axioms` lines covering all 139
  public declarations (99 carried from Round 1 + 40 new).  Axiom union over all
  139: `{propext, Classical.choice, Quot.sound}`; every declaration subset of
  the allowed set.  Static scan 0 forbidden tokens; imports only `Init`,
  `Init.Omega`.
* `lean_manifest.json` (strict v1.1.0 `lean_module`, `claim_id:
  pod5r2-qd-p5-w20`): declares the 40 new Round-2 declarations plus 59 core
  Round-1 declarations (99 total) because the v1.1.0 baseline-`Init` replay has
  Lean's 100-error reporting cap (known artifact noted in SYNC_01 §5); all 139
  printed declarations are audited in `compile.log`/`axioms.log`, the manifest
  subset is the replay-checked certificate set.
* Strict verifier with independent pinned-Lean replay (`--rerun-lean`):
  `ok: true`, `accepted_as_certificate: 1`, `status: verified` — see
  `verifier_result.json` / `verifier.log`.
* File sha256 of `qd-p5-w20.lean`: `b8ebf565f36b4ac900d8e2968c47b0218453d3ad374d5e80e9a8682ae0430938`.

## Files

`qd-p5-w20.lean`, `compile.log`, `exit_code.txt`, `axioms.log`,
`lean_manifest.json`, `verifier_result.json`, `verifier.log`, `README.md`,
`submission.json`.

## Blockers / limitations

* No new exact m=11 POVM or rational Farkas certificate; only exact readiness
  lemmas over `Q(zeta_7)`.  No corridor movement.
* Positivity remains algebraic `SqSum` (sum of squares of real elements =
  nonnegative in every real embedding), not an analytic `R`-embedding.
* Round-2 module does not re-formalize Pod 2's 7x7 Weyl/stabilizer exact cell.
