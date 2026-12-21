# qd-p6-w10 — exact Q(ζ7) cyclotomic helpers and exact POVM checks (prototype)

**Pod:** 6 (independent adversarial auditor) · **Round:** 1 (isolated)
**Status:** prototype + self-tests + manifest proposal, all self-contained.
**No m=11 POVM is claimed here.** This seat delivers exact arithmetic and
exact verification infrastructure for a future Pod-2 m=11 certificate.

All work was written only under
`runs/round1/pod6_audit/agents/qd-p6-w10/`. No Pods 1–5 Round-1 output was
read; only the campaign protocol, the pinned verifier, and prior read-only
repository sources (previous campaign's `common/c7sq.py` for the `ρ`/effect
normalization convention) were consulted. No git, no installs, no binary or
`__pycache__` artifacts; Python was run as
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Deliverables

| File | Purpose |
| :--- | :--- |
| `cyclotomic_povm.py` | Dependency-free exact `Q(ζ7)` field, matrices, exact PSD (Hermitian `LDL†` + real-subfield sign oracle), rational Galois trace-form PSD, exact POVM checks, strict JSON codec, prototype `povm_code_exact_qzeta7` manifest verifier |
| `test_cyclotomic_povm.py` | 27 deterministic unittest self-tests (cyclotomic multiplication/equality/conjugation/inversion/sign; exact PSD; Gram; small rational + cyclotomic POVM controls; intentional failures; manifest round-trip/tamper) |
| `make_examples.py` | Deterministic generator of two exact control manifests under `examples/` |
| `compare_with_pinned_verifier.py` | Demonstrates the pinned `povm_code` path is float/tolerance-based: accepts a `1e-13` perturbation that the exact path rejects |
| `EXACT_POVM_MANIFEST_PROPOSAL.md` | Proposed exact rational/cyclotomic POVM manifest semantics, fields, acceptance criteria, integration checklist |
| `exact_povm_manifest_schema_proposal.json` | Machine-readable version of the proposal |
| `examples/` | Two exact control manifests + arrays (rational rank-2 m=2 and genuine ζ7-phased rank-2 m=2), plus pinned-verifier float fixtures (`float_arrays_*.npz`, `float_manifest_*.json`) |
| `captured_outputs/` | Captured test/selftest/example/demonstration/schema outputs and hashes |
| `submission.json` | Required submission record |

## Reproduce (from this directory)

```sh
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error test_cyclotomic_povm.py -v                       # 27/27 OK
$PY -B -W error make_examples.py                                  # both exact controls ok
$PY -B -W error compare_with_pinned_verifier.py                   # DEMONSTRATION_EXPECTED_BEHAVIOR: True
$PY -B -W error cyclotomic_povm.py                                # smoke demo
# pinned verifier (read-only):
(cd ../../../../../.. && $PY -B -W error checks/verify_lower_and_quantum.py --selftest)  # 64/64
```

## What the prototype implements

### 1. Exact arithmetic in `Q(ζ7)` (`Z7`)

- Canonical representation: 6 `Fraction` coefficients `(c0,…,c5)` of
  `1, ζ, …, ζ^5`, reduced modulo `Φ7(x)=x^6+x^5+x^4+x^3+x^2+x+1`.
  Multiplication is convolution + exact descending reduction
  `ζ^d = −Σ_{j=0}^{5} ζ^{d-6+j}`.
- Exact `add`, `sub`, `neg`, `mul`, `inv` (6×6 rational solve), `div`, `pow`,
  `norm`, `field_trace` (`Tr(1)=6`, `Tr(ζ^k)=−1` for `k=1..6`), exact
  structural `==`, `bool`.
- `galois(k): ζ ↦ ζ^k` for `k∈{1..6}` and `conj() = σ_{-1} = σ_6`; verified
  `σ_a∘σ_b = σ_{ab}`, `conj(conj(x))=x`, `conj(xy)=conj(x)conj(y)`.
- Real subfield elements fixed by `conj` are mapped to
  `y0+y1·α+y2·α^2` with `α = ζ+ζ^{-1} = 2cos(2π/7)` (minimal polynomial
  `t^3+t^2−2t−1`, unique root in `(1,2)`). `sign_real()` decides the exact
  sign at the designated embedding by exact rational interval arithmetic on a
  lazily bisected isolating box for `α`; zero is detected structurally.
- Strict canonical JSON: rationals are `"p"` or `"p/q"` strings only
  (`frac_to_str(Fraction(s)) == s`); floats/bools/decimals/exponents/
  non-reduced or non-canonical spellings are rejected on decode.

### 2. Exact matrices and PSD

- `mat_mul` (zero-skipping), `mat_adjoint`, `mat_trace`, `mat_is_hermitian`,
  `vec_outer`, `vec_inner`, `quad_form`, exact `mat_eq` / `mat_is_zero`.
- `hermitian_ldl(M)` performs exact Hermitian `LDL†` at the embedding
  `ζ ↦ exp(2πi/7)`. Pivots are decided by `sign_real()` on the diagonal of the
  exact Schur complement. Returns `psd`, `pd`, exact `rank`, pivots, and
  `factorization_verified` (`M == L D L†` checked exactly). If not PSD it gives
  an exact witness:
  - negative pivot at step `k`: a vector `v` supported on the leading
    `(k+1)×(k+1)` block with `v† M v == negative pivot < 0` (verified);
  - zero diagonal with nonzero off-diagonal: the exact negative 2×2 principal
    minor `det = −a·conj(a)`.
- `is_psd_all_galois_conjugates(M)` / `rational_trace_form(M)`: maps a
  Hermitian `n×n` K-matrix to the rational symmetric `6n×6n` trace form
  `H[(i,a),(j,b)] = Tr_{K/Q}(ζ^{b−a} M_ij)`; rational `LDL^T` decides whether
  all six Galois conjugates are PSD (a strong exact rational-only certificate,
  not equivalent to PSD at one embedding). Example: `[[1,t],[t,1]]` with
  `t = α^2−1` is PD at `k=1` yet not PSD at the other embeddings.

### 3. Exact POVM checks (`povm_exact_report`)

Inputs: `rho` (`r×r`), optional `effects` (`m×49×r×r`), optional `vectors`
(`m×49×r`, `E=w w†`), `sites` (default pinned effect-axis order `x*7+y`),
`m`, `expected_rank`.

Exact gating checks (all boolean, no tolerances):

- schema shapes, sites are a permutation of all 49 vertices of `C7⊠C7`;
- `rho` Hermitian, trace exactly 1, exact PSD, positive definite with exact
  rank `r == declared rank` (matches pinned `rho.dim_equals_rank` and
  `rho.numeric_rank_equals_rank`);
- every effect Hermitian and exactly PSD (with `vectors` and exact
  `effects == w w†`, PSD is automatic by rank-one construction; explicit
  effects use exact `LDL†`);
- completeness `Σ_u E_{i,u} == rho` exactly for each message `i` (the pinned
  v1.1.0 semantics); `Σ_i E_i == I` is also computed and can be gated with
  `completeness_convention="sum_to_identity"` or `"both"`;
- orthogonality: for every `i<j` and all 441 ordered confusable site pairs
  `(u,v)` (cyclic distance ≤1 in both coords), exact
  `E_{i,u} E_{j,v} == 0`; with `vectors` this is exactly
  `w_{i,u}† w_{j,v} == 0`;
- exact aggregate effects `E_i = Σ_u E_{i,u}`, exact aggregate Gram
  `G_ij = Tr(rho E_i E_j)`, exact Hermiticity/PSD of `G`, and consistency
  `G_ij == Tr(rho^3)` when per-message completeness holds;
- exact site-resolved Gram zeros `Tr(rho E_{i,u} E_{j,v}) == 0` on all
  confusable cross-message pairs (the meaningful off-diagonal Gram zeros).

`examples/` contains two exact positive controls:

1. **Rational rank-2 control** (`m=2, r=2, ρ=I/2`): the exact rational copy of
   the pinned verifier's rank-2 positive control (`proj0/proj1` swapped at
   sites `(0,0)` and `(3,3)`).
2. **Cyclotomic rank-2 control** (`m=2, r=2, ρ=I/2`, genuine `Q(ζ7)` entries):
   `w± = (1/2, ±ζ/2)`, `w+w+† + w−w−† = I/2`; message 0 uses sites
   `(0,0),(3,3)`, message 1 uses `(0,3),(3,0)` (all cross-message site pairs
   non-confusable). Verified with vectors only, effects only, and both
   (exact outer-product equality).

Both controls pass all exact gating checks; `pinned_verifier`-style status is
`checked_exact_noncertificate` (controls are not m=11 claims), and
`verify_exact_manifest` returns `accepted=false`.

## Key audit findings (verified in tests/captured outputs)

1. **The pinned `povm_code` path is float/tolerance-based, not exact.**
   Tolerances (verifier lines 80–86): Hermitian/PSD/trace/completeness `1e-9`,
   Gram consistency `1e-12`, orthogonality Frobenius `<1e-12`, numeric rank
   threshold `1e-9`. In `compare_with_pinned_verifier.py`, the rational
   `m=2, r=2, ρ=I/2` control perturbed by `ε=1e-13` on the off-diagonal of
   `E_{0,(0,0)}` gives `effects_min_eigenvalue = −2e-26`,
   `orthogonality_residual_frobenius_max = 5e-14`,
   `completeness_residual_frobenius_max = √2·1e-13`, and the pinned verifier
   still returns `ok: true, status: checked_noncertificate, failed_checks: []`.
   The exact path on the rationalized `ε=1/10^13` perturbation rejects on
   `effects.psd` (negative pivot index 1), exact completeness (1 violation)
   and exact orthogonality (1 nonzero product). Any `<1e-12` numerical
   survivor needs an exact lift; float acceptance is not proof.

2. **Normalization mismatch between the assignment wording and the pinned
   verifier.** The pinned verifier checks `sum_u E_{i,u} = rho` for each
   message (`work.sum(axis=1)` vs `rho`), NOT `sum_i E_i = I`. Under the
   pinned convention `E_i := sum_u E_{i,u} = rho` for every message, hence
   `G_ij = Tr(rho E_i E_j) = Tr(rho^3)` for ALL `i,j`. For PSD `rho` with
   `Tr(rho)=1`, `Tr(rho^3)>0`, so the aggregate Gram has constant nonzero
   off-diagonals: zero off-diagonal of the aggregate Gram is **incompatible**
   with the pinned convention. The two conventions coincide only when
   `rho = I/m` (e.g. the rank-2 control where `sum_i E_i = I` also holds).
   The meaningful orthogonality zeros are site-resolved:
   `E_{i,u} E_{j,v}=0` and `Tr(rho E_{i,u} E_{j,v})=0` for confusable `(u,v)`,
   `i<j`. `povm_exact_report` supports `completeness_convention` ∈
   `{per_message_rho, sum_to_identity, both}` and reports both booleans so
   this cannot be silently conflated. Recommendation: adopt
   `per_message_rho` as the primary exact manifest convention (matching the
   pinned verifier), record `sum_i E_i = I` as informational, and check
   orthogonality/Gram zeros at the site-resolved level.

3. **Rank convention.** The pinned verifier requires the declared `rank` to
   equal the `rho` matrix dimension and the numeric rank of `rho` to equal
   the declared rank (full-rank `rho`). The exact path mirrors this with exact
   `rho` positive definiteness. If Pod 2 wants a rank-deficient `rho`, that is
   a semantics change to agree with Pod 6/root first.

4. **Exact PSD is embedding-specific.** `hermitian_ldl` decides PSD exactly at
   `ζ ↦ exp(2πi/7)` (the branch matching float64 `eigvalsh`). The rational
   Galois trace form is an exact rational-only sufficient certificate for PSD
   at all conjugates, but is strictly stronger (test shows a matrix PD at the
   designated embedding but not at another conjugate).

## Performance notes / future m=11 lift

This prototype is pure Python `Fraction` arithmetic; it is exact but not
optimized for dense `m=11, r=36` tensors. Recommendations for a future Pod-2
exact certificate:

- Prefer **rank-one vectors** `w_{i,u} ∈ Q(ζ7)^r` over dense effects: only
  `m·49·r` field elements (19,404 for `m=11, r=36` vs 698,544 for dense
  effects); effects PSD is automatic and orthogonality reduces to scalar inner
  products `w_{i,u}† w_{j,v} = 0`.
- Use the field's Galois / `Z7^2`-covariance and `S11` message symmetry to
  reduce the 441-per-message-pair orthogonality checks and to reconstruct
  conjugate entries, while still verifying a complete independent sample.
- `mat_mul` already skips zeros; store sparse vectors/effects and consider
  exact integer/common-denominator arithmetic for bulk checks.
- Run exact `hermitian_ldl` on `rho` (r×r) and explicit effects only where
  rank-one structure is unavailable; `LDL` is exact and produces a
  self-certifying factorization / negative witness.
- Keep denominators controlled when rationalizing a numerical candidate;
  exact equality of `Σ_u E_{i,u} = rho` and zero products must be exact, not
  tolerance-based.

## Captured evidence (`captured_outputs/`)

| File | Content |
| :--- | :--- |
| `tests.txt` | `test_cyclotomic_povm.py -v`: **27/27 OK** (≈0.4–2 s depending on machine load) |
| `verifier_schema.json` | Pinned `--schema` output (v1.1.0) captured read-only |
| `verifier_selftest.txt` | Pinned `--selftest`: `passed: 64, failed: 0, ok: true` |
| `examples_check.json` | Both exact control manifests: `ok: true`, 0 failed checks, 441 pairs checked, `Tr(rho^3) = 1/4` |
| `pinned_vs_exact_summary.txt` | Pinned float path accepts both exact and `ε=1e-13`-perturbed controls; exact path rejects perturbation |
| `pinned_float_rational_control.json`, `pinned_float_perturbed_1e-13.json` | Full pinned verifier JSON receipts for the two float fixtures |
| `exact_perturbed_report.json` | Full exact report on the rationalized `ε=1/10^13` perturbation (failed checks listed) |
| `smoke_demo.txt` | Module smoke demo output |
| `sha256sums.txt` | SHA-256 of deliverables and pinned verifier |

## Falsifiers

- Run the three scripts above with the pinned Python flags; any failing test or
  non-`ok` exact control falsifies the prototype claims.
- Falsify the pinned-float-vs-exact finding by inspecting
  `captured_outputs/pinned_float_perturbed_1e-13.json`: `ok` must be `true`
  while `details.effects_min_eigenvalue ⇒ −2e-26`; and
  `captured_outputs/exact_perturbed_report.json`: `ok` must be `false` with
  the three named failed gating checks.
- Falsify the normalization finding by reading verifier lines 1478–1488
  (`sums = work.sum(axis=1)` compared to `rho`) and lines 1514–1517
  (orthogonality on confusable site pairs); under that condition the aggregate
  Gram identity `G_ij = Tr(rho^3)` follows algebraically and is checked in
  `tests.txt::test_aggregate_vs_pinned_semantics`.
