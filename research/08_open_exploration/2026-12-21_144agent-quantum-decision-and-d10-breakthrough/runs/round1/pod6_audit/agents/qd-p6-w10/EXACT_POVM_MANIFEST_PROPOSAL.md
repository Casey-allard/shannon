# Proposal: exact Q(ζ7) POVM manifest (`povm_code_exact_qzeta7`)

Author: `qd-p6-w10` (Pod 6, Round 1). Working prototype:
`cyclotomic_povm.py`; runnable examples: `examples/exact_povm_m2_*.json`.

## 1. Why a new exact path is needed

The pinned `checks/verify_lower_and_quantum.py` v1.1.0 `povm_code` path is
float64/tolerance-based. It loads `.npz` arrays, casts to `complex128`, and
accepts when (constants at lines 80–86 of the verifier):

| check | tolerance |
| :--- | :--- |
| rho Hermiticity / PSD / trace-one | `1e-9` |
| effect Hermiticity / PSD | `1e-9` |
| per-message completeness `||Σ_u E_{i,u} − ρ||_F` | `1e-9` |
| `||E_{i,u} − w w†||_max` if vectors supplied | `1e-12` |
| confusable-pair orthogonality `max ||E_{i,u} E_{j,v}||_F` | `< 1e-12` |
| numeric rank of rho (`#eig > 1e-9`) | must equal declared rank |

Every one of these is an inequality on floating-point approximations, not a
proof. `compare_with_pinned_verifier.py` demonstrates the gap: the rational
`m=2, r=2, ρ=I/2` control perturbed by `ε=1e-13` on one off-diagonal entry of
`E_{0,(0,0)}` has a strictly negative eigenvalue `≈ −2e-26`, nonzero exact
completeness residual `≈√2·1e-13`, and nonzero exact orthogonality product
`≈5e-14`; the pinned verifier nevertheless returns `"ok": true, "status":
"checked_noncertificate"` (all residuals inside tolerance). Rationalized as
`ε=1/10^13`, the exact Q(ζ7) path rejects it on three checks:
`effects.psd` (negative pivot at index 1 for message 0, site 0),
`completeness.per_message_sum_equals_rho` (1 violation), and
`orthogonality.confusable_pairs_zero` (1 nonzero product).

A numerical survivor below `1e-12` is therefore only a candidate. The exact
certificate must carry exact algebraic data and the verifier must check exact
equalities/PSD over the number field, not tolerances.

## 2. Field, encoding, and arithmetic contract

- Field `K = Q(ζ7)`, `Φ7(x) = x^6+x^5+x^4+x^3+x^2+x+1` (degree 6).
- An element is the canonical coefficient vector `(c0,…,c5)` of
  `c0 + c1 ζ + … + c5 ζ^5` with `cj ∈ Q`; multiplication reduces with
  `ζ^6 = −(1+ζ+…+ζ^5)`.
- **Rational encoding:** canonical string `"p"` if denominator 1, otherwise
  `"p/q"` with `q > 0`, `gcd(|p|,q) = 1`; no leading `+`, no spaces, no
  `-0`, no `"0/1"`, no `"2/4"`, no `"2/1"`, no decimals, no exponents, no
  floats, no bools. Decoder recomputes `frac_to_str(Fraction(s)) == s`.
- **Element encoding:** JSON list of exactly 6 canonical rational strings
  `[c0,…,c5]`. (An optional common-denominator/sparse binary encoding may be
  added later, but it must have an exact canonical decoder and its own
  SHA-256; the string form is the canonical reference.)
- **Matrix / tensor encoding:** nested lists of elements, e.g. `rho` is
  `r×r`, `effects` is `m×49×r×r` (message × site × row × col), `vectors` is
  `m×49×r`.
- **Embedding:** `ζ ↦ exp(2πi/7)`. Hermitian means `M = conj(M)^T` where
  `conj = σ_{-1}: ζ ↦ ζ^{-1}`. Hermitian diagonals lie in the maximal real
  subfield `Q(α)`, `α = ζ+ζ^{-1} = 2cos(2π/7)` (degree 3, minimal polynomial
  `t^3+t^2−2t−1`); PSD is decided at this designated embedding.
- **No floats** anywhere in the exact payload. Any numeric `.npz` companion is
  diagnostic/back-compat only and must not be accepted as the proof.

## 3. Manifest fields (proposed `manifest_kind: "povm_code_exact_qzeta7"`)

```json
{
  "manifest_kind": "povm_code_exact_qzeta7",
  "schema_version": "1.0",
  "claim_id": "unique-id",
  "claim_type": "povm_m11_code_exact | povm_control_exact",
  "graph": "C7⊠²",
  "m": 11,
  "rank": 36,
  "local_dimension": 36,
  "sites": [[x,y], ... 49 entries, permutation of [0..6]^2],
  "field": {
    "name": "Q(zeta_7)", "degree": 6,
    "minpoly": "x^6+x^5+x^4+x^3+x^2+x+1",
    "basis": "1,zeta,...,zeta^5",
    "embedding": "zeta -> exp(2*pi*i/7)",
    "conjugation": "sigma_-1: zeta -> zeta^{-1}"
  },
  "encoding": {
    "rationals": "canonical p or p/q strings; q>0; gcd(|p|,q)=1; no floats/bools",
    "element": "list of 6 rational strings c0..c5",
    "matrix": "nested rows of elements",
    "compression": "none | gzip (decided by .gz suffix; verified payload SHA-256 is over the file bytes)"
  },
  "data": {
    "path": "exact_arrays.json(.gz)  (relative to manifest)",
    "sha256": "<hex sha256 over the exact file bytes>",
    "rho_key": "rho",
    "effects_key": "effects",
    "vectors_key": "vectors"
  },
  "normalization": {
    "convention": "per_message_rho",
    "rho_trace_one": true,
    "rho_positive_definite": true,
    "declared_rank_equals_rho_dimension": true,
    "note": "Pinned v1.1.0 semantics: sum_u E_{i,u} = rho for every i."
  },
  "certificate": {
    "mode": "rank_one_vectors | explicit_effects | both",
    "vectors_key": "vectors (if mode includes vectors)",
    "effects_key": "effects (if mode includes explicit effects)",
    "require_effects_equal_vectors_outer": true,
    "real_subfield_psd": {
      "rho_pivots": ["optional: (y0,y1,y2) basis 1,alpha,alpha^2"],
      "alpha_isolating_box": ["1", "2"],
      "note": "optional exact LDL witness; verifier recomputes exactly if omitted"
    }
  },
  "claims": {
    "hermitian_exact": true,
    "psd_exact": true,
    "rho_trace_one_exact": true,
    "completeness_per_message_exact": true,
    "orthogonality_confusable_pairs_exact": true,
    "site_gram_confusable_offdiagonal_zero_exact": true
  },
  "float_companion": {
    "path": "optional legacy numeric arrays.npz",
    "sha256": "optional; diagnostic only, never accepted as proof"
  }
}
```

Also stored in `exact_povm_manifest_schema_proposal.json`. The minimal required
fields for our prototype verifier (`verify_exact_manifest`) are
`manifest_kind, claim_id, claim_type, graph, m, rank, local_dimension, sites,
normalization, data`; a data file must contain `rho` and at least one of
`effects` / `vectors`.

### Data payload

```json
{
  "field": "Q(zeta_7)",
  "basis": "1,zeta,...,zeta^5",
  "rho": [[[c0..c5], ...], ...],
  "effects": [[[[[c0..c5], ...], ...], ...], ...],
  "vectors": [[[[c0..c5], ...], ...], ...]
}
```

- `rho`: `r×r`, Hermitian PSD, `Tr(rho)=1` exactly, full rank `r` (so
  `rank == rho dimension == exact rank`, matching the pinned verifier's
  `rho.dim_equals_rank` and `rho.numeric_rank_equals_rank`).
- `effects`: `m×49×r×r`; `effects[i][u]` is `E_{i,u}`. Sites are indexed in the
  manifest's `sites` order (must be a permutation of all 49 vertices so
  effect-axis semantics are unambiguous).
- `vectors`: `m×49×r`; `w_{i,u}`, with `E_{i,u} = w w†`. **Recommended primary
  representation for m=11:** it is compact (`11·49·r` elements instead of
  `11·49·r^2`) and makes effect PSD automatic.
- Optional `effects` + `vectors` both present requires exact equality
  `E_{i,u} == w_{i,u} w_{i,u}†` for every `(i,u)`.

## 4. Exact acceptance criteria (what the verifier must check)

1. **Schema / hashes:** manifest kind, claim id, graph token (same accepted
   spellings as v1.1.0 `_is_c7_square`), `m, rank, local_dimension`, sites
   permutation, data path inside the manifest's directory tree, SHA-256 of
   data bytes over the file, strict decoding with no floats/bools anywhere.
2. **Density matrix:** exact Hermiticity `rho == rho†`; exact trace `= 1`;
   exact PSD; exact rank `r` (positive definite pivots). If the exact path
   should also allow rank-deficient rho, the pinned `rho.numeric_rank_equals_rank`
   rule must be revisited — flag to Pod 6/root rather than silently diverging.
3. **Effects:** shape `m×49×r×r`; exact Hermiticity each; exact PSD each.
   - With rank-one `vectors` and exact `effects == w w†`, PSD is automatic
     (`v† w w† v = |w†v|^2 ≥ 0`).
   - For explicit effects, run exact Hermitian `LDL†` at the designated
     embedding (real-subfield sign oracle). A non-PSD result must carry an
     explicit exact witness (negative pivot direction `v` with `v†Mv<0`, or a
     negative 2×2 principal minor for a zero diagonal with nonzero
     off-diagonal).
4. **Completeness (pinned semantics, primary):** for every message `i`,
   `Σ_{u=0}^{48} E_{i,u} == rho` exactly (matrix equality in `K^{r×r}`).
   Record `Σ_i E_i == I` as an informational/optional gated check: it is NOT
   the pinned v1.1.0 condition; it holds simultaneously only when `rho = I/m`.
   Under pinned completeness `E_i := Σ_u E_{i,u} = rho` for every i, so
   `G_ij = Tr(rho E_i E_j) = Tr(rho^3)` for all `i,j` — a nonzero constant
   matrix, never zero off-diagonal for PSD rho with trace 1.
5. **Orthogonality (site-resolved):** for all `0 ≤ i < j < m` and all ordered
   confusable site pairs `(u,v)` (441 of them for C7⊠C7: cyclic distance ≤1 in
   both coordinates), check exactly `E_{i,u} E_{j,v} == 0_{r×r}`.
   - Vector shortcut: `E_{i,u}E_{j,v} = w_{i,u}(w_{i,u}† w_{j,v}) w_{j,v}†`,
     so the product is the zero matrix iff `w_{i,u}† w_{j,v} = 0` in `K`
     (including zero vectors). This reduces each product test to one inner
     product of length `r`.
   - Equivalently (necessity), check the exact site-resolved Gram zeros
     `Tr(rho E_{i,u} E_{j,v}) = 0` on those pairs.
6. **Exact Gram:** compute `G_ij = Tr(rho E_i E_j)` from `E_i = Σ_u E_{i,u}`
   exactly over `K`; check Hermiticity and exact PSD of `G`. Under pinned
   completeness `G = Tr(rho^3)·J`; the verifier should assert this identity
   as a consistency check rather than expect zero off-diagonal.
7. **Acceptance:** only `claim_type == "povm_m11_code_exact"`, `m == 11`,
   graph C7⊠² and all exact checks pass may be accepted as
   `"verified_exact_m11_code"`. Controls (`povm_control_exact`) pass checks
   but are `"checked_exact_noncertificate"`. Everything else is `"rejected"`.

Additional sufficient (not primary) PSD certificate option: the rational
Galois trace form `H[(i,a),(j,b)] = Tr_{K/Q}(ζ^{b-a} M_ij)`, a `6n×6n`
rational symmetric matrix; `H ⪰ 0` iff every Galois conjugate `σ_k(M)` is PSD.
This is exact rational-only (Fraction pivots, no real-subfield oracle), and is
a sufficient condition for PSD at the designated embedding. It is stronger
than needed; a matrix can be PSD at `k=1` and fail at another embedding (test
case: `[[1,t],[t,1]]` with `t = α^2−1`). Use the real-subfield LDL as the
primary exact PSD decision and the trace form as an optional all-conjugates
certificate.

## 5. What is intentionally NOT changed / still to integrate

- Nothing in `checks/` was modified (hard rule). The prototype
  `verify_exact_manifest` lives only in my agent directory.
- Pod 6 should add either a new `checks/verify_povm_exact_qzeta7.py` or a
  `verify_povm_exact` branch in `checks/verify_lower_and_quantum.py`, extend
  `--schema`, `classify_object`, discovery and `--selftest` with:
  positive rational rank-2 control, positive cyclotomic rank-2 control,
  vectors-only control, wrong SHA, non-Hermitian effect, non-PSD effect
  (including the `ε=1e-13` rationalized perturbation), incomplete sum,
  confusable-pair overlap, rank-deficient rho, wrong sites, m=11 claim on m=2.
  All these fixtures are implemented in `test_cyclotomic_povm.py` and can be
  ported.
- Exact JSON sizes: for explicit dense effects at `m=11, r=36`, the effect
  tensor has `11·49·36·36 = 698,544` field elements (6 rational strings each),
  so use `vectors` (19,404 elements) as the primary artifact or a documented
  sparse/common-denominator encoding; gzip is allowed and covered by SHA.
- No m=11 code is claimed here. This is infrastructure only: prototype exact
  arithmetic, exact POVM checks, self-tests, and the manifest proposal.
