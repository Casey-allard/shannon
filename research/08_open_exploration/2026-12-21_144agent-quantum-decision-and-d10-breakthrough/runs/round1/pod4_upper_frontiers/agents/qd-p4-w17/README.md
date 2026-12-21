# qd-p4-w17 — Polynomial method on `C7^⊠3`: exact rank / Fourier no-go

**Agent:** `qd-p4-w17` (Pod 4 upper frontiers, Round 1)
**Object:** `C7^⊠3 = Cay(F_7^3, S^3\{0})`, `S={0,1,6}` (343 vertices)
**Verdict:** **KILLED / NO-GO** (exact arithmetic; no new bound below the closed
`5^3=125` scalar floor; no asymptotic certificate; no live candidate)

## 1. What was computed

For any field `F` of characteristic `p` and any function `f: F_7^3 → F` supported in
`S^3={0,1,6}^3` with `f(0) ≠ 0`, define the translate (convolution) matrix

```
M_f[a,b] = f(a - b)        a,b ∈ F_7^3      (343 × 343)
```

If `A` is an independent set in `C7^⊠3`, then for distinct `a,b ∈ A`,
`a-b ∉ S^3`? No: independence means `a-b ∉ S^3\{0}`; hence `f(a-b)=0` and
`M_f|_A = diag(f(0))`, which is invertible. Therefore

```
|A| ≤ rank_F(M_f)        for every valid (F,f).
```

This is the Croot–Lev–Pach–Tao matrix bound with the monomial-counting inequality
replaced by the **exact rank** (computed by float-free modular Gaussian elimination).

### Exact results (`outputs/final_exact_output.json`, runtime 11.7 s)

| Check | Exact result |
|---|---|
| `d=1` exhaustive over all `f: F_7→F_7`, `f(0)≠0` (294 functions) | min rank **5**; histogram `{5:6, 6:36, 7:252}`; minimizers are the 6 scalar multiples of `(1,3,3)` = `h(t)=t^4+t^2+1` |
| `d=2`, `(C_2)^2 ⋊ S_2`-symmetric subspace exhaustive (294 functions) | min rank **25**; histogram `{25:6, 36:36, 49:252}`; minimizers are the factorized `h⊗h` |
| `d=3`, factorized `f(t)=h(t_1)h(t_2)h(t_3)` over `F_7` | rank **125 = 5^3** |
| same `F_7`-valued matrix reduced mod `p` | `F_2,F_3,F_5,F_11`: rank 295; `F_13`: 282; `F_7`: 125 — no char-`p` drop |
| `d=3`, 10 structured symmetric points `(a_0,a_1,a_2,a_3)` | only `(1,3,2,6)` (= factorized) gives 125; the other 9 give 343 |
| `d=3`, 12 random full-space `f` (seed 20261221) | ranks `{294:2, 343:10}`; min 294 (probe only, not exhaustive) |

### Two-sided exact statement

* **Upper bound (valid, finite-d):** `α(C7^⊠3) ≤ 125` via the factorized `f` over `F_7`.
  `125` is a valid but **weak** bound: certified `α(C7^⊠3)=33`, `θ(C7)^3 = 36.517283269…`,
  and certified baseline `3.2588407547461085^3 = 34.609029157…`.
  So `33 < 34.609 < 36.517 < 42.875 < 125`: the polynomial bound does **not** improve
  any known ceiling, and does not beat `θ^3` or the baseline cube.
* **No-go theorem over other `F_p` (`p≠7`):** for **every** valid `f: F_7^3→F_p` over
  `F_p` with `p≠7` (including extension-field eigenvalues),
  `rank_{F_p}(M_f) ≥ (7-2)^3 = 125`.
  Proof: over `K=F_p(ζ_7)`, `M_f` is diagonalised by the Fourier transform; the
  eigenvalues are `Σ_{t∈S^3} f(t) ζ^{χ·t}`. After multiplying by `z_1z_2z_3`
  (`z_i=ζ^{χ_i}`), this is a nonzero polynomial of individual degrees `≤2` on the
  7×7×7 grid `μ_7^3`. Alon–Füredi / Combinatorial Nullstellensatz gives at least
  `(7-2)^3 = 125` nonzeros. So changing the coefficient field `F_p` cannot break the
  `5^3` barrier.
* **Char 7 caveat (honest):** over `F_7` we have an achieved rank 125, exhaustive
  minima `5,25` in `d=1` and the symmetric `d=2` subspace, and no smaller rank in the
  non-exhaustive `d=3` scans. We do **not** claim a proof that every `f` over `F_7`
  has rank `≥125` (only `≥33` follows from the certified 33-code); full exhaustive
  `d=3` over `7^26` projective functions was not run.

## 2. Closed lanes screened / assumption broken

Closed lanes that were **not** re-run: Bucket 11 (F_7 reduced-ring CLP degree 10 /
single-copy slice rank), Bucket 30 (Hasse-multiplicity CLP/CNS, `p1b-w3`), Bucket 2/16
(fractional Haemers for the bivariate/matrix lift), Bucket 27 (fixed-level Lasserre).

**Assumption genuinely broken:** the closed scalar certificate is a reduced
`F_7`-polynomial/downset translate bound (`5^d`). We dropped (i) the `F_7` coefficient
field (arbitrary `F_p`) and (ii) the monomial-downset counting (exact rank / Fourier
footprint of arbitrary, not necessarily factorized, `f`). Result: the `5^3=125` floor
survives both changes over `p≠7` (proved) and over `F_7` (achieved; no smaller found).

**Multi-copy/asymmetric follow-ups:**
* `k=2` (bivariate) fitting matrix `P(x,y)` on `C7^3`: rank `≥ H_f(C7)^3 = 3.5^3 = 42.875`
  (Bucket 2/16 multiplicativity) — already `> θ^3`.
* `k=3` fitting tensor at `d=1`: prior exact `D_min=10`, min support count 5
  (`p1b-w3`), so its tensor lift is `≥5^d`; no sub-`θ` rate.
* Hasse jets: reduced order `s≥2` forces `P=0` (`4s>6`), formal jets `≥5^d` (`p1b-w3`).
* Any rank bound on `α(C7^3)` is automatically `≥33` (the 33-code restricts `M_f` to a
  nonzero diagonal). No contradiction arises with the computed 125.

## 3. Verdict details

| Question | Answer |
|---|---|
| New finite-d upper bound on `α(C7^3)`? | Valid bound `≤125` (rank of factorized `f`), but **weaker** than certified `α=33`, `θ^3`, and baseline cube. Not a record. |
| Asymptotic certificate? | **No.** Tensor powers of the factorized rank bound give `5^d` (rate 5) `> θ=3.317667`. The `p≠7` Fourier theorem also forces rate `≥5`. |
| Beats `θ^3=36.517283`? | No (`125 > 42.875 > 36.517`). |
| Beats `3.25884^3=34.609029`? | No. |
| Matches `α=33`? | No; `125` is strictly weaker (only `≥33` is forced). |
| Kill or live? | **KILLED / no-go.** |

## 4. Files

* [`scripts/final_poly_method.py`](scripts/final_poly_method.py) — deterministic exact runner (`python -B -W error`, int64 mod-`p` elimination; 11.7 s).
* [`scripts/explore_char7_rank.py`](scripts/explore_char7_rank.py) — shared exact `rank_mod` / `build_matrix` helpers + exploratory symmetric scans (optional `FULL=1` d=2 full scan is expensive and was not part of the final capture).
* [`outputs/final_exact_output.json`](outputs/final_exact_output.json), [`outputs/final_stdout.txt`](outputs/final_stdout.txt), `outputs/final_stderr.txt` (empty) — captured exact run.
* [`outputs/core_exact.json`](outputs/core_exact.json) — earlier capture of the same d=1/d=2/cross-prime numbers.
* [`notes/proof_and_scope.md`](notes/proof_and_scope.md) — proofs, caveats, prior-art pointers.
* [`submission.json`](submission.json) — machine-readable verdict.

## 5. Limitations

* Full exhaustive `d=3` minimization over `F_7` not performed; char-7 `min=125` is
  supported by exhaustive `d=1`, exhaustive symmetric `d=2`, structured/random `d=3`,
  not a proof. Only `p≠7` has the complete `≥125` theorem.
* The brief-round display `θ^3=36.517666` differs from direct evaluation
  `θ^3=36.51728326918374` in the 4th decimal; all comparisons are unaffected.
* `α(C7^3)=33` is cited as the certified repository value, not re-proved here.
* No asymptotic spectrum / non-Lovász quantum-functional claims are made.
