# qd-p5-w18 — exact rational Cholesky / LDL and Gram PSD certificate checker (Lean 4.32.2)

**Result: COMPLETE (kernel-certified).** `qd-p5-w18.lean` is a standalone
`Init`-only Lean 4.32.2 module implementing executable `Bool`-valued exact
rational certificate checkers and proving their soundness.  The strict
v1.1.0 `lean_manifest.json` is accepted by the pinned verifier
(`ok: true`, `accepted: true`, `status: verified`, 324/324 checks, with
independent `--rerun-lean` replay).

## What is checked (all arithmetic exact over `Rat`)

`Pod5.checkLDL n A L D : Bool` accepts an `n × n` rational matrix `A` with
rational lower-triangular factor `L` and rational diagonal `D` iff

1. `A` is symmetric entrywise (`checkSymm`);
2. `L i j = 0` for all `i < j` (`checkLower`);
3. `0 ≤ D k` for every `k` (`checkDiagNonneg`);
4. `A i j = Σ_k L i k * D k * L j k` entrywise (`checkLDLFactor`).

`Pod5.checkGram m n A B : Bool` is the optional-diagonal Gram mode: it accepts
an `n × n` rational `A` with an arbitrary rectangular rational factor
`B : Fin m → Fin n → Rat` iff `A` is symmetric and
`A i j = Σ_k B k i * B k j` (`A = Bᵀ B`).

The checkers are **complete decision procedures for the certificate
conditions** (`checkLDL_iff`, `checkGram_iff`), not just sound one-sided
checkers.

## Soundness theorems

```lean
def qf (n : Nat) (A : Mat n) (x : Vec n) : Rat :=
  lsum (idx n) (fun i => lsum (idx n) (fun j => x i * A i j * x j))

def PSD (n : Nat) (A : Mat n) : Prop := ∀ x : Vec n, 0 ≤ qf n A x

theorem checkLDL_sound {n} {A L : Mat n} {D : Vec n}
    (h : checkLDL n A L D = true) : PSD n A

theorem checkGram_sound {m n} {A : Mat n} {B : Fin m → Fin n → Rat}
    (h : checkGram m n A B = true) : PSD n A
```

The mathematical core is proved for **arbitrary size `n`** by exact finite-sum
algebra over `Rat` (our own structurally recursive `lsum`, since `Init` has no
big-operator library):

* `qf_ldl` : `xᵀ (L D Lᵀ) x = Σ_k D_k * (Σ_i L_i k x_i) * (Σ_j L_j k x_j)`
  for every `x` and every rational `L`, `D` (no square roots, no approximation);
* `qf_gram` : `xᵀ (Bᵀ B) x = Σ_k (Σ_i B_k i x_i) * (Σ_j B_k j x_j)`;
* `ldl_psd` : any rational `L D Lᵀ` with `D ≥ 0` is `PSD` for arbitrary `L`
  (triangularity is checked as a certificate condition but is not needed for
  the sum-of-squares argument);
* `gram_psd` : any rational Gram matrix `Bᵀ B` (any rectangular `m × n`
  rational `B`) is `PSD`;
* `checkLDL_self` / `checkGram_self` : every lower-triangular rational `L` with
  nonnegative rational `D`, and every rational `B`, yields a certificate that
  the checker accepts for its induced matrix `L D Lᵀ` / `Bᵀ B`.

Because `n` (and `m`) are arbitrary, the same kernel theorem applies to
rationalizations of general PSD dual matrices from Pod 1 / Pod 2 (e.g. a
rational LDL/Gram factorization of a symmetry-reduced NPA or Farkas block of
any size); the producer only needs to supply the exact rational `(L, D)` or
`B` witness.

## Kernel-evaluated concrete examples (`decide +kernel`)

Every example below is a closed `Bool` equality checked by kernel reduction
(no `native_decide`, no `#eval`).

| Example | Statement | Result |
|---|---|---|
| `ex_identity_check` | `checkLDL 2 I₂ I₂ (1,1)` | `true` |
| `ex_identity_psd` | `PSD 2 I₂` | soundness corollary |
| `ex_nontrivial_check` | `A=[[2,1],[1,2]]`, `L=[[1,0],[1/2,1]]`, `D=(2,3/2)` | `true` |
| `ex_nontrivial_psd` | `PSD 2 [[2,1],[1,2]]` | soundness corollary |
| `ex_general3_check` | non-diagonal 3×3 rational PSD with `L=[[1,0,0],[1/2,1,0],[0,1/4,1]]`, `D=(4,4,11/4)` | `true` |
| `ex_general3_psd` | `PSD 3 [[4,2,0],[2,5,1],[0,1,3]]` | soundness corollary |
| `ex_general4_check` | 4×4 **singular** rational PSD, `L` non-diagonal lower-triangular, `D=(1,0,3,4)` (rank 3 boundary) | `true` |
| `ex_general4_psd` | `PSD 4` of that matrix | soundness corollary |
| `ex_gram_check` | rectangular 3×2 rational `B` with `Bᵀ B=[[2,1],[1,2]]` | `true` |
| `ex_gram_psd` | `PSD 2 [[2,1],[1,2]]` via `checkGram_sound` | soundness corollary |
| `ex_bad_factor_check` | `A=[[1,2],[2,1]]`, `L=I`, `D=(1,1)` fails factorization | `false` |
| `ex_bad_not_psd` | `¬ PSD 2 [[1,2],[2,1]]` (witness `x=(1,-1)`, `xᵀAx=-2`) | proved |
| `ex_negative_diag_check` | `A=diag(1,-1)`, `L=I`, `D=(1,-1)` rejected | `false` |
| `ex_negative_diag_factor` | its factorization part holds | `true` |
| `ex_negative_diag_nonneg` | the nonnegativity check is the rejecting part | `false` |

Note on `decide +kernel`: core `Rat.add`/`Rat.mul` are `[irreducible]`, so
plain `decide` (instance transparency) gets stuck on concrete rational
arithmetic; `decide +kernel` performs the same closed evaluation by full
kernel reduction.  This is not `native_decide` and introduces no trusted code.

## Evidence / reproducibility

From this directory:

```sh
/opt/homebrew/bin/lean qd-p5-w18.lean > compile.log 2>&1   # exit 0, ~3 s
cp compile.log axioms.log
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_manifest.py
```

Independent verifier (from the campaign root):

```sh
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w18/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round1/pod5_lean/agents/qd-p5-w18/verifier_result.json
```

Result: `ok: true`, `accepted_as_certificate: 1`, `checked: 1`, `passed: 1`,
`failed: 0`, all 324 checks `ok`.  The replay is with the pinned Lean 4.32.2,
`--trust=0`, and shows every one of the **76 declarations** printed with
`#print axioms` and matching the captured log.

* `qd-p5-w18.lean` — 30,518 bytes, sha256
  `bb2bd10f0a31c6f19fc1fc4c57192d1775160ac876151b21b465e79c6ec567b8`.
* Axiom union over all 76 declarations: `{propext, Classical.choice,
  Quot.sound}` (51 declarations use all three; 13 use `{propext, Quot.sound}`;
  12 use none).  Zero disallowed axioms, zero `sorry`/`admit`, zero
  `native_decide`, zero `#eval`, imports only `Init` and `Init.Omega`.
* `compile.log` / `axioms.log` — full `#print axioms` output for all 76
  declarations (identical, sha256
  `944fa947168e8a49ee5194f960b6af0bd00811c89c37f9eaea4c7b25f43765e2`).
* `lean_manifest.json` — strict v1.1.0 `lean_module` manifest (sha256
  `84ce33325b7af4d2edc15df9a29c2da335ad5e3041f1c35fc5f3c01cdfd08b21`).
* `verifier_result.json` / `verifier_stdout.txt` — pinned verifier output.

## Honest scope / blockers

* This module certifies the **verifier** direction: a supplied exact rational
  LDL or Gram factor implies rational PSD.  It does not implement or prove a
  producer algorithm that computes a rational LDL factorization from an
  arbitrary rational PSD matrix; constructing the exact rational witness
  `(A, L, D)` or `(A, B)` remains the external rationalization step (Pod 1 /
  Pod 2).  The offered completeness direction is for canonical constructed
  certificates (`checkLDL_self`, `checkGram_self`) and for the checker
  specifications (`checkLDL_iff`, `checkGram_iff`).
* `PSD` is rational PSD (`∀ x : Fin n → Rat, 0 ≤ xᵀ A x`), exactly as assigned.
  No claim is made about real eigenvectors, floating-point residuals, or any
  of Pod 1/2's SDP numbers; this is infrastructure for them.
* No blockers: the assigned deliverable compiled and passed the strict v1.1.0
  verifier with replay.
