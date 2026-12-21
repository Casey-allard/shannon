# MODEL_BINDING_AUDIT — corrected C7⊠² V_Q degree-4 rational_farkas system ↔ Lean `RFSystem`

**Agent:** `qd-p5-w19` (Pod 5, Round 2, task-45). **Scope:** `runs/round2/pod5_lean_round2/agents/qd-p5-w19/` (read-only audit of Pod 1 artifacts).
**Audit script:** `model_binding_audit.py` (re-runnable, deterministic, stdlib only).
**Machine-readable report:** `model_binding_audit.json` — **50 checks, 0 failures, ok = true**.
**Status: READINESS / DIAGNOSTIC ONLY. No exclusion certificate exists in the audited package; no pre-fix certificate claim is made.**

## 1. Target artifacts audited (read-only)

Package `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w10/outputs/vq_exact_package/`
(Pod 1's exact rational Pod-6 `rational_farkas` system for the **corrected** V_Q model,
sign erratum applied: PSD rows `A = −R`, slack `b − A x = +svec(B_k(x))`):

| file | sha256 (exact on-disk bytes) |
|---|---|
| `vq_system.json` | `8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3` |
| `system_hashes.json` | `fca3d689c03f17b3f711cc98e489da446a8e9453775d7e94062d1c448fdfac1e` |
| `binding.json` | `01b4c6cd9ed352b4c0d0c56549f4bb0168c7e38251e4dcdb185d3579577ec5a3` |
| `rational_farkas_manifest.json` | `292bafbe2afde37263036a55189c007cc43d6954142b77700c9b0663b846aaf7` |
| `VQ_BINDING.md` | `f3f796e73f7b0dc2addaa18d1ed9777cc8a413015294bd1ba664924fe89fda75` |
| `build_report.json` | `68f55fbb8257d5b517058862a505257a75ce4f5e118cc38814e6b012b5ac1dae` |
| `model/VQ_MODEL_SHA256.json` | `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` |
| `model/VQ_exact_rational_SHA256.json` | `784c7ece86cfe7ac0e9f6a327c8b9e5e88b4871d65ad4f284433dd889a59e17a` |
| `checks/verify_rational_farkas.py` (v1.1.0 used at build) | `51f6f137dc1974f7063f11b9d2bbcaa864644b29245717156ae4b99860cd6886` |

Canonical system hashes (recomputed from the parsed system with the verifier's
`canonical_json` = `json.dumps(sort_keys=True, separators=(',',':'), ensure_ascii=True)`):

| canonical hash | value |
|---|---|
| `system_sha256` (also raw file sha256) | `8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3` |
| `blocks_sha256` | `c305aea9eb7361ae3b61ff0ad1267979a258655536c8f41cf0076dd06460d73e` |
| `equations_sha256` | `1e51b08769a6729f8e19e9b3e39dc11cdf1e067988189d78da3b0170406d8d3a` |

All three agree with `system_hashes.json`, `binding.json` and the `--hash-system` CLI.
The corrected float-model hash record `model/VQ_MODEL_SHA256.json` has sha256
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` (prefix `ab7f1a54…`, as recorded in
`VQ_MODEL_INTERFACE.md`). Pre-fix hash prefixes `d31132f7…`, `e856cdd3…`, `ff7e1246…`
are **rejected**: the audit checks that none of them appears as a currently accepted
system/model hash (`model_binding_audit.json`: `pre_fix_hash_prefixes_rejected`).

## 2. Shape of Pod 1's planned `rational_farkas` system (verified counts)

| item | count / value | audit source |
|---|---:|---|
| primal VQ variables `x` | 4957 | `VQ_MODEL_SHA256.json` `n_vars` |
| PSD blocks `X_b` total | 76 | `vq_system.json` |
| — dual slack blocks `Y_k` (sizes) | 32 | `[42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]` |
| — max dual slack block size | 96 | `blocks.max_size_96` |
| — 1×1 `lambda_j` inequality blocks | 44 | `blocks.lambda_all_1x1` |
| free variables `y_eq` | 749 (sparse, total nnz 12864) | `free.*` |
| equations `L` | 4958 = 4957 stationarity + 1 normalisation | `shape.L_equations_4958`, `rhs.*` |

The 32 `Y_k` names are `Y_<label>` with labels
`old:* (12) + clique_K:* (10) + VQ:* (10)` = the corrected V_Q model order; their
sizes equal the corrected float dims `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]`.
The 44 λ blocks are `lambda_000 … lambda_043` of size 1. The 749 free variables are
`y_eq_000 … y_eq_748`, all sparse-encoded with indices in `[0, 4958)`.
`rational_farkas_manifest.json` is `manifest_kind: rational_farkas`,
`claim_type: diagnostic`, `certificate.kind: feasibility_primal` with **empty**
blocks/certificate; `pod6_verifier_report.json` is `null`. **No exclusion certificate
is present or claimed.**

## 3. Mapping to Lean `Pod5.RFSystem` (Rational Farkas system form)

`structure Pod5.RFSystem (K) [Add K] [Zero K] [Mul K] (B V L : Nat)` has fields
`n : Fin B → Nat`, `C : (b) → Fin L → Mat K (n b)`, `F : Fin V → Fin L → K`,
`rhs : Fin L → K`, and the system equations (verifier `system` semantics):

```
Σ_{b : Fin B} <C b k, X b> + Σ_{v : Fin V} F v k * z v = rhs k      (k : Fin L)
```

where `<C, X> = tracePair C X = Σ_{i,j} C_{i,j} X_{i,j}`.

| `verify_rational_farkas.py` system JSON | Lean `RFSystem` |
|---|---|
| `psd_blocks` (76: 32 `Y_k` + 44 `lambda_j` 1×1) | `B = 76`, `n : Fin 76 → Nat` = sizes |
| `psd_blocks[b].constraint_coeffs[k]` (symmetric rational matrix) | `C b k : Mat K (n b)` |
| `free_variables` (749 sparse `y_eq_r`) | `V = 749`, `F : Fin 749 → Fin L → K` |
| `rhs` (length 4958) | `rhs : Fin 4958 → K` |
| `equations k = 0..4957` | `Fin L`, `L = 4958` |

Pod 1's concrete values: `B = 76`, `V = 749`, `L = 4958`;
equations `k = 0..4956` are the 4957 stationarity equations
`−Σ_k <S_{i,k}, Y_k>_F + Σ_j A_ineq[j,i] λ_j + Σ_r A_eq[r,i] y_r = 0`;
equation `k = 4957` is the normalisation
`−Σ_k <S0_k, Y_k>_F − Σ_j b_ineq[j] λ_j − Σ_r b_eq[r] y_r = −D = rhs_last`.
In the shipped diagnostic template `rhs = [0]*4957 + ["1"]`; with a valid dual the
builder sets `rhs_last = −D > 0`.

### 3.1 Verifier certificate semantics → Lean theorems

* **Native `certificate.kind = infeasibility_farkas`**
  (`claim_type: exclusion_certificate`): certificate `y : Fin L → K` with
  `S_b(y) := Σ_k y_k C_{b,k}` Gram-PSD (`Pod5.IsGramPSD (P.slack y b)`),
  free-variable stationarity `Σ_k y_k F_{v,k} = 0`, and `Σ_k y_k rhs_k < 0`.
  This is exactly `Pod5.RFSystem.FarkasCert P y`, and
  `Pod5.rational_farkas_infeasible P y hy : ¬ ∃ X z, P.Feasible X z`.
  Supporting identities: `tracePair_slack_eq` (`<S_b(y), X_b> = Σ_k y_k <C_{b,k}, X_b>`)
  and `farkas_sum_identity` (`Σ_b <S_b(y), X_b> = Σ_k y_k rhs_k` on feasible points).
  `not_feasible_and_farkas` states a feasible point and a Farkas certificate cannot coexist.
* **`certificate.kind = feasibility_primal`** (`claim_type: feasibility_certificate`):
  rational PSD blocks `X b` and free values `z v` satisfying every equation —
  exactly `Pod5.RFSystem.Feasible P X z`. The Lean predicate uses the semantic
  quadratic-form PSD predicate `Pod5.IsPSD` for the feasible blocks (the verifier
  checks PSD of rational blocks exactly by Gaussian elimination); the dual
  certificate side uses the explicit Gram factorization `Pod5.IsGramPSD`
  (the kernel-checkable form of "`S_b(y)` is PSD"; `psd_factors` weights/vectors or
  `L diag(D) Lᵀ` provide such factors).

### 3.2 Pod 1's shipped encoding (important honesty note)

Pod 1's `vq_system.json` is the **dual-feasibility encoding**
(`encoding: dual_feasibility_feasibility_primal`): its PSD blocks are the dual
slacks `Y_k` and the 1×1 `λ_j`, its free variables are the equality multipliers
`y_eq`, and its normalisation equation has `rhs_last = −D > 0`. A feasible point
of this system is exactly a Farkas witness for the original V_Q-strengthened
m=11 primal SDP (`Y_k ⪰ 0`, `λ ≥ 0`, stationarity, `D < 0`), proving the primal
infrastructure/model infeasible — i.e. it is packaged as a `feasibility_primal`
(`feasibility_certificate`) claim, not as a native `infeasibility_farkas`
exclusion certificate for the system itself. `RFSystem.Feasible` is the Lean
predicate for that certificate; `RFSystem.FarkasCert` + `rational_farkas_infeasible`
is the native `infeasibility_farkas` semantics. The independent Pod 6 audit
owns acceptance of either encoding.

**Current state:** no rational dual (`y`, `λ`, `Y_k`) exists for the corrected
V_Q model at this time; the shipped manifest is diagnostic/empty. The Lean
module and the audit script are readiness infrastructure; they certify nothing
about `α*(C7⊠2)` until a certificate is supplied and the Lean hypotheses are
discharged (module `IsGramPSD` factors + rational equations).

## 4. Reproduction

```bash
cd runs/round2/pod5_lean_round2/agents/qd-p5-w19
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error model_binding_audit.py
/opt/homebrew/bin/lean qd-p5-w19.lean > compile.log 2>&1
```

The script reads only the existing Pod 1 package/model (read-only), recomputes
all hashes from on-disk bytes/canonical objects, and writes
`model_binding_audit.json`. It returns exit 0 iff all 50 checks pass
(currently 50/50).

## 5. Open caveat for any future certificate (w06 vs w10 RHS/normalisation convention)

The audit above pins the exact bytes/hashes and shape of `qd-p1-w10`'s
**diagnostic** package as shipped. It does not assert that this template is
already the right normalised system for a real certificate. `qd-p1-w06`
(`agents/qd-p1-w06/outputs/ALIGNMENT_NOTE_w10.md`) flags that the packaged
stationarity rows have RHS `0` and the last (tau) row has `rhs_last > 0`,
requiring `D < 0`; yet for the corrected VQ model `b_ineq >= 0` (only
`b_ineq[1]=1`), `S0 >= 0` (only `old:M2_triv (0,0)=1`), `lambda >= 0`,
`Y_k >= 0`, so `D >= 0` always — the packaged dual-feasibility system would
be infeasible for every PSD certificate and can never yield
`accepted=true`. The homogenised exclusion needs the normalisation
`p = x_0 = 1` coupled via `y_N = -1`: stationarity RHS `c = e_p` (i.e.
`rhs = [1,0,...,0]`), last row RHS `0`, objective carried by `y_N < 0`.
Any future `rational_farkas` package must reconcile this convention and
recompute its canonical hashes before a Lean certificate is instantiated.
`Pod5.RFSystem` is convention-agnostic (arbitrary `rhs`, `L`), so the Lean
system-form semantics covers the reconciled system unchanged; the hash
pinning and 50/50 audit in this directory refer to the existing diagnostic
w10 package only.
