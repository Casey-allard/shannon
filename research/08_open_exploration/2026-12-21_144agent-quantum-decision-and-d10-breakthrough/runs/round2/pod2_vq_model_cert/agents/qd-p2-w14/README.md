# qd-p2-w14 — Spectral / cutting-inequality analysis of K_V at the round-1 SCS candidate

- **Agent:** `qd-p2-w14` (Pod 2, `pod2_vq_model_cert`, Round-2 task-42).
- **Assignment:** compute the most negative eigenvalues/eigenvectors of the
  1080×1080 (or reduced union) `K_V` at the round-1 SCS candidate, project
  them onto parameter families `old/X/E/T`, identify the minimal new-moment
  combination responsible for the `−0.042622` violation, express a clean
  linear inequality (or a few) certifying the cut, and test whether the cut
  is genuinely beyond `K_0`/old constraints and whether it is a valid
  PSD/Gram consequence or an artifact.
- **Inputs (read-only):**
  - round-1 Pod-1 SCS candidate `runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/scs_probe_x.npz`
    mapped to full 4957 variables via `reduction_map.npz` / `T` (`p=0.020405447160986193`);
  - round-1 Pod-1 old cleaned K-lift `Aord_clean.npz`, `Ared.npz`, `bord.npy`, `row_split.npz`;
  - prior w06 `clique_localizers.py` definitions;
  - Pod-1 Round-2 `VQ_MODEL_INTERFACE.md` and `model/*` (corrected 11:22/11:23
    export, `VQ_MODEL_SHA256.json`; VQ rows corrected to `A=-R`).
- **Status:** numerical diagnostics only. **No exact certificate. No
  `<1e-12`/m=11 code claim. No critical invalidity of `K_V` found.**

## 1. Validity check and critical findings

`K_V = [[L_{H²}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q²}]]` is the Gram matrix of
`{H w, V_Q w : w ∈ W}` in the Hilbert–Schmidt inner product `τ(U†V)`, with
`V_Q = Σ_{i=0}^{10} B_i(Q0)`, `B_i(Q0)=Σ_{u∈Q0} A_i^u`. It is valid for every
true protocol and does **not** assume `V_Q ⪯ H` or `L_{R_Q} ⪰ 0`. We rebuilt
it independently from the definitions in `scripts/vq_full.py` (float64) and
cross-checked against the published reduced `VQ_blocks_rowmajor.npz`
(float32).

- Full `K_V` at the round-1 SCS candidate: Hermiticity error `0.0`,
  **min eig = −0.04262229747729354**, max eig `2.6737433987`, **14 negative
  eigenvalues** below `−1e-9`.
- Full `K_0` (single-message clique `K_i(Q0)`) at the same point:
  **min eig = −1.2178646205e−17** (PSD to roundoff), max eig `1.4499`,
  0 negative eigenvalues.
- Independent full vs Pod-1 reduced spectrum (1080 eigenvalues, copies
  included): **max |diff| = 8.63e−09**, consistent with the reduced blocks
  being exported as float32. Reduced minimum eig is
  `−0.042622297525739636`; the float64 full rebuild is
  `−0.04262229747729354` (difference `4.84e−11`). Pod-1's round-1
  `vq_block_probe.json` gives `−0.042622297477293514`, matching our full
  float64 value to `4e−17`.
- **No critical invalidity** in `K_V` or its sign/index convention was found.
  The interface text in §3 quoting the reduced value as the "direct full"
  value is a `4.8e−11` float32-vs-float64 discrepancy, not a validity
  problem. The VQ export sign erratum (`A=-R`) is handled: we use
  `R x = svec(B(x))` and `R_k x` evaluations, which are valid.

## 2. Spectrum of full `K_V` at the SCS candidate

Full float64 direct spectrum (14 negative eigenvalues):

```
-4.26222975e-02, -1.44517529e-02, -9.24004374e-03, -8.72019887e-03,
-1.19534677e-03 (x2), -9.78097922e-04, -8.94418655e-04,
-6.52192043e-04 (x2), -2.18371055e-04 (x2), -2.15297066e-04,
-4.41610200e-05
```

Reduced symmetry blocks (each complex block eigenvalue repeated `copies`
times in the full 1080 spectrum; realified blocks list each complex
eigenvalue twice):

| block | complex block dim | copies | negative complex eigenvalues (unique per block) |
|---|---:|---:|---|
| `A1_triv` | 42 | 1 | −0.042622297526, −0.014451750856, −0.008720199765 |
| `A1_std` | 20 | 9 | none |
| `A2_triv` | 12 | 1 | −0.009240043531, −0.000215298549 |
| `A2_std` | 6 | 9 | none |
| `B1_triv` | 24 | 1 | −0.000894419972 |
| `B1_std` | 12 | 9 | none |
| `B2_triv` | 24 | 1 | −0.000978097511, −0.000044162121 |
| `B2_std` | 12 | 9 | none |
| `E_triv` | 48 | 2 | −0.001195347286, −0.000652193531, −0.000218372386 |
| `E_std` | 24 | 18 | none |

So there are **11 unique negative reduced modes** (3 A1_triv, 2 A2_triv, 1
B1_triv, 2 B2_triv, 3 E_triv; E_triv has copies 2, giving 14 full negative
eigenvalues). Negative eigenvectors are saved in
`outputs/arrays/eigvecs_KV_neg.npy`; full eigenvalues in
`outputs/arrays/eigvals_KV_full.npy`; full matrices in
`outputs/arrays/KV_full.npy`, `K0_full.npy`; reduced spectrum in
`outputs/spectrum_summary.json`.

## 3. Projection onto parameter families old / X / E / T

Parameter slices (full 4957 real variables): `old` `0..391`, `X` `392..411`,
`E` `412..1874`, `T` `1875..4956`.

For the most negative mode (`A1_triv`, `λ = −0.04262229747729354`), the block
and family decomposition of the quadratic form `v†K_V(x)v` is:

| family | HH block | cross `2Re(u†HA w)` | AA block | total |
|---|---:|---:|---:|---:|
| old | +9.5556e−03 | −2.6005e−02 | +1.2362e−02 | **−4.0875e−03** |
| X | +3.9814e−02 | 0 | 0 | **+3.9814e−02** |
| E | 0 | 0 | +3.3046e−02 | **+3.3046e−02** |
| T | 0 | −1.11394e−01 | 0 | **−1.11394e−01** |
| **sum** | **+4.9369e−02** | **−1.37399e−01** | **+4.5408e−02** | **−4.26223e−02** |

Key facts:

- `HH` and `AA` diagonal blocks are positive definite: min eig `HH =`
  `+6.2496e−03`, min eig `AA = +2.5893e−03`.
- The violation is a **cross-block (Schur-complement) failure**: the cross
  term `2Re(u†HA v)` is `−0.137399`, exceeding the positive diagonal cushion.
- The new **T family** (new cross moments `L_{H V_Q}` beyond old variables)
  is the dominant negative driver: `−0.111394`, about 2.6× the total
  violation. The new `X` and `E` moments contribute positive diagonal terms
  (`+0.039814`, `+0.033046`). Old variables contribute only `−0.004087`.
- Across all 11 unique reduced modes, the pattern is the same: `T` is the
  large negative term, `X` and `E` are positive, and for the non-A1 modes
  (`A2_triv`, `B1_triv`, `B2_triv`, `E_triv`) the old contribution is
  **exactly zero**; the violation there is supported entirely on new moments
  `X,E,T`.

| mode | sector | λ | old | X | E | T |
|---:|---|---:|---:|---:|---:|---:|
| 0 | A1_triv | −4.2622e−02 | −4.087e−03 | +3.981e−02 | +3.305e−02 | −1.114e−01 |
| 1 | A1_triv | −1.4452e−02 | −1.226e−02 | +4.836e−02 | +5.216e−02 | −1.027e−01 |
| 2 | A1_triv | −8.7202e−03 | −8.619e−03 | +3.448e−02 | +2.980e−02 | −6.438e−02 |
| 3 | A2_triv | −9.2400e−03 | 0 | +9.939e−03 | +4.982e−03 | −2.416e−02 |
| 4 | A2_triv | −2.1530e−04 | 0 | +5.804e−03 | +5.960e−03 | −1.198e−02 |
| 5 | B1_triv | −8.9442e−04 | 0 | +6.933e−03 | +7.473e−03 | −1.530e−02 |
| 6 | B2_triv | −9.7809e−04 | 0 | +6.691e−03 | +7.410e−03 | −1.508e−02 |
| 7 | B2_triv | −4.4162e−05 | 0 | +5.720e−03 | +5.744e−03 | −1.151e−02 |
| 8 | E_triv | −1.1953e−03 | 0 | +8.031e−03 | +8.313e−03 | −1.754e−02 |
| 9 | E_triv | −6.5219e−04 | 0 | +6.519e−03 | +6.976e−03 | −1.415e−02 |
| 10 | E_triv | −2.1837e−04 | 0 | +7.640e−03 | +7.805e−03 | −1.566e−02 |

Top individual new-moment parameter contributions in the leading cut (full
list in `outputs/minimal_cut.json`): T variables `p=4673` (−1.057e−02),
`p=4639` (−7.90e−03), `p=4799` (−7.41e−03), `p=4607` (−6.74e−03),
`p=4509` (−6.30e−03); each has negative coefficient `g_p` (e.g.
`g_4673=−51.553`, `x_4673=+2.051e−04`). The largest positive contributions
come from X (`p=394`, `+2.75e−02`; `p=402`, `+2.01e−02`) and E (`p=1512`,
`+1.63e−02`).

Counterfactual family masking of the full `K_V` matrix at the same `x`
(diagnostic only, because setting moments to zero is not a protocol point):

| mask | min eig | # neg |
|---|---:|---:|
| full | −4.2622e−02 | 14 |
| no T | −4.3427e−03 | 1 |
| no E | −4.1729e−01 | 539 |
| no X | −4.3625e−01 | 539 |
| old only | −4.2621e−01 | 2 |

Removing T alone shrinks the violation by ~10× and leaves one small mode
(`−0.00434`); removing X/E removes positive diagonal cushion and makes the
matrix much more indefinite. This confirms T is the primary new-moment family
responsible for the observed `−0.042622` violation.

## 4. Clean linear inequalities certifying the cut

For any full-space vector `v=(u;w)` in the 1080 word space,
`v† K_V(x) v ≥ 0` is a valid linear inequality in the 4957 real parameters `x`.
For the leading eigenvector `v0`, with `u,w` saved in
`outputs/arrays/eigvecs_KV_neg.npy`:

```
C_0(x) := u† L_{H²} u + 2 Re(u† L_{H V_Q} w) + w† L_{V_Q²} w
        = τ((H U + V_Q W)† (H U + V_Q W)) ≥ 0,
```

where `U,W` are the degree-≤1 word operators with coefficient vectors `u,w`.
At the SCS candidate, `C_0(x_*) = −0.04262229747729354` (full float64) and
`−0.042622297525739636` (reduced float32). This is a Gram/SOS inequality, a
valid consequence of the protocol for every protocol, and is **not** an
assumption of `V_Q ⪯ H`.

Equivalently, in the 42×42 symmetry-adapted `A1_triv` block `B_A1(x)`, the
compressed PSD inequality `B_A1(x) ⪰ 0` has leading eigenvalue `−0.0426223`
at `x_*`. For each of the 11 unique reduced negative modes we have extracted
the linear inequality vector `g_k` (length 4957) such that

```
g_k · x ≥ 0 ,        g_k · x_* = λ_k < 0.
```

The 11 gradient vectors are saved in
`outputs/arrays/inequality_gradients.npz` (keys `g_0_A1_triv_...` etc.;
ordering matches `outputs/family_projection.json`). For the leading cut
`g_0`, norms by family are `old 129.9`, `X 23.08`, `E 175.2`, `T 243.6`,
and contributions are `old −4.087e−03`, `X +3.981e−02`, `E +3.305e−02`,
`T −1.114e−01`. These are the clean scalar cuts: just one real linear
inequality per mode in the already symmetry-reduced variables, with the
largest one violating by `−0.0426223`.

## 5. Is the cut genuinely beyond `K_0`/old constraints?

At the same SCS candidate `x_*` we evaluated the full old cleaned K-lift
(`Aord_clean.npz` + `bord.npy`, row order 53 equalities, 44 inequalities,
19,496 PSD rows):

- old equalities: max `|A_eq x − b_eq| = 7.37e−18`;
- old inequalities: minimum slack `0.0`, maximum violation `0.0`;
- old 22 PSD blocks: min eig `−5.31e−05` (five weak old blocks have small SCS
  tolerance-level negatives; e.g. `old:E_triv −5.31e−05`,
  `old:A1_triv −4.14e−05`), while the full clique `K_0` blocks are PSD to
  `−1.2e−17` (clique_K block minima within `±4e−19`/roundoff) — see
  `outputs/old_constraints_audit.json`.
- `K_V` violation is `−4.26e−02`, about **800× larger** than the largest old
  block residual and ~`10^15`× the equality residual. It is not a solver
  tolerance artifact.
- Theoretically, the old `K_i(Q0)` blocks only imply the `m`-scaled sum
  bound `[[m L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]] ⪰ 0`, whose Schur
  complement gives `L_{V_Q²} ⪰ (1/m) L_{H V_Q}† L_{H²}^{-1} L_{H V_Q}`;
  `K_V` gives the `m`-times stronger bound (Pod-1 interface §2). The SCS
  candidate satisfies `K_0` and equalities/inequalities to tolerance while
  violating `K_V` by `0.0426`, confirming the cut is genuinely beyond the
  old constraints. (No old-only linear-objective SDP was completed before
  wrap-up; the direct old-constraint audit above is the numerical support,
  not an exact certificate.)

## 6. Is it a valid consequence or an artifact?

- **Valid consequence:** `K_V` is a Gram matrix of `{H w, V_Q w}` in the
  tracial inner product, hence PSD for every protocol; every `g_k·x ≥ 0` is
  a valid linear Cauchy–Schwarz/PSD-submatrix consequence. No invalid
  `R_Q ⪰ 0` or `V_Q ⪯ H` assumption is used.
- **Not a trivial pairwise/2×2 artifact:** over all 540×540 word pairs, the
  largest single-word Cauchy–Schwarz ratio
  `|L_{H V_Q}[w_i,w_j]|² / (L_{H²}[w_i,w_i] L_{V_Q²}[w_j,w_j])` is
  `0.898527 < 1` at `i=j=0` (word `1`), with determinant `+0.091014 > 0`.
  No individual 2×2 principal word submatrix is indefinite. In the
  symmetry-adapted `A1_triv` block the top-5 principal compression is still
  positive (`+4.22e−03`), while top-6 becomes `−4.98e−03`, top-12
  `−2.42e−02`, and the full 42×42 block `−4.26e−02`. The violation is a
  collective multi-word coherence/PSD-block effect, not a numerical artifact
  or a single pair.
- **Numerical robustness:** full float64 rebuild (`−0.04262229748`) agrees
  with Pod-1's independent reduced export (`−0.04262229753`) to `5e−11`,
  with direct round-1 probe to `4e−17`; it is stable to sign/index checks and
  far above SCS/roundoff levels.

## 7. Files

All paths below are under this agent directory
`runs/round2/pod2_vq_model_cert/agents/qd-p2-w14/`:

- `scripts/vq_full.py` — independent full-space `K_V`/`K_0` rebuild from the
  definitions (word basis, old/X/E/T maps, orbit counting).
- `scripts/build_and_spectrum.py` — full 1080×1080 spectrum + reduced-block
  cross-check (writes `outputs/spectrum_summary.json`, arrays).
- `scripts/family_projection.py` — old/X/E/T projection for all 14 full
  negative modes and 11 reduced gradient cuts (writes
  `outputs/family_projection.json`, `outputs/arrays/inequality_gradients.npz`).
- `scripts/cut_geometry.py` — block/family split, 2×2 Cauchy–Schwarz scan,
  principal submatrices, masked-family minima (writes `outputs/cut_geometry.json`).
- `scripts/minimal_cut.py` — per-parameter contributions, A1_triv complex
  eigenvector in symmetry basis (writes `outputs/minimal_cut.json`).
- `scripts/old_constraints_audit.py` — old PSD/inequality/equality residuals
  at the SCS candidate (writes `outputs/old_constraints_audit.json`).
- `outputs/arrays/KV_full.npy`, `K0_full.npy` — full 1080×1080 complex
  matrices at `x_*`);
  `eigvals_KV_full.npy`, `eigvecs_KV_neg.npy`, `eigvals_K0_full.npy`;
  `inequality_gradients.npz`; `x_full_scs.npy`;
  `VQ_reduced_eigs.npz`.
- JSON outputs: `spectrum_summary.json`, `family_projection.json`,
  `cut_geometry.json`, `minimal_cut.json`, `old_constraints_audit.json`.
- Logs: `outputs/logs/*.log` (all runs under
  `CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).

## 8. Honest limitations

- All results are numerical diagnostics; no exact rational Farkas
  certificate, no exact `K_V` certificate, and no m=11 code claim are made.
- The old point `x_*` is an SCS approximate primal (old weak blocks violate
  by at most `5.3e−5`); an old-only linear SDP / exact old-feasible point
  certifying `inf_old g·x < 0` was not completed before wrap-up. The
  `K_0`/equality/inequality audit and the theoretical `m`-factor Schur
  complement argument are the evidence that the cut is beyond old
  constraints.
- The exact root cause `T`-family parameter contributions are reported at
  the level of symmetry-reduced moments; decoding every top `T` parameter
  into individual raw orbit moments was not attempted beyond
  `minimal_cut.json`.
- Reproduce with the pinned Python; outputs were produced with single/four
  thread BLAS and no `__pycache__`/binaries; no other new pods' outputs were
  read.
