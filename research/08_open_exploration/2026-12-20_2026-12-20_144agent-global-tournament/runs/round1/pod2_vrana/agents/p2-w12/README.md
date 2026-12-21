# `p2-w12` — `asymmetric_norms` (Pod 2, `pod2-vrana`)

**Mission.** Search non-self-dual operator/Banach tensor-norm dual families on E-fitting matrices
(`M_vv = 1`, `M_uv = 0` on non-edges) outside the closed buckets: Schatten-`p`/`ℓ_p`-Bessel (13),
asymmetric `ℓ_p→ℓ_q`/biorthogonal Lovász (15), non-convex Schatten quasi-norm (23), non-self-dual
cone-Bessel (24), GL-invariant/Haemers (2), Banach operator-norm extensions (4).

**Verdict.** All six submitted candidates are killed by the shared gate
(`GATE_VERSION = 2026-12-20-v6`, current `checks/verify_candidate.py`). No candidate survives.
No corridor movement; no claim about `Θ(C7)`.

## Candidate ledger (all 14 v5/v6 keys computed; all `gate_passed = false`)

| Candidate id | Family / closed assumption broken | `C5` | `C7` | `Cbar7` | `C5_sq` | `C7_sq` | `C7×Cbar7` | v6 failed checks |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `P2-W12-HYPERBOLIC-PENCIL-KILL` | Non-Hermitian real-spectrum hyperbolic fitting-matrix lock; breaks PSD/Hermitian (3) and cubic Gårding concavity (6) | 2.236067977 | 3.317667207 | 2.109916264 | 5.0 | 11.006915699 | 7.0 | `gate0.known_lower_bound.P3`, `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta` |
| `P2-W12-TWOSIDED-FACTOR-NUCLEAR` | Two-sided Schatten `(p,q)` factorization with distinct conjugate exponents; breaks single-norm Bucket 15/23 | 5.0 | 7.0 | 7.0 | 25.0 | 49.0 | 49.0 | `gate0.monotonicity.Cbar7_le_C5`, `gate3.C7_below_vartheta` |
| `P2-W12-EIGSCHATTEN-CIRC` | Eigenvalue-Schatten `Σ|λ_i|^{1/4}` (non-Hermitian spectral quantity), not singular-value Schatten | 3.391441199 | 5.349435785 | 3.664918852 | 11.501873403 | 28.616463221 | 19.605248058 | `gate0.monotonicity.Cbar7_le_C5`, `gate3.C7_below_vartheta` |
| `P2-W12-WEAKSCHATTEN-CIRC` | Weak-Lorentz/Schatten `max_i i σ_i^{1/2}` with non-self-dual dual | 3.038133125 | 4.127304168 | 3.120276476 | 14.114407255 | 25.211266754 | 20.173763567 | `gate0.monotonicity.Cbar7_le_C5`, `gate1.submultiplicative.{C5_sq,C7_sq,C7_x_Cbar7}`, `gate3.C7_below_vartheta` |
| `P2-W12-CUTNORM-CIRC` | Cut norm `‖M‖_{∞→1}` (new endpoint `(∞,1)`, dual projective/row-`ℓ1` gauge) | 5.0 | 7.0 | 7.0 | 25.0 | 49.0 | 49.0 | `gate0.monotonicity.Cbar7_le_C5`, `gate3.C7_below_vartheta` |
| `P2-W12-DIAGSIM-SCHATTEN-CIRC` | Non-symmetric two-sided diagonal-similarity handle `‖D M D^{-1}‖_{S_p}^p`, `p=1/4` | 3.392674352 | 5.350724890 | 7.0 | 11.510239255 | 28.630256849 | 37.455074231 | `gate0.monotonicity.Cbar7_le_C5`, `gate3.C7_below_vartheta` |

All 14 required keys (`Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Pet, C5, C7, Cbar7, C5_sq, C7_sq,
C7_x_Cbar7`) are emitted by every `evaluate.py`; the five extra validity keys are:
`P3,C4,P6,C9,Pet` = `(2.189307392, 3.189207115, 4.826724516, 7.260940206, 6.454127453)` for
EIGSCHATTEN; `(2.0, 3.0, 3.394112550, 5.217951596, 6.030226892)` for WEAKSCHATTEN;
`(3.0, 4.0, 6.0, 9.0, 10.0)` for CUTNORM, DIAGSIM and TWOSIDED; and
`(1.5, 2.0, 3.0, 4.360089581, 4.0)` for HYPERBOLIC (P3 validity fails: `1.5 < 2`).

## What is proved / what is only numerical

- **Proved (written, checked by evaluator):**
  - `ν_{p,q}(M)=inf_{M=UV^T}‖U‖_{S_p}‖V‖_{S_q} = ‖M‖_*` for conjugate `1/p+1/q=1`
    (Schatten Hölder + singular-value splitting `U=U0Σ^{1/p}`, `V=V0Σ^{1/q}`), so on E-fitting
    matrices `ν ≥ |Tr M| = |V|`, attained by `I`; hence the two-sided family is the trivial
    `φ(G)=|V|` and Gate 3 fails at `C7=7`.
  - Weak Schatten `max_i i σ_i^p` is not tensor-submultiplicative: explicit `2×2` diagonal
    witness `A = diag(1, 0.6)` at `p=1` gives `ν(A)=1.2`, `ν(A⊗A)=1.8 > 1.44=1.2²`
    (ratio `1.25`); the gate also records `C5_sq` excess `+4.884154369`, `C7_sq` excess `+8.176627056`,
    `C7×Cbar7` excess `+7.295433460`.
  - `D_m`-averaging plus convexity of the `∞→1` norm forces the real E-fitting minimum on
    `C5,C7,Cbar7` to the identity value `n` (`5,7,7`): every optimal value is an `I`-collapse.
  - Hyperbolic real-spectrum lock: odd-cycle girth odd-power-sum equations lock
    `C7=vartheta(C7)=3.317667207394096`; strict Gate-3 margin is `0 < 1e-9`. The earlier rounded
    artifact `p2_w12_nonhermitian_hyperbolic_pencil` had `C7=3.317667207394095`, margin below
    `vartheta` of `8.881784197001252e-16` (pure floating rounding, not a separation) and
    `Cbar7` margin `2.692e-9`; it is **KILLED**, not a survivor. This record also shows the
    hyperbolic relaxation fails validity on `P3`: `ψ_RS(P3)=1.5<2`.
- **Numerical only:** all optimization-based single-factor minima (`C5,C7,Cbar7` over real
  symmetric translation-invariant E-fitting matrices; paths/Petersen over their natural
  automorphism-invariant symmetric fitting matrices) use dense deterministic grids plus
  Nelder-Mead/L-BFGS-B polish. Product-graph values are feasible tensor-product constructions
  (`M_G⊗M_H`), so they are upper bounds on the relaxed minimum; since every candidate already
  fails on the single `C7` value (and/or on `Cbar7≤C5`, or on explicit submultiplicativity
  witnesses), the kills do not depend on product minimization.
- **Co-homomorphism monotonicity:** every non-vartheta candidate violates `Cbar7 ≤ C5 ≤ C7`
  (specifically `Cbar7 > C5`), detected by the v6 gate check `gate0.monotonicity.Cbar7_le_C5`.
  Values `(Cbar7,C5,C7)`: EIG `(3.6649,3.3914,5.3494)`, WEAK `(3.1203,3.0381,4.1273)`,
  CUT `(7,5,7)`, DIAGSIM `(7,3.3927,5.3507)`, TWOSIDED `(7,5,7)`. HYPERBOLIC passes this
  inequality (`2.1099≤2.2361≤3.3177`) but fails strict Gate-3 and P3 validity.

## Files

- `script.py` — runnable master: reruns every evaluator, reruns
  `checks/verify_candidate.py` for every manifest, writes `output.json`.
- `output.json` — exact captured summary (values, v6 gate verdicts, margins, witnesses).
- `submission.json` — machine-readable agent submission.
- `candidates/<CANDIDATE_ID>/` — `manifest.json`, self-contained `evaluate.py`, `output.json`,
  `gate_result.json` (v6), for each of the six candidates above.
- Exploration logs: `explore.py`, `explore2.py`, `compute_all.py`, `extra_graphs.py` and their
  `*_out.txt` outputs (diagnostic provenance only; not deliverables).

## Reproduction

From the campaign root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  runs/round1/pod2_vrana/agents/p2-w12/script.py
# or one candidate:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/agents/p2-w12/candidates/P2-W12-EIGSCHATTEN-CIRC/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w12/candidates/P2-W12-EIGSCHATTEN-CIRC/gate_result.json
```

All evaluators run in ≤ 24 s (< 60 s gate limit) and emit all 14 keys. No `__pycache__` or
compiled artifacts were left behind; no protected paths or other pods were touched.
