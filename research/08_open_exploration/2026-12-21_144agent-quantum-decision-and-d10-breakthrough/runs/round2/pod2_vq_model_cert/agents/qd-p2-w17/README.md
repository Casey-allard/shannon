# qd-p2-w17 — m=10 control / non-exclusion test for the V_Q-strengthened model (Round 2, task-42)

**Pod:** `pod2_vq_model_cert` · **Agent:** `qd-p2-w17`
**Verdict: m=10 is FEASIBLE for the strengthened model.** An explicit exact
m=10 protocol and its fully symmetrized exact rational moment vector x (4957
variables) were constructed; all **32** reduced PSD blocks (22 prior old+K_i
blocks + 10 new V_Q blocks) and all full-space localizer blocks are PSD at x,
all equalities are satisfied (max abs residual `4.34e-19`), inequalities hold,
and `p = 1/98` (`49p = 1/2 <= 1`). The V_Q strengthening does not exclude the
valid m=10 code. No m=11 claim is made.

## 1. Explicit exact m=10 protocol

Hilbert dimension `d=2`, `H = rho = (1/2) I_2` (`Tr H = 1`), and for messages
`i=0..9`:

    A_i^u = (1/2) I_2  if u = s_i, else 0,

with the 10-point independent set of `C7 strong C7`

    s = [(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)].

Exact Fraction verification (`protocol_exact` in the report):
- pairwise non-confusable sites, hence `A_i^u A_j^v = 0` for all `i!=j` and
  all confusable ordered pairs (441 pairs checked structurally);
- `sum_u A_i^u = H` for every message `i`;
- `H >= 0`, `Tr H = 1`, `d=2`, `tau(H)=1/2`, `p=tau(A_i^u)=1/98`.
`all_exact_ok = true`.

## 2. Explicit symmetrized moment vector x (4957 variables)

Fully symmetrized under `G = S_10 x Aut(C7^2)` by exact group averaging of the
classical protocol: moments obtained by counting automorphisms (392) and
message-permutation extensions with exact integer/Fraction arithmetic:
- old level-1: `p=1/98`, `a_(0,0)=1/196`, `a_d=0` for d!=0,
  `b_d = K_d * tau(H^2) / (10*9*49*n_d)` (rational; `sum n_d a_d = sum n_d b_d
  = 1/196` exact check passed);
- old T3: all 371 active orbit slots filled by exact orbit averaging;
- new X: 20 real orbits filled;
- new T/E: 5 message categories x 325 D4 vertex-pair orbits filled (exact
  counts, all rational; imaginary slots zero for this classical averaging).
Saved as `outputs/m10_symmetrized_x.npy` (float64 image of exact rational
entries; exact nonzero rational slots are recorded in the JSON report;
sha256 of float64 bytes in report `x.sha256_float64`).

## 3. Block evaluation at x

All evaluations use the corrected/prior export convention `svec(B(x)) =
b + R x` with `A = -R` on PSD rows, upper-triangle row-major sqrt(2)-scaled
realified svec.

### 22 prior blocks (prior m=10 export `sdp_export/m10/A.npz`, `b.npy`)
From `outputs/m10_control_report.json` → `prior_m10_export_22_blocks`:
- **all 22 PSD**, minimum eigenvalue `-3.77e-17` (numerical zero);
- equalities (53 rows): max abs residual `4.34e-19`, satisfied `<1e-9`;
- inequalities (44 rows): satisfied, min slack `0.0`;
- `p = 1/98`, `49p <= 1` true.
Independent w06 direct reduced-block evaluation cross-check: all 22 PSD,
min eig `-1.57e-18`.

### 10 new V_Q Gram blocks (m=10 adaptation of the validated Pod-1 builder)
From `vq_blocks_m10` (built with the same w06 orbit/layout/group bases and
V_Q formulas, m=10): **all 10 PSD**, minimum eigenvalue `-1.19e-17`.
Per-block minima (complex Hermitian doubled blocks):
`A1_triv -1.19e-17, A1_std -4.68e-19, A2_triv +1.99e-05,
A2_std +2.76e-05, B1_triv -5.75e-18, B1_std -5.69e-19,
B2_triv +2.63e-18, B2_std +2.61e-05, E_triv -1.90e-18, E_std -7.46e-20`.
All Hermiticity errors <= `1.5e-18`.

### Full-space protocol blocks
Direct full-space `K_V` and `K_i` (`982 x 982` at m=10) built from the scalar
protocol: `L_P = p_P c_w c_w^T` rank <= 1; min eig `-3.17e-16`, all PSD;
`K_V` Gram-factor residual reported in `full_space_protocol_blocks`.

## 4. Summary (numeric)

- `protocol_exact_ok = true`
- `prior_22_blocks_all_psd = true`, `prior_22_min_eig = -3.77e-17`
- `equalities_max_abs = 4.34e-19`, `inequalities_satisfied = true`
- `w06_crosscheck_all_psd = true`, min eig `-1.57e-18`
- `vq_10_blocks_all_psd = true`, `vq_10_min_eig = -1.19e-17`
- `total_strengthened_blocks_evaluated = 32`, `all_32_blocks_psd = true`
- `full_space_protocol_all_psd = true`
- `m10_feasible_witness = true`
- **verdict:** m=10 FEASIBLE with explicit exact protocol moment vector;
  strengthened V_Q model does NOT exclude m=10.

## 5. Files / reproduction

- `scripts/m10_control.py` — explicit protocol verification, exact group-averaged
  x construction, evaluation of 22 exported blocks, w06 cross-check, 10 VQ
  blocks (m=10), full-space protocol blocks; writes the JSON report.
- `outputs/m10_control_report.json` — complete per-block eigenvalues, x exact
  rational slots, equality/inequality residuals, verdict.
- `outputs/m10_symmetrized_x.npy` — 4957-vector float64 image of exact x.
- `logs/m10_control.log` — captured run log.

```bash
cd runs/round2/pod2_vq_model_cert/agents/qd-p2-w17
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/m10_control.py
```

## 6. Honesty / scope

This is a **control/non-exclusion** result only. It shows the strengthened
V_Q-localizer model is compatible with the known-valid m=10 protocol; it does
**not** claim m=11 infeasible or feasible, and it is not a certificate for
`alpha*(C7⊠2)`. Numerical negative eigenvalues at the 1e-17 level are float64
roundoff of zero blocks; the exact protocol and x entries are rational and
verified structurally. No other pods' unrelated outputs were read; only the
public Pod-1 interface/model plus prior read-only w06/m10 export were used.
