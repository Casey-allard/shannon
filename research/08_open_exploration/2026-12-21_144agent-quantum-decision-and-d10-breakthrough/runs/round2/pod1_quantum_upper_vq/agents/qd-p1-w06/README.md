# qd-p1-w06 — exact Farkas formulation + Pod-6 `rational_farkas` encoding for
# the V_Q-strengthened model (Round-2 task-41)

**Agent:** `qd-p1-w06` · **Pod 1 Round 2** · tree `tree-a7e8c2de89848c9d` ·
task `task-41`.
**Status:** exact formulation, reference encoder, and exact Fraction self-tests
**accepted by `checks/verify_rational_farkas.py` v1.1.0**. **No certificate
exists for the actual VQ model and none is claimed.** Corrected-sign VQ SCS
diagnostics still reach `p ~ 0.0204 ≈ 1/49`, so `C_VQ ∩ {p=1}` appears feasible
and no strict Farkas witness exists for this relaxation.

## Deliverables

| file | purpose |
|---|---|
| `FARKAS_SPEC_R2.md` | rigorous VQ Farkas formulation, normalization, both Pod-6 encodings, mapping, honest status, w10 normalization erratum |
| `scripts/farkas_encoding_vq.py` | self-contained exact rational model + Pod-6 system builders (dual-feasibility Form B and primal-infeasibility Form A), `(Y, lambda, y_eq, y_N) -> manifest` generator, canonical hashes, bundle writer, verifier runner, CLI |
| `scripts/run_selftests_vq.py` | fast exact selftest harness (5 tests, all pass) |
| `outputs/selftest.json` | selftest results + raw verifier acceptance/rejection evidence |
| `outputs/selftest_vq_like/` | toy dual/primal system+manifest bundles and raw Pod-6 verifier reports |
| `outputs/ALIGNMENT_NOTE_w10.md` | disk coordination note: w10's packaged dual system omits the normalization RHS `c=e_p` and requires `D<0` which is impossible (`D>=0`); corrected equations given |
| `submission.json` | machine-readable summary and hashes |

## Exact formulation (summary)

Corrected VQ model (`/model/VQ_MODEL_SHA256.json` sha256 `ab7f1a54…`;
`VQ_psd_labels.json` 32 blocks; 749 equalities; 44 inequalities;
`bineq[1]=1` for `49p≤1`; `S0` only `old:M2_triv (0,0)=1`; PSD export stores
`-R` so slack `b-Ax=+svec(B_k)`):

```
E x = 0,  A_ineq x + s = b_ineq (s>=0),  B_k(x)=S0_k+Σx_i S_ki >=0, c=e_p.
```

Homogenize with `t=τ(1)` free: `C_VQ = {(x,t): E x=0, b_ineq t−A_ineq x≥0,
t S0_k+Σx_i S_ki⪰0}`. Genuine m=11 protocol has `p=1/(49d)>0`; cone scaling
gives m=11 exclusion ⇔ `C_VQ ∩ {x_0=1} = ∅` ⇒ `α*(C7⊠²)≤10` (=10 with known
lower 10). No max-p objective.

Strict Farkas witness `(y_eq, λ≥0, Y_k⪰0, y_N<0)`:
```
E^T y_eq + A_ineq^T λ + y_N c − Σ_k <Y_k,S_ki>_F = 0  for all i
−f^T y_eq − b_ineq^T λ − Σ_k <Y_k,S0_k>_F = 0
y_N < 0   (normalize y_N = −1)
```
Dropping the `y_N c` term and requiring `D<0` is the raw unnormalized system,
which is feasible at `x=0` and can never accept a dual certificate.

## Pod-6 encodings generated from `(Y_k, λ, y_eq, y_N=-1)`

* **Form B (primary, w10-aligned names):** system has 32 PSD blocks
  `Y_<label>`, 44 1×1 blocks `lambda_000..043`, 749 sparse free variables
  `y_eq_000..748`, `L=n+1=4958` equations. Rows `i=0..n-1`:
  `Σ_k <-S_ki,Y_k> + Σ_l Aineq[l,i] λ_l + Σ_r E[r,i] y_eq_r = c_i` (RHS `e_p`);
  last τ row = 0. Certificate: `feasibility_primal` /
  `claim_type=feasibility_certificate`, blocks `Y_*`, `lambda_*`,
  `free_values=y_eq`; `R=0` reconstruction map accepted by v1.1.0.
* **Form A (native exclusion):** homogenized primal feasibility with 32 PSD
  slack blocks `S_<label>`, 44 1×1 `ineq_slack_<l>`, free `x` and `tau`,
  `L=33048+749+44+1=33842` rows in order PSD entries / equalities /
  inequalities / normalization. Certificate: `infeasibility_farkas` /
  `claim_type=exclusion_certificate`; `y_{k,ii}=Y_k[i,i]`,
  `y_{k,ij}=2Y_k[i,j]` for `i<j`, `y_eq=y_eq`, `y_ineq=λ`, `y_norm=y_N=-1`.

## Selftest evidence (`outputs/selftest.json`)

Fast exact Fraction VQ-like toy (n=2, equality, 2 inequalities, 2 PSD blocks,
nonzero off-diagonal PSD dual witness, τ row): independent stationarity
checks all 0; **both** Form B and Form A manifests are accepted by
`checks/verify_rational_farkas.py` v1.1.0 (`ok=true`, `accepted=true`,
0 failed checks); non-PSD `Y` and non-stationary `y_eq` are rejected; positive
`y_N` raises; JSON round-trip preserves canonical system hashes; `--hash-system`
CLI agrees.

Run:
```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w06
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_selftests_vq.py
```

## Honest status / coordination

* Corrected-sign VQ model (w03 exact rational export ready) still appears
  feasible near `p~0.0204` in SCS diagnostics; **no exact/rational Farkas
  certificate exists; no `α*(C7⊠²)≤10` claim.**
* `qd-p1-w13` independently derived matching Form A/B equations; the toy
  fixture conventions agree (G/Aineq sign convention noted in spec).
* **Warning for `qd-p1-w10`'s package:** its `vq_system.json` currently sets
  stationarity RHS to 0 and requires `D<0` on the last row. Because
  `bineq>=0`, `S0>=0`, `λ,Y>=0` imply `D>=0`, that system can never accept a
  certificate and omits the `y_N c` normalization coupling. See
  `outputs/ALIGNMENT_NOTE_w10.md`; the generator in this directory emits the
  corrected normalized system.
* Write scope: only this agent directory. No protected paths, no git, no
  installs; no `__pycache__`/`.pyc`/binaries left.
