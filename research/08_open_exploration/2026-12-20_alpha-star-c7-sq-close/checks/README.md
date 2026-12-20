# Checks for the alpha-star C7-square close campaign

All scripts are CPU-only. Run from the campaign directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error ...`.

- `npa2_sdp.py` — exact symmetry-reduced degree-3/NPA-2 SDP for unrestricted ensemble form E: 392 slots / ten localizing blocks plus two degree-2 blocks. Runs m=10 calibration and m=11 fixed-p SCS near-feasible witness; writes `../results/npa2_sdp.json`. It is a numerical pseudo-moment witness, not a code, and no infeasibility certificate is claimed.
- `npa2_verify.py` — independent verifier sharing no code with `npa2_sdp.py`. Derives the orbit decomposition, checks all counts/blocks/full-matrix reconstruction, audits both m=11 witness vectors, and with `--independent-sdp` runs its own SCS feasibility evidence. Writes `../results/npa2_verify.json`.
- `gap_probe.py` — exact Gap-Lemma arithmetic, local non-uniform-H probes, explicit `||R_Q||_1 <= 2d(Q)` counterexample, and the status ledger. Writes `../results/gap_probe.json`.

Reproduction commands:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/npa2_sdp.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/npa2_verify.py --independent-sdp
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/gap_probe.py
```

Result classification: the `m=11` SCS point has a residual negative block eigenvalue `-1.92e-9`; it is near-feasible numerical evidence only, never a proof of feasibility or of `alpha*=11`. No exact/rational dual certificate exists in this campaign.
