# Checks for the optimal-face Booleanity campaign

All scripts are CPU-only. Run from the campaign directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error ...`.

- `booleanity_fw.py` — P_d(theta) Frank–Wolfe / LP-oracle local lower bounds, d=1..4. Recorded run: `--pilot --out results/booleanity_fw.json` (~400 s, d4 ~396 s); no upper bound. Supplied baselines .429810/.357178 are surpassed by feasible points.
- `booleanity_epsilon.py` — epsilon-slice local lower bounds d=2,3 for rho∈{3.26,3.28,3.30,theta}; correct unnormalized RHS factor rho^{2d}; d4 not run.
- `booleanity_sdp.py` — symmetry-reduced RLT2+Shor/PSD LP and exact Q(s) dual certificate: `Phi_2(theta) <= 157-38s-70s^2 = .76770581262025... <1`; C5² calibration1.
- `lead_rlt2_lp.py` — independent lead rebuild of the same RLT2 LP; confirms .767705812620 and reports a compact floating dual residual3e-14 (C7 d1 .603875; C5²1).
- `fourier_clique_probe.py` — Fourier–clique identities, small-d numerics, trivial per-d rigorous bound and no-go for naive quadratic Fourier-moment LP.

Suggested reproduction (from this campaign directory):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/booleanity_sdp.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/lead_rlt2_lp.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/booleanity_epsilon.py --d 2 3 --output results/booleanity_epsilon.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/booleanity_fw.py --pilot --out results/booleanity_fw.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/fourier_clique_probe.py
```

Result classification: only `booleanity_sdp.py`'s exact dual certificate (and the elementary per-d `1-r(1-r)/theta^d` bound) are certified upper bounds. All FW/epsilon numbers are local feasible lower bounds; d4 FW is shallow and not converged.
