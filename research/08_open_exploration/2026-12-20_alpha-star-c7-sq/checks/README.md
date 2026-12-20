# Checks for the alpha-star C7-square campaign

All scripts are CPU-only and run with `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `python3 -B -W error`.

- `operator_inequalities.py` — adversarial operator audit: Powers–Størmer, unitary/HS/twisted/block Cauchy–Schwarz, trace-norm and remainder facts, wrong-form counterexamples, theta dual and Hamming bookkeeping, plus the reconstructed clique-remainder follow-up. Writes `../results/operator_inequalities.json`.
- `npa_probe.py` — symmetry-reduced degree-2 tracial moment SDP for alpha*(C7^2); shows the threshold is theta7^2 and an explicit feasible 540x540 m=11 moment matrix; records exact degree-3 parameter/block counts. Writes `../results/npa_probe.json`.
- `povm_search.py` — nonconvex local search for an m=11 POVM witness in d=3..6 under the exact arbitrary-state CLMW condition; negative numerical evidence only. Writes `../results/povm_search.json` when given `--json`.

From the campaign directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/operator_inequalities.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/npa_probe.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/povm_search.py --json results/povm_search.json --steps 700 --seeds 2
```

No solver result is treated as a proof: NPA level1 and the POVM search are numerical evidence; the exact claims are separately labelled in the campaign README and notes.
