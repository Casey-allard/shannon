# qd-p1-w18 — Round 2: V_Q Gram localizer and the Gap strip inequality

Pod 1 quantum-upper V_Q model, Round 2, task-41, tree
`tree-a7e8c2de89848c9d`. Writes only under this directory. Read
`VQ_MODEL_INTERFACE.md`, Round-2 `qd-p1-w19` exact d=4 data, Round-1
`qd-p1-w20` projection witness, and the prior Hales n=7 definition.

## Result in one paragraph

**The valid `V_Q` Gram localizer `K_V >= 0` and the scalar trace consequences
we extracted do not prove the Gap strip inequality `Tr V_{P_a} <= 3`
(`S_a >= 1`) for `d >= 4`; no counterexample found; general statement
remains OPEN.** Proved: `K_V` compresses at `w=1` to
`a c >= b^2` with `a=tau(H^2)`, `b=tau(HV_Q)`, `c=tau(V_Q^2)`
(equivalently `Tr(H^2)Tr(V_Q^2)>=Tr(HV_Q)^2`), plus the Schur complement,
and the protocol inequalities `c <= b <= a`; summing over a strip gives
`Tr(HV_{P_a}) <= (7/2)Tr(H^2)`, which for uniform `H` is only the trivial
`Tr V_P <= 7/2` (not `3`). Exact obstruction: the m=11 symmetric-average
scalar point `d=4, H=I_4/4, V_Q=(11/49)I_4` has `a=1/16, b=11/196,
c=121/2401`, `a c = b^2` exactly, `c<=b<=a`, yet replicated strip trace
`22/7 > 3`; and Hales saturates `ac-b^2=0` on occupied squares. Tests:
Hales n=7 strip masses `[3,3,3,3,3,2,3]`, `D=9` (K_V saturated, holds);
w20 d=7 witness `lambda_max(sum P_b)=22/7>3` but scalar K_V strict margin
`ac-b^2=10/117649>0` and strip mass `1<=3`; w19 d=4 sum13 SDL
counterexample converted to actual strip-local effects with `H=I_4/4` has
maximum objective `2.0136823761422904 < 3` (not a strip counterexample),
scalar K_V holds.

## Files

| file | role |
|---|---|
| `GAP_STRIP_VQ.md` | full report with proofs, exact obstruction, config tests |
| `submission.json` | machine-readable claim ledger |
| `README.md` | this guide |
| `scripts/analyze_vq_configs.py` | Hales / w20 / w19 / exact m=11 scalar tests; writes `outputs/vq_config_tests.json` |
| `scripts/verify_kv_lemmas.py` | 125 random admissible tuples sanity-checking `c<=b<=a`, `ac>=b^2`; writes `outputs/kv_lemma_checks.json` |
| `outputs/vq_config_tests.json` | captured test results |
| `outputs/kv_lemma_checks.json` | captured random-check results |

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/analyze_vq_configs.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/verify_kv_lemmas.py
```

Expected: `wrote outputs/vq_config_tests.json`, Hales masses
`[3,3,3,3,3,2,3] D=9`, w20 `lambda_max 3.142857...`, w19 objective
`2.013682...`, m11 replica `3.142857...`; and `tests 125 all_ok True`.
No git/installs/protected paths; no `__pycache__`/`.pyc`/binaries.
