# `r2_p5_lead` — Pod 5 Round-2 AGY Lean Lead Synthesis

Runs `r2_p5_w22/audit_lean_r2.py --self-test` fresh across all `21` standalone `Init`-only Lean 4.32.2 modules under `runs/round2_agy/pod5_lean/staging/`, independently verifies zero modifications to protected root `ShannonC7/` (zero `git` commands), and writes [`../POD5_R2_SUMMARY.md`](../POD5_R2_SUMMARY.md).

## Key Results (`2026-12-21T05:53:51Z`)

- **Strict zero-warning audit (`audit_lean_r2.py`):** **`19 / 21 PASS`**, **`2 / 21 FAIL`** (`exit_code = 1`, strictly from `14` compiler warnings; `9 / 9` self-tests passed).
- **Compilation & `.olean` kernel soundness:** **`21 / 21`** compile `rc = 0`, `0` errors, `0` forbidden source hits, `0` flagged `set_option`, `0` external deps, `429 / 429` `#print axioms` standard, `8,750` `.olean` constants (`5,324` theorems, `3,087` defs, `89` compiler `._unsafe_rec`), `0` custom axioms / opaque / user unsafe / user partial / extern / theorem unsafe deps / non-`Init` imports / non-std `.olean` axioms; axiom union `['Classical.choice', 'Quot.sound', 'propext']`.
- **Warning-only failures (both `.olean ok = True`):** `Bucket31S4Gauge.lean` (`0` err, `13` warn) and `Bucket34NeutralFlips.lean` (`0` err, `1` warn).
- **`ShannonC7/` zero-modification audit (read-only, zero `git`):** `74` files (`59` core `.lean` + `15` `Tests/*.lean`), `59 / 59` core files byte-for-byte identical to `runs/round1/pod5_lean/staging/ShannonC7/`, `0 / 74` mtimes `>= 2026-12-20T00:00:00Z` (all `2026-12-14T21:16:50Z`), `74 / 74` match `r2_p5_w23`, canonical manifest SHA-256 `c75f221396a06462a731dd72cfcee494a350e5208bec7eb1b15606ab16bcd398`.
- **Workers & hygiene:** `23 / 23` worker submissions present (`is_candidate: false`), `0` candidate manifests in `pod5_lean/`, `0` stray `__pycache__`/`.olean`/binary files, `r2_p5_w04/AlphaC13Sq39.lean` byte-identical to `staging/AlphaC13Sq39.lean`.

## Epistemic Separation

- **Proved (Lean 4.32.2):** `19` strict zero-warning modules + `2` kernel-clean warning-only modules listed in [`../POD5_R2_SUMMARY.md`](../POD5_R2_SUMMARY.md).
- **Exact / Computer-assisted:** All SHA-256 checks, manifest hash, `.olean` audit counts, and `script.py` verification (`output.json`).
- **Numerical:** None.
- **Killed / Not claimed:** Pure lead verification synthesis (`is_candidate: false`, `gate_passed: false`). Claims no upper bound below `vartheta(C_7) = 3.3176672073940954`.

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w22/audit_lean_r2.py \
  --staging-dir research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_lead/audit_lean_r2_output.json \
  --log-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_lead/audit_lean_r2_log.txt \
  --self-test && \
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_lead/script.py
```
