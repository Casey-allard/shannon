# Pod 6 — independent adversarial audit (Round 1, pre-sync)

**Lead:** `qd-pod6` · **Shared task:** `task-40` (tree `a7e8c2de89848c9d`) ·
**Roster:** 24 = 1 lead + exactly 23 direct workers `qd-p6-w01..qd-p6-w23`
(`ROSTER.json`), spawned in one batch; no backups.

**Round-1 isolation.** Pod 6 has not read any Pod 1–5 Round-1 outputs of this
campaign. Pre-sync work is confined to this directory plus the Pod-6-owned
`checks/verify_rational_farkas.py`. After the root's explicit `SYNC_01` signal,
Pod 6 reads all Pod 1–5 Round-1 outputs, re-runs verifiers fresh, and writes the
campaign-root `SYNC_01.md/.json`; after Round 2 (root signal) `SYNC_02.md/.json`.

## Deliverables / layout

| Path | Purpose |
| :--- | :--- |
| `checks/verify_rational_farkas.py` | New Pod-6-owned exact rational PSD / Farkas verifier (v1.1.0, no floats). |
| `runs/round1/pod6_audit/RATIONAL_FARKAS_FORMAT.md` | Exact manifest + mathematics documentation for the new verifier. |
| `runs/round1/pod6_audit/out/` | Captured deterministic outputs: `verify_lower_quantum_selftest.json` (64/64), `verifier_rational_selftest.json` (41/41), `verifier_rational_schema.json`, `protected_mtime_quick.json`. |
| `runs/round1/pod6_audit/agents/qd-p6-wNN/` | Each worker's scripts, fixtures, captured outputs, `README.md`, `submission.json`. |
| `runs/round1/pod6_audit/scripts/` | Pod-level audit drivers (baseline, SYNC tooling). |

## Pinned environment

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
```

Lean: `/opt/homebrew/bin/lean` (4.32.2). No git, no installs, no `__pycache__`.

## Day-0 verification baseline

- `checks/verify_lower_and_quantum.py` v1.1.0, sha256
  `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
  (byte-identical to base), `--selftest` **64/64** captured in
  `out/verify_lower_quantum_selftest.json`; `--schema` OK from the new root.
- `checks/verify_rational_farkas.py` v1.1.0, sha256
  `51f6f137dc1974f7063f11b9d2bbcaa864644b29245717156ae4b99860cd6886`,
  `--selftest` **47/47** manifest cases + rational-parser and PSD-decision unit
  tests + exhaustive exact 3x3 PSD cross-check **729/729** vs principal minors,
  all pass. Captured in `out/verifier_rational_selftest.json`. v1.0.0 had an
  exact-elimination pivot-row mutation bug caught by workers w07/w08/w23; fixed
  and regression-tested in v1.1.0.
- Exact integer thresholds confirmed (worker w18, 95/95 assertions):
  d7 3904, d8 12721, d9 41455, d10 135093, d11 440246, d12 1434689;
  12566^(1/8)=3.25386576 and 40948^(1/9)=3.25439527 are below baseline;
  d10 M=134705 is 388 short of 135093.
- Campaign seeds verified fresh by worker w17 (see its dir / this README later).

## Protected-path policy

Never modified by Pod 6: `ShannonC7/`, `papers/`, `RESULTS.md`,
`research/02_discovery_stages/`, `research/05_exact_theta_stages/`, the
concurrent `2026-12-20_..._144agent-global-tournament/`, and the prior
`2026-12-21_144agent-lower-and-quantum-breakthrough/`. Baseline mtime/stat and
content-hash snapshots by w13/w14 are point-in-time and record any concurrent
churn (the 2026-12-20 tournament was observed being written at 23:47–23:53 by
another process; that is recorded, not caused by Pod 6).

## Worker roster (all under `agents/`)

| Worker | Assignment | Status |
| :--- | :--- | :--- |
| w01 | Harden copied verifier, CLI fail-closed tests || done |
| w02 | Adversarial fixtures: discrete_z7 double method || done |
| w03 | Adversarial fixtures: Fraction torus || done |
| w04 | Adversarial fixtures: NPA degree-4 CLARABEL/dual receipt || done |
| w05 | Adversarial fixtures: POVM Gram/orthogonality || done |
| w06 | Adversarial fixtures: Lean axioms/static scan/rerun || done |
| w07 | Rational Farkas manifest spec / mathematical review || done |
| w08 | Exact rational PSD/LDL prototype + tests || done |
| w09 | Rational Farkas adversarial fixtures || done |
| w10 | Rational POVM / cyclotomic Q(zeta7) helpers || done |
| w11 | Independent discrete Z7 double-method reimplementation || done |
| w12 | Independent exact Fraction torus reimplementation || done |
| w13 | Protected-path mtime/stat tool + baseline || done |
| w14 | Protected-path content-hash baseline + compare || done |
| w15 | Prior audit/SYNC lessons-learned || done |
| w16 | Lean pinned `--rerun-lean` harness || done |
| w17 | Fresh seed verification || done |
| w18 | Exact integer-threshold arithmetic audit | done (95/95) |
| w19 | Rationalization/interval certificate design || done |
| w20 | Rational SDP toy fixture generator || done |
| w21 | SYNC discovery / audit-ledger tooling || done |
| w22 | Exact Fraction linear algebra prototype || done |
| w23 | Red-team tamper suite for rational Farkas verifier || done |

## SYNC_01 / SYNC_02

Held until explicit root signal. At `SYNC_01`: discover all Pod 1–5 Round-1
witnesses/manifests, re-run `verify_lower_and_quantum.py` fresh (with
`--rerun-lean`), run `verify_rational_farkas.py` on rational Farkas manifests,
audit POVM arrays, Lean static scans and protected paths, count only verified
survivors/baseline beats, and write `SYNC_01.md/.json`. `SYNC_02` repeats after
Round 2.

## Pre-sync completion

All 23 workers `qd-p6-w01..w23` completed with `README.md` + `submission.json` +
captured outputs (4,085 files). See `POD_REPORT.md` / `POD_REPORT.json` for the
full per-worker results and key findings. Both verifier selftests pass in the
new round-1 root; pre-sync guardrails hold. `SYNC_01` is held until the explicit
root signal.
