---
name: shannon-c7-lean
description: >-
  Runbook for pure-kernel Lean 4 formalization and axiom verification in
  ShannonC7/ once an asymptotic Theta(C_7) breakthrough or explicitly approved
  landmark theorem is ready to certify. Use when building Lean 4 modules or
  running verify_axioms.sh and verify/run_e2e.sh.
---

# Shannon $\Theta(C_7)$ Pure-Kernel Lean 4 Certification Runbook

*Keep `ShannonC7/` untouched until an asymptotic corridor bound actually moves or the user explicitly approves formalizing a landmark theorem.*

## 1. Pure-Kernel Standards
- **Zero `sorry`**, **zero `admit`**, **zero `native_decide`**, and only standard Lean 4 axioms (`propext`, `Classical.choice`, `Quot.sound`).
- Structure proofs top-down (`Target Theorem <- Main Lemma <- Sub-Lemmas`) in isolated modules before integrating into `ShannonC7/Main.lean`.

## 2. Build & Verification Commands
Always point `TMPDIR` to NVMe scratch (avoiding Linux's 30 GB `/tmp` tmpfs):

```bash
export TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch
cd /home/callard/shannon
lake build
bash scripts/verify_axioms.sh
bash verify/run_e2e.sh
```

## 3. Post-Build Cleanup & Index Sync
- Remove any temporary scratch files in `research/stage26_theta_c7/scratch/`.
- Re-sync the archive index (`python -B scripts/archive_index.py --ensure`) so all newly proved Lean theorems are immediately searchable via `scripts/archive_search.py --lean "<theorem>"`.
