# Pod V — Phase 1: adversarial verification and synthesis

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 1 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-57
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase1/pod_v_verify/` only.

## Answer

**No complete proof of Theta(C7) exists in any Phase-1 pod material; certified corridor unchanged:**
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Phase-1 ledger: **80 entries, 0 solution claims**. New rigorous fragments: Pod T 77-support classification + generic Q>=4 open dense dominance + 16 exact D4 seals (no Q~<theta); Pod S H2 proved + rho_2 supermultiplicative (F_2 exists >=Theta, H3 open, empirically theta-tight; rho_OC/rho_clq refuted); Pod L weighted-theta ceiling/perfect no-go/m=1 classification/m=2 catalogue/quotient reduction (L* open); Pod E TRMI/EOH conditional/open (TRMI local-KKT robust; EOH fails locally and for enlargements s>=.70; U3 retracted); Pod A Theta_box prior art, clique covers 14/49, r_+(C7^4)<=146 finite-only (3.482>theta), G_p no sub-theta value, Stage-27 rank-24 floor refuted by rank-16 invariant Gram.

## Deliverables

`PHASE1_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, and six member dirs (`lead`, `c7-v-w1..w5`) each with README/submission/scripts/outputs.

## Reproduce lead receipts

From `lead/`: run `scripts/pod_v_harness.py`, `scripts/check_pod_l_constants.py`, `scripts/check_msquad47.py` with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (outputs captured in `outputs/*_p1.json`). From `pod_v_verify/`: run `lead/scripts/build_ledger.py` then `lead/scripts/build_report_p1.py`.
