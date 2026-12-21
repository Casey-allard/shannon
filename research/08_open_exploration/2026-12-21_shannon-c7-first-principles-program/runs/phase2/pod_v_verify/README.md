# Pod V — Phase 2: adversarial verification and synthesis

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 2 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-63
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase2/pod_v_verify/` only.

## Answer

**No complete proof of Theta(C7) exists in any Phase-2 pod material; certified corridor unchanged:**
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Phase-2 ledger: **71 entries, 0 solution claims**. Key outcomes: Q_H exact theta(Q_H)=theta^3/7 in Q(y) for all 8 (w1 exact circulant LP) and Q_H theta-tightness still OPEN; Pod T repaired 40x40 Krawczyk certifies O34_allones F357/F367 Q>=4 only (F567 numeric), O7 exact Q>=4, 11 all-T coordinate-sealed strata, no Q=3/Q~<theta; TRMI(1/8) still OPEN (no all-n proof, no in-window global counterexample; RENYI(3/2)/S8 sufficient candidates unproved; exact boundaries; K1 n2 exact LB .092765173 no global cert); Pod S reflexive hom-density hypothesis refuted (exact F<=5 identity gives f(C7)>=3.5>theta; larger-F subtheta extremals invalid); F2/H3 unchanged conditional/open; Pod A G_p no sub-theta value (best explicit 3.5*2^p; 16,640 perfect matchings exhaustive best=N7; n^p open conjecture). Invalid Krawczyk/dominance/drafts and reporting bugs are recorded in `P2-CORR-REGISTER`.

## Deliverables

`PHASE2_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, and six member dirs (`lead`, `c7-v-w1..w5`) each with README/submission/scripts/outputs.

## Reproduce lead receipts

From `lead/`: run `scripts/pod_v_harness.py`, `scripts/check_pod_l_constants.py`, `scripts/check_msquad47.py` with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (outputs `outputs/*_p2.json`). From `pod_v_verify/`: run `lead/scripts/build_ledger.py` then `lead/scripts/build_report_p2.py`.
