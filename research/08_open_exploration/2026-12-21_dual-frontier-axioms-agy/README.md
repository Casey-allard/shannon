# Dual-Frontier First-Principles Program — Axioms & New Mechanisms for $\Theta(C_7)$

**Created:** 2026-12-21  
**Isolation Policy:** Strictly self-contained under `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/`. Zero edits to `research/campaigns.json`, `research/README.md`, `research/08_open_exploration/README.md`, protected paths (`ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`), DeepSeek files, or sibling concurrent campaigns.

## Ground-Truth Corridor (Certified Baseline)
- **Lean 4 certified lower bound:** `3.258840066218353` (audited $d=700$ checkpoint: `3.2588407547461085`)
- **Lovász upper bound:** $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$ ($\vartheta(\overline{C_7}) = 1 + \sec(\pi/7) = 2.109916264174742$)
- **Best verified finite powers:** `d=6: M=1,119`, `d=7: M=3,686`, `d=8: M=12,143`
- **Sharpened cross-graph runner-up pinch (Bucket 43):** $H_8 = \overline{\mathrm{Paley}(17)}[S_8]$ at `3.301694342465`

## Non-Assumption & Audit Policy
1. **Treat prior closures as hypotheses unless algebraically proved.** Any bucket resting on float64 feasibility, numerical solver convergence, finite-time timeouts, or incomplete proof lifts is explicitly queued for re-audit before relying on it.
2. **Every claim ships with runnable Python 3.15 code + JSON receipts:**
   - Environment: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B`
   - SDP standard: `CLARABEL` + 10-iteration symmetric Ruiz congruence, reporting worst-case `min_dual_eig`, `max_eq_res`, and `duality_gap` across all solved instances.
   - Calibration invariants: $C_5 \ge \sqrt{5}$, $C_5^{\boxtimes 4}$ nonlinear keyed-flat ($M=25$), $P_6 = 3$, $K_2 \boxtimes C_7 = C_7$, $\overline{C_7} \sqcup K_1 = \overline{C_7}+1$, $C_7 \le C_9$, $H_8 \le C_7$ (`3.301694`), $C_7 \cdot \overline{C_7} \ge 7$, $C_{13}^2 \ge 39$, $C_{25} \ge 12$, $G_{27}$ ($\Theta \le 7 < 9 = \vartheta$).

## Directory Layout
- `README.md` — Charter, ground truth, and isolation policy.
- `PROGRAM_PLAN.md` — Chunked roadmap for Program Alpha (Species 1) and Program Beta (Species 2) + Historical Re-Audit Matrix.
- `TEAMS.md` — 5-team architecture, ownership boundaries, and handoff schemas.
- `chunk1/` — Active execution wave:
  - `alpha_audit/` (Team `Alpha-Audit`: Buckets 41 & 44 proof/numerical re-audits)
  - `alpha_anatomy/` (Team `Alpha-Anatomy`: $P_4(3.30)$ saturator $M^*$ extraction & forensic comparison vs. `M=108` and `C_5^4` nonlinear)
  - `beta_inverse_cone/` (Team `Beta-InverseCone`: bare-axiom multi-graph poset polytope + inverse PSD-incomparable cone generator)
  - `beta_audit_nonmatrix/` (Team `Beta-Audit-NonMatrix`: re-audit of Buckets 30, 32, 38, 43 numerical-only / non-self-polar closures)
  - `gamma_verifier/` (Team `Gamma-Verifier`: independent end-to-end verification & `CHUNK1_SYNTHESIS.md`)
