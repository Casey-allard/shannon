# Pod V — Phase 7: independent audit and synthesis (goal round 6)

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 7 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-87 (`solve-p7-v`)
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase7/pod_v_verify/` only.

## Answer

**No complete proof exists in the audited Phase-7 material; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-7 ledger: **39 entries, 0 solution claims**.

Key Phase-7 audited results:
- **Weak-TRMI constant:** the implication "any positive uniform β on [u1,3/5] for all n/global minimizers ⇒ Θ(C7)<θ" is a **valid conditional theorem**, independently verified: `Theta(C7) <= θ exp(−∫_{u1}^{3/5} x_β(s) ds/s) < θ`. Rigorous conditional intervals: β=1/16→3.31414805, 1/32→3.31613648, .05→3.31498179, .09→3.31216156, β0=.081726557→3.31277934, .005→3.31748379, all <θ. **No TRMI(β) for any β>0 is proved**; no counterexample-to-all-positive-β found.
- **Linear K⊥ family:** polynomial (Alon–Füredi) rate bound `k/n<=1/3`; every linear K⊥ uniform-code minimizer has ratio `R>=δ0/lnθ=.08172655709>1/16`; direct sums attain `.093411091947`. So this family cannot drive ratio→0 and cannot refute any positive β; safe bound β≤.08172655709. Nonlinear u1 face and s>u1 global minimizers remain uncontrolled; sufficient entropy floor `H>=(2/3)n ln7` holds all known window candidates but is unproved and fails outside window.
- **Only proved TRMI(1/16) subclass:** u1 uniform linear-code minimizers (R≥.081726557>1/16). TRMI(1/8) remains refuted at s=u1 by p_H ratio .0934110919; all-KKT/SOSC class refuted interior; p_H not global for s>u1 (p1⊗p2 strictly lower energy); global-minimizer TRMI on strictly (u1,.6] remains OPEN.
- **Exact α(Q_H²) status:** rigorous `21<=α(Q²)<=22`, exact **OPEN {21,22}**; no 22-set; no valid α≤21 proof. Known canonical 90 Aut-orbits all lifts UNSAT; all resumed MILPs `kTimeLimit completed:false`; w3 transient all-zero orbit91 bug fixed/retracted; w5 CSP 171 patterns UNSAT not exhaustive. θ-tightness OPEN; no strict multiplicative upper below θ(Q_H); one-way implication only. Pod L Phase-7 root docs absent.
- **Carried:** H3 route dead (exact rho2(Q) certs; universal C open); G_p `p>=.1238182048518635` proved, p<p*/G_p≥H_f/top-k product open, no subtheta; Q~ remaining 5 hard candidates numeric; no complete proof.

Deliverables: `PHASE7_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, six member dirs with README/submission/scripts/outputs.
