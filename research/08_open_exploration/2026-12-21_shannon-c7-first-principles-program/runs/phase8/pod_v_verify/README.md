# Pod V — Phase 8: independent audit and synthesis (goal round 7)

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 8 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-91 (`solve-p8-v`)
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase8/pod_v_verify/` only.

## Answer

**No complete proof exists in the audited Phase-8 material; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-8 ledger: **32 entries, 0 solution claims**.

Key Phase-8 audited results:
- **Entropy-gap target:** `H(p) ≥ (17/16)L_n` (sufficient for TRMI(1/16) ⇒ conditional Θ≤3.3141480544), stronger `H(p) ≥ (2/3)n ln7`, and H2/collision/norm forms are **UNPROVED for all window global minimizers**; **no certified-global counterexample** found. Exact reductions valid conditional only. All known window candidates pass; tightest u1 hyperplane: H=H2=ln49, gap17 `+.069173`, norm² `1/49=.020408≤m^{17/16}=.0218698`, qx `.74525≤.7986267`, ratio `.09341109`. H deformation at s=.6 passes gap floors but is non-global KKT and fails TRMI(1/8). Outside-window crystal s=.7 fails gap17 `−.004812`; window essential.
- **u1 face:** analytic valid fragment `H(p) ≥ n lnθ` only; nonlinear extreme points exist; target floor unproved. LP/FW/random sampling n≤3 (and sampled n4) shows no violation; n2 max norm² ~.0613<.07468; n3 hyperplane exact equality; n4 full face not enumerated. Max-atom/autocorrelation/pair LPs give θ^{-n} > target, insufficient. Linear K⊥ subclass (k≤n/3, H floor, ratio≥.081726557) is the only proved case; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; pH non-global for s>u1; global-minimizer TRMI strictly (u1,.6] OPEN.
- **Exact α(Q_H²):** rigorous `21 ≤ α ≤ 22`, exact **OPEN {21,22}**; no 22-set; no valid α≤21 proof. Canonical union 90 orbits (raw images 23912), all lifts UNSAT; all MILPs `kTimeLimit` completed:false; w4 all-zero `found_m`/`m` artifacts invalid; w5 SA 2.24M steps 0 new feasible; w3 B&B incomplete. θ-tightness OPEN; no strict multiplicative upper below θ(Q_H); one-way implication only. Pod L root docs absent.
- **Carried:** H3 route dead (exact ρ₂(Q) certs; universal C open, Paley13 rigorous lower C≥1.444393); G_p `p≥.1238182` proved, rest open; Q~ remaining5 hard numeric. No complete proof.

Deliverables: `PHASE8_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, six member dirs with README/submission/scripts/outputs.
