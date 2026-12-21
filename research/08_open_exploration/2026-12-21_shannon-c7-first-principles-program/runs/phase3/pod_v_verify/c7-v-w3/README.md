# c7-v-w3 — Phase-3 independent adversarial audit of Pod L (Q_H theta-tightness / upper bounds)

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-65`.
**Write scope:** `runs/phase3/pod_v_verify/c7-v-w3/` only (phase0–2 read-only).
**Env:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Final status (2026-12-21 ~19:33Z)

Audited Pod L phase-3 root `PHASE3_RESULTS.md` (14:27 rev) + lead/w1–w5 `README.md`, `submission.json`, `scripts/`, `outputs/`.
Poll log `outputs/pod_l_phase3_poll.log`.

**Verdict: no complete proof / no equality; no strict all-n upper bound below `theta(Q)`; no corridor change.**
New rigorous **finite** interval **`21 <= alpha(Q^2) <= 23 < theta(Q^2)=27.214530150240957`** (level n=2 only; not an all-n `Theta(Q)` bound). Exact `theta(Q)=theta(C7)^3/7=-35+98y-42y^2` independently field-verified for all eight H. One wording overclaim: root/w3 `Theta(Q)=theta(Q) ⇔ Theta(C7)=theta(C7)` — only `⇒` and its contrapositive are proved.

## Deliverables

- `submission.json` — 9 candidate verdicts, 8 errata/scope notes, receipts.
- `submission.md` — full report (verdict table, independent receipts, errata).
- `scripts/` — `qh_core.py`, `qh_fourier_indep.py`, `qh_delsarte_q2.py`, `audit_fiber_bound.py`, `audit_alpha_q2.py`, `verify_exact_theta.py`, `build_submission.py`.
- `outputs/` — `exact_theta_identity.out`, `exact_theta_certificates_verified.{json,out}`, `qh_core_check.out`, `qh_fourier_indep.json`, `qh_delsarte_q2.json`, `audit_fiber_bound.{json,out}`, `audit_alpha_q2.{json,out}`, `pod_l_phase3_poll.log`.

## Key independently reproduced results

1. **Exact θ(Q)**: all 8 H, Pod V w1 phase-2 circulant primal/dual certificates verified in my own `Q(y)` arithmetic: x0=1/49, all 49 primal eigenvalues ≥0, primal objective `-35+98y-42y²`; all 49 dual eigenvalues ≥0, dual objective same; dual stationarity and normalization exact. **ALL EIGHT CERTIFIED.** Exact identity `theta(C7)^3/7 = -35+98y-42y^2` verified mod `y^3-y^2-2y+1`.
2. **θ(Q²)=θ(Q)²**: independent orbit Fourier LP θ=27.214530150240986, θ′=27.214530150240968; full Delsarte LP=27.214530150240744; θ(Q)²=27.214530150240957 (≤3e-13). Q: SDP θ=5.2167547527836655, θ′=5.216754752750511, Delsarte=5.216754752740532, Fourier=5.216754752740542, complement=9.392812643580514 (θ·θ̄=49). No gap beyond solver tolerance.
3. **Finite α(Q²)**: independent α(Q)=4 MILP optimal, ω=8, clique8, Aut294, coverage48 → row-fibre orbit ≤24. Independent Bron–Kerbosch: 1379 maximal cliques `{8:49,7:1330}`; independent HiGHS ILP over all cliques max Σm=23 (status optimal; integral m sum23 feasible); size8-only gives24. Combined **21≤α(Q²)≤23**. Independent 21-set: 0 conflicts; lift 1029 distinct words/0 conflicts in C7^6; rate3.1773805236628263. Lead early `alpha=24` artifact correctly retracted (76 conflicts).
4. **G′ / θ(G′)/fractional Haemers**: w2/w3/w4 structure data consistent; θ(G′) SDP not solved, no θ(G′)<26/value claimed; fractional Haemers bounds only `sqrt21≤Θ(Q)≤H_f≤6.125`, no presentation below θ. Nothing bounds Θ(Q) strictly below theta(Q).
5. **Finite≠all-n**: α supermultiplicative (C5 counterexample); α(Q²)≤23 does not give Θ(Q)≤√23 or √24. Root correctly makes no such claim.

## Errata summary

- Root `PHASE3_RESULTS.md` lines22–23/205 + w3 A1: `⇔`/"iff" overclaim; only forward `Θ(Q)=θ(Q)⇒Θ(C7)=θ` and contrapositive `Θ(C7)<θ⇒Θ(Q)<θ(Q)` proved. Fix wording.
- w2/w4 worker docs stale `[21,24]`/`alpha(G')∈[20,23]`; root `[21,23]`/`[20,22]` authoritative after upper23.
- w2 fractional clique cover 26.125: lower bound for that method, not θ(G′) upper bound (w2 does not claim one).
- Retraction of lead exact-alpha artifact correct; no residual claim.
- θ′ exact equality only numerical (~1e-11); no separate exact Q(y) θ′ certificate located (θ exact is certified).
- Finite strict gap is n=2 only; no all-n Θ(Q) or Θ(C7) proof.

**Bottom line:** Θ(Q)=θ(Q) remains open; no multiplicative upper bound below θ(Q); no fractional Haemers presentation below θ; θ(G′) open. Strict finite gap `21≤α(Q²)≤23<27.21453` is real but finite-level only and does not refute theta-tightness nor prove `Θ(C7)<θ`. Corridor unchanged: `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.
