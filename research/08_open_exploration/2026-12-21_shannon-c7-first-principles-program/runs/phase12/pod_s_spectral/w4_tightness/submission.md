# Submission — c7-pod-s/c7-s-w4, Phase 12 (task-105)

**Scope:** `runs/phase12/pod_s_spectral/w4_tightness/` only. Prior dirs read-only.

## Results

- **Equality/lifting verified.** For any line H≤F7^4 with H∩D4={0}, Q_H=Cay(F7^4/H,S distinct D4 cosets), even when π:C7^4→Q_H not injective: preimage of independent set is independent; H-invariant independent set descends (adjacent cosets have reps differing in D4; translate by H). Hence α^H(C7^{4n})=7^n α(Q_H^n), Θ(C7)^4≥7Θ(Q_H). Since θ(Q_H)=θ(C7)^4/7, 7Θ(Q_H)≤Θ(C7)^4≤7θ(Q_H); so Θ(Q_H)=θ(Q_H) for ANY theta-tight H ⇒ Θ(C7)=θ(C7). Contrapositive: Θ(C7)<θ(C7) ⇒ Θ(Q_H)<θ(Q_H) all H. Sufficient not necessary.
- **Theta resolution (cited w1/w5; our flawed LP probe removed):** six theta-tight reps `(0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)` with θ=17.3074561721845; non-tight `(0,0,1,2)` θ=11.0069156990 and `(0,1,1,3)` θ=16.5768640430.
- **Alpha:** our HiGHS run rep (0,1,2,3): lower α≥14, dual bound19 at120s timeout (not exact); w3 trivial floor14. Theta upper α≤17; exact α∈[14,17] open. Six tight reps' exact alpha open.
- **Alpha(Q_H²):** θ(Q_H)²=299.548039152089 ⇒ α≤299; ≥300 impossible if θ correct. Baseline product 14²=196; no new Q² set constructed. Thresholds: ≥260 beats known C7 lower B via Θ(C7)^4≥7√M ((B^4/7)²=259.603); ≥290 gives sqrt17.0294 signal; ≥300 contradiction. No theta-tightness obstruction found; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_quotient_build_alpha.py`, `scripts/03_summary.py`; `outputs/01_equality_and_targets.json`.
