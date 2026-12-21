# Pod L — PHASE 2 POD REPORT

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-58` (`solve-p2-l`).
**Phase-2 dir:** `runs/phase2/pod_l_lower/`.
**Full report:** `PHASE2_RESULTS.md`; blockers: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

---

## Executive verdict

`Θ(C7)` remains open; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
The eight 49-vertex quotient graphs `Q_H` are **one isomorphism class**; their
theta-tightness is **undecided** — no proof of `Θ(Q)=θ(Q)` (which would imply
`Θ(C7)=θ`) and no strict upper obstruction `Θ(Q)<θ(Q)` was found. No new
equality construction.

## Key results

1. **Isomorphism/structure.** All eight `Q_H` are `GL(2,7)`-isomorphic to
   `Q=Q_{⟨(1,2,3)⟩}`. `Q`: 49 vertices, 637 edges, 26-regular, connected,
   diameter 2, 3038 triangles, vertex-transitive; `Aut(Q)=Z7²⋊C6` order
   **294**; rank-11 symmetric translation association scheme; 11 distinct
   eigenvalues in cubic Galois groups; not SRG, edge-regular,
   distance-regular, PDS, Paley(49), or a 7-vertex product. `S_H` is a union
   of 21 affine cube frames (168 matrices in `GL(2,7)`).
2. **Exact small parameters.** `α(Q)=4` exact (735 max 4-sets; counts
   `1,49,539,1372,735,0,0`); `ω(Q)=8`; `8≤χ≤15`;
   `θ(Q)=θ(C7)³/7=5.216754752740535` exact; rational PSD upper certificate
   `437986921/83956736=5.216816921`.
3. **Upper-bound screens all equal θ(Q).** Delsarte LP
   `=5.216754752740533=θ(Q)`; Schrijver `θ′=θ(Q)` on Q and Q² and
   `θ′(Q^n)=θ(Q)^n` for all `n`; symmetry-reduced
   `θ(Q²)=θ(Q)²=27.214530150240957` (66 orbits, 45 free vars, primal/dual
   agree 1.8e−12). Fractional clique cover `49/8=6.125`; complement theta
   `49/θ(Q)=9.3928`. Haemers probes no rank ≤5 (F2 CSP rules only the
   symmetric rank-5 ansatz); fractional Haemers not implemented.
4. **Powers and all-n bounds.** `α(Q²)∈[20,27]`: verified non-product 20-set
   (projections 17×10), upper `floor(θ(Q)²)=27`; corrected MILP timed out.
   `α(Q³)∈[80,141]`: product `20×4=80` verified; greedy 56. All-n
   `Θ(Q)≥√20=4.472135955`; coset lifts give verified 980-word `C7^6` code
   (rate 3.151647805) and 27440-word `C7^9` code. Threshold to beat certified
   `C7` baseline via Q is `B³/7≈4.9438`; equality needs `θ(Q)=5.21675`.
5. **Homomorphisms.** `C7²↠Q` bijective (168 maps); `C7³↠Q` quotient;
   `Θ(Q)≤Θ(C7)²` and `≤Θ(C7)³/7`; no `Q→` triangle-free/`C7^m`; no
   surjective `Q↠C7^m`; no smaller quotient reduction.
6. **Equality architecture.** Umbrella/Fourier defect identity on Q; flat
   representation rank 17, handle `1/√θ(Q)=0.4378242272`; finite defects for
   max 4-sets and 16-set Q² are far from tight but not an asymptotic
   refutation.
7. **Audit record.** Early w1 `q2_milp.json` (malformed constraints,
   non-independent "10-set") and `q2_delsarte_lp.json` (infeasible n=1, sign/
   allowed reversed) were flagged by Pod V `c7-v-w1` and w4; w1 fixed both
   scripts, old artifacts overwritten/discarded, corrected MILP timed out.
   No invalid values are cited in this report.

## Deliverables (all present)

Root: `PHASE2_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`. Members `members/c7-pod-l`, `c7-l-w1`…`c7-l-w5` each
with `README.md`, `submission.json`, `scripts/`, `outputs/`.

## Status

Phase 2 complete. **Open:** Q★ (`Θ(Q)=θ(Q)`?), fractional Haemers/new
multiplicative obstruction, exact `α(Q²)`/`α(Q³)`, all-n construction
approaching `θ(Q)`, uniform Fourier-defect gap. Conditional retained:
`Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)`.

All runs CPU-only (`CUDA_VISIBLE_DEVICES=""`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`); no installs, network,
git, pycache/binaries, or protected/old-path writes. Only
`runs/phase2/pod_l_lower/` written.
