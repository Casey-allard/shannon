# w5_qh_cert — Phase 4 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task:** `task-68` · **tree:** `tree-6be26c8968d658d3`
**Status:** complete; no blockers. Write scope only
`runs/phase4/pod_s_spectral/w5_qh_cert/`; prior dirs read-only.

## Deliverables

`README.md`, `submission.md`;
scripts `q_cert.py`, `qh_worker_audit.py`, `verify_phase4.py` (+ copied read-only
helpers `number_field.py`, `graphs.py`, `verify_candidate.py`, `rho2_eval.py`,
`hom_density_cert.py`, `verify_phase2.py`);
outputs `q_cert.json`, `qh_worker_audit.json`, `verify_phase4_selftest.json` + logs.

## Certified Q results (`outputs/q_cert.json`)

- Q = Cay(Z7²,S_H), `S_H=π({-1,0,1}³\{0})`, π(x1,x2,x3)=(x2−2x1, x3−3x1) mod 7:
  **49 vertices, |S_H|=26, 637 edges, 26-regular, connected**.
- **Exact spectrum in Q(cos π/7):** 11 distinct eigenvalue groups; **inertia
  (n+,n−,n0)=(21,0,28)**; exact-vs-NumPy max diff 8.9e-15.
- **Aut(Q) order 294** = 49 translations × stabilizer 6 (independent
  individualization-refinement count; all translations verified automorphisms).
  Point-stabilizer orbits `[1,2,2,2,6,6,6,6,6,6,6]` ⇒ **rank-11 translation scheme**.
- **α(Q)=4 exact:** 735 independent 4-sets; every 4-set unextendable ⇒ no independent
  5-set; witness `[0,2,14,29]`. **ω(Q)=8:** all 1,379 maximal cliques enumerated
  (49 size 8 witness `[0,1,7,8,17,18,24,25]`, 1,330 size 7); no 9-clique.
- **Exact θ(Q)=θ(C7)³/7=−35+196cos(π/7)−168cos²(π/7)**
  =`5.216754752740532178…` (exact Q(cos π/7) arithmetic, rational cubic bracket).
  θ SDP CLARABEL `5.216754757053237`, SCS `5.216754753124771` (both optimal).
  θ′ SDP CLARABEL `5.216754753736121`, SCS `5.216754750624043`.
  Delsarte/translation LP `5.216754752740531`; Schrijver LP `5.216754752740515`
  (HiGHS optimal). **θ′=θ=Delsarte LP=θ** within ≤7e-9 solver tolerance.
- **θ(Q²)=θ(Q)²=27.214530150240957** by vertex-transitive strong-product theta
  multiplicativity (Q is Cayley/vertex-transitive).
- **Anchors:** C5 θ=√5, α=2; G27 α=6, θ=9, rank_Q(I−A)=7 ⇒ H_f≤7.

## Worker audit (`outputs/qh_worker_audit.json`, pass=true)

- **w1 ρ2(Q)=4:** CLARABEL `3.999999989480988` (optimal_inaccurate), SCS
  `4.000000162725427` (optimal). Independently reproduced translation-orbit counts
  `{1:1,2:11,3:28,4:15}` → **55 variables**, matching w1. CLARABEL 1.05e-8 below α=4
  is tolerance noise (exact ρ2≥α=4); SCS +1.63e-7. **Finite-level only**, not Theta bound.
- **w2 Q-reflexive monomial candidates:** all give f(Q)=√21≈4.582576<θ(Q), but
  **all INVALID**: connected violations (lead_F 1, small_F 31, extended_F 28),
  disconnected violations (20/24/19), monotonicity false. Independently re-evaluated
  lead_F/small_F/extended_F on `K2+K1` (α=2) with own exact hom counts:
  `0.350567/0.504796/0.580798` (match w2 ≤2e-13), all violate validity. Not sub-θ
  spectral points or Theta bounds.
- **w3 PSD box:** rank-6 witness Gram re-verified (diag≈1, min eig −3.9e-15, rank 6,
  all 539 nonedge dots strictly negative, max −0.158035) ⇒ `r_+(Q)≤6`,
  `Φ_box(Q)≤7`; r=2..5 only heuristic non-feasible (no impossibility proof); upper
  7>θ(Q), no sub-θ box bound.
- **w3 VSC(Q)=5.07864:** CLARABEL `5.078636472520074` (optimal_inaccurate), SCS
  `5.078634660040231` (optimal; gap 1.8e-6); both >α=4 and <θ(Q). **Finite-level
  variable-split value only**; not multiplicative/all-n, not a Θ(Q) bound.
- **w3 Haemers:** existing `04_haemers_qh.json` approximate rank-7 witness
  (loss 2.3e-18, max nonedge 5.1e-10, rank 7) ⇒ numerical H_f(Q)≤7 (weak, >θ(Q));
  not an exact rational certificate.
- **w4 corners (exact bracket):** Q threshold `λ_Q=49/(4θ(Q))=2.348203160895128>1`
  ⇒ f_λ(Q)=θ(Q) for all λ≤1; Qbar `λ0=θ(Q)/8=0.6520943440925665>1/2` (Kbar2/C3
  forces λ≤1/2); Qbar α=8 validity λ≤49/64=0.765625; product threshold=λ0.
  Wrong-side/VP/antiblocker killed by Qbar α=8; no sub-θ corner mechanism.

## Discrepancies / tolerances

1. Recorded `θ(Q)=5.216754752740535` is double-rounded; exact is
   `5.216754752740532178…` (difference 2.8e-15). Use exact algebraic/bracket value.
2. w1 ρ2 CLARABEL `optimal_inaccurate`, 1.05e-8 below α=4 → tolerance noise;
   report ρ2(Q)=4 with solver caveat; finite-level only.
3. w2 √21 monomial candidates invalid on connected+disconnected graphs and
   non-monotone; not a sub-θ bound.
4. w3 VSC CLARABEL `optimal_inaccurate`; solver gap 1.8e-6; finite-level only.
   PSD box witness numerical PSD (min eig −3.9e-15) with robust negative nonedge
   margin; r≤5 infeasibility not proved.
5. w3 Haemers rank-7 witness numerical (nonedge residual 5.1e-10), weak bound >θ.
6. SDP/LP values within solver tolerance; exact algebraic θ authoritative.
7. No discrepancies in C5/G27 anchors; helper selftest passes (good candidate pass,
   f(Q)=4.5 fails √21 lower, finite VSC info-only).
