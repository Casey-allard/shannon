# w5_qh_cert — Phase 4 independent certification around Q = Q_H

**Worker:** `c7-s-w5` · **Phase 4** · **tree:** `tree-6be26c8968d658d3` · **task:** `task-68`
**Write scope:** only `runs/phase4/pod_s_spectral/w5_qh_cert/`. Prior phases and other
pods read-only. No git/installs/pycache/protected writes.

## Files

| Path | Purpose |
| :--- | :--- |
| `scripts/q_cert.py` | Independent reconstruction/certification of Q: definition, invariants, exact spectrum, Aut order, α/ω, exact θ algebraic + SDP/LP, anchors. |
| `scripts/qh_worker_audit.py` | Fast audit of Phase-4 worker outputs vs our Q certification; rho2 orbit counts, w2 monomial validity, PSD box witness, VSC tolerance, w4 corner thresholds, anchors. |
| `scripts/verify_phase4.py` | Phase-4 candidate helper: wraps copied `verify_candidate.py` and adds Q validity `≥4`, multiplicative `≥√21`, finite-level-below-θ info flag; `--selftest` / `--candidate`. |
| `scripts/{number_field.py,graphs.py,verify_candidate.py,rho2_eval.py,hom_density_cert.py,verify_phase2.py}` | Read-only helpers copied from Phase 2 for reuse (originals untouched). |
| `outputs/q_cert.json` + `.log` | Q core certification. |
| `outputs/qh_worker_audit.json` + `.log` | Worker cross-check, pass flag and discrepancies/tolerances. |
| `outputs/verify_phase4_selftest.json` + `.log` | Helper selftest (good candidate pass; f(Q)=4.5 fails √21 lower; finite VSC info only). |

## Reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w5_qh_cert
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/q_cert.py
$PY -B -W error scripts/qh_worker_audit.py
$PY -B -W error scripts/verify_phase4.py --selftest --json-out outputs/verify_phase4_selftest.json
```

## Headline results (`outputs/q_cert.json`)

- **Definition:** `S_H=π({-1,0,1}^3\{0})`, `π(x1,x2,x3)=(x2-2x1 mod7, x3-3x1 mod7)`,
  `Q=Cay(Z7^2,S_H)`: **49 vertices, |S_H|=26, 637 edges, 26-regular, connected**.
- **Exact spectrum in Q(cos π/7):** 11 distinct eigenvalue groups with multiplicities
  `[6,6,6,2,6,2,6,6,6,2,1]`; **inertia (n+,n−,n0)=(21,0,28)**; exact vs NumPy max diff
  8.9e-15. Values include 26 (1), 10.34481428 (2), 2.74093881/1.80193774/0.44504187
  (each 6), −0.82908481/−1.51572947/−2 (2/2/6), −1.24697960/−2.33512560/−6.40581321
  (each 6).
- **Aut(Q):** order **294** = 49 translations × point stabilizer 6. Stabilizer counted
  independently by individualization-refinement; all 49 translations verified as
  automorphisms; point-stabilizer orbits have sizes `[1,2,2,2,6,6,6,6,6,6,6]`,
  giving **rank-11 translation scheme**.
- **α(Q)=4 exact:** exactly **735** independent 4-sets; every 4-set maximal (no
  independent 5-extension); witness `[0,2,14,29]` (one of the 735) recorded. **ω(Q)=8:**
  Bron-Kerbosch enumerates all **1,379** maximal cliques: **49 of size 8** (witness
  `[0,1,7,8,17,18,24,25]`) and **1,330 of size 7**; no 9-clique.
- **Exact θ(Q):** `θ(Q)=θ(C7)^3/7 = -35 + 196 cos(π/7) - 168 cos²(π/7)`
  = `5.2167547527405321781756443671030859354091...` (exact Q(cos π/7) arithmetic;
  equals `[−35,196,−168]`). Rational cubic bracket gives interval
  `[5.2167547527405317…, 5.2167547527405322…]`. SDP CLARABEL
  `5.216754757053237` (optimal, min eig −4.0e-11), SCS `5.216754753124771`
  (optimal, min eig −7.0e-12), both within 4.4e-9 of exact.
- **Schrijver θ′=θ:** θ′ SDP CLARABEL `5.216754753736121`, SCS `5.216754750624043`;
  Delsarte/translation LP (HiGHS optimal) `5.216754752740531`; Schrijver LP (f≥0)
  `5.216754752740515`. All within 7e-9 (solver tolerance) of exact θ.
- **θ(Q²)=θ(Q)²=27.214530150240957**: vertex-transitive Lovász-theta strong-product
  multiplicativity (Q is Cayley/vertex-transitive); no 2401-vertex SDP needed.
- **Anchors:** C5 θ=√5, α=2; G27 α=6 exact B&B, θ=9, rank_Q(I−A)=7 ⇒ H_f≤7.

## Worker audit (`outputs/qh_worker_audit.json`, pass=true)

- **w1 ρ2(Q)=4:** values CLARABEL `3.999999989480988` (optimal_inaccurate),
  SCS `4.000000162725427` (optimal). We independently reproduced w1's
  translation-orbit counts on independent subsets: `{1:1, 2:11, 3:28, 4:15}`, total
  **55 variables**, matching `02_rho2_q.json`. CLARABEL is 1.05e-8 below α=4 →
  tolerance noise; exact ρ2≥α=4; SCS 1.63e-7 above. **Finite-level only** (ρ2 is not
  multiplicative); ρ2(Q)=4=α<θ(Q), not an all-n bound.
- **w2 Q-constrained reflexive monomial LP:** all candidates give `f(Q)=√21≈4.582576`
  (below θ(Q)); **all are INVALID**: w2's own validation records connected violations
  (lead_F 1, small_F 31, extended_F 28), disconnected violations (20/24/19), and
  monotonicity false on pool. We independently re-evaluated lead_F/small_F/extended_F
  on `K2+K1` (α=2) with own exact hom counts: f=`0.350567`/`0.504796`/`0.580798`
  (matching w2 to ≤2e-13), all violating validity. So √21 points are finite-testbed
  artifacts, not sub-θ spectral points or Theta bounds.
- **w3 PSD box:** rank-6 witness Gram re-verified: symmetric, diag≈1, min eig
  −3.9e-15, rank 6, all 539 nonedge entries strictly negative (max −0.158035) ⇒
  `r_+(Q)≤6`, `Φ_box(Q)≤7`. r=2..5 only heuristic non-feasible (no impossibility
  proof); upper 7 > θ(Q), so no sub-θ box bound. (Lead shorthand "no rank4": r≤5
  not certified; r6 witness is feasible.)
- **w3 VSC(Q)=5.07864:** CLARABEL `5.078636472520074` (optimal_inaccurate), SCS
  `5.078634660040231` (optimal); gap 1.8e-6; both **>α=4 and <θ(Q)**. Finite-level
  variable-split relaxation only; not multiplicative/all-n, not a proof of
  Θ(Q)≤5.07864.
- **w3 Haemers Q:** existing `04_haemers_qh.json` reports approximate rank-7 witness
  (`loss≈2.3e-18`, max nonedge `5.1e-10`, rank 7) ⇒ numerical H_f(Q)≤7 (weak, >θ(Q));
  residuals are numerical, not exact rational certificates.
- **w4 corners (exact brackets):** Q threshold `λ_Q=49/(4θ(Q))=2.348203160895128>1`,
  so f_λ(Q)=θ(Q) for all λ≤1; Qbar `λ0=θ(Q)/8=0.6520943440925665`, exactly >1/2
  (gap 0.152094…); Kbar2/C3 forces λ≤1/2; Qbar validity α=8 allows λ≤49/64=0.765625;
  product threshold equals λ0. Every λ changing Qbar violates Kbar2 or product;
  wrong-side/VP/antiblocker killed by Qbar α=8. No sub-θ corner mechanism.

## Discrepancies / tolerances

1. **Exact θ(Q) decimal:** the recorded `5.216754752740535` is the double-precision
   rounded value; exact value from `θ(C7)^3/7` is `5.216754752740532178…`
   (difference 2.8e-15). Use the exact algebraic/bracket value for tight tests.
2. **w1 ρ2 CLARABEL below α:** 3.99999998948 is 1.05e-8 below exact α=4
   (`optimal_inaccurate`); SCS above by 1.6e-7. Tolerance noise; report ρ2=4 with
   solver caveat.
3. **w2 √21 monomial candidates invalid** on connected+disconnected graphs and
   non-monotone; never cite as sub-θ bound.
4. **w3 VSC CLARABEL `optimal_inaccurate`**; gap 1.8e-6; both in [α,θ]; finite-level
   only. w3 PSD box r6 witness is numerical PSD (min eig −3.9e-15), strict nonedge
   margin robust; no proof for r≤5 infeasible.
5. **w3 Haemers rank7 witness numerical** (nonedge residual 5.1e-10, loss 2.3e-18),
   not exact; H_f≤7 is weak (>θ).
6. **SDP/LP solver values:** θ CLARABEL +4.3e-9 high, SCS +3.8e-10; θ′ SCS −2.1e-9
   low; Delsarte LP −4e-15. All solver tolerance; exact algebraic/bracket value is
   authoritative.
7. **Anchor C5/G27:** θ(C5)=√5/α=2; G27 α=6, θ=9 exact, rank_Q(I−A)=7 ⇒ H_f≤7.
   No discrepancies.
