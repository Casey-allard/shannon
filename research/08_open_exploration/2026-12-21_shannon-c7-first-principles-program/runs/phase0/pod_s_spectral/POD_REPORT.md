# Pod S — POD_REPORT (Phase 0)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (Lead Pod S — spectral point / weighted-C5 / graph-limit upper bounds) |
| Timeline tree | `tree-6be26c8968d658d3` |
| Shared task | `task-46` |
| Phase | 0 (diagnose the exact object; definition-first) |
| Members | lead `c7-pod-s` + exactly five direct workers `c7-s-w1..w5` (no backups/extra agents) |
| Write scope | `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/` only |
| Corridor | **unchanged**: `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no all-n bound below θ obtained |
| Status | Phase-0 deliverables complete; main candidate formalized with exact missing lemma; one program-level audit finding reported to root |

---

## 1. Bottom line

1. **Formal candidate (OBJECT.md):** the **asymptotic-spectrum (Fekete) closure**
   of a non-multiplicative upper bound, instantiated at the level-2 Lasserre /
   degree-4 SOS bound `ρ_2`:
   `F_2(G) = lim_{n→∞} ρ_2(G^{⊠n})^{1/n}`.
   **Closure Theorem (proved):** if `ρ` satisfies normalization (H1),
   cohomomorphism monotonicity (H2), bounded submultiplicativity (H3)
   `ρ(G⊠H)≤Cρ(G)ρ(H)`, and validity `ρ≥α` (H4), then `F_ρ` exists (Fekete), is
   monotone, strong-product submultiplicative, `F_ρ≥Θ`, normalized, and
   `F_ρ(G)≤C^{1/n}ρ(G^{⊠n})^{1/n}` for every `n`. Hence `ρ(C7^{⊠n})<θ^n/C` for
   one `n` proves `Θ(C7)<θ`.
   **Exact missing lemma (ML-F2):** prove (H2)+(H3) for `ρ_2` with some `C`
   (C5² forces `C≥ρ_2(C5²)/ρ_2(C5)²≥5/4=1.25`) **and** the asymptotic strict
   drop `liminf_n ρ_2(C7^{⊠n})^{1/n}<θ(C7)` with enough margin to absorb
   `C^{1/n}`. Recorded finite-level values are quantitatively insufficient
   (`C≥1.25` ⇒ `n=1` bound `≥3.75>θ`; recorded `C7^4` level-2 `+` root
   `3.272087` gives `1.25^{1/4}·3.272087≈3.4598>θ`). Prior record's
   constant-degree SOS ceiling suggests `F_2(C7)=θ` is the plausible outcome;
   this is a formal mechanism, not evidence of a drop.
2. **Program-level audit (BLOCKER.md §A, LEDGER S0) — most important finding:**
   the campaign-recorded implication "`C(C5,P)<λ(C5,P)` for some full-support
   `P` ⇒ `Θ(C7)<θ`" is **not established as written; the direction is
   reversed**. Step-19 primary text: letter inequality `Θ(C7)^5 ≥ Θ_w(H6)` and
   Thm D2 `Θ_w(P*) ≤ Θ_w(H6) ≤ 322+Θ_w(Q)`; both put weighted-pentagon
   capacities on the lower-bound side of `Θ(C7)^5`. The synthesis lines
   (`STEP21_SYNTHESIS.md:89–93`, `spectral_synth/README.md:120`,
   `construct_synth/README.md:81`) assert the opposite without proof. Worker
   w1 found it; lead re-checked the primary lines; root acknowledged and
   notified other pods / will correct the program diagnosis. Needed: a genuine
   new reduction from weighted-pentagon upper bounds to `Θ(C7)`, or a theorem
   producing a sub-θ spectral point from a strict fixed-type gap.
3. **New proved collapse/structural results:**
   - **Theorem W3-1 (w3):** the new two-replica / arbitrary mixed-entangled
     test-state functional `B_n(P,U)=−(1/n)log max_{ρ≽0,trρ=1} min_{x∈T_P^n}⟨v_x,ρv_x⟩`
     is a valid finite-level upper bound and satisfies
     `lim_n B_n(P_n,U)=λ_U(P)`, `min_U lim B_n=λ(C5,P)` exactly; Rényi-`k`
     purity family is no stronger than `k=∞`. So this whole entangled-test-state
     refinement cannot beat Marton `λ` asymptotically.
   - **Free-skew-field fitting rank (w4):** `H_nc^F(G)=H^F(G)` ordinary Haemers
     minrank for every field (generic scalar specialization of a rank
     factorization); fractional version `=H_f^F`; values `H_nc(C5)=3`,
     `H_nc(C7)=4`, `H_f(C7)=7/2` — killed.
   - **Exact corner kills:** angle-threshold `C_t` (w2) fails C3 at `K̄2`
     (`max(x1+x2)=1+t>1`) and over-kills C5 for every `t>0`; lead's leaky
     corner `C_ε` gives C5 radius `(√5+2.764ε)/5 ⇒ f(C5)<√5` for every `ε>0`;
     power-projection `proj_1 VP(G^k)` gives `f(C5)≤1`; Rényi corner fails
     (C3)/(P3); Schrijver θ′=θ on tested graphs/types (w1).
   - **Exact PSD sign-rank item (w4):** `Φ_Box(C7²)∈[10,11]` with integer
     rank-10 Gram certificate; `Φ_Box(C7²)≥10>9=Φ_Box(C7)²` nonmultiplicative;
     G27 `Φ_Box≈9>7` fails quality gate; conditional even-power lemma
     `1+r_+(C7^{2k})≤11^k ⇒ Θ(C7)≤√11<θ` is recorded as conditional only.
4. **Exact calibration (CALIBRATION.md, w5):** C5 `θ=√5` exact `Q(√5)` primal
   and dual certificates + orthonormal representation; `α(C5)=2, α(C5²)=5,
   α(C5³)=10` exact, `α(C5⁴)=25`; G27 `SRG(27,10,1,5)`, `α=6`, exact rank-7
   fitting matrix `I−A` over Q (rational factorization), `θ(G27)=9`; C7
   `θ=3.3176672073940953927…` exact root of `t³+7t²−49t+49`, exact
   `Q(cos π/7)` primal/dual SDP; `α(C7)=3`, `α(C7²)=10` exact (10-witness),
   `α(C7³)=33` cited; W32.3 window/table; independent
   `verify_candidate.py` (7-fixture selftest).
5. **Weighted-C5 anchors and type-adaptive candidate (w1/w3):**
   `q=(359,19,8,8,348)`, `|q|=742`; `p*=(0.7009033291,0.0131837250,0.0102275548,0.0084503762,0.2672350149)`
   is the **theta-optimal type, not q/742**; `θ_w=367.5885577389`,
   `λ(U)=log√5`, `λ(P2)=0.7599959553`, `λ(p*)=0.1417522586`, `H(p*)=0.7460183252`;
   `α_w=367,134753,49475407`. Candidate `F_pin=min(F_θ,F_{H_f})` (w1): valid
   all-n type-class upper bound, exact uniform-C5 pin `log√5`, `f_pin≤θ`,
   `f_pin(G27)≤7`; missing `∃P: F_{H_f}(C5,P)<λ(C5,P)` (at `p*` needs
   `≥1.066e-4` nats to break C23; natural gadget gives `≈0.151>λ`), and
   **excluded by W32.3 as a θ-dominated C7 spectral-point route**.

---

## 2. Object / laws / calibration / blocker (required Phase-0 summary)

- **Candidate object:** `F_2(G)=lim_n ρ_2(G^{⊠n})^{1/n}` — Fekete/asymptotic-spectrum
  closure of the level-2 Lasserre (degree-4 SOS) bound `ρ_2`.
  General form `F_ρ` per Closure Theorem. Domain: all finite simple graphs.
- **Normalization/closure:** `F_2(G)≥α(G)`, `F_2≥Θ`; `F_2(K1)=1`,
  `F_2(K̄_m)=m`, `F_2(K_n)=1`.
- **Monotonicity:** cohomomorphism monotonicity `G≤_c H ⇒ F(G)≤F(H)` (from
  (H2); (H2) for `ρ_2` empirically tested on 201 pairs, unproved).
- **Multiplicativity:** submultiplicative `F(G⊠H)≤F(G)F(H)` (from (H3), proved
  in closure theorem); spectral point if `F` is additive under disjoint union
  (open for `F_2`); otherwise Zuiddam gives a spectral point `≤F_2`.
- **Evaluation target:** `F_2(C7)<θ(C7)=3.3176672073940954`; equivalent to
  `∃n: Cρ_2(C7^{⊠n})<θ^n`.
- **Exact missing lemma:** (ML-F2) in `BLOCKER.md` §B.1 — (H2)+(H3) for `ρ_2`
  and `liminf_n ρ_2(C7^{⊠n})^{1/n}<θ` with margin; falsifiers: any `n` beating
  the bound or a proof the limit is `θ`.
- **Alternates in `LEDGER.md`:** typed pin `F_pin` (S14, blocked by missing (E)
  + W32.3), conditional PSD-box `CB` (S20), and all killed candidates with exact
  reasons.

---

## 3. Worker outcomes (all five completed)

| Worker | Directory | Outcome / key results |
| --- | --- | --- |
| `c7-s-w1` | `w1_weighted_c5/` | Verified weighted-C5 anchors/`λ`; Schrijver θ′ and Lasserre-2 kills; exact type-class θ=α on all 120 types n=2–4; `F_pin` candidate; **audit of weighted-C5 reduction**; W-01 correction (`H_f` is a spectral point). |
| `c7-s-w2` | `w2_graphlimit_corner/` | Framework derivation + exact W32.3 window; **Closure Theorem + `F_2` candidate**; calibration `ρ_2`; kills `C_t`, power-projection, Rényi; C4 pullback LP diagnostic. |
| `c7-s-w3` | `w3_entropy_type/` | High-precision Marton `λ` with two-sided certificates; **Theorem W3-1 collapse** of two-replica/entangled test-state functional; Rényi-`k` dominance; calibration. |
| `c7-s-w4` | `w4_beyond_closed/` | **`H_nc=H` theorem and fractional collapse**; matrix-norm fitting `=n` kills + exact nonmultiplicativity witnesses; exact PSD sign-rank `Φ_Box(C7²)∈[10,11]` integer certificate; conditional CB; G27 numeric; full calibration/ledger. |
| `c7-s-w5` | `w5_calibration/` | Exact `Q(√5)`/`Q(cos π/7)`/rational certificates for C5/G27/C7; exact finite alphas; W32.3 exact window; `verify_candidate.py` independent helper; prior-art ledger with file:line refs; numeric discrepancies. |
| lead `c7-pod-s` | `lead/` | Coordination, window arithmetic, killed `φ_t` and leaky-corner probes, audit re-check, synthesis + top-level deliverables. |

---

## 4. Files / reproduce

Top level of `runs/phase0/pod_s_spectral/`:
`OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md`, `POD_REPORT.json`, `README.md`.

Each member directory has `README.md`, `submission.md`, `scripts/`, `outputs/`.
Python invocation used everywhere:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.
No git commands, no package installs, no compiled binaries, no `__pycache__`;
no writes outside this pod directory; protected/prior paths read-only.

## 5. Honest limits / what changed

- Corridor unchanged; no all-n bound below θ; no new spectral point.
- Weighted-C5 flagship route is not a proved route to `Θ(C7)<θ` as recorded
  (audit); the weighted-pentagon capacity gap remains an open independent
  problem.
- Main candidate `F_2` is a genuine new formal mechanism (Closure Theorem) but
  its evaluation at `C7` is open and plausibly `θ`-tight.
- New proved collapses shrink the space of plausible mechanisms: entangled
  test-state entropy ⇒ Marton `λ`; free-skew-field rank ⇒ ordinary minrank;
  angle/leaky θ corners over-kill C5; norm fitting trivial.
- Next things a follow-up round could try: prove/refute (H2)+(H3) asymptotics
  for a *different* `ρ` with a plausible strict drop; a genuinely new crossed
  corner family (`C_f(C7)⊋TH(C7bar)`, `C_f(C7bar)⊊TH(C7)`); repair the
  weighted-C5 reduction; test conditional `CB` at `C7^4`; find a new
  non-θ-dominated nonmultiplicative functional whose Fekete rate is `<θ`.
