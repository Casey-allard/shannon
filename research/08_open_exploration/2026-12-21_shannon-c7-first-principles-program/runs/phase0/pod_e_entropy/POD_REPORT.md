# POD E REPORT — entropy / global optimization / proportional-rank mechanisms

**Program:** Shannon C7 first-principles program · **Phase:** 0
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-49`
**Lead:** `c7-pod-e` · **Members:** `c7-pod-e` + `c7-e-w1`, `c7-e-w2`, `c7-e-w3`,
`c7-e-w4`, `c7-e-w5` (6 total; exactly 5 direct workers spawned in one parallel batch).
**Write scope:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/`.
**Corridor:** unchanged — `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
No finite-level number below is a `Theta(C7)` bound; conditional statements are labelled.

---

## CORRECTION (2026-12-21, from Pod S w1 audit, verified against primary Step-19 synthesis)

**The claimed implication `C(C5,P) < lambda(C5,P) => Theta(C7) < vartheta` is NOT
established as written and must not be used as a strict-branch route.** Primary
Step-19 lines: the letter inequality is `Theta(C7)^5 >= Theta_w(H6)`, and
`Thm D2` is `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)`. Both put
`Theta_w(P*)` on the **lower-bound side** of `Theta(C7)^5`. An upper bound below
`vartheta` on a weighted C5 object therefore does not upper-bound `Theta(C7)`
without a new reduction. Weighted-C5 is an open separate question and possibly a
lower-bound-side object, not a proven strict-branch route. The primary TRMI/EOH
entropy–overlap candidates, the collective-handle collapse proof, the
convex-corner no-go analysis, and the mixed-LM results are unaffected.

---

## 0. Launch status and governance

- Read campaign `DIAGNOSIS.md`, `PLAN.md`, `README.md`; repo `PLAN.md` §Track W/M/C1;
  prior reports: weighted-C5 type-adaptive W-01, C1/SP stress test, Step-21
  `spectral_synth` S1/S3/S4, cycle-20/21 mixed-LM, `2026-12-18_m3-global-certificate`,
  grand-blackboard `W6_C1`/`W6_SP`, `c1-at-n4`/`c1-at-n5`.
- Claimed `task-49` (rev2, in_progress).
- Spawned the five workers in one parallel batch; no backups or extra agents.
- Wrote shared `POD_BRIEF.md`; every member wrote only in its own
  `members/<name>/` dir with `README.md`, `submission.json`, `scripts/`, `outputs/`.
  All Python runs pinned: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs, no git, no
  protected-path edits, no pycache.
- Lead reported launch status to parent `lead` at task start.

## 1. Outcome in one screen

1. **Primary track (entropy/global minimizers):** two concrete new all-`n` inequality
   candidates on the global minimizers of `m_n(s) = min_{p in Delta} p^T W_s^{tensor n} p`:
   - **TRMI(1/8)** (w1): `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` on `s in [u1,3/5]`.
     Holds at all computed window minimizers n=1,2,3 (min ratio `0.145288` at the
     saved exact n=3 `p*`), exact rational interval certificate on the n=1 Branch-A
     window, distinct from C1/LC/SP/ED; fails at `s=1` crystals and unscaled forms;
     conditional on it `Theta <= 3.3140073572 < vartheta`.
   - **EOH(9/20,1/2)** (w4): `Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2}` on
     `s in [14/25,3/5]`. Holds at n=1 (12 rational s), n=2 exact KKT, n=3 `p*`
     (min ratio `0.452159`), dense grids; fails exact local KKT minima `S62`/`S65`
     (`0.340542`/`0.358362`) and delta mixtures; conditional on it
     `Theta <= 3.3165802608 < vartheta`.
   - Proved all-n structural lemmas: reverse entropy–slope envelope
     `Delta <= F_s(Lambda)`, atom cap `p_x<=m_n(s)`, support/cap-defect entropy,
     crystal equivalence, exact n=1 phase diagram, `alpha(C7^2)=10` with 980 max codes.
2. **Weighted-C5 / corner track:** new **collective-handle theta entropy**
   `Lambda_coll(U,P)` (symmetrized Bessel / Bombieri–Fock norm) is a valid
   type-adaptive bound and calibrates exactly to `log sqrt(5)` on uniform C5, but is
   **proved to collapse exactly to Marton's theta entropy** `lambda_U(P)` for every
   orthonormal representation and type (`f_coll = vartheta`, C7=3.317667, G27=9, no
   strict gap). Asymmetric direct-handle extension isolates the symmetrization lemma
   SL (`M_n(U,P)=||m_{P,n}||`; tested n<=4 to `<1.2e-9`). Natural convex-corner
   families and the literal VP sandwich are refuted/obstructed (`f(C7)<=7/3<alpha`
   for any corner containing `VP(C7)`; `C_theta=TH(bar G)` cannot be improved by
   restricting; blends/caps conflict between C7 window and G27 and fail C3/C4).
   The weighted-pentagon gap remains open as a separate weighted-C5 question;
   W-01's fractional-Haemers kill is a uniform-calibration failure only, not a
   proof of no non-uniform gap. Per the correction above, no strict weighted-C5
   gap is currently known to imply `Theta(C7)<vartheta`; a genuine admissible
   spectral point/corner with `f(C7)<vartheta` would still directly upper-bound
   `Theta(C7)` by its defining property, but that is a different object.
3. **Mixed Lovász–Motzkin proportional-rank track:** definition sheet and proved
   laws — soundness, supermultiplicativity, concavity/continuity/endpoints,
   chord sandwich, Fekete envelope, new all-`d` proof `Psi_{d,k}(C5)=5^{d/2}`,
   G27 controls, `d=2` discrete convexity rigorous. **Conditional affineness
   obstruction:** if `k -> log Psi_{d,k}` is discretely convex for every `d` (L),
   then `Theta_mix(theta)=vartheta^{1-theta}Theta(C7)^theta`, so Track M gives only
   `Theta` (no strict-gap lever). `(L)` at `d=6` rigorously forces
   `alpha(C7^6)>=1112` (or `>=1121` via K2 cover), above the certified 1109 record —
   a falsifiable prediction (`alpha_6<=1120` would refute (L)). DNN is
   `vartheta^d`-tight, decoupled translation-invariant covers and K2-parity lifts
   are refuted as sub-`vartheta` mechanisms; the missing all-`d` lemma is M2.
4. **Calibration harness (w5):** 26/26 + 15/15 PASS. Exact C5/G27/C7/weighted
   constants re-verified, including a correction of the brief typo: `alpha(G27)=6`
   (not 7; 72 maximum independent sets), `vartheta(G27)=9`, `rank(I-A)=7` ⇒
   `6 <= Theta(G27) <= 7 < 9`. `alpha_w=367`, `alpha_w^2=134753`,
   `theta_w=367.5885577388696`, `lambda(C5,p*)=0.14175224707` with recorded p*;
   lead independent SDP also gives `lambda(C5,U)=log sqrt5` and
   `lambda(C5,P*)=0.1417522505`.
5. **Single missing lemma (primary, `BLOCKER.md`):** an all-`n` entropy–overlap floor
   at global minimizers on a fixed interval `[s1,s2] subset (u1,1)` — concrete
   sufficient forms M-TRMI(1/8) or M-EOH(9/20,1/2). A falsifier is a sequence of
   near-crystal global minimizers (`Lambda -> 0`, equivalently `Delta -> 0`), e.g.
   an exact uniform-on-code global minimizer at `s in (u1,1)`. Any proof must use
   global minimality (local KKT minima violate EOH; `S62` has `C1<0`).

## 2. Member summaries

| Member | Role | Status | Key result |
| :--- | :--- | :--- | :--- |
| `c7-pod-e` | lead: synthesis, independent calibration, structural analysis | synthesis | constants, exact `m_1(3/5)=31/101`, `lambda(C5,U)`, `lambda(C5,P*)`, mixed-LM superadditive envelope + conditional affineness theorem, scaling diagnostics |
| `c7-e-w1` | C1/SP/G2 entropy architecture | candidate | TRMI(1/8); exact n=1 phase diagram + interval certificate; exact n=2/n=3 stats; `I_q/n >= ln(vartheta u1)=0.610399`; conditional `Theta<=3.3140073572`; missing lemma TRMI |
| `c7-e-w2` | weighted-C5 type-adaptive spectral point / convex-corner entropy | obstruction | collective-handle theta entropy `Lambda_coll`; proved collapse `Lambda_coll=lambda_U`; coupling formula; C5/P*/C7/G27 calibration; asymmetric lemma SL tested n<=4 |
| `c7-e-w3` | mixed LM proportional-rank kernel | partial | definition sheet; concavity/endpoints/tensor floor; C5 all-d identity; beta=1 lab proxies d<=6; d=2 convexity; d=6 `alpha_6>=1121` prediction; conditional affineness (L); DNN/decoupled kills; missing M2 |
| `c7-e-w4` | global optimization / entropy | candidate | EOH(9/20,1/2); reverse envelope; atom cap/cap-defect/crystal lemmas; n=1 phase diagram; n=1,2,3 exact calibration; local-KKT failures; conditional `Theta<=3.3165802608` |
| `c7-e-w5` | calibration harness + corner obstructions | obstruction | 26/26 + 15/15 PASS; exact constants incl. G27 correction; VP sandwich and nesting no-go; F1–F4 refuted; axiom diagnostics; missing admissible corner functor |

## 3. Exact calibration highlights (see `CALIBRATION.md` for full table)

- `s7=2cos(pi/7)=1.8019377358048383`, `u1=1/s7=0.5549581320873712`,
  `vartheta(C7)=7/(1+2u1)=3.3176672073940954`, `1/vartheta=0.3014166091678203`.
- `C5`: `Theta=sqrt5`, `alpha=2`, `alpha(C5^2)=5`, `lambda(C5,U)=log sqrt5=0.8047189562`.
- Weighted `P*=(359,19,8,8,348)`: `alpha_w=367`, `alpha_w^2=134753` (diagonal code),
  `theta_w=367.5885577389`, `lambda(C5,p*)=0.141752247105`.
- `G27` (SRG(27,10,1,5)): `alpha=6`, `vartheta=9`, `rank(I-A)=7`,
  `6<=Theta(G27)<=7<9`; W32.3 window `(2.109916264174742, sqrt5]`.
- `C7`: `W_{u1}-vartheta^{-1}J>=0`, `m_n(u1)=vartheta^{-n}`;
  `m_1(3/5)=31/101`; `m_2(3/5)=143104/1534511` (exact rational KKT, S20);
  `m_3(3/5)=2218112/77998197` at support-87 `p*` (exact residual 0,
  off-slack `1833619/1949954925`), stats table in `CALIBRATION.md` §4.4.
- EOH and TRMI hold on all computed window global-minimizer points; EOH fails
  exact strict local KKT minima S62/S65; TRMI fails at s=1 crystals and unscaled.

## 4. Deliverables index

Root: `POD_BRIEF.md`, `OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md`, `POD_REPORT.json`.
Members: `members/c7-pod-e/`, `members/c7-e-w1/` … `members/c7-e-w5/`, each with
`README.md`, `submission.json`, `scripts/`, `outputs/`.

## 5. Honesty and limitations

- No `Theta(C7)` upper bound was proved; the corridor is unchanged.
- Finite-level exact checks (n<=3, KKT points, proxies) are laboratory data, not
  all-`n` theorems. All conditional bounds (`3.3140073572`, `3.3165802608`) are
  conditional on unproved all-`n` inequalities (TRMI / EOH).
- `alpha_5>=367`, `alpha_6>=1109` are records only; the n=3 `p*` global optimality
  remains open.
- `(L)` and M2 are open; all finite `Psi` rows without a matching rigorous upper
  bound are lower bounds on `Psi`, not exact values.
