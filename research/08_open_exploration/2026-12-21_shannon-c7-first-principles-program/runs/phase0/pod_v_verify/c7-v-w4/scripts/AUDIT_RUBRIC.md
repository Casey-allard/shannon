# Audit rubric — Pod V / c7-v-w4 (Pod L lower-bound + Pod E entropy/optimization)

Prepared 2026-12-21 ~12:38 EST **before** Pod L / Pod E wrote any candidate
content (both dirs were empty; Pod E had only its `POD_BRIEF.md` and member
skeleton).  This rubric is the standard every candidate from here on is held to.

## Global ground truth (read-only)

- `Θ(C7) = lim_n α(C7^⊠n)^{1/n} = sup_n α(C7^⊠n)^{1/n}`, `α` = independence
  number of the strong power; `Θ(C7) = Θ(C7^c)`? No — only `Θ(C7) ≥ α(C7)`.
- `3.2588407547461085 < Θ(C7) ≤ ϑ(C7) = 7cos(π/7)/(1+cos(π/7)) = 3.3176672073940954`
  (repo-certified corridor); external row-dependent report: `3.258840854198368…`
  (Zenodo, 16 Dec 2026) — **external report, not independently re-certified by
  this audit**.
- `Θ(C5)=√5`, `α(C5)=2`, `α(C5^2)=5`; `α(C7)=3`, `α(C7^2)=10`, `α(C7^3)=33`.
- G27 = SRG(27,10,1,5) (complement of Schläfli): `Θ(G27) ≤ 7 < 9 = ϑ(G27)`;
  `α(G27)` computed below.
- W32.3: any upper-bound spectral point with `φ(C5)=√5` and `φ(C7)<ϑ7` lies in
  `φ(C7^c) ∈ (2.109916264, √5]`.
- Conflict relation: `x ~ y` iff `x_i − y_i ∈ {0,±1} mod 7` for every coordinate;
  a code is a set of distinct pairwise non-related words.

## Verdict scale

| Verdict | Meaning |
| :--- | :--- |
| **VALID / PROVED FRAGMENT** | definition + all stated laws verified exactly or by a complete written proof in the deliverable; any finite witness independently reproduced; does not yet settle Θ. |
| **CONDITIONAL** | correct reduction/identity, but the decisive lemma is stated as an unproved hypothesis (clearly labelled), all-n closure not proved. |
| **REFUTED** | explicit counterexample / violated law / arithmetic or directional error in the claimed argument. |
| **UNSUPPORTED / OVERCLAIM** | claim is not established by the evidence given (e.g. finite-level numerics quoted as a Θ bound, numerical minimizer quoted as global optimum, missing all-n lift, unverifiable implicit certificate, circular definition). |

A candidate can have mixed verdicts per sub-claim; `submission.json` records the
overall verdict plus per-claim verdicts.

## A. Lower-bound / equality candidates (Pod L)

| ID | Requirement | Independent check |
| :--- | :--- | :--- |
| L0 | Explicit object: what is the family `S_n ⊂ Z_7^n` for which `n`? What is the exact base case? | read definitions; refuse "there exists"; oracle-free description required. |
| L1 | Every finite claimed witness is exactly verified: coordinates in `0..6`, no duplicates, `0` conflict pairs under `x~y`; cardinality matches. | `scripts/check_witness.py` (split-index exact + pairwise for M≤4000). For large structured codes: verify the recursive separation lemmas and exact count arithmetic. |
| L2 | Base identity exact: e.g. a claimed `M_d` for a concrete small `d` must be reproducible (explicit points or deterministic construction). | `check_witness.py`; independent count of `M` from description. |
| L3 | **Asymptotic rate lemma proved**: `liminf_n α(C7^n)^{1/n} ≥ ρ`, not only `M_d^{1/d}` for finitely many `d`. Ratios/concatenations/products need a valid supermultiplicativity statement and exact exponent bookkeeping (`liminf`, `n→∞`, no `limsup`, no finite-max substitution). | algebraic check of the proof: write out `log`/`liminf` argument; verify growth recurrences numerically and symbolically; check whether claimed rate is just `max_d M_d^{1/d}` or a genuine new asymptotic family. |
| L4 | Target comparison: exact integer bracket vs prior certified `3.2588407547461085`, row-dependent report `3.258840854198368…`, and `ϑ(C7)=3.3176672073940954`. Reaching equality requires `liminf ≥ ϑ7`; only improving below `3.25884…` is a lower-bound record, not a solution. | `auditlib.bracket_rate` exact integer powers; `Decimal` θ. |
| L5 | Prior-art check: is this just (iterated) product of existing finite codes, known recursive/blow-up, row-dependent substitution (Abdul-Hadi), or the HS/SP/G2 architecture? Does the claimed gain vanish in the rate? | compare with repo record / `scratch/rowdep.txt`; inspect whether construction is genuinely new. |
| L6 | No hidden oracle/circularity: no "exists by search" without data; no claim that `α(C7^d)` optimum at some finite `d` gives a theorem about Θ; no misuse of `sup_n` vs `lim_n`. | adversarial reading + independent checker on the actual data. |

Verdict decision: REFUTED if L1/L2 or arithmetic fails; UNSUPPORTED/OVERCLAIM if
L3 (or L6) fails; CONDITIONAL if only a finite/proved fragment with the
asymptotic lemma openly missing; VALID FRAGMENT if all claimed pieces check out
but the rate remains below `ϑ7`.

## B. Entropy / global-optimization / proportional-rank (Pod E)

| ID | Requirement | Independent check |
| :--- | :--- | :--- |
| E0 | Well-defined domain: functional defined on all finite graphs (or at least closed under the needed strong product and containing C5, C7, G27); clear normalization of entropy (natural log vs log2) and of `m_n(s)`, `α_n`. A definition only on `C7^n` must say so and cannot assert general laws. | definition audit; test on C5, C5^2, C7, C7^2, G27, K1. |
| E1 | Normalization: upper-bound functional `F(G) ≥ α(G)` for all finite `G` (hence `F(C5) ≥ √5`, `F(C7) ≥ 3`, `F(C7^2) ≥ 10`); if "tight" calibration claimed, equality on C5 (`=√5`). Lower-bound functional `F(G) ≤ α(G)`. Over-kill of C5 (`<√5`) is a REFUTATION. | exact/MILP α values from `check_calibration.py`; direct evaluation of `F`. |
| E2 | Monotonicity: homomorphism / induced-subgraph monotonicity; product inequalities in the correct direction. For upper bounds: `F(G⊠H) ≤ F(G)F(H)` (or `F(G^n) ≤ F(G)^n`), which needs `F(G) ≥ α(G)`; reversed direction is a refutation. | test on C5, C7, G27, products; symbolic direction check. |
| E3 | All-n implication: C1/SP/G2 chain must be stated with every hypothesis; check each implication is logically valid (`C1≥0` at all global minimizers for all n + entropy floor SP + global optimality G2 ⇒ Θ<ϑ). A finite-`n` verification of C1 at a numerical minimizer does NOT prove the all-`n` hypothesis. | reconstruct the implication proof; verify hypotheses vs conclusions; identify which are open. |
| E4 | Numerical minimizer ≠ proof: global minimizer claims need a certificate (exact rational KKT + convexity/dual lower bound, or rigorous interval/SOS with exact arithmetic); sampling/gradient descent gives upper bounds only. | rerun independent saddle check; check whether dual lower bound ≥ claimed min; check tolerances; look for wrong sign. |
| E5 | Calibrations: C5 must reproduce √5 (`λ(C5,U)=log√5`, `C(C5,U)=log√5`); G27 (`ϑ=9`, `Θ≤7`, α exact); C7 (`ϑ` closed form, `m_n(u1)=ϑ^{-n}`, `Λ_n,Δ_n` definitions). Check constants and limits (`m_n(1)=1/α_n`, `u1=1/(2cos(π/7))`). | independent high-precision constants and SDP (CLARABEL) in `check_calibration.py`; direct recomputation where formulas are given. |
| E6 | Weighted-C5: recorded reduction needs a **strict** `C(C5,P) < λ(C5,P)` for one full-support type `P` (equivalently a strict gap in the right direction); equality/numeric deficit at finite type LP is not a theorem. Check direction of inequality vs the reduced theorem and whether uniform-C5 calibration holds (`H_f(C5)=5/2≠√5` old kill). | recompute `λ(C5,P)` for given P; check `C ≤ λ` direction; check "gap" sign; check full-support; check reduction to C7. |
| E7 | Mixed Lovász–Motzkin / proportional rank: `M_{d,k}=L_{u1}^{⊗(d-k)}⊗Q_{C7}^{⊗k}`, `Ψ_{d,k}=1/min_p p^T M p`; known `Ψ_{d,k}(C5)=5^{d/2}`, `Ψ_{2,1}(C7)=7+ϑ=10.31766720735`, `Ψ^∞=7+ϑ`; DNN dual is `ϑ^d`-tight. A strict all-`d` inequality at some ratio would settle strict branch; finite `d,k` numerics are not enough. | recompute `Ψ` for small `(d,k)` via independent SDP/QP if given; check ratios/limits; verify no `ϑ^d`-tight collapse. |
| E8 | Prior-art duplication: DNN / PSD+nonneg duals, fixed-level Lasserre/Schrijver, C1/SP/G2 stress tests, type-refined fractional Haemers, track M transfer matrix already in record. Label revisits accurately. | targeted repo search / brief comparison. |

Verdict decision: REFUTED for a violated law (wrong direction, C5 over-kill,
counterexample at d≤3); UNSUPPORTED/OVERCLAIM if a numerical result is presented
as a theorem or the all-n lemma is silently assumed; CONDITIONAL if the chain is
correctly reduced to an explicitly open hypothesis; VALID FRAGMENT if a real
proved lemma/identity/calibration result survives.

## Tools delivered with this rubric

- `scripts/auditlib.py` — high-precision `θ(C7)`, cycles/strong powers, G27
  constructor with SRG self-check, exact `α` by HiGHS MILP, exact rational/integer
  root brackets.
- `scripts/check_witness.py` — standalone exact zero-conflict checker for
  `C7^d` codes (JSON/text input, split-index + independent pairwise for M≤4000).
- `scripts/check_calibration.py` — independent calibration constants (θ closed
  form + SDP, exact small α, G27).
- `scripts/check_rates.py` — exact rate brackets for claimed `(M,d)` pairs.
- `scripts/check_entropy_laws.py` — reusable law probes for entropy candidates
  (filled in as Pod E definitions become concrete).

All run pinned:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
