# c7-v-w5 — adversarial audit of Pod A (nonconic algebraic invariants) + prior-art duplication scan

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-51` |
| Campaign root | `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program` |
| Write scope | `runs/phase0/pod_v_verify/c7-v-w5/` only |
| Target | `runs/phase0/pod_a_algebraic/` (written concurrently by Pod A) |
| Status | live audit; Pod A final content still arriving at first write |

This directory holds an **independent, adversarial audit** of every Pod A candidate
(PSD sign-rank / box secant, group-algebra valuation, hypergraph / association-scheme
bounds, fractional Haemers / minrank, and any other nonconic algebraic invariant), plus
a **prior-art duplication scan** for candidate ideas emerging across the pods.

Nothing here shares code with Pod A or with `scripts/calibration_suite.py`. Every
numeric claim is reproduced from my own graph builders in `scripts/common.py`.

## Deliverables

- `README.md` — this audit rubric, calibration compass, prior-art map, live audit log.
- `submission.json` — machine-readable list of audited candidates: id, pod, files,
  quoted claim, laws checked, exact checks + outcomes, verdict, proof gaps, prior-art note.
- `submission.md` — readable version of the same submission.
- `scripts/` — standalone checkers (see §7).
- `outputs/` — captured stdout of every checker (`-B -W error`, pinned interpreter) and
  the Pod A polling log.
- `outputs/pod_a_poll.log` — evidence of what Pod A had produced at each poll time.

---

## 1. Audit rubric — what a candidate must satisfy

Verdict vocabulary (per assignment): **VALID / PROVED FRAGMENT**, **CONDITIONAL**,
**REFUTED** (explicit counterexample / law violation), **UNSUPPORTED / OVERCLAIM**
(no proof, or finite-level datum quoted as an all-n statement). In addition each law
is marked `LAW_OK` (proved for the stated domain), `LAW_FAIL` (explicit counterexample),
`LAW_OPEN` (not established; exact proof obligation stated), `LAW_NA` (not applicable)
or `OVERCLAIM`.

### 1.1 Upper-bound invariants (`F` or tensor spectral point `φ`)

| ID | Check | What counts as pass |
| :--- | :--- | :--- |
| U0 | **Definition / domain** | Written definition for all finite graphs (or the stated class), no free parameters, no hidden limit, finite value, computable in principle. Domain of the multiplicative law stated explicitly (all graphs vs special class). |
| U1 | **Well-definedness** | Inf/sup exists and finite; invariant under vertex relabeling; no circular reference to Θ, α of powers, or the object being bounded. |
| U2 | **Normalization / bound direction** | A proof that `F(G) ≥ α(G)` (or the normalized inequality that implies it). For a *lower* bound the direction reverses and an explicit witness is needed. Finite checks on C5/C7/G27 calibrate but do not prove. **Necessary sanity:** `F(C5) ≥ √5` and `F(C7) ≥ 3.2588407547461085` (prior-audited lower corridor); `F(C7) < √5·...` etc. A parameter below α on any tested graph is an immediate refutation. |
| U3 | **Monotonicity** | `G → H` homomorphism ⇒ `F(G) ≤ F(H)`, or the weaker property actually used (e.g. induced-subgraph monotonicity), proved for the stated domain. A "spectral point" defined only on single graphs without the composition law is not a bound. |
| U4 | **All-n multiplicativity** | `F(G ⊠ H) ≤ F(G) F(H)` for all graphs `G,H` (or `F(G^{⊠n}) ≤ F(G)^n` for all n), proved. Check that the product is the strong product (not Cartesian/disjunctive), and that any "blow-up" argument uses the substitution `G[K̄_b]`, **not** `G ⊠ K̄_b` (the latter is `b` disjoint copies of `G`). |
| U5 | **All-n closure** | `Θ(G) ≤ F(G)` follows for all `n` by `α(G^{⊠n}) ≤ F(G^{⊠n}) ≤ F(G)^n`, then `n→∞`. Equality only in the limit is not enough unless the limit is shown to exist. A bound on `α(C7^{⊠n})` at one finite `n` gives no upper bound on `Θ`. |
| U6 | **Strict evaluation** | Certified `F(C7) < ϑ(C7)` with exact/interval arithmetic or a theorem, not a single solver residual. Must not rely on an unproved evaluation of an infinite-dimensional optimization. |
| U7 | **Calibration gates** | C5: `F(C5)` consistent with `Θ(C5)=√5` (in particular `F(C5) ≥ √5`; `=√5` is the clean tight gate). G27: `α=6 ≤ F(G27)`; a valid upper bound must not claim `F(G27) < 6`. W32.3 complement-sacrifice window checked if the functional is a spectral point. |
| U8 | **Collapse check** | Compare with known closures: θ (Lovász), Schrijver θ′, Lasserre levels, fractional Haemers, minrank over any field, slice/partition rank, quantum functionals, classical spectral points. If `F(C7)` equals/reduces to a recorded closure (e.g. ≥ θ or ≥ 3.5), record it as closed/limited, not new. Finite-level SDP/SOS improvements are **not** all-n bounds. |
| U9 | **Prior-art duplication** | Same object/mechanism (or its disguised form) already recorded? Quote path + line. Prior art is diagnostic: it may kill a relaxation but not a genuinely different object; state exactly which assumption differs. |
| U10 | **Proof-gap ledger** | Name the single missing lemma. Mark every implication that is asserted but unproved. Conditional statements must be labelled `CONDITIONAL` and the hypotheses checked. |

### 1.2 Lower-bound / equality constructions

| ID | Check |
| :--- | :--- |
| L1 | Explicit witnesses `S_n ⊂ V(C7^{⊠n})` with exact zero-conflict verification (independent rerun, not quoted). |
| L2 | Rate `liminf α(C7^{⊠n})^{1/n}` proved; finite-level optima (d=6,10,…) are only data. |
| L3 | The family must be all-`n` (recursive/arithmetic); a single level or a list of levels without a closure cannot reach Θ. |
| L4 | Compare to certified records: d≤12 intermediate records are below θ; any new witness must beat the exact records; no finite level equals Θ by itself. |
| L5 | An equality/collapse theorem `Θ = computable quantity` needs a proof for both directions. |

### 1.3 Closure/obstruction claims

A claim that a class cannot beat θ must be proved with explicit quantifiers
(∀ graphs, ∀ fields, ∀ n); a finite screen is only a screen and must be reported as
`CONDITIONAL`/`UNSUPPORTED`, never as a general impossibility.

### 1.4 Common failure modes this audit looks for first

1. **Bound direction:** parameter < α on some tested graph (e.g. a "≤ 1" normalization).
2. **Finite-n as Θ:** "r_+(C7^2)=10 ⇒ …" with no all-n lifting; or a single SDP value
   at d=1..3 quoted as a capacity bound.
3. **Wrong product:** blow-up `G[K̄_b]` confused with `G ⊠ K̄_b`; Cartesian product used
   where strong product is required; multiplicativity assumed for a product it fails on.
4. **Only submultiplicativity at one pair:** `F(C7⊠C7) ≤ F(C7)^2` is not all-n.
5. **Defined by asymptotics:** defining `F(G)=limsup α(G^n)^{1/n}` makes the "bound" tautological/Θ itself.
6. **Relaxation refined at finite level:** Schrijver/Lasserre/SOS improvements at fixed
   level have no all-n closure (prior record).
7. **Duplicate closure:** re-deriving fractional Haemers (7/2 > θ), minrank (4),
   ordinary/weighted spectral points, PSD sign-rank finite beats, etc.
8. **Numerical certification:** solver residual with tiny positive violation claimed as proof;
   sign of margin must be certified or exact.

---

## 2. Exact calibration compass (independent; `scripts/check_calibration.py`)

All reproduced from my own builders; stdout in `outputs/check_calibration.txt`.

| Fact | Value | Method / verification |
| :--- | :--- | :--- |
| `α(C5)` | 2 | exact MILP (HiGHS optimal), witness `[0,3]` |
| `α(C7)` | 3 | exact MILP optimal, witness `[0,3,5]` |
| `α(C5²)` | 5 | exact MILP optimal; explicit code `{(t,2t)}` zero-conflict |
| `α(C7²)` | 10 | exact MILP optimal; explicit 10-code zero-conflict (independently re-verified) |
| `α(C5⁴)` | ≥ 25 = θ⁴ | explicit product code of size 25, zero-conflict |
| `ϑ(C5)` | √5 = 2.23606797749979 | CLARABEL SDP error `1.8e-13`; closed form; explicit rational/circulant primal witness `X = 1/5 I + ((√5−1)/10)(A_{C5²}+A_{C5^{-2}})`, eigen-min `−5e-17`, objective = √5 |
| `ϑ(C7)` | `7cos(π/7)/(1+cos(π/7))` = 3.317667207394096 | CLARABEL error `3.0e-13`; exact closed form; prior bracket 3.3176672073940954 |
| `α(G27)` | 6 | exact MILP optimal (`G27` = SRG(27,10,1,5)) |
| `ϑ(G27)` | 9 | CLARABEL error `9.2e-12` |
| `H(G27)` (minrank) | ≤ 7 | `M = I − A` has diagonal 1, zeros on all nonedges, exact `rank_Q = 7`; G27 identity `A³−6A²−45A+50I=0` verified in integers ⇒ spectrum {10¹,1²⁰,(−5)⁶} ⇒ rank(I−A)=7 |
| `Θ(G27)` corridor | `6 ≤ Θ(G27) ≤ 7 < 9 = ϑ(G27)` | prior calibration-suite gate (positive control) |

**Audit of the task brief's phrase "G27 theta=6".** The brief lists
"G27 theta=6". This is inconsistent with the repo's canonical calibration
(`scripts/calibration_suite.py`: `HAEMERS_G27_UB = 7.0`, `VARTHETA_G27 = 9.0`)
and with my independent checks: `α(G27) = 6`, `ϑ(G27) = 9`, `Θ(G27) ∈ [6,7]`
via the rank-7 Haemers witness. The number 6 is **α(G27)** (and the trivial lower
end of the corridor), not θ nor the Haemers bound. I use `α=6, ϑ=9, Θ∈[6,7]`
as the G27 calibration. (The Pod V lead's receipt records the same reading.)

**Audit of the brief's "C7 theta=3.3176672073940954".** Confirmed: the closed
form evaluates to 3.317667207394096 (float); the lead's exact algebraic bracket
is consistent. `Θ(C7) ≥ 3.2588407547461085` is an imported prior-audited fact
(C23/d700); I do not re-certify the d700 code here.

**Rates (lower-bound context).** `α(C5)^{1/1}/θ5 = 0.894`; `α(C5²)^{1/2}/θ5 = 1`;
`α(C7)/θ7 = 0.904`; `α(C7²)^{1/2}/θ7 = 0.953`. No finite power reaches θ;
records d=6..12 remain strictly below θ. `α(C7³)=33` is prior record and was
**not** re-run by my MILP (too slow here); the script records it as not attempted.

---

## 3. Fractional Haemers / minrank exact probes (`scripts/check_minrank_fp.py`)

Exact decision procedure over `F_p` (no numerics): enumerate r-dimensional
row-spaces in RREF (reduced by graph automorphisms for cycles), solve the linear
system `M = C·R` with zeros on all ordered nonedges, and count solutions with all
n diagonal linear forms nonzero by exact inclusion–exclusion. A found witness is
re-verified: diagonal nonzero, nonedge zeros, exact rank ≤ r over `F_p`.

| Graph | Field(s) | exact minrank `H^F(G)` | outcome |
| :--- | :--- | :--- | :--- |
| `C5` | F2, F3, F5 | 3 | r=1,2 infeasible; r=3 found |
| `C7` | F2 | 4 | r=1,2,3 infeasible (950 orbits checked at r=3); r=4 found |
| `K3` | F2 | 1 | complete graph: rank 1 |
| `P3` | F2, F3 | 2 | = α(P3) |
| `C4` | F2 | 2 | = α(C4) |
| `K_{2,4} = P3[K̄_2]` | F2 | 4 | = α(P3)² = 4 |

Key law/closure facts (prior record, independently cross-checked):
- `H^F(C7) = 4` for **all** fields (cycle21 A21.1; exact here over F2), and
  `H^F(C5)=3` over F2,F3,F5. So ordinary minrank is strictly above θ and above √5.
- Fractional Haemers of every odd hole is field-independent and exact:
  `H_f^F(C_{2m+1}) = (2m+1)/2` (cycle21 Theorem A21.1; Lean
  `FracHaemersRep`). Hence `H_f^F(C7) = 7/2 = 3.5 > θ(C7) = 3.317667…` and
  `H_f^F(C5)=5/2 > √5`. Closed family — no sub-θ route.
- Blow-up sanity: `C5[K̄_2]` has exact minrank `⌈5·2/2⌉=5`,
  `C7[K̄_2]` has `7` (cycle21 computational verification; prior). My exact
  `K_{2,4}=P3[K̄_2]` rank 4 = 2² confirms the substitution blow-up behaviour.
- W-01 (2026-12-18, closed): type-refined fractional Haemers failed the uniform-C5
  gate (`H_f(C5)=5/2`, `H_f(C5²) ≥ 21/4`); logical kill of that relaxation.
- PSD sign-rank / box secant (Track H, closed as lead): `r_+(C5)=2`, `r_+(C7)=2`,
  `Φ_Box(C5²)=7`, `Φ_Box(C7²)=11` (finite-n beat), `Φ_Box(C7³)≤42 > θ³`;
  no all-n lower engine; r=9 for C7² formally open but no lead.
- Schrijver/Lasserre finite-level: level-2 Lasserre for the m3 problem
  0.02751686 vs target 0.02843799 (12.58% of gap), not Θ; fixed-level Schrijver
  `θ'` equals θ on C7 powers at n≥4 (F03-C1 sandwich) — finite-level only.
- Schur-ring / translation association schemes: F03-C1 proves the θ′-sandwich
  `LP(A) ≥ LP(D_n) = θ'(C7^n) = θ^n` for every symmetric Schur ring over Z7^n
  with `{-1,0,1}^n` a union of basic sets, n≥4. Non-translation association
  schemes are *not* covered by this no-go.

---

## 4. Prior-art duplication map (for all emerging pods)

Use this before accepting any Pod candidate as new. Sources are repo paths relative
to the Shannon repo root. (Targeted FTS queries run against `memory/ARCHIVE_INDEX.sqlite`.)

| Candidate mechanism | Recorded prior state | Key sources | Consequence for audit |
| :--- | :--- | :--- | :--- |
| Lovász theta / ordinary spectral points / asymptotic spectrum | θ(C7)=3.317667; θ-tight; no strict gap from classical-only candidates | `HANDOFF.md`, `memory/WORKING_STATE.md` L54, `2026-12-20_classical-spectral-point-vs-entanglement/README.md` | Any "new spectral point" that only reproduces θ is not new; check product law + normalization. |
| Fractional Haemers over finite fields | `H_f^F(C7)=7/2` **all** fields (cycle21 A21.1); `H^F(C7)=4`; W-01 type-refined failed uniform C5 | `research/01_spectral_and_upper_atlas/c7_new_math/cycle21/algebra/cycle21_algebra.md` §A21.1; `research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md` | Closed above θ; do not re-pitch as sub-θ. Exact probes here: minrank F2/F3/F5 = 3 (C5), F2 = 4 (C7). |
| **Schatten-p fitting functional** `ψ_p(G)=inf{Σσ_i(M)^p: M_uu=1, M_uv=0 on nonedges}` | **Recorded and killed** as a candidate: gen17 Thm W25.3 gives the same definition, soundness/submultiplicativity, p≥1 barrier, PSD barrier and H27 separation; W1_SPEC `KT-SPEC-03`: "Cycle 15's 0<p<1 values are 4.2153–7 (all >θ) … Record the family as killed"; upper bound `ψ_p(C7) ≤ 3·2^p+1` (3 clique edges + singleton block matrix) | `c7_new_math/.../upper_attack_v6/gen17/wild/gen17_proposal.md` §3 Thm W25.3; `c7_grand_blackboard_2026_12_17/WAVE1/W1_SPEC.md` KT-SPEC-03 | Duplicate of a recorded closed family; w4's re-exploration cannot be presented as new. Independent audit in §5.3 confirms laws (with a proof repair) and no strict improvement. |
| Haemers minrank (single copy / non-symmetric C7²) | `minrank(C7)=4` all fields; `minrank(C7²)≥12` all fields/division rings; non-symmetric on C7² dead end | `2026-12-19_haemers-minrank-stage38-continuous/README.md`, `checks/finite_field_status.json` | Single-copy/2-copy minrank cannot beat θ; finite field probes closed. |
| PSD sign-rank / box secant (Track H) | finite beats at n≤2 (`Φ_Box(C7²)=11`), n=3 no r≤40 beat; no all-n engine | `2026-12-19_psd-signrank-and-trackm-nondnn/README.md`; `PLAN.md` Track H | Any new PSD sign-rank claim must beat finite-level only and supply all-n lower bound; sign convention variants: nonneg nonedges = θ (not binding), nonpos nonedges ≡ 1 (trivial, fails normalization). |
| PSD "theta with sign constraints" (Pod A lead probe 12:38) | `X_ij≥0` on nonedges: value = θ on C5/C7/G27 (not binding); `X_ij≤0` on nonedges: value 1 on all three (trivial `X=I` feasible, `⟨J,X⟩≤Tr X=1`) | `pod_a_algebraic/agents/lead/outputs/probe_theta_sign_variants.json`; my analysis | nonneg variant is just θ; nonpos variant is identically 1 for every graph with nonedges, hence cannot be ≥α; no new lead. |
| Schrijver θ′ / Lasserre / SOS finite levels | fixed-level only; θ′=θ on C7^n n≥4 (θ′-sandwich); level-2 Lasserre m3 gap 12.58% | `2026-12-18_pan-math-synthesis/wave1/LEDGER.md` F03-C1, F03-C2; `HANDOFF.md` L52-59 | Finite-level tightening ≠ Θ bound; only all-n multiplicative closures count. |
| Delsarte LP / Schur rings / matrix/operator-valued Delsarte | scalar/wreath/translation Delsarte = θ; Schur-ring LP ≥ θ^n (n≥4); matrix-/operator-valued Delsarte collapses to scalar θ (trace state) or `d·θ` (block), no escape | `2026-12-18_founding_lab/seats/matrix-delsarte.md`; F03-C1 above | Matrix/operator Delsarte is proved no-go; Schur-ring translation schemes no-go for n≥4; non-translation schemes uncovered. |
| Group-algebra autocorrelation / group-ring obstructions | R5 box-free group-algebra autocorrelation (invention-first blackboard); cycle26 algebra; Turyn/group-ring obstructions | `2026-12-18_invention-first-blackboard/session1/round0/inventor-a.md` §R5; `c7_new_math/cycle26/algebra/cycle26_algebra.md` | Must define a multiplicative invariant, not just a code-autocorrelation witness; check all-n closure. |
| Hypergraph containers / Shearer / entropy (Track C1/SP/G2) | conditional architecture only; hypotheses open; no global inequality | `DIAGNOSIS.md` §2; `PLAN.md` Tracks; `2026-12-18_m3-global-certificate/` | Conditional unless an actual all-n inequality proved. |
| Slice rank / partition rank / communication complexity | single-copy CLP slice rank and Bukh–Cox k=2 dead; universal higher-order partition rank collapses to minrank; FTC-3 no-go | `c7_discovery_lab/KILL_LOG.md` K-09; `ShannonC7/HigherOrderPartitionRank.lean`; `REDTEAM_PLAN_AUDIT.md` KT-F9 | Rank/partition-rank lanes exhausted at fractional clique/known collapse; F9 border-subrank named as live open object (Track T). |
| Tropical / Newton-polytope / mixed-volume valuation | F23-C1 complementary mixed-volume capacity conjecture (C5 fails?); cycle1 Banach calibrated tropical valuation; X11 asymmetry | `2026-12-18_pan-math-synthesis/wave1/LEDGER.md` F23-C1, X11; `c7_new_math/cycle1/banach/cycle1_banach.md` | Any group-algebra valuation must pass C5 √5, G27, all-n multiplicativity; check against F23/X11. |
| Quantum functionals / non-Lovász spectral points | studied, collapse ≥ θ or finite-level only | `DIAGNOSIS.md` §2; `memory/WORKING_STATE.md` | Recorded closed/limited. |
| Weighted C5 / type-adaptive | weighted-pentagon field not refuted; first fractional-Haemers screen failed; open core | `2026-12-18_weighted-c5-type-adaptive/README.md`; S1 | Only if a full-support type gives strict `C(C5,P)<λ(C5,P)`. |
| Track M mixed Lovász–Motzkin proportional-rank kernel | no general closed obstruction known; finite-d QP lower bounds only | `DIAGNOSIS.md` §2; `2026-12-19_psd-signrank-and-trackm-nondnn/README.md` | Live; demands all-d strict inequality at some ratio. |
| Track T sub-partition-rank border/asymptotic-subrank | undefined high-upside object; F9 | `DIAGNOSIS.md` §2; W1_TENSOR-03 | Live but must be defined and calibrated; check against known slice/partition rank collapses. |
| Lower-bound records | d6 M=1119/1120, d10 M=134753, d9=39652, d11=411232, d12=1352762; all below θ; external row-dependent preprint `Θ≥3.258840854198…` | `DIAGNOSIS.md` §2; `scratch/rowdep.txt`; external N. Abdul-Hadi Dec 16 2026 | Any lower witness must beat exact records; finite-n never equals θ. |
| External "Arithmetic tensor geometry" | existence of geometric spectral functionals + wire-cost lower bounds; no evaluation on non-product C7-fitting tensor | `DIAGNOSIS.md` §2; `pod_t_tensor/paper_text.txt` | Transfer is a construction task, not a theorem. |

---

## 5. Pod A audit log (chronological; full detail in submission.json/md)

### 5.1 What Pod A had produced during this audit

- **2026-12-21 12:38** — `agents/lead/scripts/probe_theta_sign_variants.py` and
  `agents/lead/outputs/probe_theta_sign_variants.json` (only files; see poll log).
- No `OBJECT*.md`, `CALIBRATION*.md`, `BLOCKER*.md`, `LEDGER*.md`, submission, or
  worker output existed at the start of the audit. (Live updates appended below as
  content appears; see `outputs/pod_a_poll.log`.)

### 5.2 Candidate A-LEAD-01 — theta SDP with entrywise sign constraints on nonedges

**Files.** `runs/phase0/pod_a_algebraic/agents/lead/scripts/probe_theta_sign_variants.py`,
`.../agents/lead/outputs/probe_theta_sign_variants.json`.

**Claim (quoted values).** Standard Lovász theta SDP
`max ⟨J,X⟩ s.t. X⪰0, Tr X=1, X_ij=0 on edges`, adding either `X_ij≥0` for nonedges
(`nonneg`) or `X_ij≤0` for nonedges (`nonpos`). Reported: C5 θ=2.2360679775,
nonneg=2.2360679775, nonpos=1.0000000003; C7 θ=3.3176672074, nonneg=3.3176672081,
nonpos=1.0000000000; G27 θ=9.0000000009, nonneg=9.0000000002, nonpos=1.0000000000.

**Independent check / verdict.**
- `nonneg` does not change θ on C5, C7, G27: **VALID as a reproduction**, but it is
  **not a new invariant**: on vertex-transitive grahs the θ-optimal circulant `X` has
  nonnegative nonedge entries (C5 explicit: `x_{±2}=(√5−1)/10>0`), and for these three
  graphs the constrained SDP returns θ to `1e-9`. Verdict: **UNSUPPORTED / OVERCLAIM**
  if presented as a new bound; **VALID FRAGMENT** only as a calibration observation.
- `nonpos` is **REFUTED as a bound**: for *every* graph and every feasible `X`,
  `⟨J,X⟩ = Tr X + Σ_{edges} X_ij + Σ_{nonedges} X_ij ≤ Tr X = 1` because edge entries
  are 0 and nonedge entries ≤0; `X=I` is feasible, so the optimum is **identically 1**
  for every graph. It violates normalization `F ≥ α` for any `α>1` (C5 α=2, C7 α=3,
  G27 α=6). It is a normalization error, not a theta variant. (My own check in
  `scripts/check_sign_variants.py`; see outputs.)
- Direction/multiplicativity: neither variant is a multiplicative graph invariant as
  written; both are single-graph SDP values, so no all-n closure without a product theorem.

**Prior-art note.** Track H report (`2026-12-19_psd-signrank-and-trackm-nondnn`)
already records entrywise sign variants as collapsed/weakened; matrix Delsarte seat
records sign variants that collapse by trace. The lead probe is a rediscovery of those
calibrations, not a new candidate. Lead should not count "nonneg nonedges = θ" as a
positive lead.

---

### 5.3 Candidate A-W4-01 — Schatten-p fitting-rank family `F_p(G)=inf Σσ_i(M)^p`

**Files (current).** `agents/c7-a-w4/scripts/schatten_minrank_explore.py`,
`agents/c7-a-w4/outputs/schatten_probe_v1.json`,
`agents/c7-a-w4/scripts/lowrank_fitting_probe.py`,
`agents/c7-a-w4/outputs/lowrank_fitting_probe_C5_r3.npy`, `_C5_r2.npy`, `_C7_r4.npy`
(+ more to be appended if README/docs appear).

**Claim (quoted from script docstring).**
`F_p(G) = inf { ||M||_p^p : M over C, M_ii = 1, M_ij = 0 for non-edges i!=j }`,
`||M||_p^p = sum_i sigma_i(M)^p`; laws claimed:
"`alpha(G) <= F_p(G)` for all p>0 (compression / weak majorization + diag 1);
`F_p(G box H) <= F_p(G) F_p(H)` (tensor product + Schatten multiplicativity);
`F_p(G) -> minrank_C(G)` as p -> 0+." Numerical exploration `p∈{0.1..1}` on C5,C7.

**Independent analysis / checks** (`scripts/audit_schatten.py`, output `outputs/audit_schatten.txt`):
- **Definition/domain:** well-defined for every finite graph, affine feasible set
  contains `I`; coercive for `p>0`, so the inf is attained and finite. `F_p(I)=n`.
- **Normalization:** TRUE, `α(G) ≤ F_p(G)`. **The stated proof route is not
  sufficient as written:** weak majorization of singular values does not preserve
  `Σ x_i^p` for `0<p<1` (abstract counterexample `x=(m,0,…)` weakly majorizes
  `(1^m,0,…)` but `Σ x^p = m^p < m`). **Repair:** for an independent set `S`,
  `|S|=m`, the principal submatrix `M_SS = I_m`; Cauchy/Fan singular-value
  interlacing for submatrices gives `σ_i(M) ≥ σ_i(M_SS) = 1` for `i=1..m`, hence
  `Σ_{i=1}^n σ_i(M)^p ≥ Σ_{i=1}^m 1 = m`. (Equivalently log-majorization of
  compound matrices + AM-GM.) Verified numerically on 400 random feasible
  matrices per graph (`min product top-m σ ≥ 1.02`, all `Σσ^p ≥ α`).
- **Multiplicativity:** TRUE. `M⊗N` has diagonal 1, vanishes on ordered nonedges
  of the strong product, and `Σ_{i,j}(σ_i(M)τ_j(N))^p = (Σσ_i^p)(Στ_j^p)`; taking
  inf gives submultiplicativity. Matches prior W25.3(a).
- **Endpoint collapse:** for `p≥1`, Hölder gives `F_p(G)=n` exactly (M=I attains;
  `‖M‖_p ≥ |Tr M|/n^{1-1/p}=n^{1/p}`); verified numerically. As `p→0+`, for each
  M `Σσ_i^p→rank(M)≥minrank_C(G)`; prior record `minrank_C(C5)=3`,
  `minrank_C(C7)=4`. So the family interpolates between `minrank_C(G)` (p→0) and
  `n` (p≥1).
- **Numerical values (reproduced):** reran w4's `schatten_minrank_explore.py`
  read-only into `outputs/w4_schatten_rerun.txt`: exact reproduction of
  `schatten_probe_v1.json` (C5 best 3.99968 at p=0.5, 4.11–4.49 for other p<1,
  5 at p=1; C7 best 5.908 at p=0.4, 5.95–6.35 for p<1, 7 at p=1). Note these
  are **far above θ**; prior record's better construction gives
  `ψ_p(C7) ≤ 3·2^p+1` (≈4.215 at p=0.1, 5.243 at p=0.5, 7 at p=1), so w4's
  optimizer is not finding the best fitting matrices and the reported profile is
  not an evaluation of `F_p(C7)`.
- **Strict improvement:** NONE / closed. Prior record W1_SPEC `KT-SPEC-03`:
  "because F_p(C7) ≥ |V|=7 > θ for every p≥1, and Cycle 15's 0<p<1 values are
  4.2153–7 (all >θ), the Schatten-p family cannot yield a new multiplicative
  point in the W32.3 window. Record the family as killed." The explicit
  clique-cover block matrix (3 edges + singleton) gives
  `ψ_p(C7) ≤ 3·2^p+1` (4.215 at p=0.1, 5.243 at p=0.5, 7 at p=1), all >θ; this
  explains why w4's optimizer values 5.9–6.35 are suboptimal. My independent
  multi-start minimisation (`outputs/audit_schatten.txt`: C7 best 5.91–6.23,
  C5 best 4.08–4.39) reproduces w4's suboptimal numbers and never approaches
  θ. The relaxation from only `Σσ_i ≥ n` and `σ_i≥1 (i≤α)` gives C7 values
  `3.17` at p=0.1 (<θ, too weak), `3.77` at p=0.5, `6.05` at p=0.9; so that
  weak relaxation alone does not prove >θ at small p. The operative closure
  evidence is the recorded Cycle-15 values plus the explicit upper
  `3·2^p+1`.
- **Prior-art note (decisive):** exact duplicate of **gen17 Thm W25.3**
  ("Schatten-p fitting functional ψ_p", same formula, same laws, same p≥1
  barrier, PSD barrier, H27 separation, p→0 = minrk_C) and of
  **W1_SPEC KT-SPEC-03** which already records the family as killed. Not new;
  the script's docstring re-derives the laws without citing the prior record.

**Verdict.** **VALID / PROVED FRAGMENT (legitimate known invariant; with a
corrected normalization proof) — REFUTED AS A NEW LEAD / PRIOR-ART DUPLICATE.**
No strict bound: the family is a previously recorded closed family with all
known values >θ on C7 (and >√5 on C5). If presented as a new path to
`Θ(C7)<θ`, mark **UNSUPPORTED/OVERCLAIM**.

### 5.4 Candidate A-W1-01 — PSD sign-rank / Box secant `Φ_Box = 1 + r_+` calibration

**File.** `agents/c7-a-w1/scripts/01_box_calibration.py` (+ `outputs/01_box_calibration.log/json` when complete).

**Claim (from script).** `r_+(G)=min{rank X: X PSD, X_ii=1, X_uv<0 on all nonedges}`,
`Φ_Box=1+r_+`; calibrates α(C5,C7,C5²,C7²,G27), explicit rank-2 Gram witnesses
for C5,C7 (regular polygons), exhaustive obstruction to `r_+(C5)=1`, numerical
r_+ search at r=4,5,6 (C5²), r=9,10 (C7²), G27 rank ladder.

**Audit.** This is a **re-calibration of the already-closed Track H lane**
(`2026-12-19_psd-signrank-and-trackm-nondnn/README.md`: `r_+(C5)=r_+(C7)=2`,
`Φ_Box(C5²)=7`, `Φ_Box(C7²)=11` finite-n beat, C7³ r≤40 no beat, no all-n
lower engine; `PLAN.md` Track H). The script's definitions and known values
agree with the prior report; it is not a new candidate and provides no all-n
multiplicative upper bound. Any claim that these finite-level numerical
`r_+` values bound `Θ` would be **UNSUPPORTED/OVERCLAIM**. Verdict: **VALID
CALIBRATION / PRIOR-ART DUPLICATE** (Track H closed).
Prior-art also: AG-2 PSD sign-rank "Box-θ" idea in
`c7_discovery_lab/seats/field-algebraic-geometry.md`; F09-C2 Secant-Chow
certificate degree for Box-theta.

### 5.5 Candidate A-W2-01 — odd-cycle 2-block fitting, Delsarte collapse, arithmetic Fourier refinement, cyclotomic MILP

**Files.** `agents/c7-a-w2/scripts/{calibration_anchors,delsarte_collapse,arithmetic_fourier_refinement,module_rank_collapse,cyclotomic_integrality_probe}.py` and outputs in `agents/c7-a-w2/outputs/`.

**Claim (a) — odd-cycle 2-block fitting.** 2q×2q integer matrix with 2×2 blocks
`I_2` (diag), `A=[[1,1],[-1,-1]]` (diff +1), `B=[[0,0],[1,0]]` (diff −1);
docstring identity `det(zI + A z² + B) == 0`; current JSON records
`rankQ=q` (5,7,9,11) and `H_f_upper_bound_on_Cq = q/2` (2.5, 3.5, 4.5, 5.5).

**Independent check (`scripts/audit_w2_w3.py`, output `outputs/audit_w2_w3.txt`).**
- The determinant identity is **correct**: my exact polynomial arithmetic gives
  `det(zI + A z² + B) ≡ 0`; each Fourier block has rank 1, total rank q.
- Exact rank over Q = q (q=5: 5 of 10; q=7: 7 of 14), matching the current JSON
  and `module_rank_collapse` (`rankQ=5` C5, `rankQ=7` C7).
- The fitting-matrix bound is `H_f(C_q) ≤ rank/b = q/2` (b=2), i.e.
  **H_f(C5) ≤ 5/2, H_f(C7) ≤ 7/2**, which equals the **exact known all-field
  fractional Haemers values** `(2m+1)/2` (cycle21 Theorem A21.1; Lean
  `FracHaemersRep`). So the construction is a correct explicit witness of the
  known exact value — **calibration/duplication only, no new lead**.
  (An earlier 12:43 snapshot of the JSON had `rankQ=2q`, `H_f=q` due to a
  transient bug in `exact_rank_Q`; the current file at 12:48 is correct. My
  independent check uses the current script.)

**Claim (b) — Delsarte / wreath association-scheme collapse.** `delsarte_collapse.py`:
`LP_discrete(n)` and `LP_wreath(n)` (θ′ SDP averaged over D7≀S_n) computed;
log: `n=1..8` wreath LP equals `θ^n` to `≤3e-11`.
**Audit:** matches prior F03-C1 θ′-sandwich (`LP(A) ≥ θ′(C7^n)=θ^n` for every
translation Schur ring, n≥4) and the known θ-tightness of Delsarte/wreath LPs.
No improvement; **VALID CALIBRATION / prior-art duplicate**.

**Claim (c) — arithmetic Fourier-support refinement.** Lemma: for independent
`I ⊂ Z7^n` and nontrivial character y, `1̂_I(y)=0` forces `7 | |I|` (minimal
polynomial Φ_7, counts n_j all equal); hence `7∤|I| ⇒ 1̂_I(y)≠0` for all y≠0,
so `a_hat(y)>0` strictly (extra information over Delsarte `≥0`). Computes
`Λ_n = max{M ≤ ⌊θ^n⌋ : 7|M or T_n(M)>0}`: n=1..6 gives
`3, 11, 36, 121, 401, 1333 = ⌊θ^n⌋`. **Audit:** the lemma is correct (proof
checked); but `Λ_n=⌊θ^n⌋` is **strictly weaker** than the known α values at
n=2..5 (α=10,33,108,367 vs 11,36,121,401) and is a finite-level relaxation
only. No Θ bound; no strict improvement. **VALID FRAGMENT (finite-level
observation) / not a lead.**

**Claim (d) — cyclotomic-integrality MILP.** `cyclotomic_integrality_probe.py`:
variables λ_y∈O_K=Q(2cos(2π/7)), totally nonnegative at 3 real embeddings;
`S(0)=49M−M²`, `S(d)=−M²` on forbidden box, `S(d)≥−M²` elsewhere (with y=0
term included). Latest log: `M=10` feasible/optimal (`status 0`), `M=10`
divisibility-constrained time limit, `M=11,12` infeasible (both div modes).
**Audit:** an earlier 12:47 snapshot reported M=10 infeasible, contradicting
the verified 10-code in C7² (my MILP gives witness `[0,2,12,15,17,26,29,31,41,46]`,
zero conflicts); the current 12:48:45 run fixed that and is consistent. If
sound, M=11 infeasible gives only the **finite-level** inequality
`α(C7²)≤10` (already known, prior record; no all-n closure => no Θ bound).
**VALID FINITE-LEVEL FRAGMENT; not a Θ bound.** Also `module_rank_collapse.py`:
exhaustive F2 minrank gives C5=3, C7=4, matching my exact F_2/F_3/F_5 probes and
the prior all-field record; duplicate/calibration.

### 5.6 Candidate A-W3-01 — Q-valuation translate-rank barrier and conflict-hypergraph valuations

**Files.** `agents/c7-a-w3/scripts/q_valuation_translate.py`,
`.../outputs/q_valuation_translate.{json,run.log}`,
`agents/c7-a-w3/scripts/hypergraph_conflict_valuations.py` (+ outputs when complete).

**Claims (quoted from script).**
(a) In `A_d=F_q[X_1..X_d]/(X_i^q−1)`, fitting polynomial `P=Σ_{h∈B^d}c_h X^h`,
`B={0,±1}`, `c_0≠0`; translate span ideal `(G_P)`, `τ_d = min_P dim(G_P)`;
"for every d≥1, every w∈Q_{>0}^d and every nonzero P∈W_d … dim_{F_q}(in_w(G_P))
≥ (q−2)^d, and hence τ_d ≥ (q−2)^d; attained by product polynomial
`P*=∏ q_0(x_i)`, `q_0(t)=∏_{a∈N_1}(t−a)`"; q=5 floor 3^d, q=7 floor 5^d.
(b) conflict-hypergraph: `χ̄_f` fractional clique cover values C5→5/2, C7→7/2,
C7²→49/4, G27→27/ω; `κ(G)=min{Σ y_S α(G[S]): Σ_{S∋v} y_S≥1}` satisfies
`κ(G)=α(G)` for every graph (LP duality), hence not submultiplicative
(C7: κ=3, κ(C7²)≥10>9).

**Independent checks.**
- The translate-rank bound `α(C_q^d) ≤ τ_d` is valid (if S is independent, the
  submatrix of `M[a,x]=P(x−a)` on S is `c_0 I_{|S|}`, so `|S|≤rank(M)≤dim(G_P)`).
  This is the group-algebra/translation-invariant fitting-matrix bound
  (Haemers-type).
- I independently enumerated `d=1, q=7` over F_7: rank histogram over `c0∈F_7^*`:
  {5:6, 6:36, 7:252}, min = 5 = q−2, attained at `(c0,c1,c_{-1})=(5,1,1)`; for
  `q=5`: min = 3 = q−2. This reproduces w3's `C7_d1 min=5`, `C5_d1 min=3`
  (and **contradicts** the older `char7_d1/README.md` claim "n=1 F7 circulant
  min = 3", which appears to be an error in the prior record).
- Values: `τ_1(C7)=5`, `τ_2(C7) ≥ 25` (product attains 25; random feasible
  gives 42–49...), `τ_3(C7)≥125` (product); `q−2 = 5 > θ(C7)=3.3177`, and for
  C5 `3>√5`. So **no strict improvement**: this valuation/translate lane's bound
  is weaker than θ at every d; it is a **negative barrier** (like earlier
  zero-support/slice-rank collapses), not a sub-θ route.
- Hypergraph claims: `χ̄_f(C7)=7/2` is the known fractional clique cover
  (= fractional Haemers, cycle21 A21.1), closed above θ; `κ(G)=α(G)` proof is
  correct (primal `y_V=1` gives ≤α; dual `z=1_A` feasible gives ≥α), hence
  non-multiplicative. Fractional-clique-cover/multiplicativity note: the
  fractional clique cover is multiplicative and equals the fractional Haemers
  bound on these graphs; prior art.
- Prior-art: char-7 group-ring/circulant fittings (`char7_d1/README.md`),
  R5 group-algebra autocorrelation (`invention-first-blackboard/.../inventor-a.md`),
  cycle26 group-ring obstructions; zero-support minrank dead-end.

**Verdict.** **VALID/PROVED FRAGMENT as a negative barrier** (valuation lane
cannot beat `(q−2)^d`; actual `d=1,2` values far above θ) plus valid
`κ=α` non-multiplicativity note; **NOT a solution and not a sub-θ candidate.**
The existing `char7_d1` record's n=1 statement should be corrected to min=5
(our independent enumeration confirms w3). Full proof text of the
`(q−2)^d` barrier is in w3's README when it appears; finite-d random sampling
alone is not a proof.

### 5.7 Candidate A-W5-01 — exact MIS / α calibration probe

**File.** `agents/c7-a-w5/scripts/_explore_mis.py` (+ outputs).

**Content.** scipy HiGHS MILP for α(C5^n), α(C7^n), n≤3. This is calibration
data only (α(C7)=3, α(C7²)=10, α(C7³)=33), not an invariant or candidate.
My independent MILP confirms α(C7²)=10 (and α(C5²)=5); α(C7³)=33 is prior
record and was corroborated by A's own MILP log. No new mechanism; no claim
of a finite-n Θ bound should be accepted (L1–L5). Verdict: **VALID CALIBRATION
DATA (not a candidate)**.

---

### 5.8 Candidate A-W4-02 — fractional/block Schatten-p candidate `G_p` (live, new)

**Files.** `agents/c7-a-w4/scripts/block_representation_probe.py`,
`.../schatten_grad_opt.py`, `.../check_grad.py`, outputs
`block_representation_probe_*_M.npy` (+ json when complete).

**Definition (w4).** `G_p(G) = inf_{d≥1, M a d-representation} ||M||_p^p / d`
with `||M||_p^p = Σ_i σ_i(M)^p`, where a d-representation is `M ∈ C^{nd×nd}`
indexed by `V×[d]`, blocks `M_vv=I_d`, `M_uv=0` for non-edges.

**Independent audit (`outputs/audit_lead_and_gp.txt`).**
- **Well-defined:** feasible set contains `I_{nd}`; for p>0 coercive; inf finite.
- **Normalization `α(G) ≤ G_p(G)` — PROVED:** for an independent `S`, the
  principal block submatrix is `I_{md}` (`m=|S|`), so Fan singular-value
  interlacing gives `σ_i(M) ≥ 1` for `i=1..md`, hence `Σσ_i^p ≥ md`, divide by d.
  Verified numerically on random representations for C5,C7 (all values ≥α).
- **Multiplicativity `G_p(G⊠H) ≤ G_p(G)G_p(H)` — PROVED:** the Kronecker
  product of a d-representation of G and an e-representation of H is a
  de-representation of `G⊠H` (nonedges in at least one coordinate make the
  tensor block zero); singular values multiply, so `||M⊗N||_p^p/de =
  (||M||_p^p/d)(||N||_p^p/e)`. Numerically verified on `M_{C5}⊗M_{C5}`:
  `Σσ(M⊗M)^p/4 = (Σσ(M)^p/2)^2` to `1e-14`.
- **Endpoints:** `p≥1`: `G_p(G)=|V|` exactly (trace/nuclear-norm lower bound +
  block-diagonal `I_d`); verified: at p=1 the w2 block profiles are C5 6.58 (>5) and C7 9.21 (>7); the exact value n is attained by I_{nd} and no lower value is possible). `p→0+`: `G_p → H_f` (2.5 C5, 3.5 C7) as each `Σσ^p → rank`.
- **Values (independent):** w2's d=2 block matrix upper-bounds
  `G_p(C5) ≤ 2.82 (p=.1), 3.03(.05), 4.05(.5), 6.58(1)` and
  Best explicit upper bounds now come from w4's clique-partition d=2 representation `N=Σ_i 1_{P_i}1_{P_i}^T`, `P_i={(i,0),(i+1,1)}` (verified independently by me: feasible, rank q, singular values all 2): `G_p(C7) ≤ 3.5·2^p` (3.5489 at .02, 3.7512 at .1, 4.0204 at .2, 4.9497 at .5, exact 7 at p≥1; limit 3.5 as p→0) and `G_p(C5) ≤ 2.5·2^p` (2.5349 at .02, 2.6794 at .1, 3.5355 at .5, exact 5 at p≥1; limit 2.5). W2's d=2 block matrix gives slightly worse values (C7: 3.5680(.02), 3.8538(.1), 5.6707(.5), 9.2119(1); C5: 2.6233(.05), 2.7527(.1), 4.0505(.5), 6.5799(1)). w4's AP d=2 matrices
  C5 d2 r5 feasible profile min 4.59 (p=.1) / 8.0 (p=.5); C7 d2 r7 feasible
  profile min 5.13 (p=.1) / 12.26 (p=.5) — much worse than both explicit constructions. All are tabulated in `outputs/gp_c5_table.txt/json` (min of block and clique upper bounds). My relaxation gives only
  3.17 at p=.1 for C7 (<θ; too weak) and 3.77 at p=.5 (>θ).
- **Verdict: CONDITIONAL / VALID FRAGMENT, NEW LIVE CANDIDATE.** The two
  required laws hold, so **any explicit feasible matrix with
  `Σσ_i(M)^p/d < θ(C7)` would prove `Θ(C7)<θ`**. No such matrix is currently
  known; best explicit C7 upper bound found is `3.5·2^p` (3.7512 at p=.1, 3.5489 at p=.02; p→0 limit 3.5), all >θ. The infinum over
  `d≥2` is open; this is the only live Pod A lead worth continued optimization
  (with exact feasibility + interval-certified SVD objective). Not in my
  prior-art scan (closest recorded: Schatten-p `ψ_p` = d=1 case; Li's quantum
  `O_p` has values 2.5/3.5 on C5/C7 and is numerically closed above θ; this
  classical fractional block version is distinct).**

### 5.9 Candidate A-W4-03 — low-rank fitting probe, compression check

**Files.** `lowrank_fitting_probe.py/json/.npy`, `compression_check.py`.
Outputs: C5 r=3 rank-3 fitting matrix (tail 5.6e-14), r=2 fails (tail 0.315);
C7 r=4 rank-4 fitting (tail 6.8e-14), r=3 fails (tail 0.456). I independently
confirmed their saved `.npy` matrices are exactly feasible (diag dev 0,
nonedge max 0) with numeric ranks 3 (C5) and 4 (C7) — corroborates
`minrank_C(C5)=3`, `minrank_C(C7)=4` (prior all-field record, my F2/F3/F5
probes). The saved matrices have huge singular values (C7 r=4: 9.29, 6.56,
4.56, 4.47), so their Schatten profiles are far above θ and give no better
`F_p` upper bound. `compression_check.py` (rerun read-only in my outputs):
random submatrix ratios `Σσ(B)^p/Σσ(A)^p` are all `<1` (max 0.86–0.98 for
p=.1–1.5); the general submatrix inequality actually follows pointwise from
Fan interlacing `σ_i(B)≤σ_i(A)` for all p>0, so there is **no normalization
failure**; w4's worry is resolved. Verdict: **VALID CALIBRATION DATA**.

### 5.10 Candidate A-LEAD-02 — `Theta_box` box-secant capacity + lead submission audit

**Files.** `agents/lead/README.md`, `submission.json`, `scripts/lead_boxsecant.py`,
`outputs/lead_boxsecant.json`, `scripts/lead_calibration.py`,
`outputs/lead_calibration.json`, `scripts/lead_psd_minrank.py`, `outputs/lead_psd_minrank.json`,
`outputs/R_PSD_C7_rank4_Gram.npy`.

**Claims / independent check (`scripts/audit_lead_and_gp.py`, `audit_w2_w3.py`, `check_sign_variants.py`).**
- **L1 `Φ_box=1+r_+`, normalization `α≤1+r_+`:** proof via Perron–Frobenius
  on `I−B` (irreducible nonnegative B, nullity ≤1) is valid. `r_+(C5)=r_+(C7)=2`
  via regular polygons and non-bipartite nonedge graph (C5 complement C5, C7
  nonedge triangle 0-2-4); rank-2 Gram nonedge dots `−0.809017` (C5) and
  `−0.222521` (C7); valid. `Φ_box(C5)=Φ_box(C7)=3`.
- **Non-submultiplicativity:** `α(C7²)=10` (my MILP optimal, witness verified);
  `r_+(C7²)≥9`; `1+r_+(C7²)≥10 > 9 = (1+r_+(C7))²`. **VALID exact obstruction**;
  `Φ_box` cannot be the single-copy multiplicative invariant. (Also r_+ itself
  `≥9>4`.)
- **Rank-10 Track H witness re-verified:** loaded read-only
  `witness_c7sq_signrank_r10_verified.json`, built `C7²` with my own graph
  builder: 49 vertices, ambient dim 10, rank 10, `λ_min=−2.66e-15`,
  `diag dev 4.4e-16`, max nonedge dot `−0.016348579`, all 637 nonedge entries
  strictly negative. Hence `r_+(C7²)≤10`, `Φ_box(C7²)≤11`,
  `√11=3.3166247903554 < θ=3.317667207394096` gap `1.0424e-3`. **VALID
  computer-assisted finite-level beat**, but it is exactly the prior Track H
  n=2 datum; finite-level only.
- **`Theta_box(G)=liminf_n(1+r_+(G^{⊠n}))^{1/n}`:** `α(H)≤1+r_+(H)` termwise
  implies `Θ_box(G)≥Θ(G)` (valid). A subsequence/all-k bound
  `r_+(C7^{2k})≤11^k−1` would imply `Θ_box≤√11`, hence `Θ<θ`; **CONDITIONAL /
  OPEN**. The naive tensor product fails (product of two negative nonedge
  entries is positive), as lead notes. No all-n power law known; n=3 prior
  rank-41 gives `42^{1/3}=3.476>θ`. **No finite-level number is a Θ bound.**
- **Integer-obstruction meta-claim:** Lead README says "any integer-valued
  `F≥α` satisfies `F(C7)≥4>θ` (since α(C7)=3)". As stated this is a **proof
  gap** (integer `F≥α` allows 3<θ); the object's `OBJECT.md` Lemma A gives the
  correct argument: `F(C7)=3` is excluded as an all-n bound by
  `α(C7²)^{1/2}=√10>3` (multiplicativity), or equivalently certified corridor
  `Θ(C7)≥3.2588407547461085>3` forces any valid integer multiplicative upper
  bound `≥4>θ`. Use OBJECT.md's version, not the README shorthand.
- **`R_PSD` PSD min-rank:** definition, normalization (`α≤R_PSD`; independent
  set principal submatrix diagonal positive → rank ≥m) and submultiplicativity
  (Kronecker product) are **VALID**. `R_PSD` is integer, so by the corrected
  argument `R_PSD(C7)≥4>θ`: it cannot beat θ. Numerical rank-4 Gram saved
  (`lead_psd_minrank.json`: rank-4 residual `1.5e-8`); exact rank-4 witness
  should be certified if the exact value `R_PSD(C7)=4` is asserted. C5 rank-3
  similarly numerical. **VALID FRAGMENT / closed integer invariant.**
- **Sign-restricted theta:** independently reproduced (`check_sign_variants.py`):
  nonneg nonedges = θ (C5 `2.2360679775`, C7 `3.3176672074`, G27 `9.0000000002`);
  nonpos nonedges ≡ 1 for every graph (normalization refuted). Not new.
- **C7³ MILP calibration:** lead README correctly acknowledges
  `lead_calibration.json` C7³ hit the time limit at "incumbent 33" but only a
  30-vertex witness was verified; `α(C7³)=33` is cited prior work, not reproved
  here. Do not use the 33 value as a fresh certificate.
- **G27 minrank wording:** OBJECT table writes "Haemers minrank =7"; only the
  rank-7 witness (`I−A`, rank_Q=7) is established → `minrank ≤7`; the lower
  bound from α is 6. If equality is claimed, cite the source or add a proof.
  (Calibration only.)
- **Prior-art:** PSD sign-rank / Box secant is Track H
  (`2026-12-19_psd-signrank-and-trackm-nondnn`), also AG-2 Box-θ and
  F09-C1/C2 in the pan-math ledger. Its known state: finite beats at n≤2, no
  all-n engine. Lead's `Theta_box` is a clean restatement of the missing
  all-n power law, not a new mechanism.

**Verdict.** `Theta_box`: **CONDITIONAL** (valid definition/normalization;
finite n=2 beat confirmed; open all-n power law). Lead's non-submultiplicativity
and `R_PSD`/sign-variant results: **VALID/PROVED FRAGMENTS**, all closed or
conditional; no strict branch proof.

### 5.11 OBJECT.md / pod-level notes

- `OBJECT.md` (12:49) is a clear definition-first document with an admissible
  law list (N/M/S), `CAPACITY-CLOSURE` label for `Theta_box`, and a worker
  portfolio placeholder `<!-- WORKER_PORTFOLIO -->` (filled later). Its Lemma A
  integrality obstruction is stated correctly (via C7² or Θ corridor), unlike
  the README shorthand.
- `C5` calibration row lists `α(C5³)=10`; not re-checked here (prior record).
- `G27` row: `α=6` (my MILP), `θ=9` (my SDP), `rank_Q(I−A)=7`; "Haemers minrank
  =7" needs the caveat above (witness only gives ≤7).
- No all-n proof of `Θ(C7)<θ` or equality construction was produced by Pod A at
  the time of this audit. Pod A's live outputs are: (i) `Theta_box` conditional
  all-n power-law obligation; (ii) w4 `G_p` fractional block Schatten family
  (new; currently best explicit C7 upper bound `3.5·2^p`: 3.7512 at p=.1, 3.5489 at p=.02, p→0 limit 3.5, all >θ); (iii) closed/negative
  fragments (`r_+` non-submultiplicative, `R_PSD`, sign theta, `H_f`
  calibrations, Q-valuation barrier `(q−2)^d`, Delsarte/arithmetic-Fourier
  finite-level).

---

### 5.12 New w1 objects: `Phi_op` semiring operator-norm closure, asymptotic/fractional `R`, entrywise kernel no-go, band and contraction lifts

**Files.** `agents/c7-a-w1/README.md`, `scripts/03_psd_contraction_lift.py`,
`outputs/03_psd_contraction_lift.{log,json}`, `scripts/04_contraction_dual_and_embeddings.py`,
`outputs/04_contraction_dual.{log,json}` (plus 01/02 audited above).

- **`Phi_op(G)=sup_H Φ_Box(G⊠H)/Φ_Box(H)`** (w1 README §4.1). I checked the
  laws: normalization via `H=E_n` (`Φ_Box(E_n)=n`, α(G⊠E_n)=nα(G) → ratio
  ≥α(G)); induced-subgraph monotonicity; submultiplicativity
  `Φ_op(G⊠H)≤Φ_op(G)Φ_op(H)` (sup ratio proof). **All valid.** Evaluation:
  `Φ_op(C7) ≥ α(C7²)/Φ_Box(C7) = 10/3 = 3.3333… > θ(C7)` (rigorous using
  α(C7²)=10 verified); `Φ_op(C5) ≥ 7/3 > √5` (uses prior `Φ_Box(C5²)≤7`,
  computer-assisted witness; even the rigorous part `α(C5²)/Φ_Box(C5)=5/3` and
  `H=E_n ⇒≥α=2` hold, so no sub-θ chance). This closure is a valid all-n
  upper bound but **provably overkill** at C7/C5; prior Stage 18 Thm 3B.1
  recorded the same 10/3 obstruction. Verdict: **VALID / PROVED FRAGMENT
  (closed overkill closure)**.
- **`R(G)=limsup_n Φ_Box(G^{⊠n})^{1/n}`** (§4.2). `R≥Θ` termwise; induced-
  subgraph monotone. Submultiplicativity open (needs a constant-factor product
  inequality for Φ_Box); no all-n upper bound on R; finite n=2 does not refute.
  `R(C7)≥Θ≥3.25884`, `R(C7)≤7` trivially. **CONDITIONAL; no strict bound.**
- **Entrywise polynomial/Schur-lift no-go Lemma 4.3.** Statement: for
  `f(x,y)=Σ_{i,j≥0} c_ij x^i y^j`, `c_ij≥0`, `f(1,1)>0`, it is impossible that
  `f(x,1)<0`, `f(1,y)<0` on `[-1,0)` and `f(x,y)<0` on `[-1,0)²`. **Proof gap
  found:** after showing `c_0j=c_i0=0`, the write-up claims the lowest-order
  term of `f(−ε,−ε)` is `c_{i0,j0}(−ε)^{i0+j0}>0`; `c_{i0,j0}` need not be
  positive and the lowest total degree need not be even. My LP feasibility
  search over nonnegative coefficient polynomials (zero constant/axis terms,
  grids including `−1e−6…−1`, degrees 2–7) found **no counterexample** —
  the lemma is plausibly true, but the written proof is incomplete and must be
  repaired or softened. Verdict: **UNSUPPORTED as written (proof gap); no
  counterexample found; natural-class no-go still plausible.**
- **PSD contraction lift (`03`, `04`).** For C5² the lift is strict
  (`max_nonedge_dot = −0.25`, rank 8) for η=0.2,0.8,2.0; for C7² it is
  `+0.0495156` (not strict; equals `½(1−cos(π/7))`) for all η and canonical/random
  rank-3 seeds; `05_verify_dual.log` gives an explicit dual certificate
  (y,λ; Σλ=1, λ≥0, S⪰0) proving *no* strict contraction Q exists for C7²
  (`certifies_no_strict_Q=true`; exact bound −½(1−cos(π/7))=−0.0495155660488).
  **VALID NEGATIVE certificate; no C7² improvement.** Band/near-flat lifts collapse to θ
  (prior Stage 19) — prior-art duplicate.

### 5.13 New w2 objects: algebraic inner-rank `H_A` collapse, association-scheme theorem scope

**Files.** `agents/c7-a-w2/README.md`, `scripts/module_rank_collapse.py`,
`outputs/module_rank_collapse.json`, `scripts/delsarte_collapse.py`.

- **Object B — inner rank `H_A(G)=inf{rk_A(M): M∈M_n(A) fitting}` over a
  finite-dimensional semisimple C-algebra A.** I checked the proof: independent
  set principal submatrix is diagonal units; inner rank factorization gives
  ≥|I|; Kronecker product gives submultiplicativity; Fourier decomposition
  `A≅⊕_i M_{d_i}(C)` gives inner rank `max_i⌈rank(M_i)/d_i⌉` and
  `H_A(G)=max_i h_{d_i}(G)`, where `h_d` is the d-block fractional minrank
  (`h_d = inf rank/d`, diagonal blocks normalized to I_d). Hence
  `H_A(G) ≥ inf_d h_d(G)=H_f^C(G)`, so on C7 `H_A≥7/2>θ`; for
  `A=C[H]` a finite group algebra the trivial representation gives
  `H_A≥h_1=minrank_C(C7)=4`. **VALID / PROVED FRAGMENT** — a clean
  noncommutative generalization of fractional Haemers, closed above θ
  (prior cycle21 A21.1; numerical F2 minrank C5=3,C7=4 reproduced).
  Minor **direction typo**: README writes `H_A(G) <= H_A(G[U])` for induced
  subgraphs; correct is `H_A(G[U]) <= H_A(G)` (restrict fitting matrix).
- **Theorem A scope overclaim.** README claims LP_C(n)≥θ^n for *every*
  symmetric association scheme **or coherent configuration** on Z7^n, and that
  non-translation/noncommutative schemes cannot help because "the discrete
  scheme is finest". This extension is **not established**: the prior F03-C1
  θ′-sandwich covers symmetric **Schur rings over Z7^n** (translation-invariant)
  and explicitly states "Non-translation association schemes are not covered:
  D_n is not their refinement." The discrete-scheme refinement argument needs a
  well-defined Delsarte LP/duality for arbitrary coherent configurations, which
  is not supplied. The **translation/wreath numerical part is valid
  calibration** (LP=θ^n n=1..8, prior-art duplicate). Verdict:
  **CONDITIONAL / scope OVERCLAIM beyond translation Schur rings**; translation
  case VALID CALIBRATION.
- **Cyclotomic MILP n=3 / `_find33` etc.** New files `cyclotomic_integrality_n3.py`,
  `_find33.py` were appearing at capture time; no completed output audited.

### 5.14 OBJECT.md §0 law (M) definitional error + Lemma A confirmation

- **Definitional error (requested by Pod V lead).** `OBJECT.md` §0 states
  "(M) monotonicity: `G→H` homomorphism ⇒ `F(G) ≤ F(H)`". For upper bounds
  `F≥α` this direction is **false**: C5 is 3-colourable so there is a
  homomorphism `C5→K3`, which would give `F(C5)≤F(K3)`, contradicting
  `α(C5)=2>1=α(K3)` (and even `F=n`: `5≤3` false). The correct sufficient law
  used by all objects is **induced-subgraph monotonicity**: `H` induced
  subgraph of `G` ⇒ `F(H)≤F(G)` (larger graph larger bound); L1.2 states it
  correctly. This is a definitional error only, **not a refutation of any
  object**; fix §0 (M) before submission.
- **Lemma A final wording CONFIRMED.** OBJECT.md's Lemma A reads: integer
  `F≥α` gives `F(C7)∈{3,4,…}`; `F(C7)=3` is invalid as an all-n bound because
  `α(C7²)^{1/2}=√10>3` (multiplicativity would give `α(C7²)≤F(C7)²=9`) or
  equivalently `Θ(C7)≥3.2588407547461085>3` forces any valid normalized
  multiplicative integer bound `≥4>θ`. This final OBJECT routing is **correct**;
  the README shorthand "since α(C7)=3" must be replaced by this argument.

### 5.15 Direct answer to Pod V lead follow-up on `G_p`

**Evidence:** `outputs/gp_c5_table.txt`, `outputs/gp_c5_table.json`,
`scripts/gp_c5_table.py`; winner matrix = w2's 2×2 block odd-cycle matrix
(singular values for q=5: 2.9356,2.9356,2.5263,2.5263,2.2361; q=7:
2.9668,2.9668,2.7286,2.7286,2.3985,2.3985,2.2361); C5² upper from
`M5⊗M5` (exact tensor identity, verified to 1e-14).

- `G_p(C5)`: lower `max(√5, 5^p)` for p<1 (proved via Θ(C5)=√5 and n^p from
  d=1); best explicit upper `U_p=2.5·2^p` (w4 clique-partition d=2, verified
  by me; also `min` with w2 block): .02 `[2.2361,2.5349]`, .05 `[2.2361,2.5882]`,
  .1 `[2.2361,2.6794]`, .2 `[2.2361,2.8717]`, .25 `[2.2361,2.9730]`,
  .5 `[2.2361,3.5355]`, .75 `[3.3437,4.2045]`, p≥1 exact `G_1=5`.
- `G_p(C5²)`: lower 5 (Θ(C5²)=α(C5²)=5); best explicit upper
  `(2.5·2^p)²` from the clique tensor (4-representation):
  .02 `[5,6.4257]`, .05 `[5,6.6986]`, .1 `[5,7.1794]`, .2 `[5,8.2469]`,
  .25 `[5,8.8388]`, .5 `[5,12.5]`, .75 `[5,17.6777]`, p≥1 exact 25.
  Sanity `5≤G_p(C5²)≤G_p(C5)²`: passes for all tested p; tensor identity
  `U_p(C5²)=U_p(C5)²` holds exactly.
- **Valid p range for C5 calibration:** all `p>0` satisfy the gate
  `G_p(C5)≥√5` (and `G_p(C5²)≥5`) by the proved laws; explicit upper bounds
  are ≥√5 for all tested p∈[0.02,2]. The only strict-improvement window is
  `0<p<1` (p≥1 gives `G_p=n` exactly). As p→0 the construction tends to
  `H_f(C5)=2.5>√5` and `H_f(C7)=3.5>θ`.
- **C7:** no tested p∈[0.02,2.0] gives an explicit `G_p(C7)` upper bound below
  `θ(C7)=3.317667207394096`. Best tested explicit upper = w4 clique-partition
  `3.5·2^p`: 3.5489 at .02, 3.6234 at .05, 3.7512 at .1, 3.8835 at .15,
  4.0204 at .2, 4.1622 at .25, 4.9497 at .5, 5.8863 at .75, exact 7 at p≥1;
  the p→0 limit 3.5. W2 block values are slightly worse (3.5680/.02,
  3.8538/.1, 5.6707/.5); w4 random-start optimizer values (5.7–6.55) are far
  worse. So: currently no.
- **Prior-art check for G_p:** no exact archive duplicate found (my FTS queries
  "block representation", "fractional Schatten", "Schatten spectral-mass",
  "inner rank", "nuclear norm", plus lead's "Schatten p norm fitting matrix").
  Nearest prior: W25.3 single-matrix `ψ_p` (= d=1 case, killed), cycle15
  Schatten-p quasi-norm fitting, Li's quantum `O_p` (values 2.5/3.5 on C5/C7,
  numerically closed), and fractional Haemers as the p→0 limit of `G_p`.
  **Novelty plausible but not externally certified.**

### 5.16 w4 README / worker deliverables status

- w4 README (`12:52`) documents O1 `F_p` (d=1, prior-art duplicate),
  O2 `G_p` (new live), O3 anisotropic orthogonal representations
  (`ξ_F≥minrank_F`, C7² gives ≥√12=3.4641>θ: valid collapse), O4
  noncommutative rank `≥` commutative rank (collapse; valid), O5 stable
  rank/effective rank normalization failure (I inspected
  `outputs/stablerank_counterexample.json`: `srank=1.000000000018<3=α(C7)`,
  `erank=1.0`, diag/nonedge constraints ok → **REFUTED surrogate**; README
  text quotes different σ but same conclusion), O6 simultaneous/field-adaptive
  minrank collapse (valid; all-field values equal).
- w4's random-start `F_p`/`G_p` table (C7 d=2 6.5505 at p=.1; best d=1
  5.7609 at p=.2) is superseded by w4's own clique-partition d=2 bound
  `G_p(C7)≤3.5·2^p` (3.7512 at p=.1, 4.0204 at p=.2) and `G_p(C5)≤2.5·2^p`
  (2.6794 at p=.1), which I verified independently and tabulate in
  `outputs/gp_c5_table.txt`; still all >θ (limit 3.5 as p→0).
- w4's log-majorization/submatrix monotonicity search (`logmajor_search.py`,
  `product_logmajor_check.py`) found no violation in my read; Fan interlacing
  `σ_i(submatrix)≤σ_i(M)` directly proves the needed inequality for all p>0.
- Worker submissions/READMEs read: lead, w1, w2, w4; w3/w5 scripts/outputs read
  (READMEs/submissions may still appear). Pod A root `LEDGER.md`, `BLOCKER.md`
  appeared at 12:59 ET (audited in §5.17); `POD_REPORT.md` had not appeared by
  13:03 ET; polling continues (log in `outputs/pod_a_poll.log`).

---

### 5.17 Root `LEDGER.md`/`BLOCKER.md` (12:59) and final w3/w4/w5 objects

**Root docs read.** `OBJECT.md` (12:59 update), `LEDGER.md`, `BLOCKER.md`,
`ROSTER.json` (POD_REPORT not yet present at 13:03 ET). Bottom line matches my
audit: no admissible all-n invariant with `F(C7)<θ`; strongest finite datum
box-secant `√11<θ` (gap 1.0424e-3, not liftable); integer/rank objects closed
above θ; surviving directions = box-secant power law, cyclotomic Fourier
support, Schatten infimum, non-fitting tensor, entropy defect. **Corrections
still required in the root docs:**
1. `OBJECT.md` line 19 **still** states "(M) monotonicity: `G→H`
   homomorphism ⇒ `F(G)≤F(H)`" (12:59 update did not fix it). Refuted as a law
   for upper bounds by `C5→K3` (`α(C5)=2>1=α(K3)`); use induced-subgraph
   monotonicity (which all objects actually use, L1.2) as law (M).
2. `LEDGER.md` row A0 (integer obstruction) shorthand "`α(C7)=3`, `θ∈(3,4)`"
   is insufficient; use OBJECT Lemma A's correct route: any valid normalized
   multiplicative integer bound has `F(C7)≥Θ(C7)≥3.25884>3`, or use
   `α(C7²)=10>9=F(C7)²` to exclude `F(C7)=3`.
3. `LEDGER.md` W1-D / `BLOCKER.md` assert the Schur-polynomial entrywise
   no-go as "proved". My audit of w1 Lemma 4.3 finds a **proof gap**
   (`c_{i0,j0}>0` / parity of lowest total degree unjustified); an LP search
   over nonnegative-coefficient polynomials with zero axes, degrees 2–7 found
   no counterexample, so the lemma is plausible but must be repaired or
   softened to "no counterexample found".
4. `LEDGER.md` W2-A asserts coherent-configuration Delsarte collapse for
   *all* association schemes/coherent configurations. Prior F03-C1 only covers
   translation-invariant Schur rings and explicitly excludes non-translation
   schemes; the w2 Theorem A scope is unproved. Restrict to translation
   schemes or supply the general Delsarte LP/duality proof.

**w5 objects (A-W5-02).** `theta_f` fractional packing/clique cover: valid
multiplicative upper bound, values C5 2.5, C7 3.5, G27 9; equals fractional
Haemers on odd cycles (cycle21 A21.1) — closed above θ (3.5 wall). `chi_f`
fractional chromatic is submultiplicative but fails normalization (C7 7/3<α=3;
G27 9/2<6), so not an upper bound. Marton max λ=log θ; Körner uniform entropy
log(n/α), complement gives `theta_f`; FI-4 Shearer/block-Marton at best
`Θ≤θ` (prior numerics at 33/108 codes positive slack); N1 Shearerized cover
collapses to `theta_f`; N2 hard-core partition function is supermultiplicative
on strong products (C5² `λ²` coefficient 200>35) → **REFUTED** as raw upper
bound. No strict improvement; all known closures. (Some README values/notes
"in progress" — calibration receipt `outputs/calibrate_fractional.json` exists.)

**w3 objects O3/O4 (A-W3-02).** Gowers `U²` LP equals Delsarte/θ exactly on
C5,C7,C5²,C7² (values match to 1e-12); higher `U^k` do not vanish on max codes
(C7 `{0,2,4}` is a 3-AP; C5² max code has 25 ordered 3-APs vs random 9), so no
"independent⇒small U^k" inverse theorem; analytic-rank level-1 bound ≈9.22
(C7) loose and not a spectral point (prior P4-10/W2-13). Tropical rank: C5=3,
C7=5 for closed-neighbourhood 0/∞; random integer min C5=4, C7=5; integer ≥5>θ;
submultiplicativity only numerically checked on random 2×2 (no violation) —
general proof open, but value cannot beat θ. **VALID NEGATIVE SCREENS.**

**w4 H_p (A-W4-05).** Hermitian spectral `H_p(G)=inf_{M=M* fitting} Σ|λ_i(M)|^p`:
normalization (`α≤H_p` via Cauchy interlacing on `I_m`), multiplicativity
(eigenvalues of Hermitian tensor product multiply), `H_p=n` for p≥1,
`H_p≥F_p`; values C5 4.00–4.41, C7 5.88–6.40 for p=.05–.75 — all >θ;
no sub-θ value. Valid new family/conditional, closed if `F_p≥minrank` proved.

**Clique-partition `G_p` upper bound (verified).** w4's `N=Σ_i 1_{P_i}1_{P_i}^T`
with `P_i={(i,0),(i+1,1)}` is a valid d=2 representation (I checked: diag
`I_2`, nonedge blocks 0, rank q, singular values all 2), giving
`G_p(C_q) ≤ (q/2)2^p`. Best explicit C7 upper bounds: 3.5489(.02), 3.6234(.05),
3.7512(.1), 3.8835(.15), 4.0204(.2), 4.1622(.25), 4.9497(.5), 5.8863(.75),
exactly 7 at p≥1; limit 3.5 as p→0 — **all >θ**; w4's random-start values
(5.7–6.6) are superseded. `outputs/gp_c5_table.txt` now uses
`min(w2-block, clique)`; for C5 the clique bound `2.5·2^p` is best (2.6794 at
p=.1) and C5² tensor `(2.5·2^p)²` (7.1794 at p=.1), satisfying all gates.

---

### 5.18 `POD_REPORT.md`/`.json` (appeared 13:07:38 ET) — final audit notes

- **Bottom line accurate:** "Phase 0 complete — no admissible all-n invariant
  with `F(C7)<θ` found; exact collapses and a sharp missing lemma recorded."
  Matches every independent check in this audit. Strongest finite datum remains
  the box-secant `√11<θ` (gap `1.0424e-3`, computer-assisted, finite-level).
- **Errata still repeated in POD_REPORT.md/json (also in OBJECT/LEDGER 13:07):**
  1. Point 4 / integer obstruction: "Any integer-valued `F≥α` has
     `F(C7)≥4>θ(C7)` (since `α(C7)=3`)" — **wrong reason**; use OBJECT
     Lemma A: `F(C7)=3` is excluded only by multiplicity/normalization
     (`Θ(C7)≥3.25884>3`, or `α(C7²)=10>9=F(C7)²`).
  2. Point 5: association-scheme/coherent-configuration Delsarte collapse
     stated for all schemes; prior F03-C1 covers **translation Schur rings
     only** and excludes non-translation schemes — scope unproved.
  3. `c7-a-w1` "Schur-polynomial no-go" listed as proved; Lemma 4.3 has a
     proof gap (no counterexample found by LP degree≤7; repair/soften).
  4. "Haemers `minrank(G27)=7`": w5 `part_b_verification.json` ranks the
     witness `M=I−A` (7 over Q and mod 2,3,5,7,11) — that proves only
     `minrank≤7`; with `α=6` only `≥6` follows. Equality is not certified by
     that JSON; cite a source or prove `≥7`.
- **New w5 verification (positive):** `part_b_verification.json` reports
  `alpha_c73_exact=33`, with a size-33 witness (`coords`, 33 triples) and a
  claimed exhaustive upper bound `≤33` (slice trap: 60,760-vertex `five_adj`
  graph has no odd closed walk of length 3/5/7; four dihedral profiles at M=34
  have 0 transfer hits). I independently loaded the 33 witness and checked it
  with my own `C7³` adjacency builder: **33 coords, independent=True,
  conflicts=0**. I did not re-prove the exhaustive upper bound; if its
  proof/code is sound this upgrades `α(C7³)=33` from prior citation to a fresh
  independent verification (finite-level calibration only, not a Θ bound).
- **G_p in POD_REPORT:** "numeric C7 values ≥5.57 (F_p) / ≥3.55 (G_p)" is
  consistent with best explicit `G_p(C7)≤3.5·2^p` (3.5489 at p=.02, limit
  3.5; all >θ); see §5.15/5.17 and `outputs/gp_c5_table.txt`.
- **w5 entropy/N2 receipts:** `outputs/calibrate_fractional.json`,
  `outputs/entropy_calibration.json` exist; my independent coefficient check
  `C5²` independent pairs =200 >35=`[λ²]Z_C5²` confirms N2 supermultiplicativity
  refutation.
- Root `ROSTER.json` 6/6 members; worker READMEs/submissions exist for
  w1,w2,w3,w4,w5 and lead. All writes in my dir; no `__pycache__`; no git.

---

## 6. (reserved) additional candidates — appended as Pod A files appear

---

## 7. Scripts and how to run

Pinned interpreter (as instructed):
```bash
PY=/opt/homebrew/opt/python@3.15/bin/python3
DIR="<campaign_root>/runs/phase0/pod_v_verify/c7-v-w5"
cd "$DIR"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 "$PY" -B -W error scripts/check_calibration.py \
  > outputs/check_calibration.txt 2>&1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 "$PY" -B -W error scripts/check_minrank_fp.py \
  > outputs/check_minrank_fp.txt 2>&1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 "$PY" -B -W error scripts/check_sign_variants.py \
  > outputs/check_sign_variants.txt 2>&1
```

| Script | Purpose |
| :--- | :--- |
| `scripts/common.py` | own graph builders `C5,C7,G27`, strong product/power, exact rational rank, MILP α, theta SDP, blow-up. |
| `scripts/check_calibration.py` | exact calibration compass + G27 SRG/identity + lower codes + brief-discrepancy audit. |
| `scripts/check_minrank_fp.py` | exact `F_p` minrank via RREF subspace enumeration + inclusion–exclusion; C5/C7/K3/P3/C4/K_{2,4} probes; fractional-Haemers closure note. |
| `scripts/check_sign_variants.py` | independent refutation/calibration of Pod A lead's sign-constrained theta probe (nonneg = θ; nonpos ≡ 1). |
| `scripts/check_sign_variants.py` | independent audit of lead sign-constrained theta probe (nonneg=theta; nonpos≡1 universal). |
| `scripts/audit_schatten.py` | w4 Schatten d=1 F_p family: laws, relaxation, multi-start search, saved-matrix inspection (`outputs/audit_schatten.txt`). |
| `scripts/audit_w2_w3.py` | w2 odd-cycle block fitting determinant/rank, w3 d=1/d=2 translate ranks, hypergraph kappa LP (`outputs/audit_w2_w3.txt`). |
| `scripts/audit_lead_and_gp.py` | lead box-secant/Thetas_box witness, alpha C7², cyclotomic status, G_p laws/tensor identity (`outputs/audit_lead_and_gp.txt`). |
| `scripts/gp_c5_table.py` | explicit G_p(C5), G_p(C5²), G_p(C7) interval table for p∈[.02,2] (`outputs/gp_c5_table.txt/json`). |
| `scripts/build_submission.py` | builds submission.json and submission.md from the audited candidate ledger. |
| `scripts/poll_pod_a.sh` | 30×20 s directory snapshot log of Pod A (`outputs/pod_a_poll.log`); restarted for root LEDGER/BLOCKER/POD_REPORT polling. |

Also in `outputs/`: `w4_schatten_rerun.{txt,json}` (exact reproduction of w4
`schatten_probe_v1.json`), `w4_compression_check.txt` (read-only rerun of w4
compression check), `sign_variants_result.json`, `audit_*_result.json`,
`pod_a_poll.log`, and the captured stdout of every checker.

No `__pycache__` is produced (`-B`, `PYTHONDONTWRITEBYTECODE=1`); no git; no installs;
only this directory is written.
