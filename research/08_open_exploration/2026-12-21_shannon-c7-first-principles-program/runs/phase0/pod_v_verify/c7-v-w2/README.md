# c7-v-w2 — independent adversarial audit of Pod S (spectral-point / weighted-C5 / graph-limit / entropy-type upper bounds)

| Field | Value |
| :--- | :--- |
| Worker | c7-v-w2 (direct worker of Pod V / lead c7-pod-v) |
| Timeline | tree-6be26c8968d658d3, shared task-51 |
| Scope | ONLY `<campaign_root>/runs/phase0/pod_v_verify/c7-v-w2/` (README.md, submission.json, submission.md, scripts/, outputs/) |
| Target audited | `<campaign_root>/runs/phase0/pod_s_spectral/` (read-only; Pod S written concurrently by 6 agents) |
| Status | LIVE — rubric + independent checkers calibrated; Pod S scan running (see §6 log) |

Campaign root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program` (paths below are relative to it unless absolute).

---

## 1. What counts as a solution (the proof obligation)

Per `DIAGNOSIS.md` §1 and `PLAN.md`, a strict-branch solution needs a graph functional `F` (or tensor spectral point) with **for all n**:

1. **normalization**: `F(G) ≥ α(G)` for every finite graph `G` in the domain (or the required normalized/weighted version; for a type-adaptive point `F(C5,P) ≥ C(C5,P)` and a strict gap below `λ(C5,P)` at one full-support type `P` via the recorded Step-19 Thm D2 reduction);
2. **monotonicity** under the relevant preorder (see L2 below);
3. **submultiplicativity** under strong product `⊠` (or multiplicativity for a spectral point), hence `F(G^n) ≤ F(G)^n` and `Θ(G) ≤ F(G)`;
4. a **rigorous evaluation** `F(C7) < ϑ(C7) = 3.3176672073940954`.

`Θ(C7) = lim_n α(C7^⊠n)^{1/n} = sup_n α(C7^⊠n)^{1/n}`. A **finite-level** number `UB_n ≥ α(C7^n)` is a valid upper bound on the `n`-th term only. It yields **no** upper bound on `Θ(C7)` unless it is the value of an all-`n`-valid functional (or an all-`m` submultiplicative family `F_m` with `α(C7^m) ≤ F_m`, `F_{m+k} ≤ F_m F_k`). `Θ(C7) ≥ α(C7^n)^{1/n}` is a lower-bound statement, never an upper one. The recorded traps `ϑ`-split closure (`VSC(C5)=2<√5` but `VSC(C5^2)=5>4`; HANDOFF §2.2) and PSD sign-rank (`r_+(C7^2)=10`, `ΦBox=11<ϑ²`, no all-n engine; PLAN Track H) are the canonical precedents.

## 2. Audit rubric — laws every spectral-point / graph-functional candidate must satisfy

Let `G ↦ Abar` denote graph complement; `hom(A→B)` an adjacency-preserving map; `E_n` the edgeless `n`-vertex graph; `K_n` the complete graph.

| Law | Statement | Exact test / falsifier |
| :--- | :--- | :--- |
| **L0** domain / well-definedness | `F` is defined for every finite simple graph (or a stated domain closed under `⊠`, complement, disjoint union, homomorphic images needed below); finite real; `F(K1)=1`. If weighted/typed: state the type space, normalization, and that the type is full-support / rational-approximable. | Undefined on any calibration graph, `F(K1)≠1`, or dependence on representation/numerical solver → REFUTED/UNSUPPORTED. |
| **L1** normalization (upper-bound property) | `F(G) ≥ α(G)` for all `G` (for a spectral point `F∈Δ(𝒢)` also `F(K_n)=n`; for a **lower** bound functional the inequality reverses). | Testbench: `C5:2, C7:3, C5²:5, C7²:10, G27:6, K_n:n, E_n:n`. Any `F(G)<α(G)` → **REFUTED**. |
| **L2** monotonicity | **Cohomomorphism order** (the correct covariance for upper bounds and for `Δ(𝒢)`): if `hom(A→B)` then `F(Abar) ≤ F(Bbar)`, equivalently `G ≤_c H` (`hom(Gbar→Hbar)`) ⇒ `F(G)≤F(H)`. In particular induced subgraph `H⊆G ⇒ F(H)≤F(G)`; quotient `G→K_χ` gives `F(Gbar)≤F(E_χ)`. **Caution**: plain adjacency hom `G→H` gives `α(G) ≥ α(H)` (opposite direction; e.g. `C5→K3`, `α(C5)=2>1=α(K3)`). The brief's shorthand "G→H ⇒ F(G)≤F(H)" is only correct in the cohomomorphism convention; a candidate asserting plain-direction hom-monotonicity together with `F(K_n)=n` is inconsistent (`C5→K3` would force `√5≤1`). | Harness `02_laws_harness.py` enumerates hom pairs among `K1..K5, E2..E5, C5, C7, C5²` and checks `F(Abar)≤F(Bbar)`. E.g. `C7→C5` exists (closed 7-walk), so `F(C7bar)≤F(C5bar)`; `C5→K3` exists, so `F(C5bar)≤F(E3)=3`. |
| **L3** strong-product submultiplicativity | `F(G⊠H) ≤ F(G)F(H)` for all `G,H`; then `F(G^n) ≤ F(G)^n` and (with L1) `Θ(G) ≤ F(G)`. A spectral point has equality for `⊠` and additivity for `⊔`. | Testbench pairs `(C5,C5), (C5,C7), (C7,C7), (C7,K2)`, squares. `α` itself FAILS: `α(C5²)=5 > 2·2=4` (so `α` is supermultiplicative). A functional violating L3 at any tested pair cannot bound `Θ` from above. |
| **L3b** additive under disjoint union | `F(G⊔H)=F(G)+F(H)` (required of `Δ(𝒢)`; not needed for the scalar bound alone). | Harness checks `C5⊔C5`, `C5⊔K2`, `K2⊔K3`. |
| **L4** rigorous evaluation | `F(C7)<ϑ` must be a **proved** evaluation of the defined all-`n` functional: exact arithmetic, rational dual certificate, rigorous interval, or a written proof — not a floating-point solve alone. `ϑ(C7)=7cos(π/7)/(1+cos(π/7))=3.3176672073940954`. | A float SDP residual `~1e-8` is not a proof. If `F(C7)≥ϑ` no strict-branch progress. |
| **L5** all-`n` closure | Definition/laws must hold for all `n` (or all graphs), not just a fixed level. A finite-level `UB_n` is **never** quoted as a `Θ` bound. | See `finite_level_theta_verdict()` in the harness; a claim `Θ(C7) ≤ UB_n^{1/n}` from one level → **OVERCLAIM/REFUTED**. |
| **L6** spectral-point admissibility / W32.3 window | If `F∈Δ(𝒢)` and `x=F(C7)<ϑ`, then `c=F(C5)∈[√5,5/2]`, `xy≥7` with `y=F(C7bar)`, `y≤min(c,7/3)`, and strictly `y>7/x>ϑ(C7bar)=2.1099162641` (strict complement surplus, W32.3 triple crossing). If `c=√5` (G1-tight) also `g_φ(5/2)=√5, g_φ(3)=3, g_φ(7/2)<ϑ`, `g_φ(12/5)>2.143594` when `x<3.265544`. Known points all have `x≥ϑ`; no known point enters the window. | Harness checks L6 on the candidate's values. `F(C5)<√5` → over-kills `C5`/REFUTED; `F(C7)F(C7bar)<7` → REFUTED; values inside window may still be a new point. |
| **L6b** complement-surplus consequence (valid for any submultiplicative upper bound) | If `F` satisfies L1+L3 then `F(C7)F(C7bar) >= F(C7 boxtimes C7bar) >= alpha(C7 boxtimes C7bar) >= 7` (diagonal is an independent 7-set). Hence if `F(G)<=theta(G)` pointwise (e.g. a min of theta with another point) then `F(C7bar)<=theta(C7bar)=7/theta(C7)` forces `F(C7)>=theta(C7)`: a pointwise-min-below-theta candidate can never beat theta on C7. Any strict window point must have `F(C7bar)>theta(C7bar)`. | Apply to S8/S12G and any `min(F_theta,F_other)` functional; e.g. w1's `F_pin<=F_theta` fails this test for strict improvement. |
| **L7** G27 positive control (quality gate, not a logical law) | `Θ(G27)≤7<9=ϑ(G27)` (Haemers rank-7 `I−A`); `α(G27)=6`. Any valid `F` must satisfy `F(G27)≥6`. To dominate fractional Haemers on the testbed a new spectral point should give `F(G27)≤7`; a point with `F(G27)>7` is not invalid but is dominated on `G27` and still needs its own `C7` proof. | `F(G27)<6` → **REFUTED**. `F(G27)>7` → flag dominated (not a refutation). |
| **L8** prior-art / dedup | Reduce to a known object: Lovász `ϑ` (`x=3.317667`, `y=2.109916`), fractional clique cover `χ̄_f` (`3.5, 7/3`), fractional Haemers `H_f^F` (`x=3.5`, `H_f(C5)=5/2>√5`, `H_f^F(P*)=371`), O_p / α* → `3.5`, tracial Schatten → `ϑ`, Petz–Rényi `ϑ_α ≥ ϑ`, Vrana log-convex interpolation (geometric mean at vertex-transitive `C7` ≥ϑ, Cycle 23 Prop B23.2), fractional-Haemers type-refined relaxation (W-01 logical kill: exact uniform-C5 calibration fails). | If the candidate reduces to/collapses onto one of these, state the exact reduction; not a new point. |

**Verdict taxonomy** (per candidate object/claim): `VALID/PROVED FRAGMENT` (a fully proved fragment worth keeping, not necessarily a solution), `CONDITIONAL` (valid implication with explicit open hypotheses), `REFUTED` (explicit counterexample or law violation), `UNSUPPORTED/OVERCLAIM` (not established; e.g. finite-level number quoted as `Θ`, numeric residual called exact, missing all-`n` closure), `PRIOR ART` (valid but reduces to known object).

**Rubric for finite-level SDP/numerical values** (asked explicitly by the brief):
- A value `UB_n` from an SDP/LP/numerical solve is at most a **numerical upper bound on `α(C7^n)`**, valid only if a rigorous dual/primal certificate is supplied; with a float residual it is "numerical".
- It is **legitimate** as a finite-level laboratory datum, a test of a relaxation's strength, or a screen *if and only if* the text does not convert it into a `Θ` bound.
- It is an **illegitimate `Θ` bound** if presented as `Θ(C7)≤UB_n^{1/n}`, `Θ(C7)<ϑ`, or "beats the C23 floor asymptotically" without an all-`n` submultiplicative/multiplicative object. Even an infinite sequence `UB_n<ϑ^n` at every computed `n` does not by itself bound `Θ` below `ϑ` absent a limit theorem/submultiplicativity.

## 3. Independent exact calibrations (self-computed, no Pod S code)

Script `scripts/00_exact_calibrations.py` (stdlib only, `fractions.Fraction`, rigorous rational intervals; stdout captured in `outputs/00_exact_calibrations.txt`, JSON `outputs/00_exact_calibrations.json`).

| Quantity | Value | How established here |
| :--- | :--- | :--- |
| `α(C5)` | 2 | exhaustive branch-and-bound + witness |
| `α(C5²)` | 5 | exact B&B on 25 vertices; diagonal witness `{(i,2i)}` verified independent |
| `√5` | `[2.23606797749978980505, 2.23606797749978980505]` | `isqrt` rational bracket with `lo²≤5≤hi²` |
| `ϑ(C5)` | `√5` exactly | `C5` vertex-transitive; `Θ(C5)=√5` (Lovász) |
| `α(C7)` | 3 | exhaustive B&B + witness |
| `α(C7²)` | 10 | exact B&B on 49 vertices + witness |
| `ϑ(C7)` | bracket `[3.31766720739409537444, 3.31766720739409537444]` | rational bisection of `8c³−4c²−4c+1=0` for `c=cos(π/7)` (monotone root on `[0.9,0.91]`), then `7c/(1+c)` |
| `ϑ(C7bar)` | bracket `[2.10991626417474220645, 2.10991626417474220645]` | `1+1/c`, hence `ϑ(C7)ϑ(C7bar)=7` |
| `G27` | SRG(27,10,1,5), spectrum `10^1,1^20,(−5)^6`, `α(G27)=6`, `ϑ(G27)=9` **exactly** | own 27-lines construction; exact `A²=5I+5J−4A`; trace/Hoffman gives `ϑ≤9` and complement `SRG(27,16,10,8)` gives `ϑ(G27bar)≤3`, with `ϑ(G)ϑ(Gbar)≥27` ⇒ `ϑ(G27)=9`; exact rational rank of `I−A` is **7** ⇒ `Θ(G27)≤7<9` |
| `q=(359,19,8,8,348)`, `|q|=742` | as given | integer sum |
| `α_w(C5[q])` | **367**, maximizers `{0,2},{0,3},{1,4}` | exact enumeration over all 11 independent sets of `C5` |
| `α_w²` diagonal code | **134753** = `Σ_i q_i q_{2i}` | exact integer identity (lower bound; equality via MILP below) |
| `max(α_w,|q|/2)` | **371** = recorded `H_f^F(P*)=371` (Step-19 D1) | exact `max(367,371)` |
| `H_f(C5)` | `5/2` (prior record, Lean `fracHaemers_oddCycle` k=2) | cited prior-art fact, not re-proved here |

Script `scripts/01_milp_and_theta.py` (HiGHS via `scipy.optimize.milp`; CLARABEL via `cvxpy`; captured in `outputs/01_milp_and_theta.txt`/`.json`):
- exact MILP: `α(C7²)`, `α(C7³)`, `α_w(C5[q]²)`, `α_w(C5[q]³)`, `α(G27)` (independent cross-check of `00`'s B&B values);
- numerical SDP: `ϑ(C5)`, `ϑ(C7)`, `ϑ(C7bar)`, `ϑ(G27)`, weighted `ϑ_w=367.5885577389` (must lie in recorded rational bracket `[367.588537328, 367.589300180]`), optimal type `p*`, `λ(C5,p*)≈0.141752247105`, `H(p*)≈0.7460183049`, uniform calibration `λ(C5,U)=log√5`.

Script `scripts/02_laws_harness.py` — the executable rubric: `check_candidate(F, ...)` returns PASS/FAIL per law L0,L1,L2,L3,L3b,L6 with explicit violations, and `finite_level_theta_verdict(n, UB_n, ...)` encodes the finite-level guard. Self-test (`outputs/02_laws_harness_selftest.txt`): Lovász `ϑ` passes L0–L3,L3b,L6; `|V(G)|` fails L2; `α` fails L3 (`α(C5²)=5>4`); `α(C7)=3` quoted as `Θ` → `NOT A THETA BOUND`.

Script `scripts/03_claim_scanner.py` — triage scan of every Pod S text file: lists scanned files with sha256/size/mtime, every explicit `Theta(C7) ≤/< number` or capacity claim, every theorem/verdict line, and suspicious sub-`ϑ` numeric claim lines without qualifiers. Human adjudication still required.

## 4. Prior-art anchors (for dedup; exact files in read-only repo)

- **W-01 weighted-C5 campaign** `research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md` (closed, logical kill):
  - constants re-verified: `α_w=367`, `α_w²=134753`, `θ_w≈367.5885577389` in rational bracket `[367.588537328,367.589300180]`, `λ(C5,p*)=0.141752247105`, `p*=(0.7009033385,0.0131837240,0.0102275579,0.0084503708,0.2672350087)`, `H(p*)=0.7460183049`.
  - `H_f(C5)=5/2` (Lean `fracHaemers_oddCycle`, k=2) ≠ `√5`; `H_f(C5²)≥21/4`; fractional clique-cover surrogate `25/4`. **Uniform-C5 exact calibration fails ⇒ logical kill of the type-refined fractional-Haemers relaxation as the calibrated type-adaptive candidate.** Weighted-pentagon field itself not refuted.
  - n=2 type-refined fractional Haemers: all 15 types `H_f^F=α`; 10 equality, 5 finite-level deficits `(1/2)log2<log2` at nonadjacent-pair types whose true capacity is already `λ(P)`. So finite-level deficits are not asymptotic gaps.
- **Step-21 spectral-synth** `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md`:
  - admissibility filter F1–F6 / window table (`x=3.2588407547 → y∈(2.148003,2.236068]`; `x=3.30 → (2.121212,2.236068]`); all known points `x≥ϑ`.
  - **S1** weighted-pentagon gap: `C(C5,P)<λ(C5,P)` at one full-support type ⇒ `Θ_w(P*)<ϑ_w(P*)` and Step-19 Thm D2 sandwich gives `Θ(C7)<ϑ`; open for every non-uniform full-support `P`; `C(C5,U)=λ(C5,U)=log√5`; Vrana's G-join formula `log Θ(C5[q])=max_P[λ(C5,P)+ΣP_i log q_i]`. Prior screens: `θ_w`-tight for HTS/θ*/minrank*/ordinary Delsarte type-LP and `H_f^F(P*)≥371>θ_w`.
  - **S2** tracial asymptotic point; **S3** mixed Lovász–Motzkin proportional-rank family; **S4** Vrana convex-corner functor (framework only).
  - screened out: Petz–Rényi `ϑ_α≥ϑ`; O_p →3.5; tracial Schatten `≥ϑ`; tracial Haemers 3.5; Vrana log-convex interpolation = geometric mean ≥ϑ at vertex-transitive `C7`; Körner graph entropy →3.5; tensor support functionals `≥H_f=3.5`; etc.
- **`memory/WORKING_STATE.md`**:
  - Track-W small-type check (2026-12-18): unweighted C5 type-LP = `√5^n` (n=1..7); at `P=(2,1,1,1,1)/6`: `λ=.780355`, `e^{6λ}=107.9999984`, fixed-type `ϑ=45.0003` (root 1.886), ratio .4167; at `P=(2,2,1,1,1)/7`: `λ=.759996`, `e^{7λ}=204.3781`, `ϑ=104.9995` (root 1.944), ratio .5138; Vrana Prop 3.4 gives nth-root limit `e^λ` → finite-type deficits are not asymptotic gaps; naive type-margin Delsarte LP = `√5^n`; Track W n=2,3 type-LP cannot see `p*` (first positive-λ rational type n=23).
  - `H_f^F(C7)=7/2` all fields (cycle21 A21.1/F13-C2); `Θ(G27)≤7<9=ϑ(G27)`; `VSC(C5)=2<√5` but `VSC(C5²)=5>4` (not submultiplicative, never quote roots as Θ bounds); PSD sign-rank finite beat at n=2, n=3 far above.
  - `DIAGNOSIS.md` §2: "Weighted C5 / type-adaptive spectral point: a strict inequality `C(C5,P)<λ(C5,P)` for one full-support type is a recorded theorem implying `Θ(C7)<θ`. The first fractional-Haemers type-refinement screen failed its uniform-C5 calibration; the weighted-pentagon field itself is not refuted."
- **`HANDOFF.md`** §2–§3: VSC not submultiplicative; "candidate W-1 closed as finite-level curiosity absent a product theorem"; "do not over-kill C5 (Θ(C5)=√5)".
- **`PLAN.md`** Track W: work at `C5[q]` `q=(359,19,8,8,348)`; `α_w=367, α_w²=134753, α_w³=49475407, ϑ_w≈367.58856` (99.87% finite attainment); "do NOT rerun HTS, θ*, minrank* or the ordinary Delsarte type-LP: proved θ_w-tight"; kill if relaxation equals θ-corner or dominated by θ_w-tight bound; success = rigorous value `<λ(C5,P)` at one type.

## 5. Files

| file | purpose |
| :--- | :--- |
| `scripts/poll_pod_s.sh` | 20 s poller of `runs/phase0/pod_s_spectral/` to `outputs/pod_s_poll.log` |
| `scripts/00_exact_calibrations.py` | rigorous stdlib calibrations (C5, C7, G27, weighted C5, W32.3) |
| `scripts/01_milp_and_theta.py` | exact HiGHS MILPs + CLARABEL theta SDPs / weighted pentagon |
| `scripts/02_laws_harness.py` | executable audit rubric + finite-level guard + selftest |
| `scripts/03_claim_scanner.py` | Pod S text/claim triage scanner |
| `scripts/04_snapshot_pod_s.py` | snapshot Pod S evidence (hashes + text) |
| `scripts/05_independent_lambda_checks.py` | independent lambda / Vrana-G-join / splitting checks |
| `scripts/06_quadratic_phi_t_probe.py` | exact support-enumeration audit of `phi_t` |
| `scripts/07_phi_t_L3_counterexample.py`, `scripts/08_search_L3_at_4over7.py` | L3 counterexample searches (false-negative screen) |
| `scripts/09_verify_pod_s_claims.py` | 36 claim checks, 0 failed |
| `scripts/10_build_submission.py` | builds `submission.json` |
| `scripts/11_S8_L3_counterexample_check.py` | exact Fraction confirmation of `phi_t` L3 failure at t=4/7 |
| `scripts/12_w4_signrank_cert_check.py` | independent integer-Gram rank-10 check |
| `outputs/00_exact_calibrations.{txt,json}` | captured stdout + values |
| `outputs/01_milp_and_theta.{txt,json}` | captured stdout + values |
| `outputs/02_laws_harness_selftest.{txt,json}` | harness selftest |
| `outputs/pod_s_poll.log` | timestamped Pod S directory polling evidence |
| `outputs/pod_s_snapshot_*.json` | full Pod S snapshot/hashes at audit time |
| `outputs/03_claim_scan.json` | scanner output |

## 6. Pod S candidate ledger

Pod S was empty 12:35–12:39 EST; first file `w3_entropy_type/scripts/probe_lambda.py` at 12:40. By 12:56 EST it contained `LEDGER.md`, `CALIBRATION.md`, `ROSTER.json`, `lead/` probes and workers w1–w5. No top-level `OBJECT.md` / `BLOCKER.md` / `POD_REPORT.md` had appeared by the final poll; the audit covers every concrete claim present in `LEDGER.md`, `CALIBRATION.md`, worker outputs/scripts and the lead probes. Full machine-readable ledger: `submission.json` (30 entries); narrative: `submission.md`.

| id | object | verdict |
| :--- | :--- | :--- |
| S0 | weighted-C5 reduction + anchors | PRIOR_ART (recorded open core; constants reproduced) |
| S1 | type-refined fractional Haemers | PRIOR_ART (W-01 logical kill) |
| S2 | fixed-type theta / Delsarte / HTS / theta* / minrank* | PRIOR_ART (theta_w-tight; finite-type limit e^lambda) |
| S3 | O_p / tracial / quantum / Rényi | PRIOR_ART (all >=theta) |
| S4 | Vrana corner framework | PRIOR_ART (no concrete crossed corner) |
| S5–S7 | F_t, C_loc, FRAC/QSTAB | PRIOR_ART (prior exact kills) |
| **S8** | **lead `phi_t(G)=1/min x^T(I+tA)x`** | **REFUTED** — exact `phi_{4/7}(C7)=201/61`, `phi_{0.6}(C7)=101/31<Theta_lo`; L2 fails (K3~K1: 7/5; P6->E3: 201/61>3); L3 fails at t=0.75 (`phi(C5^2)=5>(15/7)^2`) and at t=4/7 via `G=C5[Kbar_2]`: `phi(G)=4`, `phi(G^2)>=20>16` (lead receipt, independently re-verified with Fraction arithmetic) |
| S9 | lead leaky theta corner | REFUTED (over-kills C5) |
| S10A | noncommutative Haemers rank | PRIOR_ART (collapse `H_nc^F=H^F` valid; 7/2 on C7) |
| S10B | unitary-invariant norm fitting | REFUTED (value = `||I_n||>=n`, trivial) |
| S10C | `l_p->l_q` norm fitting | REFUTED (exact nonmultiplicativity; `F_root=sqrt7<alpha=3` trap) |
| S10D | PSD box as spectral point | REFUTED (`Phi_Box(C7)=3`, `C7^2 in [10,11]`, 10>9 nonmultiplicative; exact integer rank-10 Gram verified) |
| S10E | conditional even-power box law CB | CONDITIONAL (k=1 only; prior Track H; first test C7^4<=121) |
| S10F | integer/half-integer dichotomy | PROVED_FRAGMENT |
| S10G | w1 `04_lambda_dual_cert` | VALID_FRAGMENT (gives correct `lambda(C5,P2)=0.7599959553`) |
| S10H | w2 H2/H3 empirical screen | VALID_FRAGMENT (empirical only; C5xC5 forces C>=5/4) |
| S11A | `F_2` Lasserre-2 tensor-power closure | CONDITIONAL (generic Fekete closure valid; H2/H3 open; C>=1.25 vs n=4 needs C<1.0569) |
| S11B | angle-threshold corner `C_t` | REFUTED (C3 fails on K1+K1; f(C5)=2.2333<sqrt5 at t=.001) |
| S11C | power-projection corner | REFUTED (f(C5)<=1<2) |
| S11D | Rényi corner entropy | REFUTED (P3/C3 fails) |
| S12A | w3 lambda anchors | VALID_FRAGMENT (matches record and independent SDP) |
| S12B | w1 weighted anchors | VALID_FRAGMENT (with `results.lambda` mislabel defect) |
| S12C | w1 "exact_certificates" | OVERCLAIM (rounded decimal brackets, not certificates) |
| S12D | w3 entangled/mixed test-state bound B_n | CONDITIONAL (valid finite-level UB; collapse-to-Marton theorem unproved; partial output) |
| S12E | w3 Rényi-k purity family | CONDITIONAL (k=inf strongest; no numerics/limit) |
| S12F | w1 type-class table n<=4 | VALID_FRAGMENT (laboratory: theta=alpha on 120 types) |
| S12G | w1 pinned `F_pin=min(F_theta,F_Hf)` | REFUTED for C7 strict branch (valid L6b obstruction: f<=theta pointwise + L3 ⇒ f(C7)>=theta; refinement status unproved; weighted-C5 margin 1.066e-4) |
| S11E | w2 pullback LP (C5 pullbacks alone) | VALID_FRAGMENT (negative screen: max geo=1/sqrt5=0.4472>1/theta=0.3014; pullbacks alone don't obstruct) |
| S13A | w5 exact calibration | PROVED_FRAGMENT (independently matches my 00/09) |
| S13B | w2 window arithmetic | VALID_FRAGMENT |

### Documentation defects found in Pod S (exact refs)

1. `CALIBRATION.md` §1 P2 row: `lambda(C5,P2)=0.7898300906` "matches record .78983" — WRONG; record `.759996` (`memory/WORKING_STATE.md:25`); `0.7898300906 = H(P2)-lambda = lambda(C5bar,P2)`; correct `0.7599959553` (w3; w1 `lambda_H22_edge_zero`; w1 `04_lambda_dual_cert.json`).
2. `CALIBRATION.md` §1: `P*=q/742=(0.7009...)` mislabels; `q/742=(0.483827,0.025606,0.010782,0.010782,0.469003)`.
3. `CALIBRATION.md` §3: `y<=f(C5)<=7/3` wrong; c can be 5/2; use `y<=min(c,7/3)`.
4. `w1 01_lambda_c5.json`: `results[*]["lambda"]` uses nonedge-zero `H+val=H-lambda=lambda(C5bar,P)` for non-uniform P.
5. `w1 02_weighted_theta.json`: "exact_certificates" are rounded numeric brackets.
6. `w2 submission.md`: reversed cohom order sentence; `5*Theta_lo^2=52.6` should be 53.1002153; `n/theta(G)=theta(G)` should read `n/theta(G)=theta(Gbar)`.
7. `LEDGER.md` S8: `phi_t` is the n=1 member only of Track-33 `m_n(t)`.

### False-negative note (for honesty of my own screening)

My random small-graph L3 screens at t=4/7 (140 + 373 pairs, |V|<=5, plus several structured pairs) found zero violations; the exact counterexample is the 10-vertex blow-up `C5[Kbar_2]` and its 100-vertex square. The lead's receipt resolved this; I reproduced it in `scripts/11_S8_L3_counterexample_check.py` / `outputs/11_S8_L3_counterexample_check.txt`.

## 7. Poll log summary

See `outputs/pod_s_poll.log` (timestamped). First content detection is recorded in §6 when it occurs.
