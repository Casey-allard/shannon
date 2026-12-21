# Pod 1d — statistical mechanics / cluster expansions: SUBTEAM REPORT

**Tree:** `c5f2cc0dd3e255de` · **Task:** `task-10` (`pod1-statmech`) · **Pod:** `pod1_transplant`
**Subteam root:** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/statistical_mechanics/`
**Headcount:** **4** (1 lead + exactly 3 workers; workers spawned no further agents)
**Gate schema used:** `2026-12-20-v5` Species-2 (14 keys: `Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`; gate0 alpha/Theta anchors and strict 1e-9 Gate-3 margin). All five candidate `gate_result.json` files report `gate_version: 2026-12-20-v5`.
**Survivors:** none. **Candidates retained as kills:** 5. **Closed-bucket re-proposals:** none.

---

## 1. Team, statuses, deliverables

| Agent | Role | Status | Key artifacts (under subteam root) |
|---|---|---|---|
| `pod1-statmech` | subteam lead; hard-core contraction-regime obstruction | `computer-assisted (exact arithmetic)` (negative obstruction; no candidate) | `agents/pod1-statmech/{submission.json,script.py,output.json,README.md}` |
| `p1d-w1` | primary-source audit VP≠VNP / Euclid tensor spectrum; Vrana transfer | `killed` (claimed dichotomy absent; no transfer) | `agents/p1d-w1/{submission.json,script.py,output.json,README.md,TRANSFER_ANALYSIS.md,evidence/MANIFEST.sha256}` |
| `p1d-w2` | stat-mech/cluster operation inventory + exact C7^d computations | `killed` (no surviving operation) | `agents/p1d-w2/{submission.json,script.py,output.json,README.md,commands.log,run_log.txt}` |
| `p1d-w3` | Vrana Δ(G,≤) candidate construction + shared-gate evaluation | `killed` (5 candidates, all gate `passed:false`) | `agents/p1d-w3/{submission.json,script.py,output.json,README.md}` + `candidate/` + `candidates/{theta_hc_mixture,cluster_trunc3,leeyang_radius,mayer_virial1}/` |

Machine-readable aggregate: `SUBTEAM_REPORT.json` (same directory), which also lists every file path.

---

## 2. Priority verdict: the claimed Nov-2026 VP≠VNP “flat-vs-contracting spectral-point dichotomy”

**Primary text IS verifiable. The claimed dichotomy is NOT in it.** Detail and exact quotations are in
`agents/p1d-w1/TRANSFER_ANALYSIS.md` and `agents/p1d-w1/output.json`.

- **Available primary sources (verified via wick and SHA-256-pinned, 107 files under `agents/p1d-w1/evidence/`):**
  - *VP and VNP are different* (OpenAI, November 23, 2026): **Theorem 1.1 (separation), p. 2, `\label{thm:separation}`** — over every field, border circuits for `f_n` require `exp(Ω((log n)^{5/4}))` gates; **Corollary 1.2, p. 2, `\label{thm:projections}`** (Hamiltonian cycle, permanent outside char 2, determinantal complexity).
  - *Euclidean geometry in the asymptotic spectrum of tensors* (OpenAI, November 24, 2026): **Theorem 1.1 (Euclidean prices), p. 2, `\label{thm:main}`**; **Theorem 1.2 (Existence of spectral flats), p. 3, `\label{thm:flats}`** — “Over every field there is a spectral flat of every positive finite dimension.” Proof is by contradiction assuming a largest flat dimension `k`, then cube exclusion, bounded-degree port graphs (`port-graphs.tex`, `lem:ports`), routing protocol (`thm:protocol`), compression/descent, and a diagonal argument. It is an **existence theorem**, not a flat-vs-contracting dichotomy.
- **Keyword counts (TeX + PDF):** `dichotom` = **0** occurrences in both papers (and 0 in 69 companion family-379 `.tex` files); every phrase variant = 0. In the Euclidean paper `flat` means only *spectral flat* — a copy of `R^d` with compatible spectral prices (`intro.tex:170–172`) — and `contracting` occurs 3 times, all ordinary tensor contraction. Neither paper constructs a function on graphs, a strong-product identity, or an evaluation on `C7`/`Cbar7` (`strong product`, `homomorphism`, `Shannon`, `C_7/C7`, `odd cycle` all 0 hits). The single/two `graph tensor` mentions are individual tensors inside price arguments (CVZ edge-wire price), not a graph→tensor functor.
- **No transfer to Vrana’s Δ(G,≤).** Obligations O1–O7 (functor `G↦T_G` with `T_{G⊔H}=T_G⊕T_H`, `T_{G⊠H}=T_G⊗T_H`, co-homomorphism monotonicity, `T_{K1}=1`, placement-independent graph value, C7/Cbar7 evaluation) are all unsupplied; object/operation/order/scaling mismatches documented. The **W32.3 window remains open**: any point with `φ(C7)<ϑ(C7)` must have `φ(Cbar7) ∈ (2.109916264174742, √5]`.
- **What remains open (not claimed):** intrinsic points of Δ(G,≤) outside tensor pullbacks; repo commentary (OAI-379 card, gen1, Stage 41) seals tensor/pure-wire pullbacks at `≥ H_f(C7)=3.5 > ϑ(C7)`, but that is commentary, not primary text and not re-proved here.

---

## 3. Candidate gate verdicts (all fresh under `2026-12-20-v5`)

All five are statistical-mechanics / cluster-expansion Species-2 candidates from `p1d-w3`; each directory has `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`. Every verifier run exited 2 (`passed:false`); all failed candidates are retained as kill records.

| Candidate id | Path (under subteam root) | Passed | Failed checks |
|---|---|---:|---|
| `P1D-W3-HC-FUGACITY-500` | `agents/p1d-w3/candidate/` | false | `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `P1D-W3-THETA-HC-MIX-S05` | `agents/p1d-w3/candidates/theta_hc_mixture/` | false | `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq` |
| `P1D-W3-CLUSTER-TRUNC3-LAM01` | `agents/p1d-w3/candidates/cluster_trunc3/` | false | `gate1.submultiplicative.C5_sq`, `.C7_sq`, `.C7_x_Cbar7`, `gate3.C7_below_vartheta` |
| `P1D-W3-LEEYANG-RADIUS` | `agents/p1d-w3/candidates/leeyang_radius/` | false | `gate1.submultiplicative.C5_sq`, `.C7_sq`, `.C7_x_Cbar7`, `gate3.C7_below_vartheta` |
| `P1D-W3-MAYER-VIRIAL1-LAM05` | `agents/p1d-w3/candidates/mayer_virial1/` | false | `gate0.known_lower_bound.C5_sq`, `.C7_sq`, `.C7_x_Cbar7`, `gate3.C7_below_vartheta` |

### Primary candidate: hard-core free energy `F_HC(G;λ)=ln I_G(λ)/ln(1+λ)` at λ=500

Values (v5 14 keys): `Kbar_2=2`, `Kbar_3=3`, `Kbar_4=4`, `P3=2.00032012`, `C4=2.11149897`, `P6=3.22283765`, `C9=4.35322956`, `Pet=4.25953039`, `C5=2.25857207`, `C7=3.31269669`, `Cbar7=2.31269678`, `C5_sq=5.38633055`, `C7_sq=11.12954544`, `C7_x_Cbar7=7.57917970`.

It passes **all nine gate0 anchors**, `Kbar` validity, `C5−√5=+0.022504`, the strict Gate-3 margins (`θ7−C7=+0.004971 > 1e-9`, `Cbar7−ϑ(Cbar7)=+0.202781`), complement duality (`C7·Cbar7=7.66126297 ≥ 7`), and even the 7th-vertex curvature-asymmetry test (`Δ(C7)=0.143044<0.145207`, `Δ(Cbar7)=0.209576>0.077186`). It is killed only by Kronecker submultiplicativity: `C5^2` excess `+0.285183` and `C7^2` excess `+0.155586`.

**No fugacity λ>0 can repair it** (60-digit Decimal bisection in `agents/p1d-w3/script.py`): Gate 3 requires `λ > λ_C7 = 453.2680901604`, while `C5^2` submultiplicativity requires `λ ≤ 57.9113864958` and `C7^2` requires `λ ≤ 169.3416848610` (and `C7×Cbar7` requires `λ ≤ 1221.7387236041`). Independently, for every `λ>0`, `I(Cbar7;λ)−I(C5;λ)=2λ+2λ²>0`, so `φ(Cbar7)>φ(C5)`, violating the co-homomorphism `Cbar7 ≤ C5`.

Other kills: the θ–HC geometric mixture `φ_s=θ^{1-s}F_HC^s` has the same submultiplicativity defects by a θ-cancellation lemma; the third-order Mayer/Ursell truncation (`φ(C7)=6.4876`) and Lee–Yang radius `α/r` (`φ(C7)=11.4058`) fail Gate 3 and all three submultiplicativity checks; the first Mayer virial (`λ=0.5`) has negative product values and fails Gate 3.

---

## 4. Lead obstruction: hard-core contraction regime on `C7^d`

Artifact: `agents/pod1-statmech/`. Exact transfer matrix over the 29 independent sets of C7 gives
`Z(C7)=1+7x+14x²+7x³` and
`Z(C7^2)=1+49x+980x²+10388x³+63553x⁴+229908x⁵+486668x⁶+576856x⁷+346381x⁸+81095x⁹+980x¹⁰`
(`Z(1)=1,796,859`, `i_10=980`). An **exact rational Sturm sequence** certifies all 10 roots are real negative and brackets the smallest zero modulus in `(0.0731503, 0.0731504)`. At that Lee–Yang radius the hard-core density is `0.04570`, at `λ_min(ρ_2)=0.28971` it is `0.09325`, at the tree threshold `λ_u(8)=0.49032` it is `0.11213` — all far below the target `ρ_2=0.22463`, which already exceeds `α(C7^2)/49=10/49`.

For `d=1..7` (`N=7^d`, degree `D_d=3^d−1`, target density `ρ_d=(ϑ(C7)/7)^d`):
- rigorous activity lower bound `λ_min(ρ_d)=ρ_d/(1−ρ_d)` exceeds the rigorous Kotecký–Preiss/Mayer radius `1/(e·3^d)` for all `d=1..7`, ratio `7.35, 7.09, 8.74, 11.70, 16.18, 22.72, 32.11` (asymptotic base `3ϑ/7=1.421857`);
- at **d≥3** it also exceeds the exact Bethe/tree uniqueness threshold `λ_u(D_d)=(D_d−1)^{D_d−1}/(D_d−2)^{D_d}` by exact rational comparison (first crossing d=3: `0.119150 > 0.115613`; gap grows to `4.34×` at d=7). This sharpens Stage 11 O1, which used only the conservative Dobrushin bound `1/(3^d−2)` (first crossed at d=2).
- **Closed assumption named:** any future statistical-mechanics attempt must be non-perturbative (ordered/glass phase outside the uniqueness/convergent-polymer regime) and break `E`-vs-`Ebar` symmetry; low-activity Mayer/KP/Dobrushin expansions cannot reach capacity density.

---

## 5. Worker `p1d-w2`: inventory and exact computations

- **Inventory S1–S13** (README §2): Mayer/cluster, polymer gas (KP/Fernández–Procacci), Dobrushin uniqueness, Dobrushin–Shlosman (0 archive hits), Lee–Yang/Fisher zero-free, Heilmann–Lieb, hard-core pressure/free energy, reflection positivity, high-fugacity Pirogov–Sinai, replica/cavity (Bethe/Kikuchi/Guerra/AS2/1RSB), Shearer/fractional clique cover, Ursell/free cumulants, Viennot. All mapped to closed buckets 1/3/7/9/28 and their gate fate; none yields a Vrana asymmetric spectral point.
- **Exact results:** independence polynomials for C7, C7², C7³ (degrees 3, 10, 33; C7³ sum `2,544,256,835,855,451,311,632,423`) all real negative simple (Sturm + 2^-190 isolating intervals + numpy cross-check); `R_min = 0.2630237709, 0.0731503247888, 0.0212083230383`; exact Mayer cumulants `c1=7^d`, `c2=−21^d/2`, `c3=(3·63^d−49^d)/6` and an exact m=4 connected-labelled-graph formula; Eneström–Kakeya zero-free radius `≤7^{−d}→0`, conditional all-d Vieta bound `R_d≤3^{−d}`; Newton/real-rootedness degree test vacuous for all `A≥α_d` at `d=1,2,3`; proved all-d `(ln Z_d(λ))^{1/d}→Θ(C7)` for fixed `λ>0` and `(ln Z_d(λ)/ln λ)^{1/d}→Θ(C7)` for `λ>1`, so the annealed hard-core bound cannot certify `Θ<ϑ`.
- 8/8 internal checks true; deterministic runtime ~4.2 s (`--json-out output.json`).

---

## 6. Killed ideas (aggregate)

1. Claimed VP≠VNP “flat-vs-contracting spectral-point dichotomy” and any transfer to Δ(G,≤) on C7/Cbar7 — absent from primary texts; no graph functor exists there.
2. Low-activity Mayer/Kotecký–Preiss cluster expansion to capacity density — exact gap `λ_min>λ_KP` for all d=1..7.
3. Even the exact Bethe/tree-uniqueness contracting regime — exact gap for d≥3.
4. Lee–Yang zero-free disk / real-rootedness as an all-d upper bound — exact `Z(C7²)` / Sturm, radius shrinks, only Turán lower bounds (Bucket 28).
5. Newton/real-rootedness degree test — vacuous for all `A≥α_d` (d≤3).
6. Annealed hard-core bound `(ln Z_d)^{1/d}` — converges to Θ(C7) itself.
7. Hard-core free-energy functional `F_HC(G;λ)` — fails submultiplicativity C5², C7²; empty λ feasible set; monotonicity fails ∀λ>0.
8. θ–HC geometric mixture — same defects by θ-cancellation.
9. Third-order Mayer/Ursell cluster truncation — fails Gate 3 and submultiplicativity.
10. Lee–Yang radius `α(G)/r(G)` — fails Gate 3 and submultiplicativity.
11. First Mayer virial approximation — negative product values; fails gate0 anchors and Gate 3.
12. All S1–S13 statistical-mechanics operations as routes to a Vrana asymmetric point — mapped to closed buckets; no survivor.

---

## 7. Hygiene / isolation

- Writes confined to the subteam root; no cross-pod reads, no protected paths touched, no git commit/push/switch/restore by any subteam member.
- All compute used `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `python3 -B -W error`; no `__pycache__` or compiled binaries left.
- Worker scripts are deterministic and runnable; captured outputs are stored next to them. Candidate gate results are fresh under `2026-12-20-v5` (Pod 6 may rerun independently).

---

## 8. Provenance note on additional pre-existing directories

At the subteam root there are four additional directories `p1_sm_lead/`, `p1_sm_w1/`, `p1_sm_w2/`, `p1_sm_w3/` with mtimes 17:54–18:15 EST. They are **not** authored by, nor referenced from, any of this team's four agent directories (`agents/pod1-statmech`, `agents/p1d-w1`, `agents/p1d-w2`, `agents/p1d-w3`), and their `submission.json` agent names (`p1_sm_*`) are not members of this task's team. They were preserved untouched (no deletion or modification) and are **not counted** in `headcount=4`, the member roster, or the five candidate verdicts above. The root/collector should resolve their provenance separately.
