# c7-t-w3 — Phase 2 (task-59): Q(T)/border subrank/algebraic geometry on sparse sound candidates

**Agent:** `c7-t-w3` · **Pod:** `pod_t_tensor` · **Phase:** 2 · **Date:** 2026-12-21
Pinned Python 3.15, `-B -W error`, no installs/git/network/pycache/binaries. Floats are used only for search/display and for outward-rounded IEEE interval arithmetic (Krawczyk); all exact ranks/certificates use rational arithmetic. **No finite-level-only Θ claim is made.**

---

## 0. Bottom line (honest status)

- **Original 36-row Krawczyk claim is WITHDRAWN/INVALID as a D4 proof.** It ran on a square 36×36 subsystem (36 selected rows, 20 fixed of 56 symmetric-ansatz variables). Pod V audit showed the omitted 28 rows are not implied; full residual on omitted rows is nonzero (`0.00023..0.0062`). `outputs/p2_krawczyk.json` now carries `retracted: true` and the retraction reason.
- **Repaired 40-row Krawczyk (claimed, pending independent audit) for O34_allones F357 and F367.** Under the exact mode-swap symmetry of the ansatz, the 64 target equations reduce to **40 distinct equations** (16 fixed triples + 24 transposition pairs); the other 24 rows are exact duplicates of selected rows (paired maps equal and T invariant under the family swap pair; verified symmetries: F357 swap(0,1), F367 swap(0,2), F567 swap(1,2)). `scripts/p2_krawczyk40.py` finds a rank-40 symmetric solution point, fixes 16 rational variables (40 free), and verifies Krawczyk inclusion on all 40 distinct equations with outward-rounded intervals:
  - F357: `KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS`, radius `2.870e-6`, min margin `2.147e-6`;
  - F367: `KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS`, radius `4.662e-6`, min margin `3.367e-6`;
  - F567: `NO_RANK40_SYMMETRIC_POINT` (best rank 39 in searched seeds) → **numeric-only/undecided**, no Q≥4 proof.
  If the 357/367 certificates pass independent audit, they prove existence of a real D4 restriction, hence `Q(T) ≥ 4` over R/C for those two tensors (`outputs/p2_krawczyk40.json`). **F567 O34_allones remains numeric-only** (D4 residual ~1e-16, no complete certificate).
- **Hard sparse candidates (w4 phase-2 files) screened partially before stop:** P3 records 0–9 only. Exact Q≥4 certificates found for P3rec0,1,5,7 (coordinate projections), P3rec2,3,4 (block ansatz A=B); P3rec6,8,9 rank `(7,6,7)` have no coord/block certificate and numeric D4 residual `~1e-16` (numeric-only; P3rec6 residual `9.93e-17`, P3rec8 `1.87e-16`, P3rec9 `7.69e-17`). P3rec10–15 and all 15 hard 77-support candidates (including four rank-`(7,7,5)`, eight rank-6, three rank-7) were **not completed**. No `Q(T)=3` candidate was found.
- **Border-subrank/degeneration search (Laurent 1-PS, arbitrary integer weights beyond phase-1 4-minimizer matchings): partial/preliminary.** The random search log reported `F357: 4_matching_direct` for O34_allones_357 (a weight whose minimizer set is a 4-matching), but the job was stopped before the exact weight vector/D was persisted; this is **UNVERIFIED and must be regenerated** before use. F367/F567 searches did not finish. No 2-parameter non-monomial degeneration certificate completed.
- **Certified spectral-point bounds:** known `F_theta` upper bounds for all screened candidates are `>=4` (no interval/value in `(3.25884,3.31767)`); `F_theta` lower bounds via exact purity + Stage-34 floor 3.5. No new `H<θ` constructed; the missing lemma is unchanged (sound `T` with `Q(T)=3` and `Q~(T)<θ`, or a proof `Q(T)≥4` for all sound C7 tensors).

---

## 1. Definitions and exact objects

- **Sound pattern-fitting tensors** on C7: `S`-fitting (support family of relation masks; Phase-0 addendum / Stage-34 Thm 34-T2.1). 77-support families `S357={3,5,7}`, `S367={3,6,7}`, `S567={5,6,7}` (bits `1={12},2={13},4={23}`) each have 77 triples; P3-star has 63.
- **Subrank:** `Q(T)=max{m : ⟨m⟩ ≤ T}`; asymptotic subrank `Q~(T)=lim_n Q(T^{⊗n})^{1/n}`. `Q(T)≥4` implies `Q~(T)≥4`, and every admissible `H` (M1 monotone, M2 submultiplicative, M3 `H(⟨m⟩)≥m`) satisfies `H(T)≥Q~(T)≥Q(T)`.
- **D4 restriction certificate:** explicit `A,B,C∈Q^{4×7}` with `(A⊗B⊗C)T=D4` verified entrywise over Q, or rigorous interval existence proof (Krawczyk/interval Newton) of a real solution.
- **Degeneration:** `T0` is a Laurent 1-PS degeneration of `T` if for integer weights `α,β,γ`, `T0 = Σ_{t∈argmin supp(T) (α+β+γ)} T_t e_t` is the limit of local diagonal maps `diag(t^{-α})⊗diag(t^{-β})⊗diag(t^{-γ})`; if additionally `T0` is a 4-matching with all coefficients nonzero then `T0∼⟨4⟩`, giving `Q~(T)≥4` for degeneration-monotone points (and all-H seal via `H≥Q~`).

---

## 2. Krawczyk / O34 results

| tensor | ranks | complete certificate status | evidence |
|---|---|---|---|
| O34_allones F357 | `[7,7,6]` | **repaired 40-row Krawczyk PASS (claimed, pending audit)** → claims Q≥4 over R/C | `outputs/p2_krawczyk40.json` |
| O34_allones F367 | `[7,7,7]` | **repaired 40-row Krawczyk PASS (claimed, pending audit)** → claims Q≥4 over R/C | `outputs/p2_krawczyk40.json` |
| O34_allones F567 | `[5,7,7]` | **numeric-only / undecided**; NO_RANK40; original 36-row result INVALID/withdrawn | `outputs/p2_krawczyk40.json`, `outputs/p2_krawczyk.json` |

`outputs/p2_krawczyk40.json` records the full per-family status, radii, free/fixed variable indices, selected 40 distinct rows, margins, and method. The omitted 24 rows of the 64 target are exact duplicates under the swap symmetry of `T` and of the paired maps (`Φ[swap(o)]=Φ[o]`); all 40 distinct equations are certified by interval inclusion. **Independent audit pending** (Pod V lead audit flagged the earlier 36-row version; this repaired 40-row version is the candidate certificate).

---

## 3. Hard sparse candidates — partial screen (P3 records 0–9)

Source: `runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/escape_search_p3.json` (16 rank-drop records) and `escape77_milp.json` (31 supports; 15 without w4 coord/block certificate). Our screen stopped at lead final-call; results persisted in `outputs/p2_hard_screen.log` and `outputs/p2_summary.json`.

| candidate | ranks | exact Q≥4 | method / numeric residual |
|---|---|---|---|
| P3rec0 | `[7,7,7]` | **YES** | coordinate `W=(1,3,4,6)` |
| P3rec1 | `[7,7,7]` | **YES** | coordinate `W=(1,3,5,6)` |
| P3rec2 | `[7,7,7]` | **YES** | block ansatz A=B (maps in screen output log; rerun to persist) |
| P3rec3 | `[7,7,7]` | **YES** | block ansatz A=B |
| P3rec4 | `[7,6,7]` | **YES** | block ansatz A=B |
| P3rec5 | `[7,6,7]` | **YES** | coordinate `W=(1,3,4,6)` |
| P3rec6 | `[7,6,7]` | NO | no coord/block cert; numeric D4 residual `9.93e-17` |
| P3rec7 | `[7,7,6]` | **YES** | coordinate `W=(0,2,4,6)` |
| P3rec8 | `[7,6,7]` | NO | no coord/block cert; numeric D4 residual `1.87e-16` |
| P3rec9 | `[7,6,7]` | NO | no coord/block cert; numeric D4 residual `7.69e-17` |
| P3rec10–15 | — | not completed | open in this run |
| 15 hard 77 supports (four rank `(7,7,5)`, eight rank-6, three rank-7) | — | not completed | open in this run |

All screened candidates have certified `F_theta` upper endpoints `≥4`; none has a spectral point in the window. P3rec6/8/9 are numerical-only (D4 residual tiny, no complete proof; do not treat as Q≥4).

---

## 4. Border-subrank / Laurent 1-PS search (preliminary only)

- `scripts/p2_degen_search.py` samples arbitrary integer weights `(α,β,γ)∈Z^{21}` (permutations, small boxes, random) and computes the argmin initial form `T0` of O34_allones; checks 4-matching direct, coordinate certificate, or numeric D4.
- Partial log: F357 reported `RESULT 4_matching_direct Dlen 4` after ~161 s; F367/F567 did not finish. **The exact weights/D were NOT persisted before cancellation** (script writes JSON only at end). Treat as an unverified lead needing regeneration; do not cite as a certificate. No 2-parameter/non-monomial (non-diagonal local map) degeneration search was completed.
- A regenerated verified 4-matching direct weight would give a monomial `⟨4⟩ ≤_deg T` degeneration for that tensor and seal it for degeneration-monotone spectral points/all admissible H via `H≥Q~`.

---

## 5. Audits, limitations, files

**Honest errata / limitations.**
1. Original `p2_krawczyk.py` (36-row square subsystem) is INVALID as a full D4 certificate and is withdrawn in `outputs/p2_krawczyk.json`; only the repaired 40-row version for F357/F367 is claimed (pending independent audit). F567 O34 remains numeric-only.
2. Hard-candidate screen and degeneration search are **partial** (stopped at lead final-call): P3rec10–15, all hard 77-support candidates, and F367/F567 Laurent search are open. Exact block-ansatz maps for P3rec2/3/4 were computed in the running job but not persisted in JSON; rerun `scripts/p2_hard_screen.py` to regenerate.
3. No `Q(T)=3` sound tensor was found; no `Q~(T)<θ` and no `H<θ` was constructed. No finite-only Θ claim.
4. Krawczyk intervals are rigorous only under IEEE binary64 outward rounding (`math.nextafter`) and the stated symmetry-duplicate argument; independent audit is required. B is an arbitrary fixed float matrix; Krawczyk inclusion is checked strictly.
5. Known O34 phase-1 certified `F_theta` intervals: F357 `[4.4173,6.6494]`, F367 `[3.9525,7.0]`, F567 `[3.9665,6.2573]` (uniform theta; exact purity lower + flattening upper); all upper endpoints ≥4.

**Files.**
- `scripts/w3p2_lib.py`, `scripts/p1_block_ansatz.py`, `scripts/p1_candidates.py` — copied/adapted exact phase-1 library (exact ranks, rational logs, D4 numeric/exact verification, 77 masks).
- `scripts/p2_o34_probe.py` → `outputs/p2_o34_probe.json/.log` — symmetry check and symmetric numeric D4 solutions for O34 (residual ~1e-16); rational rounding failed.
- `scripts/p2_krawczyk.py` → `outputs/p2_krawczyk.json/.log` — **original 36-row version; withdrawn/invalid** (retraction recorded in JSON).
- `scripts/p2_krawczyk40.py` → `outputs/p2_krawczyk40.json/.log` — repaired full 40-distinct-equation Krawczyk; F357/F367 PASS (claimed/pending audit), F567 NO_RANK40.
- `scripts/p2_degen_search.py` → `outputs/p2_degen_search.log` — partial Laurent 1-PS search (F357 preliminary `4_matching_direct`, weights not persisted; F367/F567 unfinished; no JSON written before stop).
- `scripts/p2_hard_screen.py` — hard candidate screen driver (partial log `outputs/p2_hard_screen.log`; full JSON would be written on completion).
- `outputs/p2_summary.json` — consolidated machine-readable status of all Phase-2 w3 results.
- Prior read-only inputs: phase-1 w2 `phase1_invariants.json` (O34/O20 lists), phase-2 w4 `escape_search_p3.json`, `escape77_milp.json`, Pod V audit messages, lead `jacobian_d4.py`.

**Precise missing lemma (unchanged):** exhibit a sound C7-fitting `T` with `Q(T)=3` (necessary: `3 ≤ Q(T) < θ < 4`) and certified `Q~(T) < θ=3.3176672073940954` (weaker `<3.5`), equivalently an explicit spectral point/`H` with `H(T)<θ`; or prove `Q(T)≥4` for all sound C7-fitting tensors (or `Q~(T)≥7/2`).
