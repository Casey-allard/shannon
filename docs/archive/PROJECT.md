# Project: Shannon Capacity of the 7-Cycle ($\Theta(C_7)$) in Lean 4

**Status:** M1–M9 Complete (`M9_W2BCertification`)  
**Project Root:** `/home/callard/shannon`  
**Original Request:** `/home/callard/.gemini/antigravity-cli/brain/e307472d-2908-4ce4-b76f-45881ddb1b31/scratch/.agents/teamwork/ORIGINAL_REQUEST.md`  
**Last Updated:** 2026-11-29T08:15:00Z

---

## 0. Verified Mathematical Frontier (November 2026)

The exact Shannon capacity of the 7-cycle $\Theta(C_7)$ remains an open problem (70 years since Shannon 1956):
$$\frac{3258838151461088}{10^{15}} = 3.258838151461088 \text{ (`W2BLower.lean`, pure kernel, } d=660\text{, } J_{10}^{W2B} + J_{15}^{W2B}\text{)} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.317667207394095\ldots$$

- **Lower-bound hierarchy (`c7_lower_hierarchy_w2b`):** `FrontierLower` (`3.258822357711717`, $d=220$) $<$ `PortfolioLower` (`3.258827798879807`, $d=220$) $<$ `TandonLower` (`3.258835618853760`, $d=620$) $<$ `ParityPeakLower` (`3.258838085571675`, $d=660$, `J₁₀^{++}`) $<$ `W2BLower` (`3.258838151461088`, $d=660$, `J₁₀^{W2B} + J₁₅^{W2B}`), strictly surpassing BPZ v2 (`3.258827985920007`), Tandon (`3.258832620353266`), and external `M_660` (`3.258838060196527`).
- **Exact & finite-power bounds (`AlphaC7Cube`, `AlphaC7Quad`, `Pow6Lower`, `SmallPowers`):** $\alpha(C_7) = 3$, $\alpha(C_7^{\boxtimes 2}) = 10$, $\alpha(C_7^{\boxtimes 3}) = 33$, $108 \le \alpha(C_7^{\boxtimes 4}) \le 114$ (`alpha_c7_pow4_le_114`), $367 \le \alpha(C_7^{\boxtimes 5}) \le 399$ (`alpha_c7_pow5_le_399`; conditional $112 \implies 392$ and $111 \implies 388$ in `FinitePowerUpper.lean`), and $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$ (`alpha_c7_pow6_ge_1109` in `Pow6Lower.lean`).
- **Complement $\overline{C_7}$ (`ComplementLower.lean`):** $\alpha(\overline{C_7}^{\boxtimes 5}) \ge 35$ (`c7_compl_lower_35`), and $2036581869953041 / 10^{15} \le \Theta(\overline{C_7}) \le 1 + \sec(\pi/7)$ at $d = 140$ (`c7_compl_lower_frontier`, strictly beating Bohman–Holzman $17^{1/4}$ via `c7_compl_lower_gt_bh`).
- **Structural & barrier theorems (`StructuralBounds.lean`, `SlicePotentialBarrier.lean`, `MinrankLower.lean`, `AsymptoticSpectrumProbe.lean`):** Exact odd-cycle squares (`oddCycle_pow2_indepNum`), fractional clique covers ($7/2$, $7/3$), $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$, `Gilbert32` Schrijver failure, `Haemers27`/`Schlafli27` Gate G3, Bukh–Cox fractional Haemers, universal-field minrank (`≥ 12` on $C_7^2$, `≥ 35` on $C_7^3$), slice-potential `1/2` barrier, and asymptotic spectrum collapse (`vrana_vt_simplex_collapse`, `c7_pow_schrijverTheta_eq`).
- **Computational results & Barriers B1–B15 (`docs/notes/RESEARCH_BREAKTHROUGHS.md`):** Unformalized C++/SAT results (`n113_solver.cpp` exhaustive $N=113$ refutation giving unformalized $\alpha(C_7^{\boxtimes 4}) \le 112$, $\alpha(C_7^{\boxtimes 5}) \le 392$; CaDiCaL $\operatorname{minrk}_{\mathbb{F}_3}(C_7^{\boxtimes 2}) \ge 13$), Bukh–Cox analytic minrank corollary (`≥ 13` for $k=2$, `≥ 43` for $k=3$), `49` obstruction-gated evaluations across Track B & Wave 2 `W2-D` (`0` breakthroughs), `W2-A` `d=8,9` (`12,111`, `39,636`), `W2-B` `Γ_fine`, `W2-C` `3^d`/`5^d` + `M_mixed` SDP collapse, `consult_geodesic` closures, and Barriers B1–B15.
- **Storage layout:** Active Lean repository in `/home/callard/shannon`; bulk external refs & active scratch in `/mnt/nvme2tb/shannon_*` (`/mnt/plexpool` is root-owned `drwxr-xr-x root:root`, keeping `/` clean).

---

## 1. Architecture

### 1.1 Dual-Track Structure
- **Implementation Track (`M1`–`M4`)**:
  - Core Theory & Upper/Lower Engine (`F1`–`F8`) → `M1` (`LowerFrontier` `TandonLower.lean`), `M2` (`UpperFrontier` `AlphaC7Quad.lean` + `M2_U1`/`M2_U3`), `M3` (`ComplementAndStructural` `ComplementLower.lean` + `StructuralBounds.lean`) → `M4` (`FinalIntegrationAndPush`: `Main.lean` integration + Phase 1 E2E Tiers 1–4 + Phase 2 Tier 5 Adversarial Hardening).
- **E2E Testing Track (`E2E_Track`)**:
  - Runs in parallel, independently deriving opaque-box 4-tier verification suite from `ORIGINAL_REQUEST.md` and `PROJECT.md` public contracts (`TEST_INFRA.md` → `/home/callard/shannon/verify/` → `TEST_READY.md`).

### 1.2 Hardware, Toolchain & Build Guardrails
- **Environment & Memory Guardrails:** Linux x86_64 (AVX2/FMA/BMI2/POPCNT), 7.8 GiB child-RSS guardrail (`MAX_RSS_LIMIT_KB` in `verify/common.py`), no GPU.
- **Lean 4 Pin:** `leanprover/lean4:v4.32.2` + `mathlib4` `rev = "v4.32.2"`.
- **CRITICAL Mathlib Cache Override:** `mathlib4 v4.32.2` defaults to the retired Azure blob endpoint (HTTP 404). ALWAYS fetch precompiled `.olean`s with:
  ```bash
  MATHLIB_CACHE_GET_URL=https://cache.mathlib.org/mathlib4-master lake exe cache get
  ```
  **NEVER compile Mathlib from source** locally.
- **Memory & Concurrency Discipline:** NEVER `import Mathlib` wholesale (use targeted leaf imports only). Use `LEAN_NUM_THREADS=2` (and `LEAN_NUM_THREADS=1` on heavy certificate modules) to stay safely inside the 7.8 GiB child-RSS guardrail.
- **Trusted Computing Base (TCB) Standard:** ALL core theorems, Lovász upper bound, Galois unattainability, small powers, and `Trie7`-based lower-bound certificates MUST verify in the **pure Lean 4 kernel** with axioms strictly $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$ — **ZERO `sorry`, ZERO `admit`, ZERO custom `axiom`, ZERO `native_decide` / `Lean.ofReduceBool`**.

---

## 2. Feature Inventory

Every Survey feature is assigned an owning Milestone (ZERO unassigned):

| # | Feature | Description | Milestone | Source |
|---|---------|-------------|-----------|--------|
| F1 | Toolchain & Build/Solver Environment | Install `elan` + Lean `v4.32.2` + cached Mathlib `v4.32.2` (`MATHLIB_CACHE_GET_URL`), init `/home/callard/shannon/`, `uv` Python venv + solvers, `scripts/verify_axioms.sh` | M1 | survey (env, spec) |
| F2 | Core Shannon Capacity & Fekete Library | `strongProd` (`⊠`), `strongPow`, `strongPowPi` (`Fin d → V`), `strongPowEquivPi`, computable `C7 ≃g SimpleGraph.cycleGraph 7 ≃g circulantGraph {1}`, `shannonCapacity` (`sSup`, `0 < d`), `BddAbove`, Fekete `sSup = lim` (`shannonCapacity_tendsto`), `sliceDoubleCount` | M1 | survey (spec, math) |
| F3 | Lovász Upper-Bound Engine & Exact $\vartheta(C_7)$ | General Kronecker-multiplicative `LovaszCert` (`W ii ≤ 1`), Orthonormal Rep bridge, $\Theta(C_5) = \sqrt{5}$ warm-up, Rank-4 Fourier SoS proof of $\Theta(C_7) \le \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$, zero-$\pi$ cubic rational enclosure `< 3317667207395 / 10^12` | M2 | survey (spec, math) |
| F4 | Galois Unattainability & Haemers Obstruction | Irreducible cubic $t^3 + 7t^2 - 49t + 49 = 0$, proof of $\forall d \ge 1,\; \alpha(C_7^d)^{1/d} < \vartheta(C_7)$; general Haemers minrank bound $\Theta(G) \le \operatorname{rank}_{\mathbb{F}}(M)$ + $\operatorname{minrank}_{\mathbb{F}}(C_7) \ge 4$ | M2 | survey (spec, math) |
| F5 | Generalizations (Upper): $\overline{C_7}$ & Odd Cycles $C_{2k+1}$ | Upper bounds $\Theta(\overline{C_7}) \le 1 + \sec(\pi/7)$ and general odd-cycle $\Theta(C_{2k+1}) \le \vartheta(C_{2k+1})$ | M2 | survey (spec) |
| F6 | Pure-Kernel Radix-7 Trie Verifier & Exact Decimal Bridge | `Trie7 d` inductive trie + soundness proofs for `isIndep`, `disjoint`, neighborhood/`ValidTuple` checks (pure kernel, zero `native_decide`); exact integer power lemma `num^d ≤ den^d * N → num/den ≤ Θ(G)` | M3 | survey (math, spec) |
| F7 | Certified Small Powers ($d=1..5$) & $\overline{C_7}$ Lower Bound | Exact $\alpha(C_7)=3$, $\alpha(C_7^2)=10$; lower bounds $\alpha(C_7^3)\ge 33$, $\alpha(C_7^4)\ge 108$, $\alpha(C_7^5)\ge 343$ (linear), $\alpha(C_7^5)\ge 367$ (Polak–Schrijver, pure-kernel `Trie7`); $\alpha(\overline{C_7}^4)\ge 17$ | M3 | survey (spec, math) |
| F8 | Constructive `ValidTuple.star` & Heterogeneous/Layered Engine | Full constructive proof of `ValidTuple.star` (`b≤a ∧ d≤c`, $\Pi(\tau_1\star\tau_2)=\Pi(\tau_1)\star\Pi(\tau_2)$, link to `shannonCapacity`); constructive `HeteroGadget` (asymmetric/terminal recursion) & `PortSystem` (multi-port / layered interior-pair auxiliary upgrading); Itty ($134{,}753$), Gao ($3.258789$), BPZ v1 ($3.258805$) | M3 | survey (spec, math) |
| F9 | Dual Exact Verifier & Automated Lean Certificate Emitter | Independent Python exact-integer verifier (conflicts, privacy, `p^d ≤ N * q^d`) + automatic `Trie7` / `ValidTuple` / `HeteroLayered` Lean 4 codegen | M4 | survey (spec, math) |
| F10 | Frontier Lower-Bound Computational Campaign (Tracks L1–L4) & `FrontierLower.lean` | C++17/Rust search: Track L1 ($C_7^5$ $a=368$, $b\ge 9$, $d\ge 324$), Track L2 (heterogeneous Pareto DP & layered interior-pair upgrading, $d=500\text{--}2000$), Track L3 ($E_{p/q}$ lattices $d=6,7,8,10$), Track L4 ($C_7^4 \ge 109$); pure-kernel Lean 4 proof of strongest bound (target: beat BPZ `3.258827985920007` and Tandon `3.258832620353`) | M4 | survey (spec, math) |
| F11 | Exact $\alpha(C_7^3) = 33$ Lean Proof & $\alpha(C_7^4) \le 114$ Audit | Symmetry-reduced C++17 refutation of size 34 in $C_7^3$ emitted as pure-kernel Lean 4 proof `alpha_c7_pow3 : ... = 33`; `AlphaC7Quad.lean` certifies $\alpha(C_7^4) \le 114$ & $\alpha(C_7^5) \le 399$, plus `N=114`/`113` audit & conditional $\alpha(C_7^4) \le 112 \implies \alpha(C_7^5) \le 392$ | M2 | survey (spec, math) |
| F12 | Obstruction-Gated Asymptotic Upper-Bound Research | Automated obstruction testbed ($C_5$, Sason Gilbert-32, $\mathrm{srg}(27,10,1,5)$, $C_7$, $\overline{C_7}$) + structured probes (`M2_U3`) of clique 3-tensor slice rank / Strassen functionals / non-PSD Banach Schur norms / Vrana relaxations (formalize any valid breakthrough; else rigorous negative/barrier report) | M2 | survey (spec, math) |
| F13 | Canonical `Main.lean`, Open-Problem `Prop`s & `RESULTS.md` | Public `ShannonC7/Main.lean` exporting canonical `SimpleGraph.cycleGraph 7` sandwich, Fekete limit, exact small powers, unattainability, generalizations, formal open-problem `Prop`s (`OpenQuestion_StrictGap`, `OpenQuestion_ExactValue`), and executive `RESULTS.md` | M4 | survey (spec, math) |
| F14 | Final Milestone: E2E Tiers 1–4 Pass & Tier 5 Adversarial Hardening | Sequential pass of 100% E2E Tiers 1–4 (`TEST_READY.md`) followed by white-box Tier 5 Challenger-initiated adversarial hardening until zero remaining gaps | M4 | pattern (Project) |
| F15 | Opaque-Box E2E Verification Suite (`verify/`) | Requirement-driven 4-tier E2E test infrastructure (`TEST_INFRA.md`, `verify/e2e_audit.lean`, `#print axioms` gate, static hygiene scan, independent Python witness cross-check, negative-test robustness suite, `TEST_READY.md`) | E2E_Track | pattern (Dual Track), survey (math) |

---

## 3. Milestones

| # | Name | Scope | Dependencies | Sub-Orch Conv ID | Status |
|---|------|-------|--------------|------------------|--------|
| M1 | `LowerFrontier` (`TandonLower.lean`) | `LayeredSubstLower`, `TandonDataLower`, `TandonLower`, `d=620` `3.258835618853760 ≤ Θ(C₇)` | M3 | `sub_orch_m1` | **DONE** |
| M2 | `UpperFrontier` (`AlphaC7Quad.lean`) | `α(C₇^⊠4) ≤ 114`, `α(C₇^⊠5) ≤ 399` + honest `M2_U1` SDP & `M2_U3` asymptotic barriers | M1 | `sub_orch_m2` | **DONE** |
| M3 | `ComplementAndStructural` | `ComplementLower` (`2.036581869953041 ≤ Θ(C₇ᶜ)` at `d=140`) + `StructuralBounds` (107 decls) | M1 | `sub_orch_m3` | **DONE** |
| M4 | `FinalIntegrationAndPush` | Zero-warning `lake build`, `Main.lean` + `MainTests.lean`, `verify/` sync, docs, full gates | M1, M2, M3 | `sub_orch_m4` | **DONE** |

---

## 4. Interface Contracts

### 4.1 Core Lean 4 Types & Theorems (`Core` → `M1`, `M2`, `M3`, `M4`, `E2E`)
Namespace: `ShannonC7`

```lean
-- Strong product & strong powers (ShannonC7/Defs.lean)
def strongProd {V W : Type*} (G : SimpleGraph V) (H : SimpleGraph W) : SimpleGraph (V × W)
infixl:70 " ⊠ " => strongProd

def StrongPowV (V : Type*) : ℕ → Type _
def strongPow {V : Type*} (G : SimpleGraph V) : (d : ℕ) → SimpleGraph (StrongPowV V d)

-- Textbook Fin d → V strong power
def strongPowPi {V : Type*} (G : SimpleGraph V) (d : ℕ) : SimpleGraph (Fin d → V) where
  Adj x y := x ≠ y ∧ ∀ i : Fin d, x i = y i ∨ G.Adj (x i) (y i)

def strongPowEquivPi {V : Type*} (G : SimpleGraph V) (d : ℕ) :
    strongPow G d ≃g strongPowPi G d

def shannonSet {V : Type*} [Fintype V] (G : SimpleGraph V) : Set ℝ
def shannonCapacity {V : Type*} [Fintype V] (G : SimpleGraph V) : ℝ := sSup (shannonSet G)

theorem shannonCapacity_congr {V W : Type*} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) :
    shannonCapacity G = shannonCapacity H

theorem le_shannonCapacity_of_indepSet {V : Type*} [Fintype V] (G : SimpleGraph V)
    {d : ℕ} (hd : 0 < d) {s : Finset (StrongPowV V d)}
    (hs : (strongPow G d).IsIndepSet (s : Set (StrongPowV V d))) :
    (s.card : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity G

theorem shannonCapacity_le {V : Type*} [Fintype V] (G : SimpleGraph V) {B : ℝ} (hB : 0 ≤ B)
    (h : ∀ d : ℕ, 0 < d → ((strongPow G d).indepNum : ℝ) ≤ B ^ d) :
    shannonCapacity G ≤ B

-- Fekete limit equivalence (ShannonC7/Fekete.lean)
theorem shannonCapacity_tendsto {V : Type*} [Fintype V] [Nonempty V] (G : SimpleGraph V) :
    Filter.Tendsto
      (fun d : ℕ => ((strongPowPi G d).indepNum : ℝ) ^ (1 / (d : ℝ)))
      Filter.atTop (nhds (shannonCapacity G))

-- Computable C7 & Mathlib bridge (ShannonC7/CycleC7.lean)
def C7 : SimpleGraph (ZMod 7)
instance : DecidableRel C7.Adj
def c7IsoCycleGraph : C7 ≃g SimpleGraph.cycleGraph 7
def c7IsoCirculant : C7 ≃g SimpleGraph.circulantGraph ({1} : Set (ZMod 7))

-- Slice double-counting (ShannonC7/CycleC7.lean)
theorem c7_sliceDoubleCount {W : Type*} [Fintype W] (H : SimpleGraph W) :
    2 * (C7 ⊠ H).indepNum ≤ 7 * H.indepNum
```

### 4.2 Upper-Bound Exports (`Upper` → `M2`, `M4`)
```lean
-- ShannonC7/Lovasz.lean
structure LovaszCert {V : Type*} [Fintype V] (G : SimpleGraph V) (β : ℝ)
theorem shannonCapacity_le_of_cert {V : Type*} [Fintype V] {G : SimpleGraph V} {β : ℝ}
    (cert : LovaszCert G β) : shannonCapacity G ≤ β⁻¹
theorem c5_shannonCapacity_eq_sqrt_five :
    shannonCapacity (SimpleGraph.cycleGraph 5) = Real.sqrt 5

-- ShannonC7/LovaszC7.lean
noncomputable def lovaszThetaC7 : ℝ := (7 * Real.cos (Real.pi / 7)) / (1 + Real.cos (Real.pi / 7))
theorem c7_upper_lovasz : shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7
theorem c7_compl_upper_lovasz :
    shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (Real.cos (Real.pi / 7))⁻¹
theorem oddCycle_upper_lovasz (k : ℕ) (hk : 1 ≤ k) :
    shannonCapacity (SimpleGraph.cycleGraph (2 * k + 1)) ≤
      ((2 * k + 1 : ℝ) * Real.cos (Real.pi / (2 * k + 1))) /
        (1 + Real.cos (Real.pi / (2 * k + 1)))

-- ShannonC7/CubicBounds.lean
theorem lovaszThetaC7_cubic :
    lovaszThetaC7 ^ 3 + 7 * lovaszThetaC7 ^ 2 - 49 * lovaszThetaC7 + 49 = 0
theorem c7_upper_rational :
    shannonCapacity (SimpleGraph.cycleGraph 7) < (3317667207395 : ℝ) / 1000000000000
theorem c7_lovasz_unattainable (d : ℕ) (hd : 0 < d) :
    ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) < lovaszThetaC7

-- ShannonC7/Haemers.lean
theorem shannonCapacity_le_haemers_rank ...
theorem haemers_minrank_c7_ge_four ...
```

### 4.3 Lower-Bound Engine Exports (`Lower Engine` → `M1`, `M3`, `M4`)
```lean
-- ShannonC7/TrieVerifier.lean
inductive Trie7 : ℕ → Type
def Trie7.card : {d : ℕ} → Trie7 d → ℕ
def Trie7.isIndep : {d : ℕ} → Trie7 d → Bool
def Trie7.disjoint : {d : ℕ} → Trie7 d → Trie7 d → Bool
theorem Trie7.to_indepSet_of_isIndep ... -- pure-kernel soundness

-- ShannonC7/Decimal.lean
theorem le_shannonCapacity_of_nat_pow {V : Type*} [Fintype V] {G : SimpleGraph V}
    {d N num den : ℕ} (hd : 0 < d) (hden : 0 < den)
    (hN : N ≤ (strongPow G d).indepNum) (hpow : num ^ d ≤ den ^ d * N) :
    (num : ℝ) / (den : ℝ) ≤ shannonCapacity G

-- ShannonC7/SmallPowers.lean
theorem alpha_c7_pow1 : (strongPowPi (SimpleGraph.cycleGraph 7) 1).indepNum = 3
theorem alpha_c7_pow2 : (strongPowPi (SimpleGraph.cycleGraph 7) 2).indepNum = 10
theorem alpha_c7_pow3_ge : 33 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 3).indepNum
theorem alpha_c7_pow4_ge : 108 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum
theorem alpha_c7_pow5_ge_343 : 343 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum
theorem alpha_c7_pow5_ge_367 : 367 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum
theorem c7_compl_lower_17 : (17 : ℝ) ^ (1 / 4 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ

-- ShannonC7/ValidTuple.lean & ShannonC7/HeteroLayered.lean
structure ValidTuple {V : Type*} [Fintype V] (G : SimpleGraph V)
structure Profile where a : ℕ; b : ℕ; c : ℕ; d : ℕ; hba : b ≤ a; hdc : d ≤ c
def ValidTuple.star ... : ValidTuple (G ⊠ H)
theorem ValidTuple.star_profile ...
theorem ValidTuple.card_le_indepNum ...
-- Plus HeteroGadget & PortSystem constructive product/lifting theorems
```

### 4.4 Frontier & Public `Main.lean` Contract (`M1`–`M4` ↔ `E2E_Track`)
`ShannonC7/Main.lean` MUST export (under namespace `ShannonC7`, using ONLY `SimpleGraph.cycleGraph 7` and `strongPowPi`, zero `sorry`, axioms $\subseteq \{\texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}\}$):
- `c7_shannonCapacity_tendsto`
- `alpha_c7_pow1` (`= 3`), `alpha_c7_pow2` (`= 10`), `alpha_c7_pow3` (`= 33`)
- `c7_upper_lovasz`, `c7_upper_rational` (`< 3317667207395 / 10^12`), `c7_lovasz_unattainable`
- `c7_lower_num : ℕ`, `c7_lower_den : ℕ` (with `c7_lower_den > 0` and `(c7_lower_num : ℝ) / c7_lower_den ≥ 3258805369885 / 10^12` minimum floor, targeting `≥ 3258827985920007 / 10^15` BPZ Lean record and `> 3258832620353 / 10^12` new world record!)
- `c7_lower_frontier : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)`
- `c7_shannonCapacity_sandwich : (c7_lower_num : ℝ) / (c7_lower_den : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) ∧ shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7`
- `c7_compl_sandwich`, `c5_shannonCapacity_eq_sqrt_five`, `oddCycle_upper_lovasz`
- `OpenQuestion_StrictGap : Prop := shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7`
- `OpenQuestion_ExactValue : Prop := ∃ c : ℝ, shannonCapacity (SimpleGraph.cycleGraph 7) = c`

---

## 5. Code Layout & Exclusive Write Ownership

```
/home/callard/shannon/                   -- Active Git repository
├── lean-toolchain                       -- leanprover/lean4:v4.32.2
├── lakefile.toml                        -- globs = ["ShannonC7.+"], mathlib4@v4.32.2
├── lake-manifest.json
├── RESULTS.md                           -- Certified results & barrier summary
├── HANDOFF.md                           -- Current repository handoff summary
├── TEST_INFRA.md                        -- Opaque-box E2E specification
├── TEST_READY.md                        -- E2E suite inventory & commands
├── docs/notes/progress.md                    -- Milestone log & dead ends
├── ShannonC7/
│   ├── Defs.lean, Fekete.lean, CycleC7.lean
│   ├── Lovasz.lean, LovaszC7.lean, CubicBounds.lean, Haemers.lean
│   ├── TrieVerifier.lean, Decimal.lean, SmallPowers.lean
│   ├── ValidTuple.lean, HeteroLayered.lean
│   ├── FrontierLower.lean, PortfolioLower.lean
│   ├── LayeredSubstLower.lean, TandonDataLower.lean, TandonLower.lean
│   ├── J10ppDataLower.lean, ParityPeakDataLower.lean, ParityPeakLower.lean
│   ├── W2BJ10Data.lean, W2BJ15Data.lean, W2BLower.lean
│   ├── Pow6Lower.lean, AlphaC7Cube.lean, FinitePowerUpper.lean, AlphaC7Quad.lean
│   ├── ComplementLower.lean, StructuralBounds.lean
│   ├── SlicePotentialBarrier.lean, MinrankLower.lean, AsymptoticSpectrumProbe.lean
│   ├── Main.lean
│   └── Tests/                           -- Unit/contract/axiom tests (incl. MainTests.lean, W2BLowerTests.lean)
├── scripts/                             -- setup_env.sh, verify_axioms.sh
├── search/
│   ├── lower/                           -- track_l*, compl_*, verify_witness.py, verify_m1_tandon.py, verify_parity_peak.py, gen_w2b_lean.py, M1_SEARCH_NOTES.md, LOWER_RESEARCH_REPORT.md
│   └── upper/                           -- cert_c7_cube.cpp, u1_*, u2_*, u3_*, obstruction_testbed.py, UPPER_RESEARCH_REPORT.md
└── verify/                              -- Opaque-box E2E suite (e2e_audit.lean, cross_check.py, common.py, runner.py, self_test.py, run_e2e.sh, tiers/)
```

> **Strict Write-Ownership Rule:** Concurrent milestones MUST NEVER edit the same file. Coordination metadata stays strictly in Teamwork scratch state (`<appDataDir>/scratch/teamwork/<run_id>/.agents/teamwork/<agent_folder>/`).
