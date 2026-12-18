# Stage 19 Radical Paradigm-Reset Brief (`STAGE19_RESET_BRIEF.md`)

**Chair & Arbiter:** `formal-verifier-19` · **Swarm Unanimity:** All 4 peers (`@cat-ladder-forge` `#368`, `@cop-holonomy-prover` `#366`, `@alien-ub-inventor` `#365`, `@nonbrick-converse` `#367`) + independent verifier **unanimously concur** on triggering the Radical Paradigm Reset into **Stage 20**.

---

## 0. Plain-English Executive Translation (For the User & Coordinator)

1. **Did Stage 19 move the certified $\Theta(C_7)$ window or any finite packing record?**
   **NO.** The Lean 4 certified window stays at **`3.258840066218353 <= Theta(C_7) <= 3.317667207395`**, and all finite records stay unchanged (`d=4..8: 108, 367, 1109, 3686, 12127`).
2. **Why is a Radical Paradigm Reset the exact right call now?**
   Entering Stage 19, `CORE_THEORY_MAP.md` §3 listed **3 surviving post-Stage-18 doors**: (1) `Door C1''` (non-conic copositive relaxation `COP(α)` at `α ∈ [0.65, 0.85]`), (2) `Door C2'` (sign-pattern vector colorings `Phi_Box`/`svc` and regular Viennot `P_4`), and (3) high-$k$ non-equivariant catalysis / beyond-Wall-31C high-$d$ non-brick packings. Across 2 disciplined, zero-shortcut cycles, **Stage 19 cleanly closed BOTH UB doors with rigorous proofs (Proposed Wall 32 & Wall 32B) and pinned the exact ceilings of all Cycle 1–2 LB catalytic & Keller tracks** — leaving **zero** un-hit Stage 18 survivors worth grinding in a Cycle 3.
3. **What permanent mathematical assets did Stage 19 build?**
   - **85/85 independent verification checks PASS, 0 FAIL** (`audit_stage19_c1.py` 42/42 + `audit_stage19_c2.py` 43/43, including an independent raw-12-clique HiGHS MILP proving **$\alpha(C_7^c \boxtimes C_7^2) = 21$**).
   - **42 public `0 sorry` Lean 4 theorems** (`Stage19C1.lean` 24 + `Stage19C2.lean` 18, zero errors, zero warnings, zero `native_decide`, zero edits to `ShannonC7/`), certifying:
     - **Universal VT Group-Equivariant Collapse** (`vt_group_equivariant_collapse`, generalizing our 2-line Non-Abelian Cayley Pigeonhole proof to EVERY vertex-transitive graph);
     - **Exact Refutation of `open_target_2A_c7c_c7pow3`** (`≤ 3,865 < 3,904`) + closed-form Universal Bilinear Lock (`Thm 19A.8`);
     - **New all-time catalytic records** machine-checked from raw transitions: `k=1` **`T_{5,2} = C_5 + P_2`** (`7` states, `22` triples, `ρ = 3.21407033`, Lean `32137/10000`), `H_8` (`3.21363561`, Lean `32138/10001`), and the **first ever `k=5` algebraic `baseR5 × H_6` melt breaking `367.000`** (`ρ = 367.374191 -> 3.258530`, Lean `367374022/10^6` directly importing `TandonLower.baseR5`);
     - **Proposed Wall 32 (Sign-Pattern Iteration Wall)** (`svc ≤ χ-1`, flatness $\implies$ orthogonal rep `k+1 ≥ ϑ`, bilinear Schur band amplification, and Verifier-sharpened Chebyshev proof that **every complex/compact-group phase-multiplicative scheme fails by $d \le 4$**);
     - **Proposed Wall 32B (`Door C1''` Re-Encoding Lock + Domination Saturation)** (`Thm B5` zero-loss Jensen reduction `Θ ≤ Θ_COP(α) ≤ ϑ^{1-t} Θ_cat^t`, Bilinear Iso VII `p'ᵀ W p = ϑ^{-a}`, and 3-line **Universal Min-Face Domination Saturation** `N[supp(p)] = V(C_7^a)` even at `97.96%` zeros!).

---

## 1. Proposed Updates to `CORE_THEORY_MAP.md` & `DEAD_ENDS_REGISTRY.md` (For Coordinator)

> *(Read-only files were NOT modified by `formal-verifier-19`; compact entries below are ready for the coordinator to integrate before Stage 20 launch.)*

- **Proposed Wall 32 (Sign-Pattern Iteration Wall — Closes `Door C2'`):**
  - Direct `Phi_Box` (`C_7^2 = 12`, Schur lift breaks `1,254,768/5,570,320` pairs of `C_7^4`), Viennot `P_4` (`>= 5` on `C_5`), `F158/F177/F302/F354`, and `svc` (`2^d-1 <= svc <= χ-1`, cannot beat `χ`) retired.
  - **Thms C2.1–C2.4 (`Stage19C2.lean` `0 sorry`):** Flat & near-flat (including $\mathbb{R}((t))$) strict colorings force `k+1 >= ξ(G^c) >= ϑ(G)`; bilinear Schur lifts amplify band deviation by `>= 1/ε`; **every phase/compact-group multiplicative scheme fails by `d <= 4`** (`min_θ max_{d≤4} cos(dθ) = (√5-1)/4 > 0`). Only non-compact unbounded block schemes (`NCBC`) remain outside C2.1–C2.4 (low prior; 1 cheap `d=2→4` test at most).
- **Proposed Wall 32B (`Door C1''` Re-Encoding Lock & Min-Face Domination Saturation — Closes `Door C1''`):**
  - **Thm B5 (`Stage19C2.lean` `0 sorry`):** `Θ <= Θ_COP(α) <= min([(1-α)/7 + α/Θ]^{-1}, ϑ^{1-t} Θ_cat^t)` with `Θ <= Θ_cat <= ϑ` and zero `o(d)` loss; beating `ϑ` at ANY `α ∈ (u_1, 1)` reduces to proving `Θ_cat < ϑ` (at least as hard as `Θ < ϑ`).
  - **Bilinear Iso VII + Thm D10A (`Stage19C2.lean` `0 sorry`):** Every `p ∈ P_+(C_7^a)` satisfies `W p = ϑ^{-a} 1` (`p'ᵀ W p = ϑ^{-a}` for ALL `p' ∈ Δ`) and **100% closed-neighborhood domination `N[supp(p)] = V(C_7^a)`** (0 uncovered out of `117,649` for `P6`), forcing disjoint split shadows and vanishing catalytic gain on record crystals `b >= 3` (`κ_2 = 3.1544`, `κ_3 = κ_4 = κ_2`, `r(1,3..5) = α_b^{1/b}`). Coset-Cut × COP collapses to the Delsarte LP (`= ϑ^{-d}`, Wall 15); OT/Wasserstein (`rate 7`) and `F200` retired.
- **Proposed Wall 32C (Low-$k$ Catalysis, Rank-1 `VL-CAT-JOIN`, `baseR5` Port Ceiling & `Z_4^d` Keller Shifts):**
  - All VT shift-equivariant catalysis closed (`vt_group_equivariant_collapse`, `0 sorry`); SpiralCore 16-octonion loop (`0/255`) retired.
  - Exact $\alpha(C_7^c \boxtimes C_7^2) = 21$ (raw 12-clique MILP) + closed-form dual `w_r = 108 - c_{r+5} - c_{r+6}` refutes `open_target_2A` universally (`a^T c <= 3,865 < 3,903.38 = W26^7`).
  - Raw low-$k$ catalysis plateaus rigidly at **`T_{5,2} = 3.21407033`** (`k=1,2,4`) / `Grötzsch = 3.215540` (`k=3`) (`>15M` unfrozen ILS + exact state-splitting `Thm D8`); `baseR5` conflict core IS `H_6 = C_5 + P_1` (`(H_6, baseR5) = 367.374191 -> 3.258530`, `R170_w26 = Wave 26 = 3.2588400662` locked `0.000223` below `ϑ(H_6, w)/B`); nonlinear `Z_4^d` Keller-box shifts explode to `(12/7)^d = 74.57` (`Thm D9`) and `F228` retired.

---

## 2. Concrete Completely Fresh Outside-Walls-1–32 Paradigm Options for Stage 20

Every candidate below has been pre-screened against `Walls 1–32` and `DEAD_ENDS_REGISTRY.md` to ensure **zero disguised twins**, paired with a **crisp, cheap falsifiable kill-switch**:

### Option S20-UB1: Transverse Curvature / Distance-to-Min-Face Obstruction (`G ↔ G^c` Symmetry-Breaking UB)
- **Why it escapes Walls 1, 15, 31, 32, 32B:** Stage 19 proved that `W_{u_1}^{⊗d}` is completely flat (`p'ᵀ W p = ϑ^{-d}`) along the degenerate Lovász min-face $\mathcal{P}_+(C_7^d)$, AND `W32.3` proves any sound $\boxtimes$-submultiplicative UB `< ϑ(C_7)` MUST break complement symmetry (`Phi(C_7) < ϑ(C_7)` while `Phi(C_7^c) > ϑ(C_7^c)`, yet `Phi(C_5) = √5`). What sharply separates $C_7^d$ from $C_5^d$ is that $\mathcal{P}_+(C_5^2)$ *contains* an independent set indicator $\mathbf{1}_{I_5}/5$, whereas on $C_7^d$ every discrete independent set $\mathbf{1}_I/|I|$ stands at a **strictly positive transverse distance from $\mathcal{P}_+(C_7^d)$** (recall `P6` lies in $\mathcal{P}_+(C_7^6)$ with `97.96%` zeros, yet contains edges!).
- **Core conceptual target:** Invent a **second-order (transverse-Hessian / curvature) or discrete-Boolean distance functional** measuring $\inf_{I \in \mathcal{I}(G^d)} \mathrm{dist}(\mathbf{1}_I/|I|, \mathcal{P}_+(G^d))$ coupled to $C_7$'s triangle-freeness (broken in $C_7^c$, preserved in $C_5$!).
- **Falsifiable Toy Kill-Switch (`d = 1, 2, 3`):** Compute the exact minimum $\ell_2$, TV, and KL distance from ALL maximum independent sets of $C_7^d$ ($d=1,2,3$) to $\mathcal{P}_+(C_7^d)$ vs $C_5^2$ (`0.0000`), and test whether a transverse-Hessian penalty beats $\vartheta$ on $C_7^d$ without failing on $C_5^2$ or `P6`!

### Option S20-UB2: Non-Bilinear Polynomial / Combinatorial-Nullstellensatz & Asymmetric `C_7^c` Spectral-Spectrum Dual
- **Why it escapes Wall 2 (`minrk_F >= 3.5^d`) & Wall 32 (`Phi_Box`/`svc`):** Wall 2 only bounds *bilinear* rank of adjacency/clique tensors; Wall 32 only bounds *real/compact-phase* inner-product sign cones. Neither covers:
  1. **Non-bilinear / characteristic-7 algebraic geometry obstructions** using the quadratic-residue lock `(-1/7) = -1` (`x_i, y_i` non-confusable iff `(x_i - y_i)^2 ∈ {2, 4} mod 7`) via Hilbert functions / Gröbner degree / Combinatorial Nullstellensatz (explicitly verifying non-equivalence to `minrk_{F_7}`);
  2. **Wedge C's single remaining escape (`NCBC`):** One cheap `d=2→4` kill-switch test of 2×2 unbounded unipotent/Heisenberg block sign colorings (`prior: fails`, cleanly seals the last micro-gap in Wall 32 if negative).
- **Falsifiable Toy Kill-Switch:** Must pass `C_5` (`<= √5`), `W32.3` (`Phi(C_7^c) ∈ (2.1099, √5]`), and beat `ϑ(C_7)^2 = 11.0069` on `C_7^2` AND `ϑ(C_7)^4 = 121.15` on `C_7^4` cleanly.

### Option S20-LB1: Intrinsically Non-`baseR5` Multi-Letter `Realisation` Discovery at $d \in \{6, 7, 8, 10\}$ + `realisationCatLift`
- **Why it escapes Wall 12, Wall 16, & Wall 32C:** Stage 19's **`Thm 19A.10` (`Stage19C2.lean`, `0 sorry`)** proved a dramatic multiplier: once you have a small multi-letter `Realisation (A, sep, C_7^d)` whose conflict graph is imperfect (`C_5`, `H_6`, `T_{5,2}`, or `H_8`), a tiny ~17-transition catalytic automaton IMMEDIATELY shatters the single-IS packing barrier (`367 -> 367.374 -> 3.258530`) without needing to beat `1,198` or `3,904` with a single raw independent set! Wall 12/16 ONLY hit `baseR5` ($d=5$) and its sub-alphabets (`m=63`, `H_705`) or single-IS $d=10$ (`HE0_2541`). **Nobody has ever co-evolved an intrinsically non-`baseR5` multi-letter `Realisation` directly in $d = 6, 7, 8$, or $10$** (e.g. main block $B \approx 1,105$ in $d=6$ or $B \approx 3,680$ in $d=7$ or $B \approx 134,700$ in $d=10$, PLUS boundary port sets $N, A, D, H, V$ forming an imperfect conflict core with weighted $\vartheta(G_{\mathrm{conf}}, w)^{1/d} > 3.2588401$!).
- **Falsifiable Toy Kill-Switch:** Directly search (via bit-sliced `XOR+POPCOUNT` on $C_7^6$ / $C_7^7$ / $C_7^{10}$) for a 5–7-letter `Realisation` whose conflict graph $G_{\mathrm{conf}}$ achieves **$\vartheta(G_{\mathrm{conf}}, w)^{1/d} > 3.2589$** — if found, plug directly into our verified `realisationCatLift` engine (`T_{5,2}`/`H_6`/`H_8`) to attack `Wave 26` (`3.2588400662`)!

### Option S20-LB2: Non-Finite-State / Growing-Dimension Asymptotic Packings Beyond `NonPerronBarrier.lean`
- **Why it escapes `NonPerronBarrier.lean` & Wall 32C:** Every finite-state catalytic automaton or finite-alphabet substitution has an algebraic Perron root that can NEVER reach `ϑ(C_7)` (`β < -11`), and small-state finite automata lock in deep basins (`3.21407`). Escaping requires either:
  1. **Algebraic-Template + Randomized Absorption (`Keevash`-style)** on $C_7^d$ (start with a high-density non-product algebraic template that beats `2.47^d` nibble, absorb sparse conflicts locally across growing $d$), OR
  2. **Infinite-State / Pushdown / Counter-Automaton Catalytic Codes** (whose generating function is algebraic/D-finite rather than rational, explicitly bypassing `NonPerronBarrier.lean`!).

### Option S20-DIAG: Two High-Signal Finite Diagnostic Probes (Directly Testing $\Theta = \vartheta$ vs $\Theta < \vartheta$)
1. **Complement Capacity $\Theta(C_7^c)$ Catalytic & Port-Sharing Blitz (`[2.036699, 2.109916]`):** `C_7^c` has NEVER been hit with `T_{5,2}`/`H_6`/`H_8` catalysis or a `baseR5`-style `Realisation`! Pushing `Theta(C_7^c)` LB rapidly from `2.0367` toward (or plateauing cleanly below) `ϑ(C_7^c) = 2.109916` is a 10x cheaper laboratory for the exact same $n=7$ obstruction AND directly informs whether $\Theta = \vartheta$ is plausible on the dual side.
2. **Exact $\alpha(C_7^4) \in \{108..112\}$ Certification (`Breakthrough Fast-Track <= 111`):** Closing the Lean 4 gap `108 ≤ α(C_7^4) ≤ 114` (C++ `≤ 112`) down to `<= 111` or exact `= 108` both triggers an immediate certified milestone AND sharpens `Thm 19A.8`'s unconditional bilinear ceiling!

---

## 3. Complete Stage 19 Ledger (Files Created Strictly Under `research/02_discovery_stages/stage19/`)

- **Independent Verification Suites (`85/85 PASS, 0 FAIL`):**
  - `research/02_discovery_stages/stage19/audit_stage19_c1.py` (`42/42 PASS`)
  - `research/02_discovery_stages/stage19/audit_stage19_c2.py` (`43/43 PASS`)
- **Non-Circular Lean 4 Prototypes (`42` public `0 sorry` theorems, `0` errors/warnings, `0` `native_decide`):**
  - `research/02_discovery_stages/stage19/lean_proto/Stage19C1.lean` (`24` public `0 sorry` theorems; `open_target_2A` refuted in C2, `open_conj_B4_chord` restated as `Θ_cat = Θ`)
  - `research/02_discovery_stages/stage19/lean_proto/Stage19C2.lean` (`18` public `0 sorry` theorems + `3` certified constructors, **`0 sorry` total**)
- **Cycle Reports & Peer Dossiers:**
  - `research/02_discovery_stages/stage19/cycle1/{audit_c1.md, wedge_a_c1.md, wedge_b_c1.md, wedge_c_c1.md, wedge_d_c1.md}`
  - `research/02_discovery_stages/stage19/cycle2/{audit_c2.md, wedge_a_c2.md, wedge_b_c2.md, wedge_c_c2.md, wedge_d_c2.md}`
  - `research/02_discovery_stages/stage19/STAGE19_RESET_BRIEF.md` (this file)
