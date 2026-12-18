# Stage 35 Charter — Exact Solution of $\Theta(C_7)$: Chiral Magnetic-Flux / Berry-Phase Wilson Loops, Class-A Fixed-Level SOS Seal & Corridor-Moving Nonlinear Geometry

- **Created:** 2026-12-13 | **Base Commit:** `2dbc997` (`Stage 34 Rev 84`, `origin/main`)
- **Workspace:** `/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/`
- **North Star (The ONLY Goal That Counts):** Determine the **exact asymptotic Shannon capacity of the 7-cycle**:
  $$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$
- **Certified Ground-Truth Corridor (Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ Remain Open):**
  - Pure-kernel in-repo Lean 4 (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, strictly read-only): $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$.
  - Independently audited `d = 700` physical lower checkpoint (Stage 26 Cycle 23): $3.2588407547461085 < \Theta(C_7) \le \vartheta(C_7) \approx 3.3176672074$.

---

## 1. User's New First-Principles Physical Hypothesis (Fed Directly Into Stage 35 Phase 0!)

The user explicitly asked us to feed the following geometric/physical intuition into the Stage 35 think tank (`"feed it in baby"`):
> *"Spherical harmonics: 7 is probably the first phase shift, the first magnetic moment — think 1, 2, 3, 4, 5, 6, [7], because 7 wraps the six and creates the full 7 spheres in 3D; you put the bubbles together in least energy, you have a cube in between 6 bubbles, and if those all phase-shifted, it would be the exact magnetic moment I suspect, the exact phase where the tangent shift occurs, where the torus flips you upside down."*

### Exact Mathematical Translation to Audit, Cross-Pollinate & Test
1. **"6 around 1" & $\ell = 3$ Spherical Harmonics:** Six face-neighbors of a 3D cube (`\pm e_1, \pm e_2, \pm e_3`) around a central cell $= 7$ objects; the $\ell = 3$ octupole ($f$-orbital) spherical-harmonic shell has dimension $2\ell + 1 = 7$ (`m \in \{-3,-2,-1,0,+1,+2,+3\}`), matching $\mathbb{Z}_7$'s exact Fourier modes (with $m = \pm 3$ as Lovász's stop-band!).
2. **Chiral Magnetic Moment / Orientation Flip Across the Torus Seam:**
   - **Why 2-point Hermitian flux fails (guard upfront!):** Any 2-point Hermitian / $U(1)$-magnetic matrix bound $M$ collapses to real Lovász $\vartheta(C_7)$ via $\operatorname{Re}(M)$, erasing the imaginary magnetic phase!
   - **Where magnetic flux / chiral orientation DOES genuinely live (`>= 3`-body & primal geometry!):**
     - **Dual side ($\ge 3$-body Berry phase / Wilson loop / non-commutative commutator):** Stage 34 JUST showed that BOTH `FULL Las_2(G_{27}^2) = 42.62 < 49` AND `NPA_2^{tr}(G_{27}) = 6.0 < 9.0` draw their entire sub-Lovász bite from the **antisymmetric pair-orientation / commutator sector** (`{(a_1,a_2),(b_1,b_2)} - {(a_1,b_2),(b_1,a_2)}` and `[P_u, P_v]` — a discrete magnetic flux / Berry phase!), AND Astra6.2's `cycle3_deformation` proved a topological minimax collision-energy barrier (`1/10 -> 1/9`) separating opposite chiral handednesses on the 2-torus! Can a **$\ge 3$-body chiral Berry-phase / gauge-twisted Wilson-loop / magnetic-commutator invariant** pass **`G0`**, **`W32.3`**, and **tensorize** as $n \to \infty$ (avoiding Stage 34's `G_{27}^3 > 343` fixed-level-2 collapse)?
     - **Primal side (Chiral Phase-Shifted Bubble/Cube Packing):** Every top $C_7$ packing breaks reflection symmetry (`I_10` handedness, `I_33` chiral Orbit 103, `d=7` strictly chiral `3,426` / `3,430` with $S \cap (-S) = \emptyset$, Stage 33 chiral $C_4$ on $M_2$ dropping conflict `-17.1%`!). Can a **chiral phase-shifted 6-around-1 / torus-twist construction** (fused with `R34-1` nonlinear-in-subspace $I_L$ or continuous-torus $(\mathbb{R}/3.5\mathbb{Z})^d$ soap-bubble / least-energy tangent shifts!) actually break the true record thresholds (`1,198` at $d=6$, `3,904` at $d=7$, `12,721` at $d=8$, `135,093` at $d=10$, or asymptotic `> 3.2588407547`)?

---

## 2. Stage 35 Standing Standards & Three Candidate Pillars for Phase 0 Rethink

Per Stage 34 Phase 3 (`#620`, `#621`) + User's Hypothesis, Phase 0 (`@adversarial-repair` on `Claude Opus 5.5 High` + `@theory-integrator` on `Gemini 4 Neon XHigh`) will rigorously audit, deduplicate against ALL ~150+ prior stages (`275+` commits), and lock Stage 35's 3-track Option 4 across:
1. **Pillar 35-1 (User's Chiral Magnetic-Flux / Octupole $\ell=3$ / $\ge 3$-Body Berry-Phase Wilson Loop — BOTH Dual & Primal!):** Ruthlessly separate what is ALREADY sealed (2-point Hermitian $\operatorname{Re}(M)$, Stage 25 chiral enstrophy `U1`, Stage 18/21 `Conf` cohomology, `G0`-failing soft laws) from genuinely NEW $\ge 3$-body Berry-phase / Wilson-loop / chiral-twist duals AND least-energy chiral tangent-shift primal packings!
2. **Pillar 35-2 (True Class-A Fixed-Level SOS Seal on $C_7$ & Exact $G_{27}$ Rate Pin `7.089` vs `9` + Rational $W(E_6)$ Upgrade):** Pseudo-calibrate all-$n$ `Las_t` pseudo-moments on $C_7^{\boxtimes n}$ at mass $\vartheta_7^n e^{-o(n)}$ from `G0` / face laws (`G^{tel}` + `Thm 34-T1.1`) — either sealing fixed-level SOS on $C_7$ Class-A forever OR exposing the exact failing block! Simultaneously test whether `Las_2(G_{27}^{\boxtimes n})^{1/n} < 9` (all-$n$ `20`-irrep dual?) or `= 9`, and upgrade Stage 34's `G_{27}^3` witnesses (`w1/w2`) via a rational $W(E_6)$-adapted basis (`[PROVED — EXACT RATIONAL]`)!
3. **Pillar 35-3 (Corridor-Moving Nonlinear Constructions Strictly vs. Record Ratios `> 3.2588407547`):** Combine `R34-1` nonlinear-in-subspace $I_L$, chiral phase-shifted torus-twist / least-energy bubble-cube tangent shifts (fusing Pillar 35-1's primal side!), and genuinely non-`baseR5` high-$d$ constructions (`d = 6, 7, 8, 9, 10` — NEVER chasing finite-power trophies `< 3.2588407547`, NEVER retrying retired pure linear quotients!).

**Constitution (Unchanged):** ZERO shortcuts, ZERO arbitrary time/compute kill-gates, mandatory **`G0` Calibration Rule** + **Dual Certificates** (every upper bound) + **Pairwise-Verified Exact Independent Sets** (every lower bound), `CUDA_VISIBLE_DEVICES=""` ALWAYS, `<= 6T` per worker, `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=/home/callard/shannon/scratch` (keep empty!), read-only protection on `ShannonC7/`, `papers/paper/`, `RESULTS.md`, and `research/stage1..34/`.
