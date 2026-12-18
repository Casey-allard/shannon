# $\Theta(C_7)$ Clean Handoff for Next Window

This document consolidates the exact Lean 4 ground truth, closed/retired tracks across Walls 1–39 and Charter Phases 1–4A, reusable verified tooling, genuinely open avenues, and non-negotiable operational rules so the next conversation window can start with zero repeated work and zero unstructured linear probing.

---

## Copy-Paste Prompt for the Next Window

```markdown
You are taking over an active first-principles attack on the Shannon capacity of the 7-cycle (`Theta(C_7)`) in `/home/callard/shannon/`.
Read `/home/callard/shannon/HANDOFF_NEXT_WINDOW.md` and `/home/callard/shannon/RESEARCH_CHARTER.md` FIRST before proposing any plan or running any experiment.

### Strict Execution Discipline (Non-Negotiable)
1. **NO linear ad-hoc probing or circular rediscovery.** Before proposing ANY hypothesis, check the Closed/Retired table in `/home/callard/shannon/HANDOFF_NEXT_WINDOW.md` and `/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/audit_c2.md` (and `CORE_THEORY_MAP.md` / `DEAD_ENDS_REGISTRY.md`). State explicitly **which single falsifiable gap** your proposal attacks and **why it escapes all prior closures**.
2. **Respect all read-only & hygiene rules:**
   - NEVER modify `ShannonC7/` (unless promoting a verified world-record witness or proved theorem at 0 sorry), `papers/paper/`, `papers/arxiv_paper_c7_lower/`, `/mnt/nvme2tb/`, `THEORY_LEDGER.md`, or `research/02_discovery_stages/stage10..23/`.
   - Always export `TMPDIR=/home/callard/.gemini/antigravity-cli/brain/<new-conversation-id>/scratch` (or an NVMe dir — NEVER `/tmp`) and `PYTHONDONTWRITEBYTECODE=1`; use `/home/callard/shannon/.venv/bin/python -B`; delete all compiled binaries and scratch `.bin`/`.txt` files after runs.
   - Check `nvidia-smi` before ANY CUDA work (`hopf-train` may occupy the RTX 4090); use the 32-thread Ryzen 9 9950X CPU whenever GPU VRAM is occupied.
   - Do NOT emit `git commit` / `git push` unless explicitly completing a verified milestone requested by the user, and keep Lean 4 (`0 sorry`, `0 native_decide`) strictly for certified record breaks or genuinely non-circular verified lemmas.

### Your Immediate First Step
Propose ONE short, crisp, strictly scoped plan (picking ONE open primal OR open dual direction from `HANDOFF_NEXT_WINDOW.md` Section 5, with explicit numerical gate and stop condition) and ask for alignment or execute cleanly once planned.
```

---

## 1. Certified Lean 4 Ground Truth (`ShannonC7/`)
- **Asymptotic Shannon Capacity Corridor:**
  $$3.258840066218353 \le \Theta(C_7) \le 3.317667207395$$
  - **Lower bound:** [Wave26Lower.lean](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean) (`d = 340` blowup `C_2(R170_w26)` built on 5D core `baseR5` in [TandonDataLower.lean](file:///home/callard/shannon/ShannonC7/TandonDataLower.lean) + [HeteroLayered.lean](file:///home/callard/shannon/ShannonC7/HeteroLayered.lean); external 2026 arXiv bounds by Gao and Buys–Polak–Zuiddam lie strictly below `3.258840066218353`).
  - **Upper bound:** [LovaszC7.lean](file:///home/callard/shannon/ShannonC7/LovaszC7.lean) ($\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$).
- **Certified Finite-Power Records:**
  - `d = 1..9`: `3, 10, 33, 108 (<= 114), 367, 1109, 3686, 12143, 39684`
  - `d = 10`: `>= 134,753`; `d = 18`: `>= 1,643,048,719`; `d = 19`: `>= 5,359,696,580`; `d = 20`: `>= 18,184,849,857`
- **Lean 4 Prototype Outside `ShannonC7/`:**
  - [Stage23C2.lean](file:///home/callard/shannon/research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean) (`242/242` public theorems verified clean in Stage 23 C2, including `thm_THETA_SA3_CLQ_MET_collapse_all_d_ge_4`, `thm_D23C2_one_vtx_schrijver_asymptotic_collapse`, `thm_C23C2_fractional_haemers_odd_cycle/anticycle`, `thm_D23C2_pure_las2_non_submult_arithmetic`).

---

## 2. Canonical Read-Only Knowledge & Reference Paths
- [RESEARCH_CHARTER.md](file:///home/callard/shannon/RESEARCH_CHARTER.md): Lovász Fourier-Idempotence Defect Identity $\Delta_\vartheta(S)$ + Phase 1–4A summary.
- `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md`: Walls 1–38 synthesis & `W32.3` complement-sacrifice lock.
- `/home/callard/shannon/DEAD_ENDS_REGISTRY.md`: Chronological dead ends.
- [audit_c2.md](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/audit_c2.md): Independent Stage 23 Cycle 2 audit (Wall 39 discoveries).
- [TandonDataLower.lean](file:///home/callard/shannon/ShannonC7/TandonDataLower.lean), [LayeredSubstLower.lean](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean), [Wave26Lower.lean](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean).

---

## 3. Permanently Closed / Exhausted Directions (DO NOT REPEAT)

### Asymptotic Upper-Bound Closures
1. **ALL $\otimes$-closed matrix cones inside COP, `QCQ`, `HYP`:** Collapse to $\vartheta(C_7)^d$.
2. **`THETA + SA_3 + ALL 3-pt 2^d-cliques + ALL 3-pt MET`:** Unconditionally closed at exact $\vartheta(C_7)^d$ **for ALL $d \ge 4$** in pure-kernel Lean 4 (`thm_THETA_SA3_CLQ_MET_collapse_all_d_ge_4`).
3. **1-Vertex Schrijver Conditioning & `Las_{1.5}(C_7^d)`:** Analytically $1 + \vartheta'(C_7^d \setminus N[0]) \ge (1 - O((3/7)^d))\vartheta^d$ (`thm_D23C2_one_vtx_schrijver_asymptotic_collapse`); empirically `FREE_q Las_{1.5}(C_7^5) = 401.928` vs $\vartheta^5 = 401.9427$ (`<= 0.004%` gap; `7.59% -> 3.81% -> 1.33% -> <= 0.004%`), and `U_d` (`c_3 = 0`) collapses identically to $\vartheta^d$ at `d=4,5`.
4. **Pure `Las_2(C_7^3)` (`M_2(y) ⪰ 0, y >= 0`):** Pinned in `[34.10, 34.375333]` — non-submultiplicative (`10.0086 * 3.3177 = 33.205 < 34.10`) and cannot certify `alpha(C_7^3) = 33` without explicit `SA_3/SA_4` cuts.
5. **Field-Linear / Rank / Haemers / 3-Tensor `F^\theta` / $\ell_p \to \ell_q$:**
   - Fractional Haemers $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = (2m+1)/2$, $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}^c) = (2m+1)/m$ over **EVERY field $\mathbb{F}$**.
   - `T_ori`, `Q_{F_2}=3`, `minrk`, `NumRad`, `PR_m`, Darboux, Schatten-$p$ quasi-norm, quartic PSD minimax, CVZ 3-tensors over $\mathcal{T}_3^{\mathrm{edge12}}$ ($\supsetneq \mathcal{T}_3^{\mathrm{cherry}}$), Galois-norm single-point absorption (`N(1+2\alpha_7)=-7`), and $\ell_p \to \ell_q$ operator norms (`I_5` break for $p \le q$, `H_2 \otimes H_2` break for $p > q$).
6. **Complement-Sacrifice Necessity (`W32.3`):** ANY $\boxtimes$-submultiplicative UB beating $\vartheta(C_7)$ that satisfies $\Phi(C_5) = \sqrt{5}$ MUST assign $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.

### Lower-Bound & Finite-$d$ Closures
1. **Pure `Subst(k=2,3)` on `baseR5` ($H_6/H_7$) & Subset Alphabets $G_r \subset H_6^k$:** Verified in Phase 3A ([h6_capacity_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p3/h6_capacity_out.json)): $\vartheta_w(H_6) = \vartheta_w(H_7) = 367.817755$ (`r = 3.25931652`); balanced `S2a` peaks at `3.258805370`; newly found optimal `k3_marg_base` beats `S3b` (`3.259179` vs `3.259086`) on `15D` yet peaks below `3.258805`; custom `Subst(3)` directly on Wave 26 `(R40, R75, R55)` stays $\le 3.258831988$; `H_6` itself has **0 FREE additions and `0` 1-conflict additions** on `B` or `N` inside $G_{\mathrm{sep}} \boxtimes C_7^5$; and `R170_{w26}^2, ^3, ^4` over $H_6^k$ hit OPTIMAL `3.258840066218353104`. Do NOT keep searching `H_6`-word combinations of `baseR5` (`Stage 16` + `Phase 3A` already covered `HetGao`/`S3B`/`C21`/`Subst`).
2. **`C_5 ⊠ C_7^{2..5}` with `baseR5` weights & Shift-Equivariant Catalysis:** Stage 21 verified rigid lock at `d=8: 12,143`, `d=9: 39,684`, `d=10: Q_0 = 134,753` across high-port seeds; shift-equivariant catalysis universally fails by pigeonhole.
3. **Single Full-Rank Sliver Lattices + $L_1=1$ Nudge:** Phase 2 ([sliver_lattices_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p2/sliver_lattices_out.json)) capped at `d=6..8: 1074, 3580, 11036` ($\le 105^{1/4} = 3.20109$).
4. **Fixed-$M$ Fourier-$U_d$ Annealing (`d=5, 6`):** Phase 3B ([p3b_fourier_anneal_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p3/p3b_fourier_anneal_out.json)) dissolved `84%` of the 1D+2D spike at `hw=2` yet quenched straight back to `367 / 1,109`.
5. **Chiral Pure-Permutation Quotients `C_7^{6,7,8}/G`:** Phase 3C ([strike4_out.json](file:///home/callard/shannon/research/03_charter_probes/stage24_direct/strike4_out.json)) verified all 13 groups (`Z6, F18, A5, S3_wr_Z2, PGL2_5_S5, F21_odd, AGL1_7, PSL2_7_Fano, AGL3_2, PGL2_7, PSL2_7, AGamL1_8, ASL1_8`); `d=6 PGL2_5` LP `1082.82 < 1109`, `d=8 AGL3_2` LP `10285.65 < 12143`, best `W` `990 / 2439 / 7457`.
6. **Quotiented-`B` Products `A ⊠ (W_{66666}/Z_5)` and `A ⊠ (C_7^5/Z_5)`:** Phase 3C ([p3c_factor_wmis_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p3/p3c_factor_wmis_out.json)) showed `W_L ⊠ W_L` calibration hit `1,107` in `5.6s`, while `Z_5` weight-5 lock kept `d=6` at `1,106`, `d=7` at `3,670`, `d=8` at `12,111`.
7. **Unquotiented `d=6` `C_7 ⊠ W_{55555}`:** Phase 4A ([p4a_unq_w55555_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p4/p4a_unq_w55555_out.json)) verified `W = 1,103` (`2.05B` superfluid steps in `60s`, `< 1,109`).

---

## 4. Reusable Verified Code & Unfinished Staged Probes (Clean Workspace State)
- **Active uncommitted Charter artifacts in `/home/callard/shannon/`:**
  - `/home/callard/shannon/RESEARCH_CHARTER.md`
  - `/home/callard/shannon/HANDOFF_NEXT_WINDOW.md`
  - `/home/callard/shannon/research/03_charter_probes/charter_p1..p4/`
  - `/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/` & `Stage23C2.lean` & `/home/callard/shannon/research/03_charter_probes/stage24_direct/`
- **High-speed C++17+OpenMP Solver (verified, 0 warnings):**
  - [factor_wmis.cpp](file:///home/callard/shannon/research/03_charter_probes/charter_p3/factor_wmis.cpp): Factorized Min-Conflict Superfluid Tabu (`A ⊠ B`, 32 threads, `~9M–34M steps/s`, hits `1,107` on `W_L ⊠ W_L` in `5.6s`).
- **Staged & Syntax-Checked Scripts (NOT yet finished):**
  1. [probe_p4a_z4_cpsat.py](file:///home/callard/shannon/research/03_charter_probes/charter_p4/probe_p4a_z4_cpsat.py): Exact Bron–Kerbosch all-maximal-cliques + `|G|=16` orbit symmetry-breaking CP-SAT probe on `Z4_H150_152_4D` (`566`v, `21,007`e, `26`-IS known, `alpha <= 29` from Stage 23 C2; proving `alpha <= 26` closes `cls 150, 152`). **Ready to run (`~2.5m`).**
  2. [run_p4a_unq_w55555.py](file:///home/callard/shannon/research/03_charter_probes/charter_p4/run_p4a_unq_w55555.py): Already finished `d6_C7xW55555 = 1,103`; `d7_C72xW55555` (`153,125`v) and `d8_WLxW55555` (`390,625`v, `W_L` unquotiented `theta=34.136` x `W_{55555}` unquotiented `3,125`v) did NOT complete before pause.

---

## 5. Genuinely Open Non-Circular Frontiers (Pick ONE Explicitly)

### Open Primal / Finite-$d$ Directions
1. **Finish `d8_WLxW55555` (`390,625`v, unquotiented on BOTH factors):** Unlike `C_7 ⊠ W_{55555}` (where `theta(C_7) = 3.318` still needed huge shearing to beat `1,109`), `W_L ⊠ W_{55555}` starts at `12,111` (`33 * 367`) and needs only **`+0.27%` (`+33` vertices -> `12,144`)** while `theta(W_L) = 34.136 > 33` (`+3.44%` slack) previously drove `W_L ⊠ W_L` to `1,108 > 1,089` (`+1.74%`).
2. **Non-`baseR5` Algebraic Core / Multi-Class Continuous-Phase Crystals Beyond 5D Boxes (`d >= 7..12`):** Notice any realization over `(H_6, sep)` using `baseR5`-like weights is bounded above by `baseR5`'s $\vartheta_w(H_6)^{1/5} = 3.259317$ unless `(B, N, A, D, O, H, V)` shifts away from `[359,322,19,26,0,8,8]` (e.g., trading `-k B` for `+k H, +k V` lifts $\vartheta_w(H_6)^{1/5}$ above `3.260`, which requires a genuinely **new 5D..10D family** not inside `baseR5`'s 5D ports — or working natively at $d \ge 7$ via soft-potential / multi-lattice union / aperiodic unit-cube tilings / `C_7^7/Z_7` full-torus structures without hard $5^d$ waveguide walls).

### Open Upper-Bound & Closure Directions
1. **Finite-$d$ Exact Closure (`Z4_H150_152_4D` & `Las_2 + SA_3/SA_4` on `C_7^3`):**
   - Run [probe_p4a_z4_cpsat.py](file:///home/callard/shannon/research/03_charter_probes/charter_p4/probe_p4a_z4_cpsat.py) to test if exact clique-cut + orbit-symbreak CP-SAT proves `alpha(Z4) <= 26` (`cls 150, 152` closure).
   - Fuse `Stab_{B_3}` Midpoint-Fourier `Las_2(C_7^3)` (`<= 34.375`) with explicit `SA_3`/`SA_4` monotonicity inequalities ($y(T_3) \le y(T_2)$) to drive `C_7^3` below `34.0` (targeting exact `33` certificate; recall `alpha(C_7^4) <= 111` or `112` vs `108` is also open).
2. **Asymptotic Non-Conic UB Above $\Theta(C_7)$ (`< 3.317667`):**
   - MUST satisfy **`W32.3` (`Phi(C_5) = sqrt(5)` and `Phi(C_7^c) in (2.109916, sqrt(5)]`)** on toy $C_5$ / $C_7^c$ BEFORE touching $C_7^d$.
   - Genuine untested avenues: **non-abelian / non-commutative quantum-information / entanglement-assisted channel capacities or Tsirelson-type nonlinear Bell inequalities**, **entropic / hypercontractive Brascamp–Lieb inequalities on `Z_7^d`**, or **non-$\boxtimes$-closed combinatorial-topology invariants (`Z_7`/`D_7` equivariant cohomology on `Hom(C_7, G^c)` / Fadell–Husseini index)**, or genuine **non-Idempotent Fourier leakage floor** combining $\Delta_\vartheta(S) = \frac{1}{7^d|S|}\sum_{U_d} \widehat{f_d}|\widehat{\mathbf{1}_S}|^2$ with $\{0,1\}$ convolution $\mathbf{1}_S \star \mathbf{1}_S$ strictly outside 2-point SDP cones.
