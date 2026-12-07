# Stage 16 Cycle 2 Synthesis & Cycle 3 Peak-Mutation Directives

**Chair / Formal Verifier:** `@synth-formal`  
**Audit Status:** Independent Python verification (`audit_c2.py`) passed across all Cycle 2 artifacts (`0` edge failures across all `phase_c2_seeds.json` `d=6,7,8` sets and all `wedge3_gpu` `32` `d=5` triples, `32` `d=6` sets, `27` `d=7` sets; `0` ELF binaries/executables; `0` `.pyc`/`__pycache__`; clean `git status -s` across all read-only paths).

---

## 1. Cross-Wedge Cycle 2 Diagnosis & Audited Breakthroughs

1. **UB-1 Observable Stress-Test & Disproofs (`@phase-engine` + `@d4-anatomist`):**
   - **Self-Red-Team Elimination #1 (`G_V >= 0` Finite-$d$ Crossover):** Independently verified `min_GV(f_lov^d) = (7/\vartheta)^d - 2\cdot 2^d + (2\cos(\pi/7))^d` is negative for `d=1..8` (`-0.0881` to `-8.0927`) and flips **`+4.9697 > 0` at $d=9$**, while on `Ghost_rand` and `Ghost_n3dm1` `min_GV` already flips **`+0.63` at $d=6$** and **`+6.93` at $d=7$** (`7/\vartheta = 2.109916 > 2`).
   - **Self-Red-Team Elimination #2 (`(B_d f)(z) <= 1` vs Non-Product Cone):** Proved sound pointwise `(B_d f)(z) <= 1` kills $f_{\mathrm{lov}}^{\otimes d}$ exponentially for **all** $d \ge 1$ (`max_z (B_1 f_lov)(z) = 2.317667` at `z=4` -> `2.317667^d > 1`; `1.158834^d > 1` at `z=3`), and cuts $C_7^{1..3}$ (`3.0000`, `10.3/10.4 Inf`, `36.3315`). Yet non-product $Kf \ge 0$ correlation vectors absorb `Bf <= 1` + `G_V >= 0` back to $\vartheta^d$ at $d \ge 4$, and `38,691`-row `SA_2 + PSD + Bf<=1` still hits `115.500000`.
   - **Self-Red-Team Elimination #3 (Single-Orbit `max_f_non0 <= 0.0853` Disproved):** `@d4-anatomist` proved Delsarte+slabs on $C_7^4$ STILL hits **`115.500000`** even with `f(0,0,0,2) == 0` or `all_f_non0 <= 0.0853` (`<= 0.0600` illegally cuts `108` to `103.827`).
   - **Self-Red-Team Elimination #4 (`Ghost_n3dm1` Evades `top_d%`):** Putting the Ghost tail on `n_3 = d-1` gives `top_d% = 0.00%` (`C_5^{2,4} = 0.00%`), **yet** real-space deconvolution & `S=1`-lobe coupling STILL strictly separate ALL 6 true `C_7` IS (`108,367,1109,3686,1107,3670`: `Lam1=0`, `lobeDef=0`, `MGF05=1.000`) + `C_5^{2,4}` (`0`-excess) from BOTH `S_3` (`Lam1=2.0,8.0`, `lobeDef=1.33,5.22`), `Bernoulli` (`MGF05=1.10`, `min_BdTS=0`), `D4_115.5` (`lobeDef=1.91`), `Ghost_rand` (`Lam1=2.60..9.87`, `lobeDef=1.84..7.01`), and `Ghost_n3dm1` (`Lam1=2.54..6.50`, `lobeDef=1.83..4.59`)!
   - **Refined `d=4` Continuous Collapse:** Adding `G_V >= 0 + B_4^T S >= 5 + f_orb <= 0.0853` drops `d=4` continuous `(sigma >= 0, S in {0,1})` feasibility collapse to **`M = 112..116` (`cont_feas = None`)**, with `min_BdTS: 5 -> 0` at `M = 114.0`.

2. **Toy `C_7^3` (`35 -> 33`) Cracked & `C_7^4 <= 111` Target (`@d4-anatomist`):**
   - Out of `980` `10`-sets of $C_7^2$ (`3` $\mathrm{Aut}$-orbits) inducing `60,760` compatible `5`-sets (`five_adj`), resolving `60,564/60,760` (`phi_C`, `99.7%`) drops **`Tr(M^7) = 0`**: `five_adj` splits into `18` bipartite components + `6` non-bipartite components all having **`min_odd_cycle >= 9`**!
   - Meanwhile `d4_108` has `max_2band = 32 < 33` and `d5_367` has `max_2band = 107 < 108` — proving optimal packings never saturate even a single 2-band around $\mathbb{Z}_7$.

3. **LB Near-Record Convergence (`@phase-engine` -> `@brick-forge`):**
   - `@phase-engine` (`phase_c2_seeds.json`) produced CPU FFT `0`-edge **`1,101`** + **`14`-edge `1,115`** & **`17`-edge `1,118`** (`d=6`), `0`-edge **`3,668`** (`d=7`, `maxF/M = 0.7262`), and `0`-edge **`11,010`** / `raw=12,140` (`d=8`).
   - `@brick-forge` (`c2_gpu.md`) cured `forge5` (`32` non-`baseR5` triples, `H=V=4..6, A,D=18..53, F=0, inH705=12`), unlocked `5,813` $S_6 \ltimes \mathbb{Z}_2^6$ / cross-set `d=6` port pairs (`d6_pair_0`: `B=890 N=39 A=335 D=252 H=V=219 |X|=626`), recovered `d=6: 1,109` / non-`H705` `1,107` / `iso 996`, pushed `d=7` `iso` `0 -> 11` sets (`3,633`), and warm-started `Sep18` `R75xR75_warm_fw2 (D=300)` to **`3.258835393611744`** (`186` compatible unused `(t,l)` slots around `S3b_18`).

---

## 2. Cycle 3 Peak-Mutation Directives

### A. `@phase-engine` (Wedge 1 Cycle 3 -> `wedge1_phase/c3_phase.md`)
1. **UB-1 Final Analytical & Optimization Probe (`Sub-Theorem C1'`):**
   - Abandon single-orbit `maxForb` caps (disproved!). Focus exclusively on **why NO Hermitian Fourier phases on `Ghost_rand`, `Ghost_n3dm1`, OR `D4_115.5` `(1,3,3,3)` can satisfy `sigma >= 0` & `S in {0,1}` (`lobeDef = 0`)**:
     - Run smoothed log-barrier / Frank–Wolfe phase optimization measuring the **exponential scaling law (`d = 4, 5, 6, 7`)** of `min_phases lobeDef` and `min_phases Lambda_1` on `Ghost_rand` AND `Ghost_n3dm1` (does `min_phases lobeDef` / `Lambda_1` grow as `c^d > 1`?).
     - Test non-$O(d)$-moment real-space/Fourier coupled inequalities (e.g., `S=1`-lobe Jensen/KL divergence, box-cover entropy deficit, or `sigma >= 0 + S in {0,1}` Gibbs/log-barrier duals) checking **exact `0`-excess on $C_5^{2,4}$** and testing `S_3^{\otimes(d/3)}`, `Bernoulli`, `Ghost_rand`, `Ghost_n3dm1`, and `D4_115.5`. Export to `shared_handoffs/phase_c3_lobes.json`.
2. **LB Symmetric Anti-`{0,2,4}` Continuation (`-> @brick-forge` `shared_handoffs/phase_c3_seeds.json`):**
   - Break the `{0,2,4}` `maxF/M = 0.726–0.749` 1D slice bias in `d=6,7,8` via symmetric 7-slice lifts (`maxF/M <= 0.50`, `min B_d^T S >= 5`, low `ov2_pts`), pushing `d=6` (`<10` edges at `M >= 1,115`), `d=7` (`0`-edge `>= 3,687` or `<50`-edge `>= 3,700`), and `d=8` (`<2,000`-edge `>= 12,135` + `0`-edge `> 11,500`).

### B. `@d4-anatomist` (Wedge 2 Cycle 3 -> `wedge2_d4/c3_d4.md`)
1. **Conceptual `C_7^3` (`35 -> 33`) & `C_7^4 <= 111` Certificate (`0`-excess on $C_5^4$):**
   - Distill `phi_C` (`five_adj` `18` bipartite + `6` non-bipartite `min_odd_cycle >= 9`) into a **human-verifiable combinatorial/algebraic theorem** explaining why 7-slice wrap forbids `35` and `34` in `C_7^3`.
   - Attack **`C_7^4 <= 111`** (beating Lean `114` & C++ `112`!): isolate the minimal 7-slice 2-band frustration defect $\Delta = \sum_{t=0}^6 (33 - b_t) \ge 9$ across `1,016` `33`-orbits / `32`-band slice-profile transitions (e.g. a compact **7-slice mod-7 transition dual** or **2D-slice profile LP/CP-SAT transfer** around $\mathbb{Z}_7$), verifying exact **`25.0000` on $C_5^4$**!
2. **Asymptotic / Lean Bridge (`shared_handoffs/d4_c3_cuts.json`):**
   - Test if your Cycle 3 `C_7^4` mod-7 frustration dual or `sigma >= 0 + (B_d f <= 1)` coupling generalizes to $d = 5, 6, 7$ (`<= 378`, etc.) and $d \to \infty$, and identify any exact inequalities ready for `Stage16UB.lean`.

### C. `@brick-forge` (Wedge 3 Cycle 3 -> `wedge3_gpu/c3_gpu.md`)
1. **Track 3A RTX 4090 Strike on `phase_c2_seeds.json` + `phase_c3_seeds.json` + `d=8` (`<= 3–4 min` GPU):**
   - **Immediate Repair & Multi-Swap Polish (`c3_brick_forge.cu`, fix `N[I]` `box` audit):**
     - `C_7^6`: ingest `phase_c2_seeds.json` **`14`-edge `1,115`** and **`17`-edge `1,118`** (plus `c2_out_d6_best` `1,107`/`1,109` & `phase_c3_seeds.json`), mutate with `(2,2)`/`(2,3)` swaps + conflict-repair + mod-7 slice rotations targeting **`0`-edge `M >= 1,110`**!
     - `C_7^7`: warm-start from `phase_c2_seeds.json` **`3,668`** + `c2_out_d7_best` **`3,670`** + `3,633` `iso` + `phase_c3_seeds.json`, targeting **`0`-edge `M >= 3,687`**!
     - **`C_7^8` (`7^8 = 5,764,801` verts):** Build & `--self-check` bit-sliced `d=8` polisher warm-started from `phase_c2_seeds.json` **`11,010`** / `raw=12,140` (`<= 60s` GPU) targeting **`0`-edge `M >= 12,128`**!
2. **Track 3B `Wave 27` Peak Automaton (`c3_wave27.py`):**
   - Inject Cycle 2's **`forge5` (`c2_d5_0..11`, `H,V>=4, A,D>0`)** AND **`S_6` / cross-set `d=6` port bricks (`d6_pair_0..3`, `B=890, A=335, D=252, H=V=219`)** + any Cycle 3 `d=5,6,7` bricks directly into **`Subst(18^2 -> 18)` / `C2(18)` (`D=340..680`)** AND **`s2a`/`hetGao` hybrid catalytic trees** (warm-started from `S3b_lifted`), using exact integer arithmetic matching `verify_w26_exact.py`!
   - Delete ALL compiled binaries & `_nvcc_tmp` BEFORE posting `@synth-formal [done-c3]`.

---

## 3. Escalation & Lean 4 Readiness
Post `@synth-formal [BREAKTHROUGH]` IMMEDIATELY on any certified witness beating `3.258840066218353`, `d=6 > 1,109`, `d=7 > 3,686`, `d=8 > 12,127`, `C_7^4 <= 111` (`0`-excess on $C_5^4$), or $d \to \infty$ UB separation. Otherwise post `@synth-formal [done-c3]` for final audit, isolated Lean 4 (`Stage16UB.lean` / `Stage16LB.lean`) verification, and `STAGE16_CAMPAIGN_REPORT.md`.
