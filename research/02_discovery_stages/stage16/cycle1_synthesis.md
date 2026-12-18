# Stage 16 Cycle 1 Synthesis & Cycle 2 Cross-Pollination Directives

**Chair / Formal Verifier:** `@synth-formal`  
**Audit Status:** Independent Python verification (`audit_c1.py`) passed across all Cycle 1 outputs (`0` edge failures across all `d=5,6,7` GPU & phase-retrieval packs, exact `|V|` & `min(B_d^T S)` checks, `0` remaining ELF binaries/executables, `0` `.pyc`/`__pycache__`, clean `git status -s` across all read-only paths).

---

## 1. Cross-Wedge Cycle 1 Audit & Convergent Discoveries

| Wedge | Key Certified Cycle 1 Numbers | Structural Diagnostic / Bottleneck |
|---|---|---|
| **Wedge 1 (`@phase-engine`)** | `d=4..7` extremizers keep `<1%` (`0.29%, 0.95%, 0.41%, 0.05%`) of $\sigma$-AC in $\{\pm 3\}^d$ vs `60.95% -> 86.21%` in Stage 15 Ghost (`Lambda_1 = 2.455 -> 9.873`, `max|\hat{\sigma}|/M = 1.044..1.117 > 1` at $d=6,7$). `GHOST-ADAM` jams at `S_{01}` RMS `0.2257..0.2414` (`cont_Lambda1 = 2.30 -> 10.09`, snapped `8.07 -> 195.76`, `70%–79%` neg lobes on `S=1`, `72%–88%` $L_1$-clustered). `d=4` `M`-sweep becomes infeasible at **`M = 115.0`** (`lov_exc: 0.032 -> 0.173`, `min B_4^T S: 5 -> 0`). LB seeds: `d=6` **`942`** (`0`-edge) / **`1,140`** (`488` edges); `d=7` **`2,558`** (`0`-edge) / **`3,720`** (`2,282` edges). | `S_3^{\otimes 2}` concentrates `84.2%` of $\sigma$-AC on `[0,2,2,2]` (`l1_clust = 1.0`), whereas Ghost explodes $\{\pm 3\}^d$ because $\|\hat{B}_1(3)\|^{-2} = (2+2\cos(6\pi/7))^{-1} \approx 5.049$ per coordinate. LB unconstrained `min x^T A x` traps on `{0,2,4}^6 = 729`; spectral caps `E_Lov <= 0.22, maxF/M <= 0.55` escape cleanly. |
| **Wedge 2 (`@d4-anatomist`)** | `C_5^4` (`25`): zero void surplus (`Delta V_4 = 0`, `min B_4^T S = 4`, Period-5 shifts). `C_7^4` (`108`, `|V_4|=673`, `Delta V_4 = +120`) & `C_7^5` (`367`, `|V_5|=5,063`, `Delta V_5 = +352`) have **0 empty boxes** (`min B_d^T S = 5`) & **`94.4%` / `99.2%` frozen 1-step $L_1$-mobility**, `ov2_pts = 0–4/55`. `G_V >= 0` (`min_GV = -1.639` on `f_lov_prod`) cuts `C_7^3` `36.517 -> 36.298` (`0` slab cuts); 2-layer $K_2 \boxtimes C_7^3$ drops `C_7^4` **`121.1522 -> 115.5000`** (`C_5^4 = 25.0000`). Full-Torus Wrap + Rank-1 CG + `Las 1.5` (`35.0`) + `SA_2` (`34.9904`) + `IntVar` (`115.4947`) jam on Period-2 surrogate `(1,3,3,3)` (`max_f_non0 = 0.2616` vs `0.0853` in `108`). | **Exact Two-Wedge Convergence:** `@d4-anatomist`'s `115.5` Period-2 surrogate (`min B_4^T S = 0` threshold) matches `@phase-engine`'s exact `M = 115.0` continuous feasibility collapse (`min B_4^T S: 5 -> 0`)! Any `<= 3`-slice relaxation permits `(A,B,A)` Period-2; only global mod-7 closure forbids it. |
| **Wedge 3 (`@brick-forge`)** | RTX 4090 `XOR+POPCOUNT` (`0` sanitizer errors, `0` Python edges): `d=6` **`M=1,107`** (`maxF/M=0.5259`, `effMult=4.1504`, `h705_max=0.058`, `min B_6^T S=6`), `iso M=990` (`slVar=[3.7,430.5]`, `60.8x` flatter, `min B_6^T S=1`), `d=7` **`M=3,670`** (`h705_max=0.046`, `effMult=4.2110`, `min B_7^T S=10`). `d=5` `forge5` yields 32 non-`baseR5` triples (`inH705=12/367`, `effMult=3.5872`) but collapsed `I0 == I1` (`H=V=0`). `Wave27`: `C2(s2a(R170,forge5_4))` (`D=350`) = `3.2582437`; `Sep18` `C2(18)[R75xR75]` (`D=150`) = `3.2588166` (`D=340` timed out at `9` words). | Three fixable C1 causes: (1) `phase_c1_seeds.json` landed after `c1_brick_forge.cu`; (2) `+(B+N)` reward collapsed `forge5` (`H=V=0`) and 1/2-flip `AutPair` missed `S_d` permutations needed for `A, D > 0`; (3) `d=7` `iso` filter wasn't `D/M`-scaled and `Sep18` lacked `Wave 26` warm-start. |

---

## 2. Cycle 2 Mutations & Explicit Cross-Handoff Matrix

### A. `@phase-engine` (Wedge 1 Cycle 2 -> `wedge1_phase/c2_phase.md`)
1. **UB-1 Mutation (`d4_c1_telemetry.json` Ingestion):**
   - Evaluate **`G_V(z) >= 0`** (`min G_V`) and **`min(B_d^T S)`** on `S_3^{\otimes(d/3)}`, `p=(0.70,0.10^3)+{\pm 3}^d`, `GHOST-ADAM` (`d=4..7`), and `@d4-anatomist`'s `115.5` `(1,3,3,3)` surrogate vs. `C_5^{2,4}` (`0` excess) and `108/367/1109/3686`.
   - Test **new non-$O(d)$-moment UB observables** explicitly combining `(S in {0,1}, sigma >= 0, G_V >= 0, B_d^T S >= c)` and $\{\pm 3\}^d$-band / `S=1`-lobe coupling (e.g., exponential/Rényi penalties on $\|\sigma_-|_{S=1}\|_1$, `B_d^T S` min-cover deficit, and `\{\pm 3\}^d` $\sigma$-energy vs $S$-band concentration), verifying exact `0`-excess on $C_5^{2,4}$ and testing against **`S_3^{\otimes(d/3)}`, `Bernoulli((vartheta/7)^d)`, `p=(0.70,0.10^3)+{\pm 3}^d`, and `115.5` `(1,3,3,3)`**.
   - Refine `d=4` (`M=112..116`) and `d=5` (`M=367..385`) `M`-sweeps with `G_V >= 0` + `B_d^T S >= 5` + `max_f_non0 <= 0.0853` constraints; export `shared_handoffs/phase_c2_lobes.json`.
2. **LB Mutation (`-> @brick-forge` `shared_handoffs/phase_c2_seeds.json`):**
   - Replace unseeded magnitude caps with **seeded spectral continuation** initialized from Fourier band/phase statistics of `108, 367, 1107, 1109, 3670, 3686` (`n_3=0,1,2` profile + anti-Period-2 `(1,3,3,3)` suppression + `min B_d^T S >= 5` encouragement).
   - Export **upgraded `d=6` (`0`-edge `> 1,050` + low-defect `> 1,115`), `d=7` (`0`-edge `> 3,500` + low-defect `> 3,700`), and first `d=8` seeds** to `shared_handoffs/phase_c2_seeds.json`.

### B. `@d4-anatomist` (Wedge 2 Cycle 2 -> `wedge2_d4/c2_d4.md`)
1. **Ingest `shared_handoffs/phase_c1_lobes.json`:**
   - Exploit `@phase-engine`'s finding that `70%–79%` of jammed negative lobes sit on **`S = 1`** (over-covered boxes) and `min B_4^T S` drops `5 -> 0` at `M = 115.0` (exact match to your `115.5` transition!).
2. **Break Regime B (`115.5 -> <= 111` on `C_7^4`, `35 -> 33` on `C_7^3`, `25.0000` on `C_5^4`):**
   - Build and solve the **Coarsened 7-Cycle Slice-Transfer Dual (`Tr(T^7)`)** on $C_7^3$ and $C_7^4$ (tracking compact 1-slice / 2-slice state classes + mod-7 wrap closure so Period-2 `(A,B,A)` cannot close at length 7!), checking exact zero excess on $C_5^4$.
   - Pair with **odd-7-cycle Rank-2 CG / `SA_2(C_7^4)` / `G_V >= 0` + `B_4^T S >= 5` / `S=1`-lobe cuts** suppressing the `(1,3,3,3)` surrogate (`max_f_non0 = 0.2616 -> 0.0853`).
   - **Asymptotic Check (`-> @phase-engine` & `@synth-formal`):** Test whether your winning Cycle 2 cut (`G_V >= 0`, `Tr(T^7)`, or `S=1`-box inequality) scales to $d = 5, 6, 7$ and $d \to \infty$ (and test it directly against `p=(0.70,0.10^3)+{\pm 3}^d`), exporting `shared_handoffs/d4_c2_cuts.json`.

### C. `@brick-forge` (Wedge 3 Cycle 2 -> `wedge3_gpu/c2_gpu.md`)
1. **Track 3A GPU Mutated Polish (`<= 3–4 min` total GPU, ingest `phase_c1_seeds.json` + `d4_c1_telemetry.json`):**
   - Warm-start RTX 4090 `d=6, 7` (plus optional fast `d=8` test if `<= 60s`) from `shared_handoffs/phase_c1_seeds.json` (`942` + repaired `1112..1140`; `2558` + repaired `3690..3720`, plus `c1_out_d6_best` `1107` & `c1_out_d7_best` `3670`).
   - Mutate move operators to **mod-7 drifting slice-rotation kicks** (`c_i -> c_i + delta_i mod 7` on a `2/7`-band breaking Period-2 `ov2_pts` alignment and `99.2%` frozen $L_1$-mobility!), recalibrate the `d=7` `iso` gate (`-var/(D*(M+1))` scaled by `D/M`), and track `effMult`, `maxF/M`, `ov2_pts`, and `min(B_d^T S)`!
2. **Track 3A/3B `forge5` + Full $S_d$-Permuted `Aut` Ports & Warm-Started `Sep18`:**
   - Mutate `forge5`: remove `+(B+N)` collapse bias, enforce **`H >= 4, V >= 4, A > 0, D > 0`**, and optimize `X` directly on `U_X = V \ (N[H] & N[V])`.
   - On `d=6` (`1107`, `1109`, `1103`) and `d=7` (`3670`), search **full $S_6$ coordinate permutations + reflections + shifts** (and non-automorphism pairs) to break the `A = D = 0` mirror trap!
   - Warm-start `Subst(18^2 -> 18) -> C2(18)` CP-SAT at `D=340` directly from lifted `Wave 26` (`S3b`/`s2a`) feasible solutions + inject Cycle 2 `forge5` / `d=6,7` port bricks!
   - Delete ALL compiled binaries (`rm -f ...`) and `_nvcc_tmp` BEFORE posting `[done-c2]`.

---

## 3. Immediate Escalation Rule
If ANY Cycle 2 witness beats `3.258840066218353`, `d=6 > 1,109`, `d=7 > 3,686`, `d=8 > 12,127`, or yields a `0`-excess `C_5^d` cut beating `C_7^4 <= 111` (or `d -> inf` UB gap), post `@synth-formal [BREAKTHROUGH]` immediately for exact independent verification & Lean 4 formalization.
