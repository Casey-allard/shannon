# Move 152 Track 5 (`repo-archaeologist`) — Exact `2^{-192}` & `10^{50}` Ocean Lower-Bound Move + Exhaustive Multi-Frame Port Census

**Campaign:** Move 152 (`2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe`) · **Preflight Rules:** Opus 5.5 Lemmas `5A`, `5B`, `5C` ([`phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md`](../phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md))  
**Corridor Move (PRONG 5A — DUAL-COMPILER EXACT BIG-INTEGER CERTIFIED):**
$$\mathbf{3.25885888404125} \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
- **Previous Ocean lower bound (Move 101 `OCEAN_HULL`):** `3.258858884021` (`hull=True`, `depth=1250`, excess `+2.071994e-5`).
- **New dual-certified lower bound (Move 152 Track 5):** **`3.25885888404125`** (**`δ = +2.025 × 10^{-11}`**, **`1,282×`** larger than Move 118 / Opus `5A`'s `+1.58 × 10^{-14}` tail-only estimate and **`20.25×`** Move 101's `+1.0 × 10^{-12}` jump), certified **WITHOUT hull convexification (`hull = False`)** at `depth = 1250` by **BOTH** an independent `2^{-192}` big-integer replay from round 0 **AND** Ocean's unmodified upstream `10^{50}` compiler (`verify_compass.py` + `v.validate()` + `compass_weight.weight()`), agreeing to **all 16 float64 digits (`+1.513165879300506e-2`, `diff = 0.00e+00`)**.
- **Pure-splits-only dual-certified milestone (`base_cont` 100% untouched, `hull = False`):** **`3.258858884026`** (**`δ = +5.0 × 10^{-12}`**, **`316×`** Opus `5A`), also agreeing across `2^{-192}` and upstream `10^{50}` to **all 16 digits (`+7.831047684952581e-5`, `diff = 0.00e+00`)**.
- **Honest scope statement:** This is a genuine, strictly certified corridor move in the 11th decimal place (`+2.025 × 10^{-11}`); it does **not** materially close the `0.058808` gap to $\vartheta(C_7)$ (`Θ(C_7) < ϑ(C_7)` vs. `Θ(C_7) = ϑ(C_7)` remains **OPEN**), and Lean 4 formalization stays at `3.258840066218353` (`ShannonC7/Main.lean`, untouched).

---

## 0. Executive Verdict Table & Opus `5A–5C` Compliance

| Prong / Claim | Rigor Label | Status | Exact Verified Headline |
| :--- | :--- | :---: | :--- |
| **`T5.A1` (Pure-Splits Exact Move)** | `computer-assisted (exact)` | **CERTIFIED** | Fixed, realization-independent full-horizon BPTT deterministic private splits (`hull=False`, `0/262` continuation changes, `routes[-1]` fixed, `depth=1250`) certify **`Θ(C_7) > 3.258858884026`** (`δ = +5.0 × 10^{-12}`): exact `2^{-192}` margin `+7.831047684952581e-5` == upstream `10^{50}` excess `+7.831047684952581e-5` (`diff = 0.00e+00`). |
| **`T5.A2` (Splits + Stationary $\mathbb{R}^{81}$ Completions Exact Move)** | `computer-assisted (exact)` | **CERTIFIED** | Adding `614` stationary $\mathbb{R}^{81}$ public completion overrides across `132/262` active plans (passing Ocean's own `verify_compass.validate()`!) with `hull=False`, `depth=1250` certifies **`Θ(C_7) > 3.25885888404125`** (`δ = +2.025 × 10^{-11}`, `1,282×` Opus `5A`): exact `2^{-192}` margin `+1.513165879300506e-2` == upstream `10^{50}` excess `+1.513165879300506e-2` (`diff = 0.00e+00`). |
| **`T5.A3` (Float64 Further-March Preview)** | `numerical` | Diagnostic | C++17 `float64` BPTT remains positive at `3.25885888404631` (`δ = +2.531 × 10^{-11}`, `no-hull = +1.437e-5`, `depth = 1250`) — **explicitly uncertified** pending exact big-integer replay. |
| **`T5.B1` (Universal `D_1` Ceiling & Overlap-Dead Dichotomy)** | `proved` + `computer-assisted (exact)` | **PROVED** | For any MIS $I \subset C_7^{\boxtimes d}$, total `deg_I=1` cross-frame + external bridges $\le |D_1(I)|$. Exact offset theorem classifies every `(1,1)`-port $v \in D_1(A) \cap D_1(B)$ via $\delta_A(v) - \delta_B(v) \in \{-2,-1,0,1,2\}^d$: `$=0$` overlap-dead (trivial $K_2$ on $A \cap B$, zero $\vartheta$ lift), `$\in \{-1,0,1\}^d \setminus \{0\}$` core-triangle, `$\|\cdot\|_\infty = 2$` true `CORE_ACT` (Lemma-A non-triangle). Across `13` distinct `367`-IS orbits + 1-1 swap search, $\max |D_1| = 15$ (`I_tandon = 8`, `X_tandon = 10`). |
| **`T5.B2` (5.87B-Aut 5D Exhaustive `CORE_ACT` Census & `G_712` Champion)** | `computer-assisted (exact)` + `numerical` (full SDP) | **NO-GO for blind `d=10` grind** | Exhaustive scan of all `91` orbit pairs $\times$ `64,538,880` auts (`5.87B` pairs) proves **`G_712 := X_tandon ∪ g·X_tandon ∪ P_{10}`** (`ov=32`, `CORE_ACT=10` in `5` disjoint $C_5$-pairs `[2,2,2,2,2]`, `alpha=367` OPT) is the **unique** 2-frame pair exceeding `G_710`'s `6` (`88/91` pairs $\le 4$; raw `deg1=13..15` pairs collapse to `0..4` once overlap-dead & triangles are removed!). Certified bracket $\vartheta(G_{712}) \in [368.824070, 369.060283]$ (`sq_ub = 136,205.49` > `G_bridge900` `136,119`), yet Ocean's `135,101` (`+412`) still requires $\ge 27.2\%$ gap capture while `G_712` port quotients capture only `+25..+28` (`134,714..134,717`, `< 2%`) and 91M-step uncompressed ILS stays at `134,689`. |
| **`T5.B3` (64.5M-Aut 3-Frame `X_tandon` & 5.42B-Aut 6D Port Census)** | `computer-assisted (exact)` | **PORT-STARVED** | On `G_712`, exhaustive `64,538,880`-aut 3rd-frame scan proves `max_triple_(1,1,1)_CORE_ACT = 1` and distinct (`ov<=100`) `AC + BC <= 5`. In 6D (`5.42B` auts/pair), even with `45..51` (`d6_M1120`) or `292` (`d6_1109`) true `CORE_ACT` `(1,1)`-ports, exact HiGHS MILP proves **`alpha(A ∪ gB ∪ br_{1,1}) = 1,120` (OPT)** (`1,109` for `d6_1109`) — zero single-power lift toward `1,198` (`+78`), and `d6_M1120` stays capped at Move 116's `b_eff / max_adj = 0.172805 < 0.258859`. |
| **`Opus 5C` (Lattice $A_{n-1}^*$ Kill)** | Governance | **DROPPED** | Zero compute spent on lattice $A_{n-1}^*$ (`Step 18 Thms 1A-1..1A-3`, jamming wall $\approx 3.21$). |

---

## 1. Prong 5A — Full-Horizon Exact `2^{-192}` & Upstream `10^{50}` Ocean Lower-Bound Move

### 1.1 Why Move 118 Saw Only `+1.58e-14` vs. Full-Horizon BPTT's `+2.025e-11` (`1,282×` Larger)
Move 118 Track 3 (`TRACK3_OCEAN_TWOPHASE_R5HULL.md`) ran reverse-mode adjoint optimization (BPTT) only over the final $K = 15$ rounds out of $1{,}150$ adaptive rounds (`depth = 1250`), obtaining a heuristic float64 excess gain of `+2.242e-5` (estimated by Opus Lemma `5A` at $\approx +1.58 \times 10^{-14}$ in $t$).

In Move 152 Track 5, we compiled the exact `routes[-1]` Ocean operator DAG (`262` active plans, `5,336` tree nodes, `10,073` private split keys, `20,298` public nodes, `641` total slots across widths $k=1..10$) into a fast reverse-mode adjoint engine ([`scripts/t5_ocean_bptt.py`](../scripts/t5_ocean_bptt.py), validated against finite differences to `< 3e-7` relative error on random & initial states, after catching and fixing a sparse-support `R[xi] == 0` gradient bug!). Backpropagating through **all `1,150` post-round-100 turns simultaneously** with strict monotone gain-threshold backtracking (line search over top-$p\%$ positive-gain split updates so no step ever overshoots the separatrix) revealed two compounding mechanisms:

1. **Full-horizon deterministic private splits alone (`base_cont` 100% untouched, `hull = False`):**
   - At Move 101's rate `3.258858884021`, 6 monotone BPTT iterations drove the `depth = 1250` no-hull margin from `+1.542e-5` to **`+0.127245`** (`8,251×` amplification, crossing zero already at round `1,150` — 100 rounds earlier than Move 101!).
   - Fine-step geometric rate marching pushed the pure-splits, zero-hull, `depth = 1250` schedule past `3.2588588840215` (`+5e-13`), `3.258858884022` (`+1e-12`), `3.258858884023` (`+2e-12`), `3.258858884024` (`+3e-12`), all the way to **`3.258858884026`** (**`δ = +5.0 × 10^{-12}`**).
2. **Stationary full $\mathbb{R}^{81}$ public completions (`cont_overrides`, `hull = False`):**
   - Turning on exact argmax updates over all `4(S_n + 1) + 1` legal public completions `(a, q)` (`-2 <= a < sizes[n-1]`, `q ∈ {0,1,2,3}`, modifying `614` entries across `132/262` active plans while leaving `routes[-1]` and all `"branch"` fields untouched) exploded the `3.258858884026` margin from `+7.83e-5` to **`+839.62`** in 2 iterations, launching the zero-hull `depth = 1250` rate across `3.2588588840378` (`+1.68 × 10^{-11}`) to **`3.25885888404125`** (**`δ = +2.025 × 10^{-11}`**, margin `+1.513e-2`), with uncertified `float64` preview continuing to `3.25885888404631` (`+2.531 × 10^{-11}`).

### 1.2 Exact Dual-Compiler Zero-Shared-Code Certification Table (`computer-assisted (exact)`)

Every milestone below was replayed **from round 0 to round 1250** (zero floating-point trust, strict round-down integer arithmetic throughout) by **two completely independent verifiers sharing zero implementation code**:
1. **Verifier 1 (`2^{-192}` big-int):** [`scripts/t5_ocean_certify_exact.py`](../scripts/t5_ocean_certify_exact.py) — inherits verbatim every SHA-256 digest assertion, box/overlap/escape/profile check, `join()` separation invariant, `terminal_words` separation check, `P[k, j]` verification, and `>> 192` round-down arithmetic of Move 100's `checks/ocean_mass.py`.
2. **Verifier 2 (Upstream `10^{50}` big-int):** [`scripts/t5_ocean_crosscheck_upstream.py`](../scripts/t5_ocean_crosscheck_upstream.py) — authenticates `SHA256SUMS` (`ec6c8afaf586...`) inside the strictly read-only pinned `/home/callard/shannon/scratch/phase.GYOdWJKI/ocean/`, runs Ocean's own **`verify_compass.validate(raw_with_new_continuations)`** on any modified continuation table, and executes Ocean's unmodified upstream **`compass_weight.weight()`** (`SCALE = 10^{50}`, `DEN = 10^{14}`).

| Milestone | Rate $t$ | $\delta = t - t_{\text{M101}}$ | Depth | `hull` | `cont_ov` | `2^{-192}` Margin (exact float) | Upstream `10^{50}` Excess (exact float) | `|diff|` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *Move 101 Baseline* | `3.258858884021` | `0` | `1250` | `True` | `False` | `+2.071994088406361e-05` | `+2.071994088406361e-05` | `0` |
| **`M152_A` (splits only)** | `3.2588588840215` | `+5.00e-13` | `1250` | **`False`** | `False` (`0/262`) | **`+2.142684766184940e-02`** | **`+2.142684766184940e-02`** | **`0.00e+00`** |
| **`M152_T1` (splits only)** | `3.258858884026` | `+5.00e-12` | `1250` | **`False`** | `False` (`0/262`) | **`+7.831047684952581e-05`** | **`+7.831047684952581e-05`** | **`0.00e+00`** |
| **`M152_T2a` (splits+$\mathbb{R}^{81}$)** | `3.2588588840378` | `+1.68e-11` | `1250` | **`False`** | `True` (`v.validate` PASS) | **`+6.281969643859095e-03`** | **`+6.281969643859095e-03`** | **`0.00e+00`** |
| **`M152_T2b` CHAMPION** | **`3.25885888404125`** | **`+2.025e-11`** | **`1250`** | **`False`** | **`True` (`132/262`, `614` entries, `v.validate` PASS)** | **`+1.513165879300506e-02`** | **`+1.513165879300506e-02`** | **`0.00e+00`** |

Exact integer receipts for the Champion (`M152_T2b`, `rate = 3.25885888404125`, `depth = 1250`, full machine-readable record in [`data/t5_ocean_exact_cert.json`](../data/t5_ocean_exact_cert.json)):
- **`2^{-192}` exact integer margin:** `94982961668851164797318150640906210919116843587737616881` (out of $2^{192} = 6277101735386680763835789423207666416102355444464034512896$).
- **Upstream `10^{50}` exact integer excess:** `1513165879300505608535217026945684719227249021318` (out of $10^{50}$, at exact integer numerator `num = 325885888404125`, `DEN = 10^{14}`).

### 1.3 Legality & Soundness Audit (Opus `Lemma 5A` Checklist)
1. **Realization-independence:** Both compressed schedules (`t5_policy_splits_only_4026.json.xz` and `t5_policy_splits_cont_404125.json.xz`) are completely fixed deterministic tables evaluated identically across all realizations.
2. **No hull interpolation required (`hull = False`):** Every private split uses a single actual slot `j ∈ {0, ..., sizes[w]-1}` directly — strictly stronger than Move 101's convex-hull mixture rule (hence `B(q)` hull feasibility is trivially satisfied at a single vertex!).
3. **Public completions legality:** The `614` modified continuation entries across `132/262` active plans satisfy `-2 <= a < sizes[n-1]` and `q ∈ {0,1,2,3}`, preserve every `"branch"` field and `routes[-1]` identically, leave rounds `0..99` at `book["routes"][:100]` and `book["continuations"]`, and **passed Ocean's own unmodified upstream validator `verify_compass.validate()`**.
4. **Pinned SHA-256 verification:** All five pinned upstream inputs verified unchanged (`strongest.json`: `da1de935...`, `schedule.json`: `feb969b9...`, `atoms.json`: `d8a178f2...`, `ocean_terminal.json`: `4495eb86...`, `SHA256SUMS`: `ec6c8afa...`).
5. **Audit B Replay Artifacts on `wick`:** Preserved cleanly in `/home/callard/shannon/scratch/move152_t5/` (`2.6 MB` total, zero binaries, zero running processes):
   - `t5_policy_splits_cont_404125.json.xz` (`1,032.9 KB`, `xz_sha256 = ff5c824fa178a8860c6c7e5966030acc8383d5f01ef9422320c1506a46156a61`, `raw_json_sha256 = 9a0fc13db184e7650086382d37ce88660a65d9bb1d4db3f266791dc324a91cbe`).
   - `t5_policy_splits_only_4026.json.xz` (`1,196.4 KB`, `xz_sha256 = 2c8f1ec7d80462fa00a1aa8ebd1ccbf9b553fa00696dd04a7642390aea14662e`, `raw_json_sha256 = 39de5aa53ab3eeb92509dc6af3e6e4413432197629f1ec88be0922989fbac61d`).

---

## 2. Prong 5B — Exact Multi-Frame Port Census (`5D` & `6D`) & Decision Against Blind `d = 10` Grinding

Per Opus `Lemma 5B` (no blind `d = 10` MIS grind before an exact port census) and `Lemma 5C` (lattice $A_{n-1}^*$ dropped), we curated all **`13`** distinct degree-profile orbits of `367`-ISs in $C_7^{\boxtimes 5}$ across the repository plus Step 18's `G_710` / `G_bridge900` / `G_3frame` and `4` distinct 6D witnesses (`d6_1109` parsed from `ShannonC7/Pow6Lower.lean` + `d6_M1120_start`, `d6_M1120_void`, `d6_M1120_var`), and ran an exact exhaustive automorphism census (full machine-readable record in [`data/t5_multiframe_port_census.json`](../data/t5_multiframe_port_census.json)).

### 2.1 Universal `D_1` Ceiling & Exact Overlap-Dead vs. `CORE_ACT` Algebraic Dichotomy (`proved`)

Let $I \subset V(C_7^{\boxtimes d})$ be any maximal independent set and $D_r(I) := \{v \notin I : |N(v) \cap I| = r\}$.
- **Lemma 5B.1 (Universal `deg1` Port Ceiling — `proved`):** For any second independent set $B$ and external bridge set $W$ disjoint from $I$, every cross-frame vertex $b \in B \setminus I$ with $\deg_I(b)=1$ and every external `(1, *)`-bridge $w \in W$ must lie in $D_1(I)$. Hence $|\{b \in B \setminus I : \deg_I(b) = 1\}| + |\{w \notin I \cup B : \deg_I(w) = 1\}| \le |D_1(I)|$. In particular, for `I_tandon`, $|D_1(I_{\text{tandon}})| = 8$ caps all `(1, *)` ports in any `I_tandon`-containing multi-frame system at `8` (and `baseR5`'s `G_710` already uses all `8`: `6` `(1,1)` + `2` `(1,5)`!).
- **Lemma 5B.2 (Exact Offset Trichotomy for `(1,1)`-Bridges — `proved`):** For any external `(1,1)`-bridge $v \in D_1(A) \cap D_1(B)$ with unique neighbors $u_A(v) = v + \delta_A(v) \in A$ and $u_B(v) = v + \delta_B(v) \in B$ ($\delta_A, \delta_B \in \{-1,0,1\}^d \setminus \{0\}$), the vector $\Delta(v) := u_A(v) - u_B(v) = \delta_A(v) - \delta_B(v) \in \{-2,-1,0,1,2\}^d$ partitions $D_1(A) \cap D_1(B)$ into three disjoint classes:
  1. **Overlap-dead ($\Delta(v) = 0 \iff u_A(v) = u_B(v) \in A \cap B$):** $v$ attaches solely to an isolated overlap vertex $o \in A \cap B$ (forming a pendant $K_2$ if $o$ has no other non-adjacent dead port), contributing **`0`** to $\vartheta(A \cup B \cup \{v\})$ whenever $G[A \cup B]$ has a perfect matching on $A \triangle B$.
  2. **Core-triangle ($\Delta(v) \in \{-1,0,1\}^d \setminus \{0\} \iff u_A(v) \sim u_B(v)$):** $\{v, u_A, u_B\}$ forms a $K_3$ on a core edge, adding no new odd cycle $\ge C_5$.
  3. **True `CORE_ACT` ($\|\Delta(v)\|_\infty = 2 \iff u_A(v) \in A \setminus B,\; u_B(v) \in B \setminus A,\; u_A(v) \not\sim u_B(v)$):** Lemma-A non-triangle port capable of closing an odd cycle $C_5, C_7, \dots$ across the bipartite core $A \triangle B$.

### 2.2 Exhaustive 5.87-Billion-Automorphism 5D Census & Discovery of `G_712_XX_10act` (`computer-assisted (exact)`)

Across all `13` distinct `367`-IS orbits (`deg1` spanning `1` on `W55555_d1_237` up to `15` on `crys_d15_228` and `best_t15_223`; 1-1 swap manifold search across `100` restarts $\times$ `3,000` steps also capped at `max_deg1 = 15`), we scanned **all `91` unordered orbit pairs $\times$ `64,538,880` automorphisms of $\mathrm{Aut}(C_7^{\boxtimes 5}) = \mathbb{Z}_7^5 \rtimes ((\pm 1)^5 \rtimes S_5)$ (`5,873,038,080` pairs total)**:

- **Raw `(1,1)`-port illusion caught by Lemma 5B.2:** Pairs from the highest-`deg1` (`13..15`) orbits (`shaped_v2_13`, `shaped_p14`, `crys_d15_228`, `best_t15_223`) produced `8..13` raw `(1,1)`-bridges, **almost all of which were overlap-dead or core-triangles** (`M_shapedv2_10p`: `9` dead + `1` `CORE_ACT`; `M_shaped14_9p`: `9` dead + `0` `CORE_ACT`; `M_crys15_8p`: `4` dead + `4` triangles + `0` `CORE_ACT`; `M_bestt15_8p`: `2` dead + `6` triangles + `0` `CORE_ACT`).
- **Exact `CORE_ACT` global distribution across all `91` pairs (`5.87B` auts):** `{10: 1, 6: 2, 4: 11, 3: 19, 2: 35, 1: 23}`.
  - **Unique #1 Global Champion — `G_712_XX_10act` (`X_tandon ∪ g·X_tandon ∪ P_{10}`):** Saturates **100% (`10/10`)** of `X_tandon`'s $D_1$ ports as true `CORE_ACT` bridges (`ov = 32`, `|A ∪ B| = 702`, `tri = 0`, `dead = 0`, `pm_def = 0`, `br22 = 15`; on `baseR5`'s `X_tandon`, winning aut `pid=36, smask=9, shift=688`). All `10` ports anchor unique length-`5` odd cycles (`[5]*10`, `c5_counts = [1]*10`), partitioned into **`5` disjoint symmetric port-pairs (`[2, 2, 2, 2, 2]`)** — an exact `5/3 = 1.667×` structural upgrade over `G_710`'s `3` port-pairs (`[2, 2, 2]`, `6` $C_5$-ports)!
  - **Tied #2 (`CORE_ACT = 6`):** `G_710`'s `(X_tandon, I_tandon)` (`6` $C_5$-ports) and `G_void_6act` (`(void_d12_241, g·void_d12_241)`, `ov = 53`, `6` **`C_7`-length** ports `[7]*6`, `69` `(2,2)`-bridges).
  - **All remaining `88/91` orbit pairs:** Capped at `CORE_ACT <= 4` (`C_7` or longer cycles).

### 2.3 Exact SDP, Quotient Product-MIS, & Uncompressed `d = 10` Audit of `G_712_XX_10act` vs. Baselines

| Graph $G$ | $n$ | $m$ | `CORE_ACT` (Odd Girth) | Exact $\alpha(G)$ | Quotient $\vartheta_w$ (`CLARABEL` exact) | Full SDP $\vartheta(G)$ Cert UB ($\lambda_{\max}(J-Y)$) | $\vartheta(G)^2$ UB | Ocean `135,101` Min Gap Capture | Quotient $\alpha_w(H^{\boxtimes 2})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`G_710` (Step 18)** | `710` | `2014` | `6` ($C_5$, 3 pairs) | `367` (OPT) | `368.000` (`K=21`) / `368.080` (`K=43`) | `368.540` ref (`368.639` SCS UB) | `135,822` | `36.4%` | `134,698` (`+9`) / `134,753` (`+64` `H_atom`) |
| **`G_bridge900` (Step 18)** | `900` | `3397` | `6` + `190` br | `367` (OPT) | — | `368.943` ref | `136,119` | `28.8%` | `134,753` |
| **`G_3frame` (Step 18)** | `1037` | `5483` | `3` frames | `367` (OPT) | — | — | — | — | — |
| **`G_712_XX_10act` (NEW)** | **`712`** | **`2020`** | **`10` ($C_5$, 5 pairs)** | **`367` (OPT)** | **`368.667` (`K=33`) / `368.824` (`K=73`)** | **`369.060283`** (via `G_727` mon. UB; `G_712` `369.130`) | **`136,205.49`** | **`27.17%`** | **`134,714` (`+25=5^2`) / `134,717` (`+28` `K=37`)** |
| **`G_void_6act` (NEW)** | `687` | `1552` | `6` ($C_7$) | `367` (OPT) | `367.677` (`K=17`) / `367.761` (`K=27`) | `367.939473` (`367.938` SCS) | `135,379.46` | `59.67%` | `134,698` (`+9` OPT) / `134,705` (`+16` OPT) |

**Exact diagnostic on `G_712` (`10` $C_5$-ports):**
- Because $G_{712} \subset G_{727} := G_{712} \cup W_{(2,2)}$, exact monotonicity + `CLARABEL` 2-hop quotient LB (`368.824070`) + exact spectral dual UB $\lambda_{\max}(J - Y) = 369.060283$ on $G_{727}$ brackets $\vartheta(G_{712}) \in \mathbf{[368.824070, 369.060283]}$ ($\vartheta^{1/5} \le 3.261516$). Thus `G_712` (`712v`) strictly surpasses **both** `G_710` (`135,822`) and `G_bridge900` (`136,119`) in $\vartheta^2$ on just `+2` extra vertices over `G_710`!
- However, `G_712`'s 1-hop quotient achieves exact $\vartheta_w = 367 + 5/3 = 368.666667$ and $\alpha_w(H^{\boxtimes 2}) = 367^2 + 5^2 = 134,714$ (`+25`; `K=37` X-atom+`P_{10}` quotient reaches `134,717`, `+28`, vs. `G_710`'s `134,753`, `+64`, because `G_712`'s `P_{10}` has $\alpha(G[P_{10}]) = 5$ across its `5` edges rather than an `8`-vertex `baseR5` cap), and `91M`-step uncompressed C++17 ILS on $G_{712}^{\boxtimes 2}$ (`506,944v`) and $G_{727}^{\boxtimes 2}$ (`528,529v`) stays trapped at `134,689` (`+0`) because crossing into port-switch configurations requires coordinated global frame flips. Even an idealized `10`-port square (`+100` -> `134,789`) would still sit **`312` short of Ocean's `135,101` (`+412`)**!

### 2.4 Exhaustive 3-Frame `X_tandon` & 5.42-Billion-Automorphism 6D Port Census (`computer-assisted (exact)`)

1. **Exhaustive 3-frame `X_tandon` audit (`64,538,880` automorphisms for 3rd frame $C = g_2 \cdot X_{\text{tandon}}$ on top of `G_712`'s $(A, B)$):**
   - **`max_triple_(1,1,1)_CORE_ACT = 1`** (at most ONE single triple-core-active port across all 64.5M automorphisms!).
   - For any genuinely distinct 3rd frame (`ovA, ovB <= 100`), `AC + BC <= 5` (`AC=1, BC=4`); the only `BC = 10` hit occurs at `ovA = 352` (a trivial 15-vertex twin of `A` with `AC = 0`).
2. **Exhaustive 6D `CORE_ACT` census (`46,080 × 117,649 = 5,421,265,920` auts/pair) + exact `HiGHS` MILP:**
   - Single-witness degree profiles: `d6_1109_lean` (`|S|=1109, deg1=620, deg2=1299`), `d6_M1120_start` (`1120, deg1=238, deg2=1513`), `d6_M1120_void` (`1120, deg1=245, deg2=1524`), `d6_M1120_var` (`1120, deg1=235, deg2=1473`). Note on Move 116's `b_eff / max_adj`: on `ax0` (`max_adj = 353`), `d6_M1120` sits at `61/353 = 0.172805 < 0.258859` (`66.8%` of Ocean); on uniform axes (`ax2`, `max_adj = 322`), `b_eff/max_adj = 0.4783` is a **denominator artifact** from `max_adj << 367` (`M / 367 = 3.0518`, still far below `3.2589`).
   - Exact 2-frame + `(1,1)`-bridge MIS (`HiGHS` OPT):
     - `(d6_1109_lean, g·d6_1109_lean)` (`ov=83`, **`292` `CORE_ACT` ports**, `n=2,427`): **`alpha = 1,109` (Optimal, 15.9s)**.
     - `(d6_M1120_start, g·d6_M1120_start)` (`ov=259`, **`45` `CORE_ACT`**, `89` raw, `n=2,070`): **`alpha = 1,120` (Optimal, 0.77s)**.
     - `(d6_M1120_void, g·d6_M1120_void)` (`ov=150`, **`51` `CORE_ACT`**, `52` raw, `n=2,142`): **`alpha = 1,120` (Optimal, 6.11s)**.
     - `(d6_M1120_var, g·d6_M1120_var)` (`ov=0` disjoint!, **`50` `CORE_ACT`**, `n=2,290`): **`alpha = 1,120` (Optimal, 0.38s)**.
     - `(d6_M1120_start, g·d6_M1120_void)` (`ov=245`, **`43` `CORE_ACT`**, `59` raw, `n=2,054`): **`alpha = 1,120` (Optimal, 0.54s)**.

### 2.5 Decision Verdict on Prong 5B
- **NO-GO on blind `d = 10` MIS grinding** on `G_710`, `G_bridge900`, `G_712_XX_10act`, or 3-frame unions of existing `367`-ISs, and **NO-GO on 2-frame 6D port unions** (`d6_M1120` / `d6_1109`). Even the unique `5.87`-billion-automorphism global champion `G_712` (`10` $C_5$-ports, $\vartheta^2 \le 136,205$) remains port-starved far below Ocean's `135,101` (`+412`) at $d=10$, while all optimal 6D 2-frame + `(1,1)`-bridge unions lock strictly at $\alpha = 1,120$ (`78` below `1,198`).
- **Exact mathematical escape condition:** Beating Ocean via finite-block multi-frame packings requires **either** (i) a `367`-IS or non-`367` dense frame with collective multi-vertex cavities (high $\alpha(G[P])$ rather than isolated $K_2$ port pairs, e.g., $b/a \ge 0.258859$ at $d=6$), **or** (ii) moving beyond 2-frame/3-frame induced subgraphs into recursive prefix-grammar / variable-length partial-code constructions (exactly the Ocean paradigm that just delivered `+2.025 × 10^{-11}` in Prong 5A).

---

## 3. Artifacts & Independent Reproduction Commands

- **Scripts (`scripts/`):**
  - [`scripts/t5_ocean_bptt.py`](../scripts/t5_ocean_bptt.py) — Python Ocean forward/BPTT reference engine & DAG exporter.
  - [`scripts/t5_ocean_certify_exact.py`](../scripts/t5_ocean_certify_exact.py) — Standalone exact `2^{-192}` big-integer certifier from round 0.
  - [`scripts/t5_ocean_crosscheck_upstream.py`](../scripts/t5_ocean_crosscheck_upstream.py) — Independent upstream `10^{50}` cross-checker (`verify_compass.py` + `v.validate()`).
  - [`scripts/t5_multiframe_port_census.py`](../scripts/t5_multiframe_port_census.py), [`scripts/t5_multiframe_theta_and_mis.py`](../scripts/t5_multiframe_theta_and_mis.py), [`scripts/t5_g712_deep_audit.py`](../scripts/t5_g712_deep_audit.py), [`scripts/t5_g712_d10_and_3frame.py`](../scripts/t5_g712_d10_and_3frame.py).
- **Compact Receipts (`data/`):**
  - [`data/t5_ocean_exact_cert.json`](../data/t5_ocean_exact_cert.json) (`13.3 KB`) — All 4 dual-certified exact integer milestones, SHA-256 hashes, and float64 ablation.
  - [`data/t5_multiframe_port_census.json`](../data/t5_multiframe_port_census.json) (`19.3 KB`) — Full 5.87B (5D) + 64.5M (3-frame) + 5.42B (6D) census, `G_712` SDP & quotient audit, and 6D exact `HiGHS` receipts.
- **Independent Replay Commands on `wick` (for Audit B):**
```sh
# 1. Exact 2^{-192} big-integer replay of Champion (3.25885888404125, depth=1250, hull=False)
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scratch/move152_t5/t5_ocean_certify_exact.py \
  --policy /home/callard/shannon/scratch/move152_t5/t5_policy_splits_cont_404125.json.xz \
  --rate 3.25885888404125 --depth 1250 --print-every 250

# 2. Zero-shared-code upstream 10^{50} replay + v.validate() on the exact same Champion policy
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scratch/move152_t5/t5_ocean_crosscheck_upstream.py \
  --policy /home/callard/shannon/scratch/move152_t5/t5_policy_splits_cont_404125.json.xz \
  --rate 3.25885888404125 --depth 1250
```
