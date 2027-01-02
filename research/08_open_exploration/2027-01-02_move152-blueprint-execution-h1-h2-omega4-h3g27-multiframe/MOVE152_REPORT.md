# Move 152 — Reconciled Master Report (`CORRIDOR_MOVED` + Audited Verdict Across All 5 Tracks)

_2027-01-02 · Campaign: [`2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe`](README.md) · Base: `HEAD fc62357ab` (post-Move 151)_
_Reconciles all five Phase 1 tracks (`TRACK1`–`TRACK5`) with **100% of Audit A** ([`AUDIT_A_PROOFS_OPUS55.md`](phase3_audit/AUDIT_A_PROOFS_OPUS55.md), Opus 5.5) and **100% of Audit B** ([`AUDIT_B_REPLAY_NEON.md`](phase3_audit/AUDIT_B_REPLAY_NEON.md), Gemini 4 Neon zero-shared-code independent replays)._

---

## Executive Ruling: `CORRIDOR_MOVED = True`

$$\mathbf{3.25885888404125} \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$

- **New certified asymptotic lower bound (`computer-assisted (exact)`):** **`Θ(C_7) > 3.25885888404125`** (**`δ = +2.025 × 10^{-11}`** above Move 101's `3.258858884021`), certified at `depth = 1250` with **`hull = False`** (legally simpler / more conservative — no convex-hull mixture rule needed — though numerically weaker than `hull = True` on a fixed schedule) and `614` stationary $\mathbb{R}^{81}$ public-completion overrides across `132/262` active plans passing Ocean's unmodified upstream validator `verify_compass.validate()`.
- **Pure-splits backup milestone (`computer-assisted (exact)`):** **`Θ(C_7) > 3.258858884026`** (**`δ = +5.0 × 10^{-12}`**, `hull = False`, `0/262` continuation changes).
- **Dual-audit independent exact big-integer verification (Audit A legality proofs `L5.α`, `L5.β` + Audit B zero-shared-code 4-way exact big-integer replay on `wick`):**
  - **Champion (`data/t5_policy_splits_cont_404125.json.xz`, `xz_sha256 = ff5c824fa178a8860c6c7e5966030acc8383d5f01ef9422320c1506a46156a61`, `raw_sha256 = 9a0fc13db184e7650086382d37ce88660a65d9bb1d4db3f266791dc324a91cbe`):**
    - Audit B standalone `2^{-192}` (`444.48s`): `margin_int = 94982961668851164797318150640906210919116843587737616881` (**56/56 exact digits**).
    - Audit B independent upstream `10^{50}` (`568.38s`): `excess_int = 1513165879300505608535217026945684719227249021318` (**49/49 exact digits**).
    - Exact rational difference `|margin_int/2^192 - excess_int/10^50| = 5.059746 × 10^{-30}` (relative `3.3438 × 10^{-28}`, proving two genuinely distinct round-down arithmetic bases agreeing to 28 significant decimal digits; float64 `diff = 0` is only a rounding artifact).
  - **Splits-Only (`data/t5_policy_splits_only_4026.json.xz`, `xz_sha256 = 2c8f1ec7d80462fa00a1aa8ebd1ccbf9b553fa00696dd04a7642390aea14662e`, `raw_sha256 = 39de5aa53ab3eeb92509dc6af3e6e4413432197629f1ec88be0922989fbac61d`):**
    - Audit B standalone `2^{-192}` (`443.54s`): `margin_int = 491562830131116972729163842182912090823644583670879634` (**54/54 exact digits**).
    - Audit B independent upstream `10^{50}` (`569.25s`): `excess_int = 7831047684952581348032656920548190237262249206` (**46/46 exact digits**).
    - Exact rational difference `3.737923 × 10^{-32}` (relative `4.7732 × 10^{-28}`).
- **Policy Serialization Note (Audit B discovery):** Both archived `.json.xz` policies serialize their `10,073` per-round/terminal split indices in deterministic **DFS traversal order over `book["routes"][-1]` followed by `ocean_terminal.json`** (which matches `ocean_slots.json.xz` as a set of `10,073` keys, but differs in array order; see [`phase3_audit/replay_t5.py`](phase3_audit/replay_t5.py) `build_dfs_split_keys()`).
- **Honest Scope & Grammar Ceiling:**
  - Lean 4 formalization stays at `3.258840066218353` (`ShannonC7/Main.lean`, untouched).
  - By Move 100's 372-cover (`data/ocean372.txt`, Audit A `L5.γ`), **every** schedule in the whole-block/whole-star Ocean grammar is capped at `372^{1/5} = 3.26669500135`. Tuning Ocean alone cannot reach $\vartheta(C_7)$; both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **OPEN**.

---

## Reconciled 5-Track Scorecard (All Audit A & Audit B Corrections Applied)

Separating the three layers required by `AGENTS.md`:
1. **What changed in $\Theta(C_7)$ bounds:** Certified Ocean lower bound moved from `3.258858884021` to **`3.25885888404125`** (`+2.025 × 10^{-11}`, `computer-assisted (exact)`, archived in `data/`). Upper bound unchanged (`3.3176672073940954`).
2. **What became proved / certified:**
   - **T1 (`H1` / `Crack 2A`):** Exact $\mathbb{Z}[\zeta_5]$ obstruction ideal $I(S_{365}) = (2)$ ($\gcd N(y(0)) = 16 = 2^4$, closing all three Step 12 $\mathbb{F}_{16}$ supports `S_21, S_87, S_365` in every odd char and char 0); new exact $n=3$ native $\mathbb{F}_7$ circulant witness of rank `13` (`343×343`, `rate = 2.351335`, Alon `deg >= 2n` verified at $n=3,4$).
   - **T2 (`H2` / `G_43` / Class B):** Exact $\mathbb{Q}(u_1)$ facial reductions (`Lemma 2D`, 50-digit interval $LDL^\top$) on `K_42` (`dim=4`), `G_43` (`5`), `MELODY_49` (`8`), `MELODY_48` (`7`), `G_43B` (`9`), `G_43C` (`9`); certified `1,849×1,849` strict supermultiplicativity $\Phi_s(G_{43}^{\boxtimes 2}) > \Phi_s(G_{43})^2$ at **`s ∈ {0.10, 0.25, 0.50}`** (`s=0.50` gap `+0.0469` Track 2 / `+0.0454` Audit B independent replay, `numerical` asymmetrically bracketed); exact Class B cores `G_43B`, `G_43C` ($Z_G = \emptyset$ unconditionally) + `H_331` (exact 62-orbit Farkas `sum = -178.57 < 0`, conditional on numerical $\vartheta(H_{331}) = \vartheta_7^3$); larger-side obstructions `NP-Prod`, `ClassB-DeadEnd`, and 7 exact $\mathbb{Q}$ `RowSum-Farkas` certificates; independent `HiGHS` proof of `kInfeasible` for 4-term `Iter2` `[49,49,49,49]` (`8.06s/7.06s`).
   - **T3 (`Ω-4` / `G_27^3`):** Exact $S_k$-isotypic 4-block decomposition (`Thm T3.1`), Kronecker supermultiplicativity (`Thm T3.2`), Gate 0(b) refutation of `TRACIAL.md`'s flat pair-kernel witness on $C_7^{\boxtimes 2}$ from $k=8$, exact $G_{27}^2$ benchmarks (`Las_2 = 42.6211`, `SyncNPA_2^{comm} ∈ [42.420, 42.450]`, `NPA_2^{tr} = 45.388` / `NPA_2^{tr,+} = 43.371`), and **all-797-block strict-PD $G_{27}^{\boxtimes 3}$ witnesses at `k = 344, 348, 350, 351`** (`351^{1/3} = 7.054004 > 7`, `0/797` neg, `40` exact cardinality nullvectors strictly on `[0,1,4]`, independently reproduced by Audit B on `wick` in `121.27s`, `numerical` pending rational $W(E_6)$ rounding).
   - **T4 (`H3` / `G_27` `GQ(2,4)`):** Characteristic-free Single-Line Exact Decomposition Lemma (`Thm 4.1`), universal `GQ(2,4)` flattening-rank wall $\sum R_m \ge 36$ & spread rigidity at `36` (`Thm 4.2`, closing Lemma 4B's $R_m \le 8$ shortcut), coarse common-flag 2-step filtration bounds $> 9$ (`Thms 4.3–4.4`), and exact Haemers-lift corner $\theta_0 > 0.813831$ (`Thm 4.5`: formally **passes** $G_{27} < 9$ via `8.766152`, while subadditivity kills single-copy $C_7 > 3.3677 > \vartheta_7$ and Bucket 16 kills all-$n$ $C_7$ for $\theta_0 \ge 0.935940$).
   - **T5 (`Prong 5A` + `Prong 5B`):** Dual-certified exact Ocean lower-bound move to **`3.25885888404125`** (plus `3.258858884026` splits-only); exact `D_1` ceiling (`Lemma 5B.1`), corrected offset trichotomy (`Lemma 5B.2`), `5.87B`-aut 5D census discovering `G_712_XX_10act` (`712v, 2020e, ov=32, 10 CORE_ACT, 5 disjoint K_2, alpha=367 OPT`, independently rediscovered by Audit B), `64.5M`-aut 3-frame census (`max_triple = 1`), and `5.42B`-aut 6D census proving exact `alpha = 1,120` (no lift).
3. **What only ruled out a route (and what reopened / stayed open):**
   - **Reopened (Track 3 Gate 0(b)):** Because Gate 0(b) broke `TRACIAL.md`'s flat pair-kernel witness on $C_7^{\boxtimes 2}$, **`SyncNPA_2^{comm}(C_7^{\boxtimes n})^{1/n} < \vartheta(C_7)` is formally OPEN again** (`G_27` Haemers-blindness closes level-2 coupled-anchor SDPs on $G_{27}$, NOT on $C_7$!). Proving `< \vartheta` requires an all-$n$ tensorizing dual; finite runs can only kill it.
   - **Parked with one targeted probe (Track 4):** `H3` is **PARKED** (softened from `BURY`): Gate 3 ($G_{27} < 9$) formally passed in the Haemers-lift corner $\theta_0 > 0.813831$, leaving an unclosed $C_7^{\boxtimes 2}$ sliver $\theta_0 \in (0.8138, \approx 0.902)$ (where subadditivity floor $13^{\theta_0 + \theta_3} < 11.0069$) plus $\ge 3$-step / distinct-flag strata at $\theta_{\mathrm{unif}}$.
   - **Resource NO-GO (Track 5B):** Blind $d=10$ MIS grinding on `G_712` / 2-frame unions is a resource `NO-GO` (quotients reach `+25..+28` vs `+412` needed; ILS stalls at `134,689`), though 2-frame $d=10$ remains **formally open** since $\vartheta(G_{712})^2 \le 136,205 > 135,101$.

---

## Track-by-Track Reconciled Findings & Audit Fixes

### Track 1 — `H1` / `Crack 2A` ([Report](phase1_moves/TRACK1_H1_CRACK2A_S365_AND_196V.md) · [Audit A §1](phase3_audit/AUDIT_A_PROOFS_OPUS55.md) · [Audit B](phase3_audit/AUDIT_B_REPLAY_NEON.md))
- **Certified:**
  - `Thm T1.A` (`computer-assisted (exact)`): $I(S_{365}) = (2)$ in $\mathbb{Z}[\zeta_5]$ ($\gcd N(y(0)) = 16 = 2^4$), cross-checked by direct exact GE over $\mathbb{F}_{81}$ and $\mathbb{F}_{2401}$ (`rk = 365, rk_aug = 366`). Closes all three Step 12 $\mathbb{F}_{16}$ supports (`S_21, S_87, S_365`) in every odd characteristic and char 0 (strictly same-support diagnostic).
  - Native $\mathbb{F}_7$ circulants (`computer-assisted (exact)`): $n=2$ closed form `1 + u_1 u_2 - (u_1+u_2)^4` (`rk=6`); NEW $n=3$ `343×343` exact mod-7 witness of rank **`13`** (`rate = 2.351335`, Hilbert `[1,3,3,3,1,1,1]`); Alon `deg >= 6` ($n=3$) and `deg >= 8` ($n=4$).
  - `G_27` exact `rank(A - I) = 7` over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_7, \mathbb{F}_{29}, \mathbb{Q}$; border-minrank $\le 4 \cdot 4 = 16$ on `196v`.
- **Mandatory Audit A + B Fixes Applied:**
  1. **Drop $\mathbb{F}_2$ from "`Crack 2A` survives":** Char-2 `Crack 2A` is already refuted (Step 12: $\rho_{\mathbb{F}_2}(\overline{C_7}) \le 2.0907 < \bar\vartheta_7$), so $\mathbb{F}_2$ `196v` runs have zero decision value; `Crack 2A` survives diagnostically only in odd char ($\mathbb{F}_3, \mathbb{F}_7, \mathbb{F}_{29}$) and char 0 ($\mathbb{C}$).
  2. **Qualify the `22 -> 21` cliff:** The 12-OOM drop (`6.47e-15` to `1.42e-3`) holds **strictly within the $H_7$-equivariant, box-bounded (`<= 5.0`) ansatz**; the phrase `"> 19 by 3 ranks"` is withdrawn as evidence on unrestricted $\mathrm{minrk}_{\mathbb{C}}(196\text{v})$.
  3. **Fix §3.2 update subtotal:** `t1_n4_r19_results.json` sums to **`22.17B`** unrestricted (`22,166,800,000`) + `14.09B` `H_7` (`14,086,912,000`) = **`36.25B`** total (fixing §3.2's misstated `24.25B` unrestricted subtotal).

### Track 2 — `H2` / `G_43` True-SDP, Class B Cores, & Larger-Side Obstructions ([Report](phase1_moves/TRACK2_H2_G43_SDP_C7CUBE_AND_LARGER_SIDE.md) · [Audit A §2](phase3_audit/AUDIT_A_PROOFS_OPUS55.md) · [Audit B](phase3_audit/AUDIT_B_REPLAY_NEON.md))
- **Certified:**
  - `Lemma 2D` exact $\mathbb{Q}(u_1)$ facial reductions (`computer-assisted (exact)`, verified to 50-digit interval $LDL^\top$ by Audit B): `K_42` (`dim=4`), `G_43` (`5`, $D_2$-slice `3`), `MELODY_49` (`8`), `MELODY_48` (`7`), `G_43B` (`9`), `G_43C` (`9`); exact proxy errors on `Phi_{0.05}` (`G_43: +0.005660`, `MELODY_48: +0.038000`).
  - Certified $1{,}849 \times 1{,}849$ escape $A_{G_{43}^{\boxtimes 2}} \supsetneq A_{G_{43}} \otimes A_{G_{43}}$ (`>= 0.2469`) and strict supermultiplicativity $\Phi_s(G_{43}^{\boxtimes 2}) > \Phi_s(G_{43})^2$ (`numerical`, asymmetrically primal-dual bracketed + full-matrix verified) at **`s ∈ {0.10, 0.25, 0.50}`** (`s=0.50`: Track 2 `+0.046925` / Audit B independent replay `+0.045436`, `edge <= 1.84e-16`, `rs <= 8.53e-14`, `min_eig = +3.91e-5`).
  - Exact Class B ($Z_G = \emptyset$) cores `G_43B` (`max_hi = -14.2341 < 0`) and `G_43C` (`-8.0538 < 0`) on $C_7^{\boxtimes 2}$ (`computer-assisted (exact)`), plus `G_43B ⊠ C_7` (`301v` Class B).
  - `H_331` (`331v`, `12` deletions, `62` $\mathbb{Z}_2^3$ orbits): exact rational Farkas certificate (`sum = -178.5737 < 0`, `min_col_lo = +0.0009755 > 0`, cross-checked by Audit B's fresh certificate `sum = -178.5552, min_col_lo = +0.009892`).
  - 7 exact $\mathbb{Q}$ `RowSum-Farkas` certificates (`b^T y < 0`, `min A^T y >= +8.57e-4`) and unchanged `Thm BD-Fin` Farkas LP (`min_D(C_7) = -0.30284`; `C_5 = 0.0` PASS, `G_27 = -10.0` PASS).
- **Mandatory Audit A + B Fixes Applied:**
  1. **Restrict $\Phi_s$ supermultiplicativity to `s ∈ {0.10, 0.25, 0.50}`:** Withdraw `"for all finite s > 0"`; at `s = 0.02, 0.05` the certified bracket `LB - UB^2` is negative (`-6.4e-5`, `-3.4e-4`), so supermultiplicativity for all $s \in (0, 1)$ is tagged `conjecture` (supported by first-order breakout).
  2. **Qualify `H_331` Class B & minimality:** `Z_{H_{331}} = \emptyset` is exact **conditional on $\vartheta(H_{331}) = \vartheta_7^3$**, which is currently `numerical` (`CLARABEL` `diff = 3.0e-8`, `edge <= 9.75e-16`), and inclusion-minimality holds **with respect to the coarse proxy `{K(u_2) z = 1}` only**.
  3. **Exact hypotheses on `NP-Prod` & `ClassB-DeadEnd`:** `NP-Prod` requires $\mathbb{Q}(u_1)$-rationality of $A_\cdot$ and $\vartheta(\cdot)$, the repo pushforward lemma `f_*(F_M) ⊆ F_N` (`r7_tight_fill.md` §13), and exact $\mathbb{Q}$ non-proportionality (not numerical $\gamma > 0$); `ClassB-DeadEnd` Item 1 requires $\vartheta(H) \in \mathbb{Q}(u_1)$ (or an explicit extension of $\sigma_2$).
  4. **4-term `Iter2` MILP at `[49,49,49,49]`:** Track 2's script had an unsafe `time_limit = 10s` check mapping timeout to `False`. Audit B ran an independent single-threaded `HiGHS` MILP (`time_limit = 15s`) and **proved genuine `HighsModelStatus.kInfeasible`** on both `G_43` (`8.06s`) and `K_42` (`7.06s`) at the placeholder weights `[49,49,49,49]` (general larger-blow-up integer status remains open).

### Track 3 — `Ω-4` Coupled-Anchor Synchronous Tracial NPA Gate ([Report](phase1_moves/TRACK3_OMEGA4_COUPLED_TRACIAL_G27_GATE.md) · [Audit A §3](phase3_audit/AUDIT_A_PROOFS_OPUS55.md) · [Audit B](phase3_audit/AUDIT_B_REPLAY_NEON.md))
- **Certified:**
  - `Thm T3.1` (`K_6^c, k=5` `631×631`, `rk=207`, `err <= 1.11e-16`), `Thm T3.2` (integer-$k$ Kronecker supermultiplicativity & dominance), Gate 0(b) verbatim `TRACIAL.md` breakdown on $C_7^{\boxtimes 2}$ (`k=7` PSD -> `k=8,9` `M2` neg -> `k=10` `B1` neg).
  - Exact $G_{27}^{1,2}$ benchmarks: `G_27^1 = 6.0`; `G_27^2` `Las_2 = 42.621133`, `SyncNPA_2^{comm}` feasible at `42.420` & infeasible at `42.450`, non-commutative `NPA_2^{tr} = 45.388` (`45.386` Audit B) and `NPA_2^{tr,+} = 43.371` (`43.370` Audit B) (`404` cyclic dihedral orbits `{1:1, 2:3, 3:12, 4:388}`).
  - `Thm T3.5` on $G_{27}^{\boxtimes 3}$ (`numerical` — certified float64 strict-PD witness, upgradeable to exact via rational $W(E_6)$ basis): Audit B independently built all `5,195` orbits, `606,003` triples, `92` card eqs, and `797` blocks (`I_6^3` `0/797` neg), solved `k=352` (`res_pri=9.8e-8`), and independently certified `k = 344, 348, 350, 351` (`351^{1/3} = 7.054004 > 7`, `0/797` neg, `card_err = 5.55e-17`, `40` exact nullvectors strictly on `[0,1,4]`, `M2 min_pos = +7.53e-7`).
- **Mandatory Audit A + B Fixes Applied:**
  1. **Do NOT close $C_7$ `SyncNPA_2^{comm}`:** Haemers-blindness on $G_{27}$ (`>= 7.0540 > 7`) closes level-2 coupled-anchor SDPs on $G_{27}$ only. Because Gate 0(b) broke `TRACIAL.md`'s flat pair-kernel proof on $C_7^{\boxtimes 2}$, **whether $\lim_n \mathrm{SyncNPA}_2^{\mathrm{comm}}(C_7^{\boxtimes n})^{1/n} < \vartheta(C_7)$ is OPEN again** (requiring an all-$n$ analytic dual to prove `< \vartheta`, since finite-$n$ evaluations only lower-bound a supermultiplicative hierarchy).
  2. **Fix `V^2 = 729` irrep count:** Full $V^2$ decomposes into **10** $W(E_6)$ irreps (`dims = [1, 6, 15, 15', 20, 24, 30, 60, 64, 81]`, with `D`-irreps `[0, 1, 4]` and pure-`E+` dim `24` at index `5`), NOT `7` (Report §3.1 typo; Track 3's own `797`-block JSON uses all `10`).
  3. **Epistemic clarifications on `T3.3` & `T3.4`:** `Thm T3.3` (hypergeometric thinning) is exact only for *exact* feasible $k_2$-states; the $k=351$ certificate stands on its own direct 797-block check rather than positivity transfer from approximate $k=352$. Retag `Prop T3.4` (large-$k$ slackness) as **`heuristic + numerical`**.

### Track 4 — `H3` $G_{27}$ `GQ(2,4)` 4-Tensor Decision ([Report](phase1_moves/TRACK4_H3_G27_GQ24_4TENSOR_DECISION.md) · [Audit A §4](phase3_audit/AUDIT_A_PROOFS_OPUS55.md) · [Audit B](phase3_audit/AUDIT_B_REPLAY_NEON.md))
- **Certified:**
  - `Thm 4.1` (`proved` + `computer-assisted (exact)`): characteristic-free Single-Line Exact Decomposition Lemma (`0 / 8,980` $\mathbb{F}_2/\mathbb{F}_3$ fails).
  - `Thm 4.2` (`proved` + `computer-assisted (exact)`): $\sum R_m \ge 36$, at most one $R_m < 9$, equality iff $T \simeq \langle 9 \rangle_4$, and flattening bound $\prod R_m^{\theta_m} \ge 9$ for $\max \theta_m \le 0.730423$ (`0.802576` under `minrk=7`). *(Phrasing fix: closes Lemma 4B's $R_m \le 8$ shortcut because its hypothesis is unsatisfiable; Lemma 4B's implication itself is true.)*
  - `Thm 4.5(1)` (`proved`): $T^{\mathrm{Haemers}}$ (`ranks = (7,27,27,27)`) achieves $\Phi_\theta(G_{27}) \le 7^{\theta_0} 27^{1-\theta_0} < 9$ for all $\theta_0 > 0.813831$ (`8.766152` at $\theta_* = (5/6, 1/18, 1/18, 1/18)$) — **formally passing the $G_{27} < 9$ positive control in this corner!**
  - Full-$27^4$ Kempf–Ness / Danskin / `GQ(2,1)` grid audit (`numerical`, independently verified on `haemers, spread, GQ(2,1)` by Audit B).
- **Mandatory Audit A + B Fixes Applied:**
  1. **Soften verdict from `BURY H3` to `PARK H3` (with one targeted Step-4 probe warranted):** Because Gate 3 ($G_{27} < 9$) formally passed for $\theta_0 > 0.813831$, the symmetric-tail $C_7^{\boxtimes 2}$ window **`θ_0 ∈ (0.813831, ≈ 0.902)`** (where subadditivity floor $13^{\theta_0 + \theta_3} < 11.006916$, e.g. `9.78` at $\theta_*$) remains formally open for one targeted Gibbs-dual Step-4 probe (requiring mode-0 rank `13` and unstable modes `1–3`), alongside $\ge 3$-step and distinct-flag 2-step filtrations at $\theta_{\mathrm{unif}}$.
  2. **Restrict `Thms 4.3–4.4` to the coarse filtration formula:** They rigorously prove the generic upper-bound formula $\zeta(r,s;d) > 9$ (`9.514, 9.165, 9.118`), NOT that every sparse flag-adapted tensor inside those strata has $\zeta^\theta(g \cdot T) > 9$.
  3. **Restrict Bucket 16 all-$n$ collapse on $C_7$ to `θ_0 >= 0.935940`:** Withdraw the executive-summary overreach claiming Bucket 16 kills the entire corner $\theta_0 > 0.813831$ on $C_7^{\boxtimes n}$ (only single-copy $C_7$ is closed on $(0.8138, 0.9359)$).

### Track 5 — Lower Corridor Ocean Exact Replay (5A) & Multi-Frame Port Census (5B) ([Report](phase1_moves/TRACK5_LOWER_OCEAN_EXACT_REPLAY_AND_MULTIFRAME_PORTS.md) · [Audit A §5](phase3_audit/AUDIT_A_PROOFS_OPUS55.md) · [Audit B](phase3_audit/AUDIT_B_REPLAY_NEON.md))
- **Certified:**
  - `T5.A1` (`3.258858884026`, splits-only) and **`T5.A2` CHAMPION (`3.25885888404125`, splits + `614` $\mathbb{R}^{81}$ overrides)**: legally proved from Move 100 grammar (`L5.α`, `L5.β`), archived durably in `data/` with verified SHA-256s, and **bit-for-bit reproduced** across all 4 zero-shared-code exact big-integer replays on `wick` (`2^{-192}` & upstream `10^{50}`).
  - `Prong 5B`: `Lemma 5B.1` ($D_1$ ceiling), `5.87B`-aut 5D census (scoped to automorphic 2-frame unions of the 13 curated 367-IS orbits) discovering `G_712_XX_10act` (`712v, 2020e, ov=32, 10 CORE_ACT, 5 disjoint K_2, alpha=367 OPT`, independently rediscovered by Audit B), `64.5M`-aut 3-frame census (`max_triple = 1`), and `5.42B`-aut 6D census proving exact `HiGHS` `alpha = 1,120` (and `1,109`).
- **Mandatory Audit A + B Fixes Applied:**
  1. **Policies archived + key ordering documented:** Both `.json.xz` policies archived into `data/`; implicit DFS traversal order (`routes[-1] + ocean_terminal.json`, distinct from `ocean_slots.json.xz`) explicitly documented.
  2. **Reversed `hull=False` claim fixed:** `hull=False` is legally simpler / more conservative, NOT numerically stronger (`0.1272` vs `0.1338` with hull at M101 rate).
  3. **Exact rational discrepancy reported:** Replace float64 `"diff = 0"` with the true exact rational gaps (`5.06e-30` Champion, `3.74e-32` Splits-Only) and note shared policy/key decoder vs independent arithmetic engines (Audit B's replay had zero shared code in both decoder and engines).
  4. **Prong 5B precision/overreach fixes:** (a) `G_712` $\vartheta^2$ bracket `[136031, 136205]` is `numerical` and overlaps `G_bridge900` (`136,119`), so surpassing `G_bridge900` in $\vartheta^2$ is NOT established; (b) 2-frame $d=10$ remains **formally open** (`136,205 > 135,101` — the `NO-GO` on blind $d=10$ grinding is a resource decision, and "required escape conditions" are heuristics); (c) Lemma 5B.2 core-triangles forbid new *induced* cycles of length $\ge 4$ (one port at a time; drop the irrelevant perfect-matching clause on dead ports); (d) HiGHS default `mip_rel_gap = 1e-4` leaves weighted $\alpha_w(H^{\boxtimes 2})$ optima certified only within `+13` (still $\ge 384$ below `135,101`; 6D `1,120` is exact).

---

## Reproducible Archived Certificate Manifest & Next-Move Hooks

| Archived Artifact | Role | Exact SHA-256 |
| :--- | :--- | :--- |
| [`data/t5_policy_splits_cont_404125.json.xz`](data/t5_policy_splits_cont_404125.json.xz) (`1,033 KB`) | **Champion `3.25885888404125` policy** (`hull=False`, `depth=1250`, DFS key order) | `ff5c824fa178a8860c6c7e5966030acc8383d5f01ef9422320c1506a46156a61` (raw `9a0fc13db184e7650086382d37ce88660a65d9bb1d4db3f266791dc324a91cbe`) |
| [`data/t5_policy_splits_only_4026.json.xz`](data/t5_policy_splits_only_4026.json.xz) (`1,196 KB`) | **Splits-Only `3.258858884026` policy** (`hull=False`, `depth=1250`, DFS key order) | `2c8f1ec7d80462fa00a1aa8ebd1ccbf9b553fa00696dd04a7642390aea14662e` (raw `39de5aa53ab3eeb92509dc6af3e6e4413432197629f1ec88be0922989fbac61d`) |
| [`data/t5_ocean_exact_cert.json`](data/t5_ocean_exact_cert.json) | Complete machine-readable Ocean dual-compiler big-int receipts | Tracked JSON |
| [`phase3_audit/AUDIT_A_PROOFS_OPUS55.md`](phase3_audit/AUDIT_A_PROOFS_OPUS55.md) | Opus 5.5 line-by-line proof & code audit (48 rows, all 5 tracks) | Tracked MD |
| [`phase3_audit/AUDIT_B_REPLAY_NEON.md`](phase3_audit/AUDIT_B_REPLAY_NEON.md) + [`replay_t1..t5.py`](phase3_audit/) | Gemini 4 Neon zero-shared-code independent replays (`5/5 ALL_PASS`) | Tracked MD + Python |

**Highest-Leverage Next-Move Hooks Emerging from Move 152:**
1. **Ocean lane (capped at `3.266695` by `L5.γ`):** Exact big-int replay of `3.25885888404631` preview (`+5e-12`), re-enabling `hull = True` (`OCEAN_HULL` mixture slack), non-stationary per-round continuations, or deeper horizons `> 1250` — while remembering that beating `3.266695` requires breaking the whole-block/whole-star grammar.
2. **`H2` (Galois-optimality / `Thm BD-Fin`):** Test (a) catalytic inadmissible-to-inadmissible relations $G \boxtimes A \le_{\mathrm{co}} G \boxtimes B$ ($G \in \{G_{43B}, G_{43C}, H_{331}\}$), (b) non-proportional / $\ge 4$-term larger-side pairings, and (c) exact $\mathbb{Q}(u_1)$ conjugation of $A_{G_{43}^{\boxtimes 2}} \setminus (A_{G_{43}} \otimes A_{G_{43}})$ to decide Seat $\Delta$'s first-order $J$-Leibniz conjecture.
3. **`Ω-4` reopened $C_7$ question:** Either kill `SyncNPA_2^{comm}(C_7^{\boxtimes n})^{1/n} < \vartheta(C_7)` via non-flat feasible families approaching $\vartheta_7^n$, or seek an all-$n$ tensorizing dual (upgrade `G_27^3` `k=351` to `computer-assisted (exact)` via rational $W(E_6)$ basis if desired).
4. **`H3` single targeted Step-4 probe:** One Gibbs-dual probe on $C_7^{\boxtimes 2}$ at $\theta_0 \in \{0.82, 0.85, 0.88\}$ (mode-0 rank `13`, unstable modes `1–3`) against target `< 11.006916`.
5. **`H1` (`Crack 2A`):** Remains open only via an all-$n$ non-product lower bound $\rho_{\mathbb{F}}(\overline{C_7}) > 2.109916$ in odd char or char 0 (must fail in char 2 and for border-minrank).
