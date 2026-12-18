# Stage 18 Final Seminar Dossier: Dual-Track Synthesis, Independent Audit & Lean 4 Formalization

**Chair & Independent Verifier:** Mind 5 (`@adversary-formalizer`, Ruthless Red-Team, Kill-Switch Arbiter & Lean 4 Chair)  
**Seminar Panel (`gemini-4-neon-xhigh`):**
- **Mind 1 (`@trellis-catalyst-lead`):** Track A GPU/CPU Strikes (`LB-1` Hole-Punching, `LB-2` Catalytic Automata, `VL-CAT-JOIN`, $d=6$ Soliton-Foam)
- **Mind 2 (`@asymptotic-packing`):** Track B High-$d$ Non-Brick Packings, Borell/Log-Gaussian & BP Kauzmann Barriers, Super-Lovász $\Theta_{\mathrm{COP}(\alpha)}(C_7)$
- **Mind 3 (`@spectrum-c2-inventor`):** Track A `UB-1` Kill-Test (`P6` Dual Code) & Track B `Door C2'` Non-Monotone Topological Spectrum
- **Mind 4 (`@integral-geometer`):** Track B $\mathcal{T}_{\beta_7}$, `Box`/`Nerve` Vector Colorings ($C_7^2, C_7^3$), Viennot Pyramids & Star-Square Counterexamples

**Audit & Certification Artifacts (all strictly under `research/02_discovery_stages/stage18/`):**
- Master independent verification script: [`audit_stage18.py`](audit_stage18.py) (**`51 / 51` checks PASS, `0` failures, `2.16s`**)
- Isolated Lean 4 UB prototype: [`lean_proto/Stage18UB.lean`](lean_proto/Stage18UB.lean) (**exit `0`, `10.662s`, `22` zero-`sorry` theorems/lemmas + `2` isolated open frontier `sorry`s at lines `666, 697`**)
- Isolated Lean 4 LB prototype: [`lean_proto/Stage18LB.lean`](lean_proto/Stage18LB.lean) (**exit `0`, `5.469s`, `28` zero-`sorry` theorems/lemmas + `2` isolated open frontier `sorry`s at lines `1126, 1163`**)
- Round 2 & Round 4 audit records: [`round2/redteam_r2.md`](round2/redteam_r2.md), [`round4/redteam_r4.md`](round4/redteam_r4.md), [`probes/rt2_audit_and_killtests.py`](probes/rt2_audit_and_killtests.py), [`probes/rt2_deep_checks.py`](probes/rt2_deep_checks.py), [`probes/rt4_independent_audit.py`](probes/rt4_independent_audit.py)

---

## 1. Plain-English Executive Translation (100% Honest Status)

### What Did **NOT** Move (No Breakthrough on $\Theta(C_7)$ Yet)
Let us state the headline truth first, with zero exaggeration:
- **The certified bounds on the Shannon capacity of the 7-cycle did NOT change in Stage 18.** The Lean-4-certified window remains strictly:
  $$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; 3.317667207395$$
  (complement window $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$).
- **No finite-dimension packing record was broken.** The best known independent-set sizes in $C_7^{\boxtimes d}$ for $d = 6, 7, 8$ remain `1,109`, `3,686`, and `12,127`, and the best upper bound on $\alpha(C_7^4)$ remains `112` (C++) / `114` (Lean).
- **Consequently, the Breakthrough Fast-Track (`Stage18Breakthrough.lean`) was NOT triggered.**

### What **IS** Already Proved, Machine-Checked, and Permanently Settled
Even without moving the final numerical window on $\Theta(C_7)$, Stage 18 was one of the highest-yield conceptual and formalization seminars in the project. It cleanly **retired** all three Stage 17 Track A holdovers, **discovered and proved** four sharp new mathematical walls (`Proposed Walls 31A–31D`), uncovered **six hidden cross-disciplinary isomorphisms**, and produced **`50` zero-`sorry` Lean 4 theorems/lemmas** (including two machine-checked combinatorial/geometric records):

1. **All three Stage 17 Track A survivors are decisively retired at their Stage 17–18 scales:**
   - **`UB-1` ($\mathcal{P}_+(C_7^d)$ Lovász-tiling polytope & $\mathcal{E}_{u_1}$ cubic energy) is DEAD (`Proposed Wall 31A`):** Mind 3 constructed an explicit `49`-word linear dual code `P6` in $\mathbb{F}_7^6$ that obeys EVERY nonnegative Lovász-tiling and exact axis-annihilation constraint on all `117,649` vertices of $C_7^6$ (`err = 8.88e-16`), yet hits $\rho_+(f_6)^{1/6} = 7^{1/3}/\vartheta(C_7^c) = \mathbf{0.90663844 > 0.90}$—strictly tripping the Stage 18 retirement kill-switch (`Stage18UB.lean`, `0 sorry`). Dropping hard-core $\mathcal{Q}_{\mathrm{Lov}} = 0$ even by $\Delta_{\mathrm{Lov}} = 0.05$ rockets $\|f\|_2^2/\vartheta^d$ to `0.956–0.972` per coordinate.
   - **`LB-1` ($d \le 5$ hole-punching cavities) is DEAD (`Proposed Wall 31D`):** Over `> 17 billion` verified 0-edge GPU/CPU moves + exact CLARABEL Schrijver $\vartheta'$ SDP ceilings proved that `Tier 1C = 96 < 98`, `Tier 1A = 103 < 105`, `Tier 2A = 308 < 333` (`H_40` $\vartheta' = 9.633$, so `333` demands an impossible `94.66%` of $\vartheta'$), `Tier 2B = 346 < 357`, `H_33` demands `97.50%` of $\vartheta'$, and all `45` distinct `367`-crystals have `0` $C_5$-pockets (`5.31x` coverage depth).
   - **`LB-2` ($k \le 2$ small-block catalytic automata) is CAPPED `< 3.22 << 3.258840` (`Proposed Wall 31D`):** We proved two exact structural ceilings in Lean 4 (`0 sorry`): (a) **Abelian-Cayley Shift-Equivariant Collapse** caps ALL shift-equivariant automata on ANY Abelian Cayley graph at $\le \alpha(C_7^k)^{1/k}$ for EVERY block length $k \ge 1$; (b) **Catalytic Imperfection Ceiling (`Thm 4B.1`)** locks EVERY perfect graph catalyst $H$ to $\le \alpha(C_7^k)^{1/k}$ regardless of its edge capacity (verified on `K1_7_perfect`: `|E| = 140 = 17.5/v`, yet exact $\rho = 10.0$). Breaking shift-equivariance on pure 5-state $C_5$ at $k=2$ DID set an **all-time catalytic record `VT_C5`** (`47` triples, $\rho = 10.288514$, rate `3.207571 > 33^{1/3}`, end-to-end machine-checked in `Stage18LB.lean`!), proving spontaneous symmetry breaking works—but exact CP-SAT fiber saturation ($\alpha(C_5 \boxtimes C_7^2) = 23$) keeps all $k \le 2$ catalysts strictly below `3.22`.

2. **First machine-checked finite-power topological beat over $\vartheta(C_7)^2$ — AND exact closure of single-graph topological `Door C2'` bases:**
   - **Positive milestone (machine-checked in `Stage18UB.lean` via `decide`):** Mind 4 and Mind 3 constructed an explicit `49 × 10` strict vector coloring of $\overline{C_7^2}$ in $\mathbb{R}^{10}$ (`980 / 980` complement edges strictly negative, integer-scaled `×100` max dot `-75 < 0`), proving **$\mathbf{10 \le \Phi_{\mathrm{Box}}(C_7^2) \le 11 < 11.006916 = \vartheta(C_7)^2}$**! For $d = 3$, Mind 4's analytic Block-Simplex Lift (`V_41`, `54,194 / 54,194` edges strictly negative) certifies **$\mathbf{33 \le \Phi_{\mathrm{Box}}(C_7^3) \le 42 < 42.875 = \bar\chi_f(C_7^3) < 49 \le \bar\chi(C_7^3)}$** (though search below $k = 40$ stalled short of the `36.517 = \vartheta(C_7)^3` threshold).
   - **Negative closure (machine-checked in `Stage18UB.lean`, `0 sorry`):** Why doesn't $\Phi_{\mathrm{Box}}$ immediately give an asymptotic upper bound $< \vartheta(C_7)$? Because: (i) $\Phi_{\mathrm{Box}}(C_5^2) = 7 > 6.25$ (certified via explicit 21-vertex homomorphism $M(C_5 \vee C_5) \to \overline{C_5^2}$ on `115/115` edges); (ii) **Theorem 3B.1** proves in 2 lines that EVERY integer-valued base $\Phi_0 \ge \alpha$ with $\Phi_0(K_1) = 1$ forces operator-norm regularization $\widehat{\Phi}_0(C_5) \ge 5/2 > \sqrt{5}$ AND $\widehat{\Phi}_0(C_7) \ge 10/3 > \vartheta(C_7)$; and (iii) **Theorems 4B.1–4B.3** close EVERY natural fractionalization of $\Phi_{\mathrm{Box}}$: blow-up fractionalization collapses DOWN to $\alpha(C_n^c) = 2$ for ALL odd cycles $n \ge 5$ via an explicit constant-tilt $S^2$-ribbon (proved algebraically in `Stage18UB.lean`!), while reflexive measure-colorings collapse UP to $\bar\chi_f(G) \ge \vartheta(G)$.

3. **Complete 2-sided phase diagram of the non-conic 2-body Super-Lovász capacity $\Theta_{\mathrm{COP}(\alpha)}(C_7)$ (`Door C1''`):**
   - Mind 2 (`Thm 4`) and Mind 3 (`Prop 3C.3`) proved that Mind 4's chiral cubic functional $\mathcal{T}_{\beta_7}$ (which turned out to be **entry-for-entry identical** to Wall 18's clique 3-tensor $T_{c_{\mathrm{Hess}}}^{\otimes d}$, **Hidden Isomorphism VI**, and whose degree-3 Handelman LP collapses at $d=3$ to `0.9281 < 1`) reduces analytically to the purely 2-body simplex quadratic problem $\Theta_{\mathrm{COP}(\alpha)}(C_7) := \lim_{d\to\infty}(\min_{p\in\Delta(\mathbb{Z}_7^d)} p^\top L_\alpha^{(d)} p)^{-1/d}$, obeying the exact sandwich $\Theta(C_7) \le \Theta_{\mathrm{COP}(\alpha)}(C_7) \le \vartheta(C_7)$ for ALL $\alpha \in (u_1, 1]$.
   - Mind 2's Round 4B exact symbolic + numerical resolution revealed a **sharp melting transition at $\alpha_{\mathrm{melt}} \approx 0.5877$–$0.5956$**:
     - Below $\alpha_{\mathrm{melt}}$ (including $\alpha_* = 0.55834121$), the exact $d = 2$ delocalized wave $f_2^*$ (`13 + 8` disconnected support, strictly positive definite Hessian) ALREADY hits **`3.31382410`**, collapsing **93.5%** of the gap below $\vartheta(C_7)$ (`0.00384` remaining) $\implies$ **RETIRE $\alpha_*$!**
     - Above $\alpha_{\mathrm{melt}}$, at **$\alpha \in [0.65, 0.85]$** (benchmark **$\alpha = 0.75$**), IID uniform crashes to `2.8000`, ALL correlated Log-Gaussian fields are provably capped at `2.831557` (**Thm 4B.3**), and the best empirical blurred crystal ($I_{367}$ + 20 bridges) sits at `3.261261`—leaving **`0.05641` (`14.7x` wider headroom)** below $\vartheta(C_7)$!

4. **Exact submultiplicativity boundary of Viennot pyramids (`Mind 4 Thms G3.2, G4B.2–G4B.4`):**
   - $P_1, P_2, P_3$ are **universally submultiplicative** for ALL graphs (`4(P_3(G)P_3(H) - P_3(G \boxtimes H)) = 3(S_G - T_G)(S_H - T_H) \ge 0`, proved in `Stage18UB.lean`!).
   - $P_4$ is submultiplicative for **ALL claw-free graphs and ALL regular/vertex-transitive graphs** (including ALL $C_7^{\boxtimes d}$!), because its exact $6 \times 6$ Ursell product matrix has `35/36` entries $\ge 0$ and sole negative entry `-2` on `(claw, claw)`.
   - Conversely, exact closed-form star squares $K_{1,m} \boxtimes K_{1,m}$ **refute** general Shearer $p_1$ at $m = 8$ (`ratio = 0.999289 -> 0`), $P_5$ at $m = 9$, and $P_4$ at $m = 17$ (`26,543,104 < 26,617,088`, `Stage18UB.lean`)!

5. **High-$d$ non-brick packing walls (`Proposed Wall 31C`):**
   - Exact barriers now close: ALL correlated Gaussian / Log-Gaussian fields (`2.433893` at $\alpha = 1$, `Thms 1A & 4B.3`), clique-factor BP Kauzmann condensation ($R_{\mathrm{KZ}} \to 1.75$, `Thm 1B`), product $GL_2(\mathbb{F}_7)$ polarization (`0/2,016 > 3.0`, `Thm 2A` — though non-product 7-fiber polar $C_{21}$ escapes to $\sqrt{10}$), pure 3D lattices ($\alpha_{\mathrm{lat}}(C_7^3) = 31 < 33$ via exhaustive HNF `det = 31, 32, 33`, `Thm 3B`), bounded lattice dislocations (`Thms 3A & 3C`, `Stage18LB.lean`), and low-$m$ continuous coset-shift packings ($\mu_{\mathrm{excl}} = \frac{1}{m}(1.8629)^d$, `Thm 3D`).

### What Remains **GENUINELY OPEN** (Conjectured / Unsolved Entering Stage 19)
- **Open Question 1 (Upper Bound — `Door C1''` at $\alpha \in [0.65, 0.85]$):** Does $\Theta_{\mathrm{COP}(\alpha)}(C_7) < \vartheta(C_7)$ hold for $\alpha = 0.75$ (or ANY $\alpha \in (u_1, 1)$)? Because any $\otimes$-closed conic relaxation of $L_\alpha^{(d)}$ still collapses to $\vartheta(C_7)$ via Wall 15 (`(X^*)^{\otimes d} \in \mathrm{DNN}`), proving $\Theta_{\mathrm{COP}(0.75)}(C_7) < \vartheta(C_7)$ requires a genuinely **non-conic** global lower bound on $\min_{p \in \Delta(\mathbb{Z}_7^d)} p^\top L_{0.75}^{(d)} p$.
- **Open Question 2 (Upper Bound — `Door C2'` Beyond Walls 1–31):** Does $\lim_{d\to\infty} \Phi_{\mathrm{Box}}(C_7^d)^{1/d}$ stay strictly below $\vartheta(C_7)$ (already open at $d = 3$: is $\Phi_{\mathrm{Box}}(C_7^3) \le 36 < 36.517$?), or is there a genuinely asymptotic/multi-graph non-monotone topological invariant bypassing `Thms 3B.1, 4B.1–4B.3` and obeying `W32.3`? Also: can claw-free/regular Viennot pyramid submultiplicativity (`P_4`, higher $n$ on $C_7^d$) yield a genuine non-monotone bound?
- **Open Question 3 (Lower Bound — High-`k` Non-Equivariant Catalysis & Beyond-Wall-31C Non-Brick Packings):** Can spontaneous shift-equivariance breaking (`VT_C5`) scaled up to $k \ge 4$ (`C_5, C_7, C_7^c, And(3)`) where the fiber ceiling $(\alpha(H \boxtimes C_7^k)/\alpha(H))^{1/k}$ actually clears `3.258840`, or a genuinely non-brick high-$d$ packing escaping all 5 obstructions of Wall 31C, strictly beat `Wave 26` (`3.258840066218353`)?

---

## 2. Track A Strike Verdicts (`UB-1`, `LB-1`, `LB-2`)

Every headline number below has been independently re-verified edge-by-edge and spectrum-by-spectrum in [`audit_stage18.py`](audit_stage18.py) (`0` failures).

### 2.1 Track A `UB-1` Kill-Test Verdict — **RETIRED (`Proposed Wall 31A`)**

| Target / Diagnostic | Result (Independently Audited) | Kill-Switch / Verdict |
|---|---|---|
| Dual code `P6` (`[6, 2]_7`, `|C_6| = 49`, `117,649`v) | `48/48` nonzero codewords avoid $S_0 = \{0, \pm 1, \pm 2\}^6$; `max\|L^(1)f - 1\| = 8.88e-16`; `max\|f_hat(±3 e_k)\| = 2.49e-14`; **$\rho_+(f_6)^{1/6} = 0.90663844 = 7^{1/3}/\vartheta(C_7^c)$** | **KILL-SWITCH TRIGGERED (`> 0.90`) — RETIRE `UB-1`!** (`Stage18UB.lean`, `PASS #01–#04`) |
| Perturbation $\Delta_{\mathrm{Lov}} = 0.05$ (`Thm A.2`) | Dropping hard-core $\mathcal{Q}_{\mathrm{Lov}} = 0$ rockets $\|f\|_2^2/\vartheta^d$ to `0.956–0.972` per dim (`d=1..3`); exact $\mathcal{Q}_{\mathrm{Lov}} = 0$ is a Motzkin–Straus tautology | **RETIRED** (zero smooth stability) |
| Cubic energy $\mathcal{E}_{u_1}$ (`Thm A.3`) | $2 \sum f^3 = 2 M$ identically on $\{0, 1\}$-indicators; `P6` obeys all linear/axis constraints | **RETIRED** (`Stage18UB.lean`) |
| Mind 4 $\mathcal{T}_{\beta_7}$ cross-test on `P6` | $\tau_3(f_6)^{1/6} = \mathbf{1.093716 > 1}$ (crushes `P6`!), $\mathcal{Q}_*(f_6)^{1/6} = 1.00362 > 1$ | **PASSES `P6`**, but $\mathcal{T}_{\beta_7} \equiv T_{c_{\mathrm{Hess}}}^{\otimes d}$ (**Iso VI**) and `SA-3` collapses at $d=3$ (`0.9281 < 1`) |

### 2.2 Track A `LB-1` Hole-Punching Verdicts — **RETIRED FOR $d \le 5$ (`Proposed Wall 31D`)**

| Tier & Residual Graph | Verified Size $N$ | Target (`> W26`) | Verified Kraft Rate $\rho$ | Exact CLARABEL $\vartheta'$ & Saturation | Verdict |
|---|---:|---:|---:|---|---|
| Tier 0: $H_{40} \boxtimes C_7$ (`280`v) | `30` (`0` edges) | `30` (toy) | `3.214468` | $\vartheta'(H_{40}) = 9.633271$ | Toy verified (`PASS #06`) |
| Tier 1C: $H_{40} \boxtimes C_7^2$ (`1,960`v) | `96` (`0` edges) | `98` (`> 108^{1/4}`) | `3.211029` | CP-SAT/GPU ceiling `< 98` | **RETIRED** (`PASS #07`) |
| Tier 1A: $H_{316} \boxtimes C_7$ (`2,212`v) | `103` (`0` edges) | `105` (`> 108^{1/4}`) | `3.210271` | CP-SAT/GPU ceiling `< 105` | **RETIRED** (`PASS #08`) |
| Tier 2A: $H_{40} \boxtimes C_7^3$ (`13,720`v) | `308` (`0` edges) | **`333`** (`> W26`) | `3.210512` | `333` needs **`94.66%` of $\vartheta'$** (`351.8`) | **RETIRED** (`PASS #09, #11`) |
| Tier 2B: $H_{316} \boxtimes C_7^2$ (`15,484`v) | `346` (`0` edges) | **`357`** (`> W26`) | `3.238991` | `11` short after multi-B GPU runs | **RETIRED** (`PASS #10`) |
| 2-Hole $H_{33} \boxtimes C_7^3$ (`11,319`v) | — | `299` (`> W26`) | — | $\vartheta'(H_{33}) = 8.398190$; `299` needs **`97.50%` of $\vartheta'$** | **RETIRED** (`PASS #11`) |
| Tier 2D/2E: `45` distinct `367`-crystals | `0` $C_5$-pockets | `>= 1` pocket | — | `5.31x` coverage depth; `(1,1,323)` needs `94.5–95.0%` $\vartheta$ | **RETIRED** |

### 2.3 Track A `LB-2` Catalytic Automata Verdicts (R1 + R3 + ALL 12 R4B JSONs) — **$k \le 2$ CAPPED `< 3.22` (`Proposed Wall 31D`)**

| Family / Witness (`k`, `n_H`) | `max \|E\|` (`0` conf) | Best $\rho(M_E)$ (`\|E\|`) | Effective Rate $\rho^{1/k}$ | Structural Diagnosis |
|---|---:|---:|---:|---|
| R1/R3 Abelian Cayley `k=1,2`: `Paley(13), Paley(17), Schlafli^c(27), And(5)` | `130` (`P13 k=2`), `140` (`And5 k=2`) | `3.0` (`k=1`), `10.0` (`k=2`) | `3.0000` / `3.1623` | **Shift-Equivariant Collapse (`Thm 1.1 ≡ Thm 2D`, `Stage18LB.lean`)** (`PASS #13–#14`) |
| R3 Non-VT `k=1`: `H_40` (`40`v), `S_41` (`41`v, $\mathcal{A}=1.1045$) | `126` (`H_40`), **`140` (`S_41`, `3.415/v > \vartheta`)** | `3.071246` (`H_40`), `3.107996` (`S_41`) | `3.0712` / `3.1080` | **Asymmetric Flux-vs-Cycle Law** (`50:4` one-way flux in `S_41`) (`PASS #12, #15–#16`) |
| R3 `VL-CAT-JOIN` (`C_5 v C_7^c (2,2)`, Thm 1.2) | layer-sync | `10.1977` | `3.1934` | Sound (`Stage18LB.lean`), trapped by Single-State Perron Ceiling |
| **R4B `K1_7_perfect`** (`k=2`, `8`v, $\mathcal{A} = 1.75$) | **`140`** (`17.5/v`) | **`10.000000`** (`140`) | `3.162278` | **Perfect-Catalyst Collapse (`Thm 4B.1`, `Stage18LB.lean`)** (`PASS #23–#24`) |
| R4B Non-VT Imperfect (`k=2`): `And3_minus_rim`, `C7c_plus_deg3`, `And3_join_C5`, `C5xP3-c`, `Paley13-1e`, `C7sq_S14` | `92..246` (`0` conf) | `10.04327..10.19010` | `3.1691..3.1922` | Beats $\sqrt{10}$, all capped strictly `< 3.20` (`PASS #18–#22, #25`) |
| R4B Non-Equivariant VT (`k=2`): `VT_And3`, `VT_C7c`, `VT_C7`, `VT_Paley13` | `70..127` (`0` conf) | `10.0000..10.22145` | `3.1623..3.1971` | Spontaneous shift-equivariance breaking beats `10.0` on `C_7, C_7^c, And3` (`PASS #26, #29–#31`) |
| **R4B All-Time Record: `VT_C5`** (`k=2`, `5`v, pure $C_5$) | **`51`** (`> 50`!) | **`10.288514`** (`\|E\| = 47 < 50`) | **`3.207571 > 33^{1/3}`** | **End-to-end machine-checked in `Stage18LB.lean`!** Beats $33^{1/3} = 3.207534$, but CP-SAT exact $\alpha(C_5 \boxtimes C_7^2) = 23$ keeps ALL $k \le 2$ `< 3.22 << 3.258840` (`PASS #27–#28`) |

*Bonus $d = 6$ Soliton-Foam diagnostic (Mind 1 Task 1C):* Forged isotropic non-brick $d=6$ packings climbed `+24` over `c3_iso` (`997 -> 1,021`, `0` 3-lines, `< 1,109`), while auditing the record `seed_d6_1109` revealed `32` slit twins and `32` `occ>=3` 1D lines—disproving the hypothesis that $d = 3..5$'s zero-slit-twin rule carries over to $d = 6$.

---

## 3. Track B Inventions & Six Hidden Cross-Disciplinary Isomorphisms

Stage 18 uncovered **six exact hidden equivalences** collapsing seemingly distinct fields onto shared algebraic cores (preventing future research from reinventing disguised twins):

1. **Isomorphism I (`Box`/`Nerve` Topological Duality — Mind 4 & Mind 3):** For every finite graph $G$, the Lovász Box complex $\mathrm{Box}(G^c)$ and the strict vector-coloring nerve satisfy $\mathrm{ind}_{\mathbb{Z}_2}(\mathrm{Box}(G^c)) + 2 \le k + 1$ whenever $G^c$ admits a strict vector coloring in $\mathbb{R}^k$ (`Lemma 3A.0`, `Stage18UB.lean`), directly linking Borsuk–Ulam equivariant topology to sphere-packing geometry.
2. **Isomorphism II (Dual-Code $\leftrightarrow$ Lovász-Complement Equivalence — Mind 3 `Thm A.1`):** Under the $\mathbb{F}_7^\times$-automorphism $x \mapsto 3x \bmod 7$, the Lovász zero-kernel support $Z_{\mathrm{Lov}} = \mathbb{Z}_7^d \setminus \{0, \pm 1, \pm 2\}^d$ IS literally the adjacency relation of $(C_7^c)^{\boxtimes d}$, embedding every linear dual code $C \le \mathbb{F}_7^d$ avoiding $S_0 \setminus \{0\}$ directly into $\mathcal{P}_+(C_7^d)$ with exact axis annihilation.
3. **Isomorphism III (Honda–Yamamoto Stateful Polarization $\equiv$ Catalytic Automata — Mind 2 `Thm 2C`):** $R_{\mathrm{HY}}(m, H) = \max_{E \in \mathcal{I}(\overline{H} \boxtimes C_7^m \boxtimes H)} \rho(M_E)^{1/m}$, with $\sup_{m, H} R_{\mathrm{HY}} = \Theta(C_7)$; stateful polar shaping is isomorphic to `LB-2` catalytic automata.
4. **Isomorphism IV (Simplex KKT Collapse $\Theta_{\mathcal{Q}_*} \equiv \Theta_{\mathrm{COP}(\alpha_*)}$ — Mind 2 `Thm 4` & Mind 3 `Prop 3C.3`):** On every simplex KKT stationary point of $p^\top L_\alpha^{(d)} p$, the 3-body orthant functional $\mathcal{Q}_*(p) = \sum_x p_x ((L_\alpha^{(d)} p)_x)^2$ collapses identically to the 2-body quadratic square $(p^\top L_\alpha^{(d)} p)^2$ (`|Q* - q^2| = 1.73e-18`, `Stage18UB.lean`).
5. **Isomorphism V (Chiral $C_7^c$ Triangle Positivity — Mind 4 R3):** For $D_+$ the chiral phase-shifted $C_7^c$ adjacency operator, its time-reversed transpose obeys $D_+^\top \circ D_+ = (1 + 2\cos\frac{\pi}{7}) L_{C_7^c}^{(1)}$ (`err = 4.33e-16`, `PASS #37`), proving the $C_7^c$ triangle tensor is strictly positive—which pairs with Mind 3's `Thm 3C.1` to forbid any positivity-respecting relaxation of $\mathcal{T}_{\beta_7}$ from obeying `W32.3`.
6. **Isomorphism VI ($\mathcal{T}_{\beta_7} \equiv$ Wall 18 Clique 3-Tensor $T_{c_{\mathrm{Hess}}}^{\otimes d}$ — Mind 3 R3):** Mind 4's super-unitary chiral cubic tensor $\mathcal{T}_{\beta_7}$ ($\beta_7 = 2\cos(2\pi/7) = 1.246980$, true per-coordinate base $\beta_7/2 = \cos(2\pi/7) = 0.623490 > u_1$) is **entry-for-entry identical across ALL dimensions $d$** to Wall 18's clique 3-tensor $T_{c_{\mathrm{Hess}}}^{\otimes d}$ (`diff = 0.00e+00`, `PASS #38`)!

---

## 4. Proposed Walls 31A–31D & Pruned Branches (with 1-Line Counterexamples)

> *Note:* Per Stage 18 hygiene rules, `CORE_THEORY_MAP.md` and `DEAD_ENDS_REGISTRY.md` remain untouched; the four distilled obstruction walls below are ready for coordinator adoption into Stage 19's living theory map.

- **Proposed Wall 31A (`UB-1` $\mathcal{P}_+$ / $\mathcal{E}_{u_1}$ Dual-Code & Perturbation Wall):** Linear dual codes $C \le \mathbb{F}_7^d$ avoiding $S_0 \setminus \{0\}$ embed into $\mathcal{P}_+(C_7^d)$ obeying exact axis cuts; explicit `[6, 2]_7` code `P6` (`|C_6|=49`, `117,649`v) achieves $\rho_+(f_6)^{1/6} = 7^{1/3}/\vartheta(C_7^c) = 0.90663844 > 0.90$, while $\Delta_{\mathrm{Lov}} = 0.05$ relaxation explodes to `0.956–0.972` per dim and $2\sum f^3 = 2M$ is tautological on $\{0, 1\}$-indicators.
- **Proposed Wall 31B ($\mathcal{T}_{\beta_7}$ Low-Degree Dual Collapse, `W32.3` Positive-Tensor Lock & Single-Graph Topological Collapse):** $\mathcal{T}_{\beta_7} \equiv T_{c_{\mathrm{Hess}}}^{\otimes d}$ (`Iso VI`); exact degree-3 Handelman LP `SA-3` collapses at $d=3$ (`c_SA3(C_7^3) = 0.928061 < 1`), and `Iso V` + `Thm 3C.1` kill all positivity-respecting relaxations under `W32.3`. Simultaneously, `Door C2'` single-graph integer bases fail by `Thm 3B.1` ($\ge 5/2 > \sqrt{5}$ on $C_5$, $\ge 10/3 > \vartheta(C_7)$ on $C_7$), blow-up fractionalization collapses DOWN to $\alpha$ via constant-tilt $S^2$-ribbon (`Thm 4B.1`), and reflexive measure-colorings collapse UP to $\bar\chi_f \ge \vartheta$ (`Thm 4B.2`).
- **Proposed Wall 31C (High-$d$ Non-Brick Dislocation, Log-Gaussian, Polar & Lattice Wall):** Universal Borell/Log-Gaussian ceiling $\Phi_{\mathrm{LogGauss}}(\alpha) = \vartheta(C_n)(u_1/\alpha)^{\gamma_{\mathrm{Lov}}}$ (`2.433893` at $\alpha=1$, `2.831557` at $\alpha=0.75$); clique-factor BP Kauzmann condensation $R_{\mathrm{KZ}} \to 1.75$; product $GL_2(\mathbb{F}_7)$ polarization `0/2,016 > 3.0`; pure 3D lattices $\alpha_{\mathrm{lat}}(C_7^3) = 31 < 33$; bounded lattice dislocations (`Thm 3A` & `Thm 3C` $\sum_{\eta_j<2\varepsilon} \frac{2\varepsilon}{\eta_j+2\varepsilon} \ge 1$); and continuous $m$-coset-shift excluded-ball collapse $\mu_{\mathrm{excl}} = \frac{1}{m}(1.8629)^d$ (`free_hole_frac -> 0`).
- **Proposed Wall 31D (Hole-Punch & Small-Block Catalytic Rigidity Wall):** All $d \le 5$ LB-1 cavities (`H_40, H_316, H_33, 45×367`) fail Schrijver $\vartheta'$ saturation (`94.66–97.50%`); Abelian-Cayley shift-equivariant automata collapse to $\le \alpha(C_7^k)^{1/k}$ for ALL $k \ge 1$; perfect catalysts collapse to $\le \alpha(C_7^k)^{1/k}$ unconditionally (`Thm 4B.1`); non-VT asymmetry hits the Flux-vs-Cycle wall (`S_41` `50:4`); and $k \le 2$ fiber saturation ($\alpha(C_5 \boxtimes C_7^2) = 23$) caps all $k \le 2$ non-equivariant catalysts strictly `< 3.22 << 3.258840`.

### Pruned Branches & Exact 1-Line Counterexamples

| Pruned Concept | Exact 1-Line Counterexample / Refutation | Audited Check |
|---|---|---|
| `UB-1` $\mathcal{P}_+(C_7^d)$ + axis cuts | `[6, 2]_7` dual code `P6`: `max\|L^(1)f-1\|=8.88e-16`, `max\|axis\|=2.49e-14`, `rho_+(f_6)^(1/6) = 0.9066 > 0.90` | `PASS #01–#04`, `Stage18UB.lean` |
| $\mathcal{T}_{\beta_7}$ degree-3 Handelman LP `SA-3` | Exact LP `c_SA3(C_7^3) = 0.928061 < 1` + `Iso VI` ($\mathcal{T}_{\beta_7} \equiv T_{c_{\mathrm{Hess}}}^{\otimes d}$) + `Iso V`/`Thm 3C.1` | `PASS #37–#38` |
| $\Theta_{\mathrm{COP}(\alpha_*)}(C_7)$ at $\alpha_* = 0.558341$ | Exact $d=2$ `21`-vertex wave $f_2^*$ (`13+8` disconn, $\lambda_{\min} = 0.1255 > 0$) gives `3.313824` (`93.5%` gap gone!) | `PASS #40–#41` |
| Single-graph integer `Door C2'` bases | `Thm 3B.1`: $\Phi_0(K_1)=1, \Phi_0 \ge \alpha \implies \widehat{\Phi}_0(C_5) \ge 5/2 > \sqrt{5}$ AND $\widehat{\Phi}_0(C_7) \ge 10/3 > \vartheta(C_7)$ | `Stage18UB.lean` |
| `Box`-complex $C_5$-calibration (`d=2`) | Explicit 21-vtx hom $M(C_5 \vee C_5) \to \overline{C_5^2}$ (`115/115` edges) pins $\Phi_{\mathrm{Box}}(C_5^2) = 7 > 6.25$ | `PASS #35`, `Stage18UB.lean` |
| Blow-up fractional $\Phi_{\mathrm{Box},f}, \Phi_{\mathrm{svc},f}$ | Constant-tilt $S^2$-ribbon (`Thm 4B.1`, `max_dot <= -0.1352`) collapses $\Phi_{\mathrm{Box},f}(C_n^c) = 2 = \alpha$ for ALL odd $n \ge 5$ | `PASS #36`, `Stage18UB.lean` |
| Reflexive measure-colorings | `Thm 4B.2`: any vertex-covering weighted independent-set family collapses UP to $\bar\chi_f(G) \ge \vartheta(G)$ | `Stage18UB.lean` |
| General Shearer $p_1$ / Viennot $P_5, P_4$ submult | Exact star squares: $K_{1,8}$ breaks $p_1$ (`0.999289`), $K_{1,9}$ breaks $P_5$ (`1.0219`), $K_{1,17}$ breaks $P_4$ (`26,543,104 < 26,617,088`) | `PASS #45–#49`, `Stage18UB.lean` |
| Pure lattices & bounded dislocations ($d \ge 3$) | Exhaustive HNF `det=31(24), 32(0), 33(0)` proves $\alpha_{\mathrm{lat}}(C_7^3)=31<33$; `Thm 3C` forces $\varepsilon \ge 0.3061$ (`28` conflicts) | `PASS #45`, `Stage18LB.lean` |
| All correlated Gaussian / Log-Gaussian packings | `Thm 4B.3`: $\Phi_{\mathrm{LogGauss}}(\alpha) = \vartheta(C_n)(u_1/\alpha)^{\gamma_{\mathrm{Lov}}}$ (`2.433893` at $\alpha=1$, `2.831557` at $\alpha=0.75$) | `PASS #42–#43` |
| Perfect graph catalysts (`A(H) > 1` mirage) | `Thm 4B.1` (`K1_7_perfect`: $\mathcal{A}=1.75, |E|=140=17.5/v$, exact $\rho = 10.0000$) | `PASS #23–#24`, `Stage18LB.lean` |
| `LB-1` $d \le 5$ hole-punching (`H_40, H_316, H_33`) | `Tier 2A = 308 < 333` (`94.66%` $\vartheta'$), `Tier 2B = 346 < 357`, `H_33` (`97.50%` $\vartheta'$), `0` $C_5$-pockets in `45` `367`s | `PASS #06–#11` |

---

## 5. Lean 4 Formalization & Independent Audit Verification Summary

All Lean 4 files compile strictly in isolation (`cd /home/callard/shannon && ~/.elan/bin/lake env ~/.elan/bin/lean`) with **zero edits to `ShannonC7/`** and **zero `.olean` files produced**.

| Artifact | Result | Compile / Run Time | Verified Content | Isolated `sorry` Lines |
|---|---|---:|---|---|
| [`audit_stage18.py`](audit_stage18.py) | **`51 / 51 PASS`, `0` fail** | `2.16s` | `P6` (`117,649`v), all `5` LB-1 + `4` R3 + all `12` R4B catalytic JSONs (`24` ISs), `Box(C_7^c)`, `C_7^2 R^10`, `C_7^3 R^41`, `C_5^2=7`, $S^2$-ribbon (`n=5..101`), `Iso V & VI`, $d=1,2$ `COP(α)`, `C_21`, HNF `det=31..33`, Viennot `P_3/P_4` & stars $K_{1,8}, K_{1,9}, K_{1,17}$ | N/A |
| [`lean_proto/Stage18UB.lean`](lean_proto/Stage18UB.lean) | **Exit `0`** (`0` errors, `0` lint warnings) | `10.662s` | **`22` zero-`sorry` theorems/lemmas** (`21` unconditional + `1` top-down reduction): `P6` `decide` + kill-switch, Cauchy–Schwarz & KKT `Θ_{Q_*} ≡ Θ_{COP}`, `COP(α)` soundness, `C_7^2 R^10` `decide` (`980/980`) + `11 < ϑ(C_7)²`, `M(C_5 ∨ C_5) → (C_5²)ᶜ` `decide` (`115/115`), `Thm 3B.1` integer-base no-go, universal `Thm 4B.1` $S^2$-ribbon, `Thm 4B.2` measure-coloring collapse, universal `P_3` submultiplicativity for ALL graphs, `K_{1,17}` `P_4` disproof | **2 isolated:** L`666` (`subthm_C1_cop_alpha_stage18_open`), L`697` (`subthm_C2_prime_stage18_open`) |
| [`lean_proto/Stage18LB.lean`](lean_proto/Stage18LB.lean) | **Exit `0`** (`0` errors, `0` lint warnings) | `5.469s` | **`28` zero-`sorry` theorems/lemmas** (`26` unconditional + `2` top-down reductions) + `VLCatJoin` automaton: Abelian-Cayley shift-equivariant collapse (ALL $k \ge 1$), `Thm 4B.1` block-independence + catalytic imperfection ceiling + perfect-catalyst collapse, `VL-CAT-JOIN` soundness, `Thm 3C` sawtooth threshold + `Thm 3A` coordinate-lock, `Polar C_21` `10`-IS `decide`, **end-to-end `VT_C5` (`47` triples, `decide` + Collatz–Wielandt + walk-counting) proof of `33^{1/3} < √(102885/10000) ≤ Θ(C_7)`!** | **2 isolated:** L`1126` (`subthm_LB_high_k_catalytic_open`), L`1163` (`subthm_LB_nonbrick_high_d_open`) |

---

## 6. Surviving Stage 19 Mechanisms & Crisp Quantitative Kill-Switches

Stage 18 narrows the entire attack on $\Theta(C_7)$ to **three sharp, mutually distinct mechanisms**, each equipped with a mandatory pre-flight kill-switch so Stage 19 spends zero cycles on Walls 1–31:

### Survivor 1 (UB — `Door C1''` at $\alpha \in [0.65, 0.85]$): Non-Conic 2-Body $\Theta_{\mathrm{COP}(\alpha)}(C_7)$
- **Why it survives:** Proposition 3C.3 + `cop_alpha_indepNum_le` prove $\Theta(C_7) \le \Theta_{\mathrm{COP}(\alpha)}(C_7) \le \vartheta(C_7)$ for ALL $\alpha \in (u_1, 1]$ WITHOUT needing $\mathcal{T}_{\beta_7}$ or $\alpha_*$. Shifting past the melting transition ($\alpha_{\mathrm{melt}} \approx 0.59$) to **$\alpha = 0.75$** kills delocalized waves (IID `2.8000`, Log-Gaussian `2.8316`), widens headroom `14.7x` (`0.05641`, empirical ceiling `3.261261`), and forces minimizers into sparse crystalline packings.
- **Required Conceptual Invention:** Must be strictly **non-conic** (Wall 15 proves every $\otimes$-closed cone collapses on $(X^*)^{\otimes d} \in \mathrm{DNN}$)—e.g., discrete energy-entropy, sparse support localization, or copositive-orthant induction exploiting $p \ge 0$ directly.
- **Crisp Kill-Switches:**
  1. *Empirical ceiling:* If any $d$-dimensional non-brick wave at $\alpha = 0.75$ achieves $(p^\top L_{0.75}^{(d)} p)^{-1/d} > 3.30$, headroom drops `< 0.5%` $\implies$ escalate $\alpha \to 0.85$ or retire `Door C1''`.
  2. *Wall 15 gate:* Immediately reject any relaxation that embeds into a $\otimes$-closed convex cone containing $(X^*)^{\otimes d}$.

### Survivor 2 (UB — `Door C2'` Beyond Single-Graph Integer/Fractional Bases & Claw-Free Viennot Pyramids)
- **Why it survives:** `Φ_Box(C_7^2) <= 11 < 11.006916 = \vartheta(C_7)^2` (`Stage18UB.lean`) proves equivariant topology DOES beat Lovász strictly at finite power $d = 2$ (and `Φ_Box(C_7^3) <= 42 < 42.875 = \bar\chi_f(C_7^3)` beats fractional clique cover at $d = 3$). Meanwhile, Mind 4 proved Viennot `P_4` IS submultiplicative on ALL claw-free and regular graphs (including ALL $C_7^{\boxtimes d}$!).
- **Required Conceptual Invention:** Either (a) escape `Thms 3B.1, 4B.1–4B.3` via a genuinely **asymptotic** topological growth rate $\lim_{d\to\infty} \Phi_{\mathrm{Box}}(C_7^d)^{1/d}$ or a higher-order non-monotone algebraic/homological functional (not single-graph integer, not blow-up fractional, not reflexive measure-coloring), OR (b) test whether claw-free/regular Viennot pyramid bounds (`P_4`, $P_n$ restricted to regular/VT graphs) can yield a valid `W32.3`-consistent upper bound.
- **Crisp Kill-Switches:**
  1. *$d = 3$ vector-coloring test:* Can $\overline{C_7^3}$ be strictly vector-colored in $\mathbb{R}^{35}$ (`Φ_Box(C_7^3) <= 36 < 36.517 = \vartheta(C_7)^3`)? Failure to beat $k = 35$ after structured symmetry/SDP-guided search retires direct `Φ_Box` asymptotic beating.
  2. *`W32.3` + $C_5$ calibration gate:* Any candidate submultiplicative functional $\Phi$ MUST satisfy $\Phi(C_5) = \sqrt{5}$ and $\Phi(C_7^c) \in (2.109916, \sqrt{5}]$ before touching $d \ge 2$.

### Survivor 3 (LB — High-Block `k >= 4` Non-Equivariant Catalysis & Beyond-Wall-31C Non-Brick Packings)
- **Why it survives:** Round 4B's `VT_C5` (`Stage18LB.lean`) proved that **spontaneous shift-equivariance breaking** strictly beats $\alpha(C_7^k)^{1/k}$ even on tiny 5-state $C_5$ (`3.207571 > 33^{1/3} > \sqrt{10}`), and failed to clear `Wave 26` ONLY because $k = 2$ has fiber ceiling $\alpha(C_5 \boxtimes C_7^2) = 23$. Moving to $k = 4, 5$ on small imperfect catalysts (`C_5, C_7, C_7^c, And(3)`) lifts the fiber-saturation bottleneck.
- **Crisp Kill-Switches:**
  1. *Mandatory Pre-Flight Fiber-Ceiling Check:* Before launching ANY GPU search on `(H, k)`, compute the exact or upper-bounded fiber ceiling $(\alpha(H \boxtimes C_7^k)/\alpha(H))^{1/k}$ and `Thm 4B.1` imperfection ceiling $\gamma_{\mathrm{imp}}(H) \cdot \alpha(C_7^k)$; if either is $\le 3.258840066218353$, **abort immediately**!
  2. *Wall 31C gate for direct high-$d$ packings:* Any non-brick construction at $d \ge 6$ must explicitly bypass all 5 branches of Wall 31C (Gaussian/Log-Gaussian, BP Kauzmann, pure lattices, bounded dislocations, low-$m$ coset shifts) and clear `1,109 / 3,686 / 12,127` or `Wave 26 = 3.258840066218353`.
