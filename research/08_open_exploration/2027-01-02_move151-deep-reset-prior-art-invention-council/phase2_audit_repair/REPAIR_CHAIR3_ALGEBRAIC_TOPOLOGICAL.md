# Move 151 · Phase 2B · Chair 3 (`algebraic-topological`) — Constructive Repair, Hybridization, & Honest Burials (`H1`, `H3`, `H6`, plus `H2` Handoff)

**Author:** Chair 3 (`algebraic-topological`) · **Date:** 2027-01-02 · **Base:** `HEAD f78da16d7` (Move 150)  
**Inputs audited:** `phase2_audit_repair/AUDIT_A_ADVERSARIAL_KILL_AND_REPAIR_OPUS55.md` (`#25`), `phase2_audit_repair/00_OPUS55_CALIBRATION_AND_TRAPS.md` (`#15`), `phase1_inventions/CHAIR3_ALGEBRAIC_TOPOLOGICAL.md` (`#20`), and Phase 2B brief (`#27`).  
**Corridor (UNCHANGED):** `3.258840066218353` (Lean 4) `< 3.258858884021` (Ocean) `< Θ(C_7) ≤ ϑ(C_7) = 3.3176672073940954`. Both `<` and `=` remain **open**.  
**Rigor tags:** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`. All sanity checks in this session ran strictly single-threaded (`OMP_NUM_THREADS=1`, `python3 -B -W error`).

---

## Executive Disposition Table (`H1`, `H3`, `H6`, Retired & Handed-Off Legs)

| Target | Source | Phase 2B Verdict | Exact Disposition & New Proved Results | Phase 3 Action (`synthesizer-verifier`) |
|---|---|---|---|---|
| **`H1`** | `P3.1` (repaired) | **`REPAIRED`** | Accepted `L8` kill of `KT-3.1B` (`192v` is necessary only) & finite-LP non-asymptoticity. Rebuilt around: (a) exact lift audit of Step 12 $\mathbb{F}_{16}$ witnesses (`c5_star8_f16_witness.json` `n=8, r=365` & `verify_c5_star8_f16.py` `n=6, r=87`) to $\mathbb{Q}(\zeta_5)/\mathbb{F}_7/\mathbb{F}_3$; (b) **new 6-line elementary proof (`Thm H1.1`, `proved`)** of the unconditional char-$\neq 2$ Non-Fano linear rank inequality calibrated on $F_7$ (`margin = -1` over $\mathbb{F}_2$) vs $F_7^-$ (`margin = 0` over $\mathbb{F}_3, \mathbb{F}_7, \mathbb{Q}$); (c) honest full-`2,401v` $n=4, r \le 19$ falsification test | **RUN `KT-H1` (Rank 1 priority — decisive Crack 2A kill-test)** |
| **`H3`** | `P3.2-A` (repaired) | **`REPAIRED`** | Accepted Opus 5.5's split & fixed `C_5` soundness wording. Placed Opus 5.5's **cheap Gate-1 `W32.3` kill-switch on $\overline{C_7}$ STRICTLY FIRST**, proving `Prop H3.1` (`proved`: on $\overline{C_7}$, any non-rank-1 $d=2$ edge block forces $F^{\theta_{\mathrm{unif}}} \ge 1+\sqrt{2} = 2.4142 > \bar\vartheta_7$), while leaving all-rank-1 $d=2$ edges + $K_3$ interiors + non-uniform $\theta$ open for instant falsification | **RUN `KT-H3` (Strict sequential gate: $\overline{C_7} \to G_{27} \to C_5 \to C_7^{\boxtimes 2}$; halt on first kill)** |
| **`H6`** | `P3.3` (Branch 1) | **`BURIED` (by exact proof)** | Accepted all 3 Opus 5.5 kills of `P3.3` (HDX restatement, backwards Cheeger claim, finite `alpha_lift`). Answered Opus 5.5's exact challenge by **proving two elementary theorems**: **`Thm H6.1`** ($\boxtimes$-closure of global height-liftability) and **`Thm H6.2`** (**$\Theta_{\mathrm{lift}}(C_7) \equiv \Theta(C_7)$ identically** via `T_MDS(I_n, L)` as $L \to \infty$!). Proving $\Theta_{\mathrm{lift}} < \vartheta_7$ is logically identical to $\Theta < \vartheta_7$ itself, NOT a sub-theorem | **ZERO Phase 3 compute** (optional 1-second verification of `T_MDS(I_10, L=2)` `max_box_occ == 1` only) |
| **`P3.2-B`** | `Opus Thm A` `[6,85]` | **`RETIRED / DEFERRED`** | Accepted Opus 5.5's ruling: neither $\le 175$ nor $\ge 176$ on $C_5^4 \boxtimes G_{27}$ directly moves $\Theta(C_7)$ (Seam S3 test-suite recalibration only) | **NONE** |
| **`P3.2-C`** | Fritz `Thm BD` + `R12` | **`HANDED OFF → H2` (Chair 5)** | Cleanly merged into Chair 5's `H2`, with a crisp algebraic handoff note (§4 below) surfacing Seat $\omega$'s exact closure of `Gmix`, strict-complementarity degeneracy criterion, symmetric `42v` $\vartheta$-core $D_{0..5}$, and `G_27` negative control | **Merged into Chair 5's `KT-H2`** |

---

## 1. Repair of `H1` (`P3.1` Repaired — Decisive Crack 2A Lift Audit) — **VERDICT: `REPAIRED`**

### 1.1 Explicit Acceptance of Opus 5.5 Kills (Zero Excuses)
1. **`L8` kill of `KT-3.1B` (`proved`):** By Move 144 `Thm 144.1`, $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*4}) \le 19 \implies \mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*2}[\overline{K_4}]) = 19$ is **necessary only, not sufficient**. Finding a rank-19 solution on the `192v` (`H_min^{(19/4)}[K_4]`) or `196v` (`\overline{C_7}^{*2}[\overline{K_4}]`) subgraph falsifies nothing, and proving UNSAT there yields only a finite-$n$ lower bound ($n=4: r \ge 20$), which carries **zero asymptotic weight** because $\rho_{\mathbb{F}} = \inf_n \mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*n})^{1/n}$. **`KT-3.1B` on `192v`/`196v` is retracted.**
2. **Finite LP lower bounds:** Any LP lower bound on $\overline{C_7}^{*2}$ (even with char-$\neq 2$ Non-Fano cuts) is a finite-$n$ lower bound and cannot bound $\rho_{\mathbb{F}}$ asymptotically (`14/3` cannot tensorize since $7/3 > 2.148004 \ge \rho_{\mathbb{F}}$). In `H1`, our char-$\neq 2$ matroid inequality is repurposed strictly as a **diagnostic separator on the actual char-2 break witnesses** (explaining *why* Step 12's `87` and `365` breaks are char-2 phenomena), NOT as a finite-$n$ LP lower bound!
3. **Naming/sign swap risk on Non-Fano:** Addressed directly by proving and calibrating the exact char-$\neq 2$ inequality below (`Thm H1.1`).

### 1.2 Disk-Verified Step 12 $\mathbb{F}_{16}$ Witness Inventory
Directly verified on disk in `research/06_socratic_steps/socratic_step12_triad/track_a/`:
1. **`n = 8, r = 365 < 392.755 = \bar\vartheta_7^8` (rate `2.090675 < 2.109916`):**
   - Exact witness JSON: [`research/06_socratic_steps/socratic_step12_triad/track_a/c5_star8_f16_witness.json`](../../06_socratic_steps/socratic_step12_triad/track_a/c5_star8_f16_witness.json) (`weight: 365`, `field: GF(16)`, `poly: x^4+x+1`, `zeta: 8`, `365` explicit pairs `(a in Z_5^8, c in GF(16))`, independently verified on all $3^8 = 6{,}561$ points of $\{-1,0,1\}^8$ by [`verify_c5_star8_f16.py`](../../06_socratic_steps/socratic_step12_triad/track_a/verify_c5_star8_f16.py)#L210-L234; pulled back to $\overline{C_7}^{*8}$ via $C_7 \to C_5$).
2. **`n = 6, r = 87 < 88.221 = \bar\vartheta_7^6` (rate `2.105005 < 2.109916`):**
   - Constructed by the exact 5-atom $\mathbb{F}_3^3$ model in [`verify_c5_star8_f16.py`](../../06_socratic_steps/socratic_step12_triad/track_a/verify_c5_star8_f16.py)#L15-L115 (pure `numpy`, **zero `ortools` required** — note [`solve_5atom_f3_exact.py`](../../06_socratic_steps/socratic_step12_triad/track_a/solve_5atom_f3_exact.py) uses `ortools`, which is absent locally, whereas `verify_c5_star8_f16.py`'s `build_5atom_matrix(m=3)` builds the tiny `27 × 125` GF(4) matrix directly and its pure-`numpy` basis-exchange loop `search_m4_deep` adapted to `m=3` finds the exact `87`-term $\mathbb{Z}_5^6$ $\mathbb{F}_{16}$-circulant in `< 0.2s`!).
3. **Why Step 12 worked in char 2:** Both `n=6 (87)` and `n=8 (365)` are circulant character sums $\sum_{a \in S} c_a \zeta_5^{\langle a, x \rangle}$ over $\mathbb{F}_{16}$ built from the 2D block atoms $G_1(y) = \omega^2(1 + T_a(y))$ and $G_2(y) = \omega(1 + T_a^2(y))$ (`crack_f16_21_87_exact.py#L9-L26`), which critically exploit the **characteristic-2 identities** $1 + \omega + \omega^2 = 0$ and $\omega + \omega^2 = 1$ in $\mathbb{F}_4 \subset \mathbb{F}_{16}$.

### 1.3 New Proved Calibration Lemma — Exact Char-$\neq 2$ Linear Rank Inequality (`Thm H1.1`, `proved`)

To eliminate any naming or sign-swap risk before touching $\overline{C_7}^{*n}$, we prove from first principles an unconditional 7-subspace linear rank inequality valid over **every** field $\mathbb{F}$ of $\mathrm{char}(\mathbb{F}) \neq 2$ and strictly **violated** by the Fano matroid $F_7$ over $\mathbb{F}_2$:

> **Theorem `H1.1` (Exact Unconditional Char-$\neq 2$ Non-Fano Rank Inequality — `proved`):**
> Let $A, B, C, D, E, F, G$ be arbitrary subspaces of a finite-dimensional vector space $V$ over any field $\mathbb{F}$ with $\mathrm{char}(\mathbb{F}) \neq 2$, and write $r(X_1, \dots, X_k) := \dim_{\mathbb{F}}(X_1 + \dots + X_k)$. Then:
> $$\begin{aligned}
> r(D,E,F,G) - r(D,E,F) \;\le\; &\big[r(A,F,G) - r(A,F)\big] + \big[r(B,E,G) - r(B,E)\big] + \big[r(C,D,G) - r(C,D)\big] \\
> &+ \big[r(A,B,D) - r(A,B)\big] + \big[r(A,C,E) - r(A,C)\big] + \big[r(B,C,F) - r(B,C)\big] \\
> &+ 2\big[r(A) + r(B) + r(C) - r(A,B,C)\big].
> \end{aligned}$$
> **Proof (6 lines):**
> 1. Set $G_0 := G \cap (A+F) \cap (B+E) \cap (C+D)$. Then $\dim(G/G_0) \le [r(A,F,G)-r(A,F)] + [r(B,E,G)-r(B,E)] + [r(C,D,G)-r(C,D)]$.
> 2. Set $D_0 := D \cap (A+B)$, $E_0 := E \cap (A+C)$, $F_0 := F \cap (B+C)$, and $G_1 := G \cap (A+F_0) \cap (B+E_0) \cap (C+D_0)$. The map $G_0 \to \frac{A+F}{A+F_0} \oplus \frac{B+E}{B+E_0} \oplus \frac{C+D}{C+D_0}$ has kernel $G_1$, so $\dim(G_0/G_1) \le \dim(F/F_0) + \dim(E/E_0) + \dim(D/D_0) = [r(B,C,F)-r(B,C)] + [r(A,C,E)-r(A,C)] + [r(A,B,D)-r(A,B)]$.
> 3. Let $K := \ker(\psi: A \oplus B \oplus C \to A+B+C)$, with $\dim(K) = r(A)+r(B)+r(C)-r(A,B,C)$ and coordinate projections $\pi_B: K \to B$, $\pi_C: K \to C$.
> 4. For any $g \in G_1$, write $g = u_a + f_b + f_c = v_b + e_a + e_c = w_c + d_a + d_b$ where $d := d_a+d_b \in D_0$, $e := e_a+e_c \in E_0$, $f := f_b+f_c \in F_0$. Then $k_1 := (u_a-e_a,\, f_b-v_b,\, f_c-e_c) \in K$ and $k_2 := (u_a-d_a,\, f_b-d_b,\, f_c-w_c) \in K$.
> 5. Compute $2g - (d+e+f) = (u_a-d_a) + (u_a-e_a) + (f_b-d_b) + (f_c-e_c) = -\pi_C(k_2) - \pi_B(k_1) \in \pi_B(K) + \pi_C(K)$ (using $u_a-d_a+f_b-d_b = -(f_c-w_c)$ from $k_2 \in K$ and $u_a-e_a+f_c-e_c = -(f_b-v_b)$ from $k_1 \in K$).
> 6. Since $\mathrm{char}(\mathbb{F}) \neq 2$, the map $\Phi: G_1 \to V/(D_0+E_0+F_0)$ sending $g \mapsto 2g \bmod (D_0+E_0+F_0)$ has $\ker(\Phi) = G_1 \cap (D_0+E_0+F_0)$ and $\mathrm{im}(\Phi) \subseteq (\pi_B(K)+\pi_C(K)+D_0+E_0+F_0)/(D_0+E_0+F_0)$, so $\dim(G_1/(G_1\cap(D_0+E_0+F_0))) \le \dim(\pi_B(K)) + \dim(\pi_C(K)) \le 2\dim(K)$. Summing Steps 1, 2, 6 completes the proof. $\square$

- **Exact Session Calibration (`computer-assisted (exact)` on `F_7` / `F_7^-` + `numerical` stress test):**
  - On standard 7-point configuration $A=e_1, B=e_2, C=e_3, D=e_1+e_2, E=e_1+e_3, F=e_2+e_3, G=e_1+e_2+e_3$:
    - **Over $\mathbb{F}_2$ (Fano $F_7$):** $\mathrm{LHS} = 3 - 2 = 1$, $\mathrm{RHS} = 0 \implies$ **exact violation `margin = -1`!**
    - **Over $\mathbb{F}_3, \mathbb{F}_7, \mathbb{Q}$ (Non-Fano $F_7^-$):** $\mathrm{LHS} = 3 - 3 = 0$, $\mathrm{RHS} = 0 \implies$ **tight satisfaction `margin = 0`!**
  - Adversarial exact-$G_1$ stress test (`1,500` random multi-dimensional subspace configurations over $\mathbb{F}_3$ and `2,000` over $\mathbb{F}_7$): `min_margin == 0` (`0` violations).

### 1.4 Exact Redesigned Phase 3 Kill-Test Spec (`KT-H1` — Standalone Python/C99, Local Toolchain)

Everything runs single-threaded (`OMP_NUM_THREADS=1`, `-B -W error`, dense $N \le 500$, using ONLY `numpy`, `fractions`, `highspy`, `clang -O3`):

1. **`KT-H1a` (Primary Decisive Kill-Test — Step 12 `F_16` `n=6 (87)` & `n=8 (365)` Lift Audit to $\mathbb{Q}(\zeta_5)$, $\mathbb{F}_7$, $\mathbb{F}_3$):**
   - **Inputs:** `c5_star8_f16_witness.json` (`n=8`, `|S|=365`) + `n=6` (`|S|=87`) reconstructed via `verify_c5_star8_f16.py`'s pure-`numpy` `m=3` 5-atom GF(4) solver + calibration control `n=4` (`|S|=21`).
   - **Check 1 (Exact Circulant Frequency-Support Lift — `< 3s`):** For each support $S \subset \mathbb{Z}_5^n$ (`n=4,6,8`), form the exact character Vandermonde matrix $V(S)_{x, a} = \zeta_5^{\langle a, x \rangle}$ for $x \in \{-1, 0, 1\}^n$ (`81×21`, `729×87`, `6561×365`). Solve the exact linear system $V(S) c = e_0$ over:
     - **Generic char 0 primes** $p \in \{11, 31, 41, 61\}$ (where $5 \mid (p-1)$, so $\zeta_5 \in \mathbb{F}_p$ directly — zero extension arithmetic needed; any solution lifts via CRT/Hensel to $\mathbb{Q}(\zeta_5)$!),
     - **Char 3:** $\mathbb{F}_{81} = \mathbb{F}_3[\zeta_5]/(\Phi_5(\zeta_5))$ (4D degree-4 polynomial arithmetic mod 3),
     - **Char 7 (ramified `Idea A` prime):** $\mathbb{F}_{2401} = \mathbb{F}_7[\zeta_5]/(\Phi_5(\zeta_5))$ (degree-4 arithmetic mod 7).
     - Record: (i) exact feasibility of $V(S) c = e_0$ in every characteristic; (ii) exact rank drop $\mathrm{rk}_{\mathbb{F}_p}(V(S))$ vs $\mathrm{rk}_{\mathbb{F}_{16}}(V(S))$; (iii) at `n=4` (`21`) and `n=6` (`87`), compute exact integer minor GCDs over $\mathbb{Z}[\zeta_5]$ (using CRT across $p \in \{11, 31, 41, 61\}$ + exact `Fraction` on a minimal infeasible row subset of size `<= 88`) to identify the exact obstruction primes (`2`, `5`, `7`?).
   - **Check 2 (Expanded-Support Circulant Search on `n=6` near `87..88`):** Test whether adding 1–2 extra frequencies to $S_{87}$ or searching the 5-atom $\mathbb{F}_3^3$ basis over $\mathbb{F}_{11}$ / $\mathbb{F}_{2401}$ / $\mathbb{F}_{81}$ achieves rank $\le 88 < 88.221 = \bar\vartheta_7^6$!
   - **DECISIVE FALSIFIER:** Any verified fitting in char $p \in \{0, 3, 7\}$ with $\mathrm{rk}/b \le \lfloor \bar\vartheta_7^n \rfloor$ (`n=6: <= 88`, `n=8: <= 392`) **PERMANENTLY KILLS `Crack 2A` in characteristic $p$!**
2. **`KT-H1b` (Calibration & Fano-Violation Diagnostic of `Thm H1.1`):**
   - Independently re-verify `Thm H1.1` on $F_7$ over $\mathbb{F}_2$ (`margin = -1`) and $F_7^-$ over $\mathbb{F}_3, \mathbb{F}_7, \mathbb{Q}$ (`margin = 0`).
   - Map `n=4 (21)` and `n=6 (87)` Step 12 $\mathbb{F}_{16}$ witnesses via `Ω-2` (restriction of scalars $\mathbb{F}_{16}/\mathbb{F}_2$) to their exact 4-fold $\mathbb{F}_2$ vector representations and sample 7-subspace tuples to verify directly whether Step 12's char-2 break realizes a `Thm H1.1`-violating Fano configuration inside its row space (diagnostic only; does not bound $\Theta$ asymptotically).
3. **`KT-H1c` (Honest Full-Graph `2,401v` `n=4, r <= 19` Falsification Search over $\mathbb{F}_{29}/\mathbb{Q}$ and $\mathbb{F}_7$):**
   - Strictly targeting **full-graph** $\overline{C_7}^{*4}$ (`2,401` vertices — NOT stopping at the `192v`/`196v` subgraph!) using structured non-circulant ansätze: (i) $C_7^{\boxtimes 2} \to H$ block-quotient lifts and $D_7$-coset / 2-block-circulant extensions of rank-19 `47v` cores (`H_min^{(14/3)}`) into all `2,401` vertices over $\mathbb{F}_7$ and $\mathbb{F}_{29}$ (lifting any $\mathbb{F}_{29}$ hit to $\mathbb{Q}$ via exact rational/multi-prime verification); (ii) completing `seat_omega` §1.5's exact $\mathbb{F}_7$ circulant minrank at $n=2$ (diagnostic comparison against generic `7` and $\mathbb{F}_8$ `6`).
   - **Honest Framing of `L3.1-Lift`:** If `KT-H1a` and `KT-H1c` find NO lift (`Crack 2A` survives), that outcome is **diagnostic only** — proving $\Theta(C_7) < \vartheta(C_7)$ via `Crack 2A` still requires an **all-$n$ non-product rigidity theorem** placing $\rho_{\mathbb{F}} \in (2.109916, 2.148004]$ (a `1.8%` window) that fails in char 2 and fails for border-rank, which remains matrix-rigidity-hard (`seat_omega` Idea C).

---

## 2. Repair of `H3` (`P3.2-A` Repaired — $m=2$ `Class U` 4-Tensor Spectral Point) — **VERDICT: `REPAIRED`**

### 2.1 Explicit Acceptance of Opus 5.5 Split & Corrections
1. **Clean split:**
   - **`P3.2-B` (`Opus Thm A` `[6,85]` on $C_5^4 \boxtimes G_{27}$):** **RETIRED / DEFERRED** — neither outcome moves $\Theta(C_7)$ directly.
   - **`P3.2-C` (Fritz `Thm BD` + `R12` two-gadget cores):** **HANDED OFF to Chair 5 (`H2`)** (exact algebraic handoff note in §4 below).
2. **Gate 2 wording fix:** Move 111's $F^{\theta_{\mathrm{unif}}}(T) \ge 2.2566 > \sqrt{5}$ on $C_5$ (`>= 5.2426 > 5` on $C_5^{\boxtimes 2}$) establishes **soundness**, NOT tightness — and under Gate 1's refined `W32.3` window, $\Phi_\theta(C_5) > \sqrt{5}$ simply puts the upper cap of $\Phi_\theta(\overline{C_7})$ at $\min(\Phi_\theta(C_5), 7/3) = 7/3$ (so $\Phi_\theta(\overline{C_7})$ must lie in $(2.109916, 7/3]$).
3. **Opus 5.5's Cheap Gate-1 Kill-Switch on $\overline{C_7}$ Placed STRICTLY FIRST (`proved`, elementary):**
   Since clique-fitting 4-tensors are $\boxtimes$-closed and $\alpha(C_7 \boxtimes \overline{C_7}) = 7$, for ANY $\theta \in \Delta_3$ and ANY explicit clique-fitting 4-tensor $T'$ on $\overline{C_7}$:
   $$\Phi_\theta(C_7) \cdot F^\theta(T') \;\ge\; 7 \quad \Longrightarrow \quad \text{if } F^\theta(T') \le \bar\vartheta_7 = 2.109916264,\ \text{then } \Phi_\theta(C_7) \ge \vartheta(C_7) \text{ for ALL } m \ge 1!$$
   Testing $\overline{C_7}$ (`7` vertices, `7` triangles $\{i, i+2, i+4\} \pmod 7$) **BEFORE** touching $G_{27}$ or $C_7^{\boxtimes 2}$ can kill an entire $\theta$-slice in milliseconds!

### 2.2 Partial Analytical Anchor on $\overline{C_7}$ (`Prop H3.1`, `proved` — Pinpointing the Exact Open Threat)
Before Phase 3 executes `KT-H3`, we narrow where a $\overline{C_7}$ kill-witness $F^\theta(T') \le 2.109916$ could possibly hide:

> **Proposition `H3.1` (Partial $\overline{C_7}$ Floor at $\theta_{\mathrm{unif}}$ — `proved`):**
> In $\overline{C_7}$, every distance-2 edge $e = \{i, i+2\}$ admits an isolated vertex $i+1$ forming an induced $K_2 \sqcup K_1$, whereas no distance-3 edge $\{i, i+3\}$ does (verified exhaustively). Consequently, for every clique-fitting 4-tensor $T'$ on $\overline{C_7}$:
> 1. Every mode flattening rank satisfies $r_j(T') \ge \mathrm{minrk}_{\mathbb{C}}(\overline{C_7}) = 3$ (via the diagonal-slice fitting matrix $A_{u,v} = T'_{u,v,v,v}$).
> 2. By Move 111 `Proposition 1` (`Lemma E`), $F^\theta(T') \ge 1 + \max_{e \in E_{d=2}(\overline{C_7})} F^\theta(\widetilde{T}'_e)$. Therefore, at $\theta_{\mathrm{unif}} = (1/4,1/4,1/4,1/4)$, if **any** distance-2 edge block $\widetilde{T}'_{\{i,i+2\}}$ has rank $\ge 2$, the 4-qubit EPR floor forces **$F^{\theta_{\mathrm{unif}}}(T') \ge 1 + \sqrt{2} = 2.414214 > 7/3 > \bar\vartheta_7$** (likewise, any overlapping rank-1 triangle cover such as $\{0,2,4\} \cup \{2,4,6\}$ forces $\widetilde{T}'_{\{0,2\}} \cong \langle 2 \rangle_4 \implies F^{\theta_{\mathrm{unif}}} \ge 3.0$, and the symmetric circulant triangle cover $\frac{1}{3}\sum_i (e_i+e_{i+2}+e_{i+4})^{\otimes 4}$ has all 7 DFT modes nonzero `|tri_hat| >= 0.555`, so `Lemma K` forces $F^\theta = 7.0$ for all $\theta$).
> 3. **Exact open $\overline{C_7}$ kill-surface to test in `KT-H3` Step 1:** (a) at $\theta_{\mathrm{unif}}$, clique-fitting 4-tensors on $\overline{C_7}$ where **ALL 7 distance-2 edge restrictions $\widetilde{T}'_{\{i, i+2\}}$ have rank 1** (so $1 + 1 = 2 < 2.1099$) while using **free $K_3$-triangle interior entries** ($T'_{i,i+2,i+4,a}$ — invisible to 2-vertex restrictions!) and **free distance-3 edge blocks** $\{i, i+3\}$; AND (b) **non-uniform $\theta \in \Delta_3$** (where an EPR edge block has $F^\theta = 2^{\theta_a + \theta_b} \ll \sqrt{2}$).

### 2.3 Exact Redesigned Phase 3 Kill-Test Spec (`KT-H3` — Strict Order $\overline{C_7} \to G_{27} \to C_5 \to C_7^{\boxtimes 2}$)

All runs single-threaded (`threads=1`, `-B -W error`, sparse clique iteration so dense matrices stay $\le 49 \times 49 \ll 500$):

1. **Step 1 — Cheap Gate-1 Kill-Switch on $\overline{C_7}$ (`7v`, `7` triangles, `14` edges) — RUN FIRST:**
   - Parameterize two families of clique-fitting 4-tensors $T'$ on $\overline{C_7}$:
     - *Family 1A (Exact `Prop H3.1` threat surface):* Enforce rank-1 on all 7 distance-2 edges $\{i, i+2\}$ (`T'|_{{i,i+2}^4} = \bigotimes_{m=0}^3 (e_i + \alpha_{i,m} e_{i+2})$ with $\prod_m \alpha_{i,m} = 1$), with free complex/real entries on the `7` distance-3 edges $\{i, i+3\}$ and `7` triangle interiors $\{i, i+2, i+4\}$.
     - *Family 1B (Unconstrained clique-fitting 4-tensors on $\overline{C_7}$)* across both $\theta_{\mathrm{unif}}$ and a non-uniform $\theta$-grid (e.g., `(0.40, 0.20, 0.20, 0.20)`, `(0.45, 0.45, 0.05, 0.05)`, `(0.34, 0.33, 0.33, 0.00)`).
   - For each candidate $T'$, run fast sparse BFGOWW Sinkhorn–Kempf–Ness scaling (finding $g \in \mathrm{GL}_7^4$ pushing $g \cdot T'$ toward a sparse monomial degeneration!) and certify an **EXACT algebraic upper bound** via Strassen's support functional $\zeta^\theta(g \cdot T')$ (`highspy` LP in exact `Fraction` post-verification — note: $\zeta^\theta(g \cdot T') \ge F^\theta(T')$ is exact, whereas single-$g$ marginal entropy $2^{\sum \theta_j H(\rho_j(g\cdot T'))}$ is a *lower* bound on $F^\theta$!).
   - **HARD KILL RULE:** If ANY verified $T'$ achieves $\zeta^\theta(g \cdot T') \le 2.109916264$ on $\overline{C_7}$, **that $\theta$ is DEAD immediately**! Do NOT proceed to Step 2 for any killed $\theta$.
2. **Step 2 — Gate-3 Positive Control on $G_{27}$ (`27v`, `9 K_3` spread window `[6.6569, 9)`) — RUN SECOND (only on $\theta$ surviving Step 1):**
   - Construct non-circulant clique-fitting 4-tensors on $G_{27}$ supported on its `45` triangles (`9 K_3` spread = `27` RED rank-1 edges + `(1,1,2,2)` / $W_4$-entangled non-spread edges from Move 111 §1.3).
   - Run sparse-clique BFGOWW scaling (`27 × 27` mode marginals, `< 1ms`/iter!) + exact `highspy` / `Fraction` support-functional LP $\zeta^\theta(g \cdot T)$.
   - **CREDIBILITY KILL RULE:** If $\zeta^\theta(g \cdot T)$ fails to beat `9.0 = \vartheta(G_{27})` across the `9 K_3` spread family (or if Kempf–Ness shows $\mathrm{SL}_{27}^4$-semistability holds globally), **halt and report `H3` failed Gate-3 positive control**!
3. **Step 3 — Gate-2 Soundness Control on $C_5$ & $C_5^{\boxtimes 2}$ — RUN THIRD:**
   - Verify the exact same code returns $\zeta^\theta \ge \sqrt{5}$ on $C_5$ (`>= 5.0` on $C_5^{\boxtimes 2}$), catching any soundness bug in the support-functional LP before touching $C_7^{\boxtimes 2}$.
4. **Step 4 — Live Submultiplicative Target on $C_7^{\boxtimes 2}$ (`49v`, `49` $K_4$-cliques, $\le 28$ BLUE edges `[10.6569, 11.0069)`) — RUN FOURTH (only if Steps 1–3 pass):**
   - Optimize non-circulant $K_4$-clique-fitting 4-tensors on $C_7^{\boxtimes 2}$ ($\le 28$ BLUE axis edges, breaking `Lemma K` circulant semistability) via BFGOWW scaling + exact `Fraction` support-functional LP $\zeta^\theta(g \cdot T_0)$.
   - **BREAKTHROUGH RULE:** Any single exact `Fraction`-verified $\zeta^\theta(g \cdot T_0) < 11.006916$ unconditionally proves $\Theta(C_7) \le \zeta^\theta(g \cdot T_0)^{1/2} < \vartheta(C_7)$ for all $n$!

---

## 3. Clean Burial of `H6` (`P3.3` Repaired — $\Theta_{\mathrm{lift}}(C_7) < \vartheta_7$) — **VERDICT: `BURIED BY EXACT PROOF`**

### 3.1 Explicit Acceptance of Opus 5.5 Kills of `P3.3`
1. The HDX dichotomy (`L3.3-HDX`) restated $H_2^{\mathrm{fiber}} \ge c$ over all near-optimal codes.
2. The proposed "Cheeger self-repair" ran **backwards**: a small Cheeger cut removes little $\pi_1$ wake mass, so $\sum T_c$ barely drops and $H_2^{\mathrm{fiber}}$ barely rises.
3. Finite `alpha_lift(C_7^3) = 32 < 33` carries zero asymptotic weight for $\Theta_{\mathrm{lift}}(C_7)$.

### 3.2 Two New Elementary Theorems Permanently Burying `H6` (`proved`)

Following Opus 5.5's exact repair instructions (*"First prove $\boxtimes$-closure of global liftability. Then attack with height-gradient isoperimetry... Falsifier: a product-closed family of globally liftable codes with rate $> 3.2589$ (or $\to \vartheta$)"*), we checked $\boxtimes$-closure AND tested whether optimal codes can be lifted globally at $o(n)$ rate cost — and **proved that `H6` is false as a separable sub-theorem because $\Theta_{\mathrm{lift}}(C_7) \equiv \Theta(C_7)$ identically!**

Recall from `Move 113` (`TRACK1_BIANCHI_MEMBRANES_S1.md#L38-L55`): for an independent set $I \subseteq C_7^{\boxtimes n}$ and axis $j \in [n]$, $U_3(j; I) := \{u \in \mathbb{Z}_7^{n-1} : |I \cap \mathrm{box}_j(u)| = 3\}$ carries the unique phase center $\chi_j(u) \in \mathbb{Z}_7$ and minimal-residue connection $\tilde{d}_7(u \to u+e_i) \in \{-3..3\}$. Call $I$ **globally height-liftable** if for every axis $j \in [n]$, there exists an integer function $\tilde{\chi}_j : U_3(j; I) \to \mathbb{Z}$ with $\tilde{\chi}_j(u) \equiv \chi_j(u) \pmod 7$ and $\tilde{\chi}_j(u+e_i) - \tilde{\chi}_j(u) = \tilde{d}_7(u \to u+e_i)$ on every edge of $U_3(j; I)$ (equivalently $w \equiv 0$ and $H^1(U_3(j; I); 7\mathbb{Z}) = 0$ on all $n$ axes). Let $\alpha_{\mathrm{lift}}(C_7^{\boxtimes n})$ be the maximum size of a globally height-liftable independent set in $C_7^{\boxtimes n}$.

> **Theorem `H6.1` ($\boxtimes$-Closure of Global Height-Liftability — `proved`):**
> If $I \subseteq C_7^{\boxtimes n}$ and $J \subseteq C_7^{\boxtimes m}$ are both globally height-liftable, then $I \times J \subseteq C_7^{\boxtimes (n+m)}$ is globally height-liftable. Consequently, $\alpha_{\mathrm{lift}}(C_7^{\boxtimes n})$ is supermultiplicative and $\Theta_{\mathrm{lift}}(C_7) := \lim_{n\to\infty} \alpha_{\mathrm{lift}}(C_7^{\boxtimes n})^{1/n} = \sup_{n \ge 1} \alpha_{\mathrm{lift}}(C_7^{\boxtimes n})^{1/n}$ exists.
>
> **Proof:** Pick any axis $j \in \{1, \dots, n\}$ (the case $j > n$ is symmetric) and any box $u = (u^{(1)}, u^{(2)}) \in \mathbb{Z}_7^{n-1} \times \mathbb{Z}_7^m$. Since $\mathrm{box}_j(u) = \mathrm{box}_j^{(n)}(u^{(1)}) \times C(u^{(2)})$ where $C(u^{(2)}) := \prod_{r=1}^m \{u^{(2)}_r, u^{(2)}_r + 1\}$ is a clique of $C_7^{\boxtimes m}$, we have $|J \cap C(u^{(2)})| \in \{0, 1\}$, and thus
> $$|(I \times J) \cap \mathrm{box}_j(u)| = |I \cap \mathrm{box}_j^{(n)}(u^{(1)})| \cdot |J \cap C(u^{(2)})|.$$
> Hence $u \in U_3(j; I \times J) \iff u^{(1)} \in U_3(j; I)$ AND $|J \cap C(u^{(2)})| = 1$, in which case the $j$-coordinate projection of $(I \times J) \cap \mathrm{box}_j(u)$ equals that of $I \cap \mathrm{box}_j^{(n)}(u^{(1)})$, so $\chi_j^{I \times J}(u^{(1)}, u^{(2)}) = \chi_j^I(u^{(1)})$. Setting $\tilde{\chi}_j^{I \times J}(u^{(1)}, u^{(2)}) := \tilde{\chi}_j^I(u^{(1)}) \in \mathbb{Z}$ gives an exact integer height lift across both $u^{(1)}$-edges (matching $\tilde{d}_7^I$) and $u^{(2)}$-edges (difference $0 = \tilde{d}_7(0)$). $\square$

> **Theorem `H6.2` (Exact Capacity Collapse $\Theta_{\mathrm{lift}}(C_7) \equiv \Theta(C_7)$ — `proved`):**
> For every $n \ge 1$, every independent set $B \subseteq C_7^{\boxtimes n}$ of size $M = |B| \ge 1$, and every integer $L \ge 2$, identify $B$ bijectively with $\mathbb{Z}_M$ and define the MDS distance-2 single-parity-check code (`Move 113` `T_MDS(B, L)`):
> $$\mathcal{C}_{n, L}(B) := \Big\{ (b_1, \dots, b_L) \in B^L \subseteq C_7^{\boxtimes (nL)} \;:\; \sum_{r=1}^L b_r \equiv 0 \pmod M \Big\}.$$
> Then:
> 1. $\mathcal{C}_{n, L}(B)$ is an independent set of $C_7^{\boxtimes (nL)}$ of exact size $M^{L-1}$.
> 2. For **every** axis $j \in \{1, \dots, nL\}$ and **every** box $u \in \mathbb{Z}_7^{nL-1}$, $|\mathcal{C}_{n, L}(B) \cap \mathrm{box}_j(u)| \le 1$. Thus $N_2(j) = N_3(j) = 0$ and **$U_3(j; \mathcal{C}_{n,L}(B)) = \emptyset$ on all $nL$ axes**, so $\mathcal{C}_{n,L}(B)$ is trivially globally height-liftable ($w \equiv 0, H^1 = 0$, empty lift $\tilde{\chi}_j: \emptyset \to \mathbb{Z}$).
> 3. Taking $B = I_n^*$ of size $\alpha(C_7^{\boxtimes n})$ and letting $L \to \infty$ (followed by $n \to \infty$) yields:
>    $$\alpha_{\mathrm{lift}}(C_7^{\boxtimes (nL)})^{1/(nL)} \;\ge\; \big(\alpha(C_7^{\boxtimes n})^{1/n}\big)^{\frac{L-1}{L}} \;\xrightarrow{L \to \infty}\; \alpha(C_7^{\boxtimes n})^{1/n} \quad \Longrightarrow \quad \boxed{\Theta_{\mathrm{lift}}(C_7) \;=\; \Theta(C_7).}$$
>
> **Proof:** (1) $B^L$ is independent in $(C_7^{\boxtimes n})^{\boxtimes L} = C_7^{\boxtimes (nL)}$, so any subset is independent; $(b_1,\dots,b_{L-1}) \in B^{L-1}$ uniquely determines $b_L$. (2) Suppose $\mathbf{b} \neq \mathbf{b}' \in \mathcal{C}_{n,L}(B) \cap \mathrm{box}_j(u)$, where axis $j$ lies in block $r_0 \in [L]$. Because $\sum b_r \equiv \sum b'_r \pmod M$ and $\mathbf{b} \neq \mathbf{b}'$, $\mathbf{b}$ and $\mathbf{b}'$ must differ in at least two blocks, so there exists $r_1 \neq r_0$ with $b_{r_1} \neq b'_{r_1}$ in $B$. Since $B$ is independent in $C_7^{\boxtimes n}$, $b_{r_1} \not\sim b'_{r_1}$ in $C_7^{\boxtimes n}$, so some coordinate $i$ inside block $r_1$ (hence $i \neq j$) satisfies $d_7((b_{r_1})_i, (b'_{r_1})_i) \ge 2$, contradicting $(b_{r_1})_i, (b'_{r_1})_i \in \{u_i, u_i + 1\}$. Thus $|\mathcal{C}_{n,L}(B) \cap \mathrm{box}_j(u)| \le 1$, forcing $U_3(j) = \emptyset$. (3) Immediate from `Thm H6.1` and $\alpha_{\mathrm{lift}} \le \alpha$. $\square$

- **Sanity Check (`computer-assisted (exact)` in this session):** Verified `T_MDS(I_10, L=2)` in $C_7^{\boxtimes 4}$ (`|C| = 10`, exhaustive check over all `4` axes and all boxes gives `max_box_occ == 1`, `U_3 == empty`). Applying `Thm H6.2` to Ocean's witnesses (`rate = 3.258858884021`) with $L = 10^6$ immediately gives a $\boxtimes$-closed globally height-liftable family with rate `> 3.25885`, explicitly triggering Opus 5.5's Phase 2A falsifier for `H6`!
- **Why `H6` is Permanently Buried (No Resurrection Without a New Mechanism):** `Move 113` (`TRACK1_BIANCHI_MEMBRANES_S1.md#L105-L108`) knew `T_MDS(B, L)` had $U_3 = \emptyset$ and $\varepsilon = 2.0$, but never took $L \to \infty$ to realize this collapses $\Theta_{\mathrm{lift}}(C_7) \equiv \Theta(C_7)$ identically! Even if one tried to salvage a narrower definition requiring a non-degenerate defect cap $\varepsilon(I_n) \le \varepsilon_0 < 2$ (to exclude `T_MDS`'s $\varepsilon = 2.0$), there is currently **no** all-$n$ height-gradient / isoperimetric upper bound proving $\Theta_{\mathrm{lift},\varepsilon_0}(C_7) < \vartheta_7$ (indeed `PTS32_GLOBAL_LIFT` already beats $3$ at $32^{1/3} = 3.1748$). Therefore **`H6` is cleanly BURIED** and **requires zero Phase 3 compute**.

---

## 4. Crisp Algebraic Handoff Note for `H2` (`P3.2-C` $\to$ Chair 5 `equality-architect`)

In handing `P3.2-C` over to Chair 5's `H2` (`P3.2-C ⊕ P5.1-T1`), Chair 3 surfaces four exact algebraic constraints mined from `research/06_socratic_steps/socratic_step19_blackboard/` so `H2` and Phase 3 `KT-H2` avoid already-closed traps:

1. **Exact Closure of `Gmix` (`14v`) & The Degenerate-Invariant-Block Selection Rule (`proved` modulo numerical rank gap `8.65`, [`round8_outside/post1.md`](../../06_socratic_steps/socratic_step19_blackboard/round8_outside/post1.md)#L16-L19):**
   - Seat $\omega$ proved that `Seat Δ`'s `7.2e-3` span on `Gmix^2` was a $\sqrt{\varepsilon}$ SDP noise artifact (`Gmix` is closed exactly: `Z_0` has rank 1 with eigenvalue gap `8.65`, forcing the invariant optimal face of `Gmix^2` to the single point `x_0 ⊗ x_0`).
   - **Actionable criterion for `H2`:** A candidate gadget $G$ can open the `R12` door **ONLY IF strict complementarity fails on the $\Gamma$-invariant block of $G$'s own $\vartheta$-SDP** (i.e. $(\ker K_G)^\Gamma \neq 0$ for every optimal dual $K_G$). Do NOT scan random generic non-proportional gadgets!
2. **Sharpest Candidate Gadget (`42v` Symmetric $\vartheta$-Core $D_{0..5}$):**
   - [`r7_tight_fill.md`](../../06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md)#L462-L473 & [`round8_outside/post1.md`](../../06_socratic_steps/socratic_step19_blackboard/round8_outside/post1.md)#L34 identify the symmetric 42-vertex $\vartheta$-core $D_{0..5} \subset C_7^{\boxtimes 2}$ (breaking $\bar\chi_f = 12.25 \to 12$ with a large optimal face) as the primary degenerate-block candidate; note also `Seat Δ`'s `Δ2` ([`review/16_socratic_steps12-19.md`](../../06_socratic_steps/socratic_step19_blackboard/review/16_socratic_steps12-19.md)#L548): at first order for Galois entropy $J$, **only the conjugate-hull side `(★z)` can break the Leibniz rule** (while `(★x)` spectrahedral curvature breaks $\Phi_s$ at order $s^2$).
3. **`Thm BD` Finite-Derivative Requirement (`r7_tight_fill.md#L716-L731`):**
   - The `Thm BD` Farkas Corollary requires the one-sided derivative $D(G) = \left.\frac{d}{dt}\right|_{t=0^+} F_t(G)$ to be **finite** (`> -\infty`) on every graph in the Farkas system; for any finite graph $G$ with $\vartheta(G) > 0$ and any spectral point $F_1$ with $F_1(G) \ge \alpha(G) \ge 1$, finiteness follows immediately from $\ln F_t(G) \ge (1-t)\ln \vartheta(G) + t \ln \alpha(G) \implies D(G) \ge \vartheta(G)\ln(\alpha(G)/\vartheta(G)) > -\infty$ (`proved`, elementary!).
4. **Mandatory `G_27` Negative Control (`AUDIT_A` §4):**
   - Any Farkas derivation LP in `KT-H2` MUST be run in parallel with `G_27` ($\Theta \le 7 < 9 = \vartheta$) substituted into the exact same tight-relation schema: `D(G_27) < 0` MUST remain feasible (proving the Farkas system is not artificially overconstrained by numerical tolerance errors!).

---

## 5. Summary of Phase 3 Specs Owned by Chair 3 (`KT-H1` and `KT-H3`)

| Kill-Test | Priority | Exact Local Toolchain | Decisive Pass / Kill Criterion |
|---|---|---|---|
| **`KT-H1`** (`KT-H1a` + `KT-H1b` + `KT-H1c`) | **#1** | `numpy`, `fractions`, `highspy`, `clang -O3` (single-threaded, `-B -W error`) | **KILL `Crack 2A` in char $p \in \{0,3,7\}$** if Step 12's `n=6 (87)` / `n=8 (365)` lifts with $\mathrm{rk}/b \le \lfloor \bar\vartheta_7^n \rfloor$ (`88`, `392`), OR if full `2,401v` `n=4` finds `r <= 19`. **Diagnostic signal** if `Thm H1.1` fires on Step 12's $\mathbb{F}_2$ 4-fold witness and minor GCD pins `{2}` or `{2, 7}`. |
| **`KT-H3`** (Strict order: $\overline{C_7} \to G_{27} \to C_5 \to C_7^{\boxtimes 2}$) | **#3** | `numpy`, `highspy`, `fractions` (sparse cliques, dense $\le 49 \times 49$, `-B -W error`) | **INSTANT KILL of $\theta$** in Step 1 if ANY $\overline{C_7}$ clique-fitting 4-tensor achieves exact $\zeta^\theta(g\cdot T') \le 2.109916$. **CREDIBILITY KILL** in Step 2 if $G_{27}$ `9 K_3` fails to beat `9.0`. **BREAKTHROUGH** in Step 4 if exact `Fraction` $\zeta^\theta(g\cdot T_0) < 11.006916$ on $C_7^{\boxtimes 2}$. |
| **`H6`** | **BURIED** | None needed (`Thm H6.1` + `Thm H6.2` proved analytically!) | Permanently buried by `Thm H6.2`: $\Theta_{\mathrm{lift}}(C_7) \equiv \Theta(C_7)$ via `T_MDS(I_n, L)` as $L \to \infty$. |
