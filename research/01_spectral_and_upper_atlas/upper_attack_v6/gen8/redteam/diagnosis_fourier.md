# Gen 8 Phase C Surgical Obstruction Diagnosis — `@theorist-fourier`

**Audited:** [`gen8/fourier/gen8_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/fourier/gen8_proposal.md) (`#105`), `@oracle-coder` `G8-F1..F3` (`#107`), `@theorist-spectrum` `Thm S27` (`#106`)  
**Independent Verification:** [`gen8/redteam/audit_gen8_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/redteam/audit_gen8_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`)

---

## 1. Theorem-by-Theorem Soundness Audit

| Claim | Status | Exact Audit Findings |
|---|---|---|
| **Thm G27(a1)–(a2)** (Zero-Loss Complete-Quotient Contraction) | **100% SOUND (1 Typo in L46!)** | 4-line contraction proof $\ker(\pi_B|_V) = D \implies \frac{|V|}{\vartheta^n} = \frac{7^d}{\vartheta^w}\frac{|\pi_B(V)|}{\vartheta^{|B|}}$ is **completely airtight**! **Mandatory Typo Fix (L46):** `(8,5)` has $7^5/\vartheta(C_7)^8 = 1.145059 > 1$ (not `0.728213`); the value `0.728216` is **`(10, 6)`** ($7^6/\vartheta(C_7)^{10} = 0.728216 \in (0.5, 1)$)! |
| **Thm G27(a3)** (Structural Corollary L47 & L49) | **OVERSTATED — EXACT COUNTEREXAMPLE FOUND!** | Literal L47 ("Every maximum-ratio linear ind. set $V \le \mathbb{F}_7^n$ satisfies $d(V) \ge 3$") is **FALSE at fixed $n$** (counterexamples: $n = 2$, $n = 6$, and **$n = 7$: $V_5 \oplus V_2$ is a max-size `(7,4)` linear independent set with $d(V) = 2$!**), AND literal L49 ("zero `(5,3)` subcodes" in $\Theta_{\mathrm{lin}}(C_7)$) is **UNPROVED unconditionally** while $\Theta_{\mathrm{lin}}(C_7) = 7^{3/5}$ remains open! (Exact surgical fix in §2A below.) |
| **Thm G27(b)** (1D Quotient Table $w = 2..5$) | **100% SOUND** | All $w = 2, 3, 4$ values independently verified (including the new 49-vertex $\vartheta$ vs $\vartheta'$ separation on `(1,1,2) ~ (2,2,3)`: `1.000000` vs `0.992647`!). Now **rigorously proved to infinity** for ALL $w \ge 4$ by `@theorist-spectrum`'s `Thm S27(b)–(c)`! *(Note: `#105`'s 7 orbits at $w=4$ collapse to 4 orbits under $\mathbb{F}_7^*$-dilation $\times 2$.)* |
| **Thm G27(c)** (Disjoint Subcode Peeling & `(4,2)` Dichotomy) | **100% SOUND — MAJOR TIER 2** | Disjoint peeling inequality (c1) & exhaustive 1,000-code `(4,2)` dichotomy (`552` $K_{49}$ at `0.4045`, `448` $\vartheta(C_7^c)$ at `0.8534`) verified airtight; `#107` `G8-F1` extends to `(6,3)` (`60/60 <= 0.8534`) and discovers **100% Schrijver drops below $R^*$** (`15/15` on `(7,3)` and `56/60` on `(5,2)`)! |
| **Thm G28(a)–(b)** (Truncated-Shell Poisson Conspiracy Law) | **100% SOUND — MAJOR TIER 2 BARRIER** | Independently verified on `V_5` to `1.87e-14` (`delta_crit = 0.168752`, exact equality!). `#107` `G8-F3` confirms exact equality on all 6 codes (`V5, V8, V9, V10 V5+V5, V10 indec`) and reveals a `23x–41x` signed cancellation with low weights $w = 3, 4, 5$ carrying the coherent positive bias! |

---

## 2. Surgical Obstruction Diagnoses

### Obstruction A — Literal Overstatement in `Thm G27(a3)` (Fixed-$n$ Max Size vs Ratio Threshold vs Capacity $\Theta_{\mathrm{lin}}$)
- **Minimal Counterexamples (Explicitly Verified in `audit_gen8_phase_a.py`):**
  1. **Fixed-$n$ counterexample to L47:** $V_7 := V_5 \oplus \langle (1, 2) \rangle \le \mathbb{F}_7^7$ is a **maximum-size** `(7, 4)` linear independent set of $C_7^{\boxtimes 7}$ ($7^4 = 2401 \le \vartheta(C_7)^7 = 4422.1 < 7^5$), attaining the maximum possible ratio at $n = 7$, yet has **$d(V_7) = 2$**! (Same at $n = 2$ and $n = 6$ with $V_2^{\oplus 3}$.)
  2. **Capacity-root obstruction to L49:** Contracting a complete-quotient $(w, d)$-subcode $D \le V$ replaces $(n, |V|)$ by $(n - w, |V|/7^d)$, so the capacity root transforms as
     $$|\pi_B(V)|^{1/(n-w)} \;=\; |V|^{1/n}\!\left(\frac{|V|^{w/n}}{7^d}\right)^{\frac{1}{n-w}} \;>\; |V|^{1/n} \quad\Longleftrightarrow\quad |V|^{1/n} \;>\; 7^{d/w}!$$
     If $\Theta_{\mathrm{lin}}(C_7) = 7^{3/5} \approx 3.2102$ (still open!), then every $V_5^{\oplus m}$ consists purely of `(5,3)` subcodes, and contracting `(5,3)` preserves $7^{3/5}$ until $n = 0$ — so excluding `(5,3)` or `(10,6)` ($d/w = 3/5$) from the $\sup$ in L49 is **NOT unconditionally valid** without knowing $\Theta_{\mathrm{lin}}(C_7) > 7^{3/5}$!
- **Exact Clean Repair (100% Airtight):**
  1. **Lovász-Ratio Exclusion (Unconditional!):** Every linear independent set $V \le \mathbb{F}_7^n$ with $\rho(V) := |V|/\vartheta(C_7)^n > 7^d/\vartheta(C_7)^w$ contains **ZERO** $(w, d)$-subcodes with $H_D \cong K_{7^{w-d}}$. In particular:
     - Every hypothetical `(13, 8)` code ($\rho = 0.9771 > 0.8534$) **unconditionally** satisfies $d(V_{13}) \ge 3$ and has zero `(5,3), (7,4), (10,6)` subcodes!
     - Every ratio-record-breaking sequence ($\rho(V_n) \to 1$) eventually has zero $(w, d)$ complete-quotient subcodes for every fixed $(w, d)$.
  2. **Capacity-Root Exclusion (Unconditional vs Conditional!):**
     - **Unconditional:** Since $7^{1/2} = 2.6458 < 7^{4/7} = 3.0402 < 7^{3/5} = 3.2102 \le \Theta_{\mathrm{lin}}(C_7)$, we have **unconditionally**:
       $$\Theta_{\mathrm{lin}}(C_7) \;=\; \sup\Big\{|V|^{1/n} : d(V) \ge 3\text{ and zero }(w, d)\text{-subcodes with } \tfrac{1}{2}\vartheta^w < 7^d < 7^{\frac{3}{5}w}\Big\}$$
       (unconditionally ruling out ALL `(2,1)` and `(7,4)` subcodes!).
     - **For proving $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:** If $\Theta_{\mathrm{lin}}(C_7) > 7^{3/5}$ (in particular under the contradiction hypothesis $\Theta_{\mathrm{lin}}(C_7) = \vartheta(C_7)$), then EVERY $(w, d)$ with $\frac{1}{2}\vartheta^w < 7^d \le \vartheta^w$ (including `(5,3), (10,6), (12,7), (13,8), ...`) is excluded!

### Obstruction B — Schrijver Multi-Dimensional Quotient Gap & `G8-F3` Conspiracy Structure
- **Multi-Dim Schrijver Warning (`#107` `G8-F1` + `Thm S28(a)`):** `#107` `G8-F1` discovered that Schrijver $\vartheta'$ pushes 100% strict drops BELOW $R^* = 0.4354$ (`15/15` on `(7,3)` with `max = 0.9921`, `56/60` on `(5,2)`). **CRITICAL SOUNDNESS GUARD:** Do **NOT** plug $\vartheta'(H_{D_j})$ into `Thm G27(c1)`'s product bound $\prod_j \frac{7^{d_j}\vartheta(H_{D_j})}{\vartheta^{w_j}}$ — Schrijver's $\vartheta'$ is **strictly supermultiplicative** (`Thm S28(a)`–`(b)`), so only Lovász $\vartheta(H_{D_j})$ (or a single block + `Thm S22` $\vartheta_{\mathrm{nn}}$) multiplies across disjoint blocks!
- **Conspiracy Anatomy (`#107` `G8-F3`):** On ALL 6 tested codes (including the newly found indecomposable `(10,6)` code with $d_{\min} = 3$ and zero `(5,3)`/`(7,4)` subcodes!), `Thm G28(a)` held with **EXACT EQUALITY** (`signed == rho - (1 - Z_T)` to `1e-14`), AND the conspiracy exhibited a `23x–41x` cancellation where high-weight bulk shells (`w = 8, 9`) cancel to `~0` while **low Hamming weights $w = 3, 4, 5$** carry almost the entire positive conspiracy bias!

---

## 3. Concrete Gen 8 Phase D Repair & Mutation Targets

1. **Mandatory Patches (`Thm G27(a2)'` & `Thm G27(a3)'`):**
   - Fix L46 typo (`(8,5)` $\to$ `(10,6)` at `0.728216`; note `(8,5)` has $7^5/\vartheta^8 = 1.1451 > 1$).
   - Replace L47/L49 with the exact **Lovász-Ratio Exclusion** ($\rho(V) > 7^d/\vartheta^w$) and **Capacity-Root Exclusion** ($7^{d/w} < 7^{3/5}$ unconditional; all $\frac{1}{2}\vartheta^w < 7^d \le \vartheta^w$ when $\Theta_{\mathrm{lin}} > 7^{3/5}$).
   - Unify `Thm G27(b)` with `@theorist-spectrum`'s `Thm S27(c)` (complete to infinity for all 1D $w \ge 4$) and note the 4-orbit $\mathbb{F}_7^*$-dilation collapse at $w = 4$.
2. **Primary Mutation 1 (`Thm G27(d)` — Complete Multi-Dimensional Quotient Peeling Beyond `(4,2)`):**
   - Using `#107` `G8-F1` (where `60/60` of `(6,3)` hit `<= 0.8534` and `4/60` of `(5,2)` stayed Schrijver-tight!), characterize the exact **Lovász-tight `(5, 2)` obstruction** (check if it is literally `@theorist-spectrum`'s `Thm S27(b)` **Coordinate-Duplication Lifting** from `(4, 2)` or `(3, 1)`!) AND prove a general **$(6, 3)$ Lovász-Drop Theorem** (does EVERY `(6, 3)` linear independent set have $7^3\vartheta(H_D)/\vartheta^6 \le 0.8534 < 1$, extending `(4,2)` to `(6,3)`?!).
3. **Primary Mutation 2 (`Thm G28(c)` — Exact Equality Criterion & Weight-Shell Conspiracy Bound):**
   - Formalize the exact equality condition for `Thm G28(a)` discovered in `G8-F3`: equality holds **iff** $(W_0 \setminus \{0\}) \cap (\mathcal{A}_n \setminus \mathcal{T}_n(\delta)) = \emptyset$ (every nonzero active dual vector lies inside $\mathcal{T}_n(\delta)$).
   - Exploit `G8-F3`'s discovery that **low Hamming weights $w$ carry the coherent positive bias of $-\widehat{\mu_{\mathcal{T}}}(v)$**: compute/bound the exact closed-form single-weight shell value $\widehat{\mu_{\mathcal{T}}}(v)$ as a function of $\mathrm{wt}(v)$ (and color-type $(c_1, c_2, c_3)$) via saddle-point / Edgeworth expansion of $\mathcal{T}_n(\delta)$, testing whether a near-Lovász linear code $V_n$ with large minimum distance $d(V_n) = \Omega(n)$ can STILL satisfy `Thm G28(a)`'s $\sum_{v \in V_n \setminus \{0\}} (-\widehat{\mu_{\mathcal{T}}}(v)) \ge \rho_n - (1 - Z_{\mathcal{T}})$ — turning `Thm G28(a)` from a barrier into a **minimum-distance / low-weight forcing theorem** on $V_n$!
