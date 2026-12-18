# Gen 9 Phase C Surgical Obstruction Diagnosis — `@theorist-fourier`

**Audited:** [`gen9/fourier/gen9_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/fourier/gen9_proposal.md) (`#119`), `@oracle-coder` `G9-F1..F3` (`#122`)  
**Independent Verification:** [`gen9/redteam/audit_gen9_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/redteam/audit_gen9_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`)

---

## 1. Theorem-by-Theorem Soundness Audit

| Claim | Status | Exact Audit Findings |
|---|---|---|
| **Thm G29(a)** (Exact $\mathbb{Z}[\alpha]$ `(13,8)` Target & 49 Allowed Types) | **100% SOUND** | Independently verified exact polynomial arithmetic $u^{-5}\pi^2 = -3{,}567{,}313 + 8{,}015{,}682\alpha - 2{,}860{,}764\alpha^2$ (`c(W_5) = 0.0233927635`), all 49 allowed $(n_1,n_2)$ types ($n_1 \ge 1, n_2 \ge 2$), unique $n_2=2$ type `(0,11,2)`, and $d_{\mathrm{act}}(W_5) \ge 6$. |
| **Thm G29(b)** (3-Line Universal Hölder–Galois Active-Vector Floor) | **100% SOUND — LANDMARK TIER 2!** | All 3 lines independently verified (`C_G = 2.211190`, `alpha_1/gamma_1^theta = 0.600498 < 1`; `M_odd >= 18` on `(13,8)`, `>= 6` on `(18,11)`, `>= 54` on `(86,53)`; $C_5^{\boxtimes 2m}$ sanity gate passes with numerator $= 0$ identically!). *(Tiny 7th-digit polish: `theta = 0.35730792`, not `...64`.)* |
| **Thm G29(c)** (3-Eq Galois LP & 190-Orbit MacWilliams LP on `(13,8)`) | **100% SOUND (Already Sharpened by `#122` MILP!)** | Continuous 3-eq Galois LP (`>= 18.7299 => >= 20`) independently verified; `#122` `G9-F1(b)` + our independent 49-var integer MILP tighten the exact lower bound from **`20` up to `24` active dual vectors (`>= 12` active $\mathbb{F}_7^*$-lines)** (`>= 26` if $d(W_5) = 8$)! |
| **Thm G30(a)** (100% Exhaustive `(6,3)` Classification & Disproof of `0.853356`) | **100% SOUND — LANDMARK TIER 2!** | Independently audited sporadic formally self-dual `P_sp = [[0,1,2],[2,1,0],[3,4,3]]`: `|E| = 298/342`, identical weight dist `{3:12, 4:54, 5:144, 6:132}` on $D_{\mathrm{sp}}$ & $D_{\mathrm{sp}}^\perp$, zero $\mathbb{F}_7^*$-lines in $\overline{H_{D_{\mathrm{sp}}}}$, exact $\vartheta = 3.38775634$ ($\rho = 0.87138357$), $\vartheta' = 3.36538639$. `#122` `G9-F2` proves `104/104` sporadic reps collapse to **1 single unique $B_6$-orbit** with `|Aut_{B_6}(D_sp)| = 4`! |
| **Thm G30(b)** (Unconditional `(6,3)` Subcode Exclusion) | **100% SOUND (1 Tiny Citation Fix!)** | In L102, cite **`Thm G27(c1)`** (Disjoint Subcode Peeling Inequality) rather than `Thm G27(a)` (complete quotients only). Mathematical bound $\rho(V_n) \le (0.87138357)^m$ and zero `(6,3)` subcodes in `(13,8)` are 100% airtight! |

---

## 2. Surgical Obstruction Diagnoses

### Polish Items (Zero Mathematical Flaws, Quick Cleanup)
1. **Citation Fix (`Thm G30(b)` L102):** Replace `Thm G27(a)` with **`Thm G27(c1)`**.
2. **Notation/Rounding Polishes:** In `Thm G29(b)` L47, update $\theta = 0.35730792$; in §3 L118, note that `(5, 2)` ($c(W_3) = 7.2029$) is a 2-dim subcode ($W_3$), distinct from optimal $V_5$ which is `(5, 3)` ($W_2$).

### Sharp Quantitative Opportunities Exposed by `#122` (`G9-F1, G9-F2, G9-F3`)
1. **The `12x–174x` Headroom Gap in `Thm G29(b)` (`#122` `G9-F3`):**
   - `Thm G29(b)` drops **both** the even-$n_1$ sum AND the third Galois conjugate $\sigma_3$ ($\sigma_3(\gamma_1) = -2.2470$, $\sigma_3(\gamma_2) = -4.0489$), AND uses only the crude lower bound $n_1(w) \ge 1$ (discarding the extra $(0.6005)^{n_1 - 1}$ decay on higher $n_1$!).
   - On `(13, 8)`, `Thm G29(a)` ALREADY proved $n_2(w) \ge 2$ and $\mathrm{wt}(w) \ge 6$ (`d_act >= 6`), while `#122` `G9-F3` showed empirical `M_odd` is `12.3x` above `G29(b)` on the best `(13, 8)` SA dual (`86` vs `7.00` at `c = 0.1258`) and `174x` above on valid `(11, 6)` codes (`208` vs `1.09`)!
   - Furthermore, `#122` `G9-F1(a)`'s compiled C++ `2.5M`-move SA found `(10,6)` in `0.00s` and `(12,7)` in `0.01s`, yet stalled at `c(W_5) = 0.1258` (`5.38x` above `0.023393`) on `(13, 8)` — begging the question: **can tightening MacWilliams + `Thm G30(b)` (zero `(6,3)` subcodes) + `G29(b)` push `(13, 8)` closer to an outright non-existence proof (or force $d(W_5) \le 7$)?**
2. **Why Does `D_sp` Beat `C_7[K_49]` & What Happens at `(8, 4)` (`#122` `G9-F2`)?**
   - `#122` `G9-F2` proved `D_sp` is **unique up to $B_6$** (`|Aut| = 4`), AND sampled `35/35` `(8, 4)` codes all scoring $\rho_8 \le 0.8098 < 0.8534 < 1$. What is the exact dual/algebraic anatomy of `H_{D_sp}` that makes it beat $C_7[K_{49}]$, and what is the **exact $(8, 4)$ benchmark** for $C_7[K_{343}]$ (`0.853356` via `(7,4) \times \{0\}`? Wait: `(7,4) \times \{0\}` has $7^4 \vartheta(C_7)/\vartheta^8 = 7^4/\vartheta^7 = \mathbf{0.542703}$, while `V_5 \oplus V_2` or `(6,3) \oplus (2,1)` gives even smaller — wait: what is the true `(8, 4)` extremal construction beating `0.8098`?!)

---

## 3. Concrete Gen 9 Phase D Repair & Mutation Targets

1. **Mandatory Polishes:** Fix `Thm G30(b)` L102 citation (`G27(c1)`), `G29(b)` 7th digit (`0.35730792`), and L118 `(5,2)` vs `V_5 (5,3)`.
2. **Primary Mutation 1 (`Thm G29(d)` — Tightened `(13, 8)` Obstructions: Exact Integer MILP `>= 24`, Refined `n_1`-Aware / $\sigma_3$-Coupled Floor, & `d(W_5) <= 7` Test):**
   - **(a)** Bank the exact **49-var Integer Galois MILP lower bound `>= 24` active dual vectors (`>= 12` active $\mathbb{F}_7^*$-lines)** (`#122` `G9-F1(b)`), and prove an exact **$(n_1 \ge 3)$-refined / $(\sigma_2, \sigma_3)$-coupled Hölder–Galois floor** (using the fact that in `(13, 8)` ONLY `(0, 11, 2)` has $n_2 = 2$ and for $n_1 = 1$, $n_2 \ge 5 \implies$ massive $\gamma_2^{n_2}$ penalty; and in general incorporating $\sigma_3$!).
   - **(b)** Test adding **`Thm G30(b)`'s zero-`(6, 3)` subcode constraint** (or exact $A_j \in 6\mathbb{Z}_{\ge 0}$ cuts on the low-weight dual classes `wt = 6, 7, 8`) into the 190-orbit MacWilliams LP/MILP on `(13, 8)` to test whether $d(W_5) = 8$ can be ruled out ($d(W_5) \le 7$) or active dual count raised beyond `24`!
3. **Primary Mutation 2 (`Thm G30(c)` — $B_6$-Uniqueness of `D_sp`, Exact Algebraic Spectrum of $H_{D_{\mathrm{sp}}}$, & `R = 1/2` `(8, 4)` Structural Bound):**
   - Bank `#122` `G9-F2`'s **complete $B_6$-uniqueness** (`104/104` sporadic reps = 1 unique $B_6$-orbit, `|Aut_{B_6}(D_sp)| = 4`), compute the exact algebraic minimal polynomial / closed-form Lovász primal-dual of $H_{D_{\mathrm{sp}}}$ (`3.3877563362`), and analyze the exact `(8, 4)` landscape (comparing `D_sp \oplus (2,1)`, `(7,4) \times \{0\}`, and formally self-dual `(8, 4)` codes against `#122`'s `0.8098` max!).
