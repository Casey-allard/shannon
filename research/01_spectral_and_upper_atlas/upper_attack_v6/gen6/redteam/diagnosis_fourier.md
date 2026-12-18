# Gen 6 Phase C — Surgical Obstruction Diagnosis: `@theorist-fourier`

**Target:** [`gen6/fourier/gen6_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/fourier/gen6_proposal.md) (`#73`, Theorems G19–G21) & Phase B probes `G6-F1, G6-F2` ([`#74`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/oracle/)).  
**Independent Verification:** [`audit_gen6_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/redteam/audit_gen6_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Theorem-by-Theorem Soundness & Barrier Audit

| Claim | Verdict | Exact Technical Status |
|---|---|---|
| **Thm G19(a)–(c)** (Universal Coupled-Polynomial Degree Barrier, Möbius Killing Polynomial $Q_n$, & CLP `6.156205` Collapse) | **100% SOUND — MAJOR TIER 2 BARRIER!** | Independently verified $Q_n$ on ALL 53/79/241 points of $\mathcal{S}_{\mathrm{lin}}^{(n)}(C_p)$ (`p=5, n=3`; `p=7, n=3,4`), exact floor identity $n - \lceil n/e \rceil = \lfloor \frac{p-3}{p-1}n\rfloor$, and CLP `6.156205`. Permanently closes Route B! |
| **Thm G20(a)–(c)** (Closing `1.6226 -> 1.0000` Subspace-Averaging + $\mathfrak{p}$-adic $t_{\max}(\mathcal{Z}(W))$ Bound) | **100% SOUND — MAJOR TIER 2!** *(1 tiny threshold polish in (c))* | 2-line subspace-averaging proof and `Cor G13b` $\mathfrak{p}$-adic bound $t_{\max}(\mathcal{Z}(W)) \le \lfloor \Delta_v(W)/3 \rfloor$ are 100% airtight. *(Polish in Part (c) L68: without assuming $7^t \le \lambda(0)$, Part (a) gives $7^t \le \frac{\lambda(0)-\tau}{1-\tau}$, yielding the clean unconditional threshold $\tau < \frac{2\gamma_2^n}{1+2\gamma_2^n}$.)* |
| **Thm G21** ($\mathbb{F}_7^*$-Line-Averaged Spectral Floor $\bar\lambda_{\mathrm{line}}^{(t)}$) | **SOUND FOR FINITE-$n$ $\alpha_{\mathrm{lin}}(G_U)$; BLOCKED ASYMPTOTICALLY** | Valid upper bound on $\alpha_{\mathrm{lin}}(G_U) \le \vartheta_{\mathbb{F}_7^*}(G_U)$ (zero false refutations). **HOWEVER, two exact obstructions prevent extensive decay (see §2–§3).** |

---

## 2. Surgical Obstruction #1: Trivial $(k-1)$-Hyperplane Ceiling & Negative Floor in $\kappa \in (0.25, 0.3837)$

### Collapse Point (`#74` `G6-F1`)
On `U_4`, `U_5`, `(7,2) #39`, **`20/20` `rand(11,4)`**, and **`8/8` `rand(13,5)`**, `lin_S4` hit **`7^{k-1}` EXACTLY** (`49`, `343`, `2401`, `7^6`, `7^7`)!

### Root Mathematical Mechanism
Whenever $U = W^\perp$ ($\dim U = k$) is NOT an independent set, **every** proper subspace $V \subsetneq U$ satisfies $|V| \le 7^{k-1}$ trivially by linear algebra alone. In Theorem G21(1), whenever $U$ contains a $(k-1)$-dim linear independent hyperplane $W_0^\perp$ ($\lambda_{W_0^\perp}(0) = 1$), the line-averaged minimum achieves $\bar\lambda_{\mathrm{line},\min}^\perp = \frac{7 - \lambda_U(0)}{6}$, and substituting into Theorem S4(3) produces the exact identity (verified to `1e-11` in `audit_gen6_phase_a.py`):
$$\frac{7^k\big(1 - \frac{7-\lambda_U(0)}{6}\big)}{\lambda_U(0) - \frac{7-\lambda_U(0)}{6}} \;=\; \frac{7^k\,(\lambda_U(0) - 1)}{7\,(\lambda_U(0) - 1)} \;=\; \mathbf{7^{k-1}}.$$
This beats $\vartheta(C_7)^n$ ONLY when $7^{k-1} < \vartheta(C_7)^n \iff \kappa > \kappa_c - \frac{1}{n}$ (outside the asymptotic critical window!). Everywhere inside the asymptotic critical window $\kappa \in (0.25, 0.3837)$, we have $\lambda_U(0) \ge 7^{(\kappa_c-\kappa)n} \gg 7$ for large $n$, so Theorem G21(1)'s universal lower bound $\frac{7 - \lambda_U(0)}{6}$ is **strictly negative** (vacuous)!

---

## 3. Surgical Obstruction #2: Exact Collapse of `Thm G21` on $U_{8,2}^{\times m}$ ($m \ge 2$) & Asymptotic $\vartheta_{\mathbb{F}_7^*} \to \vartheta(C_7)^n$ Barrier

### Minimal Counterexample (`#74` `G6-F1`)
On $U_{8,2}$ ($m=1$, `|Z|=2036`), `G21` (`0.8925`) and `G21 + S15` (`#79`: `0.7782`) break `1.000000` **solely** because $n = 8, r = 2$ has $\lfloor 8/3 \rfloor - 2 = 0$, leaving `34` projective lines with `2/3` zero-cosets and `0` lines with `3/3`. On **$U_{8,2}^{\times 2}$** (`n=16, r=4, \kappa=0.25`), pairing any `2/3`-zero line $\bar\xi_1$ with a complementary `2/3`-zero line $\bar\xi_2$ creates a **full 1D zero-coset line**:
$$t_{\max}\!\big(\mathcal{Z}(W_{8,2}^{\oplus 2})\big) \;\ge\; 1 \qquad\text{and}\qquad \bar\lambda_{\mathrm{line},\min}^\perp\!\big(U_{8,2}^{\times 2}\big) \;=\; \mathbf{0.000000}\;\text{EXACTLY!}$$
More generally, for **any** pure-kernel block $U_0$ having at least one `2/3`-zero line (including BOTH `U_5` and `U_{8,2}`), $t_{\max}(\mathcal{Z}(W_0^{\oplus m})) \ge \lfloor m/2 \rfloor$ and $\bar\lambda_{\mathrm{line},\min}^\perp(U_0^{\times m}) = 0$ for **all** $m \ge 2$!

### Root Mathematical Mechanism
1. Even for the **full** $\mathbb{F}_7^*$-symmetric Lovász SDP $\vartheta_{\mathbb{F}_7^*}(G_U) = \vartheta(G_U^*)$, `#63` `G5-F3` proved $\vartheta_{\mathbb{F}_7^*}(C_7^{\boxtimes n})/\vartheta(C_7)^n = 1 - O(0.58^n) \to 1$. Because $W_{8,2}^{\oplus m}$ is pure-kernel and $\mathbb{F}_7^*$-invariant, the same $\mathbb{F}_7^*$-symmetrized Lovász distribution on $U_{8,2}^{\times m}$ loses only $O(0.58^{8m}) \to 0$ — proving that `U_{8,2}`'s `-12.5%` (`G6-F2`) and `-22.2%` (`G6-S2`) drops at $m = 1$ are **finite-$n$ boundary effects**, NOT extensive decay!
2. Furthermore, as `#73` itself honestly noted, mixed poles $(3, 0^a, 1^b)$ still cap $\bar\Phi_U^{(t)}$ at $\delta = O(7^{-(\kappa_c-\kappa)n / 1.273}) \to 0$ exponentially on high-distance subspaces!

---

## 4. Concrete Phase D Patch & Mutation Targets

1. **Mandatory Polish (`Thm G20(c)`):** State the unconditional threshold $\tau < \frac{2\gamma_2^n}{1+2\gamma_2^n}$ (removing the $7^t \le \lambda(0)$ side hypothesis).
2. **Formal Closure of $\mathbb{F}_7^*$-Line-Averaging (`Thm G21'`):** Explicitly prove:
   - The `2/3`-zero-line pairing theorem: whenever $U_0$ has a `2/3`-zero line, $t_{\max}(\mathcal{Z}(W_0^{\oplus m})) \ge \lfloor m/2 \rfloor$ and $\bar\lambda_{\mathrm{line},\min}^\perp(U_0^{\times m}) = 0$ for all $m \ge 2$;
   - The exact $(k-1)$-hyperplane identity `lin_S4 = 7^{k-1}` when $\lambda_{W_0^\perp}(0) = 1$, and why $\vartheta_{\mathbb{F}_7^*}(G_{U_{8,2}^{\times m}})/\vartheta(C_7)^{8m} \to 1$ as $m \to \infty$ (showing $\Psi_{C_7}^{\mathrm{lin}, \mathbb{F}_7^*}(0.25) = 1$!).
3. **High-Leverage Phase D Mutation (Harnessing `Thm G20(b)` for Extensive Linear Decay on $\kappa \in (1/3, \kappa_c]$!):**
   - `Thm G20(b)`'s true superpower is **NOT** $t_{\max} = 0$ at $n = 8$ — it is that **across the entire upper window $\kappa \in (1/3, \kappa_c]$, $t_{\max}(\mathcal{Z}(W)) \le \lfloor \Delta_v(W)/3 \rfloor$**!
   - **Concrete Target:** Pair `Thm G20(b)` with **Gen 4 `Thm G11'`** (Schrijver water-filling + Parity-Check Dropping) and **Gen 5 `Thm S16`** to prove a sharp structural theorem:
     - First, prove the **exact $\Delta_v(W)$ growth law** on `Thm S16(b)`'s block-irreducible GV-lifted family $W_m = W_0^{\oplus m} \oplus \iota(C)$ (does $W_m$ have $\Delta_v(W_m) = O(1)$ or $\Omega(m)$, and what is $t_{\max}(\mathcal{Z}(W_m))$?);
     - Second, determine whether **bounding $t_{\max}(\mathcal{Z}(W)) \le \lfloor \Delta_v(W)/3 \rfloor$** + **additive-combinatorial / Cauchy–Davenport / subspace-packing bounds on $\mathcal{Z}(W)$** yields a non-trivial upper bound on $|\mathcal{Z}(W)|$ (or on the water-filling defect in `Thm G11'`) for all bounded-$\Delta_v$ subspaces in $\kappa \in (1/3, \kappa_c]$!
